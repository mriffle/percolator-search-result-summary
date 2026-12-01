#!/usr/bin/env python3
"""Summarize native Percolator DDA results. Run with --help for input options."""

import argparse
import gzip
import json
import math
import os
import re
import shutil
import sys
import textwrap
import xml.etree.ElementTree as ET
import zlib
from collections import Counter, namedtuple
from pathlib import Path


Record = namedtuple("Record", "level identifier sequence qvalue pep proteins qvalue_source")


def _open_result(path, mode):
    opener = gzip.open if Path(path).suffix.lower() == ".gz" else open
    if mode == "rb":
        return opener(path, mode)
    return opener(path, mode, encoding="utf-8-sig", newline="")


def _probability(value, field):
    if value is None or not value.strip():
        raise ValueError(f"missing {field}")
    if value.strip().lower() in {"na", "nan", "-nan", "+nan"}:
        return None
    try:
        number = float(value)
    except ValueError:
        raise ValueError(f"invalid {field} {value!r}") from None
    # Some Percolator versions before 3.09 printed PEPs greater than one.
    if not math.isfinite(number) or number < 0 or (field == "q-value" and number > 1):
        raise ValueError(f"invalid {field} {value!r}")
    return number


def _accessions(names, separator):
    return tuple(name.strip() for field in names for name in field.split(separator) if name.strip())


def _native_id(value, field):
    if not value or not value.strip():
        raise ValueError(f"missing {field}")
    return value.strip()


def _xml_record(node, level, namespace):
    """Read direct children only. The nested peptide references have no scores."""
    attributes = {key.rsplit("}", 1)[-1]: value for key, value in node.attrib.items()}
    flag = attributes.get("decoy", "false")
    if flag in ("true", "1"):
        return None
    if flag not in ("false", "0"):
        raise ValueError(f"invalid decoy flag {flag!r}")
    field = level + "_id"
    identifier = _native_id(attributes.get(field), field)
    pep = _probability(node.findtext(namespace + "pep"), "PEP")
    q_field = "q_value"
    q_source = None
    if level == "protein":
        # Protein TSV always prints the empirical q-value. POUT normally
        # contains the model estimate, and can include the empirical value.
        if node.find(namespace + "q_value_emp") is not None:
            q_field = "q_value_emp"
        q_source = "empirical" if q_field == "q_value_emp" else "estimated"
        proteins = _accessions([identifier], ",")
        sequence = ""
    else:
        proteins = tuple(
            item.text.strip() for item in node.findall(namespace + "protein_id")
            if item.text and item.text.strip()
        )
        if level == "psm":
            peptide = node.find(namespace + "peptide_seq")
            sequence = _native_id(peptide.get("seq") if peptide is not None else None, "peptide_seq/@seq")
        else:
            sequence = identifier
    qvalue = _probability(node.findtext(namespace + q_field), "q-value")
    return Record(level, identifier, sequence, qvalue, pep, proteins, q_source)


def read_xml(path, consume):
    """Stream native Percolator output XML, discarding each completed result.

    Return the supplied levels so an empty result and a missing result can
    be displayed separately. Protein POUT records lack numerical group IDs.
    """
    levels = {"psms": "psm", "peptides": "peptide", "proteins": "protein"}
    supplied = set()
    stack = []
    namespace = ""
    try:
        with _open_result(path, "rb") as source:
            for event, node in ET.iterparse(source, events=("start", "end")):
                if event == "start":
                    stack.append(node)
                    if len(stack) == 1:
                        namespace, _, root_name = node.tag.rpartition("}")
                        namespace = namespace + "}" if namespace else ""
                        if root_name != "percolator_output":
                            raise ValueError(f"{path}: expected native Percolator output XML (POUT), found {root_name!r}")
                    elif len(stack) == 2:
                        section = node.tag[len(namespace):]
                        if section in levels:
                            level = levels[section]
                            if level in supplied:
                                raise ValueError(f"{path}: repeated {section} section")
                            supplied.add(level)
                    continue

                if len(stack) == 3:
                    parent = stack[-2]
                    level = levels.get(parent.tag[len(namespace):])
                    if level:
                        if node.tag != namespace + level:
                            raise ValueError(f"{path}: unexpected {node.tag!r} in {level} results")
                        try:
                            record = _xml_record(node, level, namespace)
                        except ValueError as exc:
                            raise ValueError(f"{path}: {level} record {dict(node.attrib)}: {exc}") from exc
                        if record is not None:
                            consume(record)
                        parent.remove(node)
                stack.pop()
    except ET.ParseError as exc:
        raise ValueError(f"{path}: malformed XML: {exc}") from exc
    if not supplied:
        raise ValueError(f"{path}: missing Percolator result sections")
    return supplied


def _target_tsv_name(path):
    # Native --results-* and --decoy-results-* have identical schemas. Only
    # conventional filenames can be checked; explicit paths must be targets.
    stem = Path(path).name.lower()
    stem = re.sub(r"(?:\.(?:txt|tsv|tab|pout|gz))+$", "", stem)
    tokens = re.split(r"[._-]+", stem)
    result_types = {"psm", "psms", "peptide", "peptides", "protein", "proteins"}
    decoy_names = {"decoy", "decoys"}
    last_pair = tokens[-2:]
    if (tokens[-1] in decoy_names or
            (len(last_pair) == 2 and last_pair[0] in decoy_names and last_pair[1] in result_types)):
        raise ValueError(f"{path}: use a target result table; this filename indicates decoys")


def read_tsv(path, level, consume, protein_separator="\t"):
    """Stream one target --results-* table. PSM and peptide headers are identical.

    --protein-name-separator defaults to tab, expanding proteinIds into a
    variable number of fields. Optional trailing columns such as rt belong
    after all these accessions. Native output has no CSV quoting.
    """
    _target_tsv_name(path)
    if not protein_separator:
        raise ValueError("protein separator must be nonempty")
    if level not in ("psm", "peptide", "protein"):
        raise ValueError(f"unknown table level {level!r}")
    with _open_result(path, "rt") as source:
        line = source.readline()
        header = line.rstrip("\r\n").split("\t")
        required = {"q-value", "posterior_error_prob"}
        if level == "protein":
            required.update(("ProteinId", "ProteinGroupId"))
        else:
            required.update(("PSMId", "peptide", "proteinIds"))
        missing = sorted(required.difference(header))
        if missing:
            raise ValueError(f"{path}: {level} table missing columns {', '.join(missing)}")
        if len(set(header)) != len(header):
            raise ValueError(f"{path}: duplicate column names")
        index = {name: i for i, name in enumerate(header)}
        protein_column = index.get("proteinIds")
        for line_number, line in enumerate(source, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                if level == "protein":
                    if len(fields) != len(header):
                        raise ValueError("protein row has wrong number of columns")
                    identifier = _native_id(fields[index["ProteinGroupId"]], "ProteinGroupId")
                    protein_ids = _native_id(fields[index["ProteinId"]], "ProteinId")
                    proteins = _accessions([protein_ids], ",")
                    sequence = ""
                else:
                    # 3.05 wrote no final delimiter for an unmapped peptide.
                    if len(fields) == len(header) - 1 and protein_column == len(header) - 1:
                        fields.append("")
                    extra = len(fields) - len(header)
                    if extra < 0 or (extra and protein_separator != "\t"):
                        raise ValueError("peptide/PSM row has wrong number of columns")
                    stop = protein_column + extra + 1
                    proteins = _accessions(fields[protein_column:stop], protein_separator)
                    if extra:
                        del fields[protein_column + 1:stop]
                    psm_id = _native_id(fields[index["PSMId"]], "PSMId")
                    sequence = _native_id(fields[index["peptide"]], "peptide")
                    identifier = psm_id if level == "psm" else sequence
                qvalue = _probability(fields[index["q-value"]], "q-value")
                pep = _probability(fields[index["posterior_error_prob"]], "PEP")
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: {exc}") from exc
            consume(Record(level, identifier, sequence, qvalue, pep, proteins,
                           "empirical" if level == "protein" else None))
    return {level}


LEVELS = ("psm", "peptide", "protein")
# Each rule matches an internal peptide bond, consuming only its left residue.
ENZYMES = {
    "trypsin": re.compile(r"[KR](?=[^P])"),
    "trypsin/p": re.compile(r"[KR](?=.)"),
    "lys-c": re.compile(r"K(?=[^P])"),
    "arg-c": re.compile(r"R(?=[^P])"),
    "none": None,
}
FLANKS = re.compile(r"^([A-Z*-])\.(.*)\.([A-Z*-])$")
MASS_SHIFT = re.compile(r"[+-](?:\d+(?:\.\d+)?|\.\d+)(?:e[+-]?\d+|E\d+)?")
BRACKETS = {"[": "]", "(": ")", "{": "}"}


def peptide_backbone(sequence):
    """Remove paired flanks and explicit modifications, preserving residue order.

    A decimal point in a mass is part of the annotation. Nested brackets in
    names such as M[Oxidation (M)] must never contribute amino acid letters.
    Lowercase n/c before a bracket are terminal markers used by search engines.
    """
    sequence = sequence.strip()
    match = FLANKS.fullmatch(sequence)
    if match:
        sequence = match[2]
    if sequence.isascii() and sequence.isalpha() and sequence.isupper():
        return sequence, False

    # Collapse each annotation to one placeholder, then validate its placement.
    # This keeps punctuation in a modification name out of the sequence grammar.
    notation = []
    i = 0
    while i < len(sequence):
        ch = sequence[i]
        if ch in BRACKETS:
            start = i + 1
            closing = [BRACKETS[ch]]
            i += 1
            while i < len(sequence) and closing:
                part = sequence[i]
                if part in BRACKETS:
                    closing.append(BRACKETS[part])
                elif part in BRACKETS.values():
                    if part != closing.pop():
                        raise ValueError(f"mismatched modification brackets in {sequence!r}")
                i += 1
            if closing or not sequence[start:i-1].strip():
                raise ValueError(f"incomplete modification in {sequence!r}")
            notation.append("@")
            continue
        mass = MASS_SHIFT.match(sequence, i)
        if mass:
            if sequence[mass.end():mass.end()+2] in ("E+", "E-"):
                raise ValueError(f"ambiguous mass or modified glutamate in {sequence!r}; bracket the mass")
            notation.append("@")
            i = mass.end()
            continue
        if not ("A" <= ch <= "Z" or ch in "nc-"):
            raise ValueError(f"unrecognized peptide notation {sequence!r}")
        notation.append(ch)
        i += 1
    form = "".join(notation)
    if not re.fullmatch(r"(?:n?@+-?)?(?:[A-Z]@*)+(?:-@+|c@+)?", form):
        raise ValueError(f"unrecognized peptide notation {sequence!r}")
    return re.sub("[^A-Z]", "", form), "@" in form


def median_length(lengths):
    """Exact median from a frequency table, including even sample sizes."""
    n = sum(lengths.values())
    if n == 0:
        return None
    left = (n - 1) // 2
    right = n // 2
    seen = 0
    lower = None
    for length, frequency in sorted(lengths.items()):
        seen += frequency
        if lower is None and seen > left:
            lower = length
        if seen > right:
            return (lower + length) / 2


class PeptideMetrics:
    """Accumulate one native reporting level, weighted once per passing row."""

    def __init__(self, enzyme):
        self.enzyme = ENZYMES[enzyme]
        self.lengths = Counter()
        self.missed = Counter()
        self.sequences = set()
        self.modified = 0
        self.mapped = 0
        self.multiple_mappings = 0

    def add(self, record):
        try:
            sequence, modified = peptide_backbone(record.sequence)
        except ValueError as error:
            raise ValueError(f"{record.level} {record.identifier!r}: {error}") from error
        self.sequences.add(sequence)
        self.modified += modified
        if record.proteins:
            self.mapped += 1
            self.multiple_mappings += len(set(record.proteins)) > 1
        self.lengths[len(sequence)] += 1
        if self.enzyme is not None:
            self.missed[len(self.enzyme.findall(sequence))] += 1

    def result(self):
        count = sum(self.lengths.values())
        missed = None
        if self.enzyme is not None:
            total = sum(k * v for k, v in self.missed.items())
            with_missed = count - self.missed[0]
            missed = {
                "total": total,
                "with_missed": with_missed,
                "fraction": with_missed / count if count else None,
                "mean": total / count if count else None,
                "histogram": dict(sorted(self.missed.items())),
            }
        return {
            "count": count,
            "distinct_sequences": len(self.sequences),
            "modified": self.modified,
            "mapped": self.mapped,
            "multiple_mappings": self.multiple_mappings,
            "median_length": median_length(self.lengths),
            "missed_cleavages": missed,
        }


def summarize(args, xml, tables):
    filters = {}
    for level in LEVELS:
        pep = getattr(args, level + "_pep")
        qvalue = getattr(args, level + "_qvalue")
        filters[level] = ({"score": "pep", "cutoff": pep} if pep is not None else
                          {"score": "qvalue", "cutoff": 0.01 if qvalue is None else qvalue})
    peptide_metrics = {k: PeptideMetrics(args.enzyme) for k in ("psm", "peptide")}
    group_ids = set()
    accessions = set()
    sources = set()
    entries = 0
    unavailable = Counter()

    def consume(record):
        nonlocal entries
        level = record.level
        criterion = filters[level]
        if level == "protein" and record.qvalue_source:
            sources.add(record.qvalue_source)
        score = getattr(record, criterion["score"])
        if score is None:
            unavailable[level] += 1
        elif score <= criterion["cutoff"]:
            if level == "protein":
                entries += 1
                if not xml:
                    group_ids.add(record.identifier)
                accessions.update(record.proteins)
            else:
                peptide_metrics[level].add(record)

    present = set()
    if xml:
        present = read_xml(xml, consume)
    else:
        # PSM and peptide tables have identical headers. Catch accidental
        # reuse of the same file, even via a symbolic link or hard link.
        seen = {}
        for level, path in tables.items():
            stat = os.stat(path)
            identity = (stat.st_dev, stat.st_ino)
            if identity in seen:
                raise ValueError(f"{path}: {level} and {seen[identity]} require distinct result files")
            seen[identity] = level
            present.update(read_tsv(path, level, consume, protein_separator=args.protein_separator))
    report = {"format": "xml" if xml else "tsv", "enzyme": args.enzyme, "filters": filters}
    for level in LEVELS:
        if level not in present:
            report[level] = None
            continue
        if level == "protein":
            report[level] = {"entries": entries, "accessions": len(accessions),
                             "groups": None if xml else len(group_ids),
                             "qvalue_sources": sorted(sources)}
        else:
            report[level] = peptide_metrics[level].result()
        report[level]["unavailable_score"] = unavailable[level]
    return report


def human_report(report, color, width, unicode=True):
    """Render the same numbers side by side or stacked to fit the terminal."""
    cyan, gold, bold, muted = "1;36", "1;33", "1", "2"
    if os.environ.get("COLORTERM", "").lower() in ("truecolor", "24bit"):
        cyan, gold = "1;38;2;82;196;192", "1;38;2;225;158;60"

    def paint(value, style):
        return f"\x1b[{style}m{value}\x1b[0m" if color else str(value)

    rule, dot, le, dash = ("─", " · ", "≤", "—") if unicode else ("-", " | ", "<=", "-")
    width = max(1, min(width, 78))
    if width >= len("PERCOLATOR  DDA search summary"):
        lines = [paint("PERCOLATOR", cyan) + "  " + paint("DDA search summary", bold)]
    else:
        lines = [paint(line, cyan) for line in textwrap.wrap("PERCOLATOR", width)]
        lines.extend(paint(line, bold) for line in textwrap.wrap("DDA search summary", width))
    lines.append(paint(rule * width, muted))
    names = {"psm": "PSM", "peptide": "Peptide", "protein": "Protein"}
    filters = []
    for level, criterion in report["filters"].items():
        if report[level] is not None:
            score = "PEP" if criterion["score"] == "pep" else "q"
            filters.append(f"{names[level]} {score} {le} {criterion['cutoff']}")
    lines.extend(textwrap.wrap(dot.join(filters), width=width))

    def percent(value, n):
        return f"{value:,} ({100 * value / n:.1f}%)" if n else "0"

    def quality(data):
        n = data["count"]
        med = data["median_length"]
        result = [
            ("Accepted IDs", f"{n:,}"),
            ("Distinct bare sequences", f"{data['distinct_sequences']:,}"),
            ("Median length (aa)", f"{med:g}" if med is not None else dash),
            ("Explicitly modified", percent(data["modified"], n)),
            ("Multi-protein / mapped",
             f"{data['multiple_mappings']:,}/{data['mapped']:,} "
             f"({100 * data['multiple_mappings'] / data['mapped']:.1f}%)" if data["mapped"] else dash),
        ]
        m = data["missed_cleavages"]
        if m is not None:
            hist = m["histogram"]
            bins = (hist.get(0, 0), hist.get(1, 0), sum(v for k, v in hist.items() if k >= 2))
            result.extend([
                ("With missed cleavage", percent(m["with_missed"], n)),
                ("Total missed sites", f"{m['total']:,}"),
                ("Mean missed sites / ID", f"{m['mean']:.2f}" if n else dash),
                ("IDs with 0 / 1 / 2+ sites", " / ".join(f"{v:,}" for v in bins)),
            ])
        return result

    columns = [(title, quality(report[k])) for k, title in (("psm", "PSMs"), ("peptide", "Peptides"))
               if report[k] is not None]
    lines.append("")
    if columns:
        label_width = max(len(label) for label, _ in columns[0][1])
        sizes = [max([len(title)] + [len(v) for _, v in rows]) for title, rows in columns]
        enzyme = report["enzyme"].capitalize() + " digestion"
        if width >= label_width + sum(sizes) + 2 * len(columns):
            lines.append(paint("Target results".ljust(label_width), cyan) + "".join(
                "  " + paint(title.rjust(size), cyan) for (title, _), size in zip(columns, sizes)))
            for index, (label, _) in enumerate(columns[0][1]):
                if label == "With missed cleavage":
                    lines.extend(["", paint(enzyme, cyan)])
                values = [rows[index][1].rjust(size) for (_, rows), size in zip(columns, sizes)]
                style = gold if index == 0 else bold
                lines.append(label.ljust(label_width) + "".join("  " + paint(v, style) for v in values))
        else:
            for title, rows in columns:
                lines.append(paint(title, cyan))
                for label, val in rows:
                    if label == "With missed cleavage":
                        lines.extend(paint(line, cyan) for line in textwrap.wrap(enzyme, width))
                    for line in textwrap.wrap(f"{label}  {val}", width=width, subsequent_indent="  "):
                        lines.append(paint(line, gold) if label == "Accepted IDs" else line)
        lines.append("")
    p = report["protein"]
    if p is not None:
        if p["groups"] is None:
            primary = f"{p['entries']:,} protein entries"
        else:
            primary = f"{p['groups']:,} protein groups"
        lines.extend(paint(line, gold) for line in textwrap.wrap(
            dot.join([primary, f"{p['accessions']:,} distinct accessions"]), width=width))
        if report["filters"]["protein"]["score"] == "qvalue" and p["qvalue_sources"]:
            source = " / ".join(p["qvalue_sources"])
            lines.extend(textwrap.wrap(f"Protein q-values: {source}.", width=width))
    missing = [names[k] for k in LEVELS if report[k] is None]
    if missing:
        lines.extend(textwrap.wrap("No " + " or ".join(missing) + " results supplied.", width=width))
    for level in LEVELS:
        if report[level] and report[level]["unavailable_score"]:
            n = report[level]["unavailable_score"]
            lines.extend(textwrap.wrap(f"{names[level]} rows missing the selected score: {n:,}.", width))
    return "\n".join(lines)


def probability(text):
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError("expected a number between 0 and 1") from None
    if not 0 <= value <= 1:
        raise argparse.ArgumentTypeError("expected a finite number between 0 and 1")
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Summarize target identifications and digestion QC in native Percolator results.",
        epilog="Use one POUT XML file, or supply the target TSV for each available level. "
               "Each level uses its own inclusive cutoff (default q-value <= 0.01).")
    parser.add_argument("pout", nargs="?", metavar="POUT.xml", help="Percolator output XML (also .gz)")
    parser.add_argument("--xml", metavar="FILE", help="same as positional POUT.xml")
    for flag, level in (("psms", "PSM"), ("peptides", "peptide"), ("proteins", "protein")):
        parser.add_argument("--" + flag, metavar="FILE", help=f"native target {level} result TSV (also .gz)")
    for level in LEVELS:
        group = parser.add_mutually_exclusive_group()
        group.add_argument(f"--{level}-qvalue", type=probability, metavar="Q",
                           help=f"{level} q-value cutoff (default 0.01)")
        group.add_argument(f"--{level}-pep", type=probability, metavar="PEP",
                           help=f"filter {level} by posterior error probability")
    parser.add_argument("--enzyme", choices=ENZYMES, default="trypsin",
                        help="cleavage rule for sequence QC (default trypsin, none disables)")
    parser.add_argument("--protein-separator", default="\t", metavar="SEP",
                        help="Percolator --protein-name-separator used in PSM/peptide TSVs (default tab)")
    parser.add_argument("--format", choices=("text", "json"), default="text")
    parser.add_argument("--color", choices=("auto", "always", "never"), default="auto",
                        help="terminal colors (default auto, respects NO_COLOR)")
    args = parser.parse_args(argv)
    xml = args.xml or args.pout
    tables = {k: v for k, v in zip(LEVELS, (args.psms, args.peptides, args.proteins)) if v}
    if args.xml and args.pout or bool(xml) == bool(tables):
        parser.error("supply a single POUT XML file or one or more native target TSVs")
    if not args.protein_separator:
        parser.error("--protein-separator requires a nonempty string")
    try:
        report = summarize(args, xml, tables)
    except (OSError, ValueError, EOFError, LookupError, zlib.error) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    if args.format == "json":
        print(json.dumps(report, indent=2, allow_nan=False))
    else:
        color = args.color == "always" or (
            args.color == "auto" and sys.stdout.isatty()
            and "NO_COLOR" not in os.environ and os.environ.get("TERM") != "dumb")
        try:
            "─·≤—".encode(sys.stdout.encoding or "ascii")
            unicode_ok = True
        except UnicodeEncodeError:
            unicode_ok = False
        print(human_report(report, color, shutil.get_terminal_size().columns, unicode_ok))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BrokenPipeError:
        sys.exit(0)
