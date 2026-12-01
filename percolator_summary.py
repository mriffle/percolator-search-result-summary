#!/usr/bin/env python3
"""Summarize native Percolator DDA results. Run with --help for input options."""

import argparse
import gzip
import json
import math
import os
import re
import shutil
import statistics
import sys
import textwrap
import xml.etree.ElementTree as ET
import zlib
from collections import Counter, namedtuple
from pathlib import Path


Precursor = namedtuple("Precursor", "charge masses", defaults=(None, None))
Record = namedtuple("Record", "level identifier sequence qvalue pep proteins qvalue_source "
                    "mapped_peptides precursor", defaults=(None, Precursor()))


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


def _optional_number(text):
    if text is None or text.strip().lower() in ("", "na", "n/a"):
        return None
    value = float(text)
    return value if math.isfinite(value) else None


def _mass_pair(observed, calculated):
    # Percolator can serialize zero for a missing mass. Never mix a mass
    # from one source with a partner from another source or precision.
    observed = _optional_number(observed)
    calculated = _optional_number(calculated)
    if observed and calculated and min(observed, calculated) > 0:
        return observed, calculated
    return None


def _positive_charge(text):
    value = _optional_number(text)
    if value and value > 0:
        if not value.is_integer():
            raise ValueError(f"invalid precursor charge {text!r}")
        return int(value)
    return None


class PrecursorColumns:
    """Recognize explicit charge and mass measurements by tabular column name."""

    def __init__(self, header):
        # Accept ExpMass and exp_mass but never interpret an m/z as a mass.
        names = {key.lower().replace("_", ""): i for i, key in enumerate(header)}
        self.charge = names.get("charge")
        self.exp = names.get("expmass")
        self.calc = names.get("calcmass")
        self.indicators = [(int(key[6:]), i) for key, i in names.items()
                           if re.fullmatch(r"charge[1-9][0-9]*", key)]

    def read(self, fields):
        charge = _positive_charge(fields[self.charge]) if self.charge is not None else None
        if self.indicators:
            active = []
            for state, i in self.indicators:
                value = _optional_number(fields[i])
                if value == 1:
                    active.append(state)
                elif value not in (0, None):
                    raise ValueError(f"Charge{state} indicator must be zero or one")
            if len(active) > 1 or (active and charge and charge != active[0]):
                raise ValueError("conflicting precursor charge indicators")
            if active:
                charge = active[0]
        masses = None
        if self.exp is not None and self.calc is not None:
            masses = _mass_pair(fields[self.exp], fields[self.calc])
        return Precursor(charge, masses)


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
    precursor = Precursor()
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
            precursor = Precursor(_positive_charge(node.findtext(namespace + "charge")),
                                  _mass_pair(node.findtext(namespace + "exp_mass"),
                                             node.findtext(namespace + "calc_mass")))
            peptide = node.find(namespace + "peptide_seq")
            sequence = _native_id(peptide.get("seq") if peptide is not None else None, "peptide_seq/@seq")
        else:
            sequence = identifier
    qvalue = _probability(node.findtext(namespace + q_field), "q-value")
    return Record(level, identifier, sequence, qvalue, pep, proteins, q_source, precursor=precursor)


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
        precursor_columns = PrecursorColumns(header) if level == "psm" else None
        protein_column = index.get("proteinIds")
        for line_number, line in enumerate(source, start=2):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            mapped_peptides = None
            try:
                if level == "protein":
                    if len(fields) != len(header):
                        raise ValueError("protein row has wrong number of columns")
                    identifier = _native_id(fields[index["ProteinGroupId"]], "ProteinGroupId")
                    protein_ids = _native_id(fields[index["ProteinId"]], "ProteinId")
                    proteins = _accessions([protein_ids], ",")
                    sequence = ""
                    if "peptideIds" in index:
                        mapped_peptides = _protein_peptide_ids(fields[index["peptideIds"]])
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
                precursor = precursor_columns.read(fields) if precursor_columns else Precursor()
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: {exc}") from exc
            record = Record(level, identifier, sequence, qvalue, pep, proteins,
                            "empirical" if level == "protein" else None,
                            mapped_peptides=mapped_peptides, precursor=precursor)
            consume(record)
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


def _protein_peptide_ids(value):
    """Read space-separated native peptideIds, keeping spaces inside modifications."""
    forms = []
    closing = []
    start = 0
    for i, ch in enumerate(value):
        if ch in BRACKETS:
            closing.append(BRACKETS[ch])
        elif ch in "])}":
            if not closing or closing.pop() != ch:
                return None
        elif ch.isspace() and not closing:
            if start < i:
                forms.append(value[start:i])
            start = i + 1
    if closing:
        return None
    if start < len(value):
        forms.append(value[start:])
    return tuple(forms) if forms else None


def peptide_form(sequence):
    """Retain modification identity while removing paired protein flanks."""
    sequence = sequence.strip()
    match = FLANKS.fullmatch(sequence)
    return match[2] if match else sequence


def peptide_backbone(sequence):
    """Remove paired flanks and explicit modifications, preserving residue order.

    A decimal point in a mass is part of the annotation. Nested brackets in
    names such as M[Oxidation (M)] must never contribute amino acid letters.
    Lowercase n/c before a bracket are terminal markers used by search engines.
    """
    sequence = peptide_form(sequence)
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
        return sequence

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


ISOTOPE_SPACING = 1.003354835  # 13C - 12C, Da
COMET_ID = re.compile(r".+_[1-9][0-9]*_([1-9][0-9]*)_[1-9][0-9]*")


class PrecursorMetrics:
    """Summarize accepted PSMs, optionally joining their search-engine PIN."""

    def __init__(self, pin, offsets, infer_charge):
        self.pin = pin
        self.pending = {}
        self.offsets = offsets
        self.infer_charge = infer_charge
        self.charges = Counter()
        self.inferred = Counter()
        self.errors = []
        self.isotopes = Counter()

    def add(self, record):
        if self.pin:
            if record.identifier in self.pending:
                raise ValueError(f"ambiguous PIN join: duplicate accepted PSM ID {record.identifier!r}")
            self.pending[record.identifier] = (record.sequence, record.precursor)
        else:
            self.measure(record.identifier, record.precursor)

    def measure(self, identifier, precursor):
        charge, masses = precursor
        if charge:
            self.charges[charge] += 1
        if self.infer_charge:
            match = COMET_ID.fullmatch(identifier)
            if not match or (charge and charge != int(match[1])):
                self.infer_charge = False
            elif not charge:
                self.inferred[int(match[1])] += 1
        if masses:
            observed, calculated = masses
            delta = observed - calculated
            offset = min(self.offsets, key=lambda k: abs(delta - k * ISOTOPE_SPACING))
            ppm = (delta - offset * ISOTOPE_SPACING) / calculated * 1e6
            if not math.isfinite(ppm):
                raise ValueError(f"invalid precursor mass error for {identifier!r}")
            self.errors.append(ppm)
            self.isotopes[offset] += 1

    def join_pin(self):
        """Use an exact target ID join. Preserve native values for unmatched rows."""
        matched = set()
        with _open_result(self.pin, "rt") as source:
            header = source.readline().rstrip("\r\n").split("\t")
            names = {name.lower(): i for i, name in enumerate(header)}
            id_col = names.get("specid", names.get("psmid"))
            if id_col is None or "label" not in names:
                raise ValueError(f"{self.pin}: expected PIN SpecId or PSMId and Label columns")
            if len(names) != len(header):
                raise ValueError(f"{self.pin}: duplicate PIN column names")
            columns = PrecursorColumns(header)
            if (columns.charge is None and not columns.indicators
                    and (columns.exp is None or columns.calc is None)):
                raise ValueError(f"{self.pin}: no charge columns or ExpMass/CalcMass pair")
            for n, line in enumerate(source, 2):
                if not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                try:
                    identifier = fields[id_col].strip()
                    if identifier == "DefaultDirection" or int(fields[names["label"]]) != 1:
                        continue
                    if identifier in matched:
                        raise ValueError(f"duplicate target PIN ID {identifier!r}")
                    if identifier not in self.pending:
                        continue
                    sequence, native = self.pending.pop(identifier)
                    if "peptide" in names and peptide_form(sequence) != peptide_form(fields[names["peptide"]]):
                        raise ValueError(f"peptide mismatch for {identifier!r}")
                    prec = columns.read(fields)
                    if prec.charge and native.charge and prec.charge != native.charge:
                        raise ValueError(f"charge mismatch for {identifier!r}")
                    self.measure(identifier, Precursor(prec.charge or native.charge, prec.masses or native.masses))
                    matched.add(identifier)
                except (ValueError, IndexError) as exc:
                    raise ValueError(f"{self.pin}:{n}: {exc}") from exc
        if self.pending and not matched:
            raise ValueError(f"{self.pin}: no target PIN IDs match the accepted PSMs")
        for identifier, (_, precursor) in self.pending.items():
            self.measure(identifier, precursor)
        self.pending.clear()
        return len(matched)

    def result(self):
        result = {"charge_distribution": None, "mass_accuracy": None}
        if self.pin:
            result["pin_matched"] = self.join_pin()
        inferred = self.inferred if self.infer_charge else Counter()
        charges = self.charges + inferred
        if charges:
            result["charge_distribution"] = {
                "count": sum(charges.values()), "histogram": dict(sorted(charges.items())),
                "inferred_from_id": sum(inferred.values()),
            }
        if self.errors:
            absolute = sorted(abs(value) for value in self.errors)
            n = len(absolute)
            result["mass_accuracy"] = {
                "count": n, "median_signed_ppm": statistics.median(self.errors),
                "median_absolute_ppm": statistics.median(absolute),
                "p95_absolute_ppm": absolute[(95 * n + 99) // 100 - 1],
                "isotope_offsets": list(self.offsets),
                "offset_histogram": dict(sorted(self.isotopes.items())),
            }
        return result


def isotope_offsets(text):
    try:
        offsets = sorted({int(item) for item in text.split(",")})
        # Ensure every allowed integer corresponds to a finite mass shift.
        if not all(math.isfinite(i * ISOTOPE_SPACING) for i in offsets):
            raise ValueError
    except (ValueError, OverflowError):
        raise argparse.ArgumentTypeError("expected comma-separated integer isotope offsets") from None
    return offsets


def summarize(args, xml, tables):
    filters = {}
    for level in LEVELS:
        pep = getattr(args, level + "_pep")
        qvalue = getattr(args, level + "_qvalue")
        filters[level] = ({"score": "pep", "cutoff": pep} if pep is not None else
                          {"score": "qvalue", "cutoff": 0.01 if qvalue is None else qvalue})
    precursors = PrecursorMetrics(args.pin, args.isotope_offsets, not args.no_comet_ids)
    peptide_metrics = {k: PeptideMetrics(args.enzyme) for k in ("psm", "peptide")}
    # Protein TSV lists the peptide forms used for inference. Intersect those
    # links with passing native peptide IDs before merging modification states.
    measure_support = "protein" in tables and "peptide" in tables
    accepted_forms = {}
    group_sequences = {}
    accessions = set()
    sources = set()
    entries = 0
    unavailable = Counter()

    def consume(record):
        nonlocal entries, measure_support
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
                    support = group_sequences.setdefault(record.identifier, set())
                    if measure_support:
                        if record.mapped_peptides is None:
                            measure_support = False
                        else:
                            for mapped in record.mapped_peptides:
                                bare = accepted_forms.get(peptide_form(mapped))
                                if bare is not None:
                                    support.add(bare)
                accessions.update(record.proteins)
            else:
                bare = peptide_metrics[level].add(record)
                if level == "psm":
                    precursors.add(record)
                if level == "peptide" and measure_support:
                    accepted_forms[peptide_form(record.sequence)] = bare

    present = set()
    if xml:
        present = read_xml(xml, consume)
    else:
        # PSM and peptide tables have identical headers. Catch accidental
        # reuse of the same file, even via a symbolic link or hard link.
        seen = {}
        # Group support requires the accepted peptide forms before proteins.
        for level in LEVELS:
            if level not in tables:
                continue
            path = tables[level]
            stat = os.stat(path)
            identity = (stat.st_dev, stat.st_ino)
            if identity in seen:
                raise ValueError(f"{path}: {level} and {seen[identity]} require distinct result files")
            seen[identity] = level
            present.update(read_tsv(path, level, consume, protein_separator=args.protein_separator))
    if args.pin and "psm" not in present:
        raise ValueError("--pin requires PSM results")
    report = {"format": "xml" if xml else "tsv", "enzyme": args.enzyme, "filters": filters}
    for level in LEVELS:
        if level not in present:
            report[level] = None
            continue
        if level == "protein":
            total = len(group_sequences)
            single_peptide_support = None
            if measure_support and total:
                one = sum(len(seqs) == 1 for seqs in group_sequences.values())
                single_peptide_support = {
                    "groups_with_one": one,
                    "groups_with_zero": sum(not seqs for seqs in group_sequences.values()),
                    "total_groups": total,
                    "fraction": one / total,
                }
            report[level] = {"entries": entries, "accessions": len(accessions),
                             "groups": None if xml else total,
                             "single_peptide_support": single_peptide_support,
                             "qvalue_sources": sorted(sources)}
        else:
            report[level] = peptide_metrics[level].result()
            if level == "psm":
                report[level].update(precursors.result())
        report[level]["unavailable_score"] = unavailable[level]
    return report


def precursor_report_rows(psm, separator):
    """Format optional precursor metrics, including their measurement coverage."""
    if not psm:
        return []
    rows = []
    charge = psm["charge_distribution"]
    if charge:
        n = charge["count"]
        bins = (f"{z}+ {count / n:.1%}" for z, count in sorted(charge["histogram"].items()))
        rows.append("Charge  " + separator.join(bins))
        notes = []
        if charge["inferred_from_id"]:
            notes.append(f"{charge['inferred_from_id']:,} inferred from Comet-style IDs")
        if n < psm["count"]:
            notes.append(f"charge available for {n:,}/{psm['count']:,} PSMs")
        if notes:
            rows.append(separator.join(notes))
    mass = psm["mass_accuracy"]
    if mass:
        errors = (f"signed median {mass['median_signed_ppm']:+.2f}",
                  f"abs. median {mass['median_absolute_ppm']:.2f}",
                  f"abs. P95 {mass['p95_absolute_ppm']:.2f}")
        rows.append("Mass error (ppm)  " + separator.join(errors))
        shifted = sum(count for k, count in mass["offset_histogram"].items() if k != 0)
        offsets = ", ".join(f"{k:+d}" if k else "0" for k in mass["isotope_offsets"])
        detail = f"Isotope offsets considered {offsets} ({shifted:,}/{mass['count']:,} PSMs shifted)"
        if mass["count"] < psm["count"]:
            detail += separator + f"masses available for {mass['count']:,}/{psm['count']:,} PSMs"
        rows.append(detail)
    matched = psm.get("pin_matched")
    if matched is not None and matched < psm["count"]:
        rows.append(f"PIN matched {matched:,}/{psm['count']:,} accepted PSMs.")
    return rows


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
    precursor_rows = precursor_report_rows(report["psm"], dot)
    if precursor_rows:
        lines.append(paint("PSM precursors", cyan))
        for row in precursor_rows:
            lines.extend(textwrap.wrap(row, width))
        lines.append("")
    p = report["protein"]
    if p is not None:
        if p["groups"] is None:
            primary = f"{p['entries']:,} protein entries"
        else:
            primary = f"{p['groups']:,} protein groups"
        lines.extend(paint(line, gold) for line in textwrap.wrap(
            dot.join([primary, f"{p['accessions']:,} distinct accessions"]), width=width))
        support = p["single_peptide_support"]
        if support and support["total_groups"]:
            lines.extend(textwrap.wrap(
                f"Groups with one accepted peptide  {support['groups_with_one']:,}/"
                f"{support['total_groups']:,} ({support['fraction']:.1%})", width))
            if support["groups_with_zero"]:
                lines.extend(textwrap.wrap(
                    f"Groups with no accepted peptide  {support['groups_with_zero']:,}", width))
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
    parser.add_argument("--pin", metavar="FILE",
                        help="matching search-engine PIN for PSM charge and precursor masses (also .gz)")
    parser.add_argument("--isotope-offsets", type=isotope_offsets, default=[0, 1, 2], metavar="LIST",
                        help="allowed 13C isotope offsets for precursor mass error (default 0,1,2)")
    parser.add_argument("--no-comet-ids", action="store_true",
                        help="disable charge inference from Comet-style run_scan_charge_rank identifiers")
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
