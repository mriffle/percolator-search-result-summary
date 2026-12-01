#!/usr/bin/env python3
"""Audit summaries from the example workflow against Percolator and Comet.

Run from any directory after scripts/run_example.py. Pass one or more work/rel-*
directories. This script invokes the production CLI as a subprocess and uses
only native target records, the Comet PIN and the standard library as its oracle.
It is specific to this project's tryptic Comet search and its output filenames.
"""

import argparse
import csv
import json
import math
import re
import statistics
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
LEVELS = ("psm", "peptide", "protein")


class Feature(NamedTuple):
    core: str
    bare: str
    length: int
    missed: int
    accessions: tuple


class Hit(NamedTuple):
    q: Decimal
    pep: Decimal
    feature: Feature
    mappings: int
    psm_id: str = ""
    xml_masses: tuple = ()


class Protein(NamedTuple):
    q: Decimal
    pep: Decimal
    group: str
    accessions: str
    q_source: str
    peptides: tuple = ()


class Precursor(NamedTuple):
    charge: int
    masses: tuple


def read_pin(path):
    """Keep target rows only. Read digestion and length directly from Comet."""
    by_id = {}
    by_core = {}
    precursors = {}
    with path.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["Label"] != "1":
                continue
            core = row["Peptide"][2:-2]
            # Comet writes numeric variable-mass annotations in brackets.
            bare = re.sub(r"[nc]?\[[^]]+\]", "", core)
            proteins = tuple(filter(None, [row["Proteins"]] + (row.get(None) or [])))
            feature = Feature(core, bare, int(row["PepLen"]), int(row["enzInt"]), proteins)
            if len(bare) != feature.length or row["SpecId"] in by_id:
                raise ValueError(f"Unexpected Comet PIN sequence or ID at {row['SpecId']}")
            by_id[row["SpecId"]] = feature
            charge, = [int(key[6:]) for key in row
                       if key and key.startswith("Charge") and row[key] == "1"]
            if int(row["SpecId"].rsplit("_", 2)[1]) != charge:
                raise ValueError(f"Comet charge and identifier disagree for {row['SpecId']}")
            precursors[row["SpecId"]] = Precursor(charge, (Decimal(row["ExpMass"]), Decimal(row["CalcMass"])))
            if core in by_core and feature != by_core[core]:
                raise ValueError(f"Comet feature ambiguity for {core}")
            by_core[core] = feature
    return by_id, by_core, precursors


def read_tsv(folder, by_id):
    tables = {}
    for level in LEVELS:
        hits = []
        with (folder / f"target.{level}s.tsv").open() as source:
            for row in csv.DictReader(source, delimiter="\t"):
                q = Decimal(row["q-value"])
                pep = Decimal(row["posterior_error_prob"])
                if level == "protein":
                    hits.append(Protein(q, pep, row["ProteinGroupId"], row["ProteinId"], "empirical",
                                        tuple(row["peptideIds"].split())))
                else:
                    feature = by_id[row["PSMId"]]
                    if row["peptide"][2:-2] != feature.core:
                        raise ValueError(f"Comet/Percolator sequence mismatch for {row['PSMId']}")
                    proteins = tuple(filter(None, [row["proteinIds"]] + (row.get(None) or [])))
                    ref = feature.accessions
                    if folder.name == "rel-3-06":
                        # Upstream's 3.6.0 TSV writer starts at index one and
                        # repeats that accession. Its XML writer is unaffected.
                        ref = ref[1:2] + ref[1:]
                    if proteins != ref:
                        raise ValueError(f"Comet/Percolator protein mismatch for {row['PSMId']}")
                    hits.append(Hit(q, pep, feature, len(set(ref)), row["PSMId"]))
        tables[level] = hits
    return tables


def read_xml(path, by_id, by_core, precursors):
    """Load each native record and join to the upstream Comet target features."""
    tables = {level: [] for level in LEVELS}
    events = ET.iterparse(path, events=("start", "end"))
    _, root = next(events)
    ns = root.tag.split("}")[0] + "}"
    for event, entry in events:
        level = entry.tag[len(ns):]
        if event != "end" or level not in tables:
            continue
        if entry.get(ns + "decoy", "false") in ("false", "0"):
            pep = Decimal(entry.findtext(ns + "pep"))
            q = Decimal(entry.findtext(ns + "q_value_emp") or entry.findtext(ns + "q_value"))
            if level == "protein":
                source = "empirical" if entry.find(ns + "q_value_emp") is not None else "estimated"
                tables[level].append(Protein(q, pep, "", entry.attrib[ns + "protein_id"], source))
            elif level == "psm":
                psm_id = entry.attrib[ns + "psm_id"]
                feature = by_id[psm_id]
                if feature.core != entry.find(ns + "peptide_seq").attrib["seq"]:
                    raise ValueError("Unexpected XML/Comet peptide sequence")
                masses = tuple(Decimal(entry.findtext(ns + tag)) for tag in ("exp_mass", "calc_mass"))
                # POUT writes observed and calculated mass with four and three
                # decimals. Compare each component with its independent PIN value.
                obs, calc = precursors[psm_id].masses
                if abs(obs - masses[0]) > Decimal(".000051") or abs(calc - masses[1]) > Decimal(".000501"):
                    raise ValueError(f"Comet/XML mass mismatch for {psm_id}")
                tables[level].append(Hit(q, pep, feature, len(set(feature.accessions)), psm_id, masses))
            else:
                feature = by_core[entry.attrib[ns + "peptide_id"]]
                tables[level].append(Hit(q, pep, feature, len(set(feature.accessions))))
            if level != "protein":
                proteins = tuple(p.text for p in entry.findall(ns + "protein_id") if p.text)
                if proteins != tables[level][-1].feature.accessions:
                    raise ValueError("Comet/XML protein mapping mismatch")
        entry.clear()
    return tables


def reference(rows, protein=False, xml=False):
    """Use upstream PIN feature values as the reference for every sequence QC."""
    if protein:
        members = {accession.strip() for r in rows for accession in r.accessions.split(",")}
        return {
            "entries": len(rows),
            "accessions": len(members),
            "groups": None if xml else len({r.group for r in rows}),
        }
    hist = Counter(r.feature.missed for r in rows)
    total = sum(count * missed for missed, count in hist.items())
    n = len(rows)
    with_missed = n - hist[0]
    return {
        "count": n,
        "modified": sum(r.feature.core != r.feature.bare for r in rows),
        "median_length": statistics.median(r.feature.length for r in rows) if rows else None,
        "distinct_sequences": len({r.feature.bare for r in rows}),
        "mapped": sum(r.mappings > 0 for r in rows),
        "multiple_mappings": sum(r.mappings > 1 for r in rows),
        "missed_cleavages": {
            "total": total,
            "with_missed": with_missed,
            "fraction": with_missed / n if n else None,
            "mean": total / n if n else None,
            "histogram": {str(k): v for k, v in sorted(hist.items())},
        },
    }


def peptide_support(proteins, peptide_hits):
    """Match each group's inference evidence to scored peptide forms, then collapse bare sequences."""
    if not proteins:
        return None
    forms = {r.feature.core: r.feature.bare for r in peptide_hits}
    support = defaultdict(set)
    for protein in proteins:
        support[protein.group].update(forms[p] for p in protein.peptides if p in forms)
    counts = Counter(map(len, support.values()))
    return {"total_groups": len(support), "groups_with_zero": counts[0],
            "groups_with_one": counts[1], "fraction": counts[1] / len(support)}


def precursor_metrics(rows, precursors, pin_join, infer_ids, offsets):
    """Independent decimal mass calculation and charge counts for the example PIN and POUT."""
    charges = Counter()
    isotope_counts = Counter()
    errors = []
    spacing = Decimal("1.003354835")
    for row in rows:
        info = precursors[row.psm_id]
        if pin_join or infer_ids:
            charges[str(info.charge)] += 1
        masses = info.masses if pin_join else row.xml_masses
        if masses:
            exp, calc = masses
            # These audit configurations have contiguous allowed isotope offsets.
            # Round the observed mass excess in isotope units, then bound it.
            shift = max(offsets[0], min(offsets[-1], round((exp - calc) / spacing)))
            isotope_counts[str(shift)] += 1
            errors.append((exp - (calc + shift * spacing)) / calc * Decimal("1e6"))
    charge = None
    if charges:
        charge = {"count": sum(charges.values()), "histogram": dict(charges),
                  "inferred_from_id": 0 if pin_join else sum(charges.values())}
    mass = None
    if errors:
        absolute = sorted(map(abs, errors))
        mass = {"count": len(errors), "isotope_offsets": list(offsets),
                "offset_histogram": dict(isotope_counts),
                "median_signed_ppm": float(statistics.median(errors)),
                "median_absolute_ppm": float(statistics.median(absolute)),
                "p95_absolute_ppm": float(absolute[(95 * len(absolute) - 1) // 100])}
    return {"charge_distribution": charge, "mass_accuracy": mass}


def compare(expected, actual, path):
    """Allow additional report metadata; require exact reference metric values."""
    if isinstance(expected, dict):
        for key, value in expected.items():
            compare(value, actual[key], f"{path}.{key}")
        if path.endswith("histogram") and expected.keys() != actual.keys():
            raise ValueError(f"{path}: unexpected histogram bins {actual}")
    elif path.endswith("_ppm"):
        # Decimal and binary float arithmetic can differ at sub-nano-ppm scale.
        if not math.isclose(expected, actual, rel_tol=1e-10, abs_tol=1e-9):
            raise ValueError(f"{path}: expected {expected!r} but CLI reported {actual!r}")
    elif expected != actual:
        raise ValueError(f"{path}: expected {expected!r} but CLI reported {actual!r}")


def verify(folder, by_id, by_core, pin, precursors):
    """Audit default 1% q, level-specific PEPs, and mixed PEP/q configurations."""
    xml_path = folder / "result.xml"
    # The workflow uses an XML-capable upstream build for every tag through 3.8.1.
    version = tuple(int(v) for v in folder.name.split("-")[1:])
    for fmt in (("tsv", "xml") if version < (3, 9) else ("tsv",)):
        if fmt == "xml":
            tables = read_xml(xml_path, by_id, by_core, precursors)
            args = ["--xml", str(xml_path)]
        else:
            tables = read_tsv(folder, by_id)
            args = [part for level in LEVELS
                    for part in ("--" + level + "s", str(folder / f"target.{level}s.tsv"))]
        configs = (
            ("q01", ("q", ".01"), ("q", ".01"), ("q", ".01")),
            ("pep", ("pep", ".01"), ("pep", ".02"), ("pep", ".03")),
            ("mixed", ("pep", ".005"), ("q", ".02"), ("pep", ".015")),
        )
        for name, *cuts in configs:
            command = [sys.executable, str(ROOT / "percolator_summary.py"), "--format", "json", *args]
            # Exercise both native-only and PIN-augmented reports for each format.
            pin_join = (name == "q01" and fmt == "tsv") or (name == "pep" and fmt == "xml")
            infer_ids = name != "mixed"
            offsets = (0, 1, 2) if name != "mixed" else (0, 1)
            if pin_join:
                command += ["--pin", str(pin)]
            if not infer_ids:
                command += ["--no-comet-ids", "--isotope-offsets=0,1"]
            for level, (field, cut) in zip(LEVELS, cuts):
                if name != "q01":  # Exercise defaults through the public CLI.
                    command += [f"--{level}-{'qvalue' if field == 'q' else 'pep'}", cut]
            output = json.loads(subprocess.check_output(command, text=True))
            expected = {}
            accepted = {}
            for level, (field, cut) in zip(LEVELS, cuts):
                threshold = Decimal(cut)
                rows = [r for r in tables[level] if getattr(r, field) <= threshold]
                accepted[level] = rows
                expected[level] = reference(rows, level == "protein", fmt == "xml")
                expected[level]["unavailable_score"] = 0
                if level == "protein":
                    expected[level]["qvalue_sources"] = sorted({r.q_source for r in tables[level]})
            expected["protein"]["single_peptide_support"] = (
                None if fmt == "xml" else peptide_support(accepted["protein"], accepted["peptide"]))
            expected["psm"].update(precursor_metrics(accepted["psm"], precursors, pin_join, infer_ids, offsets))
            if pin_join:
                expected["psm"]["pin_matched"] = len(accepted["psm"])
            compare(expected, output, f"{folder.name}/{fmt}/{name}")
            print(folder.name, fmt, name, expected["psm"]["count"], expected["peptide"]["count"],
                  expected["protein"]["entries"], expected["protein"]["groups"], sep="\t", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+", help="one or more versioned result directories")
    parser.add_argument("--pin", type=Path, default=ROOT / "work/comet/example.pin")
    args = parser.parse_args()
    by_id, by_core, precursors = read_pin(args.pin)
    print("version\tformat\tcutoffs\tpsms\tpeptides\tprotein_entries\tprotein_groups", flush=True)
    for folder in args.runs:
        verify(folder, by_id, by_core, args.pin, precursors)


if __name__ == "__main__":
    main()
