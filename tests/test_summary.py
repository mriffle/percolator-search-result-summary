"""CLI regression tests with hand-counted target records and digestion sites."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import percolator_summary as summary
from tests.test_readers import POUT


ROOT = Path(__file__).resolve().parents[1]
HEADER = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n"


class BackboneTests(unittest.TestCase):
    def test_common_annotations_and_flanks(self):
        cases = {
            "K.AKR.R": ("AKR", False),
            "-.K.A": ("K", False),
            "AKPm[15]R": None,  # lowercase residues are ambiguous
            "R.AKM[Oxidation (M)]R.K": ("AKMR", True),
            "n[Acetyl]AM[UNIMOD:35]Rc[17.0]": ("AMR", True),
            "[+42.0106]-PEPTIDE-[Amidated]": ("PEPTIDE", True),
            "PEM+15.9949CK": ("PEMCK", True),
            "PEPC-17.5K": ("PEPCK", True),
            "M(UniMod:35)AK": ("MAK", True),
            "M+1.59949e+01K": ("MK", True),
            "M+1.59949E+01K": None,
            "M[+1.59949E+01]K": ("MK", True),
            "K.PEPTIDEc[Amidated]K.R": None,
            "CK[15]-TT": None,
            "C[]R": None,
            "R.PEPTIDE[+1.05].-": ("PEPTIDE", True),
            "AK[UNIMOD:1": None,
            "R.K.A.B": None,
            "": None,
        }
        for seq, expected in cases.items():
            with self.subTest(seq=seq):
                if expected is None:
                    with self.assertRaises(ValueError):
                        summary.peptide_backbone(seq)
                else:
                    self.assertEqual(expected, summary.peptide_backbone(seq))

    def test_internal_bonds(self):
        for enzyme, expected in [("trypsin", 2), ("trypsin/p", 4), ("lys-c", 1), ("arg-c", 1)]:
            with self.subTest(enzyme=enzyme):
                self.assertEqual(len(summary.ENZYMES[enzyme].findall("KRKPARPR")), expected)

    def test_exact_median(self):
        self.assertIsNone(summary.median_length({}))
        self.assertEqual(summary.median_length({3: 2, 7: 2}), 5)
        self.assertEqual(summary.median_length({4: 2, 7: 3}), 7)


class CliTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        folder = Path(temp.name)
        self.psm = folder / "psms.tsv"
        self.psm.write_text(HEADER +
            "a\t1\t0.01\t0.2\t-.AKRPQK.A\tP1\tP2\n"
            "b\t2\t0.001\t0.001\tK.AK[1.2]RPQK.-\tP1\n"
            "c\t3\t0.011\t0.01\tP.ARRK.R\tP4\n"
            "d\t4\tnan\t0.02\tR.GG.K\tP2\n")
        self.peptide = folder / "peptides.tsv.gz"
        with gzip.open(self.peptide, "wt") as out:
            out.write(HEADER +
                "b\t1\t0.2\t0\tA.AK[1.2]RPQK.-\tP1\n"
                "c\t3\t0.01\t0.1\tP.ARRK.R\tP4\n")
        self.protein = folder / "proteins.tsv"
        self.protein.write_text("ProteinId\tProteinGroupId\tq-value\tposterior_error_prob\n"
                                "P1,P2\t2\t0.01\t0.1\n"
                                "P3\t2\t0.01\t0.1\n"
                                "P4\t4\t0.02\t0.01\n")
        self.tables = ["--psms", self.psm, "--peptides", self.peptide, "--proteins", self.protein]

    def invoke(self, *args, env=None):
        return subprocess.run([sys.executable, str(ROOT / "percolator_summary.py"), *args],
                              capture_output=True, text=True, env=env)

    def report(self, *args):
        proc = self.invoke(*args, "--format", "json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return json.loads(proc.stdout)

    def test_default_confidence_and_digest(self):
        r = self.report(*self.tables)
        self.assertEqual(r["psm"]["count"], 2)
        self.assertEqual(r["psm"]["unavailable_score"], 1)
        self.assertEqual(r["psm"]["distinct_sequences"], 1)
        self.assertEqual(r["psm"]["modified"], 1)
        self.assertEqual(r["psm"]["mapped"], 2)
        self.assertEqual(r["psm"]["multiple_mappings"], 1)
        self.assertEqual(r["psm"]["median_length"], 6)
        self.assertEqual(r["psm"]["missed_cleavages"], {
            "with_missed": 2, "fraction": 1.0, "total": 2, "mean": 1.0, "histogram": {"1": 2}})
        self.assertEqual(r["peptide"]["count"], 1)
        self.assertEqual(r["peptide"]["missed_cleavages"]["total"], 2)
        self.assertEqual(r["protein"]["groups"], 1)
        self.assertEqual(r["protein"]["entries"], 2)
        self.assertEqual(r["protein"]["accessions"], 3)

    def test_separate_scores_and_rules(self):
        r = self.report(*self.tables, "--psm-pep", ".01", "--peptide-pep", "0", "--protein-pep",
                        ".01", "--enzyme", "trypsin/p")
        self.assertEqual(r["psm"]["missed_cleavages"]["total"], 4)
        self.assertEqual(r["peptide"]["modified"], 1)
        self.assertEqual(r["protein"]["accessions"], 1)
        self.assertEqual(r["psm"]["unavailable_score"], 0)

    def test_xml_confidence_and_group_availability(self):
        xml = self.psm.with_name("results.pout.xml")
        xml.write_text(POUT)
        r = self.report(xml)
        self.assertEqual(r["psm"]["count"], 1)
        self.assertEqual(r["peptide"]["count"], 1)
        self.assertEqual(r["protein"]["entries"], 1)
        self.assertEqual(r["protein"]["accessions"], 2)
        self.assertIsNone(r["protein"]["groups"])
        r = self.report("--xml", xml, "--psm-pep", "1", "--protein-pep", "0.1")
        self.assertEqual(r["psm"]["count"], 0)
        self.assertEqual(r["protein"]["unavailable_score"], 1)

    def test_incomplete_and_repeated_accession_mappings(self):
        self.psm.write_text(HEADER +
            "a\t0\t0\t0\tPEP\t\n"
            "b\t0\t0\t0\tPEP\tP1\tP1\n"
            "c\t0\t0\t0\tPEP\tP1\tP2\n")
        result = self.report("--psms", self.psm)["psm"]
        self.assertEqual((result["count"], result["mapped"], result["multiple_mappings"]),
                         (3, 2, 1))
        self.assertIn("1/2 (50.0%)", self.invoke("--psms", self.psm).stdout)

    def test_zero_vs_missing(self):
        r = self.report("--psms", self.psm, "--psm-qvalue", "0")
        self.assertIsNone(r["peptide"])
        self.assertIsNone(r["protein"])
        self.assertIsNone(r["psm"]["median_length"])
        self.assertIsNone(r["psm"]["missed_cleavages"]["fraction"])
        self.assertEqual(r["psm"]["missed_cleavages"]["histogram"], {})
        self.assertIsNone(self.report("--psms", self.psm, "--enzyme", "none")["psm"]["missed_cleavages"])

    def test_terminal_output(self):
        plain = self.invoke(*self.tables)
        self.assertEqual(plain.returncode, 0)
        self.assertIn("2 (100.0%)", plain.stdout)
        self.assertNotIn("\x1b", plain.stdout)
        force = self.invoke(*self.tables, "--color", "always")
        self.assertIn("\x1b[", force.stdout)
        for width in (20, 24, 36):
            env = dict(os.environ, COLUMNS=str(width), PYTHONIOENCODING="ascii", NO_COLOR="1")
            narrow = self.invoke(*self.tables, env=env)
            self.assertEqual(narrow.returncode, 0, narrow.stderr)
            self.assertLessEqual(max(map(len, narrow.stdout.splitlines())), width)
            self.assertIn("PSM q <= 0.01", narrow.stdout)
            self.assertIn("With missed cleavage", narrow.stdout)

    def test_optional_qc_in_terminal_output(self):
        self.psm.write_text(HEADER.rstrip() + "\tExpMass\tCalcMass\n"
                            "run_100_2_1\t1\t0\t0\tPEPTIDE\tP1\t1002.006710\t1000\n"
                            "run_101_3_1\t1\t0\t0\tPEPTIDE\tP1\t0\t0\n")
        self.protein.write_text("ProteinId\tProteinGroupId\tq-value\tposterior_error_prob\tpeptideIds\n"
                               "P1\t1\t0\t0\tARRK\nP2\t2\t0\t0\tPEPTIDE\n")
        result = self.invoke(*self.tables)
        self.assertEqual(result.returncode, 0, result.stderr)
        for phrase in ("2+ 50.0%", "3+ 50.0%", "2 inferred from Comet-style IDs",
                       "1/1 PSMs shifted", "1/2 PSMs", "abs. P95 0.00",
                       "Groups with one accepted peptide  1/2 (50.0%)",
                       "Groups with no accepted peptide  1"):
            self.assertIn(phrase, result.stdout)
        narrow = self.invoke(*self.tables, env=dict(os.environ, COLUMNS="24", PYTHONIOENCODING="ascii"))
        self.assertEqual(narrow.returncode, 0, narrow.stderr)
        self.assertLessEqual(max(map(len, narrow.stdout.splitlines())), 24)

    def test_unreadable_compressed_or_encoded_input(self):
        folder = self.psm.parent
        bad_xml = folder / "bad.xml"
        bad_xml.write_text('<?xml version="1.0" encoding="no-such-encoding"?><percolator_output/>')
        bad_gzip = folder / "corrupt.xml.gz"
        bad_gzip.write_bytes(bytes.fromhex("1f8b08000000000000ff") + b"\xff" * 20)
        for path in (bad_xml, bad_gzip):
            p = self.invoke("--xml", path)
            self.assertEqual(p.returncode, 2, p.stderr)
            self.assertNotIn("Traceback", p.stderr)

    def test_user_errors(self):
        for args in ([], ["--psms", self.psm, "--psm-qvalue", "NaN"],
                     ["--psms", self.psm, "--peptide-pep", "1.001"], ["--psms", "missing"],
                     ["--psms", self.psm, "--psm-qvalue", "0.01", "--psm-pep", "0.02"],
                     ["--xml", self.psm, "--psms", self.psm], ["--xml", self.psm]):
            with self.subTest(args=args):
                p = self.invoke(*args)
                self.assertEqual(p.returncode, 2)
                self.assertFalse(p.stdout)
                self.assertNotIn("Traceback", p.stderr)

    def test_same_file_at_two_confidence_levels(self):
        alias = self.psm.with_name("alias.tsv")
        os.link(self.psm, alias)
        proc = self.invoke("--psms", self.psm, "--peptides", alias)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("distinct result files", proc.stderr)


if __name__ == "__main__":
    unittest.main()
