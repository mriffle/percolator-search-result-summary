"""Native protein-group evidence, filtered independently at both levels."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from tests.test_readers import HEADER, POUT, PROTEIN_HEADER


ROOT = Path(__file__).resolve().parents[1]


class GroupSupportTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        self.peptides = folder / "target.peptides.tsv"
        self.proteins = folder / "target.proteins.tsv"
        self.peptides.write_text(HEADER + "\n"
            "a\t1\t.01\t.01\tR.SAME.-\tP1\n"
            "b\t1\t.01\t.01\tK.SAM[Oxidation (M)]E.R\tP1\n"
            "c\t1\t.02\t.01\tK.SAM[Other Mod]E.R\tP3\n"
            "d\t1\t.01\t.01\tK.OTHER.R\tP2\n"
            "e\t1\t.01\t.01\tK.THIRD.R\tP4\n")
        self.proteins.write_text(PROTEIN_HEADER + "\n"
            "P1\t1\t.01\t.01\tSAME SAM[Oxidation (M)]E\n"
            "P2\t2\t.01\t.01\tOTHER\n"
            "P4\t2\t.01\t.01\tTHIRD\n"
            "P3\t3\t.01\t.01\tSAM[Other Mod]E\n"
            "P5\t4\t.02\t.01\tTHIRD\n"
            "P6\t5\t.01\t.01\tSAM[Oxidation (M)]E\n")

    def report(self, *args):
        result = subprocess.run([sys.executable, str(ROOT / "percolator_summary.py"),
                                 "--format", "json", *args],
                                capture_output=True, text=True, check=True)
        return json.loads(result.stdout)["protein"]["single_peptide_support"]

    def both(self, *extra):
        return self.report("--peptides", self.peptides, "--proteins", self.proteins, *extra)

    def test_match_modified_forms_then_collapse_sequences_per_group(self):
        self.assertEqual(self.both(), {"groups_with_one": 2, "groups_with_zero": 1,
                                      "total_groups": 4, "fraction": 0.5})
        self.assertEqual(self.both("--peptide-pep", ".01", "--protein-pep", ".01"),
                         {"groups_with_one": 4, "groups_with_zero": 0,
                          "total_groups": 5, "fraction": .8})

    def test_no_passing_peptides_vs_no_passing_groups(self):
        self.assertEqual(self.both("--peptide-qvalue", "0"),
                         {"groups_with_one": 0, "groups_with_zero": 4,
                          "total_groups": 4, "fraction": 0.0})
        self.assertIsNone(self.both("--protein-qvalue", "0"))

    def test_missing_evidence(self):
        self.assertIsNone(self.report("--proteins", self.proteins))
        xml = self.proteins.parent / "results.xml"
        xml.write_text(POUT)
        self.assertIsNone(self.report("--xml", xml))
        with self.proteins.open("a") as output:
            output.write("P7\t6\t.01\t.01\t\n")
        self.assertIsNone(self.both())
        self.proteins.write_text("ProteinId\tProteinGroupId\tq-value\tposterior_error_prob\n"
                                 "P1\t1\t.01\t.01\n")
        self.assertIsNone(self.both())
