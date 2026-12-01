"""PSM precursor regression cases with hand-calculated isotope residuals."""

import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


CLI = Path(__file__).resolve().parents[1] / "percolator_summary.py"
HEADER = "PSMId\tq-value\tposterior_error_prob\tpeptide\tproteinIds"
STEP = 1.003354835


class PrecursorTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def psms(self, rows, header=HEADER):
        table = self.directory / "target.psms.tsv"
        table.write_text(header + "\n" + "\n".join(rows) + "\n")
        return ["--psms", str(table)]

    def invoke(self, *args):
        return subprocess.run([sys.executable, str(CLI), *args, "--format", "json"],
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

    def result(self, *args):
        p = self.invoke(*args)
        self.assertEqual(p.returncode, 0, p.stderr)
        return json.loads(p.stdout)["psm"]

    def test_infer_only_consistent_comet_ids_on_accepted_rows(self):
        rows = ["some_run_1_2_1\t0\t0\tPEP\tP1", "some_run_2_3_1\t0\t0\tPEP\tP1",
                "ambiguous_id\t0.2\t0.2\tPEP\tP1"]
        args = self.psms(rows)
        result = self.result(*args)
        self.assertEqual(result["charge_distribution"],
                         {"count": 2, "histogram": {"2": 1, "3": 1}, "inferred_from_id": 2})
        self.assertIsNone(result["mass_accuracy"])
        self.assertIsNone(self.result(*args, "--no-comet-ids")["charge_distribution"])
        args = self.psms(rows + ["random_23\t0\t0\tPEP\tP1"])
        self.assertIsNone(self.result(*args)["charge_distribution"])

    def test_explicit_charge_overrides_convention_and_ignores_inconsistent_inferences(self):
        args = self.psms(["run_1_2_1\t0\t0\tPEP\tP1\t",
                          "run_2_2_1\t0\t0\tPEP\tP1\tP2\t3"], HEADER + "\tcharge")
        self.assertEqual(self.result(*args)["charge_distribution"],
                         {"count": 1, "histogram": {"3": 1}, "inferred_from_id": 0})

    def test_xml_masses_filtering_offsets_and_coverage(self):
        xml = self.directory / "test.xml"
        parts = ['<percolator_output><psms>']
        for i, (observed, calc, q, decoy) in enumerate([
            (1000 + STEP + .001, 1000, "0.01", "false"),  # +1 ppm after one isotope
            (1000 + 2*STEP - .003, 1000, "0", "false"),  # -3 ppm after two
            (1000 - STEP + .002, 1000, "0", "false"),   # negative offset supported
            ("NaN", 1000, "0", "false"), (1000, 0, "0", "false"),
            (2000, 1000, "0.02", "false"), (2000, 1000, "0", "true")
        ]):
            parts.append(f'<psm psm_id="a{i}" decoy="{decoy}"><pep>0</pep><q_value>{q}</q_value>'
                         f'<exp_mass>{observed}</exp_mass><calc_mass>{calc}</calc_mass>'
                         '<peptide_seq seq="PEPTIDE"/></psm>')
        parts.append('</psms></percolator_output>')
        xml.write_text("".join(parts))
        data = self.result(str(xml), "--isotope-offsets=-1,0,1,2")
        self.assertEqual(data["count"], 5)
        mass = data["mass_accuracy"]
        self.assertEqual(mass["count"], 3)
        self.assertEqual(mass["offset_histogram"], {"-1": 1, "1": 1, "2": 1})
        self.assertAlmostEqual(mass["median_signed_ppm"], 1)
        self.assertAlmostEqual(mass["median_absolute_ppm"], 2)
        self.assertAlmostEqual(mass["p95_absolute_ppm"], 3)
        raw = self.result(str(xml), "--isotope-offsets=0")["mass_accuracy"]
        self.assertEqual(raw["offset_histogram"], {"0": 3})
        self.assertGreater(raw["median_absolute_ppm"], 1000)

    def test_pin_partial_join_sources_and_pairwise_fallback(self):
        args = self.psms(["run_1_3_1\t0\t0\tK.PEP[1]TIDE.R\tP1\t1001\t900",
                          "run_2_2_1\t0\t0\tPEP\tP2\t1000\t1000",
                          "run_3_2_1\t0\t0\tPEP\tP3\t1000.002\t1000"],
                         HEADER + "\tExpMass\tCalcMass")
        pin = self.directory / "example.pin.gz"
        with gzip.open(pin, "wt") as f:
            f.write("SpecId\tLabel\tCharge2\tCharge3\tExpMass\tCalcMass\tPeptide\n"
                    "DefaultDirection\t-\t0\t0\t0\t0\t-\n"
                    "run_1_3_1\t-1\t1\t0\t800\t900\tDECOY\n"
                    "run_1_3_1\t+1\t0\t1\t1000.001\t1000\t-.PEP[1]TIDE.P\n"
                    "run_2_2_1\t1\t1\t0\t1300\tNaN\tPEP\n")
        data = self.result(*args, "--pin", str(pin))
        self.assertEqual(data["pin_matched"], 2)
        self.assertEqual(data["charge_distribution"],
                         {"count": 3, "histogram": {"2": 2, "3": 1}, "inferred_from_id": 1})
        self.assertEqual(data["mass_accuracy"]["count"], 3)
        self.assertAlmostEqual(data["mass_accuracy"]["median_signed_ppm"], 1)
        self.assertAlmostEqual(data["mass_accuracy"]["p95_absolute_ppm"], 2)

    def test_p95_uses_nearest_rank(self):
        rows = [f"a{i}\t0\t0\tPEP\tP1\t{1000 + i / 1000:.3f}\t1000" for i in range(20)]
        mass = self.result(*self.psms(rows, HEADER+"\tExpMass\tCalcMass"))["mass_accuracy"]
        self.assertAlmostEqual(mass["p95_absolute_ppm"], 18)
        self.assertAlmostEqual(mass["median_signed_ppm"], 9.5)

    def test_pin_mismatch_duplicate_and_no_matching_targets(self):
        args = self.psms(["r\t0\t0\tPEP\tP1"])
        pin = self.directory / "example.pin"
        for rows, error in [
            ("r\t1\t2\tSEQ", "peptide mismatch"),
            ("r\t1\t2\tPEP\nr\t1\t2\tPEP", "duplicate target PIN ID"),
            ("r\t-1\t2\tPEP\nx\t1\t2\tPEP", "no target PIN IDs match"),
        ]:
            pin.write_text("SpecId\tLabel\tcharge\tPeptide\n" + rows)
            p = self.invoke(*args, "--pin", str(pin))
            self.assertEqual(p.returncode, 2)
            self.assertIn(error, p.stderr)
            self.assertFalse(p.stdout)
        p = self.invoke(*args, "--isotope-offsets=0,x")
        self.assertEqual(p.returncode, 2)
        self.assertIn("integer isotope offsets", p.stderr)


if __name__ == "__main__":
    unittest.main()
