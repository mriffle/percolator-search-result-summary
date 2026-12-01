"""Regression tests for the layouts emitted by native Percolator writers."""
import gzip
import tempfile
import unittest
from pathlib import Path

from percolator_summary import read_tsv, read_xml


HEADER = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds"
PROTEIN_HEADER = "ProteinId\tProteinGroupId\tq-value\tposterior_error_prob\tpeptideIds"
POUT = """<percolator_output xmlns="http://per-colator.com/percolator_out/15"
 xmlns:p="http://per-colator.com/percolator_out/15">
 <process_info><psms_qlevel>749</psms_qlevel></process_info>
 <psms>
  <psm p:psm_id="A1" p:decoy="false">
   <q_value>1e-2</q_value><pep>1.1</pep><peptide_seq n="K" c="R" seq="PEPT[+12.3]IDE"/>
   <protein_id>P1</protein_id><protein_id>P,A</protein_id>
  </psm>
  <psm p:psm_id="D" p:decoy="true"><q_value>0</q_value><pep>0</pep></psm>
 </psms>
 <peptides>
  <peptide p:peptide_id="PEPT[+12.3]IDE"><q_value>9.9999e-3</q_value><pep>0.2</pep>
   <protein_id>P1</protein_id><psm_ids><psm_id>A1</psm_id><psm_id>A2</psm_id></psm_ids>
  </peptide>
 </peptides>
 <proteins>
  <protein p:protein_id="P1,P2"><q_value>0.04</q_value><q_value_emp>0.01</q_value_emp>
    <pep>0.1</pep><peptide_seq seq="PEPTIDE"/></protein>
  <protein p:protein_id="P3"><q_value>0.02</q_value><pep>NaN</pep></protein>
 </proteins>
</percolator_output>"""


class NativeFormats(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)

    def write(self, name, data):
        path = self.directory / name
        path.write_bytes(data.encode("utf-8"))
        return path

    def test_namespaced_pout_decoys_relative_precision_and_protein_estimates(self):
        path = self.directory / "out.pout.xml.gz"
        with gzip.open(path, "wt") as compressed:
            compressed.write(POUT)
        records = []
        self.assertEqual(read_xml(path, records.append), {"psm", "peptide", "protein"})
        self.assertEqual([r.identifier for r in records], ["A1", "PEPT[+12.3]IDE", "P1,P2", "P3"])
        self.assertEqual(records[0].proteins, ("P1", "P,A"))
        self.assertEqual(records[0].sequence, records[1].sequence)
        self.assertEqual(records[0].pep, 1.1)
        self.assertEqual(records[1].qvalue, 0.0099999)
        self.assertEqual(records[2].proteins, ("P1", "P2"))
        self.assertEqual((records[2].qvalue, records[2].qvalue_source), (0.01, "empirical"))
        self.assertEqual((records[3].pep, records[3].qvalue_source), (None, "estimated"))

    def test_xml_empty_levels_and_missing_levels(self):
        path = self.write("empty.xml", "<percolator_output><psms/></percolator_output>")
        self.assertEqual(read_xml(path, self.fail), {"psm"})

    def test_xml_validates_input(self):
        for xml, message in [
            ("<percolator_input/>", "expected native Percolator"),
            (POUT[:-7], "malformed XML"),
            (POUT.replace('decoy="false"', 'decoy="unknown"'), "invalid decoy"),
            (POUT.replace('seq="PEPT[+12.3]IDE"', ''), "missing peptide_seq"),
            (POUT.replace("<pep>1.1</pep>", ""), "missing PEP"),
            ("<percolator_output><process_info/></percolator_output>", "missing Percolator result"),
        ]:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    read_xml(self.write("bad.xml", xml), lambda _: None)

    def test_native_variable_protein_fields_and_optional_rt(self):
        fields = HEADER.replace("score", "filename\tscore") + "\trt"
        text = fields + "\r\nA\trun.raw\t9.5\t.01\t.04\tK.PEPTIDE.R\tP1\tP2\t20.4\r\n"
        records = []
        self.assertEqual(read_tsv(self.write("test.target.psms.txt", text), "psm", records.append), {"psm"})
        self.assertEqual(records[0].identifier, "A")
        self.assertEqual(records[0].sequence, "K.PEPTIDE.R")
        self.assertEqual(records[0].proteins, ("P1", "P2"))

    def test_tsv_custom_separator_and_precision(self):
        text = HEADER + "\nA\t9.5\t1.00001e-2\t1.02\tK.PEPTIDE.R\tP,A;P2\n"
        records = []
        read_tsv(self.write("table", text), "peptide", records.append, protein_separator=";")
        self.assertEqual(records[0].proteins, ("P,A", "P2"))
        self.assertGreater(records[0].qvalue, 0.01)
        self.assertEqual(records[0].pep, 1.02)

    def test_tsv_group_fields_spectral_counts_and_multiple_rows_per_group(self):
        header = PROTEIN_HEADER.replace("peptideIds", "spec_count_unique\tspec_count_all\tpeptideIds")
        text = header + "\nP1,P2\t6\t.01\t.02\t10\t12\tPEPTIDE \nP3\t6\t.01\t.02\t10\t12\tPEPTIDE \n"
        records = []
        read_tsv(self.write("groups.txt", text), "protein", records.append)
        self.assertEqual([r.identifier for r in records], ["6", "6"])
        self.assertEqual([r.proteins for r in records], [("P1", "P2"), ("P3",)])
        self.assertEqual(records[0].qvalue_source, "empirical")

    def test_tsv_missing_data_errors_identify_source(self):
        for value, message in [("oops", "invalid q-value"), ("inf", "invalid q-value"),
                               ("-0.2", "invalid q-value"), ("1.2", "invalid q-value"),
                               ("", "missing q-value")]:
            with self.subTest(value=value):
                text = HEADER + "\nA\t0\t" + value + "\t.01\tPEP\tP\n"
                with self.assertRaisesRegex(ValueError, "bad.txt:2: " + message):
                    read_tsv(self.write("bad.txt", text), "psm", self.fail)
        with self.assertRaisesRegex(ValueError, "missing columns"):
            read_tsv(self.write("wrong.txt", "PSMId\tpeptide"), "peptide", self.fail)
        with self.assertRaisesRegex(ValueError, "indicates decoys"):
            read_tsv(self.write("search.decoy.psms.tsv", HEADER), "psm", self.fail)

    def test_header_only_and_unmapped_legacy_peptide(self):
        self.assertEqual(read_tsv(self.write("empty.tsv", HEADER), "psm", self.fail), {"psm"})
        records = []
        read_tsv(self.write("legacy.tsv", HEADER + "\nA\t2\t.01\t.01\tK.PEPTIDE.R\n"), "psm", records.append)
        self.assertEqual(records[0].proteins, ())


if __name__ == "__main__":
    unittest.main()
