import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from validate_counts import validate


class ValidateCountsTests(unittest.TestCase):
    def test_validates_counts_and_ambiguities(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "counts_caudado.tsv").write_text("miRNA\tA1\nf1\t10\nf2\t2\n")
            (root / "quantification_qc_caudado.tsv").write_text(
                "sample_id\tcollapsed_total_reads\treads_assigned_unambiguously\t"
                "reads_ambiguous_different_mature\treads_precursor_aligned\t"
                "reads_no_precursor_alignment\treads_outside_mature_intervals\n"
                "A1\t27\t12\t3\t20\t7\t5\n"
            )
            (root / "ambiguous_mature_assignments_caudado.tsv").write_text(
                "sample_id\tcompatible_feature_ids\tn_features\tambiguous_reads\n"
                "A1\tf1;f2\t2\t3\n"
            )
            report = validate(root, "caudado")
            self.assertEqual(report[0]["reads_assigned"], 12)
            self.assertEqual(report[0]["reads_ambiguous"], 3)
            (root / "counts_caudado.tsv").write_text("miRNA\tA1\nf1\t11\nf2\t2\n")
            with self.assertRaisesRegex(ValueError, "suma de la matriz"):
                validate(root, "caudado")


if __name__ == "__main__":
    unittest.main()