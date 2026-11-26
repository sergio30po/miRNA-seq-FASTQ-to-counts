"""Reproducibility checks for batch consolidation (synthetic data only)."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from merge_batches import merge_batches


class MergeBatchesTests(unittest.TestCase):
    @staticmethod
    def write_batch(path, header, rows):
        path.mkdir(parents=True, exist_ok=True)
        with (path / "counts_hipocampo.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)

    def test_merges_without_changing_any_count_and_writes_provenance(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            first, second, target = (base / name for name in ("first", "second", "consolidated"))
            self.write_batch(first, ["miRNA", "A1", "A2"], [["f1", "1", "0"], ["f2", "3", "5"]])
            self.write_batch(second, ["miRNA", "B1"], [["f1", "20"], ["f2", "4"]])
            result = merge_batches("hipocampo", [first, second], target, 3, 2)
            self.assertEqual(result["total_counts"], 33)
            self.assertEqual(result["samples"], 3)
            with result["matrix"].open() as stream:
                rows = list(csv.reader(stream, delimiter="\t"))
            self.assertEqual(rows, [["miRNA", "A1", "A2", "B1"],
                                    ["f1", "1", "0", "20"], ["f2", "3", "5", "4"]])
            self.assertEqual(len(result["manifest"].read_text().splitlines()), 4)
            self.assertTrue((target / "sha256sums.txt").is_file())
            with self.assertRaises(FileExistsError):
                merge_batches("hipocampo", [first, second], target)

    def test_rejects_different_feature_order_without_writing_results(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            first, second, target = (base / name for name in ("first", "second", "out"))
            self.write_batch(first, ["miRNA", "A1"], [["f1", "1"], ["f2", "2"]])
            self.write_batch(second, ["miRNA", "B1"], [["f2", "2"], ["f1", "1"]])
            with self.assertRaisesRegex(ValueError, "Característica/orden"):
                merge_batches("hipocampo", [first, second], target)
            self.assertFalse(target.exists())

    def test_rejects_duplicate_sample_and_invalid_count(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            first, second = (base / name for name in ("first", "second"))
            self.write_batch(first, ["miRNA", "A1"], [["f1", "1"]])
            self.write_batch(second, ["miRNA", "A1"], [["f1", "4"]])
            with self.assertRaisesRegex(ValueError, "Muestras duplicadas"):
                merge_batches("hipocampo", [first, second], base / "out")
            self.write_batch(second, ["miRNA", "B1"], [["f1", "1.5"]])
            with self.assertRaisesRegex(ValueError, "Conteo no entero"):
                merge_batches("hipocampo", [first, second], base / "out")

    def test_expected_counts_and_custom_order_are_checked(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            first = base / "first"
            self.write_batch(first, ["miRNA", "A1", "B1"], [["f1", "1", "2"]])
            with self.assertRaisesRegex(ValueError, "Muestras"):
                merge_batches("hipocampo", [first], base / "out", expected_samples=38)
            order_file = base / "order.txt"
            order_file.write_text("B1\nA1\n", encoding="utf-8")
            result = merge_batches("hipocampo", [first], base / "out", sample_order_file=order_file)
            self.assertEqual(result["samples"], 2)
            with result["matrix"].open() as stream:
                header = next(csv.reader(stream, delimiter="\t"))
            self.assertEqual(header, ["miRNA", "B1", "A1"])


if __name__ == "__main__":
    unittest.main()