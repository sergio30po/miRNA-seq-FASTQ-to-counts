"""Tests for the source-reference checksum audit."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from record_checksums import audit


class AuditTests(unittest.TestCase):
    def test_checksum_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            original = root / "reference.fa"
            original.write_text(">synthetic\nACGT\n")
            dest = root / "sha256.tsv"
            self.assertEqual(audit([original], None, dest), 1)
            with dest.open() as handle:
                records = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(records), 1)
            self.assertEqual(len(records[0]["sha256"]), 64)
            with self.assertRaises(FileExistsError):
                audit([original], None, dest)

    def test_incomplete_index_rejected_without_output(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            with self.assertRaises(FileNotFoundError):
                audit([], root / "missing_index", root / "out.tsv")
            self.assertFalse((root / "out.tsv").exists())

if __name__ == "__main__":
    unittest.main()