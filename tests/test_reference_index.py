"""Synthetic tests for optional Bowtie1 index preparation."""
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from reference_index import check_reference_fasta, index_parts, prepare_index, SUFFIXES


class TestReferenceIndex(unittest.TestCase):
    def test_fasta_rejects_bad_structure(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "genome.fa"
            path.write_text("ACGT\n>chr1\nACGT\n")
            with self.assertRaisesRegex(ValueError, "cabecera"):
                check_reference_fasta(path)
            path.write_text(">chr1\nACGT\n>chr2\n")
            with self.assertRaisesRegex(ValueError, "sin secuencias"):
                check_reference_fasta(path)
            path.write_text(">chr1\nACGT\n>chr2\nTTNN\n")
            digest, chromosomes = check_reference_fasta(path)
            self.assertEqual(len(digest), 64)
            self.assertEqual(chromosomes, 2)

    def test_index_requires_six_files(self):
        with tempfile.TemporaryDirectory() as temp:
            prefix = Path(temp) / "genome"
            for suffix in SUFFIXES[:-1]:
                Path(f"{prefix}{suffix}.ebwt").write_text("x")
            with self.assertRaises(FileNotFoundError):
                index_parts(prefix)
            Path(f"{prefix}{SUFFIXES[-1]}.ebwt").write_text("x")
            self.assertEqual(len(index_parts(prefix)), 6)

    def test_build_cache_reuse_and_corruption_detection(self):
        with tempfile.TemporaryDirectory() as temp:
            base = Path(temp)
            fasta = base / "genome with spaces.fa"
            fasta.write_text(">chr1\nACGTACGT\n")
            cache = base / "cache"
            calls = []

            def fake_run(cmd, stdout=None, stderr=None, check=None):
                self.assertEqual(cmd[0], "bowtie-build")
                self.assertEqual(cmd[1], str(fasta.resolve()))
                calls.append(cmd)
                prefix = Path(cmd[2])
                for suffix in SUFFIXES:
                    Path(f"{prefix}{suffix}.ebwt").write_bytes(suffix.encode())

            with patch("reference_index.bowtie_build_version", return_value="bowtie-build version 1.3-test"), \
                 patch("reference_index.subprocess.run", side_effect=fake_run):
                prefix1, manifest1 = prepare_index(fasta, cache, "GRCh38")
                self.assertEqual(len(calls), 1)
                self.assertEqual(manifest1["genome_fasta_records"], 1)
                self.assertTrue((prefix1.parent / "bowtie-build.log").is_file())
                self.assertEqual(len(index_parts(prefix1)), 6)

                prefix2, manifest2 = prepare_index(fasta, cache, "GRCh38")
                self.assertEqual(len(calls), 1)
                self.assertEqual(prefix1, prefix2)
                self.assertEqual(manifest1, manifest2)

                Path(f"{prefix1}.1.ebwt").write_bytes(b"tampered")
                with self.assertRaisesRegex(ValueError, "ha cambiado"):
                    prepare_index(fasta, cache, "GRCh38")

    def test_invalid_assembly(self):
        with tempfile.TemporaryDirectory() as temp:
            fasta = Path(temp) / "genome.fa"
            fasta.write_text(">chr1\nACGT\n")
            with self.assertRaisesRegex(ValueError, "ensamblaje"):
                prepare_index(fasta, Path(temp) / "cache", "bad assembly")


if __name__ == "__main__":
    unittest.main()