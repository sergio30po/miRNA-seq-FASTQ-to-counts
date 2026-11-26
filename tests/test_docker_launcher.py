"""Test Docker CLI argument construction without requiring Docker or FASTQ data."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from run_docker import build_command, build_parser


class DockerLauncherTests(unittest.TestCase):
    def setup_paths(self, folder: Path) -> dict[str, Path]:
        (folder / "reads").mkdir()
        (folder / "reads" / "a_R1.fastq.gz").write_bytes(b"sample")
        (folder / "refs").mkdir()
        for filename in ("genome.fa", "mature.fa", "hairpin.fa"):
            (folder / "refs" / filename).write_text(">s\nACGT\n")
        (folder / "config.json").write_text(json.dumps({"adapter_3prime": "ACGT"}))
        return {
            "fastq_dir": folder / "reads", "mature": folder / "refs/mature.fa",
            "hairpin": folder / "refs/hairpin.fa", "genome_fasta": folder / "refs/genome.fa",
            "config": folder / "config.json", "output": folder / "output",
        }

    def test_genome_docker_mounts_and_configurable_flags(self):
        with tempfile.TemporaryDirectory() as name:
            paths = self.setup_paths(Path(name))
            args = build_parser().parse_args([
                "--fastq-dir", str(paths["fastq_dir"]),
                "--output", str(paths["output"]),
                "--genome-fasta", str(paths["genome_fasta"]),
                "--mature", str(paths["mature"]), "--hairpin", str(paths["hairpin"]),
                "--config", str(paths["config"]), "--randomer-5prime", "4",
                "--adapter-3prime", "ACGT", "--dry-run"])
            command = build_command(args)
            self.assertEqual(command[0:3], ["docker", "run", "--rm"])
            self.assertIn("--genome-fasta", command)
            self.assertIn("--randomer-5prime", command)
            self.assertIn("--adapter-3prime", command)
            self.assertIn("/inputs", " ".join(command))
            self.assertIn("readonly", " ".join(command))
            self.assertFalse(paths["output"].exists())
            self.assertFalse((Path(name) / "reference_cache").exists())

    def test_existing_output_rejected(self):
        with tempfile.TemporaryDirectory() as name:
            paths = self.setup_paths(Path(name))
            paths["output"].mkdir()
            args = build_parser().parse_args([
                "--fastq-dir", str(paths["fastq_dir"]), "--output", str(paths["output"]),
                "--genome-fasta", str(paths["genome_fasta"]),
                "--mature", str(paths["mature"]), "--hairpin", str(paths["hairpin"]),
                "--config", str(paths["config"]), "--dry-run"])
            with self.assertRaisesRegex(ValueError, "already exists"):
                build_command(args)

    def test_existing_bowtie1_index_support(self):
        with tempfile.TemporaryDirectory() as name:
            paths = self.setup_paths(Path(name))
            prefix = Path(name) / "refs" / "genome_index"
            for suffix in (".1", ".2", ".3", ".4", ".rev.1", ".rev.2"):
                Path(f"{prefix}{suffix}.ebwt").write_bytes(b"index")
            args = build_parser().parse_args([
                "--fastq-dir", str(paths["fastq_dir"]), "--output", str(paths["output"]),
                "--bowtie-index", str(prefix),
                "--mature", str(paths["mature"]), "--hairpin", str(paths["hairpin"]),
                "--config", str(paths["config"]), "--dry-run"])
            command = build_command(args)
            self.assertIn("--bowtie-index", command)
            self.assertIn("/bowtie-index/genome_index", command)
            self.assertNotIn("--genome-fasta", command)


if __name__ == "__main__":
    unittest.main()