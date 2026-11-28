import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from pipeline import parse_counts, profile_lengths, write_matrix, trim_sample, run_mapper, _stage_bowtie_index, load_config
from inputs import discover_samples, manifest_samples, DEFAULT_SAMPLE_REGEX


class PipelineTests(unittest.TestCase):
    def test_auto_discovery_names_and_lanes(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for filename in ("mouse_001_L001_R1_001.fastq.gz",
                             "mouse_001_L002_R1_001.fastq.gz",
                             "treated-A_L001_R1_001.fastq.gz"):
                (root / filename).write_bytes(b"synthetic")
            samples = discover_samples(root)
            self.assertEqual([x["ID"] for x in samples], ["mouse_001", "treated-A"])
            self.assertEqual(len(samples[0]["raw_files"]), 2)
            single = discover_samples(root, selected_ids={"treated-A"})
            self.assertEqual(len(single), 1)
            with self.assertRaisesRegex(ValueError, "sin FASTQ"):
                discover_samples(root, selected_ids={"missing"})

    def test_unsupported_pattern_fails_instead_of_silently_ignoring_r2(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "r1_L001_R1_001.fastq.gz").write_bytes(b"test")
            (root / "r1_L001_R2_001.fastq.gz").write_bytes(b"test")
            automatic = discover_samples(root)
            self.assertEqual([record["ID"] for record in automatic], ["r1"])
            with self.assertRaisesRegex(ValueError, "R2"):
                discover_samples(root, pattern="*.fastq.gz")
            result = discover_samples(root, pattern="*_R1_*.fastq.gz")
            self.assertEqual(result[0]["ID"], "r1")

    def test_auto_detects_simple_single_end_fastq(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "patient-01.fastq").write_bytes(b"test")
            (root / "patient-02.fq.gz").write_bytes(b"test")
            samples = discover_samples(root)
            self.assertEqual([s["ID"] for s in samples], ["patient-01", "patient-02"])

    def test_optional_manifest_generic_and_safety(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "s1_R1.fastq.gz").write_bytes(b"synthetic")
            manifest = root / "metadata.tsv"
            manifest.write_text("sample_id\tfastq_r1\tgroup\n"
                                "s1\ts1_R1.fastq.gz\tcase\n")
            records = manifest_samples(manifest)
            self.assertEqual(records[0]["ID"], "s1")
            self.assertEqual(records[0]["raw_files"][0].name, "s1_R1.fastq.gz")
            manifest.write_text("sample_id\tfastq_r1\n../evil\ts1_R1.fastq.gz\n")
            with self.assertRaisesRegex(ValueError, "no seguro"):
                manifest_samples(manifest)

    def test_flat_config_and_cli_overrides(self):
        from argparse import Namespace
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "config.json"
            config = {"adapter_3prime": "ACGT", "randomer_5prime": 0,
                      "randomer_3prime": 0, "min_length_nt": 18,
                      "threads": 2, "species": "mmu"}
            path.write_text(json.dumps(config))
            cfg = load_config(path, Namespace(randomer_5prime=4, min_length=21))
            self.assertEqual(cfg["randomer_5prime"], 4)
            self.assertEqual(cfg["min_length_nt"], 21)
            path.write_text(json.dumps({"shared": config, "regions": {}}))
            with self.assertRaisesRegex(ValueError, "configuración plana"):
                load_config(path)

    def test_index_alias_preserves_contents_and_avoids_spaces(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            original = root / "path with spaces" / "hg38_index"
            original.parent.mkdir()
            suffixes = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
            for suffix in suffixes:
                Path(f"{original}{suffix}.ebwt").write_text(suffix)
            work = root / "safe"
            work.mkdir()
            alias = _stage_bowtie_index(original, work)
            self.assertEqual(alias, work / "bowtie_index")
            for suffix in suffixes:
                linked = Path(f"{alias}{suffix}.ebwt")
                self.assertTrue(linked.is_symlink())
                self.assertEqual(linked.read_text(), suffix)
            self.assertTrue(all(Path(f"{original}{suffix}.ebwt").is_file()
                                for suffix in suffixes))

    def test_mapper_uses_index_alias_with_space_filled_original(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            index = root / "references with spaces" / "hg38_index"
            index.parent.mkdir()
            for suffix in (".1", ".2", ".3", ".4", ".rev.1", ".rev.2"):
                Path(f"{index}{suffix}.ebwt").write_text("idx")
            trimmed = root / "trimmed.fastq.gz"
            with gzip.open(trimmed, "wt") as stream:
                stream.write("@seq\nACGT\n+\nIIII\n")
            base = root / "sample results with spaces" / "A1"
            commands = []

            def fake_mapper(command, log, cwd=None):
                commands.append(command)
                prefix = Path(command[command.index("-p") + 1])
                self.assertIsNotNone(cwd)
                self.assertEqual(Path(cwd), prefix.parent)
                self.assertTrue(Path(cwd).is_dir())
                self.assertTrue(Path(command[command.index("-s") + 1]).is_absolute())
                self.assertTrue(Path(command[command.index("-t") + 1]).is_absolute())
                self.assertNotIn(" ", str(prefix))
                self.assertEqual(Path(f"{prefix}.1.ebwt").read_text(), "idx")
                Path(command[command.index("-s") + 1]).write_text(">r\nACGT\n")
                Path(command[command.index("-t") + 1]).write_text("mapping\n")

            with patch("pipeline.run_cmd", side_effect=fake_mapper):
                collapsed = run_mapper(trimmed, base, {"min_length_nt": 18, "threads": 4}, index)
            self.assertEqual(len(commands), 1)
            self.assertTrue(collapsed.is_file())
            self.assertTrue((base / "mapped" / "genome.arf").is_file())

    def test_merging_lanes_preserves_all_reads_and_plain_fastq(self):
        from pipeline import prepare_sample_fastq
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            gz = root / "lane1.fastq.gz"
            plain = root / "lane2.fastq"
            read = "@read\nACGT\n+\nIIII\n"
            with gzip.open(gz, "wt") as output:
                output.write(read)
            plain.write_text(read)
            result = prepare_sample_fastq((gz, plain), root)
            self.assertEqual(profile_lengths(result, root / "lengths.tsv"), {4: 2})
            self.assertEqual(profile_lengths(plain, root / "plain_lengths.tsv"), {4: 1})
            with self.assertRaises(FileExistsError):
                prepare_sample_fastq((gz, plain), root)

    def test_noninteger_counts_fail(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "x.csv"
            p.write_text("#miRNA  read_count\nhsa-let-7a-5p 12.5\n")
            with self.assertRaisesRegex(ValueError, "no entero"):
                parse_counts(p)
            p.write_text("#miRNA  read_count\nhsa-let-7a-5p 12.00\n")
            self.assertEqual(parse_counts(p), {"hsa-let-7a-5p": 12})
            p.write_text("hsa-x 3\nhsa-x 3\n")
            with self.assertRaisesRegex(ValueError, "duplicado"):
                parse_counts(p)

    def test_matrix_keeps_zeros(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "count.tsv"
            write_matrix({"A1": {"hsa-A": 3}, "C1": {"hsa-B": 5}}, out, {"hsa-A", "hsa-B", "hsa-C"})
            with out.open() as f:
                rows = list(csv.reader(f, delimiter="\t"))
            self.assertEqual(rows, [["miRNA", "A1", "C1"], ["hsa-A", "3", "0"],
                                    ["hsa-B", "0", "5"], ["hsa-C", "0", "0"]])

    def test_length_counts(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "reads.fastq.gz"
            with gzip.open(p, "wt") as f:
                f.write("@r1\nACGT\n+\nIIII\n@r2\nACGTAC\n+\nIIIIII\n")
            self.assertEqual(profile_lengths(p, Path(folder) / "lengths.tsv"), {4: 1, 6: 1})

    def test_trim_without_randomers_single_pass(self):
        config = {"adapter_3prime": "TGGAATTCTCGGGTGCCAAGG", "randomer_5prime": 0,
                  "randomer_3prime": 0, "min_length_nt": 18, "max_length_nt": None,
                  "discard_untrimmed": True}
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            raw = root / "input.fastq.gz"
            raw.touch()
            output = root / "trimmed.fastq.gz"
            commands = []
            def fake_run(command, log):
                commands.append(command)
                Path(command[command.index("-o") + 1]).touch()
            with patch("pipeline.run_cmd", side_effect=fake_run):
                trim_sample(raw, output, root, config)
            self.assertEqual(len(commands), 1)
            self.assertNotIn("-u", commands[0])
            self.assertEqual(commands[0][commands[0].index("-m") + 1], "18")
            self.assertIn("--discard-untrimmed", commands[0])
            self.assertEqual(commands[0][commands[0].index("-o") + 1], str(output))

    def test_optional_5prime_adapter_is_configurable(self):
        config = {"adapter_3prime": "TGGAATTCTCGGGTGCCAAGG", "adapter_5prime": "ACGT",
                  "randomer_5prime": 0, "randomer_3prime": 0,
                  "min_length_nt": 18, "max_length_nt": None}
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            raw = root / "input.fastq.gz"
            raw.touch()
            output = root / "trimmed.fastq.gz"
            commands = []
            def fake_run(command, log):
                commands.append(command)
                Path(command[command.index("-o") + 1]).touch()
            with patch("pipeline.run_cmd", side_effect=fake_run):
                trim_sample(raw, output, root, config)
            self.assertEqual(commands[0][commands[0].index("-g") + 1], "^ACGT")

    def test_cutadapt_correct_order(self):
        config = {"adapter_3prime": "TGGAATTCTCGGGTGCCAAGG", "randomer_5prime": 4,
                  "randomer_3prime": 4, "min_length_nt": 18, "max_length_nt": None,
                  "discard_untrimmed": True}
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            raw = root / "input.fastq.gz"
            raw.touch()
            output = root / "trimmed.fastq.gz"
            commands = []
            def fake_run(command, log):
                commands.append(command)
                Path(command[command.index("-o") + 1]).touch()
            with patch("pipeline.run_cmd", side_effect=fake_run):
                trim_sample(raw, output, root, config)
            self.assertEqual(len(commands), 2)
            self.assertEqual(commands[0][1:3], ["-u", "4"])
            self.assertIn("-a", commands[0])
            self.assertEqual(commands[1][1:3], ["-u", "-4"])
            self.assertNotIn("-M", commands[1])


if __name__ == "__main__":
    unittest.main()