import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from pipeline import load_manifest, parse_counts, profile_lengths, write_matrix, trim_sample, run_mapper, _stage_bowtie_index


class PipelineTests(unittest.TestCase):
    def test_manifest_two_regions_and_id_names(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            metadata = root / "metadata.tsv"
            metadata.write_text("ID\tSample\tCaudado\tHipocampo\tFASTQ_R1_caudado\tFASTQ_R1_hipocampo\n"
                                "A1\tEXAMPLE_001\tSI\tSI\tA1_L001_R1_001.fastq.gz\tEXAMPLE_001_L005_R1_001.fastq.gz\n"
                                "C11\tEXAMPLE_002\tNO\tSI\t\tEXAMPLE_002_L005_R1_001.fastq.gz\n")
            (root / "A1_L001_R1_001.fastq.gz").touch()
            (root / "EXAMPLE_001_L005_R1_001.fastq.gz").touch()
            (root / "EXAMPLE_002_L005_R1_001.fastq.gz").touch()
            c = load_manifest(metadata, "caudado", root)
            h = load_manifest(metadata, "hipocampo", root)
            self.assertEqual([x["ID"] for x in c], ["A1"])
            self.assertEqual([x["ID"] for x in h], ["A1", "C11"])
            self.assertEqual(h[-1]["Sample"], "EXAMPLE_002")

    def test_single_sample_pilot_does_not_require_full_cohort_fastqs(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            metadata = root / "metadata.tsv"
            metadata.write_text(
                "ID\tSample\tCaudado\tHipocampo\tFASTQ_R1_caudado\tFASTQ_R1_hipocampo\n"
                "A1\tEXAMPLE_001\tSI\tSI\tA1_L001_R1_001.fastq.gz\tEXAMPLE_001_L005_R1_001.fastq.gz\n"
                "A2\tEXAMPLE_003\tSI\tSI\tA2_L001_R1_001.fastq.gz\tEXAMPLE_003_L005_R1_001.fastq.gz\n"
            )
            (root / "A1_L001_R1_001.fastq.gz").touch()
            pilot = load_manifest(metadata, "caudado", root, selected_ids={"A1"})
            self.assertEqual([sample["ID"] for sample in pilot], ["A1"])
            with self.assertRaises(FileNotFoundError):
                load_manifest(metadata, "caudado", root)
            with self.assertRaisesRegex(ValueError, "sin FASTQ disponible"):
                load_manifest(metadata, "caudado", root, selected_ids={"C99"})

    def test_manifest_blanks_are_preserved_and_no_placeholder_values_used(self):
        """A synthetic manifest guards against exported blanks becoming numbers."""
        from pipeline import read_table
        with tempfile.TemporaryDirectory() as folder:
            master = Path(folder) / "metadata.tsv"
            master.write_text(
                "ID\tSample\tCaudado\tHipocampo\tFASTQ_R1_caudado\tFASTQ_R1_hipocampo\tOnset_age\n"
                "A1\tEXAMPLE_001\tSI\tNO\tA1_L001_R1_001.fastq.gz\t\t\n"
                "B1\tEXAMPLE_002\tNO\tSI\t\tB1_L005_R1_001.fastq.gz\t\n",
                encoding="utf-8",
            )
            records = read_table(master)
            self.assertEqual(len(records), 2)
            self.assertEqual(records[0]["FASTQ_R1_hipocampo"], "")
            self.assertEqual(records[1]["FASTQ_R1_caudado"], "")
            self.assertTrue(all(r["Onset_age"] == "" for r in records))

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

            def fake_mapper(command, log):
                commands.append(command)
                prefix = Path(command[command.index("-p") + 1])
                self.assertNotIn(" ", str(prefix))
                self.assertEqual(Path(f"{prefix}.1.ebwt").read_text(), "idx")
                Path(command[command.index("-s") + 1]).write_text(">r\nACGT\n")
                Path(command[command.index("-t") + 1]).write_text("mapping\n")

            with patch("pipeline.run_cmd", side_effect=fake_mapper):
                collapsed = run_mapper(trimmed, base, {"min_length_nt": 18, "threads": 4}, index)
            self.assertEqual(len(commands), 1)
            self.assertTrue(collapsed.is_file())
            self.assertTrue((base / "mapped" / "genome.arf").is_file())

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