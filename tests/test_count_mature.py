"""Unit/regression tests for read-level de-duplication and ambiguity QC."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from count_mature import count_sample, mature_features, quantifier_alignment_paths, write_features, write_ambiguities


def arf_row(query, precursor, start, end):
    """13 columns in the ARF layout used by miRDeep2."""
    return "\t".join((query, "20", "1", "20", "A"*20, precursor, "75",
                      str(start), str(end), "A"*20, "+", "0", "m")) + "\n"


class CountMatureTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.mature = self.root / "mature.fa"
        self.mature.write_text(">hsa-miR-B-5p\n" + "A"*20 + "\n"
                               ">hsa-miR-A-5p\n" + "A"*20 + "\n"
                               ">hsa-miR-C-3p\n" + "C"*20 + "\n"
                               ">mmu-miR-D\n" + "G"*20 + "\n")
        self.names, self.features = mature_features(self.mature, "hsa")
        self.collapsed = self.root / "collapsed.fa"
        self.collapsed.write_text(">seq_0_x10\n" + "A"*20 + "\n"
                                  ">seq_1_x3\n" + "A"*20 + "\n"
                                  ">seq_2_x5\n" + "A"*20 + "\n"
                                  ">seq_3_x7\n" + "T"*20 + "\n"
                                  ">seq_4_x2\n" + "C"*20 + "\n")
        self.qdir = self.root / "quantifier/expression_analyses/expression_analyses_run"
        self.qdir.mkdir(parents=True)
        (self.qdir / "mature.fa_mapped.arf").write_text(
            arf_row("hsa-miR-A-5p", "pre-A", 1, 20) +
            arf_row("hsa-miR-B-5p", "pre-B", 1, 20) +
            arf_row("hsa-miR-C-3p", "pre-C", 1, 20))
        (self.qdir / "collapsed.fa_mapped.arf").write_text(
            arf_row("seq_0_x10", "pre-A", 1, 20) +
            arf_row("seq_0_x10", "pre-B", 1, 20) +
            arf_row("seq_1_x3", "pre-A", 1, 20) +
            arf_row("seq_1_x3", "pre-C", 1, 20) +
            arf_row("seq_2_x5", "pre-A", 35, 54) +
            arf_row("seq_4_x2", "pre-C", 1, 20))

    def test_de_duplicates_precursor_loci_and_tracks_ambiguity(self):
        counts, qc = count_sample(self.collapsed, self.root / "quantifier", self.names)
        self.assertEqual(counts, {"hsa-miR-A-5p|hsa-miR-B-5p": 10, "hsa-miR-C-3p": 2})
        self.assertEqual(qc["collapsed_unique_sequences"], 5)
        self.assertEqual(qc["collapsed_total_reads"], 27)
        self.assertEqual(qc["reads_assigned_unambiguously"], 12)
        self.assertEqual(qc["reads_ambiguous_different_mature"], 3)
        self.assertEqual(qc["reads_outside_mature_intervals"], 5)
        self.assertEqual(qc["reads_no_precursor_alignment"], 7)
        self.assertEqual(qc["reads_precursor_aligned"], 20)

    def test_ambiguity_audit_preserves_collapsed_abundance(self):
        groups = Counter()
        counts, qc = count_sample(self.collapsed, self.root / "quantifier",
                                  self.names, ambiguous_details=groups)
        self.assertEqual(sum(groups.values()), qc["reads_ambiguous_different_mature"])
        self.assertEqual(dict(groups), {("hsa-miR-A-5p|hsa-miR-B-5p", "hsa-miR-C-3p"): 3})
        output = self.root / "ambiguous.tsv"
        write_ambiguities({"A1": groups}, output)
        with output.open(newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["ambiguous_reads"], "3")
        self.assertEqual(rows[0]["n_features"], "2")

    def test_feature_reference_groups_identical_sequences(self):
        self.assertEqual(len(self.features), 2)
        self.assertEqual(self.names["hsa-miR-A-5p"], self.names["hsa-miR-B-5p"])
        output = self.root / "features.tsv"
        write_features(self.features, output)
        with output.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rows[0]["feature_id"], "hsa-miR-A-5p|hsa-miR-B-5p")
        self.assertEqual(rows[0]["n_mature_ids"], "2")

    def test_rejects_unknown_read_id(self):
        (self.qdir / "collapsed.fa_mapped.arf").write_text(arf_row("absent_x9", "pre-A", 1, 20))
        with self.assertRaisesRegex(ValueError, "ausente"):
            count_sample(self.collapsed, self.root / "quantifier", self.names)

    def test_rejects_missing_arf(self):
        (self.qdir / "mature.fa_mapped.arf").unlink()
        with self.assertRaisesRegex(ValueError, "Se esperaba 1"):
            count_sample(self.collapsed, self.root / "quantifier", self.names)

    def test_mature_interval_flanks(self):
        # A read beginning 2nt upstream or ending 5nt after mature is allowed.
        (self.qdir / "mature.fa_mapped.arf").write_text(arf_row("hsa-miR-C-3p", "pre-C", 10, 29))
        (self.qdir / "collapsed.fa_mapped.arf").write_text(
            arf_row("seq_0_x10", "pre-C", 8, 34) +
            arf_row("seq_1_x3", "pre-C", 7, 34))
        counts, qc = count_sample(self.collapsed, self.root / "quantifier", self.names)
        self.assertEqual(counts, {"hsa-miR-C-3p": 10})
        self.assertEqual(qc["reads_outside_mature_intervals"], 3)


if __name__ == "__main__":
    unittest.main()

class FullOrchestrationTests(unittest.TestCase):
    def test_run_emits_matrix_and_provenance_with_mocked_external_steps(self):
        """Only the external binaries are mocked; real counting/QC is exercised."""
        from argparse import Namespace
        from unittest.mock import patch
        import gzip
        import json
        from pipeline import run_pipeline

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            metadata = root / "metadata.tsv"
            metadata.write_text(
                "sample_id\tfastq_r1\n"
                "A1\tA1_L001_R1_001.fastq.gz\n")
            rawdir = root / "raw"
            rawdir.mkdir()
            with gzip.open(rawdir / "A1_L001_R1_001.fastq.gz", "wt") as stream:
                stream.write("@r1\n" + "A"*20 + "\n+\n" + "I"*20 + "\n")
            mature = root / "mature.fa"
            mature.write_text(">hsa-miR-A-5p\n" + "A"*20 + "\n")
            hairpin = root / "hairpin.fa"
            hairpin.write_text(">hsa-mir-A\n" + "A"*75 + "\n")
            config = root / "config.json"
            config.write_text(json.dumps({"adapter_3prime": "ACGT", "randomer_5prime": 0,
                                         "randomer_3prime": 0, "threads": 2, "species": "hsa", "min_length_nt": 18,
                                         "mature_upstream_nt": 2, "mature_downstream_nt": 5}))
            dest = root / "results"
            for suffix in (".1", ".2", ".3", ".4", ".rev.1", ".rev.2"):
                (root / f"idx{suffix}.ebwt").write_bytes(b"synthetic index fixture")
            args = Namespace(command="run", metadata=metadata,
                             fastq_dir=rawdir, output=dest, config=config, ids="",
                             mature=mature, hairpin=hairpin, bowtie_index=root / "idx",
                             fastqc=False, genome_fasta=None,
                             genome_assembly="TEST", reference_cache=root / "ref_cache")

            def fake_trim(src, output, base, cfg):
                with gzip.open(output, "wt") as stream:
                    stream.write("@r1\n" + "A"*20 + "\n+\n" + "I"*20 + "\n")

            def fake_mapper(trimmed, base, cfg, index):
                directory = base / "mapped"
                directory.mkdir()
                collapsed = directory / "collapsed.fa"
                collapsed.write_text(">seq_0_x1\n" + "A"*20 + "\n")
                (directory / "genome.arf").write_text(arf_row("seq_0_x1", "chr1", 1, 20))
                return collapsed

            def fake_quantifier(collapsed, base, cfg, mat, hair):
                path = base / "quantifier/expression_analyses/expression_analyses_run"
                path.mkdir(parents=True)
                (path / "mature.fa_mapped.arf").write_text(arf_row("hsa-miR-A-5p", "pre-A", 1, 20))
                (path / "collapsed.fa_mapped.arf").write_text(arf_row("seq_0_x1", "pre-A", 1, 20))
                report = base / "quantifier/miRNAs_expressed_all_samples_run.csv"
                report.write_text("#miRNA\tread_count\tprecursor\nhsa-miR-A-5p\t1\tpre-A\n")
                return report

            with (patch("pipeline.trim_sample", side_effect=fake_trim),
                  patch("pipeline.run_mapper", side_effect=fake_mapper),
                  patch("pipeline.run_quantifier", side_effect=fake_quantifier),
                  patch("pipeline.validate_index"),
                  patch("pipeline.require_tools", return_value={"cutadapt": "mock"})):
                run_pipeline(args)
            with (dest / "counts.tsv").open() as stream:
                self.assertEqual(list(csv.reader(stream, delimiter="\t")),
                                 [["miRNA", "A1"], ["hsa-miR-A-5p", "1"]])
            self.assertEqual(json.loads((dest / "provenance.json").read_text())["status"], "COMPLETED")
            self.assertTrue((dest / "metadata_snapshot.tsv").is_file())
            self.assertTrue((dest / "sample_manifest.tsv").is_file())
            self.assertTrue((dest / "config_snapshot.json").is_file())
            with self.assertRaises(FileExistsError):
                run_pipeline(args)