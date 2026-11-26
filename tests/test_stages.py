import csv
import gzip
import json
import sys
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from stages import execute


class IndependentStagesTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.raw = self.root / "raw"
        self.raw.mkdir()
        self.rawfile = self.raw / "A1_L001_R1_001.fastq.gz"
        with gzip.open(self.rawfile, "wt") as f:
            f.write("@read\nACGTACGT\n+\nIIIIIIII\n")
        self.meta = self.root / "meta.tsv"
        self.meta.write_text("ID\tSample\tCaudado\tHipocampo\tFASTQ_R1_caudado\tFASTQ_R1_hipocampo\n"
                             "A1\tEXAMPLE_001\tSI\tNO\tA1_L001_R1_001.fastq.gz\t\n")
        self.config = self.root / "config.json"
        self.config.write_text(json.dumps({"shared": {"min_length_nt": 18, "species": "hsa"}, "regions": {}}))
        self.args = Namespace(region="caudado", metadata=self.meta, raw_dir=self.raw,
                              output=self.root / "results", config=self.config, ids="A1",
                              mature=self.root / "mature.fa", hairpin=self.root / "hairpin.fa",
                              bowtie_index=self.root / "bt", fastqc=False)

    def test_validate_and_raw_length_stage(self):
        execute("00_validate", self.args)
        execute("01_qc_raw", self.args)
        self.assertTrue((self.args.output / "samples/A1/raw_lengths.tsv").exists())
        with self.assertRaises(FileExistsError):
            execute("01_qc_raw", self.args)

    def test_counts_stage_keeps_zero_without_quantification_tools(self):
        self.args.mature.write_text(">hsa-miR-A\n" + "A" * 20 + "\n>hsa-miR-B\n" + "C" * 20 + "\n")
        base = self.args.output / "samples/A1"
        quant = base / "quantifier/expression_analyses/expression_analyses_run"
        quant.mkdir(parents=True)
        (base / "mapped").mkdir()
        (base / "mapped/collapsed.fa").write_text(">seq_0_x4\n" + "A" * 20 + "\n")
        from test_count_mature import arf_row
        (quant / "mature.fa_mapped.arf").write_text(arf_row("hsa-miR-A", "pre-A", 1, 20))
        (quant / "collapsed.fa_mapped.arf").write_text(arf_row("seq_0_x4", "pre-A", 1, 20))
        execute("06_counts", self.args)
        with (self.args.output / "counts_caudado.tsv").open() as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows, [["miRNA", "A1"], ["hsa-miR-A", "4"], ["hsa-miR-B", "0"]])
        self.assertTrue((self.args.output / "quantification_qc_caudado.tsv").is_file())
        self.assertTrue((self.args.output / "miRNA_features.tsv").is_file())
        with self.assertRaises(FileExistsError):
            execute("06_counts", self.args)

    def test_trimmed_stage_requires_previous_trim(self):
        with self.assertRaisesRegex(FileNotFoundError, "FASTQ recortado"):
            execute("03_qc_trimmed", self.args)


if __name__ == "__main__":
    unittest.main()