# miRNA-seq FASTQ to raw counts

A **study-independent**, configurable single-end (R1) small-RNA-seq workflow that converts FASTQ reads into a raw integer count matrix of known mature miRNAs. **No organ, diagnosis, disease or sample class is built into the code.** Sample names come from the FASTQ filenames or an optional two-column manifest.

The pipeline uses Cutadapt, miRDeep2 (`mapper.pl`, `quantifier.pl`), Bowtie **1**, and an explicitly selected genome and mature/hairpin miRNA reference. Identical mature sequences are grouped into one feature; reads compatible with multiple distinct mature-sequence features are audited but excluded from the unambiguous count matrix. It generates length profiles before/after trimming, logs, per-sample assignment QC, and a checksummed provenance record. FastQC before/after trimming is available with `--fastqc`.

> **Scope and status.** Python/Conda v2.0 generic interface. Unit tests use synthetic data/mocked binaries. An end-to-end FASTQ pilot on this revised interface, a locked Conda environment, Docker and Nextflow are **not yet verified or provided**. This repository does **not** claim to handle every library preparation or to reproduce undocumented third-party counting policies. See [Methods](docs/METHODS.md) and [Validation](docs/VALIDATION.md).

## Quick start

Install [Miniforge/Conda](https://github.com/conda-forge/miniforge), then in Linux/WSL2:

```bash
conda env create -f env/environment.yml
conda activate mirna-fastq-counts
python3 -m unittest discover -s tests -v
```

The Conda file is currently **a candidate specification, not a frozen tested lockfile**. Record the resolved dependency versions and reference hashes for each analysis. For fully offline runs, provide the required programs and references yourself.

Run a read-only input check for ordinary Illumina-style R1 FASTQ files:

```bash
python3 scripts/pipeline.py plan \
  --fastq-dir /path/to/fastqs \
  --output /path/to/new_results
```

Then launch the entire processing pipeline in one command:

```bash
python3 scripts/pipeline.py run \
  --fastq-dir /path/to/fastqs \
  --output /path/to/new_results \
  --mature /path/to/mature.fa \
  --hairpin /path/to/hairpin.fa \
  --genome-fasta /path/to/genome.fa \
  --genome-assembly assembly_release \
  --fastqc
```

Supply **either** `--genome-fasta` (builds or reuses a cached Bowtie1 index) **or** `--bowtie-index /path/to/index_prefix` (uses all six existing `.ebwt` or `.ebwtl` index parts). It never downloads the reference automatically. **Genome FASTA, mature and hairpin references must belong to compatible organisms/annotation releases.**

Results appear in a new output folder; existing output folders are never overwritten:

```text
new_results/
├── counts.tsv                      # integer raw counts: feature × sample
├── miRNA_features.tsv              # equivalence-class annotation
├── sample_manifest.tsv             # sample / input FASTQ / SHA256
├── quantification_qc.tsv
├── ambiguous_mature_assignments.tsv
├── provenance.json                 # parameters, versions, reference hashes
├── config_snapshot.json
└── samples/<sample_id>/
    ├── raw_lengths.tsv
    ├── trimmed_lengths.tsv
    ├── trimmed.fastq.gz
    ├── mapped/                      # collapsed FASTA and genome ARF
    ├── quantifier/                  # miRDeep2 reports and alignments
    └── logs/                        # Cutadapt, mapper, quantifier logs
```

The pipeline automatically verifies count conservation before marking `provenance.json` as `COMPLETED`.

## Input files and sample IDs

With the default `--fastq-pattern auto`, the program detects files ending in `.fastq.gz`, `.fq.gz`, `.fastq`, or `.fq`. When Illumina filenames contain `_R1_001`, it selects **R1** and does not count R2. For example:

```text
sampleA_L001_R1_001.fastq.gz
sampleA_L001_R2_001.fastq.gz
sampleB_L001_R1_001.fastq.gz
sampleB_L001_R2_001.fastq.gz
```

would produce sample columns `sampleA` and `sampleB`. If multiple R1 lanes are present for a sample (for example `sampleA_L001_R1_001.fastq.gz` and `sampleA_L002_R1_001.fastq.gz`), they are merged *without changing the reads* before processing. Separate FASTQs must not be technical replicates or independent biological specimens unless combining them is scientifically intended.

Single-end filenames without read labels, such as `sampleA.fastq.gz`, are also accepted when no R1/R2 mates are present. For other naming schemes, supply a file glob and a regular expression with a named `sample` group:

```bash
python3 scripts/pipeline.py plan \
  --fastq-dir /path/to/fastqs \
  --fastq-pattern '*_read1.fq.gz' \
  --sample-regex '^(?P<sample>.+)_read1\.fq\.gz$' \
  --output /path/to/new_results
```

**Optional** metadata, useful for nonstandard filenames or explicit sample mapping: a tab-separated/CSV file with columns `sample_id` and `fastq_r1`:

```text
sample_id    fastq_r1
subject_001  file_X1_R1.fastq.gz
subject_002  file_X2_R1.fastq.gz
```

Use `--metadata /path/to/manifest.tsv` and optionally `--fastq-dir /path/to/fastqs`. Relative paths resolve against `--fastq-dir` if supplied, otherwise against the manifest's folder. Additional columns are ignored. Repeated `sample_id` rows represent multiple R1 lanes for that sample; duplicate file paths are rejected. Data about clinical groups or donors are not needed to quantify reads, and should be managed separately. You can select a subset of sample IDs with `--ids subject_001,subject_002`.

## Editable library parameters

Edit `config/pipeline.json` or override individual parameters at the command line. The distributed adapter and human `species` values are **illustrative defaults**, not applicable to every kit, species or dataset.

| Parameter | CLI override | Meaning |
|---|---|---|
| `adapter_3prime` | `--adapter-3prime` | Adapter searched at 3′ end; required |
| `adapter_5prime` | `--adapter-5prime` | Optional *anchored* 5′ adapter |
| `randomer_5prime` | `--randomer-5prime` | Fixed random bases removed from 5′, before adapter search |
| `randomer_3prime` | `--randomer-3prime` | Fixed random bases removed after the 3′ adapter is trimmed |
| `min_length_nt` | `--min-length` | Minimum insert length after all trimming |
| `max_length_nt` | `--max-length` | Optional maximum insert length |
| `species` | `--species` | miRBase-style prefix (e.g. `hsa` or `mmu`) |
| `threads` | `--threads` | Mapper threads |
| `quantifier_mismatches` etc. | JSON file | Mature annotation/alignment options |

Example for a library with four random bases at each end (only **if the real library design confirms this**):

```bash
python3 scripts/pipeline.py run \
  --fastq-dir /path/to/fastqs --output /path/to/results \
  --mature /refs/mature.fa --hairpin /refs/hairpin.fa \
  --bowtie-index /refs/bowtie1_prefix \
  --adapter-3prime TGGAATTCTCGGGTGCCAAGG \
  --randomer-5prime 4 --randomer-3prime 4 \
  --min-length 18 --species hsa
```

**Not interchangeable with general RNA-seq:** This workflow is designed for **known miRNA quantification in compatible small-RNA libraries**, not mRNA/total RNA or de novo miRNA discovery. UMI deduplication, paired-end assembly, other kit-specific structural steps and isomiR-level inference are **not implemented**. Randomers here are fixed-length bases to be removed, **not** unique molecular identifiers used for deduplication. Consult the library kit protocol and inspect pre-/post-trim lengths before interpreting counts.

## Validation and batch merging

```bash
python3 scripts/validate_counts.py --output /path/to/new_results

python3 scripts/merge_batches.py \
  --batch /path/to/first_run \
  --batch /path/to/second_run \
  --output /path/to/merged_results
```

The batch merger requires identical ordered feature IDs in both input matrices and disjoint sample identifiers. It verifies each count value, preserves input source hashes and writes `counts.tsv` plus a provenance manifest. Do not batch-merge independently quantified datasets against incompatible mature/hairpin FASTA references.

To record external file hashes:

```bash
python3 scripts/record_checksums.py \
  --file /refs/mature.fa --file /refs/hairpin.fa \
  --bowtie-index /refs/bowtie1_prefix \
  --output /path/to/reference_sha256.tsv
```

GitHub Actions runs **pure-Python unit tests only**. For a formal reproducible release, test a pilot against a frozen environment and exactly identified reference versions. No real FASTQ, phenotype data, genome indexes, nor count matrices are bundled.

### Thesis use

The code provides a general method which can be described in a thesis as *developed and applied* to a particular study. The study-specific sample sources, library settings, and validation results belong in the **thesis methods or its analysis manifest**, not in this reusable repository's default configuration.