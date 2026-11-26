# Reproducible small RNA-seq: FASTQ R1 → mature-miRNA raw counts

**Pipeline v1.2.1 + reproducibility packaging v1.0**. Python 3.10+, Cutadapt, miRDeep2 and Bowtie1. The code converts FASTQ R1 reads to a raw integer count matrix and per-sample QC reports, with explicit assignment of ambiguous reads. One configuration supports **caudate** (`caudado`) and **hippocampus** (`hipocampo`); the differences are in the parameters, not separate scripts.

> **Scope:** FASTQ → raw counts only. This repository does **not** claim to reproduce SeqPlexing's caudate counts numerically, and does **not** perform DESeq2, normalisation or cross-region expression analysis. The primary caudate counts were supplied by SeqPlexing; the hippocampus counts were produced locally. See [METHODS](docs/METHODS.md).

## Repository layout

```text
.
├── config/pipeline.json          # shared parameters and region overrides
├── env/environment.yml          # candidate Conda specification (not a tested lockfile)
├── metadata/example_metadata.tsv # SYNTHETIC example, no participant data
├── scripts/
│   ├── pipeline.py               # full FASTQ → counts run / preflight plan
│   ├── stages.py                 # independent stages, 00_validate through 06_counts
│   ├── count_mature.py           # mature-sequence equivalence and read assignment
│   ├── validate_counts.py       # check conservation of reads and counts
│   ├── merge_batches.py         # strict lossless batch consolidation + SHA256
│   ├── record_checksums.py      # optional SHA256 audit of inputs / Bowtie1 index
│   ├── reference_index.py       # build/reuse a Bowtie1 index from genome FASTA
│   └── 00_validate.py … 06_counts.py
├── tests/                        # synthetic unit tests; no research data
├── docs/METHODS.md               # documented choices and scientific limitations
└── .github/workflows/unit-tests.yml
```

**Never commit actual FASTQ, count matrices, clinical/genetic metadata, references, log files, index files, or result directories.** The `.gitignore` blocks common data types, but must not be your only safeguard. The original `metadata_comun.tsv` and `manifest_tecnico.tsv` are *intentionally absent* here. Before publishing, review staged files with `git status` and `git diff --cached --name-only`.

## 1. Software and references

On Ubuntu/WSL2, activate the **existing, validated** Conda environment, or try the candidate `env/environment.yml`:

```bash
conda activate mirna-seq
# Or, in an isolated test environment (not yet end-to-end validated):
# conda env create -f env/environment.yml
# conda activate mirna-fastq-counts

python3 --version
cutadapt --version
bowtie --version
mapper.pl -h
quantifier.pl -h
python3 -m unittest discover -s tests -v
```

`mapper.pl` and `quantifier.pl` are provided by **miRDeep2**; Bowtie must be **Bowtie1**, not Bowtie2. Other miRDeep2 runtime dependencies are required (e.g. RNAfold). Optional `fastqc` produces HTML QC, but the size-distribution reports are always generated. The Conda YAML is a **candidate specification**, not a frozen replica of the original working environment. For publication-quality computational reproducibility, preserve your `conda list --explicit` output and exact tool versions from the working WSL environment; test any newly solved environment with a pilot run.

Inputs remain local, outside Git:

```text
work/
├── data/caudado/       # original caudate FASTQ R1 (R2 retained but not quantified)
├── data/hipocampo/     # original hippocampus FASTQ R1
├── references/
│   ├── mature.fa       # local mature-miRNA FASTA; version MUST be verified
│   ├── hairpin.fa      # local hairpin-miRNA FASTA
│   └── hg38_index.*    # complete Bowtie1 GRCh38 index (6 files)
├── metadata_comun.tsv  # original local metadata, NOT versioned
├── results/            # output folders, NOT versioned
├── reference_cache/    # Bowtie1 indices generated automatically, NOT versioned
└── mirna-fastq-to-counts/  # this repository
```

Example file names inside `metadata/example_metadata.tsv` are **illustrative, not real sample data**. Your actual manifest must contain one row per donor ID and the columns `ID`, `Sample`, `Caudado`, `Hipocampo`, `FASTQ_R1_caudado`, `FASTQ_R1_hipocampo`; entries in the region availability columns must be `SI` or `NO`.

## 2. Preflight (read-only)

From the repository root (`mirna-fastq-to-counts/`), run:

```bash
python3 scripts/pipeline.py plan --region hipocampo \
  --metadata ../metadata_comun.tsv \
  --raw-dir ../data/hipocampo \
  --output ../results/hipocampo_run_001
```

`plan` checks the manifest and required FASTQ paths; it does not create results. Use a **new** output folder. If only some samples are present, specify `--ids A1,A2` so missing files cannot be silently skipped.

## 3. FASTQ → raw counts

For a hippocampus pilot, then a full cohort run:

```bash
python3 scripts/pipeline.py run --region hipocampo \
  --metadata ../metadata_comun.tsv \
  --raw-dir ../data/hipocampo \
  --output ../results/hipocampo_A1_pilot_001 \
  --ids A1 \
  --mature ../references/mature.fa \
  --hairpin ../references/hairpin.fa \
  --bowtie-index ../references/hg38_index

python3 scripts/validate_counts.py --region hipocampo \
  --output ../results/hipocampo_A1_pilot_001
```

After the pilot and input audit pass, omit `--ids` to process all available hippocampus samples into a new directory. The same command with `--region caudado --raw-dir ../data/caudado` uses the caudate override. **Do not substitute exploratory caudate output for SeqPlexing's original matrix in the primary analysis.**

The exact trimming differs by region:

| Parameter | Caudate | Hippocampus |
|---|---|---|
| Adapter at 3′ | `TGGAATTCTCGGGTGCCAAGG` | same |
| 5′/3′ randomer trimming | 4 nt / 4 nt | 0 nt / 0 nt |
| Minimum insert length | 18 nt | 18 nt |
| Untrimmed reads | discarded | discarded |
| Alignment | Bowtie1 GRCh38 | same |
| Annotation | local mature/hairpin FASTA | same |
| Quantification | one count per uniquely resolvable mature-sequence class | same |

The caudate 3′ randomer is removed **after** adapter trimming, in a second Cutadapt pass, before applying the 18-nt minimum. This matters for replicating the measured retention. Hippocampus uses one Cutadapt pass with no fixed randomer trimming. The version of the original FASTA annotation must be frozen and disclosed, rather than inferred from the report's version.

## 3a. Genome reference: use an existing Bowtie1 index or build one

**This is a mandatory alignment input.** The workflow needs a genome assembly in
FASTA format (and its Bowtie **1** index), in addition to the mature/hairpin
miRNA annotation. The genome FASTA, `mature.fa` and `hairpin.fa` are **different
resources**; they must be identified, versioned and made compatible with the
organism. The pipeline does not silently fetch a reference from the internet.

**Option A: reuse a pre-built Bowtie1 index**, as in the original validated
hippocampus runs. Pass its **prefix**, not one individual `.ebwt` file:

```bash
python3 scripts/pipeline.py run --region hipocampo \
  --metadata ../metadata_comun.tsv --raw-dir ../data/hipocampo \
  --output ../results/hipocampo_test_existing_index \
  --mature ../references/mature.fa --hairpin ../references/hairpin.fa \
  --bowtie-index ../references/hg38_index
```

The pipeline requires all six Bowtie1 `.ebwt` (or `.ebwtl`) files, records
SHA256 for them, and marks the assembly identity **unverified** unless a
separate FASTA/provenance record is provided. Do not mix up Bowtie1 and Bowtie2
index formats, or assume that an index called `hg38` has the correct assembly.

**Option B: supply a genome FASTA and let the pipeline build/cache the index**
*before* calling `mapper.pl`:

```bash
python3 scripts/pipeline.py run --region hipocampo \
  --metadata ../metadata_comun.tsv --raw-dir ../data/hipocampo \
  --output ../results/hipocampo_test_built_index \
  --mature ../references/mature.fa --hairpin ../references/hairpin.fa \
  --genome-fasta ../references/GRCh38.fa \
  --genome-assembly GRCh38 \
  --reference-cache ../reference_cache
```

Alternatively, prepare the index **independently once**:

```bash
python3 scripts/reference_index.py \
  --genome-fasta ../references/GRCh38.fa \
  --assembly GRCh38 --cache ../reference_cache
```

The stage checks that FASTA is nonempty and structurally valid, records its
SHA256, verifies `bowtie-build --version`, and runs `bowtie-build` only when
there is no matching cache for the **exact FASTA SHA256 and build version**.
It verifies the six index files and hashes each one. A JSON manifest and
`bowtie-build.log` are saved beside the index, outside Git. A changed or
incomplete cached index is an error, never silently reused or overwritten.
The assembly label (e.g., `GRCh38`) is supplied by the researcher and is **not
itself proof of assembly identity**. Preserve the FASTA download source,
release/patch level, and GTF/FASTA provenance in the study manifest.

For a human reference, building the whole GRCh38 index can need several GB of
RAM, free disk space, and significant time. Test with the real Bowtie1 version
and a pilot sample before claiming equivalence with an earlier run. The
pre-existing v1.2.1 hipocampus results were obtained using an already built
index; the new index-build path has **unit tests only** at this point.

**Planned for Nextflow/Docker:** a dedicated `PREPARE_REFERENCE` dependency
upstream of mapping, with a cached/published index and a pinned container
image. The current package is still a **Python/Conda pipeline**, not a
working Nextflow or Docker distribution.

## 4. Quantification and validation

`quantifier.pl` output can contain multiple precursor rows per mature miRNA. The pipeline instead reconstructs integer abundance from collapsed reads and mature alignments (`count_mature.py`), grouping identical mature sequences. Reads compatible with different sequence classes remain **ambiguous** and are not assigned to a preferred miRNA. The rules are explicit; this is not guaranteed to match the third-party provider's undocumented counting policy.

Outputs from a completed single run:

```text
results/hipocampo_run_001/
├── counts_hipocampo.tsv
├── miRNA_features.tsv
├── quantification_qc_hipocampo.tsv
├── ambiguous_mature_assignments_hipocampo.tsv
├── provenance.json
├── metadata_snapshot.tsv
├── config_snapshot.json
└── samples/<ID>/... (trimmed reads, collapsed FASTA, ARF, logs and length profiles)
```

Run `scripts/validate_counts.py` **for every batch**. The validation checks that the total collapsed abundance is partitioned into uniquely assigned, ambiguous, outside-mature-window and non-precursor-aligned reads, and that each matrix column sums to the uniquely assigned abundance. It does not prove the absence of all library biases or establish agreement with SeqPlexing.

## 5. Consolidate batches without changing counts

If the run was divided into separate output folders, pass the **original batch directories in the intended sample order** to `merge_batches.py`:

```bash
python3 scripts/merge_batches.py --region hipocampo \
  --batch ../results/hipocampo_A1_pilot_001 \
  --batch ../results/hipocampo_A2_A9_001 \
  --batch ../results/hipocampo_A10_A17_001 \
  --batch ../results/hipocampo_B1_B7_001 \
  --batch ../results/hipocampo_B8_B15_001 \
  --batch ../results/hipocampo_C1_C11_001 \
  --expected-samples 38 --expected-features 2632 \
  --output ../results/hipocampo_38_merged_001
```

The tool rejects duplicates, missing expected counts, incompatible feature IDs/order, malformed/non-integer/negative counts and pre-existing destination folders. It **reopens the final matrix and compares every cell** to its source, generating `manifest_provenance.tsv` (sample, source matrix, source SHA256, per-sample sum) and `sha256sums.txt`. Optional `--sample-order` accepts a UTF-8 text file with one sample ID per line.

**Important:** This new reusable merger is tested against synthetic data in this package. The original 38-sample merge was performed and validated with an earlier one-off consolidation script; this new CLI has not yet been rerun against those private files.

## 6. Record versions and file checksums

Hash references and optionally every FASTQ locally before a release:

```bash
python3 scripts/record_checksums.py --file ../references/mature.fa \
  --file ../references/hairpin.fa \
  --bowtie-index ../references/hg38_index \
  --output ../results/reference_sha256.tsv

conda list --explicit > ../results/local_env.explicit.txt
```

For FASTQ hashes, repeat `--file` for each original file or use the delivered vendor MD5 manifest as a *separate* provenance record. Checksum outputs may reveal local private paths: keep them outside the public repository.

## 7. Testing and limits

```bash
python3 -m unittest discover -s tests -v
python3 -m compileall -q scripts tests
```

GitHub Actions executes **only unit tests on synthetic data**. It does not run large-file bioinformatics tools, verify the source of GRCh38/miRBase references, access protected samples or establish end-to-end equivalence with the original WSL run. A full reproducibility release also requires locked software versions, original reference checksums and at least one pilot processed end to end after any code or environment change.

For the thesis methods, see [docs/METHODS.md](docs/METHODS.md). For substantive comparisons across regions, note that caudate is supplier-quantified by miRNA identifier and hippocampus is locally quantified by mature-sequence equivalence classes; they **must not** be directly joined by row label without an explicit sequence-level harmonisation and assessment of the confounding between region and technical workflow.

## Publication status

The source code and synthetic examples are designed to be shareable. The original data, reference FASTA files, local matrix, sample metadata and related reports are **not included**. No licence has been granted or chosen for this repository; add an appropriate `LICENSE` file only after confirming rights with the research group. The provider's report must be cited separately if its methods are referenced in a manuscript.