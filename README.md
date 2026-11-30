# miRNA-seq FASTQ-to-counts

A configurable workflow for quantifying **known mature miRNAs from compatible small-RNA-seq FASTQ files**. It is independent of the sampled tissue, organism, experimental group, and study design. The input samples are discovered from filenames or an optional minimal sample manifest; no phenotype or patient information is required.

The workflow uses **Cutadapt**, **miRDeep2** (`mapper.pl`, `quantifier.pl`) and **Bowtie 1**. It creates an integer raw-count matrix, detailed quality-control files and provenance records. Identical mature miRNA sequences are treated as one feature; ambiguously assigned reads are reported separately and are not assigned to a feature.

**Supported:** single-end R1 miRNA/small-RNA libraries whose adapter/randomer structure is known, compatible mature/hairpin miRNA references, and an uncompressed genome FASTA or existing Bowtie1 index. Paired-end files can be present in the input directory, but only **R1** is analysed. **Not supported automatically:** UMI deduplication, merged paired-end reads, novel miRNA discovery, other small-RNA classes, or differential expression. These require separate methods and must not be inferred from the FASTQ filename.

## Quick start: Docker

**Prerequisites:** Docker Engine/Desktop (with Linux containers), Python 3 on the host and enough RAM/disk for genome indexing and the input FASTQ files. The container is built locally using a digest-pinned base image and an explicit lockfile containing 133 resolved packages for Linux amd64. Only synthetic test data are distributed with the repository.

```bash
# Run once after cloning the repository
git clone https://github.com/sergio30po/miRNA-seq-FASTQ-to-counts.git
cd miRNA-seq-FASTQ-to-counts
docker build --platform linux/amd64 -t mirna-fastq-counts:local .
```

Make sure you have your FASTQ directory, a suitable **uncompressed genomic FASTA**, and matching miRNA mature/hairpin FASTA references. Then run:

```bash
python3 bin/run_docker.py \
  --fastq-dir /data/my_fastq \
  --mature /data/references/mature.fa \
  --hairpin /data/references/hairpin.fa \
  --genome-fasta /data/references/genome.fa \
  --output /data/count_results \
  --fastqc
```

This invokes Docker with **read-only mounts** for FASTQ and references. It creates `/data/count_results` and a persistent `/data/reference_cache` containing the Bowtie1 index built from the exact genomic FASTA. Both the input directory and the output's **parent directory** must already exist. The output target must be new; nothing is silently overwritten.

To inspect the Docker command without running it, add `--dry-run`. If you already have a complete Bowtie1 index, replace `--genome-fasta /data/references/genome.fa` with `--bowtie-index /data/references/genome_index_prefix`. The six `.ebwt` (or `.ebwtl`) files must be present.

### Configure your library

Edit `config/pipeline.json`, or override parameters using `--adapter-3prime`, `--adapter-5prime`, `--randomer-5prime`, `--randomer-3prime`, `--min-length`, `--max-length`, `--species`, `--threads`, `--fastq-pattern`, `--sample-regex`, and `--ids`.

```bash
python3 bin/run_docker.py \
  --fastq-dir /data/my_fastq \
  --mature /data/references/mature.fa \
  --hairpin /data/references/hairpin.fa \
  --bowtie-index /data/references/index_prefix \
  --adapter-3prime TGGAATTCTCGGGTGCCAAGG \
  --randomer-5prime 0 --randomer-3prime 0 \
  --min-length 18 --species hsa \
  --output /data/count_results
```

The adapter and `hsa` values in the example/configuration are **examples, not universal defaults for every protocol**. Verify the kit's chemistry and the organism. The randomer parameters represent *fixed bases to trim*, not UMI-aware deduplication.

For file names not following the standard Illumina `sample_L001_R1_001.fastq.gz` style, use `--fastq-pattern` and `--sample-regex`, or provide an explicit `--metadata` table containing two columns: `sample_id,fastq_r1` (TSV/CSV). Repeated sample IDs indicate distinct sequencing lanes belonging to the *same biological sample*. Do not merge biological replicates.

## Optional: Nextflow + Docker

Nextflow manages the run and enables `-resume` after interruptions, using the **same Python pipeline inside the same Docker image**. Install Nextflow 25.10.2 (validated version; Java required), build the image once as shown above, and run from the repository root:

```bash
nextflow run main.nf -profile docker \
  --fastq_dir /data/my_fastq \
  --mature /data/references/mature.fa \
  --hairpin /data/references/hairpin.fa \
  --genome_fasta /data/references/genome.fa \
  --outdir /data/nf_output \
  -resume
```

Alternatively, use `--bowtie_index /data/references/index_prefix`, or `--fastq_glob '/data/reads/*R1*.fastq.gz'` in place of `--fastq_dir`. Nextflow parameters can override the configuration using underscore names, for example `--randomer_5prime 4 --adapter_3prime ACGT...`. The Nextflow profile uses the locally built `mirna-fastq-counts:local` image; if you change the image name, edit `nextflow.config` accordingly. The current graph performs **one task for the full cohort**, not parallel tasks for each sample. Large datasets require sufficient working storage.

If Docker is unavailable, you can use `-profile conda` after installing Conda/Mamba, or run the Python script directly with the environment described in `env/environment.yml` (on Linux/WSL2). These routes are not equivalent to a tested, locked binary image until their dependency resolution and versions are recorded.

## Inputs, defaults and sample discovery

| Input | Required? | Notes |
| --- | --- | --- |
| R1 FASTQ directory | Yes | `.fastq[.gz]` or `.fq[.gz]`; standard R1 files selected when R2 is also present |
| Mature miRNA FASTA | Yes | e.g. a documented miRBase release, species prefix must match |
| Hairpin miRNA FASTA | Yes | Same miRNA annotation release as the mature FASTA |
| Genome FASTA or Bowtie1 index | Yes, exactly one | Genome identity should be backed by source/checksum, not only assembly label |
| `config/pipeline.json` | Included and editable | Adapter, randomers, lengths, species, threads |
| Minimal sample manifest | No | Required only when file-name autodiscovery is insufficient |

The default length cutoff is 18 nt; 3′ adapter is `TGGAATTCTCGGGTGCCAAGG`; fixed 5′ and 3′ randomer trimming is disabled. **Do not assume these values fit your library.** Use raw length/adapter QC and the manufacturer protocol to set them.

The workflow validates FASTQ record structures and sample IDs, trims adapter/randomers, profiles read lengths, optionally runs FastQC before and after trimming, collapses and maps unique reads via miRDeep2/Bowtie1, quantifies annotated miRNAs and checks count conservation.

## Results

The output directory includes:

```text
count_results/
├── counts.tsv                         # mature-sequence feature x sample, integer counts
├── miRNA_features.tsv                 # feature identifiers and mature sequence annotations
├── sample_manifest.tsv                # FASTQ paths and SHA256 checksums
├── quantification_qc.tsv              # assigned, ambiguous, unassigned counts
├── ambiguous_mature_assignments.tsv
├── provenance.json                    # reference hashes, tool builds, runtime identity, parameters, status
├── config_snapshot.json
└── samples/<sample_id>/
    ├── raw_lengths.tsv
    ├── trimmed_lengths.tsv
    ├── trimmed.fastq.gz
    ├── mapped/
    ├── quantifier/
    ├── logs/
    └── fastqc/                        # when --fastqc was enabled
```

The run is marked `COMPLETED` only after checks of the matrix and conservation of collapsed-read counts pass. A failed run leaves diagnostic files and is not marked complete. For Nextflow, the above directory is published under `<outdir>/results/`.

The raw integer counts are suitable inputs for downstream statistical analysis after appropriate sample QC and modelling, **not** a normalized expression matrix. Different aligners, annotation releases or ambiguity policies may produce different counts.

## Tests and reproducibility

```bash
python3 -m unittest discover -s tests -v
python3 -m compileall -q scripts bin tests
```

GitHub Actions runs unit tests, container builds, Nextflow staging tests
and complete synthetic end-to-end quantification.

Functional validation scripts:

- `bash tests/run_e2e.sh`
- `bash tests/run_e2e_edge_cases.sh`

These tests cover:

- Exact expected mature-miRNA counts.
- Byte-identical Docker and Nextflow quantification outputs.
- Fixed randomer trimming (0/0 and 4/4).
- Multiple samples and sequencing lanes.
- Automatic R2 exclusion and read-length filtering.
- Rejection of truncated FASTQ files.
- Protection against output overwriting.
- Count conservation and runtime provenance.

The Docker environment is locked through `env/linux-64.explicit.txt`.
The native and Nextflow Conda routes use `env/environment.yml` and do
not currently provide the same dependency-locking guarantees.

Synthetic validation establishes software behaviour under the tested
conditions, not universal analytical validity across library protocols.

See [methods](docs/METHODS.md) and [validation](docs/VALIDATION.md)
for additional details and acceptance criteria.
