# Computational methods and explicit limitations

## Intended use

This is a configurable FASTQ-R1-to-counts pipeline for **known mature-miRNA** quantification from compatible small-RNA libraries. It has no built-in cohort assignments, tissues, treatment groups or biological contrasts.

## Inputs

The user supplies R1 FASTQ files (GZIP-compressed or plain) and two compatible miRNA FASTA references (`mature.fa` and `hairpin.fa`). A reference genome must be provided either as a Bowtie1 index prefix or as a local FASTA from which the pipeline will build/cache an index using Bowtie1. Genome assembly labels are descriptive: identity is established by the reference's origin and recorded checksums, not by its filename. Species (miRBase prefix) is configurable.

Samples are discovered from FASTQ filenames using a configurable pattern and capture regex, or read from a two-column `sample_id,fastq_r1` manifest. When multiple R1 files map to the same sample, their complete read records are pooled into a temporary FASTQ; they must represent technical lanes of **one biological sample**, not independent specimens. Original FASTQ files remain unchanged. Sample names are validated as safe result directory components.

## Processing

1. **Read-only preflight:** check source files, sample identifiers, expected reference inputs and new output destination.
2. **Quality control:** validate four-line FASTQ records and sequence/quality length equality; record raw read-length distribution. Optional FastQC produces sequence-quality reports. Stop with a nonzero exit code on unreadable/truncated input.
3. **Cutadapt:** trim fixed 5′ randomers *if configured*, and optional anchored 5′ and 3′ adapters. Remove a fixed 3′ randomer only *after* 3′ adapter trimming. Apply the user-defined minimum/maximum insert length after these operations and optionally discard untrimmed reads. Profile retained insert lengths; preserve Cutadapt logs.
4. **Mapper (`miRDeep2 mapper.pl`):** collapse identical inserts while retaining their abundance; align collapsed sequences against the genome with Bowtie1, preserving FASTA and alignment records (ARF). An isolated, whitespace-free symlink prefix prevents path quoting failures inside `mapper.pl`.
5. **Annotation (`miRDeep2 quantifier.pl`):** annotate collapsed reads with mature and hairpin miRNA FASTA references selected by the investigator. Preserve its reports and alignment intermediates.
6. **Unambiguous mature-sequence quantification:** collapse identical mature reference sequences into equivalence classes. Count each collapsed read by its recorded abundance only once when assignments resolve to exactly one mature sequence class, regardless of how many precursor loci encode that mature sequence. Reads mapping to more than one distinct class are audited as ambiguous rather than assigned arbitrarily. No normalized/RPM or expression-filtered values are substituted for raw counts.
7. **Conservation check:** ensure that the collapsed read abundance is accounted for among uniquely assigned, ambiguous, outside mature intervals and no-precursor-alignment categories. Ensure each raw count matrix column sums to uniquely assigned reads and ambiguity details agree. A failed check prevents marking the run as completed.

## Output and traceability

The main output `counts.tsv` has rows of mature-sequence-equivalence classes and columns of user samples, with integer raw counts. The output also includes `miRNA_features.tsv`, `quantification_qc.tsv`, `ambiguous_mature_assignments.tsv`, raw/trimmed length distributions, optional FastQC, sample manifest with input SHA256, software versions, parameters, genome index checksums, FASTA checksums and complete stage logs. New runs cannot overwrite preexisting output folders.

## Validation status and limits

Unit tests cover sample discovery, multi-lane input grouping, configuration overrides, trimming order, matrix integrity, reference caching and numerical conservation with synthetic data. **No complete real-data end-to-end test of the new generic interface has been reported.** Tool versions in `env/environment.yml` are not yet a pinned reproducibility lockfile. No Nextflow process graph or Docker image has been validated. The pipeline does not infer library chemistry, orient R2, remove PCR duplicates using UMIs, count all small-RNA biotypes, or perform differential expression.

Appropriate use requires the analyst to validate read orientation, adapter sequences, randomer/UMI architecture, miRNA reference releases, genome compatibility and potential multi-mapping assumptions for each sequencing protocol. Count matrices made under different policies cannot automatically be assumed directly comparable.

## Containerized execution

The Docker image installs the dependencies from `env/environment.yml` and runs the same Python code as the native workflow. The host-side launcher binds FASTQ, annotation FASTA and genome FASTA/index read-only, uses a persistent directory for verified Bowtie1 indices, and fails when the requested output already exists. The optional Nextflow profile stages the input reads, scripts and references into one isolated process and publishes a complete results folder. Neither interface silently changes the count policy described above.

The YAML specification and Docker base image tag must be locked to a resolved package manifest and immutable image digest before claiming byte-for-byte reproducibility across platforms. The first independent end-to-end run with Docker/Nextflow is still subject to the acceptance tests in `docs/VALIDATION.md`.