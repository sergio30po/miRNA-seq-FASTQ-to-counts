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

The software has undergone unit testing and synthetic end-to-end
validation using Docker and Nextflow.

Functional checks cover fixed randomer trimming, multiple samples,
multiple sequencing lanes, R2 exclusion, read filtering, invalid FASTQ
rejection, count conservation and output protection.

Genome index construction, cache reuse and supplied Bowtie1 indices
have produced identical quantification outputs in local synthetic tests.

The pipeline does not infer library chemistry, assemble paired-end
reads, perform UMI-aware deduplication, quantify all small-RNA biotypes,
discover novel miRNAs or perform differential expression.

Appropriate use requires validation of library orientation, adapters,
randomer architecture, reference releases and genome compatibility.

## Containerized execution

The validated Docker environment uses Linux amd64, a digest-pinned
Micromamba base image and 133 resolved packages recorded in
`env/linux-64.explicit.txt`.

Principal software versions:

| Software | Version |
| --- | --- |
| Python | 3.11.18 |
| Cutadapt | 5.2 |
| Bowtie1 | 1.3.1 |
| miRDeep2 | 2.0.1.3 |
| ViennaRNA | 2.8.0 |
| FastQC | 0.12.1 |
| Nextflow | 25.10.2 |

The Docker launcher uses read-only input mounts and executes the
resolved local image ID. Nextflow stages inputs and scripts into one
cohort-level task and records the container reference.

Runtime provenance includes tool versions and builds, Python version,
dependency-lock checksum, source-code checksums and, for the direct
Docker launcher, the resolved local image ID.

For Nextflow, the exact image ID should be recorded separately.
Reusing a mutable image tag does not establish immutable runtime identity.

The optional Conda environment remains dynamically resolved.
