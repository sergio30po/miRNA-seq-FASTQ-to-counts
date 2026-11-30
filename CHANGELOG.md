# Changelog

All notable changes to this project will be documented in this file.

## [1.0.0] - 2026-11-30

### Added

- Configurable FASTQ R1 to mature-miRNA raw-count workflow.
- Automatic sample discovery and optional sample manifests.
- Multi-lane FASTQ processing.
- Configurable adapter and fixed randomer trimming.
- Known mature-miRNA quantification using miRDeep2 and Bowtie1.
- Mature-sequence equivalence classes and ambiguity reporting.
- Bowtie1 index construction, verified caching and existing index support.
- Docker launcher and Nextflow DSL2 workflow.
- Explicit Linux amd64 dependency lockfile.
- Automatic input, reference, source and output checksums.
- Software version, package build and runtime provenance.
- Count conservation checks and output overwrite protection.
- Batch count-matrix merging and checksum utilities.
- Unit tests and synthetic end-to-end validation.
- Continuous integration through GitHub Actions.
- Technical documentation and dataset-specific validation guidelines.

### Validated

- Exact expected synthetic counts.
- Docker and Nextflow output equivalence.
- Randomer trimming with 0/0 and 4/4 configurations.
- Multiple samples and sequencing lanes.
- R2 exclusion and insert-length filtering.
- Rejection of truncated FASTQ records.
- Bowtie1 cache reuse and supplied-index equivalence.
- Runtime provenance and dependency-lock integrity.

### Known limitations

- The locked Docker environment targets Linux amd64.
- Nextflow executes one cohort-level quantification task.
- Nextflow does not automatically resolve the exact local image ID.
- The optional Conda environment is dynamically resolved.
- No UMI-aware deduplication or paired-end read assembly.
- No novel miRNA discovery or differential expression.
- Dataset-specific scientific validation remains necessary.
