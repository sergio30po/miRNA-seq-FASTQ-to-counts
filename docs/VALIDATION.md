# Validation and release checklist

## Automated checks

Run locally from the repository root:

```bash
python3 -m unittest discover -s tests -v
python3 -m compileall -q scripts tests
```

GitHub Actions runs those same pure-Python checks using synthetic data, without original biological sequences. Unit tests include synthetic sample manifests, FASTQ name discovery, lane pooling, adapter/randomer order, feature counting, assignment conservation, Bowtie1 reference-cache checks, and count matrix merging.

## Real-data acceptance tests pending

1. Resolve `env/environment.yml` on Linux/WSL2, archive exact versions (`conda list --explicit`) and the versions of Cutadapt, Bowtie1 and miRDeep2.
2. Obtain and verify a suitable genome FASTA (or a verified Bowtie1 index), mature-miRNA and hairpin-miRNA FASTA references. Record origin, assembly/annotation releases and SHA256 checksums.
3. Run `plan` with a folder containing R1 and R2 mates; confirm that only R1 is selected and that all expected samples are detected. Check that multi-lane FASTQ aggregation is biologically appropriate.
4. Run `run` on a small real pilot, and inspect adapter removal, insert-length distributions, Bowtie1 alignment, quantification, conservation summary and raw count matrix. Compare against the previous validated pipeline when identical inputs and parameters are available.
5. For reference indexing, test a complete real genome build and cache reuse; confirm there is sufficient disk space and RAM. Never infer assembly identity from a label alone.
6. Verify a completed cohort and any batch-merging outputs by checking input/output sample IDs, feature set, per-sample sums and all individual raw counts.
7. Freeze a release/tag after those acceptance checks. No full-run equivalence or Nextflow/Docker reproducibility is claimed until exercised and recorded.

Do not publish real participant metadata, FASTQ, analyses or reference copies without authorization.