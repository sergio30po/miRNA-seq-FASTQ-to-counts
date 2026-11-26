# Validation record

## Scientific processing completed outside this repository

The investigator ran the original unified pipeline **v1.2.1** on hippocampus
R1 FASTQs from 38 samples in WSL2 (six batches). Every batch produced
`Validación de conservación: OK`. The investigator then merged the original
matrices with a prior one-off script; the reported result was 2,632 mature-
sequence features × 38 samples and 410,398,447 integer raw counts. The prior
merge reopened the output and compared every value to its input; reported
SHA256: `3e100a5a3a2b151ed78f4c2497a5f0d872df8dc7b3df94393e2db6d0e36599f5`.

These facts are **reported results from the original data-processing session**.
The corresponding FASTQs, references, full count matrix and data-dependent
logs are not included in the public-facing repository. The absence of those
materials prevents an independent full re-run here.

## Checks executed on the GitHub-ready package

Executed on 2026-11-26 in an isolated working container:

- `python3 -m unittest discover -s tests -v`: **27 passing** unit tests,
  including original counting, metadata validation and stage orchestration
  with mocked external binaries, plus new synthetic merger/checksum tests.
- `python3 -m compileall -q scripts tests`: **passed**.
- Reviewed the packaged tree to exclude original research metadata and
  raw/intermediate data.

## Remaining acceptance checks before public release or citation

1. Execute **one full FASTQ pilot** using the frozen environment and the exact
   reference FASTA/index against a newly created results directory.
2. Record versions (`conda list --explicit`, Bowtie1, Cutadapt, miRDeep2,
   ViennaRNA), reference origin/versions and SHA256, and the software commit.
3. On the investigator's computer, re-run the new `merge_batches.py` against
   the six existing batch matrices into a *new* output folder and compare
   the matrix to the originally published local file, allowing for possible
   differences in sample order or line endings. For exact equivalence, use a
   `--sample-order` file containing the original column order and compare all
   cell values, not just the whole-file SHA256.
4. Inspect the Git staging area before any push. Never include confidential
   sample manifests or absolute file paths containing personal information.
5. Verify whether the laboratory authorises the chosen licence, repository
   visibility and disclosure of methods/results before publishing publicly.

GitHub Actions deliberately checks only synthetic pure-Python tests. It does
not claim to test the external executables or the scientific reference data.