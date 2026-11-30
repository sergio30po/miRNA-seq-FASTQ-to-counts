# Validation and release checklist

## Checks that can run without reference downloads

```bash
python3 -m unittest discover -s tests -v
python3 -m compileall -q scripts bin tests
```

These unit tests exercise data-independent configuration, file discovery, sample/lane grouping, read-length parsing, adapter/randomer order, Bowtie1 index caching, mature-sequence count conservation, matrix merging and Docker launcher argument construction. They do **not** execute Cutadapt/miRDeep2/Bowtie1 against real sequencing data.

## Container and functional verification

Build and test the locked environment using:

- `docker build --platform linux/amd64 -t mirna-fastq-counts:local .`
- `bash tests/run_e2e.sh`
- `bash tests/run_e2e_edge_cases.sh`

### Validation coverage

| Test | Coverage |
| --- | --- |
| Python unit tests | Automated |
| Docker construction and tool availability | Automated |
| Nextflow staging | Automated |
| Expected synthetic counts | Automated |
| Docker/Nextflow output equivalence | Automated |
| Randomer trimming and multiple lanes | Automated |
| Multiple samples and R2 exclusion | Automated |
| Invalid FASTQ rejection | Automated |
| Output protection | Automated |
| Runtime provenance | Automated |
| Bowtie1 cache and supplied-index equivalence | Locally validated |
| Dependency-lock reconstruction | Locally validated |

The explicit lockfile records 133 packages and their resolved builds.
The base image is pinned by digest.

These checks establish reproducibility under the tested Linux amd64
environment. They do not imply identical behaviour across arbitrary
platforms or experimental protocols.

## Dataset-specific scientific validation

1. Check that mature and hairpin FASTA files refer to the same documented miRNA release and organism, and that their sequences are compatible with the genome reference. Preserve source URLs and SHA256 checksums.
2. Validate library orientation, adapter sequence and randomer/UMI architecture on an independent pilot; an R2 file is never automatically used for quantification.
3. Run the **Docker launcher** on a representative pilot FASTQ, including FastQC. Check the sample manifest, raw/trimmed read-length distributions, Cutadapt logs, mapping, quantifier outputs, conservation and matrix.
4. Test both supported genome reference modes: build a complete Bowtie1 index from the chosen genome FASTA, then reuse its validated cache; also test a supplied six-part Bowtie1 index.
5. Run the same pilot using **Nextflow with `-profile docker`**, compare `counts.tsv` byte-for-byte against the direct Docker run, and validate the completed outputs. Repeat with `-resume` and verify that the workflow does not recompute unchanged tasks.
6. Test multiple samples, multiple sequencing lanes, nonstandard filename patterns and intentionally corrupted/truncated FASTQ. Confirm that errors are explicit, that failures do not produce `COMPLETED` provenance, and that existing outputs are not overwritten.
7. Archive the exact container digest, FASTQ/FASTA hashes, Bowtie1 index hashes, configuration snapshots, pipeline commit SHA and validation reports. Archive these records separately for each scientific analysis.

Passing synthetic tests alone cannot certify full runtime reproducibility or universal compatibility with every small-RNA library. In particular, UMI deduplication, adapter-less libraries, paired-end assembly, de novo miRNA discovery, and differential expression require additional methods.