#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

fixture="$PWD/tests/fixtures/e2e"
output=$(mktemp -d "${TMPDIR:-/tmp}/mirna-e2e-XXXXXX")

echo "Directorio de validación: $output"

echo "=== 1. Docker ==="

python3 bin/run_docker.py \
    --fastq-dir "$fixture/reads" \
    --mature "$fixture/refs/mature.fa" \
    --hairpin "$fixture/refs/hairpin.fa" \
    --genome-fasta "$fixture/refs/genome.fa" \
    --species hsa \
    --randomer-5prime 0 \
    --randomer-3prime 0 \
    --threads 2 \
    --fastqc \
    --output "$output/docker"

echo "=== 2. Nextflow ==="

nextflow run main.nf -profile docker \
    --fastq_dir "$fixture/reads" \
    --mature "$fixture/refs/mature.fa" \
    --hairpin "$fixture/refs/hairpin.fa" \
    --genome_fasta "$fixture/refs/genome.fa" \
    --species hsa \
    --randomer_5prime 0 \
    --randomer_3prime 0 \
    --threads 2 \
    --fastqc true \
    --outdir "$output/nextflow" \
    -work-dir "$output/work"

echo "=== 3. Validación de conservación ==="

python3 scripts/validate_counts.py \
    --output "$output/docker"

python3 scripts/validate_counts.py \
    --output "$output/nextflow/results"

echo "=== 4. Validación de resultados esperados ==="

python3 - "$output/docker" <<'PY'
import csv
import sys
from pathlib import Path

base = Path(sys.argv[1])

with (base / "counts.tsv").open() as f:
    rows = list(csv.reader(f, delimiter="\t"))

assert rows == [
    ["miRNA", "synthetic"],
    ["hsa-miR-99999-5p", "10"]
], f"Counts inesperados: {rows}"

with (base / "quantification_qc.tsv").open() as f:
    qc = list(csv.DictReader(f, delimiter="\t"))

assert len(qc) == 1
assert qc[0]["sample_id"] == "synthetic"
assert int(qc[0]["collapsed_total_reads"]) == 10
assert int(qc[0]["collapsed_unique_sequences"]) == 1
assert int(qc[0]["reads_assigned_unambiguously"]) == 10
assert int(qc[0]["reads_ambiguous_different_mature"]) == 0

print("Resultados esperados: PASS")
PY

echo "=== 5. Equivalencia Docker / Nextflow ==="

for file in \
    counts.tsv \
    quantification_qc.tsv \
    miRNA_features.tsv \
    ambiguous_mature_assignments.tsv
do
    cmp "$output/docker/$file" \
        "$output/nextflow/results/$file"

    echo "$file: PASS"
done

echo "=== 6. Validacion de procedencia ==="

image_id=$(docker image inspect mirna-fastq-counts:local --format '{{.Id}}')

python3 - "$output" "$image_id" <<'PROVENANCE'
import hashlib
import json
import sys
from pathlib import Path

base = Path(sys.argv[1])

expected = {
    "cutadapt": "cutadapt 5.2 (py311hc303176_2)",
    "mapper.pl": "mirdeep2 2.0.1.3 (hdfd78af_2)",
    "quantifier.pl": "mirdeep2 2.0.1.3 (hdfd78af_2)",
    "bowtie": "bowtie 1.3.1 (hb82490e_11)",
    "bowtie-build": "bowtie 1.3.1 (hb82490e_11)",
    "fastqc": "fastqc 0.12.1 (hdfd78af_0)"
}

for mode in ("docker", "nextflow/results"):
    p = json.loads(
        (base / mode / "provenance.json").read_text()
    )

    assert p["status"] == "COMPLETED"
    assert p["validated_counts"] is True
    assert p["tools"] == expected, p["tools"]

    runtime = p["runtime"]

    lock_hash = hashlib.sha256(
        Path("env/linux-64.explicit.txt").read_bytes()
    ).hexdigest()

    assert runtime["python_version"] == "3.11.18"
    assert runtime["dependency_lock_sha256"] == lock_hash
    assert runtime["container_reference"] == "mirna-fastq-counts:local"

    if mode == "docker":
        assert runtime["container_image_id"] == sys.argv[2]
    else:
        assert runtime["container_image_id"] is None

    print(f"{mode}: PROVENANCE PASS")
PROVENANCE

echo "END-TO-END VALIDATION: PASS"
echo "Resultados conservados en: $output"
