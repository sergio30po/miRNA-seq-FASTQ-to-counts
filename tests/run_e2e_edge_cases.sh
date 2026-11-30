#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

fixture="$PWD/tests/fixtures/e2e"
output=$(mktemp -d "${TMPDIR:-/tmp}/mirna-edge-XXXXXX")
image="${MIRNA_TEST_IMAGE:-mirna-fastq-counts:local}"

mkdir "$output/reads" "$output/invalid"

echo "Directorio de validación: $output"

echo "=== 1. Generación de FASTQ sintéticos ==="

python3 - "$output" "$fixture" <<'PY'
import sys
from pathlib import Path

base = Path(sys.argv[1])
fixture = Path(sys.argv[2])

mature = "".join(
    line.strip()
    for line in (fixture / "refs/mature.fa").read_text().splitlines()
    if not line.startswith(">")
)

adapter = "TGGAATTCTCGGGTGCCAAGG"

def read(insert, left="ACGT", right="TGCA"):
    return left + insert + right + adapter

def write_fastq(path, sequences):
    with path.open("w") as f:
        for i, sequence in enumerate(sequences, 1):
            f.write(
                f"@{path.stem}_{i}\n"
                f"{sequence}\n+\n"
                f"{'I' * len(sequence)}\n"
            )

# Alpha: cinco lecturas válidas distribuidas en dos carriles,
# una lectura demasiado corta y otra sin adaptador.
write_fastq(
    base / "reads/alpha_L001_R1_001.fastq",
    [read(mature)] * 3 + [read(mature[:17])]
)

write_fastq(
    base / "reads/alpha_L002_R1_001.fastq",
    [read(mature, "GGTT", "CCAA")] * 2 + ["C" * 29]
)

# Beta: cuatro lecturas válidas.
write_fastq(
    base / "reads/beta_L001_R1_001.fastq",
    [read(mature, "TTGG", "AACC")] * 4
)

# R2 deliberadamente cuantificable si se seleccionase por error.
write_fastq(
    base / "reads/alpha_L001_R2_001.fastq",
    [read(mature)] * 10
)

# FASTQ truncado: falta la línea de calidad.
(base / "invalid/broken_R1.fastq").write_text(
    "@broken\nACGTACGT\n+\n"
)

print("Datos sintéticos generados")
PY

run_pipeline() {
    python3 bin/run_docker.py \
        --image "$image" \
        --fastq-dir "$1" \
        --mature "$fixture/refs/mature.fa" \
        --hairpin "$fixture/refs/hairpin.fa" \
        --genome-fasta "$fixture/refs/genome.fa" \
        --randomer-5prime 4 \
        --randomer-3prime 4 \
        --species hsa \
        --min-length 18 \
        --threads 2 \
        --output "$2"
}

echo "=== 2. Cuantificación de múltiples muestras ==="

run_pipeline "$output/reads" "$output/valid"

python3 scripts/validate_counts.py \
    --output "$output/valid"

echo "=== 3. Comprobación de resultados esperados ==="

python3 - "$output/valid" <<'PY'
import csv
import json
import sys
from pathlib import Path

base = Path(sys.argv[1])

with (base / "counts.tsv").open() as f:
    rows = list(csv.reader(f, delimiter="\t"))

assert rows == [
    ["miRNA", "alpha", "beta"],
    ["hsa-miR-99999-5p", "5", "4"]
], rows

with (base / "sample_manifest.tsv").open() as f:
    manifest = list(csv.DictReader(f, delimiter="\t"))

assert len(manifest) == 3
assert all("_R1_" in row["fastq_r1"] for row in manifest)
assert sum(row["sample_id"] == "alpha" for row in manifest) == 2

def total_lengths(sample, filename):
    path = base / "samples" / sample / filename
    with path.open() as f:
        return sum(
            int(row["reads"])
            for row in csv.DictReader(f, delimiter="\t")
        )

assert total_lengths("alpha", "raw_lengths.tsv") == 7
assert total_lengths("alpha", "trimmed_lengths.tsv") == 5
assert total_lengths("beta", "raw_lengths.tsv") == 4
assert total_lengths("beta", "trimmed_lengths.tsv") == 4

provenance = json.loads(
    (base / "provenance.json").read_text()
)

assert provenance["status"] == "COMPLETED"
assert provenance["validated_counts"] is True

print("Randomers 4/4: PASS")
print("Multiples muestras: PASS")
print("Multiples carriles: PASS")
print("Exclusion R2: PASS")
print("Filtrado de lecturas: PASS")
print("Procedencia COMPLETED: PASS")
PY

echo "=== 4. Rechazo de FASTQ truncado ==="

if run_pipeline "$output/invalid" "$output/rejected" \
    > "$output/invalid.log" 2>&1
then
    echo "FAIL: FASTQ truncado aceptado"
    exit 1
fi

grep -Fq "Registro FASTQ inválido o truncado" \
    "$output/invalid.log"

python3 - "$output/rejected" <<'PY'
import json
import sys
from pathlib import Path

base = Path(sys.argv[1])

assert not (base / "counts.tsv").exists()

provenance = json.loads(
    (base / "provenance.json").read_text()
)

assert provenance["status"] != "COMPLETED"

print("Rechazo de FASTQ truncado: PASS")
PY

echo "=== 5. Proteccion frente a sobrescritura ==="

before=$(sha256sum "$output/valid/counts.tsv")

if run_pipeline "$output/reads" "$output/valid" \
    > "$output/overwrite.log" 2>&1
then
    echo "FAIL: salida existente aceptada"
    exit 1
fi

grep -Fq "Output path already exists" "$output/overwrite.log"

after=$(sha256sum "$output/valid/counts.tsv")
test "$before" = "$after"

echo "Proteccion frente a sobrescritura: PASS"

echo "EXTENDED E2E VALIDATION: PASS"
echo "Resultados conservados en: $output"
