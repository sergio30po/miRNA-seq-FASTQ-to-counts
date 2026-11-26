#!/usr/bin/env python3
"""Consolidate FASTQ→counts batches without changing any raw count value.

The batch files must have the same ordered feature IDs and disjoint sample IDs.
All outputs are placed in a new directory, published only after validation.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import re
import shutil
import tempfile
from pathlib import Path

COUNT_RE = re.compile(r"^[0-9]+$")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_batch(path: Path) -> tuple[str, list[str], list[str], dict[str, list[str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Matriz de lote ausente: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2 or not header[0].strip():
            raise ValueError(f"Cabecera inválida: {path}")
        sample_ids = header[1:]
        if any(not sid.strip() or sid != sid.strip() for sid in sample_ids):
            raise ValueError(f"ID de muestra vacío o con espacios: {path}")
        if len(set(sample_ids)) != len(sample_ids):
            raise ValueError(f"ID de muestra duplicado en {path}")

        feature_ids: list[str] = []
        columns = {sid: [] for sid in sample_ids}
        feature_set: set[str] = set()
        for line_number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"Número de columnas incorrecto en {path}:{line_number}")
            feature = row[0]
            if not feature or feature in feature_set:
                raise ValueError(f"Característica vacía o duplicada en {path}:{line_number}")
            feature_set.add(feature)
            feature_ids.append(feature)
            for sid, value in zip(sample_ids, row[1:]):
                if not COUNT_RE.fullmatch(value):
                    raise ValueError(f"Conteo no entero o negativo: {path}:{line_number}, {sid}={value!r}")
                columns[sid].append(value)
        if not feature_ids:
            raise ValueError(f"Matriz sin características: {path}")
    return header[0], feature_ids, sample_ids, columns


def merge_batches(
    region: str,
    batches: list[Path],
    output: Path,
    expected_samples: int | None = None,
    expected_features: int | None = None,
    sample_order_file: Path | None = None,
) -> dict[str, object]:
    if region not in {"hipocampo", "caudado"}:
        raise ValueError(f"Región no reconocida: {region}")
    if not batches:
        raise ValueError("Hay que proporcionar al menos una matriz con --batch")
    if output.exists():
        raise FileExistsError(f"Destino ya existente, no se sobrescribe: {output}")
    if expected_samples is not None and expected_samples < 1:
        raise ValueError("--expected-samples debe ser positivo")
    if expected_features is not None and expected_features < 1:
        raise ValueError("--expected-features debe ser positivo")

    source_name: str | None = None
    features: list[str] | None = None
    sample_ids: list[str] = []
    values: dict[str, list[str]] = {}
    source_manifest: dict[str, tuple[str, str, int]] = {}
    for batch in batches:
        matrix = batch if batch.is_file() else batch / f"counts_{region}.tsv"
        name, feature_ids, names, columns = read_batch(matrix)
        if features is None:
            features, source_name = feature_ids, name
        elif name != source_name or feature_ids != features:
            raise ValueError(f"Característica/orden distinto al lote inicial: {matrix}")
        repeated = set(names) & set(values)
        if repeated:
            raise ValueError(f"Muestras duplicadas entre lotes: {sorted(repeated)}")
        source_sha256 = sha256_file(matrix)
        for sid in names:
            sample_ids.append(sid)
            values[sid] = columns[sid]
            source_manifest[sid] = (str(matrix.resolve()), source_sha256,
                                    sum(map(int, columns[sid])))

    if expected_samples is not None and len(sample_ids) != expected_samples:
        raise ValueError(f"Muestras: esperadas {expected_samples}, encontradas {len(sample_ids)}")
    if expected_features is not None and len(features) != expected_features:
        raise ValueError(f"Características: esperadas {expected_features}, encontradas {len(features)}")

    if sample_order_file:
        sample_order = [line.strip() for line in sample_order_file.read_text(encoding="utf-8").splitlines()
                        if line.strip() and not line.lstrip().startswith("#")]
        if len(set(sample_order)) != len(sample_order):
            raise ValueError("Orden solicitado contiene muestras duplicadas")
        if set(sample_order) != set(sample_ids):
            raise ValueError("Orden solicitado no coincide con las muestras de los lotes")
        sample_ids = sample_order

    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=".merge_mirna_", dir=output.parent))
    try:
        matrix_out = temporary / f"counts_{region}_{len(sample_ids)}.tsv"
        with matrix_out.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow([source_name, *sample_ids])
            for i, feature_id in enumerate(features):
                writer.writerow([feature_id] + [values[sid][i] for sid in sample_ids])

        # Reopen the written file; verify that no cell changed.
        final_name, final_features, final_ids, final_columns = read_batch(matrix_out)
        if (final_name != source_name or final_features != features or
                final_ids != sample_ids or final_columns != values):
            raise RuntimeError("Fallo de conservación en la matriz consolidada")

        manifest_out = temporary / "manifest_provenance.tsv"
        with manifest_out.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "source_matrix", "source_sha256", "total_counts"])
            for sid in sample_ids:
                writer.writerow([sid, *source_manifest[sid]])
        digest = sha256_file(matrix_out)
        total = sum(record[2] for record in source_manifest.values())
        (temporary / "sha256sums.txt").write_text(
            f"{digest}  {matrix_out.name}\n", encoding="utf-8"
        )
        temporary.rename(output)
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)
    return {"samples": len(sample_ids), "features": len(features),
            "total_counts": total, "sha256": digest,
            "matrix": output / matrix_out.name, "manifest": output / manifest_out.name}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--region", required=True, choices=("caudado", "hipocampo"))
    p.add_argument("--batch", type=Path, action="append", required=True,
                   help="Carpeta de lote o ruta de counts_<region>.tsv; repetir y respetar orden")
    p.add_argument("--output", type=Path, required=True, help="Carpeta nueva, no existente")
    p.add_argument("--expected-samples", type=int)
    p.add_argument("--expected-features", type=int)
    p.add_argument("--sample-order", type=Path, help="Un ID por línea; opcional")
    args = p.parse_args()
    try:
        summary = merge_batches(args.region, args.batch, args.output,
                                args.expected_samples, args.expected_features, args.sample_order)
    except (FileNotFoundError, FileExistsError, ValueError, RuntimeError, OSError) as exc:
        p.exit(1, f"Error: {exc}\n")
    for key, value in summary.items():
        print(f"{key}: {value}")
    print("Verificación de conteos originales: OK")


if __name__ == "__main__":
    main()