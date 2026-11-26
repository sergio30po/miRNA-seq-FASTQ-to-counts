#!/usr/bin/env python3
"""Verify count conservation and report ambiguous mature-miRNA mappings.

Run after stage 06 or a complete run. No libraries beyond Python stdlib.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def validate(output_dir: Path, region: str) -> list[dict]:
    matrix = output_dir / f"counts_{region}.tsv"
    qc_path = output_dir / f"quantification_qc_{region}.tsv"
    ambiguities = output_dir / f"ambiguous_mature_assignments_{region}.tsv"
    for path in (matrix, qc_path, ambiguities):
        if not path.is_file():
            raise FileNotFoundError(f"Falta resultado de cuantificación: {path}")

    with qc_path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if not rows:
        raise ValueError("QC vacío")
    per_sample: dict[str, dict] = {}
    for row in rows:
        sid = row["sample_id"]
        if sid in per_sample:
            raise ValueError(f"Muestra duplicada en QC: {sid}")
        per_sample[sid] = row

    with matrix.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, None)
        if not header or header[0] != "miRNA" or len(header) < 2:
            raise ValueError("Cabecera de matriz no válida")
        samples = header[1:]
        if len(samples) != len(set(samples)) or set(samples) != set(per_sample):
            raise ValueError("Las muestras de la matriz y del QC no coinciden")
        totals = dict.fromkeys(samples, 0)
        features = set()
        for lineno, record in enumerate(reader, start=2):
            if len(record) != len(header):
                raise ValueError(f"Columnas incompletas en matriz: línea {lineno}")
            feature = record[0]
            if not feature or feature in features:
                raise ValueError(f"Feature vacía o repetida: línea {lineno}")
            features.add(feature)
            for sid, raw in zip(samples, record[1:]):
                if not raw.isdecimal():
                    raise ValueError(f"Conteo no entero no negativo en {sid}:{lineno}: {raw!r}")
                totals[sid] += int(raw)

    ambiguous_totals = dict.fromkeys(samples, 0)
    with ambiguities.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            sid = row["sample_id"]
            if sid not in ambiguous_totals:
                raise ValueError(f"Muestra inesperada en ambigüedades: {sid}")
            ambiguous_totals[sid] += int(row["ambiguous_reads"])

    report = []
    for sid in samples:
        row = per_sample[sid]
        total = int(row["collapsed_total_reads"])
        assigned = int(row["reads_assigned_unambiguously"])
        ambiguous = int(row["reads_ambiguous_different_mature"])
        aligned = int(row["reads_precursor_aligned"])
        unaligned = int(row["reads_no_precursor_alignment"])
        outside = int(row["reads_outside_mature_intervals"])
        if total != assigned + ambiguous + outside + unaligned:
            raise ValueError(f"No se conserva la abundancia total en {sid}")
        if aligned != assigned + ambiguous + outside:
            raise ValueError(f"No se conserva la abundancia mapeada en {sid}")
        if totals[sid] != assigned:
            raise ValueError(f"La suma de la matriz no coincide con asignadas en {sid}")
        if ambiguous_totals[sid] != ambiguous:
            raise ValueError(f"Los grupos ambiguos no cuadran en {sid}")
        report.append({"sample_id": sid, "reads_total": total,
                       "reads_assigned": assigned, "reads_ambiguous": ambiguous,
                       "ambiguous_pct_aligned": round(100 * ambiguous / aligned, 3) if aligned else 0.0,
                       "assigned_pct_total": round(100 * assigned / total, 3) if total else 0.0})
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--region", required=True, choices=["caudado", "hipocampo"])
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = validate(args.output, args.region)
    print("sample_id\treads_total\treads_assigned\treads_ambiguous\tambiguous_pct_aligned\tassigned_pct_total")
    for row in report:
        print("\t".join(str(value) for value in row.values()))
    print(f"Validación de conservación: OK ({len(report)} muestras)")


if __name__ == "__main__":
    main()