#!/usr/bin/env python3
"""Count mature miRNA equivalence classes from miRDeep2 quantifier ARF mappings.

One collapsed read contributes once if its mapped precursor alignments identify
one and only one mature-sequence class. Reads compatible with distinct mature
sequences remain explicitly unassigned. The original quantifier output is kept.
"""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

READ_COUNT = re.compile(r"_x([1-9][0-9]*)$")


def fasta_records(path: Path):
    """Yield (identifier, uppercase RNA/DNA-normalised sequence)."""
    name = None
    fragments = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if not fragments:
                        raise ValueError(f"Secuencia FASTA vacía: {name} en {path}")
                    yield name, "".join(fragments).upper().replace("U", "T")
                name = line[1:].split()[0]
                if not name:
                    raise ValueError(f"Cabecera FASTA vacía: {path}")
                fragments = []
            elif name is None:
                raise ValueError(f"Secuencia antes de cabecera FASTA: {path}")
            else:
                fragments.append(line)
    if name is not None:
        if not fragments:
            raise ValueError(f"Secuencia FASTA vacía: {name} en {path}")
        yield name, "".join(fragments).upper().replace("U", "T")


def mature_features(mature: Path, species: str) -> tuple[dict[str, str], dict[str, dict]]:
    """Return mature-ID -> stable feature-ID, plus feature metadata."""
    by_sequence: dict[str, list[str]] = defaultdict(list)
    names = set()
    for name, sequence in fasta_records(mature):
        if not name.startswith(species + "-"):
            continue
        if name in names:
            raise ValueError(f"ID maduro duplicado en FASTA: {name}")
        if not re.fullmatch(r"[ACGT]+", sequence):
            raise ValueError(f"Secuencia madura con bases no ACGT: {name}")
        names.add(name)
        by_sequence[sequence].append(name)
    if not by_sequence:
        raise ValueError(f"No hay secuencias {species} en {mature}")
    name_to_feature = {}
    features = {}
    for sequence, members in by_sequence.items():
        members.sort()
        feature = "|".join(members)
        features[feature] = {"sequence": sequence, "members": members}
        for name in members:
            name_to_feature[name] = feature
    return name_to_feature, features


def read_arf(path: Path):
    """Yield standard miRDeep2 ARF columns (12 or 13 whitespace fields)."""
    with path.open(encoding="utf-8") as stream:
        for row, line in enumerate(stream, start=1):
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) not in (12, 13):
                raise ValueError(f"ARF mal formado ({path}:{row}): {len(parts)} columnas")
            try:
                read_start = int(parts[7])
                read_end = int(parts[8])
            except ValueError as exc:
                raise ValueError(f"Coordenadas ARF no enteras: {path}:{row}") from exc
            if read_start < 1 or read_end < read_start:
                raise ValueError(f"Coordenadas ARF inválidas: {path}:{row}")
            yield parts[0], parts[5], read_start, read_end


def quantifier_alignment_paths(quantifier_dir: Path) -> tuple[Path, Path]:
    """Locate the exact quantifier-generated ARF files; reject incomplete runs."""
    names = ("mature.fa_mapped.arf", "collapsed.fa_mapped.arf")
    paths = []
    for filename in names:
        matches = [p for p in quantifier_dir.rglob(filename) if p.is_file() and p.stat().st_size > 0]
        if len(matches) != 1:
            raise ValueError(f"Se esperaba 1 {filename} no vacío en {quantifier_dir}, encontrados {len(matches)}")
        paths.append(matches[0])
    return paths[0], paths[1]


def count_sample(collapsed: Path, quantifier_dir: Path,
                 name_to_feature: dict[str, str], *, upstream: int = 2,
                 downstream: int = 5,
                 ambiguous_details: Counter[tuple[str, ...]] | None = None
                 ) -> tuple[dict[str, int], dict[str, int]]:
    """Return integer feature counts and mutually exclusive read-level QC.

    `upstream` and `downstream` reproduce the documented quantifier.pl
    mature-interval allowance; no extra genome mapping is performed.
    """
    if upstream < 0 or downstream < 0:
        raise ValueError("Ventanas de flanqueo negativas")
    mature_arf, reads_arf = quantifier_alignment_paths(quantifier_dir)

    collapsed_counts: dict[str, int] = {}
    collapsed_total = 0
    non_acgt_reads = 0
    for rid, sequence in fasta_records(collapsed):
        match = READ_COUNT.search(rid)
        if not match:
            raise ValueError(f"ID de FASTA colapsado sin abundancia '_xN': {rid}")
        if rid in collapsed_counts:
            raise ValueError(f"ID de lectura colapsada duplicado: {rid}")
        abundance = int(match.group(1))
        collapsed_counts[rid] = abundance
        collapsed_total += abundance
        if not re.fullmatch(r"[ACGT]+", sequence):
            non_acgt_reads += abundance
    if not collapsed_counts:
        raise ValueError(f"FASTA colapsado vacío: {collapsed}")

    # Precursor -> mature intervals. A mature sequence may match several
    # precursor loci; identical mature sequences have the same feature ID.
    precursor_matures: dict[str, set[tuple[str, int, int]]] = defaultdict(set)
    annotated_alignments = 0
    for mature_id, precursor_id, start, end in read_arf(mature_arf):
        feature = name_to_feature.get(mature_id)
        if feature is not None:
            precursor_matures[precursor_id].add((feature, start, end))
            annotated_alignments += 1
    if not annotated_alignments:
        raise ValueError(f"Sin alineamientos de miRNAs maduros válidos en {mature_arf}")

    read_features: dict[str, set[str]] = defaultdict(set)
    aligned_reads = set()
    alignment_rows = 0
    for read_id, precursor_id, start, end in read_arf(reads_arf):
        if read_id not in collapsed_counts:
            raise ValueError(f"ARF contiene lectura ausente del FASTA colapsado: {read_id}")
        aligned_reads.add(read_id)
        alignment_rows += 1
        for feature, mature_start, mature_end in precursor_matures.get(precursor_id, ()):
            if start >= mature_start - upstream and end <= mature_end + downstream:
                read_features[read_id].add(feature)
    if not alignment_rows:
        raise ValueError(f"ARF de lecturas sin alineamientos: {reads_arf}")

    counts: Counter[str] = Counter()
    qc = {"collapsed_unique_sequences": len(collapsed_counts),
          "collapsed_total_reads": collapsed_total,
          "reads_with_non_acgt_bases": non_acgt_reads,
          "reads_precursor_aligned": 0, "reads_no_precursor_alignment": 0,
          "reads_outside_mature_intervals": 0,
          "reads_ambiguous_different_mature": 0,
          "reads_assigned_unambiguously": 0,
          "read_precursor_alignment_rows": alignment_rows,
          "mature_precursor_alignment_rows": annotated_alignments}
    for read_id, abundance in collapsed_counts.items():
        if read_id not in aligned_reads:
            qc["reads_no_precursor_alignment"] += abundance
        else:
            qc["reads_precursor_aligned"] += abundance
            candidates = read_features.get(read_id, set())
            if not candidates:
                qc["reads_outside_mature_intervals"] += abundance
            elif len(candidates) > 1:
                qc["reads_ambiguous_different_mature"] += abundance
                if ambiguous_details is not None:
                    ambiguous_details[tuple(sorted(candidates))] += abundance
            else:
                feature = next(iter(candidates))
                counts[feature] += abundance
                qc["reads_assigned_unambiguously"] += abundance

    if sum(counts.values()) != qc["reads_assigned_unambiguously"]:
        raise RuntimeError("Fallo de conservación de lecturas asignadas")
    if (qc["reads_no_precursor_alignment"] + qc["reads_outside_mature_intervals"]
        + qc["reads_ambiguous_different_mature"] + qc["reads_assigned_unambiguously"]
        != collapsed_total):
        raise RuntimeError("Fallo de conservación de lecturas colapsadas")
    return dict(counts), qc


def write_features(features: dict[str, dict], output: Path) -> None:
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["feature_id", "sequence_DNA", "n_mature_ids", "mature_ids"])
        for fid, data in sorted(features.items()):
            writer.writerow([fid, data["sequence"], len(data["members"]), "|".join(data["members"])])


def write_count_qc(metrics: dict[str, dict[str, int]], output: Path) -> None:
    if not metrics:
        raise ValueError("No hay muestras para el QC de conteos")
    keys = list(next(iter(metrics.values())))
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["sample_id", *keys])
        for sid, record in metrics.items():
            writer.writerow([sid, *(record[key] for key in keys)])


def write_ambiguities(ambiguities: dict[str, Counter[tuple[str, ...]]],
                      output: Path) -> None:
    """Audit ambiguous read abundance by set of compatible mature features.

    These are *not* expression counts and must not be used in DESeq2.
    """
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["sample_id", "compatible_feature_ids", "n_features", "ambiguous_reads"])
        for sample_id, groups in ambiguities.items():
            for candidates, abundance in sorted(groups.items()):
                writer.writerow([sample_id, ";".join(candidates), len(candidates), abundance])