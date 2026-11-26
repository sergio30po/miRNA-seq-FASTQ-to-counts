"""Generic FASTQ sample discovery and optional minimal sample manifest.

The pipeline quantifies single-end R1 data. For multi-lane samples, multiple
R1 FASTQs are pooled into a temporary merged R1 file, preserving all reads.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

DEFAULT_SAMPLE_REGEX = (
    r"^(?P<sample>.+?)(?:_L\d{3})?_R1(?:_\d+)?\.(?:fastq|fq)(?:\.gz)?$"
)
SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
FASTQ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")


def _check_sample_id(sample_id: str) -> None:
    if not SAMPLE_ID_RE.fullmatch(sample_id):
        raise ValueError(f"ID de muestra no seguro: {sample_id!r}")


def _check_fastq(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"FASTQ no encontrado: {path}")
    if not path.name.lower().endswith(FASTQ_SUFFIXES):
        raise ValueError(f"Extensión FASTQ no reconocida: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"FASTQ vacío: {path}")
    return path.resolve()


def _group_samples(entries: list[tuple[str, Path]], selected_ids: set[str] | None) -> list[dict]:
    groups: dict[str, list[Path]] = defaultdict(list)
    used_paths: set[Path] = set()
    for sample_id, path in entries:
        _check_sample_id(sample_id)
        if selected_ids is not None and sample_id not in selected_ids:
            continue
        path = _check_fastq(path)
        if path in used_paths:
            raise ValueError(f"FASTQ declarado más de una vez: {path}")
        used_paths.add(path)
        groups[sample_id].append(path)
    if selected_ids is not None and selected_ids - set(groups):
        raise ValueError(f"IDs solicitados sin FASTQ: {sorted(selected_ids - set(groups))}")
    if not groups:
        raise ValueError("No se detectaron FASTQ R1 válidos para el análisis")
    return [{"ID": sample_id, "raw_files": tuple(paths)}
            for sample_id, paths in sorted(groups.items())]


def discover_samples(raw_dir: Path, pattern: str = "auto",
                     sample_regex: str = DEFAULT_SAMPLE_REGEX,
                     selected_ids: set[str] | None = None) -> list[dict]:
    if not raw_dir.is_dir():
        raise NotADirectoryError(f"Directorio FASTQ no encontrado: {raw_dir}")
    try:
        compiled = re.compile(sample_regex)
    except re.error as exc:
        raise ValueError(f"Expresión regular de muestras inválida: {exc}") from exc
    if "sample" not in compiled.groupindex:
        raise ValueError("--sample-regex debe contener un grupo (?P<sample>...)")
    if pattern == "auto":
        available = sorted(p for p in raw_dir.iterdir()
                           if p.is_file() and p.name.lower().endswith(FASTQ_SUFFIXES))
        reads_r1 = [p for p in available
                    if re.search(r"_R1(?:_\d+)?\.(?:fastq|fq)(?:\.gz)?$", p.name, re.IGNORECASE)]
        if reads_r1:
            candidates = reads_r1
        else:
            if any(re.search(r"_R2(?:_\d+)?\.(?:fastq|fq)(?:\.gz)?$", p.name, re.IGNORECASE)
                   for p in available):
                raise ValueError("No hay R1 reconocibles; no se utilizarán R2 automáticamente")
            candidates = available
            if sample_regex == DEFAULT_SAMPLE_REGEX:
                sample_regex = r"^(?P<sample>.+?)\.(?:fastq|fq)(?:\.gz)?$"
                compiled = re.compile(sample_regex)
    else:
        candidates = sorted(raw_dir.glob(pattern))
    if not candidates:
        raise ValueError(f"El patrón {pattern!r} no encontró archivos en {raw_dir}")
    entries = []
    unmatched = []
    for path in candidates:
        if not path.is_file():
            continue
        match = compiled.fullmatch(path.name)
        if not match:
            unmatched.append(path.name)
        else:
            entries.append((match.group("sample"), path))
    if unmatched:
        raise ValueError("El patrón incluye archivos sin ID reconocible (¿R2 u otro formato?): "
                         f"{unmatched[:5]}. Ajusta --fastq-pattern/--sample-regex")
    return _group_samples(entries, selected_ids)


def manifest_samples(manifest: Path, raw_dir: Path | None = None,
                     selected_ids: set[str] | None = None) -> list[dict]:
    if not manifest.is_file():
        raise FileNotFoundError(f"Manifiesto no encontrado: {manifest}")
    with manifest.open(encoding="utf-8-sig", newline="") as stream:
        first = stream.readline()
        stream.seek(0)
        reader = csv.DictReader(stream, delimiter="\t" if "\t" in first else ",")
        if not reader.fieldnames or not {"sample_id", "fastq_r1"}.issubset(reader.fieldnames):
            raise ValueError("El manifiesto debe tener columnas sample_id y fastq_r1")
        entries = []
        for row in reader:
            sid = (row["sample_id"] or "").strip()
            name = (row["fastq_r1"] or "").strip()
            if not name:
                raise ValueError(f"Falta fastq_r1 para muestra {sid!r}")
            path = Path(name).expanduser()
            if not path.is_absolute():
                path = (raw_dir if raw_dir is not None else manifest.parent) / path
            entries.append((sid, path))
    return _group_samples(entries, selected_ids)