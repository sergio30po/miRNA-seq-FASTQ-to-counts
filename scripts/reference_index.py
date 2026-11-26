#!/usr/bin/env python3
"""Build or verify a cached Bowtie1 genome index from a supplied FASTA.

Requires bowtie-build (Bowtie 1). No reference is downloaded or overwritten.
A human-readable assembly label is not evidence of genome identity: the SHA256
of the exact supplied FASTA is the reproducible identifier.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

SUFFIXES = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")


def digest_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as inp:
        for block in iter(lambda: inp.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def index_parts(prefix: Path) -> list[Path]:
    for extension in (".ebwt", ".ebwtl"):
        paths = [Path(f"{prefix}{suffix}{extension}") for suffix in SUFFIXES]
        if all(path.is_file() and path.stat().st_size > 0 for path in paths):
            return paths
    raise FileNotFoundError(f"Se requieren los 6 ficheros Bowtie1 (.ebwt/.ebwtl): {prefix}")


def check_reference_fasta(path: Path) -> tuple[str, int]:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"FASTA ausente/vacío: {path}")
    if path.suffix.lower() == ".gz":
        raise ValueError("Utiliza un FASTA genómico descomprimido para bowtie-build")
    # Streaming checksum and a few structural invariants, not full reference QC.
    digest = hashlib.sha256()
    headers = 0
    sequence_seen = False
    with path.open("rb") as inp:
        for line in inp:
            digest.update(line)
            line = line.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if headers and not sequence_seen:
                    raise ValueError("Hay una secuencia FASTA vacía")
                if len(line) <= 1:
                    raise ValueError("Hay una cabecera FASTA vacía")
                headers += 1
                sequence_seen = False
            elif headers == 0:
                raise ValueError("El fichero no comienza con cabecera FASTA")
            else:
                sequence_seen = True
                if not re.fullmatch(rb"[A-Za-z.*-]+", line):
                    raise ValueError("El FASTA contiene caracteres de secuencia no válidos")
    if not headers or not sequence_seen:
        raise ValueError("FASTA genómico sin secuencias")
    return digest.hexdigest(), headers


def bowtie_build_version() -> str:
    if shutil.which("bowtie-build") is None:
        raise RuntimeError("bowtie-build no está disponible; instala Bowtie 1 (no Bowtie2)")
    result = subprocess.run(["bowtie-build", "--version"], capture_output=True,
                            text=True, check=False, timeout=20)
    if result.returncode:
        raise RuntimeError(f"No se pudo comprobar bowtie-build --version: {result.stderr}")
    lines = (result.stdout or result.stderr).splitlines()
    if not lines:
        raise RuntimeError("No se pudo determinar la versión de bowtie-build")
    return lines[0].strip()


def prepare_index(fasta: Path, cache: Path, assembly: str) -> tuple[Path, dict]:
    """Return a fully verified cached index prefix, building if necessary.

    Cache key encodes FASTA SHA256 and executable version. Atomic publication
    avoids exposing partially built indexes to other runs.
    """
    if not assembly or not re.fullmatch(r"[A-Za-z0-9._-]+", assembly):
        raise ValueError("Identificador de ensamblaje no válido (ejemplo: GRCh38)")
    fasta = fasta.resolve()
    cache = cache.resolve()
    fasta_sha, records = check_reference_fasta(fasta)
    version = bowtie_build_version()
    signature = hashlib.sha256((fasta_sha + "\n" + version).encode()).hexdigest()[:20]
    dest = cache / f"{assembly}-{signature}"
    prefix = dest / "genome"
    metadata = dest / "reference_manifest.json"
    if dest.exists():
        if not metadata.is_file():
            raise FileExistsError(f"La caché existe sin manifiesto válido: {dest}")
        record = json.loads(metadata.read_text(encoding="utf-8"))
        if (record.get("genome_fasta_sha256") != fasta_sha or
                record.get("bowtie_build_version") != version or
                record.get("assembly_label") != assembly):
            raise ValueError(f"La caché no corresponde a los parámetros actuales: {dest}")
        files = index_parts(prefix)
        if {p.name: digest_file(p) for p in files} != record.get("index_sha256"):
            raise ValueError(f"El índice en caché ha cambiado desde su creación: {dest}")
        return prefix, record

    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="building_bowtie1_", dir=cache) as temp:
        work = Path(temp)
        staging_prefix = work / "genome"
        log = work / "bowtie-build.log"
        command = ["bowtie-build", str(fasta), str(staging_prefix)]
        with log.open("w", encoding="utf-8") as stream:
            stream.write("COMMAND: " + " ".join(command) + "\n\n")
            stream.flush()
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
        parts = index_parts(staging_prefix)
        record = {
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "assembly_label": assembly,
            "genome_fasta": str(fasta),
            "genome_fasta_sha256": fasta_sha,
            "genome_fasta_records": records,
            "bowtie_build_version": version,
            "bowtie_build_command": command,
            "index_sha256": {p.name: digest_file(p) for p in parts},
        }
        (work / "reference_manifest.json").write_text(
            json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        # Directory rename on the same filesystem; no preexisting destination.
        if dest.exists():
            raise FileExistsError(f"Otro proceso ha creado la caché: {dest}")
        os.rename(work, dest)
    return prefix, record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome-fasta", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--assembly", required=True)
    args = parser.parse_args()
    try:
        prefix, record = prepare_index(args.genome_fasta, args.cache, args.assembly)
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError,
            subprocess.CalledProcessError, OSError, json.JSONDecodeError) as exc:
        parser.exit(1, f"Error: {exc}\n")
    print(f"Bowtie1 index: {prefix}")
    print(f"Genome FASTA SHA256: {record['genome_fasta_sha256']}")
    print(f"Reference manifest: {prefix.parent / 'reference_manifest.json'}")


if __name__ == "__main__":
    main()