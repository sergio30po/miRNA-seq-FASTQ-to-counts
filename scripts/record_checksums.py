#!/usr/bin/env python3
"""Record SHA256 for explicitly selected input files, without altering them."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit(files: list[Path], index: Path | None, output: Path) -> int:
    if output.exists():
        raise FileExistsError(f"Ya existe: {output}")
    selected = list(files)
    if index is not None:
        suffixes = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
        extension = next((ext for ext in (".ebwt", ".ebwtl") if
                          all(Path(f"{index}{suffix}{ext}").is_file() for suffix in suffixes)), None)
        if extension is None:
            raise FileNotFoundError(f"Índice Bowtie1 incompleto: {index}")
        selected.extend(Path(f"{index}{suffix}{extension}") for suffix in suffixes)
    if not selected:
        raise ValueError("Se requiere al menos --file o --bowtie-index")
    resolved = [path.resolve() for path in selected]
    if len(set(resolved)) != len(resolved):
        raise ValueError("Hay entradas de archivo repetidas")
    for path in resolved:
        if not path.is_file():
            raise FileNotFoundError(f"No existe: {path}")
    if output.resolve() in resolved:
        raise ValueError("La salida no puede ser uno de los archivos de entrada")

    rows = [(str(path), path.stat().st_size, sha256(path)) for path in resolved]
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("file", "size_bytes", "sha256"))
        writer.writerows(rows)
    return len(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", type=Path, action="append", default=[])
    parser.add_argument("--bowtie-index", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        count = audit(args.file, args.bowtie_index, args.output)
    except (ValueError, FileNotFoundError, FileExistsError, OSError) as exc:
        parser.exit(1, f"Error: {exc}\n")
    print(f"SHA256 guardado para {count} archivo(s): {args.output}")


if __name__ == "__main__":
    main()