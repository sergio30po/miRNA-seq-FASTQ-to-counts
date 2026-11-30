#!/usr/bin/env python3
"""Run the general FASTQ-to-miRNA-counts pipeline in a local Docker image.

Host-side launcher. It never modifies FASTQ files or reference files, requires
an empty output target, and mounts only the explicit paths needed by the run.
"""
from __future__ import annotations

import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
INDEX_SUFFIXES = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")


def input_file(path: Path, label: str) -> Path:
    target = path.expanduser().resolve()
    if not target.is_file() or target.stat().st_size == 0:
        raise ValueError(f"{label} must be an existing nonempty file: {target}")
    return target


def build_command(
    args: argparse.Namespace, image_id: str | None = None
) -> list[str]:
    fastq_dir = args.fastq_dir.expanduser().resolve()
    if not fastq_dir.is_dir():
        raise ValueError(f"FASTQ directory does not exist: {fastq_dir}")
    output = args.output.expanduser().resolve()
    if output.exists():
        raise ValueError(f"Output path already exists; refusing to overwrite: {output}")
    if not output.parent.is_dir():
        raise ValueError(f"Output parent directory does not exist: {output.parent}")
    if not args.image.strip():
        raise ValueError("Specify a nonempty Docker image name")
    mature = input_file(args.mature, "Mature miRNA FASTA")
    hairpin = input_file(args.hairpin, "Hairpin miRNA FASTA")
    config = input_file(args.config, "Pipeline configuration")
    with config.open(encoding="utf-8") as source:
        if not isinstance(json.load(source), dict):
            raise ValueError("Configuration must be a JSON object")

    command = ["docker", "run", "--rm", "--init"]
    if hasattr(os, "getuid") and hasattr(os, "getgid"):
        command += ["--user", f"{os.getuid()}:{os.getgid()}"]

    def mount(source: Path, dest: str, readonly: bool = True) -> None:
        command.extend(["--mount", "type=bind,source=" + str(source) + ",target=" + dest + (",readonly" if readonly else "")])

    mount(fastq_dir, "/inputs")
    mount(mature, "/refs/mature.fa")
    mount(hairpin, "/refs/hairpin.fa")
    mount(config, "/config/pipeline.json")
    mount(output.parent, "/outputs", False)
    pipeline_args = ["run", "--fastq-dir", "/inputs", "--output", f"/outputs/{output.name}",
                     "--mature", "/refs/mature.fa", "--hairpin", "/refs/hairpin.fa",
                     "--config", "/config/pipeline.json", "--fastq-pattern", args.fastq_pattern,
                     "--threads", str(args.threads)]
    if args.sample_regex:
        pipeline_args += ["--sample-regex", args.sample_regex]
    if args.ids:
        pipeline_args += ["--ids", args.ids]
    if args.metadata:
        manifest = input_file(args.metadata, "Sample manifest")
        mount(manifest, "/manifest/samples.tsv")
        pipeline_args += ["--metadata", "/manifest/samples.tsv"]

    if args.genome_fasta:
        genome = input_file(args.genome_fasta, "Genome FASTA")
        mount(genome, "/refs/genome.fa")
        # Keep persistent Bowtie1 indices outside the results directory.
        cache = args.reference_cache.expanduser().resolve() if args.reference_cache else output.parent / "reference_cache"
        if not args.dry_run:
            cache.mkdir(parents=True, exist_ok=True)
        elif not cache.exists():
            # In preview mode, the destination is only a planned mount.
            pass
        if cache.exists() and not cache.is_dir():
            raise ValueError(f"Reference cache path is not a directory: {cache}")
        mount(cache, "/cache", False)
        pipeline_args += ["--genome-fasta", "/refs/genome.fa", "--reference-cache", "/cache"]
    else:
        prefix = args.bowtie_index.expanduser().resolve()
        for ext in (".ebwt", ".ebwtl"):
            files = [Path(str(prefix) + suffix + ext) for suffix in INDEX_SUFFIXES]
            if all(path.is_file() and path.stat().st_size for path in files):
                break
        else:
            raise ValueError(f"Incomplete Bowtie1 index at prefix: {prefix}")
        mount(prefix.parent, "/bowtie-index")
        pipeline_args += ["--bowtie-index", f"/bowtie-index/{prefix.name}"]

    pipeline_args += ["--genome-assembly", args.genome_assembly]
    for option, flag in (
        ("adapter_3prime", "--adapter-3prime"),
        ("adapter_5prime", "--adapter-5prime"),
        ("randomer_5prime", "--randomer-5prime"),
        ("randomer_3prime", "--randomer-3prime"),
        ("min_length", "--min-length"),
        ("max_length", "--max-length"),
        ("species", "--species"),
    ):
        value = getattr(args, option)
        if value is not None:
            pipeline_args += [flag, str(value)]
    if args.fastqc:
        pipeline_args.append("--fastqc")
    if args.verbose:
        pipeline_args.append("--verbose")
    pipeline_args += ["--container-reference", args.image]
    if image_id is not None:
        pipeline_args += ["--container-image-id", image_id]

    return command + [
        image_id or args.image,
        "python3",
        "/opt/mirna-pipeline/scripts/pipeline.py",
        *pipeline_args,
    ]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fastq-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--mature", type=Path, required=True)
    parser.add_argument("--hairpin", type=Path, required=True)
    ref = parser.add_mutually_exclusive_group(required=True)
    ref.add_argument("--genome-fasta", type=Path)
    ref.add_argument("--bowtie-index", type=Path)
    parser.add_argument("--reference-cache", type=Path)
    parser.add_argument("--config", type=Path, default=REPOSITORY_ROOT / "config/pipeline.json")
    parser.add_argument("--image", default="mirna-fastq-counts:local")
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--fastq-pattern", default="auto")
    parser.add_argument("--sample-regex")
    parser.add_argument("--ids")
    parser.add_argument("--genome-assembly", default="unspecified")
    parser.add_argument("--adapter-3prime")
    parser.add_argument("--adapter-5prime")
    parser.add_argument("--randomer-5prime", type=int)
    parser.add_argument("--randomer-3prime", type=int)
    parser.add_argument("--min-length", type=int)
    parser.add_argument("--max-length", type=int)
    parser.add_argument("--species")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--fastqc", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--dry-run", action="store_true", help="Print the Docker command without running it")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        if args.threads < 1:
            raise ValueError("--threads must be a positive integer")
        if args.dry_run:
            print(shlex.join(build_command(args)))
            return 0
        if shutil.which("docker") is None:
            raise RuntimeError("Docker is not installed or is not available in PATH")

        image_id = subprocess.check_output(
            ["docker", "image", "inspect", args.image, "--format", "{{.Id}}"],
            text=True,
        ).strip()

        if not image_id.startswith("sha256:"):
            raise RuntimeError("Could not identify the Docker image")

        cmd = build_command(args, image_id=image_id)
        subprocess.run(cmd, check=True)
        return 0
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())