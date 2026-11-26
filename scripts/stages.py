#!/usr/bin/env python3
"""Independent stages for the unified caudate/hippocampus miRNA pipeline.

Each stage reuses the same functions as pipeline.py and works on one region.
Do not execute a later stage until its prerequisites have completed.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import subprocess
from collections import Counter
from pathlib import Path

from count_mature import count_sample, mature_features, write_features, write_count_qc, write_ambiguities
from pipeline import (
    REGIONS, load_config, load_manifest, names_from_mature, parse_counts,
    profile_lengths, require_tools, run_cmd, run_mapper, run_quantifier,
    trim_sample, validate_index, write_matrix,
)

STAGES = (
    "00_validate", "01_qc_raw", "02_trim", "03_qc_trimmed",
    "04_mapper", "05_quantifier", "06_counts",
)
LOG = logging.getLogger("mirna_stages")


def _require_file(path: Path, what: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Falta {what}: {path}. Ejecuta la etapa previa.")
    return path


def _samples(args: argparse.Namespace) -> list[dict]:
    chosen = {s.strip() for s in args.ids.split(",") if s.strip()} if args.ids else None
    return load_manifest(args.metadata, args.region, args.raw_dir, selected_ids=chosen)


def _run_fastqc(fastq: Path, outdir: Path, log: Path, *, threads: int) -> None:
    require_tools(["fastqc"])
    outdir.mkdir(parents=True, exist_ok=True)
    run_cmd(["fastqc", "--threads", str(threads), "--outdir", str(outdir), str(fastq)], log)


def execute(stage: str, args: argparse.Namespace) -> None:
    if stage not in STAGES:
        raise ValueError(f"Etapa no reconocida: {stage}")
    config = load_config(args.config, args.region)
    samples = _samples(args)
    if stage == "00_validate":
        print(f"Región: {args.region}; FASTQ R1 verificados por ruta: {len(samples)}")
        for s in samples:
            print(f"{s['ID']}\t{s['Sample']}\t{s['filename']}\t{s['raw'].stat().st_size} bytes")
        return

    # Independent scripts never modify the source FASTQ or an existing output.
    args.output.mkdir(parents=True, exist_ok=True)
    version_info = {"stage": stage, "region": args.region,
                    "IDs": [s["ID"] for s in samples], "config": config}
    if stage == "02_trim":
        version_info["tools"] = require_tools(["cutadapt"])
    elif stage == "04_mapper":
        validate_index(args.bowtie_index)
        version_info["tools"] = require_tools(["mapper.pl"])
    elif stage == "05_quantifier":
        for path in (args.mature, args.hairpin):
            _require_file(path, "referencia de miRBase")
        version_info["tools"] = require_tools(["quantifier.pl"])
    elif stage in ("01_qc_raw", "03_qc_trimmed") and args.fastqc:
        version_info["tools"] = require_tools(["fastqc"])
    settings_path = args.output / f"{stage}_run_settings.json"
    if settings_path.exists():
        raise FileExistsError(f"No se sobrescribe la configuración de ejecución: {settings_path}")
    settings_path.write_text(
        json.dumps(version_info, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    if stage == "06_counts":
        _require_file(args.mature, "FASTA de miRNA maduros")
        name_to_feature, features = mature_features(args.mature, config.get("species", "hsa"))
        dest = args.output / f"counts_{args.region}.tsv"
        feature_file = args.output / "miRNA_features.tsv"
        qc_file = args.output / f"quantification_qc_{args.region}.tsv"
        ambiguity_file = args.output / f"ambiguous_mature_assignments_{args.region}.tsv"
        if any(p.exists() for p in (dest, feature_file, qc_file, ambiguity_file)):
            raise FileExistsError(f"Algún resultado de conteos ya existe en: {args.output}")
        counts = {}
        metrics = {}
        ambiguous_details = {}
        for s in samples:
            base = args.output / "samples" / s["ID"]
            collapsed = _require_file(base / "mapped" / "collapsed.fa", "FASTA colapsado")
            location = base / "quantifier"
            ambiguous_details[s["ID"]] = Counter()
            counts[s["ID"]], metrics[s["ID"]] = count_sample(
                collapsed, location, name_to_feature,
                upstream=config.get("mature_upstream_nt", 2),
                downstream=config.get("mature_downstream_nt", 5),
                ambiguous_details=ambiguous_details[s["ID"]])
        write_matrix(counts, dest, set(features))
        write_features(features, feature_file)
        write_count_qc(metrics, qc_file)
        write_ambiguities(ambiguous_details, ambiguity_file)
        print(f"Matriz: {dest}; {len(features)} grupos de secuencia madura x {len(counts)} muestras")
        return

    for s in samples:
        sid = s["ID"]
        base = args.output / "samples" / sid
        base.mkdir(parents=True, exist_ok=True)
        trimmed = base / "trimmed.fastq.gz"
        collapsed = base / "mapped" / "collapsed.fa"
        if stage == "01_qc_raw":
            length_dest = base / "raw_lengths.tsv"
            if length_dest.exists():
                raise FileExistsError(f"No se sobrescribe QC existente: {length_dest}")
            distribution = profile_lengths(s["raw"], length_dest)
            print(f"{sid} raw: {sum(distribution.values())} lecturas")
            if args.fastqc:
                _run_fastqc(s["raw"], base / "fastqc_raw", base / "logs" / "fastqc_raw.log",
                            threads=config.get("threads", 4))
        elif stage == "02_trim":
            if trimmed.exists():
                raise FileExistsError(f"No se sobrescribe FASTQ recortado: {trimmed}")
            trim_sample(s["raw"], trimmed, base, config)
        elif stage == "03_qc_trimmed":
            _require_file(trimmed, "FASTQ recortado")
            length_dest = base / "trimmed_lengths.tsv"
            if length_dest.exists():
                raise FileExistsError(f"No se sobrescribe QC existente: {length_dest}")
            distribution = profile_lengths(trimmed, length_dest)
            print(f"{sid} trimmed: {sum(distribution.values())} lecturas")
            if args.fastqc:
                _run_fastqc(trimmed, base / "fastqc_trimmed", base / "logs" / "fastqc_trimmed.log",
                            threads=config.get("threads", 4))
        elif stage == "04_mapper":
            _require_file(trimmed, "FASTQ recortado")
            if collapsed.exists() or (base / "mapped" / "genome.arf").exists():
                raise FileExistsError(f"Existen resultados de mapper en {base / 'mapped'}")
            run_mapper(trimmed, base, config, args.bowtie_index)
        elif stage == "05_quantifier":
            _require_file(collapsed, "FASTA colapsado de mapper")
            outdir = base / "quantifier"
            if outdir.exists():
                raise FileExistsError(f"No se sobrescribirá quantifier: {outdir}")
            run_quantifier(collapsed, base, config, args.mature, args.hairpin)
    LOG.info("Etapa %s completada (%s, n=%d)", stage, args.region, len(samples))


def stage_cli(stage: str) -> None:
    p = argparse.ArgumentParser(description=f"Etapa independiente: {stage}")
    p.add_argument("--region", required=True, choices=REGIONS)
    p.add_argument("--metadata", type=Path, default=Path("metadata/metadata_comun.tsv"))
    p.add_argument("--raw-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    p.add_argument("--ids", type=str, default="", help="Piloto: A1 o A1,B2")
    p.add_argument("--mature", type=Path, default=Path("../references/mature.fa"))
    p.add_argument("--hairpin", type=Path, default=Path("../references/hairpin.fa"))
    p.add_argument("--bowtie-index", type=Path, default=Path("../references/hg38_index"))
    p.add_argument("--fastqc", action="store_true", help="Ejecutar FastQC (etapas 01/03)")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        execute(stage, args)
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError, OSError, subprocess.CalledProcessError) as exc:
        p.exit(1, f"Error en {stage}: {exc}\n")