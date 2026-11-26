#!/usr/bin/env python3
"""FASTQ R1 -> miRDeep2 known-miRNA raw counts for caudate and hippocampus.

Requires external cutadapt, mapper.pl, quantifier.pl, Bowtie1 index and miRBase
references. Never changes source FASTQs or original count matrices.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
import logging
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from count_mature import count_sample, mature_features, write_features, write_count_qc, write_ambiguities
from reference_index import prepare_index, index_parts, digest_file
from datetime import datetime, timezone
from pathlib import Path

LOGGER = logging.getLogger("mirna_pipeline")
REGIONS = ("caudado", "hipocampo")
REQUIRED_META = {"ID", "Sample", "Caudado", "Hipocampo", "FASTQ_R1_caudado", "FASTQ_R1_hipocampo"}
SUFFIX_RE = re.compile(r"^.+_L\d{3}_R1_\d{3}\.fastq\.gz$")


def read_table(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Falta el fichero: {path}")
    with path.open(newline="", encoding="utf-8-sig") as stream:
        first = stream.readline()
        stream.seek(0)
        reader = csv.DictReader(stream, delimiter="\t" if "\t" in first else ",")
        if not reader.fieldnames:
            raise ValueError(f"Tabla sin cabecera: {path}")
        return [{k: (v or "").strip() for k, v in row.items()} for row in reader]


def load_manifest(path: Path, region: str, raw_dir: Path,
                  selected_ids: set[str] | None = None) -> list[dict]:
    if region not in REGIONS:
        raise ValueError(f"Región no reconocida: {region}")
    records = read_table(path)
    if not records or not REQUIRED_META.issubset(records[0]):
        raise ValueError(f"El metadato debe incluir: {', '.join(sorted(REQUIRED_META))}")
    seen = set()
    samples = []
    for record in records:
        study_id = record["ID"]
        if not re.fullmatch(r"[ABC]\d+", study_id):
            raise ValueError(f"ID de estudio no válido: {study_id!r}")
        if study_id in seen:
            raise ValueError(f"ID duplicado en metadato maestro: {study_id}")
        seen.add(study_id)
        # En modo piloto no exigir FASTQ de la cohorte completa.
        if selected_ids is not None and study_id not in selected_ids:
            continue
        available = record["Caudado" if region == "caudado" else "Hipocampo"].upper()
        if available not in ("SI", "NO"):
            raise ValueError(f"Disponibilidad no reconocida ({study_id}, {region}): {available}")
        filename = record["FASTQ_R1_caudado" if region == "caudado" else "FASTQ_R1_hipocampo"]
        if available == "NO":
            if filename:
                raise ValueError(f"{study_id}: FASTQ indicado pese a {region}=NO")
            continue
        if not filename or not SUFFIX_RE.fullmatch(filename) or Path(filename).name != filename:
            raise ValueError(f"Nombre R1 inválido para {study_id}: {filename!r}")
        path = raw_dir / filename
        if not path.is_file():
            raise FileNotFoundError(f"FASTQ ausente para {study_id}: {path}")
        samples.append({"ID": study_id, "Sample": record["Sample"], "region": region,
                        "raw": path.resolve(), "filename": filename})
    if selected_ids is not None:
        missing = selected_ids - {sample["ID"] for sample in samples}
        if missing:
            raise ValueError(f"IDs solicitados sin FASTQ disponible en {region}: {sorted(missing)}")
    if not samples:
        raise ValueError(f"No hay muestras disponibles para {region}")
    if len({s['filename'] for s in samples}) != len(samples):
        raise ValueError("Hay FASTQ repetidos en el metadato")
    return samples


def validate_index(prefix: Path) -> None:
    # Bowtie 1 can produce either .ebwt or large .ebwtl indices.
    suffixes = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
    if not any(all(Path(str(prefix) + suf + ext).is_file() for suf in suffixes)
               for ext in (".ebwt", ".ebwtl")):
        raise FileNotFoundError(f"Índice Bowtie1 incompleto (prefijo): {prefix}")


def require_tools(executables: list[str]) -> dict[str, str]:
    versions = {}
    for command in executables:
        if not shutil.which(command):
            raise RuntimeError(f"Programa no encontrado en PATH: {command}")
        # Version flags differ; version detection is descriptive, not a blocker.
        attempts = ["--version"] if command == "cutadapt" else ["-h"]
        for flag in attempts:
            try:
                p = subprocess.run([command, flag], capture_output=True, text=True, timeout=10, check=False)
                versions[command] = (p.stdout or p.stderr).splitlines()[0][:180] if (p.stdout or p.stderr) else "Disponible (versión no determinada)"
                break
            except (OSError, subprocess.TimeoutExpired, IndexError):
                versions[command] = "Disponible (versión no determinada)"
    return versions


def run_cmd(command: list[str], log: Path, cwd: Path | None = None) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    LOGGER.info("Ejecutando: %s", " ".join(command))
    with log.open("w", encoding="utf-8") as f:
        f.write("COMMAND: " + " ".join(command) + "\n\n")
        f.flush()
        subprocess.run(command, stdout=f, stderr=subprocess.STDOUT, check=True, cwd=cwd)


def profile_lengths(path: Path, output: Path) -> dict[int, int]:
    counts: Counter[int] = Counter()
    n = -1
    with gzip.open(path, "rt", encoding="ascii") as inp:
        for n, line in enumerate(inp):
            if n % 4 == 1:
                counts[len(line.rstrip("\r\n"))] += 1
        if (n + 1) % 4 != 0:
            raise ValueError(f"FASTQ truncado (líneas incompletas): {path}")
        if n < 0:
            raise ValueError(f"FASTQ vacío: {path}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as outf:
        writer = csv.writer(outf, delimiter="\t")
        writer.writerow(["length_nt", "reads"])
        writer.writerows(sorted(counts.items()))
    return dict(counts)


def trim_sample(raw: Path, output: Path, base: Path, config: dict) -> None:
    """Trim adapter and configured randomers without removing biological bases.

    When there is no 3' randomer, Cutadapt runs once and applies length
    filtering after adapter removal. Otherwise the 3' randomer is removed
    in a separate, subsequent pass before filtering on insert length.
    """
    adapter = config["adapter_3prime"]
    if not re.fullmatch(r"[ACGT]+", adapter):
        raise ValueError("Adaptador no válido")
    if config["randomer_5prime"] < 0 or config["randomer_3prime"] < 0:
        raise ValueError("Randomer negativo")
    min_len = config["min_length_nt"]
    max_len = config.get("max_length_nt")
    if min_len < 1 or (max_len is not None and max_len < min_len):
        raise ValueError("Límites de longitud incoherentes")
    with tempfile.TemporaryDirectory(prefix="trim_", dir=base) as td:
        remove_3prime = config["randomer_3prime"] > 0
        interim = Path(td) / "adapter_trimmed.fastq.gz"
        stage1 = ["cutadapt"]
        if config["randomer_5prime"] > 0:
            stage1.extend(["-u", str(config["randomer_5prime"])])
        stage1.extend(["-a", adapter])
        if not remove_3prime:
            # A single pass is sufficient if no 3' randomer remains.
            stage1.extend(["-m", str(min_len)])
            if max_len is not None:
                stage1.extend(["-M", str(max_len)])
        stage1.extend(["-o", str(interim if remove_3prime else output)])
        if config.get("discard_untrimmed", True):
            stage1.append("--discard-untrimmed")
        stage1.append(str(raw))
        run_cmd(stage1, base / "logs" / "cutadapt_adapter.log")
        if remove_3prime:
            stage2 = ["cutadapt", "-u", str(-config["randomer_3prime"]),
                      "-m", str(min_len)]
            if max_len is not None:
                stage2.extend(["-M", str(max_len)])
            stage2.extend(["-o", str(output), str(interim)])
            run_cmd(stage2, base / "logs" / "cutadapt_3prime_length.log")
    if not output.is_file():
        raise RuntimeError("Cutadapt no generó FASTQ de salida")


def _stage_bowtie_index(index: Path, workdir: Path) -> Path:
    """Expose Bowtie1 index files via a whitespace-free prefix for mapper.pl.

    mapper.pl constructs its Bowtie invocation through an unquoted shell string.
    Symlinking the six files avoids copying a large GRCh38 index or modifying it.
    """
    suffixes = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
    validate_index(index)
    for extension in (".ebwt", ".ebwtl"):
        if all(Path(f"{index}{suffix}{extension}").is_file() for suffix in suffixes):
            alias = workdir / "bowtie_index"
            if any(c.isspace() for c in str(alias)):
                raise RuntimeError(f"El directorio temporal tiene espacios: {workdir}")
            for suffix in suffixes:
                source = Path(f"{index}{suffix}{extension}").resolve()
                Path(f"{alias}{suffix}{extension}").symlink_to(source)
            return alias
    raise RuntimeError(f"No se pudo preparar el índice Bowtie1: {index}")


def run_mapper(trimmed: Path, base: Path, config: dict, index: Path) -> Path:
    collapsed = base / "mapped" / "collapsed.fa"
    arf = base / "mapped" / "genome.arf"
    collapsed.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="mapper_") as td:
        workdir = Path(td)
        fastq = workdir / "reads.fastq"
        with gzip.open(trimmed, "rb") as fi, fastq.open("wb") as fo:
            shutil.copyfileobj(fi, fo)
        index_alias = _stage_bowtie_index(index, workdir)
        command = ["mapper.pl", str(fastq), "-e", "-h", "-j", "-l",
                   str(config["min_length_nt"]), "-m", "-s", str(collapsed),
                   "-p", str(index_alias), "-t", str(arf), "-o", str(config.get("threads", 4))]
        run_cmd(command, base / "logs" / "mapper.log")
    if any(not f.is_file() or f.stat().st_size == 0 for f in (collapsed, arf)):
        raise RuntimeError("mapper.pl no produjo collapsed.fa / genome.arf con contenido")
    return collapsed


def run_quantifier(collapsed: Path, base: Path, config: dict, mature: Path, hairpin: Path) -> Path:
    """Run miRDeep2 from a space-free directory, retaining its full report."""
    quant_dir = base / "quantifier"
    if quant_dir.exists():
        raise FileExistsError(f"Ya existe el resultado de quantifier: {quant_dir}")
    with tempfile.TemporaryDirectory(prefix="quantifier_") as td:
        workdir = Path(td)
        for source, destination in ((collapsed, "collapsed.fa"),
                                    (mature, "mature.fa"), (hairpin, "hairpin.fa")):
            shutil.copy2(source, workdir / destination)
        cmd = ["quantifier.pl", "-p", "hairpin.fa", "-m", "mature.fa",
               "-r", "collapsed.fa", "-t", config.get("species", "hsa"), "-d",
               "-g", str(config.get("quantifier_mismatches", 1)),
               "-e", str(config.get("mature_upstream_nt", 2)),
               "-f", str(config.get("mature_downstream_nt", 5))]
        if config.get("quantifier_k", True):
            cmd.append("-k")
        cmd.extend(["-y", "run"])
        run_cmd(cmd, base / "logs" / "quantifier.log", cwd=workdir)
        matches = [p for p in workdir.rglob("miRNAs_expressed_all_samples_*")
                   if p.is_file() and p.suffix.lower() in (".csv", ".txt", "")]
        if len(matches) != 1 or not matches[0].stat().st_size:
            raise RuntimeError("quantifier.pl no produjo una tabla de expresión no vacía")
        # Copy complete analysis tree including read / mature ARF for nonduplicated counting.
        shutil.copytree(workdir, quant_dir,
                        ignore=shutil.ignore_patterns("collapsed.fa", "mature.fa", "hairpin.fa"))
    return quant_dir / "miRNAs_expressed_all_samples_run.csv"


def parse_counts(path: Path) -> dict[str, int]:
    """Reject invalid/fractional counts; never silently truncate as int(float)."""
    counts: dict[str, int] = {}
    with path.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                raise ValueError(f"Fila sin conteo ({path}:{number})")
            name, raw = parts[0], parts[1]
            try:
                count = Decimal(raw)
            except InvalidOperation as exc:
                raise ValueError(f"Conteo no numérico {name!r}: {raw!r} ({path}:{number})") from exc
            if not count.is_finite() or count < 0 or count != count.to_integral_value():
                raise ValueError(f"Conteo no entero/no válido {name!r}={raw!r}: {path}:{number}")
            if name in counts:
                raise ValueError(f"miRNA duplicado en quantifier: {name} ({path}:{number})")
            counts[name] = int(count)
    if not counts:
        raise ValueError(f"No se encontraron conteos: {path}")
    return counts


def names_from_mature(path: Path, species: str) -> set[str]:
    names = set()
    with path.open(encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name.startswith(species + "-"):
                    names.add(name)
    if not names:
        raise ValueError(f"No hay entradas {species} en mature.fa: {path}")
    return names


def write_matrix(per_sample: dict[str, dict[str, int]], output: Path, known: set[str]) -> None:
    unknown = set().union(*(set(x) for x in per_sample.values())) - known
    if unknown:
        raise ValueError(f"miRNAs fuera del FASTA maduro ({len(unknown)}): {sorted(unknown)[:10]}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        samples = list(per_sample)
        writer.writerow(["miRNA", *samples])
        for mirna in sorted(known):
            writer.writerow([mirna, *(per_sample[s].get(mirna, 0) for s in samples)])


def load_config(path: Path, region: str) -> dict:
    raw = json.loads(path.read_text(encoding="utf-8"))
    config = {**raw["shared"], **raw.get("regions", {}).get(region, {})}
    return config


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run_pipeline(args: argparse.Namespace) -> None:
    config = load_config(args.config, args.region)
    selected = {item.strip() for item in args.ids.split(",") if item.strip()} if args.ids else None
    samples = load_manifest(args.metadata, args.region, args.raw_dir.resolve(), selected_ids=selected)
    if args.output.exists():
        raise FileExistsError(f"Destino existente; no sobrescribir: {args.output}")
    LOGGER.info("Muestras seleccionadas: %s", ", ".join(s["ID"] for s in samples))
    for s in samples:
        LOGGER.info("%s -> %s", s["ID"], s["raw"])
    if args.command == "plan":
        return
    mature = args.mature.resolve()
    hairpin = args.hairpin.resolve()
    reference_manifest = None
    if args.genome_fasta is not None:
        index, reference_manifest = prepare_index(
            args.genome_fasta, args.reference_cache, args.genome_assembly)
        LOGGER.info("Bowtie1 index preparado o recuperado: %s", index)
    else:
        index = args.bowtie_index.resolve()
    for path in (mature, hairpin):
        if not path.is_file():
            raise FileNotFoundError(f"Referencia ausente: {path}")
    validate_index(index)
    commands = ["cutadapt", "mapper.pl", "quantifier.pl"]
    if args.fastqc:
        commands.append("fastqc")
    versions = require_tools(commands)
    # Preflight complete before writing anything.
    args.output.mkdir(parents=True)
    shutil.copy2(args.metadata.resolve(), args.output / "metadata_snapshot.tsv")
    shutil.copy2(args.config.resolve(), args.output / "config_snapshot.json")
    (args.output / "provenance.json").write_text(json.dumps({
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "region": args.region, "config": config, "metadata": str(args.metadata.resolve()),
        "mature": str(mature), "hairpin": str(hairpin), "bowtie1_prefix": str(index),
        "sha256": {"mature": sha256_file(mature), "hairpin": sha256_file(hairpin),
                   "metadata": sha256_file(args.metadata.resolve()),
                   "config": sha256_file(args.config.resolve())},
        "tools": versions, "samples": [{k: str(v) for k, v in s.items()} for s in samples],
        "reference": reference_manifest or {
            "source": "existing_index",
            "assembly_label": args.genome_assembly,
            "assembly_unverified": True,
            "index_sha256": {p.name: digest_file(p) for p in index_parts(index)},
        },
        "status": "IN_PROGRESS"
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    name_to_feature, feature_info = mature_features(mature, config.get("species", "hsa"))
    counts = {}
    metrics = {}
    ambiguous_details = {}
    for s in samples:
        sample_id = s["ID"]
        base = args.output / "samples" / sample_id
        base.mkdir(parents=True)
        LOGGER.info("[%s/%s] %s", args.region, len(samples), sample_id)
        profile_lengths(s["raw"], base / "raw_lengths.tsv")
        if args.fastqc:
            qcdir = base / "fastqc"
            qcdir.mkdir()
            run_cmd(["fastqc", "--outdir", str(qcdir), str(s["raw"])], base / "logs" / "fastqc_raw.log")
        trimmed = base / "trimmed.fastq.gz"
        trim_sample(s["raw"], trimmed, base, config)
        profile_lengths(trimmed, base / "trimmed_lengths.tsv")
        if args.fastqc:
            run_cmd(["fastqc", "--outdir", str(qcdir), str(trimmed)], base / "logs" / "fastqc_trimmed.log")
        collapsed = run_mapper(trimmed, base, config, index)
        run_quantifier(collapsed, base, config, mature, hairpin)
        ambiguous_details[sample_id] = Counter()
        counts[sample_id], metrics[sample_id] = count_sample(
            collapsed, base / "quantifier", name_to_feature,
            upstream=config.get("mature_upstream_nt", 2),
            downstream=config.get("mature_downstream_nt", 5),
            ambiguous_details=ambiguous_details[sample_id])
        LOGGER.info("%s: %d lecturas asignadas de %d (%.2f%%); ambiguas %d",
                    sample_id, metrics[sample_id]["reads_assigned_unambiguously"],
                    metrics[sample_id]["collapsed_total_reads"],
                    100 * metrics[sample_id]["reads_assigned_unambiguously"] /
                    metrics[sample_id]["collapsed_total_reads"],
                    metrics[sample_id]["reads_ambiguous_different_mature"])
    known = set(feature_info)
    write_matrix(counts, args.output / f"counts_{args.region}.tsv", known)
    write_features(feature_info, args.output / "miRNA_features.tsv")
    write_count_qc(metrics, args.output / f"quantification_qc_{args.region}.tsv")
    write_ambiguities(ambiguous_details, args.output / f"ambiguous_mature_assignments_{args.region}.tsv")
    provenance = args.output / "provenance.json"
    record = json.loads(provenance.read_text(encoding="utf-8"))
    record.update({"status": "COMPLETED", "miRNA_features": len(known), "sample_columns": len(counts),
                   "count_policy": "mature_reference_sequence_equivalence_class; one_count_per_collapsed_read; multiple_distinct_classes_unassigned",
                   "quantification_qc": str(args.output / f"quantification_qc_{args.region}.tsv")})
    provenance.write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
    LOGGER.info("Matriz generada: %s", args.output / f"counts_{args.region}.tsv")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["plan", "run"], help="plan valida nombres; run ejecuta")
    parser.add_argument("--region", required=True, choices=REGIONS)
    parser.add_argument("--metadata", type=Path, required=True, help="Metadata_comun exportado como TSV/CSV")
    parser.add_argument("--raw-dir", type=Path, required=True, help="Directorio local de FASTQ de la región")
    parser.add_argument("--output", type=Path, required=True, help="Directorio NUEVO, no existente")
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    parser.add_argument("--ids", type=str, default="", help="ID piloto: A1 o A1,B2")
    parser.add_argument("--mature", type=Path, default=Path("../references/mature.fa"))
    parser.add_argument("--hairpin", type=Path, default=Path("../references/hairpin.fa"))
    ref = parser.add_mutually_exclusive_group()
    ref.add_argument("--bowtie-index", type=Path, default=Path("../references/hg38_index"),
                     help="Prefijo de seis ficheros del índice Bowtie1 existente")
    ref.add_argument("--genome-fasta", type=Path,
                     help="FASTA genómico local; crea/reutiliza índice Bowtie1 en caché")
    parser.add_argument("--genome-assembly", type=str, default="GRCh38",
                        help="Etiqueta declarada del ensamblaje; no valida identidad")
    parser.add_argument("--reference-cache", type=Path, default=Path("../reference_cache"),
                        help="Carpeta persistente para índices Bowtie1, fuera de Git")
    parser.add_argument("--fastqc", action="store_true", help="FastQC antes/después; no modifica conteos")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format="%(levelname)s: %(message)s")
    try:
        run_pipeline(args)
    except (ValueError, FileNotFoundError, FileExistsError, RuntimeError, subprocess.CalledProcessError, OSError) as exc:
        LOGGER.error("Pipeline detenido: %s", exc)
        sys.exit(1)


if __name__ == "__main__":
    main()