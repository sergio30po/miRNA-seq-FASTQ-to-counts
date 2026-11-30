#!/usr/bin/env python3
"""Configurable small-RNA FASTQ R1 -> known mature-miRNA integer counts.

Requires Cutadapt, miRDeep2, Bowtie1 genome index, and matched mature/hairpin
references. Does not modify input FASTQ or previously generated results.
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
from inputs import DEFAULT_SAMPLE_REGEX, discover_samples, manifest_samples
from reference_index import prepare_index, index_parts, digest_file
from datetime import datetime, timezone
from pathlib import Path

LOGGER = logging.getLogger("mirna_pipeline")
def load_samples(args: argparse.Namespace, selected_ids: set[str] | None) -> list[dict]:
    manifest = getattr(args, "metadata", None)
    fastq_dir = getattr(args, "fastq_dir", None)
    if manifest is not None:
        return manifest_samples(manifest, fastq_dir, selected_ids)
    if fastq_dir is None:
        raise ValueError("Indica --fastq-dir o --metadata con sample_id y fastq_r1")
    return discover_samples(
        fastq_dir,
        getattr(args, "fastq_pattern", "auto"),
        getattr(args, "sample_regex", DEFAULT_SAMPLE_REGEX),
        selected_ids,
    )


def _open_fastq(path: Path, mode: str):
    return gzip.open(path, mode) if path.name.endswith(".gz") else path.open(mode)


def prepare_sample_fastq(files: tuple[Path, ...], base: Path) -> Path:
    """Return single input or merge multiple lanes without losing any records."""
    if len(files) == 1:
        return files[0]
    combined = base / "merged_raw.fastq.gz"
    if combined.exists():
        raise FileExistsError(f"FASTQ intermedio existente: {combined}")
    with gzip.open(combined, "wb") as dest:
        for path in files:
            with _open_fastq(path, "rb") as source:
                shutil.copyfileobj(source, dest)
    return combined


def validate_index(prefix: Path) -> None:
    # Bowtie 1 can produce either .ebwt or large .ebwtl indices.
    suffixes = (".1", ".2", ".3", ".4", ".rev.1", ".rev.2")
    if not any(all(Path(str(prefix) + suf + ext).is_file() for suf in suffixes)
               for ext in (".ebwt", ".ebwtl")):
        raise FileNotFoundError(f"Índice Bowtie1 incompleto (prefijo): {prefix}")


def conda_package_version(executable: Path, package: str) -> str | None:
    """Identify the package owning an executable in a Conda environment."""
    prefix = executable.absolute().parent.parent
    relative = executable.absolute().relative_to(prefix).as_posix()
    metadata = prefix / "conda-meta"

    for path in sorted(metadata.glob(f"{package}-*.json")):
        record = json.loads(path.read_text(encoding="utf-8"))

        if record.get("name") != package:
            continue

        if relative not in record.get("files", []):
            continue

        version = record.get("version")
        build = record.get("build")

        if version and build:
            return f"{package} {version} ({build})"

    return None


def require_tools(executables: list[str]) -> dict[str, str]:
    packages = {
        "cutadapt": "cutadapt",
        "mapper.pl": "mirdeep2",
        "quantifier.pl": "mirdeep2",
        "bowtie": "bowtie",
        "bowtie-build": "bowtie",
        "fastqc": "fastqc",
    }

    version_commands = {
        "cutadapt", "bowtie", "bowtie-build", "fastqc"
    }

    versions = {}

    for command in executables:
        executable = shutil.which(command)

        if not executable:
            raise RuntimeError(f"Programa no encontrado en PATH: {command}")

        version = None

        if command in packages:
            version = conda_package_version(
                Path(executable), packages[command]
            )

        if version is None and command in version_commands:
            try:
                result = subprocess.run(
                    [executable, "--version"],
                    capture_output=True,
                    text=True,
                    timeout=10,
                    check=False,
                )

                if result.returncode == 0:
                    lines = (result.stdout or result.stderr).splitlines()
                    if lines:
                        version = lines[0].strip()

            except (OSError, subprocess.TimeoutExpired):
                pass

        versions[command] = (
            version or "Disponible (versión no determinada)"
        )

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
    with _open_fastq(path, "rt") as stream:
        while True:
            header = stream.readline()
            if not header:
                break
            sequence = stream.readline()
            separator = stream.readline()
            quality = stream.readline()
            if (not sequence or not separator or not quality or
                    not header.startswith("@") or not separator.startswith("+") or
                    len(sequence.rstrip("\r\n")) != len(quality.rstrip("\r\n"))):
                raise ValueError(f"Registro FASTQ inválido o truncado: {path}")
            counts[len(sequence.rstrip("\r\n"))] += 1
    if not counts:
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
    adapter_5prime = config.get("adapter_5prime", "")
    if adapter_5prime and not re.fullmatch(r"[ACGT]+", adapter_5prime):
        raise ValueError("Adaptador 5-prime no válido")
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
        if adapter_5prime:
            stage1.extend(["-g", "^" + adapter_5prime])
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
                   str(config["min_length_nt"]), "-m", "-s", str(collapsed.resolve()),
                   "-p", str(index_alias), "-t", str(arf.resolve()), "-o", str(config.get("threads", 4))]
        run_cmd(command, base / "logs" / "mapper.log", cwd=workdir)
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


def load_config(path: Path, args: argparse.Namespace | None = None) -> dict:
    raw = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict) or "adapter_3prime" not in raw:
        raise ValueError("Se requiere configuración plana con adapter_3prime")
    config = dict(raw)
    options = {
        "adapter_3prime": "adapter_3prime",
        "adapter_5prime": "adapter_5prime",
        "randomer_5prime": "randomer_5prime",
        "randomer_3prime": "randomer_3prime",
        "min_length": "min_length_nt",
        "max_length": "max_length_nt",
        "species": "species",
        "threads": "threads",
    }
    if args:
        for key, config_key in options.items():
            value = getattr(args, key, None)
            if value is not None:
                config[config_key] = value
    for key in ("randomer_5prime", "randomer_3prime", "min_length_nt", "threads"):
        if not isinstance(config.get(key), int) or isinstance(config[key], bool):
            raise ValueError(f"Parámetro entero obligatorio: {key}")
    if (config["randomer_5prime"] < 0 or config["randomer_3prime"] < 0 or
            config["min_length_nt"] < 1 or config["threads"] < 1):
        raise ValueError("Randomers, longitud mínima o threads fuera de rango")
    max_length = config.get("max_length_nt")
    if max_length is not None and (not isinstance(max_length, int) or
                                   max_length < config["min_length_nt"]):
        raise ValueError("Longitud máxima inválida")
    if not config.get("species") or not isinstance(config["species"], str):
        raise ValueError("Especifica un código de especie miRBase (p. ej., hsa)")
    for key in ("adapter_3prime", "adapter_5prime"):
        sequence = config.get(key, "")
        if not isinstance(sequence, str) or (key == "adapter_3prime" and not sequence):
            raise ValueError(f"Adaptador no válido: {key}")
        if sequence and not re.fullmatch(r"[ACGT]+", sequence):
            raise ValueError(f"Adaptador no válido: {key}")
    return config


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run_pipeline(args: argparse.Namespace) -> None:
    config = load_config(args.config, args)
    selected = {item.strip() for item in args.ids.split(",") if item.strip()} if args.ids else None
    samples = load_samples(args, selected)
    if args.output.exists():
        raise FileExistsError(f"Destino existente; no sobrescribir: {args.output}")
    LOGGER.info("Muestras detectadas: %s", ", ".join(s["ID"] for s in samples))
    for sample in samples:
        LOGGER.info("%s: %s", sample["ID"], ", ".join(str(p) for p in sample["raw_files"]))
    if args.command == "plan":
        return
    if args.mature is None or args.hairpin is None:
        raise ValueError("Las referencias --mature y --hairpin son obligatorias")
    mature = args.mature.resolve()
    hairpin = args.hairpin.resolve()
    for path in (mature, hairpin):
        if not path.is_file():
            raise FileNotFoundError(f"Referencia ausente: {path}")
    reference_manifest = None
    if args.genome_fasta is not None:
        index, reference_manifest = prepare_index(
            args.genome_fasta, args.reference_cache, args.genome_assembly)
        LOGGER.info("Índice Bowtie1 disponible: %s", index)
    else:
        if args.bowtie_index is None:
            raise ValueError("Especifica --genome-fasta o --bowtie-index")
        index = args.bowtie_index.resolve()
    validate_index(index)
    commands = ["cutadapt", "mapper.pl", "quantifier.pl", "bowtie"]
    if args.genome_fasta is not None:
        commands.append("bowtie-build")
    if args.fastqc:
        commands.append("fastqc")
    versions = require_tools(commands)
    args.output.mkdir(parents=True)
    shutil.copy2(args.config.resolve(), args.output / "config_snapshot.json")
    if args.metadata is not None:
        shutil.copy2(args.metadata.resolve(), args.output / "metadata_snapshot.tsv")
    with (args.output / "sample_manifest.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "fastq_r1", "sha256"])
        for sample in samples:
            for path in sample["raw_files"]:
                writer.writerow([sample["ID"], str(path), sha256_file(path)])
    (args.output / "provenance.json").write_text(json.dumps({
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "config": config,
        "input_mode": "manifest" if args.metadata is not None else "discovery",
        "mature": str(mature), "hairpin": str(hairpin), "bowtie1_prefix": str(index),
        "sha256": {"mature": sha256_file(mature), "hairpin": sha256_file(hairpin),
                   "manifest": sha256_file(args.output / "sample_manifest.tsv"),
                   "config": sha256_file(args.config.resolve())},
        "tools": versions,
        "runtime": {
            "python_version": sys.version.split()[0],
            "container_reference": getattr(args, "container_reference", None),
            "container_image_id": getattr(args, "container_image_id", None),
            "dependency_lock_sha256": (
                sha256_file(Path("/tmp/linux-64.explicit.txt"))
                if Path("/tmp/linux-64.explicit.txt").is_file()
                else None
            ),
        },
        "source_sha256": {
            "pipeline.py": sha256_file(Path(__file__).resolve()),
            "count_mature.py": sha256_file(Path(__file__).resolve().with_name("count_mature.py")),
            "reference_index.py": sha256_file(Path(__file__).resolve().with_name("reference_index.py")),
            "inputs.py": sha256_file(Path(__file__).resolve().with_name("inputs.py")),
        },
        "samples": [{"sample_id": s["ID"], "fastq_r1": list(map(str, s["raw_files"]))}
                    for s in samples],
        "reference": reference_manifest or {
            "source": "existing_index", "assembly_label": args.genome_assembly,
            "assembly_unverified": True,
            "index_sha256": {p.name: digest_file(p) for p in index_parts(index)},
        },
        "status": "IN_PROGRESS"
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    name_to_feature, feature_info = mature_features(mature, config.get("species", "hsa"))
    counts = {}
    metrics = {}
    ambiguous_details = {}
    for number, sample in enumerate(samples, 1):
        sample_id = sample["ID"]
        base = args.output / "samples" / sample_id
        base.mkdir(parents=True)
        LOGGER.info("[%d/%d] %s", number, len(samples), sample_id)
        raw = prepare_sample_fastq(sample["raw_files"], base)
        profile_lengths(raw, base / "raw_lengths.tsv")
        if args.fastqc:
            qcdir = base / "fastqc"
            qcdir.mkdir()
            run_cmd(["fastqc", "--outdir", str(qcdir), str(raw)],
                    base / "logs" / "fastqc_raw.log")
        trimmed = base / "trimmed.fastq.gz"
        trim_sample(raw, trimmed, base, config)
        profile_lengths(trimmed, base / "trimmed_lengths.tsv")
        if args.fastqc:
            run_cmd(["fastqc", "--outdir", str(qcdir), str(trimmed)],
                    base / "logs" / "fastqc_trimmed.log")
        collapsed = run_mapper(trimmed, base, config, index)
        run_quantifier(collapsed, base, config, mature, hairpin)
        ambiguous_details[sample_id] = Counter()
        counts[sample_id], metrics[sample_id] = count_sample(
            collapsed, base / "quantifier", name_to_feature,
            upstream=config.get("mature_upstream_nt", 2),
            downstream=config.get("mature_downstream_nt", 5),
            ambiguous_details=ambiguous_details[sample_id])
        LOGGER.info("%s: %d lecturas asignadas de %d; ambiguas %d",
                    sample_id, metrics[sample_id]["reads_assigned_unambiguously"],
                    metrics[sample_id]["collapsed_total_reads"],
                    metrics[sample_id]["reads_ambiguous_different_mature"])
    known = set(feature_info)
    write_matrix(counts, args.output / "counts.tsv", known)
    write_features(feature_info, args.output / "miRNA_features.tsv")
    write_count_qc(metrics, args.output / "quantification_qc.tsv")
    write_ambiguities(ambiguous_details, args.output / "ambiguous_mature_assignments.tsv")
    from validate_counts import validate
    validate(args.output)
    provenance = args.output / "provenance.json"
    record = json.loads(provenance.read_text(encoding="utf-8"))
    record.update({
        "status": "COMPLETED", "validated_counts": True,
        "miRNA_features": len(known), "sample_columns": len(counts),
        "count_policy": "mature_reference_sequence_equivalence_class; one_count_per_collapsed_read; multiple_distinct_classes_unassigned",
        "quantification_qc": str(args.output / "quantification_qc.tsv"),
        "counts_sha256": sha256_file(args.output / "counts.tsv"),
    })
    provenance.write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
    LOGGER.info("Matriz validada: %s", args.output / "counts.tsv")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["plan", "run"],
                        help="plan valida muestras sin alterar archivos; run ejecuta")
    parser.add_argument("--fastq-dir", type=Path,
                        help="Directorio con FASTQ de R1; no requiere metadatos")
    parser.add_argument("--fastq-pattern", default="auto",
                        help="Patrón glob de entrada (opcional ** para subdirectorios)")
    parser.add_argument("--sample-regex", default=DEFAULT_SAMPLE_REGEX,
                        help="Regex completa con grupo (?P<sample>...) para IDs")
    parser.add_argument("--metadata", type=Path,
                        help="Manifiesto OPCIONAL con columnas sample_id y fastq_r1")
    parser.add_argument("--output", type=Path, required=True,
                        help="Directorio de resultados NUEVO, no existente")
    parser.add_argument("--config", type=Path, default=Path("config/pipeline.json"))
    parser.add_argument("--ids", default="", help="Selección opcional: muestra1,muestra2")
    parser.add_argument("--mature", type=Path, help="FASTA de miRNAs maduros")
    parser.add_argument("--hairpin", type=Path, help="FASTA de precursores miRNA")
    ref = parser.add_mutually_exclusive_group()
    ref.add_argument("--bowtie-index", type=Path,
                     help="Prefijo de los seis archivos de índice Bowtie1")
    ref.add_argument("--genome-fasta", type=Path,
                     help="FASTA genómico para construir/reutilizar índice Bowtie1")
    parser.add_argument("--genome-assembly", default="unspecified",
                        help="Etiqueta informativa del genoma; no prueba su identidad")
    parser.add_argument("--reference-cache", type=Path, default=Path("reference_cache"))
    parser.add_argument("--adapter-3prime", dest="adapter_3prime")
    parser.add_argument("--adapter-5prime", dest="adapter_5prime")
    parser.add_argument("--randomer-5prime", dest="randomer_5prime", type=int)
    parser.add_argument("--randomer-3prime", dest="randomer_3prime", type=int)
    parser.add_argument("--min-length", type=int)
    parser.add_argument("--max-length", type=int)
    parser.add_argument("--species", help="Prefijo de especie miRBase: hsa, mmu, etc.")
    parser.add_argument("--threads", type=int)
    parser.add_argument("--fastqc", action="store_true", help="FastQC antes y después del recorte")
    parser.add_argument("--container-reference")
    parser.add_argument("--container-image-id")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(levelname)s: %(message)s")
    try:
        if args.command == "run" and (args.mature is None or args.hairpin is None):
            raise ValueError("Para ejecutar, indica --mature y --hairpin")
        run_pipeline(args)
    except (ValueError, NotADirectoryError, FileNotFoundError, FileExistsError,
            RuntimeError, subprocess.CalledProcessError, OSError) as exc:
        LOGGER.error("Pipeline detenido: %s", exc)
        sys.exit(1)


if __name__ == "__main__":
    main()