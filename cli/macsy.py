from __future__ import annotations

import csv
import concurrent.futures
import logging
import shutil
import subprocess
import threading
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

from cli.config import MacSyFinderOptions
from cli.models import DownloadedAssembly

LOGGER = logging.getLogger(__name__)


def run_macsyfinder(
    manifest: List,
    macsy_dir: Path,
    options: MacSyFinderOptions,
    prodigal_binary: str = "prodigal",
) -> Optional[Path]:
    binary = shutil.which(options.binary)
    if not binary:
        raise RuntimeError(f"MacSyFinder binary '{options.binary}' not found on PATH")

    run_name = datetime.now(timezone.utc).strftime("run_%Y%m%d_%H%M%S")
    run_root = macsy_dir / run_name
    per_genome_dir = run_root / "per_genome"
    per_genome_dir.mkdir(parents=True, exist_ok=True)
    LOGGER.info("Running MacSyFinder (%s) per genome into %s", options.model, run_root)

    collected: List[Tuple[str, Path]] = []
    total = len(manifest)
    progress = {"n": 0}
    lock = threading.Lock()

    def run_one(item: DownloadedAssembly) -> tuple[str, Optional[Path]]:
        fasta = _prepare_protein_input(item, prodigal_binary)
        if not fasta:
            LOGGER.warning(
                "Skipping %s because no usable protein FASTA is available",
                item.record.accession,
            )
            return item.record.accession, None
        out_dir = per_genome_dir / item.record.accession
        out_dir.mkdir(parents=True, exist_ok=True)
        summary = _invoke_macsyfinder(binary, options, fasta, out_dir)
        return item.record.accession, summary

    if options.jobs > 1:
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=options.jobs
        ) as executor:
            futures = {executor.submit(run_one, item): item for item in manifest}
            for future in concurrent.futures.as_completed(futures):
                acc, summary = future.result()
                with lock:
                    progress["n"] += 1
                    LOGGER.info(
                        "MacSyFinder %d/%d done (%s)", progress["n"], total, acc
                    )
                if summary:
                    collected.append((acc, summary))
    else:
        for item in manifest:
            acc, summary = run_one(item)
            with lock:
                progress["n"] += 1
                LOGGER.info("MacSyFinder %d/%d done (%s)", progress["n"], total, acc)
            if summary:
                collected.append((acc, summary))

    if not collected:
        LOGGER.warning("No MacSyFinder outputs were generated.")
        return None
    aggregate_path = run_root / "all_systems.tsv"
    aggregate_macsyfinder(collected, aggregate_path)
    aggregate_best_solutions(run_root)
    LOGGER.info(
        "Aggregated %d MacSyFinder summaries into %s", len(collected), aggregate_path
    )
    return run_root


def _invoke_macsyfinder(
    binary: str, options: MacSyFinderOptions, fasta: Path, out_dir: Path
) -> Optional[Path]:
    cmd = [
        binary,
        "--sequence-db",
        str(fasta),
        "--out-dir",
        str(out_dir),
        "-m",
        options.model,
        "--db-type",
        options.db_type,
    ]
    cmd.extend(options.extra_args)
    LOGGER.debug("Running MacSyFinder: %s", " ".join(cmd))

    result = subprocess.run(
        cmd, check=False, capture_output=True, text=True, cwd=out_dir
    )
    log_path = out_dir / "macsyfinder.log"
    log_path.write_text(result.stdout + "\n" + result.stderr, encoding="utf-8")
    if result.returncode != 0:
        LOGGER.error("MacSyFinder failed for %s (exit %s)", fasta, result.returncode)
        return None
    archives = _collect_archives(out_dir)
    if archives:
        LOGGER.debug(
            "Collected %d MacSyFinder archive(s) for %s", len(archives), out_dir.name
        )
    summary = _locate_summary(out_dir)
    if not summary:
        LOGGER.warning(
            "MacSyFinder run succeeded but all_systems.tsv is missing under %s", out_dir
        )
        return None
    return summary


def aggregate_macsyfinder(
    entries: Iterable[Tuple[str, Path]], destination: Path
) -> None:
    header: Optional[List[str]] = None
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for accession, path in entries:
            with path.open("r", encoding="utf-8") as src:
                reader = csv.reader(
                    (line for line in src if not line.startswith("#")), delimiter="\t"
                )
                try:
                    current_header = next(reader)
                except StopIteration:
                    continue
                row_header = ["assembly_accession"] + current_header
                if header is None:
                    header = row_header
                    writer.writerow(header)
                for row in reader:
                    writer.writerow([accession] + row)
    LOGGER.info(
        "Aggregated %d MacSyFinder summaries into %s", len(entries), destination
    )


def aggregate_best_solutions(run_root: Path) -> None:
    """Aggregate per-genome all_best_solutions.tsv (or best_solution.tsv) into run root."""
    per_genome = run_root / "per_genome"
    if not per_genome.exists():
        LOGGER.warning(
            "No per_genome directory at %s; skipping best-solution aggregation.",
            per_genome,
        )
        return

    destination = run_root / "all_best_solutions.tsv"
    header: Optional[List[str]] = None
    with destination.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for genome_dir in sorted(per_genome.iterdir()):
            if not genome_dir.is_dir():
                continue
            acc = genome_dir.name
            # Prefer all_best_solutions.tsv if present, else fall back to best_solution.tsv
            source = genome_dir / "all_best_solutions.tsv"
            if not source.exists():
                source = genome_dir / "best_solution.tsv"
            if not source.exists():
                LOGGER.warning("No best-solution file found for %s; skipping.", acc)
                continue
            with source.open("r", encoding="utf-8") as src:
                reader = csv.reader(
                    (line for line in src if not line.startswith("#")), delimiter="\t"
                )
                try:
                    current_header = next(reader)
                except StopIteration:
                    continue
                row_header = ["assembly_accession"] + current_header
                if header is None:
                    header = row_header
                    writer.writerow(header)
                for row in reader:
                    writer.writerow([acc] + row)
    if header:
        LOGGER.info("Aggregated best solutions into %s", destination)


def _generate_completeness_report(run_dir: Path) -> None:
    """Write per-system completeness (mandatory hit count) into run root."""
    per_genome_dir = run_dir / "per_genome"
    if not per_genome_dir.exists():
        return

    report_path = run_dir / "systems_completeness.tsv"
    rows: list[list[str]] = []

    for genome_dir in per_genome_dir.iterdir():
        if not genome_dir.is_dir():
            continue
        accession = genome_dir.name
        best_solution = genome_dir / "best_solution.tsv"
        if not best_solution.exists():
            continue

        with best_solution.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"
            )
            # sys_id -> {mandatory: count, accessory: count}
            per_sys: dict[str, dict[str, int]] = {}
            for row in reader:
                sys_id = row.get("sys_id")
                model_fqn = row.get("model_fqn")
                status = row.get("hit_status", "")
                if not sys_id or not model_fqn:
                    continue
                sys_name = model_fqn.split("/")[-1]
                per_sys.setdefault(
                    sys_id, {"mandatory": 0, "accessory": 0, "system": sys_name}
                )
                if status == "mandatory":
                    per_sys[sys_id]["mandatory"] += 1
                elif status == "accessory":
                    per_sys[sys_id]["accessory"] += 1
            for sys_id, counts in per_sys.items():
                rows.append(
                    [
                        accession,
                        counts["system"],
                        sys_id,
                        str(counts["mandatory"]),
                        str(counts["accessory"]),
                    ]
                )

    if not rows:
        return

    with report_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "assembly_accession",
                "system",
                "sys_id",
                "mandatory_hits",
                "accessory_hits",
            ]
        )
        writer.writerows(rows)
    LOGGER.info("Wrote completeness report to %s", report_path)


def _prepare_protein_input(
    assembly: DownloadedAssembly, prodigal_binary: str
) -> Optional[Path]:
    """Return a protein FASTA, deriving one with Prodigal if needed."""
    protein = assembly.get("protein") or assembly.get("protein_predicted")
    if protein and protein.exists():
        return protein
    genomic = assembly.get("genomic")
    if not genomic or not genomic.exists():
        return None

    binary = shutil.which(prodigal_binary)
    if not binary:
        LOGGER.error(
            "Prodigal binary '%s' not found; cannot derive proteins for %s",
            prodigal_binary,
            assembly.record.accession,
        )
        return None

    LOGGER.info(
        "Using Prodigal (%s) to derive proteins for %s",
        binary,
        assembly.record.accession,
    )
    dest = genomic.with_suffix("").with_suffix(
        ""
    )  # drop double suffix if .fna.gz -> .fna -> .fna_prodigal
    dest = dest.parent / f"{dest.name}_prodigal_proteins.faa"

    cmd = [
        binary,
        "-i",
        str(genomic),
        "-a",
        str(dest),
        "-p",
        "single",
    ]
    LOGGER.info("Running Prodigal for %s", assembly.record.accession)
    result = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if result.returncode != 0:
        LOGGER.error(
            "Prodigal failed for %s (exit %s): %s",
            assembly.record.accession,
            result.returncode,
            result.stderr.strip(),
        )
        return None

    assembly.add_file("protein_predicted", dest)
    return dest


def _generate_matrix(run_dir: Path, component_matrix: bool = False) -> None:
    """Build a matrix of system counts per strain using best_solution.tsv."""
    per_genome_dir = run_dir / "per_genome"
    if not per_genome_dir.exists():
        LOGGER.warning(
            "No per_genome directory found under %s; skipping matrix.", run_dir
        )
        return

    metadata = _load_metadata(run_dir)

    system_ids: dict[str, dict[str, set[str]]] = {}
    all_systems_names: set[str] = set()

    for genome_dir in per_genome_dir.iterdir():
        if not genome_dir.is_dir():
            continue
        accession = genome_dir.name
        best_solution = genome_dir / "best_solution.tsv"
        if not best_solution.exists():
            LOGGER.warning("No best_solution.tsv for %s; skipping.", accession)
            continue

        with best_solution.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"
            )
            for row in reader:
                status = row.get("hit_status", "")
                if status != "mandatory":
                    continue
                sys_id = row.get("sys_id")
                model_fqn = row.get("model_fqn")
                if not sys_id or not model_fqn:
                    continue
                sys_name = model_fqn.split("/")[-1]
                all_systems_names.add(sys_name)
                system_ids.setdefault(accession, {}).setdefault(sys_name, set()).add(
                    sys_id
                )

    if not system_ids:
        LOGGER.warning("No systems found in best_solution.tsv files; skipping matrix.")
        return

    sorted_systems = sorted(all_systems_names)
    matrix_path = run_dir / "systems_matrix.tsv"

    with matrix_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        header = [
            "assembly_accession",
            "organism_name",
            "infraspecific_name",
        ] + sorted_systems
        writer.writerow(header)

        for accession in sorted(system_ids.keys()):
            meta = metadata.get(accession, {})
            row = [
                accession,
                meta.get("organism_name", ""),
                meta.get("infraspecific_name", ""),
            ]
            for sys_name in sorted_systems:
                row.append(str(len(system_ids[accession].get(sys_name, set()))))
            writer.writerow(row)

    LOGGER.info("Generated systems matrix at %s using best_solution.tsv", matrix_path)
    if component_matrix:
        _generate_component_matrix(run_dir, metadata)
    _generate_completeness_report(run_dir)


def _generate_component_matrix(
    run_dir: Path, metadata: dict[str, dict[str, str]]
) -> None:
    """Build a component-level matrix (system_component x assembly)."""
    per_genome_dir = run_dir / "per_genome"
    if not per_genome_dir.exists():
        LOGGER.warning(
            "No per_genome directory found under %s; skipping component matrix.",
            run_dir,
        )
        return

    components: set[str] = set()
    comp_counts: dict[str, dict[str, set[str]]] = {}

    for genome_dir in per_genome_dir.iterdir():
        if not genome_dir.is_dir():
            continue
        accession = genome_dir.name
        best_solution = genome_dir / "best_solution.tsv"
        if not best_solution.exists():
            continue
        with best_solution.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"
            )
            for row in reader:
                status = row.get("hit_status", "")
                if status not in {"mandatory", "accessory"}:
                    continue
                sys_id = row.get("sys_id")
                model_fqn = row.get("model_fqn")
                gene_name = row.get("gene_name")
                if not sys_id or not model_fqn or not gene_name:
                    continue
                sys_name = model_fqn.split("/")[-1]
                component = f"{sys_name}_{gene_name}"
                components.add(component)
                comp_counts.setdefault(accession, {}).setdefault(component, set()).add(
                    sys_id
                )

    if not comp_counts:
        LOGGER.warning("No component hits found; skipping component matrix.")
        return

    sorted_components = sorted(components)
    matrix_path = run_dir / "systems_components_matrix.tsv"
    with matrix_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        header = [
            "assembly_accession",
            "organism_name",
            "infraspecific_name",
        ] + sorted_components
        writer.writerow(header)

        for accession in sorted(comp_counts.keys()):
            meta = metadata.get(accession, {})
            row = [
                accession,
                meta.get("organism_name", ""),
                meta.get("infraspecific_name", ""),
            ]
            for comp in sorted_components:
                row.append(str(len(comp_counts[accession].get(comp, set()))))
            writer.writerow(row)
    LOGGER.info("Generated component matrix at %s", matrix_path)


def _locate_summary(out_dir: Path) -> Optional[Path]:
    """Return the first all_systems.tsv found, extracting archives if needed."""
    direct = out_dir / "all_systems.tsv"
    if direct.exists():
        return direct
    existing = _find_summary(out_dir)
    if existing:
        return existing
    extracted = _extract_archives(out_dir)
    if extracted:
        return _find_summary(out_dir)
    return None


def _find_summary(out_dir: Path) -> Optional[Path]:
    for candidate in out_dir.rglob("all_systems.tsv"):
        return candidate
    return None


def _extract_archives(out_dir: Path) -> bool:
    """Extract any MacSyFinder zip archives to make their contents discoverable."""
    extracted = False
    for archive in out_dir.rglob("*.zip"):
        try:
            with zipfile.ZipFile(archive) as zf:
                zf.extractall(archive.parent)
            extracted = True
            LOGGER.debug("Extracted MacSyFinder archive %s", archive)
        except zipfile.BadZipFile as exc:
            LOGGER.warning("Failed to extract %s: %s", archive, exc)
    return extracted


def _collect_archives(out_dir: Path) -> List[Path]:
    """Ensure MacSyFinder zip archives are stored at the per-genome root with their original names."""
    found: List[Path] = []
    for archive in out_dir.rglob("*.zip"):
        if archive.parent == out_dir:
            found.append(archive)
            continue
        destination = out_dir / archive.name
        try:
            shutil.copy2(archive, destination)
        except OSError as exc:
            LOGGER.warning(
                "Failed to copy archive %s -> %s: %s", archive, destination, exc
            )
            continue
        found.append(destination)
    return found


def _load_metadata(run_dir: Path) -> dict[str, dict[str, str]]:
    """Load metadata (organism, infraspecific) keyed by assembly accession."""
    metadata: dict[str, dict[str, str]] = {}
    metadata_path = run_dir.parent.parent / "metadata" / "assemblies.tsv"
    if metadata_path.exists():
        with metadata_path.open("r", encoding="utf-8") as meta_handle:
            meta_reader = csv.DictReader(meta_handle, delimiter="\t")
            for row in meta_reader:
                acc = row.get("accession")
                if not acc:
                    continue
                metadata[acc] = {
                    "organism_name": row.get("organism_name", ""),
                    "infraspecific_name": row.get("infraspecific_name", ""),
                }
    else:
        LOGGER.debug(
            "No metadata file found at %s; organism names will be empty.", metadata_path
        )
    return metadata
