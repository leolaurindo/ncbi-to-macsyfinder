from __future__ import annotations
from pathlib import Path
from typing import List, Optional
from datetime import datetime, timezone
import time

import typer

from cli import __version__
from cli.assemblies import fetch_assembly_records
from cli.config import DownloadOptions, MacSyFinderOptions, PipelineConfig
from cli.downloader import download_assemblies
from cli.fs import prepare_species_dirs, slugify
from cli.logging_utils import configure_logging, get_logger
from cli.macsy import _generate_matrix, run_macsyfinder
from cli.taxa import resolve_taxon

app = typer.Typer(help="Download all genomes for an NCBI species and run MacSyFinder.")
LOGGER = get_logger(__name__)


@app.callback()
def main(
    ctx: typer.Context,
    verbose: bool = typer.Option(
        False, "--verbose", "-v", help="Enable debug logging."
    ),
) -> None:
    """Global callback that configures shared context."""
    ctx.obj = {"verbose": verbose}


@app.command("run")
def run_pipeline(
    ctx: typer.Context,
    species: str = typer.Argument(
        ..., help="Scientific name, e.g. 'Escherichia coli'."
    ),
    output_dir: Path = typer.Option(
        Path("data"), "--output", "-o", help="Base output directory."
    ),
    api_key: Optional[str] = typer.Option(
        None, "--api-key", help="NCBI API key for higher rate limits."
    ),
    max_assemblies: int = typer.Option(
        0,
        "--max-assemblies",
        help="Limit the number of assemblies (0 = all).",
    ),
    download_concurrency: int = typer.Option(
        4,
        "--download-concurrency",
        help="Async download workers (higher uses more connections/bandwidth).",
    ),
    refseq_only: bool = typer.Option(
        False,
        "--refseq-only",
        help="Match the RefSeq species catalog (ignore GenBank assemblies).",
    ),
    genbank_only: bool = typer.Option(
        False,
        "--genbank-only",
        help="Use GenBank assemblies only (skip RefSeq).",
    ),
    proteins_only: bool = typer.Option(
        False,
        "--proteins-only",
        help="Download protein FASTA only; skip genomic downloads and Prodigal fallback.",
    ),
    macsyfinder_model: str = typer.Option(
        "TXSScan", "--macsyfinder-model", help="MacSyFinder model/profile to use."
    ),
    macsyfinder_binary: str = typer.Option(
        "macsyfinder", "--macsyfinder-binary", help="MacSyFinder executable."
    ),
    macsyfinder_db_type: str = typer.Option(
        "ordered_replicon",
        "--macsyfinder-db-type",
        help="MacSyFinder db type (e.g., ordered_replicon or unordered).",
    ),
    macsyfinder_jobs: int = typer.Option(
        1,
        "--macsyfinder-jobs",
        help="Parallel MacSyFinder per-genome jobs. Each job runs MacSyFinder once.",
    ),
    macsyfinder_extra: Optional[List[str]] = typer.Option(
        None,
        "--macsyfinder-extra",
        help="Additional arguments forwarded to MacSyFinder (repeatable).",
    ),
    prodigal_binary: str = typer.Option(
        "prodigal",
        "--prodigal-binary",
        help="Prodigal executable (for genomic fallback).",
    ),
    reuse_macsy_run: Optional[Path] = typer.Option(
        None,
        "--reuse-macsy-run",
        help="Path to an existing macsyfinder run_<timestamp> directory; reuse outputs instead of re-running MacSyFinder.",
    ),
    download_only: bool = typer.Option(
        False,
        "--download-only",
        help="Stop after downloads/metadata; skip MacSyFinder.",
    ),
    component_matrix: bool = typer.Option(
        False,
        "--component-matrix",
        help="Also emit a gene-level component matrix (one column per system component).",
    ),
    log_file: bool = typer.Option(
        False, "--log-file", help="Write logs to logs/<timestamp>_<species>.log"
    ),
) -> None:
    """Run the full download + MacSyFinder workflow."""
    verbose = bool((ctx.obj or {}).get("verbose"))
    log_path: Optional[Path] = None
    if log_file:
        ts = datetime.now(timezone.utc).strftime("%Y_%m_%d_%H_%M_%S")
        slug = slugify(species)
        logs_dir = Path("logs")
        logs_dir.mkdir(parents=True, exist_ok=True)
        log_path = logs_dir / f"{ts}_{slug}.log"
    configure_logging(verbose=verbose, log_file=log_path)

    if refseq_only and genbank_only:
        raise typer.BadParameter("Choose only one of --refseq-only or --genbank-only.")

    if refseq_only:
        sources = ["refseq"]
    elif genbank_only:
        sources = ["genbank"]
    else:
        sources = ["refseq", "genbank"]

    download_opts = DownloadOptions(
        download_concurrency=download_concurrency,
        max_assemblies=max_assemblies,
        sources=sources,
        proteins_only=proteins_only,
    )
    macsy_opts = MacSyFinderOptions(
        model=macsyfinder_model,
        binary=macsyfinder_binary,
        db_type=macsyfinder_db_type,
        jobs=macsyfinder_jobs,
        extra_args=list(macsyfinder_extra or []),
    )
    config = PipelineConfig(
        species_name=species,
        output_dir=output_dir,
        api_key=api_key,
        download=download_opts,
        macsyfinder=macsy_opts,
        verbose=bool((ctx.obj or {}).get("verbose")),
        prodigal_binary=prodigal_binary,
        download_only=download_only,
        component_matrix=component_matrix,
    )
    execute_pipeline(config, reuse_macsy_run=reuse_macsy_run)


@app.command()
def version() -> None:
    """Print the package version."""
    typer.echo(__version__)


def execute_pipeline(
    config: PipelineConfig, reuse_macsy_run: Optional[Path] = None
) -> None:
    start_time = time.perf_counter()
    try:
        species_paths = prepare_species_dirs(config.output_dir, config.species_name)
        LOGGER.info("Working directory: %s", species_paths.root)

        if reuse_macsy_run:
            run_dir = reuse_macsy_run
            if not run_dir.exists() or not (run_dir / "per_genome").exists():
                raise FileNotFoundError(f"--reuse-macsy-run path is invalid: {run_dir}")
            LOGGER.info("Reusing existing MacSyFinder run at %s", run_dir)
            _generate_matrix(run_dir, component_matrix=config.component_matrix)
            LOGGER.info("Reuse complete for %s", config.species_name)
            return

        taxon = resolve_taxon(config.species_name, api_key=config.api_key)
        assemblies = fetch_assembly_records(
            taxon,
            species_paths.metadata_dir,
            preferred_sources=config.download.sources,
            require_latest_version=True,
        )
        if config.download.max_assemblies:
            assemblies = assemblies[: config.download.max_assemblies]
            LOGGER.info("Limiting to %d assemblies after max filter", len(assemblies))
        manifest = download_assemblies(
            assemblies,
            species_paths.genomes_dir,
            download_concurrency=config.download.download_concurrency,
            proteins_only=config.download.proteins_only,
        )
        if not manifest:
            LOGGER.warning("No assemblies were downloaded.")
            return
        macsy_run_dir = None
        if config.download_only:
            LOGGER.info("download-only flag set; skipping MacSyFinder.")
            return
        macsy_run_dir = run_macsyfinder(
            manifest,
            species_paths.macsy_dir,
            config.macsyfinder,
            prodigal_binary=config.prodigal_binary,
        )

        if macsy_run_dir:
            _generate_strains_summary(manifest, macsy_run_dir)
            _generate_matrix(macsy_run_dir, component_matrix=config.component_matrix)
        LOGGER.info("Pipeline complete for %s", config.species_name)
    finally:
        elapsed = time.perf_counter() - start_time
        LOGGER.info("Execution time: %s", _format_duration(elapsed))


def _generate_strains_summary(manifest: List, root_dir: Path) -> None:
    """Write a summary of all analyzed strains."""
    import csv

    summary_path = root_dir / "strains_summary.tsv"
    with summary_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["accession", "organism_name", "source_db", "file_path"])
        for item in manifest:
            # item is DownloadedAssembly
            rec = item.record
            # Find the protein file if it exists, else genomic
            fpath = item.get("protein") or item.get("genomic") or ""
            writer.writerow(
                [rec.accession, rec.organism_name, rec.source_db, str(fpath)]
            )
    LOGGER.info("Generated strains summary at %s", summary_path)


if __name__ == "__main__":  # pragma: no cover
    app()


def _format_duration(seconds: float) -> str:
    total_seconds = int(round(seconds))
    mins, sec = divmod(total_seconds, 60)
    hrs, mins = divmod(mins, 60)
    if hrs:
        return f"{hrs}h {mins}m {sec}s"
    if mins:
        return f"{mins}m {sec}s"
    return f"{sec}s"
