from __future__ import annotations

import asyncio
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List

import aiohttp

from cli.models import AssemblyRecord, DownloadManifest, DownloadedAssembly

LOGGER = logging.getLogger(__name__)

SUFFIXES = {
    "genomic": "_genomic.fna.gz",
    "protein": "_protein.faa.gz",
    "cds": "_cds_from_genomic.fna.gz",
}


@dataclass
class DownloadTask:
    label: str
    url: str
    destination: Path
    target: DownloadedAssembly


def download_assemblies(
    records: Iterable[AssemblyRecord],
    genomes_dir: Path,
    download_concurrency: int = 4,
    proteins_only: bool = False,
) -> DownloadManifest:
    manifest: DownloadManifest = []
    tasks: List[DownloadTask] = []
    for record in records:
        dest_dir = genomes_dir / record.accession
        dest_dir.mkdir(parents=True, exist_ok=True)
        _write_metadata_file(record, dest_dir)
        downloaded = DownloadedAssembly(record=record)
        manifest.append(downloaded)

        def add_task(kind: str) -> None:
            suffix = SUFFIXES[kind]
            url = record.build_url(suffix)
            destination = dest_dir / f"{record.file_prefix}{suffix}"
            tasks.append(
                DownloadTask(
                    label=kind, url=url, destination=destination, target=downloaded
                )
            )

        # Download protein FASTA always. Genomic is optional (for Prodigal fallback).
        add_task("protein")
        if not proteins_only:
            add_task("genomic")
    if not tasks:
        return manifest
    LOGGER.info(
        "Scheduling %d download files (%d assemblies)", len(tasks), len(manifest)
    )
    asyncio.run(_run_downloads(tasks, download_concurrency))
    return manifest


async def _run_downloads(tasks: List[DownloadTask], download_concurrency: int) -> None:
    queue: asyncio.Queue[DownloadTask] = asyncio.Queue()
    for task in tasks:
        queue.put_nowait(task)

    timeout = aiohttp.ClientTimeout(total=None, sock_connect=60, sock_read=300)
    connector = aiohttp.TCPConnector(limit=download_concurrency)

    total = len(tasks)
    completed = {"n": 0}
    lock = asyncio.Lock()

    async with aiohttp.ClientSession(timeout=timeout, connector=connector) as session:
        workers = [
            asyncio.create_task(_worker(queue, session, total, completed, lock))
            for _ in range(download_concurrency)
        ]
        await queue.join()
        for worker in workers:
            worker.cancel()
        await asyncio.gather(*workers, return_exceptions=True)


async def _worker(
    queue: "asyncio.Queue[DownloadTask]",
    session: aiohttp.ClientSession,
    total: int,
    completed: dict,
    lock: asyncio.Lock,
) -> None:
    while True:
        task = await queue.get()
        try:
            await _download_file(session, task)
        except Exception as exc:  # pragma: no cover - network errors
            LOGGER.error("Download failed for %s (%s): %s", task.url, task.label, exc)
        finally:
            async with lock:
                completed["n"] += 1
                LOGGER.info(
                    "Downloaded %d/%d (%s: %s)",
                    completed["n"],
                    total,
                    task.target.record.accession,
                    task.label,
                )
            queue.task_done()


async def _download_file(
    session: aiohttp.ClientSession,
    task: DownloadTask,
    retries: int = 3,
    backoff_base: float = 1.0,
) -> None:
    LOGGER.debug("Worker downloading %s -> %s", task.url, task.destination)
    task.destination.parent.mkdir(parents=True, exist_ok=True)
    attempt = 0
    while attempt < retries:
        try:
            if task.destination.exists():
                task.destination.unlink()
            async with session.get(task.url) as resp:
                resp.raise_for_status()
                with task.destination.open("wb") as handle:
                    async for chunk in resp.content.iter_chunked(1 << 17):
                        handle.write(chunk)
            task.target.add_file(task.label, task.destination)
            LOGGER.info("Downloaded %s", task.destination)
            return
        except Exception as exc:
            attempt += 1
            if attempt >= retries:
                raise
            delay = backoff_base * (2 ** (attempt - 1))
            LOGGER.warning(
                "Download failed for %s (%s), retrying in %.1fs (%d/%d): %s",
                task.url,
                task.label,
                delay,
                attempt,
                retries,
                exc,
            )
            await asyncio.sleep(delay)


def _write_metadata_file(record: AssemblyRecord, dest_dir: Path) -> None:
    lines = [
        f"organism_name: {record.organism_name}",
        f"infraspecific_name: {record.infraspecific_name}",
        f"isolate: {record.isolate}",
        f"assembly_accession: {record.accession}",
        f"assembly_level: {record.assembly_level}",
        f"version_status: {record.version_status}",
        f"refseq_category: {record.refseq_category}",
        f"source_db: {record.source_db}",
    ]
    (dest_dir / "metadata.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
