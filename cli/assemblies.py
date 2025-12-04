from __future__ import annotations

import csv
import logging
from datetime import datetime
from pathlib import Path
from typing import Iterable, List, Sequence

import requests

from cli.models import AssemblyRecord, Taxon

LOGGER = logging.getLogger(__name__)

SUMMARY_URLS = {
    "refseq": "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_refseq.txt",
    "genbank": "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/assembly_summary_genbank.txt",
}


def fetch_assembly_records(
    taxon: Taxon,
    metadata_dir: Path,
    preferred_sources: Sequence[str] = ("refseq", "genbank"),
    require_latest_version: bool = True,
) -> List[AssemblyRecord]:
    """Download and parse assembly summary tables, filtering on taxid."""
    records: List[AssemblyRecord] = []
    seen = set()
    for source in preferred_sources:
        url = SUMMARY_URLS[source]
        LOGGER.info("Fetching %s assembly summary from %s", source, url)
        for row in _iter_summary_rows(url):
            if row.get("taxid") != str(taxon.taxid):
                continue
            accession = row["assembly_accession"]
            if accession in seen:
                continue
            seen.add(accession)
            record = _row_to_record(row, source_db=source)
            if not _record_allowed(record, require_latest_version):
                LOGGER.debug(
                    "Skipping %s due to version_status=%s",
                    accession,
                    record.version_status,
                )
                continue
            records.append(record)

    if not records:
        raise ValueError(
            f"No assemblies found for taxid {taxon.taxid} ({taxon.scientific_name})"
        )

    # Deduplicate: If we have a RefSeq record (GCF_...) and its paired GenBank record (GCA_...)
    # is also in the list, remove the GenBank record.
    # RefSeq records usually have 'gbrs_paired_asm' pointing to the GenBank accession.
    refseq_paired_accessions = {
        r.gbrs_paired_asm
        for r in records
        if r.accession.startswith("GCF_") and r.gbrs_paired_asm
    }

    final_records = []
    for r in records:
        # If this is a GenBank record (GCA_) and it is claimed by a RefSeq record we have, skip it.
        if r.accession.startswith("GCA_") and r.accession in refseq_paired_accessions:
            LOGGER.debug("Deduplicating %s (covered by RefSeq pair)", r.accession)
            continue
        final_records.append(r)

    records = final_records

    metadata_path = metadata_dir / "assemblies.tsv"
    _write_metadata(records, metadata_path)
    LOGGER.info("Wrote metadata for %d assemblies to %s", len(records), metadata_path)
    return records


def _iter_summary_rows(url: str) -> Iterable[dict]:
    resp = requests.get(url, timeout=120)
    resp.raise_for_status()
    header = []
    for raw in resp.text.splitlines():
        if not raw:
            continue
        if raw.startswith("#"):
            header = raw.lstrip("# ").split("\t")
            continue
        parts = raw.split("\t")
        if len(parts) != len(header):
            continue
        yield dict(zip(header, parts))


def _row_to_record(row: dict, source_db: str) -> AssemblyRecord:
    seq_rel_date = None
    if row.get("seq_rel_date"):
        try:
            seq_rel_date = datetime.strptime(row["seq_rel_date"], "%Y/%m/%d")
        except ValueError:
            seq_rel_date = None
    return AssemblyRecord(
        accession=row["assembly_accession"],
        bioproject=row.get("bioproject", ""),
        biosample=row.get("biosample", ""),
        wgs_master=row.get("wgs_master", ""),
        refseq_category=row.get("refseq_category", ""),
        taxid=int(row.get("taxid", "0") or 0),
        species_taxid=int(row.get("species_taxid", "0") or 0),
        organism_name=row.get("organism_name", ""),
        infraspecific_name=row.get("infraspecific_name", ""),
        isolate=row.get("isolate", ""),
        version_status=row.get("version_status", ""),
        assembly_level=row.get("assembly_level", ""),
        release_type=row.get("release_type", ""),
        genome_rep=row.get("genome_rep", ""),
        seq_rel_date=seq_rel_date,
        asm_name=row.get("asm_name", ""),
        submitter=row.get("submitter", ""),
        gbrs_paired_asm=row.get("gbrs_paired_asm", ""),
        paired_asm_comp=row.get("paired_asm_comp", ""),
        ftp_path=row.get("ftp_path", ""),
        source_db=source_db,
    )


def _write_metadata(records: Sequence[AssemblyRecord], path: Path) -> None:
    fieldnames = list(records[0].as_metadata_row().keys())
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for record in records:
            writer.writerow(record.as_metadata_row())


def _record_allowed(record: AssemblyRecord, require_latest: bool) -> bool:
    if not require_latest:
        return True
    return record.version_status.lower() == "latest"
