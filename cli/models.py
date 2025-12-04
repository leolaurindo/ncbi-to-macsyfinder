from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional


@dataclass(slots=True)
class Taxon:
    """Minimal representation of an NCBI taxonomy record."""

    taxid: int
    scientific_name: str
    rank: str
    common_name: Optional[str] = None


@dataclass(slots=True)
class AssemblyRecord:
    """Normalized subset of columns from the assembly_summary tables."""

    accession: str
    bioproject: str
    biosample: str
    wgs_master: str
    refseq_category: str
    taxid: int
    species_taxid: int
    organism_name: str
    infraspecific_name: str
    isolate: str
    version_status: str
    assembly_level: str
    release_type: str
    genome_rep: str
    seq_rel_date: Optional[datetime]
    asm_name: str
    submitter: str
    gbrs_paired_asm: str
    paired_asm_comp: str
    ftp_path: str
    source_db: str

    @property
    def file_prefix(self) -> str:
        return self.ftp_path.rstrip("/").split("/")[-1]

    def as_metadata_row(self) -> Dict[str, str]:
        """Return a TSV-friendly representation."""
        seq_rel = self.seq_rel_date.isoformat() if self.seq_rel_date else ""
        return {
            "accession": self.accession,
            "organism_name": self.organism_name,
            "infraspecific_name": self.infraspecific_name,
            "isolate": self.isolate,
            "assembly_level": self.assembly_level,
            "version_status": self.version_status,
            "release_date": seq_rel,
            "ftp_path": self.ftp_path,
            "refseq_category": self.refseq_category,
            "source_db": self.source_db,
        }

    def build_url(self, suffix: str) -> str:
        """Return the URL for a file under the assembly FTP directory."""
        return f"{self.ftp_path}/{self.file_prefix}{suffix}"


@dataclass(slots=True)
class DownloadedAssembly:
    record: AssemblyRecord
    files: Dict[str, Path] = field(default_factory=dict)

    def add_file(self, label: str, path: Path) -> None:
        self.files[label] = path

    def get(self, label: str) -> Optional[Path]:
        return self.files.get(label)


DownloadManifest = List[DownloadedAssembly]
