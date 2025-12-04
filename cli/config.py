from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional


@dataclass(slots=True)
class DownloadOptions:
    download_concurrency: int = 4
    max_assemblies: int = 0  # 0 == unlimited
    sources: List[str] = field(default_factory=lambda: ["refseq", "genbank"])
    proteins_only: bool = False


@dataclass(slots=True)
class MacSyFinderOptions:
    model: str = "TXSScan"
    binary: str = "macsyfinder"
    db_type: str = "ordered_replicon"
    jobs: int = 1
    extra_args: List[str] = field(default_factory=list)


@dataclass(slots=True)
class PipelineConfig:
    species_name: str
    output_dir: Path = Path("data")
    api_key: Optional[str] = None
    download: DownloadOptions = field(default_factory=DownloadOptions)
    macsyfinder: MacSyFinderOptions = field(default_factory=MacSyFinderOptions)
    verbose: bool = False
    prodigal_binary: str = "prodigal"
    download_only: bool = False
    component_matrix: bool = False

    @property
    def species_slug(self) -> str:
        return (
            self.species_name.lower()
            .replace(" ", "_")
            .replace("/", "_")
            .replace("'", "")
        )
