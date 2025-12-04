from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path


_SLUG_RE = re.compile(r"[^a-z0-9]+")


def slugify(value: str) -> str:
    slug = _SLUG_RE.sub("_", value.lower())
    slug = slug.strip("_")
    return slug or "species"


@dataclass(slots=True)
class SpeciesPaths:
    root: Path
    metadata_dir: Path
    genomes_dir: Path
    macsy_dir: Path


def prepare_species_dirs(base_dir: Path, species: str) -> SpeciesPaths:
    slug = slugify(species)
    root = (base_dir / slug).resolve()
    metadata_dir = root / "metadata"
    genomes_dir = root / "genomes"
    macsy_dir = root / "macsyfinder"
    for path in (root, metadata_dir, genomes_dir, macsy_dir):
        path.mkdir(parents=True, exist_ok=True)
    return SpeciesPaths(
        root=root,
        metadata_dir=metadata_dir,
        genomes_dir=genomes_dir,
        macsy_dir=macsy_dir,
    )
