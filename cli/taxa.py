from __future__ import annotations

import logging
from typing import Optional

import requests

from cli.models import Taxon

LOGGER = logging.getLogger(__name__)
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def resolve_taxon(scientific_name: str, api_key: Optional[str] = None) -> Taxon:
    """Resolve a scientific name to a Taxon via NCBI Entrez."""
    params = {
        "db": "taxonomy",
        "term": scientific_name,
        "retmode": "json",
    }
    if api_key:
        params["api_key"] = api_key
    LOGGER.debug("Resolving taxonomy term %s", scientific_name)
    esearch = requests.get(f"{EUTILS_BASE}/esearch.fcgi", params=params, timeout=30)
    esearch.raise_for_status()
    ids = esearch.json().get("esearchresult", {}).get("idlist", [])
    if not ids:
        raise ValueError(f"No taxonomy record found for '{scientific_name}'")
    taxid = ids[0]

    summary_params = {
        "db": "taxonomy",
        "id": taxid,
        "retmode": "json",
    }
    if api_key:
        summary_params["api_key"] = api_key
    esummary = requests.get(
        f"{EUTILS_BASE}/esummary.fcgi", params=summary_params, timeout=30
    )
    esummary.raise_for_status()
    result = esummary.json()["result"][taxid]
    taxon = Taxon(
        taxid=int(taxid),
        scientific_name=result["scientificname"],
        rank=result.get("rank", "species"),
        common_name=result.get("commonname"),
    )
    LOGGER.info(
        "Resolved %s to taxid %s (%s)", scientific_name, taxon.taxid, taxon.rank
    )
    return taxon
