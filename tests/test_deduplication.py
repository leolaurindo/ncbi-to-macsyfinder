import pytest
from unittest.mock import patch
from cli.assemblies import fetch_assembly_records
from cli.models import Taxon


@pytest.fixture
def mock_summary_rows():
    # GCF_001 and GCA_001 are paired.
    # GCF_002 is RefSeq only (no pair in this list).
    # GCA_003 is GenBank only (no pair in this list).

    refseq_data = [
        {
            "assembly_accession": "GCF_001",
            "taxid": "123",
            "gbrs_paired_asm": "GCA_001",
            "version_status": "latest",
            "ftp_path": "ftp://refseq/GCF_001",
        },
        {
            "assembly_accession": "GCF_002",
            "taxid": "123",
            "gbrs_paired_asm": "",
            "version_status": "latest",
            "ftp_path": "ftp://refseq/GCF_002",
        },
    ]

    genbank_data = [
        {
            "assembly_accession": "GCA_001",
            "taxid": "123",
            "gbrs_paired_asm": "GCF_001",
            "version_status": "latest",
            "ftp_path": "ftp://genbank/GCA_001",
        },
        {
            "assembly_accession": "GCA_003",
            "taxid": "123",
            "gbrs_paired_asm": "",
            "version_status": "latest",
            "ftp_path": "ftp://genbank/GCA_003",
        },
    ]

    def side_effect(url):
        if "refseq" in url:
            return iter(refseq_data)
        if "genbank" in url:
            return iter(genbank_data)
        return iter([])

    return side_effect


def test_deduplication_prefers_refseq(tmp_path, mock_summary_rows):
    """
    Test that when both RefSeq (GCF) and GenBank (GCA) versions of the same assembly
    are present, only the RefSeq version is kept.
    """
    taxon = Taxon(taxid=123, scientific_name="Test Bug", rank="species")

    with patch("cli.assemblies._iter_summary_rows", side_effect=mock_summary_rows):
        # Requesting both sources
        records = fetch_assembly_records(
            taxon, tmp_path, preferred_sources=("refseq", "genbank")
        )

    accessions = {r.accession for r in records}

    # GCF_001 and GCA_001 are paired -> Should keep GCF_001 only
    assert "GCF_001" in accessions
    assert "GCA_001" not in accessions, (
        "GCA_001 should be deduplicated in favor of GCF_001"
    )

    # GCF_002 (RefSeq only) -> Should keep
    assert "GCF_002" in accessions

    # GCA_003 (GenBank only) -> Should keep
    assert "GCA_003" in accessions

    assert len(records) == 3
