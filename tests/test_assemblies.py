from cli.assemblies import _record_allowed
from cli.models import AssemblyRecord


def _record(version_status: str) -> AssemblyRecord:
    return AssemblyRecord(
        accession="GCF_000",
        bioproject="BP",
        biosample="BS",
        wgs_master="",
        refseq_category="",
        taxid=1,
        species_taxid=1,
        organism_name="Test",
        infraspecific_name="",
        isolate="",
        version_status=version_status,
        assembly_level="Contig",
        release_type="",
        genome_rep="",
        seq_rel_date=None,
        asm_name="",
        submitter="",
        gbrs_paired_asm="",
        paired_asm_comp="",
        ftp_path="",
        source_db="refseq",
    )


def test_record_allowed_requires_latest():
    latest = _record("latest")
    suppressed = _record("suppressed")

    assert _record_allowed(latest, True) is True
    assert _record_allowed(suppressed, True) is False
    assert _record_allowed(suppressed, False) is True
