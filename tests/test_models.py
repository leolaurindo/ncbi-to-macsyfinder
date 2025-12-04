from datetime import datetime

from cli.models import AssemblyRecord


def sample_record() -> AssemblyRecord:
    return AssemblyRecord(
        accession="GCF_000001405.40",
        bioproject="PRJNA168",
        biosample="SAMEA3138523",
        wgs_master="ABCD00000000",
        refseq_category="representative genome",
        taxid=9606,
        species_taxid=9606,
        organism_name="Homo sapiens",
        infraspecific_name="strain=reference",
        isolate="reference",
        version_status="latest",
        assembly_level="Chromosome",
        release_type="Major",
        genome_rep="Full",
        seq_rel_date=datetime(2020, 1, 2),
        asm_name="GRCh38.p13",
        submitter="Genome Reference Consortium",
        gbrs_paired_asm="",
        paired_asm_comp="na",
        ftp_path="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14",
        source_db="refseq",
    )


def test_assembly_record_file_helpers():
    record = sample_record()
    assert record.file_prefix == "GCF_000001405.40_GRCh38.p14"
    assert record.build_url("_genomic.fna.gz").endswith(
        "GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
    )


def test_assembly_metadata_row_has_iso_timestamp():
    record = sample_record()
    metadata = record.as_metadata_row()

    assert metadata["accession"] == "GCF_000001405.40"
    assert metadata["release_date"] == "2020-01-02T00:00:00"
    assert metadata["ftp_path"].startswith("https://ftp.ncbi.nlm.nih.gov")
