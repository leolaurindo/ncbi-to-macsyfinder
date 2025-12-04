from unittest.mock import patch

from cli.downloader import download_assemblies, _write_metadata_file
from cli.models import AssemblyRecord


def _record() -> AssemblyRecord:
    return AssemblyRecord(
        accession="GCF_000",
        bioproject="BP",
        biosample="BS",
        wgs_master="",
        refseq_category="representative genome",
        taxid=1,
        species_taxid=1,
        organism_name="Bradyrhizobium elkanii",
        infraspecific_name="strain=USDA 123",
        isolate="USDA 123",
        version_status="latest",
        assembly_level="Complete",
        release_type="",
        genome_rep="",
        seq_rel_date=None,
        asm_name="ASM1",
        submitter="NCBI",
        gbrs_paired_asm="",
        paired_asm_comp="",
        ftp_path="https://example.test",
        source_db="refseq",
    )


def test_write_metadata_file(tmp_path):
    dest = tmp_path / "GCF_000"
    dest.mkdir()
    record = _record()

    _write_metadata_file(record, dest)

    metadata_path = dest / "metadata.txt"
    assert metadata_path.exists()
    content = metadata_path.read_text(encoding="utf-8")
    assert "organism_name: Bradyrhizobium elkanii" in content
    assert "infraspecific_name: strain=USDA 123" in content


def test_download_assemblies_tasks_respect_proteins_only(tmp_path):
    rec = _record()
    genomes_dir = tmp_path / "genomes"

    captured = {}

    def fake_run_downloads(tasks, download_concurrency):
        captured["tasks"] = tasks

    with patch("cli.downloader._run_downloads", side_effect=fake_run_downloads):
        download_assemblies(
            [rec], genomes_dir, download_concurrency=1, proteins_only=True
        )
    labels = {t.label for t in captured["tasks"]}
    assert labels == {"protein"}

    captured.clear()
    with patch("cli.downloader._run_downloads", side_effect=fake_run_downloads):
        download_assemblies(
            [rec], genomes_dir, download_concurrency=1, proteins_only=False
        )
    labels = {t.label for t in captured["tasks"]}
    assert labels == {"protein", "genomic"}
