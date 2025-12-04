import csv
import zipfile
import stat

from cli.macsy import aggregate_macsyfinder, _collect_archives, _locate_summary, _prepare_protein_input
from cli.models import AssemblyRecord, DownloadedAssembly


def _write_summary(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        handle.write("# comment line should be ignored\n")
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)


def test_aggregate_macsyfinder_adds_accession_column(tmp_path):
    header = ["system", "score"]
    entries = []
    for accession, score in (("GCF_1", "42"), ("GCF_2", "7")):
        path = tmp_path / f"{accession}.tsv"
        _write_summary(path, header, [[f"sys_{accession}", score]])
        entries.append((accession, path))

    destination = tmp_path / "all_systems.tsv"
    aggregate_macsyfinder(entries, destination)

    with destination.open("r", encoding="utf-8") as handle:
        lines = [line.strip() for line in handle if line.strip()]

    assert lines[0] == "assembly_accession\tsystem\tscore"
    assert "GCF_1\tsys_GCF_1\t42" in lines[1:]
    assert "GCF_2\tsys_GCF_2\t7" in lines[1:]


def test_locate_summary_prefers_existing_file(tmp_path):
    summary = tmp_path / "all_systems.tsv"
    summary.write_text("header\nrow\n", encoding="utf-8")

    found = _locate_summary(tmp_path)

    assert found == summary


def test_locate_summary_extracts_zip(tmp_path):
    archive = tmp_path / "macsyfinder_results.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("macsyfinder_results/all_systems.tsv", "header\nrow\n")

    found = _locate_summary(tmp_path)

    assert found is not None
    assert found.name == "all_systems.tsv"
    assert "header" in found.read_text(encoding="utf-8")


def test_collect_archives_copies_nested_zip(tmp_path):
    out_dir = tmp_path / "per_genome"
    nested = out_dir / "inner"
    nested.mkdir(parents=True)
    archive = nested / "macsyfinder_results.zip"
    archive.write_bytes(b"fakezip")

    collected = _collect_archives(out_dir)

    expected = out_dir / "macsyfinder_results.zip"
    assert expected.exists()
    assert expected in collected


def _make_record() -> AssemblyRecord:
    return AssemblyRecord(
        accession="GCF_000",
        bioproject="",
        biosample="",
        wgs_master="",
        refseq_category="",
        taxid=1,
        species_taxid=1,
        organism_name="Test",
        infraspecific_name="",
        isolate="",
        version_status="latest",
        assembly_level="complete",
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


def test_prepare_protein_input_uses_existing_protein(tmp_path):
    record = _make_record()
    assembly = DownloadedAssembly(record)
    protein = tmp_path / "protein.faa"
    protein.write_text(">p\nAAA\n", encoding="utf-8")
    assembly.add_file("protein", protein)

    result = _prepare_protein_input(assembly, prodigal_binary="prodigal")
    assert result == protein


def test_prepare_protein_input_runs_prodigal(tmp_path):
    # create fake genomic and fake prodigal script
    record = _make_record()
    assembly = DownloadedAssembly(record)
    genomic = tmp_path / "genomic.fna"
    genomic.write_text(">g\nATG", encoding="utf-8")
    assembly.add_file("genomic", genomic)

    fake_prodigal = tmp_path / "prodigal"
    # MacSyFinder invokes Prodigal as: prodigal -i <genomic> -a <dest> -p single
    fake_prodigal.write_text('#!/bin/sh\necho ">x\\nAAA" > "$4"', encoding="utf-8")
    fake_prodigal.chmod(fake_prodigal.stat().st_mode | stat.S_IEXEC)

    result = _prepare_protein_input(assembly, prodigal_binary=str(fake_prodigal))
    assert result is not None
    assert result.exists()
    assert assembly.get("protein_predicted") == result
