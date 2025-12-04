import csv
from pathlib import Path

from cli.macsy import _generate_matrix


def test_generate_matrix(tmp_path: Path):
    # Create run layout: species/macsyfinder/run_X/per_genome/<accession>/best_solution.tsv
    species_dir = tmp_path / "species"
    run_dir = species_dir / "macsyfinder" / "run_test"
    per_genome = run_dir / "per_genome"
    per_genome.mkdir(parents=True)

    # Metadata
    metadata_dir = species_dir / "metadata"
    metadata_dir.mkdir(parents=True)
    assemblies = metadata_dir / "assemblies.tsv"
    with assemblies.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["accession", "organism_name", "infraspecific_name"])
        writer.writerow(["GCF_001", "Org 1", "Strain A"])
        writer.writerow(["GCF_002", "Org 2", "Strain B"])

    header = [
        "replicon",
        "hit_id",
        "gene_name",
        "hit_pos",
        "model_fqn",
        "sys_id",
        "sys_loci",
        "locus_num",
        "sys_wholeness",
        "sys_score",
        "sys_occ",
        "hit_gene_ref",
        "hit_status",
        "hit_seq_len",
        "hit_i_eval",
        "hit_score",
        "hit_profile_cov",
        "hit_seq_cov",
        "hit_begin_match",
        "hit_end_match",
        "counterpart",
        "used_in",
    ]

    def write_best_solution(accession: str, rows: list[list[str]]) -> None:
        genome_dir = per_genome / accession
        genome_dir.mkdir()
        path = genome_dir / "best_solution.tsv"
        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)

    # GCF_001 has two hits for the same Flagellum system (dedup to 1) and one T1SS.
    write_best_solution(
        "GCF_001",
        [
            [
                "rep1",
                "h1",
                "g",
                "1",
                "TXSScan/bacteria/diderm/Flagellum",
                "sysF1",
                "1",
                "1",
                "1",
                "1",
                "1",
                "ref",
                "mandatory",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ],
            [
                "rep1",
                "h2",
                "g",
                "2",
                "TXSScan/bacteria/diderm/Flagellum",
                "sysF1",
                "1",
                "1",
                "1",
                "1",
                "1",
                "ref",
                "mandatory",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ],
            [
                "rep1",
                "h3",
                "g",
                "3",
                "TXSScan/bacteria/diderm/T1SS",
                "sysT1",
                "1",
                "1",
                "1",
                "1",
                "1",
                "ref",
                "mandatory",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ],
            # Accessory should be ignored
            [
                "rep1",
                "h4",
                "g",
                "4",
                "TXSScan/bacteria/diderm/T1SS",
                "sysT1b",
                "1",
                "1",
                "1",
                "1",
                "1",
                "ref",
                "accessory",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ],
        ],
    )

    # GCF_002 has one T1SS.
    write_best_solution(
        "GCF_002",
        [
            [
                "rep2",
                "h10",
                "g",
                "1",
                "TXSScan/bacteria/diderm/T1SS",
                "sysT1_2",
                "1",
                "1",
                "1",
                "1",
                "1",
                "ref",
                "mandatory",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
            ],
        ],
    )

    _generate_matrix(run_dir)

    matrix_path = run_dir / "systems_matrix.tsv"
    assert matrix_path.exists()

    with matrix_path.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    assert len(rows) == 2

    row1 = next(r for r in rows if r["assembly_accession"] == "GCF_001")
    assert row1["organism_name"] == "Org 1"
    assert row1["infraspecific_name"] == "Strain A"
    assert row1["Flagellum"] == "1"
    assert row1["T1SS"] == "1"

    row2 = next(r for r in rows if r["assembly_accession"] == "GCF_002")
    assert row2["organism_name"] == "Org 2"
    assert row2["infraspecific_name"] == "Strain B"
    assert row2["Flagellum"] == "0"
    assert row2["T1SS"] == "1"

    # Completeness report should include mandatory/accessory counts
    report = run_dir / "systems_completeness.tsv"
    assert report.exists()
    with report.open("r", encoding="utf-8") as f:
        lines = [line.strip().split("\t") for line in f if line.strip()]
    headers = lines[0]
    assert headers == [
        "assembly_accession",
        "system",
        "sys_id",
        "mandatory_hits",
        "accessory_hits",
    ]
    data = lines[1:]
    # GCF_001 sysT1 has 1 mandatory hit (accessory ignored for matrix but reported here)
    t1_row = next(r for r in data if r[0] == "GCF_001" and r[1] == "T1SS")
    assert t1_row[3] == "1"
