from cli.fs import prepare_species_dirs, slugify


def test_slugify_normalizes_and_condenses():
    assert slugify("Escherichia coli / O157:H7") == "escherichia_coli_o157_h7"
    assert slugify("  ") == "species"


def test_prepare_species_dirs_creates_tree(tmp_path):
    paths = prepare_species_dirs(tmp_path, "Escherichia coli")
    expected_root = (tmp_path / "escherichia_coli").resolve()

    assert paths.root == expected_root
    assert paths.metadata_dir == expected_root / "metadata"
    assert paths.genomes_dir == expected_root / "genomes"
    assert paths.macsy_dir == expected_root / "macsyfinder"

    assert paths.metadata_dir.is_dir()
    assert paths.genomes_dir.is_dir()
    assert paths.macsy_dir.is_dir()
