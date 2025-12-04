from cli.config import DownloadOptions


def test_download_options_default_sources():
    opts = DownloadOptions()
    assert opts.sources == ["refseq", "genbank"]
    assert opts.proteins_only is False


def test_download_options_override_sources():
    opts = DownloadOptions(sources=["refseq"])
    assert opts.sources == ["refseq"]
