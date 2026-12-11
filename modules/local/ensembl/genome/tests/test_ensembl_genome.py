import importlib.util
import re
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch, MagicMock

import pytest

_SCRIPT = Path(__file__).resolve().parents[5] / "bin" / "ensembl_genome.py"
spec = importlib.util.spec_from_file_location("ensembl_genome", _SCRIPT)
eg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eg)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _dir_html(*filenames: str) -> str:
    """Minimal FTP-style HTML listing."""
    links = "".join(f'<a href="{f}">{f}</a>\n' for f in filenames)
    return f"<html><body>{links}</body></html>"


def _species_listing(*species: str) -> str:
    links = "".join(f'<a href="{s}/">{s}/</a>\n' for s in species)
    return f"<html><body>{links}</body></html>"


# ---------------------------------------------------------------------------
# release_path_for_value
# ---------------------------------------------------------------------------

def test_release_path_current():
    assert eg.release_path_for_value("current", "https://ftp.ensembl.org/pub") == "current_fasta"

def test_release_path_latest():
    assert eg.release_path_for_value("latest", "https://ftp.ensembl.org/pub") == "current_fasta"

def test_release_path_numbered():
    assert eg.release_path_for_value("112", "https://ftp.ensembl.org/pub") == "release-112/fasta"

def test_release_path_prefixed():
    assert eg.release_path_for_value("release-112", "https://ftp.ensembl.org/pub") == "release-112/fasta"

def test_release_path_current_ensemblgenomes():
    assert eg.release_path_for_value("current", "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants") == "current/fasta"


# ---------------------------------------------------------------------------
# _find_genome_in_dna_dir
# ---------------------------------------------------------------------------

def test_find_genome_prefers_dna_sm():
    html = _dir_html(
        "Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz",
        "Homo_sapiens.GRCh38.dna.toplevel.fa.gz",
    )
    with patch.object(eg, "fetch_text", return_value=html):
        url = eg._find_genome_in_dna_dir("https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/")
    assert url and "dna_sm" in url


def test_find_genome_falls_back_to_unmasked():
    html = _dir_html("Homo_sapiens.GRCh38.dna.toplevel.fa.gz")
    with patch.object(eg, "fetch_text", return_value=html):
        url = eg._find_genome_in_dna_dir("https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/")
    assert url and "dna.toplevel" in url


def test_find_genome_returns_none_when_absent():
    html = _dir_html("README.txt", "CHECKSUMS")
    with patch.object(eg, "fetch_text", return_value=html):
        url = eg._find_genome_in_dna_dir("https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/")
    assert url is None


def test_find_genome_returns_none_on_404():
    with patch.object(eg, "fetch_text", side_effect=eg.EnsemblSpeciesNotFound("404")):
        url = eg._find_genome_in_dna_dir("https://ftp.ensembl.org/pub/current_fasta/unknown/dna/")
    assert url is None


# ---------------------------------------------------------------------------
# _find_species_genome — primary Ensembl hit
# ---------------------------------------------------------------------------

def test_find_species_genome_primary_ensembl():
    genome_file = "Homo_sapiens.GRCh38.dna_sm.toplevel.fa.gz"

    def fake_fetch(url, timeout=60):
        if "/homo_sapiens/dna/" in url:
            return _dir_html(genome_file)
        raise eg.EnsemblSpeciesNotFound(f"404 {url}")

    with patch.object(eg, "fetch_text", side_effect=fake_fetch):
        url, division = eg._find_species_genome(
            "https://ftp.ensembl.org/pub", "current", "homo_sapiens"
        )

    assert "dna_sm" in url
    assert division == "Ensembl"


# ---------------------------------------------------------------------------
# _find_species_genome — EnsemblGenomes fallback
# ---------------------------------------------------------------------------

def test_find_species_genome_ensemblgenomes_fallback():
    genome_file = "Caenorhabditis_elegans.WBcel235.dna_sm.toplevel.fa.gz"

    def fake_fetch(url, timeout=60):
        if "ensemblgenomes" in url and "/caenorhabditis_elegans/dna/" in url:
            return _dir_html(genome_file)
        raise eg.EnsemblSpeciesNotFound(f"404 {url}")

    with patch.object(eg, "fetch_text", side_effect=fake_fetch):
        url, division = eg._find_species_genome(
            "https://ftp.ensembl.org/pub", "current", "caenorhabditis_elegans"
        )

    assert "dna_sm" in url
    assert "EnsemblGenomes" in division


# ---------------------------------------------------------------------------
# _find_species_genome — prefix fallback
# ---------------------------------------------------------------------------

def test_find_species_genome_prefix_fallback():
    genome_file = "Mus_musculus_c57bl6j.C57BL_6J_v1.dna_sm.toplevel.fa.gz"

    def fake_fetch(url, timeout=60):
        # Exact species dir doesn't exist
        if "/mus_musculus/dna/" in url:
            raise eg.EnsemblSpeciesNotFound("404")
        # Root listing has strain variant
        if url.endswith("current_fasta/") and "ensemblgenomes" not in url:
            return _species_listing("mus_musculus_c57bl6j", "homo_sapiens")
        # Strain variant dna/ dir exists
        if "/mus_musculus_c57bl6j/dna/" in url:
            return _dir_html(genome_file)
        raise eg.EnsemblSpeciesNotFound(f"404 {url}")

    with patch.object(eg, "fetch_text", side_effect=fake_fetch):
        url, division = eg._find_species_genome(
            "https://ftp.ensembl.org/pub", "current", "mus_musculus"
        )

    assert "dna_sm" in url


# ---------------------------------------------------------------------------
# _find_species_genome — not found
# ---------------------------------------------------------------------------

def test_find_species_genome_not_found():
    with patch.object(eg, "fetch_text", side_effect=eg.EnsemblSpeciesNotFound("404")):
        with pytest.raises(eg.EnsemblSpeciesNotFound):
            eg._find_species_genome(
                "https://ftp.ensembl.org/pub", "current", "unknown_species"
            )


# ---------------------------------------------------------------------------
# _find_species_genome — EnsemblGenomes collection fallback (e.g. fungi)
# ---------------------------------------------------------------------------

def test_find_species_genome_collection_fallback():
    genome_file = "Kluyveromyces_lactis_gca_000002515.ASM251v1.dna_sm.toplevel.fa.gz"
    fungi_root = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi/current/fasta/"

    def fake_fetch(url, timeout=60):
        if url == fungi_root:
            return _species_listing("fungi_ascomycota1_collection", "fungi_basidiomycota1_collection")
        if url == f"{fungi_root}fungi_ascomycota1_collection/":
            return _species_listing("kluyveromyces_lactis_gca_000002515", "candida_albicans")
        if url == f"{fungi_root}fungi_ascomycota1_collection/kluyveromyces_lactis_gca_000002515/dna/":
            return _dir_html(genome_file)
        raise eg.EnsemblSpeciesNotFound(f"404 {url}")

    with patch.object(eg, "fetch_text", side_effect=fake_fetch):
        url, division = eg._find_species_genome(
            "https://ftp.ensembl.org/pub", "current", "kluyveromyces_lactis"
        )

    assert url == f"{fungi_root}fungi_ascomycota1_collection/kluyveromyces_lactis_gca_000002515/dna/{genome_file}"
    assert division == "EnsemblGenomes/fungi"

# ---------------------------------------------------------------------------
# Pinned genomes on the accession-keyed FTP (ensemblorganisms)
# ---------------------------------------------------------------------------

_ORGS_FIXTURE = Path(__file__).resolve().parent / "fixtures" / "ensemblorganisms"
_PIN = "GCA_000001405.29/ensembl/2026_04"
eo = eg


def test_parse_pin_splits_accession_provider_genebuild():
    assert eo.parse_pin(_PIN) == ("GCA_000001405.29", "ensembl", "2026_04")


@pytest.mark.parametrize("bad", ["GRCh38", "GCA_000001405/ensembl/2026_04", "GCA_000001405.29/ensembl/2026-04", "GCA_1.2/ensembl/2026_04"])
def test_parse_pin_rejects_malformed_pins(bad):
    with pytest.raises(eo.PinError):
        eo.parse_pin(bad)


_CONFIG_PINS = re.findall(r"'([a-z_]+)'\s*:\s*'(GC[AF]_[^']+)'", (_SCRIPT.parents[1] / "conf" / "ensembl_genomes.config").read_text())


@pytest.mark.parametrize("species,pin", _CONFIG_PINS, ids=[sp for sp, _ in _CONFIG_PINS])
def test_every_configured_pin_builds_its_geneset_directory(species, pin):
    accession, provider, genebuild = eo.parse_pin(pin)
    assert eo.pin_dir(eo.ORGANISMS_BASE_URL, pin, "geneset").endswith(f"/{provider}/{genebuild}/geneset/")


def test_config_pins_are_found():
    assert len(_CONFIG_PINS) >= 32


def test_accession_path_splits_digits_in_triplets():
    assert eo.accession_path("GCA_000001405.29") == "GCA/000/001/405/29"
    assert eo.accession_path("GCF_000005845.2") == "GCF/000/005/845/2"


def test_pin_dir_builds_genebuild_directory():
    assert eo.pin_dir("https://ftp.ebi.ac.uk/pub/ensemblorganisms/", _PIN, "genome") == \
        "https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/001/405/29/ensembl/2026_04/genome/"


def test_expected_md5_reads_md5sum_txt():
    d = eo.pin_dir(f"file://{_ORGS_FIXTURE}", _PIN, "genome")
    assert eo.expected_md5(d, "softmasked.fa.bgz") == "d836255013a9ed5c48cf858cd72d8865"
    with pytest.raises(eo.ChecksumError, match="not listed"):
        eo.expected_md5(d, "unlisted.fa.bgz")


def test_download_pinned_genome_decompresses_and_records_url(tmp_path):
    args = SimpleNamespace(pin=_PIN, organisms_base_url=f"file://{_ORGS_FIXTURE}",
                           output=str(tmp_path / "g.fa"), source_url=str(tmp_path / "url.txt"))
    assert eg.download_pinned(args) == 0
    assert (tmp_path / "g.fa").read_text().startswith(">1 test chromosome\nACGTacgt")
    assert (tmp_path / "url.txt").read_text().strip().endswith("GCA/000/001/405/29/ensembl/2026_04/genome/softmasked.fa.bgz")


def test_download_verified_rejects_md5_mismatch(tmp_path, monkeypatch):
    monkeypatch.setattr(eo, "BACKOFF", 0)
    url = eo.pin_dir(f"file://{_ORGS_FIXTURE}", _PIN, "genome") + "softmasked.fa.bgz"
    with pytest.raises(eo.ChecksumError):
        eo.download_verified(url, str(tmp_path / "g.fa"), "0" * 32, decompress=True)


def test_download_verified_retries_a_dropped_connection(tmp_path, monkeypatch):
    import urllib.error
    import urllib.request
    monkeypatch.setattr(eo, "BACKOFF", 0)
    real_urlopen, calls = urllib.request.urlopen, []

    def flaky(url, timeout=None):
        calls.append(url)
        if len(calls) == 1:
            raise urllib.error.URLError("connection refused")
        return real_urlopen(url, timeout=timeout)

    monkeypatch.setattr(eo.urllib.request, "urlopen", flaky)
    url = eo.pin_dir(f"file://{_ORGS_FIXTURE}", _PIN, "genome") + "softmasked.fa.bgz"
    eo.download_verified(url, str(tmp_path / "g.fa"), "d836255013a9ed5c48cf858cd72d8865", decompress=True)
    assert len(calls) == 2
    assert (tmp_path / "g.fa").read_text().startswith(">1 test chromosome")


def test_missing_file_is_not_retried(tmp_path, monkeypatch):
    import urllib.error
    monkeypatch.setattr(eo, "BACKOFF", 0)
    calls = []

    def gone(url, timeout=None):
        calls.append(url)
        raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)

    monkeypatch.setattr(eo.urllib.request, "urlopen", gone)
    with pytest.raises(urllib.error.HTTPError):
        eo.download_verified("https://example.invalid/x.fa.bgz", str(tmp_path / "g.fa"), None, decompress=True)
    assert len(calls) == 1


def test_main_uses_pin_without_species_lookup(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["ensembl_genome.py", "--species", "homo_sapiens", "--release", "current",
                                      "--base-url", "https://unreachable.invalid/pub", "--output", str(tmp_path / "g.fa"),
                                      "--source-url", str(tmp_path / "u.txt"), "--not-found-file", str(tmp_path / "nf"),
                                      "--pin", _PIN, "--organisms-base-url", f"file://{_ORGS_FIXTURE}"])
    with patch.object(eg, "_find_species_genome", side_effect=AssertionError("species lookup must be skipped")):
        assert eg.main() == 0
    assert not (tmp_path / "nf").exists()
