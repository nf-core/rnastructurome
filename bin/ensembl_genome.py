#!/usr/bin/env python3
# Author: Victoria Begley (@Vicbeg)
# License: MIT
"""Download soft-masked genome FASTA from Ensembl FTP for one species; also the pinned-download helpers ensembl_gtf.py imports."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import re
import shutil
import sys
import time
import urllib.error
import urllib.request

# Pinned downloads from the accession-keyed Ensembl FTP (ensemblorganisms), verified against md5sum.txt
ORGANISMS_BASE_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms"
ATTEMPTS, BACKOFF = 4, 10
PIN_RE = re.compile(r"^(GC[AF])_(\d{9})\.(\d+)/([A-Za-z0-9_]+)/(\d{4}_\d{2})$")


class PinError(ValueError):
    pass


class ChecksumError(RuntimeError):
    pass


def parse_pin(pin: str) -> tuple[str, str, str]:
    # "GCA_000001405.29/ensembl/2026_04" -> (accession, provider, genebuild)
    m = PIN_RE.match(pin.strip())
    if not m:
        raise PinError(f"genome pin '{pin}' is not <GCA|GCF>_<9 digits>.<version>/<provider>/<YYYY_MM>")
    prefix, digits, version, provider, genebuild = m.groups()
    return f"{prefix}_{digits}.{version}", provider, genebuild


def accession_path(accession: str) -> str:
    # GCA_000001405.29 -> GCA/000/001/405/29, the directory layout of the accession-keyed FTP
    prefix, rest = accession.split("_", 1)
    digits, version = rest.split(".")
    return "/".join([prefix, digits[0:3], digits[3:6], digits[6:9], version])


def pin_dir(base_url: str, pin: str, kind: str) -> str:
    # kind is "genome" (sequence) or "geneset" (annotation) under the pinned genebuild
    accession, provider, genebuild = parse_pin(pin)
    return f"{base_url.rstrip('/')}/{accession_path(accession)}/{provider}/{genebuild}/{kind}/"


def retry(action, what: str):
    # retry network errors and truncated or corrupt transfers, waiting longer each time
    for attempt in range(1, ATTEMPTS + 1):
        try:
            return action()
        except (urllib.error.URLError, OSError, EOFError, ChecksumError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code == 404 or attempt == ATTEMPTS:
                raise
            print(f"[ensemblorganisms] {what}: {err}; retrying ({attempt}/{ATTEMPTS - 1})", file=sys.stderr)
            time.sleep(BACKOFF * 2 ** (attempt - 1))


def expected_md5(dir_url: str, filename: str, timeout: int = 60) -> str:
    # md5 of a file listed in md5sum.txt ("<md5>  <relative path>"); an unlisted file is an error
    def read():
        with urllib.request.urlopen(f"{dir_url}md5sum.txt", timeout=timeout) as response:
            return response.read().decode("utf-8", errors="ignore")
    for line in retry(read, f"{dir_url}md5sum.txt").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1] == filename:
            return parts[0].lower()
    raise ChecksumError(f"{filename} is not listed in {dir_url}md5sum.txt, so the pinned download cannot be verified; check the pin, or pass --fasta and --gtf")


class _HashingReader(io.RawIOBase):
    # stream wrapper that hashes the compressed bytes as they are read
    def __init__(self, raw):
        self.raw, self.md5 = raw, hashlib.md5()

    def readable(self):
        return True

    def readinto(self, buffer):
        data = self.raw.read(len(buffer))
        self.md5.update(data)
        buffer[:len(data)] = data
        return len(data)


def download_verified(url: str, output: str, md5: str, decompress: bool, timeout: int = 600) -> str:
    # streams url to output (gunzipped when decompress), checks the md5 of the downloaded bytes, returns it
    return retry(lambda: _download_once(url, output, md5, decompress, timeout), url)


def _download_once(url: str, output: str, md5: str, decompress: bool, timeout: int) -> str:
    with urllib.request.urlopen(url, timeout=timeout) as response:
        reader = _HashingReader(response)
        with open(output, "wb") as out:
            if decompress:
                with gzip.GzipFile(fileobj=io.BufferedReader(reader, buffer_size=1024 * 1024)) as gz_in:
                    shutil.copyfileobj(gz_in, out, length=1024 * 1024)
            else:
                shutil.copyfileobj(io.BufferedReader(reader, buffer_size=1024 * 1024), out, length=1024 * 1024)
        # drain anything gzip left unread so the checksum covers the whole file
        while reader.read(1024 * 1024):
            pass
    got = reader.md5.hexdigest()
    if got != md5:
        raise ChecksumError(f"md5 mismatch for {url}: expected {md5}, got {got}")
    return got


class EnsemblSpeciesNotFound(Exception):
    pass


_EG_FLAT_DIVISIONS = [
    ("metazoa",  "https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa"),
    ("fungi",    "https://ftp.ensemblgenomes.ebi.ac.uk/pub/fungi"),
    ("plants",   "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants"),
    ("protists", "https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists"),
]

# Preference order: primary assembly (no alt/patch contigs, reduces multi-mapping) over toplevel,
# and soft-masked over unmasked (prevents spurious alignments to repetitive regions).
_GENOME_PATTERNS = [
    r"\.dna_sm\.primary_assembly\.fa\.gz$",
    r"\.dna\.primary_assembly\.fa\.gz$",
    r"\.dna_sm\.toplevel\.fa\.gz$",
    r"\.dna\.toplevel\.fa\.gz$",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download genome FASTA from Ensembl for one species."
    )
    parser.add_argument("--species",        required=True)
    parser.add_argument("--release",        required=True)
    parser.add_argument("--base-url",       required=True)
    parser.add_argument("--output",         required=True, help="Output path for gzipped genome FASTA")
    parser.add_argument("--source-url",     required=True, help="Output file recording the download URL")
    parser.add_argument("--not-found-file", required=True,
                        help="Touched (empty) when the species is absent from all Ensembl FTPs; "
                             "process exits 0 and a fallback is triggered by the pipeline.")
    parser.add_argument("--base-url-override", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--pin", default="", help="Genome pin <accession>/<provider>/<genebuild> on the accession-keyed Ensembl FTP; skips species lookup")
    parser.add_argument("--organisms-base-url", default=ORGANISMS_BASE_URL, help="Base URL of the accession-keyed Ensembl FTP")
    return parser.parse_args()


def fetch_text(url: str, timeout: int = 60) -> str:
    try:
        with urllib.request.urlopen(url, timeout=timeout) as response:
            return response.read().decode("utf-8", errors="ignore")
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise EnsemblSpeciesNotFound(f"HTTP 404 at {url}") from exc
        # Some servers (and file:// dir URLs) don't serve directory listings directly; retry index.html.
        fallback_url = f"{url}index.html" if url.endswith("/") else f"{url}/index.html"
        try:
            with urllib.request.urlopen(fallback_url, timeout=timeout) as response:
                return response.read().decode("utf-8", errors="ignore")
        except urllib.error.HTTPError as fallback_exc:
            if fallback_exc.code == 404:
                raise EnsemblSpeciesNotFound(f"HTTP 404 at {fallback_url}") from fallback_exc
            raise
    except urllib.error.URLError:
        # file:// directory URLs raise URLError ("Is a directory"); fall back to the index.html listing.
        fallback_url = f"{url}index.html" if url.endswith("/") else f"{url}/index.html"
        try:
            with urllib.request.urlopen(fallback_url, timeout=timeout) as response:
                return response.read().decode("utf-8", errors="ignore")
        except urllib.error.HTTPError as fallback_exc:
            if fallback_exc.code == 404:
                raise EnsemblSpeciesNotFound(f"HTTP 404 at {fallback_url}") from fallback_exc
            raise urllib.error.URLError(str(fallback_exc)) from fallback_exc


def release_path_for_value(release: str, base_url: str) -> str:
    # The "current" alias differs by site: main Ensembl serves it at current_fasta/,
    # while EnsemblGenomes divisions (metazoa/fungi/plants/protists) serve it at current/fasta/.
    if release in ("current", "latest"):
        return "current/fasta" if "ensemblgenomes" in base_url else "current_fasta"
    if release.startswith("release-"):
        return f"{release}/fasta"
    return f"release-{release}/fasta"


def _find_genome_in_dna_dir(dna_dir: str) -> str | None:
    """Return the genome FASTA URL inside a species dna/ directory, or None."""
    try:
        listing = fetch_text(dna_dir, timeout=30)
    except (EnsemblSpeciesNotFound, urllib.error.URLError, urllib.error.HTTPError):
        return None
    hrefs = re.findall(r'href="([^"]+)"', listing)
    for pattern in _GENOME_PATTERNS:
        for href in hrefs:
            filename = href.split("/")[-1].strip()
            if re.search(pattern, filename):
                return f"{dna_dir}{filename}"
    return None


def _find_species_genome(base_url: str, release: str, species: str) -> tuple[str, str]:
    """Return (genome_fasta_url, division_label). Raises EnsemblSpeciesNotFound if absent."""

    # 1. Primary Ensembl (vertebrates + some others)
    release_path = release_path_for_value(release, base_url)
    url = _find_genome_in_dna_dir(f"{base_url}/{release_path}/{species}/dna/")
    if url:
        return url, "Ensembl"

    # 2. EnsemblGenomes flat divisions (metazoa, fungi, plants, protists)
    for division_name, division_base in _EG_FLAT_DIVISIONS:
        division_release_path = release_path_for_value(release, division_base)
        url = _find_genome_in_dna_dir(f"{division_base}/{division_release_path}/{species}/dna/")
        if url:
            return url, f"EnsemblGenomes/{division_name}"

    # 3. Prefix fallback — handles strain/subspecies suffixes (e.g. 'mus_musculus_c57bl6j')
    prefix = f"{species}_"
    all_sources = [("Ensembl", base_url)] + [
        (f"EnsemblGenomes/{n}", b) for n, b in _EG_FLAT_DIVISIONS
    ]
    for label, src_url in all_sources:
        src_release_path = release_path_for_value(release, src_url)
        root = f"{src_url}/{src_release_path}/"
        try:
            listing = fetch_text(root, timeout=30)
        except Exception:
            continue
        all_dirs = re.findall(r'href="([a-z][a-z0-9_]+)/"', listing)
        candidates = sorted(d for d in all_dirs if d == species or d.startswith(prefix))
        # EnsemblGenomes divisions such as fungi nest species in <division>_<group>_collection/ dirs
        for collection in sorted(d for d in all_dirs if re.match(r"[a-z]+_[a-z0-9]+_collection$", d)):
            try:
                coll_listing = fetch_text(f"{root}{collection}/", timeout=30)
            except Exception:
                continue
            coll_dirs = re.findall(r'href="([a-z][a-z0-9_]+)/"', coll_listing)
            candidates += [f"{collection}/{d}" for d in sorted(coll_dirs) if d == species or d.startswith(prefix)]
        for d in candidates:
            url = _find_genome_in_dna_dir(f"{src_url}/{src_release_path}/{d}/dna/")
            if url:
                print(
                    f"[ENSEMBL_GENOME] '{species}' matched '{d}' on {label}.",
                    file=sys.stderr,
                )
                return url, label

    raise EnsemblSpeciesNotFound(
        f"Species '{species}' genome not found on Ensembl or EnsemblGenomes"
    )


def download_pinned(args: argparse.Namespace) -> int:
    # pinned genome: softmasked FASTA of exactly that accession and genebuild, md5-checked against md5sum.txt
    dir_url = pin_dir(args.organisms_base_url, args.pin, "genome")
    url = f"{dir_url}softmasked.fa.bgz"
    md5 = expected_md5(dir_url, "softmasked.fa.bgz")
    got = download_verified(url, args.output, md5, decompress=True)
    print(f"[ENSEMBL_GENOME] Pinned genome {args.pin}: {url} (md5 {got})", file=sys.stderr)
    with open(args.source_url, "w", encoding="utf-8") as fh:
        fh.write(f"{url}\n")
    return 0


def main() -> int:
    args = parse_args()
    if args.pin:
        return download_pinned(args)
    species  = args.species.strip().lower().replace(" ", "_")
    release  = args.release.strip()
    base_url = (args.base_url_override or args.base_url).rstrip("/")

    try:
        genome_url, division = _find_species_genome(base_url, release, species)
    except EnsemblSpeciesNotFound as exc:
        print(
            f"[ENSEMBL_GENOME] Species '{species}' not found on any Ensembl FTP "
            f"— will fall back: {exc}",
            file=sys.stderr,
        )
        with open(args.not_found_file, "w", encoding="utf-8"):
            pass
        return 0

    print(
        f"[ENSEMBL_GENOME] Resolved '{species}' via {division}: {genome_url}",
        file=sys.stderr,
    )

    with urllib.request.urlopen(genome_url, timeout=600) as response:
        with gzip.GzipFile(fileobj=io.BufferedReader(response)) as gz_in:
            with open(args.output, "wb") as fa_out:
                shutil.copyfileobj(gz_in, fa_out, length=1024 * 1024)

    with open(args.source_url, "w", encoding="utf-8") as fh:
        fh.write(f"{genome_url}\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
