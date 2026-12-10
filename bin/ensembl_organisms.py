#!/usr/bin/env python3
# Author: Victoria Begley (begley@ebi.ac.uk)
# License: MIT
"""Download files from the accession-keyed Ensembl FTP (ensemblorganisms) by genome pin, verifying md5sum.txt."""
from __future__ import annotations

import gzip
import hashlib
import io
import re
import shutil
import sys
import time
import urllib.error
import urllib.request

DEFAULT_BASE_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms"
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
    # the EBI FTP drops connections now and then: retry network errors and truncated or corrupt transfers, waiting longer each time
    for attempt in range(1, ATTEMPTS + 1):
        try:
            return action()
        except (urllib.error.URLError, OSError, EOFError, ChecksumError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code == 404 or attempt == ATTEMPTS:
                raise
            print(f"[ensembl_organisms] {what}: {err}; retrying ({attempt}/{ATTEMPTS - 1})", file=sys.stderr)
            time.sleep(BACKOFF * 2 ** (attempt - 1))


def expected_md5(dir_url: str, filename: str, timeout: int = 60) -> str:
    # md5sum.txt lines are "<md5>  <relative path>"; an unlisted file is an error, so a pinned download is never unverified
    def read():
        with urllib.request.urlopen(f"{dir_url}md5sum.txt", timeout=timeout) as response:
            return response.read().decode("utf-8", errors="ignore")
    for line in retry(read, f"{dir_url}md5sum.txt").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1] == filename:
            return parts[0].lower()
    raise ChecksumError(f"{filename} is not listed in {dir_url}md5sum.txt, so the pinned download cannot be verified; check the pin, or pass --fasta and --gtf")


class _HashingReader(io.RawIOBase):
    # wraps a stream and hashes the bytes read, so the compressed download is checked while it is decompressed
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
