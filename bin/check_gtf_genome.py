#!/usr/bin/env python3
# Author: Victoria Begley (begley@ebi.ac.uk)
# License: MIT
"""Check that a GTF fits a genome FASTA: every GTF contig exists and no feature runs past its contig end."""
from __future__ import annotations

import argparse
import gzip
import sys


def open_text(path: str):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def fasta_lengths(path: str) -> dict[str, int]:
    # contig name (first word of the header) -> length, streamed so whole genomes stay out of memory
    lengths, name, n = {}, None, 0
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.rstrip("\n\r"))
    if name is not None:
        lengths[name] = n
    return lengths


def gtf_extents(path: str) -> dict[str, int]:
    # contig -> furthest feature end
    ends = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t", 6)
            if len(f) < 5:
                continue
            ends[f[0]] = max(ends.get(f[0], 0), int(f[4]))
    return ends


def hint(missing: list[str], genome: dict[str, int]) -> str:
    # the usual causes of a mismatch: a 'chr' prefix on one side only, or accession-style contig names
    if any(f"chr{m}" in genome for m in missing):
        return " The genome names contigs with a 'chr' prefix and the GTF does not."
    if any(m.startswith("chr") and m[3:] in genome for m in missing):
        return " The GTF names contigs with a 'chr' prefix and the genome does not."
    return " The GTF is probably on another assembly or uses other contig names (e.g. accessions); use a GTF and genome from the same source."


def check(gtf: str, fasta: str) -> tuple[bool, str]:
    genome, ends = fasta_lengths(fasta), gtf_extents(gtf)
    missing = sorted(c for c in ends if c not in genome)
    past = sorted(c for c in ends if c in genome and ends[c] > genome[c])
    summary = f"GTF contigs {len(ends)}, genome contigs {len(genome)}, missing from genome {len(missing)}, features past contig end {len(past)}"
    if not missing and not past:
        return True, f"OK: {summary}"
    msg = [f"FAILED: {summary}."]
    if missing:
        msg.append(f"Missing: {', '.join(missing[:10])}{' …' if len(missing) > 10 else ''}." + hint(missing, genome))
    if past:
        msg.append("Past end: " + ", ".join(f"{c} (GTF {ends[c]:,} > genome {genome[c]:,})" for c in past[:10]) + ".")
    return False, " ".join(msg)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gtf", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--name", default="reference")
    a = p.parse_args()
    ok, msg = check(a.gtf, a.fasta)
    with open(a.report, "w", encoding="utf-8") as fh:
        fh.write("reference\tstatus\tdetail\n")
        fh.write(f"{a.name}\t{'PASS' if ok else 'FAIL'}\t{msg}\n")
    print(f"[CHECK_GTF_GENOME] {a.name}: {msg}", file=sys.stderr)
    # exits 0 either way so Nextflow publishes the report; the pipeline stops on a FAIL status
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
