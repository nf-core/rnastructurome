import gzip
import importlib.util
import sys
from pathlib import Path

_SCRIPT = Path(__file__).resolve().parents[5] / "bin" / "check_gtf_genome.py"
spec = importlib.util.spec_from_file_location("check_gtf_genome", _SCRIPT)
cg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cg)

FASTA = ">1 chromosome\nACGTACGTAC\nACGTACGTAC\n>MT\nACGTACGT\n"


def _write(tmp_path, gtf, fasta=FASTA, gz=False):
    g, f = tmp_path / ("a.gtf.gz" if gz else "a.gtf"), tmp_path / "g.fa"
    (gzip.open(g, "wt") if gz else open(g, "w")).write(gtf)
    f.write_text(fasta)
    return str(g), str(f)


def test_fasta_lengths_streams_multiline_records(tmp_path):
    _, f = _write(tmp_path, "")
    assert cg.fasta_lengths(f) == {"1": 20, "MT": 8}


def test_check_passes_when_gtf_fits(tmp_path):
    ok, msg = cg.check(*_write(tmp_path, "1\ts\texon\t1\t20\t.\t+\t.\tgene_id \"g\";\nMT\ts\texon\t2\t8\t.\t-\t.\tgene_id \"m\";\n", gz=True))
    assert ok and msg.startswith("OK")


def test_check_fails_on_missing_contig_with_chr_hint(tmp_path):
    ok, msg = cg.check(*_write(tmp_path, "1\ts\texon\t1\t5\t.\t+\t.\tx;\n", fasta=">chr1\nACGTACGT\n"))
    assert not ok and "Missing: 1" in msg and "'chr' prefix" in msg


def test_check_fails_on_feature_past_contig_end(tmp_path):
    ok, msg = cg.check(*_write(tmp_path, "MT\ts\texon\t1\t9\t.\t+\t.\tx;\n"))
    assert not ok and "MT (GTF 9 > genome 8)" in msg


def test_check_flags_accession_named_genome(tmp_path):
    ok, msg = cg.check(*_write(tmp_path, "Pf3D7_01_v3\ts\texon\t1\t5\t.\t+\t.\tx;\n", fasta=">1\nACGTACGT\n"))
    assert not ok and "another assembly or uses other contig names" in msg


def test_main_exits_zero_and_reports_fail_status(tmp_path, monkeypatch):
    g, f = _write(tmp_path, "X\ts\texon\t1\t5\t.\t+\t.\tx;\n")
    rep = tmp_path / "r.tsv"
    monkeypatch.setattr(sys, "argv", ["check_gtf_genome.py", "--gtf", g, "--fasta", f, "--report", str(rep), "--name", "ref"])
    assert cg.main() == 0
    assert rep.read_text().splitlines()[1].startswith("ref\tFAIL\tFAILED: ")
