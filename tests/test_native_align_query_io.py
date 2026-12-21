"""Regression tests for single-open FIFO streaming and strict FASTQ validation in native_align."""
from __future__ import annotations

import gzip, os, random, signal, threading
from pathlib import Path
import pysam, pytest
import chiasm

def _make_ref(tmp_path: Path) -> tuple[Path, str]:
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(8000))
    ref = tmp_path / "ref.fa"; ref.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(ref))
    return ref, seq

def test_native_align_rejects_truncated_and_malformed_fastq(tmp_path: Path) -> None:
    ref, seq = _make_ref(tmp_path)
    r1, q = seq[500:2000], "I" * 1500
    for name, raw, pat in [
        ("trunc2.fq", f"@r1\n{r1}\n+\n{q}\n@r2\n{r1}\n".encode(), "Truncated"),
        ("trunc3.fq", f"@r1\n{r1}\n+\n".encode(), "Truncated"),
        ("bad_sep.fq", f"@r1\n{r1}\nX\n{q}\n".encode(), "Malformed"),
        ("bad_qual.fq", f"@r1\n{r1}\n+\nIIIIIIIIII\n".encode(), "Malformed"),
        ("trunc.fq.gz", gzip.compress(f"@r1\n{r1}\n+\n{q}\n".encode())[:-6], "Corrupt|truncated|Truncated"),
    ]:
        p = tmp_path / name; p.write_bytes(raw)
        with pytest.raises(RuntimeError, match=pat):
            chiasm.align_to_bam(str(ref), str(p), str(tmp_path / f"{name}.bam"), threads=1)

@pytest.mark.parametrize("kind", ["fq", "fq.gz", "bam"])
def test_native_align_streams_fifo_and_hd_prefix_parity(tmp_path: Path, kind: str) -> None:
    ref, seq = _make_ref(tmp_path)
    reads = [(f"HD00{i}", seq[400 + i * 700 : 1900 + i * 700]) for i in range(4)]
    reg, reg_bam, fifo_bam = tmp_path / f"reg.{kind}", tmp_path / "reg.bam", tmp_path / "fifo.bam"
    if kind == "bam":
        with pysam.AlignmentFile(str(reg), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}) as out:
            for nm, s in reads:
                a = pysam.AlignedSegment(out.header); a.query_name, a.query_sequence, a.flag = nm, s, 4
                a.query_qualities = pysam.qualitystring_to_array("I" * len(s)); out.write(a)
        payload = reg.read_bytes()
    else:
        raw = "".join(f"@{nm} desc\r\n{s}\r\n+\r\n" + ("I" * len(s)) + "\r\n" for nm, s in reads).encode()
        payload = gzip.compress(raw) if kind == "fq.gz" else raw; reg.write_bytes(payload)
    assert chiasm.align_to_bam(str(ref), str(reg), str(reg_bam), threads=1).n_mapped == 4
    fifo = tmp_path / f"pipe.{kind}"; os.mkfifo(fifo)
    t = threading.Thread(target=lambda: fifo.write_bytes(payload), daemon=True); t.start()
    prev = signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError("FIFO hung")))
    signal.alarm(5)
    try: st_fifo = chiasm.align_to_bam(str(ref), str(fifo), str(fifo_bam), threads=1)
    finally: signal.alarm(0); signal.signal(signal.SIGALRM, prev); t.join(timeout=2)
    assert (st_fifo.n_queries, st_fifo.n_mapped) == (4, 4)
    with pysam.AlignmentFile(str(reg_bam), "rb") as a, pysam.AlignmentFile(str(fifo_bam), "rb") as b:
        assert [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence) for r in a] == [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence) for r in b]
