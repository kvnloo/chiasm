"""Regression tests for single-open FIFO streaming and strict FASTQ/FASTA validation in native_align."""
from __future__ import annotations

import bz2
import gzip
import os
import random
import threading
from pathlib import Path

import pytest

import chiasm

pysam = pytest.importorskip("pysam")


def _make_ref(tmp_path: Path) -> tuple[Path, str]:
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(8000))
    ref = tmp_path / "ref.fa"
    ref.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(ref))
    return ref, seq


def _feed_fifo(fifo: Path, payload: bytes, errors: list[BaseException]) -> None:
    try:
        with open(fifo, "wb") as fh:
            fh.write(payload)
    except BaseException as exc:  # pragma: no cover - surfaced in caller
        errors.append(exc)


def test_native_align_rejects_truncated_and_malformed_fastq(tmp_path: Path) -> None:
    ref, seq = _make_ref(tmp_path)
    r1, q = seq[500:2000], "I" * 1500
    for name, raw, pat in [
        ("trunc1.fq", b"@r1\n", "Truncated"),
        ("trunc2.fq", f"@r1\n{r1}\n+\n{q}\n@r2\n{r1}\n".encode(), "Truncated"),
        ("trunc3.fq", f"@r1\n{r1}\n+\n".encode(), "Truncated"),
        ("bad_sep.fq", f"@r1\n{r1}\nX\n{q}\n".encode(), "Malformed"),
        ("bad_qual.fq", f"@r1\n{r1}\n+\nIIIIIIIIII\n".encode(), "Malformed"),
        ("trunc.fq.gz", gzip.compress(f"@r1\n{r1}\n+\n{q}\n".encode())[:-6], "Corrupt|truncated|Truncated"),
    ]:
        p = tmp_path / name
        p.write_bytes(raw)
        with pytest.raises(RuntimeError, match=pat):
            chiasm.align_to_bam(str(ref), str(p), str(tmp_path / f"{name}.bam"), threads=1)


def test_native_align_handles_empty_input_and_rejects_unsupported_formats(tmp_path: Path) -> None:
    ref, seq = _make_ref(tmp_path)
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_bytes(b"")
    st_empty = chiasm.align_to_bam(str(ref), str(empty_fq), str(tmp_path / "empty.bam"), threads=1)
    assert (st_empty.n_queries, st_empty.n_mapped) == (0, 0)

    r1 = seq[500:2000]
    bz2_fq = tmp_path / "reads.fq.bz2"
    bz2_fq.write_bytes(bz2.compress((f"@r1\n{r1}\n+\n" + ("I" * len(r1)) + "\n").encode()))
    with pytest.raises(RuntimeError, match="Unsupported|Cannot open"):
        chiasm.align_to_bam(str(ref), str(bz2_fq), str(tmp_path / "bz2.bam"), threads=1)

    cram_in = tmp_path / "reads.cram"
    with pysam.AlignmentFile(
        str(cram_in),
        "wc",
        header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]},
        reference_filename=str(ref),
    ) as out:
        a = pysam.AlignedSegment(out.header)
        a.query_name, a.query_sequence, a.flag = "r1", r1, 4
        a.query_qualities = pysam.qualitystring_to_array("I" * len(r1))
        out.write(a)
    with pytest.raises(RuntimeError, match="Unsupported"):
        chiasm.align_to_bam(str(ref), str(cram_in), str(tmp_path / "cram.bam"), threads=1)

    bcf_in = tmp_path / "reads.bcf"
    bcf_in.write_bytes(b"BCF\x02\x02")
    with pytest.raises(RuntimeError, match="Unsupported query format|Cannot open"):
        chiasm.align_to_bam(str(ref), str(bcf_in), str(tmp_path / "bcf.bam"), threads=1)


@pytest.mark.parametrize("kind", ["fq", "fq.gz", "fa_single", "fa_multi", "bam"])
def test_native_align_streams_regular_and_fifo_with_pinned_parity(tmp_path: Path, kind: str) -> None:
    ref, seq = _make_ref(tmp_path)
    specs = [
        ("HD001", 400, 1900),
        ("RG001", 1100, 2600),
        ("HD002", 1800, 3300),
        ("RG002", 2500, 4000),
    ]
    reads = [(nm, seq[start:end]) for nm, start, end in specs]
    expected = [(nm, start, f"{end - start}M", seq[start:end]) for nm, start, end in specs]
    reg, reg_bam = tmp_path / f"reg.{kind}", tmp_path / "reg_out.bam"

    if kind == "bam":
        with pysam.AlignmentFile(
            str(reg), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}
        ) as out:
            for nm, s in reads:
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.query_sequence, a.flag = nm, s, 4
                a.query_qualities = pysam.qualitystring_to_array("I" * len(s))
                out.write(a)
        payload = reg.read_bytes()
    elif kind == "fa_single":
        payload = "".join(f">{nm} desc\r\n{s}\r\n" for nm, s in reads).encode()
        reg.write_bytes(payload)
    elif kind == "fa_multi":
        chunks = []
        for nm, s in reads:
            wrapped = "\r\n".join(s[i : i + 120] for i in range(0, len(s), 120))
            chunks.append(f">{nm} wrapped\r\n{wrapped}\r\n")
        payload = "".join(chunks).encode()
        reg.write_bytes(payload)
    else:
        raw = "".join(f"@{nm} desc\r\n{s}\r\n+\r\n" + ("I" * len(s)) + "\r\n" for nm, s in reads).encode()
        payload = gzip.compress(raw) if kind == "fq.gz" else raw
        reg.write_bytes(payload)

    st_reg = chiasm.align_to_bam(str(ref), str(reg), str(reg_bam), threads=1)
    assert (st_reg.n_queries, st_reg.n_mapped) == (4, 4)
    with pysam.AlignmentFile(str(reg_bam), "rb") as a:
        got_reg = [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence) for r in a]
    assert got_reg == expected

    if not hasattr(os, "mkfifo"):
        pytest.skip("FIFO requires POSIX mkfifo")
    fifo, fifo_bam = tmp_path / f"pipe.{kind}", tmp_path / "fifo_out.bam"
    os.mkfifo(fifo)
    writer_errors: list[BaseException] = []
    t = threading.Thread(target=_feed_fifo, args=(fifo, payload, writer_errors), daemon=True)
    t.start()
    try:
        st_fifo = chiasm.align_to_bam(str(ref), str(fifo), str(fifo_bam), threads=1)
    finally:
        t.join(timeout=5)
    assert not writer_errors, f"FIFO writer failed: {writer_errors}"
    assert not t.is_alive(), "FIFO writer thread did not finish cleanly"
    assert (st_fifo.n_queries, st_fifo.n_mapped) == (4, 4)
    with pysam.AlignmentFile(str(fifo_bam), "rb") as b:
        got_fifo = [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence) for r in b]
    assert got_fifo == expected


def test_native_align_sniffs_rg_prefixed_first_fastq_record(tmp_path: Path) -> None:
    ref, seq = _make_ref(tmp_path)
    r1 = seq[1100:2600]
    fq = tmp_path / "rg_first.fq"
    fq.write_bytes((f"@RG001 desc\r\n{r1}\r\n+\r\n" + ("I" * len(r1)) + "\r\n").encode())
    out_bam = tmp_path / "rg_first_out.bam"
    st = chiasm.align_to_bam(str(ref), str(fq), str(out_bam), threads=1)
    assert (st.n_queries, st.n_mapped) == (1, 1)
    with pysam.AlignmentFile(str(out_bam), "rb") as a:
        assert [(r.query_name, r.reference_start, r.cigarstring, r.query_sequence) for r in a] == [
            ("RG001", 1100, "1500M", r1)
        ]
