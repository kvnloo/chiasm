"""Haplotype engine: sequences that the reference shows twice, and equal calls from every file format."""

from __future__ import annotations

import random

import pysam
import pytest

import chiasm

from test_v200_haplotype_engine import ALT, _call, _read, _seq


@pytest.mark.parametrize("places", [1, 2])
def test_a_sequence_that_the_reference_shows_twice(tmp_path, places):
    """Reads that fit two places equally well are given to one of them by lot, at mapping quality 0. If the sample has the sequence once, either place shows half the usual depth, and all of these reads belong to it.
    If it has the sequence twice, both places show the usual depth, and nobody can tell which of them a variant belongs to."""
    rng, n, m, at = random.Random(3), 180_000, 20_000, (60_000, 120_000)
    ref = _seq(rng, n)
    ref = ref[: at[1]] + ref[at[0] : at[0] + m] + ref[at[1] + m :]
    parts = [(0, at[1]), (at[1] + m, n)] if places == 1 else [(0, n)]
    copies, truth = [list(ref), list(ref)], {}
    for p in range(1000, n, 2000):
        both = rng.random() < 0.4
        for c in copies if both else [rng.choice(copies)]:
            c[p] = ALT[ref[p]]
        truth[p] = (1, 1) if both else (0, 1)
    copies, reads = ["".join(c) for c in copies], []
    for start, end in parts:
        for i in range((end - start) * 30 // 150):
            st, copy = rng.randrange(start, end - 150), copies[i % 2]
            seq, pos, mapq, other = copy[st : st + 150], st, 60, None
            for a, b in (at, at[::-1]):
                if a <= st and st + 150 <= a + m:
                    pos, other = rng.sample([st, st - a + b], 2)
                    mapq = 0
            r = _read(f"r{len(reads)}", 0, pos, seq, flag=16 * rng.getrandbits(1), mapq=mapq)
            wrong = sum(x != y for x, y in zip(seq, ref[pos : pos + 150]))
            r.set_tag("NM", wrong)
            if other is not None:
                r.set_tag("XA", f"c1,+{other + 1},150M,{wrong};")
            reads.append(r)
    calls = {c[1]: c[4] for c in _call(tmp_path, "twice", {"c1": ref}, reads)}
    inside = {p: g for p, g in truth.items() if at[0] <= p < at[0] + m}
    outside = {p: g for p, g in truth.items() if all(not a <= p < a + m for a in at)}
    assert {p: calls.get(p) for p in outside} == outside
    if places == 1:
        for a in at:
            assert {p: calls.get(p - at[0] + a) for p in inside} == inside
    else:
        assert [p for p in calls if any(a + 150 <= p < a + m - 150 for a in at)] == []


def test_bam_and_cram_give_the_same_calls(tmp_path):
    rng, n = random.Random(8), 60_000
    ref = _seq(rng, n)
    copy, reads = list(ref), []
    for p in range(500, n - 500, 700):
        copy[p] = rng.choice([ALT[ref[p]], "", ref[p] + "GA"])
    for i in range(n * 25 // 150):
        st = rng.randrange(n - 150)
        if i % 2:
            seq, cigar = ref[st : st + 150], [(0, 150)]
        else:
            seq, cigar, p = "", [], st
            while len(seq) < 150 and p < n:
                for op, k in ((2, 1),) if copy[p] == "" else ((0, 1), (1, len(copy[p]) - 1)):
                    if k and cigar and cigar[-1][0] == op:
                        cigar[-1] = (op, cigar[-1][1] + k)
                    elif k:
                        cigar.append((op, k))
                seq, p = seq + copy[p], p + 1
            if cigar[0][0] != 0 or cigar[-1][0] != 0:
                continue
        seq = "".join(ALT[c] if rng.random() < 0.003 else c for c in seq)
        reads.append(_read(f"r{i}", 0, st, seq, cigar, flag=16 * rng.getrandbits(1)))
    assert len(_call(tmp_path, "x", {"c1": ref}, reads)) > 50
    fa, bam, cram = (str(tmp_path / f"x.{e}") for e in ("fa", "bam", "cram"))
    with pysam.AlignmentFile(bam) as i, pysam.AlignmentFile(cram, "wc", template=i, reference_filename=fa) as o:
        for r in i:
            o.write(r)
    pysam.index(cram)
    text = []
    for f in (bam, cram):
        out = tmp_path / "out.vcf"
        assert chiasm.call_variants(f, fa, str(out), threads=4, verbose=False, small_only=True) == 0
        text.append([x for x in out.read_text().splitlines() if not x.startswith("##")])
    assert text[0] == text[1]
