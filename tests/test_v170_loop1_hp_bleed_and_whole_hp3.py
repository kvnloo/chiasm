"""Permanent v1.7.0 Loop 1 tests:
1. Whole-3-bp-homopolymer het deletion (C[GGG]A -> CA, pure_hp_len == rm == 3) recalled 20/20 (was 0/20 on v1.6.2).
2. Hom-alt pure homopolymer indel (L = 14) with 1 contaminating reference read out of ~22 (95.5% VAF) called 1/1 (was 0/1 on v1.6.2).
"""
from __future__ import annotations

import pathlib
import random

import pysam

import chiasm


def _mk(qname: str, tid: int, pos0: int, seq: str, flag: int = 0, cigar=None) -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = tid
    a.reference_start = pos0
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    a.cigartuples = cigar if cigar is not None else [(0, len(seq))]
    a.flag = flag
    a.mapping_quality = 60
    return a


def _write_bam(path: pathlib.Path, hdr: dict, recs: list[pysam.AlignedSegment]) -> str:
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink(missing_ok=True)
    return str(path)


def test_v170_whole_3bp_hp_deletion_and_hom_hp_single_ref_bleed(tmp_path: pathlib.Path):
    rng = random.Random(17002)
    L = 40000
    s = [rng.choice("ACGT") for _ in range(L)]
    hp3_sites = [2000 + i * 900 for i in range(20)]
    for p in hp3_sites:
        s[p : p + 5] = list("CGGGA")
    hom_sites = [22000 + i * 1000 for i in range(10)]
    for p in hom_sites:
        s[p] = "C"
        s[p + 1 : p + 15] = ["A"] * 14
        s[p + 15] = "G"
    # runs of the same length that have not changed: if all runs of a length looked shorter, the machine would be to blame
    for p in [2450 + i * 900 for i in range(20)] + [22500 + i * 1000 for i in range(10)]:
        s[p] = "C"
        s[p + 1 : p + 15] = ["A"] * 14
        s[p + 15] = "G"
    seq = "".join(s)
    fa = tmp_path / "r.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}

    recs = []
    hom_ref_injected = {p: 0 for p in hom_sites}
    for i in range(L * 45 // 150):
        st = rng.randint(0, L - 160)
        fl = 0x10 if (i & 1) else 0
        hap = (i >> 1) & 1
        hit3 = next((p for p in hp3_sites if st + 20 <= p <= st + 125), None)
        if any(st - 5 <= p <= st + 155 and not (st + 20 <= p <= st + 115) for p in hom_sites):
            continue
        hith = next((p for p in hom_sites if st + 20 <= p <= st + 115), None)
        if hit3 is not None and hap == 0:
            off = hit3 - st
            rseq = seq[st : st + off + 1] + seq[st + off + 4 : st + 153]
            cig = [(0, off + 1), (2, 3), (0, 149 - off)]
        elif hith is not None:
            if hom_ref_injected[hith] == 0:
                hom_ref_injected[hith] += 1
                rseq, cig = seq[st : st + 150], [(0, 150)]
            else:
                off = hith - st
                rseq = seq[st : st + off + 1] + seq[st + off + 4 : st + 153]
                cig = [(0, off + 1), (2, 3), (0, 149 - off)]
        else:
            rseq, cig = seq[st : st + 150], [(0, 150)]
        recs.append(_mk(f"r_{i}", 0, st, rseq, flag=fl, cigar=cig))

    bam = _write_bam(tmp_path / "t.bam", hdr, recs)
    vcf = str(tmp_path / "t.vcf")
    chiasm.call_variants(bam, str(fa), vcf, threads=4, verbose=False)
    calls = [
        (r.pos - 1, tuple(sorted(g for g in r.samples[0]["GT"] if g is not None)))
        for r in pysam.VariantFile(vcf)
        if r.filter.keys() in (["PASS"], [])
    ]
    n_hp3 = sum(1 for p in hp3_sites if any(abs(p - c) <= 2 and gt == (0, 1) for c, gt in calls))
    n_hom = sum(1 for p in hom_sites if any(abs(p - c) <= 2 and gt == (1, 1) for c, gt in calls))
    assert n_hp3 == 20, f"Expected 20/20 whole-3bp-HP het DELs, got {n_hp3}"
    assert n_hom == 10, f"Expected 10/10 hom-alt L=14 -3 DELs with 1 ref read as 1/1, got {n_hom}"
