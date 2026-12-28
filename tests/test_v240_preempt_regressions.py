"""Permanent regression tests for CHIASM v2.4.0 first-principles fixes:
  1. Diploid ploidy invariance under high hom:het divergence (3.0:1) & lower-depth ROH autosome.
  2. Trio de novo SNP + INDEL recall (no conditional/unconditional prior mismatch or hallucinated 0/1 parents).
  3. Concordant FR insert-size calibration for bimodal libraries & BAMs lacking BAM_FPROPER_PAIR (0 FPs).
  4. Focal high-MAPQ CN=4 gain (1:3 SNPs, 1/1 SNPs, 1/1 INDELs PASS) while rejecting low-MAPQ paralogs.
  5. Paired-end template span under asymmetric quality-trimmed read lengths (R1=250, R2=60 -> 0 FPs).
  6. Exact per-read splice-rate counting (no double-counting per N-op).
  7. Strict domain validation on Python-exposed log_betabinom and log_sfbb_null (ValueError).
  8. Q20 noisy long-read heterozygous 79-bp deletion recall (~30% alt share).
"""
from __future__ import annotations

import bisect
import math
import os
import numpy as np
import pysam
import pytest
import chiasm


def _rand_dna(n: int, seed: int) -> str:
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, 4, size=n, dtype=np.uint8)
    for i in range(3, n):
        if idx[i] == idx[i - 1] == idx[i - 2] == idx[i - 3]:
            idx[i] = (idx[i] + 1) & 3
    return np.frombuffer(b"ACGT", dtype=np.uint8)[idx].tobytes().decode("ascii")


def _mut(b: str) -> str:
    return {"A": "G", "G": "A", "C": "T", "T": "C"}[b]


def _apply_snps(seq: str, snps: dict) -> str:
    b = bytearray(seq.encode("ascii"))
    for p, ch in snps.items():
        b[p] = ord(ch)
    return b.decode("ascii")


def _add_err(s: str, err: float, rng) -> str:
    k = rng.binomial(len(s), err)
    if k == 0:
        return s
    b = bytearray(s.encode("ascii"))
    bases = b"ACGT"
    for pos in rng.integers(0, len(s), size=k):
        b[pos] = bases[(bases.index(b[pos]) + int(rng.integers(1, 4))) & 3]
    return b.decode("ascii")


def _make_ref(path, contigs):
    with open(path, "w") as f:
        for name, seq in contigs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))


def _write_pe_bam(path, contigs, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": nm, "LN": len(sq)} for nm, sq in contigs]}
    raw = str(path) + ".uns.bam"
    qc = {}
    with pysam.AlignmentFile(raw, "wb", header=hdr) as out:
        for tid, pos, seq, is_rev, mq, qn, fex, mpos, isz, cig in reads:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.query_sequence = seq
            a.flag = (16 if is_rev else 0) | fex
            a.reference_id = tid
            a.reference_start = pos
            a.mapping_quality = mq
            a.cigar = cig
            a.next_reference_id = tid
            a.next_reference_start = mpos
            a.template_length = isz
            L = len(seq)
            if L not in qc:
                qc[L] = pysam.qualitystring_to_array("I" * L)
            a.query_qualities = qc[L]
            out.write(a)
    pysam.sort("-@", "2", "-o", str(path), raw)
    pysam.index(str(path))
    os.remove(raw)


def _sim_pe(tid, haps_spec, a, b, depth, mq, seed, pfx, rlen1=150, rlen2=150, ins=350, sd=25, proper=True):
    rng = np.random.default_rng(seed)
    L = len(haps_spec[0][0])
    nh = len(haps_spec)
    npairs = int(depth * (b - a) / (rlen1 + rlen2))
    isizes = np.maximum(max(rlen1, rlen2) + 10, rng.normal(ins, sd, size=npairs).astype(np.int64))
    p1s = rng.integers(a, np.maximum(a + 1, b - isizes - 1))
    f1 = 0x1 | (0x2 if proper else 0) | 0x20 | 0x40
    f2 = 0x1 | (0x2 if proper else 0) | 0x10 | 0x80

    def mk(hap, dlist, dlen, p, rl):
        if dlist:
            idx = bisect.bisect_left(dlist, p)
            if idx < len(dlist) and dlist[idx] < p + rl:
                dp = dlist[idx]
                if dp >= p + 5 and dp + dlen <= p + rl - 5 and p + rl + dlen <= L:
                    lf = dp - p
                    rt = rl - lf
                    return _add_err(hap[p:dp] + hap[dp + dlen : dp + dlen + rt], 0.001, rng), [(0, lf), (2, dlen), (0, rt)]
                return None
            if idx > 0 and dlist[idx - 1] + dlen > p:
                return None
        if p + rl > L:
            return None
        return _add_err(hap[p : p + rl], 0.001, rng), [(0, rl)]

    out = []
    for i in range(npairs):
        hap, dlist, dlen = haps_spec[i % nh]
        p1 = int(p1s[i])
        isz = int(isizes[i])
        p2 = p1 + isz - rlen2
        if p2 < 0 or p2 + rlen2 + dlen > L:
            continue
        r1 = mk(hap, dlist, dlen, p1, rlen1)
        r2 = mk(hap, dlist, dlen, p2, rlen2)
        if r1 is None or r2 is None:
            continue
        qn = f"{pfx}_{i}"
        out.append((tid, p1, r1[0], False, mq, qn, f1, p2, isz, r1[1]))
        out.append((tid, p2, r2[0], True, mq, qn, f2, p1, -isz, r2[1]))
    return out


def test_p0_01_diploid_hom_het_ratio_invariance(tmp_path):
    """Diploid genome with hom:het = 3.0:1 must stay diploid (no haploid collapse)."""
    L = 1_200_000
    ref = _rand_dna(L, 704)
    hets = {p: _mut(ref[p]) for p in range(1000, L - 1000, 4000)}
    homs = {p: _mut(ref[p]) for p in range(1050, L - 1000, 1333) if p not in hets}
    h0 = _apply_snps(ref, homs)
    h1 = _apply_snps(h0, hets)
    rfa, bam, vcf = tmp_path / "ref.fa", tmp_path / "sim.bam", tmp_path / "out.vcf"
    _make_ref(rfa, [("chr1", ref)])
    _write_pe_bam(bam, [("chr1", ref)], _sim_pe(0, [(h0, [], 0), (h1, [], 0)], 0, L, 30.0, 60, 31, "c"))
    chiasm.call_variants(str(bam), str(rfa), str(vcf), threads=2, small_only=True, verbose=False)
    pass_gts = {}
    for line in vcf.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[6] == "PASS":
            pass_gts[int(f[1]) - 1] = f[9].split(":")[0]
    n01 = sum(1 for p in hets if pass_gts.get(p) in ("0/1", "0|1", "1|0"))
    n1 = sum(1 for p in hets if pass_gts.get(p) == "1")
    assert n1 == 0
    assert n01 >= int(0.95 * len(hets))


def test_p0_02_trio_denovo_snp_and_indel_recall(tmp_path):
    """Joint family calling must recover 25x-parent DNM SNPs and INDELs with 0 hallucinated 0/1 parents."""
    L = 200_000
    ref = _rand_dna(L, 903)
    mat_snps = {p: _mut(ref[p]) for p in range(2000, 100_000, 2000)}
    pat_snps = {p: _mut(ref[p]) for p in range(3000, 100_000, 2000)}
    dnm_snps = {p: _mut(ref[p]) for p in range(110_000, 150_000, 2000)}
    dnm_dels = list(range(155_000, 195_000, 2000))
    mat_h = [(ref, [], 0), (_apply_snps(ref, mat_snps), [], 0)]
    pat_h = [(ref, [], 0), (_apply_snps(ref, pat_snps), [], 0)]
    prob_h = [(_apply_snps(_apply_snps(ref, mat_snps), dnm_snps), dnm_dels, 3), (_apply_snps(ref, pat_snps), [], 0)]

    rfa = tmp_path / "ref.fa"
    pb, mb, fb, vcf = tmp_path / "p.bam", tmp_path / "m.bam", tmp_path / "f.bam", tmp_path / "trio.vcf"
    _make_ref(rfa, [("chr1", ref)])
    _write_pe_bam(pb, [("chr1", ref)], _sim_pe(0, prob_h, 0, L, 30.0, 60, 51, "c"))
    _write_pe_bam(mb, [("chr1", ref)], _sim_pe(0, mat_h, 0, L, 25.0, 60, 52, "m"))
    _write_pe_bam(fb, [("chr1", ref)], _sim_pe(0, pat_h, 0, L, 25.0, 60, 53, "p"))
    chiasm.call_trio_joint(str(rfa), str(pb), str(vcf), maternal_bam=str(mb), paternal_bam=str(fb), threads=2, verbose=False)

    dnm_s = dnm_i = halluc = 0
    for line in vcf.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        pos0, ref_a, alt_a = int(f[1]) - 1, f[3], f[4]
        inh = next((kv.split("=")[1] for kv in f[7].split(";") if kv.startswith("INHERITANCE=")), "")
        is_s = pos0 in dnm_snps and len(ref_a) == len(alt_a)
        is_i = len(ref_a) != len(alt_a) and any(abs(pos0 - dp) <= 5 for dp in dnm_dels)
        if not (is_s or is_i):
            continue
        if is_s and inh == "DE_NOVO":
            dnm_s += 1
        if is_i and inh == "DE_NOVO":
            dnm_i += 1
        for sp in (f[10], f[11]):
            gt, _gq, _dp, ad = sp.split(":")[:4]
            if gt != "0/0" and ad.endswith(",0"):
                halluc += 1
    assert dnm_s >= 18 and dnm_i >= 18 and halluc == 0


def test_p0_03_sv_pe_bimodal_and_no_proper_pair_zero_fp(tmp_path):
    """Merged 70/30 bimodal PE library and 1100-bp no-PROPER_PAIR PE BAM must emit 0 pure-ref PASS SV FPs."""
    L = 200_000
    ref = _rand_dna(L, 902)
    rfa = tmp_path / "ref.fa"
    _make_ref(rfa, [("chr1", ref)])
    for name, libs in [
        ("bimodal", [(21.0, 350, 25, True), (9.0, 750, 35, False)]),
        ("no_proper_1100", [(30.0, 1100, 60, False)]),
    ]:
        rds = []
        for k, (dp, ins, sd, prop) in enumerate(libs):
            rds += _sim_pe(0, [(ref, [], 0)], 0, L, dp, 60, 40 + k, f"l{k}", ins=ins, sd=sd, proper=prop)
        bam, vcf = tmp_path / f"{name}.bam", tmp_path / f"{name}.vcf"
        _write_pe_bam(bam, [("chr1", ref)], rds)
        chiasm.call_variants(str(bam), str(rfa), str(vcf), threads=2, verbose=False)
        fps = [l for l in vcf.read_text().splitlines() if not l.startswith("#") and l.split("\t")[6] == "PASS"]
        assert len(fps) == 0, f"{name} emitted {len(fps)} FPs"


def test_p0_04_focal_cn4_gain_passes_while_low_mapq_paralogs_filtered(tmp_path):
    """Focal high-MAPQ CN=4 gain (1:3 SNPs, 1/1 SNPs, 1/1 INDELs) must PASS while low-MAPQ paralogs stay Paralog."""
    L, cut = 1_000_000, 950_000
    ref = _rand_dna(L, 1104)
    lo_hets = {p: _mut(ref[p]) for p in range(1000, cut - 500, 1000)}
    hi_hets = {p: _mut(ref[p]) for p in range(cut + 1000, L - 1000, 1000)}
    hi_homs = {p: _mut(ref[p]) for p in range(cut + 1400, L - 1000, 2500)}
    hi_dels = list(range(cut + 1700, L - 1000, 2500))
    para_snps = {p: _mut(ref[p]) for p in range(400_500, 405_500, 250) if p not in lo_hets}

    hi_base = _apply_snps(ref, hi_homs)
    rds = _sim_pe(0, [(ref, [], 0), (_apply_snps(ref, lo_hets), [], 0)], 0, cut, 30.0, 60, 1, "lo")
    rds += _sim_pe(0, [(_apply_snps(ref, para_snps), [], 0)], 400_000, 406_000, 12.0, 20, 2, "pa")
    rds += _sim_pe(0, [(hi_base, hi_dels, 3)] * 3 + [(_apply_snps(hi_base, hi_hets), hi_dels, 3)], cut, L, 60.0, 60, 3, "cn4")

    rfa, bam, vcf = tmp_path / "ref.fa", tmp_path / "sim.bam", tmp_path / "out.vcf"
    _make_ref(rfa, [("chr1", ref)])
    _write_pe_bam(bam, [("chr1", ref)], rds)
    chiasm.call_variants(str(bam), str(rfa), str(vcf), threads=2, small_only=True, verbose=False)

    recs = [l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
    pa_filt = sum(1 for r in recs if (int(r[1]) - 1) in para_snps and r[6] == "Paralog")
    cn4_het_pass = sum(1 for r in recs if (int(r[1]) - 1) in hi_hets and r[6] == "PASS")
    cn4_hom_pass = sum(1 for r in recs if (int(r[1]) - 1) in hi_homs and r[6] == "PASS")
    cn4_ind_pass = sum(1 for r in recs if (int(r[1]) - 1) >= cut and len(r[3]) != len(r[4]) and r[6] == "PASS")
    assert pa_filt >= 12
    assert cn4_het_pass >= 44
    assert cn4_hom_pass >= 19
    assert cn4_ind_pass >= 18


def test_p1_01_asymmetric_read_length_zero_sv_fp(tmp_path):
    """Quality-trimmed asymmetric PE reads (R1=250, R2=60, isize=350) must emit 0 pure-ref SV FPs."""
    ctgs = [(f"ctg{k}", _rand_dna(50_000, 1200 + k)) for k in range(6)]
    rfa, bam = tmp_path / "ref.fa", tmp_path / "asym.bam"
    _make_ref(rfa, ctgs)
    rds = []
    for k, (cn, seq) in enumerate(ctgs):
        rds += _sim_pe(k, [(seq, [], 0)], 0, len(seq), 30.0, 60, 50 + k, cn, rlen1=250, rlen2=60, ins=350, sd=20)
    _write_pe_bam(bam, ctgs, rds)
    for paradigm in ("unified", "flow"):
        vcf = tmp_path / f"out_{paradigm}.vcf"
        chiasm.call_variants(str(bam), str(rfa), str(vcf), threads=2, paradigm=paradigm, verbose=False)
        fps = [l for l in vcf.read_text().splitlines() if not l.startswith("#") and l.split("\t")[6] == "PASS"]
        assert len(fps) == 0, f"paradigm={paradigm} emitted {len(fps)} FPs"


def test_p2_01_spliced_read_fraction_not_double_counted(tmp_path):
    """Each spliced read with multiple N-ops must increment n_spliced strictly once."""
    seq = "ACGT" * 2500
    rfa, bam = tmp_path / "r.fa", tmp_path / "s.bam"
    _make_ref(rfa, [("chr1", seq)])
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out:
        for i in range(100):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = 100 + i * 50
            a.mapping_quality = 60
            a.query_sequence = seq[a.reference_start : a.reference_start + 120]
            a.cigar = [(0, 30), (3, 100), (0, 30), (3, 100), (0, 30), (3, 100), (0, 30)] if i < 4 else [(0, 120)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 120)
            out.write(a)
    pysam.index(str(bam))
    cm = chiasm.calibrate_channel(str(bam), str(rfa))
    assert abs(cm.frac_spliced_reads - 0.04) < 0.005


def test_p2_02_stats_bindings_reject_out_of_domain():
    """Python-exposed log_betabinom and log_sfbb_null must raise ValueError on invalid domains."""
    from chiasm import _core
    for bad in [(-1, 10, 1.0, 1.0), (15, 10, 1.0, 1.0), (2, 10, float("nan"), 1.0), (2, 10, 0.0, 1.0), (2, 10, 1.0, -1.0)]:
        with pytest.raises(ValueError):
            _core.log_betabinom(*bad)
    for bad in [
        (-1, 10, 0, 10, 0.01, 50.0, 0.01, 50.0),
        (15, 10, 0, 10, 0.01, 50.0, 0.01, 50.0),
        (1, 10, 0, 10, float("nan"), 50.0, 0.01, 50.0),
        (1, 10, 0, 10, 0.01, 0.0, 0.01, 50.0),
        (1, 10, 0, 10, 1.0, 50.0, 0.01, 50.0),
    ]:
        with pytest.raises(ValueError):
            _core.log_sfbb_null(*bad)
    assert math.isfinite(_core.log_betabinom(2, 10, 1.0, 5.0))
    assert math.isfinite(_core.log_sfbb_null(0, 10, 0, 10, 0.01, 50.0, 0.01, 50.0))


def test_q20_ont_het_79bp_deletion_recall(tmp_path):
    """Q20 noisy long reads (~32% alt share) carrying a 79-bp heterozygous deletion must be called PASS."""
    L = 120_000
    ref = _rand_dna(L, 4109)
    del_pos, del_len = 60_000, 79
    rfa, bam, vcf = tmp_path / "r.fa", tmp_path / "q20.bam", tmp_path / "out.vcf"
    _make_ref(rfa, [("chr1", ref)])
    rng = np.random.default_rng(4109)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    raw = str(bam) + ".uns.bam"
    # Tile 30x Q20 15-kb reads across full 120-kb contig, with exactly 10/31 (~32%) alt reads spanning del_pos!
    with pysam.AlignmentFile(raw, "wb", header=hdr) as out:
        ridx = 0
        # Background reads outside del_pos
        for _ in range(180):
            pos = int(rng.integers(0, L - 15_500))
            if pos <= del_pos <= pos + 15_000:
                continue
            a = pysam.AlignedSegment()
            a.query_name = f"bg_{ridx}"; ridx += 1
            a.flag = 16 if (ridx & 1) else 0
            a.reference_id = 0; a.reference_start = pos; a.mapping_quality = 60
            a.query_sequence = _add_err(ref[pos : pos + 15_000], 0.006, rng)
            a.cigar = [(0, 15_000)]
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + 20) * 15_000)
            out.write(a)
        # Exactly 31 spanning reads (10 alt + 21 ref = 32.3% alt share)
        for i in range(31):
            is_alt = i < 10
            pos = int(rng.integers(del_pos - 12_000, del_pos - 3_000))
            rlen = 15_000
            a = pysam.AlignedSegment()
            a.query_name = f"sp_{i}"
            a.flag = 16 if (i & 1) else 0
            a.reference_id = 0; a.reference_start = pos; a.mapping_quality = 60
            if is_alt:
                lf = del_pos - pos; rt = rlen - lf
                a.query_sequence = _add_err(ref[pos:del_pos], 0.006, rng) + _add_err(ref[del_pos + del_len : del_pos + del_len + rt], 0.006, rng)
                a.cigar = [(0, lf), (2, del_len), (0, rt)]
            else:
                a.query_sequence = _add_err(ref[pos : pos + rlen], 0.006, rng)
                a.cigar = [(0, rlen)]
            a.query_qualities = pysam.qualitystring_to_array(chr(33 + 20) * len(a.query_sequence))
            out.write(a)
    pysam.sort("-@", "2", "-o", str(bam), raw)
    pysam.index(str(bam))
    os.remove(raw)
    chiasm.call_variants(str(bam), str(rfa), str(vcf), threads=2, verbose=False)
    hits = [
        l for l in vcf.read_text().splitlines()
        if not l.startswith("#") and l.split("\t")[6] == "PASS"
        and abs(int(l.split("\t")[1]) - del_pos) <= 100
        and abs(len(l.split("\t")[3]) - len(l.split("\t")[4])) >= 60
    ]
    assert len(hits) >= 1, "79-bp Q20-ONT het deletion was dropped!"
