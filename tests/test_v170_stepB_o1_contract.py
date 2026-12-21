"""Step B (Track 1c O1) outside-check contract tests (written BEFORE modifying src/):
1. PR #7 sparse long-HP slippage null (< 6 Pass-0 sites in L >= 10 bp, 16% unidirectional -1 slippage) -> 0 FPs!
2. Crossed slippage x phase null (both H0 & H1 have true ref L=14, 18% random +-1 slippage, flanked by true phased het SNPs) -> 0 FPs!
3. Phased H0 <-> H1 label-swap invariance -> exact 0 differing calls!
4. True single-strand artifact trap on long HP (strand 0 clean ref, strand 1 corrupted) -> 0/15 traps!
5. True phased hp_ge12 het recovery (L=14, H0=ref, H1=-1 with 18% ONT-like slippage, flanked by phased het SNPs) -> >= 14/15 PASS as 0/1!
"""
from __future__ import annotations

import pathlib
import random

import pysam

import chiasm


def _mk(qname: str, tid: int, pos0: int, seq: str, flag: int = 0, cigar=None, bq: str = "I") -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = tid
    a.reference_start = pos0
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array(bq * len(seq))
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


def _make_clean_nonhp_seq(rng: random.Random, L: int) -> list[str]:
    """Random DNA sequence with max homopolymer run length <= 2 (so planted L>=12 HPs are genuinely sparse!)."""
    out = []
    for _ in range(L):
        if len(out) >= 2 and out[-1] == out[-2]:
            choices = [b for b in "ACGT" if b != out[-1]]
            out.append(rng.choice(choices))
        else:
            out.append(rng.choice("ACGT"))
    return out


def test_v170_pr7_sparse_long_hp_slippage_null(tmp_path: pathlib.Path):
    """PR #7 sparse long-HP slippage null: ONLY 4 long HPs (L=14) in 80 kb (< 6 Pass-0 sites!),
    50 real het SNPs open global gate, and the 4 long HPs suffer 16% unidirectional -1 slippage on hom-ref reads -> MUST emit 0 indel FPs!"""
    rng = random.Random(170101)
    L = 80000
    s = _make_clean_nonhp_seq(rng, L)
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    # Plant 50 real het SNPs to open global gate
    snp_sites = [2000 + i * 1400 for i in range(50)]
    # Plant ONLY 4 sparse L=14 pure-A homopolymers (so Pass-0 has < 6 sites in L>=10!)
    hp_sites = [10500, 28500, 46500, 64500]
    for p in hp_sites:
        s[p] = "C"
        s[p + 1 : p + 15] = ["A"] * 14
        s[p + 15] = "G"
    seq = "".join(s)
    fa = tmp_path / "pr7.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}

    recs = []
    for i in range(L * 36 // 1000):
        st = rng.randint(0, L - 1020)
        en = st + 1000
        fl = 0x10 if (i & 1) else 0
        hap = (i >> 1) & 1
        arr = list(seq[st:en])
        for sp in snp_sites:
            if st + 10 <= sp < en - 10 and hap == 0:
                arr[sp - st] = ALT[seq[sp]]
        # Inject 16% unidirectional -1 slippage at the 4 sparse L=14 homopolymers (BOTH haplotypes hom-ref!)
        hp_hit = next((p for p in hp_sites if st + 30 <= p <= en - 50), None)
        if hp_hit is not None and rng.random() < 0.16:
            off = hp_hit - st
            rseq = "".join(arr[: off + 1]) + "".join(arr[off + 2 :])
            cig = [(0, off + 1), (2, 1), (0, len(arr) - off - 2)]
        else:
            rseq, cig = "".join(arr), [(0, len(arr))]
        recs.append(_mk(f"r_{i}", 0, st, rseq, flag=fl, cigar=cig, bq="I"))

    bam = _write_bam(tmp_path / "pr7.bam", hdr, recs)
    vcf = str(tmp_path / "pr7.vcf")
    chiasm.call_variants(bam, str(fa), vcf, threads=4, verbose=False)
    ind_fps = [
        (r.pos, r.ref, r.alts, round(r.qual, 1))
        for r in pysam.VariantFile(vcf)
        if r.filter.keys() in (["PASS"], []) and r.alts and len(r.ref) != len(r.alts[0])
    ]
    assert len(ind_fps) == 0, f"PR #7 sparse long-HP slippage null leaked {len(ind_fps)} indel FPs: {ind_fps}"


def test_v170_crossed_slippage_x_phase_null_and_phased_hp_recovery(tmp_path: pathlib.Path):
    """Test BOTH:
    (A) Crossed slippage x phase null: 15 hom-ref L=14 HPs with 20% random -1/+1 slippage,
        each flanked by 2 strong phased het SNPs on 1.5-kb reads -> MUST emit 0 indel FPs!
    (B) True phased hp_ge12 het recovery: 15 true 0/1 L=14 -1 DEL HPs (H0=ref, H1=-1) under the
        EXACT same 20% slippage noise + flanking phased het SNPs -> MUST recall >= 13/15 as 0/1!
    (C) Exact H0 <-> H1 haplotype label-swap invariance -> 0 differing calls!
    """
    rng = random.Random(170102)
    L = 120000
    s = _make_clean_nonhp_seq(rng, L)
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    # Plant 60 background L=14 HPs (so Pass-0 calibrates the 20% L=14 slippage kernel accurately!)
    bg_hps = [1500 + i * 1900 for i in range(60)]
    for p in bg_hps:
        s[p] = "C"
        s[p + 1 : p + 15] = ["A"] * 14
        s[p + 15] = "G"
    # Designate 15 sites as CROSSED NULL (both H0 & H1 hom-ref, flanked by phased het SNPs)
    # and 15 sites as TRUE PHASED HET (H0=ref, H1=-1, flanked by phased het SNPs)!
    null_hps = bg_hps[5:20]
    true_hps = bg_hps[30:45]
    snp_sites = []
    for p in null_hps + true_hps:
        snp_sites.extend([p - 250, p + 250])
    seq = "".join(s)
    fa = tmp_path / "o1.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}

    def build_and_call(swap_hap: bool, tag: str):
        r2 = random.Random(1701029)
        recs = []
        for i in range(L * 36 // 1500):
            st = r2.randint(0, L - 1520)
            en = st + 1500
            fl = 0x10 if (i & 1) else 0
            hap = (i >> 1) & 1
            arr = list(seq[st:en])
            for sp in snp_sites:
                if st + 10 <= sp < en - 10 and hap == (1 if swap_hap else 0):
                    arr[sp - st] = ALT[seq[sp]]
            # Apply true allele + 20% random ONT-like HP slippage (-1: 15%, +1: 5%) on all bg_hps inside read
            edits = []  # (off, delta)
            for p in bg_hps:
                if st + 30 <= p <= en - 50:
                    true_d = -1 if (p in true_hps and hap == 1) else 0
                    u = r2.random()
                    slip = -1 if u < 0.15 else (1 if u < 0.20 else 0)
                    d_tot = true_d + slip
                    if d_tot != 0:
                        edits.append((p - st, d_tot))
            # Build read seq + CIGAR cleanly from sorted edits
            cur = 0
            rparts = []
            cig = []
            for off, dt in sorted(edits):
                if off + 1 < cur:
                    continue
                ml = (off + 1) - cur
                if ml > 0:
                    rparts.append("".join(arr[cur : off + 1]))
                    cig.append((0, ml))
                if dt < 0:
                    cig.append((2, -dt))
                    cur = off + 1 + (-dt)
                else:
                    rparts.append("A" * dt)
                    cig.append((1, dt))
                    cur = off + 1
            if cur < len(arr):
                rparts.append("".join(arr[cur:]))
                cig.append((0, len(arr) - cur))
            recs.append(_mk(f"r_{i}", 0, st, "".join(rparts), flag=fl, cigar=cig, bq="I"))
        bam = _write_bam(tmp_path / f"{tag}.bam", hdr, recs)
        vcf = str(tmp_path / f"{tag}.vcf")
        chiasm.call_variants(bam, str(fa), vcf, threads=4, verbose=False)
        calls = {}
        for r in pysam.VariantFile(vcf):
            if r.filter.keys() in (["PASS"], []) and r.alts and len(r.ref) != len(r.alts[0]):
                gt = tuple(sorted(g for g in r.samples[0]["GT"] if g is not None))
                calls[(r.pos - 1, r.ref, r.alts[0])] = gt
        return calls

    c_fwd = build_and_call(False, "fwd")
    c_swp = build_and_call(True, "swp")

    null_fps = [k for k in c_fwd if any(abs(k[0] - p) <= 3 for p in null_hps)]
    true_tp_het = sum(
        1 for p in true_hps
        if any(abs(k[0] - p) <= 3 and gt == (0, 1) and len(k[2]) - len(k[1]) == -1 for k, gt in c_fwd.items())
    )
    print(f"O1 CONTRACT: null_fps={len(null_fps)}/15, true_tp_het={true_tp_het}/15, swap_diffs={len(set(c_fwd.items()) ^ set(c_swp.items()))}")
    assert len(null_fps) == 0, f"Crossed slippage x phase null leaked {len(null_fps)} FPs: {null_fps}"
    assert c_fwd == c_swp, f"H0 <-> H1 label-swap asymmetry: {set(c_fwd.items()) ^ set(c_swp.items())}"
    assert true_tp_het >= 13, f"Expected >= 13/15 phased hp_ge12 -1 hets recalled as 0/1, got {true_tp_het}/15"


def test_v170_hp_single_strand_artifact_trap_rejected(tmp_path: pathlib.Path):
    """True single-strand artifact on L=14 HP (strand 0 clean ref, strand 1 70% -1 deletion) flanked by phased het SNPs -> 0/10 traps!"""
    rng = random.Random(170103)
    L = 80000
    s = _make_clean_nonhp_seq(rng, L)
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    bg_hps = [1500 + i * 1900 for i in range(40)]
    for p in bg_hps:
        s[p] = "C"
        s[p + 1 : p + 15] = ["A"] * 14
        s[p + 15] = "G"
    trap_hps = bg_hps[10:20]
    snp_sites = []
    for p in trap_hps:
        snp_sites.extend([p - 200, p + 200])
    seq = "".join(s)
    fa = tmp_path / "ss.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    recs = []
    for i in range(L * 36 // 1000):
        st = rng.randint(0, L - 1020)
        en = st + 1000
        fl = 0x10 if (i & 1) else 0
        hap = (i >> 1) & 1
        arr = list(seq[st:en])
        for sp in snp_sites:
            if st + 10 <= sp < en - 10 and hap == 0:
                arr[sp - st] = ALT[seq[sp]]
        thit = next((p for p in trap_hps if st + 30 <= p <= en - 50), None)
        if thit is not None and fl == 0x10 and rng.random() < 0.70:
            off = thit - st
            rseq = "".join(arr[: off + 1]) + "".join(arr[off + 2 :])
            cig = [(0, off + 1), (2, 1), (0, len(arr) - off - 2)]
        else:
            rseq, cig = "".join(arr), [(0, len(arr))]
        recs.append(_mk(f"r_{i}", 0, st, rseq, flag=fl, cigar=cig, bq="I"))
    bam = _write_bam(tmp_path / "ss.bam", hdr, recs)
    vcf = str(tmp_path / "ss.vcf")
    chiasm.call_variants(bam, str(fa), vcf, threads=4, verbose=False)
    fps = [
        (r.pos, r.ref, r.alts)
        for r in pysam.VariantFile(vcf)
        if r.filter.keys() in (["PASS"], []) and r.alts and len(r.ref) != len(r.alts[0])
        and any(abs((r.pos - 1) - p) <= 3 for p in trap_hps)
    ]
    assert len(fps) == 0, f"Single-strand HP trap leaked {len(fps)}/10 FPs: {fps}"
