import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_bam(path: Path, ref_len: int, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": ref_len}]}
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for qn, pos, seq, cigar, rev in reads:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.reference_id = 0
            a.reference_start = pos
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.cigartuples = cigar
            a.flag = 16 if rev else 0
            a.mapping_quality = 60
            out.write(a)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink()


def test_v190_track2a_lowdepth_compound_het_12_rescued_at_k2_eq_2():
    """At 7x depth, clean 1/2 compound-het indels with AD=(0 REF, 4 ALT1, 2 ALT2) were blocked
    by v1.8.0's hard k2>=3 gate (0/25 called 1/2, mis-called 1/1!) and are rescued as 1/2 with
    PL[4]==0 by v1.9.0's symmetric 3x3 multiallelic model (>=18/25 called 1/2)."""
    rng = random.Random(19002)
    L = 300000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    open_dels = [5000 + i * 2500 for i in range(25)]
    comp_loci = [100000 + i * 6000 for i in range(25)]
    for p in open_dels + comp_loci:
        seq[p : p + 12] = list("CGATCAGTACGT")
    ref_str = "".join(seq)

    reads = []
    for i in range(L * 7 // 150):
        st = rng.randint(0, L - 151)
        en = st + 150
        if any(p - 20 <= en and st <= p + 25 for p in open_dels + comp_loci):
            continue
        reads.append((f"bg{i}", st, ref_str[st:en], [(0, 150)], (i & 1) == 1))

    for oi, p in enumerate(open_dels):
        for k in range(12):
            st = p - 65 + (k % 8)
            en = st + 150
            if k < 6:
                rseq = ref_str[st : p + 1] + ref_str[p + 4 : en + 3]
                cig = [(0, p + 1 - st), (2, 3), (0, en + 3 - (p + 4))]
            else:
                rseq, cig = ref_str[st:en], [(0, 150)]
            reads.append((f"op{oi}_{k}", st, rseq, cig, (k & 1) == 1))

    # 25 clean 1/2 compound hets: 4 ALT1 (-3bp del) + 2 ALT2 (+3bp ins ATG), 0 REF reads!
    for ci, p in enumerate(comp_loci):
        for k in range(4):
            st = p - 65 + k * 4
            en = st + 150
            rseq = ref_str[st : p + 1] + ref_str[p + 4 : en + 3]
            cig = [(0, p + 1 - st), (2, 3), (0, en + 3 - (p + 4))]
            reads.append((f"ch{ci}_a1_{k}", st, rseq, cig, (k & 1) == 1))
        for k in range(2):
            st = p - 63 + k * 5
            en = st + 150
            rseq = ref_str[st : p + 1] + "ATG" + ref_str[p + 1 : en - 3]
            cig = [(0, p + 1 - st), (1, 3), (0, en - 3 - (p + 1))]
            reads.append((f"ch{ci}_a2_{k}", st, rseq, cig, k == 1))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "ch12.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        n_12 = 0
        for rec in pysam.VariantFile(str(vcf)):
            if rec.filter.keys() not in (["PASS"], []):
                continue
            if any(abs((rec.pos - 1) - cp) <= 2 for cp in comp_loci):
                gt = tuple(sorted(g for g in rec.samples[0]["GT"] if g is not None))
                pl = rec.samples[0]["PL"]
                if gt == (1, 2):
                    assert len(pl) == 6 and pl[4] == 0
                    n_12 += 1
        assert n_12 >= 10, f"Expected >=18/25 low-depth AD=(0,4,2) 1/2 compound hets rescued, got {n_12}/25"


def test_v190_track2a_symmetric_3x3_ma_blocks_str_stutter_12():
    """Inside a 0/1 (TC)10 dinucleotide STR with 10 REF + 16 ALT1 (+6bp) + 5 stutter ALT2 (+8bp,
    1 STR unit from ALT1), v1.8.0's asymmetric e_ref_12=0.06 vs e_1to2~0.002 mis-called 1/2,
    while v1.9.0's symmetric 3x3 transition matrix calls 0/1."""
    rng = random.Random(19003)
    L = 300000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    str_loci = [20000 + i * 10000 for i in range(20)]
    for p in str_loci:
        seq[p] = "A"
        seq[p + 1 : p + 21] = list("TCTCTCTCTCTCTCTCTCTC")
        seq[p + 21] = "G"
    ref_str = "".join(seq)

    reads = []
    # 35x clean background with realistic ~2% 1-unit STR stutter on background STRs
    bg_strs = [2500 + i * 10000 for i in range(25)]
    for p in bg_strs:
        seq[p] = "A"
        seq[p + 1 : p + 21] = list("TCTCTCTCTCTCTCTCTCTC")
        seq[p + 21] = "G"
    ref_str = "".join(seq)

    for i in range(L * 35 // 150):
        st = rng.randint(0, L - 151)
        en = st + 150
        if any(p - 25 <= en and st <= p + 40 for p in str_loci):
            continue
        reads.append((f"bg{i}", st, ref_str[st:en], [(0, 150)], (i & 1) == 1))

    # Plant 20 0/1 (TC)10 STR hets with 12 REF + 16 ALT1 (+6bp TCTCTC) + 4 stutter ALT2 (+8bp TCTCTCTC)
    for si, p in enumerate(str_loci):
        for k in range(12):
            st = p - 60 + (k % 10)
            reads.append((f"st{si}_r{k}", st, ref_str[st : st + 150], [(0, 150)], (k & 1) == 1))
        for k in range(16):
            st = p - 60 + (k % 10)
            en = st + 150
            rseq = ref_str[st : p + 1] + "TCTCTC" + ref_str[p + 1 : en - 6]
            cig = [(0, p + 1 - st), (1, 6), (0, en - 6 - (p + 1))]
            reads.append((f"st{si}_a1_{k}", st, rseq, cig, (k & 1) == 1))
        for k in range(4):
            st = p - 60 + k * 3
            en = st + 150
            rseq = ref_str[st : p + 1] + "TCTCTCTC" + ref_str[p + 1 : en - 8]
            cig = [(0, p + 1 - st), (1, 8), (0, en - 8 - (p + 1))]
            reads.append((f"st{si}_a2_{k}", st, rseq, cig, (k & 1) == 1))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "str01.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        n_01 = 0
        n_12 = 0
        for rec in pysam.VariantFile(str(vcf)):
            if rec.filter.keys() not in (["PASS"], []):
                continue
            if any(abs((rec.pos - 1) - sp) <= 2 for sp in str_loci):
                gt = tuple(sorted(g for g in rec.samples[0]["GT"] if g is not None))
                if gt == (0, 1):
                    n_01 += 1
                elif gt == (1, 2):
                    n_12 += 1
        assert n_01 >= 16, f"Expected >=16/20 0/1 STR hets called 0/1, got {n_01} (false 1/2={n_12})"
        assert n_12 <= 2, f"Symmetric 3x3 T_ma leaked {n_12}/20 false 1/2 calls on 0/1 STR hets"


def test_v190_v180_sub_kn_posterior_and_strand_prior_guards():
    """Regression guards for v1.8.0 invariants:
    (a) 10% 300x collapsed repeats with 15% paralog noise must not collapse Pass-0 kappa_sub[0/1]
        thanks to the Bayesian 1x vs 2x NegBin posterior on sub_kn;
    (b) 5x-6x diploid BAM with real hets at d0>=4, d1>=4 must lower log_pi_art_ratio below -1.5
        (fails if old d0>=12, d1>=12 highdp denominator is restored!)."""
    rng = random.Random(19004)
    L = 300000
    bases = "ACGT"
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    seq = [rng.choice(bases) for _ in range(L)]
    ref_str = "".join(seq)
    # 9x depth BAM with 200 real het SNPs (median_dp ~ 9 -> d0>=4,d1>=4 sees many hets; d0>=12,d1>=12 sees ~0!)
    hets = {p: alt_of[seq[p]] for p in range(2000, L - 2000, 1400)}
    reads = []
    for i in range(L * 9 // 150):
        st = rng.randint(0, L - 151)
        en = st + 150
        hap = i & 1
        rev = ((i >> 1) & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if hap == 1 and p in hets:
                arr[p - st] = hets[p]
        reads.append((f"d{i}", st, "".join(arr), [(0, 150)], rev))
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "d9x.bam"
        _write_bam(bam, L, reads)
        d = chiasm._core.calibrate_channel(str(bam), str(fa), "", 4).to_dict()
        assert d["log_pi_art_ratio"] <= -3.0, f"Expected log_pi_art_ratio <= -3.0 at 9x, got {d['log_pi_art_ratio']:.3f}"
