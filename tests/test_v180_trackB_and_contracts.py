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


def test_v180_negbin_single_copy_ignores_300x_collapsed_repeats():
    """90% 35x diploid + 10% 300x collapsed repeats must keep IQR phi_depth <= 0.15
    and calibrate k_het_emp / k_hom_emp from real 1x sites rather than collapsing to 12
    (v1.7.0 dd152be2) or starving to 45/35 fallbacks (0.5x mean bug)."""
    rng = random.Random(18021)
    L = 400000
    bases = "ACGT"
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    seq = [rng.choice(bases) for _ in range(L)]
    ref_str = "".join(seq)

    # Plant clean 1x diploid het & hom-alt SNPs across the 90% single-copy region [0..360kb)
    het_snps = {p: alt_of[seq[p]] for p in range(2000, 355000, 1800)}
    hom_snps = {p: alt_of[seq[p]] for p in range(2900, 355000, 1800)}
    # Plant noisy collapsed-paralog SNPs inside the 10% 300x repeat region [360kb..400kb)
    rep_beg = 360000
    rep_paralog = {p: alt_of[seq[p]] for p in range(rep_beg + 500, L - 500, 400)}

    reads = []
    # 35x reads across [0..360kb)
    n_1x = 360000 * 35 // 150
    for i in range(n_1x):
        st = rng.randint(0, 360000 - 151)
        en = st + 150
        hap = i & 1
        rev = ((i >> 1) & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if p in hom_snps:
                arr[p - st] = hom_snps[p]
            elif p in het_snps and hap == 1:
                arr[p - st] = het_snps[p]
        reads.append((f"d{i}", st, "".join(arr), [(0, 150)], rev))

    # 300x collapsed-repeat reads across [360kb..400kb) with skewed 20%/80% paralog mixtures
    n_rep = (L - rep_beg) * 300 // 150
    for i in range(n_rep):
        st = rng.randint(rep_beg, L - 151)
        en = st + 150
        rev = (i & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if p in rep_paralog and (i % 5) != 0:  # 80% alt paralog -> wrecks unfiltered hom_kn!
                arr[p - st] = rep_paralog[p]
        reads.append((f"r{i}", st, "".join(arr), [(0, 150)], rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "rep300x.bam"
        _write_bam(bam, L, reads)
        cm = chiasm._core.calibrate_channel(str(bam), str(fa), "", 4)
        assert cm.phi_depth <= 0.15, f"Repeat-inflated phi_depth={cm.phi_depth:.4f} (expected <= 0.15)"
        assert cm.k_het_emp >= 120.0, f"k_het_emp={cm.k_het_emp:.1f} collapsed or fell back to 45.0"
        assert cm.k_hom_emp >= 80.0, f"k_hom_emp={cm.k_hom_emp:.1f} collapsed to 12.0 or fell back to 35.0"


def test_v180_lowdepth_ad14_25bp_indel_called_het_not_homalt():
    """At 5x depth (tot_span=5 < 6), a 25-bp heterozygous deletion covered by 1 REF + 4 ALT reads
    is mis-genotyped 1/1 on v1.7.0 (30/30 wrong due to tot_span<6 + geom_trunc e_hom inflation)
    and correctly genotyped 0/1 on v1.8.0 (>=25/30 right, <=2 mis-genotyped 1/1)."""
    rng = random.Random(18001)
    L = 300000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    open_dels = [5000 + i * 2500 for i in range(25)]
    low_dels = [100000 + i * 4500 for i in range(30)]
    for p in open_dels:
        seq[p : p + 8] = list("CGATCAGT")
    for p in low_dels:
        seq[p : p + 32] = list("CGATCAGTACGTAGCTGACTAGCTGATCGATC")
    ref_str = "".join(seq)

    reads = []
    for i in range(L * 5 // 150):
        st = rng.randint(0, L - 151)
        en = st + 150
        if any(p - 25 <= en and st <= p + 35 for p in low_dels + open_dels):
            continue
        reads.append((f"bg{i}", st, ref_str[st:en], [(0, 150)], (i & 1) == 1))

    for oi, p in enumerate(open_dels):
        for k in range(12):
            st = p - 65 + (k % 10)
            en = st + 150
            if k < 6:
                rseq = ref_str[st : p + 1] + ref_str[p + 4 : en + 3]
                cig = [(0, p + 1 - st), (2, 3), (0, en + 3 - (p + 4))]
            else:
                rseq, cig = ref_str[st:en], [(0, 150)]
            reads.append((f"op{oi}_{k}", st, rseq, cig, (k & 1) == 1))

    for li, p in enumerate(low_dels):
        for k in range(4):
            st = p - 55 + k * 4
            en = st + 150
            rseq = ref_str[st : p + 1] + ref_str[p + 26 : en + 25]
            cig = [(0, p + 1 - st), (2, 25), (0, en + 25 - (p + 26))]
            reads.append((f"ld{li}_a{k}", st, rseq, cig, (k & 1) == 1))
        st = p - 65
        reads.append((f"ld{li}_r0", st, ref_str[st : st + 150], [(0, 150)], False))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "low.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        n_het = 0
        n_hom = 0
        for rec in pysam.VariantFile(str(vcf)):
            if rec.filter.keys() not in (["PASS"], []):
                continue
            if any(abs((rec.pos - 1) - lp) <= 2 for lp in low_dels):
                gt = tuple(sorted(g for g in rec.samples[0]["GT"] if g is not None))
                pl = rec.samples[0]["PL"]
                assert min(pl) == 0
                if gt == (0, 1):
                    assert pl[1] == 0
                    n_het += 1
                elif gt == (1, 1):
                    n_hom += 1
        assert n_het >= 25, f"Expected >=25/30 low-depth AD=(1,4) 25-bp indels called 0/1, got {n_het} (hom={n_hom})"
        assert n_hom <= 2, f"Expected <=2 low-depth AD=(1,4) 25-bp indels mis-genotyped 1/1, got {n_hom}"


def test_v180_lowdepth_strand_prior_blocks_6x_strand_traps():
    """At 6x depth with 80 real het SNPs opening the gate, 20 single-strand 4-read traps
    (4+ / 0- alt) must produce 0/20 false positives and satisfy exact PL[GT]==0."""
    rng = random.Random(18002)
    L = 300000
    bases = "ACGT"
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    seq = [rng.choice(bases) for _ in range(L)]
    hets = [5000 + i * 2500 for i in range(80)]
    traps = [220000 + i * 3000 for i in range(20)]
    ref_str = "".join(seq)
    reads = []
    for i in range(L * 6 // 150):
        st = rng.randint(0, L - 151)
        en = st + 150
        if any(p - 5 <= en and st <= p + 5 for p in traps):
            continue
        hap = i & 1
        arr = list(ref_str[st:en])
        for hp in hets:
            if hap == 1 and st + 10 <= hp < en - 10:
                arr[hp - st] = alt_of[seq[hp]]
        reads.append((f"bg{i}", st, "".join(arr), [(0, 150)], ((i >> 1) & 1) == 1))
    for ti, tp in enumerate(traps):
        for k in range(6):
            st = tp - 70 + k * 3
            arr = list(ref_str[st : st + 150])
            rev = k >= 4
            if not rev:
                arr[tp - st] = alt_of[seq[tp]]
            reads.append((f"tr{ti}_{k}", st, "".join(arr), [(0, 150)], rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "s6x.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        hets_called = 0
        trap_fps = 0
        for rec in pysam.VariantFile(str(vcf)):
            if rec.filter.keys() not in (["PASS"], []):
                continue
            gt = tuple(sorted(g for g in rec.samples[0]["GT"] if g is not None))
            pl = rec.samples[0]["PL"]
            if len(gt) == 2 and len(pl) == 3:
                gi = 0 if gt == (0, 0) else (1 if gt == (0, 1) else 2)
                assert pl[gi] == 0, f"PL[{gi}] != 0 at {rec.pos}: GT={gt}, PL={pl}"
            if any(abs((rec.pos - 1) - hp) <= 1 for hp in hets):
                hets_called += 1
            if any(abs((rec.pos - 1) - tp) <= 1 for tp in traps):
                trap_fps += 1
        assert hets_called >= 30, f"Expected >=30/80 real 6x hets recalled, got {hets_called}"
        assert trap_fps == 0, f"6x single-strand traps leaked {trap_fps}/20 FPs!"
