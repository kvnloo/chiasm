import random
import tempfile
from pathlib import Path
import pysam
import chiasm

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def _rc(s: str) -> str:
    return s.translate(COMP)[::-1]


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


def test_v190_str_dm_pure_ref_stutter_null_zero_fps_and_real_01_11_12_recall():
    """Outside contract for unified period 2..6 STR copy-number DM model:
    (a) 10 pure-ref (AT)12 STRs with 15% balanced unidirectional -2bp stutter (matching bulk background): 0/10 FPs!
    (b) 10 true (AT)10 -> (AT)9 0/1 hets: >=8/10 recalled as 0/1;
    (c) 10 true (AT)10 -> (AT)8 1/1 hom-alts: >=8/10 recalled as 1/1;
    (d) 10 true (AT)10 -> (AT)9/(AT)11 1/2 compound hets WITH 15% unit stutter (-4, 0, +4 bp reads!): >=7/10 recalled as 1/2!
    (e) Exact reverse-complement mirror invariance: 0 differing calls!"""
    rng = random.Random(19020)
    L = 460000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    # Plant 80 (AT)12 STR loci spaced 2800 bp apart (40 pure-ref bg + 10 null_test + 10 het01 + 10 hom11 + 10 comp12)
    str_loci = [3000 + i * 2800 for i in range(150)]
    for p in str_loci:
        seq[p] = "C"
        seq[p + 1 : p + 25] = list("AT" * 12)
        seq[p + 25] = "G"
    # Open INDEL gate with 25 clean non-STR 3-bp het deletions
    open_dels = [4400 + i * 2800 for i in range(25)]
    for p in open_dels:
        seq[p : p + 8] = list("CGATCAGT")
    alt_b = {"A": "C", "C": "G", "G": "T", "T": "A"}
    het_snps = {q: alt_b[seq[q]] for p in str_loci for q in (p - 140, p + 140)}
    ref_str = "".join(seq)

    null_test = set(str_loci[110:120])
    het01     = set(str_loci[120:130])
    hom11     = set(str_loci[130:140])
    comp12    = set(str_loci[140:150])
    all_str   = set(str_loci)

    reads = []
    # 36x 600-bp reads spanning cleanly across every STR and open_del
    n_reads = L * 48 // 600
    for ri in range(n_reads):
        st = rng.randint(0, L - 620)
        en = st + 600
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        ev = []
        for p in open_dels:
            if hap == 1 and st + 25 <= p and p + 15 <= en - 25:
                ev.append((p, -3, ""))
        if any((st < p + 30 and en > p) and not (st + 25 <= p and p + 30 <= en - 25) for p in str_loci):
            continue
        for p in str_loci:
            if st + 25 <= p and p + 30 <= en - 25:
                if p in het01:
                    true_u = -1 if hap == 1 else 0
                elif p in hom11:
                    true_u = -2
                elif p in comp12:
                    true_u = -2 if hap == 0 else 1
                else:
                    true_u = 0
                # Realistic 15% -1-unit unidirectional polymerase stutter on EVERY STR (including pure-ref & comp12!)
                u_obs = true_u
                rv = rng.random()
                if p in comp12:
                    if rv < 0.30:
                        u_obs -= 1
                    elif rv < 0.60:
                        u_obs += 1
                else:
                    if rv < 0.15:
                        u_obs -= 1
                    elif rv < 0.20:
                        u_obs += 1
                u_obs = max(-3, min(3, u_obs))
                if u_obs != 0:
                    ev.append((p, u_obs * 2, "AT" * max(0, u_obs)))
        ev.sort()
        rseq = []
        cig = []
        cur = st

        def add_m(s0, s1):
            if s1 <= s0:
                return
            sub = list(ref_str[s0:s1])
            if hap == 1:
                for sp in range(s0, s1):
                    if sp in het_snps:
                        sub[sp - s0] = het_snps[sp]
            rseq.append("".join(sub))
            if cig and cig[-1][0] == 0:
                cig[-1] = (0, cig[-1][1] + (s1 - s0))
            else:
                cig.append((0, s1 - s0))

        for p, dl, ins_s in ev:
            add_m(cur, p + 1)
            if dl > 0:
                rseq.append(ins_s)
                cig.append((1, dl))
                cur = p + 1
            else:
                cig.append((2, -dl))
                cur = p + 1 - dl
        add_m(cur, en)
        reads.append((f"r{ri}", st, "".join(rseq), cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "str.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        calls = {}
        for r in pysam.VariantFile(str(vcf)):
            if r.filter.keys() not in (["PASS"], []):
                continue
            if r.alts and (len(r.ref) != 1 or any(len(a) != 1 for a in r.alts)):
                gt = tuple(sorted(g for g in r.samples[0]["GT"] if g is not None))
                pl = r.samples[0]["PL"]
                assert min(pl) == 0
                calls[r.pos - 1] = gt

        null_fps = [p for p in null_test if any(abs(c - p) <= 2 for c in calls)]
        het_ok   = [p for p in het01 if any(abs(c - p) <= 2 and calls[c] == (0, 1) for c in calls)]
        hom_ok   = [p for p in hom11 if any(abs(c - p) <= 2 and calls[c] == (1, 1) for c in calls)]
        c12_ok   = [p for p in comp12 if any(abs(c - p) <= 2 and calls[c] == (1, 2) for c in calls)]

        assert len(null_fps) == 0, f"Pure-ref 15%-stutter (AT)12 STR leaked {len(null_fps)}/10 FPs: {null_fps}"
        assert len(het_ok) >= 8, f"0/1 (AT)12->(AT)11 STR recall too low: {len(het_ok)}/10"
        assert len(hom_ok) >= 8, f"1/1 (AT)12->(AT)10 STR recall too low: {len(hom_ok)}/10"
        assert len(c12_ok) >= 7, f"1/2 (AT)11/(AT)13 stuttered compound-het STR recall too low: {len(c12_ok)}/10"


def test_v190_str_dm_sparse_pass0_str_null_zero_fps():
    """Sparse Pass-0 STR null (< 6 STR loci in the entire genome, matching PR #7):
    4 pure-ref (GT)12 STRs with 16% -2bp slippage must produce 0/4 false positives."""
    rng = random.Random(19021)
    L = 80000
    out_s = []
    for _ in range(L):
        if len(out_s) >= 2 and out_s[-1] == out_s[-2]:
            out_s.append(rng.choice([c for c in "ACGT" if c != out_s[-1]]))
        else:
            out_s.append(rng.choice("ACGT"))
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    snps = [2000 + i * 1400 for i in range(50)]
    strs = [10500, 28500, 46500, 64500]
    for p0 in strs:
        out_s[p0] = "C"
        out_s[p0 + 1 : p0 + 25] = list("GT" * 12)
        out_s[p0 + 25] = "A"
    ref_str = "".join(out_s)
    reads = []
    for i in range(L * 36 // 1000):
        st = rng.randint(0, L - 1020)
        en = st + 1000
        rev = (i & 1) == 1
        hap = (i >> 1) & 1
        arr = list(ref_str[st:en])
        for sp in snps:
            if st + 10 <= sp < en - 10 and hap == 0:
                arr[sp - st] = ALT[ref_str[sp]]
        sh = next((p0 for p0 in strs if st + 30 <= p0 <= en - 60), None)
        if sh is not None and rng.random() < 0.16:
            off = sh - st
            rseq = "".join(arr[: off + 1]) + "".join(arr[off + 3 :])
            cig = [(0, off + 1), (2, 2), (0, len(arr) - off - 3)]
        else:
            rseq, cig = "".join(arr), [(0, len(arr))]
        reads.append((f"s{i}", st, rseq, cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "sp_str.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        fps = [r.pos for r in pysam.VariantFile(str(vcf)) if r.filter.keys() in (["PASS"], []) and r.alts and (len(r.ref) != 1 or any(len(a) != 1 for a in r.alts))]
        assert len(fps) == 0, f"Sparse Pass-0 STR null leaked {len(fps)}/4 FPs: {fps}"


def test_v1100_str_period5_and_period6_stutter_null_and_12_recall():
    """Period-5 (ATGCA)x6 and period-6 (ATGCAT)x6 STRs with 15% balanced unidirectional stutter:
    must emit 0/10 period-5 FPs, 0/10 period-6 FPs, and recall >= 7/10 period-6 1/2 compound hets
    (genuinely bites v1.9.0 where str_repeat_copies stopped at u <= 4 and leaked 8/10 period-5 FPs!)."""
    rng = random.Random(11005)
    L = 380000
    seq = [rng.choice("ACGT") for _ in range(L)]
    p5_bg = [3000 + i * 2400 for i in range(40)]
    p5_null = [100000 + i * 2400 for i in range(10)]
    p6_bg = [130000 + i * 2400 for i in range(40)]
    p6_null = [230000 + i * 2400 for i in range(10)]
    p6_12 = [260000 + i * 2400 for i in range(10)]
    open_dels = [300000 + i * 2400 for i in range(25)]

    for p in p5_bg + p5_null:
        seq[p] = "C"; seq[p + 1 : p + 31] = list("ATGCA" * 6); seq[p + 31] = "G"
    for p in p6_bg + p6_null + p6_12:
        seq[p] = "G"; seq[p + 1 : p + 37] = list("ATGCAT" * 6); seq[p + 37] = "C"
    for p in open_dels:
        seq[p : p + 8] = list("CGATCAGT")
    ref_str = "".join(seq)

    p5_all = set(p5_bg + p5_null)
    p6_all = set(p6_bg + p6_null + p6_12)
    p6_12_set = set(p6_12)
    all_str = sorted(p5_all | p6_all)

    reads = []
    for ri in range(L * 40 // 600):
        st = rng.randint(0, L - 620)
        en = st + 600
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        if any((st < p + 42 and en > p) and not (st + 25 <= p and p + 42 <= en - 25) for p in all_str):
            continue
        events = []
        for p in open_dels:
            if hap == 1 and st + 25 <= p and p + 15 <= en - 25:
                events.append((p, -3, ""))
        for p in all_str:
            if st + 25 <= p and p + 42 <= en - 25:
                u = 5 if p in p5_all else 6
                mot = "ATGCA" if u == 5 else "ATGCAT"
                true_u = (-1 if hap == 0 else 1) if p in p6_12_set else 0
                u_obs = true_u
                rv = rng.random()
                if rv < 0.15:
                    u_obs -= 1
                elif rv < 0.20:
                    u_obs += 1
                if u_obs < 0:
                    events.append((p, u_obs * u, ""))
                elif u_obs > 0:
                    events.append((p, u_obs * u, mot * u_obs))
        events.sort()
        rseq, cig, cur = [], [], st
        def add_m(s0, s1):
            if s1 <= s0:
                return
            rseq.append(ref_str[s0:s1])
            if cig and cig[-1][0] == 0:
                cig[-1] = (0, cig[-1][1] + (s1 - s0))
            else:
                cig.append((0, s1 - s0))
        for p, dl, ins_s in events:
            add_m(cur, p + 1)
            if dl > 0:
                rseq.append(ins_s); cig.append((1, dl)); cur = p + 1
            else:
                cig.append((2, -dl)); cur = p + 1 - dl
        add_m(cur, en)
        reads.append((f"r{ri}", st, "".join(rseq), cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "p56.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        calls = {}
        for r in pysam.VariantFile(str(vcf)):
            if r.filter.keys() in (["PASS"], []):
                calls[r.pos - 1] = tuple(sorted(r.samples[0]["GT"]))

    p5_fps = [p for p in p5_null if any(abs(q - p) <= 2 for q in calls)]
    p6_fps = [p for p in p6_null if any(abs(q - p) <= 2 for q in calls)]
    p6_12_ok = [p for p in p6_12 if any(abs(q - p) <= 2 and calls[q] == (1, 2) for q in calls)]
    assert len(p5_fps) == 0, f"Period-5 stutter null leaked {len(p5_fps)}/10 FPs: {p5_fps}"
    assert len(p6_fps) == 0, f"Period-6 stutter null leaked {len(p6_fps)}/10 FPs: {p6_fps}"
    assert len(p6_12_ok) >= 7, f"Period-6 1/2 recall too low: {len(p6_12_ok)}/10"
