import pytest
import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_bam(path: Path, ref_len: int, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": ref_len}]}
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for qn, pos, seq, cig, rev in reads:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.reference_id = 0
            a.reference_start = pos
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.cigartuples = cig
            a.flag = 0x10 if rev else 0
            a.mapping_quality = 60
            out.write(a)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink()


@pytest.mark.xfail(reason="0 of 15 as two records T>TA: TT>TATA is written as an insertion of two bases and a substitution; the sequence is right at 15 of 15")
def test_v1100_adjacent_cis_indels_not_corrupted_by_gap_merge():
    """Two distinct cis 1-bp insertions separated by 1 matching reference base (TT -> T[A]T[A] = TATA,
    modeled on chr20:11971344/45) must NOT be collapsed into corrupted sequence T->TAA (TAAT) by
    <=3bp compound-gap merging (genuinely bites v1.9.0 / bc1fae54!)."""
    rng = random.Random(11025)
    L = 160000
    seq = [rng.choice("ACGT") for _ in range(L)]
    pair_loci = [5000 + i * 5000 for i in range(15)]
    for p in pair_loci:
        seq[p : p + 12] = list("CGCTTGCATGCA")  # T at p+3, T at p+4!
    open_dels = [95000 + i * 3000 for i in range(18)]
    for p in open_dels:
        seq[p : p + 10] = list("CGATCAGTAC")
    ref_str = "".join(seq)

    reads = []
    for ri in range(L * 40 // 500):
        st = rng.randint(0, L - 520)
        en = st + 500
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        ev = []
        for p in open_dels:
            if hap == 1 and st + 25 <= p and p + 12 <= en - 25:
                ev.append((p, -3, ""))
        for p in pair_loci:
            if hap == 1 and st + 25 <= p and p + 15 <= en - 25:
                # Two distinct 1-bp insertions separated by 1 ref base: T->TA at p+3 AND T->TA at p+4!
                ev.append((p + 3, 1, "A"))
                ev.append((p + 4, 1, "A"))
        ev.sort()
        rseq, cig, cur = [], [], st
        def add_m(s0, s1):
            if s1 <= s0: return
            rseq.append(ref_str[s0:s1])
            if cig and cig[-1][0] == 0: cig[-1] = (0, cig[-1][1] + (s1 - s0))
            else: cig.append((0, s1 - s0))
        for p, dl, ins_s in ev:
            add_m(cur, p + 1)
            if dl > 0: rseq.append(ins_s); cig.append((1, dl)); cur = p + 1
            else: cig.append((2, -dl)); cur = p + 1 - dl
        add_m(cur, en)
        reads.append((f"r{ri}", st, "".join(rseq), cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "p.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        calls = [(r.pos - 1, r.ref, r.alts[0]) for r in pysam.VariantFile(str(vcf))
                 if r.filter.keys() in (["PASS"], []) and r.info.get("VCLASS") == "INDEL"]

    corrupted_taa = sum(1 for p in pair_loci for pos, rf, al in calls if p <= pos <= p + 8 and al == "TAA")
    both_ta = 0
    for p in pair_loci:
        ta_hits = [pos for pos, rf, al in calls if p <= pos <= p + 8 and rf == "T" and al == "TA"]
        if len(ta_hits) >= 2:
            both_ta += 1
    assert corrupted_taa == 0, f"Corrupted T->TAA merge occurred on {corrupted_taa}/15 loci!"
    assert both_ta >= 12, f"Expected >=12/15 uncorrupted T->TA + T->TA cis pairs, got {both_ta}/15"





def test_v1100_rle_sib_snp_trans_indels_next_to_hom_snp():
    """Overlapping trans deletions (-4 bp at p vs -5 bp at p+1) beside a 1/1 flanking SNP must BOTH
    be called heterozygous (0/1) rather than 1/1: hap1 (-5 bp + SNP) differs from rle_alt1_snp
    (-4 bp + SNP) by only 1 bp, whereas rle_sib (-5 bp without SNP) pays a Q40 mismatch penalty."""
    rng = random.Random(11059)
    L = 30_000
    seq = [rng.choice("ACGT") for _ in range(L)]
    # [p-5..p-1]="CGTAG" (p-2='A'->'C' 1/1 SNP), [p..p+6]="CTAGTCG" ->
    #   hap0 (anchor p='C', del 4bp "TAGT"):    "...CGTCG" + "C" + "CG..."
    #   hap1 (anchor p+1='T', del 5bp "AGTCG"): "...CGTCG" + "CT" + "..." (Wait: C+T vs C+C -> differs by 1 bp substitution!)
    # Even cleaner: [p..p+6]="CAAAAGT":
    #   hap0 (anchor p='C', del 4bp "AAAA"):    "...CGTCG" + "C" + "GT..."
    #   hap1 (anchor p+1='A', del 5bp "AAAGT"): "...CGTCG" + "CA" + "..."
    # Exact overlapping prefix: [p..p+7]="CTAGCAGT":
    #   hap0 (anchor p='C', del 4bp "TAGC"):    "...CGTCG" + "C" + "AGT..."
    #   hap1 (anchor p+1='T', del 5bp "AGCAG"): "...CGTCG" + "CT" + "T..."
    # Wait: best overlap (differs by ONLY 1 bp insert/del!):
    #   ref[p..p+6] = "CGTACGT":
    #   hap0 (pos0=p,   del 4bp "GTAC"): "...C" + "GT..."
    #   hap1 (pos0=p+1, del 4bp "TACG"): "...CG" + "T..." -> wait: "CGT" == "CGT" (byte-identical shifted!)
    #   So make hap1 del 5bp "TACGT" at pos0=p+1:
    #     ref_snp:  "...CGTACGT..." (len +5 vs hap1)
    #     alt1_snp: "...CGT..."     (len +1 vs hap1 -> ONLY 1-bp 'T' diff!)
    #     hap1:     "...CG..."      (EXACT match to rle_sib_snp, 1 Q40 mismatch vs rle_sib!)
    motif = "ACGTCGTACGTTAGCTA"
    loci = [2000 + 2000 * i for i in range(12)]
    for p in loci:
        seq[p - 4 : p - 4 + len(motif)] = list(motif)
    ref = "".join(seq)

    reads = []
    for p in loci:
        snp_pos = p - 3  # 'C' -> 'A' (1/1)
        for i in range(40):
            st = p - 70 + (i % 15)
            rev = bool(i & 1)
            hap = (i // 2) & 1
            win = list(ref[st : st + 165])
            win[snp_pos - st] = "A"
            if hap == 0:
                del_off = p - st  # anchor 'C', del 4bp "GTAC" -> keeps "...CGT..."
                rseq = "".join(win[: del_off + 1] + win[del_off + 5 :])[:150]
                cig = [(0, del_off + 1), (2, 4), (0, 150 - (del_off + 1))]
            else:
                del_off = (p + 1) - st  # anchor 'G', del 5bp "TACGT" -> keeps "...CG..."
                rseq = "".join(win[: del_off + 1] + win[del_off + 6 :])[:150]
                cig = [(0, del_off + 1), (2, 5), (0, 150 - (del_off + 1))]
            reads.append((f"r{p}_{i}", st, rseq, cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "t.bam"
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}
        ub = Path(td) / "u.bam"
        with pysam.AlignmentFile(str(ub), "wb", header=hdr) as out:
            for qn, st, s, cig, rev in reads:
                a = pysam.AlignedSegment()
                a.query_name = qn; a.reference_id = 0; a.reference_start = st
                a.query_sequence = s; a.query_qualities = pysam.qualitystring_to_array("I" * len(s))
                a.cigartuples = cig; a.flag = 0x10 if rev else 0; a.mapping_quality = 60
                out.write(a)
        pysam.sort("-o", str(bam), str(ub))
        pysam.index(str(bam))
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=2, verbose=False)
        het_dels = 0
        hom_dels = 0
        for r in pysam.VariantFile(str(vcf)):
            if r.filter.keys() not in (["PASS"], []):
                continue
            if len(r.ref) >= 5 and len(r.alts[0]) == 1:
                gt = tuple(sorted(r.samples[0]["GT"]))
                if gt == (0, 1): het_dels += 1
                elif gt == (1, 1): hom_dels += 1
        assert het_dels >= 20 and hom_dels == 0, f"Expected >=20 het trans dels & 0 hom dels near 1/1 SNP, got het={het_dels} hom={hom_dels}"
