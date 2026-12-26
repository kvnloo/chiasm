"""Behavioral regression tests for CHIASM v1.5.0:
- 1-bp RLE split/merge homomorphism in rle_forward_loglik
- Exact conditional haplotype-split E-value (zero marginal double-counting)
- Deep-coverage Gauss-Chebyshev mosaic quadrature accuracy
- Split-read SV calling above 300 kb (up to 50 Mb) & reverse-strand SA INS extraction
- Haploid SV calling (GT=1, 2-element PL)
- Frame-shift-free insertion consensus medoid & native_align segdup MAPQ
"""
import math
import random
from pathlib import Path

import pytest

pysam = pytest.importorskip("pysam")

import chiasm


def _write_fa(path: Path, contigs: dict[str, str]) -> str:
    with open(path, "w") as fh:
        for name, seq in contigs.items():
            fh.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))
    return str(path)


def test_rle_split_merge_homomorphism_and_gap_scaling():
    cm = chiasm.ChannelModel()
    # 1-bp substitution inside AAAAAAA -> AAATAAA splits 1 run into 3 (A3, T1, A3).
    # With the exact split transition, penalty should be close to 1 substitution (~-7 to -11 nats),
    # far smaller than a naive run-length-4 + two-run-insertion penalty (~-18+ nats).
    ll_exact = chiasm.rle_forward_loglik("CCAAAAAAAAGG", "CCAAAAAAAAGG", cm, 0)
    ll_split = chiasm.rle_forward_loglik("CCAAATAAAAGG", "CCAAAAAAAA GG".replace(" ", ""), cm, 0)
    # Compare against an actual 1-bp substitution in a non-homopolymer context
    ll_sub_ref = chiasm.rle_forward_loglik("CCACGTACGTGG", "CCACGTACGTGG", cm, 0)
    ll_sub_mut = chiasm.rle_forward_loglik("CCACTTACGTGG", "CCACGTACGTGG", cm, 0)
    pen_split = ll_exact - ll_split
    pen_sub = ll_sub_ref - ll_sub_mut
    assert pen_split < pen_sub + 4.0, f"split penalty {pen_split:.2f} too high vs 1-bp sub {pen_sub:.2f}"

    # Inserting a 5-bp run must cost strictly more than inserting a 1-bp run
    ll_ins1 = chiasm.rle_forward_loglik("CCACGTTACGTGG", "CCACGTACGTGG", cm, 0)
    ll_ins5 = chiasm.rle_forward_loglik("CCACGTTTTTTACGTGG", "CCACGTACGTGG", cm, 0)
    assert ll_ins1 > ll_ins5 + 3.0


def test_exact_conditional_haplotype_split_llr():
    # (0/15, 0/15) must have ZERO phasing penalty (no -24.92 nat artifact)
    s_unph = chiasm.score_locus(7, 15, 7, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 0, 0, 0, 0)
    s_zero = chiasm.score_locus(7, 15, 7, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 0, 15, 0, 15)
    assert abs(s_zero.log_bf_dip - s_unph.log_bf_dip) < 1e-6

    # Cis-phased half-rescued het (7/15, 0/15) must BOOST log_bf_dip (positive delta, not negative!)
    s_cis7 = chiasm.score_locus(4, 15, 3, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 7, 15, 0, 15)
    s_u7 = chiasm.score_locus(4, 15, 3, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 0, 0, 0, 0)
    assert s_cis7.log_bf_dip > s_u7.log_bf_dip + 3.5

    # Exchangeable paralog (8/15, 8/15) must strongly penalize 0/1
    s_para = chiasm.score_locus(8, 15, 8, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 8, 15, 8, 15)
    s_u16 = chiasm.score_locus(8, 15, 8, 15, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, 0, 0, 0, 0)
    assert s_para.log_bf_dip < s_u16.log_bf_dip - 10.0

    # Exact conditional E-value identity E_HG[exp(delta) | a_tot] == 1 at high depth (span >= 64)
    for t0, t1, a_tot in ((15, 15, 10), (64, 64, 64), (100, 100, 100), (200, 150, 180)):
        base_ll01 = chiasm.score_locus(a_tot // 2, t0, a_tot - a_tot // 2, t1, 0.002, 500.0, 0.002, 500.0).log_bf_dip
        j_lo = max(0, a_tot - t1)
        j_hi = min(t0, a_tot)
        l_tot = math.lgamma(t0 + t1 + 1) - math.lgamma(a_tot + 1) - math.lgamma(t0 + t1 - a_tot + 1)
        e_val = 0.0
        for j in range(j_lo, j_hi + 1):
            a1 = a_tot - j
            l_hg = (math.lgamma(t0 + 1) - math.lgamma(j + 1) - math.lgamma(t0 - j + 1)
                    + math.lgamma(t1 + 1) - math.lgamma(a1 + 1) - math.lgamma(t1 - a1 + 1) - l_tot)
            sc_j = chiasm.score_locus(a_tot // 2, t0, a_tot - a_tot // 2, t1, 0.002, 500.0, 0.002, 500.0, -3.0, 0.0, j, t0, a1, t1)
            e_val += math.exp(l_hg + (sc_j.log_bf_dip - base_ll01))
        assert abs(e_val - 1.0) < 1e-4, f"E_HG[exp(delta)] = {e_val} for ({t0},{t1},{a_tot})"

    # Deep-coverage mosaic quadrature stays finite and strictly monotone in alt count
    prev = -1e30
    for k in (50, 80, 120):
        sc = chiasm.score_locus(k, 1000, k, 1000, 0.002, 500.0, 0.002, 500.0)
        assert math.isfinite(sc.ll_str_art) and math.isfinite(sc.log_bf_net)
        assert sc.log_bf_net > prev
        prev = sc.log_bf_net


@pytest.mark.parametrize("copy_loss", [False, True])
def test_split_read_sv_above_300kb_and_revstrand_ins(tmp_path: Path, copy_loss):
    rng = random.Random(42)
    ref_len = 500_000
    bases = "ACGT"
    seq = "".join(rng.choice(bases) for _ in range(ref_len))
    fa = _write_fa(tmp_path / "ref.fa", {"chr1": seq})

    bam_path = str(tmp_path / "reads.bam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": ref_len}]}
    ins_payload = "".join(rng.choice(bases) for _ in range(180))
    del_beg, del_end = 40_000, 440_000  # 400 kb DEL (> old 300 kb cap!)
    ins_pos = 20_000

    recs = []
    # Two 4 kb reads per 200 bp provide 40x coverage. For a heterozygous
    # deletion keep both orientations at half the density inside the span.
    # The paired control retains every alignment at normal interior depth.
    for pos in range(0, ref_len - 4000, 200):
        if copy_loss and del_beg <= pos + 2000 < del_end and (pos // 200) % 2:
            continue
        for rev in (False, True):
            a = pysam.AlignedSegment()
            a.query_name = f"bg_{pos}_{int(rev)}"
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = 60
            a.flag = 16 if rev else 0
            a.query_sequence = seq[pos : pos + 4000]
            a.cigar = [(0, 4000)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 4000)
            recs.append(a)

    middle = (del_beg + del_end) // 2
    assert sum(r.reference_start <= middle < r.reference_end for r in recs) == (20 if copy_loss else 40)

    # Identical 400 kb split registrations in both libraries.
    for i in range(10):
        rev = (i % 2 == 1)
        left_s = seq[del_beg - 1500 : del_beg]
        right_s = seq[del_end : del_end + 1500]
        a = pysam.AlignedSegment()
        a.query_name = f"del400k_{i}"
        a.reference_id = 0
        a.reference_start = del_beg - 1500
        a.mapping_quality = 60
        a.flag = 16 if rev else 0
        a.query_sequence = left_s + right_s
        a.cigar = [(0, 1500), (4, 1500)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 3000)
        sa_strand = "-" if rev else "+"
        a.set_tag("SA", f"chr1,{del_end + 1},{sa_strand},1500S1500M,60,0;")
        recs.append(a)

    # 5 forward split reads (each carrying distinct 1-bp-deleted + mutated payload) + 7 reverse-strand split reads
    # carrying the exact ins_payload: tests both p_rev == 1 extraction and frame-shift-free medoid consensus!
    for i in range(12):
        rev = (i >= 5)
        left_s = seq[ins_pos - 1500 : ins_pos]
        right_s = seq[ins_pos : ins_pos + 1500]
        if rev:
            pay = ins_payload
        else:
            # Shift frame by deleting 1 bp at index 2 + mutate a base so it cannot match exact ins_payload
            pl = list(ins_payload[:2] + ins_payload[3:])
            pl[10 + i * 5] = "A" if pl[10 + i * 5] != "A" else "T"
            pay = "".join(pl)
        a = pysam.AlignedSegment()
        a.query_name = f"ins_sr_{i}"
        a.reference_id = 0
        a.reference_start = ins_pos - 1500
        a.mapping_quality = 60
        a.flag = 16 if rev else 0
        a.query_sequence = left_s + pay + right_s
        a.cigar = [(0, 1500), (4, len(pay) + 1500)]
        a.query_qualities = pysam.qualitystring_to_array("I" * (3000 + len(pay)))
        sa_strand = "-" if rev else "+"
        a.set_tag("SA", f"chr1,{ins_pos + 1},{sa_strand},{1500 + len(pay)}S1500M,60,0;")
        recs.append(a)

    recs.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(bam_path, "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.index(bam_path)

    vcf_path = str(tmp_path / "out.vcf")
    chiasm.run_call(bam_path, fa, vcf_path, region="chr1:1-500000", threads=4)

    found_400k = False
    found_ins_seq = False
    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            pos = int(c[1])
            info = c[7]
            if "SVTYPE=DEL" in info and abs(pos - del_beg) < 500 and "SVLEN=-400" in info:
                found_400k = True
                assert sorted(c[9].split(":")[0].replace("|", "/").split("/")) == ["0", "1"]
            if "SVTYPE=INS" in info and abs(pos - ins_pos) < 500 and c[4] != "<INS>":
                if len(c[4]) >= 170 and ins_payload[10:-10] in c[4]:
                    found_ins_seq = True
    assert found_400k == copy_loss, "400 kb split-read DEL must track interior copy number"
    assert found_ins_seq, "Reverse-strand split-read INS sequence was not recovered"


def test_haploid_sv_emits_gt1_and_two_element_pl(tmp_path: Path):
    rng = random.Random(7)
    ref_len = 80_000
    seq_a = "".join(rng.choice("ACGT") for _ in range(ref_len))
    seq_b = "".join(rng.choice("ACGT") for _ in range(ref_len))
    seq_y = "".join(rng.choice("ACGT") for _ in range(ref_len))
    fa = _write_fa(tmp_path / "ref.fa", {"chr1": seq_a, "chr2": seq_b, "chrY": seq_y})

    bam_path = str(tmp_path / "male.bam")
    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": ref_len}, {"SN": "chr2", "LN": ref_len}, {"SN": "chrY", "LN": ref_len}],
    }
    recs = []
    # Two diploid autosomes at 40x with heterozygous SNPs so baseline median depth is unambiguously 40x
    for tid, sref in ((0, seq_a), (1, seq_b)):
        for pos in range(0, ref_len - 2000, 100):
            for rev in (False, True):
                a = pysam.AlignedSegment()
                a.query_name = f"a{tid}_{pos}_{int(rev)}"
                a.reference_id = tid
                a.reference_start = pos
                a.mapping_quality = 60
                a.flag = 16 if rev else 0
                sq = list(sref[pos : pos + 2000])
                if (pos // 100) % 2 == 0:
                    for hp in range(1000, ref_len - 1000, 2000):
                        if pos <= hp < pos + 2000:
                            sq[hp - pos] = "A" if sq[hp - pos] != "A" else "C"
                a.query_sequence = "".join(sq)
                a.cigar = [(0, 2000)]
                a.query_qualities = pysam.qualitystring_to_array("I" * 2000)
                recs.append(a)
    # Haploid chrY at 20x carrying a 200 bp DEL at 30,000 on 100% of reads
    del_pos, del_len = 30_000, 200
    for pos in range(0, ref_len - 2000, 200):
        for rev in (False, True):
            a = pysam.AlignedSegment()
            a.query_name = f"y_{pos}_{int(rev)}"
            a.reference_id = 2
            a.reference_start = pos
            a.mapping_quality = 60
            a.flag = 16 if rev else 0
            if pos + 200 < del_pos and pos + 2000 > del_pos + del_len + 200:
                l = del_pos - pos
                r = (pos + 2000) - (del_pos + del_len)
                a.query_sequence = seq_y[pos : del_pos] + seq_y[del_pos + del_len : pos + 2000]
                a.cigar = [(0, l), (2, del_len), (0, r)]
            else:
                a.query_sequence = seq_y[pos : pos + 2000]
                a.cigar = [(0, 2000)]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            recs.append(a)
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    with pysam.AlignmentFile(bam_path, "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.index(bam_path)

    vcf_path = str(tmp_path / "male.vcf")
    cm = chiasm.calibrate_channel(bam_path, fa)
    pl_y = cm.ploidy_for("chrY")
    assert pl_y == 1, f"Expected chrY ploidy=1, got {pl_y}"
    chiasm.run_call(bam_path, fa, vcf_path, threads=4)
    checked = 0
    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.startswith("chrY\t"):
                continue
            if "VCLASS=SV" not in line:
                continue
            c = line.rstrip("\n").split("\t")
            d = dict(zip(c[8].split(":"), c[9].split(":")))
            assert d["GT"] == "1", f"Expected haploid GT=1 on chrY SV, got {d['GT']}"
            pls = d["PL"].split(",")
            assert len(pls) == 2 and pls[1] == "0", f"Expected 2-element PL with PL[1]==0, got {d['PL']}"
            checked += 1
    assert checked >= 1, "Expected at least one chrY SV call"


def test_native_align_segdup_psv_mapq(tmp_path: Path):
    rng = random.Random(123)
    base = list("".join(rng.choice("ACGT") for _ in range(20_000)))
    dup = list(base)
    # Introduce 40 paralogous sequence variants (PSVs) spaced every 500 bp
    for p in range(250, 20_000, 500):
        dup[p] = "A" if dup[p] != "A" else "G"
    fa = _write_fa(tmp_path / "segdup.fa", {"copy1": "".join(base), "copy2": "".join(dup)})
    fq = tmp_path / "q.fa"
    fq.write_text(f">read_copy2\n{''.join(dup)}\n")
    out_bam = str(tmp_path / "aln.bam")
    chiasm.native_align(fa, str(fq), out_bam, threads=2)
    with pysam.AlignmentFile(out_bam, "rb") as bf:
        alns = [a for a in bf if not a.is_unmapped and not a.is_secondary and not a.is_supplementary]
    assert len(alns) == 1
    assert alns[0].reference_name == "copy2"
    assert alns[0].mapping_quality >= 50, f"Segdup MAPQ collapsed to {alns[0].mapping_quality}"
