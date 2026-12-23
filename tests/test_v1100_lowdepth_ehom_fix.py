import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_bam(path: Path, ref_len: int, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": ref_len}]}
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for qn, pos, seq, rev in reads:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.reference_id = 0
            a.reference_start = pos
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.cigartuples = [(0, len(seq))]
            a.flag = 0x10 if rev else 0
            a.mapping_quality = 60
            out.write(a)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink()


def test_v1100_lowdepth_5x_ehom_immune_to_collapsed_repeats():
    """On a 5x genome containing 6% collapsed 32x repeat islands with 14% paralog ref-bleed at 1/1
    sites, v1.8.0/v1.9.0's hard d0>=12 && d1>=12 floor sampled ONLY the collapsed repeats, inflating
    e_hom_sub_emp > 0.10. Single-copy w_1x(dp) weighted median keeps e_hom_sub_emp <= 0.025
    (genuinely bites v1.9.0!)."""
    rng = random.Random(11030)
    L = 120000
    seq = [rng.choice("ACGT") for _ in range(L)]
    ref_str = "".join(seq)
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    # Single-copy 1/1 SNPs across [0, 110000) and collapsed-repeat 1/1 SNPs with 14% ref-bleed in [112000, 119000)
    sc_homs = {1000 + i * 250 for i in range(250)}
    rep_beg, rep_end = 70000, 82000
    rep_homs = {rep_beg + 100 + i * 100 for i in range(90)}

    reads = []
    # Background 6x single-copy coverage across [0, L)
    for ri in range(L * 6 // 400):
        st = rng.randint(0, L - 410)
        en = st + 400
        rev = (ri & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if p in sc_homs:
                arr[p - st] = ALT[ref_str[p]]
        reads.append((f"sc{ri}", st, "".join(arr), rev))
    # Collapsed 36x repeat island in [rep_beg, rep_end) with 14% paralog ref-bleed at rep_homs!
    for ri in range((rep_end - rep_beg) * 48 // 400):
        st = rng.randint(rep_beg, rep_end - 410)
        en = st + 400
        rev = (ri & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if p in rep_homs and rng.random() >= 0.14:
                arr[p - st] = ALT[ref_str[p]]
        reads.append((f"rp{ri}", st, "".join(arr), rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "ld.bam"
        _write_bam(bam, L, reads)
        cm = chiasm.calibrate_channel(str(bam), str(fa), "", 4)
        assert cm.e_hom_sub_emp <= 0.025, (
            f"Low-depth e_hom_sub_emp inflated by collapsed repeats: {cm.e_hom_sub_emp:.4f} (expected <= 0.025)"
        )
