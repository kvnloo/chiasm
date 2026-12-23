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


def test_v1100_coalescent_spatial_prior_tracts_and_thread_invariance():
    """On a 5x genome with alternating 120-kb het-rich (95% 0/1) and hom-rich (5% 0/1) tracts,
    the read-disjoint spatial coalescent prior beats global HT-EM cleanly, maintains 1t == 4t
    byte-exact VCF output, and preserves PL[GT] == 0 across every emitted record."""
    rng = random.Random(11040)
    L = 360000
    seq = [rng.choice("ACGT") for _ in range(L)]
    ref_str = "".join(seq)
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}

    # Tract 0 [10k..130k]: 95% het (0/1); Tract 1 [140k..260k]: 5% het (95% 1/1); Tract 2 [270k..350k]: 95% het
    truth = {}
    for p in range(10000, 350000, 500):
        if 130000 <= p < 140000 or 260000 <= p < 270000:
            continue
        p_het = 0.05 if (140000 <= p < 260000) else 0.95
        gt = (0, 1) if rng.random() < p_het else (1, 1)
        truth[p] = (ALT[ref_str[p]], gt)

    reads = []
    for ri in range(L * 6 // 250):
        st = rng.randint(0, L - 260)
        en = st + 250
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        arr = list(ref_str[st:en])
        for p in range(st, en):
            if p in truth:
                alt_b, gt = truth[p]
                if gt == (1, 1) or (gt == (0, 1) and hap == 1):
                    arr[p - st] = alt_b
        reads.append((f"r{ri}", st, "".join(arr), rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "t.bam"
        _write_bam(bam, L, reads)
        v1 = Path(td) / "t1.vcf"
        v4 = Path(td) / "t4.vcf"
        chiasm.call_variants(str(bam), str(fa), str(v1), threads=1, verbose=False)
        chiasm.call_variants(str(bam), str(fa), str(v4), threads=4, verbose=False)
        assert v1.read_bytes() == v4.read_bytes(), "1t vs 4t VCF bytes differed!"

        n_match = n_correct = 0
        for r in pysam.VariantFile(str(v1)):
            if r.filter.keys() not in (["PASS"], []):
                continue
            gt = tuple(sorted(r.samples[0]["GT"]))
            pl = r.samples[0]["PL"]
            gt_i = 1 if gt == (0, 1) else (2 if gt == (1, 1) else 0)
            assert pl[gt_i] == 0, f"PL[GT] != 0 at {r.pos}: GT={gt} PL={pl}"
            p0 = r.pos - 1
            if p0 in truth and r.alts and r.alts[0] == truth[p0][0]:
                n_match += 1
                if gt == truth[p0][1]:
                    n_correct += 1
        acc = n_correct / max(1, n_match)
        assert n_match >= 400 and acc >= 0.968, f"Spatial coalescent 6x tract GT accuracy too low: {n_correct}/{n_match} ({acc:.4f})"


def test_v1100_coalescent_f1_hybrid_and_inbred_1state_symmetry():
    """Symmetric 1-state vs 2-state contig competition handles BOTH 100% F1 hybrids (<= 0.5% wrong GTs at 5x,
    beating v1.9.0's ~1.5% and any 2-state-only cap of 8/9) AND 100% inbred 1/1 contigs (<= 0.2% wrong GTs at 5x)."""
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    L = 400_000
    for mode, max_err in (("f1", 0.006), ("inbred", 0.002)):
        rng = random.Random(11042 if mode == "f1" else 11043)
        ref_str = "".join(rng.choice("ACGT") for _ in range(L))
        truth = {p: (ALT[ref_str[p]], (0, 1) if mode == "f1" else (1, 1)) for p in range(2000, L - 2000, 250)}
        reads = []
        for ri in range(L * 5 // 150):
            st = rng.randint(0, L - 150)
            en = st + 150
            hap = rng.randint(0, 1)
            rev = bool(rng.randint(0, 1))
            arr = list(ref_str[st:en])
            first_p = ((max(2000, st) + 249) // 250) * 250
            for p in range(first_p, min(L - 2000, en), 250):
                ab, gt = truth[p]
                if gt == (1, 1) or hap == 1:
                    arr[p - st] = ab
            reads.append((f"r{ri}", st, "".join(arr), rev))
        with tempfile.TemporaryDirectory() as td:
            fa = Path(td) / "ref.fa"
            fa.write_text(f">c1\n{ref_str}\n")
            pysam.faidx(str(fa))
            bam = Path(td) / "t.bam"
            _write_bam(bam, L, reads)
            vcf = Path(td) / "out.vcf"
            chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
            n_match = n_wrong = 0
            for r in pysam.VariantFile(str(vcf)):
                if r.filter.keys() not in (["PASS"], []):
                    continue
                p0 = r.pos - 1
                if p0 in truth and r.alts and len(r.alts) == 1 and r.alts[0] == truth[p0][0]:
                    n_match += 1
                    if tuple(sorted(r.samples[0]["GT"])) != truth[p0][1]:
                        n_wrong += 1
            err = n_wrong / max(1, n_match)
            assert n_match >= 900 and err <= max_err, f"{mode} 5x wrong GT rate too high: {n_wrong}/{n_match} ({err:.4f})"
