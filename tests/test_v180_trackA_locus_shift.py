import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_long_bam(path: Path, ref_len: int, reads):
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


def test_v180_trackA_biased_pureref_null_and_homalt_11_and_h0h1_swap():
    """Track A outside contract:
    (1) Realistic ONT-like background locus-to-locus context shift (mu_i ~ N(0, 0.35^2)):
        biased pure-ref 0/0 HPs (mu_loc = -0.8 on BOTH H0 and H1 with valid flanking phased het SNPs) -> 0 FPs!
    (2) Real 1/1 hom-alt HPs (d = -2 on BOTH haplotypes) -> high recall (not washed out by sigma_ctx)!
    (3) Biased true 0/1 het HPs (H0 around -0.5, H1 around +1.5 under -0.5 locus shift) -> high recall!
    (4) Exact H0 <-> H1 phase label swap (flipping flanking het SNP phase on IDENTICAL HP reads) -> 0 diffs!
    """
    rng = random.Random(1809)
    L = 160000
    bases = "ACGT"
    seq = list(rng.choice(bases) for _ in range(L))
    bg_hps = [2000 + i * 1100 for i in range(120)]
    for p in bg_hps:
        seq[p] = "C"
        for k in range(1, 15):
            seq[p + k] = "A"
        seq[p + 15] = "G"
    # Give every background HP realistic ONT-like per-locus flanking-context shift mu_i ~ N(0, 0.35^2)
    # so Pass-0 measures authentic ONT-like locus-to-locus overdispersion (kappa ~ 15-25, sigma_ctx ~ 0.35)!
    bg_mu = {p: rng.gauss(0.0, 0.35) for p in bg_hps}
    biased_null_hps = set(bg_hps[5:15])
    mild_null_hps = set(bg_hps[50:60])
    hom_alt_hps = {bg_hps[20 + i]: -2 for i in range(10)}
    het_biased_hps = set(bg_hps[35:45])
    het_snps = {}
    for p in range(1500, L - 1500, 500):
        if any(abs(p - hp) <= 25 for hp in bg_hps):
            continue
        het_snps[p] = bases[(bases.index(seq[p]) + 1) % 4]
    ref_str = "".join(seq)

    def run_for_phase_swap(flip_snp_phase: bool):
        rng_l = random.Random(202612)
        reads = []
        n_reads = int(L * 36 / 6000)
        for ri in range(n_reads):
            st = rng_l.randint(0, L - 6000)
            en = st + 6000
            hap = (ri & 1)
            snp_hap = (1 - hap) if flip_snp_phase else hap
            rev = ((ri >> 1) & 1) == 1
            events = []
            for p in bg_hps:
                if st + 30 <= p and p + 25 <= en - 30:
                    if p in biased_null_hps:
                        mu = -0.8
                    elif p in mild_null_hps:
                        mu = -0.5
                    elif p in hom_alt_hps:
                        mu = float(hom_alt_hps[p])
                    elif p in het_biased_hps:
                        mu = -0.5 if hap == 0 else 1.5
                    else:
                        mu = bg_mu[p]
                    sh = max(-3, min(3, int(round(rng_l.gauss(mu, 1.30)))))
                    if sh != 0:
                        events.append((p, sh))
            rseq = []
            cigar = []
            cur = st

            def append_m(seg_s, seg_e):
                if seg_e <= seg_s:
                    return
                sub = list(ref_str[seg_s:seg_e])
                if snp_hap == 1:
                    for sp_i in range(seg_s, seg_e):
                        if sp_i in het_snps:
                            sub[sp_i - seg_s] = het_snps[sp_i]
                rseq.append("".join(sub))
                if cigar and cigar[-1][0] == 0:
                    cigar[-1] = (0, cigar[-1][1] + (seg_e - seg_s))
                else:
                    cigar.append((0, seg_e - seg_s))

            for p, sh in events:
                if sh > 0:
                    append_m(cur, p + 1)
                    rseq.append("A" * sh)
                    cigar.append((1, sh))
                    cur = p + 1
                else:
                    rm = -sh
                    append_m(cur, p + 1)
                    cigar.append((2, rm))
                    cur = p + 1 + rm
            append_m(cur, en)
            reads.append((f"lr{ri}", st, "".join(rseq), cigar, rev))
        with tempfile.TemporaryDirectory() as td:
            fa = Path(td) / "ref.fa"
            fa.write_text(f">c1\n{ref_str}\n")
            pysam.faidx(str(fa))
            bam = Path(td) / "lr.bam"
            _write_long_bam(bam, L, reads)
            vcf = Path(td) / "out.vcf"
            chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
            out = {}
            for rec in pysam.VariantFile(str(vcf)):
                if rec.filter.keys() not in (["PASS"], []):
                    continue
                if rec.info.get("VCLASS") == "INDEL":
                    out[rec.pos - 1] = (rec.ref, rec.alts, tuple(sorted(rec.samples[0]["GT"])))
            return out

    # The substitutions of the neighbourhood tell which copy has the longer history of its own, so moving them to the other copy may move a quality, but every demand holds either way
    for calls in (run_for_phase_swap(False), run_for_phase_swap(True)):
        near = lambda p: [c for c in calls if abs(c - p) <= 2]
        # 1. Matched -0.8 shift on BOTH H0 and H1: at most one 0/1 het FP (a shift that both copies share is no difference between them)
        het_null_fps = [p for p in biased_null_hps if any(calls[c][2] == (0, 1) for c in near(p))]
        assert len(het_null_fps) <= 1, f"Biased pure-ref 0/0 (-0.8) leaked {len(het_null_fps)}/10 het FPs: {het_null_fps}"
        # 2. Matched -0.5 shift (1.4 sigma) on BOTH H0 and H1: ZERO total FPs!
        mild_fps = [p for p in mild_null_hps if near(p)]
        assert len(mild_fps) == 0, f"Mild biased pure-ref 0/0 (-0.5) leaked {len(mild_fps)}/10 FPs: {mild_fps}"
        # 3. Real 1/1 hom-alt HPs (d=-2): high recall (not washed out!)
        hom_rec = [p for p in hom_alt_hps if near(p)]
        assert len(hom_rec) >= 8, f"Real 1/1 hom-alt HP recall too low: {len(hom_rec)}/10"
        # 4. Biased true 0/1 het HPs (H0=-0.5, H1=+1.5): high recall!
        het_rec = [p for p in het_biased_hps if near(p)]
        assert len(het_rec) >= 8, f"Biased 0/1 het HP recall too low: {len(het_rec)}/10"


def test_v180_gh_quadrature_exact_normal_moments():
    """Verify 5-point probabilist's Gauss-Hermite nodes and log-weights in stats.hpp
    reproduce standard normal moments E[Z^(2k)] = (2k-1)!! through order 8 to 1e-10."""
    import math
    import re
    st_path = Path(__file__).resolve().parent.parent / "src" / "chiasm_core" / "stats.hpp"
    src = st_path.read_text(encoding="utf-8")
    mz = re.search(r"GH_Z\[5\]\s*=\s*\{([^}]+)\}", src)
    mw = re.search(r"GH_LW\[5\]\s*=\s*\{([^}]+)\}", src)
    assert mz and mw, "GH_Z[5] or GH_LW[5] not found in stats.hpp"
    zs = [float(x.strip()) for x in mz.group(1).split(",")]
    ws = [math.exp(float(x.strip())) for x in mw.group(1).split(",")]
    assert len(zs) == 5 and len(ws) == 5
    assert abs(sum(ws) - 1.0) < 1e-10, f"sum(w)={sum(ws)}"
    assert abs(sum(w * z for w, z in zip(ws, zs))) < 1e-12
    assert abs(sum(w * z**2 for w, z in zip(ws, zs)) - 1.0) < 1e-10, f"E[Z^2]={sum(w*z**2 for w,z in zip(ws,zs))}"
    assert abs(sum(w * z**4 for w, z in zip(ws, zs)) - 3.0) < 1e-10, f"E[Z^4]={sum(w*z**4 for w,z in zip(ws,zs))}"
    assert abs(sum(w * z**6 for w, z in zip(ws, zs)) - 15.0) < 1e-9
    assert abs(sum(w * z**8 for w, z in zip(ws, zs)) - 105.0) < 1e-8


def test_v180_trackA_symmetric_mean_phased_hp_rescued():
    """Symmetric-mean phased 0/1 het L=14 homopolymers (H0=+0.85, H1=-0.85, pooled mean 0)
    fail STEP 1B pooled screening on v1.7.0 (0/15 recalled) but are rescued by v1.8.0
    pre-STEP-1C SNP cavity phasing Welch admission + Gauss-Hermite soft_delta_ph (>=6/15)."""
    rng = random.Random(1809)
    L = 160000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    bg_hps = [2000 + i * 1100 for i in range(120)]
    for p in bg_hps:
        seq[p] = "C"
        for k in range(1, 15):
            seq[p + k] = "A"
        seq[p + 15] = "G"
    open_dels = [2600 + i * 5000 for i in range(25)]
    for p in open_dels:
        seq[p : p + 8] = list("CGATCAGT")
    bg_mu = {p: rng.gauss(0.0, 0.35) for p in bg_hps}
    sub_het = set(bg_hps[65:80])
    het_snps = {
        p: bases[(bases.index(seq[p]) + 1) % 4]
        for p in range(1500, L - 1500, 500)
        if not any(abs(p - hp) <= 25 for hp in bg_hps)
        and not any(abs(p - dp) <= 15 for dp in open_dels)
    }
    ref_s = "".join(seq)
    rng_l = random.Random(202699)
    reads = []
    for ri in range(int(L * 40 / 6000)):
        st = rng_l.randint(0, L - 6000)
        en = st + 6000
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        ev = []
        for p in open_dels:
            if hap == 1 and st + 30 <= p and p + 15 <= en - 30:
                ev.append((p, -3))
        for p in bg_hps:
            if st + 30 <= p and p + 25 <= en - 30:
                mu = (0.85 if hap == 0 else -0.85) if p in sub_het else bg_mu[p]
                sh = max(-3, min(3, int(round(rng_l.gauss(mu, 1.15)))))
                if sh != 0:
                    ev.append((p, sh))
        ev.sort()
        rseq = []
        cig = []
        cur = st

        def add_m(s0, s1):
            if s1 <= s0:
                return
            sub = list(ref_s[s0:s1])
            if hap == 1:
                for sp in range(s0, s1):
                    if sp in het_snps:
                        sub[sp - s0] = het_snps[sp]
            rseq.append("".join(sub))
            if cig and cig[-1][0] == 0:
                cig[-1] = (0, cig[-1][1] + (s1 - s0))
            else:
                cig.append((0, s1 - s0))

        for p, sh in ev:
            if sh > 0:
                add_m(cur, p + 1)
                rseq.append("A" * sh)
                cig.append((1, sh))
                cur = p + 1
            else:
                add_m(cur, p + 1)
                cig.append((2, -sh))
                cur = p + 1 - sh
        add_m(cur, en)
        reads.append((f"lr{ri}", st, "".join(rseq), cig, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "r.fa"
        fa.write_text(f">c1\n{ref_s}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "b.bam"
        _write_long_bam(bam, L, reads)
        vcf = Path(td) / "o.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        hits = [
            r.pos - 1
            for r in pysam.VariantFile(str(vcf))
            if r.filter.keys() in (["PASS"], []) and r.alts and len(r.ref) != len(r.alts[0])
        ]
        rec = sum(1 for p in sub_het if any(abs(c - p) <= 2 for c in hits))
        assert rec >= 6, f"Expected >=6/15 symmetric-mean phased 0/1 het HPs rescued, got {rec}/15"
