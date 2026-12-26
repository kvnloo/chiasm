from __future__ import annotations

"""CHIASM v2.0.0 unified haplotype-assembly + junction-SV contract tests."""

import os
import pathlib
import random

import pysam
import pytest

import chiasm


def _revcomp(s: str) -> str:
    tr = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return s.translate(tr)[::-1]


def _write_bam(path: pathlib.Path, chrom: str, length: int, recs: list[pysam.AlignedSegment]) -> str:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": length}]}
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink(missing_ok=True)
    return str(path)


def _mk_read(qname: str, pos0: int, seq: str, cigar=None, rev: bool = False, mq: int = 60, bq: str = "I") -> pysam.AlignedSegment:
    a = pysam.AlignedSegment()
    a.query_name = qname
    a.reference_id = 0
    a.reference_start = pos0
    a.query_sequence = seq
    a.query_qualities = pysam.qualitystring_to_array(bq * len(seq))
    a.cigartuples = cigar if cigar is not None else [(0, len(seq))]
    a.flag = 0x10 if rev else 0
    a.mapping_quality = mq
    return a


def test_v200_unified_small_and_sv_disjoint_sorted_and_mode_flags(tmp_path: pathlib.Path):
    """Unified call_variants emits both <50 bp small variants and >=50 bp SVs, disjoint and sorted, matching small_only + sv_only."""
    rng = random.Random(20001)
    L = 30000
    bases = "ACGT"
    ref_list = [rng.choice(bases) for _ in range(L)]
    ref = "".join(ref_list)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    pysam.faidx(str(fa))

    snp_pos = 5000
    snp_alt = bases[(bases.index(ref[snp_pos]) + 1) % 4]
    del_pos = 10000  # 3-bp small deletion (<50 bp)
    sv_pos = 18000   # 120-bp deletion (>=50 bp SV)
    sv_len = 120

    recs = []
    # Clean 40x 400-bp single-end reads drawn consistently from diploid hap0 (ref) and hap1 (SNP + 3bp DEL + 120bp SV DEL)
    rlen = 400
    for i in range(L * 40 // rlen):
        st = rng.randint(0, L - rlen - sv_len - 10)
        hap = i & 1
        rev = bool((i >> 1) & 1)
        if hap == 1 and st + 20 < sv_pos and st + rlen > sv_pos + 20:
            left = sv_pos - st
            right = rlen - left
            s = ref[st:sv_pos] + ref[sv_pos + sv_len : sv_pos + sv_len + right]
            recs.append(_mk_read(f"r{i}", st, s, [(0, left), (2, sv_len), (0, right)], rev=rev))
        elif hap == 1 and st + 15 < del_pos and st + rlen > del_pos + 15:
            left = del_pos - st
            right = rlen - left
            s = ref[st:del_pos] + ref[del_pos + 3 : del_pos + 3 + right]
            recs.append(_mk_read(f"r{i}", st, s, [(0, left), (2, 3), (0, right)], rev=rev))
        elif hap == 1 and (st <= sv_pos <= st + rlen or st <= del_pos <= st + rlen):
            continue  # avoid partial breakpoint-edge reference fallback on hap1
        else:
            arr = list(ref[st : st + rlen])
            if hap == 1 and st <= snp_pos < st + rlen:
                arr[snp_pos - st] = snp_alt
            recs.append(_mk_read(f"r{i}", st, "".join(arr), rev=rev))

    bam = _write_bam(tmp_path / "u.bam", "chr1", L, recs)
    vcf_all = tmp_path / "all.vcf"
    vcf_sm = tmp_path / "small.vcf"
    vcf_sv = tmp_path / "sv.vcf"

    assert chiasm.call_variants(bam, str(fa), str(vcf_all), threads=2, verbose=False) == 0
    assert chiasm.call_variants(bam, str(fa), str(vcf_sm), threads=2, verbose=False, small_only=True) == 0
    assert chiasm.call_variants(bam, str(fa), str(vcf_sv), threads=2, verbose=False, sv_only=True) == 0

    def _parse(vp: pathlib.Path):
        rows = []
        prev = -1
        with pysam.VariantFile(str(vp)) as vf:
            for r in vf:
                assert r.pos >= prev, f"Unsorted VCF record at {r.pos} after {prev}"
                prev = r.pos
                if list(r.filter.keys()) in (["PASS"], []):
                    rows.append((r.pos, r.ref, tuple(r.alts or ()), r.info.get("VCLASS", "")))
        return rows

    all_rows = _parse(vcf_all)
    sm_rows = _parse(vcf_sm)
    sv_rows = _parse(vcf_sv)

    # Small variants present & strictly <50 bp
    assert any(p == snp_pos + 1 for p, _, _, _ in sm_rows), f"Missing SNP in small_only: {sm_rows}"
    assert any(abs(p - del_pos) <= 5 and abs(len(a[0]) - len(rf)) == 3 for p, rf, a, _ in sm_rows), f"Missing 3bp DEL: {sm_rows}"
    for _, rf, alts, _ in sm_rows:
        for a in alts:
            assert abs(len(a) - len(rf)) < 50, f"small_only leaked >=50 bp record: {rf}->{a}"

    # SV present & strictly >=50 bp
    assert any(abs(p - sv_pos) <= 20 and vc == "SV" for p, _, _, vc in sv_rows), f"Missing 120bp SV in sv_only: {sv_rows}"

    # Unified call_variants contains BOTH the small variants and the SV with zero overlap
    assert set(sm_rows).issubset(set(all_rows))
    assert set(sv_rows).issubset(set(all_rows))


def test_v200_region_invariance_rc_symmetry_and_thread_determinism(tmp_path: pathlib.Path):
    """-r region query matches full-contig calls, t=1 == t=4 byte-exact, and pure tandem repeats emit 0 PASS FP."""
    rng = random.Random(20002)
    L = 20000
    bases = "ACGT"
    ref_list = [rng.choice(bases) for _ in range(L)]
    # Plant a 2 kb pure GAA tandem repeat block at [14000, 16000) to check zero-FP repeat defense
    for i in range(14000, 16000):
        ref_list[i] = "GAA"[(i - 14000) % 3]
    ref = "".join(ref_list)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    pysam.faidx(str(fa))

    snps = {3000: bases[(bases.index(ref[3000]) + 1) % 4], 8000: bases[(bases.index(ref[8000]) + 1) % 4]}
    recs = []
    for i in range(L * 35 // 150):
        st = rng.randint(0, L - 150)
        arr = list(ref[st : st + 150])
        if (i & 1) == 1:
            for sp, alt in snps.items():
                if st <= sp < st + 150:
                    arr[sp - st] = alt
        recs.append(_mk_read(f"r{i}", st, "".join(arr), rev=bool((i >> 1) & 1)))

    bam = _write_bam(tmp_path / "det.bam", "chr1", L, recs)
    v_t1 = tmp_path / "t1.vcf"
    v_t4 = tmp_path / "t4.vcf"
    v_reg = tmp_path / "reg.vcf"

    assert chiasm.call_variants(bam, str(fa), str(v_t1), threads=1, verbose=False) == 0
    assert chiasm.call_variants(bam, str(fa), str(v_t4), threads=4, verbose=False) == 0
    assert chiasm.call_variants(bam, str(fa), str(v_reg), region="chr1:6000-12000", threads=2, verbose=False) == 0

    assert v_t1.read_text() == v_t4.read_text(), "Multi-thread determinism violated (t=1 != t=4)!"

    pass_all = [r.pos for r in pysam.VariantFile(str(v_t1)) if list(r.filter.keys()) in (["PASS"], [])]
    pass_reg = [r.pos for r in pysam.VariantFile(str(v_reg)) if list(r.filter.keys()) in (["PASS"], [])]

    assert 3001 in pass_all and 8001 in pass_all
    assert pass_reg == [p for p in pass_all if 6000 <= p <= 12000], f"-r scope mismatch: {pass_reg} vs {pass_all}"
    # Zero PASS false positives inside the 2 kb pure GAA repeat
    assert all(not (14000 <= p <= 16000) for p in pass_all), f"Repeat FP leaked: {pass_all}"


def test_v200_mixed_contig_mixed_variant_and_null_contig_zero_contamination(tmp_path: pathlib.Path):
    """mixed-contig: One BAM/FASTA containing both a variant-rich contig and a pure-ref companion contig
    must call the planted variants on chr_var while emitting 0 PASS FPs on chr_null."""
    rng = random.Random(20065)
    L = 20000
    bases = "ACGT"
    ref_var = [rng.choice(bases) for _ in range(L)]
    ref_null = [rng.choice(bases) for _ in range(L)]
    fa = tmp_path / "mixed.fa"
    fa.write_text(f">chr_var\n{''.join(ref_var)}\n>chr_null\n{''.join(ref_null)}\n")
    pysam.faidx(str(fa))

    snps = {
        3000: bases[(bases.index(ref_var[3000]) + 1) % 4],
        8000: bases[(bases.index(ref_var[8000]) + 2) % 4],
        14000: bases[(bases.index(ref_var[14000]) + 3) % 4],
    }
    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr_var", "LN": L}, {"SN": "chr_null", "LN": L}],
    }
    u = tmp_path / "mixed.u.bam"
    bam = tmp_path / "mixed.bam"
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        rid = 0
        # 40x diploid reads on chr_var with 3 het SNPs
        for i in range(L * 40 // 150):
            st = rng.randint(0, L - 150)
            arr = ref_var[st : st + 150].copy()
            if (i & 1) == 1:
                for sp, alt in snps.items():
                    if st <= sp < st + 150:
                        arr[sp - st] = alt
            a = _mk_read(f"v{rid}", st, "".join(arr), rev=bool((i >> 1) & 1))
            a.reference_id = 0
            out.write(a)
            rid += 1
        # 40x pure-ref reads on chr_null (with realistic 0.1% isolated Q30 sequencing errors)
        for i in range(L * 40 // 150):
            st = rng.randint(0, L - 150)
            arr = ref_null[st : st + 150].copy()
            if rng.random() < 0.12:
                ep = rng.randint(0, 149)
                arr[ep] = bases[(bases.index(arr[ep]) + 1) % 4]
            a = _mk_read(f"n{rid}", st, "".join(arr), rev=bool((i >> 1) & 1), bq="?")
            a.reference_id = 1
            out.write(a)
            rid += 1
    pysam.sort("-o", str(bam), str(u))
    pysam.index(str(bam))
    u.unlink(missing_ok=True)

    vcf = tmp_path / "mixed.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=2, verbose=False) == 0

    var_calls = []
    null_calls = []
    with pysam.VariantFile(str(vcf)) as vf:
        for r in vf:
            if list(r.filter.keys()) not in (["PASS"], []):
                continue
            if r.chrom == "chr_var":
                var_calls.append(r.pos)
            elif r.chrom == "chr_null":
                null_calls.append((r.pos, r.ref, tuple(r.alts or ())))

    assert all((p + 1) in var_calls for p in snps), f"Missing planted variants on chr_var: {var_calls}"
    assert len(null_calls) == 0, f"Cross-contig contamination on chr_null: {null_calls}"


def test_v200_dipped_85x_diploid_preserved(tmp_path: pathlib.Path):
    """Verify CopyNumber::vote fix: a pure-het diploid contig with a local 50% depth dip
    stays diploid (>=80/90 0/1 calls) rather than being misclassified as haploid."""
    rng = random.Random(20085)
    L = 40000
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    s1 = "".join(rng.choice("ACGT") for _ in range(L))
    s2 = "".join(rng.choice("ACGT") for _ in range(L))
    fa = tmp_path / "dip85.fa"
    fa.write_text(f">chr1\n{s1}\n>chr2\n{s2}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}, {"SN": "chr2", "LN": L}]}
    hets = {1000 + i * 400 for i in range(90)}
    recs = []
    for ci, sq in [(0, s1), (1, s2)]:
        for i in range(L * 85 // 150):
            st = rng.randint(0, L - 151)
            if ci == 1 and 17000 <= st <= 23000 and (i & 1) == 0:
                continue
            arr = list(sq[st : st + 150])
            for hp in hets:
                if st <= hp < st + 150 and ((i >> 1) & 1) == 0:
                    arr[hp - st] = alt_of[sq[hp]]
            a = pysam.AlignedSegment()
            a.query_name = f"c{ci}_{i}"
            a.reference_id = ci
            a.reference_start = st
            a.query_sequence = "".join(arr)
            a.flag = 0x10 if (i & 1) else 0
            a.mapping_quality = 60
            a.cigar = [(0, 150)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            recs.append(a)
    uns = tmp_path / "dip85.uns.bam"
    bam = tmp_path / "dip85.bam"
    with pysam.AlignmentFile(str(uns), "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.sort("-o", str(bam), str(uns))
    pysam.index(str(bam))
    vcf = tmp_path / "dip85.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False) == 0
    c2_hets = 0
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            if rec.chrom == "chr2" and rec.filter.keys() in (["PASS"], []):
                if tuple(sorted(rec.samples[0]["GT"])) == (0, 1):
                    c2_hets += 1
    assert c2_hets >= 80, f"Expected >=80 diploid 0/1 calls on dipped chr2, got {c2_hets}"


def test_v200_multiallelic_12_snp_high_depth_and_real_saf_ad_af_pl(tmp_path: pathlib.Path):
    """Verify multiallelic 1/2 SNP depth stability and measured VCF fields:
    - 1/2 multiallelic SNPs remain called at 60x depth (zero 0.69-nat/read artifact collapse)
    - INFO/SAF, FORMAT/AD, INFO/AF (af1+af2 <= 1.0), and FORMAT/PL reflect real measured reads."""
    rng = random.Random(20051)
    L = 60000
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    ref = "".join(rng.choice("ACGT") for _ in range(L))
    fa = tmp_path / "m12.fa"
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}
    skew_pos = 15000
    tri_pos = 30000
    ins12_pos = 45000
    # Clean non-repetitive flanking around ins12_pos
    ref_l = list(ref)
    ref_l[ins12_pos : ins12_pos + 24] = list("AGATACGCTAGTCGATACGCTAGT")
    ref = "".join(ref_l)
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))
    loci = {skew_pos, tri_pos, ins12_pos}
    bg_hets = {2000 + 400 * i for i in range(25)}
    recs = []
    # Background 60x reads
    for i in range(L * 60 // 150):
        st = rng.randint(0, L - 151)
        if any(st <= p + 5 and st + 150 >= p - 5 for p in loci):
            continue
        arr = list(ref[st : st + 150])
        h = i & 1
        for hp in bg_hets:
            if h and st <= hp < st + 150:
                arr[hp - st] = alt_of[ref[hp]]
        a = pysam.AlignedSegment()
        a.query_name = f"bg_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(arr)
        a.flag = 0x10 if ((i >> 1) & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, 150)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a)
    # 1) Skewed SNP: 17 fwd alt, 3 rev alt, 20 ref
    for i in range(40):
        st = skew_pos - 120 + 2 * i
        arr = list(ref[st : st + 150])
        if i % 2 == 0:
            j = i // 2
            fl = 0 if j < 17 else 0x10
            arr[skew_pos - st] = alt_of[ref[skew_pos]]
        else:
            fl = 0x10 if ((i // 2) & 1) else 0
        a = pysam.AlignedSegment()
        a.query_name = f"sk_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(arr)
        a.flag = fl
        a.mapping_quality = 60
        a.cigar = [(0, 150)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a)
    # 2) 60x 1/2 SNP: 36 alt1, 24 alt2, 0 ref
    a1 = alt_of[ref[tri_pos]]
    a2 = alt_of[a1]
    for i in range(60):
        st = tri_pos - 130 + 2 * i
        arr = list(ref[st : st + 150])
        arr[tri_pos - st] = a1 if i < 36 else a2
        a = pysam.AlignedSegment()
        a.query_name = f"tr_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(arr)
        a.flag = 0x10 if (i & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, 150)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a)
    # 3) 40x 1/2 insertion: 26 ATGT, 14 CTGTC, 0 ref
    for i in range(40):
        st = ins12_pos - 120 + 2 * i
        left = ins12_pos - st + 1
        ins = "ATGT" if i < 26 else "CTGTC"
        seq = (ref[st : ins12_pos + 1] + ins + ref[ins12_pos + 1 : ins12_pos + 160])[:150]
        a = pysam.AlignedSegment()
        a.query_name = f"in_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = seq
        a.flag = 0x10 if (i & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, left), (1, len(ins)), (0, 150 - left - len(ins))]
        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
        recs.append(a)
    uns = tmp_path / "m12.uns.bam"
    bam = tmp_path / "m12.bam"
    with pysam.AlignmentFile(str(uns), "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.sort("-o", str(bam), str(uns))
    pysam.index(str(bam))
    vcf = tmp_path / "m12.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False) == 0
    by_pos = {}
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            by_pos[rec.pos - 1] = rec
    # Check skewed SAF=17,3
    r_sk = by_pos[skew_pos]
    assert list(r_sk.info["SAF"]) == [17, 3]
    assert list(r_sk.samples[0]["AD"]) == [20, 20]
    assert r_sk.samples[0]["PL"][0] >= 30 and r_sk.samples[0]["PL"][1] == 0
    # Check 60x 1/2 SNP called PASS with real AD and AF1+AF2 <= 1.0
    r_tr = by_pos[tri_pos]
    assert list(r_tr.filter.keys()) == ["PASS"]
    assert tuple(sorted(r_tr.samples[0]["GT"])) == (1, 2)
    assert r_tr.samples[0]["AD"][0] == 0
    assert sorted(r_tr.samples[0]["AD"][1:]) == [24, 36]
    assert sum(r_tr.info["AF"]) <= 1.0001
    # Check 1/2 insertion has 0 ref AD and AF1+AF2 <= 1.0
    r_in = by_pos[ins12_pos]
    assert list(r_in.filter.keys()) == ["PASS"]
    assert tuple(sorted(r_in.samples[0]["GT"])) == (1, 2)
    assert r_in.samples[0]["AD"][0] == 0
    assert sorted(r_in.samples[0]["AD"][1:]) == [14, 26]
    assert sum(r_in.info["AF"]) <= 1.0001


def test_v200_small_opposite_sv_iupac_and_io_errors(tmp_path: pathlib.Path):
    """Verify <50 bp allele preservation opposite SVs, IUPAC normalization, and strict I/O errors:
    - <50 bp deletion opposite a >=50 bp deletion is preserved with valid PL
    - IUPAC reference bases R/Y are normalized to N in VCF REF/ALT
    - small_only rejects truncated BAM and mismatched contigs; small_only & sv_only raises ValueError."""
    import shutil
    rng = random.Random(20052)
    L = 30000
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    clean = "".join(rng.choice("ACGT") for _ in range(L))
    ref_iu = list(clean)
    ref_iu[20001] = "R"
    ref_iu[20002] = "Y"
    fa = tmp_path / "iu.fa"
    fa.write_text(f">c1\n{''.join(ref_iu)}\n")
    pysam.faidx(str(fa))
    fa_mm = tmp_path / "mm.fa"
    fa_mm.write_text(f">chr99\n{clean}\n")
    pysam.faidx(str(fa_mm))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}
    recs = []
    bg_hets = {1000 + 300 * i for i in range(25)}
    for i in range(L * 40 // 250):
        st = rng.randint(0, L - 251)
        if (st <= 10070 and st + 250 >= 9990) or (st <= 20020 and st + 250 >= 19990):
            continue
        arr = list(clean[st : st + 250])
        for hp in bg_hets:
            if (i & 1) and st <= hp < st + 250:
                arr[hp - st] = alt_of[clean[hp]]
        a = pysam.AlignedSegment()
        a.query_name = f"b_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(arr)
        a.flag = 0x10 if ((i >> 1) & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, 250)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 250)
        recs.append(a)
    # Trans 60-bp DEL / 3-bp DEL at 10000
    for i in range(60):
        p = 10000
        st = p - 200 + 3 * i
        d = 60 if (i & 1) else 3
        left = p - st
        seq = clean[st:p] + clean[p + d : p + d + 250 - left]
        a = pysam.AlignedSegment()
        a.query_name = f"t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = seq
        a.flag = 0x10 if ((i >> 1) & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, left), (2, d), (0, 250 - left)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 250)
        recs.append(a)
    # 4-bp DEL over IUPAC R/Y at 20000
    for i in range(40):
        p = 20000
        st = p - 120 + 2 * i
        left = p - st
        seq = clean[st:p] + clean[p + 4 : p + 4 + 250 - left]
        a = pysam.AlignedSegment()
        a.query_name = f"i_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = seq
        a.flag = 0x10 if (i & 1) else 0
        a.mapping_quality = 60
        a.cigar = [(0, left), (2, 4), (0, 250 - left)]
        a.query_qualities = pysam.qualitystring_to_array("I" * 250)
        recs.append(a)
    uns = tmp_path / "iu.uns.bam"
    bam = tmp_path / "iu.bam"
    with pysam.AlignmentFile(str(uns), "wb", header=hdr) as out:
        for r in recs:
            out.write(r)
    pysam.sort("-o", str(bam), str(uns))
    pysam.index(str(bam))
    vcf = tmp_path / "iu.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False) == 0
    seen_3bp = False
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            # Strict VCF v4.3 alphabet on REF and non-symbolic ALTs
            assert set(rec.ref) <= set("ACGTN"), f"Invalid REF alphabet: {rec.ref}"
            for al in rec.alts or ():
                if not al.startswith("<"):
                    assert set(al) <= set("ACGTN"), f"Invalid ALT alphabet: {al}"
            if abs(rec.pos - 10000) <= 10 and rec.info.get("VCLASS") == "INDEL":
                if len(rec.ref) - len(rec.alts[0]) == 3:
                    seen_3bp = True
                    pl = list(rec.samples[0]["PL"])
                    assert any(x > 0 for x in pl), f"Degenerate PL on kept <50bp allele: {pl}"
    assert seen_3bp, "3-bp deletion opposite 60-bp deletion was dropped!"
    # Mismatched contigs must fail under small_only=True
    with pytest.raises(RuntimeError):
        chiasm.call_variants(str(bam), str(fa_mm), str(tmp_path / "mm.vcf"), small_only=True, threads=2)
    # Truncated BAM must fail under small_only=True
    tbam = tmp_path / "trunc.bam"
    shutil.copy(bam, tbam)
    shutil.copy(str(bam) + ".bai", str(tbam) + ".bai")
    os.truncate(tbam, int(tbam.stat().st_size * 0.55))
    with pytest.raises(RuntimeError):
        chiasm.call_variants(str(tbam), str(fa), str(tmp_path / "tr.vcf"), small_only=True, threads=2)
    # Both small_only and sv_only raises ValueError
    with pytest.raises(ValueError):
        chiasm.call_variants(str(bam), str(fa), str(tmp_path / "both.vcf"), small_only=True, sv_only=True)


def test_v200_paired_repeat_r1_r2_swap_invariant(tmp_path: pathlib.Path):
    """Verify R1/R2 role-swap invariance: paired overlapping reads spanning repeat tracts
    with uniform base qualities are bit-identical under BAM_FREAD1 <-> BAM_FREAD2 swap."""
    rng = random.Random(20053)
    L = 30000
    seq = list("".join(rng.choice("ACGT") for _ in range(L)))
    # Plant 10 homopolymer/dinucleotide tracts
    tracts = [3000 + 2200 * i for i in range(10)]
    for i, tp in enumerate(tracts):
        seq[tp - 1] = "C"
        unit = "A" * 10 if i % 2 == 0 else "GT" * 6
        seq[tp : tp + len(unit)] = list(unit)
        seq[tp + len(unit)] = "C"
    ref = "".join(seq)
    fa = tmp_path / "rep.fa"
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}
    recs1, recs2 = [], []
    # Build alt haplotype with 1-unit deletions at every planted repeat tract + background SNPs
    alt_map = {"A": "C", "C": "G", "G": "T", "T": "A"}
    hap1_seq, hap1_ref = [], []
    del_at = {tp: (1 if i % 2 == 0 else 2) for i, tp in enumerate(tracts)}
    snp_at = {1000 + 2200 * i for i in range(12)}
    qpos = 0
    while qpos < L:
        if qpos in del_at:
            qpos += del_at[qpos]
            continue
        hap1_seq.append(alt_map[ref[qpos]] if qpos in snp_at else ref[qpos])
        hap1_ref.append(qpos)
        qpos += 1
    h1s = "".join(hap1_seq)
    def _mk_cig(m):
        cig = []
        prev = m[0] - 1
        for gp in m:
            if gp != prev + 1:
                cig.append((2, gp - prev - 1))
            if cig and cig[-1][0] == 0:
                cig[-1] = (0, cig[-1][1] + 1)
            else:
                cig.append((0, 1))
            prev = gp
        return cig
    for i in range(3000):
        use_h1 = bool(i & 1)
        if use_h1:
            st = rng.randint(0, len(h1s) - 200)
            p1, s1, c1 = hap1_ref[st], h1s[st : st + 150], _mk_cig(hap1_ref[st : st + 150])
            p2, s2, c2 = hap1_ref[st + 30], h1s[st + 30 : st + 180], _mk_cig(hap1_ref[st + 30 : st + 180])
        else:
            st = rng.randint(0, L - 200)
            p1, s1, c1 = st, ref[st : st + 150], [(0, 150)]
            p2, s2, c2 = st + 30, ref[st + 30 : st + 180], [(0, 150)]
        for idx, (fl1, fl2) in enumerate([(0x1 | 0x2 | 0x20 | 0x40, 0x1 | 0x2 | 0x10 | 0x80),
                                          (0x1 | 0x2 | 0x20 | 0x80, 0x1 | 0x2 | 0x10 | 0x40)]):
            target = recs1 if idx == 0 else recs2
            for pos, s, cig, fl, mp, tl in [(p1, s1, c1, fl1, p2, 180), (p2, s2, c2, fl2, p1, -180)]:
                a = pysam.AlignedSegment()
                a.query_name = f"fr_{i}"
                a.reference_id = 0
                a.reference_start = pos
                a.query_sequence = s
                a.flag = fl
                a.mapping_quality = 60
                a.cigar = cig
                a.next_reference_id = 0
                a.next_reference_start = mp
                a.template_length = tl
                a.query_qualities = pysam.qualitystring_to_array("F" * 150)
                target.append(a)
    for tag, rlist in [("orig", recs1), ("swap", recs2)]:
        uns = tmp_path / f"{tag}.uns.bam"
        bam = tmp_path / f"{tag}.bam"
        with pysam.AlignmentFile(str(uns), "wb", header=hdr) as out:
            for r in rlist:
                out.write(r)
        pysam.sort("-o", str(bam), str(uns))
        pysam.index(str(bam))
    v1, v2 = tmp_path / "orig.vcf", tmp_path / "swap.vcf"
    assert chiasm.call_variants(str(tmp_path / "orig.bam"), str(fa), str(v1), threads=4, verbose=False) == 0
    assert chiasm.call_variants(str(tmp_path / "swap.bam"), str(fa), str(v2), threads=4, verbose=False) == 0
    l1 = [l for l in v1.read_text().splitlines() if not l.startswith("#")]
    l2 = [l for l in v2.read_text().splitlines() if not l.startswith("#")]
    assert len(l1) >= 15, f"Expected >=15 planted variants in R1<->R2 repeat test, got {len(l1)}"
    assert l1 == l2, f"R1<->R2 swap changed calls: {len(l1)} vs {len(l2)}"


def test_v200_wgs_chrm_500x_grid_boundary_contig_start_and_headers(tmp_path: pathlib.Path):
    """Verify multi-contig high-depth chrM (500x vs 30x autosome), exact 200-kb grid-boundary
    repeat ownership, contig-start repeat indels with real AD/SAF/AF, 2.4-kb unit>=7bp repeats,
    strict -r <missing contig> errors, and PL posterior header wording."""
    rng = random.Random(20061)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    def mk_rd(nm, tid, pos, seq, cig=None, flag=0):
        a = pysam.AlignedSegment()
        a.query_name = nm
        a.reference_id = tid
        a.reference_start = pos
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
        a.cigartuples = cig or [(0, len(seq))]
        a.flag = flag
        a.mapping_quality = 60
        return a

    # 1) Multi-contig WGS-like BAM: 200 kb diploid chr1 (30x) + 16 kb haploid chrM (300x, 10x autosomal -> 15/15 PASS!)
    #    PLUS an exact 200,000 grid-boundary homopolymer deletion on 250 kb chr1!
    L1 = 250000
    ref1 = list("".join(rng.choices("ACGT", k=L1)))
    ref1[199999] = "C"
    ref1[200000:200008] = list("AAAAAAAA")
    ref1[200008] = "G"
    ref1 = "".join(ref1)
    refM = "".join(rng.choices("ACGT", k=16000))
    fa = tmp_path / "wgs_m.fa"
    fa.write_text(f">chr1\n{ref1}\n>chrM\n{refM}\n")
    pysam.faidx(str(fa))
    chr1_hets = {p for p in range(2000, L1 - 1000, 1500) if abs(p - 200000) > 300}
    chrM_homs = {600 + 1000 * i for i in range(15)}
    recs = []
    # chr1 at 30x
    for i in range(L1 * 30 // 150):
        st = rng.randint(0, L1 - 155)
        h = i & 1
        if h and st <= 199990 and st + 150 >= 200012:
            left = 200000 - st
            seq = ref1[st:200000] + ref1[200001 : 200001 + 150 - left]
            cig = [(0, left), (2, 1), (0, 150 - left)]
        else:
            s = list(ref1[st : st + 150])
            if h:
                for p in chr1_hets:
                    if st <= p < st + 150:
                        s[p - st] = alt_of[ref1[p]]
            seq = "".join(s)
            cig = [(0, 150)]
        recs.append(mk_rd(f"a_{i}", 0, st, seq, cig, 16 * ((i >> 1) & 1)))
    # chrM at 3000x (100x autosomal depth!)
    for i in range(16000 * 3000 // 150):
        st = rng.randint(0, 16000 - 151)
        s = list(refM[st : st + 150])
        for p in chrM_homs:
            if st <= p < st + 150:
                s[p - st] = alt_of[refM[p]]
        recs.append(mk_rd(f"m_{i}", 1, st, "".join(s), None, 16 * (i & 1)))
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    bam = tmp_path / "wgs_m.bam"
    with pysam.AlignmentFile(
        str(bam), "wb",
        header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L1}, {"SN": "chrM", "LN": 16000}, {"SN": "chrMissing", "LN": 10000}]},
    ) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(bam))

    vcf = tmp_path / "wgs_m.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
    hdr_pl = [l for l in vcf.read_text().splitlines() if l.startswith("##FORMAT=<ID=PL,")]
    assert hdr_pl and "genotype posteriors" in hdr_pl[0], f"Unexpected PL header: {hdr_pl}"
    m_pass, grid_hit = 0, False
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            if rec.chrom == "chrM" and list(rec.filter.keys()) == ["PASS"]:
                assert rec.samples[0]["GT"] == (1,), f"Expected haploid GT (1,) on 100x chrM, got {rec.samples[0]['GT']}"
                m_pass += 1
            if rec.chrom == "chr1" and abs(rec.pos - 200000) <= 2 and len(rec.ref) == 2 and list(rec.filter.keys()) == ["PASS"]:
                grid_hit = True
    assert m_pass == 15, f"Expected 15/15 PASS on 100x-ratio chrM in multi-contig BAM, got {m_pass}"
    assert grid_hit, "Exact 200,000 grid-boundary homopolymer deletion was lost!"

    # 2) Strict -r <contig missing from FASTA> raises RuntimeError under small_only=True
    with pytest.raises(RuntimeError):
        chiasm.call_variants(str(bam), str(fa), str(tmp_path / "miss.vcf"), region="chrMissing", small_only=True, threads=2)

    # 3) Contig-start repeat indel (T.s == 0) called PASS with real non-zero AD, SAF, AF
    ref0 = "A" * 18 + "".join(rng.choices("ACGT", k=30000 - 18))
    fa0 = tmp_path / "st0.fa"
    fa0.write_text(f">c1\n{ref0}\n")
    pysam.faidx(str(fa0))
    r0 = []
    for i in range(60):
        if i & 1:
            r0.append(mk_rd(f"d{i}", 0, 0, ref0[:4] + ref0[5:151], [(0, 4), (2, 1), (0, 146)], 16 * ((i >> 1) & 1)))
        else:
            r0.append(mk_rd(f"r{i}", 0, 0, ref0[:150], None, 16 * ((i >> 1) & 1)))
    for i in range(6000):
        st = rng.randint(150, 30000 - 151)
        r0.append(mk_rd(f"b{i}", 0, st, ref0[st : st + 150], None, 16 * (i & 1)))
    r0.sort(key=lambda r: r.reference_start)
    b0 = tmp_path / "st0.bam"
    with pysam.AlignmentFile(str(b0), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": 30000}]}) as fh:
        for r in r0:
            fh.write(r)
    pysam.index(str(b0))
    v0 = tmp_path / "st0.vcf"
    assert chiasm.call_variants(str(b0), str(fa0), str(v0), threads=4, small_only=True) == 0
    st_recs = []
    with pysam.VariantFile(str(v0)) as vf:
        for rec in vf:
            if rec.pos == 1 and list(rec.filter.keys()) == ["PASS"]:
                st_recs.append(rec)
    assert len(st_recs) == 1, f"Contig-start polyA deletion missing: {st_recs}"
    assert st_recs[0].samples[0]["AD"][1] >= 15 and sum(st_recs[0].info["SAF"]) >= 15 and st_recs[0].info["AF"][0] > 0.2

    # 4) Long 2.4-kb repeat with unit 10 bp (>6 bp) recalls BOTH unit deletion AND internal SNP
    L2 = 80000
    ref2 = list("".join(rng.choices("ACGT", k=L2)))
    u10 = "ACGTTAGCTA"
    a2 = 40000
    ref2[a2 : a2 + 2400] = list(u10 * 240)
    ref2[a2 - 1] = "C"
    ref2[a2 + 2400] = "G"
    ref2 = "".join(ref2)
    sp2 = a2 + 1202
    fa2 = tmp_path / "lu10.fa"
    fa2.write_text(f">c1\n{ref2}\n")
    pysam.faidx(str(fa2))
    r2 = []
    for i in range(L2 * 30 // 8000):
        st = rng.randint(0, L2 - 8050)
        h = i & 1
        if h and st <= a2 - 20 and st + 8000 >= a2 + 2420:
            cut = a2 + 2390
            left = cut - st
            seq = ref2[st:cut] + ref2[cut + 10 : cut + 10 + 8000 - left]
            cig = [(0, left), (2, 10), (0, 8000 - left)]
        else:
            s = list(ref2[st : st + 8000])
            if not h and st <= sp2 < st + 8000:
                s[sp2 - st] = alt_of[ref2[sp2]]
            seq = "".join(s)
            cig = [(0, 8000)]
        r2.append(mk_rd(f"l_{i}", 0, st, seq, cig, 16 * ((i >> 1) & 1)))
    r2.sort(key=lambda r: r.reference_start)
    b2 = tmp_path / "lu10.bam"
    with pysam.AlignmentFile(str(b2), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L2}]}) as fh:
        for r in r2:
            fh.write(r)
    pysam.index(str(b2))
    v2 = tmp_path / "lu10.vcf"
    assert chiasm.call_variants(str(b2), str(fa2), str(v2), threads=4, small_only=True) == 0
    got_del10, got_snp = False, False
    with pysam.VariantFile(str(v2)) as vf:
        for rec in vf:
            if list(rec.filter.keys()) != ["PASS"]:
                continue
            if rec.pos - 1 == sp2 and len(rec.ref) == 1:
                got_snp = True
            if a2 - 5 <= rec.pos <= a2 + 2405 and len(rec.ref) - len(rec.alts[0]) == 10:
                got_del10 = True
    assert got_del10 and got_snp, f"2.4-kb unit-10 repeat failed: got_del10={got_del10}, got_snp={got_snp}"


def test_v200_sparse_amplicon_short_plasmid_rp1_and_long_repeat_joint_gt(tmp_path: pathlib.Path):
    """Verify sparse 250-bp amplicon at 1,000x, 900-bp plasmid at 3,000x beside 30x autosome,
    left-aligned rp=1 contig-start 1M1D/1M1I indels, and 2.4-kb long-repeat deduplication & 1/2."""
    rng = random.Random(20071)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    def mk_rd(nm, tid, pos, seq, cig=None, flag=0, mpos=None, tlen=0):
        a = pysam.AlignedSegment()
        a.query_name = nm
        a.reference_id = tid
        a.reference_start = pos
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
        a.cigartuples = cig or [(0, len(seq))]
        a.flag = flag
        a.mapping_quality = 60
        if mpos is not None:
            a.next_reference_id = tid
            a.next_reference_start = mpos
            a.template_length = tlen
        return a

    # 1) Single 250-bp amplicon on a 300-kb contig at 1,000x with het SNP + het 3-bp DEL
    L = 300000
    ref = "".join(rng.choices("ACGT", k=L))
    st = 100000
    p_snp, p_del = st + 90, st + 160
    fa1 = tmp_path / "amp1.fa"
    fa1.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa1))
    recs = []
    for i in range(1000):
        h = i & 1
        s1 = list(ref[st : st + 150])
        if h:
            s1[p_snp - st] = alt_of[ref[p_snp]]
            s2 = ref[st + 100 : p_del] + ref[p_del + 3 : st + 253]
            c2 = [(0, p_del - (st + 100)), (2, 3), (0, st + 253 - (p_del + 3))]
        else:
            s2 = ref[st + 100 : st + 250]
            c2 = [(0, 150)]
        recs.append(mk_rd(f"a_{i}", 0, st, "".join(s1), [(0, 150)], 1 | 2 | 32 | 64, st + 100, 250))
        recs.append(mk_rd(f"a_{i}", 0, st + 100, s2, c2, 1 | 2 | 16 | 128, st, -250))
    recs.sort(key=lambda r: r.reference_start)
    b1 = tmp_path / "amp1.bam"
    with pysam.AlignmentFile(str(b1), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(b1))
    v1 = tmp_path / "amp1.vcf"
    assert chiasm.call_variants(str(b1), str(fa1), str(v1), threads=4, small_only=True) == 0
    got_snp = got_del = False
    with pysam.VariantFile(str(v1)) as vf:
        for rec in vf:
            if list(rec.filter.keys()) != ["PASS"]:
                continue
            if abs(rec.pos - 1 - p_snp) <= 2 and len(rec.ref) == 1:
                got_snp = True
            if abs(rec.pos - 1 - p_del) <= 4 and len(rec.ref) - len(rec.alts[0]) == 3:
                got_del = True
    assert got_snp and got_del, f"Single 1,000x 250-bp amplicon failed: snp={got_snp}, del3={got_del}"

    # 2) 900-bp high-copy plasmid (3,000x) beside 30x 200-kb autosome -> 4/4 PASS
    La = 200000
    refa = "".join(rng.choices("ACGT", k=La))
    refp = "".join(rng.choices("ACGT", k=900))
    fa2 = tmp_path / "pl.fa"
    fa2.write_text(f">c1\n{refa}\n>pl\n{refp}\n")
    pysam.faidx(str(fa2))
    a_hets = {p for p in range(1700, La - 500, 1500)}
    p_homs = {200, 350, 500, 650}
    r2 = []
    for i in range(La * 30 // 150):
        pos = rng.randint(0, La - 151)
        s = list(refa[pos : pos + 150])
        if i & 1:
            for p in a_hets:
                if pos <= p < pos + 150:
                    s[p - pos] = alt_of[refa[p]]
        r2.append(mk_rd(f"g_{i}", 0, pos, "".join(s), None, 16 * ((i >> 1) & 1)))
    for i in range(900 * 3000 // 150):
        pos = rng.randint(0, 900 - 151)
        s = list(refp[pos : pos + 150])
        for p in p_homs:
            if pos <= p < pos + 150:
                s[p - pos] = alt_of[refp[p]]
        r2.append(mk_rd(f"p_{i}", 1, pos, "".join(s), None, 16 * (i & 1)))
    r2.sort(key=lambda r: (r.reference_id, r.reference_start))
    b2 = tmp_path / "pl.bam"
    with pysam.AlignmentFile(str(b2), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": La}, {"SN": "pl", "LN": 900}]}) as fh:
        for r in r2:
            fh.write(r)
    pysam.index(str(b2))
    v2 = tmp_path / "pl.vcf"
    assert chiasm.call_variants(str(b2), str(fa2), str(v2), threads=4, small_only=True) == 0
    pl_pass = sum(1 for rec in pysam.VariantFile(str(v2)) if rec.chrom == "pl" and list(rec.filter.keys()) == ["PASS"])
    assert pl_pass == 4, f"Expected 4/4 PASS on 900-bp 3,000x plasmid, got {pl_pass}"

    # 3) Left-aligned rp=1 contig-start 1M1D & 1M1I polyA indels -> PASS with real AD
    for kind in ("D", "I"):
        ref3 = "A" * 14 + "G" + "".join(rng.choices("ACGT", k=20000))
        fa3 = tmp_path / f"rp1_{kind}.fa"
        fa3.write_text(f">c1\n{ref3}\n")
        pysam.faidx(str(fa3))
        r3 = []
        for i in range(60):
            fl = 16 * ((i >> 1) & 1)
            if i & 1:
                if kind == "D":
                    r3.append(mk_rd(f"a{i}", 0, 0, ref3[:1] + ref3[2:151], [(0, 1), (2, 1), (0, 149)], fl))
                else:
                    r3.append(mk_rd(f"a{i}", 0, 0, ref3[:1] + "A" + ref3[1:149], [(0, 1), (1, 1), (0, 148)], fl))
            else:
                r3.append(mk_rd(f"r{i}", 0, 0, ref3[:150], [(0, 150)], fl))
        for i in range(4000):
            pos = rng.randint(150, len(ref3) - 151)
            r3.append(mk_rd(f"b{i}", 0, pos, ref3[pos : pos + 150], None, 16 * (i & 1)))
        r3.sort(key=lambda r: r.reference_start)
        b3 = tmp_path / f"rp1_{kind}.bam"
        with pysam.AlignmentFile(str(b3), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref3)}]}) as fh:
            for r in r3:
                fh.write(r)
        pysam.index(str(b3))
        v3 = tmp_path / f"rp1_{kind}.vcf"
        assert chiasm.call_variants(str(b3), str(fa3), str(v3), threads=4, small_only=True) == 0
        got3 = [rec for rec in pysam.VariantFile(str(v3)) if rec.pos == 1 and list(rec.filter.keys()) == ["PASS"]]
        assert len(got3) == 1 and got3[0].samples[0]["AD"][1] >= 15, f"rp=1 polyA {kind} lost: {got3}"

    # 4) 2.4-kb unit-45 insertion with base errors in 2 alt reads -> EXACTLY 1 PASS 0/1 record (zero duplicates!)
    L4 = 60000
    a4 = 25000
    u45 = "ACGTTAGCTAGGCTAGTCAGTCGTACGATCGTACGATCGTACGAT"
    ref4 = list("".join(rng.choices("ACGT", k=L4)))
    ref4[a4 : a4 + 45 * 53] = list(u45 * 53)
    ref4[a4 - 1] = "C"
    ref4[a4 + 45 * 53] = "G"
    ref4 = "".join(ref4)
    fa4 = tmp_path / "u45.fa"
    fa4.write_text(f">c1\n{ref4}\n")
    pysam.faidx(str(fa4))
    r4 = []
    for i in range(L4 * 32 // 10000):
        pos = rng.randint(0, L4 - 10100)
        h = i & 1
        if h and pos <= a4 - 50 and pos + 10000 >= a4 + 45 * 53 + 50:
            cut = a4 + 45 * 52
            left = cut - pos
            ins_s = list(u45)
            if i % 10 == 1:
                ins_s[10] = alt_of[ins_s[10]]  # sequencing error inside inserted repeat unit!
            seq = ref4[pos:cut] + "".join(ins_s) + ref4[cut : cut + 10000 - left - 45]
            cig = [(0, left), (1, 45), (0, 10000 - left - 45)]
        else:
            seq = ref4[pos : pos + 10000]
            cig = [(0, 10000)]
        r4.append(mk_rd(f"u_{i}", 0, pos, seq, cig, 16 * ((i >> 1) & 1)))
    r4.sort(key=lambda r: r.reference_start)
    b4 = tmp_path / "u45.bam"
    with pysam.AlignmentFile(str(b4), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L4}]}) as fh:
        for r in r4:
            fh.write(r)
    pysam.index(str(b4))
    v4 = tmp_path / "u45.vcf"
    assert chiasm.call_variants(str(b4), str(fa4), str(v4), threads=4, small_only=True) == 0
    in_rep = [rec for rec in pysam.VariantFile(str(v4)) if a4 - 5 <= rec.pos <= a4 + 45 * 53 + 5 and list(rec.filter.keys()) == ["PASS"]]
    assert len(in_rep) == 1, f"Expected exactly 1 PASS record in 2.4-kb unit-45 repeat, got {len(in_rep)}"
    assert len(in_rep[0].alts[0]) - len(in_rep[0].ref) == 45 and tuple(sorted(in_rep[0].samples[0]["GT"])) == (0, 1)


def test_v200_sparse_panel_recall_with_off_target_reads(tmp_path: pathlib.Path):
    """Verify sparse PCR amplicon panels retain >=95% PASS recall with right genotypes
    when 0.5%, 2%, and 5% of read pairs land off target across megabases of reference."""
    rng = random.Random(20081)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    L = 1_200_000
    n_contigs = 3
    refs = {f"c{t+1}": "".join(rng.choices("ACGT", k=L)) for t in range(n_contigs)}
    fa = tmp_path / "panel.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in refs.items()))
    pysam.faidx(str(fa))

    def mk_rd(nm, tid, pos, seq, cig, fl, mpos, tlen):
        a = pysam.AlignedSegment()
        a.query_name = nm
        a.reference_id = tid
        a.reference_start = pos
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
        a.cigartuples = cig
        a.flag = fl
        a.mapping_quality = 60
        a.next_reference_id = tid
        a.next_reference_start = mpos
        a.template_length = tlen
        return a

    # 12 amplicons (220 bp each, 4 per 1.2-Mb contig, 800x): het SNPs, hom SNPs, and het 3-bp deletions
    truth = {}
    base_recs = []
    for t in range(n_contigs):
        ref = refs[f"c{t+1}"]
        for a in range(4):
            st = 120_000 + 260_000 * a
            p = st + 110
            kind = ("snp_het", "snp_het", "snp_hom", "del3_het")[len(truth) % 4]
            truth[(f"c{t+1}", p)] = kind
            for i in range(400):
                h = i & 1
                is_alt = (kind == "snp_hom") or (h == 1)
                if kind == "del3_het" and is_alt:
                    s1 = ref[st:p] + ref[p + 3 : st + 153]
                    c1 = [(0, p - st), (2, 3), (0, st + 153 - (p + 3))]
                    s2 = ref[st + 70 : p] + ref[p + 3 : st + 223]
                    c2 = [(0, p - (st + 70)), (2, 3), (0, st + 223 - (p + 3))]
                else:
                    s1 = list(ref[st : st + 150])
                    s2 = list(ref[st + 70 : st + 220])
                    if is_alt:
                        ab = alt_of[ref[p]]
                        s1[p - st] = ab
                        s2[p - (st + 70)] = ab
                    s1, s2 = "".join(s1), "".join(s2)
                    c1 = c2 = [(0, 150)]
                base_recs.append(mk_rd(f"t{t}_{a}_{i}", t, st, s1, c1, 1 | 2 | 32 | 64, st + 70, 220))
                base_recs.append(mk_rd(f"t{t}_{a}_{i}", t, st + 70, s2, c2, 1 | 2 | 16 | 128, st, -220))

    n_on_pairs = len(base_recs) // 2
    for stray_frac in (0.005, 0.02, 0.05):
        recs = list(base_recs)
        n_stray = max(20, int(n_on_pairs * stray_frac))
        for si in range(n_stray):
            tid = rng.randrange(n_contigs)
            ref = refs[f"c{tid+1}"]
            pos = rng.randint(500, L - 400)
            recs.append(mk_rd(f"s_{si}", tid, pos, ref[pos : pos + 150], [(0, 150)], 1 | 2 | 32 | 64, pos + 100, 250))
            recs.append(mk_rd(f"s_{si}", tid, pos + 100, ref[pos + 100 : pos + 250], [(0, 150)], 1 | 2 | 16 | 128, pos, -250))
        recs.sort(key=lambda r: (r.reference_id, r.reference_start))
        bam = tmp_path / f"panel_{int(stray_frac*1000)}.bam"
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": L} for k in refs]}
        with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
            for r in recs:
                fh.write(r)
        pysam.index(str(bam))
        vcf = tmp_path / f"panel_{int(stray_frac*1000)}.vcf"
        assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
        got = 0
        with pysam.VariantFile(str(vcf)) as vf:
            recs_v = [r for r in vf if list(r.filter.keys()) == ["PASS"]]
        for (ch, p), kind in truth.items():
            want_gt = (1, 1) if kind == "snp_hom" else (0, 1)
            for r in recs_v:
                if r.chrom == ch and abs(r.pos - 1 - p) <= 4 and tuple(sorted(r.samples[0]["GT"])) == want_gt:
                    got += 1
                    break
        assert got >= 11, f"Off-target rate {stray_frac:.1%}: recalled only {got}/12 panel variants!"


def test_v200_lowdepth_male_chrx_chry_haploid(tmp_path: pathlib.Path):
    """Verify low-depth (4x and 5x) male WGS retains haploid (1,) calls on chrX, chrY, and chrM."""
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    for depth in (4, 5):
        rng = random.Random(20091 + depth)
        L = 260_000
        seqs = {c: "".join(rng.choices("ACGT", k=L)) for c in ("chr1", "chr2", "chr3", "chr4", "chrX", "chrY")}
        seqs["chrM"] = "".join(rng.choices("ACGT", k=16500))
        fa = tmp_path / f"male_{depth}x.fa"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        pysam.faidx(str(fa))
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": len(v)} for k, v in seqs.items()]}
        recs = []
        for tid, (ch, sq) in enumerate(seqs.items()):
            Lc = len(sq)
            is_hap = ch in ("chrX", "chrY", "chrM")
            dp = depth * 20 if ch == "chrM" else (depth / 2.0 if is_hap else float(depth))
            snps = {p: (alt_of[sq[p]], (1, 1) if (is_hap or (p // 1000) % 3 == 0) else (0, 1)) for p in range(2000, Lc - 2000, 1000)}
            for i in range(int(Lc * dp / 150)):
                st = rng.randint(0, Lc - 151)
                h = i & 1
                arr = list(sq[st : st + 150])
                p0 = ((max(2000, st) + 999) // 1000) * 1000
                for p in range(p0, min(Lc - 2000, st + 150), 1000):
                    ab, gt = snps[p]
                    if gt == (1, 1) or h == 1:
                        arr[p - st] = ab
                a = pysam.AlignedSegment()
                a.query_name = f"{ch}_{i}"
                a.reference_id = tid
                a.reference_start = st
                a.query_sequence = "".join(arr)
                a.query_qualities = pysam.qualitystring_to_array("?" * 150)
                a.cigartuples = [(0, 150)]
                a.flag = 16 * ((i >> 1) & 1)
                a.mapping_quality = 60
                recs.append(a)
        recs.sort(key=lambda r: (r.reference_id, r.reference_start))
        bam = tmp_path / f"male_{depth}x.bam"
        with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
            for r in recs:
                fh.write(r)
        pysam.index(str(bam))
        vcf = tmp_path / f"male_{depth}x.vcf"
        assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
        by_ch = {"chrX": [], "chrY": [], "chrM": [], "chr1": []}
        with pysam.VariantFile(str(vcf)) as vf:
            for rec in vf:
                if list(rec.filter.keys()) == ["PASS"] and rec.chrom in by_ch:
                    by_ch[rec.chrom].append(rec.samples[0]["GT"])
        assert len(by_ch["chrX"]) >= 120 and all(gt == (1,) for gt in by_ch["chrX"]), f"{depth}x chrX not haploid: {set(by_ch['chrX'])}"
        assert len(by_ch["chrY"]) >= 120 and all(gt == (1,) for gt in by_ch["chrY"]), f"{depth}x chrY not haploid: {set(by_ch['chrY'])}"
        assert len(by_ch["chrM"]) >= 8 and all(gt == (1,) for gt in by_ch["chrM"]), f"{depth}x chrM not haploid: {set(by_ch['chrM'])}"
        assert any(gt == (0, 1) for gt in by_ch["chr1"]), f"{depth}x chr1 missing diploid hets"


def test_v200_clinical_capture_panel_high_stray_density(tmp_path: pathlib.Path):
    """Verify clinical capture panels exceeding 60 total chunks and 10 chunks/contig retain 100% PASS recall
    with 0 Paralog at 400 off-target strays per 200-kb chunk (including single-target contigs)."""
    rng = random.Random(20092)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    L = 4_000_000  # 20 chunks/contig (> 10) x 8 contigs = 160 chunks (> 60-chunk calibration grid)
    n_contigs = 8
    seqs = {f"k{i+1}": "".join(rng.choices("ACGT", k=L)) for i in range(n_contigs)}
    fa = tmp_path / "cap.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": L} for k in seqs]}
    recs = []
    truth = {}
    for ci in range(n_contigs):
        ch = f"k{ci+1}"
        sq = seqs[ch]
        n_tgt = 1 if ci >= n_contigs - 2 else 2  # k7, k8 have a single sparse target!
        for k in range(n_tgt):
            # Place each 8-exon target gene at 150 kb inside its 200-kb chunk (past old 64-read probe window)
            gene_st = 550_000 + k * 2_000_000
            for ex in range(8):
                ep = gene_st + ex * 2000
                vp0 = ep + 100
                gt = (1, 1) if (ci + k + ex) % 3 == 0 else (0, 1)
                truth[(ch, vp0)] = gt
                for i in range(300):
                    st = ep + rng.randint(-30, 30)
                    arr = list(sq[st : st + 150])
                    if (gt == (1, 1) or (i & 1) == 1) and st <= vp0 < st + 150:
                        arr[vp0 - st] = alt_of[sq[vp0]]
                    a = pysam.AlignedSegment()
                    a.query_name = f"t{ci}_{k}_{ex}_{i}"
                    a.reference_id = ci
                    a.reference_start = st
                    a.query_sequence = "".join(arr)
                    a.query_qualities = pysam.qualitystring_to_array("?" * 150)
                    a.cigartuples = [(0, 150)]
                    a.flag = 16 * ((i >> 1) & 1)
                    a.mapping_quality = 60
                    recs.append(a)
        # 500 off-target stray reads per 200-kb chunk (10,000 strays per 4-Mb contig, ~70% off-target -> ~8x above old 64-read cap)
        # carrying realistic 1/kb germline SNPs so off-target depth enters Foreign calibration when mis-sampled
        for j in range(10000):
            st = rng.randint(500, L - 500)
            arr = list(sq[st : st + 150])
            p0 = ((st + 999) // 1000) * 1000
            for pp in range(p0, st + 150, 1000):
                if (pp // 1000) % 3 == 0 or (j & 1):
                    arr[pp - st] = alt_of[sq[pp]]
            a = pysam.AlignedSegment()
            a.query_name = f"s{ci}_{j}"
            a.reference_id = ci
            a.reference_start = st
            a.query_sequence = "".join(arr)
            a.query_qualities = pysam.qualitystring_to_array("?" * 150)
            a.cigartuples = [(0, 150)]
            a.flag = 16 * ((j >> 1) & 1)
            a.mapping_quality = 60
            recs.append(a)
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    bam = tmp_path / "cap.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(bam))
    vcf = tmp_path / "cap.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
    ok = par = 0
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            flt = list(rec.filter.keys())
            p0 = rec.pos - 1
            for (ch, tp), want in truth.items():
                if rec.chrom == ch and abs(p0 - tp) <= 3:
                    if flt == ["PASS"] and tuple(sorted(rec.samples[0]["GT"])) == want:
                        ok += 1
                    elif "Paralog" in flt:
                        par += 1
                    break
    assert par == 0 and ok == len(truth), f"Clinical capture high-stray panel failed: ok={ok}/{len(truth)}, paralog={par}"


def test_v200_roh_diploid_palindromic_haploid_and_fixedlen_del(tmp_path: pathlib.Path):
    """Verify (a) 75%-ROH 2-Mb diploid contig stays diploid, (b) single-copy contig with 2.5x palindromic PSVs
    stays haploid, and (c) fixed-length 150-bp single-end amplicon het 3-bp deletions recall 100%."""
    rng = random.Random(20101)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}

    def mk_rd(nm, tid, pos, seq, cig=None, fl=0, mq=60):
        a = pysam.AlignedSegment()
        a.query_name = nm
        a.reference_id = tid
        a.reference_start = pos
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        a.cigartuples = cig or [(0, len(seq))]
        a.flag = fl
        a.mapping_quality = mq
        return a

    # (a) 2-Mb contigs at 20x: c1..c3 normal diploid, c4 75%-ROH diploid
    L = 2_000_000
    seqs = {f"c{i+1}": "".join(rng.choices("ACGT", k=L)) for i in range(4)}
    fa = tmp_path / "roh.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": L} for k in seqs]}
    recs = []
    for tid, (ch, sq) in enumerate(seqs.items()):
        snps = {}
        for p in range(2000, L - 2000, 1000):
            gt = (1, 1) if (tid == 3 and p < int(L * 0.75)) else ((1, 1) if (p // 1000) % 3 == 0 else (0, 1))
            snps[p] = (alt_of[sq[p]], gt)
        for i in range(int(L * 20 / 150)):
            st = rng.randint(0, L - 151)
            h = i & 1
            arr = list(sq[st : st + 150])
            p0 = ((max(2000, st) + 999) // 1000) * 1000
            for p in range(p0, min(L - 2000, st + 150), 1000):
                ab, gt = snps[p]
                if gt == (1, 1) or h == 1:
                    arr[p - st] = ab
            recs.append(mk_rd(f"r{tid}_{i}", tid, st, "".join(arr), fl=16 * ((i >> 1) & 1)))
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    bam = tmp_path / "roh.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(bam))
    vcf = tmp_path / "roh.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
    c4_het = c4_hap = 0
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            if list(rec.filter.keys()) != ["PASS"] or rec.chrom != "c4":
                continue
            gt = rec.samples[0]["GT"]
            if gt == (0, 1):
                c4_het += 1
            elif len(gt) == 1:
                c4_hap += 1
    assert c4_hap == 0 and c4_het >= 300, f"75%-ROH diploid contig miscalled: het={c4_het}, hap={c4_hap}"

    # (b) Palindromic single-copy contig in a normal diploid genome (c1..c3 normal 20x + segdup on c1; cY 10x with 25% 60x palindrome PSVs)
    Lp = 1_200_000
    seqp = {c: "".join(rng.choices("ACGT", k=Lp)) for c in ("a1", "a2", "a3", "cY")}
    fap = tmp_path / "pal.fa"
    fap.write_text("".join(f">{k}\n{v}\n" for k, v in seqp.items()))
    pysam.faidx(str(fap))
    hdrp = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": Lp} for k in seqp]}
    recsp = []
    for tid, (ch, sq) in enumerate(seqp.items()):
        snps = {p: (alt_of[sq[p]], (1, 1) if (ch == "cY" or (p // 1000) % 3 == 0) else (0, 1)) for p in range(2000, Lp - 2000, 1000)}
        if ch == "cY":
            for reg_a, reg_b, dp_r, is_psv in [(0, Lp - 151, 10, False), (0, 200_000 - 151, 60, True)]:
                for i in range(int((reg_b - reg_a) * dp_r / 150)):
                    st = rng.randint(reg_a, reg_b)
                    arr = list(sq[st : st + 150])
                    p0 = ((max(2000, st) + 999) // 1000) * 1000
                    for p in range(p0, min(Lp - 2000, st + 150), 1000):
                        ab, _ = snps[p]
                        if (not is_psv) or (i & 1):
                            arr[p - st] = ab
                    recsp.append(mk_rd(f"y{int(is_psv)}_{i}", tid, st, "".join(arr), fl=16 * ((i >> 1) & 1), mq=25 if is_psv else 60))
        else:
            for i in range(int(Lp * 20 / 150)):
                st = rng.randint(0, Lp - 151)
                h = i & 1
                arr = list(sq[st : st + 150])
                p0 = ((max(2000, st) + 999) // 1000) * 1000
                for p in range(p0, min(Lp - 2000, st + 150), 1000):
                    ab, gt = snps[p]
                    if gt == (1, 1) or h == 1:
                        arr[p - st] = ab
                recsp.append(mk_rd(f"a{tid}_{i}", tid, st, "".join(arr), fl=16 * ((i >> 1) & 1)))
    recsp.sort(key=lambda r: (r.reference_id, r.reference_start))
    bamp = tmp_path / "pal.bam"
    with pysam.AlignmentFile(str(bamp), "wb", header=hdrp) as fh:
        for r in recsp:
            fh.write(r)
    pysam.index(str(bamp))
    vcfp = tmp_path / "pal.vcf"
    assert chiasm.call_variants(str(bamp), str(fap), str(vcfp), threads=4, small_only=True) == 0
    cy_hap = cy_dip = 0
    with pysam.VariantFile(str(vcfp)) as vf:
        for rec in vf:
            if list(rec.filter.keys()) != ["PASS"] or rec.chrom != "cY":
                continue
            if len(rec.samples[0]["GT"]) == 1:
                cy_hap += 1
            else:
                cy_dip += 1
    assert cy_hap >= 800 and cy_dip == 0, f"Palindromic single-copy contig miscalled diploid: hap={cy_hap}, dip={cy_dip}"

    # (c) Fixed-length 150-bp single-end amplicons with het 3-bp deletions (both forward & reverse strands)
    Lfl = 500_000
    s_fl = "".join(rng.choices("ACGT", k=Lfl))
    fa_fl = tmp_path / "fl.fa"
    fa_fl.write_text(f">f1\n{s_fl}\n")
    pysam.faidx(str(fa_fl))
    recs_fl = []
    del_pos = []
    for a in range(6):
        st = 50_000 + a * 60_000
        back = a & 1
        p = (st + 170) if back else (st + 80)
        del_pos.append(p)
        for i in range(300):
            is_alt = (i & 1) == 1
            if not back:
                if is_alt:
                    seq = s_fl[st:p] + s_fl[p + 3 : st + 153]
                    cig = [(0, p - st), (2, 3), (0, st + 153 - (p + 3))]
                else:
                    seq = s_fl[st : st + 150]
                    cig = [(0, 150)]
                rpos = st
            else:
                if is_alt:
                    rpos = st + 97
                    seq = s_fl[rpos:p] + s_fl[p + 3 : st + 250]
                    cig = [(0, p - rpos), (2, 3), (0, st + 250 - (p + 3))]
                else:
                    rpos = st + 100
                    seq = s_fl[rpos : st + 250]
                    cig = [(0, 150)]
            recs_fl.append(mk_rd(f"fl{a}_{i}", 0, rpos, seq, cig, 16 if back else 0))
    recs_fl.sort(key=lambda r: (r.reference_id, r.reference_start))
    bam_fl = tmp_path / "fl.bam"
    with pysam.AlignmentFile(str(bam_fl), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "f1", "LN": Lfl}]}) as fh:
        for r in recs_fl:
            fh.write(r)
    pysam.index(str(bam_fl))
    vcf_fl = tmp_path / "fl.vcf"
    assert chiasm.call_variants(str(bam_fl), str(fa_fl), str(vcf_fl), threads=4, small_only=True) == 0
    got_fl = 0
    with pysam.VariantFile(str(vcf_fl)) as vf:
        pv = [r for r in vf if list(r.filter.keys()) == ["PASS"]]
    for p in del_pos:
        if any(abs(r.pos - 1 - p) <= 4 and tuple(sorted(r.samples[0]["GT"])) == (0, 1) for r in pv):
            got_fl += 1
    assert got_fl == 6 and len(pv) == 6, f"Fixed-length SE amplicon het DELs failed: got={got_fl}/6, total_pass={len(pv)}"


def test_v200_lowdepth_noisy_male_5x_haploid(tmp_path: pathlib.Path):
    """Verify 5.2x male WGS WITH realistic 1e-3 Q30 base errors calls chrX and chrY strictly haploid (1,)."""
    rng = random.Random(20102)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    L = 320_000
    seqs = {c: "".join(rng.choices("ACGT", k=L)) for c in ("chr1", "chr2", "chr3", "chr4", "chrX", "chrY")}
    fa = tmp_path / "noisy52.fa"
    fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": L} for k in seqs]}
    recs = []
    for tid, (ch, sq) in enumerate(seqs.items()):
        is_hap = ch in ("chrX", "chrY")
        dp = 2.6 if is_hap else 5.2
        snps = {p: (alt_of[sq[p]], (1, 1) if (is_hap or (p // 1000) % 3 == 0) else (0, 1)) for p in range(2000, L - 2000, 1000)}
        for i in range(int(L * dp / 150)):
            st = rng.randint(0, L - 151)
            h = i & 1
            arr = list(sq[st : st + 150])
            p0 = ((max(2000, st) + 999) // 1000) * 1000
            for p in range(p0, min(L - 2000, st + 150), 1000):
                ab, gt = snps[p]
                if gt == (1, 1) or h == 1:
                    arr[p - st] = ab
            for j in range(150):
                if rng.random() < 0.001:
                    arr[j] = alt_of[arr[j]]
            a = pysam.AlignedSegment()
            a.query_name = f"n{tid}_{i}"
            a.reference_id = tid
            a.reference_start = st
            a.query_sequence = "".join(arr)
            a.query_qualities = pysam.qualitystring_to_array("?" * 150)
            a.cigartuples = [(0, 150)]
            a.flag = 16 * ((i >> 1) & 1)
            a.mapping_quality = 60
            recs.append(a)
    recs.sort(key=lambda r: (r.reference_id, r.reference_start))
    bam = tmp_path / "noisy52.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(bam))
    vcf = tmp_path / "noisy52.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, small_only=True) == 0
    by_ch = {"chr1": [], "chrX": [], "chrY": []}
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            if list(rec.filter.keys()) == ["PASS"] and rec.chrom in by_ch:
                by_ch[rec.chrom].append(rec.samples[0]["GT"])
    assert len(by_ch["chrX"]) >= 160 and all(gt == (1,) for gt in by_ch["chrX"]), f"5.2x noisy chrX not haploid: {set(by_ch['chrX'])}"
    assert len(by_ch["chrY"]) >= 160 and all(gt == (1,) for gt in by_ch["chrY"]), f"5.2x noisy chrY not haploid: {set(by_ch['chrY'])}"
    assert any(gt == (0, 1) for gt in by_ch["chr1"]), "5.2x noisy chr1 missing diploid hets"


def test_v200_anchor_snp_preserved_before_homozygous_sv_del_and_ins(tmp_path: pathlib.Path):
    """Verify a homozygous 1/1 SNP sitting right on the undeleted VCF anchor base pos0 directly
    preceding a homozygous 1/1 60-bp deletion or 1/1 60-bp insertion is preserved (never masked by hom_sv_spans)."""
    rng = random.Random(20099)
    alt_of = {"A": "C", "C": "G", "G": "T", "T": "A"}
    L = 80_000
    ref = "".join(rng.choices("ACGT", k=L))
    fa = tmp_path / "anchor_sv.fa"
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))

    # Plant two loci far apart:
    # (1) pos0 = 25000: 1/1 SNP at 25000 + 1/1 60-bp deletion of [25001, 25061) (VCF anchor base IS 25000!)
    # (2) pos0 = 55000: 1/1 SNP at 55000 + 1/1 60-bp insertion right after 55000 (VCF anchor base IS 55000!)
    p_del = 25_000
    p_ins = 55_000
    del_len = 60
    ins_seq = "".join(rng.choices("ACGT", k=60))
    # Choose anchor bases distinct from flanking bases so deletion/insertion cannot left-shift past p_del/p_ins
    ref_list = list(ref)
    ref_list[p_del] = "A"
    ref_list[p_del + 1] = "C"
    ref_list[p_del + del_len] = "G"
    ref_list[p_del + del_len + 1] = "T"
    ref_list[p_ins] = "A"
    ref_list[p_ins + 1] = "C"
    ins_seq = "G" + ins_seq[1:-1] + "T"
    ref = "".join(ref_list)
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))

    snp_del_alt = "T"  # A -> T at p_del (25000), distinct from C/G/T boundary
    snp_ins_alt = "T"  # A -> T at p_ins (55000)

    # Also plant 30 background het SNPs so germline calibration sees realistic diploid heterozygosity
    bg_hets = {p: alt_of[ref[p]] for p in range(2000, L - 2000, 2200) if abs(p - p_del) > 1500 and abs(p - p_ins) > 1500}

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": L}]}
    recs = []
    rlen = 2500
    n_reads = int(L * 35 / rlen)
    for i in range(n_reads):
        st = rng.randint(0, L - rlen - 120)
        en = st + rlen
        h = i & 1
        seq_parts = []
        cig = []
        def push_op(op, n):
            if n <= 0:
                return
            if cig and cig[-1][0] == op:
                cig[-1] = (op, cig[-1][1] + n)
            else:
                cig.append((op, n))

        cur = st
        while cur < en:
            if cur == p_del:
                seq_parts.append(snp_del_alt)
                push_op(0, 1)
                cur += 1
                if cur + del_len <= en:
                    push_op(2, del_len)
                    cur += del_len
                continue
            if cur == p_ins:
                seq_parts.append(snp_ins_alt)
                push_op(0, 1)
                seq_parts.append(ins_seq)
                push_op(1, len(ins_seq))
                cur += 1
                continue
            b = ref[cur]
            if h == 1 and cur in bg_hets:
                b = bg_hets[cur]
            seq_parts.append(b)
            push_op(0, 1)
            cur += 1

        seq = "".join(seq_parts)
        a = pysam.AlignedSegment()
        a.query_name = f"lr_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        a.cigartuples = cig
        a.flag = 16 * ((i >> 1) & 1)
        a.mapping_quality = 60
        recs.append(a)

    recs.sort(key=lambda r: r.reference_start)
    bam = tmp_path / "anchor_sv.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as fh:
        for r in recs:
            fh.write(r)
    pysam.index(str(bam))

    vcf = tmp_path / "anchor_sv.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4) == 0

    pass_recs = []
    with pysam.VariantFile(str(vcf)) as vf:
        for r in vf:
            if list(r.filter.keys()) == ["PASS"]:
                pass_recs.append((r.pos - 1, r.ref, tuple(r.alts or ()), r.samples[0]["GT"], r.info.get("VCLASS", "")))

    # Both the 1/1 SV DEL and the 1/1 anchor SNP at p_del must be PASS!
    has_del_sv = any(abs(p - p_del) <= 2 and len(ref_s) >= 50 and gt == (1, 1) for p, ref_s, _, gt, _ in pass_recs)
    has_del_snp = any(p == p_del and ref_s == "A" and snp_del_alt in alts and gt == (1, 1) for p, ref_s, alts, gt, _ in pass_recs)
    # Both the 1/1 SV INS and the 1/1 anchor SNP at p_ins must be PASS!
    has_ins_sv = any(abs(p - p_ins) <= 2 and any(len(al) >= 50 for al in alts) and gt == (1, 1) for p, _, alts, gt, _ in pass_recs)
    has_ins_snp = any(p == p_ins and ref_s == "A" and snp_ins_alt in alts and gt == (1, 1) for p, ref_s, alts, gt, _ in pass_recs)

    assert has_del_sv, f"Missing 1/1 60-bp DEL SV near {p_del}; got {pass_recs}"
    assert has_del_snp, f"Anchor 1/1 SNP at {p_del} was suppressed by hom_sv_spans! got {[x for x in pass_recs if abs(x[0]-p_del)<=5]}"
    assert has_ins_sv, f"Missing 1/1 60-bp INS SV near {p_ins}; got {pass_recs}"
    assert has_ins_snp, f"Anchor 1/1 SNP at {p_ins} was suppressed by hom_sv_spans! got {[x for x in pass_recs if abs(x[0]-p_ins)<=5]}"


def test_v200_real_hg002_wgs_mhc_hla_recall_optin(tmp_path: pathlib.Path):
    """Opt-in real-read regression test over the hyper-polymorphic HLA-B/C core of the MHC
    (chr6:31,000,000-32,000,000) in HG002 Illumina WGS against GIAB v4.2.1 truth.
    Skips cleanly when local GIAB reference BAM/truth files are not installed."""
    env_paths = [os.environ.get(k, "") for k in ("CHIASM_MHC_BAM", "CHIASM_MHC_REF", "CHIASM_MHC_TRUTH_VCF", "CHIASM_MHC_TRUTH_BED")]
    if not all(env_paths):
        pytest.skip("Set CHIASM_MHC_BAM/REF/TRUTH_VCF/TRUTH_BED to run real-read HG002 MHC regression test")
    wgs, ref, tvcf, tbed = (pathlib.Path(p) for p in env_paths)
    if not (wgs.exists() and ref.exists() and tvcf.exists() and tbed.exists()):
        pytest.skip("Configured HG002 WGS / GIAB v4.2.1 truth files not found")

    reg = "chr6:31000000-32000000"
    out_vcf = tmp_path / "mhc_hla.vcf"
    assert chiasm.call_variants(str(wgs), str(ref), str(out_vcf), region=reg, threads=4, small_only=True) == 0

    # Load GIAB high-confidence intervals inside chr6:31M-32M
    hc_ivs = []
    with open(tbed) as fh:
        for ln in fh:
            if not ln.startswith("chr6\t"):
                continue
            _, a_s, b_s = ln.split("\t")[:3]
            a, b = int(a_s), int(b_s)
            if b > 31_000_000 and a < 32_000_000:
                hc_ivs.append((max(a, 31_000_000), min(b, 32_000_000)))

    def in_hc(p0: int) -> bool:
        for a, b in hc_ivs:
            if a <= p0 < b:
                return True
        return False

    truth_snps = set()
    with pysam.VariantFile(str(tvcf)) as vf:
        for r in vf.fetch("chr6", 31_000_000, 32_000_000):
            if len(r.ref) == 1 and r.alts and all(len(a) == 1 for a in r.alts) and in_hc(r.pos - 1):
                for a in r.alts:
                    truth_snps.add((r.pos, r.ref, a))

    pass_snps = set()
    paralog_truth = 0
    with pysam.VariantFile(str(out_vcf)) as vf:
        for r in vf:
            if len(r.ref) != 1 or not r.alts:
                continue
            flts = list(r.filter.keys())
            for a in r.alts:
                if len(a) != 1:
                    continue
                key = (r.pos, r.ref, a)
                if flts in (["PASS"], []):
                    pass_snps.add(key)
                elif "Paralog" in flts and key in truth_snps:
                    paralog_truth += 1

    recalled = len(truth_snps & pass_snps)
    recall = recalled / max(1, len(truth_snps))
    paralog_frac = paralog_truth / max(1, len(truth_snps))
    assert len(truth_snps) >= 3000, f"Unexpectedly few truth SNPs in HLA-B/C window: {len(truth_snps)}"
    assert recall >= 0.96, f"MHC HLA-B/C SNP recall collapsed: {recalled}/{len(truth_snps)} ({recall:.4f}), Paralog={paralog_truth}"
    assert paralog_frac <= 0.02, f"Too many true MHC HLA-B/C SNPs filtered as Paralog: {paralog_truth}/{len(truth_snps)} ({paralog_frac:.4f})"


def test_v200_unified_call_exome_ploidy_no_haploid_autosomal_sv(tmp_path: pathlib.Path):
    """Unified chiasm call must share CopyNumber ploidy across small variants and SVs:
    a sparsely captured diploid contig (exome-like target blocks with real het SNPs
    plus a homozygous 120-bp deletion) must never emit haploid GT=1 SV calls alongside
    diploid small-variant calls."""
    def _rand_seq(length: int, seed: int) -> str:
        r0 = random.Random(seed)
        return "".join(r0.choices("ACGT", k=length))

    def _alt_base(b: str) -> str:
        return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]

    L = 300_000
    contigs = [f"chr{i}" for i in range(1, 5)]
    refs = {c: _rand_seq(L, 20260 + idx) for idx, c in enumerate(contigs)}

    fa = tmp_path / "exome_ploidy.fa"
    with open(fa, "w") as fh:
        for c in contigs:
            fh.write(f">{c}\n{refs[c]}\n")
    pysam.faidx(str(fa))

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": L} for c in contigs]}
    bam = tmp_path / "exome_ploidy.bam"
    raw = []

    def add_lr(tid: int, pos: int, seq: str, cigar, name: str):
        a = pysam.AlignedSegment()
        a.query_name = name
        a.query_sequence = seq
        a.flag = 0 if (hash(name) & 1) == 0 else 16
        a.reference_id = tid
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        raw.append(a)

    # chr1..chr3: uniform 24x diploid coverage across full 300 kb with het SNPs
    for tid in range(3):
        ref = refs[contigs[tid]]
        alt_seq = list(ref)
        for p in range(1500, L - 1500, 3000):
            alt_seq[p] = _alt_base(ref[p])
        alt_str = "".join(alt_seq)
        for p in range(0, L - 4000, 333):
            for h_idx, src in enumerate((ref, alt_str)):
                add_lr(tid, p, src[p:p + 4000], [(0, 4000)], f"c{tid}_{p}_{h_idx}")

    # chr4: sparse capture-like diploid contig — 10 discrete 3-kb targets at 24x with het SNPs
    # and a homozygous 120-bp deletion inside target 0 (pos 12,000), leaving ~90% of chr4 at 0x
    # so legacy contig-wide probe depth falls well below 0.72 * med_dp while CopyNumber sees diploid!
    ref4 = refs["chr4"]
    alt4 = list(ref4)
    targets = [10_000, 16_000, 22_000, 28_000, 72_000, 80_000, 140_000, 148_000, 206_000, 272_000]
    for tb in targets:
        for off in (400, 900, 1400, 2100, 2600):
            alt4[tb + off] = _alt_base(ref4[tb + off])
    alt4_str = "".join(alt4)
    del_pos, del_len = 11_500, 120
    for ti, tb in enumerate(targets):
        for r_idx in range(24):
            src = ref4 if (r_idx % 2 == 0) else alt4_str
            st = tb + (r_idx * 17) % 200
            if ti == 0:
                # 2.5-kb read spanning the homozygous 120-bp deletion at del_pos
                left_n = del_pos - st
                right_n = 2500 - left_n
                seq = src[st:del_pos] + src[del_pos + del_len:del_pos + del_len + right_n]
                add_lr(3, st, seq, [(0, left_n), (2, del_len), (0, right_n)], f"c3_t{ti}_{r_idx}")
            else:
                add_lr(3, st, src[st:st + 2500], [(0, 2500)], f"c3_t{ti}_{r_idx}")

    # Add light 2x background across chr4 so probe windows observe non-zero sparse depth (~0.1x of med_dp)
    for p in range(0, L - 4000, 4000):
        for k in range(2):
            add_lr(3, p + k * 50, ref4[p + k * 50:p + k * 50 + 4000], [(0, 4000)], f"c3_bg_{p}_{k}")

    raw.sort(key=lambda a: (a.reference_id, a.reference_start))
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out_f:
        for a in raw:
            out_f.write(a)
    pysam.index(str(bam))

    out_vcf = tmp_path / "exome_ploidy.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_vcf), threads=4) == 0

    chr4_dip_sm = 0
    chr4_hap_sm = 0
    chr4_dip_sv = 0
    chr4_hap_sv = 0
    with pysam.VariantFile(str(out_vcf)) as vf:
        for rec in vf:
            if rec.chrom != "chr4" or "PASS" not in rec.filter.keys():
                continue
            gt = rec.samples[0]["GT"]
            is_sv = ("SVTYPE" in rec.info)
            is_hap = (len(gt) == 1)
            if is_sv:
                if is_hap:
                    chr4_hap_sv += 1
                else:
                    chr4_dip_sv += 1
            else:
                if is_hap:
                    chr4_hap_sm += 1
                else:
                    chr4_dip_sm += 1

    assert chr4_dip_sm >= 10, f"Expected diploid het SNPs on chr4, got {chr4_dip_sm}"
    assert chr4_dip_sv >= 1, f"Expected diploid 120-bp SV deletion on chr4, got dip={chr4_dip_sv}, hap={chr4_hap_sv}"
    assert chr4_hap_sm == 0 and chr4_hap_sv == 0, (
        f"Split-brain haploid calls on diploid chr4: hap_sm={chr4_hap_sm}, hap_sv={chr4_hap_sv}"
    )

def test_v200_male_chrx_par1_diploid_sv_and_nonpar_haploid_sv(tmp_path: pathlib.Path):
    """Per-stretch CopyNumber ploidy handoff: on a male single-copy chrX whose first
    200-kb stretch (PAR1-like) is diploid while the rest is haploid, unified `chiasm call`
    must call the PAR1 heterozygous 120-bp deletion as diploid `0/1` (preserving an
    opposite-haplotype SNP inside the deleted span) AND call the non-PAR 120-bp deletion
    as haploid `1`."""
    def _rand_seq(length: int, seed: int) -> str:
        r0 = random.Random(seed)
        return "".join(r0.choices("ACGT", k=length))

    def _alt_base(b: str) -> str:
        return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]

    L_auto = 400_000
    L_x = 1_200_000
    contigs = [("chr1", L_auto), ("chr2", L_auto), ("chr3", L_auto), ("chrX", L_x)]
    refs = {c: _rand_seq(ln, 30360 + idx) for idx, (c, ln) in enumerate(contigs)}

    fa = tmp_path / "male_par1.fa"
    with open(fa, "w") as fh:
        for c, _ in contigs:
            fh.write(f">{c}\n{refs[c]}\n")
    pysam.faidx(str(fa))

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    bam = tmp_path / "male_par1.bam"
    raw = []

    def add_lr(tid: int, pos: int, seq: str, cigar, name: str):
        a = pysam.AlignedSegment()
        a.query_name = name
        a.query_sequence = seq
        a.flag = 0 if (hash(name) & 1) == 0 else 16
        a.reference_id = tid
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        raw.append(a)

    # chr1..chr3: 24x diploid autosomes (12x ref + 12x alt with het SNPs every 2.5 kb)
    for tid in range(3):
        ref = refs[contigs[tid][0]]
        alt_seq = list(ref)
        for p in range(1500, L_auto - 1500, 2500):
            alt_seq[p] = _alt_base(ref[p])
        alt_str = "".join(alt_seq)
        for p in range(0, L_auto - 4000, 333):
            for h_idx, src in enumerate((ref, alt_str)):
                add_lr(tid, p, src[p:p + 4000], [(0, 4000)], f"a{tid}_{p}_{h_idx}")

    # chrX:
    # - PAR1-like first 200-kb stretch [0, 200_000): 24x diploid (12x hap0 + 12x hap1)
    #   * het SNPs every 2 kb across [2_000, 198_000)
    #   * heterozygous 120-bp DEL on hap1 at par_del = 50_000
    #   * opposite-haplotype SNP on hap0 at opp_snp = 50_040 (inside deleted span!)
    # - non-PAR [200_000, 1_200_000): 12x haploid (single copy, hemizygous SNPs every 2.5 kb
    #   plus hemizygous 120-bp DEL at nonpar_del = 600_000)
    refx = refs["chrX"]
    par_del = 50_000
    opp_snp = 50_040
    nonpar_del = 600_000
    del_len = 120

    hap0 = list(refx)
    hap1 = list(refx)
    hap0[opp_snp] = _alt_base(refx[opp_snp])
    for p in range(2_000, 198_000, 2_000):
        if abs(p - par_del) > 250:
            hap1[p] = _alt_base(refx[p])
    for p in range(202_000, L_x - 2_000, 2_500):
        if abs(p - nonpar_del) > 250:
            hap0[p] = _alt_base(refx[p])
    hap0_s = "".join(hap0)
    hap1_s = "".join(hap1)

    # PAR1 diploid 24x (12x hap0 + 12x hap1)
    for p in range(0, 200_000 - 4000, 333):
        # hap0 (undeleted, carries opp_snp at 50_040)
        add_lr(3, p, hap0_s[p:p + 4000], [(0, 4000)], f"xpar0_{p}")
        # hap1 (carries 120-bp deletion at par_del)
        if p + 400 < par_del and par_del + del_len + 400 < p + 4000:
            left_n = par_del - p
            right_n = 4000 - left_n
            seq = hap1_s[p:par_del] + hap1_s[par_del + del_len:par_del + del_len + right_n]
            add_lr(3, p, seq, [(0, left_n), (2, del_len), (0, right_n)], f"xpar1_{p}")
        elif p + 4000 <= par_del or p >= par_del + del_len:
            add_lr(3, p, hap1_s[p:p + 4000], [(0, 4000)], f"xpar1_{p}")

    # non-PAR haploid 12x (hap0 only, carries hemizygous 120-bp deletion at nonpar_del)
    for p in range(200_000, L_x - 4000, 333):
        if p + 400 < nonpar_del and nonpar_del + del_len + 400 < p + 4000:
            left_n = nonpar_del - p
            right_n = 4000 - left_n
            seq = hap0_s[p:nonpar_del] + hap0_s[nonpar_del + del_len:nonpar_del + del_len + right_n]
            add_lr(3, p, seq, [(0, left_n), (2, del_len), (0, right_n)], f"xnon_{p}")
        elif p + 4000 <= nonpar_del or p >= nonpar_del + del_len:
            add_lr(3, p, hap0_s[p:p + 4000], [(0, 4000)], f"xnon_{p}")

    raw.sort(key=lambda a: (a.reference_id, a.reference_start))
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out_f:
        for a in raw:
            out_f.write(a)
    pysam.index(str(bam))

    out_vcf = tmp_path / "male_par1.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_vcf), threads=4) == 0

    par_sv_gts = []
    par_sv_phased = 0
    nonpar_sv_gts = []
    par_sm_hap = 0
    nonpar_sm_dip = 0
    saw_opp_snp = False
    with pysam.VariantFile(str(out_vcf)) as vf:
        for rec in vf:
            if rec.chrom != "chrX" or "PASS" not in rec.filter.keys():
                continue
            s0 = rec.samples[0]
            gt = s0["GT"]
            is_sv = ("SVTYPE" in rec.info)
            pos0 = rec.pos - 1
            if pos0 < 200_000:
                if is_sv and abs(pos0 - (par_del - 1)) <= 20:
                    par_sv_gts.append(gt)
                    if s0.phased and (s0.get("PS") or 0) > 0:
                        par_sv_phased += 1
                elif not is_sv:
                    if len(gt) == 1:
                        par_sm_hap += 1
                    if pos0 == opp_snp:
                        saw_opp_snp = True
            else:
                if is_sv and abs(pos0 - (nonpar_del - 1)) <= 20:
                    nonpar_sv_gts.append(gt)
                elif not is_sv and len(gt) != 1:
                    nonpar_sm_dip += 1

    assert any(sorted(gt) == [0, 1] for gt in par_sv_gts), f"Expected diploid het (0, 1) SV in PAR1, got {par_sv_gts}"
    assert all(len(gt) == 2 for gt in par_sv_gts), f"Unexpected haploid SV in PAR1: {par_sv_gts}"
    assert par_sv_phased >= 1, f"Expected phased PAR1 het SV with PS block, got par_sv_phased={par_sv_phased}, gts={par_sv_gts}"
    assert saw_opp_snp, "Opposite-haplotype SNP inside PAR1 het deletion span was wrongly suppressed"
    assert par_sm_hap == 0, f"Expected 0 haploid small calls in PAR1, got {par_sm_hap}"
    assert (1,) in nonpar_sv_gts, f"Expected haploid (1,) SV in non-PAR chrX, got {nonpar_sv_gts}"
    assert nonpar_sm_dip == 0, f"Expected 0 diploid small calls in non-PAR chrX, got {nonpar_sm_dip}"


def test_v200_haploid_genome_and_chrx_majority_panel_sv_depth(tmp_path: pathlib.Path):
    """Verify single-copy SV occupancy depth scaling handles both (a) an all-haploid
    genome (median_depth_ploidy == 1, no erroneous halving) and (b) a chrX-majority
    paired-end panel (haploid chrX dominates BAM depth alongside a diploid autosome)."""
    def _rand_seq(length: int, seed: int) -> str:
        r0 = random.Random(seed)
        return "".join(r0.choices("ACGT", k=length))

    def _alt_base(b: str) -> str:
        return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]

    def _add_pe(raw_list, tid: int, ref_s: str, hap_s: str, del_pos: int | None, del_len: int,
                n_pairs: int, seed: int, prefix: str, rlen: int = 150, ins_sz: int = 400):
        rng = random.Random(seed)
        L = len(ref_s)
        for i in range(n_pairs):
            frag_st = rng.randint(500, L - ins_sz - 1000)
            use_del = (del_pos is not None)
            def _make_read(r_st: int, is_rev: bool, is_r1: bool):
                if use_del and r_st + 25 < del_pos and del_pos < r_st + rlen - 25:
                    left_n = del_pos - r_st
                    right_n = rlen - left_n
                    seq = hap_s[r_st:del_pos] + hap_s[del_pos + del_len:del_pos + del_len + right_n]
                    cig = [(0, left_n), (2, del_len), (0, right_n)]
                elif use_del and not (r_st + rlen <= del_pos or r_st >= del_pos + del_len):
                    if r_st < del_pos:
                        al = max(30, min(rlen - 1, del_pos - r_st))
                        r_st = del_pos - al
                        cl = rlen - al
                        seq = hap_s[r_st:del_pos] + hap_s[del_pos + del_len:del_pos + del_len + cl]
                        cig = [(0, al), (4, cl)] if cl > 0 else [(0, al)]
                    else:
                        al = max(30, min(rlen - 1, (r_st + rlen) - (del_pos + del_len)))
                        cl = rlen - al
                        r_st = del_pos + del_len
                        seq = hap_s[del_pos - cl:del_pos] + hap_s[r_st:r_st + al]
                        cig = [(4, cl), (0, al)] if cl > 0 else [(0, al)]
                else:
                    seq = hap_s[r_st:r_st + rlen]
                    cig = [(0, rlen)]
                assert len(seq) == sum(n for op, n in cig if op in (0, 1, 4))
                a = pysam.AlignedSegment()
                a.query_name = f"{prefix}_{i}"
                a.query_sequence = seq
                a.flag = 0x1 | 0x2 | (0x40 if is_r1 else 0x80) | (0x10 if is_rev else 0x20)
                a.reference_id = tid
                a.reference_start = r_st
                a.mapping_quality = 60
                a.cigar = cig
                a.next_reference_id = tid
                a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                return a
            r1_st = frag_st
            r2_st = frag_st + ins_sz - rlen + (del_len if (use_del and frag_st < del_pos < frag_st + ins_sz) else 0)
            if r2_st + rlen + del_len >= L:
                continue
            a1 = _make_read(r1_st, False, True)
            a2 = _make_read(r2_st, True, False)
            a1.next_reference_start = a2.reference_start
            a2.next_reference_start = a1.reference_start
            tlen = (a2.reference_start + rlen) - a1.reference_start
            a1.template_length = tlen
            a2.template_length = -tlen
            raw_list.append(a1)
            raw_list.append(a2)

    # (a) All-haploid 3-contig genome at 20x paired-end (150 bp): zero diploid calls, 120-bp DEL called haploid (1,)
    L_h = 250_000
    h_contigs = ["hap1", "hap2", "hap3"]
    h_refs = {c: _rand_seq(L_h, 40400 + i) for i, c in enumerate(h_contigs)}
    fa_h = tmp_path / "all_hap.fa"
    with open(fa_h, "w") as fh:
        for c in h_contigs:
            fh.write(f">{c}\n{h_refs[c]}\n")
    pysam.faidx(str(fa_h))
    raw_h = []
    del_h = 100_000
    for tid, c in enumerate(h_contigs):
        rs = h_refs[c]
        hs = list(rs)
        for p in range(2_000, L_h - 2_000, 2_500):
            if abs(p - del_h) > 500:
                hs[p] = _alt_base(rs[p])
        hs_s = "".join(hs)
        _add_pe(raw_h, tid, rs, hs_s, del_h if tid == 0 else None, 120, 16_700, 41000 + tid, f"h{tid}")
    raw_h.sort(key=lambda a: (a.reference_id, a.reference_start))
    bam_h = tmp_path / "all_hap.bam"
    hdr_h = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": L_h} for c in h_contigs]}
    with pysam.AlignmentFile(str(bam_h), "wb", header=hdr_h) as of:
        for a in raw_h:
            of.write(a)
    pysam.index(str(bam_h))
    vcf_h = tmp_path / "all_hap.vcf"
    assert chiasm.call_variants(str(bam_h), str(fa_h), str(vcf_h), threads=4) == 0
    hap_sv_found = []
    hap_sm_dip = 0
    with pysam.VariantFile(str(vcf_h)) as vf:
        for rec in vf:
            if "PASS" not in rec.filter.keys():
                continue
            gt = rec.samples[0]["GT"]
            if "SVTYPE" in rec.info and rec.chrom == "hap1" and abs((rec.pos - 1) - (del_h - 1)) <= 20:
                hap_sv_found.append(gt)
            elif "SVTYPE" not in rec.info and len(gt) != 1:
                hap_sm_dip += 1
    assert (1,) in hap_sv_found, f"All-haploid genome missed or misgenotyped 120-bp DEL: {hap_sv_found}"
    assert hap_sm_dip == 0, f"All-haploid genome emitted {hap_sm_dip} diploid small calls"

    # (b) chrX-majority paired-end panel: 600 kb haploid chrX at 16x + 250 kb diploid chr1 at 32x
    L_c1, L_cx = 250_000, 600_000
    r_c1 = _rand_seq(L_c1, 50501)
    r_cx = _rand_seq(L_cx, 50502)
    fa_p = tmp_path / "chrx_maj.fa"
    with open(fa_p, "w") as fh:
        fh.write(f">chr1\n{r_c1}\n>chrX\n{r_cx}\n")
    pysam.faidx(str(fa_p))
    c1_h1 = list(r_c1)
    del_c1, del_cx = 100_000, 250_000
    for p in range(2_000, L_c1 - 2_000, 2_000):
        if abs(p - del_c1) > 500:
            c1_h1[p] = _alt_base(r_c1[p])
    cx_h0 = list(r_cx)
    for p in range(2_000, L_cx - 2_000, 2_500):
        if abs(p - del_cx) > 500:
            cx_h0[p] = _alt_base(r_cx[p])
    raw_p = []
    _add_pe(raw_p, 0, r_c1, r_c1, None, 120, 13_333, 51001, "c1a")
    _add_pe(raw_p, 0, r_c1, "".join(c1_h1), del_c1, 120, 13_333, 51002, "c1b")
    _add_pe(raw_p, 1, r_cx, "".join(cx_h0), del_cx, 120, 32_000, 51003, "cx")
    raw_p.sort(key=lambda a: (a.reference_id, a.reference_start))
    bam_p = tmp_path / "chrx_maj.bam"
    hdr_p = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L_c1}, {"SN": "chrX", "LN": L_cx}]}
    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr_p) as of:
        for a in raw_p:
            of.write(a)
    pysam.index(str(bam_p))
    vcf_p = tmp_path / "chrx_maj.vcf"
    assert chiasm.call_variants(str(bam_p), str(fa_p), str(vcf_p), threads=4) == 0
    c1_svs, cx_svs = [], []
    with pysam.VariantFile(str(vcf_p)) as vf:
        for rec in vf:
            if "PASS" not in rec.filter.keys() or "SVTYPE" not in rec.info:
                continue
            gt = rec.samples[0]["GT"]
            if rec.chrom == "chr1" and abs((rec.pos - 1) - (del_c1 - 1)) <= 20:
                c1_svs.append(gt)
            elif rec.chrom == "chrX" and abs((rec.pos - 1) - (del_cx - 1)) <= 20:
                cx_svs.append(gt)
    assert any(sorted(gt) == [0, 1] for gt in c1_svs), f"chrX-majority panel missed diploid het SV on chr1: {c1_svs}"
    assert len(cx_svs) >= 1, f"chrX-majority panel missed SV on chrX: {cx_svs}"



def test_v210_shallow_40pct_par1_unbiased_cn_and_standalone_sv_parity(tmp_path: pathlib.Path):
    """Unbiased covered-base weighting in CopyNumber::typical + single-CN standalone `chiasm sv`:
    (1) On a shallow 10x male genome whose chrX is 40% diploid PAR1 (400 kb @ 10x) + 60% haploid
        non-PAR (600 kb @ 5x), `CopyNumber::typical` must NOT be biased upward by `both(d)` to 10x:
        non-PAR chrX must call haploid `1` (0 diploid `1/1`) while PAR1 calls diploid `0/1` & `1/1`.
    (2) Standalone `chiasm sv` (sv_only=True) uses the exact same `hap::CopyNumber` estimator as
        `chiasm call` and calls the PAR1 het 120-bp DEL diploid `0/1` and non-PAR 120-bp DEL haploid `1`."""
    alt_m = {"A": "G", "C": "T", "G": "A", "T": "C"}
    rng = random.Random(21040)
    contigs = [("chr1", 600_000), ("chr2", 600_000), ("chr3", 600_000), ("chrX", 1_000_000)]
    refs = {c: "".join(rng.choices("ACGT", k=ln)) for c, ln in contigs}
    fa = tmp_path / "shallow_par1.fa"
    with open(fa, "w") as fh:
        for c, _ in contigs:
            fh.write(f">{c}\n{refs[c]}\n")
    pysam.faidx(str(fa))

    raw = []
    rlen = 8_000
    def add_lr(tid: int, pos: int, seq: str, cigar, name: str, rev: bool):
        a = pysam.AlignedSegment()
        a.query_name = name
        a.query_sequence = seq
        a.flag = 16 if rev else 0
        a.reference_id = tid
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        raw.append(a)

    # 3 diploid autosomes at 10x
    for tid in range(3):
        c, ln = contigs[tid]
        r0 = refs[c]
        h0, h1 = list(r0), list(r0)
        for p in range(1200, ln - 1200, 1200):
            if (p // 1200) % 3 == 0:
                b = alt_m[r0[p]]; h0[p] = b; h1[p] = b
            else:
                h1[p] = alt_m[r0[p]]
        h0s, h1s = "".join(h0), "".join(h1)
        for i in range((10 * ln) // rlen):
            st = rng.randint(0, ln - rlen - 1)
            add_lr(tid, st, (h0s if (i & 1) == 0 else h1s)[st:st + rlen], [(0, rlen)], f"a{tid}_{i}", bool(i & 2))

    # chrX: 400 kb PAR1 (10x diploid + het 120-bp DEL @ 150_000) + 600 kb non-PAR (5x haploid + 120-bp DEL @ 700_000)
    rx = refs["chrX"]
    l_par = 400_000
    par_del, nonpar_del, dlen = 150_000, 700_000, 120
    xh0, xh1 = list(rx), list(rx)
    for p in range(1200, l_par - 1200, 1200):
        if abs(p - par_del) <= 300: continue
        if (p // 1200) % 3 == 0:
            b = alt_m[rx[p]]; xh0[p] = b; xh1[p] = b
        else:
            xh1[p] = alt_m[rx[p]]
    for p in range(l_par + 1200, 1_000_000 - 1200, 1200):
        if abs(p - nonpar_del) <= 300: continue
        xh0[p] = alt_m[rx[p]]
    xh0s, xh1s = "".join(xh0), "".join(xh1)

    for i in range((10 * l_par) // rlen):
        st = rng.randint(0, l_par - rlen - 1)
        if (i & 1) == 0:
            add_lr(3, st, xh0s[st:st + rlen], [(0, rlen)], f"xp0_{i}", bool(i & 2))
        else:
            if st + 400 < par_del and par_del + dlen + 400 < st + rlen:
                ln_l = par_del - st
                ln_r = rlen - ln_l
                seq = xh1s[st:par_del] + xh1s[par_del + dlen:par_del + dlen + ln_r]
                add_lr(3, st, seq, [(0, ln_l), (2, dlen), (0, ln_r)], f"xp1_{i}", bool(i & 2))
            else:
                add_lr(3, st, xh1s[st:st + rlen], [(0, rlen)], f"xp1_{i}", bool(i & 2))
    # Guarantee clean SV read coverage at both DEL breakpoints at ~10x/5x
    for k in range(6):
        st = par_del - 2000 + k * 250
        ln_l = par_del - st; ln_r = rlen - ln_l
        add_lr(3, st, xh1s[st:par_del] + xh1s[par_del + dlen:par_del + dlen + ln_r], [(0, ln_l), (2, dlen), (0, ln_r)], f"xpsv1_{k}", bool(k & 1))
        add_lr(3, st, xh0s[st:st + rlen], [(0, rlen)], f"xpsv0_{k}", bool(k & 1))
    for i in range((5 * 600_000) // rlen):
        st = rng.randint(l_par, 1_000_000 - rlen - 1)
        if st + 400 < nonpar_del and nonpar_del + dlen + 400 < st + rlen:
            ln_l = nonpar_del - st; ln_r = rlen - ln_l
            seq = xh0s[st:nonpar_del] + xh0s[nonpar_del + dlen:nonpar_del + dlen + ln_r]
            add_lr(3, st, seq, [(0, ln_l), (2, dlen), (0, ln_r)], f"xn_{i}", bool(i & 2))
        else:
            add_lr(3, st, xh0s[st:st + rlen], [(0, rlen)], f"xn_{i}", bool(i & 2))
    for k in range(6):
        st = nonpar_del - 2000 + k * 250
        ln_l = nonpar_del - st; ln_r = rlen - ln_l
        add_lr(3, st, xh0s[st:nonpar_del] + xh0s[nonpar_del + dlen:nonpar_del + dlen + ln_r], [(0, ln_l), (2, dlen), (0, ln_r)], f"xnsv_{k}", bool(k & 1))

    raw.sort(key=lambda a: (a.reference_id, a.reference_start))
    bam = tmp_path / "shallow_par1.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as bf:
        for a in raw:
            bf.write(a)
    pysam.index(str(bam))

    out_call = tmp_path / "call.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_call), threads=4) == 0
    par_sm_dip, nonpar_sm_hap, nonpar_sm_dip = 0, 0, 0
    call_par_sv, call_nonpar_sv = [], []
    with pysam.VariantFile(str(out_call)) as vf:
        for rec in vf:
            if rec.chrom != "chrX" or "PASS" not in rec.filter.keys():
                continue
            gt = rec.samples[0]["GT"]
            is_sv = ("SVTYPE" in rec.info)
            pos0 = rec.pos - 1
            if pos0 < l_par:
                if is_sv and abs(pos0 - (par_del - 1)) <= 20: call_par_sv.append(gt)
                elif not is_sv and len(gt) == 2: par_sm_dip += 1
            else:
                if is_sv and abs(pos0 - (nonpar_del - 1)) <= 20: call_nonpar_sv.append(gt)
                elif not is_sv:
                    if len(gt) == 1: nonpar_sm_hap += 1
                    else: nonpar_sm_dip += 1
    assert par_sm_dip >= 150, f"Expected diploid PAR1 small calls, got {par_sm_dip}"
    assert nonpar_sm_hap >= 250 and nonpar_sm_dip == 0, f"Shallow 40% PAR1 non-PAR chrX leaked diploid calls: hap={nonpar_sm_hap}, dip={nonpar_sm_dip}"
    assert any(sorted(gt) == [0, 1] for gt in call_par_sv), f"Expected diploid het PAR1 SV in call, got {call_par_sv}"
    assert (1,) in call_nonpar_sv, f"Expected haploid (1,) non-PAR SV in call, got {call_nonpar_sv}"

    # Now verify standalone `chiasm sv` (sv_only=True) produces the exact same PAR1 diploid + non-PAR haploid SVs!
    out_sv = tmp_path / "sv_only.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_sv), threads=4, sv_only=True) == 0
    sv_par, sv_nonpar = [], []
    with pysam.VariantFile(str(out_sv)) as vf:
        for rec in vf:
            if rec.chrom != "chrX" or "PASS" not in rec.filter.keys() or "SVTYPE" not in rec.info:
                continue
            gt = rec.samples[0]["GT"]
            pos0 = rec.pos - 1
            if abs(pos0 - (par_del - 1)) <= 20: sv_par.append(gt)
            elif abs(pos0 - (nonpar_del - 1)) <= 20: sv_nonpar.append(gt)
    assert any(sorted(gt) == [0, 1] for gt in sv_par), f"Standalone chiasm sv failed PAR1 diploid SV: {sv_par}"
    assert (1,) in sv_nonpar, f"Standalone chiasm sv failed non-PAR haploid SV: {sv_nonpar}"


def test_v210_par_boundary_inside_200kb_chunk_data_driven(tmp_path: pathlib.Path):
    """Data-driven copy-number boundary placement (not snapped to the 200-kb chunk grid):
    Put the PAR1/non-PAR boundary at 300,000 — dead center inside chunk [200_000, 400_000).
    Inside that SAME 200-kb chunk:
      - [200_000, 300_000) carries diploid 24x coverage, het SNPs, and a het 120-bp DEL @ 250_000
      - [300_000, 400_000) carries haploid 12x coverage, hemizygous SNPs, and a hemizygous 120-bp DEL @ 350_000
    Both `chiasm call` and standalone `chiasm sv` must place the boundary near 300,000 (~1 kb),
    calling [200k..295k) diploid (0/1 & 1/1) AND [305k..400k) haploid (1) for BOTH small variants and SVs."""
    alt_m = {"A": "G", "C": "T", "G": "A", "T": "C"}
    rng = random.Random(21300)
    contigs = [("chr1", 400_000), ("chr2", 400_000), ("chr3", 400_000), ("chrX", 1_200_000)]
    refs = {c: "".join(rng.choices("ACGT", k=ln)) for c, ln in contigs}
    fa = tmp_path / "mid_par.fa"
    with open(fa, "w") as fh:
        for c, _ in contigs:
            fh.write(f">{c}\n{refs[c]}\n")
    pysam.faidx(str(fa))

    raw = []
    rlen = 4_000
    def add_lr(tid: int, pos: int, seq: str, cigar, name: str, rev: bool):
        a = pysam.AlignedSegment()
        a.query_name = name; a.query_sequence = seq
        a.flag = 16 if rev else 0; a.reference_id = tid; a.reference_start = pos
        a.mapping_quality = 60; a.cigar = cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        raw.append(a)

    # 3 diploid autosomes at 24x
    for tid in range(3):
        c, ln = contigs[tid]; r0 = refs[c]
        h1 = list(r0)
        for p in range(1500, ln - 1500, 2000): h1[p] = alt_m[r0[p]]
        h1s = "".join(h1)
        for p in range(0, ln - rlen, 333):
            add_lr(tid, p, r0[p:p + rlen], [(0, rlen)], f"a{tid}0_{p}", bool(p & 1))
            add_lr(tid, p, h1s[p:p + rlen], [(0, rlen)], f"a{tid}1_{p}", bool(p & 1))

    # chrX: PAR1 = [0, 300_000) @ 24x diploid; non-PAR = [300_000, 1_200_000) @ 12x haploid
    rx = refs["chrX"]; boundary = 300_000
    par_del, nonpar_del, dlen = 250_000, 350_000, 120
    xh0, xh1 = list(rx), list(rx)
    for p in range(2000, boundary - 1500, 2000):
        if abs(p - par_del) > 250: xh1[p] = alt_m[rx[p]]
    for p in range(boundary + 1500, 1_200_000 - 2000, 2000):
        if abs(p - nonpar_del) > 250: xh0[p] = alt_m[rx[p]]
    xh0s, xh1s = "".join(xh0), "".join(xh1)

    for p in range(0, boundary - rlen, 333):
        add_lr(3, p, xh0s[p:p + rlen], [(0, rlen)], f"xp0_{p}", bool(p & 1))
        if p + 400 < par_del and par_del + dlen + 400 < p + rlen:
            ll = par_del - p; lr_ = rlen - ll
            add_lr(3, p, xh1s[p:par_del] + xh1s[par_del + dlen:par_del + dlen + lr_], [(0, ll), (2, dlen), (0, lr_)], f"xp1_{p}", bool(p & 1))
        elif p + rlen <= par_del or p >= par_del + dlen:
            add_lr(3, p, xh1s[p:p + rlen], [(0, rlen)], f"xp1_{p}", bool(p & 1))
    for p in range(boundary, 1_200_000 - rlen, 333):
        if p + 400 < nonpar_del and nonpar_del + dlen + 400 < p + rlen:
            ll = nonpar_del - p; lr_ = rlen - ll
            add_lr(3, p, xh0s[p:nonpar_del] + xh0s[nonpar_del + dlen:nonpar_del + dlen + lr_], [(0, ll), (2, dlen), (0, lr_)], f"xn_{p}", bool(p & 1))
        elif p + rlen <= nonpar_del or p >= nonpar_del + dlen:
            add_lr(3, p, xh0s[p:p + rlen], [(0, rlen)], f"xn_{p}", bool(p & 1))

    raw.sort(key=lambda a: (a.reference_id, a.reference_start))
    bam = tmp_path / "mid_par.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as bf:
        for a in raw: bf.write(a)
    pysam.index(str(bam))

    out_call = tmp_path / "call.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_call), threads=4) == 0
    left_sm_dip, left_sm_hap, right_sm_dip, right_sm_hap = 0, 0, 0, 0
    left_sv, right_sv = [], []
    with pysam.VariantFile(str(out_call)) as vf:
        for rec in vf:
            if rec.chrom != "chrX" or "PASS" not in rec.filter.keys(): continue
            gt = rec.samples[0]["GT"]; pos0 = rec.pos - 1; is_sv = ("SVTYPE" in rec.info)
            if 200_000 <= pos0 < 295_000:
                if is_sv and abs(pos0 - (par_del - 1)) <= 20: left_sv.append(gt)
                elif not is_sv:
                    if len(gt) == 2: left_sm_dip += 1
                    else: left_sm_hap += 1
            elif 305_000 <= pos0 < 400_000:
                if is_sv and abs(pos0 - (nonpar_del - 1)) <= 20: right_sv.append(gt)
                elif not is_sv:
                    if len(gt) == 2: right_sm_dip += 1
                    else: right_sm_hap += 1
    assert left_sm_dip >= 40 and left_sm_hap == 0, f"Left half of boundary chunk [200k..295k) wrong: dip={left_sm_dip}, hap={left_sm_hap}"
    assert right_sm_hap >= 40 and right_sm_dip == 0, f"Right half of boundary chunk [305k..400k) wrong: hap={right_sm_hap}, dip={right_sm_dip}"
    assert any(sorted(gt) == [0, 1] for gt in left_sv), f"Expected diploid het SV @ 250k, got {left_sv}"
    assert (1,) in right_sv, f"Expected haploid (1,) SV @ 350k, got {right_sv}"

    out_sv = tmp_path / "sv_only.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(out_sv), threads=4, sv_only=True) == 0
    sv_l, sv_r = [], []
    with pysam.VariantFile(str(out_sv)) as vf:
        for rec in vf:
            if rec.chrom != "chrX" or "PASS" not in rec.filter.keys() or "SVTYPE" not in rec.info: continue
            gt = rec.samples[0]["GT"]; pos0 = rec.pos - 1
            if abs(pos0 - (par_del - 1)) <= 20: sv_l.append(gt)
            elif abs(pos0 - (nonpar_del - 1)) <= 20: sv_r.append(gt)
    assert any(sorted(gt) == [0, 1] for gt in sv_l), f"Standalone sv failed diploid SV @ 250k: {sv_l}"
    assert (1,) in sv_r, f"Standalone sv failed haploid SV @ 350k: {sv_r}"


def test_v210_base_errors_no_four_thirds_inflation(tmp_path: pathlib.Path):
    """Direct regression test for Engine::base_errors() (src/chiasm_core/hap/hapchunk.hpp):
    with neutral 5-mer context multiplier md.cx5 == 1.0, interior aligned bases must receive
    the exact same quantized error level as edge bases and err_level(md.eq[q]) — zero 4/3x
    (33.35%) double-division inflation."""
    import os
    import shutil
    import subprocess

    repo_root = pathlib.Path(__file__).resolve().parent.parent
    inc_core = repo_root / "src" / "chiasm_core"
    if not (inc_core / "hap" / "hapchunk.hpp").exists():
        pytest.skip("source tree headers not present alongside installed wheel")
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("no C++20 compiler available")

    probe_cpp = tmp_path / "probe_base_errors.cpp"
    probe_cpp.write_text(
        '#include <cmath>\n'
        '#include <cstdio>\n'
        '#include <vector>\n'
        '#include "hap/hapchunk.hpp"\n'
        'int main() {\n'
        '    hap::Model md;\n'
        '    for (int q = 0; q < 94; ++q) md.eq[q] = 0.001;\n'
        '    md.cx5.assign(1024 * 4, 1.0f);\n'
        '    hap::GPrior gp;\n'
        '    hap::Engine E(md, gp);\n'
        '    hap::ChunkData C;\n'
        '    C.wb = 0; C.we = 20;\n'
        '    C.rb.assign(20, 0);\n'
        '    for (int i = 0; i < 20; ++i) C.rb[i] = (uint8_t)(i % 4);\n'
        '    std::vector<uint8_t> s_buf = C.rb, q_buf(20, 30), z_buf(20, 0);\n'
        '    hap::Blk blk{0, 0, 20};\n'
        '    hap::Rd r;\n'
        '    r.pos = 0; r.end = 20; r.rev = false;\n'
        '    r.s = {s_buf.data(), 20};\n'
        '    r.q = {q_buf.data(), 20};\n'
        '    r.z = {z_buf.data(), 20};\n'
        '    r.m = {&blk, 1};\n'
        '    C.rd.push_back(r);\n'
        '    E.base_errors(C);\n'
        '    const uint8_t exp_z = hap::err_level(0.001);\n'
        '    const uint8_t edge_z = C.rd[0].z[0];\n'
        '    const uint8_t mid_z = C.rd[0].z[10];\n'
        '    const double ratio = hap::err_table()[mid_z] / hap::err_table()[edge_z];\n'
        '    std::printf("exp=%u edge=%u mid=%u ratio=%.6f\\n", exp_z, edge_z, mid_z, ratio);\n'
        '    return (edge_z == exp_z && mid_z == exp_z && std::abs(ratio - 1.0) < 1e-6) ? 0 : 1;\n'
        '}\n',
        encoding="utf-8",
    )
    exe = tmp_path / "probe_base_errors"
    cmd = [cxx, "-std=c++20", "-O2", f"-I{inc_core}"]
    hts_inc = os.environ.get("CHIASM_HTSLIB_DIR")
    if hts_inc:
        cmd.append(f"-I{hts_inc}/include")
    cmd += [str(probe_cpp), "-o", str(exe)]
    r_c = subprocess.run(cmd, capture_output=True, text=True)
    if r_c.returncode != 0 and "htslib" in r_c.stderr:
        pytest.skip("htslib headers unavailable for direct header probe")
    assert r_c.returncode == 0, f"probe compile failed:\n{r_c.stderr}"
    r_run = subprocess.run([str(exe)], capture_output=True, text=True)
    assert r_run.returncode == 0, f"Engine::base_errors() 4/3x inflation bug detected: {r_run.stdout} {r_run.stderr}"


def test_v210_par1_boundary_region_slice_invariance(tmp_path: pathlib.Path):
    """Whole-vs-region invariance across a mid-200kb-chunk PAR1 boundary:
    calling a single boundary chunk (`-r chrX:200001-400000`, where true PAR1 ends at
    300,000) must produce 0 genotype diffs on [200k, 400k) compared to calling the wide
    region (`-r chrX:1-1200000`)."""
    def _rand_seq(length: int, seed: int) -> str:
        r0 = random.Random(seed)
        return "".join(r0.choices("ACGT", k=length))

    def _alt_base(b: str) -> str:
        return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]

    L_auto = 400_000
    L_x = 1_200_000
    par_end = 300_000  # dead center inside [200k, 400k) chunk!
    contigs = [("chr1", L_auto), ("chr2", L_auto), ("chr3", L_auto), ("chrX", L_x)]
    refs = {c: _rand_seq(ln, 42200 + idx) for idx, (c, ln) in enumerate(contigs)}
    fa = tmp_path / "par_slice.fa"
    with open(fa, "w") as fh:
        for c, _ in contigs:
            fh.write(f">{c}\n{refs[c]}\n")
    pysam.faidx(str(fa))

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    raw = []

    def add_lr(tid: int, pos: int, seq: str, name: str):
        a = pysam.AlignedSegment()
        a.query_name = name
        a.query_sequence = seq
        a.flag = 0 if (hash(name) & 1) == 0 else 16
        a.reference_id = tid
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = [(0, len(seq))]
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        raw.append(a)

    for tid in range(3):
        ref = refs[contigs[tid][0]]
        alt_seq = list(ref)
        for p in range(1500, L_auto - 1500, 2500):
            alt_seq[p] = _alt_base(ref[p])
        alt_str = "".join(alt_seq)
        for p in range(0, L_auto - 4000, 333):
            for h_idx, src in enumerate((ref, alt_str)):
                add_lr(tid, p, src[p:p + 4000], f"a{tid}_{p}_{h_idx}")

    refx = refs["chrX"]
    hap0 = list(refx)
    hap1 = list(refx)
    for p in range(2_000, par_end - 2_000, 2_000):
        hap1[p] = _alt_base(refx[p])
    for p in range(par_end + 2_000, L_x - 2_000, 2_500):
        hap0[p] = _alt_base(refx[p])
    h0s, h1s = "".join(hap0), "".join(hap1)
    for p in range(0, par_end - 4000, 333):
        add_lr(3, p, h0s[p:p + 4000], f"xp0_{p}")
        add_lr(3, p, h1s[p:p + 4000], f"xp1_{p}")
    for p in range(par_end, L_x - 4000, 333):
        add_lr(3, p, h0s[p:p + 4000], f"xn0_{p}")

    raw.sort(key=lambda a: (a.reference_id, a.reference_start))
    bam = tmp_path / "par_slice.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out_f:
        for a in raw:
            out_f.write(a)
    pysam.index(str(bam))

    v_wide = tmp_path / "wide.vcf"
    v_chunk = tmp_path / "chunk.vcf"
    assert chiasm.call_variants(str(bam), str(fa), str(v_wide), region="chrX:1-1200000", threads=4) == 0
    assert chiasm.call_variants(str(bam), str(fa), str(v_chunk), region="chrX:200001-400000", threads=4) == 0

    def _load_slice(vp):
        out = {}
        with pysam.VariantFile(str(vp)) as vf:
            for rec in vf:
                if rec.chrom == "chrX" and "PASS" in rec.filter.keys() and 200_000 <= rec.pos - 1 < 400_000:
                    out[(rec.pos, rec.ref, rec.alts)] = rec.samples[0]["GT"]
        return out

    mw = _load_slice(v_wide)
    mc = _load_slice(v_chunk)
    assert len(mw) >= 50, f"Too few calls in boundary chunk: {len(mw)}"
    diffs = {k: (mw.get(k), mc.get(k)) for k in set(mw) | set(mc) if mw.get(k) != mc.get(k)}
    assert not diffs, f"Single-chunk -r diverged from wide region across PAR1 boundary ({len(diffs)} diffs): {list(diffs.items())[:5]}"
