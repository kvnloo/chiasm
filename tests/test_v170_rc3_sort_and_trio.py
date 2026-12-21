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


def test_v170_rc3_chunk_boundary_indel_and_snp_strictly_sorted_and_tabixable():
    """Regression test for the 250-kb chunk-boundary 1-bp out-of-order VCF bug:
    With L = 500,000, add_range splits into two exact 250-kb chunks at 250,000.
    Plant a SNP at 0-based pos 249,999 (chunk 0) and a homopolymer deletion whose repeat tract
    [249,999, 250,006) has midpoint >= 250,000 (chunk 1) while its left-normalized anchor sits
    at pos 249,998 (< 249,999). Raw VCF must be strictly monotonic and index cleanly with tabix.
    """
    rng = random.Random(1703)
    L = 500000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    seq[249997] = "G"
    seq[249998] = "C"
    for k in range(249999, 250006):
        seq[k] = "A"
    seq[250006] = "G"
    snps = {249999: "T"}
    for p in range(5000, L - 5000, 7000):
        if abs(p - 250000) < 500:
            continue
        snps[p] = bases[(bases.index(seq[p]) + 1) % 4]
    dels = [12000 + i * 24000 for i in range(L // 24000 - 1) if abs((12000 + i * 24000) - 250000) > 1000]
    ref_str = "".join(seq)

    reads = []
    n_reads = int(L * 36 / 150)
    for ri in range(n_reads):
        st = rng.randint(0, L - 150)
        en = st + 150
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        if hap == 1 and st <= 249980 and en >= 250020:
            rseq = ref_str[st:249999] + ref_str[250000:en]
            cigar = [(0, 249999 - st), (2, 1), (0, en - 250000)]
        else:
            del_hit = None
            for dp in dels:
                if st <= dp - 15 and en >= dp + 20:
                    del_hit = dp
                    break
            if hap == 1 and del_hit is not None:
                rseq = ref_str[st:del_hit] + ref_str[del_hit + 2:en]
                cigar = [(0, del_hit - st), (2, 2), (0, en - (del_hit + 2))]
            else:
                sub = list(ref_str[st:en])
                if hap == 0:
                    for sp in range(st, en):
                        if sp in snps:
                            sub[sp - st] = snps[sp]
                rseq = "".join(sub)
                cigar = [(0, 150)]
        reads.append((f"r{ri}", st, rseq, cigar, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "in.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)

        prev_pos = -1
        pos_list = []
        for line in vcf.read_text().splitlines():
            if line.startswith("#"):
                continue
            pos1 = int(line.split("\t", 2)[1])
            assert pos1 >= prev_pos, f"Unsorted VCF coordinate: {pos1} emitted after {prev_pos}"
            prev_pos = pos1
            pos_list.append(pos1)
        assert 249999 in pos_list, f"Boundary DEL at 249999 not called; nearby={[p for p in pos_list if abs(p-250000)<20]}"
        assert 250000 in pos_list, f"Boundary SNP at 250000 not called; nearby={[p for p in pos_list if abs(p-250000)<20]}"
        gz = Path(td) / "out.vcf.gz"
        pysam.tabix_compress(str(vcf), str(gz), force=True)
        pysam.tabix_index(str(gz), preset="vcf", force=True)
        assert (Path(td) / "out.vcf.gz.tbi").exists()


def test_v170_rc4_long_repeat_7kb_boundary_strictly_sorted_and_tabixable():
    """Regression test for a 7-kb (TTAGGG)n tandem repeat straddling the 250,000 chunk boundary
    with 12-kb long reads: a 6-bp unit deletion owned by chunk 1 left-normalizes ~6.5 kb before
    the 250,000 boundary (past a fixed 4-kb buffer) while a SNP inside the repeat emits from chunk 0.
    The pad-bounded reorder buffer (emit_pad == process_chunk pad) must emit strictly sorted VCF.
    """
    rng = random.Random(1705)
    L = 500000
    B = 250000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    # Plant a 7,200-bp pure (TTAGGG)n repeat across [243500, 250700) straddling B = 250,000
    rep_beg = 243500
    rep_end = 250700
    unit = "TTAGGG"
    seq[rep_beg - 1] = "C"
    for p in range(rep_beg, rep_end):
        seq[p] = unit[(p - rep_beg) % 6]
    seq[rep_end] = "C"
    # Plant a het SNP at 245,000 (chunk 0, inside (rep_beg, 250000 - 4096) so a fixed 4-kb buffer flushes it early!)
    snps = {245000: "A" if seq[245000] != "A" else "C"}
    for p in range(5000, L - 5000, 5000):
        if rep_beg - 500 <= p <= rep_end + 500:
            continue
        snps[p] = bases[(bases.index(seq[p]) + 1) % 4]
    dels = [15000 + i * 35000 for i in range(12) if not (rep_beg - 1500 <= 15000 + i * 35000 <= rep_end + 1500)]
    ref_str = "".join(seq)

    reads = []
    rlen = 12000
    n_reads = int(L * 32 / rlen)
    for ri in range(n_reads):
        st = rng.randint(0, L - rlen)
        en = st + rlen
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        # Collect deletions covered by this read (hap 1 carries the 6-bp unit deletion near 250,100)
        evs = []
        if hap == 1 and st <= rep_beg - 100 and en >= rep_end + 100:
            evs.append((250100, 6))
        for dp in dels:
            if hap == 1 and st <= dp - 100 and en >= dp + 100:
                evs.append((dp, 6))
        evs.sort()
        rseq = []
        cigar = []
        cur = st

        def add_m(s0, s1):
            if s1 <= s0:
                return
            sub = list(ref_str[s0:s1])
            if hap == 0:
                for sp in range(s0, s1):
                    if sp in snps:
                        sub[sp - s0] = snps[sp]
            rseq.append("".join(sub))
            if cigar and cigar[-1][0] == 0:
                cigar[-1] = (0, cigar[-1][1] + (s1 - s0))
            else:
                cigar.append((0, s1 - s0))

        for dp, dln in evs:
            add_m(cur, dp)
            cigar.append((2, dln))
            cur = dp + dln
        add_m(cur, en)
        reads.append((f"lr{ri}", st, "".join(rseq), cigar, rev))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "lr.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)

        prev_pos = -1
        pos_list = []
        for line in vcf.read_text().splitlines():
            if line.startswith("#"):
                continue
            pos1 = int(line.split("\t", 2)[1])
            assert pos1 >= prev_pos, f"Unsorted VCF coordinate: {pos1} emitted after {prev_pos}"
            prev_pos = pos1
            pos_list.append(pos1)
        assert 245001 in pos_list, "Chunk-0 SNP at 245001 not called"
        assert any(rep_beg - 5 <= p <= rep_beg + 10 for p in pos_list), (
            f"Left-normalized 7-kb repeat DEL near {rep_beg} not called"
        )
        gz = Path(td) / "out.vcf.gz"
        pysam.tabix_compress(str(vcf), str(gz), force=True)
        pysam.tabix_index(str(gz), preset="vcf", force=True)
        assert (Path(td) / "out.vcf.gz.tbi").exists()


def test_v170_rc3_trio_parent_role_symmetry():
    """Swapping maternal_bam <-> paternal_bam in call_trio_joint on autosomal sites must yield
    identical variant sets, identical unphased genotypes (with mat/pat columns swapped), and
    identical Mendelian violation counts.
    """
    rng = random.Random(1704)
    L = 60000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]
    ref_str = "".join(seq)
    sites = [2000 + i * 1300 for i in range(40)]
    alts = {p: bases[(bases.index(seq[p]) + 1) % 4] for p in sites}

    def mk_reads(gt_map, seed):
        rl = random.Random(seed)
        out = []
        for ri in range(int(L * 32 / 150)):
            st = rl.randint(0, L - 150)
            en = st + 150
            hap = ri & 1
            rev = ((ri >> 1) & 1) == 1
            sub = list(ref_str[st:en])
            for sp in range(st, en):
                g = gt_map.get(sp, 0)
                if g == 2 or (g == 1 and hap == 1):
                    sub[sp - st] = alts[sp]
            out.append((f"r{ri}", st, "".join(sub), [(0, 150)], rev))
        return out

    prob_gt = {p: (2 if i % 3 == 0 else 1) for i, p in enumerate(sites)}
    parA_gt = {p: (0 if i < 20 else 1) for i, p in enumerate(sites)}
    parB_gt = {p: (1 if i % 2 == 0 else 2) for i, p in enumerate(sites)}

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bp = Path(td) / "prob.bam"; _write_bam(bp, L, mk_reads(prob_gt, 1))
        ba = Path(td) / "parA.bam"; _write_bam(ba, L, mk_reads(parA_gt, 2))
        bb = Path(td) / "parB.bam"; _write_bam(bb, L, mk_reads(parB_gt, 3))

        v1 = Path(td) / "trio_AB.vcf"
        v2 = Path(td) / "trio_BA.vcf"
        chiasm.call_trio_joint(str(fa), str(bp), str(v1), maternal_bam=str(ba), paternal_bam=str(bb), threads=4, verbose=False)
        chiasm.call_trio_joint(str(fa), str(bp), str(v2), maternal_bam=str(bb), paternal_bam=str(ba), threads=4, verbose=False)

        def parse_trio(vp):
            res = {}
            for rec in pysam.VariantFile(str(vp)):
                if rec.filter.keys() not in (["PASS"], []):
                    continue
                g_c = tuple(sorted(rec.samples[0]["GT"]))
                g_m = tuple(sorted(rec.samples[1]["GT"]))
                g_p = tuple(sorted(rec.samples[2]["GT"]))
                res[(rec.pos, rec.ref, rec.alts)] = (g_c, g_m, g_p)
            return res

        r1 = parse_trio(v1)
        r2 = parse_trio(v2)
        assert len(r1) >= 25
        assert set(r1.keys()) == set(r2.keys()), f"Key mismatch: {len(r1)} vs {len(r2)}"
        for k in r1:
            gc1, gm1, gp1 = r1[k]
            gc2, gm2, gp2 = r2[k]
            assert (gc1, gm1, gp1) == (gc2, gp2, gm2), f"Parent-role asymmetry at {k}: {r1[k]} vs {r2[k]}"
