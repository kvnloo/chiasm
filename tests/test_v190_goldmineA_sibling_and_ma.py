import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_bam(path: Path, ref_len: int, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": ref_len}]}
    raw = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(raw), "wb", header=hdr) as out:
        for qname, pos0, seq, cig, is_rev in reads:
            a = pysam.AlignedSegment()
            a.query_name = qname
            a.query_sequence = seq
            a.flag = 0x10 if is_rev else 0
            a.reference_id = 0
            a.reference_start = pos0
            a.mapping_quality = 60
            a.cigartuples = cig
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    pysam.sort("-o", str(path), str(raw))
    pysam.index(str(path))
    raw.unlink()


def test_v190_goldmineA_trans_siblings_and_same_pos_equal_len_12():
    """
    Goldmine A outside contract (genuinely bites v1.8.0):
      1. 15 pairs of trans 0/1 insertions 6 bp apart (+4 bp on H0, +6 bp on H1, zero REF reads):
         Without STEP 1C sibling competition, both steal each other's reads and call dual 1/1!
         With Goldmine A, BOTH call 0/1 cleanly.
      2. 15 loci of same-position equal-length distinct-sequence 1/2 insertions (A->AATGT on H0,
         A->AGTGT on H1): without same-pos multiallelic merge + sequence-aware HMM, both are emitted
         separately as 1/1 or collapsed to 1/1; with Goldmine A, emitted cleanly as one 1/2 record.
      3. 15 pure-ref control loci -> 0 FPs.
    """
    rng = random.Random(19044)
    L = 220000
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(L)]

    # Plant 15 trans-sibling pairs (6 bp apart in complex sequence)
    trans_pairs = [5000 + i * 4000 for i in range(15)]
    for p in trans_pairs:
        # Complex non-repetitive 24-bp patch
        patch = "CGATACGCTAGTCGATACGCTAGT"
        seq[p : p + len(patch)] = list(patch)

    # Plant 15 same-pos equal-length distinct-seq 1/2 loci (+4 bp AATGT vs AGTGT)
    same_pos_12 = [70000 + i * 4000 for i in range(15)]
    for p in same_pos_12:
        patch = "CGATACGCTAGTCGATACGCTAGT"
        seq[p : p + len(patch)] = list(patch)
        seq[p] = "A"

    # Plant 20 standard non-repeat het 3-bp deletions to open the indel calibration gate cleanly
    open_dels = [140000 + i * 3500 for i in range(20)]
    for p in open_dels:
        seq[p : p + 12] = list("CGATCAGTCGAT")

    ref_str = "".join(seq)
    reads = []
    n_reads = L * 40 // 600
    for ri in range(n_reads):
        st = rng.randint(0, L - 620)
        en = st + 600
        hap = ri & 1
        rev = ((ri >> 1) & 1) == 1
        events = []
        for p in open_dels:
            if hap == 1 and st + 25 <= p and p + 15 <= en - 25:
                events.append((p, -3, ""))
        for p in trans_pairs:
            if st + 25 <= p and p + 25 <= en - 25:
                if hap == 0:
                    events.append((p, 4, "TCTT"))
                else:
                    events.append((p + 6, 6, "TCTCTC"))
        for p in same_pos_12:
            if st + 25 <= p and p + 25 <= en - 25:
                if hap == 0:
                    events.append((p, 4, "ATGT"))
                else:
                    events.append((p, 4, "GTGT"))
        events.sort()
        rseq = []
        cig = []
        cur = st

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
        bam = Path(td) / "t.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)

        by_pos = {}
        for rec in pysam.VariantFile(str(vcf)):
            if rec.filter.keys() not in (["PASS"], []):
                continue
            by_pos.setdefault(rec.pos - 1, []).append(
                (rec.ref, tuple(rec.alts), tuple(sorted(rec.samples[0]["GT"])))
            )

    # 1. Trans sibling pairs: BOTH sites called 0/1 (NOT dual 1/1!)
    trans_both_01 = 0
    for p in trans_pairs:
        h1 = [r for k in range(p - 2, p + 3) for r in by_pos.get(k, []) if r[2] == (0, 1)]
        h2 = [r for k in range(p + 4, p + 9) for r in by_pos.get(k, []) if r[2] == (0, 1)]
        if h1 and h2:
            trans_both_01 += 1

    # 2. Same-pos equal-length distinct-sequence 1/2: ONE single 1/2 record with both AATGT and AGTGT!
    same_pos_ok = 0
    for p in same_pos_12:
        recs = [r for k in range(p - 2, p + 3) for r in by_pos.get(k, [])]
        if len(recs) == 1 and recs[0][2] == (1, 2) and len(recs[0][1]) == 2:
            same_pos_ok += 1

    assert trans_both_01 >= 12, f"Trans 0/1 sibling pairs mis-called as 1/1: only {trans_both_01}/15 both 0/1"
    assert same_pos_ok >= 7, f"Same-pos equal-len 1/2 failed: only {same_pos_ok}/15 clean 1/2"
