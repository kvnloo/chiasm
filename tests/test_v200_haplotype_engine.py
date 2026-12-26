"""Haplotype engine: sequence of changed copies, uncertain reads, deep amplicons and copy number of contigs."""

from __future__ import annotations

import math
import pathlib
import random

import pysam
import pytest

import chiasm

ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}


def _seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _read(name, tid, pos, seq, cigar=None, flag=0, mapq=60, mate=None, tlen=0):
    a = pysam.AlignedSegment()
    a.query_name, a.reference_id, a.reference_start, a.flag, a.mapping_quality = name, tid, pos, flag, mapq
    a.query_sequence = seq
    a.cigar = cigar or [(0, len(seq))]
    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if mate is not None:
        a.next_reference_id, a.next_reference_start, a.template_length = tid, mate, tlen
    return a


def _call(tmp_path: pathlib.Path, name: str, contigs: dict, reads: list) -> list:
    """PASS records as (contig, 0-based position, REF, ALTs, sorted genotype, depths, QUAL)"""
    fa, bam, vcf = (tmp_path / f"{name}.{x}" for x in ("fa", "bam", "vcf"))
    fa.write_text("".join(f">{c}\n{s}\n" for c, s in contigs.items()))
    pysam.faidx(str(fa))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": len(s)} for c, s in contigs.items()]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for r in sorted(reads, key=lambda r: (r.reference_id, r.reference_start)):
            out.write(r)
    pysam.index(str(bam))
    assert chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False, small_only=True) == 0
    return [
        (r.chrom, r.pos - 1, r.ref, r.alts, tuple(sorted(r.samples[0]["GT"])), tuple(r.samples[0]["AD"]), r.qual)
        for r in pysam.VariantFile(str(vcf))
        if list(r.filter.keys()) in ([], ["PASS"])
    ]


def test_adjacent_insertions_leave_the_right_sequence(tmp_path):
    """TT -> TATA is two insertions of one base, or one insertion of two bases and a substitution: the sequence of the changed copy has to come out right."""
    rng = random.Random(11)
    s = list(_seq(rng, 40000))
    loci = [2000 + 2500 * i for i in range(15)]
    for p in loci:
        s[p - 10 : p + 12] = "GACTGCAGCGTTCGACATGCAG"
    ref, reads = "".join(s), []
    for p in loci:
        t = p + 1  # ref[t - 1 : t + 1] == "TT"
        assert ref[t - 1 : t + 1] == "TT"
        for i in range(40):
            st = t - 130 + 3 * i
            if i % 2:
                reads.append(_read(f"r{p}_{i}", 0, st, ref[st : st + 150], flag=16 * (i // 2 % 2)))
            else:
                a = t - st
                q = (ref[st:t] + "A" + ref[t] + "A" + ref[t + 1 : t + 200])[:150]
                cigar = [(0, a), (1, 1), (0, 1), (1, 1), (0, 150 - a - 3)] if a + 3 < 150 else None
                if cigar:
                    reads.append(_read(f"r{p}_{i}", 0, st, q, cigar, flag=16 * (i // 2 % 2)))
    calls = _call(tmp_path, "ins", {"c1": ref}, reads)
    for p in loci:
        t, w = p + 1, ref[p - 20 : p + 30]
        for _, pos, r, alts, gt, _, _ in sorted((c for c in calls if p - 20 <= c[1] < p + 20), reverse=True):
            assert gt == (0, 1)
            k = pos - (p - 20)
            w = w[:k] + alts[0] + w[k + len(r) :]
        assert w == ref[p - 20 : t] + "A" + ref[t] + "A" + ref[t + 1 : p + 30]


@pytest.mark.parametrize("mapq", [60, 6])
def test_misplaced_reads_give_no_certain_deletion(tmp_path, mapq):
    """At mapping quality 6 one read in four is misplaced, and a look-alike copy with a deletion explains 20 of 40 reads as well as a variant does."""
    rng = random.Random(7)
    ref, reads = _seq(rng, 20000), []
    for p in (5000, 9000, 13000):
        for i in range(40):
            st = p - 125 + 5 * (i // 2)
            a = p - st
            if i % 2:
                reads.append(_read(f"r{p}_{i}", 0, st, ref[st : st + 150], mapq=mapq, flag=16 * (i // 2 % 2)))
            else:
                reads.append(_read(f"r{p}_{i}", 0, st, ref[st:p] + ref[p + 2 : p + 152 - a], [(0, a), (2, 2), (0, 150 - a)], mapq=mapq, flag=16 * (i // 2 % 2)))
    calls = _call(tmp_path, "mq", {"c1": ref}, reads)
    if mapq == 60:
        assert [(len(c[2]) - len(c[3][0]), c[4]) for c in calls] == [(2, (0, 1))] * 3
    else:
        assert all(c[6] < 60 for c in calls)


def test_two_insertions_at_one_place(tmp_path):
    """Two insertions at one place get the same genotype and read counts whether they are equally long or not; their qualities differ by how common either length is."""
    rng = random.Random(1909)
    s = list(_seq(rng, 20000))
    loci = [3000 + 2000 * i for i in range(6)]
    for p in loci:
        s[p : p + 12] = "CGATCAGTCGAT"
    ref, reads = "".join(s), []
    for k, p in enumerate(loci):
        for i in range(40):
            ins = "ATGT" if i % 2 else ("CTGT", "CTGTC")[k % 2]
            st = p - 120 + 5 * (i // 2)
            a = p + 3 - st  # behind CGA, so that neither insertion can be written farther to the left
            reads.append(_read(f"r{p}_{i}", 0, st, (ref[st : p + 3] + ins + ref[p + 3 : p + 160])[:150], [(0, a), (1, len(ins)), (0, 150 - a - len(ins))], flag=16 * (i // 2 % 2)))
    calls = _call(tmp_path, "two", {"c1": ref}, reads)
    assert [(c[1], c[4], c[5][0], sorted(c[5][1:])) for c in calls] == [(p + 2, (1, 2), 0, [20, 20]) for p in loci]
    assert max(c[6] for c in calls) - min(c[6] for c in calls) < 10


def test_deep_amplicons_whose_reads_all_share_their_ends(tmp_path):
    """8000 reads with the same ends are as many molecules, not copies of a few: both kinds of substitutions and a deletion keep their genotypes, and nothing else is called."""
    rng = random.Random(23)
    ref, reads, truth = _seq(rng, 60000), [], {}
    for k, kind in enumerate(("het", "hom", "del", "hom")):
        st, p = 10000 + 12000 * k, 10000 + 12000 * k + 70
        truth[p] = (0, 1) if kind != "hom" else (1, 1)
        for i in range(8000):
            q, cigar = ref[st : st + 150], None
            if kind == "hom" or i % 2:
                q = q[:70] + ALT[ref[p]] + q[71:] if kind != "del" else ref[st:p] + ref[p + 3 : p + 83]
                cigar = [(0, 70), (2, 3), (0, 80)] if kind == "del" else None
            if rng.random() < 0.15:
                j = rng.randrange(150)
                q = q[:j] + ALT[q[j]] + q[j + 1 :]
            reads.append(_read(f"a{k}_{i}", 0, st, q, cigar))
    calls = _call(tmp_path, "amp", {"c1": ref}, reads)
    assert len(calls) == 4
    for (_, pos, r, alts, gt, _, _), p in zip(calls, sorted(truth)):
        assert abs(pos - p) <= 4 and gt == truth[p]


def test_homozygous_contig_is_not_a_single_copy(tmp_path):
    """A contig that is homozygous over most of its length keeps two copies; one without heterozygous sites at half the depth has one."""
    rng = random.Random(41)
    contigs, reads, truth = {}, [], {}
    for t, (name, depth, roh, copies) in enumerate([("c1", 14, 0, 2), ("c2", 14, 0, 2), ("c3", 14, 0, 2), ("c4", 14, 0, 2), ("roh", 14, 0.8, 2), ("x", 7, 0, 1)]):
        n = 600000
        ref = contigs[name] = _seq(rng, n)
        haps = [list(ref), list(ref)]
        for p in rng.sample(range(200, n - 200), 900):
            both = copies == 1 or rng.random() < 0.4
            if not both and p < roh * n:
                continue
            k = rng.getrandbits(1)
            for h in (0, 1):
                if both or h == k:
                    haps[h][p] = ALT[ref[p]]
            truth[name, p] = (1, 1) if both else (0, 1)
        haps = ["".join(h) for h in haps]
        for i in range(n * depth // 150):
            st = rng.randrange(n - 150)
            reads.append(_read(f"{name}_{i}", t, st, haps[rng.getrandbits(1)][st : st + 150], flag=16 * rng.getrandbits(1)))
    calls = {(c[0], c[1]): c[4] for c in _call(tmp_path, "roh", contigs, reads)}
    assert {len(g) for (c, _), g in calls.items() if c == "x"} == {1}
    assert {len(g) for (c, _), g in calls.items() if c != "x"} == {2}
    het = [k for k, g in truth.items() if k[0] == "roh" and g == (0, 1)]
    assert len(het) > 50 and sum(calls.get(k) == (0, 1) for k in het) > 0.9 * len(het)


# Two stretches of GRCh38, chr1 from 167,449,002 and chr2 from 1,241,414, and what the accurate long reads of HG002 show there: number of reads, their changes at offsets from the start
WIDE = (
    "AGATAAGGGTTCCAAGGGAAGAGGGAAGAACAGGGCTGTATGATTTCTTAGGGGTAGCGCTTTATGAGCAAATGTTTCTCTTCTTGTATTTTTATTTCCATTAAAGTTGT"
    "TATGTTTTGAGCGATACTTTGTGATCATTTTTCTTTTCTTTTTTTTTTTTTTTTTTTTTGAGACAGAGTCTCGCTTTGTTGCCCAGGCTGGAGTGCAGTGGCATGATCTT"
    "GGCTGACTGCAACCTCCGCCTCCCAGGTTCAAGCGATTCTCCTGCCTCAGCCTCCCAGGCAGCCATGATTACAGGCACCTGCCACCACAC"
)
WIDE_READS = [
    *[(n, [(57, "T"), (148, "+" + "T" * k), (210, "A"), (229, "T")]) for n, k in ((4, 1), (6, 2), (2, 3), (1, 4))],
    (2, [(50, "+G"), (57, "T"), (148, "+TTT"), (210, "A"), (229, "T")]),
    (1, [(50, "-1"), (57, "T"), (148, "+TT"), (210, "A"), (229, "T")]),
    (1, [(57, "T"), (146, "C"), (147, "T"), (210, "A"), (229, "T")]),
    *[(n, [(57, "T"), (p, "+" + s)]) for n, p, s in ((10, 155, "TTTTTCTTTTTTTC"), (3, 154, "TTTTTTCTTTTTTTC"), (1, 154, "TTTTTCTTTTTTTC"), (2, 156, "TTTTCTTTTTTTC"), (2, 155, "TTTTCTTTTTTTC"), (1, 153, "TTTTTTCTTTTTTTC"))],
    (1, [(57, "T"), (114, "-1"), (155, "+TTTTTCTTTTTTTC")]),
    (1, [(57, "T"), (114, "-1"), (154, "+TTTTTTCTTTTTTTC")]),
    (1, [(57, "T"), (143, "+TTTCTTTTTTTT"), (155, "C")]),
]
TWICE = (
    "GAATTACTCCTCATGTTGGAAAGAGCACTGCTCCGGAGAGGAAAGCATTTTCTTTTTTTTTTATTATTATTATTATACTTTAAGTTTCAGGGTACATGTGCACAACGTGC"
    "AGGTTAGTTACATATGTATACATGTACCATGTGGTGCGCTGCACCCAGTAACTCATCATT"
)
TWICE_READS = [
    (20, []),
    (24, [(33, "T"), (59, "A"), (141, "+T")]),
    (1, [(33, "T"), (52, "-3"), (141, "+T")]),
    (1, [(33, "T"), (60, "+A"), (141, "+T")]),
    (1, [(33, "T"), (39, "-1"), (59, "A"), (141, "+T")]),
    *[(1, [c]) for c in ((60, "+TA"), (52, "+T"), (52, "-1"))],
]


def _spelled(rng, ref, start, groups):
    """long reads across the stretch at `start`; a change is a base, +inserted bases or -number of deleted ones"""
    reads = []
    for n, changes in groups:
        for _ in range(n):
            st, en = start - rng.randint(200, 1500), start + 400 + rng.randint(200, 1500)
            seq, cigar, p = "", [], st
            for offset, c in changes:
                q = start + offset
                if c[0] == "+":
                    seq, cigar, p = seq + ref[p:q] + c[1:], cigar + [(0, q - p), (1, len(c) - 1)], q
                elif c[0] == "-":
                    seq, cigar, p = seq + ref[p:q], cigar + [(0, q - p), (2, int(c[1:]))], q + int(c[1:])
                else:
                    seq, cigar, p = seq + ref[p:q] + c, cigar + [(0, q - p + 1)], q + 1
            reads.append(_read(f"r{len(reads)}", 0, st, seq + ref[p:en], cigar + [(0, en - p)], flag=16 * rng.getrandbits(1)))
    return reads


def test_no_change_rides_on_the_evidence_of_others(tmp_path):
    """A wide window has more combinations of changes than can be tried. An insertion that two of 39 reads show is not called, though every combination that was tried with the substitution of all reads had it."""
    rng = random.Random(5)
    ref = _seq(rng, 6000) + WIDE + _seq(rng, 6000)
    calls = _call(tmp_path, "wide", {"c1": ref}, _spelled(rng, ref, 6000, WIDE_READS))
    assert [(c[1] - 6000, c[4]) for c in calls] == [(57, (1, 1)), (147, (0, 1)), (154, (0, 1)), (210, (0, 1)), (229, (0, 1))]


def test_one_difference_is_called_once(tmp_path):
    """T to A at the end of a run of T is one substitution, not also a deletion from the run, which the same reads would show if they were written differently."""
    rng = random.Random(5)
    ref = _seq(rng, 6000) + TWICE + _seq(rng, 6000)
    calls = _call(tmp_path, "twice", {"c1": ref}, _spelled(rng, ref, 6000, TWICE_READS))
    assert [(c[1] - 6000, c[2], c[3], c[4]) for c in calls] == [(33, "C", ("T",), (0, 1)), (59, "T", ("A",), (0, 1)), (140, "G", ("GT",), (0, 1))]


@pytest.mark.parametrize("seed", [3, 4, 5])
def test_old_haplotypes_are_not_taken_for_foreign_copies(tmp_path, seed):
    """Where the two copies of a genome parted long ago, as in the genes of the immune system, a read has as many differences and as often a clipped end as one of a foreign copy. But such reads split the usual depth, and those of a foreign copy add to it.
    All variants of the old stretch have to be called; of the foreign differences 4 to 14% are called with these seeds, where one of six stretches happens to look like an old one."""
    rng, n, old = random.Random(seed), 500_000, range(249_600, 250_400)
    ref = _seq(rng, n)
    copies = [list(ref), list(ref)]
    for p in range(300, n - 300):
        if p not in old and rng.random() < 0.006:
            for copy in rng.choice([copies, copies[:1], copies[1:]]):
                copy[p] = ALT[ref[p]]
    changed = [p for p in old if rng.random() < 0.06]
    for p in changed:
        copies[0][p] = ALT[ref[p]]
    reads = []

    def lay(copy, start, end, depth, mapq, clipped):
        for _ in range(round((end - start) * depth / 150)):
            st = min(start + rng.randrange(end - start), n - 150)
            seq, cut = "".join(copy[st : st + 150]), 0
            if rng.random() < clipped and sum(a != b for a, b in zip(seq, ref[st : st + 150])) > 2:
                cut = rng.randint(10, 50)
                seq = seq[: 150 - cut] + _seq(rng, cut)
            reads.append(_read(f"r{len(reads)}", 0, st, seq, [(0, 150 - cut), (4, cut)][: 1 + (cut > 0)], flag=16 * rng.getrandbits(1), mapq=mapq))

    for start in range(0, n, 2000):
        depth = 15 * math.exp(rng.gauss(0, 0.25))  # of each copy: uneven, as in real data
        for copy in copies:
            lay(copy, start, start + 2000, depth, 60, 0.4)
    foreign = set()
    for start, times, mapq in ((40_000, 2, 60), (110_000, 1, 60), (180_000, 1, 50), (320_000, 1, 30), (390_000, 2, 60), (460_000, 1, 60)):
        copy = list(ref)
        for p in range(start, start + 3000):
            if rng.random() < 0.03:
                copy[p] = ALT[ref[p]]
                foreign.add(p)
        lay(copy, start, start + 3000, 30 * times, mapq, 0.3)
    calls = {c[1]: c[4] for c in _call(tmp_path, "old", {"c1": ref}, reads)}
    assert [p for p in changed if calls.get(p) != (0, 1)] == []
    assert len(foreign & calls.keys()) < 0.25 * len(foreign)
