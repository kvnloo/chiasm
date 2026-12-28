"""Several machines that have read one sample, and families that are called together."""

from __future__ import annotations

import random

import pysam
import pytest

import chiasm
from test_v200_haplotype_engine import ALT, _read, _seq
from test_v230_haplotype_engine import _cigar

PEOPLE = ("PROBAND", "MATERNAL", "PATERNAL")


def _bam(path, contigs, reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": len(s)} for c, s in contigs.items()]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in sorted(reads, key=lambda r: (r.reference_id, r.reference_start)):
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _fasta(path, contigs):
    path.write_text("".join(f">{c}\n{s}\n" for c, s in contigs.items()))
    pysam.faidx(str(path))
    return str(path)


def _variants(rng, ref, step):
    """places with another allele: position -> (bases lost, bases gained)"""
    v = {}
    for p in range(500, len(ref) - 500, step):
        p += rng.randrange(step // 2)
        k = rng.random()
        if k < 0.8:
            v[p] = (1, ALT[ref[p]])
        elif ref[p] != ref[p + 1] != ref[p + 2] != ref[p + 3]:
            v[p] = (rng.randrange(1, 3), "") if k < 0.9 else (0, ALT[ref[p]] + ALT[ref[p - 1]] if ALT[ref[p]] != ref[p - 1] else "GATTC")
    return v


def _reads(rng, ref, copies, variants, depth, length, name, error=0.003, more=None):
    """reads of a person whose copies have these variants; more(p, strand, base): what the machine makes of a base"""
    out = []
    for i in range(int(depth * len(ref) / length)):
        has, st, rev = copies[rng.randrange(len(copies))], rng.randrange(0, len(ref) - length - 10), rng.getrandbits(1)
        seq, (cigar, add), q, en = [], _cigar(), st, st + length
        while q in has or q - 1 in has or q - 2 in has:
            q += 1
        first = q
        while q < en:
            lost, won = variants[q] if q in has else (1, ref[q])
            if len(won) == 1 and lost == 1:
                b = more(q, rev, won) if more else won
                seq.append(rng.choice([x for x in "ACGT" if x != b]) if rng.random() < error else b)
                add(0, 1)
                q += 1
            elif lost:
                if q + lost >= en:
                    break
                add(2, lost)
                q += lost
            else:
                seq.append(won + ref[q])
                add(1, len(won))
                add(0, 1)
                q += 1
        out.append(_read(f"{name}{i}", 0, first, "".join(seq), cigar, flag=16 * rev))
    return out


def _truth(ref, variants, copies):
    t = {}
    for p in sorted(set().union(*copies)):
        lost, won = variants[p]
        t[p] = (lost, won, sum(p in c for c in copies))
    return t


def _score(ref, truth, calls):
    """missed variants, false ones and wrong genotypes. calls: (position, REF, ALT, copies)"""
    left, false, wrong = dict(truth), 0, 0
    for p, r, a, n in calls:
        hit = None
        for q in range(p - 6, p + 7):
            if q in left:
                lost, won, k = left[q]
                a0, b0 = min(p, q) - 20, max(p + len(r), q + lost) + 20
                if ref[a0:p] + a + ref[p + len(r) : b0] == ref[a0:q] + won + ref[q + lost : b0]:
                    hit = q
        if hit is None:
            false += 1
        else:
            wrong += left.pop(hit)[2] != n
    return len(left), false, wrong


def _alone(vcf):
    out = []
    for r in pysam.VariantFile(vcf):
        g = [a for a in r.samples[0]["GT"] if a]
        if list(r.filter.keys()) in ([], ["PASS"]):
            out += [(r.pos - 1, r.ref, r.alleles[k], g.count(k)) for k in set(g)]
    return out


def _joint(vcf):
    """calls by person, and all records"""
    by, rows = {p: [] for p in PEOPLE}, []
    for r in pysam.VariantFile(vcf):
        rows.append(r)
        for p in r.samples:
            s = r.samples[p]
            if s["GT"][0] is None:
                continue
            g = sorted(s["GT"])
            if len(g) == 2 and s["PL"][0] is not None:
                assert s["PL"][g[1] * (g[1] + 1) // 2 + g[0]] == 0, str(r)
            if s.get("FT") in (None, "PASS"):
                by[p] += [(r.pos - 1, r.ref, r.alleles[k], g.count(k)) for k in set(g) if k]
    return by, rows


@pytest.fixture(scope="module")
def family(tmp_path_factory):
    """Three persons, read nine times each, and what is true of them. Three of the variants are new in the child."""
    d, rng = tmp_path_factory.mktemp("family"), random.Random(5)
    ref = _seq(rng, 300_000)
    variants = _variants(rng, ref, 700)
    # an allele has a frequency, and every copy of the parents has it with this chance
    copies = [set() for _ in range(4)]
    for p in variants:
        f = rng.random() ** 2
        for c in copies:
            if rng.random() < f:
                c.add(p)
    cut = len(ref) // 2
    child = [{p for p in copies[2 * z] if p < cut} | {p for p in copies[2 * z + 1] if p >= cut} for z in (0, 1)]
    who = {"PROBAND": child, "MATERNAL": copies[:2], "PATERNAL": copies[2:]}
    fa = _fasta(d / "r.fa", {"c1": ref})
    bam = {p: _bam(d / f"{p}.bam", {"c1": ref}, _reads(rng, ref, c, variants, 9, 150, p[0])) for p, c in who.items()}
    return d, ref, variants, who, fa, bam


def test_a_family_sees_more_than_its_members(family):
    d, ref, variants, who, fa, bam = family
    chiasm.call_trio_joint(fa, bam["PROBAND"], str(d / "t.vcf"), maternal_bam=bam["MATERNAL"], paternal_bam=bam["PATERNAL"], threads=4)
    by, rows = _joint(str(d / "t.vcf"))
    one = both = 0
    for p, copies in who.items():
        assert chiasm.call_variants(bam[p], fa, str(d / f"{p}.vcf"), threads=4, small_only=True) == 0
        t = _truth(ref, variants, copies)
        a, b = _score(ref, t, _alone(str(d / f"{p}.vcf"))), _score(ref, t, by[p])
        print(p, "of", len(t), "| missed, false, wrong genotype: alone", a, "| in the family", b)
        one, both = one + sum(a), both + sum(b)
    assert both < 0.6 * one
    # the copy of the father stands before that of the mother
    right = turned = 0
    for r in rows:
        s = r.samples["PROBAND"]
        q = next((q for q in range(r.pos - 6, r.pos + 6) if q in variants), None)
        if s.phased and s["GT"][0] != s["GT"][1] and q is not None and len(r.alts) == 1:
            mine = (q in who["PROBAND"][1], q in who["PROBAND"][0])
            if sum(mine) == 1:
                right, turned = right + ((s["GT"][0] == 1) == mine[0]), turned + ((s["GT"][0] == 1) != mine[0])
    print("phase right", right, "wrong", turned)
    assert right > 50 and turned <= 0.02 * right
    odd = [str(r).strip() for r in rows if r.info.get("INHERITANCE") in ("DE_NOVO", "MENDELIAN_VIOLATION")]
    print("\n".join(odd))
    assert len(odd) <= 1


def test_a_family_does_not_depend_on_the_order(family):
    d, ref, variants, who, fa, bam = family
    chiasm.call_trio_joint(fa, bam["PROBAND"], str(d / "a.vcf"), maternal_bam=bam["MATERNAL"], paternal_bam=bam["PATERNAL"], threads=1)
    chiasm.call_trio_joint(fa, bam["PROBAND"], str(d / "b.vcf"), maternal_bam=bam["PATERNAL"], paternal_bam=bam["MATERNAL"], threads=6)
    a, b = _joint(str(d / "a.vcf"))[0], _joint(str(d / "b.vcf"))[0]
    assert a["PROBAND"] == b["PROBAND"] and a["MATERNAL"] == b["PATERNAL"] and a["PATERNAL"] == b["MATERNAL"]


def test_new_mutations_and_what_a_place_shows_in_everybody(tmp_path):
    """Ten changes are new in the child. At sixty places the machine shows a wrong base in a part of the reads of one strand, whoever is read."""
    rng = random.Random(9)
    ref = _seq(rng, 300_000)
    variants = _variants(rng, ref, 1500)
    copies = [{p for p in variants if rng.random() < 0.4} for _ in range(4)]
    free = [p for p in range(1000, len(ref) - 1000, 997) if not any(abs(p - q) < 40 for q in variants)]
    rng.shuffle(free)
    new, bad = set(free[:10]), {p: rng.choice((0.4, 0.6, 0.8)) for p in free[10:70]}
    for p in new:
        variants[p] = (1, ALT[ref[p]])
    child = [set(copies[0]) | new, set(copies[2])]
    more = lambda p, rev, b: ALT[ALT[b]] if rev and p in bad and rng.random() < bad[p] else b
    who = {"PROBAND": child, "MATERNAL": copies[:2], "PATERNAL": copies[2:]}
    fa = _fasta(tmp_path / "r.fa", {"c1": ref})
    bam = {p: _bam(tmp_path / f"{p}.bam", {"c1": ref}, _reads(rng, ref, c, variants, 32, 150, p[0], more=more)) for p, c in who.items()}
    chiasm.call_trio_joint(fa, bam["PROBAND"], str(tmp_path / "t.vcf.gz"), maternal_bam=bam["MATERNAL"], paternal_bam=bam["PATERNAL"], threads=4)
    by, rows = _joint(str(tmp_path / "t.vcf.gz"))
    fresh = {r.pos - 1 for r in rows if r.info.get("INHERITANCE") == "DE_NOVO"}
    shown = {r.pos - 1 for r in rows} & set(bad)
    print("new", len(fresh & new), "of", len(new), "others called new", len(fresh - new), "| artefacts called", len(shown), "of", len(bad))
    assert len(fresh & new) >= 9 and not fresh - new
    assert len(shown) <= 1
    for p, c in who.items():
        s = _score(ref, _truth(ref, variants, c), by[p])
        print(p, "missed, false, wrong", s)
        assert sum(s) <= 4


def test_two_machines_see_more_than_either(tmp_path):
    """Long reads that often err in the length of runs, and short ones that cannot be placed in the copies of a repeat."""
    rng = random.Random(3)
    s = list(_seq(rng, 300_000))
    twins = [(20_000 + 40_000 * i, 38_000 + 40_000 * i) for i in range(6)]
    for a, b in twins:
        s[a : a + 900] = s[b : b + 900] = _seq(rng, 900)
    ref = "".join(s)
    variants = _variants(rng, ref, 600)
    copies = [{p for p in variants if rng.random() < 0.6} for _ in range(2)]
    twin = [x for t in twins for x in t]
    fa = _fasta(tmp_path / "r.fa", {"c1": ref})
    long_ = _reads(rng, ref, copies, variants, 7, 5000, "l", error=0.02)
    short = _reads(rng, ref, copies, variants, 9, 150, "s", error=0.002)
    for r in short:
        if any(x - 20 <= r.reference_start and r.reference_end <= x + 920 for x in twin):
            r.mapping_quality = 0
    a, b = _bam(tmp_path / "long.bam", {"c1": ref}, long_), _bam(tmp_path / "short.bam", {"c1": ref}, short)
    t, n, calls = _truth(ref, variants, copies), {}, {}
    for name, files in (("long", a), ("short", b), ("both", [a, b]), ("turned", [b, a])):
        assert chiasm.call_variants(files, fa, str(tmp_path / f"{name}.vcf"), threads=4, small_only=True) == 0
        calls[name] = _alone(str(tmp_path / f"{name}.vcf"))
        n[name] = _score(ref, t, calls[name])
        print(name, "missed, false, wrong", n[name], "of", len(t))
    assert sum(n["both"]) < 0.6 * min(sum(n["long"]), sum(n["short"]))
    assert calls["both"] == calls["turned"]


def test_an_allele_of_many_changes_is_passed_on(tmp_path):
    """The mother has copies on which five changes stand side by side, the father has some of them, and the child gets either copy from her. Nothing of
    this is new."""
    rng = random.Random(17)
    ref = _seq(rng, 200_000)
    variants, groups = {}, []
    for a in range(3000, len(ref) - 3000, 4000):
        g = set()
        for p in range(a, a + 40, 8):
            variants[p] = (1, ALT[ref[p]]) if rng.random() < 0.7 else (1, "")
            g.add(p)
        groups.append(g)
    old = [set(), set(), set(), set()]
    for g in groups:
        old[0] |= g
        if rng.random() < 0.5:
            old[2] |= set(sorted(g)[: rng.randrange(1, 4)])
    child = [{p for g in groups[: len(groups) // 2] for p in g}, set(old[2])]
    who = {"PROBAND": child, "MATERNAL": old[:2], "PATERNAL": old[2:]}
    fa = _fasta(tmp_path / "r.fa", {"c1": ref})
    bam = {p: _bam(tmp_path / f"{p}.bam", {"c1": ref}, _reads(rng, ref, c, variants, 24, 4000, p[0], error=0.01)) for p, c in who.items()}
    chiasm.call_trio_joint(fa, bam["PROBAND"], str(tmp_path / "t.vcf"), maternal_bam=bam["MATERNAL"], paternal_bam=bam["PATERNAL"], threads=4)
    by, rows = _joint(str(tmp_path / "t.vcf"))
    odd = [str(r).strip()[:140] for r in rows if r.info.get("INHERITANCE") in ("DE_NOVO", "MENDELIAN_VIOLATION")]
    print("calls", {p: len(v) for p, v in by.items()}, "| called new", len(odd), odd[:5])
    assert len(by["MATERNAL"]) > 0.8 * len(variants)
    assert not odd


def test_one_contig_of_a_family_is_called_as_in_the_whole(tmp_path):
    """What the errors of relatives have in common is learned from all contigs, whichever is asked for."""
    rng = random.Random(23)
    contigs, reads = {}, {p: [] for p in PEOPLE}
    for t, c in enumerate(("c1", "c2")):
        ref = contigs[c] = _seq(rng, 200_000)
        variants = _variants(rng, ref, 700)
        old = [{p for p in variants if rng.random() < 0.4} for _ in range(4)]
        for p, copies in {"PROBAND": [old[0], old[2]], "MATERNAL": old[:2], "PATERNAL": old[2:]}.items():
            for r in _reads(rng, ref, copies, variants, 12, 150, f"{p[0]}{c}_"):
                r.reference_id = t
                reads[p].append(r)
    fa = _fasta(tmp_path / "r.fa", contigs)
    bam = {p: _bam(tmp_path / f"{p}.bam", contigs, r) for p, r in reads.items()}
    lines = []
    for region in ("", "c2"):
        out = tmp_path / f"t{region}.vcf"
        chiasm.call_trio_joint(fa, bam["PROBAND"], str(out), maternal_bam=bam["MATERNAL"], paternal_bam=bam["PATERNAL"], region=region, threads=4)
        lines.append([x for x in out.read_text().splitlines() if x.startswith("c2\t")])
    print("lines", [len(x) for x in lines])
    assert len(lines[0]) > 100 and lines[0] == lines[1]



def test_trio_mismatched_sq_headers(tmp_path):
    """Fix #1: Parent BAMs with different @SQ target count or reversed contig order must not crash
    call_trio_joint and must match identical-header calling byte-for-byte."""
    rng = random.Random(2401)
    seq_a = _seq(rng, 120_000)
    seq_b = _seq(rng, 20_000)
    seq_d = _seq(rng, 10_000)
    fa = _fasta(tmp_path / "ref.fa", {"chrA": seq_a, "chrB": seq_b, "decoy": seq_d})
    vs = _variants(rng, seq_a, 900)
    mat_v = {p for p in vs if rng.random() < 0.5}

    def write_with_sq(path, sq_dict, copies, seed):
        r = random.Random(seed)
        tid_a = list(sq_dict.keys()).index("chrA")
        rds = _reads(r, seq_a, copies, vs, 30, 150, "r")
        for a in rds:
            a.reference_id = tid_a
        return _bam(path, sq_dict, rds)

    sq_full = {"chrA": seq_a, "chrB": seq_b, "decoy": seq_d}
    sq_short = {"chrA": seq_a}                                    # different @SQ count!
    sq_rev = {"decoy": seq_d, "chrB": seq_b, "chrA": seq_a}       # same @SQ count, reversed order!

    child    = write_with_sq(tmp_path / "child.bam",    sq_full,  [mat_v, set()], 101)
    mat_same = write_with_sq(tmp_path / "mat_same.bam", sq_full,  [mat_v, set()], 102)
    pat_same = write_with_sq(tmp_path / "pat_same.bam", sq_full,  [set(), set()], 103)
    mat_diff = write_with_sq(tmp_path / "mat_diff.bam", sq_short, [mat_v, set()], 102)
    pat_diff = write_with_sq(tmp_path / "pat_diff.bam", sq_rev,   [set(), set()], 103)

    v_same, v_diff = tmp_path / "same.vcf", tmp_path / "diff.vcf"
    chiasm.call_trio_joint(fa, child, str(v_same), maternal_bam=mat_same, paternal_bam=pat_same, region="chrA", threads=2)
    chiasm.call_trio_joint(fa, child, str(v_diff), maternal_bam=mat_diff, paternal_bam=pat_diff, region="chrA", threads=2)
    b1 = [l for l in v_same.read_text().splitlines() if not l.startswith("#")]
    b2 = [l for l in v_diff.read_text().splitlines() if not l.startswith("#")]
    assert len(b1) >= 20
    assert b1 == b2


def test_multibam_order_invariance_small(tmp_path):
    """Fix #2: Multi-machine chiasm small [A, B] must be 100% bit-identical to [B, A]."""
    rng = random.Random(2402)
    ref = _seq(rng, 120_000)
    fa = _fasta(tmp_path / "ref.fa", {"chr1": ref})
    vs = _variants(rng, ref, 900)
    copies = [{p for p in vs if rng.random() < 0.5}, set()]
    bam_short = _bam(tmp_path / "short.bam", {"chr1": ref}, _reads(random.Random(201), ref, copies, vs, 25, 150, "s", error=0.002))
    bam_long  = _bam(tmp_path / "long.bam",  {"chr1": ref}, _reads(random.Random(202), ref, copies, vs, 25, 600, "l", error=0.008))

    v_ab, v_ba = tmp_path / "ab.vcf", tmp_path / "ba.vcf"
    assert chiasm.call_variants([bam_short, bam_long], fa, str(v_ab), threads=2, small_only=True) == 0
    assert chiasm.call_variants([bam_long, bam_short], fa, str(v_ba), threads=2, small_only=True) == 0
    l_ab = [l for l in v_ab.read_text().splitlines() if not l.startswith("#")]
    l_ba = [l for l in v_ba.read_text().splitlines() if not l.startswith("#")]
    assert len(l_ab) >= 20
    assert l_ab == l_ba
