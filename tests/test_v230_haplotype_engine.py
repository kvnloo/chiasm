"""Haplotype engine: machines that stop counting, reads that say how sure they are of a gap, repeats beside other changes, and alleles that come from one
another."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys

import pathlib
import random

import pysam
import pytest

import chiasm
from test_v200_haplotype_engine import ALT, _call, _read, _seq


def _cigar():
    """a CIGAR that is written piece by piece"""
    c = []

    def add(op, k):
        if k and c and c[-1][0] == op:
            c[-1] = (op, c[-1][1] + k)
        elif k:
            c.append((op, k))

    return c, add


def test_a_machine_that_stops_counting(tmp_path):
    """Every run of more than twelve equal bases is shown with twelve. That is no loss of the sample, although most of the long runs look like one."""
    rng, n = random.Random(6), 240_000
    s, runs, p = list(_seq(rng, n)), {}, 300
    while p < n - 300:
        k = rng.randrange(4, 21)
        s[p : p + k] = rng.choice("AT") * k
        s[p - 1] = s[p + k] = "G" if rng.getrandbits(1) else "C"
        runs[p] = k
        p += k + 60
    ref = "".join(s)
    copies, truth = [dict(runs), dict(runs)], {}
    for at, k in runs.items():
        if rng.random() < 0.1:
            d = rng.choice([-2, -1, 1, 2])
            for c in copies if rng.random() < 0.4 else [rng.choice(copies)]:
                c[at] = k + d
            truth[at] = d
    inside = {q: at for at, k in runs.items() for q in range(at, at + k)}
    reads = []
    for i in range(n * 40 // 6000):
        st, copy = rng.randrange(0, n - 6000), copies[i % 2]
        en, q, seq = st + 6000, st, []
        while q in inside:
            q += 1
        while en in inside or en - 1 in inside:
            en -= 1
        first, (cigar, add) = q, _cigar()
        while q < en:
            if q in runs:
                k, m = runs[q], min(12, copy[q]) - (rng.random() < 0.05)
                seq.append(ref[q] * m)
                add(0, min(m, k))
                add(1, m - k) if m > k else add(2, k - m)
                q += k
                continue
            seq.append(ALT[ref[q]] if rng.random() < 0.01 else ref[q])
            add(0, 1)
            q += 1
        reads.append(_read(f"r{i}", 0, first, "".join(seq), cigar, flag=16 * rng.getrandbits(1)))
    found, false = set(), []
    for c in _call(tmp_path, "stops", {"c1": ref}, reads):
        if (at := inside.get(c[1] + 1)) in truth:
            found.add(at)
        elif len(c[2]) != 1 or any(len(a) != 1 for a in c[3]):
            false.append(c)
    # a change can be seen if one of the two lengths is below twelve
    seen = [at for at, d in truth.items() if min(runs[at], runs[at] + d) < 12]
    print("false", len(false), "of", sum(k > 12 for k in runs.values()), "| found", len(found & set(seen)), "of", len(seen))
    assert len(false) < 0.02 * sum(k > 12 for k in runs.values())
    assert len(found & set(seen)) > 0.8 * len(seen)


def test_reads_that_are_not_sure_of_a_gap(tmp_path):
    """Everywhere the machine adds a base to one read in fifty, and at some places to a third of the reads. The bases that it adds have low qualities. At
    other places the sample has gained a base on one copy, and these have the qualities of all bases."""
    rng, n = random.Random(8), 300_000
    s = list(_seq(rng, n))
    for p in range(2, n):  # no runs
        while s[p] == s[p - 1]:
            s[p] = rng.choice("ACGT")
    ref = "".join(s)
    hot, real = set(range(2000, n - 2000, 3000)), set(range(3500, n - 2000, 3000))
    new = {p: next(b for b in "ACGT" if b not in ref[p : p + 2]) for p in hot | real}
    reads = []
    for i in range(n * 40 // 5000):
        st, h, seq, qual, (cigar, add) = rng.randrange(0, n - 5000), i % 2, [], [], _cigar()
        for q in range(st, st + 5000):
            seq.append(ALT[ref[q]] if rng.random() < 0.003 else ref[q])
            qual.append(rng.randrange(25, 41))
            add(0, 1)
            if q in real and h:
                seq.append(new[q])
                qual.append(rng.randrange(25, 41))
                add(1, 1)
            elif rng.random() < (0.34 if q in hot else 0.02):
                seq.append(new.get(q) or next(b for b in "GTAC" if b not in ref[q : q + 2]))
                qual.append(rng.randrange(4, 12))
                add(1, 1)
        r = _read(f"r{i}", 0, st, "".join(seq), cigar, flag=16 * rng.getrandbits(1))
        r.query_qualities = pysam.qualitystring_to_array("".join(chr(33 + q) for q in qual))
        reads.append(r)
    calls = {c[1] for c in _call(tmp_path, "sure", {"c1": ref}, reads) if len(c[2]) < len(c[3][0])}
    print("found", len(calls & real), "of", len(real), "| at hot places", len(calls & hot), "of", len(hot), "| elsewhere", len(calls - hot - real))
    assert len(calls & real) > 0.95 * len(real)
    assert len(calls - real) <= 0.03 * len(hot)


def test_a_repeat_beside_other_changes(tmp_path):
    """Runs of ten bases, of which the machine shows many with nine, more often at some places than at others. Beside every other run one copy has a
    substitution and lacks three bases: that is no reason to judge the run in another way."""
    rng, n, run = random.Random(9), 300_000, 10
    s, loci = list(_seq(rng, n)), list(range(600, n - 600, 400))
    for p in loci:
        s[p - 1 : p + run + 1] = "G" + "A" * run + "C"
        s[p + run + 1 : p + run + 26] = "TCAGCTGACTCATGCAGTCAGATCG"
    ref = "".join(s)
    slip = {p: 1 / (1 + 2.7182818 ** -rng.gauss(-0.5, 1.2)) for p in loci}
    snp, gone = {}, {}
    for p in loci[::2]:
        snp[p + run + 6] = gone[p + run + 13] = rng.getrandbits(1)
    reads = []
    for i in range(n * 40 // 5000):
        st, h, seq, (cigar, add) = rng.randrange(0, n - 5050), i % 2, [], _cigar()
        q = st
        while q < st + 5000:
            if q in slip:
                k = run - (rng.random() < slip[q])
                seq.append("A" * k)
                add(0, k)
                add(2, run - k)
                q += run
            elif gone.get(q) == h and st + 5 < q < st + 4990:
                add(2, 3)
                q += 3
            else:
                b = ALT[ref[q]] if snp.get(q) == h else ref[q]
                seq.append(ALT[b] if rng.random() < 0.01 else b)
                add(0, 1)
                q += 1
        while cigar[-1][0] == 2:
            cigar.pop()
        reads.append(_read(f"r{i}", 0, st, "".join(seq), cigar, flag=16 * rng.getrandbits(1)))
    calls = _call(tmp_path, "beside", {"c1": ref}, reads)
    long = [c for c in calls if len(c[2]) != len(c[3][0])]
    false = [c for c in long if any(-3 <= c[1] - p <= run for p in loci)]
    print("found", sum(c[1] in snp for c in calls), "of", len(snp), "and", len(long) - len(false), "of", len(gone), "| runs called changed", len(false), "of", len(loci))
    assert sum(c[1] in snp for c in calls) > 0.97 * len(snp)
    assert len(long) - len(false) > 0.97 * len(gone)
    assert len(false) <= 0.01 * len(loci)


def test_an_artefact_in_a_run(tmp_path):
    """Copies of two molecules lack two bases of a run, always fifty bases from their ends, while other reads show the run as it is. At other runs one copy
    of the sample has lost two bases, and reads that begin anywhere show it."""
    rng, n = random.Random(12), 120_000
    s, loci = list(_seq(rng, n)), list(range(3000, n - 3000, 1500))
    for i, p in enumerate(loci):
        b = "ACGT"[i % 4]
        s[p : p + 7] = b * 7
        s[p - 1], s[p + 7] = ALT[b], ALT[b]
    ref = "".join(s)
    real, traps = loci[::2], loci[1::2]
    reads = []

    def lacks(name, st, at, rev):
        cut = [p for p in at if st + 20 < p < st + 1970]
        seq, (cigar, add), q = [], _cigar(), st
        for p in cut:
            seq.append(ref[q:p])
            add(0, p - q)
            add(2, 2)
            q = p + 2
        seq.append(ref[q : st + 2000])
        add(0, st + 2000 - q)
        reads.append(_read(name, 0, st, "".join(seq), cigar, flag=16 * rev))

    for i in range(n * 36 // 2000):
        lacks(f"r{i}", rng.randrange(0, n - 2010), real if i % 2 else [], i >> 1 & 1)
    for t, p in enumerate(traps):
        for k in range(18):
            lacks(f"t{t}_{k}", p - 1949 if k % 2 else p - 51, [p], k % 2)
    at = {c[1] for c in _call(tmp_path, "run", {"c1": ref}, reads)}
    hit = lambda v: sum(any(p - 2 <= x <= p + 7 for x in at) for p in v)
    print("found", hit(real), "of", len(real), "| artefacts called", hit(traps), "of", len(traps))
    assert hit(real) >= 0.95 * len(real)
    assert not hit(traps)


@pytest.mark.parametrize("depth", [8, 14])
def test_two_alleles_that_come_from_one_another(tmp_path, depth):
    """Both copies have changed a repeat that a substitution follows, but by one unit more on one of them. The second change came after the first one, and
    reads of a few molecules are enough to tell it."""
    rng, n = random.Random(10), 200_000
    s, loci = list(_seq(rng, n)), list(range(700, n - 700, 500))
    for p in loci:
        s[p - 3 : p + 27] = "GTC" + "CA" * 12 + "GGT"
    ref = "".join(s)
    pick = {p: rng.choice([(1, 2), (-1, -2), (1, 1), (-1, -1), (0, 0), (0, 0), (0, 0), (0, 0)]) for p in loci}
    reads = []
    for i in range(n * depth // 250):
        st, h = rng.randrange(0, n - 300), i % 2
        seq, (cigar, add), q = [], _cigar(), st
        while sum(map(len, seq)) < 250:
            if q in pick:
                d = pick[q][h]
                k = max(0, min(24 + 2 * d, 250 - sum(map(len, seq))))
                seq.append(("CA" * 20)[:k])
                add(0, min(k, 24))
                add(1, k - 24) if k > 24 else add(2, 24 - k)
                q += 24
                if pick[q - 24] != (0, 0) and sum(map(len, seq)) < 250:  # a substitution on both copies
                    seq.append("T")
                    add(0, 1)
                    q += 1
                continue
            seq.append(ALT[ref[q]] if rng.random() < 0.002 else ref[q])
            add(0, 1)
            q += 1
        while cigar[-1][0] == 2:
            cigar.pop()
        reads.append(_read(f"r{i}", 0, st, "".join(seq), cigar, flag=16 * rng.getrandbits(1)))
    calls = _call(tmp_path, "kin", {"c1": ref}, reads)
    right = 0
    two = [p for p in loci if pick[p][0] != pick[p][1]]
    for p in two:
        d = sorted(len(x[3][g - 1]) - len(x[2]) if g else 0 for x in calls if abs(x[1] - p + 1) <= 2 and len(x[2]) + sum(map(len, x[3])) > 2 for g in x[4])
        right += d == sorted(2 * x for x in pick[p])
    false = [c for c in calls if any(p - 5 < c[1] < p + 30 and pick[p] == (0, 0) for p in loci)]
    print("depth", depth, "| both alleles right", right, "of", len(two), "| false", len(false))
    assert not false
    assert right > (0.5 if depth < 10 else 0.8) * len(two)


def test_a_history_of_many_steps(tmp_path):
    """37 other bases stand in place of 330 in one copy, and the reads show that as many small changes. Such an allele has come about in the steps that make the
    likeliest history, not in those that it is written with: if it were priced by the latter, both copies would seem to have most of the changes."""
    place = (
        "GAGGGGTCCCCCAGACAAAGCCAAGGTTCTGAGAGTTGGCCCGAACACTGCTGGATTCCACGGCGGGGGCTTGGGACAGCCGGACTCAGAGACAGTAGGAGGTGACAATG"
        "TATATACATCACAATGATCACAATATAGCCCCACACGTGCCTTCCCCACCAACAGTCAGCTTGCCATGTCCCTTCCCCGACATCCCCATCTTAGTCCCAACACAGAGGCT"
        "CCCTCTGCCCTGTGTCTGTTTAGCCAGGATGCCACGGTTCTTCCCCCTTCTCCCATGTCCTCCTCCACACACCCTTCAAGGGCAACCCCAGAGATTTCTCCTCCATGATT"
        "TCTAAAGTCAGTGGTAAATCTGTTCCTCTTTAAAATCTCATCACACTGTTCACCACTTCCCCTATAATACAGTTCCGCATGGCCACGTCATACAACCCTGTCATATTGGT"
        "GAGCAATTGC"
    )  # GRCh38 chr20:23122606-23123055
    rng, n = random.Random(12), 240_000
    s = list(_seq(rng, n))
    lost = [20_000 + 40_000 * i for i in range(6)]
    for p in lost:
        s[p - 60 : p - 60 + len(place)] = place
    ref = "".join(s)
    copies = [{}, {}]
    for p in range(500, n // 2, 300):  # the other half has no more changes
        for c in copies if rng.random() < 0.4 else [rng.choice(copies)]:
            c[p] = ALT[ref[p]]
    pieces = [(2 * (i % 2), k) for i, k in enumerate((4, 4, 4, 1, 3, 1, 4, 3, 12, 2, 9, 282, 1))]
    reads = []
    for i in range(n * 30 // 8000):
        st = rng.randrange(0, n - 9000)
        q, seq, (cigar, add) = st, [], _cigar()
        while len(seq) < 8000:
            if i % 2 and q in lost and q > st:
                seq += "CTTCACCTGCAAGCCCTCCCACACGGTGACATGACAG"
                for op, k in [(0, 1), (2, 291), (0, 17), (2, 2), (0, 8), (1, 1), (0, 7), (2, 1), (0, 3)] if rng.random() < 0.2 else pieces:
                    add(op, k)
                q += 330
                continue
            b, x = copies[i % 2].get(q, ref[q]), rng.random()
            if x < 0.006 and q > st:
                add(2, 1)
            else:
                seq.append(ALT[b] if x < 0.012 else b)
                add(0, 1)
                if x > 0.996:
                    seq.append(rng.choice("ACGT"))
                    add(1, 1)
            q += 1
        if cigar[-1][0] == 2:
            cigar.pop()
        reads.append(_read(f"r{i}", 0, st, "".join(seq), cigar, flag=16 * rng.getrandbits(1)))
    fa, bam, vcf = (str(tmp_path / f"steps.{x}") for x in ("fa", "bam", "vcf"))
    pathlib.Path(fa).write_text(f">c1\n{ref}\n")
    pysam.faidx(fa)
    with pysam.AlignmentFile(bam, "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": n}]}) as out:
        for r in sorted(reads, key=lambda r: r.reference_start):
            out.write(r)
    pysam.index(bam)
    assert chiasm.call_variants(bam, fa, vcf, threads=4, verbose=False, small_only=True) == 0
    losses = [r for r in pysam.VariantFile(vcf) if len(r.ref) > 5 and any(0 <= r.pos - 1 - p < 330 for p in lost)]
    print("\n".join(str(r).strip()[:160] for r in losses))
    assert losses and all(sorted(r.samples[0]["GT"]) == [0, 1] for r in losses)


def test_anchor_edge_deletion_left_and_right_no_oob(tmp_path):
    """Mutant-proof regression for the HG008 hapfit.hpp negative-index crash:
    A 101-bp deletion reaching into either 30-bp read-anchoring margin
    (e.pos + e.rl > Ae - 30 on the right, or its RC mirror z - e.rl < As + 30 on
    the left) must expand [ca, cb] during PROBE and never index out of bounds
    under -D_GLIBCXX_ASSERTIONS + UBSan (both PROBE->SOLVE and direct SOLVE).
    Regression guard ensuring left and right anchor-margin deletions widen PROBE safely."""
    import os, pathlib, subprocess

    repo_root = pathlib.Path(__file__).resolve().parents[1]
    inc_core = repo_root / "src" / "chiasm_core"
    hts_inc = None
    for cand in (
        pathlib.Path(os.environ.get("CONDA_PREFIX", "")) / "include",
        pathlib.Path(sys.prefix) / "include",
        pathlib.Path("/usr/include"),
        pathlib.Path("/usr/local/include"),
        pathlib.Path("/usr/include"),
    ):
        if (cand / "htslib" / "sam.h").exists():
            hts_inc = cand
            break
    if hts_inc is None:
        pytest.skip("htslib headers not found")

    cpp = r"""
#include "hap/hapchunk.hpp"
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <vector>

static int run_edge_case(bool left_edge, bool with_probe) {
    std::mt19937_64 rng(left_edge ? 202602ULL : 202601ULL);
    hap::ChunkData C;
    C.wb = 0; C.we = 800;
    const int L = C.we - C.wb;
    C.ref.resize(L); C.rb.resize(L);
    const char* ACGT = "ACGT";
    for (int i = 0; i < L; ++i) {
        int b = int(rng() % 4);
        C.ref[i] = ACGT[b];
        C.rb[i] = uint8_t(b);
    }
    C.index();
    C.tr_of.assign(L, -1);
    C.cov.push_back({0, L});
    C.beg = 100; C.end = 700;

    // Core [395, 405] -> As=295, Ae=505 -> anchors [As+30, Ae-30] = [325, 475]
    // Right: [400, 501) crosses Ae-30=475; Left mirror: [299, 400) crosses As+30=325!
    const int del_pos = left_edge ? 299 : 400;
    const int del_len = 101;
    const int snp_pos = left_edge ? 403 : 397;
    const uint8_t snp_alt = uint8_t((C.rb[snp_pos] + 1) & 3);

    C.rd.resize(30);
    C.nfrag = 30;
    std::vector<int> cov_idx;
    for (int k = 0; k < 30; ++k) {
        cov_idx.push_back(k);
        auto& r = C.rd[k];
        r.rev = (k & 1); r.w = 0.999; r.mapq = 60; r.frag = k;
        const bool has_del = (k % 2 == 0);
        const int r0 = 200, r1 = 600;
        std::vector<uint8_t> sq, qq;
        std::vector<hap::Blk> blks;
        if (!has_del) {
            for (int p = r0; p < r1; ++p) {
                sq.push_back((p == snp_pos) ? snp_alt : C.rb[p]);
                qq.push_back(30);
            }
            blks.push_back({r0, 0, r1 - r0});
        } else {
            for (int p = r0; p < del_pos; ++p) { sq.push_back(C.rb[p]); qq.push_back(30); }
            blks.push_back({r0, 0, del_pos - r0});
            int q1 = (int)sq.size();
            for (int p = del_pos + del_len; p < r1; ++p) { sq.push_back(C.rb[p]); qq.push_back(30); }
            blks.push_back({del_pos + del_len, q1, r1 - (del_pos + del_len)});
        }
        r.s = C.store.take<uint8_t>(sq.size());
        r.q = C.store.take<uint8_t>(qq.size());
        r.m = C.store.take<hap::Blk>(blks.size());
        std::copy(sq.begin(), sq.end(), r.s.data());
        std::copy(qq.begin(), qq.end(), r.q.data());
        std::copy(blks.begin(), blks.end(), r.m.data());
        r.pos = r0; r.end = r1; r.qb = 0; r.qe = (int)sq.size();
    }

    auto md = std::make_unique<hap::Model>();
    md->laws = 1;
    md->go_base = 1e-4; md->ge = 0.2; md->pi_snp = 1e-3; md->pi_indel = 1e-4; md->depth = 30.0;
    for (int q = 0; q < 94; ++q) md->eq[q] = std::pow(10.0, -std::max(2, q) / 10.0);
    hap::GPrior gp;
    auto eng = std::make_unique<hap::Engine>(*md, gp);
    eng->settle_errors(C);
    eng->kf.assign(C.nfrag, 0.f);
    eng->lf.assign(C.nfrag, 400.f);
    eng->cova.assign(L, 30);

    int ca = 395, cb = 405;
    std::vector<hap::Ev> active = {
        {snp_pos, 1, std::string(1, ACGT[snp_alt])},
        {del_pos, del_len, ""},
    };
    hap::Engine::Plan plan;
    if (with_probe) {
        eng->window(C, cov_idx, ca, cb, active, 2, hap::Engine::PROBE, &plan);
        // Must have widened [ca, cb] to cover the anchor-crossing deletion!
        if (left_edge && ca > del_pos) return 11;
        if (!left_edge && cb < del_pos + del_len) return 12;
        if (ca != 395 || cb != 405) plan = {};
    }
    eng->window(C, cov_idx, ca, cb, active, 2, hap::Engine::SOLVE, &plan);
    // Also test direct SOLVE without PROBE widening.
    return 0;
    return 0;
}

int main() {
    for (bool probe : {false, true}) {
        for (bool left : {false, true}) {
            int rc = run_edge_case(left, probe);
            if (rc != 0) {
                std::cerr << "FAIL left=" << left << " probe=" << probe << " rc=" << rc << "\n";
                return rc;
            }
        }
    }
    std::cout << "ANCHOR_EDGE_DEL_OK\n";
    return 0;
}
"""
    src = tmp_path / "edge_del.cpp"
    exe = tmp_path / "edge_del"
    src.write_text(cpp)
    cxx = os.environ.get("CXX", "g++")
    subprocess.check_call([
        cxx, "-std=c++20", "-O1", "-g", "-D_GLIBCXX_ASSERTIONS",
        "-fsanitize=undefined", "-fno-omit-frame-pointer", "-ffp-contract=off",
        f"-I{inc_core}", f"-I{hts_inc}", str(src), "-lm", "-o", str(exe),
    ])
    env = os.environ.copy()
    env["UBSAN_OPTIONS"] = "halt_on_error=1:print_stacktrace=1"
    out = subprocess.check_output([str(exe)], env=env, text=True)
    assert "ANCHOR_EDGE_DEL_OK" in out, out


def test_a_loss_up_to_the_end_of_a_window(tmp_path):
    """Three substitutions stand together. A few reads lose two bases behind them, which widens the region in which all of this is judged, and a few others
    lose all bases up to the very end of that region, and with them those at which the reads are tied to its haplotypes. The engine judges this and its
    mirror image, with every access to memory checked."""
    import os, pathlib, shutil, subprocess

    core = pathlib.Path(__file__).resolve().parent.parent / "src" / "chiasm_core"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not core.exists() or not cxx:
        pytest.skip("no source code, or no compiler")
    hts_dir = None
    for cand in (
        os.environ.get("CHIASM_HTSLIB_DIR", ""),
        os.environ.get("CONDA_PREFIX", ""),
        sys.prefix,
        "/usr",
        "/usr/local",
    ):
        if cand and (pathlib.Path(cand) / "include" / "htslib" / "sam.h").exists():
            hts_dir = cand
            break
    code = tmp_path / "edge.cpp"
    code.write_text(
        """
#include <cstdio>
#include <memory>
#include <random>
#include "hap/hapchunk.hpp"
int run(bool turned) {
    using namespace hap;
    std::mt19937 g(17);
    const int W = 12000, at = 6000, N = 80;
    std::string ref;
    for (int i = 0; i < W; ++i) ref.push_back("ACGT"[g() % 4]);
    // either loss can be written in one way only
    for (int k : {21, 22, 121}) ref[at + k] = "ACGT"[(b2i(ref[at + (k > 99 ? 29 : k - 2)]) + 1) % 4];
    ChunkData C;
    C.tid = 0;
    C.wb = C.beg = 0;
    C.we = C.end = C.len = W;
    for (int i = 0; i < W; ++i) C.rb.push_back((uint8_t)(turned ? 3 - b2i(ref[W - 1 - i]) : b2i(ref[i])));
    for (uint8_t x : C.rb) C.ref.push_back("ACGT"[x]);
    C.on = C.cov = {{0, W}};
    std::vector<std::vector<uint8_t>> bases(N), quals(N), levels(N);
    std::vector<std::vector<Blk>> blocks(N);
    for (int k = 0; k < N; ++k) {
        const int i = turned ? N - 1 - k : k, st = at - 700 + 7 * i, en = st + 1300;
        const int from = i % 30 == 6 ? at + 20 : i % 30 == 17 ? at + 30 : en, to = from == at + 20 ? at + 22 : from < en ? at + 122 : en;
        auto& s = bases[i];
        for (int p = st; p < en; ++p) {
            const bool other = i % 2 && (p == at || p == at + 8 || p == at + 11);
            if (p < from || p >= to) s.push_back((b2i(ref[p]) + other) % 4);
        }
        const int n = (int)s.size();
        blocks[i] = {{st, 0, from - st}};
        if (to < en) blocks[i].push_back({to, from - st, en - to});
        if (turned) {
            std::reverse(s.begin(), s.end());
            for (auto& x : s) x = 3 - x;
            std::reverse(blocks[i].begin(), blocks[i].end());
            for (auto& x : blocks[i]) x = {W - x.r - x.len, n - x.q - x.len, x.len};
        }
        quals[i].assign(n, 40);
        levels[i].assign(n, err_level(1e-4));
        Rd r;
        r.pos = turned ? W - en : st;
        r.end = turned ? W - st : en;
        r.mapq = 60;
        r.rev = (i / 2 % 2) != turned;
        r.frag = i;
        r.nh = r.fam = mix64(i + 1);
        r.qe = n;
        r.s = {s.data(), (uint32_t)n};
        r.q = {quals[i].data(), (uint32_t)n};
        r.z = {levels[i].data(), (uint32_t)n};
        r.m = {blocks[i].data(), (uint32_t)blocks[i].size()};
        C.rd.push_back(r);
    }
    C.tr = find_tracts(C.rb.data(), W, C.on);
    C.tr_of.assign(W, -1);
    C.nfrag = N;
    C.index();
    auto md = std::make_unique<Model>();
    GPrior gp;
    for (int q = 0; q < 94; ++q) md->eq[q] = std::pow(10.0, -0.1 * q);
    for (auto& r : md->words.rate) r.assign(Words::N, 1e-4f);
    md->ge = 0.7;  // gaps of this machine are long, so that none is out of the question
    init_slip(*md, gp);
    auto E = std::make_unique<Engine>(*md, gp);
    E->run(C, 2);
    for (auto& c : E->calls) std::printf("%d %d %d%d\\n", turned, turned ? W - 1 - c.pos - at : c.pos - at, c.g0, c.g1);
    return 0;
}
int main() { return run(false) + run(true); }
"""
    )
    exe = tmp_path / "edge"
    cmd = [cxx, "-std=c++20", "-O1", "-D_GLIBCXX_ASSERTIONS", "-fsanitize=address,undefined", f"-I{core}"]
    if hts_dir:
        cmd += [f"-I{hts_dir}/include", f"-L{hts_dir}/lib", f"-Wl,-rpath,{hts_dir}/lib"]
    made = subprocess.run([*cmd, str(code), "-o", str(exe), "-lhts"], capture_output=True, text=True)
    if made.returncode and ("hts" in made.stderr or "asan" in made.stderr):
        pytest.skip("htslib or the address sanitizer is not at hand")
    assert made.returncode == 0, made.stderr[-3000:]
    ran = subprocess.run(
        [str(exe)],
        capture_output=True,
        text=True,
        env={**os.environ, "ASAN_OPTIONS": "detect_leaks=0:abort_on_error=1", "UBSAN_OPTIONS": "halt_on_error=1"},
    )
    assert ran.returncode == 0, ran.stderr[-1500:]
    assert sorted(ran.stdout.splitlines()) == sorted(f"{turned} {p} 01" for turned in (0, 1) for p in (0, 8, 11))


def _copy_of(ref, changes, st, en, err, rng, slip=0.0):
    """what a machine reads of the stretch from st to en of a copy with these changes: position -> (bases lost, bases gained). It skips a base now and then,
    or reads it twice"""
    seq, (cigar, add), q = [], _cigar(), st
    while q < en:
        lost, won = changes.get(q, (1, ref[q]))
        r = rng.random()
        if lost == len(won) == 1 and st < q and r < slip:
            won = won * 2 if r < slip / 2 else ""
        k = len(won)
        for b in won:
            seq.append(ALT[b] if rng.random() < err else b)
        add(0, min(k, lost))
        add(1, k - lost) if k > lost else add(2, lost - k)
        q += lost
    while cigar[-1][0] != 0:
        op, k = cigar.pop()
        if op == 1:
            del seq[len(seq) - k :]
    return "".join(seq), cigar


def test_a_gain_in_a_long_repeat(tmp_path):
    """One copy of a repeat of 1,450 bases has a unit more. The reads that show it are longer there than all others, and count as much."""
    rng, n = random.Random(14), 120_000
    s, more = list(_seq(rng, n)), {}
    for a in range(9000, n - 9000, 12_000):
        unit = _seq(rng, 33)
        s[a : a + 33 * 44] = unit * 44
        more[a] = unit
    ref, reads = "".join(s), []
    for i in range(n * 24 // 8000):
        st = rng.randrange(0, n - 9500)
        own = {a - 1: (1, ref[a - 1] + u) for a, u in more.items() if st + 50 < a < st + 6400} if i % 2 else {}
        seq, cigar = _copy_of(ref, own, st, st + 8000, 0.005, rng, 0.002)
        reads.append(_read(f"r{i}", 0, st, seq, cigar, flag=16 * rng.getrandbits(1)))
    calls = [c for c in _call(tmp_path, "gain", {"c1": ref}, reads) if len(c[3][0]) - len(c[2]) == 33]
    print([(c[1] + 1, c[4], c[5]) for c in calls])
    assert [c[4] for a in more for c in calls if a - 9 <= c[1] < a + 33 * 44] == [(0, 1)] * len(more)


def test_a_rare_long_run(tmp_path):
    """Few runs of a genome are longer than fifteen bases, and the machine reads them as well as any. So few cannot tell that it always errs there, in the
    same way, and that the sample has another length."""
    rng, n = random.Random(3), 800_000
    s, copies, changed = [rng.choice("ACGT") for _ in range(n)], [{}, {}], []
    for _ in range(n // 833):
        p, unit = rng.randrange(1000, n - 1000), "".join(rng.choices("ACGT", k=rng.randrange(1, 5)))
        k = rng.randrange(6, 16) if len(unit) == 1 else rng.randrange(4, 12) * len(unit)
        s[p : p + k] = (unit * k)[:k]
    for q in range(1450, n - 2000, 680):
        q += rng.randrange(0, 100)
        t = rng.random()
        changed.append(q)
        for z in (0, 1) if rng.random() < 0.35 else (rng.getrandbits(1),):
            copies[z][q] = (1, ALT[s[q]] if t < 0.75 else "" if t < 0.87 else s[q] + ALT[s[q]])
    ref, reads = "".join(s), []
    for i in range(n * 30 // 12_000):
        k = int(max(3000, rng.gauss(12_000, 2400)))
        st = rng.randrange(0, n - k - 10)
        own = {q: x for q, x in copies[i % 2].items() if st + 5 < q < st + k - 5}
        seq, cigar = _copy_of(ref, own, st, st + k, 0.0008, rng, 0.0008)
        reads.append(_read(f"r{i}", 0, st, seq, cigar, flag=16 * rng.getrandbits(1)))
    calls = _call(tmp_path, "rare", {"c1": ref}, reads)
    false = [c[1:5] for c in calls if all(abs(c[1] - q) > 12 for q in changed)]
    print("calls", len(calls), "of", len(changed), "false", false)
    assert len(calls) > 0.98 * len(changed)
    assert len(false) <= 1


def test_gaps_of_a_small_sample(tmp_path):
    """In a small sample a short stretch of bases is seen at one or two places. If the sample has lost a base there on one copy, that is no error of the
    machine, and few reads are enough to tell it."""
    rng, n = random.Random(16), 240_000
    ref = _seq(rng, n)
    lost = [p for p in range(1000, n - 1000, 400) if len(set(ref[p - 1 : p + 2])) == 3]
    reads = []
    for i in range(n * 7 // 150):
        st = rng.randrange(0, n - 160)
        seq, cigar = _copy_of(ref, {p: (1, "") for p in lost if st + 3 < p < st + 146} if i % 2 else {}, st, st + 150, 0.002, rng, 0.0004)
        reads.append(_read(f"r{i}", 0, st, seq, cigar, flag=16 * rng.getrandbits(1)))
    calls = {c[1] + 1 for c in _call(tmp_path, "small", {"c1": ref}, reads) if len(c[2]) == 2}
    found = sum(any(q in calls for q in range(p - 1, p + 2)) for p in lost)
    print("found", found, "of", len(lost), "| false", len(calls) - found)
    assert found > 0.7 * len(lost)
    assert len(calls) - found <= 2


def test_a_quality_that_most_reads_share(tmp_path):
    """Repeats that most reads show with one and the same quality are of one class, whether this is asked while the law of the machine is learned or when a
    read is fitted to a haplotype."""
    core = pathlib.Path(__file__).resolve().parent.parent / "src" / "chiasm_core"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not core.exists() or not cxx:
        pytest.skip("no source code, or no compiler")
    code = tmp_path / "quality.cpp"
    code.write_text(
        """
#include <cstdio>
#include "hap/hapengine.hpp"
int main() {
    using namespace hap;
    for (int q = 34; q <= 50; ++q) {
        const double best = std::pow(10.0, -0.1 * q);
        Model md;
        GPrior gp;
        std::vector<TLoc> loci(40);
        for (size_t i = 0; i < loci.size(); ++i) {
            TLoc& L = loci[i];
            L.u = 1;
            L.base = i % 4;
            L.cp = 10;
            for (int k = 0; k < 20; ++k) {
                TO x{};
                x.st = k % 2;
                x.cls = slip_class(1, L.base, x.st);
                x.p = 0.5;
                x.w = 1;
                x.ri = k;
                x.me = k ? best : 0.01;
                L.o.push_back(x);
            }
        }
        fit_slip(loci, md, gp);
        double sum = 0;
        for (int i = 0; i < 10; ++i) sum += best;
        std::printf("%d %d %d\\n", q, loci[0].o[1].qb, md.qbin(sum / 10));
    }
}
"""
    )
    exe = tmp_path / "quality"
    cmd = [cxx, "-std=c++20", "-O1", f"-I{core}"]
    if lib := os.environ.get("CHIASM_HTSLIB_DIR"):
        cmd += [f"-I{lib}/include", f"-L{lib}/lib", f"-Wl,-rpath,{lib}/lib"]
    made = subprocess.run([*cmd, str(code), "-o", str(exe), "-lhts"], capture_output=True, text=True)
    if made.returncode and "hts" in made.stderr:
        pytest.skip("htslib is not at hand")
    assert made.returncode == 0, made.stderr[-3000:]
    lines = [x.split() for x in subprocess.run([str(exe)], capture_output=True, text=True).stdout.splitlines()]
    print(lines)
    assert len(lines) == 17
    assert all(learned == asked for _, learned, asked in lines)
