"""Haplotype engine: machines that show repeats too short, changes that only some of the cells carry, one difference written in two ways, and two
repeats that meet."""

from __future__ import annotations

import random

import pytest

from test_v200_haplotype_engine import ALT, _call, _read, _seq


def test_a_machine_that_shows_long_runs_too_short(tmp_path):
    """A run of n equal bases beyond six is shown with six bases and a third of the others, as old nanopores do. Such a loss in every read is no
    change of the sample, and a run that has really changed differs from what the machine shows of the others."""
    rng, n = random.Random(5), 240_000
    s, runs, p = list(_seq(rng, n)), {}, 300
    while p < n - 300:
        k = rng.randrange(4, 15)
        b = rng.choice("AT")
        s[p : p + k] = b * k
        s[p - 1] = s[p + k] = "G" if rng.getrandbits(1) else "C"
        runs[p] = k
        p += k + 60
    ref = "".join(s)
    copies, truth = [list(ref), list(ref)], {}
    for at, k in runs.items():
        if rng.random() < 0.15:
            d, both = rng.choice([-3, -2, 2, 3]), rng.random() < 0.4
            for c in copies if both else [rng.choice(copies)]:
                c[at] = ref[at] * (1 + d) if d > 0 else ref[at]
                if d < 0:
                    c[at + 1 : at + 1 - d] = [""] * -d
            truth[at] = d
    inside = {q: at for at, k in runs.items() for q in range(at, at + k)}

    def shown(k):
        if k <= 6:
            return k
        return 6 + sum(rng.random() < 1 / 3 for _ in range(k - 6))

    reads = []
    for i in range(n * 40 // 6000):
        st, copy, rev = rng.randrange(0, n - 6000), copies[i % 2], rng.getrandbits(1)
        en, q, seq, cigar = st + 6000, st, [], []
        while q in inside:
            q += 1
        while en in inside or en - 1 in inside:
            en -= 1

        def add(op, k):
            if k and cigar and cigar[-1][0] == op:
                cigar[-1] = (op, cigar[-1][1] + k)
            elif k:
                cigar.append((op, k))

        first = q
        while q < en:
            if q in runs:
                k = runs[q]
                m = shown(sum(len(x) for x in copy[q : q + k]))
                seq.append(ref[q] * m)
                add(0, min(m, k))
                add(1, m - k) if m > k else add(2, k - m)
                q += k
                continue
            x = copy[q]
            if first < q < en - 1 and rng.random() < 0.03:
                x = rng.choice([ALT[x], "", x + rng.choice("ACGT")])
            seq.append(x)
            add(0, 1) if x else add(2, 1)
            add(1, len(x) - 1) if len(x) > 1 else None
            q += 1
        reads.append(_read(f"r{i}", 0, first, "".join(seq), cigar, flag=16 * rev))
    found, false = set(), []
    for c in _call(tmp_path, "short", {"c1": ref}, reads):
        at = inside.get(c[1] + 1)
        if at in truth:
            found.add(at)
        elif len(c[2]) != 1 or any(len(a) != 1 for a in c[3]):
            false.append(c)
    long_ = [at for at in runs if runs[at] >= 9]
    assert len(false) < 0.02 * len(long_)
    assert len(found) > 0.4 * len(truth)


@pytest.mark.parametrize("share", [0.7, 0.15])
def test_a_change_that_only_some_of_the_cells_carry(tmp_path, share):
    """A substitution that arose after the zygote stands on one copy, but not in all of its molecules. The genotype is that of most cells."""
    rng, n = random.Random(12), 200_000
    ref = _seq(rng, n)
    copies = [list(ref), list(ref)]
    for p in range(400, n, 800):
        rng.choice(copies)[p] = ALT[ref[p]]
    late = {p: rng.getrandbits(1) for p in range(4800, n - 4000, 8000)}
    reads = []
    for i in range(n * 40 // 8000):
        st, h = rng.randrange(0, n - 8000), i % 2
        seq = copies[h][st : st + 8000]
        for p, c in late.items():
            if c == h and st <= p < st + 8000 and rng.random() < share:
                seq[p - st] = ALT[ALT[ref[p]]]
        seq = "".join(ALT[c] if rng.random() < 0.002 else c for c in seq)
        reads.append(_read(f"r{i}", 0, st, seq, flag=16 * rng.getrandbits(1)))
    calls = {c[1]: c[4] for c in _call(tmp_path, "late", {"c1": ref}, reads)}
    found = [p for p in late if calls.get(p) == (0, 1)]
    if share > 0.5:
        assert len(found) >= 0.8 * len(late)
    else:
        assert len(found) <= 0.1 * len(late)
    assert sum(calls.get(p) == (0, 1) for p in range(400, n, 800)) > 0.97 * len(range(400, n, 800))


def test_one_difference_that_the_strands_write_in_two_ways(tmp_path):
    """The sample has TG where the reference has C. The reads of one strand show T for C and an additional G behind it, those of the other strand an
    additional T and G for C: neither new base is an error of one strand, and 40 reads agree in what the sample has."""
    rng, n = random.Random(21), 60_000
    s = list(_seq(rng, n))
    loci = list(range(3000, n - 3000, 3000))
    for p in loci:
        s[p - 6 : p + 7] = "GACATACAGACTG"
    ref, reads = "".join(s), []
    for i in range(n * 30 // 150):
        st = rng.randrange(0, n - 150)
        if all(not st - 1 <= p <= st + 150 for p in loci):
            reads.append(_read(f"b{i}", 0, st, "".join(ALT[c] if rng.random() < 0.003 else c for c in ref[st : st + 150]), flag=16 * rng.getrandbits(1)))
    for p in loci:
        for i in range(40):
            rev, st = i % 2, p - 130 + 3 * i
            a = p - st  # bases before the changed one
            seq = ref[st:p] + "TG" + ref[p + 1 : p + 200]
            cigar = [(0, a), (1, 1), (0, 149 - a)] if rev else [(0, a + 1), (1, 1), (0, 148 - a)]
            reads.append(_read(f"r{p}_{i}", 0, st, seq[:150], cigar, flag=16 * rev))
    calls = _call(tmp_path, "ways", {"c1": ref}, reads)
    for p in loci:
        w = ref[p - 20 : p + 30]
        # from right to left, and what is inserted behind a base before a change of that base
        for _, pos, r, alts, gt, _, _ in sorted((c for c in calls if p - 20 <= c[1] < p + 20), key=lambda c: (c[1], len(c[3][0])), reverse=True):
            assert gt == (1, 1)
            k = pos - (p - 20)
            w = w[:k] + alts[0] + w[k + len(r) :]
        assert w == ref[p - 20 : p] + "TG" + ref[p + 1 : p + 30]


def test_where_two_repeats_meet(tmp_path):
    """At every fourth of these places the sample has one copy less of AT and two more of the AG behind it. An aligner may write that as a gain of AT
    and two new bases. No alignment then shows the loss that the lengths of the reads tell, and it has to be tried all the same."""
    rng, n = random.Random(33), 60_000
    s = list(_seq(rng, n))
    loci = list(range(1000, n - 1000, 1000))
    for p in loci:
        s[p - 5 : p + 29] = "GACTC" + "AT" * 8 + "AG" * 4 + "CCTGA"
    ref, reads = "".join(s), []
    for i in range(n * 30 // 150):
        st = rng.randrange(0, n - 150)
        if all(not st - 30 <= p <= st + 150 for p in loci):
            reads.append(_read(f"b{i}", 0, st, "".join(ALT[c] if rng.random() < 0.003 else c for c in ref[st : st + 150]), flag=16 * rng.getrandbits(1)))
    for k, p in enumerate(loci):
        for i in range(36):
            a = 20 + 3 * (i // 2)  # bases before the repeats
            seq = ref[p - a : p + 200] if k % 4 else ref[p - a : p] + "AT" * 7 + "AG" * 6 + ref[p + 24 : p + 200]
            reads.append(_read(f"r{p}_{i}", 0, p - a, seq[:150], None if k % 4 else [(0, a), (1, 2), (0, 148 - a)], flag=16 * (i % 2)))
    calls = _call(tmp_path, "meet", {"c1": ref}, reads)
    for k, p in enumerate(loci):
        w = ref[p - 20 : p + 50]
        for _, pos, r, alts, gt, _, _ in sorted((c for c in calls if p - 20 <= c[1] < p + 40), key=lambda c: (c[1], len(c[3][0])), reverse=True):
            assert gt == (1, 1)
            j = pos - (p - 20)
            w = w[:j] + alts[0] + w[j + len(r) :]
        assert w == (ref[p - 20 : p + 50] if k % 4 else ref[p - 20 : p] + "AT" * 7 + "AG" * 6 + ref[p + 24 : p + 50])


def test_confined_no_evidence_and_rev2_finite_row(tmp_path):
    """Regression test for hapcall.hpp::confined output-row initialization and float cast safety.

    Verifies that:
      1. When k == 0 (no positive-weight observations), `confined` still overwrites every entry
         of `row` with finite NO_ROW (no uninitialized/NaN leak) and clears stale `cell` entries.
      2. When a positive observation has `rev == 2`, `z[q] == NEG` does not overflow `float` to `-inf`.
    """
    import os, pathlib, shutil, subprocess, sys

    cxx = shutil.which("g++") or shutil.which("clang++") or shutil.which("c++")
    if not cxx:
        pytest.skip("C++ compiler not available")
    core_inc = pathlib.Path(__file__).resolve().parent.parent / "src" / "chiasm_core"
    inc_flags = [f"-I{core_inc}"]
    for d in (
        os.environ.get("HTSLIB_INCLUDE_DIR"),
        os.path.join(os.environ.get("CONDA_PREFIX", ""), "include") if os.environ.get("CONDA_PREFIX") else None,
        os.path.join(sys.prefix, "include"),
        "/usr/local/include",
        "/opt/homebrew/include",
    ):
        if d and os.path.isdir(d) and f"-I{d}" not in inc_flags:
            inc_flags.append(f"-I{d}")
    src_cpp = tmp_path / "test_confined_ub.cpp"
    src_cpp.write_text(
        r"""
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>
#include "hap/hapcall.hpp"
int main() {
    std::vector<double> lend(hap::reaches(100) * hap::NSTR, -5.0);
    std::array<double, hap::NSTR> side;
    side.fill(-std::log((double)hap::NSTR));
    std::vector<hap::ObsR> empty;
    std::vector<float> cell = {1.0f, 2.0f};
    std::array<float, hap::NSTR> row;
    row.fill(std::numeric_limits<float>::quiet_NaN());
    (void)hap::confined(empty, 100, 1e-4, 1e-4, 1e-3, lend, side, &cell, &row);
    int n_nonfin1 = 0;
    for (float v : row) if (!std::isfinite(v)) ++n_nonfin1;
    int stale_cell = (int)cell.size();
    hap::ObsR y{};
    y.d = 5.0;
    y.w = 1.0;
    y.rev = 2;
    std::vector<hap::ObsR> rev2 = {y};
    row.fill(std::numeric_limits<float>::quiet_NaN());
    (void)hap::confined(rev2, 100, 1e-4, 1e-4, 1e-3, lend, side, &cell, &row);
    int n_nonfin2 = 0;
    for (float v : row) if (!std::isfinite(v)) ++n_nonfin2;
    std::printf("%d %d %d\n", n_nonfin1, stale_cell, n_nonfin2);
    return (n_nonfin1 == 0 && stale_cell == 0 && n_nonfin2 == 0) ? 0 : 1;
}
"""
    )
    exe = tmp_path / "test_confined_ub"
    cmd = [cxx, "-std=c++20", "-O1", *inc_flags, str(src_cpp), "-lm", "-o", str(exe)]
    # Enable UBSan when runtime library is available on this toolchain
    ub = subprocess.run(cmd[:3] + ["-fsanitize=undefined", "-fno-sanitize-recover=all"] + cmd[3:], capture_output=True)
    if ub.returncode != 0:
        subprocess.check_call(cmd)
    pr = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
    assert pr.stdout.strip() == "0 0 0", f"Unexpected non-finite/stale output: {pr.stdout!r} {pr.stderr!r}"
