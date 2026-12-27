"""Direct scalar vs AVX2 vs AVX-512 bit-exact kernel parity tests for CHIASM v2.3.0.

Exercises every runtime-dispatched SIMD kernel directly against its scalar reference
on randomized inputs (including tail lengths, N bases, non-unit gap/own weights, and
edge-case alignments):
  1. chiasm::paths::Grid<EditLaw> & Grid<ContigLaw> (scalar vs AVX2 vs AVX-512BW)
  2. chiasm::letters::Plane (direct vs AVX2 dense) & chiasm::letters::shared
  3. chiasm::junction::Prefixes (direct vs popcnt hardware vs AVX-512 vpopcntdq packets)
  4. hap::transit_<Exit> vs hap::chain_ + exits_ + step_ (with non-unit own/gap!)
  5. hap::relevel_ vs hap::active_levels (AVX2)
  6. hap::Engine::base_errors_avx2 vs scalar reference
"""
from __future__ import annotations

import os

import pathlib
import shutil
import subprocess
import sys
import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
INC = ROOT / "src" / "chiasm_core"

CPP_HARNESS = r"""
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

#include "alignment_grid.hpp"
#include "words.hpp"
#include "hap/happhase.hpp"
#include <bit>
#include <tuple>
#define class struct
#include "hap/haplay.hpp"
#undef class
#include "hap/hapchunk.hpp"
#include "sv_paired_emission.hpp"

// Direct subclass exposing protected step/lanes/packets on Grid<Law>
template <class Law>
struct GridProbe : chiasm::paths::Grid<Law> {
    using Base = chiasm::paths::Grid<Law>;
    static int check_kernel(std::mt19937_64& rng) {
        constexpr int L = 137;
        std::string xs(L, 'A'), ys(L + 8, 'A');
        const char* alph = "ACGTN";
        for (char& c : xs) c = alph[rng() % 5];
        for (char& c : ys) c = alph[rng() % 5];
        constexpr int fields = (Law::a != Law::b || Law::u != Law::v) ? 6 : 4;
        std::array<std::vector<std::int8_t>, fields> zbuf, o_sc, o_a2, o_a5;
        std::array<std::int8_t*, fields> z{}, os{}, oa2{}, oa5{};
        for (int f = 0; f < fields; ++f) {
            zbuf[f].resize(L + 8);
            for (auto& v : zbuf[f]) v = std::int8_t(int(rng() % 21) - 10);
            o_sc[f].assign(L + 8, 0);
            o_a2[f].assign(L + 8, 0);
            o_a5[f].assign(L + 8, 0);
            z[f] = zbuf[f].data();
            os[f] = o_sc[f].data();
            oa2[f] = o_a2[f].data();
            oa5[f] = o_a5[f].data();
        }
        int errs = 0;
        for (bool sw : {false, true}) {
            std::vector<std::uint8_t> t_sc(L, 0), t_a2(L, 0), t_a5(L, 0);
            Base::template step<true>(z, os, xs.data(), ys.data(), 1, L, sw, t_sc.data());
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
            if (__builtin_cpu_supports("avx2")) {
                Base::template lanes<true>(z, oa2, xs.data(), ys.data(), 1, L, sw, t_a2.data());
                for (int f = 0; f < fields; ++f) if (o_sc[f] != o_a2[f]) ++errs;
                if (t_sc != t_a2) ++errs;
            }
            if (__builtin_cpu_supports("avx512bw")) {
                Base::template packets<true>(z, oa5, xs.data(), ys.data(), 1, L, sw, t_a5.data());
                for (int f = 0; f < fields; ++f) if (o_sc[f] != o_a5[f]) ++errs;
                if (t_sc != t_a5) ++errs;
            }
#endif
        }
        return errs;
    }
};

int main() {
    std::mt19937_64 rng(2302026ULL);
    int errs = 0;

    // 1. alignment_grid scalar vs AVX2 vs AVX-512BW (both EditLaw & ContigLaw)
    for (int r = 0; r < 16; ++r) {
        errs += GridProbe<chiasm::paths::EditLaw>::check_kernel(rng);
        errs += GridProbe<chiasm::paths::ContigLaw>::check_kernel(rng);
    }

    // 2. words::Plane direct vs AVX2 dense + letters::shared
    const char* alph = "ACGTNacgtn";
    for (int r = 0; r < 32; ++r) {
        std::string s(73, 'A');
        for (char& c : s) c = alph[rng() % 10];
        auto a = chiasm::letters::Plane::direct(std::string_view(s).substr(0, 64));
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (__builtin_cpu_supports("avx2")) {
            auto b = chiasm::letters::Plane::dense(std::string_view(s).substr(0, 64));
            if (a.low != b.low || a.high != b.high || a.known != b.known) ++errs;
        }
#endif
    }

    // 3. Prefixes direct vs popcnt vs AVX-512 vpopcntdq
    {
        std::string ref(400, 'A');
        for (char& c : ref) c = "ACGTN"[rng() % 5];
        chiasm::junction::Packed pk(ref);
        chiasm::junction::fragment::Prefixes pf;
        for (size_t i = 0; i + 128 <= ref.size(); i += 7) pf.add(pk, i);
        for (int r = 0; r < 16; ++r) {
            std::string q = ref.substr((r * 13) % 200, 128);
            for (int k = 0; k < 4; ++k) q[rng() % 128] = "ACGT"[rng() % 4];
            auto a = chiasm::letters::Plane::direct(std::string_view(q).substr(0, 64));
            auto b = chiasm::letters::Plane::direct(std::string_view(q).substr(64, 64));
            pf.hits.clear(); pf.direct(a, b, 6); auto h0 = pf.hits;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
            if (__builtin_cpu_supports("popcnt")) {
                pf.hits.clear(); pf.hardware(a, b, 6); if (pf.hits != h0) ++errs;
            }
#if defined(__AVX512VPOPCNTDQINTRIN_H_INCLUDED) || defined(__AVX512VPOPCNTDQINTRIN_H)
            if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512vpopcntdq")) {
                pf.hits.clear(); pf.packets(a, b, 6); if (pf.hits != h0) ++errs;
            }
#endif
#endif
        }
    }

    // 4. hap::transit_<Exit> vs hap::chain_ + exits_ + step_ (with non-unit own/gap!)
    for (int n : {7, 16, 29, 64}) {
        constexpr int PAD = 16;
        const int W = n + 3 * PAD;
        std::vector<double> M0(W, 0.0), D0(W, 0.0), I0(W, 0.0), e(W, 0.0), w(W, 0.0), A(W, 0.0), B(W, 0.0), own(W, 1.0), gap(W, 1.0);
        std::uniform_real_distribution<double> u01(0.05, 0.95), u15(1.0, 25.0);
        for (int i = 0; i <= n; ++i) {
            M0[PAD + i] = u01(rng); D0[PAD + i] = u01(rng);
            e[PAD + i] = u01(rng); w[PAD + i] = u01(rng);
            A[PAD + i] = u01(rng); B[PAD + i] = u01(rng);
            own[PAD + i] = u15(rng); gap[PAD + i] = u15(rng);
        }
        hap::Gain g{1e-4, 0.08, 0.02, 0.03, A.data() + PAD, B.data() + PAD, own.data() + PAD};
        hap::Costs c{0.99, 2e-4, 0.12, 0.88, 0.85, gap.data() + PAD};
        for (bool ex : {false, true}) {
            auto M1 = M0, D1 = D0;
            hap::chain_(M1.data() + PAD, I0.data() + PAD, 0, n, g);
            double f1 = ex ? hap::exits_(M1.data() + PAD, I0.data() + PAD, D1.data() + PAD, w.data() + PAD, 0, n, c) : 0.0;
            hap::step_(M1.data() + PAD, I0.data() + PAD, D1.data() + PAD, e.data() + PAD, 0, n, c);

            auto M2 = M0, D2 = D0;
            double f2 = ex ? hap::transit_<true>(M2.data() + PAD, D2.data() + PAD, e.data() + PAD, w.data() + PAD, 0, n, g, c)
                           : hap::transit_<false>(M2.data() + PAD, D2.data() + PAD, e.data() + PAD, nullptr, 0, n, g, c);
            if (std::abs(f1 - f2) > 1e-12 * (1.0 + std::abs(f1))) ++errs;
            for (int i = 1; i <= n + 1; ++i)
                if (std::abs(M1[PAD + i] - M2[PAD + i]) > 1e-12 * (1.0 + std::abs(M1[PAD + i]))) ++errs;
            for (int i = 0; i <= n; ++i)
                if (std::abs(D1[PAD + i] - D2[PAD + i]) > 1e-12 * (1.0 + std::abs(D1[PAD + i]))) ++errs;
        }
    }

    // 5. hap::relevel_ vs hap::active_levels (AVX2)
    {
        constexpr int N = 131;
        std::vector<uint8_t> z0(N), z1(N);
        std::vector<float> S(N), M(N);
        std::uniform_real_distribution<float> uf(0.0f, 12.0f);
        for (int i = 0; i < N; ++i) { z0[i] = z1[i] = uint8_t(rng() % 200); S[i] = uf(rng); M[i] = uf(rng); }
        hap::relevel_(z0.data(), S.data(), M.data(), N, 1.5f, 0.92f);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (__builtin_cpu_supports("avx2")) {
            hap::active_levels(z1.data(), S.data(), M.data(), N, 1.5f, 0.92f);
            if (z0 != z1) ++errs;
        }
#endif
    }

    // 6. hap::Engine::base_errors_avx2 vs scalar
    {
        constexpr int PITCH = (94 + 3) / 4;
        std::vector<int> words((4096 + 1) * PITCH, 0);
        for (size_t i = 0; i < words.size(); ++i) words[i] = int(rng());
        constexpr int N = 139;
        std::vector<uint8_t> d0(N), d1(N), sq(N), qq(N);
        std::vector<int16_t> X(N);
        for (int i = 0; i < N; ++i) {
            d0[i] = d1[i] = uint8_t(rng() % 256);
            sq[i] = uint8_t(rng() % 5);
            qq[i] = uint8_t(rng() % 94);
            X[i] = (rng() % 11 == 0) ? -1 : int16_t(rng() % 1024);
        }
        for (int sx : {0, 3}) {
            auto a0 = d0, a1 = d1;
            for (int j = 0; j < N; ++j) {
                int k = X[j], c = sq[j];
                if (k < 0 || c > 3) continue;
                int key = 1 + (k << 2) + (c ^ sx);
                int q = qq[j];
                uint32_t w = std::bit_cast<uint32_t>(words[key * PITCH + (q >> 2)]);
                a0[j] = uint8_t((w >> (8 * (q & 3))) & 255u);
            }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
            if (__builtin_cpu_supports("avx2")) {
                hap::Engine::base_errors_avx2(a1.data(), sq.data(), qq.data(), X.data(), N, sx, words.data(), PITCH);
                if (a0 != a1) ++errs;
            }
#endif
        }
    }

    // 7. hap::occupy scalar vs AVX2 occupy_medium vs AVX-512 occupy_wide (0.0 ULP exact!)
    {
        constexpr int R = 16, N = 2, H = 9, W = 13;
        std::vector<double> av(R), bv(R), inp((H + 1) * N * R);
        std::uniform_real_distribution<double> u01(0.05, 0.95);
        for (auto& x : av) x = u01(rng);
        for (auto& x : bv) x = u01(rng);
        for (auto& x : inp) x = u01(rng);
        std::vector<double> o_sc((W + 1) * N * R, 0.0);
        std::vector<double> o_a2(o_sc.size(), 0.0), o_a5(o_sc.size(), 0.0);
        std::vector<double> row((W + 1) * R, 0.0);
        auto run_occ = [&](std::vector<double>& out, int mode) {
            std::fill(row.begin(), row.end(), 0.0);
            hap::Occupancy z{av.data(), bv.data(), inp.data(), out.data(), row.data(), H, W, 0.17, 0.23, 0.11};
            if (mode == 0) hap::occupy_<R, N>(z);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
            else if (mode == 1) hap::occupy_medium<R, N>(z);
            else if (mode == 2) hap::occupy_wide<R, N>(z);
#endif
        };
        run_occ(o_sc, 0);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (__builtin_cpu_supports("avx2")) {
            run_occ(o_a2, 1);
            if (o_sc != o_a2) ++errs;
        }
        if (__builtin_cpu_supports("avx512f")) {
            run_occ(o_a5, 2);
            if (o_sc != o_a5) ++errs;
        }
#endif
    }

    // 8. hap::Layer Tile<1> scalar vs Tile<8> AVX2 medium vs Tile<16> AVX-512 wide
    {
        hap::ChunkData C;
        C.wb = 100; C.we = 300;
        const int L = C.we - C.wb;
        C.ref.resize(L);
        C.rb.resize(L);
        const char* bases = "ACGT";
        for (int i = 0; i < L; ++i) {
            int b = int(rng() % 4);
            C.ref[i] = bases[b];
            C.rb[i] = uint8_t(b);
        }
        // Plant an 8-bp homopolymer to exercise repeat-tract pricing inside Layer!
        for (int i = 80; i < 88; ++i) { C.ref[i] = 'A'; C.rb[i] = 0; }
        C.index();
        auto md_ptr = std::make_unique<hap::Model>();
        auto& md = *md_ptr;
        md.go_base = 5e-4; md.ge = 0.2; md.laws = 1;
        for (int q = 0; q < 94; ++q) md.eq[q] = std::pow(10.0, -std::max(2, q) / 10.0);
        hap::Layer lay;
        lay.all(C, md); // initializes law/hit/miss/G tables for C
        // Create 16 independent reads with SNPs/1-2bp indels inside [140, 210]
        C.rd.resize(16);
        for (int k = 0; k < 16; ++k) {
            auto& r = C.rd[k];
            r.rev = (k & 1);
            r.w = 0.999;
            std::vector<uint8_t> sq, qq;
            for (int i = 30; i < 120; ++i) {
                if (i == 70 && (k % 3 == 0)) continue; // 1-bp del
                uint8_t b = C.rb[i];
                if (i == 60 + (k % 5)) b = uint8_t((b + 1) & 3);
                sq.push_back(b);
                qq.push_back(uint8_t(20 + (k % 15)));
                if (i == 82 && (k % 4 == 0)) { sq.push_back(0); qq.push_back(25); } // 1-bp ins in HP
            }
            r.s = C.store.take<uint8_t>(sq.size());
            r.q = C.store.take<uint8_t>(qq.size());
            std::copy(sq.begin(), sq.end(), r.s.data());
            std::copy(qq.begin(), qq.end(), r.q.data());
            r.pos = C.wb + 30; r.end = C.wb + 120; r.qb = 0; r.qe = (int)sq.size();
        }
        std::vector<hap::Layer::Window> w0(16);
        for (int k = 0; k < 16; ++k) {
            w0[k] = {&C.rd[k], C.wb + 45, C.wb + 105, 15, std::min<int>(75, (int)C.rd[k].s.size() - 1), -6, 6, 0, 0};
        }
        auto eq_blks = [](const std::vector<hap::Blk>& a, const std::vector<hap::Blk>& b) {
            if (a.size() != b.size()) return false;
            for (size_t i = 0; i < a.size(); ++i)
                if (a[i].r != b[i].r || a[i].q != b[i].q || a[i].len != b[i].len) return false;
            return true;
        };
        // Scalar Tile<1>
        auto w_sc = w0;
        lay.path.clear();
        hap::Layer::Tile<1> t1;
        for (int k = 0; k < 16; ++k) {
            hap::Layer::Window* ptr = &w_sc[k];
            lay.walk(C, md, &ptr, t1);
        }
        auto p_sc = lay.path;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (__builtin_cpu_supports("avx2")) {
            auto w_a2 = w0;
            lay.path.clear();
            hap::Layer::Tile<8> t8;
            for (int off : {0, 8}) {
                hap::Layer::Window* ptrs[8];
                for (int i = 0; i < 8; ++i) ptrs[i] = &w_a2[off + i];
                lay.medium(C, md, ptrs, t8);
            }
            if (!eq_blks(lay.path, p_sc)) ++errs;
        }
        if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw")) {
            auto w_a5 = w0;
            lay.path.clear();
            hap::Layer::Tile<16> t16;
            hap::Layer::Window* ptrs[16];
            for (int i = 0; i < 16; ++i) ptrs[i] = &w_a5[i];
            lay.wide(C, md, ptrs, t16);
            if (!eq_blks(lay.path, p_sc)) ++errs;
        }
#endif
    }

    // 9. hap::Engine::settle_errors transposed AVX-512 condition() vs scalar reference
    {
        auto make_chunk = [&]() {
            std::mt19937_64 r2(998877ULL);
            hap::ChunkData C;
            C.wb = 50; C.we = 250;
            const int L = C.we - C.wb;
            C.ref.resize(L); C.rb.resize(L);
            for (int i = 0; i < L; ++i) { int b = int(r2() % 4); C.ref[i] = "ACGT"[b]; C.rb[i] = uint8_t(b); }
            C.index();
            C.cov.push_back({0, L});
            C.rd.resize(24);
            for (int k = 0; k < 24; ++k) {
                auto& r = C.rd[k];
                r.rev = (k & 1); r.w = 0.99;
                int len = 60 + (k % 17);
                r.s = C.store.take<uint8_t>(len);
                r.q = C.store.take<uint8_t>(len);
                int start = 10 + (k % 30);
                for (int i = 0; i < len; ++i) {
                    uint8_t b = (r2() % 19 == 0) ? uint8_t(r2() % 5) : C.rb[start + i];
                    r.s[i] = b;
                    r.q[i] = uint8_t(8 + (r2() % 35));
                }
                r.m = C.store.take<hap::Blk>(1);
                r.m[0] = {C.wb + start, 0, len};
                r.pos = C.wb + start; r.end = C.wb + start + len; r.qb = 0; r.qe = len;
            }
            return C;
        };
        auto md_ptr = std::make_unique<hap::Model>();
        auto& md = *md_ptr;
        md.th_k = 1.5; md.th_b = 0.9; md.th_tau = 4.0;
        for (int q = 0; q < 94; ++q) md.eq[q] = std::pow(10.0, -std::max(2, q) / 10.0);
        hap::GPrior gp;
        auto e_vec_p = std::make_unique<hap::Engine>(md, gp);
        auto e_sc_p  = std::make_unique<hap::Engine>(md, gp);
        auto& e_vec = *e_vec_p;
        auto& e_sc  = *e_sc_p;
        auto C_vec = make_chunk();
        auto C_sc  = make_chunk();
        // Run full settle_errors (uses transposed AVX-512 condition() + column_pile() when supported)
        e_vec.settle_errors(C_vec);
        // Run exact scalar fallback on identical chunk!
        e_sc.base_errors(C_sc);
        e_sc.pileup(C_sc);
        hap::Engine::Trace t;
        for (auto& r : C_sc.rd) {
            e_sc.trace(C_sc, r, t);
            e_sc.around(t, md.th_tau);
            hap::relevel_(r.z.data(), t.S.data(), t.M.data(), (int)r.z.size(), (float)md.th_k, (float)md.th_b);
        }
        e_sc.pileup(C_sc);
        for (size_t k = 0; k < C_vec.rd.size(); ++k) {
            if (C_vec.rd[k].z.size() != C_sc.rd[k].z.size()) { ++errs; continue; }
            for (size_t i = 0; i < C_vec.rd[k].z.size(); ++i)
                if (C_vec.rd[k].z[i] != C_sc.rd[k].z[i]) ++errs;
        }
    }

    std::cout << "SIMD_PARITY_ERRS=" << errs << "\n";
    return errs ? 1 : 0;
}
"""


def test_v230_simd_kernel_parity(tmp_path):
    cxx = shutil.which("x86_64-conda-linux-gnu-g++") or shutil.which("g++")
    if not cxx:
        pytest.skip("C++ compiler unavailable")
    hts_inc = None
    for cand in (
        os.environ.get("CHIASM_HTSLIB_DIR", ""),
        os.environ.get("CONDA_PREFIX", ""),
        sys.prefix,
        "/usr",
        "/usr/local",
        "/opt/homebrew",
    ):
        if cand and (pathlib.Path(cand) / "include" / "htslib" / "sam.h").exists():
            hts_inc = pathlib.Path(cand) / "include"
            break
    if hts_inc is None:
        pytest.skip("htslib headers unavailable")
    src = tmp_path / "simd_parity.cpp"
    exe = tmp_path / "simd_parity"
    src.write_text(CPP_HARNESS)
    cmd = [
        cxx, "-std=c++20", "-O2", "-ffp-contract=off",
        f"-I{INC}", f"-I{hts_inc}", str(src),
        "-lm", "-o", str(exe),
    ]
    subprocess.check_call(cmd)
    out = subprocess.check_output([str(exe)], text=True)
    assert "SIMD_PARITY_ERRS=0" in out, out
