#pragma once
#include "happhase.hpp"
namespace hap {

// ---------------------------------------------------------------- reads laid anew
// The program that aligned the reads does not know how this machine errs. Where a read has lost a base of a run and shows a change beside it, the gap
// often comes to lie before the change and the change one base too far on, and reads that show the same change disagree about its place. Once the laws
// of the gaps are known, every stretch of a read with differences close to each other is aligned again. The new alignment is the likeliest one under
// the model that also judges the haplotypes (Viterbi's algorithm; see Fitter): short stretches lose and gain bases at the rate of their words, a repeat
// is read as a whole at another length. A difference may be an error of the machine or a change of the sample, whichever is likelier
class Layer {
    static constexpr int BAND = 8;   // diagonals on either side of those that the first alignment used
    static constexpr int WALL = 50;  // longer gaps stay where they are
    static constexpr float NO = -1e30f, TIE = 1e-4f;
    static constexpr double LONG = 0.8;  // the lengths of changes of the sample fall about as slowly (see gap_law)
    // Logarithms. lose, stay, on: see Gaps; before, behind: a base is gained at the edge that is like the one before it, or like the one behind
    struct Logs {
        std::vector<float> lose, stay, on, before, behind;
    };
    std::array<Logs, 2> L;
    std::array<Gaps, 2> G;
    // end of a gap; a base gained that is like none beside it; one more. The same for changes of the sample: a loss, a gain, one more of either
    float gx = 0, any = 0, again = 0, cut = 0, put = 0, cuts = 0, puts = 0;
    std::array<float, 94> hit{}, miss{};  // a base that agrees with the sample, and one that does not, by quality
    std::array<double, 94> err{};
    std::vector<float> law;  // logarithms of Model::shown
    int known = 0;           // see Model::laws
    enum { PAIR, LOSS, GAIN, CUT, PUT, JUMP };
    typedef std::array<std::vector<float>, 5> Column;
    Column now, old;
    std::vector<float> best, was;
    std::vector<uint8_t> from, whence;
    std::vector<uint16_t> tb;
    // a repeat that the paths have entered: the best way to every row where it begins
    struct Open {
        int t;
        std::vector<float> v;
        std::vector<uint8_t> from;
    };
    std::vector<Open> open;
    // a repeat read at another length: column and diagonal where it ends, where it begins, the row there and the state before it
    struct Jump {
        int i, k, s, j;
        uint8_t from;
    };
    std::vector<Jump> jumps;
    std::vector<double> pe;
    std::vector<Blk> way, out;

    const float* shown(const Model& md, const Tract& t, const std::vector<uint8_t>& b, bool rev) const {
        const int c = slip_class(t.u, unit_code(b.data(), t), rev), n = std::min(KC - 1, (t.e - t.s) / t.u);
        return &law[(size_t)(c * KC + n) * NQB * (KC + KD)];
    }
    // The best way through the bases [a, b) of the reference and [qa, qb) of the read; lo, hi: diagonals. The blocks go to `way`, in order
    void align(const ChunkData& C, const Model& md, const Rd& r, int a, int b, int qa, int qb, int lo, int hi) {
        const auto& ref = C.rb;
        const Logs& K = L[r.rev];
        const int n = b - a, m = qb - qa, w = std::max(3, hi - lo + 3), o = a - C.wb;
        for (auto* c : {&now, &old})
            for (auto& x : *c) x.assign(w, NO);
        best.assign(w, NO), was.assign(w, NO), from.assign(w, 0), whence.assign(w, 0);
        tb.assign((size_t)(n + 1) * w, 0);
        jumps.clear();
        open.clear();
        pe.assign(m + 1, 0.0);
        for (int j = 0; j < m; ++j) pe[j + 1] = pe[j] + err[r.q[qa + j]];
        // log-chance of the length that the read shows of a repeat, which it leaves in row j after x bases
        auto len = [&](const float* p, int j, int x, int copies) { return p[md.qbin((pe[j] - pe[j - x]) / x) * (KC + KD) + copies]; };
        auto t0 = std::lower_bound(C.tr.begin(), C.tr.end(), o, [](const Tract& t, int x) { return t.s < x; });
        for (int i = 0; i <= n; ++i) {
            const int p = o + i, jl = std::max(0, i + lo), jh = std::min(m, i + hi);
            uint16_t* c = &tb[(size_t)i * w];
            for (auto& x : now) std::fill(x.begin(), x.end(), NO);
            auto &M = now[PAIR], &D = now[LOSS], &I = now[GAIN], &X = now[CUT], &Y = now[PUT];
            if (!i) M[1 - lo] = 0;
            else {
                const int x = ref[p - 1];
                const float st = K.stay[p - 1], ls = K.lose[p - 1], on = K.on[p - 1];
                for (int j = jl; j <= jh; ++j) {
                    const int k = j - i - lo + 1;
                    if (j) {
                        const int y = r.s[qa + j - 1];
                        M[k] = was[k] + st + (x > 3 || y > 3 ? 0.f : (x == y ? hit : miss)[r.q[qa + j - 1]]);
                        c[k] = whence[k];
                    }
                    // base p - 1 of the reference is lost: from a pair, or behind a gain
                    float v = old[PAIR][k + 1];
                    uint16_t f = 0;
                    if (const float g = old[GAIN][k + 1] + gx; g > v + TIE) v = g, f = 1;
                    if (const float g = old[PUT][k + 1]; g > v + TIE) v = g, f = 2;
                    const float d = v + ls, e = old[LOSS][k + 1] + on, h = v + cut, l = old[CUT][k + 1] + cuts;
                    D[k] = std::max(d, e);
                    X[k] = std::max(h, l);
                    c[k] |= (e > d ? 3 : f) << 3 | (l > h ? 3 : f) << 5;
                }
                // repeats that end here: read at their own length,
                for (auto& q : open)
                    if (const Tract& t = C.tr[q.t]; t.e == p) {
                        const float* z = shown(md, t, ref, r.rev);
                        for (int j = std::max(jl, 1); j <= jh; ++j) {
                            const float y = len(z, j, std::min(j, t.e - t.s), std::min(KC - 1, (t.e - t.s) / t.u));
                            const int k = j - i - lo + 1;
                            M[k] += y;
                            D[k] += y;
                            X[k] += y;
                        }
                    }
                // or at another one
                for (size_t q = 0; q < open.size();) {
                    const Tract& t = C.tr[open[q].t];
                    if (t.e != p) {
                        ++q;
                        continue;
                    }
                    const float* z = shown(md, t, ref, r.rev);
                    const int L0 = t.e - t.s, cp = L0 / t.u, rem = L0 - cp * t.u, cc = std::min(KC - 1, cp), s = t.s - o;
                    for (int j = std::max(0, s + lo); j <= std::min(m, s + hi); ++j) {
                        float v = open[q].v[j - s - lo + 1];
                        if (v < NO / 2) continue;
                        const int most = std::min({L0 + KD * t.u, m - j, i + hi - j});
                        for (int x = 1, u = 0; x <= most; ++x, u = u + 1 == t.u ? 0 : u + 1) {
                            const int y = r.s[qa + j + x - 1];
                            v += y > 3 ? 0.f : (ref[t.s + u] == y ? hit : miss)[r.q[qa + j + x - 1]];
                            const int e = (x - rem) / t.u;
                            if (x < rem + t.u || (x - rem) % t.u || e == cp) continue;
                            const int k = j + x - i - lo + 1;
                            if (k < 1) continue;
                            const int copies = e - cp + cc;
                            if (copies < 0 || copies >= KC + KD) continue;
                            if (const float g = v + len(z, j + x, x, copies); g > M[k] + TIE) {
                                M[k] = g;
                                c[k] = (uint16_t)((c[k] & ~7) | JUMP);
                                jumps.push_back({i, k, s, j, open[q].from[j - s - lo + 1]});
                            }
                        }
                    }
                    open.erase(open.begin() + q);
                }
            }
            // bases of the read alone
            for (int j = std::max(jl, 1); j <= jh; ++j) {
                const int k = j - i - lo + 1, y = r.s[qa + j - 1];
                float x = any;
                if (p > 0 && ref[p - 1] == y) x = std::max(x, K.before[p]);
                if (p < (int)ref.size() && ref[p] == y) x = std::max(x, K.behind[p]);
                const float d = M[k - 1] + x, e = I[k - 1] + again, h = M[k - 1] + put, l = Y[k - 1] + puts;
                I[k] = std::max(d, e);
                Y[k] = std::max(h, l);
                c[k] |= (e > d) << 7 | (l > h) << 8;
            }
            // the best state of every row; that of a pair goes first, so that a gap lies as far left as it can
            const float ld = p > 0 && i ? K.lose[p - 1] + gx : NO;
            for (int j = jl; j <= jh; ++j) {
                const int k = j - i - lo + 1;
                float v = M[k];
                uint8_t f = PAIR;
                auto see = [&](float x, uint8_t s) {
                    if (x > v + TIE) v = x, f = s;
                };
                see(D[k] + ld, LOSS);
                see(I[k] + gx, GAIN);
                see(X[k], CUT);
                see(Y[k], PUT);
                best[k] = v;
                from[k] = f;
            }
            for (; t0 != C.tr.end() && t0->s == p; ++t0)
                if (t0->e <= b - C.wb) {
                    open.push_back({(int)(t0 - C.tr.begin()), best, from});
                    // such a path passes the end of a repeat that began before and ends in this one: that one was read at its own length
                    for (size_t q = 0; q + 1 < open.size(); ++q)
                        if (const Tract& u = C.tr[open[q].t]; u.s < p && u.e > p && u.e <= t0->e) {
                            const float* z = shown(md, u, ref, r.rev);
                            for (int j = jl; j <= jh; ++j)
                                if (const int e = std::min(m, j + u.e - p); e > 0)
                                    open.back().v[j - i - lo + 1] += len(z, e, std::min(e, u.e - u.s), std::min(KC - 1, (u.e - u.s) / u.u));
                        }
                }
            std::swap(now, old);
            std::swap(best, was);
            std::swap(from, whence);
        }
        // back
        way.clear();
        int i = n, j = m, st = whence[m - n - lo + 1];
        auto pairs = [&](int p, int q, int l) {  // pairs of bases that end before those already there
            if (!way.empty() && way.back().r == a + p + l && way.back().q == qa + q + l) {
                way.back().r -= l;
                way.back().q -= l;
                way.back().len += l;
            } else way.push_back({a + p, qa + q, l});
        };
        while (i > 0 || j > 0) {
            const int k = j - i - lo + 1;
            const uint16_t c = tb[(size_t)i * w + k];
            if (st == PAIR && (c & 7) == JUMP) {
                auto x = jumps.rbegin();
                while (x->i != i || x->k != k) ++x;
                const int l = std::min(i - x->s, j - x->j);
                if (l) pairs(i - l, j - l, l);
                st = x->from;
                i = x->s;
                j = x->j;
            } else if (st == PAIR) {
                pairs(--i, --j, 1);
                st = c & 7;
            } else if (st == LOSS || st == CUT) {
                const int f = c >> (st == LOSS ? 3 : 5) & 3;
                --i;
                st = f == 3 ? st : f == 2 ? PUT : f == 1 ? GAIN : PAIR;
            } else {
                --j;
                st = c >> (st == GAIN ? 7 : 8) & 1 ? st : PAIR;
            }
            if (i < 0 || j < 0) throw std::logic_error("no way through a stretch of a read");
        }
        std::reverse(way.begin(), way.end());
    }
    // a difference: bases of the reference and of the read; how far it could reach if it were written otherwise
    struct Diff {
        int a, b, qa, qb, from, to;
        bool wide() const { return std::max(b - a, qb - qa) > WALL; }
    };
    std::vector<Diff> diffs;
    void lay(ChunkData& C, const Model& md, Rd& r) {
        const int W = (int)C.rb.size();
        diffs.clear();
        // where the runs and the repeats begin that end at the edge p or hold it, and where those end that begin there
        auto left = [&](int p) {
            if (p <= 0 || p > W) return p;
            int x = p - 1;
            while (x > 0 && C.rb[x - 1] == C.rb[x]) --x;
            if (const int t = C.tr_of[p - 1]; t >= 0) x = std::min(x, C.tr[t].s);
            return x;
        };
        auto right = [&](int p) {
            if (p < 0 || p >= W) return p;
            int x = p + 1;
            while (x < W && C.rb[x] == C.rb[x - 1]) ++x;
            if (const int t = C.tr_of[p]; t >= 0) x = std::max(x, C.tr[t].e);
            return x;
        };
        auto note = [&](int a, int b, int qa, int qb) {
            if (a >= C.wb && b <= C.we) diffs.push_back({a, b, qa, qb, left(a - C.wb) + C.wb - 4, right(b - C.wb) + C.wb + 4});
        };
        for (size_t k = 0; k < r.m.size(); ++k) {
            const Blk& x = r.m[k];
            for (int i = std::max(0, C.wb - x.r); i < x.len && x.r + i < C.we; ++i) {
                const int c = r.s[x.q + i], z = C.rb[x.r + i - C.wb];
                if (c != z && c < 4 && z < 4) note(x.r + i, x.r + i + 1, x.q + i, x.q + i + 1);
            }
            if (k + 1 < r.m.size()) note(x.r + x.len, r.m[k + 1].r, x.q + x.len, r.m[k + 1].q);
        }
        if (diffs.size() < 2) return;
        const auto& v = diffs;
        int r0 = std::max<int>(C.wb, r.m.front().r), r1 = std::min<int>(C.we, r.m.back().r + r.m.back().len);
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            const int ga = r.m[k].r + r.m[k].len, gb = r.m[k + 1].r;
            if (ga < C.wb && gb > C.wb) r0 = std::max(r0, gb);
            if (ga < C.we && gb > C.we) r1 = std::min(r1, ga);
        }
        out.clear();
        auto add = [&](const Blk& x) {
            if (!out.empty() && out.back().r + out.back().len == x.r && out.back().q + out.back().len == x.q) out.back().len += x.len;
            else out.push_back(x);
        };
        size_t at = 0;             // block of the first alignment that is copied next,
        int done = r.m.front().r;  // and the base of the reference from which on
        auto copy = [&](int upto) {
            for (; at < r.m.size(); ++at) {
                Blk x = r.m[at];
                if (const int c = done - x.r; c > 0) x.r += c, x.q += c, x.len -= c;
                if (x.len <= 0) continue;
                const bool part = x.r + x.len > upto;
                if (part) x.len = upto - x.r;
                if (x.len > 0) add(x);
                if (part) return;
            }
        };
        bool any = false;
        for (size_t i = 0, j; i < v.size(); i = j) {
            int to = v[i].to;
            bool wide = v[i].wide();
            for (j = i + 1; j < v.size() && v[j].from <= to; ++j) {
                to = std::max(to, v[j].to);
                wide |= v[j].wide();
            }
            if (j - i < 2 || wide) continue;
            // between pairs of equal bases on either side
            const Diff &f = v[i], &l = v[j - 1];
            const int a = std::max({r0, f.from, i ? v[i - 1].b : r0}), b = std::min({r1, to, j < v.size() ? v[j].a : r1});
            if (a > f.a || b < l.b) continue;
            const int qa = f.qa - (f.a - a), qb = l.qb + (b - l.b);
            if (qa < 0 || qb > (int)r.s.size() || qa > qb) continue;
            int lo = 0, hi = 0;
            for (size_t k = i; k < j; ++k)
                for (int d : {v[k].qa - qa - (v[k].a - a), v[k].qb - qa - (v[k].b - a)}) {
                    lo = std::min(lo, d);
                    hi = std::max(hi, d);
                }
            align(C, md, r, a, b, qa, qb, lo - BAND, hi + BAND);
            copy(a);
            for (auto& x : way) add(x);
            done = b;
            any = true;
        }
        if (!any) return;
        copy(1 << 30);
        if (out.size() > r.m.size()) r.m = C.store.take<Blk>(out.size());
        r.m.n = (uint32_t)out.size();
        std::copy(out.begin(), out.end(), r.m.begin());
    }

  public:
    void all(ChunkData& C, const Model& md) {
        auto ln = [](double x) { return (float)std::log(std::max(x, 1e-12)); };
        if (known != md.laws) {
            known = md.laws;
            law.resize((size_t)NCL * KC * NQB * (KC + KD));
            size_t k = 0;
            for (auto& c : md.shown)
                for (auto& n : c)
                    for (auto& q : n)
                        for (double x : q) law[k++] = ln(x);
            const double pi = 0.5 * md.pi_indel;
            gx = ln(1 - md.ge);
            any = ln(md.go_base / 4);
            again = ln(md.ge / 4);
            cut = ln(pi * (1 - LONG));
            put = ln(pi * (1 - LONG) / 4);
            cuts = ln(LONG);
            puts = ln(LONG / 4);
            for (int q = 0; q < 94; ++q) {
                err[q] = q < 3 ? 0.05 : md.eq[q];
                const double e = q < 3 ? 0.5 : md.eq[q];
                hit[q] = ln(1 - e);
                miss[q] = ln(e / 3 + (1 - e) * md.pi_snp / 3);
            }
        }
        price(md, C.rb, C.tr, G);
        for (int z : {0, 1}) {
            auto to = [&](const std::vector<double>& x, std::vector<float>& y, double more) {
                y.resize(x.size());
                double was = -1;
                float l = 0;
                for (size_t i = 0; i < x.size(); ++i) {
                    if (x[i] != was) was = x[i], l = ln(was + more);
                    y[i] = l;
                }
            };
            to(G[z].lose, L[z].lose, 0);
            to(G[z].stay, L[z].stay, 0);
            to(G[z].on, L[z].on, 0);
            to(G[z].left, L[z].before, md.go_base / 4);
            to(G[z].right, L[z].behind, md.go_base / 4);
        }
        for (auto& r : C.rd) lay(C, md, r);
    }
};
}  // namespace hap
