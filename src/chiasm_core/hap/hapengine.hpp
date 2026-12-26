#pragma once
// Germline small-variant caller: calibrate on the BAM itself, then solve every chunk of a fixed genome grid independently.
#include <atomic>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include "happost.hpp"
namespace hap {

struct Options {
    std::string bam, ref, out, region;
    int threads = 4;
    bool verbose = false;
};
// a chunk, the bytes of the file that hold it, and how many of its positions four reads or more may cover
struct Job {
    int tid, b, e;
    double bytes = 1, hold = 0;
    double first_guess() const { return std::min<double>(e - b, bytes / 4); }
};
// The chunks of a file. Where all of them fit in memory at once, one for every thread, they are loaded once and used by every step
struct Source {
    const Options& O;
    bool keep = false;
    std::map<std::array<int, 4>, ChunkData> held;
};
// loads every chunk of a list and hands it to work(i, chunk, engine), in parallel; each thread has its own files and engine. last: no later step
// needs them. An error in a thread is thrown again here
template <class Init, class Work>
void each_chunk(Source& S, const std::vector<Job>& v, int pad, const Model& md, const GPrior& gp, Init init, Work work, bool last = false) {
    std::exception_ptr err;
    std::atomic<bool> bad{false};
#pragma omp parallel
    {
        Files G;
        Engine E(md, gp);
        auto guard = [&](auto f) {
            if (bad) return;
            try {
                f();
            } catch (...) {
                bad = true;
#pragma omp critical(hap_error)
                if (!err) err = std::current_exception();
            }
        };
        guard([&] {
            G.open(S.O.bam, S.O.ref);
            init(E);
        });
#pragma omp for schedule(dynamic)
        for (int i = 0; i < (int)v.size(); ++i)
            guard([&] {
                const Job& j = v[i];
                const std::array<int, 4> key{j.tid, j.b, std::max(0, j.b - pad), std::min(G.length(j.tid), j.e + pad)};
                ChunkData C;
                bool got = false;
                if (S.keep) {
#pragma omp critical(hap_held)
                    {
                        const auto x = S.held.find(key);
                        if (x != S.held.end()) {
                            C = std::move(x->second);
                            S.held.erase(x);
                            got = true;
                        }
                    }
                }
                if (!got && !load_chunk(G, j.tid, j.b, j.e, pad, C)) return;
                work(i, C, E);
                if (S.keep && !last) {
#pragma omp critical(hap_held)
                    S.held[key] = std::move(C);
                }
            });
    }
    if (err) std::rethrow_exception(err);
}
// mm, tot, one: wrong bases, all bases and bases that one mate alone shows, by quality; cov, covn, cov4: bases on, positions with at least one read,
// with at least four; d: how many positions have each depth; plain: covered positions outside repeats; seen: sum over the covered positions of the
// chance that a heterozygous site shows its alternative; lone: expected number of heterozygous sites that show a single alternative read
struct Cal {
    std::array<double, 94> mm{}, tot{}, one{};
    double bases = 0, clips = 0, gaps = 0, gapext = 0, cov = 0, covn = 0, cov4 = 0, snps = 0, plain = 0, lone = 0, seen = 0;
    std::vector<int> span;
    Engine::Depth d;
    // bases by 5-mer and quality, bases read by 5-mer (direction of the read), covered positions by trinucleotide (both strands together)
    std::vector<double> t5, m5;
    std::array<double, 32> n3{};
    void add(const Cal& k) {
        for (int q = 0; q < 94; ++q) {
            mm[q] += k.mm[q];
            tot[q] += k.tot[q];
            one[q] += k.one[q];
        }
        for (int q = 0; q < 32; ++q) n3[q] += k.n3[q];
        bases += k.bases;
        clips += k.clips;
        gaps += k.gaps;
        gapext += k.gapext;
        cov += k.cov;
        covn += k.covn;
        cov4 += k.cov4;
        snps += k.snps;
        plain += k.plain;
        seen += k.seen;
        d.add(k.d);
        lone += k.lone;
        span.insert(span.end(), k.span.begin(), k.span.end());
        if (t5.empty()) {
            t5 = k.t5;
            m5 = k.m5;
        } else if (!k.t5.empty()) {
            for (size_t i = 0; i < t5.size(); ++i) t5[i] += k.t5[i];
            for (size_t i = 0; i < m5.size(); ++i) m5[i] += k.m5[i];
        }
    }
};

// pass 1: base-quality calibration, non-repeat gap rate, depth, read span
// Differences at positions that do not look like a variant are errors, with two exceptions. Reads of foreign copies bring clusters of differences: a
// position counts the less the more variants are seen within 1 kb of it. And in shallow data a heterozygous site often shows its alternative once:
// for every site where 2 to n - 2 of n reads show it, there are n / (2^n - 2 n - 2) sites where one read does
inline void calib_chunk(const ChunkData& C, Cal& K) {
    K.t5.assign(1024 * 94, 0);
    K.m5.assign(1024 * 4, 0);
    const int W = C.we - C.wb;
    std::vector<std::array<uint16_t, 4>> c(W);
    std::vector<uint16_t> n(W, 0);
    auto each = [&](const Rd& r, auto fn) {
        for (auto& b : r.m)
            for (int x = std::max(0, C.wb - b.r); x < b.len && b.r + x < C.we; ++x) {
                int q = b.q + x;
                if (q < r.qb || q >= r.qe || r.q[q] < 3 || r.s[q] > 3 || r.shadow(q)) continue;
                fn(b.r + x - C.wb, q);
            }
    };
    for (auto& r : C.rd) {
        K.span.push_back(r.end - r.pos);
        if (r.w < 0.99) continue;
        each(r, [&](int p, int q) {
            if (n[p] < 65000) {
                c[p][r.s[q]]++;
                n[p]++;
            }
        });
    }
    auto most = [&](int p, int* b1 = nullptr) {
        int mx = 0;
        for (int b = 0; b < 4; ++b)
            if (b != C.rb[p] && c[p][b] > mx) {
                mx = c[p][b];
                if (b1) *b1 = b;
            }
        return mx;
    };
    auto mer = [&](int p, bool rev) {
        if (p < 2 || p + 2 >= W) return -1;
        int f = 0;
        for (int k = -2; k <= 2; ++k) {
            const int b = C.rb[rev ? p - k : p + k];
            if (b > 3) return -1;
            f = f * 4 + (rev ? 3 - b : b);
        }
        return f;
    };
    // positions that look like errors only; number of those that look like a variant before a position
    std::vector<char> ok(W, 0);
    std::vector<int> nv(W + 1, 0);
    std::vector<int> vs;
    for (int p = 0; p < W; ++p) {
        nv[p + 1] = nv[p];
        if (C.rb[p] > 3 || n[p] < 4) continue;
        const int mx = most(p);
        if (mx <= 1 || mx < 0.12 * n[p]) ok[p] = 1;
        else {
            ++nv[p + 1];
            vs.push_back(p);
        }
    }
    auto near = [&](int p) { return nv[std::min(W, p + 1001)] - nv[std::max(0, p - 1000)]; };
    const int b0 = C.beg - C.wb, e0 = std::min(W, C.end - C.wb);
    for (int p = b0; p < e0; ++p) {
        if (C.rb[p] > 3 || !n[p]) continue;
        K.cov += n[p];
        K.covn += 1;
        K.d.place(n[p], 1);
        K.cov4 += n[p] >= 4;
        K.plain += C.tr_of[p] < 0;
        K.seen += 1 - std::exp2(-(double)n[p]);
        {
            const int k = p > 0 && p + 1 < W ? Model::mut_class(C.rb[p - 1], C.rb[p], C.rb[p + 1], 0) : -1;
            if (k >= 0) K.n3[k >> 2] += 1;
        }
        const int mx = most(p);
        if (n[p] >= 8 && mx >= 0.3 * n[p] && mx >= 4) K.snps += 1;
    }
    for (auto& r : C.rd) {
        if (r.w < 0.99) continue;
        each(r, [&](int p, int q) {
            if (p < b0 || p >= e0 || !ok[p]) return;
            const double w = 1.0 / (1 + near(p));
            K.tot[r.q[q]] += w;
            if (r.strand(q) < 2) K.one[r.q[q]] += w;
            if (r.s[q] != C.rb[p]) K.mm[r.q[q]] += w;
            const int f = mer(p, r.rev);
            if (f < 0) return;
            K.t5[(size_t)f * 94 + r.q[q]] += w;
            K.m5[(size_t)f * 4 + (r.rev ? 3 - r.s[q] : r.s[q])] += w;
        });
    }
    for (int p : vs) {
        int b = 0;
        const int mx = most(p, &b), m = n[p];
        if (p < b0 || p >= e0 || mx > m - 2 || m > 40) continue;
        const double w = m / (std::exp2((double)m) - 2 * m - 2) / near(p);
        K.lone += w;
        for (int s = 0; s < 2; ++s) {
            const int f = mer(p, s);
            if (f >= 0) K.m5[(size_t)f * 4 + (s ? 3 - b : b)] -= 0.5 * w;
        }
    }
    std::map<std::pair<int, int>, int> gp;
    for (auto& r : C.rd) {
        if (r.w < 0.99) continue;
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            int rp = r.m[k].r + r.m[k].len;
            int dl = r.m[k + 1].r - rp, il = r.m[k + 1].q - (r.m[k].q + r.m[k].len);
            if (rp < C.beg || rp >= C.end) continue;
            const int p = rp - C.wb, W = C.we - C.wb;
            bool rep = false;
            for (int x : {p - 1, p, p + dl - 1, p + dl}) rep |= x >= 0 && x < W && C.tr_of[x] >= 0;
            if (rep) continue;
            gp[{rp, il - dl}]++;
        }
        for (auto& b : r.m) K.bases += b.len;
        K.clips += (r.lclip >= 10) + (r.rclip >= 10);
    }
    for (auto& g : gp) {
        int p = g.first.first - C.wb;
        if (g.second >= 2 && g.second >= 0.15 * n[p]) continue;
        K.gaps += g.second;
        K.gapext += g.second * (std::min(20, std::abs(g.first.second)) - 1);
    }
}
// shape of the gamma law behind over-dispersed counts O with means E: maximum of the negative binomial likelihood on a doubling grid
inline double nb_shape(const std::vector<std::array<double, 2>>& v) {
    double best = NEG, bk = 1;
    for (double k = 0.25; k < 3000; k *= 2) {
        double s = 0;
        for (auto& x : v)
            if (x[1] > 0) s += std::lgamma(x[0] + k) - std::lgamma(k) + k * std::log(k / (k + x[1])) + x[0] * std::log(x[1] / (k + x[1]));
        if (s > best) {
            best = s;
            bk = k;
        }
    }
    return bk;
}
// Factor of every 5-mer on the error rate, for each wrong base: errors seen there, relative to those expected if all that were seen were spread by
// the qualities alone. It is shrunk towards the factor of its substitution type, and that towards one, each by a gamma law of learned shape
inline void fit_context5(const Cal& K, Model& md) {
    md.cx5.assign(4096, 1.f);
    std::vector<double> E(1024, 0.0), o(4096, 0.0);
    double O = 0, X = 0;
    for (int f = 0; f < 1024; ++f) {
        for (int q = 3; q < 94; ++q) E[f] += K.t5[(size_t)f * 94 + q] * md.eq[q] / 3;
        for (int b = 0; b < 4; ++b)
            if (b != ((f >> 4) & 3)) {
                O += o[f * 4 + b] = std::max(0.0, K.m5[(size_t)f * 4 + b]);
                X += E[f];
            }
    }
    if (!(O > 0 && X > 0)) return;
    for (auto& x : E) x *= O / X;
    auto each = [](auto fn) {
        for (int f = 0; f < 1024; ++f)
            for (int b = 0; b < 4; ++b)
                if (const int c = (f >> 4) & 3; b != c) fn(f, b, c * 4 + b);
    };
    std::array<double, 16> r{};
    std::vector<std::array<double, 2>> t(16), v;
    each([&](int f, int b, int k) {
        t[k][0] += o[f * 4 + b];
        t[k][1] += E[f];
    });
    const double g = nb_shape(t);
    for (int k = 0; k < 16; ++k) r[k] = (t[k][0] + g) / (t[k][1] + g);
    each([&](int f, int b, int k) { v.push_back({o[f * 4 + b], E[f] * r[k]}); });
    const double h = nb_shape(v);
    for (int f = 0; f < 1024; ++f) md.cx5[(size_t)f * 4 + ((f >> 4) & 3)] = 0;
    each([&](int f, int b, int k) {
        const double m = r[k] * (o[f * 4 + b] + h) / (E[f] * r[k] + h);
        md.cx5[(size_t)f * 4 + b] = (float)m;
        md.cx5[(size_t)f * 4 + ((f >> 4) & 3)] += (float)(m / 3);
    });
}
// how unevenly errors are spread over molecules and along them: likelihood of every mismatch given the errors around it, on a grid of gamma shapes
// and window lengths, where four reads or more tell errors from variants
struct Hetero {
    static constexpr int NT = 7, NK = 9;
    static constexpr double TAU[NT] = {20, 50, 120, 300, 800, 2500, 1e9}, KAP[NK] = {0.03, 0.07, 0.15, 0.3, 0.6, 1.2, 2.5, 5, 1e9};
    double A[NT][NK] = {}, B[NT][NK] = {}, n = 0;
    void add(const Hetero& o) {
        n += o.n;
        for (int t = 0; t < NT; ++t)
            for (int k = 0; k < NK; ++k) {
                A[t][k] += o.A[t][k];
                B[t][k] += o.B[t][k];
            }
    }
    // of a very deep chunk, as many reads as hold twenty million bases
    void see(const Engine& E, const ChunkData& C) {
        Engine::Trace t;
        size_t all = 0;
        for (auto& r : C.rd) all += r.s.size();
        const uint64_t share = 1 + all / 20000000;
        for (auto& r : C.rd) {
            if (r.w < 0.99 || r.nh % share) continue;
            E.trace(C, r, t, 4);
            const int m = (int)t.lam.size();
            for (float x : t.ew) n += x;
            for (int a = 0; a < NT; ++a) {
                Engine::around(t, TAU[a]);
                for (int k = 0; k < NK; ++k) {
                    const float z = (float)KAP[k];
                    float b = 0;
                    for (int i = 0; i < m; ++i) b += t.lam[i] * (t.S[i] + z) / (t.M[i] + z);
                    B[a][k] += b;
                }
                for (int i = 0; i < m; ++i)
                    if (t.ew[i] > 0)
                        for (int k = 0; k < NK; ++k) A[a][k] += t.ew[i] * std::log((t.S[i] + KAP[k]) / (t.M[i] + KAP[k]));
            }
        }
    }
    void settle(Model& md) const {
        double best = NEG;
        if (n < 100) return;
        for (int t = 0; t < NT; ++t)
            for (int k = 0; k < NK; ++k) {
                const double b = n / std::max(1e-9, B[t][k]), v = A[t][k] + n * std::log(b);
                if (v > best) {
                    best = v;
                    md.th_tau = TAU[t];
                    md.th_k = KAP[k];
                    md.th_b = b;
                }
            }
    }
};
// Of every class and length, 200 repeats at which no read differs from the reference, and 200 each at which fewer than a tenth, fewer than a quarter,
// or more of the reads do, evenly spread over the sampled sequence; each stands for all the repeats of its kind. Slips and changes of short repeats
// are too rare to be seen otherwise
inline std::vector<TLoc> pick_loci(std::vector<std::vector<TLoc>>& ll) {
    std::vector<TLoc> r;
    const int CAP = 200;
    std::map<std::array<int, 3>, int> cnt, seen;
    auto kind = [](const TLoc& L) {
        double n = 0, d = 0;
        for (auto& x : L.o)
            if (!x.cens || x.d > 0) {
                n += 1;
                d += x.d != 0;
            }
        return std::array<int, 3>{slip_class(L.u, L.base), L.cp, d == 0 ? 0 : d < 0.1 * n ? 1 : d < 0.25 * n ? 2 : 3};
    };
    for (auto& v : ll)
        for (auto& L : v) cnt[kind(L)]++;
    for (auto& v : ll)
        for (auto& L : v) {
            auto y = kind(L);
            const int n = cnt[y], k = seen[y]++;
            if (n > CAP) {
                auto picks = [&](int64_t x) { return (2 * x * CAP + n - 1) / n / 2; };
                if (picks(k + 1) == picks(k)) continue;
            }
            double N = 0, M = 0;
            for (int d = 0; d < 4; ++d) {
                y[2] = d;
                if (const auto it = cnt.find(y); it != cnt.end()) {
                    N += it->second;
                    M += std::min(it->second, CAP);
                }
            }
            L.many = N / M;
            L.w = (double)n / std::min(n, CAP) / L.many;
            r.push_back(std::move(L));
        }
    return r;
}
// EM over repeat loci: slippage kernels, locus shift, genotype-class frequencies and step law
inline void fit_slip(std::vector<TLoc>& loci, Model& md, GPrior& gp) {
    std::vector<std::pair<float, double>> me;
    double mt = 0;
    for (auto& L : loci)
        if (L.cp >= 8 || L.u > 1)
            for (auto& x : L.o) {
                me.push_back({x.me, L.w});
                mt += L.w;
            }
    if (me.size() > 100) {
        std::sort(me.begin(), me.end());
        double t = 0;
        int b = 0;
        for (auto& x : me)
            for (t += x.second; b < NQB - 1 && t >= (b + 1) * mt / NQB; ++b) md.qedge[b] = x.first;
    } else
        for (int b = 0; b < NQB - 1; ++b) md.qedge[b] = 1.0;
    for (auto& L : loci)
        for (auto& x : L.o) x.qb = md.qbin(x.me);
    // fixed number of partial sums: the result does not depend on the thread count
    init_slip(md, gp);
    double top = -1e300;
    int idle = 0;
    const int B = 64;
    for (int it = 0; it < 60; ++it) {
        std::vector<std::unique_ptr<EMAcc>> A(B);
#pragma omp parallel for schedule(dynamic)
        for (int b = 0; b < B; ++b) {
            A[b] = std::make_unique<EMAcc>();
            for (size_t i = b; i < loci.size(); i += B) {
                loci[i].yz.fill(0);
                if (loci[i].w > 1e-3) score_loc(md, gp, loci[i], 2, A[b].get(), loci[i].yz.data());
            }
        }
        for (int b = 1; b < B; ++b) A[0]->add(*A[b]);
        // shrinkage and the regression on the flanks can cost a little likelihood in single rounds
        if (it >= 2) fit_context(loci, md);
        m_step(*A[0], md, gp);
        double ll = A[0]->ll;
        idle = ll - top > 1 ? 0 : idle + 1;
        top = std::max(top, ll);
        if (idle == 3) break;
    }
}
// Settles the rates p of a mixture. em(p, q): log-posterior at the rates p, and in q the rates after one step of the EM algorithm. Steps are small
// where the kinds of sites look alike, so every two are followed by a leap along them (squared extrapolation), until the posterior stands still
template <size_t K, class F>
double settle(std::array<double, K>& p, F em) {
    std::array<double, K> q, r, x, y;
    double top = em(p, q);
    for (int it = 0; it < 500; ++it) {
        const double l1 = em(q, r);
        double a = 0, b = 0;
        for (size_t k = 0; k < K; ++k) {
            const double u = std::log(q[k] / p[k]), v = std::log(r[k] / q[k]) - u;
            a += u * u;
            b += v * v;
        }
        const double s = b > 0 ? std::max(1.0, std::sqrt(a / b)) : 1;
        for (size_t k = 0; k < K; ++k) {
            const double u = std::log(q[k] / p[k]), v = std::log(r[k] / q[k]) - u;
            x[k] = std::clamp(p[k] * std::exp(2 * s * u + s * s * v), 1e-15, 0.3);
        }
        double l2 = em(x, y);
        if (!(l2 >= l1)) {
            x = r;
            l2 = em(x, y);
        }  // a leap that loses is taken back
        const bool still = l2 - top < 0.01;
        p = x;
        q = y;
        top = l2;
        if (still) break;
    }
    p = q;
    return top;
}
// Sum of f over sites, each weighed by its share w[kind] of a kind; the order of the terms does not depend on the number of threads
typedef std::array<double, 3 + NART> Rates;
template <class F>
double over(const std::vector<Engine::SiteL>& S, const std::vector<Rates>& w, int kind, F f) {
    std::vector<double> t(S.size(), 0.0);
    double v = 0;
#pragma omp parallel for schedule(dynamic, 64)
    for (long i = 0; i < (long)S.size(); ++i)
        if (w[i][kind] > 1e-3) t[i] = w[i][kind] * f(S[i]);
    for (double x : t) v += x;
    return v;
}
template <class G, class F>
double pick(const G& grid, F f) {
    double bv = NEG, bx = grid[0];
    for (double g : grid) {
        const double v = f(g);
        if (v > bv) {
            bv = v;
            bx = g;
        }
    }
    return bx;
}
// Candidate substitution sites: rates of heterozygous, homozygous and artefact sites per covered base, together with the spread of allele balance and
// of stray-read fractions. n: covered positions; seen: share of the heterozygous sites that show their alternative at all, in at least one read
inline void fit_rates(std::vector<Engine::SiteL>& S, double n, double seen, const std::array<double, 32>& n3, Model& md) {
    static constexpr int K = 3 + NART;
    const Rates p0{6e-4, 4e-4, 4e-6, 1e-5, 1e-5, 1e-6, 1e-6, 1e-5, 1e-5};
    auto pi = p0;
    const long N = (long)S.size();
    static const double GB[] = {19, 27, 38, 54, 76, 108, 152, 215, 300}, GH[] = {1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128};
    std::vector<Rates> W(N), L(N);
    std::vector<double> T(N);  // share of every kind in a site, and its evidence for them
    // the evidence is that of one of three other bases
    auto em = [&](const Rates& p, Rates& q) {
        double r0 = 1;
        Rates lp;
        for (int k = 0; k < K; ++k) {
            r0 -= p[k];
            lp[k] = std::log(p[k]);
        }
        const double lr = std::log(3 * r0);
#pragma omp parallel for schedule(static)
        for (long i = 0; i < N; ++i) {
            double t = lr, l[K];
            for (int k = 0; k < K; ++k) {
                l[k] = L[i][k] + lp[k];
                t = lse(t, l[k]);
            }
            T[i] = t;
            for (int k = 0; k < K; ++k) W[i][k] = S[i].w * std::exp(l[k] - t);
        }
        // every kind starts with one site, in as many bases as one is expected in
        Rates s{};
        double v = 0;
        for (long i = 0; i < N; ++i) {
            v += S[i].w * T[i];
            for (int k = 0; k < K; ++k) s[k] += W[i][k];
        }
        for (int k = 0; k < K; ++k) {
            const double m = (k ? 1 : seen) * n + 1 / p0[k];
            q[k] = (s[k] + 1) / m;
            v += lp[k] - m * p[k];
        }
        return v;
    };
    double top = NEG;
    for (int round = 0; round < 30; ++round) {
#pragma omp parallel for schedule(static)
        for (long i = 0; i < N; ++i) {
            const auto& x = S[i];
            const double lm = x.mc < 0 ? 0 : std::log(md.mut[x.mc]);
            L[i] = {x.het + lm + md.even.spread(x.ka, x.n, x.fam, md.apart),
                    x.hom + lm,
                    x.hom + lm + stray(x.sr, x.kr, x.n, md.b_hom),
                    x.art[0],
                    x.art[1],
                    x.art[2],
                    x.art[3],
                    x.sa + drawn(x.ka, x.n, x.fam, md.apart, 1, md.b_stray),
                    x.hot.lr(md.b_hot)};
        }
        const double now = settle(pi, em);
        if (now - top < 1) break;
        top = now;
        {  // relative rate of each substitution in its context, shrunk by a gamma law of learned shape
            std::array<double, 128> o{};
            for (long i = 0; i < N; ++i)
                if (S[i].mc >= 0) o[S[i].mc] += W[i][0] + W[i][1] + W[i][2];
            double O = 0, M = 0;
            for (double x : o) O += x;
            for (double x : n3) M += x;
            if (O > 0 && M > 0) {
                std::vector<std::array<double, 2>> v;
                for (int k = 0; k < 128; ++k)
                    if ((k & 3) != (k >= 64 ? 3 : 1)) v.push_back({o[k], O / M * n3[k >> 2] / 3});
                const double g = nb_shape(v);
                for (int k = 0; k < 128; ++k) md.mut[k] = (k & 3) == (k >= 64 ? 3 : 1) ? 1.0 : (o[k] + g) / (O / M * n3[k >> 2] / 3 + g);
            }
        }
        {  // shapes: weighted maximum likelihood on a log grid
            // How often reads with the same ends are copies of one molecule: at heterozygous sites copies show one allele, whatever the balance of
            // the two copies of the genome is. Insertions and deletions do not teach it: near the ends of reads they are not seen, so that whole
            // families lack them. One pair of different molecules stands ahead
            {
                double m = NEG, t = 0, s = 0;
                std::array<double, 42> l;
                auto at = [](int g) { return 0.01 * std::exp2(0.5 * g); };
                for (int g = 0; g < 42; ++g) {
                    l[g] = std::log(at(g) / (1 + at(g))) +
                           over(S, W, 0, [&](const Engine::SiteL& x) { return x.fam.empty() ? 0.0 : md.even.spread(x.ka, x.n, x.fam, at(g)); });
                    m = std::max(m, l[g]);
                }
                for (int g = 0; g < 42; ++g) {
                    const double p = std::exp(l[g] - m);
                    t += p;
                    s += p * std::log(at(g));
                }
                md.apart = std::exp(s / t);
            }
            md.even.learn(
                [&](double g) { return over(S, W, 0, [&](const Engine::SiteL& x) { return Balance::at(x.ka, x.n, x.fam, md.apart, g); }); });
            md.b_hom = pick(GB, [&](double g) { return over(S, W, 2, [&](const Engine::SiteL& x) { return stray(0, x.kr, x.n, g); }); });
            md.b_stray =
                pick(GB, [&](double g) { return over(S, W, 7, [&](const Engine::SiteL& x) { return drawn(x.ka, x.n, x.fam, md.apart, 1, g); }); });
            // Reach and strength of the damage at read ends. The counts are drawn, by twenty places, towards their average over neighbouring reaches
            // and strengths, and that towards an even spread, by five
            {
                size_t C = 0;
                for (auto& x : S) C = std::max(C, x.cell.size());
                std::vector<double> a(C, 0.0);
                if (md.lend.size() != C) md.lend.assign(C, -std::log((double)std::max<size_t>(1, C)));
                for (size_t i = 0; i < (size_t)N; ++i)
                    if (W[i][4] > 1e-3 && S[i].cell.size() == C)
                        for (size_t k = 0; k < C; ++k) a[k] += W[i][4] * std::exp(S[i].cell[k] + md.lend[k] - S[i].art[1]);
                static const double wq[3] = {1, 0.5, 0.2}, wl[2] = {1, 0.3};
                const int L = (int)(C / NSTR);
                std::vector<double> b(C, 0.0);
                double t = 0;
                // 3.84: sum of the weights
                for (int l = 0; l < L; ++l)
                    for (int q = 0; q < NSTR; ++q)
                        for (int m = std::max(0, l - 1); m <= std::min(L - 1, l + 1); ++m)
                            for (int r = std::max(0, q - 2); r <= std::min(NSTR - 1, q + 2); ++r) {
                                const double v = a[(size_t)m * NSTR + r] * wl[std::abs(m - l)] * wq[std::abs(r - q)] / 3.84;
                                b[(size_t)l * NSTR + q] += v;
                                t += v;
                            }
                double n = 20;
                for (double v : a) n += v;
                for (size_t k = 0; k < C; ++k) md.lend[k] = std::log((a[k] + 20 * (b[k] + 5.0 / C) / (t + 5)) / n);
                for (auto& x : S)
                    if (x.cell.size() == C && C) {
                        double z = NEG;
                        for (size_t k = 0; k < C; ++k) z = lse(z, x.cell[k] + md.lend[k]);
                        x.art[1] = z;
                    }
            }
            md.b_hot = pick(GH, [&](double g) { return over(S, W, 8, [&](const Engine::SiteL& x) { return x.hot.lr(g); }); });
        }
    }
    double h = pi[1] + pi[2];
    md.pi_snp = pi[0] + h;
    md.r_hom = std::clamp(h / pi[0], 0.05, 20.0);
    md.phi_hom = pi[2] / h;
    for (int k = 0; k < NART; ++k) md.pi_art[k] = pi[3 + k];
}

// The same for insertions and deletions outside repeats, over n covered positions. The rates start with two variants, those of a human genome
inline void fit_gaps(const std::vector<Engine::SiteL>& S, double n, double seen, Model& md) {
    static constexpr int K = 3 + NART;
    const Rates p0{4.5e-5, 2.5e-5, 3e-7, 1e-6, 1e-6, 1e-7, 1e-7, 1e-6, 1e-6};
    auto pi = p0;
    const size_t N = S.size();
    std::vector<Rates> W(N), L(N);
    auto em = [&](const Rates& p, Rates& q) {
        double r0 = 1, v = 0;
        Rates lp, s{};
        for (int k = 0; k < K; ++k) {
            r0 -= p[k];
            lp[k] = std::log(p[k]);
        }
        const double lr = std::log(r0);
        for (size_t i = 0; i < N; ++i) {
            double t = lr, l[K];
            for (int k = 0; k < K; ++k) {
                l[k] = L[i][k] + lp[k];
                t = lse(t, l[k]);
            }
            v += S[i].w * t;
            for (int k = 0; k < K; ++k) s[k] += W[i][k] = S[i].w * std::exp(l[k] - t);
        }
        for (int k = 0; k < K; ++k) {
            const double m = (k ? 1 : seen) * n + 1 / p0[k];
            q[k] = (s[k] + 1) / m;
            v += lp[k] - m * p[k];
        }
        return v;
    };
    double top = NEG;
    for (int round = 0; round < 30; ++round) {
        for (size_t i = 0; i < N; ++i) {
            const auto& x = S[i];
            L[i] = {x.het + md.even_gap.spread(x.ka, x.n, x.fam, md.apart),
                    x.hom,
                    x.hom + stray(x.sr, x.kr, x.n, md.b_hom),
                    x.art[0],
                    x.art[1],
                    x.art[2],
                    x.art[3],
                    x.sa + drawn(x.ka, x.n, x.fam, md.apart, 1, md.b_stray),
                    x.hot.lr(md.b_ghot)};
            for (int k = 0; k < K; ++k) L[i][k] += k < K - 2 ? x.law : x.err;
        }
        const double now = settle(pi, em);
        if (now - top < 1) break;
        top = now;
        md.even_gap.learn(
            [&](double g) { return over(S, W, 0, [&](const Engine::SiteL& x) { return Balance::at(x.ka, x.n, x.fam, md.apart, g); }); });
        static const std::array<double, 17> GH = [] {
            std::array<double, 17> g;
            for (int i = 0; i < 17; ++i) g[i] = std::exp2(0.5 * i);
            return g;
        }();
        md.b_ghot = pick(GH, [&](double g) { return over(S, W, K - 1, [&](const Engine::SiteL& x) { return x.hot.lr(g); }); });
    }
    md.pi_indel = pi[0] + pi[1] + pi[2];
    for (int k = 0; k < NART; ++k) md.pi_gap[k] = pi[3 + k];
}

// ---------------------------------------------------------------- one copy or two?
// A contig is carried in two copies (autosomes of a diploid), in one (sex chromosomes of a male, every contig of a haploid genome) or as a crowd of
// identical molecules (organelles, plasmids). Two witnesses: its depth relative to a typical stretch of this genome, and the heterozygous sites in
// some tiles of it. Two copies that are identical by descent show hardly any over long stretches, and foreign copies piled onto a single copy show
// many, so that some tiles say the opposite. Their share is drawn from a beta law for every contig. For contigs in two copies it is learned from all
// contigs of the file, as is how much depths differ from contig to contig: where no chromosome is homozygous over most of its length, one that is has
// one copy
struct CopyNumber {
    typedef Engine::Depth Depth;
    // Mean depth of reads spread at random that would have the same median. Where data are shallow only the deeper places can show anything, and
    // their median says too much
    struct Even {
        double most = 1e9;
        std::vector<std::array<double, 2>> t;
        explicit Even(double m) : most(m) {
            for (double l = 0.05; l < 60; l *= 1.05) {
                Depth D;
                double p = std::exp(-l);
                for (int x = 0; x < 160; p *= l / ++x) D.place(x, p);
                t.push_back({D.median(most), l});
            }
        }
        double mean(const Depth& D) const {
            const double m = D.median(most);
            if (m >= t.back()[0]) return m * t.back()[1] / t.back()[0];
            size_t i = 1;
            while (i + 1 < t.size() && t[i][0] < m) ++i;
            return t[i - 1][1] * std::pow(t[i][1] / t[i - 1][1], std::clamp((m - t[i - 1][0]) / (t[i][0] - t[i - 1][0]), 0.0, 1.0));
        }
    };
    Even reads{1e9}, places{1};  // depth where a typical read lies, and at a typical place
    // depth where a typical read lies in all data, and in the median tile at a typical place and where a typical read lies (rtyp), relative spread of
    // these two over the tiles, heterozygous sites per base in the median tile and how unevenly they are spread (shape of a gamma law), whole genome
    // in one copy
    double dread = 30, dtyp = 30, rtyp = 30, sdep = 0.15, srd = 0.15, htyp = 0, k2 = 1;
    bool haploid = false;
    // What the file leaves open about contigs of two copies: the relative spread of their depths, and the law of the share of their tiles that are
    // identical by descent, Beta(odd[0], odd[1]). w: chance of each pair
    struct Law {
        double w = 1, spread = 0.1;
        std::array<double, 2> odd{0.1, 0.9};
    };
    std::vector<Law> laws{Law{}};
    // A contig taken for a single copy by mistake loses its heterozygous variants; one taken for two copies by mistake has its genotypes written
    // twice. The first counts three times as much as the second
    static constexpr double loss = 3;
    // Between targets lie stray reads. What a contig shows where its depth is less than an eighth of that where a typical read lies, which no number
    // of copies explains, counts as far as such places show heterozygous sites elsewhere in the file. shown: that share (learned)
    double shown = 1;
    double shallow() const { return dread / 8; }
    // het: heterozygous sites found in a tile, one by one: reads there, and how sure they are; hom: those to be expected beside the homozygous ones,
    // of which there are six to ten; d: its depth
    struct Tile {
        std::vector<std::array<float, 2>> sites;
        double hom = 0;
        Depth d;
        double het(double below = 1e9) const {
            double t = 0;
            for (auto& x : sites)
                if (x[0] < below) t += x[1];
            return t;
        }
        // a heterozygous site counts where either allele is shown twice or more often. Beside n reads that all show the alternative: 0.6 homozygous
        // sites for every heterozygous one, 2^-n of which look the same
        void add(const Call& c, double w) {
            const double n = c.ft.wa + c.ft.wa2 + c.ft.wr;
            if (c.g0) hom += w * Engine::both(n) / (0.6 + std::exp2(-n));
            else if (std::min(c.ft.wa, c.ft.wr) > 1.5) sites.push_back({(float)n, (float)w});
        }
    };
    // number of its places that can show a heterozygous site
    double seen(const Tile& t) const { return t.d.seen - (1 - shown) * t.d.below(shallow()); }
    static Depth all(const std::vector<Tile>& T) {
        Depth D;
        for (auto& t : T) D.add(t.d);
        return D;
    }
    // depth of the median tile
    double typical(const std::vector<Tile>& T, const Even& by) const {
        Weighted v;
        for (auto& t : T)
            if (t.d.seen > 0) v.push_back({by.mean(t.d), seen(t)});
        return weighted_median(v);
    }
    static double lnb(double h, double mu, double k) {
        return std::lgamma(h + k) - std::lgamma(k) - std::lgamma(h + 1) + k * std::log(k / (k + mu)) + h * std::log(mu / (k + mu));
    }
    // log-likelihood of the heterozygous sites of a tile in one copy, and in two; expected from their density in the genome and from the homozygous
    // sites of the same tile
    std::array<double, 2> kind(const Tile& t) const {
        const double l2 = std::max({htyp * seen(t), t.hom, 1e-9}), h = t.het();
        return {lnb(h, 0.08 * l2, 1), lnb(h, l2, k2)};
    }
    // How much likelier the depth of a tile is if other copies are piled onto its contig there than if they are not (u: logarithm of its depth
    // relative to that of the contig). Half of such tiles are deeper for it, twice as deep or up to a thousand times; the others are as deep as the
    // rest, as where a repeat gives away as many reads as it gets
    double piled_up(double u) const {
        const double d = u - std::log(2.0), h = 1 / (srd * 2.5066), a = 0.05 * std::exp(-std::fabs(u));
        return 0.5 + 0.5 * (0.5 * h * std::exp(-0.5 * d * d / (srd * srd)) + 0.25 * std::erfc(-d / (srd * 1.4142136)) / std::log(500.0) + a) /
                         (0.9 * h * std::exp(-0.5 * u * u / (srd * srd)) + a);
    }
    // A law of the share of such tiles, in steps of a quarter on the scale log(q / (1 - q)) from -7 to 7; the outer steps stand for all that is
    // beyond them
    static constexpr int NQ = 56;
    typedef std::array<double, NQ> Shares;
    static double share(int g) { return sigm(0.25 * (g + 0.5) - 7); }
    static Shares beta_law(double a, double b) {
        Shares w;
        double s = 0;
        for (int g = 0; g < NQ; ++g) {
            const double q = share(g);
            w[g] = std::exp(a * std::log(q) + b * std::log1p(-q));
        }
        w[0] += 4 / a * std::exp(-7 * a);
        w[NQ - 1] += 4 / b * std::exp(-7 * b);
        for (double x : w) s += x;
        for (double& x : w) x /= s;
        return w;
    }
    // What is known of a contig: n: tiles; one, crowd, two: likelihood of all its sites if it is in one copy, a crowd, or in two copies, there by the
    // number of tiles that are identical by descent. In a contig of any kind other copies may be piled onto one tile in ten (one odd tile in ten
    // stands ahead), and heterozygous sites are seen there; onto a crowd only another crowd. x: its depth relative to the genome (logarithm), v: the
    // variance of that (1.57: a median varies more than a mean)
    struct Contig {
        std::vector<double> two;
        double one = 0, crowd = 0;
        size_t n = 0;
        double x = 0, v = 1;
    };
    // s: a tile without heterozygous sites, with them, and with others piled onto it
    Contig contig(const std::vector<Tile>& T) const {
        static const Shares some = beta_law(1, 9), few = beta_law(0.004, 0.996);
        Contig c;
        double a = 0, b = 0, top = 0;
        const double typ = typical(T, reads);
        std::vector<std::array<double, 3>> s;
        for (auto& t : T)
            if (t.d.seen > 0) {
                const auto k = kind(t);
                const double w = seen(t), m = std::max(k[0], k[1]);
                a += w;
                b += w * w;
                top += m;
                s.push_back({std::exp(k[0] - m), std::exp(k[1] - m), std::exp(k[1] - m) * piled_up(std::log(reads.mean(t.d) / typ))});
            }
        c.n = s.size();
        std::array<double, NQ> z1, z2;
        std::vector<double> p(NQ * (c.n + 1), 0.0);
        for (int g = 0; g < NQ; ++g) {
            const double q = share(g);
            double* P = &p[g * (c.n + 1)];
            P[0] = 1;
            z1[g] = z2[g] = 0;
            for (size_t i = 0; i < c.n; ++i) {
                const double x = (1 - q) * s[i][0] + q * s[i][2], y = (1 - q) * s[i][1] + q * s[i][2];
                z1[g] += std::log(x);
                double m = 0;
                for (size_t k = i + 2; k-- > 0;) {
                    P[k] = P[k] * y + (k ? P[k - 1] * x : 0);
                    m = std::max(m, P[k]);
                }
                z2[g] += std::log(m);
                for (size_t k = 0; k <= i + 1; ++k) P[k] /= m;
            }
        }
        double m2 = NEG;
        c.one = c.crowd = NEG;
        for (int g = 0; g < NQ; ++g) {
            c.one = lse(c.one, std::log(some[g]) + z1[g]);
            c.crowd = lse(c.crowd, std::log(few[g]) + z1[g]);
            m2 = std::max(m2, z2[g]);
        }
        c.one += top;
        c.crowd += top;
        c.two.assign(c.n + 1, 0.0);
        for (int g = 0; g < NQ; ++g) {
            const double w = some[g] * std::exp(z2[g] - m2);
            for (size_t k = 0; k <= c.n; ++k) c.two[k] += w * p[g * (c.n + 1) + k];
        }
        for (double& x : c.two) x = x > 0 ? std::log(x) + m2 + top : NEG;
        if (a > 0) {
            c.x = std::log(typ / rtyp);
            c.v = 1.57 * srd * srd * b / (a * a);
        }
        return c;
    }
    // two copies, over the number of tiles identical by descent, whose share is drawn from Beta(q[0], q[1])
    static double tiles(const Contig& c, const std::array<double, 2>& q) {
        double t = NEG;
        const double u = lbeta(q[0], q[1]);
        for (size_t k = 0; k <= c.n; ++k) t = lse(t, c.two[k] + lbeta(k + q[0], c.n - k + q[1]) - u);
        return t;
    }
    // log-density of the depth of a contig that should have m times the typical one, one time in ten any other one (Laplace: an e-fold more or less
    // is typical)
    static double deep(const Contig& c, double m, double sc) {
        const double s = std::sqrt(sc * sc + c.v), z = (c.x - std::log(m)) / s;
        return lse(std::log(0.9 / (s * 2.5066)) - 0.5 * z * z, std::log(0.1 * 0.5) - std::fabs(c.x));
    }
    // log-chance of a contig in one copy, or as a crowd, and in two, there without the likelihood of its sites (see tiles). One contig in 25 is a sex
    // chromosome alone, as in half of all samples, and one in 25 a mitochondrial or plastid genome. A crowd has any depth from the typical one to
    // 100000 times that; only another crowd, which is as rare as one, could be piled onto it
    static std::array<double, 2> kinds(const Contig& c, double sc) {
        return {lse(std::log(0.04) + deep(c, 0.5, sc) + c.one, c.x > 0 ? std::log(0.04 / std::log(1e5)) + c.crowd : NEG),
                std::log(0.92) + deep(c, 1, sc)};
    }
    void fit(const std::vector<Tile>& T, const std::vector<int>& tid) {  // tid: contig of every tile
        const Depth G = all(T);
        if (G.seen <= 0) return;
        dread = reads.mean(G);
        shown = 1;
        double hl = 0, hd = 0;
        for (auto& t : T) {
            const double x = t.het(shallow());
            hl += x;
            hd += t.het() - x;
        }
        const double sl = G.below(shallow()), sd = G.seen - sl;
        if (sl > 0 && sd > 0) shown = std::min(1.0, (1 + hl) / (1 + hd / sd * sl));
        auto spread_of = [&](const Even& by, double typ) {
            Weighted d;
            for (auto& t : T)
                if (seen(t) > 0) d.push_back({std::fabs(std::log(by.mean(t.d) / typ)), seen(t)});
            return std::clamp(1.4826 * weighted_median(d), 0.15, 1.0);
        };
        dtyp = typical(T, places);
        rtyp = typical(T, reads);
        sdep = spread_of(places, dtyp);
        srd = spread_of(reads, rtyp);
        Weighted h;
        for (auto& t : T)
            if (seen(t) > 0) h.push_back({t.het() / seen(t), seen(t)});
        htyp = weighted_median(h);
        // one: share of the tiles that have one copy only
        double best = NEG;
        for (double k : {0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0})
            for (double one : {0.0, 0.1, 0.3, 0.5}) {
                double s = 0;
                for (auto& t : T)
                    if (const double w = seen(t); htyp > 0 && w > 0)
                        s +=
                            w * std::log((1 - one) * std::exp(lnb(t.het(), htyp * w, k)) + one * std::exp(lnb(t.het(), 0.08 * htyp * w, 1)) + 1e-300);
                if (s > best) {
                    best = s;
                    k2 = k;
                }
            }
        if (htyp <= 0) k2 = 1;
        std::map<int, std::vector<Tile>> by;
        for (size_t i = 0; i < T.size(); ++i)
            if (T[i].d.seen > 0) by[tid[i]].push_back(T[i]);
        std::vector<Contig> C;
        for (auto& x : by) C.push_back(contig(x.second));
        // a genome in one copy, one in fifty, against one in two copies, whatever the spread of its depths (3 to 50%), the share of the tiles that
        // are identical by descent (on average q; one odd tile in ten stands ahead), and how alike the contigs are in it (m tiles stand ahead)
        constexpr int NS = 7;
        auto spread = [](int i) { return 0.03 * std::pow(1.6, i); };
        std::vector<std::array<std::array<double, 2>, NS>> k(C.size());
        for (size_t i = 0; i < C.size(); ++i)
            for (int s = 0; s < NS; ++s) k[i][s] = kinds(C[i], spread(s));
        double one = NEG, two = NEG, norm = NEG;
        std::vector<double> t(C.size());
        laws.clear();
        for (double m : {1.0, 3.0, 10.0, 30.0})
            for (double q = 0.6; q > 0.004; q *= 0.6) {
                const std::array<double, 2> o{m * q, m * (1 - q)};
                const double p = std::log(q) + 8 * std::log1p(-q);
                for (size_t i = 0; i < C.size(); ++i) t[i] = tiles(C[i], o);
                for (int s = 0; s < NS; ++s) {
                    double w = p;
                    for (size_t i = 0; i < C.size(); ++i) w += lse(k[i][s][0], k[i][s][1] + t[i]);
                    norm = lse(norm, p);
                    two = lse(two, w);
                    laws.push_back({w, spread(s), o});
                }
            }
        for (auto& l : laws) l.w = std::exp(l.w - two);
        std::stable_sort(laws.begin(), laws.end(), [](const Law& a, const Law& b) { return a.w > b.w; });
        while (laws.back().w < 1e-6) laws.pop_back();
        for (size_t i = 0; i < C.size(); ++i) t[i] = C[i].one - std::log(0.92);
        for (int s = 0; s < NS; ++s) {
            double v = -std::log((double)NS);
            for (size_t i = 0; i < C.size(); ++i) v += k[i][s][1] + t[i];
            one = lse(one, v);
        }
        haploid = std::log(0.02 / 0.98) + one > two - norm;
    }
    // log-odds that a contig is in one copy
    double one_copy(const std::vector<Tile>& T) const {
        const Contig c = contig(T);
        double a = NEG, b = NEG;
        for (auto& l : laws) {
            const double two = tiles(c, l.odd), w = std::log(l.w);
            if (haploid) {
                a = lse(a, w + std::log(0.95) + c.one);
                b = lse(b, w + std::log(0.05) + two);
                continue;
            }
            const auto k = kinds(c, l.spread);
            const double n = lse(k[0], k[1] + two);
            a = lse(a, w + k[0] - n);
            b = lse(b, w + k[1] + two - n);
        }
        return a - b;
    }
    bool single(const std::vector<Tile>& T) const { return one_copy(T) > std::log(loss); }
    // where a typical read of a contig lies, relative to the genome, as far as its tiles prove that it differs at all: nine contigs in ten have the
    // typical depth, the others any within a factor of eight
    double own(const std::vector<Tile>& T) const {
        double a = 0, b = 0;
        for (auto& t : T) {
            const double w = t.d.weight(dread);
            a += w;
            b += w * w;
        }
        if (b <= 0) return 1;
        const double x = std::log(reads.mean(all(T)) / dread), s = 1.2533 * sdep / std::sqrt(a * a / b);
        return std::exp(x * sigm(std::log(0.1 / 0.9) + std::log(s * 2.5066 / (2 * std::log(8.0))) + 0.5 * x * x / (s * s)));
    }
    // A stretch of a single-copy contig that is present twice (pseudo-autosomal, one in twenty): evenly twice the depth of its contig, where a
    // typical read lies as well as at a typical place, and heterozygous sites as elsewhere in the genome. Else it has the depth of its contig and
    // hardly any such sites, or, one time in ten, foreign copies are piled onto it: any depth, and any number of sites. one, two: its sites if it is
    // present once, or twice; span: length of a typical read
    bool twice(const Tile& one, const Tile& two, double depth, double span) const {
        const Depth& d = one.d;
        if (d.seen <= 0) return false;
        const double p = places.mean(d) / depth, r = reads.mean(d) / depth, h1 = one.het(), l1 = std::max({htyp * seen(one), one.hom, 1e-9}),
                     l2 = std::max({htyp * seen(two), two.hom, 1e-9});
        // the depth of few reads is uncertain
        const double s = std::sqrt(sdep * sdep + span / d.weight(1e9)), u = -std::log(s * 2.5066);
        auto at = [&](double x, double m) {
            const double z = std::log(x / m) / s;
            return u - 0.5 * z * z;
        };
        return std::log(0.05) + std::min(at(p, 2), at(r, 2)) + lnb(two.het(), l2, k2) >
               std::log(0.95) + lse(std::log(0.9) + at(p, 1) + lnb(h1, 0.08 * l1, 1),
                                    std::log(0.1) - std::log(std::log(1e3)) - std::log((1 + h1) * std::log(1e4)));
    }
};

// Contig-level copy number plus any 200-kb stretches of a single-copy contig called diploid (e.g., male chrX PAR1/PAR2).
struct PloidyMap {
    std::unordered_map<std::string, int> contig;
    std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> diploid_stretches;
    bool genome_haploid = false;
    void clear() { contig.clear(); diploid_stretches.clear(); genome_haploid = false; }
    bool empty() const { return contig.empty() && diploid_stretches.empty(); }
};

// calls every variant of the requested region; contigs: names and lengths of all contigs that the reads' file and the reference share
inline void collect_germline(const Options& O, std::vector<Call>& out, std::vector<std::pair<std::string, int64_t>>& contigs, PloidyMap* out_ploidy = nullptr) {
#ifdef _OPENMP
    omp_set_num_threads(std::max(1, O.threads));
#endif
    const double T0 = seconds();
    Files F;
    F.open(O.bam, O.ref);
    Model md;
    const int CH = 200000;
    out.clear();
    contigs.clear();
    for (int t = 0; t < F.hdr->n_targets; ++t)
        if (const int L = F.length(t)) contigs.push_back({F.hdr->target_name[t], L});
    if (contigs.empty() && F.hdr->n_targets) throw std::runtime_error("no contig of " + O.bam + " is in the reference " + O.ref);
    int rt = -1, rb = 0, re = 0;
    if (!O.region.empty()) {
        hts_pos_t b, e;
        if (!sam_parse_region(F.hdr, O.region.c_str(), &rt, &b, &e, 0) || rt < 0) throw std::runtime_error("cannot parse region " + O.region);
        if (!F.length(rt))
            throw std::runtime_error(std::string("contig ") + F.hdr->target_name[rt] + " of the region is not in the reference " + O.ref);
        rb = (int)std::max<hts_pos_t>(0, b);
        re = (int)std::min<hts_pos_t>(e, F.length(rt));
    }
    // the grid is anchored at contig starts, so a call never depends on which region was asked for
    std::vector<Job> all, jobs, cj;
    {
        // the index of a CRAM file holds no counts
        const bool cram = F.fp->format.format == ::cram;
        for (int t = 0; t < F.hdr->n_targets; ++t) {
            uint64_t mp = 0, um = 0;
            if (!cram && hts_idx_get_stat(F.idx, t, &mp, &um) == 0 && mp == 0) continue;
            const int L = F.length(t);

            // z: bytes of the file that hold this chunk; a block of 64 kB takes about 16
            for (int b = 0; b < L; b += CH) {
                Job j{t, b, std::min(L, b + CH)};
                hts_itr_t* it = sam_itr_queryi(F.idx, t, j.b, j.e);
                const bool any = it && (cram || it->n_off > 0);
                double z = cram ? 1e9 : 1;
                if (it) {
                    if (!cram)
                        for (int k = 0; k < it->n_off; ++k) {
                            const auto& x = it->off[k];
                            z += (double)((x.v >> 16) - (x.u >> 16)) + ((double)(x.v & 0xffff) - (double)(x.u & 0xffff)) / 4;
                        }
                    hts_itr_destroy(it);
                }
                if (!any) continue;
                j.bytes = std::max(1.0, z);
                j.hold = j.first_guess();
                all.push_back(j);
                if (rt < 0 || (t == rt && b < re && j.e > rb)) jobs.push_back(j);
            }
        }
    }
    // What is learned is learned from some of the chunks. They are drawn one after the other, evenly spread over the genome (multiples of the golden
    // ratio) and with chances in proportion to what they may hold. The first guess is that a file takes one byte for a base (the index of a CRAM file
    // tells nothing); what chunks of about the same number of bytes did hold corrects it, each of them ten times as good a guess. They are drawn in
    // rounds, each as large as all before it, until they hold enough or the next round is expected to add less than a tenth
    struct Lot {
        std::vector<Job> v;
        double have = 0;
        size_t n = 0, k = 0, want = 0;
        std::map<int, std::array<double, 2>> seen;
        explicit Lot(const std::vector<Job>& v_ = {}, size_t first = 0) : v(v_), want(first) {}
        // x: what a chunk that was drawn did hold
        void add(const Job& j, double x) {
            have += x;
            auto& s = seen[std::ilogb(j.bytes)];
            s[0] += x;
            s[1] += 1;
        }
        void next(double enough) {
            double a = 0, b = 0;
            for (auto& j : v)
                if (j.hold > 0) {
                    const auto s = seen.find(std::ilogb(j.bytes));
                    if (s != seen.end()) j.hold = (s->second[0] + 0.1 * j.first_guess()) / (s->second[1] + 0.1);
                    a += j.hold;
                    b += j.hold * j.hold;
                }
            want = have >= enough || !(a > 0) ? 0 : std::min({n, (size_t)512, (size_t)std::ceil((enough - have) / std::max(have / n, 1.0))});
            if (want && std::min(a, want * b / a) < 0.1 * have) want = 0;
        }
    };
    auto draw = [&](Lot& s) {
        bam1_t* br = bam_init1();
        std::vector<Job> r;
        std::vector<double> c(s.v.size());
        while (r.size() < s.want) {
            double t = 0;
            for (size_t i = 0; i < c.size(); ++i) c[i] = t += s.v[i].hold;
            if (!(t > 0)) break;
            const double g = (s.k++ + 0.5) * 0.6180339887498949;
            Job& j = s.v[std::min<size_t>(std::upper_bound(c.begin(), c.end(), (g - std::floor(g)) * t) - c.begin(), c.size() - 1)];
            if (!(j.hold > 0)) continue;
            // the index may promise reads where there are none
            hts_itr_t* it = sam_itr_queryi(F.idx, j.tid, j.b, j.e);
            const int got = it ? sam_itr_next(F.fp, it, br) : -1;
            if (it) hts_itr_destroy(it);
            if (got < -1) throw std::runtime_error("cannot read " + O.bam + ": the file is damaged or truncated");
            if (got >= 0) r.push_back(j);
            j.hold = 0;
        }
        s.n += r.size();
        if (r.empty()) s.want = 0;
        bam_destroy1(br);
        return r;
    };
    auto in_order = [](const Job& a, const Job& b) { return a.tid != b.tid ? a.tid < b.tid : a.b < b.b; };
    if (jobs.empty()) return;
    Source S{O, all.size() <= (size_t)std::max(1, O.threads), {}};
    for (int q = 0; q < 94; ++q) md.eq[q] = std::clamp(std::pow(10.0, -0.1 * q), 1e-5, 0.75);
    // everything below is learned from chunks that hold 12 million positions which four reads or more cover, or all that the file has
    Cal K;
    std::vector<double> cvn;
    std::vector<std::array<double, 32>> n3c;
    {
        std::vector<size_t> o;
        std::vector<Job> c;
        std::vector<double> cv;
        std::vector<std::array<double, 32>> c3;
        Lot lot(all, 60);
        while (lot.want) {
            const auto more = draw(lot);
            if (more.empty()) break;
            std::vector<Cal> kk(more.size());
            each_chunk(S, more, 1000, md, GPrior(), [](Engine&) {}, [&](int i, ChunkData& C, Engine&) { calib_chunk(C, kk[i]); });
            for (size_t i = 0; i < kk.size(); ++i) {
                K.add(kk[i]);
                o.push_back(c.size());
                c.push_back(more[i]);
                cv.push_back(kk[i].covn);
                c3.push_back(kk[i].n3);
                lot.add(more[i], kk[i].cov4);
            }
            lot.next(60.0 * CH);
        }
        std::sort(o.begin(), o.end(), [&](size_t a, size_t b) { return in_order(c[a], c[b]); });
        for (size_t i : o) {
            cj.push_back(c[i]);
            cvn.push_back(cv[i]);
            n3c.push_back(c3[i]);
        }
    }
    // every quality starts with one error, in as many bases as it promises, or ten thousand
    double tb = 0;
    for (double x : K.tot) tb += x;
    for (int q = 3; q < 94; ++q) {
        const double p = std::pow(10.0, -0.1 * q), n = std::min(1 / p, 1e4);
        md.eq[q] = std::clamp((std::max(0.0, K.mm[q] - K.lone * K.tot[q] / std::max(tb, 1.0)) + n * p) / (K.tot[q] + n), 2e-5, 0.7);
    }
    {
        double a = 0, b = 0;
        for (int q = 3; q < 94; ++q) {
            a += K.one[q] * md.eq[q];
            b += K.one[q];
        }
        if (b > 0) md.e_mean = a / b;
    }
    md.depth = K.d.seen > 0 ? K.d.median(1e9) : std::max(1.0, K.cov / std::max(K.covn, 1.0));
    if (!K.span.empty()) {
        std::nth_element(K.span.begin(), K.span.begin() + K.span.size() / 2, K.span.end());
        md.span = K.span[K.span.size() / 2];
    }
    md.tail = std::clamp((K.clips + 1) / (K.bases + 1e5), 1e-8, 1e-2);
    md.go_base = std::clamp((K.gaps + 1) / (K.bases + 1e5) / 2, 2e-6, 0.02);
    md.ge = std::clamp((K.gapext + 1) / (K.gaps + K.gapext + 5), 0.05, 0.6);
    if (!K.t5.empty()) fit_context5(K, md);
    // twenty chunks are plenty for two numbers
    {
        const size_t st = std::max<size_t>(1, cj.size() / 20);
        std::vector<Job> some;
        for (size_t i = st / 2; i < cj.size(); i += st) some.push_back(cj[i]);
        std::vector<Hetero> hh(some.size());
        each_chunk(
            S, some, 1000, md, GPrior(), [](Engine&) {},
            [&](int i, ChunkData& C, Engine& E) {
                E.settle_errors(C);
                hh[i].see(E, C);
            });
        Hetero h;
        for (auto& x : hh) h.add(x);
        h.settle(md);
    }
    // rates of heterozygous and of homozygous substitutions
    auto each_kind = [&] { return std::array<double, 2>{md.pi_snp / (1 + md.r_hom), md.pi_snp * md.r_hom / (1 + md.r_hom)}; };
    const auto start = each_kind();
    Ancestry age;
    age.sight(start[0], start[1]);
    const int pad = std::max(1000, (int)md.span);  // context on both sides of a chunk: one typical read
    GPrior gp;
    init_slip(md, gp);
    Foreign origin;
    std::vector<TLoc> loci;
    std::vector<Engine::SiteL> SL, GL;
    std::vector<Call> cc;
    std::vector<int> cof, gof;
    std::vector<CopyNumber::Tile> tiles;
    CopyNumber CN;
    std::vector<Ancestry::Track> tk(cj.size());
    std::vector<std::array<double, NTURN>> tu(cj.size(), std::array<double, NTURN>{});
    {
        tiles.assign(cj.size(), {});
        std::vector<std::vector<TLoc>> ll(cj.size());
        std::vector<std::vector<Engine::SiteL>> sl(cj.size()), gl(cj.size());
        std::vector<std::vector<Call>> cl(cj.size());
        each_chunk(
            S, cj, pad, md, gp, [&](Engine& E) { E.age = &age; },
            [&](int i, ChunkData& C, Engine& E) {
                E.calls.clear();
                tiles[i].d = Engine::core_depth(C);
                E.collect(C, ll[i], sl[i], gl[i], tk[i], tu[i]);
                cl[i] = std::move(E.calls);
            });
        for (size_t i = 0; i < cj.size(); ++i) {
            for (auto& x : sl[i]) {
                if (x.call >= 0) x.call += (int)cc.size();
                SL.push_back(x);
                cof.push_back((int)i);
            }
            for (auto& x : gl[i]) {
                GL.push_back(x);
                gof.push_back((int)i);
            }
            for (auto& c : cl[i]) cc.push_back(std::move(c));
        }
        for (size_t i = 0; i < ll.size(); ++i)
            for (auto& L : ll[i]) L.chunk = (int)i;
        {
            std::map<std::pair<int, int>, double> cs;
            for (auto& v : ll)
                for (auto& L : v) cs[{pair_class(L.u, L.base), L.cp}] += 1;
            gp.census(cs);
        }
        loci = pick_loci(ll);
    }
    double covn = K.covn;
    std::array<double, 32> n3 = K.n3;
    {
        std::vector<const Call*> v;
        for (auto& c : cc) v.push_back(&c);
        origin.fit(v, md.depth, K.d);
        origin.learn_stretches(v, (int)md.span);
        for (size_t a = 0, b; a < cc.size(); a = b) {
            for (b = a + 1; b < cc.size() && cc[b].tid == cc[a].tid && cc[b].pos / CH == cc[a].pos / CH; ++b) {}
            score_origin(&cc[a], b - a, origin, (int)md.span);
        }
        // rates describe the typical genome: stretches crowded with foreign copies count little
        std::vector<double> f(cj.size(), 0.0), t(cj.size(), 0.0);
        for (size_t i = 0; i < SL.size(); ++i)
            if (SL[i].call >= 0) {
                double z = sigm(cc[SL[i].call].origin);
                SL[i].w = 1 - z;
                Engine::tally(tk[cof[i]], cc[SL[i].call], 1 - z);
                f[cof[i]] += z;
                t[cof[i]] += 1;
            }
        for (size_t i = 0; i < SL.size(); ++i)
            if (SL[i].call >= 0) tiles[cof[i]].add(cc[SL[i].call], SL[i].w);
        {
            std::vector<int> v;
            for (auto& j : cj) v.push_back(j.tid);
            CN.fit(tiles, v);
        }
        // share of foreign calls in the median stretch, and one in a hundred
        std::vector<std::pair<double, double>> sh;
        double T = 0;
        for (size_t i = 0; i < cj.size(); ++i)
            if (t[i] > 0) {
                sh.push_back({f[i] / t[i], t[i]});
                T += t[i];
            }
        std::sort(sh.begin(), sh.end());
        double typ = 0.01, c = 0;
        for (auto& x : sh)
            if ((c += x.second) >= 0.5 * T) {
                typ += x.first;
                break;
            }
        covn = 0;
        n3.fill(0);
        for (size_t i = 0; i < cj.size(); ++i) {
            double s = t[i] > 0 ? f[i] / t[i] : 0;
            f[i] = std::pow(typ / (typ + s), 2.0);
            covn += f[i] * cvn[i];
            for (int k = 0; k < 32; ++k) n3[k] += f[i] * n3c[i][k];
        }
        for (size_t i = 0; i < SL.size(); ++i) SL[i].w *= f[cof[i]];
        for (size_t i = 0; i < GL.size(); ++i) GL[i].w = f[gof[i]];
        for (auto& L : loci) L.w *= f[L.chunk];
    }
    md.depth = origin.dcal = origin.D0;  // from here on, depths are told relative to that of a typical variant
    const double seen = K.seen / std::max(K.covn, 1.0);
    fit_rates(SL, covn, seen, n3, md);
    fit_gaps(GL, covn * K.plain / std::max(K.covn, 1.0), seen, md);
    // how the age of the ancestry varies, and what it is around every repeat used for learning
    // the chain tells the local rate itself; it is passed on relative to the rates above
    {
        age.learn(tk, start);
        for (int d = 0; d < 2; ++d) age.law[d].mean = each_kind()[d];
        for (auto& t : tk) age.infer(t);
        std::array<double, NTURN> s{};
        for (auto& v : tu)
            for (int k = 0; k < NTURN; ++k) s[k] += v[k];
        const int b = (int)(std::max_element(s.begin(), s.end()) - s.begin());
        if (s[b] < 0) md.turn = TURN[b];
        gp.mu[0] = age.law[0].mean;
        gp.mu[1] = age.law[1].mean;
        gp.extra[0] = gp.extra[1] = 0.05 * gp.mu[0];
        for (auto& L : loci) {
            const auto r = Ancestry::at(tk[L.chunk], L.pos, L.pos + 1);
            const double q = s[b] < 0 ? L.qg[b] : 0.5, h = gp.mu[0] * r[0];
            L.br = {h * q, h * (1 - q), gp.mu[1] * r[1]};
        }
    }
    {
        const auto now = each_kind();
        age.sight(now[0], now[1]);
    }
    fit_slip(loci, md, gp);
    // ---- copy number of each requested contig, from evenly spaced covered tiles; differences of the home copy only: a foreign copy piled onto a
    // single-copy stretch must not look like a second haplotype
    std::map<int, double> cdep;
    std::map<int, Foreign> local;
    auto look = [&](Engine& E, ChunkData& C, std::vector<Call>& v) {
        std::vector<Item> it;
        E.prepare(C, it);
        E.calls.clear();
        for (auto& x : it)
            if (x.a >= C.beg && x.a < C.end) E.snp_site(C, C.covering(x.a, x.a + 1), x.a, 2);
        v.swap(E.calls);
        E.calls.clear();
        CopyNumber::Tile h;
        h.d = Engine::core_depth(C);
        std::vector<Engine::SiteL> g;
        E.gap_sites(C, g);
        for (auto& x : g)
            if (std::min(x.ka, x.kr) > 1.5) h.sites.push_back({(float)x.n, (float)E.het_gap(x)});
        return h;
    };
    auto home = [&](CopyNumber::Tile& h, std::vector<Call>& v, const Foreign& F) {
        score_origin(v.data(), v.size(), F, (int)md.span);
        for (auto& c : v)
            if (c.origin < 0) h.add(c, 1);
        v.clear();
    };
    {
        std::vector<int> tids;
        for (auto& j : jobs)
            if (tids.empty() || tids.back() != j.tid) tids.push_back(j.tid);
        // five tiles, and more until heterozygous sites would have been seen in a million bases: targeted data cover little of a tile
        struct Con {
            Lot lot;
            std::vector<Job> t;
            std::vector<CopyNumber::Tile> h;
            std::vector<std::vector<Call>> cv;
        };
        std::map<int, Con> con;
        {
            std::map<int, std::vector<Job>> v;
            for (auto& a : all) v[a.tid].push_back(a);
            for (int t : tids) con[t].lot = Lot(v[t], 5);
        }
        for (;;) {
            std::vector<Job> tl;
            std::vector<int> of;
            for (int t : tids)
                if (con[t].lot.want)
                    for (const Job& j : draw(con[t].lot)) {
                        tl.push_back(j);
                        of.push_back(t);
                    }
            if (tl.empty()) break;
            std::vector<CopyNumber::Tile> h(tl.size());
            std::vector<std::vector<Call>> sv(tl.size());
            each_chunk(S, tl, 1000, md, gp, [](Engine& E) { E.phasing = false; }, [&](int i, ChunkData& C, Engine& E) { h[i] = look(E, C, sv[i]); });
            for (size_t i = 0; i < tl.size(); ++i) {
                Con& c = con[of[i]];
                c.t.push_back(tl[i]);
                c.h.push_back(h[i]);
                c.cv.push_back(std::move(sv[i]));
                c.lot.add(tl[i], CN.seen(h[i]));
            }
            for (int t : tids)
                if (con[t].lot.want) con[t].lot.next(5.0 * CH);
        }
        for (int t : tids) {
            Con& c = con[t];
            const double d = CN.typical(c.h, CN.places);
            Foreign f = origin;
            f.D0 *= CN.own(c.h);
            for (size_t i = 0; i < c.h.size(); ++i) home(c.h[i], c.cv[i], f);
            if (CN.single(c.h)) md.ploidy[t] = 1;
            cdep[t] = d;
            local[t] = f;
            if (out_ploidy && (CN.haploid || CN.htyp > 0)) out_ploidy->contig[F.hdr->target_name[t]] = (CN.haploid || md.ploidy.count(t)) ? 1 : 2;
        }
        if (out_ploidy) out_ploidy->genome_haploid = CN.haploid;
    }
    if (O.verbose)
        fprintf(stderr,
                "chiasm: learned from %zu stretches of this file in %.0f s: depth %.1f, read span %.0f, %.2e substitutions and %.2e indels per base, "
                "%s genome\n",
                cj.size(), seconds() - T0, md.depth, md.span, md.pi_snp, md.pi_indel, CN.haploid ? "single-copy" : "diploid");
    // ---- call
    std::vector<std::vector<Call>> res(jobs.size());
    std::vector<int> job_cn(jobs.size(), 2);
    each_chunk(
        S, jobs, pad, md, gp, [&](Engine& E) { E.age = &age; },
        [&](int i, ChunkData& C, Engine& E) {
            const int t = jobs[i].tid;
            int cn = 2;
            Foreign law = local.at(t);
            if (md.ploidy.count(t)) {
                std::vector<Call> v;
                auto h1 = look(E, C, v), h2 = h1;
                auto w = v;
                Foreign two = law;
                two.D0 *= 2;
                home(h1, v, law);
                home(h2, w, two);
                cn = !CN.haploid && CN.twice(h1, h2, cdep.at(t), md.span) ? 2 : 1;
                if (cn == 2) law = two;
            }
            job_cn[i] = cn;
            E.judge = [&](std::vector<Call>& v) {
                if (!v.empty()) score_origin(v.data(), v.size(), law, (int)md.span);
            };
            E.calls.clear();
            E.run(C, cn);
            auto& v = E.calls;
            std::stable_sort(v.begin(), v.end(), [](const Call& a, const Call& b) { return a.pos < b.pos; });
            E.judge(v);
            res[i] = std::move(v);
        },
        true);
    if (out_ploidy && !CN.haploid && CN.htyp > 0) {
        for (size_t i = 0; i < jobs.size(); ++i) {
            if (job_cn[i] == 2 && md.ploidy.count(jobs[i].tid)) {
                auto& ivs = out_ploidy->diploid_stretches[F.hdr->target_name[jobs[i].tid]];
                const int64_t b = jobs[i].b, e = jobs[i].e;
                if (!ivs.empty() && b <= ivs.back().second) ivs.back().second = std::max(ivs.back().second, e);
                else ivs.emplace_back(b, e);
            }
        }
    }
    for (auto& v : res)
        for (auto& c : v)
            if (rt < 0 || (c.pos >= rb && c.pos < re)) out.push_back(std::move(c));
    if (O.verbose) fprintf(stderr, "chiasm: %zu regions called in %.0f s\n", jobs.size(), seconds() - T0);
}

inline std::string call_filter(const Call& c) {
    std::string f;
    auto add = [&](const char* x) {
        if (!f.empty()) f += ';';
        f += x;
    };
    if (c.origin > 0) add("Paralog");
    if (c.gq < 3.0103) add("LowGQ");  // this genotype is more likely wrong than right
    return f.empty() ? "PASS" : f;
}

inline int call_germline(const Options& O) {
    std::vector<Call> calls;
    std::vector<std::pair<std::string, int64_t>> contigs;
    collect_germline(O, calls, contigs);
    Files F;
    F.open(O.bam, O.ref);
    std::ofstream o(O.out);
    if (!o) throw std::runtime_error("cannot write " + O.out);
    o << "##fileformat=VCFv4.2\n##source=chiasm\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n##FILTER=<ID=LowGQ,Description=\"A variant "
         "is likely here, but this genotype is more likely wrong than right\">\n"
         "##FILTER=<ID=Paralog,Description=\"The supporting reads more likely come from another copy of this sequence elsewhere in the genome\">\n"
         "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled "
         "confidence in the genotype\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Informative reads\">\n"
         "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Reads that clearly support each "
         "allele\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled genotype posteriors; 0 at called GT\">\n";
    for (auto& c : contigs) o << "##contig=<ID=" << c.first << ",length=" << c.second << ">\n";
    o << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    for (auto& c : calls) {
        std::string f = call_filter(c);
        std::string info = ".";
        char q[32];
        snprintf(q, 32, "%.2f", c.qual);
        o << F.hdr->target_name[c.tid] << '\t' << c.pos + 1 << "\t.\t" << c.ref << '\t';
        for (size_t k = 0; k < c.alt.size(); ++k) o << (k ? "," : "") << c.alt[k];
        // unphased genotypes are written in ascending order
        o << '\t' << q << '\t' << f << '\t' << info << "\tGT:GQ:DP:AD:PL\t";
        if (c.ploidy == 1) o << c.g1;
        else o << std::min(c.g0, c.g1) << '/' << std::max(c.g0, c.g1);
        o << ':' << (int)c.gq << ':' << c.dp << ':' << c.ft.nr << ',' << c.ft.na;
        if (c.alt.size() > 1) o << ',' << c.ft.na2;
        o << ':';
        for (size_t k = 0; k < c.pl.size(); ++k) o << (k ? "," : "") << c.pl[k];
        o << '\n';
    }
    return 0;
}
}  // namespace hap
