#pragma once
// Germline small-variant caller: calibrate on the BAM itself, then solve every chunk of a fixed genome grid independently.
#include <atomic>
#include <exception>
#include "hapwork.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif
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
struct Job {
    int tid, b, e;
};  // a chunk
// The chunks of a file. Where all of them fit in memory at once, one for every thread, they are loaded once and used by every step
inline void release_unused_pages() {
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}

struct Source {
    const Options& O;
    const std::vector<Frame>& frames;
    const std::vector<int>& rank;
    bool keep = false;
    std::map<std::array<int, 4>, ChunkData> held;
};
// loads every chunk of a list and hands it to work(i, chunk, engine), in parallel; each thread has its own files and engine. last: no later step
// needs them. An error in a thread is thrown again here
template <class Init, class Work>
void each_chunk(Source& S, const std::vector<Job>& v, int pad, const Model& md, const GPrior& gp, Init init, Work work, bool last = false) {
    if (v.empty()) return;
    std::vector<Charge> charges(v.size(), 1);
    if (v.size() > 1 && S.O.threads > 1) {
        Files F0;
        F0.open(S.O.bam, S.O.ref);
        for (size_t i = 0; i < v.size(); ++i) {
            const Job& j = v[i];
            const int clen = F0.length(j.tid);
            const int wb = std::max(0, j.b - pad), we = std::min(clen, j.e + pad);
            const auto& fr = S.frames[j.tid];
            const int64_t nlo = fr.flip ? std::max<int64_t>(0, int64_t(fr.length) - we) : wb;
            const int64_t nhi = fr.flip ? std::min<int64_t>(fr.length, int64_t(fr.length) - wb) : we;
            charges[i] = volume(F0.fp, F0.idx, j.tid, nlo, nhi);
        }
    }
    Dispatch schedule(charges, S.O.threads);
    std::exception_ptr err;
    std::atomic<bool> bad{false};
#pragma omp parallel
    {
        Files G;
        Engine E(md, gp);
        ChunkData C;
        Layer layer;
        auto guard = [&](auto f) {
            if (bad) return;
            try {
                f();
            } catch (...) {
                bad = true;
                schedule.abort();
#pragma omp critical(hap_error)
                if (!err) err = std::current_exception();
            }
        };
        guard([&] {
            G.open(S.O.bam, S.O.ref);
            init(E);
        });
        while (!bad) {
            auto ticket = schedule.take();
            if (!ticket) break;
            const int i = (int)ticket.index;
            guard([&] {
                const Job& j = v[i];
                const std::array<int, 4> key{j.tid, j.b, std::max(0, j.b - pad), std::min(G.length(j.tid), j.e + pad)};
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
                if (got && C.laid > 0 && C.laid < md.laws) got = false;
                if (!got && !load_chunk(G, j.tid, j.b, j.e, pad, C, S.frames[j.tid])) return;
                if (C.laid < md.laws) {
                    layer.all(C, md);
                    C.laid = md.laws;
                }
                work(i, C, E);
                E.zstore.clear();
                if (S.keep && !last) {
#pragma omp critical(hap_held)
                    S.held[key] = std::move(C);
                } else {
                    C.store.clear();
                    if (C.rd.capacity() > 4096) std::vector<Rd>().swap(C.rd);
                }
            });
        }
        C.store.release();
        E.zstore.release();
    }
    if (last && !S.held.empty()) S.held.clear();
    release_unused_pages();
    if (err) std::rethrow_exception(err);
}
// mm, tot, one: wrong bases, all bases and bases that one mate alone shows, by quality; cov, covn, cov4: bases on, positions with at least one read,
// with at least four; d: how many positions have each depth; plain: how many of those with four lie outside repeats; seen: sum over these positions
// of the chance that a heterozygous site shows its alternative; lone: expected number of heterozygous sites that show a single alternative read
struct Cal {
    std::array<double, 94> mm{}, tot{}, one{};
    double bases = 0, clips = 0, gaps = 0, gapext = 0, cov = 0, covn = 0, cov4 = 0, snps = 0, plain = 0, lone = 0, seen = 0;
    std::vector<int> span;
    Engine::Depth d;
    std::array<double, 32> n3{};  // covered positions by trinucleotide (both strands together)
    // qualities of all bases, and the lower one of every two neighbours; where a base was lost, or gained, those of all the places where the read may have
    // lost or gained it, which are alike but for that
    std::array<std::array<double, 94>, 2> plainq{};
    typedef std::array<uint8_t, 5> Doubt;  // how many places, and the quality of each
    std::array<std::vector<Doubt>, 2> doubt;
    void add(const Cal& k) {
        for (int q = 0; q < 94; ++q) {
            mm[q] += k.mm[q];
            tot[q] += k.tot[q];
            one[q] += k.one[q];
        }
        for (int q = 0; q < 32; ++q) n3[q] += k.n3[q];
        for (int d : {0, 1}) {
            for (int q = 0; q < 94; ++q) plainq[d][q] += k.plainq[d][q];
            doubt[d].insert(doubt[d].end(), k.doubt[d].begin(), k.doubt[d].end());
        }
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
    }
};
// Bases by 5-mer and quality, and bases read by 5-mer (direction of the read), in units of 2^-28: whole numbers add up to the same whichever thread
// adds them
// told, off: reads that show the length of a short stretch, by its word, and those of them with one unit less, or one more
struct Mers {
    static constexpr double ONE = 1 << 28;
    std::vector<int64_t> t = std::vector<int64_t>(1024 * 94, 0), m = std::vector<int64_t>(4096, 0), told = std::vector<int64_t>(Words::N, 0);
    std::array<std::vector<int64_t>, 2> off{told, told};
    void add(const Mers& o) {
        for (size_t i = 0; i < t.size(); ++i) t[i] += o.t[i];
        for (size_t i = 0; i < m.size(); ++i) m[i] += o.m[i];
        for (size_t i = 0; i < told.size(); ++i) {
            told[i] += o.told[i];
            for (int d : {0, 1}) off[d][i] += o.off[d][i];
        }
    }
};
// What the reads of either strand show at every short stretch of the core of a chunk: reads that tell its length, and those of them with one unit less,
// or one more. A read with any other gap there tells nothing
struct Shown {
    int s, e, u;
    std::array<int, 2> n;
    std::array<std::array<int, 2>, 2> off;
};
template <class F>
void each_shown(const ChunkData& C, F f) {
    const int W = C.we - C.wb, b0 = std::max(2, C.beg - C.wb), e0 = std::min(W, C.end - C.wb);
    const uint8_t* b = C.rb.data();
    struct At {
        uint16_t off[2][2] = {{0, 0}, {0, 0}}, skip[2] = {0, 0};
    };
    // rs: start of the run at every place; ps: end of the pair that starts there; runs, pairs: by their starts
    static thread_local std::vector<int> rs, ps, begun[2], ended[2];
    static thread_local std::vector<At> runs, pairs;
    rs.assign(W + 1, 0);
    ps.assign(W + 1, 0);
    runs.assign(W + 1, At());
    pairs.assign(W + 1, At());
    for (int z : {0, 1}) {
        begun[z].assign(W + 1, 0);
        ended[z].assign(W + 1, 0);
    }
    for (int p = 1; p < W; ++p) rs[p] = b[p] == b[p - 1] ? rs[p - 1] : p;
    each_short(b, W, [&](int s, int e, int u) {
        if (u == 2) ps[s] = e;
    });
    for (auto& r : C.rd) {
        if (r.w < 0.99) continue;
        const int z = r.rev;
        ++begun[z][std::clamp(r.pos - C.wb, 0, W)];
        ++ended[z][std::clamp(r.end - C.wb, 0, W)];
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            const Blk &x = r.m[k], &y = r.m[k + 1];
            const int p = x.r + x.len - C.wb, gone = y.r - x.r - x.len, in = y.q - x.q - x.len;
            if (p < 2 || p + gone + 2 >= W) continue;
            int q = -1;
            bool one = false;
            if (gone == 1 && !in) {
                ++runs[rs[p]].off[0][z];
                one = true;
            } else if (!gone && in == 1) {
                const int c = r.s[x.q + x.len];
                if (one = c < 4 && (b[p] == c || b[p - 1] == c); one) ++runs[rs[b[p] == c ? p : p - 1]].off[1][z];
            } else if (gone == 2 && !in && b[p] != b[p + 1]) {
                q = p;
                while (q > 0 && b[q - 1] == b[q + 1]) --q;
                if (ps[q]) ++pairs[q].off[0][z];
                else q = -1;
            }
            if (!one)
                for (int i = p - 1, t = -1; i <= p + gone; ++i)
                    if (rs[i] != t) ++runs[t = rs[i]].skip[z];
            for (int i = std::max(0, p - 5); i <= p + gone; ++i)
                if (i != q && ps[i] >= p && ps[i]) ++pairs[i].skip[z];
        }
    }
    for (int z : {0, 1})
        for (int p = 1; p <= W; ++p) {
            begun[z][p] += begun[z][p - 1];
            ended[z][p] += ended[z][p - 1];
        }
    each_short(b, W, [&](int s, int e, int u) {
        if (s < b0 || s >= e0 || e + 1 >= W) return;
        const At& a = u == 1 ? runs[s] : pairs[s];
        Shown x{s, e, u, {0, 0}, {{{0, 0}, {0, 0}}}};
        for (int z : {0, 1}) {
            x.n[z] = std::max(0, begun[z][s - 1] - ended[z][e] - a.skip[z]);
            for (int d : {0, 1}) x.off[d][z] = std::min<int>(x.n[z], a.off[d][z]);
        }
        if (x.n[0] + x.n[1]) f(x);
    });
}
// How often every word is read with one unit less, or one more. Kinds of stretches alone come first, then those with one, two and three bases on either
// side; at every step a word is drawn towards the shorter one within it by a beta law, whose strength is the one that explains best how words differ.
// All places are taken for unchanged but those where nearly every read shows the same change
inline void fit_words(const Mers& K, Model& md) {
    for (int d : {0, 1}) {
        std::vector<double> up;
        for (int j = 0; j <= Words::SIDE; ++j) {
            const int low = 4 * (Words::SIDE - j), m = Words::NK << (4 * j);
            std::vector<double> x(m, 0.0), n(m, 0.0), p(m, 0.0);
            for (int w = 0; w < Words::N; ++w) {
                x[w >> low] += K.off[d][w];
                n[w >> low] += K.told[w];
            }
            if (j) for (int i = 0; i < m; ++i) p[i] = up[i >> 4];
            else {
                // runs and pairs apart; one read in a hundred thousand stands ahead
                double a[2] = {1, 1}, b[2] = {1e5, 1e5};
                for (int i = 0; i < m; ++i) {
                    a[i >= 4 * Words::RUN] += x[i];
                    b[i >= 4 * Words::RUN] += n[i];
                }
                for (int i = 0; i < m; ++i) p[i] = a[i >= 4 * Words::RUN] / b[i >= 4 * Words::RUN];
            }
            constexpr int NG = 24;
            double l[NG];
#pragma omp parallel for schedule(dynamic)
            for (int g = 0; g < NG; ++g) {
                const double c = 4 * std::exp2(0.75 * g);
                double t = 0;
                for (int i = 0; i < m; ++i)
                    if (n[i] > 0) t += lbeta(x[i] + c * p[i], n[i] - x[i] + c * (1 - p[i])) - lbeta(c * p[i], c * (1 - p[i]));
                l[g] = t;
            }
            const double c = 4 * std::exp2(0.75 * (std::max_element(l, l + NG) - l));
            for (int i = 0; i < m; ++i) p[i] = (x[i] + c * p[i]) / (n[i] + c);
            up.swap(p);
        }
        md.words.rate[d].assign(up.begin(), up.end());
    }
}
// The qualities at gaps. Which of several equal bases was lost or gained is not known, so that every place counts by how likely it is the one; fifty
// gaps that look like any other place stand ahead
inline void fit_sure(const Cal& K, Model& md) {
    for (int d : {0, 1}) {
        std::array<double, 94> h, g;
        double n = 0;
        for (int q = 0; q < 94; ++q) n += h[q] = K.plainq[d][q] + 1;
        for (double& x : h) x /= n;
        g = h;
        for (int round = 0; round < 50; ++round) {
            std::array<double, 94> t;
            for (int q = 0; q < 94; ++q) t[q] = 50 * h[q];
            for (auto& x : K.doubt[d]) {
                double s = 0;
                for (int i = 1; i <= x[0]; ++i) s += g[x[i]] / h[x[i]];
                for (int i = 1; i <= x[0]; ++i) t[x[i]] += g[x[i]] / h[x[i]] / s;
            }
            for (int q = 0; q < 94; ++q) g[q] = t[q] / (K.doubt[d].size() + 50.0);
        }
        for (int q = 0; q < 94; ++q) md.sure[d][q] = std::clamp(g[q] / h[q], 1.0, 1e3);
    }
}
// share of the sites that are of a rare kind, from how much likelier every one is if it is of that kind; by the EM algorithm
inline double share_of(const std::vector<float>& x, double p) {
    for (int round = 0; round < 1000; ++round) {
        double k = 0.5;
        for (float r : x) k += p * r / (p * r + 1 - p);
        const double was = p;
        p = k / (x.size() + 1.0);
        if (std::fabs(std::log(p / was)) < 1e-4) break;
    }
    return p;
}

// pass 1: base-quality calibration, non-repeat gap rate, depth, read span
// Differences at positions that do not look like a variant are errors, with two exceptions. Reads of foreign copies bring clusters of differences: a
// position counts the less the more variants are seen within 1 kb of it. And in shallow data a heterozygous site often shows its alternative once:
// for every site where 2 to n - 2 of n reads show it, there are n / (2^n - 2 n - 2) sites where one read does
inline void calib_chunk(const ChunkData& C, Cal& K, Mers& five) {
    const int W = C.we - C.wb, b0 = C.beg - C.wb, e0 = std::min(W, C.end - C.wb);
    static thread_local std::vector<std::array<uint16_t, 4>> c;
    static thread_local std::vector<uint16_t> n;
    static thread_local std::vector<double> wt;
    static thread_local std::vector<int16_t> fw, rv;
    if ((int)n.size() < W) {
        c.resize(W);
        n.resize(W);
        wt.resize(W);
    }
    for (auto& w : C.cov) {
        std::fill(c.begin() + w[0], c.begin() + w[1], std::array<uint16_t, 4>{});
        std::fill(n.begin() + w[0], n.begin() + w[1], 0);
        std::fill(wt.begin() + w[0], wt.begin() + w[1], 0.0);
    }
    C.fives(fw, rv);
    auto each = [&](const Rd& r, auto fn) {
        C.each_base(r, [&](int p, int q) {
            if (r.q[q] >= 3 && r.s[q] < 4 && !r.shadow(q)) fn(p, q);
        });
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
    // vs: positions that look like a variant; wt: weight of those that look like errors only
    std::vector<int> vs;
    C.each_covered([&](int p) {
        if (C.rb[p] > 3 || n[p] < 4) return;
        const int mx = most(p);
        if (mx <= 1 || mx < 0.12 * n[p]) wt[p] = 1;
        else vs.push_back(p);
    });
    // how many of them lie within 1 kb of p, which grows from call to call
    struct Near {
        const std::vector<int>& v;
        size_t a = 0, b = 0;
        int operator()(int p) {
            while (b < v.size() && v[b] <= p + 1000) ++b;
            while (a < b && v[a] < p - 1000) ++a;
            return (int)(b - a);
        }
    } near{vs};
    C.each_covered([&](int p) {
        if (p < b0 || p >= e0) return;
        if (wt[p] > 0) wt[p] = 1.0 / (1 + near(p));
        if (C.rb[p] > 3 || !n[p]) return;
        K.cov += n[p];
        K.covn += 1;
        K.d.place(n[p], 1);
        if (n[p] < 4) return;
        K.cov4 += 1;
        K.plain += C.tr_of[p] < 0;
        K.seen += 1 - std::exp2(-(double)n[p]);
        {
            const int k = p > 0 && p + 1 < W ? Model::mut_class(C.rb[p - 1], C.rb[p], C.rb[p + 1], 0) : -1;
            if (k >= 0) K.n3[k >> 2] += 1;
        }
        const int mx = most(p);
        if (n[p] >= 8 && mx >= 0.3 * n[p] && mx >= 4) K.snps += 1;
    });
    for (auto& r : C.rd) {
        if (r.w < 0.99) continue;
        const auto& X = r.rev ? rv : fw;
        each(r, [&](int p, int q) {
            const double w = wt[p];
            if (!(w > 0) || p < b0 || p >= e0) return;
            const int Q = r.q[q];
            K.tot[Q] += w;
            if (r.strand(q) < 2) K.one[Q] += w;
            if (r.s[q] != C.rb[p]) K.mm[Q] += w;
            const int f = X[p];
            if (f < 0) return;
            const int64_t u = (int64_t)(w * Mers::ONE + 0.5);
            five.t[(size_t)f * 94 + Q] += u;
            five.m[(size_t)f * 4 + (r.rev ? 3 - r.s[q] : r.s[q])] += u;
        });
    }
    for (Near close{vs}; int p : vs) {
        int b = 0;
        const int mx = most(p, &b), m = n[p];
        if (p < b0 || p >= e0 || mx > m - 2 || m > 40) continue;
        const double w = m / (std::exp2((double)m) - 2 * m - 2) / close(p);
        K.lone += w;
        const int64_t u = (int64_t)(0.5 * w * Mers::ONE + 0.5);
        if (fw[p] >= 0) {
            five.m[(size_t)fw[p] * 4 + b] -= u;
            five.m[(size_t)rv[p] * 4 + 3 - b] -= u;
        }
    }
    each_shown(C, [&](const Shown& x) {
        const int n = x.n[0] + x.n[1], k = std::max(x.off[0][0] + x.off[0][1], x.off[1][0] + x.off[1][1]);
        if (k >= 2 && k >= 0.85 * n) return;
        for (int z : {0, 1})
            if (const int w = Words::at(C.rb.data(), W, x.s, x.e, x.u, z); w >= 0) {
                five.told[w] += x.n[z];
                for (int d : {0, 1}) five.off[d][w] += x.off[d][z];
            }
    });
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
    auto real = [&](int at, int k) { return k >= 2 && k >= 0.15 * n[at]; };
    for (auto& r : C.rd) {
        if (r.w < 0.99) continue;
        const int L = (int)r.q.size();
        auto low = [&](int i) { return (uint8_t)std::min<int>(93, std::min(r.q[i - 1], r.q[i])); };
        for (auto& b : r.m)
            for (int i = b.q + 1; i < b.q + b.len; i += 4) {
                K.plainq[0][low(i)] += 1;
                K.plainq[1][std::min<int>(93, r.q[i])] += 1;
            }
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            const int rp = r.m[k].r + r.m[k].len, q = r.m[k].q + r.m[k].len, dl = r.m[k + 1].r - rp, il = r.m[k + 1].q - q;
            if (dl + il != 1 || rp < C.beg || rp >= C.end || q < 1 || q >= L) continue;
            const auto it = gp.find({rp, il - dl});
            if (it == gp.end() || real(rp - C.wb, it->second)) continue;
            const int c = il ? r.s[q] : C.rb[rp - C.wb];
            int a = q, e = q + il;
            while (a > 1 && r.s[a - 1] == c) --a;
            while (e + 1 < L && r.s[e] == c) ++e;
            Cal::Doubt x{};
            if (const int m = il ? e - a : e - a + 1; c < 4 && m >= 1 && m <= 4) {
                x[0] = (uint8_t)m;
                for (int i = 0; i < m && i < 4; ++i) x[1 + i] = il ? (uint8_t)std::min<int>(93, r.q[a + i]) : low(a + i);
                K.doubt[il].push_back(x);
            }
        }
    }
    for (auto& v : K.doubt) {  // a few thousand of every stretch are plenty
        const size_t st = v.size() / 4000 + 1;
        size_t m = 0;
        for (size_t i = st / 2; i < v.size(); i += st) v[m++] = v[i];
        v.resize(m);
    }
    for (auto& g : gp) {
        int p = g.first.first - C.wb;
        if (real(p, g.second)) continue;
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
            if (x[1] > 0) s += lgam(x[0] + k) - lgam(k) + k * std::log(k / (k + x[1])) + x[0] * std::log(x[1] / (k + x[1]));
        if (s > best) {
            best = s;
            bk = k;
        }
    }
    return bk;
}
// Factor of every 5-mer on the error rate, for each wrong base: errors seen there, relative to those expected if all that were seen were spread by
// the qualities alone. It is shrunk towards the factor of its substitution type, and that towards one, each by a gamma law of learned shape
inline void fit_context5(const Mers& K, Model& md) {
    md.cx5.assign(4096, 1.f);
    std::vector<double> E(1024, 0.0), o(4096, 0.0);
    double O = 0, X = 0;
    for (int f = 0; f < 1024; ++f) {
        for (int q = 3; q < 94; ++q) E[f] += K.t[(size_t)f * 94 + q] / Mers::ONE * md.eq[q] / 3;
        for (int b = 0; b < 4; ++b)
            if (b != ((f >> 4) & 3)) {
                O += o[f * 4 + b] = std::max(0.0, K.m[(size_t)f * 4 + b] / Mers::ONE);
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
        float d[8];
        for (int t = 0; t < 8; ++t) d[t] = (float)std::exp(-1 / TAU[std::min(t, NT - 1)]);
        std::vector<float> work;
        double a[8 * NK] = {}, b[8 * NK] = {};
        for (auto& r : C.rd)
            if (r.w >= 0.99 && r.nh % share == 0) {
                E.trace(C, r, t, 4);
                for (float x : t.ew) n += x;
                work.resize(16 * t.lam.size());
                loops().lens(t.lam.data(), t.ew.data(), (int)t.lam.size(), d, KAP, NK, work.data(), a, b);
            }
        for (int t = 0; t < NT; ++t)
            for (int k = 0; k < NK; ++k) {
                A[t][k] += a[t * NK + k];
                B[t][k] += b[t * NK + k];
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
    init_slip(md, gp);  // the law of changes comes first, for it knows the census of the reference now
    find_bias(loci, md, gp);
    init_slip(md, gp);
    // fixed number of partial sums: the result does not depend on the thread count
    double top = -1e300;
    int idle = 0;
    const int B = 32;
    std::vector<std::unique_ptr<EMAcc>> A(B);
    for (int it = 0; it < 60; ++it) {
#pragma omp parallel for schedule(dynamic)
        for (int b = 0; b < B; ++b) {
            if (A[b]) A[b]->clear();
            else A[b] = std::make_unique<EMAcc>();
            for (size_t i = b; i < loci.size(); i += B) {
                loci[i].yz.fill(0);
                if (loci[i].w > 1e-3) score_loc(md, gp, loci[i], 2, A[b].get(), loci[i].yz.data());
            }
        }
        for (int b = 1; b < B; ++b) A[0]->add(*A[b]);
        // shrinkage and the regression on the flanks can cost a little likelihood in single rounds
        if (it >= 2) fit_context(loci, md);
        // while the likeness of reads moves, the likelihoods of two rounds do not compare; from the thirteenth round on it stands
        m_step(*A[0], md, gp, it <= 12);
        double ll = A[0]->ll;
        if (it <= 13) top = -1e300;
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
// Log-frequencies l of a law over rows of NSTR strengths, from the number a of sites that show each. The counts are drawn, by twenty sites, towards
// their average over neighbouring rows and strengths, and that towards an even spread, by five
inline void draw_law(const std::vector<double>& a, double* l) {
    static const double wq[3] = {1, 0.5, 0.2}, wl[2] = {1, 0.3};
    const int C = (int)a.size(), L = C / NSTR;
    std::vector<double> b(C, 0.0);
    double t = 0, n = 20;
    for (double v : a) n += v;
    // 3.84: sum of the weights
    for (int i = 0; i < L; ++i)
        for (int q = 0; q < NSTR; ++q)
            for (int m = std::max(0, i - 1); m <= std::min(L - 1, i + 1); ++m)
                for (int r = std::max(0, q - 2); r <= std::min(NSTR - 1, q + 2); ++r) {
                    const double v = a[(size_t)m * NSTR + r] * wl[std::abs(m - i)] * wq[std::abs(r - q)] / 3.84;
                    b[(size_t)i * NSTR + q] += v;
                    t += v;
                }
    for (int k = 0; k < C; ++k) l[k] = std::log((a[k] + 20 * (b[k] + 5.0 / C) / (t + 5)) / n);
}
// The rates at which the reads of one strand show an artefact of that strand
inline void learn_side(std::vector<Engine::SiteL>& S, const std::vector<Rates>& W, std::array<double, NSTR>& l) {
    std::vector<double> a(NSTR, 0.0);
    for (size_t i = 0; i < S.size(); ++i)
        if (W[i][3] > 1e-3)
            for (int q = 0; q < NSTR; ++q) a[q] += W[i][3] * std::exp(S[i].row[q] + l[q] - S[i].art[0]);
    draw_law(a, l.data());
    for (auto& x : S) {
        double z = NEG;
        for (int q = 0; q < NSTR; ++q) z = lse(z, x.row[q] + l[q]);
        x.art[0] = z;
    }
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
            // Reach and strength of the damage at read ends, and the rates of artefacts of one strand
            {
                size_t C = 0;
                for (auto& x : S) C = std::max(C, x.cell.size());
                std::vector<double> a(C, 0.0);
                if (md.lend.size() != C) md.lend.assign(C, -std::log((double)std::max<size_t>(1, C)));
                for (size_t i = 0; i < (size_t)N; ++i)
                    if (W[i][4] > 1e-3 && S[i].cell.size() == C)
                        for (size_t k = 0; k < C; ++k) a[k] += W[i][4] * std::exp(S[i].cell[k] + md.lend[k] - S[i].art[1]);
                draw_law(a, md.lend.data());
                for (auto& x : S)
                    if (x.cell.size() == C && C) {
                        double z = NEG;
                        for (size_t k = 0; k < C; ++k) z = lse(z, x.cell[k] + md.lend[k]);
                        x.art[1] = z;
                    }
            }
            learn_side(S, W, md.side);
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
inline void fit_gaps(std::vector<Engine::SiteL>& S, double n, double seen, Model& md) {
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
        learn_side(S, W, md.gside);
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
    // unbiased covered bases of a tile (excluding stray off-target reads), used for depth medians so shallow 1-copy tiles are not downweighted by both(d)
    double cov_seen(const Tile& t) const { return t.d.cov - (1 - shown) * t.d.cov_below(shallow()); }
    static Depth all(const std::vector<Tile>& T) {
        Depth D;
        for (auto& t : T) D.add(t.d);
        return D;
    }
    // depth of the median tile
    double typical(const std::vector<Tile>& T, const Even& by) const {
        Weighted v;
        for (auto& t : T)
            if (t.d.seen > 0) v.push_back({by.mean(t.d), cov_seen(t)});
        return weighted_median(v);
    }
    static double lnb(double h, double mu, double k) {
        return lgam(h + k) - lgam(k) - lgam(h + 1) + k * std::log(k / (k + mu)) + h * std::log(mu / (k + mu));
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

// Everything that is learned from a file before its variants are called. pad: context on both sides of a chunk, one typical read; cdep, local: typical
// depth of every contig with calls, and the law of foreign copies there
// Contig-level copy number plus any 200-kb stretches of a single-copy contig called diploid (e.g., male chrX PAR1/PAR2).
struct PloidyMap {
    std::vector<Frame> frames;
    std::unordered_map<std::string, int> contig;
    std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> diploid_stretches;
    bool genome_haploid = false;
    void clear() { frames.clear(); contig.clear(); diploid_stretches.clear(); genome_haploid = false; }
    bool empty() const { return contig.empty() && diploid_stretches.empty(); }
};

struct Learned {
    Model md;
    GPrior gp;
    Ancestry age;
    Foreign origin;
    CopyNumber CN;
    int pad = 1000;
    size_t stretches = 0;
    std::map<int, double> cdep;
    std::map<int, Foreign> local;
    // Merged, sorted [beg, end) intervals on single-copy contigs called diploid (data-driven 1-kb boundaries).
    std::map<int, std::vector<std::pair<int64_t, int64_t>>> diploid_ivs;
};
static constexpr int CH = 200000;  // length of a chunk
// What is learned is learned from some of the chunks: a draw without replacement, with chances in proportion to their lengths, whose random
// numbers are the multiples of the golden ratio, so that every part of the draw is spread evenly over the genome. Which chunks these are depends
// on the genome alone, not on the file, for the same reads must give the same calls in every format. They are drawn in rounds, each as large as
// all before it, until they hold enough
struct CoordinateName {
    struct Token {
        bool letter;
        std::string_view text;
        bool operator<(const Token& other) const {
            return std::tuple(letter, text.size(), text) <
                   std::tuple(other.letter, other.text.size(), other.text);
        }
    };
    std::string_view name;
    std::vector<Token> word;
    explicit CoordinateName(std::string_view s) : name(s) {
        auto decimal = [](char x) { return '0' <= x && x <= '9'; };
        for (size_t i = 0; i < s.size();) {
            if (!decimal(s[i])) { word.push_back({true, s.substr(i++, 1)}); continue; }
            size_t j = i;
            while (i < s.size() && decimal(s[i])) ++i;
            while (j + 1 < i && s[j] == '0') ++j;
            word.push_back({false, s.substr(j, i - j)});
        }
    }
    bool operator<(const CoordinateName& other) const {
        if (word.size() != other.word.size()) return word.size() < other.word.size();
        if (word < other.word) return true;
        if (other.word < word) return false;
        return name < other.name;
    }
};

struct Lot {
    std::vector<Job> v;
    double have = 0;
    size_t n = 0, want = 0;  // have: what the n chunks drawn so far hold
    explicit Lot(const std::vector<Job>& a = {}, size_t first = 0) : want(first) {
        std::vector<std::pair<double, size_t>> o;
        for (size_t i = 0; i < a.size(); ++i) {
            const double g = (i + 0.5) * 0.6180339887498949;
            o.push_back({-std::log(g - std::floor(g)) / (a[i].e - a[i].b), i});
        }
        std::sort(o.begin(), o.end());
        for (auto& x : o) v.push_back(a[x.second]);
    }
    std::vector<Job> draw() {
        const size_t k = std::min(want, v.size() - n);
        n += k;
        want = 0;
        return {v.begin() + (n - k), v.begin() + n};
    }
    void next(double enough) { want = have >= enough ? 0 : std::min(n, (size_t)std::ceil((enough - have) / std::max(have / n, 1.0))); }
};
inline Frame chart(Files& f, int tid, int length) {
    const char* name = f.hdr->target_name[tid];
    std::vector<Job> folded;
    const int half = length / 2 + length % 2;
    for (int b = 0; b < half; b += CH) folded.push_back({tid, b, std::min(b + CH, half)});
    Lot draw(folded);
    for (const auto& tile : draw.v) {
        auto left = Frame::direction(f.fai, name, length, f.fp, f.idx, tid, tile.b, tile.e, false);
        auto right = Frame::direction(f.fai, name, length, f.fp, f.idx, tid, tile.b, tile.e, true);
        if (auto turn = left + right) return {length, turn < 0};
    }
    return Frame::neutral(f.fai, name, length, f.fp, f.idx, tid);
}

// the laws of the reads, the variants and the artefacts, from some of the chunks
inline void learn(Source& S, const std::vector<Job>& all, Learned& know) {
    auto in_order = [&](const Job& a, const Job& b) { return a.tid != b.tid ? S.rank[a.tid] < S.rank[b.tid] : a.b < b.b; };
    Model& md = know.md;
    GPrior& gp = know.gp;
    Ancestry& age = know.age;
    Foreign& origin = know.origin;
    CopyNumber& CN = know.CN;
    for (int q = 0; q < 94; ++q) md.eq[q] = std::clamp(std::pow(10.0, -0.1 * q), 1e-5, 0.75);
    // everything below is learned from chunks that hold 12 million positions which four reads or more cover, or all that the file has
    Cal K;
    Mers five;
    std::vector<Job> cj;
    std::vector<double> cvn;
    std::vector<std::array<double, 32>> n3c;
    {
        std::vector<size_t> o;
        std::vector<Job> c;
        std::vector<double> cv;
        std::vector<std::array<double, 32>> c3;
        Lot lot(all, 60);
        while (lot.want) {
            const auto more = lot.draw();
            if (more.empty()) break;
            std::vector<Cal> kk(more.size());
            std::vector<std::unique_ptr<Mers>> part;
            auto mine = [&](Engine& E) {
#pragma omp critical(hap_part)
                {
                    part.push_back(std::make_unique<Mers>());
                    E.mers = part.back().get();
                }
            };
            each_chunk(S, more, 1000, md, GPrior(), mine, [&](int i, ChunkData& C, Engine& E) { calib_chunk(C, kk[i], *E.mers); });
            for (auto& p : part) five.add(*p);
            for (size_t i = 0; i < kk.size(); ++i)
                if (kk[i].covn > 0) {
                    K.add(kk[i]);
                    o.push_back(c.size());
                    c.push_back(more[i]);
                    cv.push_back(kk[i].cov4);
                    c3.push_back(kk[i].n3);
                    lot.have += kk[i].cov4;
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
    fit_context5(five, md);
    fit_words(five, md);
    fit_sure(K, md);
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
    age.sight(start[0], start[1]);
    const int pad = know.pad = std::max(1000, (int)md.span);
    init_slip(md, gp);
    md.laws = md.words.known();
    std::vector<TLoc> loci;
    std::vector<Engine::SiteL> SL, GL;
    std::vector<Call> cc;
    std::vector<int> cof, gof;
    std::vector<CopyNumber::Tile> tiles;
    std::vector<Ancestry::Track> tk(cj.size());
    std::vector<std::array<double, NTURN>> tu(cj.size(), std::array<double, NTURN>{});
    std::vector<std::vector<float>> turns(cj.size()), late(cj.size());
    std::vector<char> crowded(cj.size(), 0);  // most calls of a stretch belong to foreign copies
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
                for (size_t j = 0; j < E.ph.P.size(); ++j)
                    if (const int p = E.ph.P[j]; E.ph.bk[j] >= 0 && p >= C.beg && p < C.end) {
                        const auto cover = C.covering(p, p + 1);
                        double x = NEG;
                        turns[i].push_back((float)std::clamp(E.turns(C, cover, p, p + 1), 1e-30, 1e30));
                        E.snp_site(C, cover, p, 2, false, nullptr, nullptr, &x);
                        if (x > NEG) late[i].push_back((float)std::exp(std::clamp(x, -60.0, 60.0)));
                    }
                cl[i] = std::move(E.calls);
            });
        auto all = [](const std::vector<std::vector<float>>& v) {
            std::vector<float> x;
            for (auto& y : v) x.insert(x.end(), y.begin(), y.end());
            return x;
        };
        md.amiss = share_of(all(turns), 0.02);  // the phase of the reads does not hold (see Phaser::lost)
        md.late = share_of(all(late), 1e-3);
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
    double covn = K.cov4;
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
            for (auto& j : cj) v.push_back(S.rank[j.tid]);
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
            crowded[i] = s > 0.5;
            f[i] = std::pow(typ / (typ + s), 2.0);
            covn += f[i] * cvn[i];
            for (int k = 0; k < 32; ++k) n3[k] += f[i] * n3c[i][k];
        }
        for (size_t i = 0; i < SL.size(); ++i) SL[i].w *= SL[i].few ? 0 : f[cof[i]];
        for (size_t i = 0; i < GL.size(); ++i) GL[i].w = GL[i].few ? 0 : f[gof[i]];
        for (auto& L : loci) L.w *= f[L.chunk];
    }
    md.depth = origin.dcal = origin.D0;  // from here on, depths are told relative to that of a typical variant
    const double seen = K.seen / std::max(K.cov4, 1.0);
    fit_rates(SL, covn, seen, n3, md);
    fit_gaps(GL, covn * K.plain / std::max(K.cov4, 1.0), seen, md);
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
    md.laws += md.words.known();
    // The rate of insertions and deletions outside repeats above rests on what single reads show at one place. The caller itself knows more, by the
    // phase of the reads and what they show beside it. Where the machine errs a lot, it finds that most of these changes are none, and the fewer the
    // rarer they are: twenty usual stretches are called with the rate that the last round has found, until it stands
    {
        std::vector<Job> usual, some;
        for (size_t i = 0; i < cj.size(); ++i)
            if (!crowded[i]) usual.push_back(cj[i]);
        if (usual.empty()) usual = cj;
        const size_t st = std::max<size_t>(1, usual.size() / 20);
        for (size_t i = st / 2; i < usual.size(); i += st) some.push_back(usual[i]);
        for (int round = 0; round < 4; ++round) {
            std::vector<std::vector<std::array<double, 2>>> found(some.size());  // odds and weight of every change
            std::vector<double> n(some.size(), 0.0);                             // places
            each_chunk(
                S, some, pad, md, gp, [&](Engine& E) { E.age = &age; },
                [&](int i, ChunkData& C, Engine& E) {
                    E.judge = [&](std::vector<Call>& v) {
                        if (!v.empty()) score_origin(v.data(), v.size(), origin, (int)md.span);
                    };
                    E.calls.clear();
                    E.run(C, CN.haploid ? 1 : 2);
                    std::stable_sort(E.calls.begin(), E.calls.end(), [](const Call& a, const Call& b) { return a.pos < b.pos; });
                    E.judge(E.calls);
                    for (auto& c : E.calls)
                        for (auto& e : Engine::changes_in(c))
                            if (!e.snp() && (!e.rl || e.alt.empty()) && e.pos >= C.beg && e.pos < C.end && C.tract_of(e) < 0)
                                found[i].push_back({std::pow(10.0, 0.1 * std::min<double>(c.qual, 300)) - 1, 1 - sigm(c.origin)});
                    for (int p = C.beg - C.wb; p < std::min(C.end, C.we) - C.wb; ++p) n[i] += E.pl[p].n >= 4 && C.tr_of[p] < 0;
                });
            // the odds of a change go with the rate
            const double was = md.pi_indel, m = std::accumulate(n.begin(), n.end(), 1 / 1.2e-4);
            for (double last = 0; std::fabs(std::log(md.pi_indel / std::max(last, 1e-12))) > 1e-3;) {
                last = md.pi_indel;
                double k = 1;
                for (auto& v : found)
                    for (auto& x : v) k += x[1] * x[0] * last / (was + x[0] * last);
                md.pi_indel = k / m;
            }
            if (std::fabs(std::log(md.pi_indel / was)) < 0.1) break;
        }
    }
    know.stretches = cj.size();
}
// The substitutions and the short insertions and deletions of a stretch as they look in two copies, for its copy number; differences of the home copy
// only: a foreign copy piled onto a single-copy stretch must not look like a second haplotype
inline CopyNumber::Tile look(Engine& E, ChunkData& C, std::vector<Call>& v) {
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
}
inline void home(CopyNumber::Tile& h, std::vector<Call>& v, const Foreign& F, int span) {
    score_origin(v.data(), v.size(), F, span);
    for (auto& c : v)
        if (c.origin < 0) h.add(c, 1);
    v.clear();
}
// copy number of each requested contig, from evenly spaced covered tiles
inline void copies(Source& S, const std::vector<Job>& all, const std::vector<Job>& jobs, Learned& know) {
    Model& md = know.md;
    const GPrior& gp = know.gp;
    const CopyNumber& CN = know.CN;
    const Foreign& origin = know.origin;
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
            for (const Job& j : con[t].lot.draw()) {
                tl.push_back(j);
                of.push_back(t);
            }
        if (tl.empty()) break;
        std::vector<CopyNumber::Tile> h(tl.size());
        std::vector<std::vector<Call>> sv(tl.size());
        each_chunk(S, tl, 1000, md, gp, [](Engine& E) { E.phasing = false; }, [&](int i, ChunkData& C, Engine& E) { h[i] = look(E, C, sv[i]); });
        for (size_t i = 0; i < tl.size(); ++i)
            if (h[i].d.seen > 0) {
                Con& c = con[of[i]];
                c.t.push_back(tl[i]);
                c.h.push_back(h[i]);
                c.cv.push_back(std::move(sv[i]));
                c.lot.have += CN.seen(h[i]);
            }
        for (int t : tids) con[t].lot.next(5.0 * CH);
    }
    for (int t : tids) {
        Con& c = con[t];
        const double d = CN.typical(c.h, CN.places);
        Foreign f = origin;
        f.D0 *= CN.own(c.h);
        for (size_t i = 0; i < c.h.size(); ++i) home(c.h[i], c.cv[i], f, (int)md.span);
        if (CN.single(c.h)) md.ploidy[t] = 1;
        know.cdep[t] = d;
        know.local[t] = f;
    }
    // Pre-compute per-stretch copy number on single-copy contigs (e.g., male chrX PAR1/PAR2)
    // and refine every 2<->1 boundary to 1-kb data-driven change-point precision using the
    // exact same CopyNumber depth + heterozygosity likelihood (zero new constants).
    know.diploid_ivs.clear();
    std::vector<Job> sc_jobs;
    if (!CN.haploid && !md.ploidy.empty()) {
        // Evaluate canonical whole-genome `all` chunks overlapping `jobs` plus +-1 adjacent
        // `all` chunks on each single-copy contig so 1-kb boundary refinement is invariant to `-r` slicing.
        std::vector<char> take(all.size(), 0);
        for (size_t ai = 0; ai < all.size(); ++ai) {
            const Job& aj = all[ai];
            if (!md.ploidy.count(aj.tid)) continue;
            for (const Job& rj : jobs) {
                if (rj.tid == aj.tid && aj.e > rj.b && aj.b < rj.e) {
                    take[ai] = 1;
                    if (ai > 0 && all[ai - 1].tid == aj.tid) take[ai - 1] = 1;
                    if (ai + 1 < all.size() && all[ai + 1].tid == aj.tid) take[ai + 1] = 1;
                    break;
                }
            }
        }
        for (size_t ai = 0; ai < all.size(); ++ai)
            if (take[ai]) sc_jobs.push_back(all[ai]);
    }
    if (!sc_jobs.empty()) {
        static constexpr int CN_BIN = 1000;
        struct CnBin {
            float dp_sum = 0, dp_n = 0, hets = 0;
        };
        std::vector<int> sc_cn(sc_jobs.size(), 1);
        std::vector<std::vector<CnBin>> sc_bins(sc_jobs.size());
        each_chunk(
            S, sc_jobs, 1000, md, gp, [](Engine& E) { E.phasing = false; },
            [&](int i, ChunkData& C, Engine& E) {
                const int t = sc_jobs[i].tid;
                Foreign law = know.local.at(t), two = law;
                two.D0 *= 2;
                std::vector<Call> v;
                auto h1 = look(E, C, v), h2 = h1;
                auto w = v;
                home(h1, v, law, (int)md.span);
                score_origin(w.data(), w.size(), two, (int)md.span);
                const int nb = std::max(1, (C.end - C.beg + CN_BIN - 1) / CN_BIN);
                auto& bins = sc_bins[i];
                bins.assign(nb, CnBin{});
                for (auto& c : w) {
                    if (c.origin < 0) {
                        h2.add(c, 1);
                        if (!c.g0 && std::min(c.ft.wa, c.ft.wr) > 1.5 && c.pos >= C.beg && c.pos < C.end)
                            bins[(c.pos - C.beg) / CN_BIN].hets += 1.0f;
                    }
                }
                sc_cn[i] = CN.twice(h1, h2, know.cdep.at(t), md.span) ? 2 : 1;
                // Record 20-bp subsampled read depth per 1-kb bin (same sweep as Engine::core_depth)
                std::vector<double> d;
                size_t ri = 0;
                for (auto& cv : C.cov) {
                    d.assign(cv[1] - cv[0] + 1, 0.0);
                    for (; ri < C.rd.size() && std::max(0, C.rd[ri].pos - C.wb) < cv[1]; ++ri) {
                        d[std::max(0, C.rd[ri].pos - C.wb) - cv[0]] += C.rd[ri].w;
                        d[std::min(C.we, C.rd[ri].end) - C.wb - cv[0]] -= C.rd[ri].w;
                    }
                    double x = 0;
                    for (int p = cv[0]; p < cv[1]; ++p) {
                        x += d[p - cv[0]];
                        const int k = p + C.wb;
                        if (k >= C.beg && k < C.end && (k - C.beg) % 20 == 0 && x > 1) {
                            auto& bn = bins[(k - C.beg) / CN_BIN];
                            bn.dp_sum += (float)x;
                            bn.dp_n += 1.0f;
                        }
                    }
                }
            });

        // Build per-contig diploid intervals, refining every 2<->1 transition across the adjacent chunk pair.
        auto bin_llr = [&](const CnBin& b, double d1) -> double {
            if (b.dp_n <= 0 || d1 <= 0) return 0.0;
            const double dm = b.dp_sum / b.dp_n;
            const double cov_bp = b.dp_n * 20.0;
            const double frac = std::min(1.0, cov_bp / (double)CN_BIN);
            const double s = std::sqrt(CN.sdep * CN.sdep + md.span / std::max(1.0, d1 * cov_bp));
            const double z1 = std::log(std::max(dm, 0.25) / d1) / s;
            const double z2 = std::log(std::max(dm, 0.25) / (2.0 * d1)) / s;
            const double ll_dep = 0.5 * (z1 * z1 - z2 * z2) * frac;
            const double l2 = std::max(CN.htyp * cov_bp * Engine::both(dm), 1e-6);
            const double l1 = 0.08 * l2;
            const double ll_het = (b.hets * std::log(l2 / l1) - (l2 - l1));
            return ll_dep + ll_het;
        };

        for (size_t a = 0; a < sc_jobs.size(); ) {
            const int t = sc_jobs[a].tid;
            size_t z = a + 1;
            while (z < sc_jobs.size() && sc_jobs[z].tid == t) ++z;
            const double d1 = know.cdep.at(t);
            // Collect maximal runs of sc_cn == 2 on contig t, then refine each interior edge against its neighboring chunk.
            std::vector<std::pair<int64_t, int64_t>> raw_runs;
            for (size_t k = a; k < z; ) {
                if (sc_cn[k] != 2) { ++k; continue; }
                size_t r = k + 1;
                while (r < z && sc_cn[r] == 2 && sc_jobs[r].b == sc_jobs[r - 1].e) ++r;
                int64_t iv_b = sc_jobs[k].b;
                int64_t iv_e = sc_jobs[r - 1].e;
                // Refine left boundary if preceded by a contiguous haploid chunk (1 -> 2 transition)
                if (k > a && sc_jobs[k - 1].e == sc_jobs[k].b) {
                    const int64_t w_beg = sc_jobs[k - 1].b;
                    std::vector<double> delta;
                    for (const auto& bn : sc_bins[k - 1]) delta.push_back(bin_llr(bn, d1));
                    for (const auto& bn : sc_bins[k]) delta.push_back(bin_llr(bn, d1));
                    double suf = 0.0, best = 0.0;
                    size_t best_s = delta.size();
                    for (size_t j = delta.size(); j-- > 0; ) {
                        suf += delta[j];
                        if (suf > best) { best = suf; best_s = j; }
                    }
                    iv_b = std::min<int64_t>(sc_jobs[k].e, w_beg + (int64_t)best_s * CN_BIN);
                }
                // Refine right boundary if followed by a contiguous haploid chunk (2 -> 1 transition)
                if (r < z && sc_jobs[r - 1].e == sc_jobs[r].b) {
                    const int64_t w_beg = sc_jobs[r - 1].b;
                    std::vector<double> delta;
                    for (const auto& bn : sc_bins[r - 1]) delta.push_back(bin_llr(bn, d1));
                    for (const auto& bn : sc_bins[r]) delta.push_back(bin_llr(bn, d1));
                    double pref = 0.0, best = 0.0;
                    size_t best_s = 0;
                    for (size_t j = 0; j < delta.size(); ++j) {
                        pref += delta[j];
                        if (pref > best) { best = pref; best_s = j + 1; }
                    }
                    iv_e = std::max(iv_b, std::min<int64_t>(sc_jobs[r].e, w_beg + (int64_t)best_s * CN_BIN));
                }
                if (iv_e > iv_b) {
                    if (!raw_runs.empty() && iv_b <= raw_runs.back().second)
                        raw_runs.back().second = std::max(raw_runs.back().second, iv_e);
                    else
                        raw_runs.emplace_back(iv_b, iv_e);
                }
                k = r;
            }
            if (!raw_runs.empty()) know.diploid_ivs[t] = std::move(raw_runs);
            a = z;
        }
    }
}
// calls the variants of a batch of chunks using pre-computed data-driven copy-number intervals
inline std::vector<std::vector<Call>> call(Source& S, const std::vector<Job>& jobs, const Learned& know) {
    const Model& md = know.md;
    const CopyNumber& CN = know.CN;
    std::vector<std::vector<Call>> res(jobs.size());
    each_chunk(
        S, jobs, know.pad, md, know.gp, [&](Engine& E) { E.age = &know.age; },
        [&](int i, ChunkData& C, Engine& E) {
            const int t = jobs[i].tid;
            // Partition [C.beg, C.end) into sub-intervals of uniform copy number (1 single span except on rare boundary chunks).
            std::vector<std::tuple<int, int, int>> spans;
            if (!md.ploidy.count(t)) {
                spans.emplace_back(C.beg, C.end, 2);
            } else {
                auto it = know.diploid_ivs.find(t);
                int cur = C.beg;
                if (it != know.diploid_ivs.end()) {
                    for (const auto& [db, de] : it->second) {
                        if (de <= cur) continue;
                        if (db >= C.end) break;
                        const int ob = (int)std::max<int64_t>(cur, db);
                        const int oe = (int)std::min<int64_t>(C.end, de);
                        if (ob > cur) spans.emplace_back(cur, ob, 1);
                        if (oe > ob) spans.emplace_back(ob, oe, 2);
                        cur = oe;
                    }
                }
                if (cur < C.end) spans.emplace_back(cur, C.end, 1);
            }
            auto call_span = [&](int sb, int se, int cn) {
                const int b0 = C.beg, e0 = C.end;
                C.beg = sb;
                C.end = se;
                Foreign law = know.local.at(t);
                if (md.ploidy.count(t) && cn == 2) law.D0 *= 2;
                E.judge = [&](std::vector<Call>& v) {
                    if (!v.empty()) score_origin(v.data(), v.size(), law, (int)md.span);
                };
                auto calls_of = [&] {
                    E.calls.clear();
                    E.run(C, cn);
                    std::vector<Call> v;
                    v.swap(E.calls);
                    std::stable_sort(v.begin(), v.end(), [](const Call& a, const Call& b) { return a.pos < b.pos; });
                    E.judge(v);
                    return v;
                };
                auto v = calls_of();
                for (auto& x : shared_places(C, know.cdep.at(t), CN.sdep, cn))
                    if (x.one > 0.5 && x.a < C.end && x.b > C.beg) {
                        const int sb0 = C.beg, se0 = C.end;
                        C.beg = std::max(sb0, x.a);
                        C.end = std::min(se0, x.b);
                        std::vector<std::pair<int, std::pair<float, uint8_t>>> was;
                        for (int k = 0; k < (int)C.rd.size(); ++k)
                            if (Rd& r = C.rd[k]; r.places && r.pos >= x.a && r.pos < x.b) {
                                was.push_back({k, {r.w, r.mapq}});
                                r.w = 1 - 1e-6f;
                                r.mapq = 60;
                            }
                        auto w = calls_of();
                        auto sure = [](double q) { return 1 - std::pow(10.0, -0.1 * q); };
                        auto phred1 = [](double p) { return std::min(990.0, -10 * std::log10(std::max(1 - p, 1e-99))); };
                        for (auto& c : w) {
                            double q = 0, g = 0;
                            for (auto& o : v)
                                if (o.pos == c.pos && o.ref == c.ref && o.alt == c.alt) {
                                    q = sure(o.qual);
                                    g = o.g0 == c.g0 && o.g1 == c.g1 ? sure(o.gq) : 0;
                                }
                            c.qual = phred1(x.one * sure(c.qual) + (1 - x.one) * q);
                            c.gq = phred1(x.one * sure(c.gq) + (1 - x.one) * g);
                            if (!c.pl.empty()) c.pl[0] = std::min(c.pl[0], (int)std::lround(c.qual));
                        }
                        v.erase(std::remove_if(v.begin(), v.end(), [&](const Call& c) { return c.pos >= C.beg && c.pos < C.end; }), v.end());
                        for (auto& c : w)
                            if (c.pos >= C.beg && c.pos < C.end) v.push_back(std::move(c));
                        std::stable_sort(v.begin(), v.end(), [](const Call& a, const Call& b) { return a.pos < b.pos; });
                        for (auto& y : was) {
                            C.rd[y.first].w = y.second.first;
                            C.rd[y.first].mapq = y.second.second;
                        }
                        C.beg = sb0;
                        C.end = se0;
                    }
                C.beg = b0;
                C.end = e0;
                return v;
            };
            std::vector<Call> v;
            for (const auto& [sb, se, cn] : spans) {
                auto part = call_span(sb, se, cn);
                if (v.empty()) v = std::move(part);
                else {
                    v.insert(v.end(), std::make_move_iterator(part.begin()), std::make_move_iterator(part.end()));
                    std::stable_sort(v.begin(), v.end(), [](const Call& a, const Call& b) { return a.pos < b.pos; });
                }
            }
            res[i] = std::move(v);
        },
        true);
    return res;
}
// calls every variant of the requested region; contigs: names and lengths of all contigs that the reads' file and the reference share; out_ploidy:
// copies of each contig, where the data tell
inline void collect_germline(const Options& O, std::vector<Call>& out, std::vector<std::pair<std::string, int64_t>>& contigs,
                             PloidyMap* out_ploidy = nullptr,
                             const std::function<void(int)>& consume = {},
                             bool ploidy_only = false, bool physical = false) {
#ifdef _OPENMP
    omp_set_num_threads(std::max(1, O.threads));
#endif
    const double T0 = seconds();
    Files F;
    F.open(O.bam, O.ref);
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
    // filled: chunks that may hold reads, as far as the index tells; that of a CRAM file holds no counts
    std::vector<Job> all, jobs;
    std::vector<Frame> frames(F.hdr->n_targets);
    auto source = std::make_shared<const Frame::Source>(Frame::Source{O.bam, O.ref});
    std::vector<int> order(frames.size()), rank(order.size());
    std::iota(order.begin(), order.end(), 0);
    std::vector<CoordinateName> keys;
    keys.reserve(order.size());
    for (int t : order) keys.emplace_back(F.hdr->target_name[t]);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return keys[a] < keys[b]; });
    for (size_t i = 0; i < order.size(); ++i) rank[order[i]] = int(i);
    size_t filled = 0;
    {
        const bool cram = F.fp->format.format == ::cram;
        for (int t = 0; t < F.hdr->n_targets; ++t) {
            uint64_t mp = 0, um = 0;
            const bool none = !cram && hts_idx_get_stat(F.idx, t, &mp, &um) == 0 && mp == 0;
            const int L = F.length(t);
            if (!none && L) frames[t] = chart(F, t, L);
            else frames[t].length = L;
            frames[t].source = source;
            const Frame frame = frames[t];
            for (int b = 0; b < L; b += CH) {
                const Job j{t, b, std::min(L, b + CH)};
                all.push_back(j);
                bool any = cram;
                if (!cram && !none)
                    if (hts_itr_t* it = sam_itr_queryi(F.idx, t, frame.start(j.b, j.e), frame.stop(j.b, j.e))) {
                        any = it->n_off > 0;
                        hts_itr_destroy(it);
                    }
                filled += any;
                if (any && (rt < 0 || t == rt)) jobs.push_back(j);
            }
        }
    }
    if (out_ploidy) out_ploidy->frames = frames;
    if (jobs.empty()) return;
    std::sort(all.begin(), all.end(), [&](const Job& a, const Job& b) {
        return a.tid != b.tid ? rank[a.tid] < rank[b.tid] : a.b < b.b;
    });
    Source S{O, frames, rank, filled <= (size_t)std::max(1, O.threads), {}};
    const auto own = std::make_unique<Learned>();  // some megabytes, too much for the stack
    Learned& know = *own;
    learn(S, all, know);
    copies(S, all, jobs, know);
    if (out_ploidy) {
        if (know.CN.haploid || know.CN.htyp > 0 || !know.md.ploidy.empty())
            for (auto& x : know.local)
                out_ploidy->contig[F.hdr->target_name[x.first]] = know.md.ploidy.count(x.first) ? 1 : 2;
        out_ploidy->genome_haploid = know.CN.haploid;
        if (!know.CN.haploid) {
            for (const auto& [tid_k, ivs] : know.diploid_ivs)
                if (!ivs.empty()) out_ploidy->diploid_stretches[F.hdr->target_name[tid_k]] = ivs;
        }
    }
    if (O.verbose)
        fprintf(stderr,
                "chiasm: learned from %zu stretches of this file in %.0f s: depth %.1f, read span %.0f, %.2e substitutions and %.2e indels per base, "
                "%s genome\n",
                know.stretches, seconds() - T0, know.md.depth, know.md.span, know.md.pi_snp, know.md.pi_indel, know.CN.haploid ? "single-copy" : "diploid");
    if (ploidy_only) return;
    if (rt >= 0) {
        const auto axis = frames.at(rt);
        const int hi = axis.tail(F.fai, F.hdr->target_name[rt], re);
        const int lo = std::max(0, rb - 1);
        const int b = axis.start(lo, hi), e = axis.stop(lo, hi);
        std::erase_if(jobs, [&](const Job& j) { return j.e < b - know.pad || j.b > int64_t(e) + know.pad; });
    }
    OutputFrame output;
    // Batched whole-contig calling: bounds intermediate call memory by one complete contig while packing sparse contigs together.
    size_t capacity = std::max(1, O.threads);
    for (const auto& [name, len] : contigs)
        capacity = std::max(capacity, static_cast<size_t>(1 + (len - 1) / CH));
    for (size_t first = 0, end = 0; first < jobs.size(); first = end) {
        end = first + std::min(capacity, jobs.size() - first);
        while (end < jobs.size() && end > first && jobs[end - 1].tid == jobs[end].tid) --end;
        if (end == first) throw std::logic_error("contig exceeds its grid");
        const std::vector<Job> batch(jobs.begin() + first, jobs.begin() + end);
        auto res = call(S, batch, know);
        size_t n = 0;
        for (const auto& v : res) n += v.size();
        if (consume) out.reserve(n);
        for (auto& v : res)
            for (auto& c : v) {
                if (!physical) output.restore(c, frames.at(c.tid), F.fai, F.hdr->target_name[c.tid]);
                if (physical || rt < 0 || (c.pos >= rb && c.pos < re)) out.push_back(std::move(c));
            }
        if (!physical) std::stable_sort(out.begin(), out.end(), [](const Call& a, const Call& b) {
            return std::tie(a.tid, a.pos, a.ref, a.alt) < std::tie(b.tid, b.pos, b.ref, b.alt);
        });
        if (consume) {
            decltype(res)().swap(res);
            consume(batch.back().tid);
            out.clear();
        }
        if (!physical && source && source->endpoints) source->endpoints->evict(batch.back().tid);
    }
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
