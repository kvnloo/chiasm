#pragma once
#include "hapage.hpp"
#include "hapcall.hpp"
#include "hapsimd.hpp"
namespace hap {

struct ChunkData {
    // len: length of the contig; [beg, end): the part to call; [wb, we): the part that is loaded
    int tid, len = 0;
    std::string chrom;
    int beg, end, wb, we;
    std::string ref;
    std::vector<uint8_t> rb;
    Store store;
    std::vector<Rd> rd;
    std::vector<Tract> tr;
    std::vector<int> tr_of;   // tr_of[pos] = index of the longest tract covering pos or -1
    std::vector<int> maxend;  // running maximum of read ends (reads sorted by start)
    int nfrag = 0;
    int laid = 0;  // see Model::laws
    // the parts of the window within 1 kb of a read: where a file covers little of the genome, work goes with its reads, not with the length of the
    // chunk
    std::vector<std::array<int, 2>> on;
    std::vector<std::array<int, 2>> cov;  // the parts that reads cover
    template <class F>
    void each_covered(F f) const {
        for (auto& w : cov)
            for (int p = w[0]; p < w[1]; ++p) f(p);
    }
    // offset in the window, and index in the read, of every aligned base
    template <class F>
    void each_base(const Rd& r, F f) const {
        for (auto& b : r.m)
            for (int x = std::max({0, wb - b.r, r.qb - b.q}), y = std::min({b.len, we - b.r, r.qe - b.q}), d = b.r - wb; x < y; ++x)
                f(d + x, b.q + x);
    }
    // the five bases around every covered place as a number, on either strand; -1 where one of them is unknown
    void fives(std::vector<int16_t>& fw, std::vector<int16_t>& rv) const {
        const int W = we - wb;
        if ((int)fw.size() < W) {
            fw.assign(W, -1);
            rv.assign(W, -1);
        }
        for (auto& w : cov) {
            int f = 0, g = 0, n = 0;
            for (int p = std::max(0, w[0] - 2); p < w[1] + 2; ++p) {
                const int b = p < W ? rb[p] : 4;
                if (b > 3) n = 0;
                else {
                    f = (f * 4 + b) & 1023;
                    g = g >> 2 | (3 - b) << 8;
                    ++n;
                }
                if (p - 2 >= w[0]) {
                    fw[p - 2] = (int16_t)(n >= 5 ? f : -1);
                    rv[p - 2] = (int16_t)(n >= 5 ? g : -1);
                }
            }
        }
    }
    std::vector<int> tmaxe;  // running maximum of tract ends
    // every tract that touches the closed interval [a, b] of chunk offsets
    template <class Fn>
    void tracts_at(int a, int b, Fn fn) const {
        int hi = std::upper_bound(tr.begin(), tr.end(), b, [](int x, const Tract& t) { return x < t.s; }) - tr.begin();
        for (int i = hi - 1; i >= 0 && tmaxe[i] >= a; --i)
            if (tr[i].e >= a) fn(i);
    }
    // tract whose unit the indel at offset p repeats (whole units only), or -1; ties go to the longer tract, then the shorter unit
    int tract_of(const Ev& e) const {
        int p = e.pos - wb, len = e.rl ? e.rl : (int)e.alt.size(), best = -1;
        if (e.rl && !e.alt.empty()) return -1;
        tracts_at(p, p, [&](int i) {
            const Tract& T = tr[i];
            if (len % T.u) return;
            bool pure = true;
            if (!e.rl) {
                for (int k = 0; k < len && pure; ++k) pure = b2i(e.alt[k]) == rb[T.s + (p - T.s + k) % T.u];
            } else pure = p >= T.s && p + len <= T.e;
            if (!pure) return;
            if (best < 0 || T.e - T.s > tr[best].e - tr[best].s || (T.e - T.s == tr[best].e - tr[best].s && T.u < tr[best].u)) best = i;
        });
        return best;
    }
    void index() {
        tmaxe.resize(tr.size());
        int me = -1;
        for (size_t i = 0; i < tr.size(); ++i) {
            me = std::max(me, tr[i].e);
            tmaxe[i] = me;
        }
        maxend.resize(rd.size());
        int m = 0;
        for (size_t i = 0; i < rd.size(); ++i) {
            m = std::max(m, rd[i].to());
            maxend[i] = m;
        }
    }
    std::array<uint8_t, 24> flanks(const Tract& T) const {
        std::array<uint8_t, 24> x;
        for (int k = 0; k < 12; ++k) {
            int a = T.s - 12 + k, b = T.e + k;
            x[k] = a >= 0 ? rb[a] : 4;
            x[12 + k] = b < (int)rb.size() ? rb[b] : 4;
        }
        return x;
    }
    std::vector<int> covering(int a, int b) const {
        std::vector<int> v;
        int hi = std::upper_bound(rd.begin(), rd.end(), b + 1000, [](int x, const Rd& r) { return x < r.pos; }) - rd.begin();
        for (int i = hi - 1; i >= 0; --i) {
            if (maxend[i] < a) break;
            if (rd[i].from() < b && rd[i].to() > a) v.push_back(i);
        }
        std::reverse(v.begin(), v.end());
        return v;
    }
};

// ---------------------------------------------------------------- read-backed phasing (sign model, leave-one-site-out updates)
struct Phaser {
    struct Het {
        int pos;
        uint8_t r, a;
    };
    std::vector<Het> H;
    std::vector<int> bs, be, bn;  // sites; first site, last site and number of sites of every block
    // per fragment: (site, signed log-odds of haplotype A), sorted by site
    std::vector<int> P, bk;
    std::vector<std::vector<std::pair<int, float>>> ev;
    int nblk = 0;
    std::vector<int> ori;                                           // orientation of every site: 1 if copy A carries the alternative
    typedef std::vector<std::vector<std::pair<int, float>>> Votes;  // per site: (fragment, log-odds of the alternative base)
    struct Phase {
        std::vector<int> o;
        std::vector<char> ok;
        double ll = 0;
    };  // orientation of every site, whether it takes part, log-likelihood
    void clear() {
        H.clear();
        bs.clear();
        be.clear();
        bn.clear();
        ev.clear();
        P.clear();
        bk.clear();
        nblk = 0;
    }
    static double lc(double x) {
        x = std::fabs(x) * 0.5;
        return x + std::log1p(std::exp(-2 * x));
    }  // log(2 cosh(x / 2))
    // walk over the used sites K; at every boundary fn receives the log-odds that the two sides belong together as they are oriented, from all
    // fragments with votes on both sides. flip: turn the far side wherever that is more likely
    template <class Fn>
    static bool walk(const Votes& S, const std::vector<int>& K, std::vector<int>& o, int F, bool flip, Fn fn) {
        std::vector<double> L(F, 0.0), R(F, 0.0);
        std::vector<int> first(F, -1), last(F, -1), act;
        const int n = (int)K.size();
        bool any = false;
        for (int a = 0; a < n; ++a)
            for (auto& x : S[K[a]]) {
                R[x.first] += o[K[a]] * x.second;
                if (first[x.first] < 0) first[x.first] = a;
                last[x.first] = a;
            }
        for (int a = 0; a + 1 < n; ++a) {
            for (auto& x : S[K[a]]) {
                L[x.first] += o[K[a]] * x.second;
                R[x.first] -= o[K[a]] * x.second;
                if (first[x.first] == a && last[x.first] > a) act.push_back(x.first);
            }
            double d = 0;
            size_t w = 0;
            for (int f : act)
                if (last[f] > a) {
                    act[w++] = f;
                    d += lc(L[f] + R[f]) - lc(L[f] - R[f]);
                }
            act.resize(w);
            if (flip && d < -1e-9) {
                for (int b = a + 1; b < n; ++b) o[K[b]] = -o[K[b]];
                for (auto& v : R) v = -v;
                d = -d;
                any = true;
            }
            fn(a, d);
        }
        return any;
    }
    // most likely orientation of all sites, built up from one end of the window
    static Phase solve(const Votes& S, int F, bool back) {
        const int M = (int)S.size();
        Phase r;
        r.o.assign(M, 1);
        r.ok.assign(M, 1);
        auto& o = r.o;
        auto& ok = r.ok;
        std::vector<double> z(F, 0.0);
        std::vector<int> at(M);
        for (int j = 0; j < M; ++j) at[j] = back ? M - 1 - j : j;
        for (int j : at) {
            double s = 0;
            for (auto& x : S[j]) s += std::tanh(0.5 * z[x.first]) * x.second;
            o[j] = s >= 0 ? 1 : -1;
            for (auto& x : S[j]) z[x.first] += o[j] * x.second;
        }
        for (int it = 0; it < 12; ++it) {
            bool ch = false;
            for (int j : at) {
                if (!ok[j]) continue;
                double s = 0;
                for (auto& x : S[j]) s += std::tanh(0.5 * (z[x.first] - o[j] * x.second)) * x.second;
                const int n = s >= 0 ? 1 : -1;
                if (n != o[j]) {
                    for (auto& x : S[j]) z[x.first] += (n - o[j]) * x.second;
                    o[j] = n;
                    ch = true;
                }
            }
            // a site that contradicts the phase of its reads is not a clean difference between the two copies
            if (it == 1 || it == 4)
                for (int j : at) {
                    if (!ok[j]) continue;
                    double d = 0;
                    int inf = 0;
                    for (auto& x : S[j]) {
                        const double z1 = z[x.first] - o[j] * x.second;
                        if (std::fabs(z1) > 2) ++inf;
                        const double p = sigm(std::clamp(z1, -6.0, 6.0)), pa = sigm(o[j] * x.second);
                        d += std::log(p * pa + (1 - p) * (1 - pa)) - std::log(0.5);
                    }
                    if (inf >= 4 && d < 0) {
                        ok[j] = 0;
                        for (auto& x : S[j]) z[x.first] -= o[j] * x.second;
                        ch = true;
                    }
                }
            if (!ch && it > 4) break;
        }
        std::vector<int> K;
        for (int j : at)
            if (ok[j]) K.push_back(j);
        for (int it = 0; it < 10 && walk(S, K, o, F, true, [](int, double) {}); ++it) {}
        std::fill(z.begin(), z.end(), 0.0);
        for (int j : K)
            for (auto& x : S[j]) {
                z[x.first] += o[j] * x.second;
                r.ll -= lc(x.second) - lc(0);
            }
        for (double v : z) r.ll += lc(v) - lc(0);
        return r;
    }
    void run(const ChunkData& C) {
        const int M = (int)H.size();
        ev.assign(C.nfrag, {});
        bs.clear();
        be.clear();
        bn.clear();
        nblk = 0;
        P.resize(M);
        for (int j = 0; j < M; ++j) P[j] = H[j].pos;
        bk.assign(M, -1);
        if (M < 2) return;
        Votes E(C.nfrag), S(M);
        for (auto& r : C.rd) {
            if (r.w < 0.9) continue;
            for (auto& b : r.m) {
                int j = std::lower_bound(P.begin(), P.end(), b.r) - P.begin();
                for (; j < M && P[j] < b.r + b.len; ++j) {
                    int q = b.q + P[j] - b.r;
                    if (q < r.qb || q >= r.qe || r.q[q] < 3 || r.shadow(q)) continue;
                    int x = r.s[q];
                    double e = r.err(q) + (1 - r.w);
                    float l = (float)std::min(5.0, std::log((1 - e) / (e / 3 + 1e-9)));
                    if (l <= 0) continue;
                    if (x == H[j].a) E[r.frag].push_back({j, l});
                    else if (x == H[j].r) E[r.frag].push_back({j, -l});
                }
            }
        }
        for (int f = 0; f < C.nfrag; ++f) {
            std::sort(E[f].begin(), E[f].end());
            for (auto& x : E[f]) S[x.first].push_back({f, x.second});
        }
        // solved from both ends, the more likely answer counts: which strand of the genome is written down must not matter
        Phase a = solve(S, C.nfrag, false), b = solve(S, C.nfrag, true);
        if (b.ll > a.ll + 1e-9) std::swap(a, b);
        std::vector<int> K;
        for (int j = 0; j < M; ++j)
            if (a.ok[j]) K.push_back(j);
        if (K.empty()) return;
        // blocks end where the two sides are not linked with confidence
        std::vector<char> split(K.size(), 0);
        walk(S, K, a.o, C.nfrag, false, [&](int i, double d) { split[i] = d < 6; });
        for (size_t i = 0; i < K.size(); ++i) {
            if (i == 0 || split[i - 1]) {
                bs.push_back(P[K[i]]);
                be.push_back(P[K[i]]);
                bn.push_back(0);
            }
            be.back() = P[K[i]];
            ++bn.back();
            bk[K[i]] = (int)bs.size() - 1;
        }
        nblk = (int)bs.size();
        ori = a.o;
        for (int f = 0; f < C.nfrag; ++f)
            for (auto& x : E[f])
                if (a.ok[x.first]) ev[f].push_back({x.first, a.o[x.first] * x.second});
    }
    // block that covers the middle of [a, b), or the nearest one (the one with more sites if two are equally near)
    int block_at(int a, int b) const {
        if (!nblk) return -1;
        const int c = a + b - 1;
        int i = std::upper_bound(bs.begin(), bs.end(), c, [](int x, int y) { return x < 2 * y; }) - bs.begin() - 1;
        if (i < 0) return 0;
        if (c <= 2 * be[i] || i + 1 >= nblk) return i;
        const int l = c - 2 * be[i], r = 2 * bs[i + 1] - c;
        return l != r ? (l < r ? i : i + 1) : (bn[i] >= bn[i + 1] ? i : i + 1);
    }
    // which copy is the older branch at [a, b)? Differences seen on copy A and on copy B among the substitutions of the same block nearby; the j-th
    // on either side counts (1 - turn)^j, on top of Jeffreys' prior
    std::array<double, 2> share(int a, int b, int blk, double turn) const {
        std::array<double, 2> s{0.5, 0.5};
        if (blk < 0) return s;
        const int M = (int)P.size();
        for (int side = 0; side < 2; ++side) {
            double w = 1;
            for (int j = side ? (int)(std::lower_bound(P.begin(), P.end(), b) - P.begin())
                              : (int)(std::lower_bound(P.begin(), P.end(), a) - P.begin()) - 1;
                 j >= 0 && j < M && w > 1e-3; j += side ? 1 : -1)
                if (bk[j] == blk) {
                    s[ori[j] > 0 ? 0 : 1] += w;
                    w *= 1 - turn;
                }
        }
        return s;
    }
    // probability that a molecule comes from haplotype A of block b, from every phased site outside [x0, x1): a site never votes on itself
    double p(int frag, int b, int x0, int x1) const {
        if (b < 0 || frag >= (int)ev.size()) return 0.5;
        double z = 0;
        bool any = false;
        for (auto& x : ev[frag]) {
            if (bk[x.first] != b || (P[x.first] >= x0 && P[x.first] < x1)) continue;
            z += x.second;
            any = true;
        }
        return any ? sigm(std::clamp(z, -4.6, 4.6)) : 0.5;
    }
    // Does the phase of these molecules hold at [x0, x1)? If it does, the sites before and those behind it say the same about every molecule. If not, they
    // agree by chance, or one side is turned round. How much likelier what they say is then
    double lost(std::vector<int> f, int b, int x0, int x1) const {
        if (b < 0) return 1;
        std::sort(f.begin(), f.end());
        f.erase(std::unique(f.begin(), f.end()), f.end());
        double holds = 0, turned = 0, chance = 0;
        for (int i : f) {
            double z[2] = {0, 0};
            if (i < (int)ev.size())
                for (auto& x : ev[i])
                    if (bk[x.first] == b && (P[x.first] < x0 || P[x.first] >= x1)) z[P[x.first] >= x1] += x.second;
            if (z[0] == 0 || z[1] == 0) continue;
            const double p = sigm(std::clamp(z[0], -4.6, 4.6)), q = sigm(std::clamp(z[1], -4.6, 4.6)), y = p * q + (1 - p) * (1 - q);
            holds += std::log(y);
            turned += std::log1p(-y);
            chance += std::log(0.5);
        }
        return std::exp(std::clamp(lse(turned, chance) + std::log(0.5) - holds, -300.0, 300.0));
    }
};

// ---------------------------------------------------------------- closed-form genotyper of one repeat tract
struct TO {
    int d;
    uint8_t qb, cls, st, cens;
    double p, w;
    int ri;
    float me;
};                                              // cens: the read ends inside the tract, so d is only a lower bound
static constexpr int TG = 24, TS = 2 * TG + 1;  // genotype shifts -TG..TG
// length of the repeat as the read itself shows it, starting from the aligned base next to the tract on one side: number of read bases that continue
// the unit; -1 if what follows is neither the read end nor the other flank
inline int run_from(const ChunkData& C, const Rd& r, const Tract& T, int q, bool left, bool& cens) {
    // q = first read base inside the tract, walking away from the anchor
    const int u = T.u, L = T.e - T.s, n = left ? r.qe - q : q - r.qb + 1;
    int x = 0;
    cens = false;
    auto rb = [&](int k) { return (int)r.s[left ? q + k : q - k]; };
    auto tb = [&](int k) { return (int)(left ? C.rb[T.s + k % u] : C.rb[T.e - 1 - k % u]); };
    // the other flank, walking outwards
    auto fb = [&](int k) {
        int g = left ? T.e + k : T.s - 1 - k;
        return g < 0 || g >= (int)C.rb.size() ? 4 : (int)C.rb[g];
    };
    auto flank = [&](int x0) {
        int m = 0, k = 0;
        for (; k < 5 && x0 + k < n; ++k) m += rb(x0 + k) == fb(k);
        return m + 1 >= k;
    };
    // the other flank begins here
    while (x < n && x < L + (KD + TG) * u) {
        if (rb(x) == tb(x)) {
            ++x;
            continue;
        }
        if (rb(x) == fb(0) && flank(x)) return x;
        // an isolated wrong base inside the repeat is a base error, not its end
        bool sub = x + u + 2 < n;
        for (int k = 1; k <= u + 1 && sub; ++k) sub = rb(x + k) == tb(x + k);
        if (!sub) break;
        ++x;
    }
    if (x >= n) {
        cens = true;
        return x;
    }
    return flank(x) ? x : -1;
}
inline void tract_obs(const ChunkData& C, const Model& md, const Phaser* ph, const Tract& T, const std::vector<int>& cover, std::vector<TO>& o) {
    o.clear();
    const int gs = T.s + C.wb, ge = T.e + C.wb, L = T.e - T.s, b0 = ph ? ph->block_at(gs, ge) : -1;
    std::map<int, int> fs;
    const int F = 5;
    for (int i : cover) {
        const Rd& r = C.rd[i];
        if (r.w <= 0) continue;
        int a, b;
        int qa = q_le(r, gs - 1, a), qb = q_ge(r, ge, b);
        const bool la = qa >= r.qb + F - 1 && a == gs - 1, ra = qb >= 0 && qb <= r.qe - F && b == ge;
        if (!la && !ra) {
            if (!(qa >= 0 && qb >= 0 && gs - 1 - a <= 12 && b - ge <= 12 && qa >= r.qb + F && qb <= r.qe - F)) continue;
        }
        int len = -1;
        bool cens = false;
        bool c1 = false, c2 = false;
        int x1 = la ? run_from(C, r, T, qa + 1, true, c1) : -1, x2 = ra ? run_from(C, r, T, qb - 1, false, c2) : -1;
        // the contig ends here, and so does the molecule: nothing is cut off
        if (ge == C.len && r.end == C.len && !r.rclip) c1 = false;
        if (gs == 0 && r.pos == 0 && !r.lclip) c2 = false;
        if (x1 >= 0 && !c1 && (x2 < 0 || c2 || x1 == x2)) len = x1;
        else if (x2 >= 0 && !c2 && (x1 < 0 || c1)) len = x2;
        // both flanks aligned but the repeat itself is too noisy to read: trust the alignment
        else if (qa >= 0 && qb >= 0 && gs - 1 - a <= 12 && b - ge <= 12 && qa >= r.qb + F && qb <= r.qe - F) len = L + (qb - qa - 1) - (b - a - 1);
        else if (c1 || c2) {
            len = std::max(c1 ? x1 : 0, c2 ? x2 : 0);
            cens = true;
        } else continue;
        if (len < 0) continue;
        TO t;
        t.cens = cens;
        if (!cens) {
            if ((len - L) % T.u) continue;
            t.d = (len - L) / T.u;
        } else {
            t.d = (int)std::ceil((double)(len - L) / T.u);
            if (t.d < -TG - 1) continue;
        }
        if (std::abs(t.d) > KD + TG) continue;
        // base quality of the repeat: the first L bases seen from each anchored flank, so that the summary does not depend on the length the read
        // reports
        double e = 0;
        int n = 0;
        auto addq = [&](int q) {
            if (q < r.qb || q >= r.qe) return;
            e += r.q[q] < 3 ? 0.05 : md.eq[r.q[q]];
            ++n;
        };
        for (int k = 0; k < std::min(L, 60); ++k) {
            if (la) addq(qa + 1 + k);
            if (ra) addq(qb - 1 - k);
            if (!la && !ra) {
                addq(qa + 1 + k);
                addq(qb - 1 - k);
            }
        }
        if (!n) {
            e = 0.01;
            n = 1;
        }
        t.me = (float)(e / n);
        t.qb = md.qbin(t.me);
        t.cls = slip_class(T.u, unit_code(C.rb.data(), T), r.rev);
        t.st = r.rev;
        t.p = ph ? ph->p(r.frag, b0, gs - 2, ge + 2) : 0.5;
        t.w = std::min<double>(r.w, 1 - md.eps_map);
        t.ri = i;
        // both mates see the repeat: one molecule, one observation, from the mate that shows its full length, then the one with the better qualities
        if (r.paired) {
            auto x = fs.emplace(r.frag, (int)o.size());
            if (!x.second) {
                TO& y = o[x.first->second];
                auto key = [&](const TO& z) { return std::make_tuple((int)z.cens, z.cens ? -z.d : 0, z.me + 1 - C.rd[z.ri].w, C.rd[z.ri].nh); };
                if (key(t) < key(y)) y = t;
                continue;
            }
        }
        o.push_back(t);
    }
}
struct TR {
    int s1 = 0, s2 = 0;
    double post = 0, pv = 0, l0 = 0;
    std::vector<double> t;  // log posterior weight of every ordered pair of shifts
    // log posterior weight of a genotype
    double lp(int a, int b) const {
        const double x = t[(a + TG) * TS + b + TG], y = t[(b + TG) * TS + a + TG];
        return a == b ? x : lse(x, y);
    }
    // the most likely genotype by these weights, whichever copy carries which length, and how certain it is
    void settle() {
        double tot = NEG, best = NEG;
        for (double x : t) tot = lse(tot, x);
        for (int a = -TG; a <= TG; ++a)
            for (int b = a; b <= TG; ++b)
                if (const double l = lp(a, b); l > best) {
                    best = l;
                    s1 = a;
                    s2 = b;
                }
        if (t[(s2 + TG) * TS + s1 + TG] > t[(s1 + TG) * TS + s2 + TG]) std::swap(s1, s2);
        post = std::exp(best - tot);
        l0 = lp(0, 0) - tot;
        pv = 1 - std::exp(l0);
    }
    // an artefact, too, can explain what the reads show although neither copy has changed: x: its log-odds against the genotype of the answer
    void doubt(double x) {
        double& none = t[TG * TS + TG];
        const double tot = none - l0, more = lse(0, x + std::log(post));
        none = lse(none, tot + x + std::log(post));
        l0 = none - tot - more;
        post *= std::exp(-more);
        pv = 1 - std::exp(l0);
    }
    // chance that one of the copies has changed by d, for d from -TG on
    std::array<double, TS> each() const {
        std::array<double, TS> c{};
        const double top = *std::max_element(t.begin(), t.end());
        double all = 0;
        for (int i = 0; i < TS; ++i)
            for (int j = 0; j < TS; ++j)
                if (const double x = t[i * TS + j]; x > top - 40) {
                    const double w = std::exp(x - top);
                    all += w;
                    c[i] += w;
                    if (i != j) c[j] += w;
                }
        for (double& x : c) x /= all;
        return c;
    }
};
// A/T, C/G, units 2..6: classes that do not depend on the strand of the reference
inline int pair_class(int u, int base) { return u == 1 ? (base == 0 || base == 3 ? 0 : 1) : u; }
static constexpr int NPC = 7;
// more: changes put down to the extra length of the private branches and of the common one, and how many a length of one would bring
struct EMAcc {
    std::array<std::array<std::array<Model::Row, NQB>, KC>, NCL> K{};
    std::array<std::array<std::array<std::array<double, NEF>, NQB>, KC>, NCL> W{};  // the same reads by the effect at their site
    std::array<std::array<std::array<double, NQB>, KC>, NCL> M{};  // reads that lost count, by true copies, and by what they show
    std::array<std::array<double, Model::NL>, NCL> G{};
    std::array<std::array<double, KC>, NPC> T{};
    std::array<std::array<std::array<double, NSH * NSH>, KC>, NPC> S{};
    std::array<std::array<std::array<double, TS>, KC>, NPC> H{};
    std::array<double, NPC> one{}, sites{};
    // scatter of the reads of a strand beyond that of independent ones, what full likeness would add, and strands
    std::array<std::array<std::array<double, 3>, KC>, NPC> D{};
    double ll = 0, more[2][2] = {};
    void clear() { std::memset(static_cast<void*>(this), 0, sizeof *this); }  // nothing but numbers
    void add(const EMAcc& o) {
        for (int s = 0; s < NCL; ++s)
            for (int c = 0; c < KC; ++c) {
                for (int q = 0; q < NQB; ++q) {
                    M[s][c][q] += o.M[s][c][q];
                    for (int e = 0; e < NEF; ++e) W[s][c][q][e] += o.W[s][c][q][e];
                    for (int d = 0; d < KR; ++d) K[s][c][q][d] += o.K[s][c][q][d];
                }
            }
        for (int s = 0; s < NCL; ++s)
            for (int n = 0; n < Model::NL; ++n) G[s][n] += o.G[s][n];
        for (int s = 0; s < NPC; ++s)
            for (int c = 0; c < KC; ++c) {
                T[s][c] += o.T[s][c];
                for (int k = 0; k < 3; ++k) D[s][c][k] += o.D[s][c][k];
                for (int k = 0; k < NSH * NSH; ++k) S[s][c][k] += o.S[s][c][k];
            }
        for (int s = 0; s < NPC; ++s)
            for (int c = 0; c < KC; ++c)
                for (int i = 0; i < TS; ++i) H[s][c][i] += o.H[s][c][i];
        for (int s = 0; s < NPC; ++s) {
            one[s] += o.one[s];
            sites[s] += o.sites[s];
        }
        ll += o.ll;
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < 2; ++j) more[k][j] += o.more[k][j];
    }
};
// Genotypes of repeats. At every place of the genome the two copies of the sample and the reference hang on a small family tree with three branches:
// copy A alone, copy B alone, and the one that both share (seen from the reference). The substitutions of the neighbourhood tell their lengths. A
// repeat changes on each branch with odds of its length times m, the only constant of a repeat class and length: how many times faster it changes
// than a single base. Sizes add up along the tree, so that one shared and one private change, or the same change on both copies, need no rules of
// their own.
// Exchangeability fixes the direction of the changes: a pair of copies of lengths L and L+k is as often seen with the reference being the shorter as
// the longer one, so the rate from L to L+k is rho_k(L) sqrt(N(L+k) / N(L)) with rho symmetric in the pair and N the census of repeats in the
// reference. A technology that reports repeats too short moves both directions the same way and cannot pass for variation.
// step: sizes of the changes; rho[pc][L][TG + k] for k > 0: pair (L, L + k)
struct GPrior {
    std::array<std::array<double, KC>, NPC> m{}, N{}, rho0{};
    std::array<std::array<double, KC>, NPC> rare{};  // 1 / (1 + repeats of this length in the reference)
    std::array<std::array<std::array<double, TS>, KC>, NPC> step{}, rho{};
    double mu[2] = {6.7e-4, 3.3e-4};  // average rate of substitutions on one copy (A or B), and on both
    // Changes of repeats that the substitutions do not foretell (learned): the length of a private branch, and of the common one, that would make
    // them. The history of a repeat is not always that of its neighbourhood, and errors of the reference genome, which sit in its repeats, are
    // changes that both copies show
    double extra[2] = {1.7e-5, 1.7e-5};
    double one(int pc, int c) const { return m[pc][c] * mu[0]; }  // average odds of a change on one copy
    void census(const std::map<std::pair<int, int>, double>& cnt) {
        static const double wt[4] = {1, 0.5, 0.2, 0.05};
        for (int p = 0; p < NPC; ++p)
            for (int c = 0; c < KC; ++c) {
                const auto own = cnt.find({p, c});
                rare[p][c] = 1 / (1 + (own == cnt.end() ? 0.0 : own->second));
                double s = 0, w = 0;
                for (int dc = -3; dc <= 3; ++dc)
                    if (c + dc >= 1 && c + dc < KC) {
                        auto it = cnt.find({p, c + dc});
                        if (it == cnt.end()) continue;
                        s += wt[std::abs(dc)] * std::log(it->second + 0.5);
                        w += wt[std::abs(dc)];
                    }
                N[p][c] = w > 0 ? std::exp(s / w) : 0;
            }
        for (int p = 0; p < NPC; ++p) {
            double last = 1;
            for (int c = 0; c < KC; ++c)
                if (N[p][c] > 0) {
                    last = N[p][c];
                    break;
                }
            for (int c = 0; c < KC; ++c) {
                if (N[p][c] <= 0) N[p][c] = last;
                last = N[p][c];
            }
        }
    }
    // rate and sizes of one class from the symmetric part
    void derive(int p) {
        for (int c = 1; c < KC; ++c) {
            double f = 0;
            auto& s = step[p][c];
            s.fill(0);
            for (int k = -TG; k <= TG; ++k) {
                if (!k || c + k < 1) continue;
                const int lo = k > 0 ? c : c + k, a = std::abs(k);
                const double x = rho[p][std::min(lo, KC - 1)][TG + a] * std::sqrt(N[p][std::min(c + k, KC - 1)] / N[p][c]);
                s[TG + k] = x;
                f += x;
            }
            for (double& x : s) x /= f;
            m[p][c] = f;
        }
        step[p][0] = step[p][1];
        m[p][0] = m[p][1];
    }
};
// P(observed - true copies = d | class, true copies, quality), at a site with effect e; v = e^-e. With C the chance of a change by d or less at an
// average site, D = 1 + C (v - 1) turns it into C v / D, and the chance of exactly d into v K / (D(d) D(d - 1))
inline double kern(const Model& md, int cls, int c2, int qb, int d, bool cens = false, double v = 1) {
    if (c2 < 0) return 1e-7;
    const int n = std::clamp(c2 + d, 0, Model::NL - 1), k = d + KL;
    c2 = std::min(c2, KC - 1);
    const double e = md.lose[cls][c2][qb];
    const auto& C = md.cum[cls][c2][qb];
    const double u = v - 1, D1 = k > 0 && k <= KR ? 1 + C[k - 1] * u : 1.0;
    if (cens) return std::max(1e-6, (1 - e) * (k <= 0 ? 1.0 : k >= KR ? 0.0 : md.tl[cls][c2][qb][k] / D1) + e * md.ormore[cls][n]);
    const double x = k < 0 || k >= KR ? 0.0 : v * md.slip[cls][c2][qb][k] / (D1 * (1 + C[k] * u));
    return std::max(1e-6, (1 - e) * x + e * md.lost[cls][n]);
}
// the same for the effects of a site in v, Q lanes of them
inline void kerns(const Model& md, int cls, int c2, int qb, int d, bool cens, const double* v, int Q, double* t) {
    if (c2 < 0) {
        std::fill_n(t, Q, 1e-7);
        return;
    }
    const int n = std::clamp(c2 + d, 0, Model::NL - 1), k = d + KL;
    c2 = std::min(c2, KC - 1);
    const double e = md.lose[cls][c2][qb];
    const auto& C = md.cum[cls][c2][qb];
    const double low = k > 0 && k <= KR ? C[k - 1] : 0;
    if (cens) loops().shown((1 - e) * (k <= 0 ? 1.0 : k >= KR ? 0.0 : md.tl[cls][c2][qb][k]), e * md.ormore[cls][n], low, 0, true, v, Q, t);
    else if (k < 0 || k >= KR) loops().shown(0, e * md.lost[cls][n], low, 0, false, v, Q, t);
    else loops().shown((1 - e) * md.slip[cls][c2][qb][k], e * md.lost[cls][n], low, C[k], false, v, Q, t);
}
// what a read that shows a change by d says about the effect of its site: slope and curvature of its log-likelihood there
inline std::array<double, 2> pull(const Model& md, int cls, int c2, int qb, int d, double v) {
    const auto& C = md.cum[cls][c2][qb];
    auto low = [&](int k) { return k < 0 ? 0.0 : C[k] * v / (1 + C[k] * (v - 1)); };
    const double a = low(d + KL), b = low(d + KL - 1);
    return {a + b - 1, a * (1 - a) + b * (1 - b)};
}
// prior of the lengths of the two copies: all ways to split their changes between the common branch and the private ones; ch: chance of a change on
// the branches A, B and common
struct Branches {
    const std::array<double, TS>& stp;
    double m, ch[3];
    Branches(const GPrior& gp, int pc, int cp, const std::array<double, 3>& br, int ploidy) : stp(gp.step[pc][cp]), m(gp.m[pc][cp]) {
        for (int x = 0; x < 3; ++x) {
            const double o = m * (br[x] + gp.extra[x == 2]);
            ch[x] = ploidy == 1 && x < 2 ? 0 : o / (1 + o);
        }
    }
    double on(int x, int k) const { return k == 0 ? 1 - ch[x] : (k >= -TG && k <= TG ? ch[x] * stp[TG + k] : 0.0); }
    double pair(int sa, int sb) const {
        double t = 0;
        for (int h = -TG; h <= TG; ++h)
            if (const double v = on(2, h); v > 0) t += v * on(0, sa - h) * on(1, sb - h);
        return t;
    }
};
// the most likely genotype and how certain it is. lp: log-weights of ordered pairs if the reads are phased, else of unordered ones; tot: their sum
inline void conclude(TR& R, const double (&lp)[TS][TS], double tot, bool phased) {
    // whichever copy carries which length
    int b1 = TG, b2 = TG;
    double best = NEG;
    for (int a = 0; a < TS; ++a)
        for (int b = a; b < TS; ++b) {
            const double l = phased && a != b ? lse(lp[a][b], lp[b][a]) : lp[a][b];
            if (l > best) {
                best = l;
                b1 = a;
                b2 = b;
            }
        }
    if (phased && lp[b2][b1] > lp[b1][b2]) std::swap(b1, b2);
    R.s1 = b1 - TG;
    R.s2 = b2 - TG;
    R.post = std::exp(best - tot);
    R.l0 = lp[TG][TG] - tot;
    R.pv = 1 - std::exp(R.l0);
}
// shares of equal weight under Jeffreys' law
static constexpr int NJF = 8;
inline const std::array<double, NJF>& jeffreys() {
    static const std::array<double, NJF> c = [] {
        std::array<double, NJF> v;
        for (int j = 0; j < NJF; ++j) {
            const double x = std::sin(1.5707963267948966 * (j + 0.5) / NJF);
            v[j] = x * x;
        }
        return v;
    }();
    return c;
}
// Chance that j of n reads come from the first copy, j = 0 to n, for R shares of the second one: j rows of R lanes
class Drawn {
    const double* share;
    const int R;
    std::vector<std::vector<double>> known;  // by n
    std::map<int, std::vector<double>> deep;

  public:
    Drawn(const double* share_, int R_) : share(share_), R(R_) {}
    void tidy() {
        if (deep.size() > 32) deep.clear();
    }
    const double* of(int n) {
        if (n < 256 && known.size() <= (size_t)n) known.resize(n + 1);
        auto& f = n < 256 ? known[n] : deep[n];
        if (f.empty()) {
            f.assign((size_t)(n + 1) * R, 0.0);
            for (int q = 0; q < R; ++q)
                for (int j = 0; j <= n; ++j) {
                    const double a = 1 - share[q], b = share[q], l = lgam(n + 1.0) - lgam(j + 1.0) - lgam(n - j + 1.0);
                    f[(size_t)j * R + q] = b > 0 ? std::exp(l + j * std::log(a) + (n - j) * std::log(b)) : j == n;
                }
        }
        return f.data();
    }
};
// does a read that shows the change d speak for a change by k?
inline bool speaks(const TO& x, int k) { return x.cens ? (x.d - k >= 0 && x.d - k <= 1 && x.d > 0) : std::abs(x.d - k) <= 1; }
// What the reads of one machine say of every pair of lengths of copy A and copy B, and the log-chance of each pair by itself; by: how well the reads
// of either strand fit each effect that the site can have there (see SHN), relative to all effects by their law, for the pairs that count (at: their
// number, or -1)
struct Told {
    typedef std::array<std::array<double, NSH>, 2> Strands;
    std::vector<double> like, prior;
    std::vector<Strands> by;
    std::vector<int> at;
};
// What other machines say of every pair of lengths (like), and how likely each is by their word and before any (post); own: chance that the reads at
// hand belong here
struct Others {
    std::vector<double> like, post;
    double own = 1;
};
// cm: expected site effect on each strand from the flanking bases; br: lengths of the branches A, B and common, in substitutions per base; yz: summed
// standardized residuals and counts per strand; also: further changes to consider, which other machines show; told: see there
inline TR score_tract(const Model& md, const GPrior& gp, const std::vector<TO>& o, int u, int base, int cp, int ploidy, const double* cm,
                      const std::array<double, 3>& br, double lost, EMAcc* acc = nullptr, double lw_ = 1, double many = 1, double* yz = nullptr,
                      const std::array<bool, TS>* also = nullptr, Told* told = nullptr, const Others* others = nullptr) {
    TR R;
    if (!acc) R.t.assign(TS * TS, NEG);
    const int n = (int)o.size(), pc = pair_class(u, base);
    cp = std::min(cp, KC - 1);
    const Loops& K = loops();
    // Sites deviate from the average error behaviour: J is the probability of every pair of effects on the two strands, for the effects nd that occur
    // at all, in Q lanes; one: of an effect on one strand; qc: an average site
    const auto& PR = md.pair[pc][cp];
    constexpr int LQ = (NSH + 3) / 4 * 4;
    int nd[LQ]{}, nq = 0;
    for (int k = 0; k < NSH; ++k) {
        double a = 0;
        for (int p = 0; p < NSH; ++p) a += PR[k * NSH + p];
        if (a > 1e-7) nd[nq++] = k;
    }
    const int Q = (nq + 3) / 4 * 4;
    double J[LQ * LQ] = {}, one[LQ] = {};
    int qc = 0;
    for (int q = 0; q < nq; ++q) {
        for (int p = 0; p < nq; ++p) one[q] += J[q * Q + p] = PR[nd[q] * NSH + nd[p]];
        if (std::fabs(SHN[nd[q]]) < std::fabs(SHN[nd[qc]])) qc = q;
    }
    double ve[2][LQ], v0[2];
    for (int z = 0; z < 2; ++z) {
        v0[z] = std::exp(-cm[z]);
        for (int q = 0; q < LQ; ++q) ve[z][q] = q < nq ? std::exp(-cm[z] - SHN[nd[q]]) : 1.0;  // lanes that are not in use stay harmless
    }
    // changes of length that a read shows, or nearly shows, and the place of each in the tables
    int can[TS], at[TS], nc = 0;
    for (int a = 0; a < TS; ++a) {
        bool c = a == TG || (also && (*also)[a]);
        for (size_t i = 0; i < o.size() && !c; ++i) c = speaks(o[i], a - TG);
        at[a] = nc;
        if (c) can[nc++] = a;
    }
    // The reads of either strand, first those in heaps (see Heap), by what they show, then those that end in the repeat or may belong elsewhere. lk:
    // chance of what a read shows, given the change of its copy and the effect of the site; reads that show the same are of one kind
    static thread_local std::vector<double> lk, raw, LS, ph_, wt, laws, from;
    static thread_local std::vector<int> kind, first, order, alike;
    static thread_local std::vector<Heap> heaps;
    const size_t step = (size_t)nc * Q;
    const double tau = md.alike[pc][cp] / (1 - md.alike[pc][cp]);
    order.clear();
    int ns[2] = {0, 0}, nu[2] = {0, 0};  // reads of either strand, and how many of them lie in heaps
    auto heaped = [&](int r) { return !o[r].cens && o[r].w > 0.5; };
    for (int z = 0; z < 2; ++z) {
        const size_t at = order.size();
        for (int r = 0; r < n; ++r)
            if (o[r].st == z) {
                order.push_back(r);
                nu[z] += heaped(r);
            }
        ns[z] = (int)(order.size() - at);
        std::stable_sort(order.begin() + at, order.end(), [&](int a, int b) {
            const TO &x = o[a], &y = o[b];
            return heaped(a) != heaped(b) ? heaped(a) : heaped(a) && std::tie(x.d, x.qb, x.cls, x.w, x.p) < std::tie(y.d, y.qb, y.cls, y.w, y.p);
        });
    }
    lk.resize(n * step);
    raw.clear();
    ph_.clear();
    wt.clear();
    kind.clear();
    first.clear();
    bool phased = false;
    for (int r : order) {
        const TO& x = o[r];
        size_t k = 0;
        for (; k < first.size(); ++k)
            if (const TO& y = o[first[k]]; y.d == x.d && y.qb == x.qb && y.st == x.st && y.cens == x.cens && y.cls == x.cls) break;
        if (k == first.size()) {
            first.push_back(r);
            raw.resize((k + 1) * step);
            for (int c = 0; c < nc; ++c) kerns(md, x.cls, cp + can[c] - TG, x.qb, x.d - (can[c] - TG), x.cens, ve[x.st], Q, &raw[k * step + c * Q]);
        }
        double* t = &lk[kind.size() * step];
        const double* s = &raw[k * step];
        const double b = (1 - x.w) * 0.05;
        for (size_t i = 0; i < step; ++i) t[i] = s[i] * x.w + b;
        kind.push_back(x.cens ? -1 : (int)k);
        ph_.push_back(x.p);
        wt.push_back(x.w);
        phased |= std::fabs(x.p - 0.5) > 1e-6;
    }
    // the heaps, and how many of their reads come from the first copy, by all that can be known of it
    heaps.clear();
    int nh[2] = {0, 0};
    double level = 0;
    for (int z = 0, r = 0; z < 2; r += ns[z] - nu[z], ++z) {
        double g = 0;
        for (int t = 0; t < nu[z]; ++t) g += std::log1p(t * tau);
        for (const int end = r + nu[z]; r < end; ++nh[z]) {
            Heap h{o[order[r]].d, 0, nullptr, &lk[r * step], &ph_[r], nullptr, {}, 1};
            while (r < end && o[order[r]].d == h.d) ++h.n, ++r;
            h.one = std::exp(-g / nu[z]);
            heaps.push_back(h);
        }
    }
    alike.assign(n, 1);
    for (int r = n - 1; r-- > 0;)
        if (const TO &x = o[order[r]], &y = o[order[r + 1]];
            std::tie(x.st, x.d, x.qb, x.cls, x.w, x.p, x.cens) == std::tie(y.st, y.d, y.qb, y.cls, y.w, y.p, y.cens))
            alike[r] += alike[r + 1];
    size_t rows = 0;
    for (auto& h : heaps) rows += h.n + 1;
    laws.assign(heaps.size() * step, 0.0);
    from.resize(rows);
    static const double FEW_[8] = {0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64, 0}, HALF[1] = {0.5};
    static thread_local Drawn even(HALF, 1), little(FEW_, 8), jeff(jeffreys().data(), 8);
    for (auto* x : {&even, &little, &jeff}) x->tidy();
    {
        double* f = from.data();
        for (size_t i = 0; i < heaps.size(); ++i) {
            Heap& h = heaps[i];
            double *l = &laws[i * step], top = 0;
            for (int r = 0; r < h.n; ++r)
                for (size_t k = 0; k < step; ++k) l[k] += h.lk[r * step + k];
            for (size_t k = 0; k < step; ++k) top = std::max(top, l[k] /= h.n);
            h.law = l;
            const int all = nu[(int)i >= nh[0]];
            top = (top + h.n * tau) / (1 + all * tau);
            h.one /= top;
            level += h.n * std::log(top);
            h.alike = &alike[h.p - ph_.data()];
            h.from[EVEN] = even.of(h.n);
            h.from[FEW] = little.of(h.n);
            h.from[ANY] = jeff.of(h.n);
            h.from[PHASED] = f;
            if (phased) {
                std::fill_n(f, h.n + 1, 0.0);
                f[0] = 1;
                for (int r = 0; r < h.n; ++r)
                    for (int j = r + 1; j >= 0; --j) f[j] = (j ? f[j - 1] * h.p[r] : 0.0) + f[j] * (1 - h.p[r]);
            }
            f += h.n + 1;
        }
    }
    // the reads of strand z under the changes at i and j of the two copies
    auto strand = [&](int z, int i, int j, Draw how, const double* share, int R, double* m, bool bound = false, double* aux = nullptr, double* scale = nullptr) {
        const int r = (z ? ns[0] : 0) + nu[z], k = ns[z] - nu[z];
        double t[2] = {0, 0};
        auto start = [&](Draw how, double* m, double* t) {
            if (how >= FEW) {
                static thread_local std::vector<double> x, y;
                x.resize(k);
                y.resize(k);
                for (int l = 0; l < k; ++l) x[l] = lk[(r + l) * step + i * Q + qc], y[l] = lk[(r + l) * step + j * Q + qc];
                t[0] = K.blend(x.data(), y.data(), k, share, m);
            } else if (how == PHASED) K.product(lk.data() + r * step + i * Q, lk.data() + r * step + j * Q, step, ph_.data() + r, k, R, m, nullptr, t);
            else {
                static const std::vector<double> half(4096, 0.5);
                std::fill_n(m, R, 1.0);
                for (int l = 0; l < k; l += 4096) {
                    double y[LQ], v[2];
                    K.product(lk.data() + (r + l) * step + i * Q, lk.data() + (r + l) * step + j * Q, step, half.data(), std::min(4096, k - l), R, y, nullptr, v);
                    t[0] += v[0];
                    for (int q = 0; q < R; ++q) m[q] *= y[q];
                }
            }
        };
        start(how,m,t);
        double even[2]{};
        if(aux)start(EVEN,aux,even);
        const Heap* h = heaps.data() + (z ? nh[0] : 0);
        const int by = can[j] - can[i];
        if(bound)return t[0]+K.bound(h,nh[z],i,j,by,tau,Q,how,share,qc,m);
        double extra=0;
        const double s=K.urn(h,nh[z],i,j,by,tau,Q,step,how,share,qc,m,aux,&extra);
        if(aux)*scale=even[0]+extra;
        return t[0]+s;
    };
    const double hl0 = std::log1p(-md.phi_hom), hl1 = std::log(md.phi_hom);
    // chance of a change by k units on every branch, and the prior of the pair (sa on copy A, sb on copy B): all ways to split the two changes
    // between the common branch and the private ones
    const Branches tr(gp, pc, cp, br, ploidy);
    const double mt = tr.m;
    double on[3][4 * TG + 8] = {};
    for (int k = -TG; k <= TG; ++k) {
        on[2][k + TG] = tr.on(2, k);
        on[0][2 * TG - k] = tr.on(0, k);
        on[1][2 * TG - k] = tr.on(1, k);
    }
    auto tree = [&](int sa, int sb) { return K.triple(on[2], on[0] + TG - sa, on[1] + TG - sb, TS); };
    // what other machines say of the pair, relative to the best one
    auto heard = [&](int sa, int sb) { return others ? std::exp(others->like[(sa + TG) * TS + sb + TG]) : 1.0; };
    // For every pair of lengths, the products over the reads of either strand by the effect there (LS), brought to one, and their logarithms. joint:
    // likelihood, summed over the effects; optionally the posterior of every pair of effects (P) and of the effect on each strand (p0, p1)
    LS.assign((size_t)nc * nc * 2 * Q, 0.0);
    double U[2 * LQ];
    std::vector<std::array<double, 2>> SC((size_t)nc * nc);
    auto joint = [&](const double* X, double s) { return s + std::log(K.form(J, X, X + Q, Q) + 1e-300); };
    // clean: share of the explanation without stray reads
    std::vector<double> lp((size_t)nc * nc, NEG);
    double tot = NEG, clean[TS];
    std::fill(clean, clean + TS, 1.0);
    const int zero = at[TG];
    // a few reads of another origin, showing the reference, may sit on two changed copies: their share follows Beta(1, b), summed over a doubling
    // grid
    static constexpr int NST = 7;
    double few[NST] = {-1};
    // Most pairs are hopeless, and a bound that is cheap tells which. The others are looked at in the order of their bounds, until no bound comes near
    // the best one: within e^-40, for the quality of a call, or e^-14, for its share of what is learned. even: bound of the explanation without phase
    const double FAR = acc ? 14 : 40;
    struct Pair {
        double top, even, pr;
        int i, j;
    };
    static thread_local std::vector<Pair> pairs;
    pairs.clear();
    double top = NEG;
    for (int i = 0; i < nc; ++i)
        for (int j = phased ? 0 : i; j < nc; ++j) {
            const int sa = can[i] - TG, sb = can[j] - TG;
            if ((ploidy == 1 && i != j) || cp + sa < 0 || cp + sb < 0) continue;
            const double pr = tree(sa, sb) * heard(sa, sb) + (phased || sa == sb ? 0.0 : tree(sb, sa) * heard(sb, sa));
            if (pr <= 1e-200) continue;
            Pair x{0, NEG, std::log(pr), i, j};
            if (i == j) {
                double* X = &LS[((size_t)i * nc + j) * 2 * Q];
                for (int z = 0; z < 2; ++z) x.top += SC[(size_t)i * nc + j][z] = strand(z, i, j, EVEN, nullptr, Q, X + z * Q);
                double ll = joint(X, x.top);
                x.top = ll + x.pr;
                top = std::max(top, x.top);
            } else {
                double s = 0;
                for (int z = 0; z < 2; ++z) s += strand(z, i, j, phased ? PHASED : EVEN, nullptr, Q, U + z * Q, true);
                x.top = joint(U, s) + x.pr;
                if (phased) {
                    s = 0;
                    for (int z = 0; z < 2; ++z) s += strand(z, i, j, EVEN, nullptr, Q, U + z * Q, true);
                    x.even = joint(U, s) + std::log(lost) + x.pr;
                }
            }
            pairs.push_back(x);
        }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair& x, const Pair& y) { return std::max(x.top, x.even) > std::max(y.top, y.even); });
    for (auto& x : pairs) {
        double& l = lp[(size_t)x.i * nc + x.j];
        if (x.i == x.j) {
            l = x.top;
            continue;
        }
        if (std::max(x.top, x.even) < top - FAR) {
            if (!acc) R.t[can[x.i] * TS + can[x.j]] = std::max(x.top, x.even);
            continue;
        }
        double *X = &LS[((size_t)x.i * nc + x.j) * 2 * Q], s = 0;
        auto& sc = SC[(size_t)x.i * nc + x.j];
        const bool both = phased && x.even > top - FAR;
        double alt[2]{};
        for (int z=0;z<2;++z) s += sc[z] = strand(z,x.i,x.j,phased ? PHASED : EVEN,
                                           nullptr,Q,X+z*Q,false,both ? U+z*Q : nullptr,alt+z);
        l = joint(X,s) + x.pr;
        if (phased) {
            l += std::log1p(-lost);
            if (both) {
                const double e = joint(U, alt[0] + alt[1]) + std::log(lost) + x.pr;
                if (told && e > l) std::copy(U, U + 2 * Q, X);
                l = lse(l, e);
            }
        }
        top = std::max(top, l);
    }
    if (told) {
        told->at.assign(TS * TS, -1);
        told->by.clear();
        for (auto& x : pairs)
            if (lp[(size_t)x.i * nc + x.j] > top - FAR) {
                const double *X = &LS[((size_t)x.i * nc + x.j) * 2 * Q], c = 1 / std::sqrt(K.form(J, X, X + Q, Q) + 1e-300);
                Told::Strands t{};
                for (int z = 0; z < 2; ++z)
                    for (int q = 0; q < nq; ++q) t[z][nd[q]] = X[z * Q + q] * c;
                told->at[can[x.i] * TS + can[x.j]] = (int)told->by.size();
                if (!phased) told->at[can[x.j] * TS + can[x.i]] = (int)told->by.size();
                told->by.push_back(t);
            }
    }
    // two changed copies, and a few reads of another origin that show the reference
    for (auto& x : pairs)
        if (x.i == x.j && x.i != zero) {
            double &l = lp[(size_t)x.i * nc + x.i], l1 = l + hl0;
            if (few[0] < 0)
                for (int k = 0; k < NST; ++k)
                    few[k] = std::pow(1 - FEW_[k] / 1.4142, md.b_hom) - std::pow(1 - std::min(1.0, FEW_[k] * 1.4142), md.b_hom) + 1e-12;
            auto with = [&](bool bound) {
                double m[8], g[8], v = 0;
                const double t = strand(0, x.i, zero, FEW, FEW_, 8, m, bound) + strand(1, x.i, zero, FEW, FEW_, 8, g, bound);
                for (int k = 0; k < NST; ++k) v += m[k] * g[k] * few[k];
                return hl1 + t + std::log(v + 1e-300) + x.pr;
            };
            l = l1;
            if (with(true) > std::max(top, l1) - FAR) l = lse(l1, with(false));
            clean[can[x.i]] = std::exp(l1 - l);
            top = std::max(top, l);
        }
    // errors that pile up on one strand: at a few repeats a share c of its reads, of any size (Jeffreys' law), shows another length, and the other
    // strand none
    if (double& l = lp[(size_t)zero * nc + zero]; l > NEG && ns[0] && ns[1]) {
        const double pr = std::log(tree(0, 0) * heard(0, 0) + 1e-300), l1 = l + std::log1p(-md.pi_one[pc]);
        const double* X = &LS[((size_t)zero * nc + zero) * 2 * Q];
        double v = NEG;
        for (int z = 0; z < 2; ++z) {
            double other = 0;
            for (int q = 0; q < nq; ++q) other += X[(1 - z) * Q + q] * one[q];
            const double rest = SC[(size_t)zero * nc + zero][1 - z] + std::log(other + 1e-300) + std::log(0.5) + std::log(md.pi_one[pc]) + pr;
            for (int k : {-2, -1, 1, 2})
                if (const int c = at[TG + k]; c < nc && can[c] == TG + k) {
                    auto with = [&](bool bound) {
                        double m[NJF], w = 0;
                        const double f = strand(z, zero, c, ANY, jeffreys().data(), NJF, m, bound);
                        for (double q : m) w += q;
                        return f + std::log(w * (std::abs(k) == 1 ? 0.35 : 0.15) / NJF + 1e-300) + rest;
                    };
                    if (with(true) > (acc ? std::max(top, l1) : l1) - FAR) v = lse(v, with(false));  // the quality of a call rests on it
                }
        }
        l = lse(l1, v);
        clean[TG] = std::exp(l1 - l);
    }
    for (auto& x : pairs)
        if (const double l = lp[(size_t)x.i * nc + x.j]; l > NEG) {
            if (!acc) R.t[can[x.i] * TS + can[x.j]] = l;
            tot = lse(tot, l);
        }
    if (told) {
        told->like.assign(TS * TS, NEG);
        told->prior.assign(TS * TS, NEG);
        for (auto& x : pairs) {
            const double l = lp[(size_t)x.i * nc + x.j], v = (l > NEG ? l : std::max(x.top, x.even)) - x.pr;  // hopeless pairs: their bound
            for (auto [a, b] : {std::pair{can[x.i], can[x.j]}, std::pair{can[x.j], can[x.i]}}) {
                told->like[a * TS + b] = v;
                told->prior[a * TS + b] = std::log(tree(a - TG, b - TG) + 1e-300);
                if (phased) break;
            }
        }
    }
    // the most likely genotype, whichever copy carries which length
    {
        int b1 = zero, b2 = zero;
        double best = NEG;
        auto L = [&](int i, int j) { return lp[(size_t)i * nc + j]; };
        for (int i = 0; i < nc; ++i)
            for (int j = i; j < nc; ++j) {
                const double l = phased && i != j ? lse(L(i, j), L(j, i)) : L(i, j);
                if (l > best) {
                    best = l;
                    b1 = i;
                    b2 = j;
                }
            }
        if (phased && L(b2, b1) > L(b1, b2)) std::swap(b1, b2);
        R.s1 = can[b1] - TG;
        R.s2 = can[b2] - TG;
        R.post = std::exp(best - tot);
        R.l0 = L(zero, zero) - tot;
        R.pv = 1 - std::exp(R.l0);
    }
    if (!acc) return R;
    // ---- to learn: what this repeat says about slips, site effects and changes. Reads that slip alike tell about the law of the slips once for every
    // time that one of them drew anew from it: of N reads, the i-th one did with chance p / (p + i tau)
    static thread_local std::vector<double> C, got;
    int low = 0, high = 0;
    for (auto& r : o)
        if (!r.cens) low = std::min(low, r.d), high = std::max(high, r.d);
    const int span = high - low + 1;
    auto anew = [&](double N, double p) {
        if (!(tau > 0) || N <= 1) return 1.0;
        double t = 0;
        int i = 0;
        for (; i + 1 <= N; ++i) t += p / (p + i * tau);
        return (t + (N - i) * p / (p + i * tau)) / N;
    };
    for (int i = 0; i < nc; ++i)
        for (int j = 0; j < nc; ++j)
            if (const double l = lp[(size_t)i * nc + j]; l > NEG / 2) {
                double w = std::exp(l - tot);
                if (w <= 1e-3) continue;
                w *= lw_;
                const int a = can[i], b = can[j], sa = a - TG, sb = b - TG;
                const double z = tree(sa, sb) * heard(sa, sb) + (phased || sa == sb ? 0.0 : tree(sb, sa) * heard(sb, sa));
                auto& H = acc->H[pc][cp];
                for (int o2 = 0; o2 < (phased || sa == sb ? 1 : 2); ++o2) {
                    const int s = o2 ? sb : sa, t = o2 ? sa : sb;
                    const double share = heard(s, t);
                    for (int h = -TG; h <= TG; ++h) {
                        const double v = share * w * many * on[2][h + TG] * on[0][2 * TG - s + h] * on[1][2 * TG - t + h] / z;
                        if (v < 1e-9) continue;
                        auto on_branch = [&](int b, int k) {
                            if (!k) return;
                            if (b < 2) H[TG + k] += v;
                            const double g = gp.extra[b == 2];
                            acc->more[b == 2][0] += v * g / (br[b] + g);
                        };
                        on_branch(2, h);
                        on_branch(0, s - h);
                        on_branch(1, t - h);
                    }
                }
                if (a == b) w *= clean[a];
                if (others) w *= others->own;
                const double* X = &LS[((size_t)i * nc + j) * 2 * Q];
                const double t = K.form(J, X, X + Q, Q) + 1e-300;
                double pz[2][LQ] = {};
                for (int q = 0; q < nq; ++q)
                    for (int p = 0; p < nq; ++p) {
                        const double v = J[q * Q + p] * X[q] * X[Q + p] / t;
                        pz[0][q] += v;
                        pz[1][p] += v;
                        if (ns[0] && ns[1]) acc->S[pc][cp][nd[q] * NSH + nd[p]] += w * v;
                    }
                // How the reads of a strand scatter around what the law and the effect of the site let expect: five kinds of change, from two less than the
                // middle of that law to two more. A machine that shows long repeats too short has its middle far from the reference
                if (sa == 0 && sb == 0)
                    for (int z = 0; z < 2; ++z) {
                        double nb[NQB] = {}, m = 0;
                        int cls = -1;
                        for (auto& r : o)
                            if (r.st == z && !r.cens && r.w > 0.5) {
                                ++nb[r.qb];
                                ++m;
                                cls = r.cls;
                            }
                        if (m < 2) continue;
                        int mid = 0;
                        for (int q = 0; q < nq; ++q) {
                            if (pz[z][q] < 1e-3) continue;
                            // chance of a change by d or less, for reads of stratum b and for all of these reads
                            auto F = [&](int b, int d) {
                                const double e = md.lose[cls][cp][b], v = ve[z][q], c = d < -KL ? 0.0 : d >= KD ? 1.0 : md.cum[cls][cp][b][d + KL];
                                const int n = cp + d + 1;
                                return (1 - e) * c * v / (1 + c * (v - 1)) + e * (1 - (n <= 0 ? 1.0 : n < Model::NL ? md.ormore[cls][n] : 0.0));
                            };
                            auto half = [&](int d) {
                                double s = 0;
                                for (int b = 0; b < NQB; ++b)
                                    if (nb[b] > 0) s += nb[b] * F(b, d);
                                return s >= 0.5 * m;
                            };
                            while (mid < KD && !half(mid)) ++mid;
                            while (mid > -cp && half(mid - 1)) --mid;
                            double O[5] = {}, E[5] = {}, V[5] = {}, D[5] = {}, x = 0, y = 0;
                            for (auto& r : o)
                                if (r.st == z && !r.cens && r.w > 0.5) ++O[std::clamp(r.d - mid, -2, 2) + 2];
                            for (int b = 0; b < NQB; ++b)
                                if (nb[b] > 0) {
                                    double last = 0;
                                    for (int k = 0; k < 5; ++k) {
                                        const double f = k == 4 ? 1.0 : F(b, mid + k - 2), p = std::clamp(f - last, 0.0, 1.0);
                                        last = f;
                                        E[k] += nb[b] * p;
                                        V[k] += nb[b] * p * (1 - p);
                                        D[k] += nb[b] * std::sqrt(p * (1 - p));
                                    }
                                }
                            for (int k = 0; k < 5; ++k) {
                                x += (O[k] - E[k]) * (O[k] - E[k]) - V[k];
                                y += D[k] * D[k] - V[k];
                            }
                            acc->D[pc][cp][0] += many * w * pz[z][q] * x;
                            acc->D[pc][cp][1] += many * w * pz[z][q] * y;
                        }
                        acc->D[pc][cp][2] += many * w;
                    }
                if (first.empty()) continue;  // this machine has not read the place
                C.assign(first.size() * 2 * Q, 0.0);
                K.share(&lk[i * Q], &lk[j * Q], step, ph_.data(), wt.data(), kind.data(), n, Q, C.data());
                // reads by strand, by what they show and by copy
                got.assign((size_t)2 * span * 2 * Q, 0.0);
                auto of = [&](int st, int d, int h) { return &got[(((size_t)st * span + d - low) * 2 + h) * Q]; };
                for (size_t k = 0; k < first.size(); ++k)
                    if (const TO& r = o[first[k]]; !r.cens)
                        for (int h = 0; h < 2; ++h) {
                            double* g = of(r.st, r.d, h);
                            for (int q = 0; q < nq; ++q) g[q] += C[(2 * k + h) * Q + q] * raw[k * step + (h ? j : i) * Q + q];
                        }
                for (size_t k = 0; k < first.size(); ++k)
                    if (const TO& r = o[first[k]]; !r.cens)
                        for (int h = 0; h < 2; ++h) {
                            const int s = (h ? b : a) - TG, d = r.d - s;
                            if (cp + s < 0) continue;
                            const int c2 = std::min(KC - 1, cp + s), m = std::clamp(cp + r.d, 0, Model::NL - 1);
                            const double e = md.lose[r.cls][c2][r.qb], g = e * md.lost[r.cls][m];
                            // What the machine shows of a length is learned from the repeats that have it in the reference, and from copies that have
                            // changed to it while the other copy has not. That both copies have changed in the same way is known by this law only: they
                            // teach it as far as the reference has no repeats of that length, or other machines tell the same
                            double say = 1;
                            if (a == b && a != TG) say = others ? std::max(gp.rare[pc][c2], others->post[a * TS + b]) : gp.rare[pc][c2];
                            if (say < 1e-3 || c2 * u < tract_min_len(u)) continue;
                            double out = 0, in = 0;
                            auto& E = acc->W[r.cls][c2][r.qb];
                            const double *cw = &C[(2 * k + h) * Q], *chance = &raw[k * step + (h ? j : i) * Q], *mine = of(r.st, r.d, h);
                            // the reads of the other copy with the same slip
                            const int d2 = d + (h ? a : b) - TG;
                            const double* others = d2 >= low && d2 <= high ? of(r.st, d2, 1 - h) : nullptr;
                            for (int q = 0; q < nq; ++q) {
                                const double wq = w * pz[r.st][q];
                                if (wq < 1e-3 * lw_) continue;
                                const double all = chance[q], came = say * wq * cw[q] * all * anew(mine[q] + (others ? others[q] : 0), all);
                                out += came * g / all;
                                if (d < -KL || d > KD) continue;
                                const double ww = came * std::max(1e-6 / all, 1 - g / all);
                                in += ww;
                                const double x = std::clamp((cm[r.st] + SHN[nd[q]]) / EFW + NEF / 2, 0.0, NEF - 1.001);
                                const int i0 = (int)x;
                                E[i0] += many * ww * (1 - x + i0);
                                E[i0 + 1] += many * ww * (x - i0);
                            }
                            if (in > 0) {
                                acc->K[r.cls][c2][r.qb][d + KL] += many * in;
                                if (yz) {
                                    const auto g = pull(md, r.cls, c2, r.qb, d, v0[r.st]);
                                    yz[r.st] += in * g[0];
                                    yz[2 + r.st] += in * g[1];
                                }
                            }
                            acc->M[r.cls][c2][r.qb] += many * out;
                            acc->G[r.cls][m] += many * out;
                        }
            }
    const double p0 = std::exp(lp[(size_t)zero * nc + zero] - tot);
    if (ns[0] && ns[1]) {
        const double w = others ? lw_ * others->own : lw_;
        acc->one[pc] += w * p0 * (1 - clean[TG]);
        acc->sites[pc] += w;
    }
    acc->ll += lw_ * (tot + level);
    for (int k = 0; k < 3; ++k) {
        const double b = br[k] + gp.extra[k == 2], t = lw_ * many / (1 + mt * b);
        if (k < 2) acc->T[pc][cp] += t * b;
        acc->more[k == 2][1] += t * mt;
    }
    return R;
}
// Repeats too long to be solved as sequence. o: length changes that the reads show, in units of the repeat. The machine, or the aligner, adds changes
// of its own, each further unit about three times as rare as the one before, to a share of the reads that differs between places and strands: it
// follows Beta(1/2, 5) and is summed over
inline TR score_long(const GPrior& gp, const std::vector<TO>& o, int cp, int ploidy, const std::array<double, 3>& br, double lost) {
    TR R;
    R.t.assign(TS * TS, NEG);
    const Branches tr(gp, NPC - 1, std::min(cp, KC - 1), br, ploidy);
    const auto& c = jeffreys();
    std::array<double, NJF> w;
    double z = 0;
    for (int j = 0; j < NJF; ++j) z += w[j] = std::pow(1 - c[j], 4.5);
    for (double& x : w) x = std::log(x / z);
    bool can[TS] = {}, phased = false;
    can[TG] = true;
    for (auto& x : o) {
        if (std::abs(x.d) <= TG) can[TG + x.d] = true;
        phased |= std::fabs(x.p - 0.5) > 1e-6;
    }
    auto see = [&](const TO& r, int s, double c) {
        const int k = std::abs(r.d - s);
        return (k ? c * 0.35 * std::pow(0.3, k - 1) : 1 - c) * r.w + (1 - r.w) * 0.05;
    };
    double lp[TS][TS], tot = NEG;
    for (int a = 0; a < TS; ++a)
        for (int b = 0; b < TS; ++b) {
            const int sa = a - TG, sb = b - TG;
            lp[a][b] = NEG;
            if (!can[a] || !can[b] || (!phased && b < a) || (ploidy == 1 && a != b) || cp + std::min(sa, sb) < 0) continue;
            double l = 0, u = 0;
            for (int st = 0; st < 2; ++st) {
                double x = NEG, y = NEG;
                for (int j = 0; j < NJF; ++j) {
                    double s = w[j], t = w[j];
                    for (auto& r : o)
                        if (r.st == st) {
                            const double A = see(r, sa, c[j]), B = see(r, sb, c[j]);
                            s += std::log(r.p * A + (1 - r.p) * B);
                            t += std::log(0.5 * (A + B));
                        }
                    x = lse(x, s);
                    y = lse(y, t);
                }
                l += x;
                u += y;
            }
            if (phased && a != b) l = lse(l + std::log1p(-lost), u + std::log(lost));  // phase can be wrong
            l += std::log(tr.pair(sa, sb) + (phased || sa == sb ? 0.0 : tr.pair(sb, sa)) + 1e-300);
            R.t[a * TS + b] = lp[a][b] = l;
            tot = lse(tot, l);
        }
    conclude(R, lp, tot, phased);
    return R;
}
inline double step0(int a) { return std::pow(0.45, a - 1) + 0.02 / a; }  // prior law of length changes: mostly one unit, with a long tail
static constexpr int NTURN = 7;
static constexpr double TURN[NTURN] = {0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.45};  // candidates for Model::turn
// br: length of the branches copy A, copy B and common to both, in substitutions per base; qg: share of A for every candidate of Model::turn
// w: weight among the repeats of its class and length that are used for learning; many: how many of the genome each of them stands for; cx: 12
// reference bases before and after the repeat
struct TLoc {
    uint8_t u, base, cp;
    int chunk = 0, pos = 0;
    double w = 1, many = 1, turns = 1;  // turns: see Phaser::lost
    std::array<double, 3> br{3.35e-4, 3.35e-4, 3.3e-4};
    std::array<float, NTURN> qg{};
    std::vector<TO> o;
    std::array<uint8_t, 24> cx{};
    std::array<double, 4> yz{};
    uint8_t mq = 6;  // class of the mapping quality of the reads
};
inline TR score_loc(const Model& md, const GPrior& gp, const TLoc& L, int ploidy, EMAcc* acc = nullptr, double* yz = nullptr,
                    const std::array<bool, TS>* also = nullptr, const Others* others = nullptr) {
    const double cm[2] = {md.context(L.u, L.base, L.cp, L.cx.data(), false), md.context(L.u, L.base, L.cp, L.cx.data(), true)};
    return score_tract(md, gp, L.o, L.u, L.base, L.cp, ploidy, cm, L.br, md.misphased(L.turns), acc, L.w, L.many, yz, also, nullptr, others);
}
// What several machines say of every pair of lengths of a repeat, each by its own law and with the chance that its reads belong elsewhere (lost: how
// likely that is for each pair); L: what each has read; prior: log-chance of every pair before any read; also: changes that some machine shows
struct Heard {
    std::vector<std::vector<double>> like, lost;
    std::vector<Told> told;
    std::vector<double> prior;
    std::array<bool, TS> also{};
    Heard(const std::vector<const Model*>& lab, const GPrior& gp, const std::vector<const TLoc*>& L, int ploidy, const std::array<bool, TS>* more = nullptr)
        : like(L.size()), lost(L.size()), told(L.size()) {
        if (more) also = *more;
        for (auto* l : L)
            for (auto& x : l->o)
                for (int a = 0; a < TS; ++a) also[a] |= speaks(x, a - TG);
        for (size_t m = 0; m < L.size(); ++m) {
            const TLoc& l = *L[m];
            if (l.o.empty()) continue;
            const Model& md = *lab[m];
            const double cm[2] = {md.context(l.u, l.base, l.cp, l.cx.data(), false), md.context(l.u, l.base, l.cp, l.cx.data(), true)};
            Told& t = told[m];
            score_tract(md, gp, l.o, l.u, l.base, l.cp, ploidy, cm, l.br, md.misphased(l.turns), nullptr, 1, 1, nullptr, &also, &t);
            if (prior.empty()) prior = t.prior;
            if (const double p = md.astray[l.mq]; p > 0) {
                double any = NEG;
                for (int i = 0; i < TS * TS; ++i)
                    if (t.like[i] > NEG) any = lse(any, t.like[i] + t.prior[i]);
                const double on = std::log1p(-p), off = std::log(p) + any;
                lost[m].assign(TS * TS, 0.0);
                for (int i = 0; i < TS * TS; ++i)
                    if (t.like[i] > NEG) {
                        const double x = lse(t.like[i] + on, off);
                        lost[m][i] = std::exp(off - x);
                        t.like[i] = x;
                    }
            }
            like[m] = std::move(t.like);
        }
    }
    // log-weights of all pairs by all machines but one, and their sum
    std::vector<double> all(int but, double& tot) const {
        std::vector<double> t = prior;
        for (size_t m = 0; m < like.size(); ++m)
            if ((int)m != but && !like[m].empty())
                for (int i = 0; i < TS * TS; ++i) t[i] = like[m][i] > NEG && t[i] > NEG ? t[i] + like[m][i] : NEG;
        tot = NEG;
        for (double x : t) tot = lse(tot, x);
        return t;
    }
};
// The length of a repeat as several machines tell it: L holds what each has read. What they say of a pair of lengths adds up. more: further changes to
// be considered
inline TR score_locs(const std::vector<const Model*>& lab, const GPrior& gp, const std::vector<TLoc>& L, int ploidy, const std::array<bool, TS>* more = nullptr,
                     std::vector<Told>* told = nullptr) {
    if (L.size() == 1 && !more) return score_loc(*lab[0], gp, L[0], ploidy);
    std::vector<const TLoc*> l;
    for (auto& x : L) l.push_back(&x);
    double tot;
    TR R;
    Heard H(lab, gp, l, ploidy, more);
    R.t = H.all(-1, tot);
    R.settle();
    if (told) *told = std::move(H.told);
    return R;
}
// Effects of single sites around the average behaviour of a repeat class: x(strand) = shared + own(strand). The shared part looks like a heterozygote
// when reads cannot be assigned to the two copies, so its law is the plainest one: normal, with one width that the bulk of the sites settles; it has
// no tail that could explain a variant away. A strand's own part can be told from any variant, and its law may have heavy tails
static constexpr int NW = Model::NW, NGH = 7;
static const double WID[NW] = {0.05, 0.18, 0.36, 0.72, 1.44},
                    GHX[NGH] = {-3.7504397177, -2.3667594107, -1.1544053948, 0, 1.1544053948, 2.3667594107, 3.7504397177},
                    GHW[NGH] = {0.000548268855972, 0.0307571239676, 0.240123178605,   0.457142857143,
                                0.240123178605,    0.0307571239676, 0.000548268855972};
struct SiteLaw {
    double sb = 0.36;
    std::array<double, NW> wo{0.80, 0.10, 0.06, 0.03, 0.01};
};  // start of the learning: most sites hardly deviate
typedef std::array<double, NSH * NSH> SitePairs;
// probability that a strand's effect falls on each point of the grid when the shared part is s, for every width of the own part
inline void own_law(double s, double (&o)[NW][NSH]) {
    for (int j = 0; j < NW; ++j) {
        double a = 0;
        for (int k = 0; k < NSH; ++k) {
            const double b = k + 1 < NSH ? 0.5 * (1 + std::erf((0.5 * (SHN[k] + SHN[k + 1]) - s) / WID[j] * 0.70710678)) : 1.0;
            o[j][k] = b - a;
            a = b;
        }
    }
}
inline SitePairs site_pairs(const SiteLaw& L) {
    SitePairs P;
    P.fill(0);
    double o[NW][NSH], m[NSH];
    for (int i = 0; i < NGH; ++i) {
        own_law(L.sb * GHX[i], o);
        for (int k = 0; k < NSH; ++k) {
            m[k] = 0;
            for (int j = 0; j < NW; ++j) m[k] += L.wo[j] * o[j][k];
        }
        for (int q = 0; q < NSH; ++q)
            for (int p = 0; p < NSH; ++p) P[q * NSH + p] += GHW[i] * m[q] * m[p];
    }
    return P;
}
// maximum likelihood of the law from sites counted by their pair of effects, with 20 more sites that follow the law L0; over-relaxed, because both
// kinds of parameters converge slowly otherwise
inline void learn_site_law(const SitePairs& n, const SiteLaw& L0, SiteLaw& L) {
    SitePairs c = site_pairs(L0);
    for (int k = 0; k < NSH * NSH; ++k) c[k] = 20 * c[k] + n[k];
    double o[NGH][NW][NSH], m[NGH][NSH];
    for (int i = 0; i < NGH; ++i) {
        own_law(L.sb * GHX[i], o[i]);
        for (int k = 0; k < NSH; ++k) {
            m[i][k] = 1e-300;
            for (int j = 0; j < NW; ++j) m[i][k] += L.wo[j] * o[i][j][k];
        }
    }
    double t = 0, v = 0, z = 0;
    std::array<double, NW> w{};
    for (int q = 0; q < NSH; ++q)
        for (int p = 0; p < NSH; ++p) {
            const double x = c[q * NSH + p];
            if (x < 1e-9) continue;
            double r[NGH], s = 0;
            for (int i = 0; i < NGH; ++i) s += r[i] = GHW[i] * m[i][q] * m[i][p];
            if (s <= 0) continue;
            t += x;
            for (int i = 0; i < NGH; ++i) {
                const double y = x * r[i] / s;
                v += y * GHX[i] * GHX[i];
                for (int j = 0; j < NW; ++j) w[j] += y * L.wo[j] * (o[i][j][q] / m[i][q] + o[i][j][p] / m[i][p]);
            }
        }
    L.sb = std::clamp(L.sb * std::pow(v / t, 0.9), 0.02, 1.5);
    for (int j = 0; j < NW; ++j) {
        w[j] = L.wo[j] * std::pow(w[j] / (2 * t) / std::max(L.wo[j], 1e-12), 1.8);
        z += w[j];
    }
    for (int j = 0; j < NW; ++j) L.wo[j] = w[j] / z;
}
// ridge regression of the site effects on the flanking bases, one per sequenced base; a site counts by the precision of its mean: 1 / (1/n + variance
// of the random part)
inline void fit_context(const std::vector<TLoc>& L, Model& md) {
    constexpr int F = Model::NK * Model::CF;
    const auto dot = loops().dot;
#pragma omp parallel for schedule(dynamic, 1)
    for (int s = 0; s < 4; ++s) {
        std::vector<double> M((size_t)F * F, 0.0), v(F, 0.0);
        std::map<int, std::array<double, 2>> g;
        auto each = [&](auto fn) {
            for (auto& x : L)
                if (x.u == 1 && x.cp <= 24) {
                    for (int z = 0; z < 2; ++z)
                        if ((z ? 3 - x.base : x.base) == s && x.yz[2 + z] > 1e-3 * x.w && x.w > 1e-3) {
                            const int pc = pair_class(1, x.base);
                            double t2 = md.sb[pc][x.cp] * md.sb[pc][x.cp];
                            for (int k = 0; k < NW; ++k) t2 += md.wo[pc][x.cp][k] * WID[k] * WID[k];
                            const double n = x.yz[2 + z] / x.w;
                            fn(x, z, md.context(1, x.base, x.cp, x.cx.data(), z) + x.yz[z] / x.yz[2 + z], x.w / (1 / n + t2 + 0.01));
                        }
                }
        };
        each([&](const TLoc& x, int, double y, double w) {
            auto& a = g[x.cp];
            a[0] += w * y;
            a[1] += w;
        });
        each([&](const TLoc& x, int z, double y, double w) {
            int f[2 * Model::CW + 3], j[2 * (2 * Model::CW + 3)];
            double h[2 * (2 * Model::CW + 3)];
            const int n = Model::ctx_feats(x.cx.data(), z, f);
            const auto [k, t] = Model::knot(x.cp);
            int m = 0;
            for (int i = 0; i < n; ++i)
                for (int o = 0; o < 2; ++o)
                    if (const double c = o ? t : 1 - t; c > 0) {
                        j[m] = (k + o) * Model::CF + f[i];
                        h[m++] = c;
                    }
            y -= g[x.cp][0] / g[x.cp][1];
            for (int a = 0; a < m; ++a) {
                v[j[a]] += w * h[a] * y;
                for (int b = 0; b < m; ++b) M[(size_t)j[a] * F + j[b]] += w * h[a] * h[b];
            }
        });
        // the penalty is the inverse variance of the weights, set by empirical Bayes: F / (|b|^2 + trace of the posterior covariance)
        const std::vector<double> M0 = M, v0 = v;
        double& lam = md.lam[s];
        for (int it = 0; it < 2; ++it) {
            M = M0;
            v = v0;
            for (int i = 0; i < F; ++i) M[(size_t)i * F + i] += lam;  // Cholesky
            for (int j = 0; j < F; ++j) {
                double* mj = &M[(size_t)j * F];
                const double d = std::sqrt(std::max(mj[j] - dot(mj, mj, j), 1e-9));
                mj[j] = d;
                for (int i = j + 1; i < F; ++i) {
                    double* mi = &M[(size_t)i * F];
                    mi[j] = (mi[j] - dot(mi, mj, j)) / d;
                }
            }
            for (int i = 0; i < F; ++i) {
                const double* mi = &M[(size_t)i * F];
                v[i] = (v[i] - dot(mi, v.data(), i)) / mi[i];
            }
            for (int i = F - 1; i >= 0; --i) {
                double e = v[i];
                for (int k = i + 1; k < F; ++k) e -= M[(size_t)k * F + i] * v[k];
                v[i] = e / M[(size_t)i * F + i];
            }
            double tr = 0;
            std::vector<double> x(F);
            for (int j = 0; j < F; ++j) {
                for (int i = j; i < F; ++i) {
                    const double* mi = &M[(size_t)i * F];
                    x[i] = ((i == j ? 1 : 0) - dot(mi + j, x.data() + j, i - j)) / mi[i];
                    tr += x[i] * x[i];
                }
            }
            double q = 0;
            for (double y : v) q += y * y;
            lam = std::clamp(F / (q + tr), 1.0, 1e7);
        }
        md.beta[s] = v;
    }
}

// A rate as a smooth function of the number of copies. x events in y trials at every copy number (odds: the curve is the log-odds, else the log of a
// Poisson rate); the curve bends as little as the data allow: from one copy number to the next its slope keeps three quarters of its value (so that
// it levels off where there are no data) and changes by a normal deviate of precision tau, which is learned along with it. th: the curve, start and
// result. Returns the log-chance of such a curve before any data, with the width that the data leave it (Laplace's approximation)
typedef std::array<double, KC> Curve;
template <class F>
double smooth_by(F see, Curve& th, double& tau) {
    const int n = KC - 1;
    static thread_local std::vector<double> H, B;
    auto h = [&](int i, int j) -> double& { return H[(size_t)i * n + j]; };
    static const double D[3] = {0.75, -1.75, 1};
    auto factor = [&] {
        H.assign((size_t)n * n, 0.0);
        for (int i = 0; i < n; ++i) {
            h(i, i) = see(i + 1, th[i + 1])[1] + 1e-6;
        }
        for (int k = 0; k + 2 < n; ++k)
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) h(k + a, k + b) += tau * D[a] * D[b];
        // Cholesky factor of a band matrix
        for (int i = 0; i < n; ++i)
            for (int j = std::max(0, i - 2); j <= i; ++j) {
                double s = h(i, j);
                for (int k = std::max(0, i - 2); k < j; ++k) s -= h(i, k) * h(j, k);
                if (i == j) h(i, i) = std::sqrt(std::max(s, 1e-12));
                else h(i, j) = s / h(j, j);
            }
    };
    auto solve = [&](std::vector<double>& b) {
        for (int i = 0; i < n; ++i) {
            for (int k = std::max(0, i - 2); k < i; ++k) b[i] -= h(i, k) * b[k];
            b[i] /= h(i, i);
        }
        for (int i = n; i-- > 0;) {
            for (int k = i + 1; k < std::min(n, i + 3); ++k) b[i] -= h(k, i) * b[k];
            b[i] /= h(i, i);
        }
    };
    for (int it = 0; it < 50; ++it) {
        factor();
        B.assign(n, 0.0);
        for (int i = 0; i < n; ++i) {
            B[i] = see(i + 1, th[i + 1])[0];
        }
        for (int k = 0; k + 2 < n; ++k) {
            const double d = D[0] * th[k + 1] + D[1] * th[k + 2] + th[k + 3];
            for (int a = 0; a < 3; ++a) B[k + a] -= tau * D[a] * d;
        }
        solve(B);
        double top = 0;
        for (double v : B) top = std::max(top, std::fabs(v));
        const double f = top > 1 ? 1 / top : 1;
        for (int i = 0; i < n; ++i) th[i + 1] = std::clamp(th[i + 1] + f * B[i], -30.0, 30.0);
        if (top < 1e-6) break;
    }
    factor();
    double q = 0, e = 0.5 * (n - 2) * std::log(tau);
    for (int i = 0; i < n; ++i) e -= std::log(h(i, i));
    for (int k = 0; k + 2 < n; ++k) {
        const double d = D[0] * th[k + 1] + D[1] * th[k + 2] + th[k + 3];
        q += d * d;
        e -= 0.5 * tau * d * d;
        B.assign(n, 0.0);
        for (int a = 0; a < 3; ++a) B[k + a] = D[a];
        solve(B);
        for (int a = 0; a < 3; ++a) q += D[a] * B[k + a];
    }
    tau = std::clamp((n - 2) / q, 1.0, 1e5);
    th[0] = th[1];
    return e;
}
// see: slope and curvature of the log-likelihood at one copy number; here for x events in y trials
inline double smooth_curve(const Curve& x, const Curve& y, bool odds, Curve& th, double& tau) {
    return smooth_by([&](int c, double t) {
        const double r = odds ? sigm(t) : std::exp(t);
        return std::array<double, 2>{x[c] - y[c] * r, y[c] * (odds ? r * (1 - r) : r)};
    }, th, tau);
}
// reads that show more than the change k (counted from the smallest one)
inline double A_far(const EMAcc& A, int s, int c, int k) {
    double x = 0;
    for (int b = 0; b < NQB; ++b)
        for (int j = k + 1; j < KR; ++j) x += A.K[s][c][b][j];
    return x;
}
// The law of what a read shows, at an average site: the log-odds that it shows at most c + t copies of c are one smooth function of c for every t, for
// all reads and then for each quality stratum; the effects at the sites of the reads are known and enter as they are
inline double odds_rows(const EMAcc& A, Model& md) {
    std::array<double, NCL> sum{};
    static const std::array<double, NEF> EX = [] {
        std::array<double, NEF> x;
        for (int i = 0; i < NEF; ++i) x[i] = std::exp((i - NEF / 2) * EFW);
        return x;
    }();
#pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < NCL; ++s) {
        std::vector<std::array<std::array<double, NEF>, KC>> W(NQB + 1);
        std::vector<std::array<Curve, NQB + 1>> X(KR - 1), th(KR - 1);
        for (auto& w : W)
            for (auto& v : w) v.fill(0);
        for (auto& x : X)
            for (auto& v : x) v.fill(0);
        for (int c = 1; c < KC; ++c)
            for (int b = 0; b < NQB; ++b) {
                for (int e = 0; e < NEF; ++e) {
                    W[b][c][e] = A.W[s][c][b][e];
                    W[NQB][c][e] += W[b][c][e];
                }
                double t = 0;
                for (int k = 0; k < KR - 1; ++k) {
                    X[k][b][c] = t += A.K[s][c][b][k];
                    X[k][NQB][c] += t;
                }
            }
        for (int k = 0; k < KR - 1; ++k) {
            const int t = k - KL;
            // n reads more, at average sites, with chance p; no read shows less than nothing
            auto fit = [&](int b, const Curve& p, const Curve& n) {
                sum[s] += smooth_by([&](int c, double z) {
                    std::array<double, 2> g{0, 0};
                    if (c + t < 0) return g;
                    const double f = std::exp(-z);
                    double y = 0, v = 0;
                    for (int e = 0; e < NEF; ++e) {
                        const double r = 1 / (1 + f * EX[e]);
                        y += W[b][c][e] * r;
                        v += W[b][c][e] * r * (1 - r);
                    }
                    const double r = 1 / (1 + f);
                    g[0] = X[k][b][c] - y + n[c] * (p[c] - r);
                    g[1] = v + n[c] * r * (1 - r);
                    return g;
                }, th[k][b], md.bends[s][b][k]);
            };
            // two slips at the starting law, spread over all copy numbers: samples too small to show any still leave them possible
            Curve p, n;
            for (int c = 0; c < KC; ++c) {
                const double e = md.slip0[s][c], q = std::clamp(md.cum[s][c][0][k], 1e-7, 1 - 1e-7);
                p[c] = t < md.bias[s][c] ? e / 2 * std::pow(0.3, md.bias[s][c] - t - 1) : 1 - e / 2 * std::pow(0.3, t - md.bias[s][c]);
                n[c] = 2.0 / (KC - 1) / e;
                th[k][NQB][c] = std::log(q / (1 - q));
            }
            // nothing seen beyond this change: the starting law
            double seen = 0;
            for (int c = 1; c < KC; ++c) seen += t < md.bias[s][c] ? X[k][NQB][c] : A_far(A, s, c, k);
            if (seen < 1e-3) {
                for (int c = 0; c < KC; ++c) { const double pc = std::clamp(p[c], 1e-12, 1.0 - 1e-12); th[k][NQB][c] = std::log(pc / (1.0 - pc)); }
                for (int b = 0; b < NQB; ++b) th[k][b] = th[k][NQB];
                continue;
            }
            fit(NQB, p, n);
            for (int c = 0; c < KC; ++c) p[c] = sigm(th[k][NQB][c]);
            n.fill(20);
            for (int b = 0; b < NQB; ++b) {
                th[k][b] = th[k][NQB];
                fit(b, p, n);
            }
        }
        for (int c = 1; c < KC; ++c)
            for (int b = 0; b < NQB; ++b) {
                double last = 0;
                for (int k = 0; k < KR; ++k) {
                    const double v = k == KR - 1 ? 1.0 : c + k - KL < 0 ? 0.0 : std::max(last, sigm(th[k][b][c]));
                    md.slip[s][c][b][k] = std::max(v - last, c + k - KL < 0 ? 0.0 : 1e-12);
                    last = v;
                }
            }
    }
    return std::accumulate(sum.begin(), sum.end(), 0.0);
}
// Reads that lose count: their share is a smooth function of the number of copies, for all reads and then for each quality stratum; what they show is
// one law per class. Two of them at the starting share, spread over all copy numbers, and five that show every number alike keep both possible
static constexpr double LOSE0 = 1e-3;
inline double lose_rows(const EMAcc& A, Model& md) {
    static const double wt[4] = {1, 0.5, 0.2, 0.05};
    double sum = 0;
    for (int s = 0; s < NCL; ++s) {
        Curve X, Y, th;
        std::array<Curve, NQB> x, y;
        X.fill(0);
        Y.fill(0);
        for (int c = 1; c < KC; ++c) {
            double e = 0;
            for (int b = 0; b < NQB; ++b) {
                x[b][c] = y[b][c] = A.M[s][c][b];
                for (double v : A.K[s][c][b]) y[b][c] += v;
                X[c] += x[b][c];
                Y[c] += y[b][c];
                e += md.lose[s][c][b] / NQB;
            }
            e = std::clamp(e, 1e-7, 1 - 1e-7);
            th[c] = std::log(e / (1 - e));
            X[c] += 2.0 / (KC - 1);
            Y[c] += 2.0 / (KC - 1) / LOSE0;
        }
        sum += smooth_curve(X, Y, true, th, md.bendl[s][NQB]);
        for (int b = 0; b < NQB; ++b) {
            for (int c = 1; c < KC; ++c) {
                x[b][c] += 20 * sigm(th[c]);
                y[b][c] += 20;
            }
            Curve t = th;
            sum += smooth_curve(x[b], y[b], true, t, md.bendl[s][b]);
            for (int c = 0; c < KC; ++c) md.lose[s][c][b] = sigm(t[c]);
        }
        auto& g = md.lost[s];
        double z = 0;
        for (int n = 0; n < Model::NL; ++n) {
            g[n] = 5.0 / Model::NL;
            for (int k = std::max(0, n - 3); k <= std::min(Model::NL - 1, n + 3); ++k) g[n] += wt[std::abs(k - n)] / 2.5 * A.G[s][k];
            z += g[n];
        }
        for (double& v : g) v /= z;
    }
    return sum;
}
// The laws that make what has been counted most likely. Returns how probable all their curves are by themselves, as a logarithm
inline double m_step(const EMAcc& A, Model& md, GPrior& gp, bool update_alike = true) {
    static const double wt[4] = {1, 0.5, 0.2, 0.05};
    double curves = odds_rows(A, md) + lose_rows(A, md);
    for (int s = 0; s < NPC; ++s) md.pi_one[s] = (A.one[s] + 0.01) / (A.sites[s] + 100);  // repeats where errors pile up on one strand
    if (update_alike)
        for (int s = 0; s < NPC; ++s) {
            double t[3] = {};
            for (int c = 1; c < KC; ++c)
                for (int k = 0; k < 3; ++k) t[k] += A.D[s][c][k];
            const double all = std::clamp(t[0] / std::max(1e-9, t[1]), 0.0, 0.5);
            for (int c = 1; c < KC; ++c) {
                double x = 0, y = 0, n = 0;
                for (int dc = -3; dc <= 3; ++dc)
                    if (c + dc >= 1 && c + dc < KC) {
                        x += wt[std::abs(dc)] * A.D[s][c + dc][0];
                        y += wt[std::abs(dc)] * A.D[s][c + dc][1];
                        n += wt[std::abs(dc)] * A.D[s][c + dc][2];
                    }
                const double g = n > 0 ? 20 * y / n : 1.0;  // twenty strands more that follow the class
                md.alike[s][c] = std::clamp((x + g * all) / (y + g), 0.0, 0.5);
            }
            md.alike[s][0] = md.alike[s][1];
        }
    // Site effects of a class at each copy number, learned from the neighbouring copy numbers and drawn towards the law of the whole class, which is
    // drawn towards a generic one
    for (int s = 0; s < NPC; ++s) {
        auto law = [&](int c) {
            SiteLaw L;
            L.sb = md.sb[s][c];
            L.wo = md.wo[s][c];
            return L;
        };
        auto put = [&](int c, const SiteLaw& L) {
            md.sb[s][c] = L.sb;
            md.wo[s][c] = L.wo;
        };
        SitePairs n;
        n.fill(0);
        for (int c = 1; c < KC; ++c)
            for (int k = 0; k < NSH * NSH; ++k) n[k] += A.S[s][c][k];
        SiteLaw all = law(0);
        learn_site_law(n, SiteLaw(), all);
        put(0, all);
        for (int c = 1; c < KC; ++c) {
            put(c, all);
            auto& P = md.pair[s][c];
            P = site_pairs(all);
            double z = 0;
            for (double x : P) z += x;
            for (double& x : P) x /= z;
        }
    }
    for (int s = 0; s < NPC; ++s) {
        // Changes seen on the branches against their length, as far as a branch can still show a change. The rate of single steps is a smooth
        // function of the number of copies, and so is the ratio of the rates of changes by k and by k - 1 units: long repeats change in larger steps.
        // Two pseudo-events per curve, spread over all copy numbers, draw it towards its start: the starting law, or the ratio before. A change never
        // seen in the calibration loci thus stays possible
        // g, g0: rate of the changes by k - 1 units, now and before this step
        Curve g, g0, th;
        g.fill(1);
        g0.fill(1);
        th.fill(std::log(step0(2) / step0(1)));
        for (int k = 1; k <= TG; ++k) {
            Curve x, y, t;
            x.fill(0);
            y.fill(0);
            for (int c = 1; c < KC; ++c) {
                const int b = std::min(c + k, KC - 1);
                const double Na = gp.N[s][c], Nb = gp.N[s][b], N2 = std::sqrt(Na * Nb) * g[c];
                x[c] = A.H[s][c][TG + k];
                y[c] = N2 * A.T[s][c] / Na;
                if (c + k < KC) {
                    x[c] += A.H[s][b][TG - k];
                    y[c] += N2 * A.T[s][b] / Nb;
                }
                {
                    const double e = 2.0 / (KC - 1);
                    x[c] += e;
                    y[c] += e / (k == 1 ? gp.rho0[s][c] : std::exp(th[c]));
                }
                t[c] = std::log(gp.rho[s][c][TG + k] / g0[c]);
            }
            for (int c = 1; c < KC; ++c) g0[c] = gp.rho[s][c][TG + k];
            curves += smooth_curve(x, y, false, t, md.bendm[s][k]);
            for (int c = 1; c < KC; ++c) gp.rho[s][c][TG + k] = g[c] *= std::exp(t[c]);
            if (k > 1) th = t;
        }
        gp.derive(s);
    }
    // one change ahead, at a twentieth of the average length of the private branches
    for (int k = 0; k < 2; ++k) gp.extra[k] = (A.more[k][0] + 1) / (A.more[k][1] + 20 / gp.mu[0]);
    for (int s = 0; s < NCL; ++s)
        for (int c = 1; c < KC; ++c) {
            const int p = pair_class(unit_of(s), s);
            md.pi_rep[s][c] = gp.one(p, c) / (1 + gp.m[p][c] * (gp.mu[0] + gp.mu[1]));
        }
    md.summarize();
    return curves;
}
// Odds that a repeat of c units of u bases has changed on one of two human genomes since they parted, 6.7e-4 substitutions per base ago: 1/900 for four
// bases, and one half for long repeats, less than they really show, so that slips are not taken for changes from the start
inline double changed(int u, int c) { return 1 / (std::exp(-0.85 * (c - 12 * std::pow(u, -0.3))) + 2); }
inline double usual_slips(const Model& md, int s, int c) {
    return (6 * std::pow(md.go_base, 0.7) + 0.004) * std::exp(0.2 * (std::max(4, c) - 4) / std::sqrt(unit_of(s)));
}
// runs of C or G change like repeats of two bases
inline int pace(int cls) { return cls == 1 || cls == 2 ? 2 : unit_of(cls); }
// Share of the reads that slip at the start: the usual one, or what the reads of a typical repeat show if that is more, or, for a quiet start, less
inline double start(const Model& md, int s, int c, bool quiet) {
    const double o = usual_slips(md, s, c);
    return std::clamp(o / (1 + o), md.scatter[s][c].least, quiet ? md.scatter[s][c].most : 1.0);
}
// A machine that shows long repeats too short makes nearly all of them seem to have changed. Learning that starts from a machine without a bias would
// never leave this reading. But the bias is the same at all places, a function of the true number of copies alone, while changes differ from place to
// place. This function is found for all lengths of a class at once, as the most likely path. What the middle read of a strand shows is what the machine
// makes of the length that the reference has, or of another one: how many repeats of a length have changed is taken as it fits best, and so is how many
// of these by any number of copies rather than by the starting law. From length to length the bias stays, falls by one or rises by one. A change of its
// pace is as rare as such changes are found to be in all classes together, and where nothing is seen it goes on as before.
// In the same way the reads of a strand scatter in the typical repeat as the machine makes them. Learning that starts from a machine that hardly errs
// lays the scatter on the sites, and with it the changes that both copies have
inline void find_bias(const std::vector<TLoc>& L, Model& md, const GPrior& gp, bool quiet) {
    static const double wt[3] = {1, 0.5, 0.2};
    struct Seen {
        std::map<int, double> n;  // strands by what the middle read shows, in copies more than the reference has; between two numbers: half for either
        double w = 0, w2 = 0;
        const std::array<double, TS>* step = nullptr;
    };
    std::array<std::array<Seen, KC>, NCL> at;
    // share of the reads of a place and strand that differ from the middle one, and that with one more such read
    typedef std::array<Weighted, 2> Off;
    std::vector<std::array<Off, KC>> off(NCL), own(NCL);  // with the neighbouring lengths, and without
    for (auto& x : L)
        for (int z : {0, 1}) {
            std::vector<int> v;
            for (auto& r : x.o)
                if (r.st == z && !r.cens && r.w > 0.5) v.push_back(r.d);
            if (v.size() < 3) continue;
            std::sort(v.begin(), v.end());
            const int s = slip_class(x.u, x.base, z), a = v[(v.size() - 1) / 2], b = v[v.size() / 2];
            const double w = x.w * x.many, n = (double)v.size(), k = n - std::count(v.begin(), v.end(), b);
            const std::array<double, 2> e{k / n, (k + 1) / (n + 1)};
            Seen& y = at[s][x.cp];
            y.n[a] += w / 2;
            y.n[b] += w / 2;
            y.w += w;
            y.w2 += w * w;
            y.step = &gp.step[pair_class(x.u, x.base)][x.cp];
            for (int d = -2; d <= 2; ++d)
                for (int i : {0, 1})
                    if (x.cp + d >= 1 && x.cp + d < KC) off[s][x.cp + d][i].push_back({e[i], w * wt[std::abs(d)]});
            for (int i : {0, 1}) own[s][x.cp][i].push_back({e[i], w});
        }
    constexpr int NB = KL + KD + 1, NP = 3;  // bias from -KL to KD; pace -1, 0, 1
    typedef std::array<std::array<double, NP>, NB> Score;
    std::vector<std::vector<Score>> G(NCL, std::vector<Score>(KC));
    const double r = 0.3;
#pragma omp parallel for schedule(dynamic) collapse(2)
    for (int s = 0; s < NCL; ++s)
        for (int c = 1; c < KC; ++c) {
            // where few are that long, those nearest in length stand in
            Off& f = off[s][c];
            if (f[0].size() < 5) {
                f = own[s][c];
                for (int d = 1; d < KC && f[0].size() < 5; ++d)
                    for (int z : {c - d, c + d})
                        for (int i : {0, 1})
                            if (z >= 1 && z < KC) f[i].insert(f[i].end(), own[s][z][i].begin(), own[s][z][i].end());
            }
            md.scatter[s][c] = {};
            if (!f[0].empty()) md.scatter[s][c] = {std::min(weighted_median(f[0]), 0.9), std::min(weighted_median(f[1]), 0.9)};
            const Seen& y = at[s][c];
            for (auto& x : G[s][c]) x.fill(0);
            if (!(y.w > 0)) continue;
            const double e = start(md, s, c, quiet);
            auto near = [&](int k) { return (k ? e / 2 * (1 - r) * std::pow(r, std::abs(k) - 1) : 1 - e) + 1e-6; };
            const double once = y.w / y.w2 / 2;  // a place counts once, although both strands show its change
            for (int b = std::max(0, KL - c); b < NB; ++b)
                for (int p = 0; p < NP; ++p) {
                    std::vector<std::array<double, 3>> t;
                    for (auto& [d, w] : y.n) {
                        double f = 0;
                        for (int k = -TG; k <= TG; ++k)
                            if (k && (*y.step)[TG + k] > 0) f += (*y.step)[TG + k] * near(d - (b - KL) - k * p);
                        t.push_back({w * once, near(d - (b - KL)), f});
                    }
                    double best = NEG;
                    for (double any : {0.02, 0.15, 0.5, 0.9})
                        for (double same : {0.03, 0.1, 0.25, 0.45, 0.65, 0.8, 0.9, 0.97}) {
                            double l = 0;
                            for (auto& x : t) l += x[0] * std::log(same * x[1] + (1 - same) * ((1 - any) * x[2] + any / (c + KD + 1)));
                            best = std::max(best, l);
                        }
                    G[s][c][b][p] = best;
                }
        }
    // the most likely path of every class, for a given price of a change of pace; returns how many there are
    auto path = [&](double price) {
        int bends = 0;
        for (int s = 0; s < NCL; ++s) {
            Score S, N;
            for (auto& x : S) x.fill(NEG);
            S[KL][1] = 0;
            std::vector<std::array<std::array<uint8_t, NP>, NB>> from(KC);
            for (int c = 1; c < KC; ++c) {
                for (int b = 0; b < NB; ++b)
                    for (int p = 0; p < NP; ++p) {
                        N[b][p] = NEG;
                        const int a = b - (p - 1);
                        if (a < 0 || a >= NB || b < KL - c) continue;
                        for (int q = 0; q < NP; ++q)
                            if (const double t = S[a][q] - price * std::abs(p - q) + G[s][c][b][p]; t > N[b][p]) N[b][p] = t, from[c][b][p] = (uint8_t)q;
                    }
                S = N;
            }
            int b = KL, p = 1;
            for (int i = 0; i < NB; ++i)
                for (int q = 0; q < NP; ++q)
                    if (S[i][q] > S[b][p]) b = i, p = q;
            for (int c = KC - 1; c > 0; --c) {
                md.bias[s][c] = b - KL;
                const int q = from[c][b][p];
                bends += std::abs(p - q);
                b -= p - 1;
                p = q;
            }
            md.bias[s][0] = 0;
        }
        return bends;
    };
    for (int n = 0;;) {
        const int m = path(std::log((2.0 * NCL * (KC - 1) + 1) / (n + 1)));
        if (m <= n) break;
        n = m;
    }
}
// Starting laws of the EM, which also hold where a sample shows nothing; they follow what whole human genomes show on all kinds of machines. A slip
// becomes likelier with every copy, the less so the longer the unit, from a level that goes with the gap rate of this sample outside repeats; a
// little of it is made before sequencing. Changes grow with every copy until most repeats of a kind have changed, the sooner the longer the unit.
// Where the reads of the typical repeat scatter more than that, or less for a quiet start, the EM starts from what they show
inline void init_slip(Model& md, GPrior& gp, bool quiet = false) {
    const SiteLaw s0;
    const SitePairs p0 = site_pairs(s0);
    for (int s = 0; s < NCL; ++s)
        for (int c = 0; c < KC; ++c) {
            const double o = usual_slips(md, s, c), e0 = o / (1 + o), r = 0.3, e = start(md, s, c, quiet);
            const int m = std::clamp(md.bias[s][c], -c, KD), up = KD - m, dn = c + m;
            for (int b = 0; b < NQB; ++b) {
                auto& K = md.slip[s][c][b];
                K.fill(0);
                for (int d = 1; d <= up; ++d) K[KL + m + d] = e / 2 * std::pow(r, d - 1) * (d < up ? 1 - r : 1);
                for (int d = 1; d <= dn; ++d) K[KL + m - d] = e / 2 * std::pow(r, d - 1) * (d < dn ? 1 - r : 1);
                double z = 0;
                for (double v : K) z += v;
                K[KL + m] = 1 - z;
            }
            md.slip0[s][c] = e0;
            md.lose[s][c].fill(LOSE0);
            const double p = changed(pace(s), c);
            md.pi_rep[s][c] = p / (1 + p);
        }
    for (auto& g : md.lost) g.fill(1.0 / Model::NL);
    for (int s = 0; s < NPC; ++s)
        for (int c = 0; c < KC; ++c) {
            md.sb[s][c] = s0.sb;
            md.wo[s][c] = s0.wo;
            md.pair[s][c] = p0;
            double z = 0;
            for (int k = 1; k <= TG; ++k) z += 2 * step0(k);
            for (int k = 1; k <= TG; ++k) gp.rho[s][c][TG + k] = changed(s == 0 ? 1 : std::max(2, s), c) * step0(k) / z / 6.7e-4;
            gp.rho0[s][c] = gp.rho[s][c][TG + 1];
            if (gp.N[s][c] <= 0) gp.N[s][c] = 1;
        }
    for (int s = 0; s < NPC; ++s) gp.derive(s);
    md.summarize();
}
}  // namespace hap
