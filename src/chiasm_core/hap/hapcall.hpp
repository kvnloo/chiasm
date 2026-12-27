#pragma once
#include "hapcore.hpp"
namespace hap {

// read evidence of one call. wa, wa2, wr: reads (weighted by mapping confidence) with the first and the second alternative and with the reference;
// na, na2, nr: their numbers; s0, s1: forward and reverse reads of an alternative
struct Feat {
    float wa = 0, wa2 = 0, wr = 0, ld = 0, vaf = 0, vaf1 = 0, vaf2 = 0, ka = 0, kr = 0, mqa = 0, mqr = 0, cla = 0;
    int na = 0, na2 = 0, nr = 0, s0_alt = 0, s1_alt = 0, s0_alt2 = 0, s1_alt2 = 0;
    // takes over what is written to the record
    void count(const Feat& f) {
        na = f.na;
        na2 = f.na2;
        nr = f.nr;
        s0_alt = f.s0_alt;
        s1_alt = f.s1_alt;
        s0_alt2 = f.s0_alt2;
        s1_alt2 = f.s1_alt2;
        vaf = f.vaf;
        vaf1 = f.vaf1;
        vaf2 = f.vaf2;
    }
    void swap_alts() {
        std::swap(wa, wa2);
        std::swap(vaf1, vaf2);
        std::swap(na, na2);
        std::swap(s0_alt, s0_alt2);
        std::swap(s1_alt, s1_alt2);
    }
};
struct Call {
    int tid = 0;
    int32_t pos = 0;  // 0-based VCF position
    int successor = INT32_MAX;  // next cut on a carrying chromosome
    std::string ref;
    std::vector<std::string> alt;
    int g0 = 0, g1 = 0;  // genotype allele indices
    double qual = 0, gq = 0;
    int dp = 0, ploidy = 2;
    Feat ft;
    double origin = -50;  // origin: log-odds that the call is a difference of a foreign copy
    std::vector<int> pl;  // posterior of every genotype in the order of the VCF format, on the Phred scale, relative to the best one
};
// log-probabilities to the Phred scale of the VCF format
inline std::vector<int> phred(const std::vector<double>& v) {
    const double m = *std::max_element(v.begin(), v.end());
    std::vector<int> r;
    for (double x : v) r.push_back((int)std::lround(std::min(999.0, -10 / 2.302585092994046 * (x - m))));
    return r;
}

// ---------------------------------------------------------------- local de Bruijn assembly
struct Asm {
    struct Edge {
        int to;
        int w;
        bool ref;
    };
    std::vector<std::string_view> km;
    std::vector<std::vector<Edge>> out;
    std::unordered_map<std::string_view, int> id;
    int node(std::string_view v) {
        auto it = id.find(v);
        if (it != id.end()) return it->second;
        int k = (int)km.size();
        id.emplace(v, k);
        km.push_back(v);
        out.emplace_back();
        return k;
    }
    void edge(int a, int b, bool ref) {
        for (auto& e : out[a])
            if (e.to == b) {
                if (ref) e.ref = true;
                else e.w++;
                return;
            }
        out[a].push_back({b, ref ? 0 : 1, ref});
    }
};
inline std::string revc(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (auto& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
inline bool assemble_dir(const std::string& ref, const std::vector<std::string>& frags, int k, int minw, int maxpaths,
                         std::vector<std::string>& haps) {
    const int L = (int)ref.size();
    if (L < k + 2) return false;
    {
        std::unordered_map<std::string_view, int> seen;
        for (int i = 0; i + k <= L; ++i)
            if (!seen.emplace(std::string_view(ref.data() + i, k), i).second) return false;
    }
    Asm g;
    g.km.reserve(4096);
    int prev = -1, src = -1, snk = -1;
    for (int i = 0; i + k <= L; ++i) {
        int a = g.node(std::string_view(ref.data() + i, k));
        if (i == 0) src = a;
        if (prev >= 0) g.edge(prev, a, true);
        prev = a;
        snk = a;
    }
    for (const auto& f : frags) {
        if ((int)f.size() < k + 1) continue;
        int p = -1;
        for (int i = 0; i + k <= (int)f.size(); ++i) {
            int a = g.node(std::string_view(f.data() + i, k));
            if (p >= 0) g.edge(p, a, false);
            p = a;
        }
    }
    int V = (int)g.km.size();
    // prune light chains
    std::vector<int> indeg(V, 0);
    for (int v = 0; v < V; ++v)
        for (auto& e : g.out[v]) indeg[e.to]++;
    std::vector<std::vector<Asm::Edge>> o2(V);
    std::vector<std::vector<int>> in(V);
    for (int v = 0; v < V; ++v)
        for (auto& e : g.out[v]) in[e.to].push_back(v);
    {  // chain = maximal unbranched path of non-ref edges; keep if max weight >= minw
        std::vector<std::vector<char>> keep(V), seen(V);
        for (int v = 0; v < V; ++v) {
            keep[v].assign(g.out[v].size(), 0);
            seen[v].assign(g.out[v].size(), 0);
        }
        for (int v = 0; v < V; ++v)
            for (size_t x = 0; x < g.out[v].size(); ++x) {
                if (seen[v][x]) continue;
                bool start = (indeg[v] != 1 || g.out[v].size() != 1);
                if (!start) continue;
                std::vector<std::pair<int, int>> ch;
                int a = v;
                int b = (int)x;
                int mx = 0;
                bool rf = false;
                while (true) {
                    seen[a][b] = 1;
                    ch.push_back({a, b});
                    auto& e = g.out[a][b];
                    mx = std::max(mx, e.w);
                    rf |= e.ref;
                    int c = e.to;
                    if (indeg[c] != 1 || g.out[c].size() != 1) break;
                    if (seen[c][0]) break;
                    a = c;
                    b = 0;
                }
                if (mx >= minw || rf)
                    for (auto& pr : ch) keep[pr.first][pr.second] = 1;
            }
        for (int v = 0; v < V; ++v)
            for (size_t x = 0; x < g.out[v].size(); ++x)
                if (keep[v][x] || g.out[v][x].ref) o2[v].push_back(g.out[v][x]);
    }
    // reachability
    std::vector<char> f(V, 0), r(V, 0);
    std::vector<int> st{src};
    f[src] = 1;
    while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        for (auto& e : o2[v])
            if (!f[e.to]) {
                f[e.to] = 1;
                st.push_back(e.to);
            }
    }
    std::vector<std::vector<int>> in2(V);
    for (int v = 0; v < V; ++v)
        for (auto& e : o2[v]) in2[e.to].push_back(v);
    st = {snk};
    r[snk] = 1;
    while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        for (int u : in2[v])
            if (!r[u]) {
                r[u] = 1;
                st.push_back(u);
            }
    }
    std::vector<int> deg(V, 0);
    int nk = 0;
    for (int v = 0; v < V; ++v)
        if (f[v] && r[v]) {
            ++nk;
            for (auto& e : o2[v])
                if (f[e.to] && r[e.to]) deg[e.to]++;
        }
    std::vector<int> topo;
    st.clear();
    for (int v = 0; v < V; ++v)
        if (f[v] && r[v] && deg[v] == 0) st.push_back(v);
    while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        topo.push_back(v);
        for (auto& e : o2[v])
            if (f[e.to] && r[e.to] && --deg[e.to] == 0) st.push_back(e.to);
    }
    if ((int)topo.size() != nk) return false;  // cycle
    struct P {
        double s;
        int v, k;
    };
    std::vector<std::vector<P>> best(V);
    best[src].push_back({0, -1, -1});
    for (int v : topo) {
        auto& bv = best[v];
        if (bv.empty()) continue;
        std::stable_sort(bv.begin(), bv.end(), [](const P& a, const P& b) { return a.s > b.s; });
        if ((int)bv.size() > maxpaths) bv.resize(maxpaths);
        double tot = 0;
        for (auto& e : o2[v])
            if (f[e.to] && r[e.to]) tot += e.w + 0.1;
        for (auto& e : o2[v])
            if (f[e.to] && r[e.to]) {
                double c = std::log((e.w + 0.1) / tot);
                for (int i = 0; i < (int)bv.size(); ++i) best[e.to].push_back({bv[i].s + c, v, i});
            }
    }
    for (int i = 0; i < (int)best[snk].size(); ++i) {
        std::string s;
        int v = snk, kk = i;
        std::string tail;
        while (v != src) {
            tail.push_back(g.km[v].back());
            auto& p = best[v][kk];
            v = p.v;
            kk = p.k;
        }
        std::reverse(tail.begin(), tail.end());
        s = std::string(g.km[src]) + tail;
        haps.push_back(std::move(s));
    }
    return true;
}

// always assembled in the orientation whose reference sequence sorts first, so both strands of a genome give the same haplotypes
inline bool assemble(const std::string& ref, const std::vector<std::string>& frags, int k, int minw, int maxpaths, std::vector<std::string>& haps) {
    const std::string rc = revc(ref);
    const bool turn = rc < ref;
    std::vector<std::string> f;
    f.reserve(frags.size());
    for (auto& x : frags) f.push_back(turn ? revc(x) : x);
    std::sort(f.begin(), f.end());
    if (!assemble_dir(turn ? rc : ref, f, k, minw, maxpaths, haps)) return false;
    if (turn)
        for (auto& h : haps) h = revc(h);
    return true;
}

// ---------------------------------------------------------------- confined-artifact evidence
// d = log P(read | alt) - log P(read | ref); rev: 0 forward, 1 reverse, 2 both strands agree; w: probability that the read belongs here; clip: a part
// of the read did not align; h = log P(this difference and its quality | a place where every read is wrong) - log P(read | ref)
struct ObsR {
    double d;
    uint8_t rev;
    int dend;
    uint64_t fam;
    double w = 1;
    bool clip = false;
    double h = 0;
};
// a second population of reads mixed in at a small unknown fraction c ~ Beta(1, b): log Bayes factor of "k of n reads come from it" against "none
// do", s = summed log-ratio of those k reads
inline double stray(double s, double k, double n, double b) { return s + lbeta(k + 1, n - k + b) - lbeta(1, b); }
// Error-prone place: behind some sequences the machine errs in a fraction c ~ Beta(1, b) of the reads, on the strand that reads the sequence in this
// direction and hardly ever on the other. These errors look like errors anywhere: their qualities are as low. A difference carried by good bases, or
// by both strands, is therefore no such place; one carried by poor bases of one strand most likely is. b: learned from the sample
struct Hot {
    double k[2] = {0, 0}, n[2] = {0, 0}, s[2] = {0, 0};
    // a base that both mates of a molecule show is no error of this kind
    void add(const ObsR& x) {
        if (x.rev > 1) return;
        n[x.rev] += x.w;
        if (x.d > 0) {
            k[x.rev] += x.w;
            s[x.rev] += x.h;
        }
    }
    double lr(double b) const { return lse(stray(s[0], k[0], n[0], b), stray(s[1], k[1], n[1], b)) - std::log(2.0); }
};
// log evidence (relative to all-ref) that alt support is confined to one suspicious read subset: [0] one strand, [1] ends of the reads, [2] one
// molecule family, [3] reads that align only in part, [4] a small unstructured fraction, [5] errors of an error-prone place
inline const std::array<double, NSTR>& strengths() {
    static const std::array<double, NSTR> c = [] {
        std::array<double, NSTR> c;
        for (int m = 0; m < NSTR; ++m) {
            const double z = std::sin(1.5707963267948966 * (m + 0.5) / NSTR);
            c[m] = z * z;
        }
        return c;
    }();
    return c;
}
// its reach runs in octaves from four bases to a quarter of a read
inline int reaches(int span) {
    int n = 0;
    for (double w = 4; w <= std::max(4.0, 0.25 * span); w *= 2) ++n;
    return n;
}
// span: length of a typical read; lend: log-frequency of every reach and strength of damage at read ends, side: of the rates of artefacts of one
// strand; cell, row: the evidence for each of them
inline std::array<double, NART> confined(const std::vector<ObsR>& o, int span, double b_stray, double b_hot, double apart,
                                         const std::vector<double>& lend, const std::array<double, NSTR>& side, std::vector<float>* cell = nullptr,
                                         std::array<float, NSTR>* row = nullptr) {
    const auto& CQ = strengths();
    const auto fams = families((int)o.size(), [&](int i) { return o[i].fam; });
    auto part = [&](auto in) {
        std::vector<Family> F;
        for (auto& f : fams) {
            Family x;
            for (int i : f)
                if (in(o[i])) (o[i].d > 0 ? x.a : x.b) += o[i].w;
            if (x.a + x.b > 0) F.push_back(x);
        }
        return F;
    };
    auto bb = [&](auto in) {  // the reads of a subset show it at any rate
        double k = 0, n = 0, s = 0;
        for (auto& x : o)
            if (in(x)) {
                n += x.w;
                if (x.d > 0) {
                    k += x.w;
                    s += x.d;
                }
            }
        if (!(k > 0)) return NEG;
        return s + drawn(k, n, part(in), apart, 0.5, 0.5);
    };
    std::array<double, NART> t;
    t.fill(NEG);
    int np = 0, nm = 0, nc = 0, N = (int)o.size();
    double k = 0, s = 0, nw = 0;
    for (auto& x : o) {
        if (x.rev < 2) (x.rev ? nm : np)++;
        nc += x.clip;
        nw += x.w;
        if (x.d > 0) {
            k += x.w;
            s += x.d;
        }
    }
    constexpr float NO_ROW = std::numeric_limits<float>::lowest();
    if (row) row->fill(NO_ROW);
    if (cell) cell->clear();
    if (!(k > 0)) return t;
    // the reads of one strand show it, at a rate of its own at every place. How often each rate occurs is learned from the sample
    if ((np && nm) || np + nm < N) {
        std::array<double, NSTR> z;
        z.fill(NEG);
        for (int v = 0; v < 2; ++v) {
            double k = 0, n = 0, s = 0;
            for (auto& x : o)
                if (x.rev == v) {
                    n += x.w;
                    if (x.d > 0) {
                        k += x.w;
                        s += x.d;
                    }
                }
            if (!(k > 0)) continue;
            const auto F = part([&](const ObsR& x) { return x.rev == v; });
            for (int q = 0; q < NSTR; ++q) {
                double y = s + k * std::log(CQ[q]) + (n - k) * std::log1p(-CQ[q]);
                for (auto& f : F) y += kin(f, CQ[q], apart);
                z[q] = lse(z[q], y);
            }
        }
        for (int q = 0; q < NSTR; ++q) {
            z[q] -= std::log(2.0);
            t[0] = lse(t[0], z[q] + side[q]);
            if (row && z[q] > NEG) (*row)[q] = (float)std::max(z[q], (double)NO_ROW);
        }
    }
    // Damage at read ends hits a read with chance c g(d), d bases from its end: g = 1 / (1 + (d / w)^4), with a strength c and a reach w of its own
    // at every place. How often each of them occurs is learned from the sample
    {
        const int nz = reaches(span);
        double z = NEG, w = 4;
        if (cell) cell->assign((size_t)nz * NSTR, 0.f);
        for (int l = 0; l < nz; ++l, w *= 2) {
            double x[NSTR], m[NSTR];
            std::fill(x, x + NSTR, 0.0);
            std::fill(m, m + NSTR, 1.0);
            int c = 0;
            auto fold = [&] {
                for (int q = 0; q < NSTR; ++q) {
                    x[q] += std::log(m[q]);
                    m[q] = 1;
                }
            };
            auto reach = [&](const ObsR& y) {
                const double r = y.dend / w, r2 = r * r;
                return y.w / (1 + r2 * r2);
            };
            // relative to the damaged state for reads with the alternative
            for (auto& y : o) {
                const double g = reach(y), e = y.d > 0 ? std::exp(-y.d) : 1, f = y.d > 0 ? 1 - e : -1;
                for (int q = 0; q < NSTR; ++q) m[q] *= e + CQ[q] * g * f;
                if (++c % 8 == 0) fold();
            }
            // a: reads that are damaged
            fold();
            for (auto& F : fams) {
                double g = 0, a[NSTR] = {};
                for (int i : F) {
                    const auto& y = o[i];
                    const double h = reach(y);
                    g += h / F.size();
                    if (const double e = std::exp(-y.d); y.d > 0)
                        for (int q = 0; q < NSTR; ++q) a[q] += CQ[q] * h / (CQ[q] * h + (1 - CQ[q] * h) * e);
                }
                for (int q = 0; q < NSTR; ++q) x[q] += kin({a[q], F.size() - a[q]}, CQ[q] * g, apart);
            }
            for (int q = 0; q < NSTR; ++q) {
                const size_t k = (size_t)l * NSTR + q;
                if (cell) (*cell)[k] = (float)(x[q] + s);
                z = lse(z, x[q] + s + (k < lend.size() ? lend[k] : -std::log((double)nz * NSTR)));
            }
        }
        t[1] = z;
    }
    // one molecule had it before it was copied
    for (auto& f : fams) {
        Family x;
        double s = 0;
        int m = 0;
        for (int i : f)
            if (o[i].d > 0) {
                ++m;
                x.a += o[i].w;
                s += o[i].d;
            } else x.b += o[i].w;
        if (m >= 2) t[2] = lse(t[2], s + std::log(apart) + lbeta(x.a, apart + x.b));
    }
    if (nc && nc < N) t[3] = bb([](const ObsR& x) { return x.clip; });
    t[4] = s + drawn(k, nw, part([](const ObsR&) { return true; }), apart, 1, b_stray);
    Hot H;
    for (auto& x : o) H.add(x);
    t[5] = H.lr(b_hot);
    return t;
}
}  // namespace hap
