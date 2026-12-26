#pragma once
#include "hapchunk.hpp"
namespace hap {

// ---------------------------------------------------------------- home copy or foreign copy?
// Reads of an unlisted or collapsed duplicate pile onto its closest relative. Their fixed differences look like variants, but the
// genome-wide set of calls of one BAM separates the two origins without labels: a home variant keeps the usual depth and splits it by
// genotype, a foreign difference adds its reads on top of the usual depth, travels with many other differences and maps less uniquely.
struct Foreign {
    static constexpr int NK = 13, NM1 = 7, NM2 = 8, NCLP = 9, NB = 4;
    static constexpr double KB[NB] = {2, 8, 30, 128};
    // D0, sg: depth at a home variant and its relative spread; odd: share of the sites with a depth of their own; pi: share of foreign calls over the
    // whole sample (all learned)
    // bal: how evenly a heterozygous home variant splits its reads, a mixture of Beta(KB, KB) (learned)
    double D0 = 30, sg = 0.25, odd = 0.1, pi = 0.02, dcal = 30;
    std::array<double, NB> bal{0.25, 0.25, 0.25, 0.25};
    std::array<double, NK> ka{};
    std::array<double, NCLP> cl{};
    std::array<std::array<double, NM2>, NM1> mq{};
    template <size_t N>
    static int dig(const double (&e)[N], double x) {
        int i = 0;
        while (i < (int)N && x >= e[i]) ++i;
        return i;
    }
    static int bka(double x) {
        static const double e[] = {0.01, 1, 2, 3, 4.5, 6, 8, 10, 13, 17, 22, 30};
        return dig(e, x);
    }
    static int bcl(double x) {
        static const double e[] = {0.01, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9};
        return dig(e, x);
    }
    static int bmq(double x) {
        static const double e[] = {10, 20, 30, 40, 50, 57};
        return dig(e, x);
    }
    // law of the depth of a site: around m with relative spread s; a share odd of the sites have a depth of their own, over three decades, as in
    // targeted data
    static double core(double x, double m, double s) {
        const double t = std::log(x / m) / s;
        return -0.5 * t * t - std::log(s * 2.5066282746);
    }
    double lnn(double x, double m, double s) const {
        x = std::max(x, 0.3);
        return lse(std::log1p(-odd) + core(x, m, s), std::log(odd) - std::log(std::log(1e3))) - std::log(x);
    }
    static void smooth(std::vector<double>& v, double s) {
        int n = (int)v.size(), r = std::max(1, (int)(4 * s + 0.5));
        std::vector<double> o(n, 0.0);
        double z = 0;
        for (int d = -r; d <= r; ++d) z += std::exp(-0.5 * d * d / (s * s));
        for (int i = 0; i < n; ++i)
            for (int d = -r; d <= r; ++d) o[i] += v[std::clamp(i + d, 0, n - 1)] * std::exp(-0.5 * d * d / (s * s)) / z;
        v = o;
    }
    // monotone log-likelihood ratio from two count tables: adjacent bins that violate the order are pooled by their counts
    static std::vector<double> mono(const std::vector<double>& a, const std::vector<double>& b) {
        double sa = 0, sb = 0;
        for (double v : a) sa += v;
        for (double v : b) sb += v;
        std::vector<std::array<double, 3>> st;
        for (size_t i = 0; i < a.size(); ++i) {
            st.push_back({a[i], b[i], 1});
            while (st.size() > 1 && st[st.size() - 2][0] * st.back()[1] > st.back()[0] * st[st.size() - 2][1]) {
                auto y = st.back();
                st.pop_back();
                for (int k = 0; k < 3; ++k) st.back()[k] += y[k];
            }
        }
        std::vector<double> r;
        for (auto& s : st)
            for (int i = 0; i < (int)s[2]; ++i) r.push_back(std::log(s[0] / sa) - std::log(s[1] / sb));
        return r;
    }
    // no copy with the reference: all home reads show an alternative, but at one site in fifty reads of other places bring the reference in any
    // number
    static bool hom(const Call& c) { return c.g0 != 0; }
    typedef std::array<double, NB> Bal;
    static Bal split(const Call& c) {
        Bal l{};
        const double A = std::max(0.3, (double)c.ft.wa + c.ft.wa2), R = c.ft.wr;
        if (hom(c)) l.fill(lse(std::log(0.98) + lbeta(A + 30, R + 0.6) - lbeta(30, 0.6), std::log(0.02) + lbeta(A + 1, R + 1)));
        else
            for (int k = 0; k < NB; ++k) l[k] = lbeta(A + KB[k], R + KB[k]) - lbeta(KB[k], KB[k]);
        return l;
    }
    double mixed(const Bal& l) const {
        double s = NEG;
        for (int k = 0; k < NB; ++k) s = lse(s, std::log(bal[k]) + l[k]);
        return s;
    }
    double base(const Call& c) const { return base(c, split(c)); }
    double base(const Call& c, const Bal& l) const {  // log P(counts | foreign) - log P(counts | home)
        const double A = std::max(0.3, (double)c.ft.wa + c.ft.wa2), R = c.ft.wr, T = A + R,
                     ch = std::lgamma(T + 1) - std::lgamma(A + 1) - std::lgamma(R + 1);
        return lnn(R + 0.5, D0, sg) - std::log(std::max(A, 1.0) * 4.6) - (lnn(T, D0, sg) + ch + mixed(l));
    }
    int qr(const Call& c) const { return c.ft.nr < 1 || c.ft.wr < 1 ? NM2 - 1 : bmq(c.ft.mqr); }
    // S: calls of the whole sample; depth: that at a typical read; D: how many places have each depth
    template <class Depth>
    void fit(const std::vector<const Call*>& S, double depth, const Depth& D) {
        dcal = depth;
        const int n = (int)S.size();
        std::vector<double> z(n, 0.0), B(n), x(n);
        for (int i = 0; i < n; ++i) x[i] = std::max(0.3f, S[i]->ft.wa + S[i]->ft.wa2 + S[i]->ft.wr);
        const double reads = D.weight(1e9);
        pi = 0.02;
        odd = 0.1;
        // Law of the depth from the calls, as far as they are home variants, and ten more that are spread like the reads and steady small samples. A
        // call counts by its reads, so that differences of stray reads, however many, do not set the scale
        auto learn_depth = [&] {
            Weighted T, t;
            double N = 10, a = 1;
            for (int i = 0; i < n; ++i) T.push_back({x[i], x[i] * (1 - z[i])});
            for (int b = 0; b < Depth::NB && reads > 0; ++b)
                if (D.n[b] > 0) T.push_back({Depth::at(b), 10 * D.n[b] * Depth::at(b) / reads * depth});
            D0 = std::max(0.3, count_median(T));
            // a count stands for the unit interval around it
            for (auto& v : T) {
                const int m = v.first < 40 ? 4 : 0;
                for (int j = -m; j <= m; ++j) t.push_back({std::fabs(std::log(std::max(0.3, v.first + j / 9.0) / D0)), v.second / (2 * m + 1)});
            }
            sg = std::max(0.12, 1.4826 * weighted_median(t));
            for (int i = 0; i < n; ++i) {
                const double w = (1 - z[i]) * std::min(1.0, x[i] / D0), l = std::log(odd) - std::log(std::log(1e3));
                N += w;
                a += w * std::exp(l - lse(l, std::log1p(-odd) + core(x[i], D0, sg)));
            }
            // the ten have a relative spread of one half, and one of them a depth of its own
            sg = std::sqrt(((N - 10) * sg * sg + 10 * 0.25) / N);
            odd = a / N;
        };
        learn_depth();
        std::vector<Bal> sp(n);
        for (int i = 0; i < n; ++i) {
            sp[i] = split(*S[i]);
            B[i] = base(*S[i], sp[i]);
            z[i] = sigm(std::clamp(std::log(pi / (1 - pi)) + B[i] + 0.25 * (S[i]->ft.ka - 8), -50.0, 50.0));
        }
        for (int it = 0; it < 40; ++it) {
            learn_depth();
            {
                Bal w{};
                double N = 0;
                for (int i = 0; i < n; ++i)
                    if (!hom(*S[i])) {
                        const double m = mixed(sp[i]);
                        for (int k = 0; k < NB; ++k) w[k] += (1 - z[i]) * bal[k] * std::exp(sp[i][k] - m);
                        N += 1 - z[i];
                    }
                for (int k = 0; k < NB; ++k) bal[k] = (w[k] + 5) / (N + 5 * NB);
                for (int i = 0; i < n; ++i) B[i] = base(*S[i], sp[i]);
            }
            // every table starts with five calls that follow the law of all calls, and the share of foreign calls with one in a hundred: a small
            // sample teaches little about either kind
            auto tab1 = [&](int m, auto bin, auto& out) {
                std::vector<double> a(m, 0.3), b(m, 0.3);
                for (int i = 0; i < n; ++i) {
                    int k = bin(*S[i]);
                    a[k] += z[i] + 5.0 / n;
                    b[k] += 1 - z[i] + 5.0 / n;
                }
                smooth(a, 0.7);
                smooth(b, 0.4);
                auto r = mono(a, b);
                for (int k = 0; k < m; ++k) out[k] = r[k];
            };
            tab1(NK, [](const Call& c) { return bka(c.ft.ka); }, ka);
            tab1(NCLP, [](const Call& c) { return bcl(c.ft.cla); }, cl);
            {
                std::vector<std::vector<double>> a(NM1, std::vector<double>(NM2, 0.1)), b = a;
                for (int i = 0; i < n; ++i) {
                    int x = bmq(S[i]->ft.mqa), y = qr(*S[i]);
                    a[x][y] += z[i] + 5.0 / n;
                    b[x][y] += 1 - z[i] + 5.0 / n;
                }
                auto sm2 = [&](std::vector<std::vector<double>>& v, double s) {
                    for (auto& r : v) smooth(r, s);
                    for (int y = 0; y < NM2; ++y) {
                        std::vector<double> c(NM1);
                        for (int x = 0; x < NM1; ++x) c[x] = v[x][y];
                        smooth(c, s);
                        for (int x = 0; x < NM1; ++x) v[x][y] = c[x];
                    }
                };
                sm2(a, 0.7);
                sm2(b, 0.5);
                double sa = 0, sb = 0;
                for (int x = 0; x < NM1; ++x)
                    for (int y = 0; y < NM2; ++y) {
                        sa += a[x][y];
                        sb += b[x][y];
                    }
                for (int x = 0; x < NM1; ++x)
                    for (int y = 0; y < NM2; ++y) mq[x][y] = std::log(a[x][y] / sa) - std::log(b[x][y] / sb);
            }
            double s = 0;
            for (int i = 0; i < n; ++i) {
                z[i] = sigm(std::clamp(
                    std::log(pi / (1 - pi)) + B[i] + ka[bka(S[i]->ft.ka)] + cl[bcl(S[i]->ft.cla)] + mq[bmq(S[i]->ft.mqa)][qr(*S[i])], -50.0, 50.0));
                s += z[i];
            }
            pi = std::clamp((s + 1) / (n + 100), 1e-5, 0.5);
        }
    }
    // evidence of one substitution: log P(call | foreign) - log P(call | home), and the part of it that any sequence far from the reference shows, a
    // foreign copy as well as an old copy of the genome's own
    double far(const Call& c, bool clips = true) const { return ka[bka(c.ft.ka)] + (clips ? cl[bcl(c.ft.cla)] : 0); }
    double evidence(const Call& c) const { return std::clamp(base(c) + far(c) + mq[bmq(c.ft.mqa)][qr(c)], -50.0, 50.0); }
    // Foreign copies pile up in stretches. A chain along the genome has three states. In an ordinary stretch and in an old one no call is foreign; in
    // the third kind a share phi of them is. In an old stretch the two copies of the genome, or both and the reference, parted long ago, as in the
    // genes of the immune system: its calls stand as densely as those of a foreign copy, but split the usual depth. Old stretches hold a share d of
    // the calls, foreign ones a share p; stretches are len bases long on average. A call tells about its stretch as far as its reads are not those of
    // its neighbours. All four numbers are learned
    double phi = 0.8, len = 1e4, p = 0.01, d = 0.01;
    typedef std::array<double, 3> Kind;
    enum { PLAIN, OLD, FOREIGN };
    struct Chain {
        // positions; likelihood of a call in each kind of stretch; probability of each kind given the calls up to here; likelihood of all calls
        // behind, up to a factor
        std::vector<int> pos;
        std::vector<Kind> g, f, b;
        Kind pi{};
        double len = 1e4;
        // from a call to a place x bases on
        Kind on(const Kind& a, double x) const {
            const double s = std::exp(-x / len), n = a[0] + a[1] + a[2];
            Kind r;
            for (int k = 0; k < 3; ++k) r[k] = s * a[k] + (1 - s) * n * pi[k];
            return r;
        }
        // and the other way
        Kind back(const Kind& a, double x) const {
            const double s = std::exp(-x / len), n = pi[0] * a[0] + pi[1] * a[1] + pi[2] * a[2];
            Kind r;
            for (int k = 0; k < 3; ++k) r[k] = s * a[k] + (1 - s) * n;
            return r;
        }
        // probability of each kind, up to a factor, at a position between call i - 1 and call i, from all calls on both sides
        Kind at(int x, size_t i) const {
            Kind q = i ? on(f[i - 1], x - pos[i - 1]) : pi;
            if (i < pos.size()) {
                Kind m;
                for (int k = 0; k < 3; ++k) m[k] = g[i][k] * b[i][k];
                m = back(m, pos[i] - x);
                for (int k = 0; k < 3; ++k) q[k] *= m[k];
            }
            return q;
        }
        double run() {
            const size_t n = pos.size();
            f.resize(n);
            b.assign(n, {1, 1, 1});
            double l = 0;
            for (size_t i = 0; i < n; ++i) {
                f[i] = i ? on(f[i - 1], pos[i] - pos[i - 1]) : pi;
                double z = 0;
                for (int k = 0; k < 3; ++k) z += f[i][k] *= g[i][k];
                for (double& x : f[i]) x /= z;
                l += std::log(z);
            }
            for (size_t i = n; i-- > 1;) {
                Kind m;
                for (int k = 0; k < 3; ++k) m[k] = g[i][k] * b[i][k];
                b[i - 1] = back(m, pos[i] - pos[i - 1]);
                const double z = std::max({b[i - 1][0], b[i - 1][1], b[i - 1][2]});
                for (double& x : b[i - 1]) x /= z;
            }
            return l;
        }
    };
    // the calls of one stretch of sequence, in order; span: length of a typical read
    Chain chain(const std::vector<const Call*>& v, int span) const {
        Chain K;
        K.pi = {1 - p - d, d, p};
        K.len = len;
        const int n = (int)v.size();
        size_t a = 0, z = 0;
        for (int i = 0; i < n; ++i) {
            K.pos.push_back(v[i]->pos);
            double w = 0;
            while (v[a]->pos <= v[i]->pos - span) ++a;
            for (z = a; z < v.size() && v[z]->pos < v[i]->pos + span; ++z) w += 1 - std::abs(v[z]->pos - v[i]->pos) / (double)span;
            K.g.push_back({1, std::exp(far(*v[i]) / w), std::exp(std::log1p(phi * std::expm1(evidence(*v[i]))) / w)});
        }
        return K;
    }
    // p and d, too, start with a hundred calls, one of them in a foreign stretch and one in an old one
    void learn_stretches(const std::vector<const Call*>& S, int span) {
        std::vector<std::vector<const Call*>> v;
        for (auto* c : S) {
            if (v.empty() || v.back().back()->tid != c->tid || v.back().back()->pos / 200000 != c->pos / 200000) v.push_back({});
            v.back().push_back(c);
        }
        double top = NEG;
        std::array<double, 4> best{phi, len, p, d};
        const double share[] = {0.001, 0.003, 0.01, 0.03, 0.1, 0.3};
        for (double x : {0.2, 0.4, 0.6, 0.8, 0.95}) {
            phi = x;
            std::vector<Chain> K;
            for (auto& s : v) K.push_back(chain(s, span));
            for (double y : {3e3, 1e4, 3e4, 1e5})
                for (double z : share)
                    for (double o : share) {
                        double l = std::log(z) + std::log(o) + 98 * std::log(1 - z - o);
                        for (auto& k : K) {
                            k.pi = {1 - z - o, o, z};
                            k.len = y;
                            l += k.run();
                        }
                        if (l > top) {
                            top = l;
                            best = {x, y, z, o};
                        }
                    }
        }
        phi = best[0];
        len = best[1];
        p = best[2];
        d = best[3];
    }
    double depth_llr(double D) const {
        double lf = NEG;
        for (int k = 0; k < 25; ++k) {
            double x = std::exp(std::log(0.15) + k * (std::log(20.0) - std::log(0.15)) / 24);
            lf = lse(lf, lnn(D, D0 * (1 + x), sg));
        }
        return lf - std::log(25.0) - lnn(D, D0, sg);
    }
    // log-odds that a call is foreign: at: how likely each kind of stretch is there, up to a factor, by the calls around it. Length changes have no
    // evidence of their own but for the depth, the reads that show them and how these map
    double origin(const Call& c, const Kind& at, bool snp) const {
        const double e =
            snp ? evidence(c) : std::clamp(depth_llr(std::exp2((double)c.ft.ld) * dcal) + far(c, false) + mq[bmq(c.ft.mqa)][qr(c)], -50.0, 50.0);
        return std::clamp(std::log(at[FOREIGN] * phi) + e - std::log(at[PLAIN] + at[OLD] * std::exp(far(c, snp)) + at[FOREIGN] * (1 - phi)), -50.0,
                          50.0);
    }
};
inline bool is_snp(const Call& c) {
    if (c.ref.size() != 1) return false;
    for (auto& a : c.alt)
        if (a.size() != 1) return false;
    return true;
}
// marks every call of a stretch of sequence, in order of position, with the log-odds that it is a difference of a foreign copy
inline void score_origin(Call* A, size_t n, const Foreign& F, int span) {
    std::vector<const Call*> v;
    std::vector<size_t> at;
    for (size_t i = 0; i < n; ++i) {
        at.push_back(v.size());
        if (is_snp(A[i])) v.push_back(&A[i]);
    }
    Foreign::Chain K = F.chain(v, span);
    K.run();
    for (size_t i = 0; i < n; ++i) {
        Call& c = A[i];
        const size_t k = at[i];
        const bool s = k < v.size() && v[k] == &c;
        Foreign::Kind q;
        if (s) {
            q = k ? K.on(K.f[k - 1], c.pos - v[k - 1]->pos) : K.pi;
            for (int j = 0; j < 3; ++j) q[j] *= K.b[k][j];
        } else q = K.at(c.pos, k);
        c.origin = F.origin(c, q, s);
    }
}
}  // namespace hap
