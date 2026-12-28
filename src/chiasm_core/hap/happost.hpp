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
    static int bmq(double x) { return mapq_class(x); }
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
    static Bal split(const Call& c) { return split(c.ft, hom(c)); }
    static Bal split(const Feat& f, bool hom) {
        Bal l{};
        const double A = std::max(0.3, (double)f.wa + f.wa2), R = f.wr;
        if (hom) l.fill(lse(std::log(0.98) + lbeta(A + 30, R + 0.6) - lbeta(30, 0.6), std::log(0.02) + lbeta(A + 1, R + 1)));
        else
            for (int k = 0; k < NB; ++k) l[k] = lbeta(A + KB[k], R + KB[k]) - lbeta(KB[k], KB[k]);
        return l;
    }
    double mixed(const Bal& l) const {
        double s = NEG;
        for (int k = 0; k < NB; ++k) s = lse(s, std::log(bal[k]) + l[k]);
        return s;
    }
    double base(const Call& c, const Bal& l) const { return base(c.ft, l); }
    // Under H_foreign (paralog reads piled onto a 0/0 home locus), a covered homozygous site (T >= 5, R ~= 0) cannot invoke the off-target dropout floor on R;
    // use D_eff = min(m, T) so thinned high-depth contigs keep invariant R/T evidence while 0/1 sites remain exact.
    double lnn_ref(double r, double T, double m, double s, bool is_hom) const {
        if (!is_hom || T < 5.0) return lnn(r, m, s);
        const double rx = std::max(r, 0.3), d_eff = std::min(m, T);
        return std::max(core(rx, d_eff, s), -30.0) - std::log(rx);
    }
    double base(const Feat& f, const Bal& l, bool is_hom = false) const {  // log P(counts | foreign) - log P(counts | home)
        const double A = std::max(0.3, (double)f.wa + f.wa2), R = f.wr, T = A + R, ch = lgam(T + 1) - lgam(A + 1) - lgam(R + 1);
        return lnn_ref(R + 0.5, T, D0, sg, is_hom) - std::log(std::max(A, 1.0) * 4.6) - (lnn(T, D0, sg) + ch + mixed(l));
    }
    // Same physical count likelihood under a segmented integer copy-number state cn >= 2 (expected depth D_seg = D0 * cn / 2, discrete m/cn dosages)
    double base_cn(const Feat& f, bool is_hom, int cn) const {
        if (cn <= 2) return base(f, split(f, is_hom), is_hom);
        const double d_seg = D0 * (0.5 * (double)cn);
        const double A = std::max(0.3, (double)f.wa + f.wa2), R = f.wr, T = A + R, ch = lgam(T + 1) - lgam(A + 1) - lgam(R + 1);
        double l_bal = NEG;
        if (is_hom) {
            l_bal = lse(std::log(0.98) + lbeta(A + 30, R + 0.6) - lbeta(30, 0.6), std::log(0.02) + lbeta(A + 1, R + 1));
        } else {
            for (int m = 1; m < cn; ++m) {
                const double fm = (double)m / (double)cn, fr = 1.0 - fm;
                double lm = NEG;
                for (int k = 0; k < NB; ++k) {
                    const double a = 2.0 * KB[k] * fm, b = 2.0 * KB[k] * fr;
                    lm = lse(lm, std::log(bal[k]) + lbeta(A + a, R + b) - lbeta(a, b));
                }
                l_bal = lse(l_bal, lm - std::log((double)(cn - 1)));
            }
        }
        return lnn_ref(R + 0.5, T, d_seg, sg, is_hom) - std::log(std::max(A, 1.0) * 4.6) - (lnn(T, d_seg, sg) + ch + l_bal);
    }
    static int qr(const Call& c) { return qr(c.ft); }
    static int qr(const Feat& f) { return f.wr < 1 ? NM2 - 1 : bmq(f.mqr); }
    // One machine's share in learning what tells foreign calls from those at home. f: how its reads show every call, none where they do not; depth: that
    // at a typical read; D: how many places have each depth
    template <class Depth>
    struct Lesson {
        Foreign& F;
        const Depth& D;
        const double depth, reads;
        std::vector<const Feat*> f;
        std::vector<char> two;  // no copy with the reference
        std::vector<double> x, B;
        std::vector<Bal> sp;
        double calls = 0;
        Lesson(Foreign& F, const Depth& D, double depth, std::vector<const Feat*> f_, std::vector<char> two_)
            : F(F), D(D), depth(depth), reads(D.weight(1e9)), f(std::move(f_)), two(std::move(two_)), x(f.size()), B(f.size(), 0.0), sp(f.size()) {
            F.dcal = depth;
            F.pi = 0.02;
            F.odd = 0.1;
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) {
                    x[i] = std::max(0.3f, f[i]->wa + f[i]->wa2 + f[i]->wr);
                    ++calls;
                }
        }
        // Law of the depth from the calls, as far as they are home variants (z: chance that they are not), and ten more that are spread like the reads
        // and steady small samples. A call counts by its reads, so that differences of stray reads, however many, do not set the scale
        void learn_depth(const std::vector<double>& z) {
            Weighted T, t;
            double N = 10, a = 1;
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) T.push_back({x[i], x[i] * (1 - z[i])});
            for (int b = 0; b < Depth::NB && reads > 0; ++b)
                if (D.n[b] > 0) T.push_back({Depth::at(b), 10 * D.n[b] * Depth::at(b) / reads * depth});
            F.D0 = std::max(0.3, count_median(T));
            // a count stands for the unit interval around it
            for (auto& v : T) {
                const int m = v.first < 40 ? 4 : 0;
                for (int j = -m; j <= m; ++j) t.push_back({std::fabs(std::log(std::max(0.3, v.first + j / 9.0) / F.D0)), v.second / (2 * m + 1)});
            }
            F.sg = std::max(0.12, 1.4826 * weighted_median(t));
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) {
                    const double w = (1 - z[i]) * std::min(1.0, x[i] / F.D0), l = std::log(F.odd) - std::log(std::log(1e3));
                    N += w;
                    a += w * std::exp(l - lse(l, std::log1p(-F.odd) + core(x[i], F.D0, F.sg)));
                }
            // the ten have a relative spread of one half, and one of them a depth of its own
            F.sg = std::sqrt(((N - 10) * F.sg * F.sg + 10 * 0.25) / N);
            F.odd = a / N;
        }
        void start() {
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) {
                    sp[i] = split(*f[i], two[i]);
                    B[i] = F.base(*f[i], sp[i]);
                }
        }
        // how evenly heterozygous home variants split their reads
        void learn_split(const std::vector<double>& z) {
            Bal w{};
            double N = 0;
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i] && !two[i]) {
                    const double m = F.mixed(sp[i]);
                    for (int k = 0; k < NB; ++k) w[k] += (1 - z[i]) * F.bal[k] * std::exp(sp[i][k] - m);
                    N += 1 - z[i];
                }
            for (int k = 0; k < NB; ++k) F.bal[k] = (w[k] + 5) / (N + 5 * NB);
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) B[i] = F.base(*f[i], sp[i]);
        }
        // every table starts with five calls that follow the law of all calls: a small sample teaches little about either kind
        void learn_looks(const std::vector<double>& z) {
            auto tab1 = [&](int m, auto bin, auto& out) {
                std::vector<double> a(m, 0.3), b(m, 0.3);
                for (size_t i = 0; i < f.size(); ++i)
                    if (f[i]) {
                        int k = bin(*f[i]);
                        a[k] += z[i] + 5.0 / calls;
                        b[k] += 1 - z[i] + 5.0 / calls;
                    }
                smooth(a, 0.7);
                smooth(b, 0.4);
                auto r = mono(a, b);
                for (int k = 0; k < m; ++k) out[k] = r[k];
            };
            tab1(NK, [](const Feat& c) { return bka(c.ka); }, F.ka);
            tab1(NCLP, [](const Feat& c) { return bcl(c.cla); }, F.cl);
            std::vector<std::vector<double>> a(NM1, std::vector<double>(NM2, 0.1)), b = a;
            for (size_t i = 0; i < f.size(); ++i)
                if (f[i]) {
                    int x = bmq(f[i]->mqa), y = qr(*f[i]);
                    a[x][y] += z[i] + 5.0 / calls;
                    b[x][y] += 1 - z[i] + 5.0 / calls;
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
                for (int y = 0; y < NM2; ++y) F.mq[x][y] = std::log(a[x][y] / sa) - std::log(b[x][y] / sb);
        }
    };
    // S: calls of the whole sample. Whether a call is foreign is the same for all machines that have read it; depth, D: by machine
    template <class Depth>
    void fit(const std::vector<const Call*>& S, const std::vector<double>& depth, const std::vector<const Depth*>& D) {
        const int n = (int)S.size();
        std::vector<double> z(n, 0.0);
        std::vector<Lesson<Depth>> L;
        std::vector<char> two;
        for (auto* c : S) two.push_back(hom(*c));
        for (size_t m = 0; m < std::max<size_t>(1, parts.size()); ++m) {
            std::vector<const Feat*> f;
            for (auto* c : S) f.push_back(parts.empty() ? &c->ft : c->ft.by[m].na + c->ft.by[m].na2 ? &c->ft.by[m] : nullptr);
            L.emplace_back(parts.empty() ? *this : parts[m], *D[m], depth[m], std::move(f), two);
        }
        pi = 0.02;
        for (auto& l : L) l.learn_depth(z);
        for (auto& l : L) l.start();
        for (int i = 0; i < n; ++i) {
            double b = 0;
            for (auto& l : L) b += l.B[i];
            z[i] = sigm(std::clamp(std::log(pi / (1 - pi)) + b + 0.25 * (S[i]->ft.ka - 8), -50.0, 50.0));
        }
        for (int it = 0; it < 40; ++it) {
            for (auto& l : L) {
                l.learn_depth(z);
                l.learn_split(z);
                l.learn_looks(z);
            }
            double s = 0;
            for (int i = 0; i < n; ++i) {
                double b = 0;
                for (auto& l : L) b += l.B[i];
                z[i] = sigm(std::clamp(std::log(pi / (1 - pi)) + b + far(*S[i]) + maps(*S[i]), -50.0, 50.0));
                s += z[i];
            }
            // the share of foreign calls starts with one in a hundred
            pi = std::clamp((s + 1) / (n + 100), 1e-5, 0.5);
        }
    }
    // evidence of one substitution: log P(call | foreign) - log P(call | home), and the part of it that any sequence far from the reference shows, a
    // foreign copy as well as an old copy of the genome's own
    // Where several machines have read the sample, each has a law of its own (parts). Its reads tell by themselves how many there are and how they map,
    // if they show the call; that a sequence is far from the reference all of them tell alike
    std::vector<Foreign> parts;
    double far(const Feat& f, bool clips) const { return ka[bka(f.ka)] + (clips ? cl[bcl(f.cla)] : 0); }
    double far(const Call& c, bool clips = true) const {
        if (parts.empty()) return far(c.ft, clips);
        double s = 0, n = 0;
        for (size_t m = 0; m < parts.size(); ++m)
            if (const Feat& f = c.ft.by[m]; f.na + f.na2) {
                const double w = f.wa + f.wa2 + 1e-9;
                s += w * parts[m].far(f, clips);
                n += w;
            }
        return n > 0 ? s / n : 0;
    }
    // how the reads map
    double maps(const Call& c) const {
        if (parts.empty()) return mq[bmq(c.ft.mqa)][qr(c)];
        double s = 0;
        for (size_t m = 0; m < parts.size(); ++m)
            if (const Feat& f = c.ft.by[m]; f.na + f.na2) s += parts[m].mq[bmq(f.mqa)][qr(f)];
        return s;
    }
    // how many of them show it
    double count(const Call& c) const {
        const bool is_h = hom(c);
        if (parts.empty()) return base(c.ft, split(c), is_h);
        double s = 0;
        for (size_t m = 0; m < parts.size(); ++m)
            if (const Feat& f = c.ft.by[m]; f.na + f.na2) s += parts[m].base(f, split(f, is_h), is_h);
        return s;
    }
    double evidence(const Call& c) const { return std::clamp(count(c) + far(c) + maps(c), -50.0, 50.0); }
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
    // What tells about a difference: where it lies, log P(the reads | foreign) - log P(the reads | home), and the part of it that any sequence far from
    // the reference shows
    struct Sign {
        int pos;
        double all, far;
    };
    // the differences of one stretch of sequence, in order; span: length of a typical read
    Chain chain(const std::vector<Sign>& v, int span) const {
        Chain K;
        K.pi = {1 - p - d, d, p};
        K.len = len;
        const int n = (int)v.size();
        size_t a = 0, z = 0;
        for (int i = 0; i < n; ++i) {
            K.pos.push_back(v[i].pos);
            double w = 0;
            while (v[a].pos <= v[i].pos - span) ++a;
            for (z = a; z < v.size() && v[z].pos < v[i].pos + span; ++z) w += 1 - std::abs(v[z].pos - v[i].pos) / (double)span;
            K.g.push_back({1, std::exp(v[i].far / w), std::exp(std::log1p(phi * std::expm1(v[i].all)) / w)});
        }
        return K;
    }
    Chain chain(const std::vector<const Call*>& v, int span) const {
        std::vector<Sign> s;
        for (auto* c : v) s.push_back({c->pos, evidence(*c), far(*c)});
        return chain(s, span);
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
    // log-odds that a call is foreign. at: how likely each kind of stretch is there, up to a factor, by the calls around it
    double origin(const Sign& s, const Kind& at) const {
        return std::clamp(std::log(at[FOREIGN] * phi) + s.all - std::log(at[PLAIN] + at[OLD] * std::exp(s.far) + at[FOREIGN] * (1 - phi)), -50.0, 50.0);
    }
    double depth_llr_cn(double D, int cn) const {
        const double d_seg = D0 * (0.5 * (double)std::max(2, cn));
        double lf = NEG;
        for (int k = 0; k < 25; ++k) {
            double x = std::exp(std::log(0.15) + k * (std::log(20.0) - std::log(0.15)) / 24);
            lf = lse(lf, lnn(D, d_seg * (1 + x), sg));
        }
        return lf - std::log(25.0) - lnn(D, d_seg, sg);
    }
    // How many reads show a call and how many do not (applies physical R ~ D_seg vs T ~ D_seg allele-balance law to both SNPs and INDELs!)
    double count_cn(const Call& c, int cn) const {
        if (cn <= 2) return count(c);
        if (parts.empty()) return base_cn(c.ft, hom(c), cn);
        double s = 0;
        for (size_t m = 0; m < parts.size(); ++m)
            if (const Feat& f = c.ft.by[m]; f.na + f.na2) s += parts[m].base_cn(f, hom(c), cn);
        return s;
    }
    double number(const Call& c, bool snp, int cn = 2) const {
        const double tot = (double)c.ft.wa + c.ft.wa2 + c.ft.wr;
        if (snp || tot >= 1.0) return count_cn(c, cn);
        return depth_llr_cn(std::exp2((double)c.ft.ld) * dcal, cn);
    }
    Sign sign(const Call& c, bool snp, int cn = 2) const {
        const double x = far(c, snp);
        return {c.pos, std::clamp(number(c, snp, cn) + x + maps(c), -50.0, 50.0), x};
    }
};
inline bool is_snp(const Call& c) {
    if (c.ref.size() != 1) return false;
    for (auto& a : c.alt)
        if (a.size() != 1) return false;
    return true;
}
// Marks every call of a stretch of sequence, in order of position, with the log-odds that it is a difference of a foreign copy. For relatives, by person:
// a copy that the reference lacks belongs to the genome of all of them, and so the reads of each tell about it, although a sequence is as far from the
// reference, and maps as badly, in one of them as in the other. F: laws of each person
inline void score_origin(const std::vector<std::pair<Call*, size_t>>& all, const std::vector<const Foreign*>& F, int span) {
    typedef std::tuple<int, std::string, std::vector<std::string>> Key;
    struct Place {
        double number = 0, maps = 0, far = 0, reads = 0;  // sum over the persons, and means over their reads
        bool snp = false;
    };
    std::map<Key, Place> places;
    auto key = [](const Call& c) { return Key{c.pos, c.ref, c.alt}; };
    // Forward-backward piecewise-constant copy-number state segmentation (C in {2,3,4,5,6}, 100% RC-symmetric)
    // driven strictly by clean high-MAPQ non-clipped local depth so focal CN gains are separated from low-MAPQ paralogs
    auto segment_cn = [&](const Call* A, size_t n, const Foreign& Fp) -> std::vector<int> {
        std::vector<int> cn(n, 2);
        if (n < 4 || Fp.D0 < 5.0) return cn;
        constexpr int NC = 5;  // states C = 2, 3, 4, 5, 6
        static constexpr double pi_c[NC] = {0.99, 0.0025, 0.0025, 0.0025, 0.0025};
        const double sg_c = std::max(Fp.sg, 0.18);
        std::vector<std::array<double, NC>> em(n), fw(n), bw(n);
        auto is_clean_cn = [&](const Call& c) -> bool {
            const auto& f = c.ft;
            const double mq_cut = 30.0;
            if (f.mqa < mq_cut || (f.wr >= 1.0f && f.mqr < mq_cut) || f.cla >= 0.15f) return false;
            return Fp.maps(c) <= 0.0 && Fp.far(c, is_snp(c)) <= 0.5;
        };
        for (size_t i = 0; i < n; ++i) {
            const auto& f = A[i].ft;
            const bool clean = is_clean_cn(A[i]);
            const double d_obs = std::max(0.5, std::exp2((double)f.ld) * Fp.dcal);
            double mx = -1e30;
            for (int k = 0; k < NC; ++k) {
                em[i][k] = clean ? Foreign::core(d_obs, Fp.D0 * (0.5 * (double)(k + 2)), sg_c) : 0.0;
                mx = std::max(mx, em[i][k]);
            }
            for (int k = 0; k < NC; ++k) em[i][k] = std::exp(std::max(-50.0, em[i][k] - mx));
        }
        auto step_cn = [](const std::array<double, NC>& a, double dx) {
            const double s = std::exp(-std::max(0.0, dx) / 25000.0);
            double sum = 0;
            for (int k = 0; k < NC; ++k) sum += a[k];
            std::array<double, NC> r;
            for (int k = 0; k < NC; ++k) r[k] = s * a[k] + (1.0 - s) * sum * pi_c[k];
            return r;
        };
        auto back_cn = [](const std::array<double, NC>& a, double dx) {
            const double s = std::exp(-std::max(0.0, dx) / 25000.0);
            double sum = 0;
            for (int k = 0; k < NC; ++k) sum += pi_c[k] * a[k];
            std::array<double, NC> r;
            for (int k = 0; k < NC; ++k) r[k] = s * a[k] + (1.0 - s) * sum;
            return r;
        };
        for (size_t i = 0; i < n; ++i) {
            const bool same = (i > 0 && A[i].tid == A[i - 1].tid);
            auto pr = same ? step_cn(fw[i - 1], (double)(A[i].pos - A[i - 1].pos)) : std::array<double, NC>{pi_c[0], pi_c[1], pi_c[2], pi_c[3], pi_c[4]};
            double z = 0;
            for (int k = 0; k < NC; ++k) z += (fw[i][k] = pr[k] * em[i][k]);
            if (z > 0) for (int k = 0; k < NC; ++k) fw[i][k] /= z;
        }
        bw[n - 1].fill(1.0);
        for (size_t i = n; i-- > 1;) {
            if (A[i].tid != A[i - 1].tid) { bw[i - 1].fill(1.0); continue; }
            std::array<double, NC> m;
            for (int k = 0; k < NC; ++k) m[k] = em[i][k] * bw[i][k];
            bw[i - 1] = back_cn(m, (double)(A[i].pos - A[i - 1].pos));
            double z = 0;
            for (int k = 0; k < NC; ++k) z = std::max(z, bw[i - 1][k]);
            if (z > 0) for (int k = 0; k < NC; ++k) bw[i - 1][k] /= z;
        }
        for (size_t i = 0; i < n; ++i) {
            if (!is_clean_cn(A[i])) continue;
            int best_k = 0;
            double best_p = -1.0;
            for (int k = 0; k < NC; ++k) {
                const double p = fw[i][k] * bw[i][k];
                if (p > best_p) { best_p = p; best_k = k; }
            }
            cn[i] = best_k + 2;
        }
        return cn;
    };
    for (size_t p = 0; p < all.size(); ++p) {
        const auto cn_p = segment_cn(all[p].first, all[p].second, *F[p]);
        for (size_t i = 0; i < all[p].second; ++i) {
            const Call& c = all[p].first[i];
            Place& x = places[key(c)];
            x.snp = is_snp(c);
            const double w = c.ft.wa + c.ft.wa2 + 1e-9, t = w / (x.reads += w);
            x.number += F[p]->number(c, x.snp, cn_p[i]);
            x.maps += t * (F[p]->maps(c) - x.maps);
            x.far += t * (F[p]->far(c, x.snp) - x.far);
        }
    }
    std::vector<Foreign::Sign> v;
    std::map<Key, std::pair<Foreign::Sign, size_t>> at;
    for (auto& [k, x] : places) {
        const Foreign::Sign s{std::get<0>(k), std::clamp(x.number + x.far + x.maps, -50.0, 50.0), x.far};
        at[k] = {s, v.size()};
        if (x.snp) v.push_back(s);
    }
    for (size_t p = 0; p < all.size(); ++p) {
        Foreign::Chain K = F[p]->chain(v, span);
        K.run();
        for (size_t i = 0; i < all[p].second; ++i) {
            Call& c = all[p].first[i];
            const auto& [s, k] = at.at(key(c));
            Foreign::Kind q;
            if (is_snp(c)) {
                q = k ? K.on(K.f[k - 1], c.pos - v[k - 1].pos) : K.pi;
                for (int j = 0; j < 3; ++j) q[j] *= K.b[k][j];
            } else q = K.at(c.pos, k);
            c.origin = F[p]->origin(s, q);
        }
    }
}
inline void score_origin(Call* A, size_t n, const Foreign& F, int span) { score_origin({{A, n}}, {&F}, span); }
}  // namespace hap
