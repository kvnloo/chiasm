#pragma once
// Bayesian haplotype engine: one generative model for every sequencing technology, with every rate learned from the sample itself.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hap {

inline double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static const double LN10 = 2.302585092994046;
static const double NEG = -1e300;
inline double lse(double a, double b) {
    if (a < b) std::swap(a, b);
    double d = a - b;
    return d > 40 ? a : a + std::log1p(std::exp(-d));
}
// the value below which half of the weight lies; v: values and their weights
typedef std::vector<std::pair<double, double>> Weighted;
inline double weighted_median(Weighted v) {
    std::sort(v.begin(), v.end());
    double n = 0, c = 0;
    for (auto& x : v) n += x.second;
    for (auto& x : v)
        if ((c += x.second) >= 0.5 * n) return x.first;
    return 0;
}
// the same for counts, each of which stands for the unit interval around it: moves smoothly where a plain median jumps from one integer to the next
inline double count_median(const Weighted& v) {
    const double k = std::round(weighted_median(v));
    double n = 0, lo = 0, in = 0;
    for (auto& x : v) {
        const double r = std::round(x.first);
        n += x.second;
        lo += r < k ? x.second : 0;
        in += r == k ? x.second : 0;
    }
    return in > 0 ? std::max(0.0, k - 0.5 + (0.5 * n - lo) / in) : 0;
}
inline int b2i(char c) {
    switch (c) {
        case 'A':
        case 'a':
            return 0;
        case 'C':
        case 'c':
            return 1;
        case 'G':
        case 'g':
            return 2;
        case 'T':
        case 't':
            return 3;
        default:
            return 4;
    }
}
inline char i2b(int i) { return "ACGTN"[i < 0 || i > 4 ? 4 : i]; }
static const uint8_t NT16_4[16] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};

// ---------------------------------------------------------------- repeat tracts
struct Tract {
    int s, e;
    int u;
};  // [s,e) periodic with smallest unit u
inline double sigm(double z) { return 1.0 / (1.0 + std::exp(-z)); }
inline int tract_min_len(int u) { return u == 1 ? 4 : (u == 2 ? 6 : 3 * u); }
// the tracts of a sequence b of length n that touch one of the stretches in `where`
inline std::vector<Tract> find_tracts(const uint8_t* b, int n, const std::vector<std::array<int, 2>>& where) {
    std::vector<Tract> out;
    for (auto& w : where)
        for (int u = 1; u <= 6; ++u) {
            // back to where a repeat that is under way began
            int run = 0, i = std::max(u, w[0]);
            while (i > u && b[i - 1] < 4 && b[i - 1] == b[i - 1 - u]) --i;
            for (; i <= n; ++i) {
                if (i < n && b[i] < 4 && b[i] == b[i - u]) {
                    ++run;
                    continue;
                }
                if (run + u >= tract_min_len(u) && run > 0) {
                    int s = i - run - u, e = i;
                    bool sub = false;
                    for (int d = 1; d < u && !sub; ++d)
                        if (u % d == 0) {
                            bool per = true;
                            for (int k = s + d; k < s + u && per; ++k)
                                if (b[k] != b[k - d]) per = false;
                            sub = per;
                        }
                    if (!sub) out.push_back({s, e, u});
                }
                run = 0;
                if (i >= w[1]) break;
            }
        }
    std::sort(out.begin(), out.end(), [](const Tract& a, const Tract& b) { return a.s != b.s ? a.s < b.s : a.u < b.u; });
    out.erase(std::unique(out.begin(), out.end(), [](const Tract& a, const Tract& b) { return a.s == b.s && a.u == b.u; }), out.end());
    return out;
}

// ---------------------------------------------------------------- slippage + error model
static constexpr int KD = 8;   // slippage steps -KD..KD
static constexpr int KC = 41;  // copies bucket 0..40
static constexpr int NQB = 5;  // strata of base-quality over a tract (edges = quantiles of this BAM)
static constexpr int NCL = 9;  // 0..3 = homopolymer by sequenced base A,C,G,T ; 4..8 = unit 2..6
// site effects: deviation of one site from the average site, in units of the read-to-read spread
static constexpr int NSH = 11;
static const double SHN[NSH] = {-1.2, -0.8, -0.5, -0.3, -0.15, 0, 0.15, 0.3, 0.5, 0.8, 1.2};
// error probability of one base on a fixed logarithmic scale (quarter decibels), so that it fits one byte per base
static constexpr int NEL = 256;
inline const std::array<double, NEL>& err_table() {
    static const std::array<double, NEL> t = [] {
        std::array<double, NEL> v{};
        for (int i = 0; i < NEL; ++i) v[i] = 0.75 * std::pow(10.0, -i / 40.0);
        return v;
    }();
    return t;
}
inline uint8_t err_level(double e) { return (uint8_t)std::clamp((int)std::lround(-40 * std::log10(std::max(e, 1e-12) / 0.75)), 0, NEL - 1); }
static constexpr int NART = 6;  // kinds of artefacts, see confined()
inline double lbeta(double a, double b) { return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b); }
// the first and the second derivative of lgamma
inline double digamma(double x) {
    double r = 0;
    for (; x < 6; ++x) r -= 1 / x;
    const double f = 1 / (x * x);
    return r + std::log(x) - 0.5 / x - f * (1.0 / 12 - f * (1.0 / 120 - f / 252));
}
inline double trigamma(double x) {
    double r = 0;
    for (; x < 6; ++x) r += 1 / (x * x);
    const double f = 1 / (x * x);
    return r + 1 / x + f / 2 + f / x * (1.0 / 6 - f * (1.0 / 30 - f / 42));
}
// Reads whose molecules have the same ends (a family) may be copies of one molecule, or many molecules, as in amplicons. Whatever befell a molecule
// before it was copied, which copy of the genome it comes from included, is one draw for all of its copies. Taken one after the other, every read of
// a family is a copy of one seen before in proportion to their number, or a molecule of its own in proportion to apart (Ewens' law; learned from the
// sample). The reads with and without a property are therefore drawn from an urn to which every read drawn is returned with another one like it
// (Polya)
// reads of a family with a property and without; add: x, y = likelihood of a read of weight w in either case. It counts as far as it tells them apart
struct Family {
    double a = 0, b = 0;
    void add(double x, double y, double w) { (x > y ? a : b) += w * std::fabs(x - y) / (x + y); }
};
template <class F>
std::vector<std::vector<int>> families(int n, F of) {
    std::vector<std::pair<uint64_t, int>> v(n);
    for (int i = 0; i < n; ++i) v[i] = {of(i), i};
    std::sort(v.begin(), v.end());
    std::vector<std::vector<int>> g;
    for (int i = 0, j; i < n; i = j) {
        for (j = i + 1; j < n && v[j].first == v[i].first; ++j);
        if (j - i > 1) {
            g.emplace_back();
            for (int k = i; k < j; ++k) g.back().push_back(v[k].second);
        }
    }
    return g;
}
// log of x (x + 1) ... (x + k - 1), straight between whole numbers k
inline double rising(double x, double k) {
    const double m = std::floor(k);
    return (m > 0 ? std::lgamma(x + m) - std::lgamma(x) : 0) + (k > m ? (k - m) * std::log(x + m) : 0);
}
// log-chance that a family has the property in a reads and lacks it in b, relative to reads that all draw it for themselves with chance p
inline double kin(const Family& f, double p, double apart) {
    p = std::clamp(p, 1e-9, 1 - 1e-9);
    return rising(apart * p, f.a) - f.a * std::log(p) + rising(apart * (1 - p), f.b) - f.b * std::log1p(-p) - rising(apart, f.a + f.b);
}
// Log-chance that k of n reads have a property which molecules have at an unknown rate x ~ Beta(p, q); the families F among them are drawn from urns.
// The integral over x has one peak. The integrand is replaced by the power law x^(h x0) (1 - x)^(h (1 - x0)) that has its height and its curvature at
// the peak x0, whose integral is a beta function: exact where all reads or none are copies, and within 0.05 in between
inline double drawn(double k, double n, const std::vector<Family>& F, double apart, double p, double q) {
    double v = -lbeta(p, q), A = k + p, B = n - k + q;
    if (F.empty()) return v + lbeta(A, B);
    // na, nb: number of families in which more than j reads have the property, or lack it
    constexpr int J = 32;
    double na[J] = {}, nb[J] = {}, x = A / (A + B), lo = 0, hi = 1;
    std::vector<Family> big;
    for (auto& f : F) {
        A -= f.a;
        B -= f.b;
        v -= rising(apart, f.a + f.b);
        for (int j = 0; j < J && j < f.a; ++j) na[j] += std::min(1.0, f.a - j);
        for (int j = 0; j < J && j < f.b; ++j) nb[j] += std::min(1.0, f.b - j);
        if (f.a > J || f.b > J) big.push_back(f);
    }
    A = std::max(A, p);
    B = std::max(B, q);
    // a, b: molecules with the property, and without, if the rate is x
    for (int it = 0;; ++it) {
        const double z = 1 - x, y = apart * x, w = apart * z, g = apart * apart;
        double a = A, b = B, c = A / (x * x) + B / (z * z);
        for (int j = 0; j < J; ++j) {
            const double r = 1 / (y + j), t = 1 / (w + j);
            a += na[j] * y * r;
            b += nb[j] * w * t;
            c += g * (na[j] * r * r + nb[j] * t * t);
        }
        for (auto& f : big) {
            if (f.a > J) {
                a += y * (digamma(y + f.a) - digamma(y + J));
                c += g * (trigamma(y + J) - trigamma(y + f.a));
            }
            if (f.b > J) {
                b += w * (digamma(w + f.b) - digamma(w + J));
                c += g * (trigamma(w + J) - trigamma(w + f.b));
            }
        }
        // d: Newton's step towards the peak, on the scale log(x / (1 - x)); one that goes too far is replaced by x = m, which always comes closer
        const double h = x * z * c, m = a / (a + b), d = (a + b) * (m - x) / (x * z * h);
        if (std::fabs(d) < 1e-4 || it == 100) {
            v += A * std::log(x) + B * std::log(z);
            for (int j = 0; j < J; ++j) {
                if (na[j] > 0) v += na[j] * std::log(y + j);
                if (nb[j] > 0) v += nb[j] * std::log(w + j);
            }
            for (auto& f : big) {
                if (f.a > J) v += std::lgamma(y + f.a) - std::lgamma(y + J);
                if (f.b > J) v += std::lgamma(w + f.b) - std::lgamma(w + J);
            }
            return v + lbeta(h * x, h * z) - h * (x * std::log(x) + z * std::log(z));
        }
        (m > x ? lo : hi) = x;
        x = 1 / (1 + z / x * std::exp(-d));
        if (!(x > lo && x < hi)) x = m;
    }
}
// How evenly the two copies of a genome are read at a heterozygous place: the share of the first is drawn from Beta(k, k). How likely every k is, is
// learned from such places and stays open where there are few. The widest law, k = 16, a standard deviation of 9 points around one half, is so wide
// because the copies are read about equally often: a few dozen odd places must not teach otherwise
struct Balance {
    // l: log-chance of every k
    static constexpr int N = 10;
    static constexpr double K[N] = {16, 22, 32, 45, 64, 90, 128, 180, 256, 512};
    std::array<double, N> l;
    Balance() { l.fill(-std::log((double)N)); }
    // log-chance that k of n reads, the families F among them, show the first copy, relative to fair draws of every read
    static double at(double k, double n, const std::vector<Family>& F, double apart, double x) {
        return drawn(k, n, F, apart, x, x) + n * 0.6931471805599453;
    }
    double spread(double k, double n, const std::vector<Family>& F, double apart) const {
        double m = l[0], z = NEG;
        for (double x : l) m = std::max(m, x);
        for (int i = 0; i < N; ++i)
            if (l[i] > m - 30) z = lse(z, l[i] + at(k, n, F, apart, K[i]));
        return z;
    }
    // f: log-likelihood of all places
    template <class F>
    void learn(F f) {
        double m = -1e300, t = 0;
        for (int i = 0; i < N; ++i) m = std::max(m, l[i] = f(K[i]));
        for (double x : l) t += std::exp(x - m);
        for (double& x : l) x -= m + std::log(t);
    }
    double typical() const {
        double t = 0;
        for (int i = 0; i < N; ++i) t += std::exp(l[i]) * std::log(K[i]);
        return std::exp(t);
    }
};
struct Model {
    // repeats: how much the curves of slippage (by quality stratum, and for all reads) and of length changes may bend from one copy number to the
    // next (precision, learned); chance of a slip before learning
    std::array<std::array<double, NQB + 1>, NCL> bend = [] {
        std::array<std::array<double, NQB + 1>, NCL> b;
        for (auto& x : b) x.fill(100);
        return b;
    }();
    std::array<std::array<double, 40>, 7> bendm = [] {
        std::array<std::array<double, 40>, 7> b;
        for (auto& x : b) x.fill(100);
        return b;
    }();
    std::array<std::array<double, KC>, NCL> slip0{};
    double turn = 0.2;  // breaks per difference as far as they change which copy is the older branch
    // e[q] = probability that a base of quality q is wrong
    std::array<double, 94> eq{};
    // sequencing errors depend on the neighbouring bases: factor on e[q] for reading x where the sample shows the 5-mer ctx in the direction of the
    // read (x = centre: mean over the three wrong bases); empty = 1
    std::vector<float> cx5;
    // ... and they cluster on some molecules, or some parts of a long one: the local error rate of a molecule is e times theta, theta ~ gamma(th_k,
    // th_k), seen through the errors around the base (exponential window th_tau)
    double th_k = 1e9, th_tau = 1e9, th_b = 1;
    // substitutions of the sample: rate of each change in its trinucleotide context relative to the mean rate (both strands together)
    std::array<double, 128> mut = [] {
        std::array<double, 128> m;
        m.fill(1.0);
        return m;
    }();
    static int mut_class(int l, int c, int r, int a) {
        if (l > 3 || c > 3 || r > 3 || a > 3) return -1;
        if (c == 0 || c == 2) {
            const int t = l;
            l = 3 - r;
            r = 3 - t;
            c = 3 - c;
            a = 3 - a;
        }
        return (((c == 3) * 4 + l) * 4 + r) * 4 + a;
    }
    // a read leaves the genome for good (chimera, adapter, far end of a rearrangement): rate per base, from the share of partly aligned reads
    double tail = 1e-5;
    double go_base = 3e-5;  // non-repeat gap open per base
    double ge = 0.1;        // gap extension
    // P(observed copies - true copies = d | class in sequencing orientation, true copies, tract quality stratum)
    typedef std::array<double, 2 * KD + 1> Row;
    std::array<std::array<std::array<Row, NQB>, KC>, NCL> slip{};
    // site effects: one site reports longer or shorter lengths than the average site, by e times the read-to-read spread of the lengths (where errors
    // are rare: the root of the error rate). Part of e follows from the flanking bases (context), the rest is random: one part that both strands of a
    // site share (normal law, width sb) and one part of each strand's own
    // (a mixture of normal laws of the widths WID with weights wo), both learned for every class and copy number
    // sd: unit of the effects, averaged over read qualities; entry 0 of sb and wo: the class as a whole
    static constexpr int NW = 5;
    std::array<std::array<double, KC>, 7> sd{}, sb{};
    std::array<std::array<std::array<double, NW>, KC>, 7> wo{};
    std::array<std::array<std::array<double, NSH * NSH>, KC>, 7>
        pair{};  // the same laws as probabilities of the two strands' effects on the grid SHN
    // unit of site effects, what each observed length says about the effect in that unit, and upper tails of the kernels
    std::array<std::array<std::array<double, NQB>, KC>, NCL> sq{};
    std::array<std::array<std::array<Row, NQB>, KC>, NCL> sc{};
    std::array<std::array<std::array<std::array<double, 2 * KD + 2>, NQB>, KC>, NCL> tl{};
    static int pc_of(int cls) { return cls < 4 ? (cls == 0 || cls == 3 ? 0 : 1) : cls - 2; }
    void summarize() {
        for (int s = 0; s < NCL; ++s)
            for (int c = 0; c < KC; ++c)
                for (int b = 0; b < NQB; ++b) {
                    const auto& K = slip[s][c][b];
                    auto& z = sc[s][c][b];
                    auto& t = tl[s][c][b];
                    double m = 0, v = 0;
                    for (int d = 0; d <= 2 * KD; ++d) {
                        m += K[d] * d;
                        v += K[d] * d * d;
                    }
                    const double u = sq[s][c][b] = std::sqrt(std::max(v - m * m, 1e-9));
                    for (int d = 0; d <= 2 * KD; ++d) z[d] = (d - m) / u;
                    t[2 * KD + 1] = 0;
                    for (int d = 2 * KD; d >= 0; --d) t[d] = t[d + 1] + K[d];
                }
        for (int p = 0; p < 7; ++p)
            for (int c = 0; c < KC; ++c) {
                double a = 0, n = 0;
                for (int s = 0; s < NCL; ++s)
                    if (pc_of(s) == p)
                        for (int b = 0; b < NQB; ++b) {
                            a += sq[s][c][b] * sq[s][c][b];
                            n += 1;
                        }
                sd[p][c] = std::sqrt(a / n);
            }
    }
    // expected site effect of single-base repeats from the 8 bases on either side as the read sees them, and its change with repeat length; linear,
    // learned from this BAM (one weight vector per sequenced base)
    // lam: precision of the weights' prior, learned too
    static constexpr int CW = 8, CF = 8 * CW + 48;
    std::array<std::vector<double>, 4> beta;
    std::array<double, 4> lam{1e3, 1e3, 1e3, 1e3};
    static constexpr int CMIN = 8;  // flanks are read from repeats of eight bases on; in shorter ones slips are too rare to show their part
    static double clen(int cp) { return std::clamp((cp - 13) / 5.0, -1.0, 1.5); }
    static int ctx_feats(const uint8_t* cx, bool rev, int* f) {  // cx: 12 bases before and 12 after the repeat on the reference strand
        // l[k], r[k]: k + 1 bases away from the repeat
        uint8_t l[CW], r[CW];
        auto cm = [](uint8_t b) { return (uint8_t)(b > 3 ? 4 : 3 - b); };
        for (int k = 0; k < CW; ++k) {
            l[k] = rev ? cm(cx[12 + k]) : cx[11 - k];
            r[k] = rev ? cm(cx[11 - k]) : cx[12 + k];
        }
        int n = 0;
        for (int k = 0; k < CW; ++k) {
            if (l[k] < 4) f[n++] = 4 * k + l[k];
            if (r[k] < 4) f[n++] = 4 * (CW + k) + r[k];
        }
        const int o = 8 * CW;
        if (l[0] < 4 && l[1] < 4) f[n++] = o + 4 * l[0] + l[1];
        if (r[0] < 4 && r[1] < 4) f[n++] = o + 16 + 4 * r[0] + r[1];
        if (l[0] < 4 && r[0] < 4) f[n++] = o + 32 + 4 * l[0] + r[0];
        return n;
    }
    double context(int u, int base, int cp, const uint8_t* cx, bool rev) const {
        if (u != 1 || base > 3 || cp < CMIN) return 0;
        const auto& B = beta[rev ? 3 - base : base];
        if (B.empty()) return 0;
        int f[2 * CW + 3];
        const int n = ctx_feats(cx, rev, f);
        const double t = clen(cp);
        double e = 0;
        for (int i = 0; i < n; ++i) e += B[f[i]] + t * B[CF + f[i]];
        return e;
    }
    // probability that a tract of this class and reference copy number carries a length variant
    std::array<std::array<double, KC>, NCL> pi_rep{};
    std::array<double, NQB - 1> qedge{};  // edges of mean error probability over the tract
    inline int qbin(double me) const {
        int b = 0;
        while (b < NQB - 1 && me > qedge[b]) ++b;
        return b;
    }
    double pi_snp = 1e-3, pi_indel = 1.2e-4;
    double r_hom = 0.6;     // homozygous : heterozygous ratio of substitutions (learned)
    double phi_hom = 0.01;  // share of homozygous sites that also carry some reads of another origin (learned)
    // Reads with the same ends: weight of a molecule of its own against that of every read seen before (see Family; learned, the average of its
    // logarithm). Copies are usually marked and left out, so that such reads are taken for many molecules until the sample shows otherwise
    double apart = 1e4;
    // share of repeats, by class, where errors pile up on one strand (learned)
    std::array<double, 7> pi_one{1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2, 1e-2};
    Balance even, even_gap;  // balance of the copies at heterozygous substitutions, and at insertions and deletions outside repeats (learned)
    double b_stray = 30, b_hom = 30;  // fraction of stray reads ~ Beta(1, b), at reference and at homozygous sites (learned)
    std::vector<double> lend;         // damage at read ends: log-frequency of every reach and strength (learned)
    // error-prone places: fraction of wrong reads ~ Beta(1, b) (learned); mean error rate of a base that one strand alone shows
    double b_hot = 4, e_mean = 2e-3;
    double eps_map = 3e-5;
    // per-site rate of artefacts confined to one strand, to read ends, to one molecule family, to partly aligned reads, of stray reads at low
    // fraction, and of error-prone places (learned)
    std::array<double, NART> pi_art{1e-5, 1e-5, 1e-6, 1e-6, 1e-5, 1e-5};
    // the rates are those of a place; it shows one of three other bases
    double art(const std::array<double, NART>& c) const {
        double t = NEG;
        for (int k = 0; k < NART; ++k) t = lse(t, c[k] + std::log(pi_art[k] / 3));
        return t;
    }
    // The same for insertions and deletions outside repeats, which have artefacts and error-prone places of their own (learned); stray reads are the
    // same for both kinds, and so is the law of their share
    std::array<double, NART> pi_gap{1e-6, 1e-6, 1e-7, 1e-7, 1e-6, 1e-6};
    double b_ghot = 4;
    double depth = 30, span = 150;  // mean depth, median aligned read length
    std::map<int, int> ploidy;      // contig id -> copy number (2 unless listed)
};
inline int slip_class(int u, int base, bool rev = false) { return u == 1 ? (base > 3 ? 0 : (rev ? 3 - base : base)) : u + 2; }

// ---------------------------------------------------------------- reads
struct Blk {
    int32_t r, q, len;
};  // matched block
struct Rd {
    int32_t pos = 0, end = 0, mpos = -1, tlen = 0;
    uint8_t mapq = 0, rev = 0, first = 1;
    bool paired = false;
    int32_t frag = -1, mate = -1;  // molecule, and the other read of it, if both lie over the same stretch
    int32_t qb = 0, qe = 0;        // usable query range (adapter-trimmed)
    int32_t lclip = 0, rclip = 0;
    // stretch of the reference the read may speak about: its aligned part and up to 1000 clipped bases on either side
    int from() const { return pos - std::min(lclip, 1000); }
    int to() const { return end + std::min(rclip, 1000); }
    // distance to the end of the aligned part
    int adist(int q) const { return std::max(0, std::min(q - m.front().q, m.back().q + m.back().len - 1 - q)); }
    // Distance of a difference to the nearer end of the read; nl, nr: bases of the read left and right of it, n: all. The start of a molecule is
    // given. Its far end may be given as well, as in amplicons, or move with the length of an insertion or deletion, as in reads of equal length; it
    // is counted along the read, less the bases which a deletion takes and this read still has (gone), so that in neither case the reads with the
    // change seem closer to their ends
    int edist(int nl, int nr, int n, int gone) const {
        const int d = rev ? nr : nl;
        return std::max(0, std::min(d, n - d - gone));
    }
    float w = 1.f;
    std::vector<std::pair<int, float>> bz;  // (phase block, log-odds of haplotype A)
    uint64_t fam = 0, nh = 0;
    // bases, qualities, error levels; fl: empty, or per base bit 0 = the mate reports this position, bit 1 = both mates (both strands) agree
    std::vector<uint8_t> s, q, z, fl;
    double err(int i) const { return err_table()[z[i]]; }
    bool shadow(int i) const { return !fl.empty() && (fl[i] & 1); }
    uint8_t strand(int i) const { return !fl.empty() && (fl[i] & 2) ? 2 : rev; }
    std::vector<Blk> m;
    std::vector<uint32_t> cg;
};
// query index aligned at the first matched ref position >= p ; returns ref position in rp
inline int q_ge(const Rd& r, int p, int& rp) {
    auto it = std::upper_bound(r.m.begin(), r.m.end(), p, [](int v, const Blk& b) { return v < b.r + b.len; });
    if (it == r.m.end()) return -1;
    rp = std::max<int>(p, it->r);
    return it->q + (rp - it->r);
}
inline int q_le(const Rd& r, int p, int& rp) {
    auto it = std::upper_bound(r.m.begin(), r.m.end(), p, [](int v, const Blk& b) { return v < b.r; });
    if (it == r.m.begin()) return -1;
    --it;
    rp = std::min<int>(p, it->r + it->len - 1);
    return it->q + (rp - it->r);
}

// ---------------------------------------------------------------- events & haplotypes
struct Ev {
    int32_t pos;
    int32_t rl;
    std::string alt;  // replaces ref[pos,pos+rl) by alt ; indels have no anchor base
    bool operator<(const Ev& o) const { return pos != o.pos ? pos < o.pos : (rl != o.rl ? rl < o.rl : alt < o.alt); }
    bool operator==(const Ev& o) const { return pos == o.pos && rl == o.rl && alt == o.alt; }
    bool snp() const { return rl == 1 && alt.size() == 1; }
};
inline void left_norm(const std::string& ref, int off, Ev& e, int lo) {
    // ref: string of chunk, off: genomic offset. pure insertion or pure deletion only
    if (e.rl > 0 && !e.alt.empty()) return;
    if (e.rl > 0) {
        while (e.pos > lo && ref[e.pos - 1 - off] == ref[e.pos + e.rl - 1 - off] && b2i(ref[e.pos - 1 - off]) < 4) --e.pos;
    } else {
        while (e.pos > lo && ref[e.pos - 1 - off] == e.alt.back() && b2i(ref[e.pos - 1 - off]) < 4) {
            e.alt.insert(e.alt.begin(), e.alt.back());
            e.alt.pop_back();
            --e.pos;
        }
    }
}
// right-most equivalent position of an indel
inline int right_ext(const std::string& ref, int off, const Ev& e) {
    int p = e.pos;
    int n = (int)ref.size();
    if (e.rl > 0) {
        while (p + e.rl - off < n && ref[p - off] == ref[p + e.rl - off]) ++p;
        return p + e.rl;
    }
    size_t k = 0;
    while (p - off < n && ref[p - off] == e.alt[k % e.alt.size()]) {
        ++p;
        ++k;
    }
    return p;
}

struct Hap {
    std::vector<Ev> ev;
    std::vector<uint8_t> b;  // sequence over the assembly region
    std::vector<Tract> tr;
    std::vector<int32_t> r2h;  // region ref offset -> hap column (for anchors)
    double lp = 0;             // log prior
    double sup = 0;
};

// ---------------------------------------------------------------- global affine alignment -> events
// The table covers a band of diagonals. A path that leaves the band by b + 1 diagonals opens two gaps, spends 2 (b + 1) gap bases more than necessary
// and loses b + 1 matches; the band is wide enough when that is worse than the result found, so that the alignment, ties included, is the one of the
// full table
inline void raw_align(const char* R, int n, const char* A, int m, std::vector<Ev>& raw) {
    raw.clear();
    int p = 0;
    while (p < n && p < m && R[p] == A[p]) ++p;
    int s = 0;
    while (s < n - p && s < m - p && R[n - 1 - s] == A[m - 1 - s]) ++s;
    int N = n - p - s, M = m - p - s;
    if (N == 0 && M == 0) return;
    if (N == 0 || M == 0) {
        raw.push_back({p, N, std::string(A + p, M)});
        return;
    }
    if (N == 1 && M == 1) {
        raw.push_back({p, 1, std::string(A + p, 1)});
        return;
    }
    const int MA = 1, MM = -4, GO = -6, GE = -1;
    const int INF = -1000000;
    static thread_local std::vector<int> H, E, F;
    static thread_local std::vector<uint8_t> tb;
    const int D = M - N, least = std::min(N, M);
    int lo = 0, W = 0;
    auto I = [&](int i, int j) { return (size_t)i * W + (j - i - lo); };
    for (int b = 16;;) {
        lo = std::max(-N, std::min(0, D) - b);
        const int hi = std::min(M, std::max(0, D) + b);
        W = hi - lo + 1;
        const size_t z = (size_t)(N + 1) * W;
        H.assign(z, INF);
        E.assign(z, INF);
        F.assign(z, INF);
        tb.assign(z, 0);
        H[I(0, 0)] = 0;
        for (int i = 0; i <= N; ++i)
            for (int j = std::max(0, i + lo), je = std::min(M, i + hi); j <= je; ++j) {
                if (!i && !j) continue;
                const size_t k = I(i, j);
                uint8_t t = 0;
                if (i && j - i < hi) {
                    int a = H[I(i - 1, j)] + GO + GE, b = E[I(i - 1, j)] + GE;
                    if (b > a) t |= 4;
                    E[k] = std::max(a, b);
                }
                if (j && j - i > lo) {
                    int a = H[I(i, j - 1)] + GO + GE, b = F[I(i, j - 1)] + GE;
                    if (b > a) t |= 8;
                    F[k] = std::max(a, b);
                }
                int d = (i && j) ? H[I(i - 1, j - 1)] + (R[p + i - 1] == A[p + j - 1] ? MA : MM) : INF;
                int h = d;
                uint8_t c = 0;
                if (E[k] > h) {
                    h = E[k];
                    c = 1;
                }
                if (F[k] > h) {
                    h = F[k];
                    c = 2;
                }
                H[k] = h;
                tb[k] = t | c;
            }
        const int need = MA * least + 2 * GO + GE * std::abs(D) - H[I(N, M)];
        if ((b + 1) * (MA - 2 * GE) > need || (lo == -N && hi == M)) break;
        b = need / (MA - 2 * GE) + 1;
    }
    int i = N, j = M, st = 0;
    while (i > 0 || j > 0) {
        uint8_t t = tb[I(i, j)];
        if (st == 0) {
            int c = t & 3;
            if (c == 0) {
                if (R[p + i - 1] != A[p + j - 1]) raw.push_back({p + i - 1, 1, std::string(1, A[p + j - 1])});
                --i;
                --j;
            } else st = c;
        } else if (st == 1) {
            bool ext = t & 4;
            int gp = p + i - 1;
            if (!raw.empty() && raw.back().rl > 0 && raw.back().alt.empty() && raw.back().pos == gp + 1) {
                raw.back().pos = gp;
                raw.back().rl++;
            } else raw.push_back({gp, 1, ""});
            --i;
            if (!ext) st = 0;
        } else {
            bool ext = t & 8;
            int gp = p + i;
            if (!raw.empty() && raw.back().rl == 0 && raw.back().pos == gp) raw.back().alt.insert(raw.back().alt.begin(), A[p + j - 1]);
            else raw.push_back({gp, 0, std::string(1, A[p + j - 1])});
            --j;
            if (!ext) st = 0;
        }
    }
    std::reverse(raw.begin(), raw.end());
}
inline void norm_events(const std::string& ref, int roff, int rs, std::vector<Ev>& ev) {
    int lo = rs;  // left-normalise without crossing the previous event
    for (auto& e : ev) {
        if (!e.snp() && (e.rl == 0 || e.alt.empty())) left_norm(ref, roff, e, lo);
        lo = e.pos + e.rl;
    }
}
// both tie-breaking directions, so the representation does not depend on the strand
inline void align_events(const std::string& ref, int roff, int rs, int re, const std::string& alt, std::vector<Ev>& fw, std::vector<Ev>& bw) {
    int n = re - rs, m = (int)alt.size();
    const char* R = ref.data() + (rs - roff);
    raw_align(R, n, alt.data(), m, fw);
    for (auto& e : fw) e.pos += rs;
    norm_events(ref, roff, rs, fw);
    std::string r2(R, n), a2 = alt;
    std::reverse(r2.begin(), r2.end());
    std::reverse(a2.begin(), a2.end());
    raw_align(r2.data(), n, a2.data(), m, bw);
    for (auto& e : bw) {
        e.pos = re - (e.pos + e.rl);
        std::reverse(e.alt.begin(), e.alt.end());
    }
    std::reverse(bw.begin(), bw.end());
    norm_events(ref, roff, rs, bw);
}

// ---------------------------------------------------------------- pair-HMM with repeat-tract block transitions
struct HmmBuf {
    std::vector<double> M0, I0, D0, M1, I1, D1;
    std::vector<std::vector<double>> pend;
    std::vector<double> pe, st, leave;
};
// Part of a read that is laid on the haplotypes: read index, query range, whether either end is tied to the reference, and where. If neither is, as
// in a read that lies wholly between the first and the last change, rl is the place of its base rr
struct Slice {
    int ri;
    int qs, qe;
    bool al, ar;
    int rl, rr;
    bool operator==(const Slice& o) const { return ri == o.ri && qs == o.qs && qe == o.qe && al == o.al && ar == o.ar && rl == o.rl && rr == o.rr; }
};
// log P(read slice | haplotype)
// best: the highest value any other haplotype has reached for this read; a haplotype that cannot come within 60 of it is not worth a table
inline double pair_hmm(const Rd& rd, const Slice& sl, const Hap& h, int rs /*region start*/, const Model& md, HmmBuf& B, int band,
                       double best = NEG) {
    const int n = sl.qe - sl.qs, m = (int)h.b.size();
    const uint8_t* s = rd.s.data() + sl.qs;
    const uint8_t* q = rd.q.data() + sl.qs;
    const uint8_t* z = rd.z.data() + sl.qs;
    const auto& ER = err_table();
    // expected diagonals (hap column of read row 0) from both anchors
    int dL, dR;
    if (sl.al) dL = h.r2h[sl.rl - rs];
    else dL = 1 << 29;
    if (sl.ar) dR = h.r2h[sl.rr - rs] + 1 - n;
    else dR = 1 << 29;
    if (!sl.al && !sl.ar) dL = dR = h.r2h[sl.rl - rs] - (sl.rr - sl.qs);
    else if (!sl.al) dL = dR;
    else if (!sl.ar) dR = dL;
    // a difference in length between read and haplotype must be paid for by gaps, less what changes of repeat length can take up
    if (sl.al && sl.ar) {
        int gap = std::abs(dL - dR);
        for (auto& T : h.tr) gap -= KD * T.u;
        if (gap > 0) {
            const double top = std::log(md.go_base) + gap * std::log(md.ge);
            if (top < best - 60) return top;
        }
    }
    // from a loose end, a gap longer than this always costs more than leaving the genome
    else
        band = std::min(band, 12 + (int)((n * std::log(4.0) + std::max(0.0, std::log(md.go_base / md.tail))) / -std::log(md.ge)));
    int dmin = std::min(dL, dR) - band, dmax = std::max(dL, dR) + band;
    if (!sl.al || !sl.ar) {
        dmin -= band;
        dmax += band;
    }
    auto& M0 = B.M0;
    auto& I0 = B.I0;
    auto& D0 = B.D0;
    auto& M1 = B.M1;
    auto& I1 = B.I1;
    auto& D1 = B.D1;
    M0.assign(m + 2, 0);
    I0.assign(m + 2, 0);
    D0.assign(m + 2, 0);
    M1.assign(m + 2, 0);
    I1.assign(m + 2, 0);
    D1.assign(m + 2, 0);
    const int nt = (int)h.tr.size();
    B.pend.resize(nt);
    for (int t = 0; t < nt; ++t) B.pend[t].assign(n + 2, 0.0);
    B.pe.assign(n + 1, 0.0);
    for (int i = 0; i < n; ++i) B.pe[i + 1] = B.pe[i] + (q[i] < 3 ? 0.05 : md.eq[q[i]]);
    // stay-probability of a tract as this read sees it (stratum of the bases around the expected location)
    double K0[64];
    for (int t = 0; t < nt; ++t) {
        const auto& T = h.tr[t];
        int a = std::clamp(T.s - dL, 0, n), b = std::clamp(T.e - dR, 0, n);
        double me = b > a ? (B.pe[b] - B.pe[a]) / (b - a) : B.pe[n] / std::max(1, n);
        if (t < 64) K0[t] = md.slip[slip_class(T.u, h.b[T.s], rd.rev)][std::min(KC - 1, (T.e - T.s) / T.u)][md.qbin(me)][KD];
    }
    // a path pays for the length of a repeat once, on the step that takes it past the last base of the repeat
    B.leave.assign(m + 2, 1.0);
    for (int t = 0; t < std::min(nt, 64); ++t) B.leave[h.tr[t].e] *= K0[t];
    // leaving a repeat t by a change of length may also take the path past the end of a repeat that began before t and ends in it: that one was read
    // at its full length
    double also[64];
    for (int t = 0; t < std::min(nt, 64); ++t) {
        also[t] = 1;
        for (int o = 0; o < std::min(nt, 64); ++o)
            if (h.tr[o].s < h.tr[t].s && h.tr[o].e > h.tr[t].s && h.tr[o].e <= h.tr[t].e) also[t] *= K0[o];
    }
    const double INIT = 1e250;
    const double go = md.go_base, ge = md.ge, stay = 1 - 2 * go, gx = 1 - ge;
    // initialise row 0
    if (sl.al) {
        int c = std::clamp(dL, 0, m);
        double v = INIT;
        for (int t = 0; t < nt; ++t) {
            const auto& T = h.tr[t];
            if (t < 64 && c > T.s && c < T.e) v /= K0[t];
        }
        M0[c] = v;
    } else {
        int a = std::max(0, dmin), b = std::min(m, dmax);
        B.st.assign(m + 1, INIT);  // weight of a read that starts at each column; a start inside a repeat does not pay for the repeat's length
        for (int t = 0; t < std::min(nt, 64); ++t)
            for (int j = h.tr[t].s + 1; j < h.tr[t].e; ++j) B.st[j] /= K0[t];
        for (int j = a; j <= b; ++j) M0[j] = B.st[j];
        for (int t = 0; t < nt; ++t) {
            const auto& T = h.tr[t];
            const int len = T.e - T.s, u = T.u, cp = len / u, cc = std::min(KC - 1, cp);
            if (T.e < a || T.s > b) continue;
            const auto& KQ = md.slip[slip_class(u, h.b[T.s], rd.rev)][cc];
            for (int x = len + 1; x <= std::min(n, len + KD * u); ++x) {
                double pr = 1;
                for (int i = 0; i < x && pr > 1e-30; ++i) {
                    int qb = s[i], hb = h.b[T.e - 1 - (x - 1 - i) % u];
                    double e = ER[z[i]];
                    pr *= (qb > 3 || q[i] < 3) ? 0.25 : (qb == hb ? 1 - e : e / 3);
                }
                if (pr <= 1e-30) continue;
                double tl = 0;
                const auto& K = KQ[md.qbin(B.pe[x] / x)];
                for (int d = (x - len + u - 1) / u; d <= KD; ++d) tl += K[d + KD];
                B.pend[t][x] += INIT * pr * tl;
            }
        }
    }
    double fin = 0;
    // tract lookup by start column / end column
    for (int i = 0; i <= n; ++i) {
        // M0.. holds row i
        int lo = std::max(0, i + dmin), hi = std::min(m, i + dmax);
        // paths that crossed a repeat with another length than the haplotype's arrive behind it
        if (i > 0)
            for (int t = 0; t < nt; ++t) {
                const int c1 = h.tr[t].e;
                if (c1 >= lo && c1 <= hi) M0[c1] += B.pend[t][i];
            }
        // an end of the read that is not tied to the reference may be foreign: any number of random bases before the first or after the last one that
        // belongs here
        if (i > 0 && i < n) {
            if (!sl.al) {
                const double w = md.tail * std::pow(0.25, i);
                for (int j = lo; j <= hi; ++j) M0[j] += w * B.st[j];
            }
            if (!sl.ar) {
                double x = 0;
                for (int j = lo; j <= hi; ++j) x += M0[j] + I0[j] * gx;
                fin += x * md.tail * std::pow(0.25, n - i);
            }
        }
        // deletions within the row
        if (i > 0 || sl.al)
            for (int j = std::max(1, lo); j <= hi; ++j) D0[j] = (M0[j - 1] * go + D0[j - 1] * ge) * B.leave[j];
        if (i == n) break;
        // tract entries at row i
        for (int t = 0; t < nt; ++t) {
            const auto& T = h.tr[t];
            int c0 = T.s;
            if (c0 < lo || c0 > hi) continue;
            double S = (M0[c0] + (I0[c0] + D0[c0]) * gx) * (t < 64 ? also[t] : 1.0);
            if (S <= 0) continue;
            int u = T.u, cp = (T.e - T.s) / u, rem = (T.e - T.s) - cp * u, c = std::min(KC - 1, cp);
            const auto& KQ = md.slip[slip_class(u, h.b[T.s], rd.rev)][c];
            double cum = S;
            const int mxd = KD;
            int maxm = std::min(n - i, (cp + mxd) * u + rem);
            double tail_ok = 0;
            for (int x = 1; x <= maxm; ++x) {
                int qb = s[i + x - 1];
                double e = ER[z[i + x - 1]];
                int hb = h.b[c0 + (x - 1) % u];
                double p = (qb > 3 || q[i + x - 1] < 3) ? 0.25 : (qb == hb ? 1 - e : e / 3);
                cum *= p;
                if (cum < S * 1e-30) {
                    cum = 0;
                    break;
                }
                int y = x - rem;
                if (y > 0 && y % u == 0) {
                    int d = y / u - cp;
                    if (d != 0 && d >= -KD && d <= KD) B.pend[t][i + x] += cum * KQ[md.qbin((B.pe[i + x] - B.pe[i]) / x)][d + KD];
                }
            }
            // read ends inside an expanded tract
            if (!sl.ar && cum > 0 && maxm == n - i) {
                int over = (n - i) - (T.e - T.s);
                if (over > 0) {
                    double tl = 0;
                    const auto& K = KQ[md.qbin((B.pe[n] - B.pe[i]) / std::max(1, n - i))];
                    for (int d = (over + u - 1) / u; d <= KD; ++d) tl += K[d + KD];
                    tail_ok = cum * tl;
                }
            }
            fin += tail_ok;
        }
        // next row
        int qb = s[i];
        double e = ER[z[i]];
        bool un = (qb > 3 || q[i] < 3);
        double pm = un ? 0.25 : 1 - e, px = un ? 0.25 : e / 3;
        int lo1 = std::max(0, i + 1 + dmin), hi1 = std::min(m, i + 1 + dmax);
        if (lo1 > hi1) return fin > 0 ? std::log(fin) - std::log(INIT) : -1e9;
        std::fill(M1.begin() + std::max(0, lo1 - 1), M1.begin() + std::min(m + 1, hi1 + 2), 0.0);
        std::fill(I1.begin() + std::max(0, lo1 - 1), I1.begin() + std::min(m + 1, hi1 + 2), 0.0);
        std::fill(D1.begin() + std::max(0, lo1 - 1), D1.begin() + std::min(m + 1, hi1 + 2), 0.0);
        for (int j = lo1; j <= hi1; ++j) {
            if (j > 0) {
                double pr = (h.b[j - 1] == qb) ? pm : px;
                if (un) pr = 0.25;
                M1[j] = pr * (M0[j - 1] * stay + (I0[j - 1] + D0[j - 1]) * gx) * B.leave[j];
            }
            I1[j] = 0.25 * (M0[j] * go + I0[j] * ge);
        }
        std::swap(M0, M1);
        std::swap(I0, I1);
        std::swap(D0, D1);
    }
    if (sl.ar) {
        int c = std::clamp(h.r2h[sl.rr - rs] + 1, 0, m);
        fin += M0[c] + (I0[c] + D0[c]) * gx;
    }
    // only what this row reached: older rows are still written beside the band
    else
        for (int j = std::max(0, n + dmin); j <= std::min(m, n + dmax); ++j) fin += M0[j] + I0[j] * gx;
    if (!(fin > 0)) return -1e9;
    return std::log(fin) - std::log(INIT);
}
}  // namespace hap
