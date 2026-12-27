#pragma once
// Bayesian haplotype engine: one generative model for every sequencing technology, with every rate learned from the sample itself.
#include <bit>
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
// the value below which half of the weight lies, or the share q of it; v: values and their weights
typedef std::vector<std::pair<double, double>> Weighted;
inline double weighted_median(Weighted v, double q = 0.5) {
    std::sort(v.begin(), v.end());
    double n = 0, c = 0;
    for (auto& x : v) n += x.second;
    for (auto& x : v)
        if ((c += x.second) >= q * n) return x.first;
    return v.empty() ? 0 : v.back().first;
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
inline uint64_t mix64(uint64_t h) {
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= h >> 33;
    return h;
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
// The tracts of a sequence b (0 to 3, 4: unknown) of length n that touch one of the stretches in `where`
inline std::vector<Tract> find_tracts(const uint8_t* b, int n, const std::vector<std::array<int, 2>>& where) {
    std::vector<Tract> out;
    // where a repeat of unit u ends: bit k tells whether base i + k is unknown or differs from the one u before it. Eight bases are compared at once,
    // as the bytes of a number, and the marks of the bytes are drawn together by a multiplication
    auto ends = [&](int i, int u) {
        uint64_t r = 0;
        for (int k = 0; k < 64; k += 8) {
            uint64_t x = 0x0404040404040404ULL, y = 0;
            const int m = std::clamp(n - i - k, 0, 8);
            if (m > 0) {
                std::memcpy(&x, b + i + k, m);
                std::memcpy(&y, b + i + k - u, m);
            }
            r |= ((((((x ^ y) + 0x7f7f7f7f7f7f7f7fULL) | x << 5) >> 7 & 0x0101010101010101ULL) * 0x0102040810204080ULL) >> 56) << k;
        }
        return r;
    };
    for (auto& w : where)
        for (int u = 1; u <= 6; ++u) {
            // back to where a repeat that is under way began
            const int need = tract_min_len(u) - u;
            int i = std::max(u, w[0]);
            while (i > u && b[i - 1] < 4 && b[i - 1] == b[i - 1 - u]) --i;
            while (i <= std::min(w[1] + u - 1, n - 1)) {
                // bit k: does a run of `need` equal bases begin here?
                uint64_t g = ~ends(i, u);
                for (int k = need - 1, d = 1; k > 0; k -= d, d *= 2) {
                    const int m = std::min(k, d);
                    g &= g >> m;
                    if (m < d) break;
                }
                if (const int most = 65 - need; most < 64) g &= (1ULL << most) - 1;
                if (!g) {
                    i += 65 - need;
                    continue;
                }
                const int s = i + std::countr_zero(g);
                if (s > w[1] + u - 1) break;
                int e = s + need;
                for (uint64_t x; !(x = ends(e, u)) || (e += std::countr_zero(x), false);) e += 64;
                // the unit is itself a repeat of a shorter one
                bool sub = false;
                for (int d = 1; d < u && !sub; ++d)
                    if (u % d == 0) {
                        sub = true;
                        for (int k = s - u + d; k < s && sub; ++k) sub = b[k] == b[k - d];
                    }
                if (!sub) out.push_back({s - u, e, u});
                i = e + 1;
            }
        }
    std::sort(out.begin(), out.end(), [](const Tract& a, const Tract& b) { return a.s != b.s ? a.s < b.s : a.u < b.u; });
    out.erase(std::unique(out.begin(), out.end(), [](const Tract& a, const Tract& b) { return a.s == b.s && a.u == b.u; }), out.end());
    return out;
}

// ---------------------------------------------------------------- short stretches
// Runs of up to three equal bases, and pairs, which are two copies of a unit of two bases: how often a read shows one unit less, or one more, depends
// on the bases around them. A word is such a stretch with the three bases on either side, in the direction of the read
struct Words {
    static constexpr int SIDE = 3, RUN = 3, NF = 1 << (4 * SIDE), NK = 4 * RUN + 16, N = NK * NF;
    std::array<std::vector<float>, 2> rate;  // chance of one unit less, and of one more; empty: not learned
    bool known() const { return !rate[0].empty(); }
    // number of the word of the stretch [s, e), whose unit has u bases, in the sequence b of n bases; -1: a base of it is unknown
    static int at(const uint8_t* b, int n, int s, int e, int u, bool rev) {
        if (s < SIDE || e + SIDE > n) return -1;
        const int L = u == 1 ? e - s : 4, o = rev ? e - 1 : s, d = rev ? -1 : 1;
        bool ok = true;
        auto B = [&](int k) {  // the k-th base in the direction of the read
            const int x = b[o + d * k];
            ok &= x < 4;
            return rev ? 3 - x : x;
        };
        int w = u == 1 ? 4 * (L - 1) + B(0) : 4 * RUN + 4 * B(0) + B(1);
        for (int j = 1; j <= SIDE; ++j) w = w * 16 + 4 * B(-j) + B(L - 1 + j);
        return ok ? w : -1;
    }
};
// every run of up to three equal bases, then every pair, as f(start, end, bases of the unit)
template <class F>
void each_short(const uint8_t* b, int n, F f) {
    for (int s = 0, e; s < n; s = e) {
        for (e = s + 1; e < n && b[e] == b[s]; ++e) {}
        if (b[s] < 4 && e - s <= Words::RUN) f(s, e, 1);
    }
    for (int s = 0; s + 4 <= n; ++s)
        if (b[s] < 4 && b[s + 1] < 4 && b[s] != b[s + 1] && b[s + 2] == b[s] && b[s + 3] == b[s + 1] && (!s || b[s - 1] != b[s + 1])) {
            int e = s + 4;
            while (e < n && b[e] == b[e - 2]) ++e;
            if (e - s < 6) f(s, e, 2);
        }
}
// What gaps cost along a haplotype, for the reads of one strand. lose: root of the chance to begin, or to end, the loss of bases with this one; stay:
// chance that no gap begins at it; on: chance that a loss goes on across an edge between two bases; left, right: chance to gain at an edge the base
// before it, or the one behind it, on top of any other base
struct Gaps {
    std::vector<double> lose, stay, on, left, right;
    bool operator==(const Gaps&) const = default;
};
// ---------------------------------------------------------------- slippage + error model
static constexpr int KD = 8;   // most copies that a read shows beyond the true ones
static constexpr int KC = 41;  // copies bucket 0..40
static constexpr int KL = KC - 1, KR = KL + KD + 1;  // a read may show any smaller number: changes -KL..KD
static constexpr int NQB = 5;  // strata of base-quality over a tract (edges = quantiles of this BAM)
// 0..3: runs of A, C, G, T as sequenced; 4..9: units of two bases, AC, AG, AT, CG, CT, GT in either order; 10..13: units of 3 to 6
static constexpr int NCL = 14;
// effects of a site on the log-odds that a read shows more copies: at a site with effect e the odds of showing at most so many are e^-e times those of
// an average site
static constexpr int NSH = 15;
static const double SHN[NSH] = {-4, -2.8, -2, -1.4, -0.95, -0.6, -0.3, 0, 0.3, 0.6, 0.95, 1.4, 2, 2.8, 4};
// bins of the whole effect, for counting
static constexpr int NEF = 33;
static constexpr double EFW = 0.5;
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
static constexpr int NART = 6;   // kinds of artefacts, see confined()
static constexpr int NSTR = 12;  // rates of an artefact among the reads that it can hit: weights of equal size under Jeffreys' law
// log of the gamma function, x > 0. That of the library stores a sign in a variable that all threads share, so that they wait for each other
inline double lgam(double x) {
    double p = 1;
    for (; x < 8; ++x) p *= x;
    const double r = 1 / x, q = r * r;
    return (x - 0.5) * std::log(x) - x + 0.91893853320467274 +
           r * (1.0 / 12 - q * (1.0 / 360 - q * (1.0 / 1260 - q * (1.0 / 1680 - q * (1.0 / 1188 - q * (691.0 / 360360 - q / 156)))))) -
           (p == 1 ? 0 : std::log(p));
}
inline double lbeta(double a, double b) { return lgam(a) + lgam(b) - lgam(a + b); }
// its first and its second derivative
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
    double p = 1;
    if (m <= 12)
        for (int i = 0; i < (int)m; ++i) p *= x + i;
    return (m > 12 ? lgam(x + m) - lgam(x) : std::log(p)) + (k > m ? (k - m) * std::log(x + m) : 0);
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
    int ja = 0, jb = 0;
    std::vector<Family> big;
    for (auto& f : F) {
        A -= f.a;
        B -= f.b;
        v -= rising(apart, f.a + f.b);
        for (int j = 0; j < J && j < f.a; ++j) na[j] += std::min(1.0, f.a - j), ja = std::max(ja, j + 1);
        for (int j = 0; j < J && j < f.b; ++j) nb[j] += std::min(1.0, f.b - j), jb = std::max(jb, j + 1);
        if (f.a > J || f.b > J) big.push_back(f);
    }
    A = std::max(A, p);
    B = std::max(B, q);
    // a, b: molecules with the property, and without, if the rate is x
    for (int it = 0;; ++it) {
        const double z = 1 - x, y = apart * x, w = apart * z, g = apart * apart;
        double a = A, b = B, c = A / (x * x) + B / (z * z);
        for (int j = 0; j < ja; ++j) {
            const double r = 1 / (y + j);
            a += na[j] * y * r;
            c += g * na[j] * r * r;
        }
        for (int j = 0; j < jb; ++j) {
            const double t = 1 / (w + j);
            b += nb[j] * w * t;
            c += g * nb[j] * t * t;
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
            for (int j = 0; j < ja; ++j) v += na[j] * std::log(y + j);
            for (int j = 0; j < jb; ++j) v += nb[j] * std::log(w + j);
            for (auto& f : big) {
                if (f.a > J) v += lgam(y + f.a) - lgam(y + J);
                if (f.b > J) v += lgam(w + f.b) - lgam(w + J);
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
    std::array<std::array<std::array<double, KR>, NQB + 1>, NCL> bends = [] {
        std::array<std::array<std::array<double, KR>, NQB + 1>, NCL> a;
        for (auto& x : a)
            for (auto& y : x) y.fill(30.0);
        return a;
    }();
    std::array<std::array<double, NQB + 1>, NCL> bendl = [] {
        std::array<std::array<double, NQB + 1>, NCL> b;
        for (auto& x : b) x.fill(100);
        return b;
    }();
    std::array<std::array<double, 40>, 7> bendm = [] {
        std::array<std::array<double, 40>, 7> b;
        for (auto& x : b) x.fill(100);
        return b;
    }();
    std::array<std::array<double, KC>, NCL> slip0{}, scatter{};  // the usual one, and what the reads of a typical repeat show
    std::array<std::array<int, KC>, NCL> bias{};  // change that the machine shows at a typical repeat, before learning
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
    Words words;             // short stretches (learned)
    int laws = 0;            // how often the laws of gaps have been learned: reads that were laid out by older ones are laid out anew
    double amiss = 0.02;     // share of places where the phase of the reads does not hold (learned)
    double late = 1e-3;      // share of heterozygous substitutions that arose after the zygote, so that only some of the cells have them (learned)
    // the same for one place, where what is seen on either side of it is x times as likely if it does not
    double misphased(double x) const { return std::clamp(amiss * x / (amiss * x + 1 - amiss), 1e-200, 1.0); }
    // P(observed copies - true copies = d | class in sequencing orientation, true copies, tract quality stratum), for a read that counts the copies
    typedef std::array<double, KR> Row;
    std::array<std::array<std::array<Row, NQB>, KC>, NCL> slip{};
    // A read may lose count: where a run is longer than the pore can see, or where a molecule runs badly. What it then shows, by the number of copies,
    // follows one law per class, whatever the truth. lose: chance of that by class, true copies and stratum; ormore: chance of a number or more
    static constexpr int NL = 2 * KC;
    std::array<std::array<std::array<double, NQB>, KC>, NCL> lose{};
    std::array<std::array<double, NL>, NCL> lost{}, ormore{};
    // both kinds of reads together, by the number of copies shown: the law by which reads cross a repeat of a haplotype
    typedef std::array<std::array<double, KC + KD>, NQB> Law;
    std::array<std::array<Law, KC>, NCL> shown{};
    // site effects: one site reports longer or shorter lengths than the average site, by e on the log-odds of showing more. Part of e follows from the
    // flanking bases (context), the rest is random: one part that both strands of a site share (normal law, width sb) and one part of each strand's own
    // (a mixture of normal laws of the widths WID with weights wo), both learned for every class and copy number; entry 0: the class as a whole
    static constexpr int NW = 5;
    std::array<std::array<double, KC>, 7> sb{};
    // how much more alike the reads of one strand at one site are than draws from the law of its class: correlation of two reads
    std::array<std::array<double, KC>, 7> alike{};
    std::array<std::array<std::array<double, NW>, KC>, 7> wo{};
    std::array<std::array<std::array<double, NSH * NSH>, KC>, 7>
        pair{};  // the same laws as probabilities of the two strands' effects on the grid SHN
    // chance of a change by d or less, and by d or more, at an average site
    std::array<std::array<std::array<Row, NQB>, KC>, NCL> cum{};
    std::array<std::array<std::array<std::array<double, KR + 1>, NQB>, KC>, NCL> tl{};
    void summarize() {
        for (int s = 0; s < NCL; ++s)
            for (int c = 0; c < KC; ++c)
                for (int b = 0; b < NQB; ++b) {
                    const auto& K = slip[s][c][b];
                    auto& t = tl[s][c][b];
                    double x = 0;
                    for (int d = 0; d < KR; ++d) cum[s][c][b][d] = x += K[d];
                    t[KR] = 0;
                    for (int d = KR - 1; d >= 0; --d) t[d] = t[d + 1] + K[d];
                }
        for (int s = 0; s < NCL; ++s) {
            double t = 0;
            for (int n = NL - 1; n >= 0; --n) ormore[s][n] = t += lost[s][n];
            for (int c = 0; c < KC; ++c)
                for (int b = 0; b < NQB; ++b)
                    for (int n = 0; n < KC + KD; ++n)
                        shown[s][c][b][n] = (n - c <= KD ? (1 - lose[s][c][b]) * slip[s][c][b][n - c + KL] : 0.0) + lose[s][c][b] * lost[s][n];
        }
    }
    // expected site effect of single-base repeats from the 8 bases on either side as the read sees them, a piecewise linear function of the length of the
    // repeat with the knots KNOT; linear, learned from this BAM (one weight vector per sequenced base)
    // lam: precision of the weights' prior, learned too
    static constexpr int CW = 8, CF = 8 * CW + 48, NK = 5;
    static constexpr double KNOT[NK] = {4, 6, 9, 13, 20};
    std::array<std::vector<double>, 4> beta;
    std::array<double, 4> lam{1e3, 1e3, 1e3, 1e3};
    // the knot below a length, and how far the length is on the way to the next one
    static std::pair<int, double> knot(int cp) {
        int k = 0;
        while (k + 2 < NK && cp >= KNOT[k + 1]) ++k;
        return {k, std::clamp((cp - KNOT[k]) / (KNOT[k + 1] - KNOT[k]), 0.0, 1.0)};
    }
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
        if (u != 1 || base > 3) return 0;
        const auto& B = beta[rev ? 3 - base : base];
        if (B.empty()) return 0;
        int f[2 * CW + 3];
        const int n = ctx_feats(cx, rev, f);
        const auto [k, t] = knot(cp);
        double e = 0;
        for (int i = 0; i < n; ++i) e += (1 - t) * B[k * CF + f[i]] + t * B[(k + 1) * CF + f[i]];
        return std::clamp(e, SHN[0], SHN[NSH - 1]);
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
    // log-frequency of the rates at which the reads of one strand show an artefact of that strand, for substitutions and for changes of length
    std::array<double, NSTR> side =
                                 [] {
                                     std::array<double, NSTR> l;
                                     l.fill(-std::log((double)NSTR));
                                     return l;
                                 }(),
                             gside = side;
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
// Kind of a repeat for the machine, by the number of bases in its unit and what these are (code: the base, or four times the first plus the second one)
inline int slip_class(int u, int code, bool rev = false) {
    if (u == 1) return code > 3 ? 0 : rev ? 3 - code : code;
    if (u > 2) return u + 7;
    int x = std::min(code >> 2, code & 3), y = std::max(code >> 2, code & 3);
    if (rev) std::tie(x, y) = std::pair(3 - y, 3 - x);
    return x == y || y > 3 ? 4 : 3 + y + (x ? x + 1 : 0);
}
inline int unit_of(int cls) { return cls < 4 ? 1 : cls < 10 ? 2 : cls - 7; }
inline int unit_code(const uint8_t* b, const Tract& T) { return T.u == 2 ? 4 * b[T.s] + b[T.s + 1] : b[T.s]; }

// ---------------------------------------------------------------- reads
struct Blk {
    int32_t r, q, len;
};  // matched block
// A piece of a store: used like a vector, but without a place of its own on the heap
template <class T>
struct Part {
    T* p = nullptr;
    uint32_t n = 0;
    T& operator[](size_t i) { return p[i]; }
    const T& operator[](size_t i) const { return p[i]; }
    size_t size() const { return n; }
    bool empty() const { return !n; }
    T* data() { return p; }
    const T* data() const { return p; }
    T* begin() { return p; }
    T* end() { return p + n; }
    const T* begin() const { return p; }
    const T* end() const { return p + n; }
    const T& front() const { return p[0]; }
    const T& back() const { return p[n - 1]; }
};
// The bases of all reads of a stretch lie here in the order in which they were read, and the next stretch takes the same blocks again
struct Store {
    struct Block {
        std::unique_ptr<uint8_t[]> p;
        size_t n;
    };
    std::vector<Block> v;
    size_t b = 0, at = 0;
    void clear() { b = at = 0; }
    template <class T>
    Part<T> take(size_t n) {
        const size_t k = (n * sizeof(T) + 15) / 16 * 16;
        while (b < v.size() && at + k > v[b].n) {
            ++b;
            at = 0;
        }
        if (b == v.size()) {
            const size_t m = std::max(k, (size_t)1 << 22);
            v.push_back({std::unique_ptr<uint8_t[]>(new uint8_t[m]), m});
        }
        T* p = (T*)(v[b].p.get() + at);
        at += k;
        return {p, (uint32_t)n};
    }
};
struct Rd {
    int32_t pos = 0, end = 0, mpos = -1, tlen = 0;
    // places: how many other places of the reference the read fits as well, if the aligner tells
    uint8_t mapq = 0, rev = 0, first = 1, places = 0;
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
    uint64_t fam = 0, nh = 0;
    // bases, qualities, error levels; fl: empty, or per base bit 0 = the mate reports this position, bit 1 = both mates (both strands) agree
    Part<uint8_t> s, q, z, fl;
    double err(int i) const { return err_table()[z[i]]; }
    bool shadow(int i) const { return !fl.empty() && (fl[i] & 1); }
    uint8_t strand(int i) const { return !fl.empty() && (fl[i] & 2) ? 2 : rev; }
    Part<Blk> m;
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

// The substitutions that a slip of the machine turns into the change of length e: with one more or one less of the units of a repeat beside it, e is a
// single substitution. Where a base between two runs has become one of them, say, the run is longer than most reads show, and what they show is the
// loss of that base. ref: string of chunk, off: genomic offset. slip: what the machine does to the sequence with the substitution
struct Hidden {
    Ev sub, slip;
};
inline std::vector<Hidden> hidden(const std::string& ref, int off, Ev e) {
    std::vector<Hidden> out;
    const int n = (int)ref.size(), k = e.rl ? e.rl : (int)e.alt.size();
    if (e.rl && !e.alt.empty()) return out;
    left_norm(ref, off, e, off);
    int q = e.pos - off;
    // the stretch of the reference at p becomes to
    auto turn = [&](int p, const std::string& to, const Ev& slip) {
        int at = -1;
        for (int i = 0; i < k; ++i)
            if (ref[p + i] != to[i]) {
                if (at >= 0) return;
                at = i;
            }
        if (at < 0 || b2i(ref[p + at]) > 3 || b2i(to[at]) > 3) return;
        const Ev s{p + at + off, 1, std::string(1, to[at])};
        if (std::none_of(out.begin(), out.end(), [&](const Hidden& h) { return h.sub == s; })) out.push_back({s, slip});
    };
    for (;;) {
        for (int u = 1; u <= std::min(k, 6); ++u) {
            if (k % u) continue;
            if (e.rl) {
                // the lost bases were copies of the unit before them, or of the unit behind them
                std::string w(k, 'N');
                if (q >= u) {
                    for (int i = 0; i < k; ++i) w[i] = i < u ? ref[q - u + i] : w[i - u];
                    turn(q, w, {q + off, k, ""});
                }
                if (q + k + u <= n) {
                    for (int i = k - 1; i >= 0; --i) w[i] = i >= k - u ? ref[q + i + u] : w[i + u];
                    turn(q, w, {q + off, k, ""});
                }
            } else {
                // the new bases took the place of copies of a unit before them, or behind them, which the machine then wrote once more
                auto same = [&](int p, int d) {
                    if (p < 0 || p + k > n || p + d < 0 || p + d + k > n) return false;
                    for (int i = 0; i < k; ++i)
                        if (ref[p + i] != ref[p + i + d]) return false;
                    return true;
                };
                if (same(q - k, -u)) turn(q - k, e.alt, {q - k + off, 0, ref.substr(q - k, k)});
                if (same(q, u)) turn(q, e.alt, {q + k + off, 0, ref.substr(q, k)});
            }
        }
        // the same change one base on
        if (e.rl ? q + k >= n || ref[q] != ref[q + k] : q >= n || ref[q] != e.alt[0]) break;
        if (!e.rl) std::rotate(e.alt.begin(), e.alt.begin() + 1, e.alt.end());
        ++q;
    }
    return out;
}

struct Hap {
    std::vector<Ev> ev;
    std::vector<uint8_t> b;  // sequence over the assembly region
    std::vector<Tract> tr;
    std::vector<int32_t> r2h;  // region ref offset -> hap column (for anchors)
    std::array<Gaps, 2> g;     // costs of gaps, by the strand of the read
    double lp = 0;             // log prior
    double sup = 0;
};

// the costs of gaps along the sequence b with the repeats tr, which are read by a law of their own
inline void price(const Model& md, const std::vector<uint8_t>& b, const std::vector<Tract>& tr, std::array<Gaps, 2>& G) {
    const int n = (int)b.size();
    const double gx = 1 - md.ge;
    for (auto& g : G) {
        g.lose.assign(n, std::sqrt(md.go_base));
        g.stay.assign(n, 1 - 2 * md.go_base);
        g.on.assign(n + 1, md.ge);
        g.left.assign(n + 1, 0.0);
        g.right.assign(n + 1, 0.0);
    }
    if (!md.words.known()) return;
    static thread_local std::vector<char> in;
    in.assign(n, 0);
    for (auto& t : tr) std::fill(in.begin() + t.s, in.begin() + t.e, 1);
    each_short(b.data(), n, [&](int s, int e, int u) {
        for (int i = s; i < e; ++i)
            if (in[i]) return;
        const int m = e - s;
        for (int z = 0; z < 2; ++z) {
            const int w = Words::at(b.data(), n, s, e, u, z);
            if (w < 0) continue;
            Gaps& g = G[z];
            const double less = md.words.rate[0][w], more = md.words.rate[1][w];
            // one of m bases is lost, or a base is gained at one of m + 1 edges
            if (u == 1) {
                const double l = std::sqrt(std::min(0.5, less / (m * gx))), t = std::pow(std::max(0.05, 1 - less - more), 1.0 / m),
                             a = std::max(0.0, more / ((m + 1) * gx) - md.go_base / 4);
                for (int i = s; i < e; ++i) {
                    g.lose[i] = l;
                    g.stay[i] = t;
                    g.left[i + 1] = a;
                }
                g.right[s] = a;
            } else {
                // two neighbouring bases are lost at one of m - 1 places
                const double t = std::pow(1 - std::min(0.95, less), 1.0 / m);
                for (int i = s; i < e; ++i) {
                    g.stay[i] *= t;
                    if (i > s) g.on[i] = std::clamp(less / ((m - 1) * gx * g.lose[i - 1] * g.lose[i]), md.ge, 0.9);
                }
            }
        }
    });
}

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
    // the same two sequences come up again and again, in every form of a window
    static thread_local std::unordered_map<std::string, std::vector<Ev>> known;
    if (known.size() > 20000) known.clear();
    std::string key(R + p, N);
    key.push_back(' ');
    key.append(A + p, M);
    if (const auto x = known.find(key); x != known.end()) {
        raw = x->second;
        for (auto& e : raw) e.pos += p;
        return;
    }
    const int MA = 1, MM = -4, GO = -6, GE = -1;
    const int INF = -1000000;
    // H, E: best scores of the row above, or as far as the row is done, of this one; tb: where each came from
    static thread_local std::vector<int> H, E;
    static thread_local std::vector<uint8_t> tb;
    const int D = M - N, least = std::min(N, M);
    int lo = 0, W = 0;
    auto I = [&](int i, int j) { return (size_t)i * W + (j - i - lo); };
    for (int b = 4;;) {
        lo = std::max(-N, std::min(0, D) - b);
        const int hi = std::min(M, std::max(0, D) + b);
        W = hi - lo + 1;
        H.assign(W + 1, INF);
        E.assign(W + 1, INF);
        tb.resize((size_t)(N + 1) * W);
        int last = INF;
        for (int i = 0; i <= N; ++i) {
            uint8_t* t = &tb[(size_t)i * W];
            int f = INF, left = INF;
            for (int j = std::max(0, i + lo), je = std::min(M, i + hi); j <= je; ++j) {
                const int k = j - i - lo;
                uint8_t c = 0;
                int h = INF;
                if (!i && !j) h = 0;
                else {
                    if (i && j) h = H[k] + (R[p + i - 1] == A[p + j - 1] ? MA : MM);
                    int e = INF;
                    if (i && k + 1 < W) {
                        const int a = H[k + 1] + GO + GE, x = E[k + 1] + GE;
                        if (x > a) c |= 4;
                        e = std::max(a, x);
                    }
                    E[k] = e;
                    if (j && k > 0) {
                        const int a = left + GO + GE, x = f + GE;
                        if (x > a) c |= 8;
                        f = std::max(a, x);
                    } else f = INF;
                    if (e > h) {
                        h = e;
                        c |= 1;
                    }
                    if (f > h) {
                        h = f;
                        c = (c & ~3) | 2;
                    }
                }
                H[k] = left = h;
                t[k] = c;
                last = h;
            }
        }
        const int need = MA * least + 2 * GO + GE * std::abs(D) - last;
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
    auto& x = known[key] = raw;
    for (auto& e : x) e.pos -= p;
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

}  // namespace hap
