#pragma once
#include "hapcore.hpp"
namespace hap {
// ---------------------------------------------------------------- how old is the ancestry here?
// The two copies of a sample and the reference descend from common ancestors whose age changes along the genome, at ancient recombinations. Where the
// two copies parted long ago, heterozygous differences of every kind are frequent; where both parted from the reference long ago, homozygous ones.
// The substitutions of a stretch show the local age, and with it how likely any other difference is there. One hidden Markov chain for each of the
// two kinds, over bins of 200 bases: the state is the rate of differences per base; a break redraws it from a law learned from the sample, and there
// is a fixed number of breaks per difference (learned as well), for old ancestry has had more time to recombine, too.
struct Ancestry {
    static constexpr int K = 40, BIN = 200, NS = 512;
    typedef std::array<double, K> Row;
    // one stretch in bins; kind 0: differences on one copy, 1: on both. n: differences seen, x: share of the bases where one would have been seen,
    // rel: local rate relative to the genome's average
    struct Track {
        int beg = 0;
        std::vector<float> n[2], x[2], rel[2];
    };
    // rates after a break, breaks per difference, and the average rate that the others are told relative to
    struct Law {
        Row pi;
        double c = 0.1, mean = 1e-7;
    } law[2];
    struct Acc {
        Row into{};
        double breaks = 0, expo = 0, ll = 0;
    };
    // rates of the grid, 1e-7 to 1e-1 per base; evidence that it takes to notice a difference; chance that k or more of n reads show one copy of two
    Row lam, ll;
    double need[2] = {8.5, 8.9};
    std::vector<float> tail;
    Ancestry() {
        for (int k = 0; k < K; ++k) {
            lam[k] = 1e-7 * std::pow(10.0, 6.0 * k / (K - 1));
            ll[k] = std::log(lam[k] * BIN);
        }
        for (auto& w : law) w.pi.fill(1.0 / K);
        tail.assign((size_t)NS * NS, 0.f);
        for (int n = 1; n < NS; ++n) {
            double s = 0;
            for (int k = n; k >= 0; --k)
                tail[(size_t)n * NS + k] =
                    (float)std::min(1.0, s += std::exp(std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) - n * std::log(2.0)));
        }
    }
    // A difference is noticed if the reads that show it outweigh its prior: l is the evidence of one read at this place. Chance that this happens at
    // a place with n reads, for either kind
    void sight(double p0, double p1) {
        need[0] = std::log(3 / p0);
        need[1] = std::log(3 / p1);
    }
    std::array<float, 2> chance(int n, double l) const {
        if (n < 1 || !(l > 0)) return {0.f, 0.f};
        const int m = std::min(n, NS - 1);
        const double k = std::ceil((m * std::log(2.0) + need[0]) / l);
        return {k > m ? 0.f : tail[(size_t)m * NS + (size_t)k], n * l > need[1] ? 1.f : 0.f};
    }
    static void open(Track& t, int a, int b) {
        const int N = (b - a + BIN - 1) / BIN;
        t.beg = a - (N * BIN - (b - a)) / 2;
        for (int d = 0; d < 2; ++d) {
            t.n[d].assign(N, 0.f);
            t.x[d].assign(N, 0.f);
            t.rel[d].assign(N, 1.f);
        }
    }
    static void add(std::vector<float>& v, const Track& t, int pos, double w) {
        const int i = (pos - t.beg) / BIN;
        if (i >= 0 && i < (int)v.size()) v[i] += (float)w;
    }
    // forward and backward over one track. To learn (acc): redraws into every rate, differences expected on the way. To use (rel): the rate of each
    // bin as told by all bins but itself and its two neighbours, so that no difference testifies for itself
    void pass(const Track& t, int d, Acc* acc, std::vector<float>* rel) const {
        const Law& w = law[d];
        const int N = (int)t.n[d].size();
        if (!N) return;
        Row br, st, f, b;
        double z = 0;
        for (int k = 0; k < K; ++k) {
            br[k] = -std::expm1(-w.c * lam[k] * BIN);
            st[k] = w.pi[k] / br[k];
            z += st[k];
        }
        for (double& v : st) v /= z;
        auto fwd = [&](Row& v) {
            double j = 0;
            for (int k = 0; k < K; ++k) j += v[k] * br[k];
            for (int k = 0; k < K; ++k) v[k] = v[k] * (1 - br[k]) + j * w.pi[k];
        };
        auto bwd = [&](Row& v) {
            double j = 0;
            for (int k = 0; k < K; ++k) j += v[k] * w.pi[k];
            for (int k = 0; k < K; ++k) v[k] = v[k] * (1 - br[k]) + j * br[k];
        };
        auto norm = [&](Row& v) {
            double s = 0;
            for (double x : v) s += x;
            for (double& x : v) x /= s;
            return s;
        };
        std::vector<Row> E(N), A(N), B(N);
        double L = 0;
        for (int i = 0; i < N; ++i) {
            double m = NEG;
            for (int k = 0; k < K; ++k) m = std::max(m, E[i][k] = t.n[d][i] * ll[k] - lam[k] * BIN * t.x[d][i]);
            for (double& v : E[i]) v = std::exp(v - m);
            L += m;
        }
        f = st;
        for (int i = 0; i < N; ++i) {
            if (i) fwd(f);
            for (int k = 0; k < K; ++k) f[k] *= E[i][k];
            L += std::log(norm(f));
            A[i] = f;
        }
        b.fill(1.0);
        for (int i = N - 1; i >= 0; --i) {
            if (i + 1 < N) bwd(b);
            if (acc) {
                double s = 0, r = 0;
                for (int k = 0; k < K; ++k) {
                    const double g = A[i][k] * b[k];
                    s += g;
                    r += g * lam[k];
                }
                r /= s;
                acc->expo += r * BIN;
            }
            for (int k = 0; k < K; ++k) b[k] *= E[i][k];
            norm(b);
            B[i] = b;
            if (acc && i) {
                const Row& a = A[i - 1];
                double j = 0, q = 0, r = 0;
                for (int k = 0; k < K; ++k) {
                    j += a[k] * br[k];
                    q += a[k] * (1 - br[k]) * b[k];
                    r += w.pi[k] * b[k];
                }
                const double Z = q + j * r;
                for (int k = 0; k < K; ++k) acc->into[k] += 0.5 * (j * w.pi[k] * b[k] + a[k] * br[k] * r) / Z;
                acc->breaks += j * r / Z;
            }
        }
        if (acc) acc->ll = L;
        if (rel)
            for (int i = 0; i < N; ++i) {
                f = i >= 2 ? A[i - 2] : st;
                if (i >= 2) {
                    fwd(f);
                    fwd(f);
                }
                if (i + 2 < N) {
                    b = B[i + 2];
                    bwd(b);
                    bwd(b);
                } else b.fill(1.0);
                double s = 0, r = 0;
                for (int k = 0; k < K; ++k) {
                    const double g = f[k] * b[k];
                    s += g;
                    r += g * lam[k];
                }
                (*rel)[i] = (float)(r / s / w.mean);
            }
    }
    // Start of the learning, and what holds where a sample shows nothing: a population of constant size, whose ages follow an exponential law around
    // the average rate of the sample, told by one break
    void learn(const std::vector<Track>& T, const std::array<double, 2>& start) {
        // one difference ahead, in as many bases as it is expected in
        for (int d = 0; d < 2; ++d) {
            double last = NEG;
            Law& w = law[d];
            Row p0;
            {
                double n = 1, x = 1 / start[d], z = 0;
                for (auto& t : T)
                    for (size_t i = 0; i < t.n[d].size(); ++i) {
                        n += t.n[d][i];
                        x += t.x[d][i] * BIN;
                    }
                for (int k = 0; k < K; ++k) z += p0[k] = lam[k] * std::exp(-lam[k] * x / n) * -std::expm1(-w.c * lam[k] * BIN);
                for (double& v : p0) v /= z;
                w.pi = p0;
            }
            for (int it = 0; it < 100; ++it) {
                std::vector<Acc> a(T.size());
#pragma omp parallel for schedule(dynamic)
                for (size_t i = 0; i < T.size(); ++i) pass(T[i], d, &a[i], nullptr);
                Acc s;
                for (auto& x : a) {
                    for (int k = 0; k < K; ++k) s.into[k] += x.into[k];
                    s.breaks += x.breaks;
                    s.expo += x.expo;
                    s.ll += x.ll;
                }
                double z = 0;
                for (int k = 0; k < K; ++k) z += w.pi[k] = s.into[k] + p0[k];
                for (double& v : w.pi) v /= z;
                w.c = (s.breaks + 1) / (s.expo + 10);
                if (it > 5 && s.ll - last < 1e-7 * std::fabs(s.ll) + 0.01) break;
                last = s.ll;
            }
        }
    }
    void infer(Track& t) const {
        for (int d = 0; d < 2; ++d) pass(t, d, nullptr, &t.rel[d]);
    }
    // local rates of both kinds at [a, b), relative to the average
    static std::array<double, 2> at(const Track& t, int a, int b) {
        const int N = (int)t.rel[0].size();
        if (!N) return {1, 1};
        const double y = (0.5 * (a + b) - t.beg) / BIN - 0.5;
        const int i = std::clamp((int)std::floor(y), 0, N - 1), j = std::min(N - 1, i + 1);
        const double f = std::clamp(y - i, 0.0, 1.0);
        return {(1 - f) * t.rel[0][i] + f * t.rel[0][j], (1 - f) * t.rel[1][i] + f * t.rel[1][j]};
    }
};
}  // namespace hap
