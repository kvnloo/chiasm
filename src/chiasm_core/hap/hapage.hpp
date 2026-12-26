#pragma once
#include "hapsimd.hpp"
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
    // rel: local rate relative to the genome's average; on: is any read near?
    struct Track {
        int beg = 0;
        std::vector<float> n[2], x[2], rel[2];
        std::vector<char> on;
    };
    // rates after a break, breaks per difference, and the average rate that the others are told relative to
    struct Law {
        Row pi;
        double c = 0.1, mean = 1e-7;
    } law[2];
    // redraws into every rate, and then how often a track begins with it; breaks, differences expected, log-likelihood
    struct Acc {
        std::array<double, 2 * K> into{};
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
                tail[(size_t)n * NS + k] = (float)std::min(1.0, s += std::exp(lgam(n + 1.0) - lgam(k + 1.0) - lgam(n - k + 1.0) - n * std::log(2.0)));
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
        t.on.assign(N, 0);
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
    // Forward and backward over one track. To learn (acc): redraws into every rate, differences expected on the way. To use (rel): the rate of each
    // bin as told by all bins but itself and its two neighbours, so that no difference testifies for itself. Bins without evidence need no work of
    // their own. Those with reads are gone through to use the track, those within 32 bins of evidence to learn from it: what lies farther apart says
    // little about where ancestries change, and is learned from as two tracks
    void pass(const Track& t, int d, Acc* acc, std::vector<float>* rel) const {
        const Law& w = law[d];
        const int N = (int)t.n[d].size();
        Row br, st;
        double z = 0;
        for (int k = 0; k < K; ++k) {
            br[k] = -std::expm1(-w.c * lam[k] * BIN);
            st[k] = w.pi[k] / br[k];
            z += st[k];
        }
        for (double& v : st) v /= z;
        std::vector<int> v;
        if (rel) {
            for (int i = 0; i < N; ++i)
                if (t.on[i]) v.push_back(i);
        } else {
            std::vector<int> near(N);
            for (int i = 0, x = 1 << 20; i < N; ++i) near[i] = x = t.n[d][i] > 0 || t.x[d][i] > 0 ? 0 : x + 1;
            for (int i = N - 1, x = 1 << 20; i >= 0; --i)
                if (std::min(near[i], x = near[i] ? x + 1 : 0) <= 32) v.push_back(i);
            std::reverse(v.begin(), v.end());
        }
        const int M = (int)v.size();
        if (!M) return;
        std::vector<int> gap(M, 0);
        std::vector<double> n(M), y(M);
        for (int s = 0; s < M; ++s) {
            n[s] = t.n[d][v[s]];
            y[s] = t.x[d][v[s]] * BIN;
            if (s && (rel || v[s] == v[s - 1] + 1)) gap[s] = v[s] - v[s - 1];
        }
        static thread_local std::vector<double> E, A, B;
        for (auto* p : {&E, &A, &B})
            if (p->size() < (size_t)M * K) p->resize((size_t)M * K);
        const Loops& L = loops();
        const Chain c{K, M, gap.data(), br.data(), w.pi.data(), st.data(), lam.data(), ll.data()};
        const double like = L.forward(c, n.data(), y.data(), E.data(), A.data());
        double tot[2] = {};
        L.backward(c, E.data(), A.data(), B.data(), acc ? acc->into.data() : nullptr, tot);
        if (acc) {
            acc->ll = like;
            acc->breaks = tot[0];
            acc->expo = tot[1] * BIN;
        }
        if (rel) {
            L.others(c, v.data(), A.data(), B.data(), y.data());
            for (int s = 0; s < M; ++s) (*rel)[v[s]] = (float)(y[s] / w.mean);
        }
    }
    // Start of the learning, and what holds where a sample shows nothing: a population of constant size, whose ages follow an exponential law around
    // the average rate of the sample, told by one break
    void learn(const std::vector<Track>& all, const std::array<double, 2>& start) {
        // one difference ahead, in as many bases as it is expected in
        for (int d = 0; d < 2; ++d) {
            Law& w = law[d];
            Row p0;
            {
                double n = 1, x = 1 / start[d], z = 0;
                for (auto& t : all)
                    for (size_t i = 0; i < t.n[d].size(); ++i) {
                        n += t.n[d][i];
                        x += t.x[d][i] * BIN;
                    }
                for (int k = 0; k < K; ++k) z += p0[k] = std::max(1e-9, lam[k] * std::exp(-lam[k] * x / n) * -std::expm1(-w.c * lam[k] * BIN));
                for (double& v : p0) v /= z;
                w.pi = p0;
            }
            // The tracks with the most evidence, up to 300,000 bins: where a file covers a small part of the genome, the others hold next to nothing
            std::vector<std::pair<double, size_t>> o;
            for (size_t i = 0; i < all.size(); ++i) {
                double x = 0;
                for (float v : all[i].x[d]) x += v;
                o.push_back({-x, i});
            }
            std::sort(o.begin(), o.end());
            std::vector<const Track*> T;
            size_t bins = 0;
            for (auto& x : o)
                if (x.first < 0 && bins < 300000) {
                    T.push_back(&all[x.second]);
                    bins += all[x.second].on.size();
                }
            auto round = [&] {
                std::vector<Acc> a(T.size());  // one round of learning; returns the logarithm of the posterior before it
#pragma omp parallel for schedule(dynamic)
                for (size_t i = 0; i < T.size(); ++i) pass(*T[i], d, &a[i], nullptr);
                Acc s;
                for (auto& x : a) {
                    for (int k = 0; k < 2 * K; ++k) s.into[k] += x.into[k];
                    s.breaks += x.breaks;
                    s.expo += x.expo;
                    s.ll += x.ll;
                }
                // A track begins with a rate in proportion to how long that lasts, pi / br: of the terms of the posterior, log(sum(pi / br)) is
                // replaced by its tangent, and u is found so that the new law adds up to one
                double L = s.ll + std::log(w.c) - 10 * w.c, m = 0, sum = 0, n = 0, lo = 0, hi = 0;
                Row a_, y;
                for (int k = 0; k < K; ++k) {
                    L += p0[k] * std::log(w.pi[k]);
                    a_[k] = 1 / -std::expm1(-w.c * lam[k] * BIN);
                    sum += w.pi[k] * a_[k];
                    n += s.into[K + k];
                }
                m = 1e300;
                for (int k = 0; k < K; ++k) {
                    y[k] = s.into[k] + s.into[K + k] + p0[k];
                    a_[k] *= n / sum;
                    m = std::min(m, a_[k]);
                    hi += y[k];
                }
                lo = -m;
                auto total = [&](double u) {
                    double z = 0;
                    for (int k = 0; k < K; ++k) z += y[k] / (u + a_[k]);
                    return z;
                };
                for (int i = 0; i < 100; ++i) {
                    const double u = 0.5 * (lo + hi);
                    (total(u) > 1 ? lo : hi) = u;
                }
                double z = 0;
                for (int k = 0; k < K; ++k) z += w.pi[k] = y[k] / (hi + a_[k]);
                for (double& v : w.pi) v /= z;
                w.c = (s.breaks + 1) / (s.expo + 10);
                return L;
            };
            // Every round gains less than the one before, in much the same direction. After two, the step goes on in it as far as they tell (squared
            // extrapolation; Varadhan and Roland 2008), and is taken back if that was too far
            Law safe = w;
            double best = NEG, most = 4;
            for (int it = 0; it < 40; ++it) {
                const Law a = w;
                const double La = round();
                if (La < best) {
                    w = safe;
                    best = NEG;
                    most = std::max(1.0, most / 4);
                    continue;
                }
                const Law b = w;
                const double Lb = round();
                safe = w;
                best = Lb;
                if (Lb - La < 1e-7 * std::fabs(Lb) + 0.01) break;
                auto at = [&](const Law& x, int k) { return k < K ? std::sqrt(x.pi[k]) : std::log(x.c); };
                double rr = 0, vv = 0, z = 0;
                for (int k = 0; k <= K; ++k) {
                    const double r = at(b, k) - at(a, k), v = at(safe, k) - at(b, k) - r;
                    rr += r * r;
                    vv += v * v;
                }
                double s = std::max(1.0, std::sqrt(rr / std::max(vv, 1e-300)));
                if (s >= most) {
                    s = most;
                    most *= 4;
                }
                auto far = [&](int k) {
                    const double r = at(b, k) - at(a, k);
                    return at(a, k) + 2 * s * r + s * s * (at(safe, k) - at(b, k) - r);
                };
                for (int k = 0; k < K; ++k) z += w.pi[k] = std::pow(std::max(1e-6, far(k)), 2.0);
                for (double& v : w.pi) v /= z;
                w.c = std::exp(std::clamp(far(K), -12.0, 3.0));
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
