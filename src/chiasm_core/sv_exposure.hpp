#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace chiasm::junction {

// The same structural size, clip stream and evidence count used by the
// caller. Counts refer to physical templates, not alignments or read ends.
inline constexpr int min_size = 50;
inline constexpr int min_clip = 12;
inline constexpr int min_mapq = 15;
inline constexpr int min_molecules = 3;

// Count covered templates and templates whose alignment breaks in each
// direction. A histogram represents all offsets of the aperture, including
// observations with no discontinuity. Calibration uses the acquisition
// windows, not a fit to the records that happen to be in the output region.
struct Exposure {
    std::map<std::pair<int, int>, uint64_t> counts;
    uint64_t bases = 0;

    void add(const Exposure& a) {
        for (const auto& [nk, n] : a.counts) counts[nk] += n;
        bases += a.bases;
    }

    double log_odds(double trial_bases) const {
        double opportunities = 0., marked = 0., windows = 0.;
        for (const auto& [nk, w] : counts) {
            opportunities += static_cast<double>(nk.first) * w;
            marked += static_cast<double>(nk.second) * w;
            windows += w;
        }
        if (!opportunities) return std::numeric_limits<double>::infinity();
        const double e = marked / opportunities;
        // Each physical base was counted once, the bin counts once per arm.
        const double q = (2. * bases) / (min_size * opportunities);
        std::vector<std::pair<double, uint64_t>> observations;
        for (const auto& [nk, w] : counts) {
            const uint32_t n = nk.first;
            const uint32_t k = nk.second;
            // Point coverage conditional on covering any part of the bin
            // is q. A jump on d of two copies marks that fraction of reads,
            // in addition to the observed baseline e of discordant ends.
            auto ratio = [&](double f) {
                double a = k ? k * std::log1p((1. - e) * f / e) : 0.;
                double b = k < n ? (n - k) * std::log1p(-f) : 0.;
                return a + b;
            };
            const double a = ratio(q / 2.), b = ratio(q);
            double score = std::max(a, b) + std::log1p(std::exp(-std::abs(a - b))) - std::log(2.);
            observations.emplace_back(score, w);
        }
        // Solve the one-dimensional mixture score equation. Average over
        // min_size offsets and two arms before applying the binomial
        // Jeffreys half-count on each side. The objective is strictly concave.
        double low = 0., high = 1.;
        while (true) {
            const double h = std::midpoint(low, high);
            if (h == low || h == high) break;
            const double prior = std::log1p(-h) - std::log(h);
            long double mass = 0.;
            for (auto [z, w] : observations) {
                const auto u = std::exp(-std::abs(z - prior));
                mass += w * ((z >= prior ? 1. : u) / (1. + u));
            }
            if (mass + min_size < h * (windows + 2. * min_size)) high = h;
            else low = h;
        }
        // Convert the fitted per-min_size no-change probability to the physical
        // read-plus-aperture trial span (mean_rlen + min_size), retaining small tails.
        double no_change = (std::max<double>(min_size, trial_bases) / min_size) * std::log1p(-low);
        return no_change - std::log(-std::expm1(no_change));
    }
};

class Apertures {
    struct Span { int first, end; };
    using Fragment = std::array<std::vector<Span>, 3>;
    std::unordered_map<std::string, Fragment> fragments;
    const int64_t origin;
    const int size;
public:
    Apertures(int64_t begin, int length) : origin(begin), size(length) {}

    auto& fragment(const char* name) { return fragments[name]; }

    void add(Fragment& f, int part, int64_t a, int64_t b) const {
        a = std::max(a, origin);
        b = std::min(b, origin + size);
        if (a >= b) return;
        auto& spans = f[part];
        const auto x = static_cast<int>(a - origin), y = static_cast<int>(b - origin);
        if (!spans.empty() && spans.back().end >= x && spans.back().first <= y) {
            spans.back().first = std::min(spans.back().first, x);
            spans.back().end = std::max(spans.back().end, y);
        } else spans.push_back({x, y});
    }

    void arm(Fragment& f, int side, int64_t at) const {
        add(f, 0, at, at + 1);
        add(f, 1 + side, at, at + 1);
    }

    void accumulate(Exposure& result) {
        // Restrict to the active covered span [lo, hi) so arbitrary uncovered/N flanks
        // at contig or window edges never perturb exposure calibration or RC/padding parity.
        int lo = size, hi = 0;
        for (const auto& [name, f] : fragments)
            for (const auto& v : f)
                for (auto [a, b] : v) {
                    if (a < lo) lo = a;
                    if (b > hi) hi = b;
                }
        if (hi <= lo) return;
        const int span = hi - lo;
        const int width = std::min(min_size, span);
        if (!width) return;
        const int starts = span - width + 1;
        std::array<std::vector<int>, 4> deltas;
        for (auto& v : deltas) v.assign(span + 1, 0);
        // Union affected start positions inside each template. Its mates
        // may overlap, or sit on opposite sides of a single bin.
        for (auto& [name, f] : fragments) {
            for (size_t j = 0; j < f.size(); ++j) {
                auto& v = f[j];
                std::sort(v.begin(), v.end(), [](Span a, Span b) { return a.first < b.first; });
                int stop = 0;
                for (auto [a0, b0] : v) {
                    int a = a0 - lo, b = b0 - lo;
                    if (b <= stop) continue;
                    if (j == 0) {
                        ++deltas[3][std::max(stop, a)];
                        --deltas[3][b];
                    }
                    int first = std::max(stop, a - width + 1), last = std::min(b, starts);
                    if (last > first) {
                        ++deltas[j][first];
                        --deltas[j][last];
                    }
                    stop = b;
                }
            }
        }
        std::array<int, 4> active{};
        for (int a = 0; a < span; ++a) {
            for (size_t j = 0; j < active.size(); ++j) active[j] += deltas[j][a];
            int overlap = std::min({width, starts, a + 1, span - a});
            result.bases += static_cast<uint64_t>(overlap) * active[3];
            if (!active[0]) continue;
            for (int marked : {active[1], active[2]}) {
                if (marked < 0 || marked > active[0])
                    throw std::logic_error("Invalid structural observation count");
                ++result.counts[{active[0], marked}];
            }
        }
    }
};

}  // namespace chiasm::junction
