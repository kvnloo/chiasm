#pragma once
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace chiasm::junction {
// Transpose membership queries. A block of d successive h-mer starts
// shares a word of length w = h+1-d at offset d-1 from the block start.
// Store one bit for each of the d possible alignments with this word.
// Hash collisions can only request another literal lookup, never a hit.
template<class T>
class Incidence {
    using View = std::string_view;
    using Mask = std::uint64_t;
    std::unordered_map<View, T>& words;
    const size_t h;
    size_t d = 0, w = 0;
    std::vector<Mask> bucket;
    size_t slot(View x) const { return std::hash<View>{}(x) & (bucket.size() - 1); }
public:
    Incidence(std::unordered_map<View, T>& targets, size_t length, size_t bases)
        : words(targets), h(length) {
        if (!h || words.empty()) return;
        // The work terms are d times the number of distinct questions
        // and one probe per d bases. Balance them, subject to a single
        // machine mask and a nonempty witness in every block.
        d = std::min({h, size_t(std::numeric_limits<Mask>::digits),
                      std::max(size_t(1), size_t(std::sqrt(double(bases) / words.size())))});
        // Keep enough letters that a random word has at most one
        // expected accidental match, unless even the full word is short.
        const auto random = std::min(h, size_t(1 + (std::bit_width(words.size() * d) - 1) / 2));
        d = std::min(d, h + 1 - random);
        if (d == 1) return;
        w = h + 1 - d;
        // No more space than the transposed table itself. A power of
        // two avoids a division per block, and affects speed only.
        bucket.resize(std::bit_floor(words.size() * d));
        for (const auto& [key, entry] : words)
            for (size_t i = 0; i < d; ++i) bucket[slot(key.substr(i, w))] |= Mask(1) << (d - 1 - i);
    }
    template<class Visit>
    void scan(View x, Visit visit) const {
        if (!d || x.size() < h) return;
        auto probe = [&](size_t i) {
            auto it = words.find(x.substr(i, h));
            if (it != words.end()) visit(i, it->second);
        };
        const auto last = x.size() - h;
        if (d == 1) {
            for (size_t j = 0; j <= last; ++j) probe(j);
            return;
        }
        for (size_t j = 0; j <= last; j += d) {
            auto mask = bucket[slot(x.substr(j + d - 1, w))];
            while (mask) {
                size_t off = std::countr_zero(mask);
                if (off > last - j) break;
                probe(j + off);
                mask &= mask - 1;
            }
        }
    }
};
}  // namespace chiasm::junction
