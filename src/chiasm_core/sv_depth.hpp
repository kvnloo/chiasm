#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "channel.hpp"

namespace chiasm::junction {

struct StartCount {
    uint64_t starts = 0;
    int64_t bases = 0;
    void add(const StartCount& s) { starts += s.starts; bases += s.bases; }
};

struct DepthContrast {
    StartCount inside, outside;
    double mean = 0, precision = 0;

    // A Gamma prior on the local start rate has mean depth/read length
    // and squared CV phi. Update with the disjoint flank counts. The
    // calibration measures point depth. The fraction of a fragment shared
    // by two positions y fragment lengths apart is (1-y)+. For an interval
    // of relative length x the mean covariance is its double integral:
    // 2/x^2 * integral[0,min(x,1)] (x-y)(1-y)dy. This approaches zero, not
    // one, as the number of independently covered positions grows.
    void fit(const ChannelModel& cm) {
        const double phi = cm.phi_depth, shape = outside.starts + 1. / phi;
        const double rate = outside.bases + cm.mean_rlen / (phi * cm.median_depth);
        mean = inside.bases * (shape / rate);
        const double span = cm.is_paired ? std::max(cm.mean_rlen,cm.ins_mean) : cm.mean_rlen;
        const double x = inside.bases / span;
        const double cov = phi * (x <= 1. ? 1. - x / 3. : (1. - 1. / (3.*x)) / x);
        // Match the first two moments of the product of independent local
        // rate and interval multiplier to a Gamma-Poisson predictive law.
        precision = 1. / (cov + (1. + cov) / shape);
    }
    double ratio() const {
        return mean > 0 ? inside.starts / mean : std::numeric_limits<double>::quiet_NaN();
    }
    // Under a specified junction, chimeric placements still arrive at
    // the local background rate. Under no specified junction, a local
    // depth change may be entirely unrelated to this breakpoint. Profile
    // out that rate: the NB maximum at observed k is attained at mean k.
    // Thus depth can distinguish copy states or contradict a breakpoint,
    // but can never establish a particular junction on its own.
    double log_profile(double copies, double chimera) const {
        const double k = inside.starts;
        const double mu = mean * (chimera + (1. - chimera) * copies);
        const double r = precision;
        return (k ? k * std::log(mu / k) : 0.) - (r + k) * std::log1p((mu - k)/(r + k));
    }
};

// A grid belongs to one worker. Cells tile the physical chromosome, not
// a scan buffer. Pair full bins by reflection, leaving any residual cell
// at the midpoint. Only fully observed cells enter a measurement.
class DepthGrid {
    friend class DepthTape;
    int tid = -1;
    int64_t length = 0, width = 0, side = 0, count = 0;
    int64_t page_begin = 0, page_end = 0;
    std::string name;
    samFile* fp = nullptr;
    hts_idx_t* idx = nullptr;
    Axis axis;
    faidx_t* fa = nullptr;
    std::vector<StartCount> cells;

    int64_t first(int64_t b) const {
        return b <= side ? b * width : length - (count - b) * width;
    }
    int64_t bin(int64_t p) const {
        if (p >= length) return count;
        if (p < side * width) return p / width;
        if (p >= length - side * width) return count - 1 - (length - 1 - p) / width;
        return side;
    }
    int64_t ceiling(int64_t p) const {
        auto i = bin(p);
        return i + (first(i) < p);
    }
    StartCount recount(int64_t start, int64_t stop) const {
        StartCount out;
        constexpr int64_t buffer_bytes = 1 << 20;
        Bam1Ptr b(bam_init1());
        if (!b) throw std::runtime_error("Incomplete interval depth input");
        for (int64_t i = start; i < stop;) {
            int64_t next = i + 1;
            while (next < stop && first(next + 1) - first(i) <= buffer_bytes) ++next;
            const int64_t lo = first(i), hi = first(next);
            auto ref = read_ref(fa, name, lo, hi, axis);
            ReadRange it(idx, tid, lo, hi, axis);
            for (int64_t pos = lo; pos < hi; ++pos) out.bases += base2idx(ref[pos - lo]) >= 0;
            int status;
            while ((status = it.next(fp, b.get())) >= 0) {
                const auto& c = b->core;
                if (c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                if (c.qual < 10 || c.l_qseq <= 0 || c.pos < 0) continue;
                const int64_t p = (c.flag & BAM_FREVERSE) ? bam_endpos(b.get()) - 1 : c.pos;
                if (p >= lo && p < hi && base2idx(ref[p - lo]) >= 0) ++out.starts;
            }
            if (status < -1) throw std::runtime_error("Truncated interval depth input");
            i = next;
        }
        return out;
    }
public:
    void attach(samFile* f, hts_idx_t* index, faidx_t* fasta, const std::string& contig,
                int t, int64_t n, int64_t size, Axis view) {
        axis = view;
        fp = f; idx = index; fa = fasta;
        if (tid == t && length == n && width == size && name == contig) return;
        if (n <= 0 || size <= 0) throw std::runtime_error("Invalid depth grid");
        name = contig; tid = t; length = n; width = size;
        side = (n / size) / 2;
        count = 2 * side + (n > 2 * side * size);
        page_begin = page_end = 0;
        cells.clear();
    }
    void open(int64_t offset, std::string_view ref) {
        page_begin = ceiling(offset);
        page_end = bin(offset + static_cast<int64_t>(ref.size()));
        if (page_begin >= page_end) { page_begin = page_end = 0; cells.clear(); return; }
        cells.assign(static_cast<size_t>(page_end - page_begin), StartCount{});
        for (auto i = page_begin; i < page_end; ++i) {
            auto& cell = cells[static_cast<size_t>(i - page_begin)];
            for (auto pos = first(i); pos < first(i + 1); ++pos)
                cell.bases += base2idx(ref[pos - offset]) >= 0;
        }
    }
    void observe(const bam1_t* b, int64_t offset, std::string_view ref) {
        const auto& c = b->core;
        if (c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) return;
        if (c.qual < 10 || c.l_qseq <= 0 || c.pos < 0) return;
        const int64_t p = (c.flag & BAM_FREVERSE) ? bam_endpos(b) - 1 : c.pos;
        const int64_t hi = offset + static_cast<int64_t>(ref.size());
        if (p < offset || p >= hi || base2idx(ref[p - offset]) < 0) return;
        const auto i = bin(p);
        if (page_begin <= i && i < page_end) ++cells[static_cast<size_t>(i - page_begin)].starts;
    }
};

// Exact exposure transposition: each worker tile publishes its completed
// coordinate page (~16 B/bin, ~4 MB per chromosome) and one coordinate-sorted
// sweep answers every cross-tile DepthContrast query with zero redundant BAM scans.
class DepthTape {
    struct Page {
        int64_t begin = 0, end = 0;
        size_t slot = 0;
        std::vector<StartCount> cells;
    };
    std::vector<Page> pages;
    struct Segment {
        int64_t begin, end;
        StartCount* result;
    };
    struct Edge {
        int64_t at;
        size_t interval;
        bool open;
        bool operator<(const Edge& y) const { return std::tie(at, open, interval) < std::tie(y.at, y.open, y.interval); }
    };
public:
    struct Request {
        int64_t lo, hi;
        DepthContrast* result;
    };
    explicit DepthTape(size_t n) : pages(n) {}
    void publish(size_t i, DepthGrid& g) {
        if (g.cells.empty()) return;
        if (g.page_end - g.page_begin != static_cast<int64_t>(g.cells.size()))
            throw std::logic_error("Incomplete depth page");
        pages.at(i) = {g.page_begin, g.page_end, i, std::move(g.cells)};
        g.page_begin = g.page_end = 0;
    }
    void finish(const DepthGrid& g, const std::vector<Request>& queries, const ChannelModel& cm) {
        std::vector<Segment> seg;
        auto add = [&](int64_t l, int64_t r, StartCount& out) {
            const auto a = g.ceiling(l), b = g.bin(r);
            if (a < b) seg.push_back({a, b, &out});
        };
        for (const auto& q : queries) {
            const auto l = q.lo, r = q.hi, d = r - l;
            if (l < 0 || l > r || r > g.length || !q.result) throw std::logic_error("Invalid depth request");
            *q.result = {};
            add(l, r, q.result->inside);
            add(std::max<int64_t>(0, l - d), l, q.result->outside);
            add(r, r + std::min(d, g.length - r), q.result->outside);
        }
        std::vector<Edge> edges;
        edges.reserve(2 * seg.size());
        for (size_t i = 0; i < seg.size(); ++i) {
            edges.push_back({seg[i].begin, i, true});
            edges.push_back({seg[i].end, i, false});
        }
        std::sort(edges.begin(), edges.end());
        std::sort(pages.begin(), pages.end(), [](const Page& a, const Page& b) {
            if (a.begin != b.begin) return a.begin < b.begin;
            if (a.end != b.end) return a.end > b.end;
            return a.slot < b.slot;
        });
        size_t live = 0, page = 0;
        std::vector<StartCount> initial(seg.size());
        StartCount total;
        int64_t pos = 0;
        for (const auto& e : edges) {
            if (!live) pos = e.at;
            while (pos < e.at) {
                while (page < pages.size() && pages[page].end <= pos) ++page;
                if (page == pages.size() || pages[page].begin > pos) {
                    const auto stop = page == pages.size() ? e.at : std::min(e.at, pages[page].begin);
                    total.add(g.recount(pos, stop));
                    pos = stop;
                    continue;
                }
                const auto& p = pages[page];
                const auto stop = std::min(p.end, e.at);
                for (; pos < stop; ++pos) total.add(p.cells[static_cast<size_t>(pos - p.begin)]);
            }
            const size_t i = e.interval;
            if (e.open) { initial[i] = total; ++live; }
            else {
                const auto& x = initial[i];
                seg[i].result->add({total.starts - x.starts, total.bases - x.bases});
                --live;
            }
        }
        for (const auto& q : queries) q.result->fit(cm);
    }
};

}  // namespace chiasm::junction
