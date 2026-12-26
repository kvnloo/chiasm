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
    int tid = -1;
    int64_t length = 0, width = 0, side = 0, count = 0;
    std::string name;
    samFile* fp = nullptr;
    hts_idx_t* idx = nullptr;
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
    void read_missing(int64_t start, int64_t stop) {
        const int64_t lo = first(start), hi = first(stop);
        hts_pos_t n = 0;
        std::unique_ptr<char, decltype(&std::free)> raw(
            faidx_fetch_seq64(fa, name.c_str(), lo, hi - 1, &n), &std::free);
        HtsItrPtr it(sam_itr_queryi(idx, tid, lo, hi));
        Bam1Ptr b(bam_init1());
        if (!raw || n != hi - lo || !it || !b) throw std::runtime_error("Incomplete interval depth input");
        const std::string_view ref(raw.get(), static_cast<size_t>(n));
        open(lo, ref);
        int status;
        while ((status = sam_itr_next(fp, it.get(), b.get())) >= 0) observe(b.get(), lo, ref);
        if (status < -1) throw std::runtime_error("Truncated interval depth input");
    }
    StartCount sum(int64_t lo, int64_t hi) {
        StartCount out;
        const auto end = bin(hi);
        for (auto i = ceiling(lo); i < end; ++i) {
            if (cells[i].bases < 0) {
                // Bound scratch FASTA buffers, never the statistical span.
                constexpr int64_t buffer_bytes = 1 << 20;
                auto stop = i + 1;
                while (stop < end && cells[stop].bases < 0 && first(stop + 1) - first(i) <= buffer_bytes) ++stop;
                read_missing(i, stop);
            }
            out.add(cells[i]);
        }
        return out;
    }
public:
    void attach(samFile* f, hts_idx_t* index, faidx_t* fasta, const std::string& contig,
                int t, int64_t n, int64_t size) {
        fp = f; idx = index; fa = fasta;
        if (tid == t && length == n && width == size && name == contig) return;
        if (n <= 0 || size <= 0) throw std::runtime_error("Invalid depth grid");
        name = contig; tid = t; length = n; width = size;
        side = (n / size) / 2;
        count = 2 * side + (n > 2 * side * size);
        cells.assign(count, StartCount{0,-1});
    }
    void open(int64_t offset, std::string_view ref) {
        auto end = bin(offset + static_cast<int64_t>(ref.size()));
        for (auto i = ceiling(offset); i < end; ++i) {
            auto& cell = cells[i];
            cell = {};
            for (auto pos = first(i); pos < first(i + 1); ++pos)
                cell.bases += base2idx(ref[pos - offset]) >= 0;
        }
    }
    // Observe one primary alignment at its physical 5' coordinate. BAM
    // queries return overlaps, not just starts. Own each complete bin once
    // and do not count a read anchored outside the measured sequence.
    void observe(const bam1_t* b, int64_t offset, std::string_view ref) {
        const auto& c = b->core;
        if (c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) return;
        if (c.qual < 10 || c.l_qseq <= 0 || c.pos < 0) return;
        const int64_t p = (c.flag & BAM_FREVERSE) ? bam_endpos(b) - 1 : c.pos;
        const int64_t hi = offset + static_cast<int64_t>(ref.size());
        if (p < offset || p >= hi || base2idx(ref[p-offset]) < 0) return;
        auto i = bin(p);
        if (first(i) >= offset && first(i+1) <= hi) ++cells[i].starts;
    }
    // Measure every complete cell inside the changed interval and in
    // the two equally long exterior intervals. Query only missing cells;
    // this runs after the worker's current alignment scan is complete.
    DepthContrast measure(int64_t lo, int64_t hi, const ChannelModel& cm) {
        if (lo < 0 || lo > hi || hi > length) throw std::runtime_error("Invalid copy interval");
        DepthContrast d;
        const int64_t span = hi - lo;
        d.inside = sum(lo,hi);
        d.outside = sum(std::max<int64_t>(0, lo - span), lo);
        d.outside.add(sum(hi, std::min<int64_t>(length, hi + span)));
        d.fit(cm);
        return d;
    }
};

}  // namespace chiasm::junction
