#pragma once
#include "chiasm_version.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CHIASM_OMP_FALLBACK_DEFINED
#define CHIASM_OMP_FALLBACK_DEFINED
#include <chrono>
static inline double omp_get_wtime() {
    using clk = std::chrono::steady_clock;
    return std::chrono::duration<double>(clk::now().time_since_epoch()).count();
}
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
#endif
#endif
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <atomic>
#include <htslib/sam.h>
#include <htslib/faidx.h>

#include "channel.hpp"
#include <memory>
#include "stats.hpp"
#include "rle_align.hpp"
#include "cavity_phase.hpp"
#include "sv_flow.hpp"
#include "sv_molecule.hpp"
#include "sv_survey.hpp"
#include "sv_paired_profile.hpp"
#include "hap_bridge.hpp"
#include <cstdlib>

namespace chiasm {

enum class Paradigm { UNIFIED = 0, MDL = 1, FLOW = 2, CAVITY = 3 };

struct CallConfig {
    std::string bam_path;
    std::string ref_path;
    std::string out_vcf;
    std::string region;
    std::string sample_name = "SAMPLE";
    int threads = 8;
    Paradigm paradigm = Paradigm::UNIFIED;
    bool verbose = true;
    bool small_only = false;
    bool sv_only = false;
};

struct VcfRecord {
    int tid = 0;
    std::string chrom;
    int64_t pos0 = 0;
    std::string ref;
    std::string alt;
    double qual = 0.0;
    std::string filter = "PASS";
    std::string vclass = "SNP";
    std::string svtype;
    int32_t svlen = 0;
    int64_t end0 = 0;
    int dp = 0;
    int ad_ref = 0, ad_alt1 = 0, ad_alt2 = 0;
    int s0_alt = 0, s1_alt = 0;
    double af = 0.0;
    double af2 = 0.0;
    std::string gt = "0/1";
    int gq = 0;
    std::array<double, 3> g_raw = {0.0, 0.0, 0.0};
    std::string pl_str = "0,0,0";
    int64_t ps_id = -1;
    double log_bf_net = 0.0;
    float log_bf_dip_only = 0.0f;
    float log_bio_over_str_only = 1e9f;
    int64_t orbit_center_2bp = 0;
    double log_bf_dip_net = 0.0;
    std::array<double, 3> g_dip_raw = {0.0, 0.0, 0.0};
    double depth_ratio = 1.0;
    bool is_mosaic = false;
    bool is_sv = false;
    bool is_multiallelic = false;
    uint8_t indel_stratum = 0;
};

// Exact molecule-conserving symmetric split of two continuous strand weights (w0, w1):
// Always satisfies s0_out + s1_out == llround(w0 + w1) and is invariant under (w0 <-> w1) swap!
static inline void conserve_weighted_split(double w0, double w1, int& s0_out, int& s1_out, bool tie_to_s1 = false) {
    int tot = static_cast<int>(std::llround(w0 + w1));
    if (tot <= 0) { s0_out = 0; s1_out = 0; return; }
    int a0 = std::max(0, static_cast<int>(std::floor(w0)));
    int a1 = std::max(0, static_cast<int>(std::floor(w1)));
    int rem = tot - (a0 + a1);
    if (rem >= 2) { a0 += rem / 2; a1 += rem - (rem / 2); }
    else if (rem == 1) {
        double f0 = w0 - static_cast<double>(a0);
        double f1 = w1 - static_cast<double>(a1);
        if (f0 > f1 + 1e-9) a0++;
        else if (f1 > f0 + 1e-9) a1++;
        else if (a0 < a1) a0++;
        else if (a1 < a0) a1++;
        else if (tie_to_s1) a1++;
        else a0++;
    } else if (rem < 0) {
        // Guard against floating-point overshoot
        while (a0 + a1 > tot) { if (a0 >= a1 && a0 > 0) --a0; else if (a1 > 0) --a1; else break; }
    }
    s0_out = a0; s1_out = a1;
}

// Exact molecule-conserving symmetric split of u0 untied strand-0, u1 untied strand-1, and t tied FR molecules:
// Always satisfies s0_out + s1_out == u0 + u1 + t (ZERO phantom +1 molecules!).
struct AllelePileup {
    uint32_t cnt_s0[4] = {0, 0, 0, 0};
    uint32_t cnt_s1[4] = {0, 0, 0, 0};
    float wcnt_s0[4] = {0, 0, 0, 0};
    float wcnt_s1[4] = {0, 0, 0, 0};
    float sum_e_s0[4] = {0, 0, 0, 0};
    float sum_e_s1[4] = {0, 0, 0, 0};
    uint32_t mq_sum_alt = 0, mq_cnt_alt = 0;
};

// Keep the hot reference columns contiguous. All fields with an
// order-sensitive update (including saturating half counts) still receive
// observations in the same order as the molecule stream.
// The local component iterator is a subset of the tile iterator. Save
// its normalized input in order while it fits in one allele array over
// the reference. This is a storage choice only: on overflow discard
// the entire cache and reopen the original alignment interval instead.
struct SitePileup {
    static constexpr uint32_t maximum = 2000000000u;
    uint32_t mq_sum_ref = 0, cnt_d_ref = 0;
    size_t alternate = 0;
    uint16_t ref_d_bin[8]{};
};
struct StrandPile {
    std::vector<float> ref_weight;
    std::vector<uint32_t> ref_count,span;
    std::vector<double> wspan;
    explicit StrandPile(size_t n):ref_weight(n),ref_count(n),span(n),wspan(n) {}
    void observe(size_t first,size_t last,double weight) {
        for(size_t j=first;j<last;++j)wspan[j]+=weight;
        for(size_t j=first;j<last;++j)if(span[j]<SitePileup::maximum)span[j]+=2;
    }
};

// For a reference observation the only use of the scaled read-end
// distance is its bin: floor(floor(20000*d/n)/625) = floor(32*d/n).
// A run moves through these bins in order from either end. The center
// between them, or the sole base of a length-one read, is not binned.
inline void end_bins(SitePileup* out,int64_t first,int64_t count,int64_t length) {
    if(length<=1)return;
    auto record=[&](int64_t d,int64_t pos,int step) {
        if(4*d>=length)return;
        int bin=int((32*d)/length);
        while(bin<8) {
            const auto next=((bin+1)*length+31)/32;
            for(;d<next;++d,pos+=step) {
                if(pos<0 || pos>=count)return;
                auto& x=out[pos].ref_d_bin[bin];
                if(x<65000)++x;
            }
            ++bin;
        }
    };
    record(first,0,1);
    record(length-first-count,count-1,-1);
}

struct ActiveSnpEv {
    std::vector<int> alt_d_raw;
    std::vector<float> alt_nm;
};

namespace junction {

// An assembly tile owns the clipped cut, not necessarily the final VCF
// coordinate. Group by the complete ambiguity interval only after gathering
// the small set of resolved edits. No read array survives a tile boundary.
struct Shard {
    homolog::Registry registry;
    std::vector<Edit> assembled;
    fragment::Copies fragments;
    fragment::Apertures apertures,outward;
    std::vector<VcfRecord> signatures;
    fragment::Markers markers;
};

struct ChunkSpec { std::string chrom; int tid; int64_t beg, end, clen; };

// Large indexed byte ranges make long-running tiles. Start them first;
// only worker order changes. Outputs are always addressed and reduced in
// genomic order. Non-BAM iterators do not offer the same virtual offsets.
inline std::vector<size_t> tile_schedule(const std::vector<ChunkSpec>& chunks,
                                         samFile* fp,hts_idx_t* idx,int threads) {
    std::vector<size_t> order(chunks.size());
    std::iota(order.begin(),order.end(),size_t{});
    if (threads <= 1 || chunks.size() <= 1 || fp->format.format != bam) return order;
    std::vector<uint64_t> bytes(chunks.size());
    for (size_t i=0;i<chunks.size();++i) {
        const auto& c=chunks[i];
        HtsItrPtr it(sam_itr_queryi(idx,c.tid,c.beg,c.end));
        if (!it || !it->off) continue;
        for (int j=0;j<it->n_off;++j) {
            const auto& x=it->off[j];
            if (x.v >= x.u) bytes[i]+=x.v-x.u;
        }
    }
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return bytes[a]>bytes[b];});
    return order;
}


}  // namespace junction

struct ChunkResult {
    junction::Shard structural;
    int64_t covered_bases = 0;
};

struct WorkerHandles {
    junction::DepthGrid depth;
    SamFilePtr fp;
    HtsIdxPtr idx;
    FaidxPtr fai;
};


namespace junction {

// A genomic query is a reporting interval, not a new origin for the
// phasing graph. Use the same tiles, and the same local evidence in each,
// as an all-contig call. A returned block can begin outside the query.
struct ReportingRange {
    std::int64_t first=0,last=std::numeric_limits<std::int64_t>::max();
    bool contains(const VcfRecord& r) const {return first<=r.pos0 && r.pos0<last;}
    void add(std::vector<ChunkSpec>& chunks,const std::string& name,
             int tid,std::int64_t length,samFile* fp,hts_idx_t* index,const ChannelModel& cm) const {
        if(last<=first || first>=length) return;
        // Include every tile occupied by an alignment spanning a reported
        // base. A left-normalized cut can precede its measurement tile.
        // Only alignments overlapping an endpoint can enlarge the interval.
        auto lo=first, hi=std::min(last,length);
        auto include=[&](std::int64_t pos) {
            HtsItrPtr it(sam_itr_queryi(index,tid,pos,pos+1));
            Bam1Ptr b(bam_init1());
            if(!it || !b) throw std::runtime_error("Cannot read query boundary");
            int ret=0;
            while((ret=sam_itr_next(fp,it.get(),b.get()))>=0) {
                if(!homolog::Survey::eligible(b.get())) continue;
                lo=std::min<std::int64_t>(lo,b->core.pos);
                hi=std::max<std::int64_t>(hi,bam_endpos(b.get()));
            }
            if(ret < -1) throw std::runtime_error("Truncated boundary alignment");
        };
        if(first>0) include(first);
        if(last<length && (!first || last-1!=first)) include(last-1);
        // A paired observation has two separated footprints, even if
        // neither end overlaps the reported cut. Include the owner tiles
        // of a local reconstruction (two overlapping halos), its two
        // flanks for assembly and scoring, and the identifying words of
        // the chart. This changes acquisition, not the reporting range.
        if(cm.is_paired) {
            const auto flank=std::llround(cm.mean_rlen)+std::int64_t(std::ceil(cm.ins_mean));
            const auto radius=2*(halo(cm)+flank+word_size(cm));
            lo=std::max<std::int64_t>(0,lo-radius);
            hi=std::min<std::int64_t>(length,hi+radius);
        }
        constexpr std::int64_t tile=250000;
        const auto count=1+(length-1)/tile;
        const auto boundary=[&](std::int64_t i) {
            if(i<=count/2) return (i*length)/count;
            return length-((count-i)*length)/count;
        };
        for(std::int64_t i=0;i<count;++i) {
            auto a=boundary(i),b=boundary(i+1);
            if(a>=hi) break;
            if(b>lo) chunks.push_back({name,tid,a,b,length});
        }
    }
};

struct Component {
    size_t owner;
    int64_t begin, end;
    std::vector<Edit> paths;
    std::map<Edit,VcfRecord> originals;
    std::vector<fragment::Copy> copies;
};

inline std::string get_reference(faidx_t* fa, const std::string& chrom, int64_t lo, int64_t hi) {
    hts_pos_t n = 0;
    std::unique_ptr<char, decltype(&std::free)> raw(
        faidx_fetch_seq64(fa, chrom.c_str(), lo, hi - 1, &n), &std::free);
    if (!raw || n != hi - lo) throw std::runtime_error("Invalid variant reference interval");
    return upper_reference(std::string_view(raw.get(), n));
}

inline void canonicalize(Edit& edit, faidx_t* fa, const ChunkSpec& region, int64_t pad) {
    // A repeat can extend across any number of tiles. Widen the query
    // geometrically until each side has a distinguishing letter or an edge.
    for (;;) {
        const auto lo = std::max<int64_t>(0, edit.start - pad);
        const auto hi = std::min(region.clen, edit.right + edit.removed + pad);
        normalize(edit, get_reference(fa, region.chrom, lo, hi), lo);
        if ((!lo || edit.start > lo + 1) && (hi == region.clen || edit.right + edit.removed < hi)) return;
        pad *= 2;
    }
}

inline bool explicit_path(const VcfRecord& r, Edit& path) {
    if (r.ref.empty() || r.alt.empty() || r.ref.front() != r.alt.front()) return false;
    path.start = path.right = r.pos0 + 1;
    if (r.svtype == "DEL" && r.ref.size() > 1 && r.alt.size() == 1) {
        path.removed = static_cast<int32_t>(r.ref.size() - 1);
    } else if (r.svtype == "INS" && r.ref.size() == 1 && r.alt.size() > 1) {
        path.inserted = r.alt.substr(1);
    } else return false;
    return true;
}

inline void collect(size_t owner, std::set<Edit> assembled,
                    std::map<Edit,VcfRecord> observed, int64_t reach,
                    std::vector<Component>& joint, std::vector<VcfRecord>& distinct) {
    const size_t first = joint.size();
    for (const auto& e : assembled) {
        // Only assembled jumps can link alternatives into one corridor.
        // Aligned gaps do not connect distant, independently visible edits.
        if (joint.size() == first || e.start - joint.back().end >= reach)
            joint.push_back({owner, e.start, e.start, {}, {}, {}});
        auto& c = joint.back();
        c.paths.push_back(e);
        c.end = std::max(c.end, e.right + e.removed);
    }
    size_t left = first;
    for (auto& [e,r] : observed) {
        while (left < joint.size() && joint[left].end < e.start) ++left;
        const int64_t stop = e.right + e.removed;
        size_t which = 0;
        int64_t best = 0;
        bool tied = false;
        for (size_t i = left; i < joint.size() && joint[i].begin <= stop; ++i) {
            int64_t overlap = 0;
            for (const auto& a : joint[i].paths)
                overlap = std::max(overlap, std::min(stop, a.right + a.removed) - std::max(e.start, a.start) + 1);
            if (!overlap) continue;
            if (overlap > best) { best = overlap; which = i; tied = false; }
            else if (overlap == best) tied = true;
        }
        if (!best || tied) distinct.emplace_back(std::move(r));
        else joint[which].originals.emplace(e, std::move(r));
    }
    for (size_t i = first; i < joint.size(); ++i) {
        auto& c = joint[i];
        for (const auto& [e,r] : c.originals) {
            c.begin = std::min(c.begin, e.start);
            c.end = std::max(c.end, e.right + e.removed);
            c.paths.push_back(e);
        }
        std::sort(c.paths.begin(), c.paths.end());
        c.paths.erase(std::unique(c.paths.begin(), c.paths.end()), c.paths.end());
    }
}
struct View {
    std::array<double,3> mass;
    double reference = 0;
    std::array<double,2> alt{};
    double log_bf() const { return log_sum_exp(mass[1],mass[2]) - mass[0]; }
};

// All view weights use the same scale: the reference mass is the
// prior reference-to-change odds. Average over observation channels,
// never multiply likelihoods derived from overlapping molecules.
inline View sequence(const Evidence& fit, size_t h, double log_odds) {
    for (const auto& p : fit.winners)
        if (p.path == h) return {p.posterior(log_odds), p.reference, p.alternate};
    View v{{log_odds, -INFINITY, -INFINITY}};
    for (const auto& g : fit.assignments) {
        int dose = (g.first == h) + (g.second == h);
        v.mass[dose] = log_sum_exp(v.mass[dose],g.mass);
    }
    return v;
}

// One template can register several gaps. The nested coupling of their
// marginal posteriors gives the smallest P(any change) compatible with all
// of them: the largest single-event probability. Keep the other marginals,
// without assuming independence of registrations from the same read.
inline View registered(const VcfRecord* r, double total, double log_odds) {
    if (!r) return {{total, -INFINITY, -INFINITY}};
    double z = log_sum_exp(log_odds, r->log_bf_net);
    double present = total + (r->log_bf_net - z);
    double alt = log_sum_exp(r->g_raw[1],r->g_raw[2]);
    View v{{total + (log_odds - z), present + (r->g_raw[1] - alt),
            present + (r->g_raw[2] - alt)}};
    v.reference = r->ad_ref;
    v.alt = {static_cast<double>(r->s0_alt),static_cast<double>(r->s1_alt)};
    return v;
}

inline View average(const View& a, const View& b) {
    View v;
    for (int d=0; d<=2; ++d) v.mass[d]=log_sum_exp(a.mass[d],b.mass[d])-std::log(2.);
    const double x = log_sum_exp(a.mass[1],a.mass[2]);
    const double y = log_sum_exp(b.mass[1],b.mass[2]);
    const double z = log_sum_exp(x,y);
    if (!std::isfinite(z)) return v;
    double wa = std::exp(x-z), wb = std::exp(y-z);
    v.reference = wa*a.reference + wb*b.reference;
    for(int i=0;i<2;++i) v.alt[i] = wa*a.alt[i] + wb*b.alt[i];
    return v;
}

inline bool report(VcfRecord& r, const View& v, const CalibrationGate& gate, bool haploid) {
    const auto& mass = v.mass;
    conserve_weighted_split(v.alt[0],v.alt[1],r.s0_alt,r.s1_alt);
    r.ad_alt1 = r.s0_alt + r.s1_alt;
    r.ad_ref = static_cast<int>(std::llround(v.reference));
    r.dp = r.ad_ref + r.ad_alt1;
    if (r.ad_alt1 < min_molecules) return false;
    r.af = static_cast<double>(r.ad_alt1)/r.dp;
    r.log_bf_net = v.log_bf() + gate.log_prior_odds;
    r.qual = gate.phred_qual(r.log_bf_net);
    if (r.qual < 13.) return false;
    if (mass[1] == mass[2]) return false;
    const int dose = mass[2] > mass[1] ? 2 : 1;
    const double top = mass[dose];
    auto phred = [&](double delta) {
        return static_cast<int>(std::llround(std::clamp(10 * delta / std::log(10.), 0., 999.)));
    };
    const auto pl = [&](int i) { return std::to_string(phred(top - mass[i])); };
    r.pl_str = pl(0) + "," + (haploid ? "" : pl(1) + ",") + pl(2);
    if (dose == 2 || r.ps_id <= 0 || (r.gt != "0|1" && r.gt != "1|0")) {
        r.gt = haploid ? "1" : (dose == 2 ? "1/1" : "0/1");
        r.ps_id = -1;
    }
    double error = log_sum_exp(mass[0], mass[3 - dose]);
    r.gq = std::min(99, phred(log_sum_exp(top, error) - error));
    r.g_raw = mass;
    return true;
}

inline double required_evidence() {
    // The existing 0.001 structural evidence budget, tested on the
    // component rather than estimated anew on each report interval.
    return -std::log(1.e-3);
}


using CopyTable=std::map<Edit,fragment::Copies>;

// Gather physical spellings by their canonical structural gaps only after
// clearing the tile. A repeat can rotate through either reference halo.
inline void incorporate(const fragment::Copies& fragments,std::set<Edit>& paths,
        CopyTable& catalog,faidx_t* fa,const ChunkSpec& region,int64_t pad) {
    for(auto p:fragments) {
        bool singleton=p.changes.size()==1 && p.full==p.changes.front();
        for(auto& e:p.changes) {
            canonicalize(e,fa,region,pad);
            paths.insert(e);
        }
        if(singleton) continue;
        std::sort(p.changes.begin(),p.changes.end());
        if(std::adjacent_find(p.changes.begin(),p.changes.end())!=p.changes.end()) continue;
        catalog[p.changes.front()].insert(std::move(p));
    }
}

inline void attach(Component& c,const CopyTable& catalog) {
    std::set<Edit> represented(c.paths.begin(),c.paths.end());
    auto include=[&](const Edit& e){
        c.begin=std::min(c.begin,e.start);
        c.end=std::max(c.end,e.right+e.removed);
    };
    for(const auto& path:c.paths) {
        auto found=catalog.find(path);
        if(found==catalog.end()) continue;
        for(const auto& p:found->second) {
            // A closed chain may cross multiple independent components.
            // Only spellings in this entire observation domain compete.
            if(!std::includes(c.paths.begin(),c.paths.end(),p.changes.begin(),p.changes.end())) continue;
            if(!represented.insert(p.full).second) continue;
            include(p.full);
            if(p.ordinary) include(*p.ordinary);
            c.copies.push_back(p);
        }
    }
}

struct SpellingPanel {
    std::vector<Edit> options;
    std::set<Edit> nulls;
    std::vector<std::vector<size_t>> labels{{}};
    const bool simple;
    explicit SpellingPanel(const Component& c):options(c.paths),simple(c.copies.empty()) {
        for(size_t j=0;j<c.paths.size();++j) labels.push_back({j});
        for(auto& p:c.copies) {
            options.push_back(p.full);
            auto& ids=labels.emplace_back();
            for(const auto& e:p.changes)
                ids.push_back(std::lower_bound(c.paths.begin(),c.paths.end(),e)-c.paths.begin());
            if(p.ordinary) nulls.insert(*p.ordinary);
        }
        for(const auto& e:options) nulls.erase(e);
    }
    View view(const Evidence& fit,size_t gap,double prior) const {
        if(simple) return sequence(fit,gap+1,prior);
        auto carries=[&](size_t j){
            const auto& ids=labels.at(j);
            return std::binary_search(ids.begin(),ids.end(),gap);
        };
        View result{{prior,-INFINITY,-INFINITY}};
        for(auto& g:fit.assignments) {
            auto dose=carries(g.first)+carries(g.second);
            result.mass[dose]=log_sum_exp(result.mass[dose],g.mass);
        }
        bool first=true;
        for(const auto& p:fit.winners) if(carries(p.path)) {
            for(int i=0;i<2;++i) result.alt[i]+=p.alternate[i];
            result.reference=first ? p.reference : fit.shared_reference;
            first=false;
        }
        return result;
    }
};

inline std::vector<VcfRecord> score(const Component& c, const ChunkSpec& region,
                                    const ChannelModel& cm, WorkerHandles& io,
                                    const CalibrationGate& gate) {
    const auto lo = std::max<int64_t>(0, c.begin - halo(cm));
    const auto hi = std::min(region.clen, c.end + halo(cm));
    auto ref = get_reference(io.fai.get(), region.chrom, lo, hi);
    const bool haploid = cm.ploidy_at(region.chrom, std::midpoint(c.begin, c.end)) == 1;
    double registered_bf = -INFINITY;
    for (const auto& [path,r] : c.originals) registered_bf = std::max(registered_bf,r.log_bf_net);
    const auto target=registered_bf<required_evidence() ? required_evidence() : -INFINITY;
    SpellingPanel panel(c);
    auto evidence=molecular_evidence(io.fp.get(),io.idx.get(),region.tid,lo,ref,panel.options,
                                      substitution(cm),cm.eps_chim,haploid,target,std::move(panel.nulls));
    if (!evidence) return {};
    const auto& fit=*evidence;
    double total = log_sum_exp(gate.log_prior_odds,registered_bf);
    const auto component = c.originals.empty() ? fit.log_bf : log_sum_exp(fit.log_bf,registered_bf) - std::log(2.);
    std::vector<VcfRecord> calls;
    if (component < required_evidence()) return calls;
    std::set<size_t> candidates;
    for(const auto& p:fit.winners)
        for(auto i:panel.labels.at(p.path)) candidates.insert(i);
    for (const auto& [path,r] : c.originals)
        candidates.insert(std::lower_bound(c.paths.begin(),c.paths.end(),path) - c.paths.begin());
    for (const auto j : candidates) {
        const auto& e = c.paths.at(j);
        auto it = c.originals.find(e);
        auto* prev = it == c.originals.end() ? nullptr : &it->second;
        auto v = panel.view(fit,j,gate.log_prior_odds);
        const bool symbolic=prev && prev->svtype=="DUP" && v.alt[0]+v.alt[1]<min_molecules;
        if (!c.originals.empty()) v = average(v,registered(prev,total,gate.log_prior_odds));
        VcfRecord r;
        if (prev) { r.depth_ratio=prev->depth_ratio; r.gt=prev->gt; r.ps_id=prev->ps_id; }
        else r.depth_ratio=std::numeric_limits<double>::quiet_NaN();
        if (!report(r,v,gate,haploid)) continue;
        r.tid = region.tid;
        r.chrom = region.chrom;
        r.pos0 = e.start - 1;
        r.end0 = r.pos0 + e.removed;
        r.ref = ref.substr(r.pos0 - lo, static_cast<size_t>(e.removed) + 1);
        r.alt = r.ref.substr(0, 1) + e.inserted;
        r.is_sv = true;
        r.vclass = "SV";
        r.svtype = e.removed ? "DEL" : "INS";
        r.svlen = e.removed ? -e.removed : static_cast<int32_t>(e.inserted.size());
        // A discordant-pair registration estimates the copied interval,
        // not its literal bases. State them only with sequence support.
        if(symbolic) {
            r.pos0=prev->pos0; r.end0=prev->end0; r.svlen=prev->svlen;
            r.ref=prev->ref; r.alt=prev->alt; r.svtype=prev->svtype;
        }
        calls.push_back(std::move(r));
    }
    return calls;
}

// A clipped cut is not an output position: it may be the far end of
// a deletion, or it may move when the edit is shifted through a repeat.
// Materialize missing seed corridors outside a requested interval. Each
// seed sees the same full library as if the tile had been scanned in situ.
inline void seed_corridor(const CallConfig& cfg, const ChunkSpec& region, const ChannelModel& cm,
                          int64_t first, int64_t last, WorkerHandles& io, std::set<Edit>& edits,
                          CopyTable& copies,fragment::Apertures& windows) {
    if (first >= last) return;
    if (!io.fp) {
        io.fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
        io.idx.reset(sam_index_load(io.fp.get(), cfg.bam_path.c_str()));
        io.fai.reset(fai_load(cfg.ref_path.c_str()));
        if (!io.idx || !io.fai) throw std::runtime_error("Cannot open boundary evidence");
    }
    const auto pad = halo(cm);
    const auto lo = std::max<int64_t>(0, first - pad);
    const auto hi = std::min<int64_t>(region.clen, last + pad);
    auto ref = get_reference(io.fai.get(), region.chrom, lo, hi);
    HtsItrPtr it(sam_itr_queryi(io.idx.get(), region.tid, lo, hi));
    Bam1Ptr b(bam_init1());
    if (!it || !b) throw std::runtime_error("Cannot read boundary evidence");
    Library library(cm);
    fragment::Copies observations;
    fragment::Stream stream(cm,region.chrom,observations,lo,ref);
    int ret;
    while ((ret = sam_itr_next(io.fp.get(), it.get(), b.get())) >= 0) {
        equivalent::reduce(b.get(),ref,lo);
        library.observe(b.get(),ref,lo,first,last,stream);
    }
    if (ret < -1) throw std::runtime_error("Truncated boundary evidence");
    for (auto& e : std::move(library).finish(ref,lo,stream)) {
        if (e.start <= lo + 1 || e.right + e.removed >= hi)
            canonicalize(e, io.fai.get(), region, pad);
        edits.insert(std::move(e));
    }
    incorporate(observations,edits,copies,io.fai.get(),region,pad);
    auto added=std::move(stream).apertures(first,last);
    windows.insert(windows.end(),added.begin(),added.end());
}

inline void complete_boundary(const CallConfig& cfg, const ChunkSpec& region, int64_t end,
                              const ChannelModel& cm, int64_t reach, std::set<Edit>& edits,CopyTable& copies,
                              fragment::Apertures& windows) {
    // The same observation halo applies to every clipped seed. A competing
    // edit can share an informative window with a reported edit iff their
    // changed footprints are closer than one read length. Expand again if
    // any such component reached into previously unseen territory.
    WorkerHandles io;
    int64_t first = region.beg, last = end;
    const auto radius = halo(cm) + reach;
    const int64_t begin_cut = region.beg + 1;
    while (first > 0 || last < region.clen) {
        int64_t left = begin_cut, right = end;
        auto it = edits.begin();
        while (it != edits.end()) {
            int64_t x = it->start, y = it->right + it->removed;
            bool owns = false;
            do {
                owns |= it->start >= begin_cut && it->start <= end;
                y = std::max(y, it->right + it->removed);
                ++it;
            } while (it != edits.end() && it->start - y < reach);
            if (owns) { left = std::min(left, x); right = std::max(right, y); }
        }
        const auto lower = std::max<int64_t>(0, left - radius);
        const auto upper = std::min(region.clen, right + radius + 1);
        if (lower >= first && upper <= last) break;
        seed_corridor(cfg, region, cm, lower, first, io, edits,copies,windows);
        seed_corridor(cfg, region, cm, last, upper, io, edits,copies,windows);
        first = std::min(first, lower);
        last = std::max(last, upper);
    }
}

struct ContinuousSpan {
    std::int64_t first,last,read_length;
    explicit ContinuousSpan(homolog::Interval x,const std::vector<homolog::End>& ends):
        first(x.first),last(x.last),read_length(0) {
        // Physical length, not distance aligned on the reference: the
        // reference can fit when the alternate does not, and conversely.
        // Count each read name once even with two overlapping mates.
        std::unordered_map<size_t,std::int64_t> maximum;
        for(const auto& t:ends) {
            auto& n=maximum[t.read]; n=std::max<std::int64_t>(n,t.read_length);
        }
        if(maximum.size()<min_molecules) return;
        std::vector<std::int64_t> lens; lens.reserve(maximum.size());
        for(auto [id,n]:maximum) lens.push_back(n);
        auto q=lens.begin()+(min_molecules-1);
        std::nth_element(lens.begin(),q,lens.end(),std::greater<>());
        read_length=*q;
    }
    bool contains(const Edit& e) const {
        return std::max(e.start,first+1)<=std::min(e.right,last-e.removed-1) &&
               last-first-e.removed+std::int64_t(e.inserted.size())<=read_length;
    }
};
struct Observed {
    std::vector<ContinuousSpan> spans;
    std::map<Edit,VcfRecord> records;

    // A compressed alignment or clipped walk is a censored measurement,
    // not a second vote for the same contiguous sequence. Determine the
    // observation domain from the acquisition geometry, *before* looking
    // at any fitted alleles, likelihoods or report decisions. A registration
    // can rotate through a repeat; both cuts must lie inside a single span.
    bool measures(const Edit& e) const {
        auto a=std::lower_bound(spans.begin(),spans.end(),e.start+e.removed,
                               [](auto x,std::int64_t y){return x.last<=y;});
        for(;a!=spans.end() && a->first<e.right;++a)
            if(a->contains(e)) return true;
        return false;
    }
};
struct HomologFit {
    std::optional<ContinuousSpan> measured;
    std::vector<homolog::Registration> changes;
};
inline HomologFit fit_interval(homolog::Active active,const std::string& ref,
                                std::int64_t offset,const ChannelModel& cm,bool haploid) {
    const auto x=active.region;
    HomologFit out;
    ContinuousSpan exposure(x,active.ends);
    homolog::Sample data(std::move(active.ends),haploid);
    if(data.molecules()<min_molecules) return out;
    out.measured=exposure;
    const auto k=word_size(cm);
    const double e=cm.total_err_rate;
    auto copies=homolog::Likelihood(data,k,e).copies(haploid,e);
    auto segment=ref.substr(x.first-offset,x.last-x.first);
    out.changes=homolog::project(data,copies,segment,x.first,k,e,cm.junction_log_odds,
                                    [&](Edit& edit){normalize(edit,ref,offset);});
    return out;
}

inline void record(Observed& panel,homolog::Registration& q,const ChunkSpec& region,
                   const CalibrationGate& gate,faidx_t* fa,const ChannelModel& cm) {
    auto& e=q.change;
    if(e.start<1 || e.inserted.find('N')!=std::string::npos) return;
    if(!e.removed || e.inserted.empty()) canonicalize(e,fa,region,halo(cm));
    VcfRecord r;
    r.depth_ratio=std::numeric_limits<double>::quiet_NaN();
    if(q.phase && q.block>0) {r.ps_id=q.block;r.gt=q.phase>0?"1|0":"0|1";}
    if(!report(r,{q.mass,q.reference,q.alt},gate,cm.ploidy_at(region.chrom,e.start-1)==1)) return;
    if(r.log_bf_net<required_evidence()) return;
    r.tid=region.tid; r.chrom=region.chrom;
    r.pos0=e.start-1;r.end0=r.pos0+e.removed;
    r.ref=get_reference(fa,region.chrom,r.pos0,r.end0+1);
    if(r.ref.front()=='N') return;
    r.alt=r.ref.substr(0,1)+e.inserted;
    r.is_sv=true; r.vclass="SV";
    r.svlen=static_cast<std::int32_t>(e.inserted.size())-e.removed;
    r.svtype=r.svlen<0?"DEL":"INS";
    auto [it,added]=panel.records.try_emplace(e,std::move(r));
    if(!added && it->second.log_bf_net<r.log_bf_net) it->second=std::move(r);
}

inline Observed reconstruct(const CallConfig& cfg,const std::vector<ChunkSpec>& chunks,
                            std::vector<Shard>& shards,size_t start,size_t stop,
                            const ChannelModel& cm,const CalibrationGate& gate,faidx_t* fa) {
    const auto& region=chunks[start];
    const auto pad=halo(cm);
    const size_t n=stop-start;
    std::vector<std::vector<homolog::Interval>> queries(n);
    std::vector<size_t> order;
    {
        std::unordered_map<std::string_view,size_t> names;
        std::vector<homolog::Event> events;
        for(size_t i=start;i<stop;++i) shards[i].registry.collect(events,names);
        if(events.empty()) return {};
        names.clear();
        for(size_t i=start;i<stop;++i) {
            auto& r=shards[i].registry;
            decltype(r.names)().swap(r.names);decltype(r.events)().swap(r.events);
        }
        auto spans=homolog::windows(events,word_size(cm),region.end-region.beg,
                     [&](std::int64_t l,std::int64_t h){return get_reference(fa,region.chrom,l,h);});
        size_t j=start;
        for(const auto& w:spans) {
            while(j<stop && chunks[j].end<=w.owner) ++j;
            if(j==stop || w.owner<chunks[j].beg || !w.range.contains(w.owner))
                throw std::logic_error("Missing physical owner of aligned interval");
            if(queries[j-start].empty()) order.push_back(j);
            queries[j-start].push_back(w.range);
        }
    }
    // No full-length bases cross a tile boundary. Read each owner's
    // original input once, and share work on variable-length intervals.
    std::vector<std::vector<HomologFit>> fits(n);
    std::vector<long double> cells(n);
    for(auto j:order) for(auto r:queries[j-start]) {
        long double width=r.last-r.first;
        cells[j-start]+=width*width;
    }
    std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return cells[a-start]>cells[b-start];});
    std::exception_ptr error;
    std::atomic<bool> failed{false};
    auto capture=[&]{
        #pragma omp critical(chiasm_span_error)
        {
            if(!error) {error=std::current_exception();failed.store(true,std::memory_order_relaxed);}
        }
    };
    #pragma omp parallel num_threads(std::max(1,cfg.threads)) if(!order.empty())
    {
        WorkerHandles io;
        #pragma omp for schedule(dynamic)
        for(size_t tile=0;tile<order.size();++tile) {
            if(failed.load(std::memory_order_relaxed)) continue;
            try {
                auto j=order[tile], id=j-start;
                if(!io.fp) {
                    io.fp=open_alignment_file(cfg.bam_path,cfg.ref_path);
                    io.idx.reset(sam_index_load(io.fp.get(),cfg.bam_path.c_str()));
                    io.fai.reset(fai_load(cfg.ref_path.c_str()));
                    if(!io.idx || !io.fai) throw std::runtime_error("Missing sequence or alignment index");
                }
                const auto& c=chunks[j];
                const auto& v=queries[id];
                homolog::Interval fetch{std::max<std::int64_t>(0,c.beg-pad),std::min(c.clen,c.end+pad)};
                auto chart=get_reference(io.fai.get(),c.chrom,fetch.first,fetch.last);
                auto active=homolog::measure(shards[j].registry,v,io.fp.get(),io.idx.get(),region.tid,fetch,chart);
                shards[j].registry={};
                const auto lo=std::max<std::int64_t>(0,v.front().first-pad);
                const auto hi=std::min(c.clen,v.back().last+pad);
                auto ref=get_reference(io.fai.get(),c.chrom,lo,hi);
                auto& output=fits[id];output.resize(v.size());
                #pragma omp taskgroup
                {
                    for(size_t i=0;i<v.size();++i) {
                        const bool loc_hap = cm.ploidy_at(region.chrom, std::midpoint(active[i].region.first, active[i].region.last)) == 1;
                        #pragma omp task shared(active,output,ref,cm,failed,capture) firstprivate(i,lo,loc_hap)
                        {
                            if(!failed.load(std::memory_order_relaxed)) try {
                                output[i]=fit_interval(std::move(active[i]),ref,lo,cm,loc_hap);
                            } catch(...) {capture();}
                        }
                    }
                }
            } catch(...) {capture();}
        }
    }
    if(error) std::rethrow_exception(error);
    Observed result;
    for(auto& group:fits) for(auto& f:group) {
        if(f.measured) result.spans.push_back(*f.measured);
        for(auto& q:f.changes) record(result,q,region,gate,fa,cm);
    }
    return result;
}

struct Panel {
    CalibrationGate gate;
    std::vector<std::vector<VcfRecord>> passed;
};


// Linked ends observe each chromosome at several disconnected positions.
// Candidate routes and genotype charts need the same original templates,
// including an unaligned mate that did not contribute to the pileup.
class LinkedEnds {
    const CallConfig& cfg;
    const ChunkSpec& region;
    const ChannelModel& cm;
    const std::int64_t padding;
    const fragment::Markers& markers;

    template<class Function>
    void parallel(size_t count,Function work) const {
        if(!count) return;
        std::atomic<bool> failed{false};
        std::exception_ptr error;
        #pragma omp parallel num_threads(std::max(1,cfg.threads))
        {
            WorkerHandles io;
            #pragma omp for schedule(dynamic)
            for(size_t i=0;i<count;++i) {
                if(failed.load(std::memory_order_relaxed)) continue;
                try {
                    if(!io.fp) {
                        io.fp=open_alignment_file(cfg.bam_path,cfg.ref_path);
                        io.idx.reset(sam_index_load(io.fp.get(),cfg.bam_path.c_str()));
                        io.fai.reset(fai_load(cfg.ref_path.c_str()));
                        if(!io.idx || !io.fai) throw std::runtime_error("Cannot open linked-read indices");
                    }
                    work(i,io);
                } catch(...) {
                    #pragma omp critical(chiasm_linked_error)
                    {
                        if(!error) {
                            error=std::current_exception();
                            failed.store(true,std::memory_order_relaxed);
                        }
                    }
                }
            }
        }
        if(error) std::rethrow_exception(error);
    }
    template<class Observe>
    void acquire(WorkerHandles& io,std::int64_t first,std::int64_t last,int min_length,Observe observe) const {
        HtsItrPtr it(sam_itr_queryi(io.idx.get(),region.tid,first,last));
        Bam1Ptr read(bam_init1());
        if(!it || !read) throw std::runtime_error("Cannot open linked-read window");
        std::unordered_map<std::string,size_t> names;
        int status;
        while((status=sam_itr_next(io.fp.get(),it.get(),read.get()))>=0) {
            const auto& c=read->core;
            if(c.flag&(BAM_FQCFAIL|BAM_FDUP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) continue;
            if(c.l_qseq<min_length) continue;
            auto [it,inserted]=names.try_emplace(bam_get_qname(read.get()),names.size());
            observe(bases_of(read.get()),it->second,c,read.get());
        }
        if(status < -1) throw std::runtime_error("Truncated linked-read window");
    }
    // On each homolog, a molecule spanning the tandem junction has its
    // reverse arm in the left copy of the reference and its forward arm
    // in the right. Their outer span is a constraint on the two cuts,
    // not the distance between the cuts: the unsequenced gap is unknown.
    void periodic(fragment::Apertures& outward,fragment::Apertures& windows,
                  std::vector<fragment::Spelling>& paths,faidx_t* fa) const {
        using namespace fragment;
        std::sort(outward.begin(),outward.end());
        for(size_t i=0,next=0;i<outward.size();i=next) {
            auto [a,b]=outward[i];
            next=i+1;
            while(next<outward.size() && outward[next].first<b) {
                b=std::max(b,outward[next].second);
                ++next;
            }
            if(next-i<min_molecules || b-a>2*halo(cm)) continue;
            windows.emplace_back(a,b);
            const auto lo=std::max<std::int64_t>(0,a-padding),hi=std::min(region.clen,b+padding);
            auto ref=get_reference(fa,region.chrom,lo,hi);
            auto bg=marked(markers,lo,ref);
            const auto text=std::string_view(bg.empty()?ref:bg);
            const auto half=(b-a)/2;
            const int offset=int(b-half-lo),k=word_size(cm);
            auto left=text.substr(0,a+half-lo),right=text.substr(offset);
            // A maximal match unique on both sides identifies the same
            // repeat under reversal. Return all such alternatives, even
            // when more than one period satisfies the observations.
            std::set<std::array<int,3>> seen;
            for(auto u:Contexts(left).anchors(right,k)) seen.insert({u.ref,u.query,u.n});
            for(auto v:Contexts(right).anchors(left,k)) {
                if(!seen.count({v.query,v.ref,v.n}))continue;
                const int x=v.query,y=v.ref+offset,period=y-x;
                if(period<min_size || period>2*halo(cm) || lo+x>a || lo+y+v.n<b) continue;
                std::string normal(text.substr(x,period+v.n));
                if(normal.find('N')!=normal.npos) continue;
                Spelling p;
                p.first=lo+x;p.last=p.first+normal.size();p.structural=true;
                p.alleles.emplace(normal.substr(0,period)+normal,0.);
                if(normal!=std::string_view(ref).substr(x,normal.size()))
                    p.alleles.emplace(std::move(normal),0.);
                paths.push_back(std::move(p));
            }
        }
    }
    fragment::Spelling extend(std::int64_t first,std::int64_t last,WorkerHandles& io) const {
        // A local reconstruction needs overlapping reference halos. A
        // depth deficit wider than both is not itself a sequence. Direct
        // registrations remain available to the genotype likelihood.
        if(last-first>2*halo(cm)) return {};
        const bool loc_hap = cm.ploidy_at(region.chrom, std::midpoint(first, last)) == 1;
        const int loc_ov = fragment::overlap(cm, loc_hap);
        const auto lo=std::max<std::int64_t>(0,first-padding);
        const auto hi=std::min(region.clen,last+padding);
        if(first-lo<loc_ov || hi-last<loc_ov) return {};
        fragment::Evidence data;
        acquire(io,lo,hi,loc_ov+1,[&](std::string s,size_t id,const auto& c,const bam1_t*) {
            data.add(std::move(s),id,c.qual,c.flag&BAM_FUNMAP);
        });
        // Evaluate the implied number of read starts over all possible
        // offsets. An overrepresented interval can contain superimposed
        // paralogs rather than one locus at the calibrated ploidy.
        const double depth=data.collect(cm.junction_log_odds)/(hi-lo+std::round(cm.mean_rlen)-1.);
        const fragment::Occupancy law(cm,loc_hap);
        const double exp_dp = cm.expected_depth(loc_hap ? 1 : 2);
        if(depth>exp_dp && law.cost(depth,exp_dp)<-cm.junction_log_odds) return {};
        auto ref=get_reference(io.fai.get(),region.chrom,lo,hi);
        int a=int(first-lo),b=int(last-lo);
        auto walks=data.assemble(ref,a,b,cm,loc_hap,loc_ov,cm.junction_log_odds);
        return fragment::Spelling::anchored(lo+a,std::string_view(ref).substr(a,b-a),std::move(walks));
    }
    std::vector<fragment::Fit> measure(const fragment::Chart& chart,
                                        const std::vector<fragment::Spelling>& paths,WorkerHandles& io) const {
        const auto lo=std::max<std::int64_t>(0,chart.first-padding);
        const auto hi=std::min(region.clen,chart.last+padding);
        auto ref=get_reference(io.fai.get(),region.chrom,lo,hi);
        auto seq=std::string_view(ref).substr(chart.first-lo,chart.last-chart.first);
        const auto context=fragment::marked(markers,chart.first,seq);
        auto candidates=chart.spell(paths,seq);
        fragment::Templates data;
        acquire(io,lo,hi,1,[&](std::string s,size_t id,const auto& c,const bam1_t* read) {
            auto source=fragment::Templates::Origin::flank(read,lo,hi,chart.first,chart.last);
            data.add(std::move(s),id,c.qual,c.flag&BAM_FREVERSE,c.flag&BAM_FUNMAP,source);
        });
        data.finish();
        // Flanks are common to all alternatives, but origins spanning a
        // cut must be scored on the actual chromosome, not the reference.
        // An end need not stop at the edge of an assembly. Carry the
        // shared ordinary substitutions into both flanks as well, so a
        // partial overlap sees the same common bases as an interior one.
        const auto sample=fragment::marked(markers,lo,ref);
        const auto& background=sample.empty()?ref:sample;
        const auto left=background.substr(0,chart.first-lo),right=background.substr(chart.last-lo);
        std::vector<fragment::Fit> result;
        const bool loc_hap = cm.ploidy_at(region.chrom, std::midpoint(chart.first, chart.last)) == 1;
        const int loc_ov = fragment::overlap(cm, loc_hap);
        auto fit=[&](bool exchange) {
            fragment::Chromosomes copies(chart.first,candidates,ref,lo,context);
            if(copies.events.empty()) return true;
            for(auto& s:copies.paths) s=left+s+right;
            fragment::Measurements observed(cm,data,copies.paths);
            fragment::Profile profile(copies,observed,loc_hap);
            if(exchange && profile.complete(candidates,left.size(),right.size(),loc_ov)) return false;
            result=profile.report(cm.junction_log_odds);
            return true;
        };
        if(!fit(true)) fit(false);
        for(auto& q:result) {
            auto& e=q.change;
            if(e.start<=lo+1 || e.right+e.removed>=hi) canonicalize(e,io.fai.get(),region,halo(cm));
        }
        return result;
    }
public:
    LinkedEnds(const CallConfig& config,const ChunkSpec& chunk,const ChannelModel& model,
               const fragment::Markers& substitutions)
        : cfg(config),region(chunk),cm(model),
          padding(std::llround(cm.mean_rlen)+std::int64_t(std::ceil(cm.ins_mean))),
          markers(substitutions) {}

    void resolve(fragment::Apertures outward,fragment::Apertures windows,const std::set<Edit>& edits,
                 const std::map<Edit,VcfRecord>& direct,const CopyTable& copies,
                 const CalibrationGate& gate,faidx_t* fa,Observed& observed) const {
        std::vector<fragment::Spelling> nested;
        periodic(outward,windows,nested,fa);
        std::sort(windows.begin(),windows.end());
        windows.erase(std::unique(windows.begin(),windows.end()),windows.end());
        std::vector<fragment::Spelling> paths(windows.size());
        parallel(windows.size(),[&](size_t i,WorkerHandles& io) {
            const auto [a,b]=windows[i];
            paths[i]=extend(a,b,io);
        });
        std::erase_if(paths,[](const auto& p){ return p.alleles.empty(); });
        // The clipped walks, explicit registrations, and template graph
        // all meet here. A compound copy also contributes its ordinary
        // background so that a small variant cannot buy a large one.
        auto nominate=[&](const Edit& e) {
            if(e.start<1 || e.right+e.removed>region.clen || observed.records.contains(e)) return;
            std::string original;
            if(e.right+e.removed>e.start)
                original=get_reference(fa,region.chrom,e.start,e.right+e.removed);
            paths.push_back(fragment::Spelling::registered(e,original));
        };
        for(const auto& e:edits) nominate(e);
        for(const auto& [e,r]:direct) nominate(e);
        for(const auto& [e,group]:copies) for(const auto& copy:group) {
            nominate(copy.full);
            if(copy.ordinary) nominate(*copy.ordinary);
        }
        for(auto& s:nested) paths.push_back(std::move(s));
        auto charts=fragment::Chart::group(paths,2*word_size(cm),region.clen);
        // Start long panels first; no selection or computational budget
        // depends on chromosome length, queue order or thread count.
        const auto work=[&](const fragment::Chart& p) {
            const double n=p.hypotheses+1.,h=double(p.last-p.first);
            return n*(h+cm.mean_rlen)*(h+n);
        };
        std::vector<size_t> order(charts.size());
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b){return work(charts[a])>work(charts[b]);});
        std::vector<std::vector<fragment::Fit>> matches(order.size());
        parallel(order.size(),[&](size_t i,WorkerHandles& io) {
            size_t k=order[i];
            matches[k]=measure(charts[k],paths,io);
        });
        // Never override a direct observation between continuous anchors.
        // Direct and censored measurements may reuse the same fragments.
        Observed inferred;
        for(auto& group:matches) for(auto& q:group) {
            if(observed.records.contains(q.change) || observed.measures(q.change)) continue;
            homolog::Registration event{std::move(q.change),0,0,q.mass,q.alt,q.reference};
            record(inferred,event,region,gate,fa,cm);
        }
        observed.records.merge(inferred.records);
    }
};

inline Panel resolve(const CallConfig& cfg, const std::vector<ChunkSpec>& chunks,
                     std::vector<Shard> shards, const ChannelModel& cm) {
    Panel output;
    output.passed.resize(chunks.size());
    if (!std::isfinite(cm.junction_log_odds)) return output;
    auto& gate = output.gate;
    gate.log_prior_odds = cm.junction_log_odds;
    gate.pi_1 = 1. / (1. + std::exp(gate.log_prior_odds));
    gate.gate_open = true;
    std::vector<Component> joint;
    std::vector<VcfRecord> distinct;
    FaidxPtr fa(fai_load(cfg.ref_path.c_str()));
    if (!fa) throw std::runtime_error("Cannot load structural reference index");
    for (size_t start = 0; start < shards.size();) {
        const auto& region = chunks[start];
        size_t stop = start;
        while (stop < chunks.size() && chunks[stop].tid == region.tid) ++stop;
        auto complete=reconstruct(cfg,chunks,shards,start,stop,cm,gate,fa.get());
        std::set<Edit> assembled;
        CopyTable catalog;
        fragment::Apertures windows,outward;
        fragment::Markers markers;
        std::map<Edit, VcfRecord> direct;
        for (size_t i = start; i < stop; ++i) {
            for (auto& e : shards[i].assembled) {
                // The tile has a whole repeat unless normalization reached
                // its halo. A cut in the halo can belong to a different tile.
                if (e.start <= chunks[i].beg - halo(cm) + 1 ||
                    e.right + e.removed >= chunks[i].end + halo(cm))
                    canonicalize(e, fa.get(), region, halo(cm));
                assembled.insert(std::move(e));
            }
            incorporate(shards[i].fragments,assembled,catalog,fa.get(),region,halo(cm));
            markers.insert(markers.end(),shards[i].markers.begin(),shards[i].markers.end());
            outward.insert(outward.end(),shards[i].outward.begin(),shards[i].outward.end());
            const auto& aperture=shards[i].apertures;
            windows.insert(windows.end(),aperture.begin(),aperture.end());
            for (auto& r : shards[i].signatures) {
                Edit e;
                // The local tandem j->i junction is also consistent with
                // inserting reference [i,j). Register that hypothesis in
                // the same competition as overlapping assembled alleles;
                // linked ends test the implied sequence even if it is
                // the only nomination. A span that already measures the
                // complete tract is not censored.
                if(r.svtype=="DUP" && r.pos0>=0 && r.svlen>0 && r.end0<region.clen &&
                   r.end0-r.pos0==r.svlen && r.svlen<=2*halo(cm)) {
                    auto s=get_reference(fa.get(),region.chrom,r.pos0+1,r.end0+1);
                    if(s.find('N')==s.npos) e={r.pos0+1,r.pos0+1,0,std::move(s)};
                }
                if (e.inserted.empty() && !explicit_path(r, e)) {
                    distinct.push_back(std::move(r));
                    continue;
                }
                canonicalize(e, fa.get(), region, halo(cm));
                if(r.svtype=="DUP" && complete.measures(e)) {
                    if(!complete.records.contains(e)) distinct.push_back(std::move(r));
                    continue;
                }
                auto [pos, fresh] = direct.try_emplace(std::move(e), std::move(r));
                if (!fresh) {
                    auto& prev = pos->second;
                    // Multiple reports of the same allele are alternative
                    // registrations of one event, never independent evidence.
                    if (r.log_bf_net > prev.log_bf_net) prev = std::move(r);
                    else if (r.log_bf_net == prev.log_bf_net && r.gt != prev.gt) {
                        prev.ps_id = -1;
                        if (prev.gt == "1|0" || prev.gt == "0|1") prev.gt = "0/1";
                    }
                }
            }
            shards[i] = {};
        }
        const auto reach = static_cast<int64_t>(std::ceil(cm.mean_rlen));
        const auto end = chunks[stop - 1].end;
        if (cfg.paradigm == Paradigm::UNIFIED || cfg.paradigm == Paradigm::CAVITY)
            complete_boundary(cfg,region,end,cm,reach,assembled,catalog,windows);
        // Only paths without a continuous measurement enter the
        // censored-fragment fit. Keep rearrangements independent.
        auto covered=[&](const Edit& e){return complete.measures(e) || complete.records.contains(e);};
        std::erase_if(assembled,covered);
        std::erase_if(direct,[&](const auto& row){return covered(row.first);});
        // Linked ends are censored observations of the same template,
        // not two independent continuous measurements. Fit them jointly.
        if(cm.is_paired && (cfg.paradigm==Paradigm::UNIFIED || cfg.paradigm==Paradigm::CAVITY)) {
            std::sort(markers.begin(),markers.end());
            LinkedEnds(cfg,region,cm,markers).resolve(std::move(outward),std::move(windows),assembled,direct,catalog,gate,fa.get(),complete);
            for(auto& [edit,call]:complete.records) distinct.push_back(std::move(call));
            start=stop;
            continue;
        }
        for(auto& [edit,call]:complete.records) distinct.push_back(std::move(call));
        const auto initial = joint.size();
        collect(start, std::move(assembled), std::move(direct), reach, joint, distinct);
        for(size_t j=initial;j<joint.size();++j) attach(joint[j],catalog);
        joint.erase(std::remove_if(joint.begin() + initial, joint.end(), [&](const auto& c) {
            return std::none_of(c.paths.begin(), c.paths.end(), [&](const auto& e) {
                return e.start > region.beg && e.start <= end;
            });
        }), joint.end());
        start = stop;
    }
    std::vector<std::vector<VcfRecord>> calls(joint.size());
    std::exception_ptr failure;
    std::atomic<bool> failed{false};
    #pragma omp parallel num_threads(std::max(1, cfg.threads)) if(!joint.empty())
    {
        WorkerHandles io;
        #pragma omp for schedule(dynamic)
        for (size_t i = 0; i < joint.size(); ++i) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                if (!io.fp) {
                    io.fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
                    io.idx.reset(sam_index_load(io.fp.get(), cfg.bam_path.c_str()));
                    io.fai.reset(fai_load(cfg.ref_path.c_str()));
                    if (!io.idx || !io.fai) throw std::runtime_error("Cannot open structural indices");
                }
                calls[i] = score(joint[i], chunks[joint[i].owner], cm, io, gate);
            } catch (...) {
                #pragma omp critical(chiasm_junction_error)
                {
                    if (!failure) { failure = std::current_exception(); failed.store(true, std::memory_order_relaxed); }
                }
            }
        }
    }
    if (failure) std::rethrow_exception(failure);
    auto emit = [&](VcfRecord& r) {
        auto pos = std::lower_bound(chunks.begin(), chunks.end(), r, [](const auto& chunk, const auto& rec) {
            return chunk.tid < rec.tid || (chunk.tid == rec.tid && chunk.end <= rec.pos0);
        });
        if (pos != chunks.end() && pos->tid == r.tid && r.pos0 >= pos->beg)
            output.passed[pos - chunks.begin()].push_back(std::move(r));
    };
    for (auto& group : calls) for (auto& r : group) emit(r);
    for (auto& r : distinct) {
        if (r.log_bf_net < required_evidence()) continue;
        r.qual = gate.phred_qual(r.log_bf_net);
        if (r.qual < 13.) continue;
        r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
        emit(r);
    }
    gate.gate_open = std::any_of(output.passed.begin(), output.passed.end(),
                                 [](const auto& group) { return !group.empty(); });
    if (cfg.verbose) std::cerr << "[CHIASM] Structural components: " << joint.size()
                               << " jointly assessed, " << distinct.size() << " isolated registrations\n";
    return output;
}

}  // namespace junction

inline ChunkResult process_chunk(
    const std::string& bam_path,
    const std::string& ref_path,
    const std::string& chrom,
    int tid,
    int64_t core_beg,
    int64_t core_end,
    int64_t chrom_len,
    const ChannelModel& cm,
    Paradigm paradigm,
    WorkerHandles* shared_wh = nullptr,
    bool sv_only = false
) {
    ChunkResult out;
    bool use_cavity = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::CAVITY);
    bool use_flow   = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::FLOW);
    bool use_decon  = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::CAVITY);

    int64_t pad = junction::halo(cm);
    int64_t win_beg = std::max<int64_t>(0, core_beg - pad);
    int64_t win_end = std::min<int64_t>(chrom_len, core_end + pad);
    if (win_end <= win_beg + 10) return out;

    WorkerHandles local_wh;
    WorkerHandles* wh = shared_wh;
    if (!wh) {
        local_wh.fp = open_alignment_file(bam_path, ref_path);
        local_wh.idx.reset(sam_index_load(local_wh.fp.get(), bam_path.c_str()));
        local_wh.fai.reset(fai_load(ref_path.c_str()));
        wh = &local_wh;
    }
    if (!wh->fp || !wh->idx || !wh->fai) throw std::runtime_error("Cannot open alignment/FASTA index for chunk processing");
    samFile* fp_raw = wh->fp.get();
    hts_idx_t* idx_raw = wh->idx.get();
    faidx_t* fai_raw = wh->fai.get();
    const int chrom_ploidy = cm.ploidy_for(chrom);


    // Pull from the entire observation window, including both halos.
    // The alignment iterator is the authority even when its index names
    // a nearby storage block. With no rows, the pileup, covered-base
    // count, physical ordinals and all event sets are empty.
    HtsItrPtr it(sam_itr_queryi(idx_raw,tid,win_beg,win_end));
    Bam1Ptr b(bam_init1());
    if(!it || !b) throw std::runtime_error("Cannot open alignment interval");
    int ret=sam_itr_next(fp_raw,it.get(),b.get());
    if(ret < -1) throw std::runtime_error("Corrupt or truncated alignment stream while processing chunk");
    if(ret < 0) return out;

    int fetched_len = 0;
    char* rseq_raw = faidx_fetch_seq(fai_raw, chrom.c_str(), win_beg, win_end - 1, &fetched_len);
    if (!rseq_raw || fetched_len <= 1) { free(rseq_raw); return out; }
    std::string ref(rseq_raw, fetched_len);
    free(rseq_raw);
    if(fetched_len!=win_end-win_beg) {
        // Use exactly the reference interval available for this tile.
        it.reset(sam_itr_queryi(idx_raw,tid,win_beg,win_beg+fetched_len));
        if(!it) throw std::runtime_error("Cannot reopen alignment interval");
        ret=sam_itr_next(fp_raw,it.get(),b.get());
    }
    size_t W = ref.size();
    win_end = win_beg + static_cast<int64_t>(W);

    std::vector<SitePileup> pile(W);
    std::array<StrandPile,2> strands{StrandPile(W),StrandPile(W)};
    std::deque<AllelePileup> alleles;
    std::vector<uint32_t> total_dp(W, 0);
    if (use_flow) {
        wh->depth.attach(fp_raw, idx_raw, fai_raw, chrom, tid, chrom_len, cm.depth_bin_size);
        wh->depth.open(win_beg, ref);
    }

    std::vector<SvSignature> sv_sigs;
    std::unordered_map<std::string,std::uint32_t> structural_names;

    static constexpr uint8_t STEP1C_MIN_MAPQ = 10;
    // Store BOTH mate intervals for paired-end templates so Cavity BP phases across the insert gap!
    struct ReadMeta {
        int64_t pos = -1, end = -1;
        int64_t pos2 = -1, end2 = -1;
        uint8_t strand = 0, strand2 = 0;
        uint8_t mapq = 0, mapq2 = 0;
        float nm_rate = 0.0f;
        bool is_spliced = false;
    };
    std::vector<ReadMeta> reads_meta;
    std::unordered_map<std::string, uint32_t> qname_to_id;
    struct ReadMismatch {
        uint32_t read_id;
        uint32_t rel_pos;
        uint8_t base, strand;
        uint16_t d_raw;
    };
    std::vector<ReadMismatch> all_mismatches;
    all_mismatches.reserve(W);

    // Per-molecule overlapping-mate pileup buffer for STEP 1A (only ~5% of PE pairs overlap; erased immediately on mate 2!)
    // Guarantees evidence-based dedup (MAPQ -> local BQ -> tied 0.5/0.5; disagreeing aligned bases omitted) with ZERO R1/R2 bias!
    struct OvBase { uint32_t wi; uint8_t qb; uint8_t bq; uint8_t in_span; uint16_t d_raw; };
    struct PendingMate {
        uint8_t strand;
        uint8_t mapq;
        int64_t aln_pos;
        int64_t aln_end;
        std::vector<OvBase> bases;
    };
    std::unordered_map<uint32_t, PendingMate> pending_ov_mates;
    // cnt_s0/cnt_s1 store half-molecule units (2 per untied molecule, 1+1 per tied opposite-strand FR molecule)
    // so total molecule count (cnt_s0 + cnt_s1) / 2 is EXACT with zero extra bytes in SitePileup!
    double e_mq_lut[256];
    for (int mq_i = 0; mq_i < 256; ++mq_i) e_mq_lut[mq_i] = std::pow(10.0, -0.1 * static_cast<double>(mq_i));
    // The strand and both qualities completely determine these weights.
    // Populate a row only on first use. Half-molecule accounting and all
    // pileup accumulators keep exactly their original order and precision.
    struct BaseWeight { float w, e; };
    using WeightRow = std::array<std::array<BaseWeight,2>,256>;
    std::array<std::array<std::unique_ptr<WeightRow>,256>,2> weights;
    auto weight_row = [&](int strand, uint8_t mapq) -> const WeightRow& {
        auto& row=weights[strand][mapq];
        if (!row) {
            row=std::make_unique<WeightRow>();
            const double mq=e_mq_lut[mapq];
            for (int i=0;i<256;++i) {
                const double bq=cm.sub_alt_err(strand,i);
                const double site=std::clamp(bq + (1.0 - bq) * (mq / 3.0), 1e-5, 0.25);
                const double total=std::clamp(3.0 * bq, 0.0, 0.75);
                for (int h:{0,1}) {
                    const double scale=h ? 0.5 : 1.0;
                    (*row)[i][h]={static_cast<float>(scale * std::max(0.0, 1.0 - (4.0 / 3.0) * total) * (1.0 - mq)),
                                  static_cast<float>(scale * site)};
                }
            }
        }
        return *row;
    };
    auto emit_pile_base = [&](uint32_t rid_e, size_t wi, int qb, int bq, int st_e, uint8_t mq_e,
                              uint32_t d_raw_e, bool in_span_e, bool is_half, bool record_mm_and_dp) {
        auto& sp = pile[wi];
        double scale = is_half ? 0.5 : 1.0;
        uint32_t h_inc = is_half ? 1u : 2u;
        if (record_mm_and_dp && total_dp[wi]<SitePileup::maximum) ++total_dp[wi];
        auto& side = strands[st_e];
        if (in_span_e) {
            if(side.span[wi]<SitePileup::maximum)side.span[wi]+=h_inc;
            side.wspan[wi]+=scale * (1.0-e_mq_lut[mq_e]);
        }
        const int rb=base2idx(ref[wi]);
        if (rb < 0) return;
        const auto [w_obs,e_w]=weight_row(st_e,mq_e)[bq][is_half];
        if (qb == rb) {
            if (side.ref_count[wi] < 2000000000u) side.ref_count[wi] += h_inc;
            side.ref_weight[wi] += w_obs;
            if (record_mm_and_dp) {
                sp.mq_sum_ref += mq_e;
                sp.cnt_d_ref++;
                if (d_raw_e < 5000) {
                    int rb8 = std::clamp<int>(static_cast<int>(d_raw_e) / 625, 0, 7);
                    if (sp.ref_d_bin[rb8] < 65000) sp.ref_d_bin[rb8]++;
                }
            }
        } else {
            if (!sp.alternate) { alleles.emplace_back(); sp.alternate=alleles.size(); }
            auto& alt=alleles[sp.alternate-1];
            auto& count=st_e ? alt.cnt_s1[qb] : alt.cnt_s0[qb];
            if (count < 2000000000u) count += h_inc;
            (st_e ? alt.wcnt_s1[qb] : alt.wcnt_s0[qb]) += w_obs;
            (st_e ? alt.sum_e_s1[qb] : alt.sum_e_s0[qb]) += e_w;
            if (record_mm_and_dp) {
                alt.mq_sum_alt += mq_e;
                alt.mq_cnt_alt++;
                all_mismatches.push_back({rid_e, static_cast<uint32_t>(wi),
                                          static_cast<uint8_t>(qb), static_cast<uint8_t>(st_e),
                                          static_cast<uint16_t>(d_raw_e)});
            }
        }
    };
    auto flush_single_mate = [&](uint32_t rid_m, PendingMate& pm) {
        for (const auto& ob : pm.bases) {
            emit_pile_base(rid_m, ob.wi, ob.qb, ob.bq, pm.strand, pm.mapq, ob.d_raw, ob.in_span != 0, false, true);
        }
    };
    auto flush_mate_pair = [&](uint32_t rid_m, PendingMate& mA, PendingMate& mB) {
        size_t ia = 0, ib = 0;
        const auto& ba = mA.bases;
        const auto& bb = mB.bases;
        while (ia < ba.size() || ib < bb.size()) {
            if (ib >= bb.size() || (ia < ba.size() && ba[ia].wi < bb[ib].wi)) {
                const auto& o = ba[ia++];
                int64_t rp_o = win_beg + static_cast<int64_t>(o.wi);
                if (mB.mapq >= STEP1C_MIN_MAPQ && rp_o >= mB.aln_pos && rp_o < mB.aln_end) continue; // Mate B deleted/skipped this position
                emit_pile_base(rid_m, o.wi, o.qb, o.bq, mA.strand, mA.mapq, o.d_raw, o.in_span != 0, false, true);
            } else if (ia >= ba.size() || bb[ib].wi < ba[ia].wi) {
                const auto& o = bb[ib++];
                int64_t rp_o = win_beg + static_cast<int64_t>(o.wi);
                if (mA.mapq >= STEP1C_MIN_MAPQ && rp_o >= mA.aln_pos && rp_o < mA.aln_end) continue; // Mate A deleted/skipped this position
                emit_pile_base(rid_m, o.wi, o.qb, o.bq, mB.strand, mB.mapq, o.d_raw, o.in_span != 0, false, true);
            } else {
                const auto& oa = ba[ia++];
                const auto& ob = bb[ib++];
                if (oa.qb != ob.qb) {
                    // A poorly mapped mate (< STEP1C_MIN_MAPQ) does not veto a well-mapped (>= STEP1C_MIN_MAPQ) mate;
                    // when both pass (or both fail), omit both symmetrically as a conflicting observation.
                    bool a_ok = (mA.mapq >= STEP1C_MIN_MAPQ), b_ok = (mB.mapq >= STEP1C_MIN_MAPQ);
                    if (a_ok && !b_ok) {
                        emit_pile_base(rid_m, oa.wi, oa.qb, oa.bq, mA.strand, mA.mapq, oa.d_raw, oa.in_span != 0, false, true);
                    } else if (b_ok && !a_ok) {
                        emit_pile_base(rid_m, ob.wi, ob.qb, ob.bq, mB.strand, mB.mapq, ob.d_raw, ob.in_span != 0, false, true);
                    }
                    continue;
                }
                // Agreeing mates: rank strictly by evidence (MAPQ, then local BQ)
                int cmp = 0;
                if (mA.mapq != mB.mapq) cmp = (mA.mapq > mB.mapq) ? 1 : -1;
                else if (oa.bq != ob.bq) cmp = (oa.bq > ob.bq) ? 1 : -1;
                if (cmp > 0) {
                    emit_pile_base(rid_m, oa.wi, oa.qb, oa.bq, mA.strand, mA.mapq, oa.d_raw, oa.in_span != 0, false, true);
                } else if (cmp < 0) {
                    emit_pile_base(rid_m, ob.wi, ob.qb, ob.bq, mB.strand, mB.mapq, ob.d_raw, ob.in_span != 0, false, true);
                } else if (mA.strand != mB.strand) {
                    // Tied (MAPQ, BQ) on opposite strands: exact 0.5/0.5 symmetric strand split (1 total molecule!)
                    uint32_t d_avg = (static_cast<uint32_t>(oa.d_raw) + static_cast<uint32_t>(ob.d_raw)) / 2u;
                    bool sp_both = (oa.in_span != 0) || (ob.in_span != 0);
                    emit_pile_base(rid_m, oa.wi, oa.qb, oa.bq, mA.strand, mA.mapq, d_avg, sp_both, true, true);
                    emit_pile_base(rid_m, ob.wi, ob.qb, ob.bq, mB.strand, mB.mapq, d_avg, sp_both, true, false);
                } else {
                    uint32_t d_avg = (static_cast<uint32_t>(oa.d_raw) + static_cast<uint32_t>(ob.d_raw)) / 2u;
                    bool sp_both = (oa.in_span != 0) || (ob.in_span != 0);
                    emit_pile_base(rid_m, oa.wi, oa.qb, oa.bq, mA.strand, mA.mapq, d_avg, sp_both, false, true);
                }
            }
        }
    };

    // Assembly sees the original primary sequence before projected pileup
    // filters. An unaligned mate may extend a walk but never casts a vote.
    junction::Library library(cm);
    const auto normalized = use_decon ? junction::upper_reference(ref) : std::string{};
    junction::fragment::Stream stream(cm,chrom,out.structural.fragments,win_beg,normalized);
    auto known=normalized;
    std::replace(known.begin(),known.end(),'N','\0');
    junction::homolog::Survey survey;
    junction::homolog::Context context(win_beg,normalized,chrom_len);
    for(;ret>=0;ret=sam_itr_next(fp_raw,it.get(),b.get())) {
        junction::equivalent::reduce(b.get(),ref,win_beg);
        if (use_decon) library.observe(b.get(),normalized,win_beg,core_beg,core_end,stream);
        uint16_t flg = b->core.flag;
        if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
        int qlen = b->core.l_qseq;
        if (qlen <= 0 || b->core.pos < 0) continue;

        int strand = (flg & BAM_FREVERSE) ? 1 : 0;
        uint8_t mapq = b->core.qual;
        if (mapq == 0 && !cm.is_paired) continue; // Exact zero weight (1 - 10^0 = 0) across SNPs, indels, realignment, and SVs
        int64_t aln_pos = b->core.pos;
        int64_t aln_end = bam_endpos(b.get());

        // Compute read NM rate for paralog checks
        uint32_t* cig = bam_get_cigar(b.get());
        int n_cig = b->core.n_cigar;
        int r_edits = 0, r_aligned = 0;
        uint8_t* nm_ptr = bam_aux_get(b.get(), "NM");
        if (nm_ptr) {
            r_edits = static_cast<int>(bam_aux2i(nm_ptr));
            for (int k = 0; k < n_cig; ++k) {
                int op = bam_cigar_op(cig[k]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) r_aligned += bam_cigar_oplen(cig[k]);
            }
        }
        bool has_splice_skip = false;
        for (int k = 0; k < n_cig; ++k) {
            if (bam_cigar_op(cig[k]) == BAM_CREF_SKIP && bam_cigar_oplen(cig[k]) >= 20) { has_splice_skip = true; break; }
        }
        float nm_rate = (r_aligned >= 30) ? (static_cast<float>(r_edits) / r_aligned) : static_cast<float>(cm.mu_nm_rate);

        uint32_t rid = 0;
        if (cm.is_paired || ((flg & BAM_FPAIRED) != 0)) {
            const char* qn = bam_get_qname(b.get());
            auto qit = qname_to_id.find(qn);
            if (qit == qname_to_id.end()) {
                rid = static_cast<uint32_t>(reads_meta.size());
                qname_to_id.emplace(qn, rid);
                ReadMeta rm;
                rm.pos = aln_pos; rm.end = aln_end; rm.strand = static_cast<uint8_t>(strand);
                rm.mapq = mapq; rm.nm_rate = nm_rate;
                reads_meta.push_back(rm);
            } else {
                rid = qit->second;
                auto& rm = reads_meta[rid];
                if (rm.pos2 < 0) {
                    rm.pos2 = aln_pos; rm.end2 = aln_end;
                    rm.strand2 = static_cast<uint8_t>(strand); rm.mapq2 = mapq;
                    rm.nm_rate = 0.5f * (rm.nm_rate + nm_rate);
                }
            }
        } else {
            rid = static_cast<uint32_t>(reads_meta.size());
            ReadMeta rm;
            rm.pos = aln_pos; rm.end = aln_end; rm.strand = static_cast<uint8_t>(strand);
            rm.mapq = mapq; rm.nm_rate = nm_rate;
            reads_meta.push_back(rm);
        }

        if (use_decon && junction::homolog::Survey::eligible(b.get())) {
            const auto* measurement = qlen>library.k ? &library.reads.back() : nullptr;
            survey.observe(b.get(),measurement,rid,context,{core_beg,core_end},library.k,cm.total_err_rate,
                           [&](int64_t a,int64_t z){return junction::get_reference(fai_raw,chrom,a,z);});
        }
        if (use_flow) wh->depth.observe(b.get(), win_beg, ref);

        const auto first_signature=sv_sigs.size();
        // 1. Split-read SA:Z: SV extraction (malformed-tag safe)
        extract_sa_sv_signatures(b.get(), chrom, win_beg, win_end, rid, sv_sigs);

        // 2. Discordant Paired-End SV signatures & anchored unmapped-mate tracking (auto-active iff paired-end)
        if (cm.is_paired && mapq >= 20 && !has_splice_skip && cm.frac_spliced_reads < 0.05) {
            if (!(flg & BAM_FMUNMAP) && b->core.mtid == tid) {
                int64_t mpos = b->core.mpos;
                bool mrev = (flg & BAM_FMREVERSE) != 0;
                bool rev = (strand == 1);
                // Paired-end template spans both forward and reverse mates -> balanced template strand!
                uint8_t tpl_strand = static_cast<uint8_t>(strand);
                if (aln_pos < mpos && (mpos - aln_pos) <= 50000000) {
                    int64_t span = (mpos + qlen) - aln_pos;
                    if (!rev && mrev) {
                        double del_thresh = std::max(cm.ins_p995, cm.ins_mean + 2.5 * cm.ins_sd);
                        if (span > del_thresh) {
                            int64_t d_beg = aln_end;
                            int32_t dlen = static_cast<int32_t>(std::max<int64_t>(50, std::llround(span - cm.ins_mean)));
                            if (mpos > d_beg + 40 && d_beg >= win_beg && d_beg < win_end) {
                                sv_sigs.push_back({SvType::DEL, d_beg, d_beg + dlen, -dlen, rid, tpl_strand, mapq, 2, 0.5f, ""});
                            }
                        }
                    } else if (rev && !mrev) {
                        int32_t dlen = static_cast<int32_t>(mpos + qlen - aln_pos);
                        if (dlen >= 200 && dlen <= 50000000 && aln_pos >= win_beg && aln_pos < win_end) {
                            sv_sigs.push_back({SvType::DUP, aln_pos, mpos + qlen, dlen, rid, tpl_strand, mapq, 2, 0.5f, ""});
                        }
                    } else if (rev == mrev) {
                        int32_t ilen = static_cast<int32_t>(mpos - aln_pos);
                        if (ilen >= 200 && ilen <= 50000000 && aln_pos >= win_beg && aln_pos < win_end) {
                            sv_sigs.push_back({SvType::INV, aln_pos, mpos, ilen, rid, tpl_strand, mapq, 2, 0.5f, ""});
                        }
                    }
                }
            }
        }

        uint8_t* seq = bam_get_seq(b.get());
        uint8_t* qual = bam_get_qual(b.get());
        int raw_l_hclip = (n_cig > 0 && bam_cigar_op(cig[0]) == BAM_CHARD_CLIP) ? bam_cigar_oplen(cig[0]) : 0;
        int raw_r_hclip = (n_cig > 1 && bam_cigar_op(cig[n_cig - 1]) == BAM_CHARD_CLIP) ? bam_cigar_oplen(cig[n_cig - 1]) : 0;
        int raw_qlen = qlen + raw_l_hclip + raw_r_hclip;

        // Split structural gaps are joined in read order. A short gap
        // terminates a run: consecutive short gaps can never reach the
        // structural size boundary under the local realignment rule.
        struct Run {
            int64_t begin = 0, end = 0;
            int32_t length = 0;
            std::string inserted;
        } run;
        auto emit_run = [&] {
            if (std::abs(run.length) >= 50) {
                const auto st = run.length < 0 ? SvType::DEL : SvType::INS;
                const int64_t end = run.length < 0 ? run.begin - run.length : run.begin;
                sv_sigs.push_back({st, run.begin, end, run.length, rid, static_cast<uint8_t>(strand),
                                   mapq, 0, 0.5f, std::move(run.inserted)});
            }
            run.length = 0;
            run.inserted.clear();
        };
        auto gap = [&](int64_t cut, int32_t length, int qp) {
            if (std::abs(length) < 15) {
                if (run.length) emit_run();
                return;
            }
            if (run.length && ((run.length < 0) != (length < 0) || cut - run.end > 50)) emit_run();
            if (!run.length) run.begin = cut;
            run.end = length < 0 ? cut - length : cut;
            run.length += length;
            if (length > 0 && run.inserted.size() + length <= 25000) {
                for (int j = 0; j < length; ++j)
                    run.inserted.push_back(bam_base2acgtn(bam_seqi(seq, qp + j)));
            }
        };

        int smarg = std::clamp(static_cast<int>(0.07 * cm.mean_rlen), 6, 10);
        // Buffer ONLY paired-end reads whose mate may overlap this read (symmetric across R1 & R2!)
        bool may_ov_mate = (cm.is_paired && (flg & BAM_FPAIRED) && !(flg & BAM_FMUNMAP) && b->core.mtid == tid &&
                            b->core.mpos >= 0 && b->core.mpos < aln_end + 64 && b->core.mpos + qlen + 64 > aln_pos);
        PendingMate cur_ov;
        if (may_ov_mate) {
            cur_ov.strand = static_cast<uint8_t>(strand);
            cur_ov.mapq = mapq;
            cur_ov.aln_pos = aln_pos;
            cur_ov.aln_end = aln_end;
            cur_ov.bases.reserve(static_cast<size_t>(qlen));
        }
        // The library has already decoded this primary aligned sequence.
        // Its unknown bases are N; unknown reference bases have a different
        // sentinel, so only ordinary A/C/G/T pairs can match here.
        const bool ready = !may_ov_mate && use_decon && qlen>library.k && n_cig>0;
        const char* text = ready ? library.reads.back().bases.data() : nullptr;
        const auto* row = ready ? weight_row(strand,mapq).data() : nullptr;
        auto& side=strands[strand];
        const auto full=1.-e_mq_lut[mapq];
        auto add_match = [&](int64_t first,int qp,int count) {
            const auto a=size_t(first-win_beg),stop=a+size_t(count);
            const auto* qualities=qual+qp;
            for(int j=0;j<count;++j)side.ref_weight[a+j]+=row[qualities[j]][0].w;
            for(size_t j=a;j<stop;++j)if(side.ref_count[j]<SitePileup::maximum)side.ref_count[j]+=2;
            for(size_t j=a;j<stop;++j)if(total_dp[j]<SitePileup::maximum)++total_dp[j];
            for(size_t j=a;j<stop;++j){pile[j].mq_sum_ref+=mapq;++pile[j].cnt_d_ref;}
            const auto left=std::max(first,aln_pos+smarg),right=std::min(first+count,aln_end-smarg);
            if(left<right)side.observe(left-win_beg,right-win_beg,full);
            end_bins(pile.data()+a,raw_l_hclip+qp,count,raw_qlen);
        };
        int64_t rpos = aln_pos;
        int qpos = 0;
        for (int k = 0; k < n_cig; ++k) {
            int op = bam_cigar_op(cig[k]);
            int ol = bam_cigar_oplen(cig[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                int64_t seg_beg = std::max(rpos, win_beg);
                int64_t seg_end = std::min(rpos + ol, win_end);
                for (int64_t rp = seg_beg; rp < seg_end; ) {
                    int qp = qpos + static_cast<int>(rp - rpos);
                    if (qp < 0 || qp >= qlen) break;
                    size_t wi = static_cast<size_t>(rp - win_beg);
                    if (text && text[qp] == known[wi]) {
                        const int bound=static_cast<int>(std::min<int64_t>(qlen-qp,seg_end-rp));
                        int n=1;
                        while(bound-n>=8 && !std::memcmp(text+qp+n,known.data()+wi+n,8))n+=8;
                        while(n<bound && text[qp+n]==known[wi+n])++n;
                        add_match(rp,qp,n);rp+=n;
                        continue;
                    }
                    const auto pos=rp++;
                    int qb = bam_base2idx(bam_seqi(seq, qp));
                    if (qb < 0) continue;
                    int bq = qual[qp];
                    bool in_sp = (pos >= aln_pos + smarg && pos + smarg < aln_end);
                    int raw_qp = raw_l_hclip + qp;
                    int d_bp = std::max(0, std::min(raw_qp, raw_qlen - 1 - raw_qp));
                    uint32_t d_raw = static_cast<uint32_t>((raw_qlen > 1) ? std::clamp<int64_t>((20000LL * d_bp) / raw_qlen, 0, 10000) : 5000);
                    if (may_ov_mate) {
                        cur_ov.bases.push_back({static_cast<uint32_t>(wi), static_cast<uint8_t>(qb),
                                                static_cast<uint8_t>(bq), static_cast<uint8_t>(in_sp ? 1 : 0),
                                                static_cast<uint16_t>(std::min<uint32_t>(d_raw, 65535u))});
                    } else {
                        emit_pile_base(rid, wi, qb, bq, strand, mapq, d_raw, in_sp, false, true);
                    }
                }
                rpos += ol; qpos += ol;
            } else if (op == BAM_CINS) {
                int64_t anchor = rpos - 1;
                if (anchor >= win_beg && anchor < win_end && qpos + ol <= qlen) {
                    gap(rpos, ol, qpos);
                }
                qpos += ol;
            } else if (op == BAM_CDEL) {
                int64_t anchor = rpos - 1;
                if (anchor >= win_beg && anchor < win_end) {
                    gap(rpos, -ol, qpos);
                }
                rpos += ol;
            } else if (op == BAM_CSOFT_CLIP) {
                qpos += ol;
            } else if (op == BAM_CREF_SKIP) {
                rpos += ol;
            }
        }

        if (run.length) emit_run();
        // Both mates and repeated primary alignments describe one
        // template. Unpaired alignment ordinals are not molecule IDs.
        if(first_signature!=sv_sigs.size()) {
            auto id=structural_names.try_emplace(bam_get_qname(b.get()),rid).first->second;
            for(size_t h=first_signature;h<sv_sigs.size();++h)sv_sigs[h].read_id=id;
        }
        if (may_ov_mate) {
            auto oit = pending_ov_mates.find(rid);
            if (oit == pending_ov_mates.end()) {
                pending_ov_mates.emplace(rid, std::move(cur_ov));
            } else {
                flush_mate_pair(rid, oit->second, cur_ov);
                pending_ov_mates.erase(oit);
            }
        }
    }
    if (ret < -1) throw std::runtime_error("Corrupt or truncated alignment stream while processing chunk");
    if (use_decon) {
        out.structural.assembled = std::move(library).finish(normalized,win_beg,stream);
        out.structural.apertures = std::move(stream).apertures(core_beg,core_end);
    }
    // Flush any remaining unpaired-in-window overlapping mates in deterministic rid order
    if (!pending_ov_mates.empty()) {
        std::vector<uint32_t> rem_rids;
        rem_rids.reserve(pending_ov_mates.size());
        for (const auto& kv : pending_ov_mates) rem_rids.push_back(kv.first);
        std::sort(rem_rids.begin(), rem_rids.end());
        for (uint32_t r_id : rem_rids) flush_single_mate(r_id, pending_ov_mates[r_id]);
        pending_ov_mates.clear();
    }

    decltype(qname_to_id)().swap(qname_to_id);
    for (int64_t p = core_beg; p < core_end; ++p) {
        size_t wi = static_cast<size_t>(p - win_beg);
        if (wi < W && total_dp[wi] >= 3) out.covered_bases++;
    }

    // -------------------------------------------------------------------------
    // STEP 1: Candidate SNPs & Left-Normalized Small Indels (1..49 bp)
    // -------------------------------------------------------------------------
    struct CandLocus {
        int64_t pos0;
        int64_t ma_pos0 = -1;
        std::shared_ptr<const std::vector<uint32_t>> kept_rids;
        int64_t tract_beg = -1, tract_end = -1;
        bool is_indel;
        int ref_b, alt1_b, alt2_b;
        // Keep minimal biallelic alleles untouched; store separate padded MA alleles only if needed!
        std::string ref_s, alt1_s;
        std::string ma_ref_s, ma_alt1_s, ma_alt2_s;
        int indel_len = 0;
        int alt2_len = 0;
        bool is_pure_hp = false;
    bool cav_ph_hp_elig = false;
        bool alt2_pure_hp = false;
        int hp_repeat_len = 1;
        int pure_hp_len = 0;
        int str_copies = 0, str_unit = 0;
        double quick_hp_lbf = -1e9;
        int pooled_sup = 0;
        int k0, n0, k1, n1;
        int k2_0 = 0, k2_1 = 0;
        int dp;
        double e0, e1, kappa0, kappa1;
        double mq_alt = 60.0, mq_ref = 60.0;
        double log_end_bf = 0.0;
        std::vector<int> alt_d_raw;
        int ref_d_cnt_1c = -1;
        std::array<uint32_t, 8> ref_d_bin_1c = {0, 0, 0, 0, 0, 0, 0, 0};
        double log_paralog_pen = 0.0;
        bool allow_mosaic = true;
        AlleleScore pass1_sc;
        bool is_strong_het = false;
        bool realign_suppressed = false;
        bool realigned = false;
    bool is_assembled = false;
        int n_ref_realigned = -1;
        int hp_base = -1;
        bool has_hp_hist = false;
        bool is_str_dm = false;
        std::array<int, 7> hp_hist_s0 = {0, 0, 0, 0, 0, 0, 0};
        std::array<int, 7> hp_hist_s1 = {0, 0, 0, 0, 0, 0, 0};
        bool has_soft_counts = false;
        std::vector<std::pair<uint32_t, uint8_t>> alt_reads;
        std::vector<uint32_t> alt2_reads;
    };
    std::vector<CandLocus> cands;
    std::unordered_map<uint32_t, size_t> snp_pos_to_cand;

    // 1A. Candidate SNPs
    for (size_t wi = 0; wi < W; ++wi) {
        const auto& site = pile[wi];
        if (total_dp[wi] < 2 || !site.alternate) continue;
        const int rb = base2idx(ref[wi]);
        auto& sp = alleles[site.alternate-1];
        sp.cnt_s0[rb] = strands[0].ref_count[wi];
        sp.cnt_s1[rb] = strands[1].ref_count[wi];
        sp.wcnt_s0[rb] = strands[0].ref_weight[wi];
        sp.wcnt_s1[rb] = strands[1].ref_weight[wi];

        int h_n0 = static_cast<int>(sp.cnt_s0[0] + sp.cnt_s0[1] + sp.cnt_s0[2] + sp.cnt_s0[3]);
        int h_n1 = static_cast<int>(sp.cnt_s1[0] + sp.cnt_s1[1] + sp.cnt_s1[2] + sp.cnt_s1[3]);
        int dp = (h_n0 + h_n1) / 2;
        if (dp < 2) continue;

        int b1 = -1, c1 = 0, b2 = -1, c2 = 0;
        for (int bb = 0; bb < 4; ++bb) {
            if (bb == rb) continue;
            int cnt = static_cast<int>(sp.cnt_s0[bb] + sp.cnt_s1[bb]) / 2;
            if (cnt > c1) { b2 = b1; c2 = c1; b1 = bb; c1 = cnt; }
            else if (cnt > c2) { b2 = bb; c2 = cnt; }
        }
        if (b1 < 0 || c1 < 2) continue;
        double min_e = std::min(cm.e_sub_mean[0], cm.e_sub_mean[1]) / 3.0;
        if (c1 < 3 && dp >= 25) continue;
        if (static_cast<double>(c1) / dp < std::max(0.025, 2.0 * min_e) && c1 < 4) continue;

        double k0_raw = 0.5 * static_cast<double>(sp.cnt_s0[b1]);
        double k1_raw = 0.5 * static_cast<double>(sp.cnt_s1[b1]);
        double e0 = (k0_raw > 0.0) ? std::clamp(static_cast<double>(sp.sum_e_s0[b1]) / k0_raw, 1e-5, 0.25)
                                   : (cm.e_sub_mean[0] / 3.0);
        double e1 = (k1_raw > 0.0) ? std::clamp(static_cast<double>(sp.sum_e_s1[b1]) / k1_raw, 1e-5, 0.25)
                                   : (cm.e_sub_mean[1] / 3.0);
        int k0 = 0, k1 = 0, w_n0 = 0, w_n1 = 0;
        double w_tot0 = static_cast<double>(sp.wcnt_s0[0]) + sp.wcnt_s0[1] + sp.wcnt_s0[2] + sp.wcnt_s0[3];
        double w_tot1 = static_cast<double>(sp.wcnt_s1[0]) + sp.wcnt_s1[1] + sp.wcnt_s1[2] + sp.wcnt_s1[3];
        if ((sp.cnt_s0[b1] & 1u) != 0u) {
            conserve_weighted_split(sp.wcnt_s0[b1], sp.wcnt_s1[b1], k0, k1, false);
        } else {
            k0 = static_cast<int>(std::llround(sp.wcnt_s0[b1]));
            k1 = static_cast<int>(std::llround(sp.wcnt_s1[b1]));
        }
        if ((h_n0 & 1) != 0 || (sp.cnt_s0[b1] & 1u) != 0u) {
            int r0 = 0, r1 = 0;
            conserve_weighted_split(std::max(0.0, w_tot0 - static_cast<double>(sp.wcnt_s0[b1])),
                                    std::max(0.0, w_tot1 - static_cast<double>(sp.wcnt_s1[b1])), r0, r1, true);
            w_n0 = k0 + r0; w_n1 = k1 + r1;
        } else {
            w_n0 = static_cast<int>(std::llround(w_tot0));
            w_n1 = static_cast<int>(std::llround(w_tot1));
        }
        int n0 = std::max(k0, w_n0);
        int n1 = std::max(k1, w_n1);
        if (k0 + k1 < 2 || n0 + n1 < 2) continue;
        // Trust Pass-0 PAVA-calibrated per-BQ error e0/e1 (already floored at 1e-4/3 in ChannelModel::e_sub_bq)!

        double mq_alt = (sp.mq_cnt_alt > 0) ? static_cast<double>(sp.mq_sum_alt) / sp.mq_cnt_alt : 60.0;
        double mq_ref = (site.cnt_d_ref > 0) ? static_cast<double>(site.mq_sum_ref) / site.cnt_d_ref : 60.0;
        double mq_pen = 0.0;
        bool mos_mq_ok = true;

        const int site_ploidy = cm.ploidy_at(chrom, win_beg + static_cast<int64_t>(wi));
        AlleleScore sc = score_biallelic_locus(
            k0, n0, k1, n1,
            e0, cm.kappa_sub[0], e1, cm.kappa_sub[1],
            cm.log_pi_art_ratio, 0.0, mq_pen, CavityCounts{}, cm.e_hom_sub_emp, mos_mq_ok, 0.0, true,
            cm.k_het_emp, cm.k_hom_emp, 7.0, site_ploidy
        );
        if (sc.log_bf_net < 4.0) continue;

        CandLocus cl;
        cl.pos0 = win_beg + static_cast<int64_t>(wi);
        cl.is_indel = false;
        cl.ref_b = rb; cl.alt1_b = b1; cl.alt2_b = (c2 >= 2 && c2 * 5 >= dp) ? b2 : -1;
        cl.ref_s = std::string(1, idx2base(rb));
        cl.alt1_s = std::string(1, idx2base(b1));
        if (cl.alt2_b >= 0) {
            cl.ma_ref_s = cl.ref_s;
            cl.ma_alt1_s = cl.alt1_s;
            cl.ma_alt2_s = std::string(1, idx2base(cl.alt2_b));
            if ((sp.cnt_s0[cl.alt2_b] & 1u) != 0u) {
                conserve_weighted_split(0.5 * sp.cnt_s0[cl.alt2_b], 0.5 * sp.cnt_s1[cl.alt2_b], cl.k2_0, cl.k2_1, true);
            } else {
                cl.k2_0 = static_cast<int>(sp.cnt_s0[cl.alt2_b] / 2u);
                cl.k2_1 = static_cast<int>(sp.cnt_s1[cl.alt2_b] / 2u);
            }
        }
        cl.k0 = k0; cl.n0 = n0; cl.k1 = k1; cl.n1 = n1;
        cl.dp = dp;
        cl.e0 = e0; cl.e1 = e1;
        cl.kappa0 = cm.kappa_sub[0]; cl.kappa1 = cm.kappa_sub[1];
        cl.mq_alt = mq_alt; cl.mq_ref = mq_ref;
        cl.log_paralog_pen = mq_pen;
        cl.allow_mosaic = mos_mq_ok;
        cl.pass1_sc = sc;
        cl.is_strong_het = (!sc.is_mosaic && sc.best_gt == 1 && sc.log_bf_net >= 12.0 &&
                            sc.gq >= 20 && c1 * 4 >= dp && (dp - c1) * 4 >= dp);
        snp_pos_to_cand[static_cast<uint32_t>(wi)] = cands.size();
        cands.push_back(std::move(cl));
    }

    alleles.clear();
    for(auto& side:strands) {
        decltype(side.ref_weight)().swap(side.ref_weight);
        decltype(side.ref_count)().swap(side.ref_count);
    }
    std::vector<ActiveSnpEv> snp_ev(cands.size());
    for (const auto& mm : all_mismatches) {
        auto mit = snp_pos_to_cand.find(mm.rel_pos);
        if (mit == snp_pos_to_cand.end()) continue;
        size_t ci = mit->second;
        if (mm.base == static_cast<uint8_t>(cands[ci].alt1_b)) {
            snp_ev[ci].alt_d_raw.push_back(mm.d_raw);
            if (mm.read_id < reads_meta.size()) snp_ev[ci].alt_nm.push_back(reads_meta[mm.read_id].nm_rate);
            cands[ci].alt_reads.push_back({mm.read_id, mm.strand});
        } else if (cands[ci].alt2_b >= 0 && mm.base == static_cast<uint8_t>(cands[ci].alt2_b)) {
            cands[ci].alt2_reads.push_back(mm.read_id);
        }
    }
    decltype(all_mismatches)().swap(all_mismatches);
    for (size_t ci = 0; ci < cands.size(); ++ci) {
        auto& cl = cands[ci];
        if (cl.is_indel) continue;
        const auto& ev = snp_ev[ci];
        cl.alt_d_raw = ev.alt_d_raw;
        if (ev.alt_nm.size() >= 4) {
            double mean_nm = std::accumulate(ev.alt_nm.begin(), ev.alt_nm.end(), 0.0) / ev.alt_nm.size();
            double z_nm = (mean_nm - (cm.mu_nm_rate + 0.02)) / std::max(0.005, cm.sd_nm_rate);
            double mq_drop = std::max(0.0, (cl.mq_ref - cl.mq_alt) - 12.0) / 10.0;
            cl.log_paralog_pen -= std::max(0.0, z_nm - 4.0) + 1.5 * std::max(0.0, mq_drop - 1.0);
        }
    }

    // STEP 2: Leave-One-Locus-Out Cavity BP (scans BOTH Mate 1 & Mate 2 for paired-end templates!)
    // -------------------------------------------------------------------------
    CavityResult cav;
    if (use_cavity && !cands.empty() && !reads_meta.empty()) {
        std::vector<int64_t> lpos(cands.size());
        std::vector<uint8_t> is_anc(cands.size(), 0);
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            lpos[ci] = cands[ci].pos0;
            is_anc[ci] = cands[ci].is_strong_het ? 1 : 0;
        }
        std::vector<int64_t> c_beg(cands.size()), c_end(cands.size());
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            c_beg[ci] = cands[ci].pos0;
            c_end[ci] = cands[ci].pos0 + 1;
        }
        std::vector<size_t> cand_order(cands.size());
        std::iota(cand_order.begin(), cand_order.end(), 0);
        std::sort(cand_order.begin(), cand_order.end(), [&](size_t a, size_t b) { return c_beg[a] < c_beg[b]; });
        std::vector<std::vector<uint32_t>> alt_rids(cands.size());
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            alt_rids[ci].reserve(cands[ci].alt_reads.size());
            for (const auto& pr : cands[ci].alt_reads) alt_rids[ci].push_back(pr.first);
            std::sort(alt_rids[ci].begin(), alt_rids[ci].end());
            alt_rids[ci].erase(std::unique(alt_rids[ci].begin(), alt_rids[ci].end()), alt_rids[ci].end());
        }

        struct PhaseIndex {
            std::vector<size_t> loci;
            std::vector<int64_t> starts;
        } anchors, passive;
        for (size_t ci : cand_order) {
            auto& target = is_anc[ci] ? anchors : passive;
            target.loci.push_back(ci);
            target.starts.push_back(c_beg[ci]);
        }
        auto visit = [&](const PhaseIndex& index, auto relevant, auto emit) {
            if (index.loci.empty()) return;
            auto scan_mate = [&](uint32_t rid, int64_t p_beg, int64_t p_end, uint8_t st, uint8_t mq, int64_t skip_beg, int64_t skip_end) {
                if (p_beg < 0 || p_end <= p_beg || mq < 10) return;
                auto lo_it = std::lower_bound(index.starts.begin(), index.starts.end(), p_beg);
                auto hi_it = std::upper_bound(index.starts.begin(), index.starts.end(), p_end - 1);
                for (auto it_c = lo_it; it_c != hi_it; ++it_c) {
                    size_t ci = index.loci[static_cast<size_t>(it_c - index.starts.begin())];
                    // Require read to span the full symmetric repeat tract [c_beg[ci], c_end[ci])!
                    if (p_beg > c_beg[ci] || p_end < c_end[ci]) continue;
                    if (skip_beg >= 0 && skip_beg <= c_beg[ci] && skip_end >= c_end[ci]) continue;
                    const auto& cl = cands[ci];
                    if (cl.kept_rids && !std::binary_search(cl.kept_rids->begin(), cl.kept_rids->end(), rid)) continue;
                    emit(rid, static_cast<uint32_t>(ci), st);
                }
            };

            for (uint32_t rid = 0; rid < reads_meta.size(); ++rid) {
                if (!relevant(rid)) continue;
                const auto& rm = reads_meta[rid];
                if (rm.pos2 < 0) {
                    scan_mate(rid, rm.pos, rm.end, rm.strand, rm.mapq, -1, -1);
                } else {
                    int64_t len1 = rm.end - rm.pos, len2 = rm.end2 - rm.pos2;
                    bool m2_better = (rm.mapq2 > rm.mapq) || (rm.mapq2 == rm.mapq && len2 > len1);
                    bool tied_both = (rm.mapq2 == rm.mapq && len2 == len1);
                    if (m2_better) {
                        scan_mate(rid, rm.pos2, rm.end2, rm.strand2, rm.mapq2, -1, -1);
                        scan_mate(rid, rm.pos, rm.end, rm.strand, rm.mapq, rm.pos2, rm.end2);
                    } else if (!tied_both) {
                        scan_mate(rid, rm.pos, rm.end, rm.strand, rm.mapq, -1, -1);
                        scan_mate(rid, rm.pos2, rm.end2, rm.strand2, rm.mapq2, rm.pos, rm.end);
                    } else {
                        // Exact RC-symmetric tied-evidence overlapping mates: scan non-overlapping regions with each mate's
                        // strand, and the overlap (if any) once with strand = (s1==s2 ? s1 : 2) (neutral both-strand)!
                        int64_t ov_b = std::max(rm.pos, rm.pos2), ov_e = std::min(rm.end, rm.end2);
                        if (ov_b < ov_e) {
                            uint8_t ov_st = (rm.strand == rm.strand2) ? rm.strand : static_cast<uint8_t>(2);
                            scan_mate(rid, ov_b, ov_e, ov_st, rm.mapq, -1, -1);
                            scan_mate(rid, rm.pos, rm.end, rm.strand, rm.mapq, ov_b, ov_e);
                            scan_mate(rid, rm.pos2, rm.end2, rm.strand2, rm.mapq2, ov_b, ov_e);
                        } else {
                            scan_mate(rid, rm.pos, rm.end, rm.strand, rm.mapq, -1, -1);
                            scan_mate(rid, rm.pos2, rm.end2, rm.strand2, rm.mapq2, -1, -1);
                        }
                    }
                }
            }
        };
        // Each locus occurs in just one index. Its alternate IDs are
        // queried in nondecreasing read order, once across that pass.
        std::vector<size_t> cursor(cands.size());
        auto alternate = [&](uint32_t r, uint32_t b) {
            const auto& ids = alt_rids[b];
            auto& j = cursor[b];
            while (j < ids.size() && ids[j] < r) ++j;
            return j < ids.size() && ids[j] == r;
        };
        phase::Readout readout;
        {
            std::vector<PhaseObservation> obs;
            obs.reserve(anchors.loci.size() * static_cast<size_t>(std::max(10.0, cm.median_depth)));
            visit(anchors, [](uint32_t) { return true; }, [&](uint32_t rid, uint32_t ci, uint8_t st) {
                const auto& cl = cands[ci];
                bool has_alt = alternate(rid, ci);
                double e_loc = std::clamp(0.5 * (cl.e0 + cl.e1), 1e-4, 0.25);
                float llr = static_cast<float>(has_alt ? std::min(6.0, std::log((1.0 - e_loc) / e_loc))
                                                       : -std::min(6.0, std::log((1.0 - e_loc) / e_loc)));
                obs.push_back({rid, static_cast<uint32_t>(ci), llr, st, static_cast<uint8_t>(has_alt ? 1 : 0)});
            });
            cav = run_cavity_bp(static_cast<uint32_t>(reads_meta.size()), static_cast<uint32_t>(cands.size()),
                                lpos, is_anc, obs, &readout);
        }
        std::move(readout).observe(cav, [&](auto relevant, auto emit) {
            visit(passive, relevant, emit);
        }, alternate);
    }

    // -------------------------------------------------------------------------
    // STEP 3: Paired-End Homozygous SNP Markers for LinkedEnds
    // -------------------------------------------------------------------------
    if (cm.is_paired) {
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            const auto& cl = cands[ci];
            if (cl.is_indel || cl.pos0 < core_beg || cl.pos0 >= core_end) continue;
            CavityCounts cc;
            if (use_cavity && ci < cav.loci.size()) {
                const auto& lc = cav.loci[ci];
                cc.a0 = lc.a0; cc.t0 = lc.t0; cc.a1 = lc.a1; cc.t1 = lc.t1;
                cc.a0_w = lc.a0_w; cc.t0_w = lc.t0_w; cc.a1_w = lc.a1_w; cc.t1_w = lc.t1_w;
                cc.log_cav_het = lc.log_cav_het; cc.log_cav_mos = lc.log_cav_mos;
                cc.within_hap_strand_ok = lc.within_hap_strand_ok;
            }
            const int site_pl = cm.ploidy_at(chrom, cl.pos0);
            AlleleScore sc = score_biallelic_locus(
                cl.k0, cl.n0, cl.k1, cl.n1,
                cl.e0, cl.kappa0, cl.e1, cl.kappa1,
                cm.log_pi_art_ratio, 0.0, cl.log_paralog_pen,
                cc, cm.e_hom_sub_emp, cl.allow_mosaic, 0.0,
                false, cm.k_het_emp, cm.k_hom_emp, 7.0, site_pl, cl.log_end_bf
            );
            if (!cl.alt_d_raw.empty() && cl.pos0 >= win_beg && cl.pos0 < win_end) {
                size_t wi_e = static_cast<size_t>(cl.pos0 - win_beg);
                int m_ref_e = static_cast<int>(pile[wi_e].cnt_d_ref);
                if (m_ref_e >= 1) {
                    std::array<uint32_t, 8> ref_bin_e;
                    for (int b = 0; b < 8; ++b) ref_bin_e[b] = pile[wi_e].ref_d_bin[b];
                    double log_end_over_bio = read_end_zone_log_art_over_bio(
                        cl.alt_d_raw, m_ref_e, ref_bin_e,
                        0.5 * (cl.e0 + cl.e1), 0.5 * (cl.kappa0 + cl.kappa1),
                        sc.best_gt, cm.e_hom_sub_emp, 0.0, cm.k_het_emp, cm.k_hom_emp,
                        cm.end_zone_w_max
                    );
                    apply_composite_end_art(sc, log_end_over_bio, cm.log_pi_end_ratio, 7.0, site_pl);
                }
            }
            if (!sc.is_mosaic && sc.log_bf_net >= 4.5 && sc.best_gt == 2 &&
                cl.ref_s.size() == 1 && cl.alt1_s.size() == 1 && base2idx(cl.alt1_s[0]) >= 0) {
                out.structural.markers.emplace_back(cl.pos0, cl.alt1_s[0]);
            }
        }
    }

    // -------------------------------------------------------------------------
    // Split, gapped and fragment signatures. Sequence-resolved structural
    // alternatives are reconciled with assembly after joining all tiles.
    // An outward pair constrains the duplicated interval, not its exact
    // sequence. Preserve the measured extent of both alignments. Both
    // coordinates must point outwards under either choice of strand.
    if(use_decon && cm.is_paired) for(const auto& u:reads_meta) {
        if(u.pos2<0 || u.strand==u.strand2 || !u.mapq || !u.mapq2) continue;
        const auto a=u.strand?u.pos:u.pos2;
        const auto b=u.strand?u.end2:u.end;
        // A direction between *intervals* requires an order on them.
        // Overlapping mapped ends do not delimit an unobserved interval;
        // they still enter the full template likelihood like every end.
        const auto left_end=u.strand?u.end:u.end2;
        const auto right_start=u.strand?u.pos2:u.pos;
        if(left_end>right_start) continue;
        // The owner's two halos contain both alignments, even if the
        // fragment straddles a tile boundary. Each name occurs once.
        const auto middle=std::midpoint(a,b);
        if(middle>=core_beg && middle<core_end && b-a<=2*junction::halo(cm))
            out.structural.outward.emplace_back(a,b);
    }
    out.structural.registry = std::move(survey).finish(cav.read_ps_id,cav.read_p_h0);
    auto sv_calls = call_structural_variants(
        sv_sigs, ref, win_beg, chrom_len, total_dp, wh->depth, cav.read_p_h0, cav.read_ps_id, cm,
        use_flow, use_cavity, chrom_ploidy, chrom
    );
    for (auto& sc : sv_calls) {
        // An unresolved pair measures two displaced ends, not the
        // sequence between those ends. The local observation now enters
        // the paired fit through its measured extent, never as a copy of
        // the reference between two imputed median cut positions.
        if(use_decon && cm.is_paired && sc.type==SvType::DUP && sc.is_pe_only &&
           sc.svlen<=2*junction::halo(cm)) continue;
        if (sc.pos0 < core_beg || sc.pos0 >= core_end) continue;
        VcfRecord rec;
        rec.tid = tid;
        rec.chrom = chrom;
        rec.pos0 = sc.pos0;
        rec.end0 = sc.end0;
        rec.ref = sc.ref_allele;
        rec.alt = sc.alt_allele;
        rec.vclass = "SV";
        rec.svtype = svtype_str(sc.type);
        rec.svlen = sc.svlen;
        rec.dp = sc.support + sc.ref_dp;
        rec.ad_ref = sc.ref_dp;
        rec.ad_alt1 = sc.support;
        rec.s0_alt = sc.s0_sup;
        rec.s1_alt = sc.s1_sup;
        rec.af = static_cast<double>(sc.support) / std::max(1, rec.dp);
        rec.gq = sc.gq;
        rec.log_bf_net = sc.log_bf_net;
        rec.g_raw = sc.genotype;
        rec.depth_ratio = sc.depth_ratio;
        rec.is_sv = true;
        rec.ps_id = (sc.ps_id > 0) ? sc.ps_id : -1;
        if (cm.ploidy_at(chrom, sc.pos0) == 1) {
            rec.gt = "1";
            rec.ps_id = -1;
            rec.pl_str = std::to_string(sc.pl[0]) + "," + std::to_string(sc.pl[2]);
        } else {
            if (sc.gt == 2) { rec.gt = "1/1"; rec.ps_id = -1; }
            else if (sc.phase > 0 && rec.ps_id > 0) rec.gt = "1|0";
            else if (sc.phase < 0 && rec.ps_id > 0) rec.gt = "0|1";
            else { rec.gt = "0/1"; rec.ps_id = -1; }
            rec.pl_str = std::to_string(sc.pl[0]) + "," + std::to_string(sc.pl[1]) + "," + std::to_string(sc.pl[2]);
        }
        out.structural.signatures.push_back(std::move(rec));
    }

    return out;
}


struct CollectedCalls {
    ChannelModel cm;
    std::vector<VcfRecord> calls;
    std::vector<std::pair<std::string, int64_t>> contigs;
    int64_t total_cov_bases = 0;
    bool germ_gate_open = false;
    bool sv_gate_open = false;
    double elapsed_s = 0.0;
};

inline void apply_hap_ploidy_to_channel(ChannelModel& cm_out, const hap::PloidyMap& pm) {
    for (const auto& [chrom, cn] : pm.contig) {
        auto it = cm_out.contig_ploidy.find(chrom);
        if (it == cm_out.contig_ploidy.end() || it->second > 0) {
            cm_out.contig_ploidy[chrom] = cn;
        }
    }
    cm_out.diploid_stretches.clear();
    for (const auto& [chrom, ivs] : pm.diploid_stretches) {
        if (cm_out.ploidy_for(chrom) == 1 && !ivs.empty()) {
            cm_out.diploid_stretches[chrom] = ivs;
        }
    }
    if (pm.genome_haploid) {
        cm_out.median_depth_ploidy = 1;
    } else {
        cm_out.update_median_depth_ploidy();
    }
}

// Single unified channel + hap::CopyNumber calibration used across chiasm call, chiasm sv, chiasm trio, and Python calibrate_channel.
inline ChannelModel calibrate_channel_with_ploidy(
    const std::string& bam_path,
    const std::string& ref_path,
    const std::string& region = "",
    int threads = 1,
    const hap::PloidyMap* precomputed_ploidy = nullptr
) {
    ChannelModel cm = calibrate_channel(bam_path, ref_path, region, threads);
    if (precomputed_ploidy) {
        apply_hap_ploidy_to_channel(cm, *precomputed_ploidy);
    } else {
        hap::PloidyMap pm;
        infer_hap_ploidy_map(bam_path, ref_path, region, threads, pm);
        if (!pm.empty() || pm.genome_haploid) apply_hap_ploidy_to_channel(cm, pm);
    }
    return cm;
}

inline void collect_sv_calls_only(
    const CallConfig& cfg,
    ChannelModel& cm_out,
    std::vector<std::pair<std::string, int64_t>>& contigs_out,
    std::vector<VcfRecord>& sv_out,
    int64_t& cov_bases_out,
    bool& sv_gate_open_out,
    const hap::PloidyMap* unified_ploidy = nullptr
) {
    sv_out.clear();
    contigs_out.clear();
    cov_bases_out = 0;
    sv_gate_open_out = false;

    cm_out = calibrate_channel_with_ploidy(cfg.bam_path, cfg.ref_path, cfg.region, cfg.threads, unified_ploidy);
    if (cfg.verbose) cm_out.print_summary(std::cerr);

    SamFilePtr fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read alignment header: " + cfg.bam_path);
    HtsIdxPtr idx(sam_index_load(fp.get(), cfg.bam_path.c_str()));
    if (!idx) throw std::runtime_error("Missing alignment index (.bai/.crai) for: " + cfg.bam_path);
    FaidxPtr fai(fai_load(cfg.ref_path.c_str()));
    if (!fai) throw std::runtime_error("Cannot load reference FASTA index (.fai): " + cfg.ref_path);

    std::vector<junction::ChunkSpec> chunks;
    junction::ReportingRange query;
    auto add_range = [&](int tid, int64_t beg, int64_t end) {
        std::string name = hdr->target_name[tid];
        if (!faidx_has_seq(fai.get(), name.c_str())) return;
        int64_t length = std::min<int64_t>(hdr->target_len[tid], faidx_seq_len(fai.get(), name.c_str()));
        if (!cfg.region.empty()) query = {std::max<int64_t>(0, beg), std::min(length, end)};
        query.add(chunks, name, tid, length, fp.get(), idx.get(), cm_out);
    };

    if (!cfg.region.empty()) {
        int tid = -1; hts_pos_t beg = 0, end = 0;
        if (!sam_parse_region(hdr.get(), cfg.region.c_str(), &tid, &beg, &end, 0) || tid < 0) {
            throw std::runtime_error("Invalid genomic region: " + cfg.region);
        }
        add_range(tid, beg, end);
    } else {
        for (int t = 0; t < hdr->n_targets; ++t) {
            if (!faidx_has_seq(fai.get(), hdr->target_name[t])) continue;
            uint64_t mapped = 0, unmapped = 0;
            int st_rc = hts_idx_get_stat(idx.get(), t, &mapped, &unmapped);
            bool has_reads = (st_rc == 0 && mapped > 0);
            if (!has_reads) {
                HtsItrPtr pr(sam_itr_queryi(idx.get(), t, 0, hdr->target_len[t]));
                Bam1Ptr pb(bam_init1());
                has_reads = (pr && sam_itr_next(fp.get(), pr.get(), pb.get()) >= 0);
            }
            if (!has_reads) continue;
            add_range(t, 0, hdr->target_len[t]);
        }
    }

    for (int t = 0; t < hdr->n_targets; ++t) {
        if (faidx_has_seq(fai.get(), hdr->target_name[t])) {
            int64_t rlen = faidx_seq_len(fai.get(), hdr->target_name[t]);
            contigs_out.push_back({hdr->target_name[t], std::min<int64_t>(hdr->target_len[t], rlen)});
        }
    }
    auto schedule = junction::tile_schedule(chunks, fp.get(), idx.get(), cfg.threads);
    fai.reset(); idx.reset(); hdr.reset(); fp.reset();
    if (chunks.empty()) return;

    // Stream one contig at a time (matching Milestone 4 bounded-RAM contig loop)
    struct ContigRange { size_t first, last; };
    std::vector<ContigRange> ranges;
    for (size_t i = 0; i < chunks.size();) {
        size_t j = i + 1;
        while (j < chunks.size() && chunks[j].tid == chunks[i].tid) ++j;
        ranges.push_back({i, j});
        i = j;
    }
    std::stable_sort(schedule.begin(), schedule.end(), [&](size_t a, size_t b) {
        return chunks[a].tid < chunks[b].tid;
    });
    const int nt_call = std::max(1, cfg.threads);
    std::vector<WorkerHandles> handles(nt_call);
    for (const auto& range : ranges) {
        const size_t first = range.first, last = range.last;
        const size_t n = last - first;
        std::vector<junction::Shard> structural(n);
        std::vector<int64_t> chunk_cov(n, 0);
        std::exception_ptr worker_exc = nullptr;
        std::atomic<bool> worker_failed{false};

        #pragma omp parallel num_threads(nt_call)
        {
            auto& wh = handles[omp_get_thread_num()];
            try {
                if (!wh.fp) {
                    wh.fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
                    wh.idx.reset(sam_index_load(wh.fp.get(), cfg.bam_path.c_str()));
                    wh.fai.reset(fai_load(cfg.ref_path.c_str()));
                }
            } catch (...) {
                #pragma omp critical(chiasm_sv_err)
                {
                    if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
                }
            }
            #pragma omp for schedule(dynamic, 1)
            for (size_t tile = first; tile < last; ++tile) {
                const size_t ci = schedule[tile], local = ci - first;
                if (worker_failed.load(std::memory_order_relaxed)) continue;
                try {
                    ChunkResult cr = process_chunk(
                        cfg.bam_path, cfg.ref_path,
                        chunks[ci].chrom, chunks[ci].tid,
                        chunks[ci].beg, chunks[ci].end, chunks[ci].clen,
                        cm_out, cfg.paradigm, &wh, /*sv_only=*/true
                    );
                    chunk_cov[local] = cr.covered_bases;
                    structural[local] = std::move(cr.structural);
                } catch (...) {
                    #pragma omp critical(chiasm_sv_err)
                    {
                        if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
                    }
                }
            }
        }
        if (worker_exc) std::rethrow_exception(worker_exc);
        for (int64_t c : chunk_cov) cov_bases_out += c;
        auto part = junction::resolve(cfg, {chunks.begin() + first, chunks.begin() + last},
                                      std::move(structural), cm_out);
        sv_gate_open_out |= part.gate.gate_open;
        for (size_t k = 0; k < part.passed.size(); ++k) {
            for (auto& r : part.passed[k]) {
                if (query.contains(r)) sv_out.push_back(std::move(r));
            }
        }
    }
    handles.clear();
}

inline void merge_and_sort_records(std::vector<VcfRecord>& recs) {
    auto vcf_rec_less = [](const VcfRecord& a, const VcfRecord& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        if (a.alt != b.alt) return a.alt < b.alt;
        if (a.is_sv != b.is_sv) return a.is_sv > b.is_sv;
        return a.log_bf_net > b.log_bf_net;
    };
    std::stable_sort(recs.begin(), recs.end(), vcf_rec_less);
    // Collect REF intervals of PASS homozygous (1/1 or haploid 1) SVs so small-variant shadows
    // inside a doubly-replaced/deleted SV span are not double-emitted (het 0/1 SVs keep opposite small alleles).
    // (tid, anchor_pos0, interior_beg = pos0+1, interior_end = pos0+ref.size())
    std::vector<std::tuple<int, int64_t, int64_t, int64_t>> hom_sv_spans;
    for (const auto& r : recs) {
        if (r.is_sv && r.filter == "PASS" && (r.gt == "1/1" || r.gt == "1")) {
            hom_sv_spans.emplace_back(
                r.tid,
                r.pos0,
                r.pos0 + 1,
                r.pos0 + static_cast<int64_t>(std::max<size_t>(1, r.ref.size())));
        }
    }
    // Both streams are sorted by contig and anchor. An expired interior
    // can never overlap a later record. Of the remaining nonempty ones,
    // the first starts earliest, even when later records are nested.
    // A same-anchor indel also conflicts with a zero-length interior.
    size_t anchor = 0, interior = 0;
    auto in_hom_sv = [&](const VcfRecord& r) {
        if (r.is_sv) return false;
        while (anchor < hom_sv_spans.size()) {
            const auto& [tid, a, b, e] = hom_sv_spans[anchor];
            if (tid > r.tid || (tid == r.tid && a >= r.pos0)) {
                if (tid == r.tid && a == r.pos0 && r.vclass == "INDEL") return true;
                break;
            }
            ++anchor;
        }
        while (interior < hom_sv_spans.size()) {
            const auto& [tid, a, b, e] = hom_sv_spans[interior];
            if (tid > r.tid) break;
            if (tid == r.tid && e > b && e > r.pos0)
                return b < r.pos0 + static_cast<int64_t>(std::max<size_t>(1, r.ref.size()));
            ++interior;
        }
        return false;
    };
    size_t n = 0;
    for (auto& r : recs) {
        if (in_hom_sv(r)) continue;
        if (n) {
            const auto& prev = recs[n - 1];
            if (prev.tid == r.tid && prev.pos0 == r.pos0 && prev.ref == r.ref && prev.alt == r.alt) continue;
        }
        if (&r != &recs[n]) recs[n] = std::move(r);
        ++n;
    }
    recs.resize(n);
}

// The first batch arrives after every copy number and library parameter
// has been learned. The structural scan emits records grouped by contig
// in header order, including contigs missing from the small-call stream.
// Release each merged batch before asking for the next.
template <typename Emit>
inline void visit_chiasm_calls(const CallConfig& cfg, CollectedCalls& col, bool pass_only, Emit emit) {
    std::vector<VcfRecord> small, structural;
    std::vector<std::pair<std::string, int64_t>> small_contigs;
    hap::PloidyMap ploidy;
    bool started = false;
    size_t next = 0;
    auto finish = [&](int through) {
        if (!started && !cfg.small_only)
            collect_sv_calls_only(cfg, col.cm, col.contigs, structural, col.total_cov_bases,
                                  col.sv_gate_open, (ploidy.empty() && !ploidy.genome_haploid) ? nullptr : &ploidy);
        started = true;
        col.germ_gate_open |= !small.empty();
        while (next < structural.size() && structural[next].tid <= through)
            small.push_back(std::move(structural[next++]));
        if (!small.empty()) {
            merge_and_sort_records(small);
            emit(small);
            small.clear();
        }
    };
    if (!cfg.sv_only)
        collect_hap_small_variants(cfg, small, small_contigs, pass_only, &ploidy, finish);
    // Empty batch list, structural-only call, or trailing structural contigs.
    if (!started || next < structural.size()) finish(std::numeric_limits<int>::max());
    if (col.contigs.empty()) col.contigs = std::move(small_contigs);
}

inline CollectedCalls collect_chiasm_calls(const CallConfig& cfg) {
    CollectedCalls col;
    const double t0 = omp_get_wtime();
    visit_chiasm_calls(cfg, col, true, [&](std::vector<VcfRecord>& rows) {
        if (col.calls.empty()) col.calls.swap(rows);
        else col.calls.insert(col.calls.end(), std::make_move_iterator(rows.begin()), std::make_move_iterator(rows.end()));
    });
    col.elapsed_s = omp_get_wtime() - t0;
    return col;
}

inline int run_chiasm_call(const CallConfig& cfg) {
    const double t0 = omp_get_wtime();
    CollectedCalls col;
    // Preserve deferred output: a read/fit failure must not truncate a
    // previous VCF. Only serialized bytes, not alignments or call objects,
    // remain live across the chromosome boundary.
    std::vector<std::string> body;
    size_t n_emitted = 0, n_pass = 0;
    int last_emit_tid = -1;
    int64_t last_emit_pos0 = -1;
    visit_chiasm_calls(cfg, col, false, [&](const std::vector<VcfRecord>& all_recs) {
        if (all_recs.empty()) return;
        std::ostringstream ofs;
        ofs.exceptions(std::ios::badbit | std::ios::failbit);
        ofs << std::fixed << std::setprecision(2);
        for (const auto& r : all_recs) {
            if (r.tid == last_emit_tid && r.pos0 < last_emit_pos0) {
                throw std::runtime_error("Internal VCF coordinate sort violation on " + r.chrom +
                                         ": pos " + std::to_string(r.pos0 + 1) +
                                         " emitted after " + std::to_string(last_emit_pos0 + 1));
            }
            ofs << r.chrom << "\t" << (r.pos0 + 1) << "\t.\t" << r.ref << "\t" << r.alt << "\t"
                << r.qual << "\t" << r.filter << "\t"
                << "VCLASS=" << r.vclass << ";AF=" << std::setprecision(4) << r.af;
            if (r.is_multiallelic) ofs << "," << r.af2;
            ofs << std::setprecision(2)
                << ";SAF=" << r.s0_alt << "," << r.s1_alt << ";LOGBF=" << r.log_bf_net;
            if (r.is_sv) {
                ofs << ";SVTYPE=" << r.svtype << ";SVLEN=" << r.svlen << ";END=" << (r.end0 + 1);
                if (std::isfinite(r.depth_ratio)) ofs << ";DRATIO=" << r.depth_ratio;
            }
            std::string ad_str = std::to_string(r.ad_ref) + "," + std::to_string(r.ad_alt1);
            if (r.is_multiallelic) ad_str += "," + std::to_string(r.ad_alt2);
            if (r.ps_id > 0 && (r.gt.find('|') != std::string::npos)) {
                ofs << "\tGT:GQ:DP:AD:PL:PS\t" << r.gt << ":" << r.gq << ":" << r.dp << ":"
                    << ad_str << ":" << r.pl_str << ":" << r.ps_id << "\n";
            } else {
                ofs << "\tGT:GQ:DP:AD:PL\t" << r.gt << ":" << r.gq << ":" << r.dp << ":"
                    << ad_str << ":" << r.pl_str << "\n";
            }
            last_emit_tid = r.tid;
            last_emit_pos0 = r.pos0;
            ++n_emitted;
            if (r.filter == "PASS") ++n_pass;
        }

        body.push_back(std::move(ofs).str());
    });
    const bool sv_gate_open = col.sv_gate_open;
    const auto& contigs = col.contigs;
    std::ofstream ofs(cfg.out_vcf);
    if (!ofs) throw std::runtime_error("Cannot open output VCF: " + cfg.out_vcf);
    std::vector<char> vcf_wbuf(1 << 20);
    ofs.rdbuf()->pubsetbuf(vcf_wbuf.data(), static_cast<std::streamsize>(vcf_wbuf.size()));

    ofs << "##fileformat=VCFv4.3\n";
    ofs << "##source=CHIASM-v" << CHIASM_VERSION << "\n";
    ofs << "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    ofs << "##FILTER=<ID=LowQual,Description=\"Less than 90 percent likely to be a variant\">\n";
    ofs << "##FILTER=<ID=LowGQ,Description=\"A variant is likely here, but this genotype is more likely wrong than right\">\n";
    ofs << "##FILTER=<ID=Paralog,Description=\"The supporting reads more likely come from another copy of this sequence elsewhere in the genome\">\n";
    for (const auto& c : contigs) {
        ofs << "##contig=<ID=" << c.first << ",length=" << c.second << ">\n";
    }
    ofs << "##ALT=<ID=DEL,Description=\"Deletion\">\n";
    ofs << "##ALT=<ID=INS,Description=\"Insertion\">\n";
    ofs << "##ALT=<ID=INV,Description=\"Inversion\">\n";
    ofs << "##ALT=<ID=DUP,Description=\"Tandem Duplication\">\n";
    ofs << "##INFO=<ID=VCLASS,Number=1,Type=String,Description=\"Variant class (SNP,INDEL,SV,MOSAIC)\">\n";
    ofs << "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n";
    ofs << "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Difference in length between REF and ALT alleles\">\n";
    ofs << "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the structural variant\">\n";
    ofs << "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Estimated allele frequency per alternate allele\">\n";
    ofs << "##INFO=<ID=SAF,Number=2,Type=Integer,Description=\"Forward and reverse alt read support\">\n";
    ofs << "##INFO=<ID=LOGBF,Number=1,Type=Float,Description=\"Composite net log Bayes factor\">\n";
    ofs << "##INFO=<ID=DRATIO,Number=1,Type=Float,Description=\"Local flank-normalized depth ratio for SV\">\n";
    ofs << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    ofs << "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n";
    ofs << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth\">\n";
    ofs << "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles\">\n";
    ofs << "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled genotype posteriors; 0 at called GT\">\n";
    ofs << "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set identifier\">\n";
    ofs << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << cfg.sample_name << "\n";
    ofs << std::fixed << std::setprecision(2);

    for (const auto& block : body) ofs << block;
    ofs.flush();
    if (!ofs) throw std::runtime_error("Failed writing output VCF: " + cfg.out_vcf);
    ofs.close();

    double t1 = omp_get_wtime();
    if (cfg.verbose) {
        std::cerr << "[CHIASM] Done in " << (t1 - t0) << "s: emitted " << n_emitted
                  << " records (" << n_pass << " PASS; sv_gate=" << sv_gate_open << ").\n";
    }
    return 0;
}

} // namespace chiasm
