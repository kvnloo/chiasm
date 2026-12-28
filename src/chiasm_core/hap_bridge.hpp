#pragma once
// Thin adapter bridging the Bayesian active-region haplotype small-variant engine
// (namespace hap) into CHIASM's unified VcfRecord & VCF/trio pipeline.
#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <htslib/sam.h>
#include <htslib/faidx.h>

#include "hap/hapengine.hpp"

namespace chiasm {

template <typename VcfRecT>
inline void append_hap_records(const std::vector<hap::Call>& hcalls,
                               const std::vector<std::string>& tid_names,
                               std::vector<VcfRecT>& out_recs, bool pass_only) {
    out_recs.reserve(hcalls.size());
    for (const auto& c : hcalls) {
        if (c.tid < 0 || c.tid >= (int)tid_names.size() || c.alt.empty()) continue;
        // Clean genomic size partition: keep every small allele (<50 bp) from the
        // haplotype engine even when the opposite haplotype carries a >=50 bp SV
        // (which is emitted by junction::resolve).
        std::vector<size_t> keep_idx;
        for (size_t k = 0; k < c.alt.size(); ++k) {
            if (std::abs(static_cast<int>(c.alt[k].size()) - static_cast<int>(c.ref.size())) < hap::Frame::structural)
                keep_idx.push_back(k);
        }
        if (keep_idx.empty()) continue;
        std::string filt = hap::call_filter(c);
        if (pass_only && filt != "PASS") continue;

        std::string rec_ref = c.ref;
        std::vector<std::string> rec_alts;
        rec_alts.reserve(keep_idx.size());
        for (size_t k : keep_idx) rec_alts.push_back(c.alt[k]);
        const bool dropped_sv_mate = (keep_idx.size() < c.alt.size());
        if (dropped_sv_mate && rec_alts.size() == 1) {
            // Re-trim shared right suffix after removing the >=50 bp opposite allele
            while (rec_ref.size() > 1 && rec_alts[0].size() > 1 && rec_ref.back() == rec_alts[0].back()) {
                rec_ref.pop_back();
                rec_alts[0].pop_back();
            }
        }

        VcfRecT r;
        r.tid = c.tid;
        r.successor = c.successor;
        r.chrom = tid_names[c.tid];
        r.pos0 = static_cast<int64_t>(c.pos);
        r.end0 = r.pos0 + static_cast<int64_t>(rec_ref.size()) - 1;
        r.ref = rec_ref;
        r.alt.clear();
        bool all_single_base = (rec_ref.size() == 1);
        for (size_t k = 0; k < rec_alts.size(); ++k) {
            if (k > 0) r.alt.push_back(',');
            r.alt += rec_alts[k];
            if (rec_alts[k].size() != 1) all_single_base = false;
        }
        r.is_multiallelic = (rec_alts.size() > 1);
        const bool is_indel = !all_single_base;
        r.is_sv = false;
        r.is_mosaic = false;
        r.vclass = is_indel ? "INDEL" : "SNP";
        r.qual = std::clamp(c.qual, 0.0, 999.0);
        r.gq = std::clamp(static_cast<int>(c.gq), 0, 99);
        r.dp = std::max(0, c.dp);
        r.ad_ref = std::max(0, c.ft.nr);
        if (dropped_sv_mate && rec_alts.size() == 1) {
            const bool kept_second = (keep_idx[0] == 1);
            r.ad_alt1 = std::max(0, kept_second ? c.ft.na2 : c.ft.na);
            r.ad_alt2 = 0;
            r.s0_alt = std::max(0, kept_second ? c.ft.s0_alt2 : c.ft.s0_alt);
            r.s1_alt = std::max(0, kept_second ? c.ft.s1_alt2 : c.ft.s1_alt);
            r.af = std::clamp(static_cast<double>(kept_second ? c.ft.vaf2 : c.ft.vaf1), 0.0, 1.0);
            r.af2 = 0.0;
        } else if (r.is_multiallelic) {
            r.ad_alt1 = std::max(0, c.ft.na);
            r.ad_alt2 = std::max(0, c.ft.na2);
            r.s0_alt = std::max(0, c.ft.s0_alt);
            r.s1_alt = std::max(0, c.ft.s1_alt);
            r.af = std::clamp(static_cast<double>(c.ft.vaf1), 0.0, 1.0);
            r.af2 = std::clamp(static_cast<double>(c.ft.vaf2), 0.0, std::max(0.0, 1.0 - r.af));
        } else {
            r.ad_alt1 = std::max(0, c.ft.na);
            r.ad_alt2 = 0;
            r.s0_alt = std::max(0, c.ft.s0_alt);
            r.s1_alt = std::max(0, c.ft.s1_alt);
            r.af = std::clamp(static_cast<double>(c.ft.vaf1), 0.0, 1.0);
            r.af2 = 0.0;
        }
        r.dp = std::max(r.dp, r.ad_ref + r.ad_alt1 + r.ad_alt2);
        r.log_bf_net = c.qual * (hap::LN10 / 10.0);
        r.filter = std::move(filt);
        r.ps_id = -1;

        auto fmt_pl = [](const std::vector<int>& v) {
            int mn = 999;
            for (int x : v) mn = std::min(mn, x);
            std::string s;
            for (size_t k = 0; k < v.size(); ++k) {
                if (k > 0) s.push_back(',');
                s += std::to_string(std::clamp(v[k] - mn, 0, 999));
            }
            return s;
        };
        if (c.ploidy == 1) {
            r.gt = "1";
            if (c.pl.size() == 2) r.pl_str = fmt_pl(c.pl);
            else r.pl_str = std::to_string(std::clamp((int)std::lround(c.qual), 0, 999)) + ",0";
        } else if (dropped_sv_mate && rec_alts.size() == 1) {
            // Kept <50 bp allele was one of two alleles in a 1/2 call -> heterozygous 0/1
            r.gt = "0/1";
            int q_ph = std::clamp((int)std::lround(c.qual), 0, 999);
            int gq_ph = std::clamp((int)std::lround(c.gq), 0, 999);
            if (c.pl.size() == 6) {
                const bool k2 = (keep_idx[0] == 1);
                int p0 = std::min(c.pl[0], k2 ? c.pl[2] : c.pl[5]);  // ref or hom-other-SV
                int p1 = c.pl[4];                                    // 1/2 (one copy of kept small allele)
                int p2 = k2 ? c.pl[5] : c.pl[2];                     // hom kept small allele
                if (p0 == p1 && p1 == p2) {
                    r.pl_str = std::to_string(std::max(q_ph, gq_ph)) + ",0," + std::to_string(gq_ph);
                } else {
                    r.pl_str = fmt_pl({p0, p1, p2});
                }
            } else {
                r.pl_str = std::to_string(std::max(q_ph, gq_ph)) + ",0," + std::to_string(gq_ph);
            }
        } else if (!r.is_multiallelic) {
            int a = std::min(c.g0, c.g1), b = std::max(c.g0, c.g1);
            r.gt = std::to_string(a) + "/" + std::to_string(b);
            if (c.pl.size() == 3) {
                r.pl_str = fmt_pl(c.pl);
            } else {
                int q_ph = std::clamp((int)std::lround(c.qual), 0, 999);
                int gq_ph = std::clamp((int)std::lround(c.gq), 0, 999);
                int ref_pl = std::max(q_ph, gq_ph);
                r.pl_str = (a == 0 && b == 1)
                    ? (std::to_string(ref_pl) + ",0," + std::to_string(gq_ph))
                    : (std::to_string(ref_pl) + "," + std::to_string(gq_ph) + ",0");
            }
        } else {
            int a = std::min(c.g0, c.g1), b = std::max(c.g0, c.g1);
            r.gt = std::to_string(a) + "/" + std::to_string(b);
            if (c.pl.size() == 6) {
                r.pl_str = fmt_pl(c.pl);
            } else {
                int q_ph = std::clamp((int)std::lround(c.qual), 0, 999);
                int gq_ph = std::clamp((int)std::lround(c.gq), 0, 999);
                std::string gqs = std::to_string(gq_ph), rps = std::to_string(std::max(q_ph, gq_ph));
                r.pl_str = rps + "," + gqs + "," + gqs + "," + gqs + ",0," + gqs;
            }
        }
        out_recs.push_back(std::move(r));
    }
}

inline void infer_hap_ploidy_map(
    const std::string& bam_path,
    const std::string& ref_path,
    const std::string& region,
    int threads,
    hap::PloidyMap& out_ploidy
) {
    out_ploidy.clear();
    hap::Options hop;
    hop.bam = bam_path;
    hop.ref = ref_path;
    hop.region = region;
    hop.threads = std::max(1, threads);
    hop.verbose = false;
    std::vector<hap::Call> dummy;
    std::vector<std::pair<std::string, int64_t>> contigs;
    hap::collect_germline(hop, dummy, contigs, &out_ploidy, {}, /*ploidy_only=*/true);
}

template <typename VcfRecT, typename CallCfgT>
inline void collect_hap_small_variants(
    const CallCfgT& cfg,
    std::vector<VcfRecT>& out_recs,
    std::vector<std::pair<std::string, int64_t>>& out_contigs,
    bool pass_only = false,
    hap::PloidyMap* out_ploidy = nullptr,
    const std::function<void(int)>& consume = {}
) {
    out_recs.clear();
    out_contigs.clear();
    if (out_ploidy) out_ploidy->clear();

    hap::Options hop;
    hop.bam = cfg.bam_path;
    hop.more = cfg.more_bams;
    hop.ref = cfg.ref_path;
    hop.out = cfg.out_vcf;
    hop.region = cfg.region;
    hop.threads = std::max(1, cfg.threads);
    hop.verbose = cfg.verbose;

    std::vector<hap::Call> hcalls;

    hap::Files F;
    F.open(cfg.bam_path, cfg.ref_path);
    std::vector<std::string> tid_names(F.hdr->n_targets);
    for (int t = 0; t < F.hdr->n_targets; ++t) {
        tid_names[t] = F.hdr->target_name[t];
    }

    hap::collect_germline(hop, hcalls, out_contigs, out_ploidy, [&](int through) {
        append_hap_records(hcalls, tid_names, out_recs, pass_only);
        decltype(hcalls)().swap(hcalls);
        if (consume) {
            consume(through);
            out_recs.clear();
        }
    }, /*ploidy_only=*/false, /*physical=*/true);
}

}  // namespace chiasm
