#pragma once
#include "chiasm_version.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
#include "rc_canon.hpp"
#include "coalescent_prior.hpp"
#include "stats.hpp"
#include "rle_align.hpp"
#include "cavity_phase.hpp"
#include "sv_flow.hpp"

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
static inline void conserve_pair_split(int u0, int u1, int t_tied, int& s0_out, int& s1_out, bool tie_to_s1 = false) {
    int half = t_tied / 2;
    s0_out = u0 + half;
    s1_out = u1 + half;
    if ((t_tied & 1) != 0) {
        if (u0 < u1) s0_out++;
        else if (u1 < u0) s1_out++;
        else if (tie_to_s1) s1_out++;
        else s0_out++;
    }
}

struct SitePileup {
    uint32_t cnt_s0[4] = {0, 0, 0, 0};
    uint32_t cnt_s1[4] = {0, 0, 0, 0};
    float wcnt_s0[4] = {0, 0, 0, 0};
    float wcnt_s1[4] = {0, 0, 0, 0};
    uint32_t tot_dp = 0;
    float sum_e_s0[4] = {0, 0, 0, 0};
    float sum_e_s1[4] = {0, 0, 0, 0};
    uint32_t mq_sum_alt = 0, mq_cnt_alt = 0;
    uint32_t mq_sum_ref = 0, mq_cnt_ref = 0;
    uint32_t span_s0 = 0, span_s1 = 0;
    double wspan_s0 = 0.0, wspan_s1 = 0.0;
    float sum_d_ref = 0.0f;
    uint32_t cnt_d_ref = 0;
    uint16_t ref_d_bin[8] = {0, 0, 0, 0, 0, 0, 0, 0};
};

struct ActiveSnpEv {
    std::vector<int> alt_d_raw;
    std::vector<float> alt_nm;
};

struct IndelObs {
    int64_t pos0;
    int32_t len;
    std::string seq;
    uint32_t read_id;
    uint8_t strand;
    uint8_t mapq;
    uint8_t bq_loc;
    int d_raw;
    float nm_rate;
    bool in_span;
};

struct ClipObs {
    int64_t pos0;
    bool is_left;
    uint8_t strand;
    uint8_t mapq;
    uint32_t read_id;
    std::string seq;
};


struct ChunkResult {
    std::vector<VcfRecord> germ_cands;
    std::vector<VcfRecord> mos_cands;
    std::vector<VcfRecord> sv_cands;
    int64_t covered_bases = 0;
    std::array<int64_t, 7> indel_stratum_cov = {0, 0, 0, 0, 0, 0, 0};
};

static constexpr int N_INDEL_STRATA = 7;
inline uint8_t classify_indel_stratum(const std::string& ref, const std::vector<uint8_t>& hp_lens, size_t wi) {
    size_t W = ref.size();
    if (wi + 1 >= W) return 0;
    char c0 = std::toupper(static_cast<unsigned char>(ref[wi]));
    char c1 = std::toupper(static_cast<unsigned char>(ref[wi + 1]));
    if (c0 != c1 && base2idx(c1) >= 0) {
        int ph = hp_lens[wi + 1];
        if (ph >= 13) return 4;
        if (ph >= 9)  return 3;
        if (ph >= 6)  return 2;
        if (ph >= 3)  return 1;
    }
    if (wi + 6 < W && base2idx(c1) >= 0) {
        size_t p = wi + 1;
        for (size_t u = 2; u <= 6 && p + 3 * u <= W; ++u) {
            if (std::toupper(static_cast<unsigned char>(ref[p + u])) != c1) continue;
            if (std::toupper(static_cast<unsigned char>(ref[p + u - 1])) == c0) continue;
            bool all_same = true;
            for (size_t j = 1; j < u; ++j) {
                if (std::toupper(static_cast<unsigned char>(ref[p + j])) != c1) { all_same = false; break; }
            }
            if (all_same) continue;
            size_t k = p + u;
            size_t lim = std::min(W, p + 60);
            while (k < lim && std::toupper(static_cast<unsigned char>(ref[k])) ==
                              std::toupper(static_cast<unsigned char>(ref[p + ((k - p) % u)]))) ++k;
            if ((k - p) >= 6 * u) return 6;
            if ((k - p) >= 3 * u) return 5;
        }
    }
    return 0;
}

struct WorkerHandles {
    SamFilePtr fp;
    HtsIdxPtr idx;
    FaidxPtr fai;
};


// Exact mirror-symmetric local repeat/stratum evaluator over a repeat tract [tract_beg, tract_end).
// Runs the ONE forward routine on the forward slice anchored at (tract_beg - 1) and on the reversed
// slice anchored at tract_end, combining by max -> guaranteed step(mirror(x)) == mirror(step(x))!
inline void symmetric_tract_context(
    const std::string& ref, int64_t win_beg, int64_t tract_beg, int64_t tract_end,
    const std::vector<uint8_t>& hp_lens,
    int& out_hpl, int& out_str_cp, int& out_str_u, uint8_t& out_stratum
) {
    size_t W = ref.size();
    int64_t a_l = std::clamp<int64_t>(tract_beg - 1 - win_beg, 0, static_cast<int64_t>(W) - 1);
    int64_t a_r = std::clamp<int64_t>(tract_end - win_beg, 0, static_cast<int64_t>(W) - 1);

    // Forward pass anchored at a_l (looking right across the tract)
    int hpl_f = std::max<int>(hp_lens[a_l], local_tandem_repeat_len(ref, static_cast<size_t>(a_l)));
    int su_f = 0;
    int sc_f = str_repeat_copies(ref, static_cast<size_t>(a_l), &su_f);
    uint8_t st_f = classify_indel_stratum(ref, hp_lens, static_cast<size_t>(a_l));

    // Exact mirrored pass: reverse a local 96-bp slice ending at a_r (so index 0 in rev_s is ref[a_r]!)
    int64_t rev_lo = std::max<int64_t>(0, a_r - 95);
    size_t rlen = static_cast<size_t>(a_r - rev_lo + 1);
    std::string rev_s(rlen, 'N');
    for (size_t q = 0; q < rlen; ++q) {
        char c = std::toupper(static_cast<unsigned char>(ref[a_r - static_cast<int64_t>(q)]));
        rev_s[q] = (c == 'A') ? 'T' : (c == 'T') ? 'A' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : 'N';
    }
    auto hp_rev = compute_hp_lengths(rev_s);
    int hpl_r = std::max<int>(hp_rev[0], local_tandem_repeat_len(rev_s, 0));
    int su_r = 0;
    int sc_r = str_repeat_copies(rev_s, 0, &su_r);
    uint8_t st_r = classify_indel_stratum(rev_s, hp_rev, 0);

    out_hpl = std::max(hpl_f, hpl_r);
    if (sc_r > sc_f || (sc_r == sc_f && su_r < su_f)) { out_str_cp = sc_r; out_str_u = su_r; }
    else                                              { out_str_cp = sc_f; out_str_u = su_f; }
    // Symmetric stratum rank: prefer pure HP (1..4) over STR (5..6) only by exact symmetric max of rank
    auto srank = [](uint8_t s) -> int {
        if (s == 0) return 0;
        if (s <= 4) return s;       // hp3-5..hp13+ -> 1..4
        return 10 + (s - 5);        // str3-5..str6+ -> 10..11
    };
    out_stratum = (srank(st_r) > srank(st_f)) ? st_r : st_f;
}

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
    WorkerHandles* shared_wh = nullptr
) {
    ChunkResult out;
    bool use_cavity = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::CAVITY);
    bool use_flow   = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::FLOW);
    bool use_decon  = (paradigm == Paradigm::UNIFIED || paradigm == Paradigm::CAVITY);

    int64_t pad = std::min<int64_t>(25000, std::max<int64_t>(2000, static_cast<int64_t>(cm.p99_rlen)));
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

    int fetched_len = 0;
    char* rseq_raw = faidx_fetch_seq(fai_raw, chrom.c_str(), win_beg, win_end - 1, &fetched_len);
    if (!rseq_raw || fetched_len <= 1) { free(rseq_raw); return out; }
    std::string ref(rseq_raw, fetched_len);
    free(rseq_raw);
    size_t W = ref.size();
    win_end = win_beg + static_cast<int64_t>(W);

    std::vector<SitePileup> pile(W);
    std::vector<uint32_t> total_dp(W, 0);
    int bsz = cm.depth_bin_size;
    std::vector<int> bin_starts((W + bsz - 1) / bsz, 0);

    std::vector<IndelObs> small_indels;
    std::vector<std::pair<int64_t, int64_t>> raw_indel_evs;
    std::vector<SvSignature> sv_sigs;
    std::vector<ClipObs> clip_obs;

    static constexpr uint8_t STEP1C_MIN_MAPQ = 10;
    auto read_clip_span = [](const bam1_t* rec, int64_t aln_b, int64_t aln_e, int64_t& p_beg, int64_t& p_end) {
        const uint32_t* rc = bam_get_cigar(rec);
        int rn = rec->core.n_cigar;
        int cb = (rn > 1 && bam_cigar_op(rc[0]) == BAM_CHARD_CLIP) ? 1 : 0;
        int lsc = (rn > cb && bam_cigar_op(rc[cb]) == BAM_CSOFT_CLIP) ? bam_cigar_oplen(rc[cb]) : 0;
        int ce = (rn > 1 && bam_cigar_op(rc[rn - 1]) == BAM_CHARD_CLIP) ? (rn - 2) : (rn - 1);
        int rsc = (ce > cb && bam_cigar_op(rc[ce]) == BAM_CSOFT_CLIP) ? bam_cigar_oplen(rc[ce]) : 0;
        p_beg = aln_b - lsc;
        p_end = aln_e + rsc;
    };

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
    std::unordered_map<uint64_t, uint32_t> unpaired_key_to_id;
    auto make_unpaired_key = [](const bam1_t* br) -> uint64_t {
        uint64_t h = 14695981039346656037ULL;
        auto mix = [&](uint64_t v) { h ^= v; h *= 1099511628211ULL; };
        mix(static_cast<uint64_t>(br->core.pos));
        mix(static_cast<uint64_t>(br->core.flag & (BAM_FREVERSE | BAM_FREAD1 | BAM_FREAD2)));
        mix(static_cast<uint64_t>(br->core.l_qseq));
        mix(static_cast<uint64_t>(br->core.qual));
        const char* qn = bam_get_qname(br);
        for (const unsigned char* p = reinterpret_cast<const unsigned char*>(qn); *p; ++p) mix(*p);
        const uint8_t* sq = bam_get_seq(br);
        int nb = (br->core.l_qseq + 1) / 2;
        int step = std::max(1, nb / 32);
        for (int i = 0; i < nb; i += step) mix(sq[i]);
        return h;
    };

    struct ReadMismatch {
        uint32_t read_id;
        uint32_t rel_pos;
        uint8_t base, bq, strand, mapq;
        uint32_t d_raw;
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
        std::vector<IndelObs> indels;
    };
    std::unordered_map<uint32_t, PendingMate> pending_ov_mates;
    // cnt_s0/cnt_s1 store half-molecule units (2 per untied molecule, 1+1 per tied opposite-strand FR molecule)
    // so total molecule count (cnt_s0 + cnt_s1) / 2 is EXACT with zero extra bytes in SitePileup!
    double e_mq_lut[256];
    for (int mq_i = 0; mq_i < 256; ++mq_i) e_mq_lut[mq_i] = std::pow(10.0, -0.1 * static_cast<double>(mq_i));
    auto emit_pile_base = [&](uint32_t rid_e, size_t wi, int qb, int bq, int st_e, uint8_t mq_e,
                              uint32_t d_raw_e, bool in_span_e, bool is_half, bool record_mm_and_dp) {
        auto& sp = pile[wi];
        double scale = is_half ? 0.5 : 1.0;
        uint32_t h_inc = is_half ? 1u : 2u;
        if (record_mm_and_dp) {
            if (sp.tot_dp < 2000000000u) { sp.tot_dp++; total_dp[wi]++; }
        }
        double e_bq_raw = cm.sub_alt_err(st_e, bq);
        double e_mq = e_mq_lut[mq_e];
        if (in_span_e) {
            double w_mq = scale * (1.0 - e_mq);
            if (st_e == 0) { if (sp.span_s0 < 2000000000u) sp.span_s0 += h_inc; sp.wspan_s0 += w_mq; }
            else           { if (sp.span_s1 < 2000000000u) sp.span_s1 += h_inc; sp.wspan_s1 += w_mq; }
        }
        double e_site = std::clamp(e_bq_raw + (1.0 - e_bq_raw) * (e_mq / 3.0), 1e-5, 0.25);
        double e_tot_base = std::clamp(3.0 * e_bq_raw, 0.0, 0.75);
        float w_obs = static_cast<float>(scale * std::max(0.0, 1.0 - (4.0 / 3.0) * e_tot_base) * (1.0 - e_mq));
        float e_w = static_cast<float>(scale * e_site);
        if (st_e == 0) {
            if (sp.cnt_s0[qb] < 2000000000u) sp.cnt_s0[qb] += h_inc;
            sp.wcnt_s0[qb] += w_obs;
            sp.sum_e_s0[qb] += e_w;
        } else {
            if (sp.cnt_s1[qb] < 2000000000u) sp.cnt_s1[qb] += h_inc;
            sp.wcnt_s1[qb] += w_obs;
            sp.sum_e_s1[qb] += e_w;
        }
        if (record_mm_and_dp) {
            int rb = base2idx(ref[wi]);
            if (rb >= 0) {
                if (qb == rb) {
                    sp.mq_sum_ref += mq_e; sp.mq_cnt_ref++;
                    sp.sum_d_ref += static_cast<float>(d_raw_e);
                    sp.cnt_d_ref++;
                    if (d_raw_e < 5000) {
                        int rb8 = std::clamp<int>(static_cast<int>(d_raw_e) / 625, 0, 7);
                        if (sp.ref_d_bin[rb8] < 65000) sp.ref_d_bin[rb8]++;
                    }
                } else {
                    sp.mq_sum_alt += mq_e; sp.mq_cnt_alt++;
                    all_mismatches.push_back({rid_e, static_cast<uint32_t>(wi),
                                              static_cast<uint8_t>(qb), static_cast<uint8_t>(bq),
                                              static_cast<uint8_t>(st_e), mq_e, d_raw_e});
                }
            }
        }
    };
    auto flush_single_mate = [&](uint32_t rid_m, PendingMate& pm) {
        for (const auto& ob : pm.bases) {
            emit_pile_base(rid_m, ob.wi, ob.qb, ob.bq, pm.strand, pm.mapq, ob.d_raw, ob.in_span != 0, false, true);
        }
        for (auto& io : pm.indels) small_indels.push_back(std::move(io));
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
        // Symmetric STEP 1B indel-vs-REF conflict check: if Mate A carries an indel and placed Mate B
        // spans [gpos - 4, gpos + |glen| + 4] without any nearby indel (REF), omit the conflicting observation!
        auto emit_nonconflicting_indels = [&](std::vector<IndelObs>& src_inds, const PendingMate& other) {
            for (auto& io : src_inds) {
                int64_t g_end = io.pos0 + (io.len < 0 ? -io.len : 1);
                bool other_spans = (other.mapq >= STEP1C_MIN_MAPQ && other.aln_pos <= io.pos0 - 4 && other.aln_end >= g_end + 4);
                if (other_spans) {
                    bool other_has_gap = false;
                    for (const auto& oio : other.indels) {
                        if (std::abs(oio.pos0 - io.pos0) <= 12) { other_has_gap = true; break; }
                    }
                    if (!other_has_gap) continue; // Conflicting (INDEL vs REF) molecule — omit symmetrically!
                }
                small_indels.push_back(std::move(io));
            }
        };
        emit_nonconflicting_indels(mA.indels, mB);
        emit_nonconflicting_indels(mB.indels, mA);
    };

    HtsItrPtr it(sam_itr_queryi(idx_raw, tid, win_beg, win_end));
    Bam1Ptr b(bam_init1());
    int ret = 0;
    while (it && (ret = sam_itr_next(fp_raw, it.get(), b.get())) >= 0) {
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
            unpaired_key_to_id.emplace(make_unpaired_key(b.get()), rid);
            ReadMeta rm;
            rm.pos = aln_pos; rm.end = aln_end; rm.strand = static_cast<uint8_t>(strand);
            rm.mapq = mapq; rm.nm_rate = nm_rate;
            reads_meta.push_back(rm);
        }

        if (aln_pos >= win_beg && aln_pos < win_end && mapq >= 10) {
            bin_starts[(aln_pos - win_beg) / bsz]++;
        }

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

        struct RawGap { int64_t pos; int32_t len; std::string seq; int d_raw; bool in_span; uint8_t bq_loc; };
        std::vector<RawGap> read_gaps;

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
        int64_t rpos = aln_pos;
        int qpos = 0;
        for (int k = 0; k < n_cig; ++k) {
            int op = bam_cigar_op(cig[k]);
            int ol = bam_cigar_oplen(cig[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                int64_t seg_beg = std::max(rpos, win_beg);
                int64_t seg_end = std::min(rpos + ol, win_end);
                for (int64_t rp = seg_beg; rp < seg_end; ++rp) {
                    int qp = qpos + static_cast<int>(rp - rpos);
                    if (qp < 0 || qp >= qlen) break;
                    size_t wi = static_cast<size_t>(rp - win_beg);
                    int qb = bam_base2idx(bam_seqi(seq, qp));
                    if (qb < 0) continue;
                    int bq = qual[qp];
                    bool in_sp = (rp >= aln_pos + smarg && rp + smarg < aln_end);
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
                    int raw_qp = raw_l_hclip + qpos;
                    int d_bp = std::max(0, std::min(raw_qp, raw_qlen - 1 - raw_qp));
                    int d_raw = static_cast<int>((raw_qlen > 1) ? std::clamp<int64_t>((20000LL * d_bp) / raw_qlen, 0, 10000) : 5000);
                    std::string iseq;
                    if (ol <= 25000) {
                        iseq.reserve(ol);
                        for (int j = 0; j < ol; ++j) iseq.push_back(bam_base2acgtn(bam_seqi(seq, qpos + j)));
                    }
                    bool insp = (anchor >= aln_pos + smarg && anchor + smarg < aln_end);
                    uint8_t bq_i = 20;
                    {
                        int bq_sum = 0, bq_n = 0;
                        int q_lo = std::max(0, qpos - 1), q_hi = std::min(qlen, qpos + ol + 1);
                        for (int jq = q_lo; jq < q_hi; ++jq) if (qual[jq] != 255) { bq_sum += qual[jq]; ++bq_n; }
                        if (bq_n > 0) bq_i = static_cast<uint8_t>(std::clamp(bq_sum / bq_n, 0, 93));
                    }
                    if (ol < 50 && rpos >= win_beg && rpos < win_end) raw_indel_evs.push_back({rpos, rpos});
                    read_gaps.push_back({anchor, ol, std::move(iseq), d_raw, insp, bq_i});
                }
                qpos += ol;
            } else if (op == BAM_CDEL) {
                int64_t anchor = rpos - 1;
                if (anchor >= win_beg && anchor < win_end) {
                    int raw_qp = raw_l_hclip + qpos;
                    int d_bp = std::max(0, std::min(raw_qp, raw_qlen - 1 - raw_qp));
                    int d_raw = static_cast<int>((raw_qlen > 1) ? std::clamp<int64_t>((20000LL * d_bp) / raw_qlen, 0, 10000) : 5000);
                    bool insp = (anchor >= aln_pos + smarg && anchor + smarg < aln_end);
                    uint8_t bq_d = 20;
                    {
                        int bq_sum = 0, bq_n = 0;
                        int q_lo = std::max(0, qpos - 1), q_hi = std::min(qlen, qpos + 1);
                        for (int jq = q_lo; jq < q_hi; ++jq) if (qual[jq] != 255) { bq_sum += qual[jq]; ++bq_n; }
                        if (bq_n > 0) bq_d = static_cast<uint8_t>(std::clamp(bq_sum / bq_n, 0, 93));
                    }
                    if (ol < 50 && rpos >= win_beg && rpos + ol <= win_end) raw_indel_evs.push_back({rpos, rpos + ol});
                    read_gaps.push_back({anchor, -ol, "", d_raw, insp, bq_d});
                }
                rpos += ol;
            } else if (op == BAM_CSOFT_CLIP) {
                if (use_decon && ol >= 12 && mapq >= 15 && qpos + ol <= qlen) {
                    int64_t cpos = (k == 0) ? rpos : (rpos - 1);
                    if (cpos >= win_beg && cpos < win_end) {
                        std::string cseq;
                        cseq.reserve(ol);
                        for (int j = 0; j < ol; ++j) cseq.push_back(bam_base2acgtn(bam_seqi(seq, qpos + j)));
                        clip_obs.push_back({cpos, (k == 0), static_cast<uint8_t>(strand), mapq, rid, std::move(cseq)});
                    }
                }
                qpos += ol;
            } else if (op == BAM_CREF_SKIP) {
                rpos += ol;
            }
        }

        // Multi-gap merge: SV repeat-fragmented gaps (>=15bp within <=50bp); noisy split indels (<=3bp)
        // Strict seamless partition at 50 bp: 1..49 bp -> INDEL, >= 50 bp -> SV (zero 42-49 bp dead zone!)
        for (size_t gi = 0; gi < read_gaps.size(); ) {
            int64_t gpos = read_gaps[gi].pos;
            int32_t glen = read_gaps[gi].len;
            std::string gseq = read_gaps[gi].seq;
            int gd_raw = read_gaps[gi].d_raw;
            bool ginsp = read_gaps[gi].in_span;
            size_t gj = gi + 1;
            if (std::abs(glen) >= 15) {
                int64_t last_end = gpos + (glen < 0 ? -glen : 0);
                while (gj < read_gaps.size()) {
                    const auto& nxt = read_gaps[gj];
                    bool same_sign = ((glen > 0) == (nxt.len > 0));
                    if (same_sign && std::abs(nxt.len) >= 15 && (nxt.pos - last_end) <= 50) {
                        glen += nxt.len;
                        if (glen > 0 && gseq.size() + nxt.seq.size() <= 25000) gseq += nxt.seq;
                        last_end = nxt.pos + (nxt.len < 0 ? -nxt.len : 0);
                        ++gj;
                    } else break;
                }
            } else {
                int64_t last_end = gpos + (glen < 0 ? -glen : 0);
                while (gj < read_gaps.size()) {
                    const auto& nxt = read_gaps[gj];
                    bool same_sign = ((glen > 0) == (nxt.len > 0));
                    if (same_sign && std::abs(nxt.len) < 15 && (nxt.pos - last_end) <= 3 && std::abs(glen + nxt.len) < 50) {
                        glen += nxt.len;
                        if (glen > 0 && gseq.size() + nxt.seq.size() <= 500) gseq += nxt.seq;
                        last_end = nxt.pos + (nxt.len < 0 ? -nxt.len : 0);
                        ++gj;
                    } else break;
                }
            }
            if (std::abs(glen) >= 50) {
                SvType st = (glen < 0) ? SvType::DEL : SvType::INS;
                int64_t gend = (glen < 0) ? (gpos - glen) : gpos;
                sv_sigs.push_back({st, gpos, gend, glen, rid, static_cast<uint8_t>(strand), mapq, 0, 0.5f, std::move(gseq)});
            } else if (std::abs(glen) >= 1) {
                IndelObs io_new{gpos, glen, std::move(gseq), rid, static_cast<uint8_t>(strand), mapq, read_gaps[gi].bq_loc, gd_raw, nm_rate, ginsp};
                if (may_ov_mate) cur_ov.indels.push_back(std::move(io_new));
                else small_indels.push_back(std::move(io_new));
            }
            gi = gj;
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
    // Flush any remaining unpaired-in-window overlapping mates in deterministic rid order
    if (!pending_ov_mates.empty()) {
        std::vector<uint32_t> rem_rids;
        rem_rids.reserve(pending_ov_mates.size());
        for (const auto& kv : pending_ov_mates) rem_rids.push_back(kv.first);
        std::sort(rem_rids.begin(), rem_rids.end());
        for (uint32_t r_id : rem_rids) flush_single_mate(r_id, pending_ov_mates[r_id]);
        pending_ov_mates.clear();
    }

    auto hp_lens = compute_hp_lengths(ref);
    for (int64_t p = core_beg; p < core_end; ++p) {
        size_t wi = static_cast<size_t>(p - win_beg);
        if (wi < W && pile[wi].tot_dp >= 3) {
            out.covered_bases++;
            out.indel_stratum_cov[classify_indel_stratum(ref, hp_lens, wi)]++;
        }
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
        SoftReadCounts soft_s0, soft_s1;
        std::vector<HpReadObs> hp_obs;
        std::vector<std::pair<uint32_t, uint8_t>> alt_reads;
        std::vector<uint32_t> alt2_reads;
    };
    std::vector<CandLocus> cands;
    std::unordered_map<uint32_t, size_t> snp_pos_to_cand;

    // 1A. Candidate SNPs
    for (size_t wi = 0; wi < W; ++wi) {
        const auto& sp = pile[wi];
        if (sp.tot_dp < 2) continue;
        int rb = base2idx(ref[wi]);
        if (rb < 0) continue;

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
        double mq_ref = (sp.mq_cnt_ref > 0) ? static_cast<double>(sp.mq_sum_ref) / sp.mq_cnt_ref : 60.0;
        double mq_pen = 0.0;
        bool mos_mq_ok = true;

        AlleleScore sc = score_biallelic_locus(
            k0, n0, k1, n1,
            e0, cm.kappa_sub[0], e1, cm.kappa_sub[1],
            cm.log_pi_art_ratio, 0.0, mq_pen, CavityCounts{}, cm.e_hom_sub_emp, mos_mq_ok, 0.0, true,
            cm.k_het_emp, cm.k_hom_emp, 7.0, chrom_ploidy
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

    // Pre-STEP-1C SNP-only cavity phasing (strong het SNPs from STEP 1A, ~10 ms, zero extra RAM):
    // lets borderline pure-HP loci test signed H0-vs-H1 length separation directly (H0 and H1 act as matched
    // internal controls -> zero ONT R9 slowdown!).
    std::vector<float> pre_p_h0;
    struct PhSpan { int64_t beg; int64_t end; uint8_t hap; };
    std::vector<PhSpan> ph_spans;
    const int64_t outer_win_beg = win_beg;
    if (use_cavity && !cands.empty() && !reads_meta.empty()) {
        std::vector<size_t> strong_snps;
        strong_snps.reserve(cands.size());
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            if (!cands[ci].is_indel && cands[ci].is_strong_het) strong_snps.push_back(ci);
        }
        if (strong_snps.size() >= 2) {
            std::sort(strong_snps.begin(), strong_snps.end(), [&](size_t a, size_t b) { return cands[a].pos0 < cands[b].pos0; });
            std::vector<int64_t> slpos(strong_snps.size());
            std::vector<uint8_t> sis_anc(strong_snps.size(), 1);
            std::vector<std::vector<uint32_t>> salt_rids(strong_snps.size());
            for (size_t si = 0; si < strong_snps.size(); ++si) {
                const auto& sc = cands[strong_snps[si]];
                slpos[si] = sc.pos0;
                salt_rids[si].reserve(sc.alt_reads.size());
                for (const auto& pr : sc.alt_reads) salt_rids[si].push_back(pr.first);
                std::sort(salt_rids[si].begin(), salt_rids[si].end());
                salt_rids[si].erase(std::unique(salt_rids[si].begin(), salt_rids[si].end()), salt_rids[si].end());
            }
            std::vector<PhaseObservation> pre_obs;
            pre_obs.reserve(strong_snps.size() * static_cast<size_t>(std::max(10.0, cm.median_depth)));
            auto pre_scan = [&](uint32_t rid, int64_t pb, int64_t pe, uint8_t st, uint8_t mq) {
                if (pb < 0 || pe <= pb || mq < 10) return;
                auto lo_it = std::lower_bound(slpos.begin(), slpos.end(), pb);
                auto hi_it = std::upper_bound(slpos.begin(), slpos.end(), pe - 1);
                for (auto it = lo_it; it != hi_it; ++it) {
                    size_t si = static_cast<size_t>(it - slpos.begin());
                    const auto& cl = cands[strong_snps[si]];
                    bool ha = std::binary_search(salt_rids[si].begin(), salt_rids[si].end(), rid);
                    double el = std::clamp(0.5 * (cl.e0 + cl.e1), 1e-4, 0.25);
                    float llr = static_cast<float>(ha ? std::min(6.0, std::log((1.0 - el) / el))
                                                      : -std::min(6.0, std::log((1.0 - el) / el)));
                    pre_obs.push_back({rid, static_cast<uint32_t>(si), llr, st, static_cast<uint8_t>(ha ? 1 : 0)});
                }
            };
            for (uint32_t rid = 0; rid < reads_meta.size(); ++rid) {
                const auto& rm = reads_meta[rid];
                pre_scan(rid, rm.pos, rm.end, rm.strand, rm.mapq);
            }
            auto pre_cav = run_cavity_bp(static_cast<uint32_t>(reads_meta.size()),
                                         static_cast<uint32_t>(strong_snps.size()),
                                         slpos, sis_anc, pre_obs);
            pre_p_h0 = std::move(pre_cav.read_p_h0);
            ph_spans.reserve(reads_meta.size());
            for (uint32_t rid = 0; rid < reads_meta.size(); ++rid) {
                if (rid < pre_p_h0.size() && reads_meta[rid].mapq >= 10) {
                    float pr = pre_p_h0[rid];
                    if (pr >= 0.85f)      ph_spans.push_back({reads_meta[rid].pos, reads_meta[rid].end, 0});
                    else if (pr <= 0.15f) ph_spans.push_back({reads_meta[rid].pos, reads_meta[rid].end, 1});
                }
            }
            std::sort(ph_spans.begin(), ph_spans.end(), [](const PhSpan& a, const PhSpan& b) { return a.beg < b.beg; });
        }
    }
    // Z_2 Canonical-Orientation Local Active-Component Indel & Realignment Executor:
    // Every connected local indel/clip component [cb, ce) runs the ONE routine below in its unique
    // lexicographical canonical orientation min(comp_ref, rc(comp_ref)), then maps emitted indels and
    // SNP-near-indel suppression flags cleanly back to forward coordinates. Guarantees exact
    // call(mirror(x)) == mirror(call(x)) while preserving local scatter-gather invariance!
    auto run_indel_realign_block = [&](
        const std::string& ref, int64_t win_beg, int64_t win_end, size_t W,
        int64_t core_beg, int64_t core_end,
        const ChannelModel& cm,
        const std::vector<uint8_t>& hp_lens,
        const std::vector<SitePileup>& chunk_pile,
        const std::vector<uint32_t>& chunk_dp,
        size_t comp_src_off, bool comp_flip, double comp_thin_f,
        const std::vector<IndelObs>& small_indels,
        const std::vector<ClipObs>& clip_obs,
        const std::vector<const bam1_t*>& reads_b,
        const std::unordered_map<const bam1_t*, uint32_t>& ptr_to_rid,
        std::vector<CandLocus>& cands
    ) {
        const size_t max_sat_dp = static_cast<size_t>(std::llround(8.0 * std::max(75.0, cm.median_depth)));
    // 1B. Candidate Small Indels (1..49 bp) — flat sorted-vector aggregation (zero nested hash tables!)
    struct NormIndel {
        int64_t pos0;
        int32_t len;
        uint32_t read_id;
        uint8_t strand;
        uint8_t mapq;
        uint8_t bq_loc;
        uint8_t flags; // bit0=in_span, bit1=split_strands
        int d_raw;
        std::string ref_s;
        std::string alt_s;
    };
    std::vector<NormIndel> norm_indels;
    norm_indels.reserve(small_indels.size());
    for (const auto& io : small_indels) {
        if (io.pos0 < win_beg || io.pos0 >= win_end - 2) continue;
        int64_t p0 = io.pos0;
        std::string ra, aa;
        char anc = std::toupper(static_cast<unsigned char>(ref[p0 - win_beg]));
        if (base2idx(anc) < 0) continue;
        if (io.len < 0) {
            int dl = -io.len;
            if (p0 - win_beg + 1 + dl > static_cast<int64_t>(W)) continue;
            ra = ref.substr(p0 - win_beg, dl + 1);
            for (char& c : ra) {
                c = std::toupper(static_cast<unsigned char>(c));
                if (base2idx(c) < 0) c = 'N';
            }
            aa = std::string(1, anc);
        } else {
            ra = std::string(1, anc);
            aa = std::string(1, anc) + io.seq;
        }
        left_normalize_allele(ref, win_beg, p0, ra, aa);
        int32_t nlen = static_cast<int32_t>(aa.size()) - static_cast<int32_t>(ra.size());
        if (nlen == 0 || std::abs(nlen) >= 50) continue;
        norm_indels.push_back({p0, nlen, io.read_id, io.strand, io.mapq, io.bq_loc, static_cast<uint8_t>(io.in_span ? 1 : 0), io.d_raw, std::move(ra), std::move(aa)});
    }
    // Deduplicate same-fragment overlapping mates symmetrically by evidence (MAPQ, then local BQ, then span;
    // zero R1/R2 or strand preference). Disagreeing placed mates of the same molecule are treated as a conflicting
    // observation and omitted with no fixed mate order.
    std::sort(norm_indels.begin(), norm_indels.end(), [](const NormIndel& a, const NormIndel& b) {
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.read_id != b.read_id) return a.read_id < b.read_id;
        if (a.mapq != b.mapq) return a.mapq > b.mapq;
        if (a.bq_loc != b.bq_loc) return a.bq_loc > b.bq_loc;
        if ((a.flags & 1) != (b.flags & 1)) return (a.flags & 1) > (b.flags & 1);
        if (a.len != b.len) return a.len < b.len;
        return a.alt_s < b.alt_s;
    });
    {
        size_t out_n = 0;
        size_t i = 0;
        while (i < norm_indels.size()) {
            size_t j = i + 1;
            while (j < norm_indels.size() && norm_indels[j].pos0 == norm_indels[i].pos0 &&
                   norm_indels[j].read_id == norm_indels[i].read_id) ++j;
            if (j == i + 1) {
                if (out_n != i) norm_indels[out_n] = std::move(norm_indels[i]);
                ++out_n;
            } else {
                bool conflict = false;
                int32_t ref_len = norm_indels[i].len;
                const std::string& ref_alt = norm_indels[i].alt_s;
                if (cm.is_paired) {
                    for (size_t k = i + 1; k < j; ++k) {
                        if (norm_indels[k].mapq >= STEP1C_MIN_MAPQ &&
                            (norm_indels[k].len != ref_len || norm_indels[k].alt_s != ref_alt)) {
                            conflict = true;
                            break;
                        }
                    }
                }
                if (!conflict) {
                    for (size_t k = i + 1; k < j; ++k) {
                        if (norm_indels[k].mapq == norm_indels[i].mapq &&
                            norm_indels[k].bq_loc == norm_indels[i].bq_loc &&
                            norm_indels[k].strand != norm_indels[i].strand) {
                            norm_indels[i].flags |= 2;
                            break;
                        }
                    }
                    if (out_n != i) norm_indels[out_n] = std::move(norm_indels[i]);
                    ++out_n;
                }
            }
            i = j;
        }
        norm_indels.resize(out_n);
    }
    std::sort(norm_indels.begin(), norm_indels.end(), [](const NormIndel& a, const NormIndel& b) {
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.len != b.len) return a.len < b.len;
        return a.read_id < b.read_id;
    });

    struct IndelGroup {
        int64_t pos0;
        int32_t len;
        std::string ref_s, alt_s;
        int s0 = 0, s1 = 0;
        int s0_insp = 0, s1_insp = 0;
        double mq_sum = 0.0;
        double w_mq_sum = 0.0;
        std::vector<std::string> seqs;
        std::vector<std::pair<uint32_t, uint8_t>> reads;
        std::vector<int> alt_d_raw;
        double ws0 = 0.0, ws1 = 0.0, ws0_insp = 0.0, ws1_insp = 0.0;
        int n_tied = 0;

        // MAPQ-weighted support of one molecule; tied FR mates split 0.5/0.5 across strands.
        bool add(const NormIndel& x) {
            double w_mq = 1.0 - std::pow(10.0, -0.1 * static_cast<double>(x.mapq));
            if (w_mq <= 0.0) return false;
            bool x_insp = ((x.flags & 1) != 0);
            if ((x.flags & 2) != 0) {
                ++n_tied;
                ws0 += 0.5 * w_mq; ws1 += 0.5 * w_mq;
                if (x_insp) { ws0_insp += 0.5 * w_mq; ws1_insp += 0.5 * w_mq; }
            } else if (x.strand == 0) {
                ws0 += w_mq; if (x_insp) ws0_insp += w_mq;
            } else {
                ws1 += w_mq; if (x_insp) ws1_insp += w_mq;
            }
            mq_sum += w_mq * x.mapq;
            w_mq_sum += w_mq;
            reads.push_back({x.read_id, x.strand});
            alt_d_raw.push_back(x.d_raw);
            return true;
        }

        // Round the accumulated weights to integer strand counts (molecule-conserving when tied mates are odd).
        int finalize() {
            if ((n_tied & 1) != 0) {
                conserve_weighted_split(ws0, ws1, s0, s1, false);
                conserve_weighted_split(ws0_insp, ws1_insp, s0_insp, s1_insp, false);
            } else {
                s0 = static_cast<int>(std::llround(ws0));
                s1 = static_cast<int>(std::llround(ws1));
                s0_insp = static_cast<int>(std::llround(ws0_insp));
                s1_insp = static_cast<int>(std::llround(ws1_insp));
            }
            s0_insp = std::min(s0, s0_insp);
            s1_insp = std::min(s1, s1_insp);
            return s0 + s1;
        }
    };

    size_t ni_i = 0;
    while (ni_i < norm_indels.size()) {
        int64_t p0 = norm_indels[ni_i].pos0;
        size_t ni_j = ni_i;
        while (ni_j < norm_indels.size() && norm_indels[ni_j].pos0 == p0) ++ni_j;

        size_t wi = static_cast<size_t>(p0 - win_beg);
        if (wi >= W || (ni_j - ni_i) < 2) { ni_i = ni_j; continue; }

        auto sc_u32_c = [&](uint32_t v) -> uint32_t {
            if (comp_thin_f >= 1.0 || v == 0) return v;
            return static_cast<uint32_t>(std::max<int64_t>(1, std::llround(static_cast<double>(v) * comp_thin_f)));
        };
        auto src_idx_c = [&](size_t lwi) -> size_t {
            return comp_src_off + (comp_flip ? (W - 1 - lwi) : lwi);
        };
        const size_t si_w = src_idx_c(wi);
        const auto& sp_w = chunk_pile[si_w];
        uint32_t sp_s0_w = sc_u32_c(comp_flip ? sp_w.span_s1 : sp_w.span_s0);
        float wsp_s0_w = static_cast<float>((comp_flip ? sp_w.wspan_s1 : sp_w.wspan_s0) * comp_thin_f);
        float wsp_s1_w = static_cast<float>((comp_flip ? sp_w.wspan_s0 : sp_w.wspan_s1) * comp_thin_f);
        uint32_t dp_w = sc_u32_c(chunk_dp[si_w]);
        int n0_span = 0, n1_span = 0;
        if ((sp_s0_w & 1u) != 0u) {
            conserve_weighted_split(wsp_s0_w, wsp_s1_w, n0_span, n1_span, false);
        } else {
            n0_span = static_cast<int>(std::llround(wsp_s0_w));
            n1_span = static_cast<int>(std::llround(wsp_s1_w));
        }
        int dp_span = n0_span + n1_span;
        int dp_full = std::max<int>(dp_span, static_cast<int>(dp_w));
        if (dp_full < 2) { ni_i = ni_j; continue; }

        int hpl = std::max<int>(hp_lens[wi], local_tandem_repeat_len(ref, wi));
        int hp_b = (wi + 1 < W) ? base2idx(ref[wi + 1]) : -1;
        int str_u = 0;
        int str_cp = str_repeat_copies(ref, wi, &str_u);
        int pure_hpl = 0;
        if (wi + 1 < W && hp_b >= 0) {
            char rb1 = std::toupper(static_cast<unsigned char>(ref[wi + 1]));
            while (wi + 1 + static_cast<size_t>(pure_hpl) < W && pure_hpl < 120 &&
                   std::toupper(static_cast<unsigned char>(ref[wi + 1 + pure_hpl])) == rb1) {
                ++pure_hpl;
            }
        }

        std::vector<IndelGroup> groups;
        size_t gi_s = ni_i;
        while (gi_s < ni_j) {
            int32_t cur_len = norm_indels[gi_s].len;
            size_t gi_e = gi_s;
            while (gi_e < ni_j && norm_indels[gi_e].len == cur_len) ++gi_e;

            IndelGroup g;
            g.pos0 = p0; g.len = cur_len;
            g.ref_s = norm_indels[gi_s].ref_s;
            g.alt_s = norm_indels[gi_s].alt_s;
            uint32_t prev_rid = UINT32_MAX;
            for (size_t k = gi_s; k < gi_e; ++k) {
                const auto& x = norm_indels[k];
                if (x.read_id == prev_rid) continue;
                prev_rid = x.read_id;
                if (g.add(x) && cur_len > 0) g.seqs.push_back(x.alt_s.substr(1));
            }
            int tot = g.finalize();
            if (tot >= 2) {
                bool split_eq_ins = false;
                if (g.len > 0 && g.seqs.size() >= 6) {
                    std::sort(g.seqs.begin(), g.seqs.end());
                    std::string top1_s, top2_s;
                    int top1_c = 0, top2_c = 0;
                    for (size_t si = 0; si < g.seqs.size(); ) {
                        size_t sj = si + 1;
                        while (sj < g.seqs.size() && g.seqs[sj] == g.seqs[si]) ++sj;
                        int cnt = static_cast<int>(sj - si);
                        if (cnt > top1_c) { top2_c = top1_c; top2_s = top1_s; top1_c = cnt; top1_s = g.seqs[si]; }
                        else if (cnt > top2_c) { top2_c = cnt; top2_s = g.seqs[si]; }
                        si = sj;
                    }
                    // Genuine equal-length distinct-sequence 1/2 insertion (e.g., A->AATGT / A->AGTGT):
                    // split into two candidate groups so STEP 1B + STEP 1C sequence-aware HMM score both directly!
                    if (top1_c >= 3 && top2_c >= 3 && top2_c * 4 >= (top1_c + top2_c) && top1_s != top2_s) {
                        std::string anc = g.ref_s.substr(0, 1);
                        IndelGroup ga, gb;
                        ga.pos0 = p0; ga.len = cur_len; ga.ref_s = g.ref_s; ga.alt_s = anc + top1_s;
                        gb.pos0 = p0; gb.len = cur_len; gb.ref_s = g.ref_s; gb.alt_s = anc + top2_s;
                        uint32_t prid2 = UINT32_MAX;
                        for (size_t k = gi_s; k < gi_e; ++k) {
                            const auto& x = norm_indels[k];
                            if (x.read_id == prid2) continue;
                            prid2 = x.read_id;
                            std::string iseq = x.alt_s.substr(1);
                            auto ham = [](const std::string& u, const std::string& v) {
                                size_t d = 0, L = std::min(u.size(), v.size());
                                for (size_t z = 0; z < L; ++z) if (u[z] != v[z]) ++d;
                                return d;
                            };
                            size_t da = ham(iseq, top1_s), db = ham(iseq, top2_s);
                            if (da == db) continue;
                            ((da < db) ? ga : gb).add(x);
                        }
                        if (ga.finalize() >= 2) groups.push_back(std::move(ga));
                        if (gb.finalize() >= 2) groups.push_back(std::move(gb));
                        split_eq_ins = true;
                    }
                    if (!split_eq_ins) {
                        std::string cons = consensus_insertion_seq(g.seqs);
                        if (!cons.empty()) g.alt_s = g.ref_s.substr(0, 1) + cons;
                    }
                } else if (g.len > 0 && !g.seqs.empty()) {
                    std::sort(g.seqs.begin(), g.seqs.end());
                    std::string cons = consensus_insertion_seq(g.seqs);
                    if (!cons.empty()) g.alt_s = g.ref_s.substr(0, 1) + cons;
                }
                if (!split_eq_ins) groups.push_back(std::move(g));
            }
            gi_s = gi_e;
        }
        ni_i = ni_j;

        if (groups.empty()) continue;
        std::sort(groups.begin(), groups.end(), [](const IndelGroup& a, const IndelGroup& b) {
            int sa = a.s0 + a.s1, sb = b.s0 + b.s1;
            if (sa != sb) return sa > sb;
            if (a.len != b.len) return a.len < b.len;
            return a.alt_s < b.alt_s;
        });

        auto is_pure_hp_allele = [&](const IndelGroup& grp) -> bool {
            std::string body = (grp.len < 0) ? grp.ref_s.substr(1) : grp.alt_s.substr(1);
            if (body.empty()) return false;
            char b0 = body[0];
            for (char c : body) if (c != b0) return false;
            return (wi + 1 < W && std::toupper(static_cast<unsigned char>(ref[wi + 1])) == b0);
        };

        auto* g1 = &groups[0];
        auto* g2_opt = (groups.size() >= 2 && (groups[1].s0 + groups[1].s1) >= 2) ? &groups[1] : nullptr;

        int64_t g1_rep_end = find_indel_repeat_end(ref, win_beg, p0, g1->ref_s, g1->alt_s);
        int sym_hpl_1 = hpl, sym_str_cp_1 = str_cp, sym_str_u_1 = str_u;
        uint8_t sym_strat_1 = 0;
        symmetric_tract_context(ref, win_beg, p0 + 1, std::max<int64_t>(p0 + 1, g1_rep_end), hp_lens,
                                sym_hpl_1, sym_str_cp_1, sym_str_u_1, sym_strat_1);
        hpl = sym_hpl_1; str_cp = sym_str_cp_1; str_u = sym_str_u_1;
        size_t wi_rflank = static_cast<size_t>(std::clamp<int64_t>(g1_rep_end - win_beg, 0, static_cast<int64_t>(W) - 1));
        const size_t si_rf = src_idx_c(wi_rflank);
        const auto& sp_rf = chunk_pile[si_rf];
        uint32_t rf_s0 = sc_u32_c(comp_flip ? sp_rf.span_s1 : sp_rf.span_s0);
        uint32_t rf_s1 = sc_u32_c(comp_flip ? sp_rf.span_s0 : sp_rf.span_s1);
        uint32_t rf_dp = sc_u32_c(chunk_dp[si_rf]);
        int n0_span_sym = (n0_span + static_cast<int>(rf_s0 / 2u)) / 2;
        int n1_span_sym = (n1_span + static_cast<int>(rf_s1 / 2u)) / 2;
        int dp_full_sym = (dp_full + static_cast<int>(rf_dp)) / 2;
        n0_span = n0_span_sym; n1_span = n1_span_sym; dp_full = dp_full_sym;

        auto score_indel_group = [&](const IndelGroup* g, int other_s0, int other_s1) -> std::tuple<AlleleScore, int, int, int, int, double, double, double, double, bool, int> {
            bool pure_hp = is_pure_hp_allele(*g);
            int eff_hb = pure_hp ? hp_b : -1;
            bool is_str_ind = (!pure_hp && str_cp >= 3 && str_u >= 2);
            int ctx_l = -1;
            if (pure_hp && eff_hb >= 0 && wi + 1 + static_cast<size_t>(pure_hpl) < W) {
                ctx_l = hp_ctx_id(base2idx(ref[wi]), eff_hb, base2idx(ref[wi + 1 + static_cast<size_t>(pure_hpl)]));
            }
            double e0 = is_str_ind ? cm.str_indel_err(0, str_cp, g->len, str_u) : cm.indel_err_ctx(0, hpl, g->len, pure_hp, eff_hb, ctx_l);
            double e1 = is_str_ind ? cm.str_indel_err(1, str_cp, g->len, str_u) : cm.indel_err_ctx(1, hpl, g->len, pure_hp, eff_hb, ctx_l);
            double k0_cap = is_str_ind ? cm.str_indel_kappa(0, str_cp, g->len) : cm.indel_kappa_ctx(0, hpl, g->len, pure_hp, eff_hb, ctx_l);
            double k1_cap = is_str_ind ? cm.str_indel_kappa(1, str_cp, g->len) : cm.indel_kappa_ctx(1, hpl, g->len, pure_hp, eff_hb, ctx_l);
            int k0 = g->s0, k1 = g->s1;
            int n0_non_ind = std::max(0, n0_span - g->s0_insp - other_s0);
            int n1_non_ind = std::max(0, n1_span - g->s1_insp - other_s1);
            int n0_eff = k0 + n0_non_ind;
            int n1_eff = k1 + n1_non_ind;
            if (n0_eff + n1_eff < 2) {
                n0_eff = std::max(k0, dp_full / 2);
                n1_eff = std::max(k1, dp_full - n0_eff);
            }
            double p_slip_hp = pure_hp ? cm.hp_slip_rate(hpl) : 0.0;
            double e_hom_ind = cm.indel_hom_err(e0, e1, p_slip_hp, g->len);
            double het_bias = cm.indel_het_bias(g->len);
            auto sc = score_biallelic_locus(k0, n0_eff, k1, n1_eff, e0, k0_cap, e1, k1_cap,
                                            cm.log_pi_art_ratio, 0.0, 0.0, CavityCounts{}, e_hom_ind, false, het_bias, true,
                                            cm.k_het_emp, cm.k_hom_emp, 7.0, chrom_ploidy);
            return {sc, k0, n0_eff, k1, n1_eff, e0, k0_cap, e1, k1_cap, pure_hp, eff_hb};
        };

        auto [sc1, k0, n0_eff, k1, n1_eff, e0, k0_cap, e1, k1_cap, pure_hp1, eff_hb1] =
            score_indel_group(g1, g2_opt ? g2_opt->s0_insp : 0, g2_opt ? g2_opt->s1_insp : 0);

        int sup = k0 + k1;
        double quick_hp_lbf = -1e9;
        int tot_hp_alt = 0;
        bool has_any_pure_hp = false;
        if (pure_hpl >= 3 && hp_b >= 0) {
            std::array<int, 7> qh0 = {0, 0, 0, 0, 0, 0, 0};
            std::array<int, 7> qh1 = {0, 0, 0, 0, 0, 0, 0};
            int sum_is0 = 0, sum_is1 = 0;
            for (const auto& grp : groups) {
                if (is_pure_hp_allele(grp)) {
                    has_any_pure_hp = true;
                    int oi = std::clamp(3 + grp.len, 0, 6);
                    qh0[oi] += grp.s0;
                    qh1[oi] += grp.s1;
                    sum_is0 += grp.s0_insp;
                    sum_is1 += grp.s1_insp;
                    tot_hp_alt += grp.s0 + grp.s1;
                }
            }
            if (has_any_pure_hp && tot_hp_alt >= 3) {
                qh0[3] = std::max(0, n0_span - sum_is0);
                qh1[3] = std::max(0, n1_span - sum_is1);
                if (qh0[3] + qh1[3] + tot_hp_alt < 3) {
                    qh0[3] = std::max(0, dp_full / 2 - sum_is0);
                    qh1[3] = std::max(0, dp_full - dp_full / 2 - sum_is1);
                }
                double kh0 = cm.kappa_rl_at(0, pure_hpl, hp_b);
                double kh1 = cm.kappa_rl_at(1, pure_hpl, hp_b);
                static constexpr std::array<double, 7> PH_ZERO = {0, 0, 0, 0, 0, 0, 0};
                auto qres = score_hp_dm_diploid(qh0, qh1, cm, pure_hpl, hp_b, kh0, kh1, 0.0,
                                                cm.log_pi_art_ratio, 0.0, 0.0, PH_ZERO, 7.0, chrom_ploidy);
                quick_hp_lbf = qres.sc.log_bf_net;
            }
        }
        // Pooled same-sign support across length jitter inside repeats (recovers fragmented 2-49 bp indels for STEP 1C)
        int pooled_sup = sup;
        if (!pure_hp1 || pure_hpl <= 2) {
            int tol = std::max(2, std::abs(g1->len) / 2);
            int ps = 0;
            for (const auto& grp : groups) {
                if (((grp.len > 0) == (g1->len > 0)) && std::abs(grp.len - g1->len) <= tol) {
                    ps += grp.s0 + grp.s1;
                }
            }
            pooled_sup = std::max(sup, std::min(ps, dp_full));
        } else {
            pooled_sup = std::max(sup, std::min(tot_hp_alt, dp_full));
        }
        double nom_lbf = std::max(sc1.log_bf_net, quick_hp_lbf);
        bool cav_ph_ok = false;
        if (use_cavity && pure_hp1 && pure_hpl >= 3 && !pre_p_h0.empty() && !ph_spans.empty()) {
            int64_t cb_g = outer_win_beg + static_cast<int64_t>(comp_src_off);
            int64_t ce_g = cb_g + static_cast<int64_t>(W);
            int64_t loc_tb = (p0 - win_beg) + 1;
            int64_t loc_te = loc_tb + pure_hpl;
            int64_t g_tb = comp_flip ? (ce_g - loc_te) : (cb_g + loc_tb);
            int64_t g_te = comp_flip ? (ce_g - loc_tb) : (cb_g + loc_te);
            int n_h0 = 0, n_h1 = 0;
            auto it_hi = std::upper_bound(ph_spans.begin(), ph_spans.end(), g_tb - 6,
                                          [](int64_t v, const PhSpan& s) { return v < s.beg; });
            for (auto it = ph_spans.begin(); it != it_hi; ++it) {
                if (it->end >= g_te + 6) {
                    if (it->hap == 0) ++n_h0; else ++n_h1;
                }
            }
            if (n_h0 >= 4 && n_h1 >= 4) {
                double s0 = 0.0, q0 = 0.0, s1 = 0.0, q1 = 0.0;
                int c_h0_alt = 0, c_h1_alt = 0;
                char hb_c = (static_cast<size_t>(p0 - win_beg) + 1 < W) ? static_cast<char>(std::toupper(static_cast<unsigned char>(ref[static_cast<size_t>(p0 - win_beg) + 1]))) : 0;
                for (const auto& grp : groups) {
                    if (std::abs(grp.len) > 4) continue;
                    bool grp_hp = true;
                    const std::string& mseq = (grp.len > 0) ? grp.alt_s : grp.ref_s;
                    for (size_t qi = 1; qi < mseq.size() && grp_hp; ++qi) {
                        if (std::toupper(static_cast<unsigned char>(mseq[qi])) != hb_c) grp_hp = false;
                    }
                    if (!grp_hp) continue;
                    double dl = static_cast<double>(grp.len);
                    for (const auto& rpr : grp.reads) {
                        uint32_t rid = rpr.first;
                        if (rid >= pre_p_h0.size()) continue;
                        float pr = pre_p_h0[rid];
                        if (pr >= 0.85f)      { s0 += dl; q0 += dl * dl; ++c_h0_alt; }
                        else if (pr <= 0.15f) { s1 += dl; q1 += dl * dl; ++c_h1_alt; }
                    }
                }
                int eff_n0 = std::max(n_h0, c_h0_alt);
                int eff_n1 = std::max(n_h1, c_h1_alt);
                double m0 = s0 / eff_n0, m1 = s1 / eff_n1;
                double v0 = std::max(0.0, (q0 - eff_n0 * m0 * m0) / std::max(1, eff_n0 - 1));
                double v1 = std::max(0.0, (q1 - eff_n1 * m1 * m1) / std::max(1, eff_n1 - 1));
                // Pass-0 context-shift variance sigma_ctx^2 = Var_read(p_rl) / (kappa + 1) symmetrically across strands:
                // prevents high-depth R9 (83x) haplotype-linked basecaller drift from inflating Welch t as sqrt(dp)!
                double sctx2 = 0.0;
                const int hbk_w = hp_bucket(pure_hpl);
                for (int s_ctx = 0; s_ctx < 2; ++s_ctx) {
                    double m_rl = 0.0, v_rl = 0.0;
                    for (int o = 0; o < 7; ++o) m_rl += (o - 3) * cm.prl_at(s_ctx, hbk_w, eff_hb1, o);
                    for (int o = 0; o < 7; ++o) { double dm = (o - 3) - m_rl; v_rl += dm * dm * cm.prl_at(s_ctx, hbk_w, eff_hb1, o); }
                    double k_rl = cm.kappa_rl_at(s_ctx, pure_hpl, eff_hb1);
                    sctx2 += 0.5 * v_rl / (std::max(1.0, k_rl) + 1.0);
                }
                double se2_ph = v0 / eff_n0 + v1 / eff_n1 + sctx2;
                double t_ph = std::abs(m0 - m1) / std::sqrt(std::max(1e-9, se2_ph));
                if (t_ph >= 2.807) cav_ph_ok = true;
            }
        }
        bool keep_for_cav = cav_ph_ok || (use_cavity && ((sup >= 5 && sup * 5 >= dp_full) || (pure_hp1 && pure_hpl >= 3 && pooled_sup >= 5 && pooled_sup * 5 >= dp_full)));
        if (nom_lbf < 2.5 && !keep_for_cav) continue;

        double mq_alt = (g1->w_mq_sum > 1e-6) ? (g1->mq_sum / g1->w_mq_sum) : 0.0;
        double mq_pen = 0.0;

        if (g1->len > 0 && !g1->seqs.empty()) {
            std::string cons = consensus_insertion_seq(g1->seqs);
            if (!cons.empty()) g1->alt_s = g1->ref_s.substr(0, 1) + cons;
        }
        if (g2_opt && g2_opt->len > 0 && !g2_opt->seqs.empty()) {
            std::string cons2 = consensus_insertion_seq(g2_opt->seqs);
            if (!cons2.empty()) g2_opt->alt_s = g2_opt->ref_s.substr(0, 1) + cons2;
        }

        CandLocus cl;
        cl.pos0 = p0;
        cl.tract_beg = p0 + 1;
        cl.tract_end = std::max<int64_t>(p0 + 2, g1_rep_end);
        cl.is_indel = true;
        cl.allow_mosaic = false;
        cl.is_pure_hp = pure_hp1;
        cl.cav_ph_hp_elig = cav_ph_ok;
        cl.hp_repeat_len = hpl;
        cl.pure_hp_len = pure_hpl;
        cl.str_copies = str_cp;
        cl.str_unit = str_u;
        cl.quick_hp_lbf = quick_hp_lbf;
        cl.pooled_sup = pooled_sup;
        cl.hp_base = eff_hb1;
        cl.indel_len = g1->len;
        cl.ref_s = g1->ref_s;
        cl.alt1_s = g1->alt_s;
        cl.k0 = k0; cl.n0 = n0_eff; cl.k1 = k1; cl.n1 = n1_eff;
        cl.dp = std::max(dp_full, n0_eff + n1_eff + (g2_opt ? (g2_opt->s0 + g2_opt->s1) : 0));
        cl.e0 = e0; cl.kappa0 = k0_cap; cl.e1 = e1; cl.kappa1 = k1_cap;
        cl.mq_alt = mq_alt;
        cl.log_paralog_pen = mq_pen;
        cl.pass1_sc = sc1;
        cl.is_strong_het = (hpl <= 5 && str_cp < 3 && sc1.best_gt == 1 && sc1.log_bf_net >= 12.0 && mq_alt >= 25.0 &&
                            std::min(k0 + k1, (n0_eff + n1_eff) - (k0 + k1)) >= 3);
        cl.alt_reads = g1->reads;
        cl.alt_d_raw = g1->alt_d_raw;

        if (g2_opt) {
            cl.alt2_len = g2_opt->len;
            cl.alt2_pure_hp = is_pure_hp_allele(*g2_opt);
            std::string ma_ref = cl.ref_s;
            std::string ma_a1 = cl.alt1_s;
            std::string ma_a2 = g2_opt->alt_s;
            if (g2_opt->ref_s.size() > ma_ref.size()) {
                std::string pad_s = g2_opt->ref_s.substr(ma_ref.size());
                ma_ref += pad_s;
                ma_a1 += pad_s;
            } else if (ma_ref.size() > g2_opt->ref_s.size()) {
                ma_a2 += ma_ref.substr(g2_opt->ref_s.size());
            }
            if (ma_a2 != ma_a1 && ma_a2 != ma_ref) {
                cl.ma_ref_s = ma_ref;
                cl.ma_alt1_s = ma_a1;
                cl.ma_alt2_s = ma_a2;
                cl.k2_0 = g2_opt->s0;
                cl.k2_1 = g2_opt->s1;
                for (const auto& pr2 : g2_opt->reads) cl.alt2_reads.push_back(pr2.first);
            }
        }
        cands.push_back(std::move(cl));
    }


    // STEP 1B-ASM: Active-Region Local de Bruijn Micro-Assembly on Soft-Clip Clusters
    // Proposes soft-clipped 1-49 bp indels across any read length; every proposed allele MUST be
    // confirmed by STEP 1C RLE-Forward Pair-HMM realignment on real covering reads (zero synthetic counts).
    if (clip_obs.size() >= 3) {
        std::vector<int64_t> clip_positions;
        clip_positions.reserve(clip_obs.size());
        for (const auto& co : clip_obs) {
            if (co.pos0 >= core_beg && co.pos0 < core_end) clip_positions.push_back(co.pos0);
        }
        std::sort(clip_positions.begin(), clip_positions.end());
        std::vector<int64_t> active_clip_centers;
        for (size_t i = 0; i < clip_positions.size(); ) {
            size_t j = i + 1;
            while (j < clip_positions.size() && clip_positions[j] - clip_positions[j - 1] <= 25 &&
                   clip_positions[j] - clip_positions[i] <= 60) ++j;
            if (j - i >= 3) active_clip_centers.push_back((clip_positions[i] + clip_positions[j - 1]) / 2);
            i = j;
        }
        struct AsmWin { int64_t eb, ee; std::string ref_w; std::vector<std::string> local_reads; };
        std::vector<AsmWin> awins;
        awins.reserve(active_clip_centers.size());
        for (int64_t ctr : active_clip_centers) {
            int64_t eb = std::max<int64_t>(win_beg, ctr - 55);
            int64_t ee = std::min<int64_t>(win_end, ctr + 56);
            if (ee - eb < 50 || ee - eb > 160) continue;
            std::string ref_w = ref.substr(eb - win_beg, ee - eb);
            for (char& c : ref_w) c = std::toupper(static_cast<unsigned char>(c));
            awins.push_back({eb, ee, std::move(ref_w), {}});
        }
        if (!awins.empty()) {
            CigarIndex acidx;
            std::string slice_buf;
            size_t a_lo = 0;
            for (const bam1_t* ab_ptr : reads_b) {
                uint16_t flg = ab_ptr->core.flag;
                if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                if (ab_ptr->core.qual < 15 || ab_ptr->core.l_qseq < 30) continue;
                int64_t rb_pos = ab_ptr->core.pos;
                while (a_lo < awins.size() && awins[a_lo].ee <= rb_pos) ++a_lo;
                if (a_lo >= awins.size()) break;
                int64_t rb_end = bam_endpos(ab_ptr);
                if (rb_end <= awins[a_lo].eb) continue;
                bool built = false;
                for (size_t wi_a = a_lo; wi_a < awins.size(); ++wi_a) {
                    if (awins[wi_a].eb >= rb_end) break;
                    if (awins[wi_a].ee <= rb_pos || awins[wi_a].local_reads.size() > max_sat_dp) continue;
                    if (!built) { acidx.build(ab_ptr); built = true; }
                    if (extract_read_window_seq_indexed(ab_ptr, acidx, awins[wi_a].eb, awins[wi_a].ee, awins[wi_a].eb, awins[wi_a].ee, slice_buf, 55, false)) {
                        awins[wi_a].local_reads.push_back(slice_buf);
                    }
                }
            }
            for (auto& aw : awins) {
                int64_t eb = aw.eb;
                const std::string& ref_w = aw.ref_w;
                auto& local_reads = aw.local_reads;
                if (local_reads.size() < 4 || local_reads.size() > max_sat_dp) continue; // Skip collapsed centromeric satellite pileups

                std::sort(local_reads.begin(), local_reads.end());
                auto haps = assemble_local_dbg_haplotypes(ref_w, local_reads, 2, 2);
                std::sort(haps.begin(), haps.end());
                for (const auto& h : haps) {
                    auto lavs = extract_indels_from_hap_nw(ref_w, h, eb, ref, win_beg);
                    for (const auto& lav : lavs) {
                    if (lav.pos0 < core_beg || lav.pos0 >= core_end) continue;
                    bool dup_c = false;
                    for (auto& cl : cands) {
                        if (cl.is_indel && cl.pos0 == lav.pos0) {
                            if ((cl.ref_s == lav.ref_s && cl.alt1_s == lav.alt_s) ||
                                (!cl.ma_alt2_s.empty() && cl.ma_alt2_s == lav.alt_s)) { dup_c = true; break; }
                            if (cl.ma_alt2_s.empty() && lav.alt_s != cl.alt1_s) {
                                cl.ma_ref_s = cl.ref_s; cl.ma_alt1_s = cl.alt1_s; cl.ma_alt2_s = lav.alt_s;
                                if (cl.ma_ref_s.size() < lav.ref_s.size()) {
                                    std::string pad_s = lav.ref_s.substr(cl.ma_ref_s.size());
                                    cl.ma_ref_s = lav.ref_s; cl.ma_alt1_s += pad_s;
                                } else if (lav.ref_s.size() < cl.ma_ref_s.size()) {
                                    cl.ma_alt2_s += cl.ma_ref_s.substr(lav.ref_s.size());
                                }
                                cl.alt2_len = lav.indel_len;
                                dup_c = true; break;
                            }
                        }
                    }
                    if (dup_c) continue;
                    size_t wi_a = static_cast<size_t>(lav.pos0 - win_beg);
                    int64_t re_a = find_indel_repeat_end(ref, win_beg, lav.pos0, lav.ref_s, lav.alt_s);
                    int hpl = 1, asc_a = 0, asu_a = 0; uint8_t ast_a = 0;
                    symmetric_tract_context(ref, win_beg, lav.pos0 + 1, std::max<int64_t>(lav.pos0 + 1, re_a), hp_lens, hpl, asc_a, asu_a, ast_a);
                    int hb = (wi_a + 1 < W) ? base2idx(ref[wi_a + 1]) : -1;
                    std::string dseq = (lav.indel_len < 0) ? lav.ref_s.substr(1) : lav.alt_s.substr(1);
                    bool php = (hpl >= 2 && hb >= 0 && !dseq.empty() && std::all_of(dseq.begin(), dseq.end(), [&](char c){ return base2idx(c) == hb; }));
                    CandLocus cl;
                    cl.pos0 = lav.pos0;
                    cl.tract_beg = lav.pos0 + 1;
                    cl.tract_end = std::max<int64_t>(lav.pos0 + 2, re_a);
                    cl.is_indel = true;
                    cl.is_assembled = true;
                    cl.allow_mosaic = false;
                    cl.is_pure_hp = php;
                    cl.hp_repeat_len = hpl;
                    int phpl_a = 0;
                    if (php && wi_a + 1 < W) {
                        char rb_a = std::toupper(static_cast<unsigned char>(ref[wi_a + 1]));
                        while (wi_a + 1 + static_cast<size_t>(phpl_a) < W && phpl_a < 120 &&
                               std::toupper(static_cast<unsigned char>(ref[wi_a + 1 + phpl_a])) == rb_a) ++phpl_a;
                    }
                    cl.pure_hp_len = phpl_a;
                    cl.hp_base = php ? hb : -1;
                    cl.indel_len = lav.indel_len;
                    cl.ref_s = lav.ref_s;
                    cl.alt1_s = lav.alt_s;
                    cl.k0 = 0; cl.k1 = 0; cl.n0 = 0; cl.n1 = 0; cl.dp = 0;
                    cl.e0 = cm.indel_err(0, hpl, lav.indel_len, php, php ? hb : -1);
                    cl.e1 = cm.indel_err(1, hpl, lav.indel_len, php, php ? hb : -1);
                    cl.kappa0 = cm.indel_kappa(0, hpl, lav.indel_len, php ? hb : -1);
                    cl.kappa1 = cm.indel_kappa(1, hpl, lav.indel_len, php ? hb : -1);
                    cl.mq_alt = 40.0; cl.mq_ref = 40.0;
                    cands.push_back(std::move(cl));
                    }
                }
            }
        }
    }

    // STEP 1C: Unified Single-Sweep Streaming Banded RLE-Forward Pair-HMM Local Haplotype Realignment
    // Runs uniformly across all read lengths and error regimes (zero platform/length/error switches,
    // zero stream-order read caps -> bit-exact permutation invariance at any depth).
    // -------------------------------------------------------------------------
    if (!cands.empty()) {
        // Deduplicate byte-identical shifted indel haplotypes in the same component (e.g. equivalent repeat shifts)
        // before STEP 1C so two representations of the exact same allele never emit duplicate calls.
        for (size_t i = 0; i < cands.size(); ++i) {
            if (!cands[i].is_indel || cands[i].realign_suppressed) continue;
            for (size_t j = i + 1; j < cands.size(); ++j) {
                if (!cands[j].is_indel || cands[j].realign_suppressed) continue;
                if (cands[j].pos0 == cands[i].pos0) continue;
                if (cands[j].indel_len != cands[i].indel_len) continue;
                int64_t lo = std::min(cands[i].pos0, cands[j].pos0);
                int64_t hi = std::max(cands[i].pos0 + static_cast<int64_t>(cands[i].ref_s.size()),
                                      cands[j].pos0 + static_cast<int64_t>(cands[j].ref_s.size()));
                if (hi - lo > 40 || lo < win_beg || hi > win_end) continue;
                std::string wref = ref.substr(static_cast<size_t>(lo - win_beg), static_cast<size_t>(hi - lo));
                for (char& ch : wref) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                size_t ri = static_cast<size_t>(cands[i].pos0 - lo), rj = static_cast<size_t>(cands[j].pos0 - lo);
                std::string hi_s = wref.substr(0, ri) + cands[i].alt1_s + wref.substr(ri + cands[i].ref_s.size());
                std::string hj_s = wref.substr(0, rj) + cands[j].alt1_s + wref.substr(rj + cands[j].ref_s.size());
                if (hi_s == hj_s) {
                    size_t keep = (cands[i].pos0 < cands[j].pos0) ? i : j;
                    size_t drop = (keep == i) ? j : i;
                    cands[drop].realign_suppressed = true;
                    if (drop == i) break;
                }
            }
        }
        // Merge distinct same-position indel candidates (e.g., equal-length different-sequence alleles from STEP 1B + 1B-ASM
        // such as A->AATGT and A->AGTGT) into one multiallelic candidate before STEP 1C so both alleles compete directly!
        for (size_t i = 0; i < cands.size(); ++i) {
            if (!cands[i].is_indel || cands[i].realign_suppressed) continue;
            for (size_t j = i + 1; j < cands.size(); ++j) {
                if (!cands[j].is_indel || cands[j].realign_suppressed) continue;
                if (cands[j].pos0 != cands[i].pos0) continue;
                if (cands[j].ref_s == cands[i].ref_s && cands[j].alt1_s == cands[i].alt1_s) {
                    cands[j].realign_suppressed = true;
                    continue;
                }
                int si = cands[i].k0 + cands[i].k1, sj = cands[j].k0 + cands[j].k1;
                size_t keep = (sj > si || (sj == si && cands[j].alt1_s < cands[i].alt1_s)) ? j : i;
                size_t drop = (keep == i) ? j : i;
                auto& ck = cands[keep];
                const auto& cd = cands[drop];
                if (ck.ma_alt2_s.empty() && cd.alt1_s != ck.alt1_s) {
                    std::string mr = ck.ref_s, m1 = ck.alt1_s, m2 = cd.alt1_s;
                    if (cd.ref_s.size() > mr.size()) {
                        std::string ps = cd.ref_s.substr(mr.size());
                        mr += ps; m1 += ps;
                    } else if (mr.size() > cd.ref_s.size()) {
                        m2 += mr.substr(cd.ref_s.size());
                    }
                    ck.ma_ref_s = std::move(mr);
                    ck.ma_alt1_s = std::move(m1);
                    ck.ma_alt2_s = std::move(m2);
                    ck.alt2_len = cd.indel_len;
                    ck.alt2_pure_hp = cd.is_pure_hp;
                    ck.k2_0 = cd.k0; ck.k2_1 = cd.k1;
                    ck.alt2_reads.clear();
                    for (const auto& pr : cd.alt_reads) ck.alt2_reads.push_back(pr.first);
                    cands[drop].realign_suppressed = true;
                    if (drop == i) break;
                }
            }
        }
        struct RealignWin {
            size_t cand_idx;
            bool is_snp_check;
            int64_t core_beg, core_end, env_beg, env_end;
            std::vector<RleRun> rle_ref, rle_alt1, rle_alt2, rle_both;
            std::vector<RleRun> rle_ref_ext, rle_alt1_ext, rle_alt2_ext;
            std::vector<RleRun> rle_snp, rle_snp_ext, rle_alt1_snp, rle_alt1_snp_ext;
            std::vector<RleRun> rle_sib, rle_sib_ext, rle_alt1_sib, rle_alt1_sib_ext;
            std::vector<RleRun> rle_sib_snp, rle_sib_snp_ext;
            bool has_sib_snp = false;
            std::vector<RleRun> rle_nbr_lo, rle_nbr_hi; // +/-1bp homopolymer competitors (prevents +2 voting for +1)
            std::array<std::vector<RleRun>, 7> rle_hp;
            std::array<std::vector<RleRun>, 7> rle_hp_ext;
            std::array<int, 7> hp_hist_s0 = {0, 0, 0, 0, 0, 0, 0};
            std::array<int, 7> hp_hist_s1 = {0, 0, 0, 0, 0, 0, 0};
            std::array<std::vector<std::pair<uint32_t, uint8_t>>, 7> hp_reads;
            bool use_hp_ladder = false;
            bool is_str_ladder = false;
            bool has_snp = false, has_alt1_snp = false, snp_in_hp = false;
            bool has_sib = false, has_alt1_sib = false;
            int snp_hp_len = 0, snp_hp_base = -1;
            int n_snp_wins = 0;
            int max_indel_abs = 1;
            bool has_alt2 = false;
            bool has_nbr_lo = false, has_nbr_hi = false;
            int span_s0 = 0, span_s1 = 0;
            int r_s0 = 0, r_s1 = 0, a1_s0 = 0, a1_s1 = 0, a2_s0 = 0, a2_s1 = 0;
            SoftReadCounts soft_s0, soft_s1;
            std::vector<HpReadObs> hp_obs;
            int n_explain_ind = 0, n_need_snp = 0;
            std::vector<std::pair<uint32_t, uint8_t>> a1_reads;
            std::vector<int> a1_d_raw;
            std::array<std::vector<int>, 7> hp_d_raw;
            int ref_d_cnt = 0;
            std::array<uint32_t, 8> ref_d_bin = {0, 0, 0, 0, 0, 0, 0, 0};
            std::vector<uint32_t> a2_reads;
            struct MateObs {
                uint32_t rid;
                uint8_t mapq;
                uint8_t bq_loc;
                uint8_t st;
                uint8_t is_clipped;
                int8_t cls;
                int8_t hp_oi;
                int8_t has_soft;
                int8_t snp_won;
                int64_t aln_pos;
                int64_t aln_end;
                int rel_d_q;
                double llr_soft;
            };
            std::vector<MateObs> mate_obs;
        };
        std::vector<RealignWin> rwins;

        struct CandSnpRef { int64_t pos0; char alt_ch; double lbf; };
        std::vector<CandSnpRef> cand_snps;
        std::vector<size_t> all_indels, strong_indels;
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            if (cands[ci].realign_suppressed) continue;
            if (cands[ci].is_indel) {
                all_indels.push_back(ci);
                if (cands[ci].pass1_sc.log_bf_net >= 12.0 && (cands[ci].k0 + cands[ci].k1) >= 4) {
                    strong_indels.push_back(ci);
                }
            } else if (cands[ci].pass1_sc.log_bf_net >= 4.0 && !cands[ci].alt1_s.empty()) {
                cand_snps.push_back({cands[ci].pos0, cands[ci].alt1_s[0], cands[ci].pass1_sc.log_bf_net});
            }
        }
        std::sort(cand_snps.begin(), cand_snps.end(), [](const CandSnpRef& a, const CandSnpRef& b) {
            if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
            return a.lbf > b.lbf;
        });

        // Uniform realignment eligibility across all non-shadow indel candidates (including pure homopolymers!)
        for (size_t ci : all_indels) {
            const auto& cl = cands[ci];
            if (cl.pos0 < core_beg || cl.pos0 >= core_end || static_cast<size_t>(cl.dp) > max_sat_dp) continue; // Skip collapsed centromeric satellite pileups
            if (cl.pos0 < win_beg + 24 || cl.pos0 >= win_end - 24) continue;
            int sup = cl.k0 + cl.k1;
            bool alt2_is_hp = (cl.ma_alt2_s.empty() || (cl.alt2_pure_hp && std::abs(cl.alt2_len) <= 3));
            bool hp_dm_elig = (cl.is_pure_hp && alt2_is_hp && cl.pure_hp_len >= 3 && std::abs(cl.indel_len) <= 3);
            double nom_1c = std::max(cl.pass1_sc.log_bf_net, cl.quick_hp_lbf);
            if (!cl.is_assembled && !(cl.cav_ph_hp_elig && hp_dm_elig) && (sup < 2 || nom_1c < (hp_dm_elig ? 2.0 : 4.5))) continue;
            int64_t rep_end = find_indel_repeat_end(ref, win_beg, cl.pos0, cl.ref_s, cl.alt1_s);
            if (!cl.ma_alt2_s.empty()) {
                rep_end = std::max(rep_end, find_indel_repeat_end(ref, win_beg, cl.pos0, cl.ma_ref_s, cl.ma_alt2_s));
            }
            int64_t tract_beg = cl.pos0 + 1;
            int64_t tract_end = std::max(tract_beg, rep_end);
            bool is_shadow = false;
            for (size_t si : strong_indels) {
                if (si == ci) continue;
                int64_t si_re = find_indel_repeat_end(ref, win_beg, cands[si].pos0, cands[si].ref_s, cands[si].alt1_s);
                int64_t si_tb = cands[si].pos0 + 1;
                int64_t si_te = std::max(si_tb, si_re);
                int64_t dist_tr = std::max<int64_t>({0, tract_beg - si_te, si_tb - tract_end});
                if (dist_tr <= 22 && (cands[si].k0 + cands[si].k1) > sup * 2) {
                    is_shadow = true; break;
                }
            }
            if (is_shadow) continue;

            int64_t flank = 17;
            int64_t env_beg = std::max<int64_t>(win_beg, tract_beg - flank);
            int64_t env_end = std::min<int64_t>(win_end, tract_end + flank);
            if (env_end - env_beg < 20 || env_end - env_beg > 180) continue;

            std::string h_ref = ref.substr(env_beg - win_beg, env_end - env_beg);
            for (char& c : h_ref) c = std::toupper(static_cast<unsigned char>(c));
            size_t rel_p = static_cast<size_t>(cl.pos0 - env_beg);
            if (rel_p + cl.ref_s.size() > h_ref.size()) continue;
            std::string h_alt1 = h_ref.substr(0, rel_p) + cl.alt1_s + h_ref.substr(rel_p + cl.ref_s.size());

            RealignWin rw;
            rw.cand_idx = ci;
            rw.is_snp_check = false;
            rw.core_beg = tract_beg;
            rw.core_end = tract_end;
            rw.env_beg = env_beg;
            rw.env_end = env_end;
            rw.rle_ref  = rle_encode(h_ref);
            rw.rle_alt1 = rle_encode(h_alt1);
            rw.max_indel_abs = std::max(1, std::abs(cl.indel_len));
            if (!cl.ma_alt2_s.empty() && rel_p + cl.ma_ref_s.size() <= h_ref.size()) {
                std::string h_alt2 = h_ref.substr(0, rel_p) + cl.ma_alt2_s + h_ref.substr(rel_p + cl.ma_ref_s.size());
                rw.rle_alt2 = rle_encode(h_alt2);
                rw.has_alt2 = true;
                rw.max_indel_abs = std::max(rw.max_indel_abs, std::abs(cl.alt2_len));
            }
            // Build outer-padded haplotypes for exact semi-global alignment of soft-clipped reads
            // (so P(rd | h_ref_ext) and P(rd | h_alt_ext) always explain the exact same read bases).
            int64_t ext_pad = rw.max_indel_abs + 20;
            int64_t eb_x = std::max<int64_t>(win_beg, env_beg - ext_pad);
            int64_t ee_x = std::min<int64_t>(win_end, env_end + ext_pad);
            std::string lpad = ref.substr(eb_x - win_beg, env_beg - eb_x);
            std::string rpad = ref.substr(env_end - win_beg, ee_x - env_end);
            for (char& c : lpad) c = std::toupper(static_cast<unsigned char>(c));
            for (char& c : rpad) c = std::toupper(static_cast<unsigned char>(c));
            std::string h_alt2_str;
            rw.rle_ref_ext  = rle_encode(lpad + h_ref + rpad);
            rw.rle_alt1_ext = rle_encode(lpad + h_alt1 + rpad);
            if (rw.has_alt2) {
                h_alt2_str = h_ref.substr(0, rel_p) + cl.ma_alt2_s + h_ref.substr(rel_p + cl.ma_ref_s.size());
                rw.rle_alt2_ext = rle_encode(lpad + h_alt2_str + rpad);
            }
            int64_t loc_snp_p0 = -1;
            char loc_snp_ch = 0;
            // Symmetric nearby-SNP competitor haplotype (exact dual of the SNP-near-indel check below):
            // prevents a true SNP that extends or merges a flanking homopolymer from forcing reads onto a 1-bp deletion.
            {
                int64_t snp_p0 = -1;
                char snp_ch = 0;
                if (!cand_snps.empty()) {
                    int64_t q_lo = rw.core_beg - 4, q_hi = rw.core_end + 4;
                    auto it_s = std::lower_bound(cand_snps.begin(), cand_snps.end(), q_lo,
                                                 [](const CandSnpRef& a, int64_t v) { return a.pos0 < v; });
                    const CandSnpRef* best_sr = nullptr;
                    for (; it_s != cand_snps.end() && it_s->pos0 <= q_hi; ++it_s) {
                        if (it_s->pos0 >= env_beg && it_s->pos0 < env_end) {
                            if (!best_sr || it_s->lbf > best_sr->lbf) best_sr = &(*it_s);
                        }
                    }
                    if (best_sr) { snp_p0 = best_sr->pos0; snp_ch = best_sr->alt_ch; }
                }
                // For a 1-bp deletion bridging two identical bases (X Y X -> X X), also test the run-merging
                // SNP (Y -> X) directly even when aligner gap placement kept the SNP below STEP 1A threshold.
                if (snp_p0 < 0 && cl.indel_len == -1 && rel_p + 2 < h_ref.size() &&
                    h_ref[rel_p] == h_ref[rel_p + 2] && h_ref[rel_p + 1] != h_ref[rel_p]) {
                    snp_p0 = cl.pos0 + 1;
                    snp_ch = h_ref[rel_p];
                }
                if (snp_p0 >= env_beg && snp_p0 < env_end) {
                    size_t sp_rel = static_cast<size_t>(snp_p0 - env_beg);
                    if (sp_rel < h_ref.size() && h_ref[sp_rel] != snp_ch && base2idx(snp_ch) >= 0) {
                        std::string h_snp = h_ref;
                        h_snp[sp_rel] = snp_ch;
                        loc_snp_p0 = snp_p0; loc_snp_ch = snp_ch;
                        rw.rle_snp = rle_encode(h_snp);
                        rw.rle_snp_ext = rle_encode(lpad + h_snp + rpad);
                        rw.has_snp = true;
                        rw.snp_in_hp = (snp_p0 >= cl.pos0 + 1 &&
                                        snp_p0 < cl.pos0 + 1 + std::max(1, cl.pure_hp_len));
                        // Compute homopolymer run length formed at snp_p0 in h_snp (for exact null HP error rate!)
                        int64_t rl_lo = snp_p0, rl_hi = snp_p0;
                        while (rl_lo > win_beg && std::toupper(static_cast<unsigned char>(ref[rl_lo - 1 - win_beg])) == snp_ch) --rl_lo;
                        while (rl_hi + 1 < win_end && std::toupper(static_cast<unsigned char>(ref[rl_hi + 1 - win_beg])) == snp_ch) ++rl_hi;
                        int new_run = static_cast<int>(rl_hi - rl_lo + 1);
                        if (new_run >= 2 && snp_p0 >= cl.pos0 && snp_p0 <= cl.pos0 + static_cast<int64_t>(cl.ref_s.size())) {
                            rw.snp_hp_len = new_run;
                            rw.snp_hp_base = base2idx(snp_ch);
                        }
                        int64_t del_beg = cl.pos0 + 1;
                        int64_t del_end = cl.pos0 + static_cast<int64_t>(cl.ref_s.size());
                        if (snp_p0 < del_beg || snp_p0 >= del_end) {
                            int64_t a_idx = static_cast<int64_t>(sp_rel) + (snp_p0 >= del_end ? cl.indel_len : 0);
                            if (a_idx >= 0 && a_idx < static_cast<int64_t>(h_alt1.size())) {
                                std::string h_a1s = h_alt1;
                                h_a1s[static_cast<size_t>(a_idx)] = snp_ch;
                                if (h_a1s != h_snp && h_a1s != h_alt1) {
                                    rw.rle_alt1_snp = rle_encode(h_a1s);
                                    rw.rle_alt1_snp_ext = rle_encode(lpad + h_a1s + rpad);
                                    rw.has_alt1_snp = true;
                                }
                            }
                        }
                    }
                }
            }
            // Competing sibling-indel haplotype (trans & disjoint-cis) inside [env_beg+4, env_end-4):
            // prevents two trans 0/1 indels 1-20 bp apart (e.g., +4bp & +6bp) from stealing each other's reads and calling dual 1/1!
            {
                int best_sib_sup = 1;
                size_t best_sib_j = SIZE_MAX;
                for (size_t oj : all_indels) {
                    if (oj == ci) continue;
                    const auto& cs = cands[oj];
                    if (cs.pos0 < env_beg + 4 || cs.pos0 + static_cast<int64_t>(cs.ref_s.size()) > env_end - 4) continue;
                    if (cs.pos0 == cl.pos0 && cs.ref_s == cl.ref_s && cs.alt1_s == cl.alt1_s) continue;
                    int ssup = cs.k0 + cs.k1;
                    if (ssup > best_sib_sup || (ssup == best_sib_sup && best_sib_j != SIZE_MAX &&
                        std::abs(cs.pos0 - cl.pos0) < std::abs(cands[best_sib_j].pos0 - cl.pos0))) {
                        best_sib_sup = ssup;
                        best_sib_j = oj;
                    }
                }
                if (best_sib_j != SIZE_MAX) {
                    const auto& cs = cands[best_sib_j];
                    size_t rel_s = static_cast<size_t>(cs.pos0 - env_beg);
                    if (rel_s + cs.ref_s.size() <= h_ref.size()) {
                        std::string h_sib = h_ref.substr(0, rel_s) + cs.alt1_s + h_ref.substr(rel_s + cs.ref_s.size());
                        if (h_sib != h_ref && h_sib != h_alt1 && (!rw.has_alt2 || h_sib != h_alt2_str)) {
                            rw.rle_sib = rle_encode(h_sib);
                            rw.rle_sib_ext = rle_encode(lpad + h_sib + rpad);
                            rw.has_sib = true;
                            if (loc_snp_p0 >= env_beg && loc_snp_p0 < env_end) {
                                int64_t s_del_beg = cs.pos0 + 1;
                                int64_t s_del_end = cs.pos0 + static_cast<int64_t>(cs.ref_s.size());
                                if (loc_snp_p0 < s_del_beg || loc_snp_p0 >= s_del_end) {
                                    int64_t s_idx = (loc_snp_p0 - env_beg) + (loc_snp_p0 >= s_del_end ? cs.indel_len : 0);
                                    if (s_idx >= 0 && s_idx < static_cast<int64_t>(h_sib.size())) {
                                        std::string h_ss = h_sib;
                                        h_ss[static_cast<size_t>(s_idx)] = loc_snp_ch;
                                        if (h_ss != h_sib && h_ss != h_alt1) {
                                            rw.rle_sib_snp = rle_encode(h_ss);
                                            rw.rle_sib_snp_ext = rle_encode(lpad + h_ss + rpad);
                                            rw.has_sib_snp = true;
                                        }
                                    }
                                }
                            }
                            rw.max_indel_abs = std::max(rw.max_indel_abs, std::abs(cs.indel_len));
                            int64_t a_beg = cl.pos0, a_end = cl.pos0 + static_cast<int64_t>(cl.ref_s.size());
                            int64_t b_beg = cs.pos0, b_end = cs.pos0 + static_cast<int64_t>(cs.ref_s.size());
                            if (a_end <= b_beg || b_end <= a_beg) {
                                std::string h_cis;
                                if (a_end <= b_beg) {
                                    h_cis = h_ref.substr(0, rel_p) + cl.alt1_s
                                          + h_ref.substr(rel_p + cl.ref_s.size(), rel_s - (rel_p + cl.ref_s.size()))
                                          + cs.alt1_s + h_ref.substr(rel_s + cs.ref_s.size());
                                } else {
                                    h_cis = h_ref.substr(0, rel_s) + cs.alt1_s
                                          + h_ref.substr(rel_s + cs.ref_s.size(), rel_p - (rel_s + cs.ref_s.size()))
                                          + cl.alt1_s + h_ref.substr(rel_p + cl.ref_s.size());
                                }
                                if (h_cis != h_ref && h_cis != h_alt1 && h_cis != h_sib) {
                                    rw.rle_alt1_sib = rle_encode(h_cis);
                                    rw.rle_alt1_sib_ext = rle_encode(lpad + h_cis + rpad);
                                    rw.has_alt1_sib = true;
                                }
                            }
                        }
                    }
                }
            }
            // For pure homopolymers (L >= 3, |delta| <= 3), build the full 7-state delta ladder {-3..+3}
            // (including outer-padded haplotypes for clipped reads and loci with secondary HP slippage alleles).
            if (cl.is_pure_hp && rel_p + 1 < h_ref.size()) {
                char hb_ch = h_ref[rel_p + 1];
                if (alt2_is_hp && cl.pure_hp_len >= 3 && std::abs(cl.indel_len) <= 3) {
                    rw.use_hp_ladder = true;
                    for (int oi = 0; oi < 7; ++oi) {
                        int d = oi - 3;
                        if (d == 0) {
                            rw.rle_hp[oi] = rw.rle_ref;
                            rw.rle_hp_ext[oi] = rw.rle_ref_ext;
                        } else if (d > 0) {
                            std::string hd = h_ref;
                            hd.insert(rel_p + 1, static_cast<size_t>(d), hb_ch);
                            rw.rle_hp[oi] = rle_encode(hd);
                            rw.rle_hp_ext[oi] = rle_encode(lpad + hd + rpad);
                        } else {
                            int rm = -d;
                            if (rel_p + 1 + rm <= h_ref.size()) {
                                bool all_hb = true;
                                for (int q = 0; q < rm; ++q) if (h_ref[rel_p + 1 + q] != hb_ch) { all_hb = false; break; }
                                if (all_hb && cl.pure_hp_len >= rm) {
                                    std::string hd = h_ref;
                                    hd.erase(rel_p + 1, static_cast<size_t>(rm));
                                    rw.rle_hp[oi] = rle_encode(hd);
                                    rw.rle_hp_ext[oi] = rle_encode(lpad + hd + rpad);
                                }
                            }
                        }
                    }
                } else {
                    std::string h_hi = h_alt1;
                    h_hi.insert(rel_p + 1, 1, hb_ch);
                    if (h_hi != h_ref && h_hi != h_alt1 && (!rw.has_alt2 || h_hi != h_alt2_str)) {
                        rw.rle_nbr_hi = rle_encode(h_hi); rw.has_nbr_hi = true;
                    }
                    std::string h_lo = h_alt1;
                    if (h_lo.size() > rel_p + 2 && h_lo[rel_p + 1] == hb_ch) {
                        h_lo.erase(rel_p + 1, 1);
                        if (h_lo != h_ref && h_lo != h_alt1 && (!rw.has_alt2 || h_lo != h_alt2_str)) {
                            rw.rle_nbr_lo = rle_encode(h_lo); rw.has_nbr_lo = true;
                        }
                    }
                }
            } else if (!cl.is_pure_hp && !rw.has_snp && cl.str_copies >= 3 && cl.str_unit >= 2 && cl.str_unit <= 6 &&
                       rel_p + 1 + static_cast<size_t>(cl.str_unit) <= h_ref.size()) {
                bool has_sib_ind = false;
                for (size_t oj : all_indels) {
                    if (oj == ci) continue;
                    int64_t ob = (cands[oj].tract_beg >= 0) ? cands[oj].tract_beg : cands[oj].pos0;
                    int64_t oe = (cands[oj].tract_end > ob) ? cands[oj].tract_end : (ob + 1);
                    if (ob < rw.core_end + 10 && oe > rw.core_beg - 10) { has_sib_ind = true; break; }
                }
                if (!has_sib_ind) {
                const int su = cl.str_unit;
                std::string motif = h_ref.substr(rel_p + 1, static_cast<size_t>(su));
                for (char& ch : motif) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                auto is_pure_str_allele = [&](int dl_a, const std::string& rf_a, const std::string& al_a) -> bool {
                    if (dl_a == 0 || (std::abs(dl_a) % su) != 0 || std::abs(dl_a) > 3 * su) return false;
                    const std::string& body_src = (dl_a < 0) ? rf_a : al_a;
                    if (body_src.size() != 1 + static_cast<size_t>(std::abs(dl_a))) return false;
                    for (size_t k = 0; k < static_cast<size_t>(std::abs(dl_a)); ++k) {
                        if (std::toupper(static_cast<unsigned char>(body_src[1 + k])) != static_cast<unsigned char>(motif[k % su])) return false;
                    }
                    return true;
                };
                bool a1_str_ok = is_pure_str_allele(cl.indel_len, cl.ref_s, cl.alt1_s);
                bool a2_str_ok = true;
                if (rw.has_alt2) {
                    size_t pref = 1, suff = 0;
                    while (cl.ma_ref_s.size() > pref + suff && cl.ma_alt2_s.size() > pref + suff &&
                           cl.ma_ref_s[cl.ma_ref_s.size() - 1 - suff] == cl.ma_alt2_s[cl.ma_alt2_s.size() - 1 - suff]) ++suff;
                    std::string r2_m = cl.ma_ref_s.substr(0, cl.ma_ref_s.size() - suff);
                    std::string a2_m = cl.ma_alt2_s.substr(0, cl.ma_alt2_s.size() - suff);
                    a2_str_ok = is_pure_str_allele(cl.alt2_len, r2_m, a2_m);
                }
                if (a1_str_ok && a2_str_ok) {
                    rw.use_hp_ladder = true;
                    rw.is_str_ladder = true;
                    for (int oi = 0; oi < 7; ++oi) {
                        int du = oi - 3;
                        if (du == 0) {
                            rw.rle_hp[oi] = rw.rle_ref;
                            rw.rle_hp_ext[oi] = rw.rle_ref_ext;
                        } else if (du > 0) {
                            std::string ins_s;
                            ins_s.reserve(static_cast<size_t>(du * su));
                            for (int c = 0; c < du; ++c) ins_s += motif;
                            std::string hd = h_ref;
                            hd.insert(rel_p + 1, ins_s);
                            rw.rle_hp[oi] = rle_encode(hd);
                            rw.rle_hp_ext[oi] = rle_encode(lpad + hd + rpad);
                        } else {
                            int rm_u = -du;
                            size_t rm_bp = static_cast<size_t>(rm_u * su);
                            if (cl.str_copies - rm_u >= 1 && rel_p + 1 + rm_bp <= h_ref.size()) {
                                std::string hd = h_ref.substr(0, rel_p + 1) + h_ref.substr(rel_p + 1 + rm_bp);
                                rw.rle_hp[oi] = rle_encode(hd);
                                rw.rle_hp_ext[oi] = rle_encode(lpad + hd + rpad);
                            }
                        }
                    }
                }
                }
            }
            rwins.push_back(std::move(rw));
        }

        // Uniform clustered SNP-near-Indel artifact check across all reads (zero error-rate switch!)
        if (!strong_indels.empty()) {
            for (size_t ci = 0; ci < cands.size(); ++ci) {
                const auto& sc_snp = cands[ci];
                if (sc_snp.is_indel || sc_snp.pos0 < core_beg || sc_snp.pos0 >= core_end) continue;
                int best_ind = -1; int64_t best_d = 23;
                if (static_cast<size_t>(cands[ci].dp) > max_sat_dp) continue;
                int64_t best_tb = 0, best_te = 0;
                for (size_t ii : strong_indels) {
                    int64_t ire = find_indel_repeat_end(ref, win_beg, cands[ii].pos0, cands[ii].ref_s, cands[ii].alt1_s);
                    int64_t itb = cands[ii].pos0 + 1;
                    int64_t ite = std::max(itb, ire);
                    int64_t dm = (sc_snp.pos0 < itb) ? (itb - sc_snp.pos0) : (sc_snp.pos0 >= ite ? (sc_snp.pos0 - ite + 1) : 0);
                    if (dm < best_d) { best_d = dm; best_ind = static_cast<int>(ii); best_tb = itb; best_te = ite; }
                }
                if (best_ind < 0) continue;
                const auto& ind = cands[best_ind];
                int64_t c_lo = std::min({sc_snp.pos0, best_tb, ind.pos0});
                int64_t c_hi = std::max(sc_snp.pos0 + 1, best_te);
                int64_t env_beg = std::max<int64_t>(win_beg, c_lo - 17);
                int64_t env_end = std::min<int64_t>(win_end, c_hi + 17);
                if (env_end - env_beg < 20 || env_end - env_beg > 160) continue;
                std::string h_ref = ref.substr(env_beg - win_beg, env_end - env_beg);
                for (char& c : h_ref) c = std::toupper(static_cast<unsigned char>(c));
                size_t rp_ind = static_cast<size_t>(ind.pos0 - env_beg);
                size_t rp_snp = static_cast<size_t>(sc_snp.pos0 - env_beg);
                if (rp_ind + ind.ref_s.size() > h_ref.size() || rp_snp >= h_ref.size()) continue;
                std::string h_ind_only = h_ref.substr(0, rp_ind) + ind.alt1_s + h_ref.substr(rp_ind + ind.ref_s.size());
                std::string h_snp_only = h_ref; h_snp_only[rp_snp] = sc_snp.alt1_s[0];
                // Mirror-symmetric h_both: test BOTH left-aligned and right-aligned indel + SNP placements
                // (when a SNP sits inside a homopolymer/STR tract, left- and right-aligned indels are exact RC mirrors!).
                std::string h_both = h_ind_only;
                if (sc_snp.pos0 <= ind.pos0) h_both[rp_snp] = sc_snp.alt1_s[0];
                else if (sc_snp.pos0 >= ind.pos0 + static_cast<int64_t>(ind.ref_s.size())) {
                    int64_t adj = static_cast<int64_t>(rp_snp) + (static_cast<int64_t>(ind.alt1_s.size()) - static_cast<int64_t>(ind.ref_s.size()));
                    if (adj >= 0 && adj < static_cast<int64_t>(h_both.size())) h_both[adj] = sc_snp.alt1_s[0];
                }
                std::string h_both_r;
                if (sc_snp.pos0 >= best_tb && sc_snp.pos0 < best_te) {
                    // Apply indel at the RIGHT end of [best_tb, best_te) (exact RC mirror of left-end indel + SNP!)
                    int64_t dlen_i = static_cast<int64_t>(ind.alt1_s.size()) - static_cast<int64_t>(ind.ref_s.size());
                    size_t te_rel = static_cast<size_t>(best_te - env_beg);
                    if (dlen_i < 0 && te_rel >= static_cast<size_t>(-dlen_i) && te_rel <= h_ref.size()) {
                        size_t rdel_beg = te_rel - static_cast<size_t>(-dlen_i);
                        std::string hr = h_ref.substr(0, rdel_beg) + h_ref.substr(te_rel);
                        if (rp_snp < rdel_beg && rp_snp < hr.size()) { hr[rp_snp] = sc_snp.alt1_s[0]; h_both_r = std::move(hr); }
                    } else if (dlen_i > 0 && te_rel <= h_ref.size()) {
                        std::string ins_m = ind.alt1_s.substr(1);
                        std::string hr = h_ref.substr(0, te_rel) + ins_m + h_ref.substr(te_rel);
                        if (rp_snp < hr.size()) { hr[rp_snp] = sc_snp.alt1_s[0]; h_both_r = std::move(hr); }
                    }
                }
                std::vector<size_t> local_inds;
                for (size_t ii : strong_indels) {
                    if (cands[ii].pos0 >= env_beg + 4 &&
                        cands[ii].pos0 + static_cast<int64_t>(cands[ii].ref_s.size()) <= env_end - 4) {
                        local_inds.push_back(ii);
                    }
                }
                std::string h_multi = h_ind_only;
                if (local_inds.size() >= 2) {
                    std::sort(local_inds.begin(), local_inds.end(), [&](size_t a, size_t b) {
                        return cands[a].pos0 > cands[b].pos0;
                    });
                    std::string tmp_h = h_ref;
                    int64_t last_beg = env_end + 1;
                    for (size_t ii : local_inds) {
                        int64_t ip = cands[ii].pos0;
                        int64_t ie = ip + static_cast<int64_t>(cands[ii].ref_s.size());
                        if (ie <= last_beg) {
                            size_t rp_i = static_cast<size_t>(ip - env_beg);
                            tmp_h = tmp_h.substr(0, rp_i) + cands[ii].alt1_s + tmp_h.substr(rp_i + cands[ii].ref_s.size());
                            last_beg = ip;
                        }
                    }
                    h_multi = std::move(tmp_h);
                }
                RealignWin rw;
                rw.cand_idx = ci; rw.is_snp_check = true;
                rw.core_beg = c_lo; rw.core_end = c_hi; rw.env_beg = env_beg; rw.env_end = env_end;
                rw.rle_ref = rle_encode(h_ref); rw.rle_alt1 = rle_encode(h_ind_only);
                rw.rle_alt2 = rle_encode(h_snp_only); rw.rle_both = rle_encode(h_both);
                if (h_multi != h_ind_only) { rw.rle_nbr_hi = rle_encode(h_multi); rw.has_nbr_hi = true; }
                if (!h_both_r.empty() && h_both_r != h_both) { rw.rle_nbr_lo = rle_encode(h_both_r); rw.has_nbr_lo = true; }
                rwins.push_back(std::move(rw));
            }
        }

        if (!rwins.empty()) {
            std::sort(rwins.begin(), rwins.end(), [](const RealignWin& a, const RealignWin& b) {
                return a.core_beg < b.core_beg;
            });
            std::vector<int64_t> max_core_end(rwins.size());
            int64_t running_max = 0;
            for (size_t i = 0; i < rwins.size(); ++i) {
                running_max = std::max(running_max, rwins[i].core_end);
                max_core_end[i] = running_max;
            }

            CigarIndex cidx;
            std::string rslice;
            size_t active_lo = 0;
            for (const bam1_t* rb_ptr : reads_b) {
                uint16_t flg = rb_ptr->core.flag;
                if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                if (rb_ptr->core.qual < STEP1C_MIN_MAPQ || rb_ptr->core.l_qseq <= 0) continue;
                int64_t r_beg = 0, r_end = 0;
                read_clip_span(rb_ptr, rb_ptr->core.pos, bam_endpos(rb_ptr), r_beg, r_end);
                while (active_lo < rwins.size() && max_core_end[active_lo] + 16 < r_beg) ++active_lo;
                if (active_lo >= rwins.size()) break;
                if (rwins[active_lo].core_beg > r_end + 16) continue;
                int st = (flg & BAM_FREVERSE) ? 1 : 0;
                uint32_t re_rid = UINT32_MAX;
                auto pit_re = ptr_to_rid.find(rb_ptr);
                if (pit_re != ptr_to_rid.end()) re_rid = pit_re->second;
                cidx.build(rb_ptr);
                uint8_t re_mq = rb_ptr->core.qual;
                int64_t re_aln_pos = rb_ptr->core.pos;
                int64_t re_aln_end = bam_endpos(rb_ptr);
                const uint8_t* re_qual = bam_get_qual(rb_ptr);
                int re_qlen = rb_ptr->core.l_qseq;
                auto mean_win_bq = [&](int64_t cbeg, int64_t cend) -> uint8_t {
                    int bq_sum = 0, bq_n = 0;
                    int q_lo = std::max(0, static_cast<int>(cbeg - re_aln_pos));
                    int q_hi = std::min(re_qlen, static_cast<int>(cend - re_aln_pos) + 1);
                    for (int jq = q_lo; jq < q_hi; ++jq) if (re_qual[jq] != 255) { bq_sum += re_qual[jq]; ++bq_n; }
                    return (bq_n > 0) ? static_cast<uint8_t>(std::clamp(bq_sum / bq_n, 0, 93)) : 20;
                };

                for (size_t wi_r = active_lo; wi_r < rwins.size(); ++wi_r) {
                    auto& rw = rwins[wi_r];
                    if (rw.core_beg > r_end + 16) break;
                    if (r_beg > rw.core_beg - 6 || r_end < rw.core_end + 6) continue;
                    if (!rw.is_snp_check) {
                        const auto& cl_ref = cands[rw.cand_idx];
                        int8_t obs_cls = 3, obs_hp_oi = -1, obs_has_soft = 0, obs_snp_won = 0;
                        uint8_t obs_clipped = 0;
                        double obs_llr = 0.0;
                        bool force_seq_hmm = (!rw.use_hp_ladder && rw.has_sib) || (rw.has_alt2 && cl_ref.indel_len == cl_ref.alt2_len);
                        int32_t clean_len = force_seq_hmm ? INT32_MIN : read_clean_window_indel_indexed(rb_ptr, cidx, ref, win_beg, rw.env_beg, rw.env_end, rw.core_beg, rw.core_end);
                        if (clean_len != INT32_MIN) {
                            if (rw.use_hp_ladder) {
                                if (rw.is_str_ladder) {
                                    if ((clean_len % cl_ref.str_unit) == 0) {
                                        int du_c = clean_len / cl_ref.str_unit;
                                        if (du_c >= -3 && du_c <= 3) obs_hp_oi = static_cast<int8_t>(3 + du_c);
                                    }
                                } else {
                                    obs_hp_oi = static_cast<int8_t>(std::clamp(3 + clean_len, 0, 6));
                                }
                            }
                            if (clean_len == cl_ref.indel_len) {
                                obs_cls = 1; obs_has_soft = 1; obs_llr = 30.0;
                            } else if (rw.has_alt2 && clean_len == cl_ref.alt2_len) {
                                obs_cls = 2;
                            } else {
                                obs_has_soft = 1; obs_llr = -30.0;
                                obs_cls = (clean_len == 0) ? 0 : 3;
                            }
                        } else {
                            bool is_clipped = (cidx.aln_beg > rw.env_beg || cidx.aln_end < rw.env_end);
                            obs_clipped = is_clipped ? 1 : 0;
                            int cpad = is_clipped ? (rw.max_indel_abs + 12) : 0;
                            if (!extract_read_window_seq_indexed(rb_ptr, cidx, rw.env_beg, rw.env_end, rw.core_beg, rw.core_end, rslice, cpad, true)) continue;
                            auto r_rle = rle_encode(rslice);
                            double ll_r = -1e30, ll_a1 = -1e30, ll_a2 = -1e30, ll_nbr = -1e30;
                            if (rw.use_hp_ladder) {
                                int alt_oi = 3 + (rw.is_str_ladder ? (cl_ref.indel_len / cl_ref.str_unit) : cl_ref.indel_len);
                                int best_oi = 3;
                                double best_v = -1e30;
                                const auto& ladder = is_clipped ? rw.rle_hp_ext : rw.rle_hp;
                                for (int oi = 0; oi < 7; ++oi) {
                                    if (ladder[oi].empty()) continue;
                                    double lv = rle_forward_loglik(r_rle, ladder[oi], cm, st, -1, is_clipped);
                                    if (oi == 3) ll_r = lv;
                                    else if (oi == alt_oi) ll_a1 = lv;
                                    else ll_nbr = std::max(ll_nbr, lv);
                                    if (lv > best_v) { best_v = lv; best_oi = oi; }
                                }
                                if (rw.has_snp && rw.snp_in_hp) {
                                    double ls = rle_forward_loglik(r_rle, is_clipped ? rw.rle_snp_ext : rw.rle_snp, cm, st, -1, is_clipped);
                                    if (ls > best_v + 1e-6) { best_oi = 3; ll_r = std::max(ll_r, ls); }
                                }
                                obs_hp_oi = static_cast<int8_t>(best_oi);
                            } else if (is_clipped) {
                                ll_r  = rle_forward_loglik(r_rle, rw.rle_ref_ext,  cm, st, -1, true);
                                ll_a1 = rle_forward_loglik(r_rle, rw.rle_alt1_ext, cm, st, -1, true);
                                if (rw.has_alt2) ll_a2 = rle_forward_loglik(r_rle, rw.rle_alt2_ext, cm, st, -1, true);
                                if (rw.has_snp) {
                                    double ls = rle_forward_loglik(r_rle, rw.rle_snp_ext, cm, st, -1, true);
                                    if (ls > std::max(ll_r, ll_a1) + 1e-6) obs_snp_won = 1;
                                    ll_r = std::max(ll_r, ls);
                                }
                                if (rw.has_alt1_snp) ll_a1 = std::max(ll_a1, rle_forward_loglik(r_rle, rw.rle_alt1_snp_ext, cm, st, -1, true));
                                if (rw.has_sib) {
                                    ll_r = std::max(ll_r, rle_forward_loglik(r_rle, rw.rle_sib_ext, cm, st, -1, true));
                                    if (rw.has_sib_snp) ll_r = std::max(ll_r, rle_forward_loglik(r_rle, rw.rle_sib_snp_ext, cm, st, -1, true));
                                    if (rw.has_alt1_sib) ll_a1 = std::max(ll_a1, rle_forward_loglik(r_rle, rw.rle_alt1_sib_ext, cm, st, -1, true));
                                }
                            } else {
                                ll_r  = rle_forward_loglik(r_rle, rw.rle_ref,  cm, st, -1, false);
                                ll_a1 = rle_forward_loglik(r_rle, rw.rle_alt1, cm, st, -1, false);
                                if (rw.has_alt2) ll_a2 = rle_forward_loglik(r_rle, rw.rle_alt2, cm, st, -1, false);
                                if (rw.has_nbr_lo) ll_nbr = std::max(ll_nbr, rle_forward_loglik(r_rle, rw.rle_nbr_lo, cm, st, -1, false));
                                if (rw.has_nbr_hi) ll_nbr = std::max(ll_nbr, rle_forward_loglik(r_rle, rw.rle_nbr_hi, cm, st, -1, false));
                                if (rw.has_snp) {
                                    double ls = rle_forward_loglik(r_rle, rw.rle_snp, cm, st, -1, false);
                                    if (ls > std::max(ll_r, ll_a1) + 1e-6) obs_snp_won = 1;
                                    ll_r = std::max(ll_r, ls);
                                }
                                if (rw.has_alt1_snp) ll_a1 = std::max(ll_a1, rle_forward_loglik(r_rle, rw.rle_alt1_snp, cm, st, -1, false));
                                if (rw.has_sib) {
                                    ll_r = std::max(ll_r, rle_forward_loglik(r_rle, rw.rle_sib, cm, st, -1, false));
                                    if (rw.has_sib_snp) ll_r = std::max(ll_r, rle_forward_loglik(r_rle, rw.rle_sib_snp, cm, st, -1, false));
                                    if (rw.has_alt1_sib) ll_a1 = std::max(ll_a1, rle_forward_loglik(r_rle, rw.rle_alt1_sib, cm, st, -1, false));
                                }
                            }
                            double best_ll = std::max({ll_r, ll_a1, ll_a2, ll_nbr});
                            bool a2_won = (rw.has_alt2 && ll_a2 == best_ll && ll_a2 > std::max({ll_r, ll_a1, ll_nbr}) + 1e-6);
                            if (a2_won) {
                                obs_cls = 2;
                            } else {
                                if (!rw.use_hp_ladder && ll_a1 > -1e20 && ll_r > -1e20) {
                                    double ll_ref_comp = (ll_nbr > -1e20) ? std::max(ll_r, ll_nbr) : ll_r;
                                    obs_has_soft = 1;
                                    obs_llr = std::clamp(ll_a1 - ll_ref_comp, -25.0, 25.0);
                                }
                                if (ll_a1 == best_ll && ll_a1 > std::max({ll_r, ll_a2, ll_nbr}) + 1e-6) obs_cls = 1;
                                else if (ll_r == best_ll && ll_r > std::max(ll_a1, ll_a2) + 1e-6) obs_cls = 0;
                            }
                        }
                        if (!cm.is_paired || re_rid == UINT32_MAX) {
                            int rd_u = cidx.query_rel_d(rw.core_beg, rw.core_end);
                            bool ref_d_rec = false;
                            if (st == 0) rw.span_s0++; else rw.span_s1++;
                            if (obs_snp_won) rw.n_snp_wins++;
                            if (rw.use_hp_ladder && obs_hp_oi >= 0) {
                                if (st == 0) rw.hp_hist_s0[obs_hp_oi]++; else rw.hp_hist_s1[obs_hp_oi]++;
                                rw.hp_d_raw[obs_hp_oi].push_back(rd_u);
                                if (obs_hp_oi == 3) {
                                    rw.ref_d_cnt++;
                                    if (rd_u < 5000) rw.ref_d_bin[std::clamp(rd_u / 625, 0, 7)]++;
                                    ref_d_rec = true;
                                }
                                if (re_rid != UINT32_MAX) {
                                    rw.hp_reads[obs_hp_oi].push_back({re_rid, static_cast<uint8_t>(st)});
                                    rw.hp_obs.push_back({re_rid, static_cast<uint8_t>(obs_hp_oi), static_cast<uint8_t>(st)});
                                }
                            }
                            if (obs_cls == 2) {
                                if (st == 0) rw.a2_s0++; else rw.a2_s1++;
                                if (re_rid != UINT32_MAX) rw.a2_reads.push_back(re_rid);
                            } else {
                                if (obs_has_soft) { if (st == 0) rw.soft_s0.add(obs_llr); else rw.soft_s1.add(obs_llr); }
                                if (obs_cls == 1) {
                                    if (st == 0) rw.a1_s0++; else rw.a1_s1++;
                                    rw.a1_d_raw.push_back(rd_u);
                                    if (re_rid != UINT32_MAX) rw.a1_reads.push_back({re_rid, static_cast<uint8_t>(st)});
                                } else if (obs_cls == 0) {
                                    if (!ref_d_rec) {
                                        rw.ref_d_cnt++;
                                        if (rd_u < 5000) rw.ref_d_bin[std::clamp(rd_u / 625, 0, 7)]++;
                                    }
                                    if (st == 0) rw.r_s0++; else rw.r_s1++;
                                }
                            }
                        } else {
                            rw.mate_obs.push_back({re_rid, re_mq, mean_win_bq(rw.core_beg, rw.core_end),
                                static_cast<uint8_t>(st), obs_clipped, obs_cls, obs_hp_oi, obs_has_soft, obs_snp_won,
                                re_aln_pos, re_aln_end, cidx.query_rel_d(rw.core_beg, rw.core_end), obs_llr});
                        }
                    } else {
                        if (!extract_read_window_seq_indexed(rb_ptr, cidx, rw.env_beg, rw.env_end, rw.core_beg, rw.core_end, rslice)) continue;
                        auto r_rle = rle_encode(rslice);
                        double lr = rle_forward_loglik(r_rle, rw.rle_ref,  cm, st, -1, false);
                        double li = rle_forward_loglik(r_rle, rw.rle_alt1, cm, st, -1, false);
                        if (rw.has_nbr_hi) li = std::max(li, rle_forward_loglik(r_rle, rw.rle_nbr_hi, cm, st, -1, false));
                        double ls = rle_forward_loglik(r_rle, rw.rle_alt2, cm, st, -1, false);
                        double lb = rle_forward_loglik(r_rle, rw.rle_both, cm, st, -1, false);
                        if (rw.has_nbr_lo) lb = std::max(lb, rle_forward_loglik(r_rle, rw.rle_nbr_lo, cm, st, -1, false));
                        double best_no_snp = std::max(lr, li);
                        double best_with_snp = std::max(ls, lb);
                        if (best_with_snp > best_no_snp + 1.0) rw.n_need_snp++;
                        else if (li > lr + 1.0 && li >= best_with_snp - 0.5) rw.n_explain_ind++;
                    }
                }
            }

            // Symmetric, molecule-conserving per-molecule consolidation of paired-end STEP 1C observations:
            // Rank mates strictly by evidence (aligned unclipped -> MAPQ -> local BQ; zero R1/R2 or strand preference).
            // Tied agreeing FR pairs conserve EXACT molecule count s0 + s1 == u0 + u1 + t across every counter!
            // Disagreeing aligned mates are omitted as conflicting observations with no fixed mate order.
            for (auto& rw : rwins) {
                if (rw.is_snp_check || rw.mate_obs.empty()) continue;
                using MO = decltype(rw.mate_obs)::value_type;
                std::sort(rw.mate_obs.begin(), rw.mate_obs.end(), [](const MO& a, const MO& b) {
                    if (a.rid != b.rid) return a.rid < b.rid;
                    if (a.is_clipped != b.is_clipped) return a.is_clipped < b.is_clipped;
                    if (a.mapq != b.mapq) return a.mapq > b.mapq;
                    if (a.bq_loc != b.bq_loc) return a.bq_loc > b.bq_loc;
                    if (a.aln_pos != b.aln_pos) return a.aln_pos < b.aln_pos;
                    if (a.aln_end != b.aln_end) return a.aln_end < b.aln_end;
                    if (a.cls != b.cls) return a.cls < b.cls;
                    return a.hp_oi < b.hp_oi;
                });
                int u_a1_0 = 0, u_a1_1 = 0, t_a1 = 0;
                int u_a2_0 = 0, u_a2_1 = 0, t_a2 = 0;
                int u_r_0  = 0, u_r_1  = 0, t_r  = 0;
                int u_o_0  = 0, u_o_1  = 0, t_o  = 0;
                int u_kc_0 = 0, u_kc_1 = 0, t_kc = 0;
                int u_rc_0 = 0, u_rc_1 = 0, t_rc = 0;
                std::array<int, 7> u_hp0{}, u_hp1{}, t_hp{};
                std::vector<float> tied_uncert_llrs;
                int tied_ph_idx = 0;
                size_t mi = 0;
                while (mi < rw.mate_obs.size()) {
                    size_t mj = mi + 1;
                    while (mj < rw.mate_obs.size() && rw.mate_obs[mj].rid == rw.mate_obs[mi].rid) ++mj;
                    bool conflict = false;
                    bool tied_opp_strand = false;
                    bool any_snp_won = (rw.mate_obs[mi].snp_won != 0);
                    double tied_llr = rw.mate_obs[mi].has_soft ? rw.mate_obs[mi].llr_soft : 0.0;
                    int tied_n = rw.mate_obs[mi].has_soft ? 1 : 0;
                    if (mj > mi + 1) {
                        for (size_t mk = mi + 1; mk < mj; ++mk) {
                            if (rw.mate_obs[mi].is_clipped == 0 && rw.mate_obs[mk].is_clipped != 0) continue;
                            if (rw.mate_obs[mk].cls != rw.mate_obs[mi].cls ||
                                (rw.use_hp_ladder && rw.mate_obs[mk].hp_oi != rw.mate_obs[mi].hp_oi)) {
                                conflict = true;
                                break;
                            }
                            if (rw.mate_obs[mk].is_clipped == rw.mate_obs[mi].is_clipped &&
                                rw.mate_obs[mk].mapq == rw.mate_obs[mi].mapq &&
                                rw.mate_obs[mk].bq_loc == rw.mate_obs[mi].bq_loc) {
                                if (rw.mate_obs[mk].st != rw.mate_obs[mi].st) tied_opp_strand = true;
                                if (rw.mate_obs[mk].snp_won) any_snp_won = true;
                                if (rw.mate_obs[mk].has_soft) { tied_llr += rw.mate_obs[mk].llr_soft; ++tied_n; }
                            }
                        }
                    }
                    if (!conflict) {
                        const auto& mo = rw.mate_obs[mi];
                        uint8_t ph_st = tied_opp_strand ? static_cast<uint8_t>((tied_ph_idx++) & 1) : mo.st;
                        if (any_snp_won) rw.n_snp_wins++;
                        bool ref_d_rec = false;
                        if (rw.use_hp_ladder && mo.hp_oi >= 0) {
                            if (tied_opp_strand) t_hp[mo.hp_oi]++;
                            else if (mo.st == 0) u_hp0[mo.hp_oi]++;
                            else                 u_hp1[mo.hp_oi]++;
                            rw.hp_reads[mo.hp_oi].push_back({mo.rid, ph_st});
                            int rd_m = mo.rel_d_q;
                            rw.hp_d_raw[mo.hp_oi].push_back(rd_m);
                            if (mo.hp_oi == 3) {
                                rw.ref_d_cnt++;
                                if (rd_m < 5000) rw.ref_d_bin[std::clamp(rd_m / 625, 0, 7)]++;
                                ref_d_rec = true;
                            }
                            rw.hp_obs.push_back({mo.rid, static_cast<uint8_t>(mo.hp_oi), ph_st});
                        }
                        if (mo.cls == 2) {
                            if (tied_opp_strand) t_a2++; else if (mo.st == 0) u_a2_0++; else u_a2_1++;
                            rw.a2_reads.push_back(mo.rid);
                        } else {
                            if (tied_n > 0) {
                                double avg_llr = tied_llr / static_cast<double>(tied_n);
                                if (tied_opp_strand) {
                                    if (avg_llr >= 20.0) t_kc++;
                                    else if (avg_llr <= -20.0) t_rc++;
                                    else tied_uncert_llrs.push_back(static_cast<float>(avg_llr));
                                } else {
                                    if (avg_llr >= 20.0) { if (mo.st == 0) u_kc_0++; else u_kc_1++; }
                                    else if (avg_llr <= -20.0) { if (mo.st == 0) u_rc_0++; else u_rc_1++; }
                                    else if (mo.st == 0) rw.soft_s0.llrs.push_back(static_cast<float>(avg_llr));
                                    else                 rw.soft_s1.llrs.push_back(static_cast<float>(avg_llr));
                                }
                            }
                            if (mo.cls == 1) {
                                if (tied_opp_strand) t_a1++; else if (mo.st == 0) u_a1_0++; else u_a1_1++;
                                rw.a1_reads.push_back({mo.rid, ph_st});
                                rw.a1_d_raw.push_back(mo.rel_d_q);
                            } else if (mo.cls == 0) {
                                if (!ref_d_rec) {
                                    rw.ref_d_cnt++;
                                    if (mo.rel_d_q < 5000) rw.ref_d_bin[std::clamp(mo.rel_d_q / 625, 0, 7)]++;
                                }
                                if (tied_opp_strand) t_r++; else if (mo.st == 0) u_r_0++; else u_r_1++;
                            } else {
                                if (tied_opp_strand) t_o++; else if (mo.st == 0) u_o_0++; else u_o_1++;
                            }
                        }
                    }
                    mi = mj;
                }
                // Conserve EXACT molecule count across all allele classes AND span (a1 + r + a2 + other == span EXACTLY!)
                int c_a1_0 = 0, c_a1_1 = 0, c_a2_0 = 0, c_a2_1 = 0, c_r_0 = 0, c_r_1 = 0, c_o_0 = 0, c_o_1 = 0;
                conserve_pair_split(u_a1_0, u_a1_1, t_a1, c_a1_0, c_a1_1, false);
                conserve_pair_split(u_r_0,  u_r_1,  t_r,  c_r_0,  c_r_1,  true);
                conserve_pair_split(u_a2_0, u_a2_1, t_a2, c_a2_0, c_a2_1, false);
                conserve_pair_split(u_o_0,  u_o_1,  t_o,  c_o_0,  c_o_1,  true);
                rw.a1_s0   += c_a1_0; rw.a1_s1   += c_a1_1;
                rw.a2_s0   += c_a2_0; rw.a2_s1   += c_a2_1;
                rw.r_s0    += c_r_0;  rw.r_s1    += c_r_1;
                rw.span_s0 += c_a1_0 + c_a2_0 + c_r_0 + c_o_0;
                rw.span_s1 += c_a1_1 + c_a2_1 + c_r_1 + c_o_1;
                int kc0 = 0, kc1 = 0, rc0 = 0, rc1 = 0;
                conserve_pair_split(u_kc_0, u_kc_1, t_kc, kc0, kc1, false);
                conserve_pair_split(u_rc_0, u_rc_1, t_rc, rc0, rc1, true);
                rw.soft_s0.k_cert += kc0; rw.soft_s1.k_cert += kc1;
                rw.soft_s0.r_cert += rc0; rw.soft_s1.r_cert += rc1;
                if (!tied_uncert_llrs.empty()) {
                    std::sort(tied_uncert_llrs.begin(), tied_uncert_llrs.end(), std::greater<float>());
                    size_t n_pairs = tied_uncert_llrs.size() / 2;
                    for (size_t k = 0; k < n_pairs; ++k) {
                        float v = 0.5f * (tied_uncert_llrs[2 * k] + tied_uncert_llrs[2 * k + 1]);
                        rw.soft_s0.llrs.push_back(v);
                        rw.soft_s1.llrs.push_back(v);
                    }
                    if ((tied_uncert_llrs.size() & 1) != 0) {
                        float last_v = tied_uncert_llrs.back();
                        if (rw.soft_s0.total() < rw.soft_s1.total()) rw.soft_s0.llrs.push_back(last_v);
                        else if (rw.soft_s1.total() < rw.soft_s0.total()) rw.soft_s1.llrs.push_back(last_v);
                        else rw.soft_s0.llrs.push_back(last_v);
                    }
                }
                if (rw.use_hp_ladder) {
                    for (int o = 0; o < 7; ++o) {
                        int h0 = 0, h1 = 0;
                        conserve_pair_split(u_hp0[o], u_hp1[o], t_hp[o], h0, h1, (o & 1) != 0);
                        rw.hp_hist_s0[o] += h0;
                        rw.hp_hist_s1[o] += h1;
                    }
                }
            }

            // Uniform monotone realignment commit across all loci!
            for (const auto& rw : rwins) {
                auto& cl = cands[rw.cand_idx];
                if (!rw.is_snp_check) {
                    int a1_new = rw.a1_s0 + rw.a1_s1;
                    int tot_span = rw.span_s0 + rw.span_s1;
                    int hn_hp = 0;
                    if (rw.use_hp_ladder) {
                        for (int o = 0; o < 7; ++o) hn_hp += rw.hp_hist_s0[o] + rw.hp_hist_s1[o];
                    }
                    if (tot_span >= 2 && (a1_new >= 2 || (rw.use_hp_ladder && hn_hp >= 6))) {
                        cl.k0 = rw.a1_s0; cl.k1 = rw.a1_s1;
                        // Full spanning denominator (minus alt2 when multiallelic) prevents inflating slippage AF!
                        cl.n0 = std::max(rw.a1_s0, rw.span_s0 - (rw.has_alt2 ? rw.a2_s0 : 0));
                        cl.n1 = std::max(rw.a1_s1, rw.span_s1 - (rw.has_alt2 ? rw.a2_s1 : 0));
                        cl.dp = tot_span;
                        cl.n_ref_realigned = rw.r_s0 + rw.r_s1;
                        if (rw.has_alt2) { cl.k2_0 = rw.a2_s0; cl.k2_1 = rw.a2_s1; }
                        cl.alt_reads = rw.a1_reads;
                        cl.alt_d_raw = rw.a1_d_raw;
                        cl.ref_d_cnt_1c = rw.ref_d_cnt;
                        for (int bi = 0; bi < 8; ++bi) cl.ref_d_bin_1c[bi] = rw.ref_d_bin[bi];
                        if (rw.has_alt2) cl.alt2_reads = rw.a2_reads;
                        if (!rw.use_hp_ladder && (rw.soft_s0.total() + rw.soft_s1.total()) >= 6) {
                            cl.has_soft_counts = true;
                            cl.soft_s0 = rw.soft_s0;
                            cl.soft_s1 = rw.soft_s1;
                        }
                        if (rw.use_hp_ladder && hn_hp >= 6) {
                            cl.has_hp_hist = true;
                            cl.is_str_dm = rw.is_str_ladder;
                            cl.hp_hist_s0 = rw.hp_hist_s0;
                            cl.hp_hist_s1 = rw.hp_hist_s1;
                            cl.hp_obs = rw.hp_obs;
                            const int dm_su = cl.is_str_dm ? cl.str_unit : 1;
                            const int dm_len = cl.is_str_dm ? cl.str_copies : cl.pure_hp_len;
                            double kh0 = cl.is_str_dm
                                ? 0.5 * (cm.kappa_del_str[0][str_bucket(cl.str_copies)] + cm.kappa_ins_str[0][str_bucket(cl.str_copies)])
                                : cm.kappa_rl_at(0, cl.pure_hp_len, cl.hp_base);
                            double kh1 = cl.is_str_dm
                                ? 0.5 * (cm.kappa_del_str[1][str_bucket(cl.str_copies)] + cm.kappa_ins_str[1][str_bucket(cl.str_copies)])
                                : cm.kappa_rl_at(1, cl.pure_hp_len, cl.hp_base);
                            static constexpr std::array<double, 7> PH_ZERO = {0, 0, 0, 0, 0, 0, 0};
                            auto hres = score_hp_dm_diploid(rw.hp_hist_s0, rw.hp_hist_s1, cm, dm_len, cl.hp_base,
                                                            kh0, kh1, 0.0, cm.log_pi_art_ratio, 0.0, 0.0, PH_ZERO, 7.0, chrom_ploidy,
                                                            nullptr, nullptr, dm_su);
                            size_t wi_c = static_cast<size_t>(cl.pos0 - win_beg);
                            auto make_hp_ra = [&](int d, std::string& ra_o, std::string& aa_o) -> bool {
                                if (d == 0 || wi_c + 1 + static_cast<size_t>(dm_su) > W) return false;
                                char anc = std::toupper(static_cast<unsigned char>(ref[wi_c]));
                                std::string motif(static_cast<size_t>(dm_su), 'N');
                                for (int k = 0; k < dm_su; ++k) motif[k] = static_cast<char>(std::toupper(static_cast<unsigned char>(ref[wi_c + 1 + k])));
                                if (d > 0) {
                                    ra_o = std::string(1, anc);
                                    aa_o = ra_o;
                                    for (int c = 0; c < d; ++c) aa_o += motif;
                                } else {
                                    int rm = -d;
                                    int max_rm = cl.is_str_dm ? (cl.str_copies - 1) : cl.pure_hp_len;
                                    size_t rm_bp = static_cast<size_t>(rm * dm_su);
                                    if (rm > max_rm || wi_c + 1 + rm_bp > W) return false;
                                    ra_o = std::string(1, anc);
                                    for (int c = 0; c < rm; ++c) ra_o += motif;
                                    aa_o = std::string(1, anc);
                                }
                                return true;
                            };
                            std::string nr1, na1;
                            if (hres.d1 != 0 && make_hp_ra(hres.d1, nr1, na1)) {
                                int oi1 = 3 + hres.d1;
                                cl.indel_len = hres.d1 * dm_su;
                                cl.ref_s = std::move(nr1);
                                cl.alt1_s = std::move(na1);
                                cl.k0 = rw.hp_hist_s0[oi1];
                                cl.k1 = rw.hp_hist_s1[oi1];
                                int sn0 = 0, sn1 = 0;
                                for (int o = 0; o < 7; ++o) { sn0 += rw.hp_hist_s0[o]; sn1 += rw.hp_hist_s1[o]; }
                                cl.n0 = std::max(cl.k0, sn0);
                                cl.n1 = std::max(cl.k1, sn1);
                                cl.dp = sn0 + sn1;
                                cl.n_ref_realigned = rw.hp_hist_s0[3] + rw.hp_hist_s1[3];
                                cl.alt_reads = rw.hp_reads[oi1];
                                cl.alt_d_raw = rw.hp_d_raw[oi1];
                                cl.ref_d_cnt_1c = rw.ref_d_cnt;
                                for (int bi = 0; bi < 8; ++bi) cl.ref_d_bin_1c[bi] = rw.ref_d_bin[bi];
                                cl.e0 = cl.is_str_dm ? cm.str_indel_err(0, cl.str_copies, cl.indel_len, dm_su) : cm.indel_err(0, cl.pure_hp_len, cl.indel_len, true, cl.hp_base);
                                cl.e1 = cl.is_str_dm ? cm.str_indel_err(1, cl.str_copies, cl.indel_len, dm_su) : cm.indel_err(1, cl.pure_hp_len, cl.indel_len, true, cl.hp_base);
                                cl.kappa0 = cl.is_str_dm ? cm.str_indel_kappa(0, cl.str_copies, cl.indel_len) : cm.indel_kappa(0, cl.pure_hp_len, cl.indel_len, cl.hp_base);
                                cl.kappa1 = cl.is_str_dm ? cm.str_indel_kappa(1, cl.str_copies, cl.indel_len) : cm.indel_kappa(1, cl.pure_hp_len, cl.indel_len, cl.hp_base);
                                int best_d2 = 0, best_c2 = 1;
                                for (int oi = 0; oi < 7; ++oi) {
                                    int d = oi - 3;
                                    if (d == 0 || d == hres.d1) continue;
                                    int cc2 = rw.hp_hist_s0[oi] + rw.hp_hist_s1[oi];
                                    if (cc2 > best_c2) { best_c2 = cc2; best_d2 = d; }
                                }
                                std::string nr2, na2;
                                if (best_d2 != 0 && make_hp_ra(best_d2, nr2, na2)) {
                                    hres.d2 = best_d2;
                                    int oi2 = 3 + hres.d2;
                                    std::string mr = cl.ref_s, m1 = cl.alt1_s, m2 = na2;
                                    if (nr2.size() > mr.size()) {
                                        std::string ps = nr2.substr(mr.size());
                                        mr += ps; m1 += ps;
                                    } else if (mr.size() > nr2.size()) {
                                        m2 += mr.substr(nr2.size());
                                    }
                                    cl.alt2_len = hres.d2 * dm_su;
                                    cl.alt2_pure_hp = !cl.is_str_dm;
                                    cl.ma_ref_s = std::move(mr);
                                    cl.ma_alt1_s = std::move(m1);
                                    cl.ma_alt2_s = std::move(m2);
                                    cl.k2_0 = rw.hp_hist_s0[oi2];
                                    cl.k2_1 = rw.hp_hist_s1[oi2];
                                    cl.alt2_reads.clear();
                                    for (const auto& pr2 : rw.hp_reads[oi2]) cl.alt2_reads.push_back(pr2.first);
                                } else {
                                    cl.alt2_len = 0; cl.ma_ref_s.clear(); cl.ma_alt1_s.clear(); cl.ma_alt2_s.clear();
                                    cl.k2_0 = 0; cl.k2_1 = 0; cl.alt2_reads.clear();
                                }
                            }
                        }
                        // If a nearby SNP is supported by reads and creates a longer homopolymer (e.g. C A C -> C3),
                        // evaluate the null slippage rate against that effective homopolymer length (L_eff), not L_ref!
                        if (!cl.has_hp_hist && rw.has_snp && rw.snp_hp_len > cl.pure_hp_len &&
                            rw.n_snp_wins >= 3 && rw.n_snp_wins * 5 >= std::max(1, a1_new) &&
                            std::abs(cl.indel_len) == 1) {
                            int leff = rw.snp_hp_len;
                            int hb_e = rw.snp_hp_base;
                            cl.e0 = std::max(cl.e0, cm.indel_err(0, leff, cl.indel_len, true, hb_e));
                            cl.e1 = std::max(cl.e1, cm.indel_err(1, leff, cl.indel_len, true, hb_e));
                            cl.kappa0 = std::min(cl.kappa0, cm.indel_kappa(0, leff, cl.indel_len, hb_e));
                            cl.kappa1 = std::min(cl.kappa1, cm.indel_kappa(1, leff, cl.indel_len, hb_e));
                        }
                        if (cl.hp_repeat_len > 5 || cl.str_copies >= 3 || cl.is_assembled) {
                            cl.is_strong_het = false;
                        } else if (cl.has_hp_hist) {
                            double kh0 = cm.kappa_rl_at(0, cl.pure_hp_len, cl.hp_base);
                            double kh1 = cm.kappa_rl_at(1, cl.pure_hp_len, cl.hp_base);
                            static constexpr std::array<double, 7> PH_ZERO = {0, 0, 0, 0, 0, 0, 0};
                            auto hr_sh = score_hp_dm_diploid(cl.hp_hist_s0, cl.hp_hist_s1, cm, cl.pure_hp_len, cl.hp_base,
                                                             kh0, kh1, 0.0, cm.log_pi_art_ratio, 0.0, cl.log_paralog_pen,
                                                             PH_ZERO, 7.0, chrom_ploidy);
                            int k_tot = cl.k0 + cl.k1;
                            cl.is_strong_het = (hr_sh.sc.best_gt == 1 && hr_sh.sc.log_bf_net >= 12.0 && cl.mq_alt >= 25.0 &&
                                                std::min(k_tot, (cl.n0 + cl.n1) - k_tot) >= 3);
                        } else {
                            double p_slip_hp = cl.is_pure_hp ? cm.hp_slip_rate(cl.hp_repeat_len) : 0.0;
                            double e_hom_r = cm.indel_hom_err(cl.e0, cl.e1, p_slip_hp, cl.indel_len);
                            double hb_r = cm.indel_het_bias(cl.indel_len);
                            auto sc_r = cl.has_soft_counts
                                ? score_biallelic_locus_soft(
                                    cl.soft_s0, cl.soft_s1, cl.e0, cl.kappa0, cl.e1, cl.kappa1,
                                    cm.log_pi_art_ratio, cl.log_paralog_pen, 0.0, e_hom_r, hb_r,
                                    cm.k_het_emp, cm.k_hom_emp, 7.0, chrom_ploidy)
                                : score_biallelic_locus(
                                    cl.k0, cl.n0, cl.k1, cl.n1, cl.e0, cl.kappa0, cl.e1, cl.kappa1,
                                    cm.log_pi_art_ratio, 0.0, cl.log_paralog_pen, CavityCounts{}, e_hom_r, false, hb_r,
                                    true, cm.k_het_emp, cm.k_hom_emp, 7.0, chrom_ploidy);
                            cl.is_strong_het = (sc_r.best_gt == 1 && sc_r.log_bf_net >= 12.0 && cl.mq_alt >= 25.0 &&
                                                std::min(a1_new, (cl.n0 + cl.n1) - a1_new) >= 3);
                        }
                        cl.realigned = true;
                    }
                } else {
                    if (rw.n_explain_ind >= 4 && rw.n_need_snp <= 2 && rw.n_need_snp * 4 < rw.n_explain_ind) {
                        cl.realign_suppressed = true;
                    }
                }
            }
        }
    }


    };

    // Partition small_indels + clip_obs into mirror-invariant local connected components [cb, ce).
    struct ActiveEv { int64_t lo, hi; };
    std::vector<ActiveEv> act_evs;
    act_evs.reserve(small_indels.size() + clip_obs.size());
    for (const auto& ev : raw_indel_evs) {
        act_evs.push_back({ev.first, ev.second});
    }
    for (const auto& co : clip_obs) {
        if (co.pos0 < win_beg || co.pos0 >= win_end) continue;
        act_evs.push_back({co.pos0, co.pos0 + 1});
    }
    if (!act_evs.empty()) {
        std::sort(act_evs.begin(), act_evs.end(), [](const ActiveEv& a, const ActiveEv& b) {
            return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
        });

        struct ActiveComp {
            int64_t ev_lo, ev_hi;
            int64_t cb, ce;
            int n_ev;
            std::vector<ClipObs> clips;
            std::vector<size_t> snp_cands;
        };
        std::vector<ActiveComp> comps;
        for (size_t i = 0; i < act_evs.size(); ) {
            int64_t lo = act_evs[i].lo, hi = act_evs[i].hi;
            int cnt = 1;
            size_t j = i + 1;
            while (j < act_evs.size() && act_evs[j].lo <= hi + 140) {
                if (act_evs[j].hi > hi) hi = act_evs[j].hi;
                ++cnt; ++j;
            }
            if (cnt >= 2 && hi >= core_beg - 60 && lo <= core_end + 60) {
                int64_t cb = std::max<int64_t>(win_beg, lo - 110);
                int64_t ce = std::min<int64_t>(win_end, hi + 110);
                if (!comps.empty() && cb <= comps.back().ce) {
                    comps.back().ev_hi = std::max(comps.back().ev_hi, hi);
                    comps.back().ce = std::max(comps.back().ce, ce);
                    comps.back().n_ev += cnt;
                } else {
                    comps.push_back({lo, hi, cb, ce, cnt, {}, {}});
                }
            }
            i = j;
        }
        if (!comps.empty()) {
            // Distribute small_indels, clip_obs, and SNP cands into their owning active component

            for (const auto& co : clip_obs) {
                auto it = std::upper_bound(comps.begin(), comps.end(), co.pos0, [](int64_t v, const ActiveComp& c) { return v < c.cb; });
                if (it != comps.begin()) {
                    --it;
                    if (co.pos0 >= it->cb && co.pos0 < it->ce) it->clips.push_back(co);
                }
            }
            size_t n_orig_snps = cands.size();
            for (size_t ci = 0; ci < n_orig_snps; ++ci) {
                if (cands[ci].is_indel) continue;
                int64_t sp0 = cands[ci].pos0;
                auto it = std::upper_bound(comps.begin(), comps.end(), sp0, [](int64_t v, const ActiveComp& c) { return v < c.cb; });
                if (it != comps.begin()) {
                    --it;
                    if (sp0 >= it->cb && sp0 < it->ce) it->snp_cands.push_back(ci);
                }
            }
            const ChannelModel cm_rc = mirror_channel(cm);


            struct StreamRead { int64_t rb, re; uint64_t sh_full; uint32_t rid; Bam1Ptr b; };
            std::vector<StreamRead> active_reads;

            // Process one active component in its unique canonical orientation min(ref_c, rc(ref_c))
            // directly from the sliding-window buffer (uniform fragment-hash thinning, O(1-component) RAM).
            auto process_comp = [&](ActiveComp& comp, int64_t next_cb_opt) {
                int64_t cb = comp.cb, ce = comp.ce;
                size_t CL = static_cast<size_t>(ce - cb);
                if (CL < 20) return;
                std::string ref_c = ref.substr(static_cast<size_t>(cb - win_beg), CL);
                for (char& ch : ref_c) ch = std::toupper(static_cast<unsigned char>(ch));
                std::string ref_c_rc = rc_dna_str(ref_c);
                bool flip = (ref_c_rc < ref_c);

                const std::string& ref_use = flip ? ref_c_rc : ref_c;
                const ChannelModel& cm_use = flip ? cm_rc : cm;
                auto hp_c = compute_hp_lengths(ref_use);

                double comp_thin_f = 1.0;

                static constexpr int64_t COMP_OFFSET = 10000000LL;
                std::vector<StreamRead*> ov_sr;
                for (auto& sr : active_reads) {
                    if (!sr.b || sr.re + 16 < cb || sr.rb > ce + 16) continue;
                    ov_sr.push_back(&sr);
                }
                std::vector<const bam1_t*> ov_raw;
                ov_raw.reserve(ov_sr.size());
                // Deterministic, RC-symmetric, read-order-invariant uniform fragment-hash thinning on
                // collapsed satellites / ultra-deep islands (never position-truncates deep contigs like chrM!).
                const size_t sat_dp_c = static_cast<size_t>(std::llround(8.0 * std::max(75.0, cm.median_depth)));
                const size_t comp_cap = std::max<size_t>(sat_dp_c + 64, static_cast<size_t>(ce - cb) * sat_dp_c / 150);
                std::shared_ptr<std::vector<uint32_t>> comp_kept;
                std::vector<uint32_t> ov_rids;
                ov_rids.reserve(ov_sr.size());
                if (ov_sr.size() > comp_cap) {
                    comp_thin_f = static_cast<double>(comp_cap) / static_cast<double>(ov_sr.size());
                    struct ThinKey { uint64_t qh, sh; const bam1_t* b; uint32_t rid; };
                    std::vector<ThinKey> keyed;
                    keyed.reserve(ov_sr.size());
                    for (StreamRead* srp : ov_sr) {
                        const bam1_t* b = srp->b.get();
                        const char* qn = bam_get_qname(b);
                        uint64_t qh = 1469598103934665603ULL;
                        for (const unsigned char* p_q = reinterpret_cast<const unsigned char*>(qn); *p_q; ++p_q) {
                            qh ^= *p_q; qh *= 1099511628211ULL;
                        }
                        keyed.push_back({qh, srp->sh_full, b, srp->rid});
                    }
                    std::nth_element(keyed.begin(), keyed.begin() + comp_cap, keyed.end(),
                        [](const ThinKey& a, const ThinKey& b) {
                            if (a.qh != b.qh) return a.qh < b.qh;
                            if (a.sh != b.sh) return a.sh < b.sh;
                            int qc = std::strcmp(bam_get_qname(a.b), bam_get_qname(b.b));
                            if (qc != 0) return qc < 0;
                            return a.b->core.qual > b.b->core.qual;
                        });
                    ov_raw.resize(comp_cap);
                    ov_rids.resize(comp_cap);
                    comp_kept = std::make_shared<std::vector<uint32_t>>();
                    comp_kept->reserve(comp_cap);
                    for (size_t i = 0; i < comp_cap; ++i) {
                        ov_raw[i] = keyed[i].b;
                        ov_rids[i] = keyed[i].rid;
                        if (keyed[i].rid != UINT32_MAX) comp_kept->push_back(keyed[i].rid);
                    }
                    std::sort(comp_kept->begin(), comp_kept->end());
                    comp_kept->erase(std::unique(comp_kept->begin(), comp_kept->end()), comp_kept->end());
                } else {
                    for (StreamRead* srp : ov_sr) { ov_raw.push_back(srp->b.get()); ov_rids.push_back(srp->rid); }
                }
                std::vector<Bam1Ptr> proj_reads;
                proj_reads.reserve(ov_raw.size());
                std::unordered_map<const bam1_t*, uint32_t> ptr_to_rid;
                ptr_to_rid.reserve(ov_raw.size());
                // Move/free expired active_reads as proj_reads is built so active_reads & proj_reads never coexist in RAM!
                std::unordered_map<const bam1_t*, StreamRead*> exp_map;
                if (next_cb_opt > 0) {
                    exp_map.reserve(ov_sr.size());
                    for (StreamRead* srp : ov_sr) {
                        if (srp->re + 16 < next_cb_opt) exp_map[srp->b.get()] = srp;
                    }
                }
                for (size_t oi = 0; oi < ov_raw.size(); ++oi) {
                    const bam1_t* b = ov_raw[oi];
                    auto eit = exp_map.find(b);
                    if (eit != exp_map.end() && !flip) {
                        Bam1Ptr moved = std::move(eit->second->b);
                        moved->core.pos = COMP_OFFSET + (moved->core.pos - cb);
                        moved->core.tid = 0; moved->core.mtid = -1; moved->core.mpos = -1; moved->core.isize = 0;
                        ptr_to_rid.emplace(moved.get(), ov_rids[oi]);
                        proj_reads.push_back(std::move(moved));
                    } else {
                        Bam1Ptr pr = project_bam1_to_comp(b, cb, ce, flip, COMP_OFFSET);
                        ptr_to_rid.emplace(pr.get(), ov_rids[oi]);
                        proj_reads.push_back(std::move(pr));
                        if (eit != exp_map.end()) eit->second->b.reset();
                    }
                }
                std::vector<const bam1_t*> read_ptrs;
                read_ptrs.reserve(proj_reads.size());
                for (const auto& rp : proj_reads) read_ptrs.push_back(rp.get());
                std::sort(read_ptrs.begin(), read_ptrs.end(), [](const bam1_t* a, const bam1_t* b) {
                    if (a->core.pos != b->core.pos) return a->core.pos < b->core.pos;
                    int qc = std::strcmp(bam_get_qname(a), bam_get_qname(b));
                    if (qc != 0) return qc < 0;
                    if (a->core.qual != b->core.qual) return a->core.qual > b->core.qual;
                    return a->core.flag < b->core.flag;
                });

                // Extract small_indels + compound-gap merge directly in the canonical orientation from `read_ptrs`!
                // Guarantees bit-identical indels_c (and overlapping-mate conflict filtering!) on FWD and RC!
                std::vector<IndelObs> indels_c;
                indels_c.reserve(64);
                struct LocalMateInd {
                    int64_t aln_pos, aln_end;
                    uint8_t mapq;
                    std::vector<IndelObs> inds;
                };
                std::unordered_map<uint32_t, LocalMateInd> local_ov;
                auto flush_local_pair = [&](const LocalMateInd& mA, const LocalMateInd& mB) {
                    auto emit_ok = [&](const std::vector<IndelObs>& src, const LocalMateInd& oth) {
                        for (const auto& io : src) {
                            if (oth.mapq >= STEP1C_MIN_MAPQ && io.pos0 >= oth.aln_pos + 4 && io.pos0 < oth.aln_end - 4) {
                                bool has_g = false;
                                for (const auto& oio : oth.inds) if (std::abs(oio.pos0 - io.pos0) <= 12) { has_g = true; break; }
                                if (!has_g) continue;
                            }
                            indels_c.push_back(io);
                        }
                    };
                    emit_ok(mA.inds, mB);
                    emit_ok(mB.inds, mA);
                };
                struct TmpGap { int64_t pos0; int32_t len; std::string seq; int d_raw; bool in_span; uint8_t bq_loc; };
                std::vector<TmpGap> lgaps;
                for (const bam1_t* rb_c : read_ptrs) {
                    uint16_t flg = rb_c->core.flag;
                    int qlen = rb_c->core.l_qseq;
                    uint8_t mq = rb_c->core.qual;
                    if (qlen <= 0 || mq == 0) continue;
                    int st_c = (flg & BAM_FREVERSE) ? 1 : 0;
                    uint32_t rid_c = UINT32_MAX;
                    auto pit_c = ptr_to_rid.find(rb_c);
                    if (pit_c != ptr_to_rid.end()) rid_c = pit_c->second;
                    int64_t rpos = rb_c->core.pos;
                    int64_t rend = static_cast<int64_t>(bam_endpos(rb_c));
                    const uint32_t* cig = bam_get_cigar(rb_c);
                    const uint8_t* bseq = bam_get_seq(rb_c);
                    const uint8_t* bqual = bam_get_qual(rb_c);
                    int raw_lh = 0, raw_rh = 0;
                    if (rb_c->core.n_cigar > 0 && bam_cigar_op(cig[0]) == BAM_CHARD_CLIP) raw_lh = bam_cigar_oplen(cig[0]);
                    if (rb_c->core.n_cigar > 1 && bam_cigar_op(cig[rb_c->core.n_cigar - 1]) == BAM_CHARD_CLIP) raw_rh = bam_cigar_oplen(cig[rb_c->core.n_cigar - 1]);
                    int raw_qlen = raw_lh + qlen + raw_rh;
                    int qpos = 0;
                    lgaps.clear();
                    for (uint32_t ck = 0; ck < rb_c->core.n_cigar; ++ck) {
                        int op = bam_cigar_op(cig[ck]);
                        int ol = bam_cigar_oplen(cig[ck]);
                        if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                            rpos += ol; qpos += ol;
                        } else if (op == BAM_CINS) {
                            int64_t anc_p = rpos - 1;
                            if (ol >= 1 && ol < 50 && anc_p >= COMP_OFFSET && anc_p < COMP_OFFSET + static_cast<int64_t>(CL) - 2 && qpos + ol <= qlen) {
                                std::string iseq; iseq.reserve(ol);
                                int bq_sum = 0, bq_n = 0;
                                for (int j = 0; j < ol; ++j) {
                                    iseq.push_back(bam_base2acgtn(bam_seqi(bseq, qpos + j)));
                                    if (bqual[qpos + j] != 255) { bq_sum += bqual[qpos + j]; ++bq_n; }
                                }
                                uint8_t bq_i = (bq_n > 0) ? static_cast<uint8_t>(std::clamp(bq_sum / bq_n, 0, 93)) : 25;
                                int rq = raw_lh + qpos;
                                int d_bp = std::max(0, std::min(rq, raw_qlen - 1 - (rq + ol / 2)));
                                int dr = (raw_qlen > 1) ? static_cast<int>(std::clamp<int64_t>((20000LL * d_bp) / raw_qlen, 0, 10000)) : 5000;
                                bool insp = (anc_p >= rb_c->core.pos + 5 && anc_p < rend - 5);
                                lgaps.push_back({anc_p, ol, std::move(iseq), dr, insp, bq_i});
                            }
                            qpos += ol;
                        } else if (op == BAM_CDEL) {
                            int64_t anc_p = rpos - 1;
                            if (ol >= 1 && ol < 50 && anc_p >= COMP_OFFSET && anc_p + 1 + ol <= COMP_OFFSET + static_cast<int64_t>(CL)) {
                                int bq_sum = 0, bq_n = 0;
                                if (qpos > 0 && bqual[qpos - 1] != 255) { bq_sum += bqual[qpos - 1]; ++bq_n; }
                                if (qpos < qlen && bqual[qpos] != 255) { bq_sum += bqual[qpos]; ++bq_n; }
                                uint8_t bq_d = (bq_n > 0) ? static_cast<uint8_t>(std::clamp(bq_sum / bq_n, 0, 93)) : 25;
                                int rq = raw_lh + qpos;
                                int d_bp = std::max(0, std::min(rq, raw_qlen - 1 - rq));
                                int dr = (raw_qlen > 1) ? static_cast<int>(std::clamp<int64_t>((20000LL * d_bp) / raw_qlen, 0, 10000)) : 5000;
                                bool insp = (anc_p >= rb_c->core.pos + 5 && anc_p + ol < rend - 5);
                                lgaps.push_back({anc_p, -ol, "", dr, insp, bq_d});
                            }
                            rpos += ol;
                        } else if (op == BAM_CSOFT_CLIP) {
                            qpos += ol;
                        } else if (op == BAM_CREF_SKIP) {
                            rpos += ol;
                        }
                    }
                    std::vector<IndelObs> r_inds;
                    for (size_t gi = 0; gi < lgaps.size(); ) {
                        int64_t gpos = lgaps[gi].pos0;
                        int32_t glen = lgaps[gi].len;
                        std::string gseq = lgaps[gi].seq;
                        int gd = lgaps[gi].d_raw;
                        bool ginsp = lgaps[gi].in_span;
                        uint8_t gbq = lgaps[gi].bq_loc;
                        size_t gj = gi + 1;
                        int64_t last_end = gpos + (glen < 0 ? -glen : 0);
                        if (std::abs(glen) >= 15) {
                            while (gj < lgaps.size()) {
                                const auto& nxt = lgaps[gj];
                                bool same_sign = ((glen > 0) == (nxt.len > 0));
                                if (same_sign && std::abs(nxt.len) >= 15 && (nxt.pos0 - last_end) <= 50 &&
                                    std::abs(glen + nxt.len) < 50) {
                                    glen += nxt.len;
                                    if (glen > 0 && gseq.size() + nxt.seq.size() <= 500) gseq += nxt.seq;
                                    last_end = nxt.pos0 + (nxt.len < 0 ? -nxt.len : 0);
                                    ginsp = ginsp && nxt.in_span;
                                    ++gj;
                                } else break;
                            }
                        }
                        if (std::abs(glen) >= 1 && std::abs(glen) < 50) {
                            if (glen > 0 && static_cast<int32_t>(gseq.size()) > glen) gseq.resize(static_cast<size_t>(glen));
                            r_inds.push_back({gpos, glen, std::move(gseq), rid_c, static_cast<uint8_t>(st_c), mq, gbq, gd, 0.0f, ginsp});
                        }
                        gi = gj;
                    }
                    if (cm_use.is_paired && (flg & BAM_FPAIRED) && rid_c != UINT32_MAX) {
                        auto oit = local_ov.find(rid_c);
                        if (oit != local_ov.end()) {
                            LocalMateInd cur_m{rb_c->core.pos, rend, mq, std::move(r_inds)};
                            flush_local_pair(oit->second, cur_m);
                            local_ov.erase(oit);
                        } else {
                            local_ov.emplace(rid_c, LocalMateInd{rb_c->core.pos, rend, mq, std::move(r_inds)});
                        }
                    } else {
                        for (auto& io : r_inds) indels_c.push_back(std::move(io));
                    }
                }
                for (auto& kv : local_ov) {
                    for (auto& io : kv.second.inds) indels_c.push_back(std::move(io));
                }

                std::vector<ClipObs> clips_c;
                clips_c.reserve(comp.clips.size());
                for (const auto& co : comp.clips) {
                    ClipObs x = co;
                    int64_t lp = 0;
                    if (!flip) {
                        lp = co.pos0 - cb;
                    } else {
                        lp = ce - 1 - co.pos0;
                        x.is_left = !co.is_left;
                        x.strand ^= 1;
                        x.seq = rc_dna_str(co.seq);
                    }
                    if (lp >= 0 && lp < static_cast<int64_t>(CL)) {
                        x.pos0 = COMP_OFFSET + lp;
                        clips_c.push_back(std::move(x));
                    }
                }



                std::vector<CandLocus> cands_c;
                cands_c.reserve(comp.snp_cands.size() + 16);
                for (size_t orig_ci : comp.snp_cands) {
                    CandLocus sc = cands[orig_ci];
                    if (!flip) {
                        sc.pos0 = COMP_OFFSET + (sc.pos0 - cb);
                    } else {
                        sc.pos0 = COMP_OFFSET + (ce - 1 - sc.pos0);
                        sc.ref_b = (sc.ref_b >= 0 && sc.ref_b < 4) ? (3 - sc.ref_b) : sc.ref_b;
                        sc.alt1_b = (sc.alt1_b >= 0 && sc.alt1_b < 4) ? (3 - sc.alt1_b) : sc.alt1_b;
                        sc.alt2_b = (sc.alt2_b >= 0 && sc.alt2_b < 4) ? (3 - sc.alt2_b) : sc.alt2_b;
                        sc.ref_s = rc_dna_str(sc.ref_s);
                        sc.alt1_s = rc_dna_str(sc.alt1_s);
                        std::swap(sc.k0, sc.k1); std::swap(sc.n0, sc.n1);
                        std::swap(sc.k2_0, sc.k2_1);
                        std::swap(sc.e0, sc.e1); std::swap(sc.kappa0, sc.kappa1);
                        for (auto& pr : sc.alt_reads) pr.second ^= 1;
                    }
                    cands_c.push_back(std::move(sc));
                }
                size_t n_local_snps = cands_c.size();

                // Run the ONE unified STEP 1B + STEP 1B-ASM + STEP 1C routine in canonical orientation!
                run_indel_realign_block(
                    ref_use, COMP_OFFSET, COMP_OFFSET + static_cast<int64_t>(CL), CL,
                    COMP_OFFSET, COMP_OFFSET + static_cast<int64_t>(CL),
                    cm_use, hp_c, pile, total_dp, static_cast<size_t>(cb - win_beg), flip, comp_thin_f, indels_c, clips_c, read_ptrs, ptr_to_rid, cands_c
                );

                // Propagate SNP-near-indel suppression flags back to the chunk's SNP candidates!
                for (size_t si = 0; si < n_local_snps; ++si) {
                    if (cands_c[si].realign_suppressed) {
                        cands[comp.snp_cands[si]].realign_suppressed = true;
                    }
                }

                // Map emitted indel CandLocus entries back to forward genomic coordinates!
                for (size_t ii = n_local_snps; ii < cands_c.size(); ++ii) {
                    CandLocus cl = std::move(cands_c[ii]);
                    if (!cl.is_indel) continue;
                    cl.kept_rids = comp_kept;
                    cl.pos0 -= COMP_OFFSET;
                    int64_t tb_loc = (cl.tract_beg >= 0) ? (cl.tract_beg - COMP_OFFSET) : (cl.pos0 + 1);
                    int64_t te_loc = (cl.tract_end >= 0) ? (cl.tract_end - COMP_OFFSET) : (cl.pos0 + 2);
                    if (!flip) {
                        cl.pos0 += cb;
                        cl.tract_beg = cb + tb_loc;
                        cl.tract_end = cb + te_loc;
                    } else {
                        auto map_pair = [&](int64_t cp0, const std::string& r_in, const std::string& a_in,
                                            int64_t& out_p0, std::string& out_r, std::string& out_a) -> bool {
                            int64_t f_beg = ce - (cp0 + static_cast<int64_t>(r_in.size()));
                            std::string rf = rc_dna_str(r_in);
                            std::string af = rc_dna_str(a_in);
                            if (f_beg <= win_beg || f_beg + static_cast<int64_t>(rf.size()) > win_end) return false;
                            out_p0 = f_beg - 1;
                            char anc = std::toupper(static_cast<unsigned char>(ref[out_p0 - win_beg]));
                            out_r = std::string(1, anc) + rf;
                            out_a = std::string(1, anc) + af;
                            left_normalize_allele(ref, win_beg, out_p0, out_r, out_a);
                            return true;
                        };
                        int64_t orig_cp0 = cl.pos0;
                        int64_t fp0 = 0; std::string fr_s, fa_s;
                        if (!map_pair(orig_cp0, cl.ref_s, cl.alt1_s, fp0, fr_s, fa_s)) continue;
                        cl.pos0 = fp0;
                        cl.tract_beg = ce - te_loc;
                        cl.tract_end = ce - tb_loc;
                        cl.ref_s = std::move(fr_s);
                        cl.alt1_s = std::move(fa_s);
                        if (!cl.ma_alt2_s.empty()) {
                            int64_t fp1 = 0, fp2 = 0;
                            std::string fr1, fa1, fr2, fa2;
                            if (map_pair(orig_cp0, cl.ma_ref_s, cl.ma_alt1_s, fp1, fr1, fa1) &&
                                map_pair(orig_cp0, cl.ma_ref_s, cl.ma_alt2_s, fp2, fr2, fa2)) {
                                int64_t p_lo = std::min(fp1, fp2);
                                int64_t p_hi = std::max(fp1 + static_cast<int64_t>(fr1.size()), fp2 + static_cast<int64_t>(fr2.size()));
                                if (p_lo >= win_beg && p_hi <= win_end && p_hi - p_lo <= 200) {
                                    std::string r_span = ref.substr(p_lo - win_beg, p_hi - p_lo);
                                    for (char& ch : r_span) ch = std::toupper(static_cast<unsigned char>(ch));
                                    std::string a1_pad = r_span.substr(0, fp1 - p_lo) + fa1 + r_span.substr((fp1 - p_lo) + fr1.size());
                                    std::string a2_pad = r_span.substr(0, fp2 - p_lo) + fa2 + r_span.substr((fp2 - p_lo) + fr2.size());
                                    cl.ma_pos0 = p_lo;
                                    cl.ma_ref_s = std::move(r_span);
                                    cl.ma_alt1_s = std::move(a1_pad);
                                    cl.ma_alt2_s = std::move(a2_pad);
                                } else {
                                    cl.ma_ref_s.clear(); cl.ma_alt1_s.clear(); cl.ma_alt2_s.clear();
                                    cl.k2_0 = 0; cl.k2_1 = 0; cl.alt2_reads.clear();
                                }
                            } else {
                                cl.ma_ref_s.clear(); cl.ma_alt1_s.clear(); cl.ma_alt2_s.clear();
                                cl.k2_0 = 0; cl.k2_1 = 0; cl.alt2_reads.clear();
                            }
                        }
                        std::swap(cl.k0, cl.k1); std::swap(cl.n0, cl.n1);
                        std::swap(cl.k2_0, cl.k2_1);
                        std::swap(cl.e0, cl.e1); std::swap(cl.kappa0, cl.kappa1);
                        std::swap(cl.hp_hist_s0, cl.hp_hist_s1);
                        std::swap(cl.soft_s0, cl.soft_s1);
                        if (cl.hp_base >= 0 && cl.hp_base < 4) cl.hp_base = 3 - cl.hp_base;
                        for (auto& pr : cl.alt_reads) pr.second ^= 1;
                        for (auto& ho : cl.hp_obs) ho.st ^= 1;
                    }
                    // Mirror-invariant chunk ownership via repeat-tract midpoint!
                    int64_t mid2 = cl.tract_beg + cl.tract_end;
                    if (mid2 >= 2 * core_beg && mid2 < 2 * core_end) {
                        cands.push_back(std::move(cl));
                    }
                }
            }; // end process_comp

            // Single sequential BAM scan with O(1-component) sliding-window read eviction (with uniform fragment-hash thinning)
            const int64_t flush_margin = std::max<int64_t>(256, static_cast<int64_t>(cm.mean_rlen) + 64);
            HtsItrPtr it_c(sam_itr_queryi(idx_raw, tid, comps.front().cb, comps.back().ce));
            Bam1Ptr tmp_b(bam_init1());
            int cret = 0;
            size_t c_done = 0;
            while (it_c && (cret = sam_itr_next(fp_raw, it_c.get(), tmp_b.get())) >= 0) {
                uint16_t flg = tmp_b->core.flag;
                if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                if (tmp_b->core.qual == 0 || tmp_b->core.l_qseq <= 0) continue;
                int64_t raw_pos = tmp_b->core.pos;
                while (c_done < comps.size() && raw_pos > comps[c_done].ce + flush_margin) {
                    process_comp(comps[c_done], (c_done + 1 < comps.size()) ? comps[c_done + 1].cb : std::numeric_limits<int64_t>::max() / 4);
                    ++c_done;
                    if (c_done < comps.size()) {
                        int64_t next_cb = comps[c_done].cb;
                        std::erase_if(active_reads, [&](const StreamRead& sr) { return !sr.b || sr.re + 16 < next_cb; });
                        if (active_reads.capacity() > 512 && active_reads.size() * 4 < active_reads.capacity()) active_reads.shrink_to_fit();
                    } else {
                        active_reads.clear();
                    }
                }
                if (c_done >= comps.size()) break;
                int64_t rb = 0, re = 0;
                read_clip_span(tmp_b.get(), raw_pos, bam_endpos(tmp_b.get()), rb, re);
                if (re + 16 < comps[c_done].cb) continue;
                // Only buffer reads that actually overlap at least one remaining component!
                bool overlaps_any = false;
                for (size_t k = c_done; k < comps.size(); ++k) {
                    if (comps[k].cb > re + 16) break;
                    if (rb <= comps[k].ce + 16) { overlaps_any = true; break; }
                }
                if (overlaps_any) {
                    uint32_t sr_rid = UINT32_MAX;
                    if (cm.is_paired || ((tmp_b->core.flag & BAM_FPAIRED) != 0)) {
                        auto qit_s = qname_to_id.find(bam_get_qname(tmp_b.get()));
                        if (qit_s != qname_to_id.end()) sr_rid = qit_s->second;
                    } else {
                        auto uit_s = unpaired_key_to_id.find(make_unpaired_key(tmp_b.get()));
                        if (uit_s != unpaired_key_to_id.end()) sr_rid = uit_s->second;
                    }
                    uint64_t sh_f = canon_seq_hash_bam1(tmp_b.get());
                    active_reads.push_back({rb, re, sh_f, sr_rid, strip_bam1_aux(tmp_b.get())});
                }
            }
            if (cret < -1) throw std::runtime_error("Corrupt or truncated alignment stream during active-component scan");
            while (c_done < comps.size()) {
                process_comp(comps[c_done], (c_done + 1 < comps.size()) ? comps[c_done + 1].cb : std::numeric_limits<int64_t>::max() / 4);
                ++c_done;
                if (c_done < comps.size()) {
                    int64_t next_cb = comps[c_done].cb;
                    std::erase_if(active_reads, [&](const StreamRead& sr) { return !sr.b || sr.re + 16 < next_cb; });
                        if (active_reads.capacity() > 512 && active_reads.size() * 4 < active_reads.capacity()) active_reads.shrink_to_fit();
                } else {
                    active_reads.clear();
                }
            }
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
            if (cands[ci].is_indel) {
                if (cands[ci].tract_beg >= 0 && cands[ci].tract_end > cands[ci].tract_beg) {
                    c_beg[ci] = cands[ci].tract_beg;
                    c_end[ci] = cands[ci].tract_end;
                } else {
                    int64_t re_ci = find_indel_repeat_end(ref, win_beg, cands[ci].pos0, cands[ci].ref_s, cands[ci].alt1_s);
                    c_beg[ci] = cands[ci].pos0 + 1;
                    c_end[ci] = std::max(c_beg[ci] + 1, re_ci);
                }
            } else {
                c_beg[ci] = cands[ci].pos0;
                c_end[ci] = cands[ci].pos0 + 1;
            }
        }
        std::vector<size_t> cand_order(cands.size());
        std::iota(cand_order.begin(), cand_order.end(), 0);
        std::sort(cand_order.begin(), cand_order.end(), [&](size_t a, size_t b) { return c_beg[a] < c_beg[b]; });
        std::vector<int64_t> sorted_pos(cands.size());
        for (size_t i = 0; i < cands.size(); ++i) sorted_pos[i] = c_beg[cand_order[i]];

        std::vector<std::vector<uint32_t>> alt_rids(cands.size());
        for (size_t ci = 0; ci < cands.size(); ++ci) {
            alt_rids[ci].reserve(cands[ci].alt_reads.size());
            for (const auto& pr : cands[ci].alt_reads) alt_rids[ci].push_back(pr.first);
            std::sort(alt_rids[ci].begin(), alt_rids[ci].end());
            alt_rids[ci].erase(std::unique(alt_rids[ci].begin(), alt_rids[ci].end()), alt_rids[ci].end());
        }

        std::vector<PhaseObservation> obs;
        obs.reserve(cands.size() * static_cast<size_t>(std::max(10.0, cm.median_depth)));

        auto scan_mate = [&](uint32_t rid, int64_t p_beg, int64_t p_end, uint8_t st, uint8_t mq, int64_t skip_beg, int64_t skip_end) {
            if (p_beg < 0 || p_end <= p_beg || mq < 10) return;
            auto lo_it = std::lower_bound(sorted_pos.begin(), sorted_pos.end(), p_beg);
            auto hi_it = std::upper_bound(sorted_pos.begin(), sorted_pos.end(), p_end - 1);
            for (auto it_c = lo_it; it_c != hi_it; ++it_c) {
                size_t ci = cand_order[static_cast<size_t>(it_c - sorted_pos.begin())];
                // Require read to span the full symmetric repeat tract [c_beg[ci], c_end[ci])!
                if (p_beg > c_beg[ci] || p_end < c_end[ci]) continue;
                if (skip_beg >= 0 && skip_beg <= c_beg[ci] && skip_end >= c_end[ci]) continue;
                const auto& cl = cands[ci];
                if (cl.kept_rids && !std::binary_search(cl.kept_rids->begin(), cl.kept_rids->end(), rid)) continue;
                bool has_alt = std::binary_search(alt_rids[ci].begin(), alt_rids[ci].end(), rid);
                double e_loc = std::clamp(0.5 * (cl.e0 + cl.e1), 1e-4, 0.25);
                float llr = static_cast<float>(has_alt ? std::min(6.0, std::log((1.0 - e_loc) / e_loc))
                                                       : -std::min(6.0, std::log((1.0 - e_loc) / e_loc)));
                obs.push_back({rid, static_cast<uint32_t>(ci), llr, st, static_cast<uint8_t>(has_alt ? 1 : 0)});
            }
        };

        for (uint32_t rid = 0; rid < reads_meta.size(); ++rid) {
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
        cav = run_cavity_bp(static_cast<uint32_t>(reads_meta.size()), static_cast<uint32_t>(cands.size()), lpos, is_anc, obs);
    }

    // -------------------------------------------------------------------------
    // STEP 3: Final Re-Scoring of All Candidate SNPs & Small Indels
    // -------------------------------------------------------------------------
    for (size_t ci = 0; ci < cands.size(); ++ci) {
        auto& cl = cands[ci];
        if (cl.realign_suppressed) continue;
        if (cl.is_indel && cl.tract_beg >= 0 && cl.tract_end > cl.tract_beg) {
            int64_t mid2 = cl.tract_beg + cl.tract_end;
            if (mid2 < 2 * core_beg || mid2 >= 2 * core_end) continue;
        } else {
            if (cl.pos0 < core_beg || cl.pos0 >= core_end) continue;
        }

        CavityCounts cc;
        int8_t phase = 0;
        int64_t ps_id = -1;
        if (use_cavity && ci < cav.loci.size()) {
            const auto& lc = cav.loci[ci];
            cc.a0 = lc.a0; cc.t0 = lc.t0;
            cc.a1 = lc.a1; cc.t1 = lc.t1;
            cc.a0_w = lc.a0_w; cc.t0_w = lc.t0_w;
            cc.a1_w = lc.a1_w; cc.t1_w = lc.t1_w;
            cc.log_cav_het = lc.log_cav_het;
            cc.log_cav_mos = lc.log_cav_mos;
            cc.within_hap_strand_ok = lc.within_hap_strand_ok;
            phase = lc.phase;
            ps_id = lc.ps_id;
        }

        double e_mq_ind = cl.is_indel ? (0.15 * std::pow(10.0, -0.1 * std::clamp(cl.mq_alt, 0.0, 60.0))) : 0.0;
        double e0_use = std::min(0.45, cl.e0 + e_mq_ind), e1_use = std::min(0.45, cl.e1 + e_mq_ind);
        double k0_use = cl.kappa0, k1_use = cl.kappa1;
        double p_slip_hp = (cl.is_indel && cl.is_pure_hp) ? cm.hp_slip_rate(cl.hp_repeat_len) : 0.0;
        double e_hom = cl.is_indel ? cm.indel_hom_err(e0_use, e1_use, p_slip_hp, cl.indel_len) : cm.e_hom_sub_emp;
        double het_bias = cl.is_indel ? cm.indel_het_bias(cl.indel_len) : 0.0;

        // Cap indel hom-alt dispersion at the strand-mean Pass-0 indel dispersion 0.5*(k0_use+k1_use)
        // (tightens below score_biallelic_locus's per-strand cap whenever kappa0 != kappa1).
        double k_hom_s3 = cl.is_indel ? std::min(cm.k_hom_emp, 0.5 * (k0_use + k1_use)) : cm.k_hom_emp;
        AlleleScore sc = score_biallelic_locus(
            cl.k0, cl.n0, cl.k1, cl.n1,
            e0_use, k0_use, e1_use, k1_use,
            cm.log_pi_art_ratio,
            0.0, cl.log_paralog_pen,
            cc, e_hom, cl.allow_mosaic, het_bias,
            false, cm.k_het_emp, k_hom_s3, 7.0, chrom_ploidy, cl.log_end_bf
        );
        if (cl.is_indel && cl.has_soft_counts && !cl.has_hp_hist) {
            sc = score_biallelic_locus_soft(
                cl.soft_s0, cl.soft_s1,
                e0_use, k0_use, e1_use, k1_use,
                cm.log_pi_art_ratio, cl.log_paralog_pen,
                sc.log_ph_delta, e_hom, het_bias,
                cm.k_het_emp, k_hom_s3, 7.0, chrom_ploidy
            );
        }
        bool is_ma = false;
        bool hp_dm_done = false;
        MultiallelicPL ma_pl;
        const bool str_dm_ok = (cl.has_hp_hist && cl.is_str_dm && cl.str_copies >= 3 && cl.str_unit >= 2 && cl.str_unit <= 6 &&
                                (std::abs(cl.indel_len) % cl.str_unit == 0) && std::abs(cl.indel_len) <= 3 * cl.str_unit &&
                                (cl.ma_alt2_s.empty() || ((std::abs(cl.alt2_len) % cl.str_unit == 0) && std::abs(cl.alt2_len) <= 3 * cl.str_unit)));
        const bool hp_dm_ok = (cl.has_hp_hist && cl.is_pure_hp && (cl.ma_alt2_s.empty() || (cl.alt2_pure_hp && std::abs(cl.alt2_len) <= 3)) &&
                               cl.pure_hp_len >= 3 && std::abs(cl.indel_len) <= 3);
        if (hp_dm_ok || str_dm_ok) {
            const int dm_su = str_dm_ok ? cl.str_unit : 1;
            const int dm_len = str_dm_ok ? cl.str_copies : cl.pure_hp_len;
            const int d1_cur_u = cl.indel_len / dm_su;
            std::array<double, 7> ph_d = {0, 0, 0, 0, 0, 0, 0};
            if (d1_cur_u >= -3 && d1_cur_u <= 3) ph_d[3 + d1_cur_u] = sc.log_ph_delta;
            double kh0 = str_dm_ok
                ? 0.5 * (cm.kappa_del_str[0][str_bucket(cl.str_copies)] + cm.kappa_ins_str[0][str_bucket(cl.str_copies)])
                : cm.kappa_rl_at(0, cl.pure_hp_len, cl.hp_base);
            double kh1 = str_dm_ok
                ? 0.5 * (cm.kappa_del_str[1][str_bucket(cl.str_copies)] + cm.kappa_ins_str[1][str_bucket(cl.str_copies)])
                : cm.kappa_rl_at(1, cl.pure_hp_len, cl.hp_base);
            double e_ind_m = 0.5 * (cm.e_ins_mean[0] + cm.e_ins_mean[1] + cm.e_del_mean[0] + cm.e_del_mean[1]);
            double e_hp_floor = std::min(0.05, e_mq_ind + 0.04 * e_ind_m);
            const bool loo_ph_ok = (use_cavity && !cl.is_strong_het && !cav.read_p_h0.empty() && !cl.hp_obs.empty());
            auto hres = score_hp_dm_diploid(
                cl.hp_hist_s0, cl.hp_hist_s1, cm, dm_len, cl.hp_base,
                kh0, kh1, e_hp_floor, cm.log_pi_art_ratio, 0.0, cl.log_paralog_pen,
                ph_d, 7.0, chrom_ploidy,
                loo_ph_ok ? &cl.hp_obs : nullptr,
                loo_ph_ok ? &cav.read_p_h0 : nullptr,
                dm_su
            );
            sc = hres.sc;
            size_t wi_c = static_cast<size_t>(cl.pos0 - win_beg);
            auto make_hp_ra3 = [&](int d, std::string& ra_o, std::string& aa_o) -> bool {
                if (d == 0 || wi_c + 1 + static_cast<size_t>(dm_su) > W) return false;
                char anc = std::toupper(static_cast<unsigned char>(ref[wi_c]));
                std::string motif(static_cast<size_t>(dm_su), 'N');
                for (int k = 0; k < dm_su; ++k) motif[k] = static_cast<char>(std::toupper(static_cast<unsigned char>(ref[wi_c + 1 + k])));
                if (d > 0) {
                    ra_o = std::string(1, anc);
                    aa_o = ra_o;
                    for (int c = 0; c < d; ++c) aa_o += motif;
                } else {
                    int rm = -d;
                    int max_rm = str_dm_ok ? (cl.str_copies - 1) : cl.pure_hp_len;
                    size_t rm_bp = static_cast<size_t>(rm * dm_su);
                    if (rm > max_rm || wi_c + 1 + rm_bp > W) return false;
                    ra_o = std::string(1, anc);
                    for (int c = 0; c < rm; ++c) ra_o += motif;
                    aa_o = std::string(1, anc);
                }
                return true;
            };
            std::string nr1, na1;
            if (hres.d1 != 0 && make_hp_ra3(hres.d1, nr1, na1)) {
                int new_d1_bp = hres.d1 * dm_su;
                bool d1_changed = (new_d1_bp != cl.indel_len);
                int oi1 = 3 + hres.d1;
                cl.indel_len = new_d1_bp;
                cl.ref_s = std::move(nr1);
                cl.alt1_s = std::move(na1);
                cl.k0 = cl.hp_hist_s0[oi1];
                cl.k1 = cl.hp_hist_s1[oi1];
                if (d1_changed && cl.alt2_len == new_d1_bp) {
                    cl.ma_ref_s.clear(); cl.ma_alt1_s.clear(); cl.ma_alt2_s.clear(); cl.k2_0 = 0; cl.k2_1 = 0;
                }
                if (hres.is_ma && hres.d2 != 0 && hres.d2 != hres.d1) {
                    std::string nr2, na2;
                    if (make_hp_ra3(hres.d2, nr2, na2)) {
                        int oi2 = 3 + hres.d2;
                        std::string mr = cl.ref_s, m1 = cl.alt1_s, m2 = na2;
                        if (nr2.size() > mr.size()) {
                            std::string ps = nr2.substr(mr.size());
                            mr += ps; m1 += ps;
                        } else if (mr.size() > nr2.size()) {
                            m2 += mr.substr(nr2.size());
                        }
                        cl.ma_ref_s = std::move(mr);
                        cl.ma_alt1_s = std::move(m1);
                        cl.ma_alt2_s = std::move(m2);
                        cl.k2_0 = cl.hp_hist_s0[oi2];
                        cl.k2_1 = cl.hp_hist_s1[oi2];
                        is_ma = true;
                        sc.ll_str_art = -1e30;
                        ma_pl = hres.ma_pl;
                        hp_dm_done = true;
                    }
                } else if (d1_changed && !cl.ma_alt2_s.empty() && cl.alt2_len != 0 && cl.alt2_len != new_d1_bp) {
                    std::string nr2, na2;
                    if (make_hp_ra3(cl.alt2_len / dm_su, nr2, na2)) {
                        std::string mr = cl.ref_s, m1 = cl.alt1_s, m2 = na2;
                        if (nr2.size() > mr.size()) {
                            std::string ps = nr2.substr(mr.size());
                            mr += ps; m1 += ps;
                        } else if (mr.size() > nr2.size()) {
                            m2 += mr.substr(nr2.size());
                        }
                        cl.ma_ref_s = std::move(mr);
                        cl.ma_alt1_s = std::move(m1);
                        cl.ma_alt2_s = std::move(m2);
                    } else {
                        cl.ma_ref_s.clear(); cl.ma_alt1_s.clear(); cl.ma_alt2_s.clear(); cl.k2_0 = 0; cl.k2_1 = 0;
                    }
                }
            }
            if (hres.ma_evaluated) hp_dm_done = true;
            (void)hp_dm_done;
        }

        if (!cl.alt_d_raw.empty() && cl.pos0 >= win_beg && cl.pos0 < win_end) {
            size_t wi_e = static_cast<size_t>(cl.pos0 - win_beg);
            int m_ref_e = 0;
            std::array<uint32_t, 8> ref_bin_e = {0, 0, 0, 0, 0, 0, 0, 0};
            if (!cl.is_indel) {
                m_ref_e = static_cast<int>(pile[wi_e].cnt_d_ref);
                for (int b = 0; b < 8; ++b) ref_bin_e[b] = pile[wi_e].ref_d_bin[b];
            } else if (cl.ref_d_cnt_1c >= 0) {
                m_ref_e = cl.ref_d_cnt_1c;
                ref_bin_e = cl.ref_d_bin_1c;
            } else {
                // Non-1C indel: subtract alt indel reads from anchor pileup observed bin histogram (exact conservation!)
                int p_cnt = static_cast<int>(pile[wi_e].cnt_d_ref);
                std::array<int, 8> alt_b = {0, 0, 0, 0, 0, 0, 0, 0};
                for (int d : cl.alt_d_raw) if (d < 5000) alt_b[std::clamp(d / 625, 0, 7)]++;
                int rem_cnt = std::max(0, p_cnt - static_cast<int>(cl.alt_d_raw.size()));
                m_ref_e = (cl.n_ref_realigned >= 0) ? cl.n_ref_realigned
                                                    : std::max(0, (cl.n0 + cl.n1) - (cl.k0 + cl.k1));
                if (rem_cnt >= 1 && m_ref_e >= 1) {
                    double scale_r = static_cast<double>(m_ref_e) / static_cast<double>(rem_cnt);
                    for (int b = 0; b < 8; ++b) {
                        int rb_rem = std::max(0, static_cast<int>(pile[wi_e].ref_d_bin[b]) - alt_b[b]);
                        ref_bin_e[b] = static_cast<uint32_t>(std::llround(static_cast<double>(rb_rem) * scale_r));
                    }
                } else {
                    m_ref_e = 0;
                }
            }
            if (m_ref_e >= 1) {
                double e_avg_e = 0.5 * (e0_use + e1_use);
                double kap_avg_e = 0.5 * (k0_use + k1_use);
                double log_end_over_bio = read_end_zone_log_art_over_bio(
                    cl.alt_d_raw, m_ref_e, ref_bin_e,
                    e_avg_e, kap_avg_e, sc.best_gt, e_hom, het_bias, cm.k_het_emp, cm.k_hom_emp,
                    cm.end_zone_w_max
                );
                apply_composite_end_art(sc, log_end_over_bio, cm.log_pi_end_ratio, 7.0, chrom_ploidy);
            }
        }
        // Exact 3-Allele Diploid Multi-Allelic 1/2 Likelihood Comparison (with exact 6-element PL & consistent GQ!)
        if (!hp_dm_done && !cl.ma_alt2_s.empty() && (cl.k2_0 + cl.k2_1) >= 2) {
            int k1_tot = cl.k0 + cl.k1;
            int k2_tot = cl.k2_0 + cl.k2_1;
            int ref_tot = (cl.is_indel && cl.n_ref_realigned >= 0)
                ? cl.n_ref_realigned
                : std::max(0, (cl.n0 + cl.n1) - k1_tot);
            if (!cl.is_indel) ref_tot = std::max(0, cl.dp - k1_tot - k2_tot);

            bool a2_str = (cl.is_indel && !cl.alt2_pure_hp && cl.str_copies >= 3 && cl.str_unit >= 2);
            double e2_0 = !cl.is_indel ? cl.e0 : (a2_str ? cm.str_indel_err(0, cl.str_copies, cl.alt2_len, cl.str_unit) : cm.indel_err(0, cl.hp_repeat_len, cl.alt2_len, cl.alt2_pure_hp, cl.alt2_pure_hp ? cl.hp_base : -1));
            double e2_1 = !cl.is_indel ? cl.e1 : (a2_str ? cm.str_indel_err(1, cl.str_copies, cl.alt2_len, cl.str_unit) : cm.indel_err(1, cl.hp_repeat_len, cl.alt2_len, cl.alt2_pure_hp, cl.alt2_pure_hp ? cl.hp_base : -1));
            double k2_kap0 = !cl.is_indel ? cl.kappa0 : (a2_str ? cm.str_indel_kappa(0, cl.str_copies, cl.alt2_len) : cm.indel_kappa(0, cl.hp_repeat_len, cl.alt2_len, cl.alt2_pure_hp ? cl.hp_base : -1));
            double k2_kap1 = !cl.is_indel ? cl.kappa1 : (a2_str ? cm.str_indel_kappa(1, cl.str_copies, cl.alt2_len) : cm.indel_kappa(1, cl.hp_repeat_len, cl.alt2_len, cl.alt2_pure_hp ? cl.hp_base : -1));

            // Exact symmetric 3x3 allele transition matrix T[true_a][obs_b] derived from Pass-0 repeat-step physics:
            // eliminates hardcoded asymmetric e_ref_12=0.06 vs e_1to2=0.002 bias while modeling STR/HP unit stutter!
            std::array<std::array<double, 3>, 3> T_ma{};
            if (!cl.is_indel) {
                double es = std::clamp(0.5 * (e0_use + e1_use), 1e-4, 0.20);
                double eh_s = std::clamp(cm.e_hom_sub_emp, es, 0.20);
                T_ma[0] = {std::max(0.2, 1.0 - 2.0 * es), es, es};
                T_ma[1] = {eh_s, std::max(0.2, 1.0 - eh_s - es), es};
                T_ma[2] = {eh_s, es, std::max(0.2, 1.0 - eh_s - es)};
            } else {
                const int alen[3] = {0, cl.indel_len, cl.alt2_len};
                auto step_err = [&](int a_true, int b_obs) -> double {
                    int dl = alen[b_obs] - alen[a_true];
                    double er = 0.0;
                    if (cl.is_pure_hp && cl.alt2_pure_hp) {
                        int eff_hpl = std::max(1, cl.pure_hp_len + alen[a_true]);
                        er = 0.5 * (cm.indel_err(0, eff_hpl, dl, true, cl.hp_base) +
                                    cm.indel_err(1, eff_hpl, dl, true, cl.hp_base));
                    } else if (cl.str_copies >= 3 && cl.str_unit >= 2 && (std::abs(dl) % cl.str_unit == 0)) {
                        int eff_scp = std::max(3, cl.str_copies + alen[a_true] / cl.str_unit);
                        er = 0.5 * (cm.str_indel_err(0, eff_scp, dl, cl.str_unit) +
                                    cm.str_indel_err(1, eff_scp, dl, cl.str_unit));
                    } else {
                        er = 0.5 * (cm.indel_err(0, cl.hp_repeat_len, dl, false, -1) +
                                    cm.indel_err(1, cl.hp_repeat_len, dl, false, -1));
                    }
                    if (b_obs == 0) er = std::max(er, e_hom);
                    return std::clamp(er, 1e-4, 0.25);
                };
                for (int a = 0; a < 3; ++a) {
                    double off_sum = 0.0;
                    for (int b = 0; b < 3; ++b) {
                        if (b != a) { T_ma[a][b] = step_err(a, b); off_sum += T_ma[a][b]; }
                    }
                    T_ma[a][a] = std::max(0.2, 1.0 - off_sum);
                }
            }

            AlleleScore sc2 = score_biallelic_locus(
                cl.k2_0, cl.k2_0 + ref_tot / 2, cl.k2_1, cl.k2_1 + (ref_tot - ref_tot / 2),
                e2_0, k2_kap0, e2_1, k2_kap1,
                cm.log_pi_art_ratio, 0.0, cl.log_paralog_pen, CavityCounts{}, e_hom, false, het_bias,
                false, cm.k_het_emp, k_hom_s3, 7.0, chrom_ploidy
            );

            int a1_h0 = 0, a1_h1 = 0, a2_h0 = 0, a2_h1 = 0;
            if (use_cavity && !cav.read_p_h0.empty() && !cl.alt2_reads.empty()) {
                for (const auto& pr : cl.alt_reads) {
                    if (pr.first < cav.read_p_h0.size()) {
                        if (cav.read_p_h0[pr.first] > 0.75f) a1_h0++;
                        else if (cav.read_p_h0[pr.first] < 0.25f) a1_h1++;
                    }
                }
                for (uint32_t rid2 : cl.alt2_reads) {
                    if (rid2 < cav.read_p_h0.size()) {
                        if (cav.read_p_h0[rid2] > 0.75f) a2_h0++;
                        else if (cav.read_p_h0[rid2] < 0.25f) a2_h1++;
                    }
                }
            }
            int r_h0 = std::max(0, cc.t0 - a1_h0 - a2_h0);
            int r_h1 = std::max(0, cc.t1 - a1_h1 - a2_h1);
            if (chrom_ploidy == 2 && sc.log_bf_net >= 6.0 && sc2.log_bf_net >= 6.0 &&
                k1_tot >= 1 && k2_tot >= 1) {
                auto cand_pl = compute_multiallelic_pl_mat(
                    ref_tot, k1_tot, k2_tot, T_ma, cm.k_het_emp,
                    r_h0, a1_h0, a2_h0, r_h1, a1_h1, a2_h1
                );
                if (cand_pl.pl[4] == 0 && cand_pl.gq >= 6) {
                    is_ma = true;
                    sc.log_bf_net = std::max(sc.log_bf_net, sc2.log_bf_net);
                    sc.ll_str_art = -1e30;
                    ma_pl = cand_pl;
                }
            }
        }

        if (sc.log_bf_net < 4.5) continue;

        VcfRecord rec;
        rec.tid = tid;
        rec.chrom = chrom;
        rec.pos0 = (is_ma && cl.ma_pos0 >= 0) ? cl.ma_pos0 : cl.pos0;
        // Emit padded alleles ONLY when truly multiallelic; biallelic alleles remain strictly minimal & normalized!
        rec.ref = is_ma ? cl.ma_ref_s : cl.ref_s;
        rec.alt = is_ma ? (cl.ma_alt1_s + "," + cl.ma_alt2_s) : cl.alt1_s;
        rec.vclass = sc.is_mosaic ? "MOSAIC" : (cl.is_indel ? "INDEL" : "SNP");
        if (cl.is_indel && cl.pos0 >= win_beg && cl.pos0 < win_end) {
            int64_t r_end_s = find_indel_repeat_end(ref, win_beg, cl.pos0, cl.ref_s, cl.alt1_s);
            int th = 0, tsc = 0, tsu = 0; uint8_t tst = 0;
            symmetric_tract_context(ref, win_beg, cl.pos0 + 1, std::max<int64_t>(cl.pos0 + 1, r_end_s), hp_lens, th, tsc, tsu, tst);
            rec.indel_stratum = tst;
        }
        rec.dp = cl.dp;
        rec.ad_alt1 = cl.k0 + cl.k1;
        rec.ad_alt2 = is_ma ? (cl.k2_0 + cl.k2_1) : 0;
        rec.ad_ref = std::max(0, cl.dp - rec.ad_alt1 - rec.ad_alt2);
        rec.s0_alt = cl.k0;
        rec.s1_alt = cl.k1;
        rec.af = static_cast<double>(rec.ad_alt1) / std::max(1, cl.dp);
        rec.af2 = is_ma ? (static_cast<double>(rec.ad_alt2) / std::max(1, cl.dp)) : 0.0;
        rec.g_raw = sc.g_raw;
        rec.log_bf_dip_net = sc.log_bf_dip_net;
        rec.g_dip_raw = sc.g_dip_raw;
        rec.gq = is_ma ? ma_pl.gq : sc.gq;
        rec.log_bf_net = sc.log_bf_net;
        rec.log_bf_dip_only = static_cast<float>(sc.log_bf_dip + sc.log_end_pen + sc.log_paralog_pen);
        rec.log_bio_over_str_only = (sc.ll_str_art > -1e20)
            ? static_cast<float>(sc.log_bio_vs_str - cm.log_pi_art_ratio + sc.log_end_pen + sc.log_paralog_pen)
            : 1e9f;
        rec.is_mosaic = sc.is_mosaic;
        rec.is_multiallelic = is_ma;
        rec.ps_id = (ps_id > 0) ? ps_id : -1;

        if (chrom_ploidy == 1) {
            rec.gt = "1";
            rec.ps_id = -1;
            rec.gq = std::clamp(sc.pl[0], 0, 99);
            rec.pl_str = std::to_string(sc.pl[0]) + "," + std::to_string(sc.pl[2]);
        } else if (is_ma) {
            if (phase > 0 && rec.ps_id > 0) rec.gt = "1|2";
            else if (phase < 0 && rec.ps_id > 0) rec.gt = "2|1";
            else { rec.gt = "1/2"; rec.ps_id = -1; }
            rec.pl_str = std::to_string(ma_pl.pl[0]) + "," + std::to_string(ma_pl.pl[1]) + "," +
                         std::to_string(ma_pl.pl[2]) + "," + std::to_string(ma_pl.pl[3]) + "," +
                         std::to_string(ma_pl.pl[4]) + "," + std::to_string(ma_pl.pl[5]);
        } else if (sc.best_gt == 2) {
            rec.gt = "1/1";
            rec.ps_id = -1;
            rec.pl_str = std::to_string(sc.pl[0]) + "," + std::to_string(sc.pl[1]) + "," + std::to_string(sc.pl[2]);
        } else {
            if (phase > 0 && rec.ps_id > 0) rec.gt = "1|0";
            else if (phase < 0 && rec.ps_id > 0) rec.gt = "0|1";
            else { rec.gt = "0/1"; rec.ps_id = -1; }
            rec.pl_str = std::to_string(sc.pl[0]) + "," + std::to_string(sc.pl[1]) + "," + std::to_string(sc.pl[2]);
        }

        if (!sc.is_mosaic) {
            if (!rec.is_multiallelic && !rec.is_sv && rec.alt.find(',') == std::string::npos) {
                rec.orbit_center_2bp = compute_orbit_center_2bp(ref, win_beg, rec.pos0, rec.ref, rec.alt);
            } else {
                rec.orbit_center_2bp = 2 * rec.pos0 + static_cast<int64_t>(rec.ref.size());
            }
            out.germ_cands.push_back(std::move(rec));
        } else {
            out.mos_cands.push_back(std::move(rec));
        }
    }

    // -------------------------------------------------------------------------
    // STEP 4: Soft-Clip Suffix-Prefix Overlap Assembly for Sequence-Resolved Novel Insertions
    // Emits ONLY sequence-resolved insertions >= 50 bp with true read strand and mapping quality.
    // -------------------------------------------------------------------------
    if (use_decon && !clip_obs.empty()) {
        std::sort(clip_obs.begin(), clip_obs.end(), [](const ClipObs& a, const ClipObs& b) {
            if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
            if (a.is_left != b.is_left) return a.is_left < b.is_left;
            if (a.strand != b.strand) return a.strand < b.strand;
            return a.seq < b.seq;
        });
        size_t i = 0;
        while (i < clip_obs.size()) {
            size_t j = i + 1;
            while (j < clip_obs.size() && clip_obs[j].pos0 - clip_obs[i].pos0 <= 15) ++j;
            std::vector<std::string> lclips, rclips;
            std::vector<ClipObs> obs_grp;
            std::vector<int64_t> cposs;
            for (size_t k = i; k < j; ++k) {
                if (clip_obs[k].is_left) lclips.push_back(clip_obs[k].seq);
                else                     rclips.push_back(clip_obs[k].seq);
                obs_grp.push_back(clip_obs[k]);
                cposs.push_back(clip_obs[k].pos0);
            }
            if (lclips.size() >= 4 && rclips.size() >= 4) {
                int64_t med_p = cposs[cposs.size() / 2];
                bool near_other_sv = false;
                for (const auto& s : sv_sigs) {
                    if (s.type != SvType::INS && (std::abs(s.pos - med_p) <= 40 || std::abs(s.end - med_p) <= 40)) {
                        near_other_sv = true; break;
                    }
                }
                if (!near_other_sv) {
                    std::string assembled = stitch_clipped_insertion(lclips, rclips);
                    if (static_cast<int>(assembled.size()) >= 50) {
                        for (const auto& co : obs_grp) {
                            sv_sigs.push_back({SvType::INS, med_p, med_p, static_cast<int32_t>(assembled.size()),
                                               co.read_id, co.strand, co.mapq, 3, 0.5f, assembled});
                        }
                    }
                }
            }
            i = j;
        }
    }

    // STEP 4B: Opposite-Clip + Base-Level Interior-Depth-Drop Deletion Detector (55-3000 bp)
    // Preserves each read's true alignment strand and mapping quality so single-strand clip artifacts are rejected.
    if (use_decon && !clip_obs.empty()) {
        struct ClipCluster { int64_t pos; bool is_left; int cnt; std::vector<ClipObs> obs; };
        std::vector<ClipCluster> rclust, lclust;
        size_t i = 0;
        while (i < clip_obs.size()) {
            size_t j = i + 1;
            while (j < clip_obs.size() && clip_obs[j].pos0 - clip_obs[i].pos0 <= 12) ++j;
            ClipCluster rc{0, false, 0, {}}, lc{0, true, 0, {}};
            std::vector<int64_t> rp, lp;
            for (size_t k = i; k < j; ++k) {
                if (clip_obs[k].is_left) { lp.push_back(clip_obs[k].pos0); lc.obs.push_back(clip_obs[k]); }
                else                     { rp.push_back(clip_obs[k].pos0); rc.obs.push_back(clip_obs[k]); }
            }
            if (rp.size() >= 4) { rc.pos = rp[rp.size() / 2]; rc.cnt = static_cast<int>(rp.size()); rclust.push_back(std::move(rc)); }
            if (lp.size() >= 4) { lc.pos = lp[lp.size() / 2]; lc.cnt = static_cast<int>(lp.size()); lclust.push_back(std::move(lc)); }
            i = j;
        }
        for (const auto& rc : rclust) {
            bool is_ins_site = false;
            for (const auto& lc : lclust) {
                if (std::abs(lc.pos - rc.pos) <= 20) { is_ins_site = true; break; }
            }
            if (is_ins_site) continue;
            for (const auto& lc : lclust) {
                int64_t dlen = lc.pos - rc.pos;
                if (dlen < 55) continue;
                if (dlen > 3000) break;
                double dr = base_level_del_depth_ratio(total_dp, win_beg, rc.pos, lc.pos);
                double lr_del = std::max(
                    base_level_del_copy_loglr(dr, 0.50, cm.phi_depth, cm.median_depth),
                    base_level_del_copy_loglr(dr, 0.05, cm.phi_depth, cm.median_depth)
                );
                if (lr_del > 4.0 && dr < 0.65 && rc.cnt >= 5 && lc.cnt >= 5) {
                    for (const auto& co : rc.obs) {
                        sv_sigs.push_back({SvType::DEL, rc.pos, lc.pos, -static_cast<int32_t>(dlen),
                                           co.read_id, co.strand, co.mapq, 1, 0.5f, ""});
                    }
                    for (const auto& co : lc.obs) {
                        sv_sigs.push_back({SvType::DEL, rc.pos, lc.pos, -static_cast<int32_t>(dlen),
                                           co.read_id, co.strand, co.mapq, 1, 0.5f, ""});
                    }
                    break;
                }
            }
        }
    }

    // STEP 5: Unified Structural Variant Calling (Two-Sided Kirchhoff Depth + Cavity Phasing)
    // -------------------------------------------------------------------------
    auto sv_calls = call_structural_variants(
        sv_sigs, ref, win_beg, chrom_len, total_dp, bin_starts, cav.read_p_h0, cav.read_ps_id, cm,
        use_flow, use_cavity, chrom_ploidy
    );
    for (auto& sc : sv_calls) {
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
        rec.depth_ratio = sc.depth_ratio;
        rec.is_sv = true;
        rec.ps_id = (sc.ps_id > 0) ? sc.ps_id : -1;
        if (chrom_ploidy == 1) {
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
        out.sv_cands.push_back(std::move(rec));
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

inline CollectedCalls collect_chiasm_calls(const CallConfig& cfg) {
    CollectedCalls col;
    double t0 = omp_get_wtime();
    if (cfg.verbose) {
        std::cerr << "[CHIASM] Pass 0: Self-calibrating channel model from " << cfg.bam_path << "...\n";
    }
    ChannelModel cm = calibrate_channel(cfg.bam_path, cfg.ref_path, cfg.region, cfg.threads);
    if (cfg.verbose) cm.print_summary(std::cerr);

    SamFilePtr fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read alignment header: " + cfg.bam_path);
    HtsIdxPtr idx(sam_index_load(fp.get(), cfg.bam_path.c_str()));
    if (!idx) throw std::runtime_error("Missing alignment index (.bai/.crai) for: " + cfg.bam_path);
    FaidxPtr fai(fai_load(cfg.ref_path.c_str()));
    if (!fai) throw std::runtime_error("Cannot load reference FASTA index (.fai): " + cfg.ref_path);

    struct ChunkSpec { std::string chrom; int tid; int64_t beg; int64_t end; int64_t clen; };
    std::vector<ChunkSpec> chunks;
    const int64_t CHUNK_SZ = 250000;

    auto add_range = [&](int tid, int64_t beg, int64_t end) {
        std::string cname = hdr->target_name[tid];
        if (!faidx_has_seq(fai.get(), cname.c_str())) return;
        int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
        int64_t clen = std::min<int64_t>(hdr->target_len[tid], ref_len);
        beg = std::max<int64_t>(0, beg);
        end = std::min<int64_t>(clen, end);
        if (end > beg) {
            int64_t span = end - beg;
            int64_t n_ch = std::max<int64_t>(1, (span + CHUNK_SZ - 1) / CHUNK_SZ);
            auto bnd = [&](int64_t k) -> int64_t {
                if (k <= n_ch / 2) return beg + (k * span) / n_ch;
                return end - ((n_ch - k) * span) / n_ch;
            };
            for (int64_t k = 0; k < n_ch; ++k) {
                chunks.push_back({cname, tid, bnd(k), bnd(k + 1), clen});
            }
        }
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
                // CRAM .crai indexes do not store mapped counts: probe via iterator
                HtsItrPtr pr(sam_itr_queryi(idx.get(), t, 0, hdr->target_len[t]));
                Bam1Ptr pb(bam_init1());
                has_reads = (pr && sam_itr_next(fp.get(), pr.get(), pb.get()) >= 0);
            }
            if (!has_reads) continue;
            add_range(t, 0, hdr->target_len[t]);
        }
    }

    std::vector<std::pair<std::string, int64_t>> contigs;
    for (int t = 0; t < hdr->n_targets; ++t) {
        if (faidx_has_seq(fai.get(), hdr->target_name[t])) {
            int64_t rlen = faidx_seq_len(fai.get(), hdr->target_name[t]);
            contigs.push_back({hdr->target_name[t], std::min<int64_t>(hdr->target_len[t], rlen)});
        }
    }
    fai.reset(); idx.reset(); hdr.reset(); fp.reset();

    // Exception-safe OpenMP parallel chunk processing with thread-local persistent htslib handles!
    std::vector<ChunkResult> results(chunks.size());
    std::exception_ptr worker_exc = nullptr;
    std::atomic<bool> worker_failed{false};
    [[maybe_unused]] int nt_call = std::max(1, cfg.threads);
    #pragma omp parallel num_threads(nt_call)
    {
        WorkerHandles wh;
        try {
            wh.fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
            wh.idx.reset(sam_index_load(wh.fp.get(), cfg.bam_path.c_str()));
            wh.fai.reset(fai_load(cfg.ref_path.c_str()));
        } catch (...) {
            #pragma omp critical
            {
                if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
            }
        }
        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < chunks.size(); ++i) {
            if (worker_failed.load(std::memory_order_relaxed)) continue;
            try {
                results[i] = process_chunk(cfg.bam_path, cfg.ref_path,
                                           chunks[i].chrom, chunks[i].tid,
                                           chunks[i].beg, chunks[i].end, chunks[i].clen,
                                           cm, cfg.paradigm, &wh);
            } catch (...) {
                #pragma omp critical
                {
                    if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
                }
            }
        }
    }
    if (worker_exc) std::rethrow_exception(worker_exc);

    std::vector<VcfRecord> germ_all, mos_all, sv_all;
    int64_t total_cov_bases = 0;
    std::array<int64_t, N_INDEL_STRATA> indel_str_cov = {0, 0, 0, 0, 0, 0, 0};
    for (auto& cr : results) {
        total_cov_bases += cr.covered_bases;
        for (int s = 0; s < N_INDEL_STRATA; ++s) indel_str_cov[s] += cr.indel_stratum_cov[s];
        for (auto& r : cr.germ_cands) germ_all.push_back(std::move(r));
        for (auto& r : cr.mos_cands)  mos_all.push_back(std::move(r));
        for (auto& r : cr.sv_cands)   sv_all.push_back(std::move(r));
        cr = ChunkResult{};
    }
    results.clear();
    results.shrink_to_fit();
    total_cov_bases = std::max<int64_t>(1000, total_cov_bases);

    std::sort(mos_all.begin(), mos_all.end(), [](const VcfRecord& a, const VcfRecord& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        return a.pos0 < b.pos0;
    });

    auto extract_lbfs = [](const std::vector<VcfRecord>& v) {
        std::vector<double> out; out.reserve(v.size());
        for (const auto& r : v) out.push_back(r.log_bf_net);
        return out;
    };
    std::vector<VcfRecord> snp_all, indel_all;
    snp_all.reserve(germ_all.size());
    indel_all.reserve(germ_all.size() / 4);
    for (auto& r : germ_all) {
        if (r.vclass == "INDEL") indel_all.push_back(std::move(r));
        else                     snp_all.push_back(std::move(r));
    }

    auto snp_gate   = CalibrationGate::fit(extract_lbfs(snp_all),   total_cov_bases, 1e-3, 1e-7);
    auto indel_gate = CalibrationGate::fit(extract_lbfs(indel_all), total_cov_bases, 1e-3, 1e-7);
    auto combine_3h_trio = [](double orig_lbf, float dip_f, float bos_f, double lo_eff) -> double {
        if (bos_f > 1e8f) return orig_lbf;
        double a = static_cast<double>(dip_f), b = static_cast<double>(bos_f) + lo_eff;
        double mn = std::min(a, b);
        return mn - std::log1p(std::exp(-std::abs(a - b)));
    };
    const double lo_snp_ref_trio = snp_gate.gate_open ? std::clamp(snp_gate.log_prior_odds, 6.0, 12.0) : 7.0;
    std::array<CalibrationGate, N_INDEL_STRATA> indel_sg{};
    {
        std::array<std::vector<const VcfRecord*>, N_INDEL_STRATA> srecs;
        for (const auto& r : indel_all) srecs[std::min<int>(r.indel_stratum, N_INDEL_STRATA - 1)].push_back(&r);
        for (int s = 0; s < N_INDEL_STRATA; ++s) {
            std::vector<double> cur_lbfs(srecs[s].size());
            for (size_t i = 0; i < cur_lbfs.size(); ++i) cur_lbfs[i] = srecs[s][i]->log_bf_net;
            auto g = CalibrationGate::fit(cur_lbfs, std::max<int64_t>(1, indel_str_cov[s]), 1e-3, 1e-7);
            if (indel_gate.gate_open && g.gate_open && indel_str_cov[s] >= 100) {
                for (int it_fp = 0; it_fp < 2; ++it_fp) {
                    double lo_eff = std::max(lo_snp_ref_trio, g.log_prior_odds);
                    for (size_t i = 0; i < cur_lbfs.size(); ++i)
                        cur_lbfs[i] = combine_3h_trio(srecs[s][i]->log_bf_net, srecs[s][i]->log_bf_dip_only, srecs[s][i]->log_bio_over_str_only, lo_eff);
                    auto g2 = CalibrationGate::fit(cur_lbfs, std::max<int64_t>(1, indel_str_cov[s]), 1e-3, 1e-7);
                    if (g2.gate_open) g = g2;
                }
                indel_sg[s] = g;
            } else {
                indel_sg[s] = indel_gate;
            }
        }
    }
    auto mos_gate   = CalibrationGate::fit(extract_lbfs(mos_all), total_cov_bases, 1e-3, 1e-7);
    int64_t n_sv_comp = std::max<int64_t>(500, total_cov_bases / 200);
    auto sv_gate    = CalibrationGate::fit(extract_lbfs(sv_all),    n_sv_comp, 1e-3, 1e-6);

    if (cfg.verbose) {
        std::cerr << "[CHIASM] Global E-Gates (cov=" << total_cov_bases << " bp):\n"
                  << "  SNP:      open=" << snp_gate.gate_open   << " E_bar=" << snp_gate.e_bar
                  << " pi1=" << snp_gate.pi_1   << " log_odds=" << snp_gate.log_prior_odds << "\n"
                  << "  Indel:    open=" << indel_gate.gate_open << " E_bar=" << indel_gate.e_bar
                  << " pi1=" << indel_gate.pi_1 << " log_odds=" << indel_gate.log_prior_odds << "\n"
                  << "  Mosaic:   open=" << mos_gate.gate_open   << " E_bar=" << mos_gate.e_bar
                  << " pi1=" << mos_gate.pi_1   << " log_odds=" << mos_gate.log_prior_odds << "\n"
                  << "  SV:       open=" << sv_gate.gate_open    << " E_bar=" << sv_gate.e_bar
                  << " pi1=" << sv_gate.pi_1    << " log_odds=" << sv_gate.log_prior_odds << "\n";
    }

    // Strict genome-scale FWER floor for mosaic calling (prevents residual paralog leakage on real WGS)
    double mos_fwer_bar = std::max(16.0, std::log(static_cast<double>(total_cov_bases)) + std::log(1.0 / 1e-3));

    std::vector<VcfRecord> final_calls;
    for (auto& r : snp_all) {
        r.qual = snp_gate.phred_qual(r.log_bf_net);
        if (snp_gate.gate_open && r.qual >= 13.0) {
            r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
            r.filter = "PASS";
            final_calls.push_back(std::move(r));
        }
    }
    for (auto& r : indel_all) {
        const auto& ig = indel_sg[std::min<int>(r.indel_stratum, N_INDEL_STRATA - 1)];
        if (!r.is_multiallelic && !r.is_mosaic && !r.is_sv && r.log_bio_over_str_only < 1e8f) {
            double lo_eff = std::max(lo_snp_ref_trio, ig.log_prior_odds);
            r.log_bf_net = combine_3h_trio(r.log_bf_net, r.log_bf_dip_only, r.log_bio_over_str_only, lo_eff);
        }
        r.qual = ig.phred_qual(r.log_bf_net);
        if (indel_gate.gate_open && ig.gate_open && r.qual >= 13.0) {
            r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
            r.filter = "PASS";
            final_calls.push_back(std::move(r));
        }
    }
    // Symmetric gate-independent rule for sub-22% SNP candidates:
    // Emit as MOSAIC if spatially dispersed AND passing mos_gate; otherwise evaluate uniformly
    // under the diploid germline snp_gate (zero dependence on whether mos_gate opened globally!).
    for (size_t i = 0; i < mos_all.size(); ++i) {
        auto& r = mos_all[i];
        double mq = mos_gate.phred_qual(r.log_bf_net);
        if (mos_gate.gate_open && mq >= 25.0 && r.log_bf_net >= mos_fwer_bar) {
            r.qual = mq;
            r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
            r.filter = "PASS";
            final_calls.push_back(std::move(r));
        } else if (snp_gate.gate_open) {
            double dip_q = snp_gate.phred_qual(r.log_bf_dip_net);
            if (dip_q >= 13.0) {
                r.is_mosaic = false;
                r.vclass = "SNP";
                r.log_bf_net = r.log_bf_dip_net;
                r.qual = dip_q;
                double d0 = r.g_dip_raw[0], d1 = r.g_dip_raw[1], d2 = r.g_dip_raw[2];
                double dmax = std::max({d0, d1, d2});
                auto to_pl = [&](double g) {
                    return std::clamp(static_cast<int>(std::llround(-10.0 * (g - dmax) / std::log(10.0))), 0, 999);
                };
                std::array<int, 3> dpl = {to_pl(d0), to_pl(d1), to_pl(d2)};
                if (dpl[1] == 0 || dpl[2] == 0) {
                    r.gt = (dpl[2] == 0) ? "1/1" : ((r.ps_id > 0) ? r.gt : "0/1");
                    r.pl_str = std::to_string(dpl[0]) + "," + std::to_string(dpl[1]) + "," + std::to_string(dpl[2]);
                    auto spl = dpl; std::sort(spl.begin(), spl.end());
                    r.gq = std::min(std::clamp(spl[1], 0, 99), std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                    r.filter = "PASS";
                    final_calls.push_back(std::move(r));
                }
            }
        }
    }
    for (auto& r : sv_all) {
        r.qual = sv_gate.phred_qual(r.log_bf_net);
        if (sv_gate.gate_open && r.qual >= 13.0) {
            r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
            r.filter = "PASS";
            final_calls.push_back(std::move(r));
        }
    }

    snp_all.clear(); snp_all.shrink_to_fit();
    indel_all.clear(); indel_all.shrink_to_fit();
    mos_all.clear(); mos_all.shrink_to_fit();
    sv_all.clear(); sv_all.shrink_to_fit();
    std::sort(final_calls.begin(), final_calls.end(), [](const VcfRecord& a, const VcfRecord& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alt < b.alt;
    });


    col.cm = cm;
    col.calls = std::move(final_calls);
    col.contigs = std::move(contigs);
    col.total_cov_bases = total_cov_bases;
    col.germ_gate_open = (snp_gate.gate_open || indel_gate.gate_open);
    col.sv_gate_open = sv_gate.gate_open;
    col.elapsed_s = omp_get_wtime() - t0;
    return col;
}

// Compact binary spool helpers for O(threads) bounded-RAM whole-genome streaming (3.1 Gb WGS!)
inline void spool_write_str(std::ostream& os, const std::string& s) {
    uint32_t n = static_cast<uint32_t>(s.size());
    os.write(reinterpret_cast<const char*>(&n), sizeof(n));
    if (n > 0) os.write(s.data(), n);
}
inline bool spool_read_str(std::istream& is, std::string& s) {
    uint32_t n = 0;
    if (!is.read(reinterpret_cast<char*>(&n), sizeof(n))) return false;
    s.resize(n);
    if (n > 0 && !is.read(s.data(), n)) return false;
    return true;
}
inline void spool_write_rec(std::ostream& os, uint8_t bucket, const VcfRecord& r) {
    os.write(reinterpret_cast<const char*>(&bucket), sizeof(bucket));
    os.write(reinterpret_cast<const char*>(&r.tid), sizeof(r.tid));
    os.write(reinterpret_cast<const char*>(&r.pos0), sizeof(r.pos0));
    os.write(reinterpret_cast<const char*>(&r.svlen), sizeof(r.svlen));
    os.write(reinterpret_cast<const char*>(&r.end0), sizeof(r.end0));
    os.write(reinterpret_cast<const char*>(&r.dp), sizeof(r.dp));
    os.write(reinterpret_cast<const char*>(&r.ad_ref), sizeof(r.ad_ref));
    os.write(reinterpret_cast<const char*>(&r.ad_alt1), sizeof(r.ad_alt1));
    os.write(reinterpret_cast<const char*>(&r.ad_alt2), sizeof(r.ad_alt2));
    os.write(reinterpret_cast<const char*>(&r.s0_alt), sizeof(r.s0_alt));
    os.write(reinterpret_cast<const char*>(&r.s1_alt), sizeof(r.s1_alt));
    os.write(reinterpret_cast<const char*>(&r.af), sizeof(r.af));
    os.write(reinterpret_cast<const char*>(&r.af2), sizeof(r.af2));
    os.write(reinterpret_cast<const char*>(&r.gq), sizeof(r.gq));
    os.write(reinterpret_cast<const char*>(&r.ps_id), sizeof(r.ps_id));
    os.write(reinterpret_cast<const char*>(&r.log_bf_net), sizeof(r.log_bf_net));
    os.write(reinterpret_cast<const char*>(&r.log_bf_dip_only), sizeof(r.log_bf_dip_only));
    os.write(reinterpret_cast<const char*>(&r.log_bio_over_str_only), sizeof(r.log_bio_over_str_only));
    os.write(reinterpret_cast<const char*>(&r.log_bf_dip_net), sizeof(r.log_bf_dip_net));
    os.write(reinterpret_cast<const char*>(r.g_raw.data()), sizeof(r.g_raw));
    os.write(reinterpret_cast<const char*>(r.g_dip_raw.data()), sizeof(r.g_dip_raw));
    os.write(reinterpret_cast<const char*>(&r.depth_ratio), sizeof(r.depth_ratio));
    uint8_t flags = (r.is_mosaic ? 1u : 0u) | (r.is_sv ? 2u : 0u) | (r.is_multiallelic ? 4u : 0u) | static_cast<uint8_t>((r.indel_stratum & 7u) << 3);
    os.write(reinterpret_cast<const char*>(&flags), sizeof(flags));
    spool_write_str(os, r.chrom);
    spool_write_str(os, r.ref);
    spool_write_str(os, r.alt);
    spool_write_str(os, r.vclass);
    spool_write_str(os, r.svtype);
    spool_write_str(os, r.gt);
    spool_write_str(os, r.pl_str);
}
inline bool spool_read_rec(std::istream& is, uint8_t& bucket, VcfRecord& r) {
    if (!is.read(reinterpret_cast<char*>(&bucket), sizeof(bucket))) return false;
    is.read(reinterpret_cast<char*>(&r.tid), sizeof(r.tid));
    is.read(reinterpret_cast<char*>(&r.pos0), sizeof(r.pos0));
    is.read(reinterpret_cast<char*>(&r.svlen), sizeof(r.svlen));
    is.read(reinterpret_cast<char*>(&r.end0), sizeof(r.end0));
    is.read(reinterpret_cast<char*>(&r.dp), sizeof(r.dp));
    is.read(reinterpret_cast<char*>(&r.ad_ref), sizeof(r.ad_ref));
    is.read(reinterpret_cast<char*>(&r.ad_alt1), sizeof(r.ad_alt1));
    is.read(reinterpret_cast<char*>(&r.ad_alt2), sizeof(r.ad_alt2));
    is.read(reinterpret_cast<char*>(&r.s0_alt), sizeof(r.s0_alt));
    is.read(reinterpret_cast<char*>(&r.s1_alt), sizeof(r.s1_alt));
    is.read(reinterpret_cast<char*>(&r.af), sizeof(r.af));
    is.read(reinterpret_cast<char*>(&r.af2), sizeof(r.af2));
    is.read(reinterpret_cast<char*>(&r.gq), sizeof(r.gq));
    is.read(reinterpret_cast<char*>(&r.ps_id), sizeof(r.ps_id));
    is.read(reinterpret_cast<char*>(&r.log_bf_net), sizeof(r.log_bf_net));
    is.read(reinterpret_cast<char*>(&r.log_bf_dip_only), sizeof(r.log_bf_dip_only));
    is.read(reinterpret_cast<char*>(&r.log_bio_over_str_only), sizeof(r.log_bio_over_str_only));
    is.read(reinterpret_cast<char*>(&r.log_bf_dip_net), sizeof(r.log_bf_dip_net));
    is.read(reinterpret_cast<char*>(r.g_raw.data()), sizeof(r.g_raw));
    is.read(reinterpret_cast<char*>(r.g_dip_raw.data()), sizeof(r.g_dip_raw));
    is.read(reinterpret_cast<char*>(&r.depth_ratio), sizeof(r.depth_ratio));
    uint8_t flags = 0;
    is.read(reinterpret_cast<char*>(&flags), sizeof(flags));
    r.is_mosaic = (flags & 1u) != 0;
    r.is_sv = (flags & 2u) != 0;
    r.is_multiallelic = (flags & 4u) != 0;
    r.indel_stratum = static_cast<uint8_t>((flags >> 3) & 7u);
    r.filter = "PASS";
    return spool_read_str(is, r.chrom) && spool_read_str(is, r.ref) && spool_read_str(is, r.alt)
        && spool_read_str(is, r.vclass) && spool_read_str(is, r.svtype) && spool_read_str(is, r.gt)
        && spool_read_str(is, r.pl_str);
}

inline int run_chiasm_call(const CallConfig& cfg) {
    double t0 = omp_get_wtime();
    ChannelModel cm = calibrate_channel(cfg.bam_path, cfg.ref_path, cfg.region, cfg.threads);

    SamFilePtr fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read alignment header: " + cfg.bam_path);
    HtsIdxPtr idx(sam_index_load(fp.get(), cfg.bam_path.c_str()));
    if (!idx) throw std::runtime_error("Missing alignment index (.bai/.crai) for: " + cfg.bam_path);
    FaidxPtr fai(fai_load(cfg.ref_path.c_str()));
    if (!fai) throw std::runtime_error("Cannot load reference FASTA index (.fai): " + cfg.ref_path);

    struct ChunkSpec { std::string chrom; int tid; int64_t beg; int64_t end; int64_t clen; };
    std::vector<ChunkSpec> chunks;
    const int64_t CHUNK_SZ = 250000;
    auto add_range = [&](int tid, int64_t beg, int64_t end) {
        std::string cname = hdr->target_name[tid];
        if (!faidx_has_seq(fai.get(), cname.c_str())) return;
        int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
        int64_t clen = std::min<int64_t>(hdr->target_len[tid], ref_len);
        beg = std::max<int64_t>(0, beg);
        end = std::min<int64_t>(clen, end);
        if (end > beg) {
            int64_t span = end - beg;
            int64_t n_ch = std::max<int64_t>(1, (span + CHUNK_SZ - 1) / CHUNK_SZ);
            auto bnd = [&](int64_t k) -> int64_t {
                if (k <= n_ch / 2) return beg + (k * span) / n_ch;
                return end - ((n_ch - k) * span) / n_ch;
            };
            for (int64_t k = 0; k < n_ch; ++k) {
                chunks.push_back({cname, tid, bnd(k), bnd(k + 1), clen});
            }
        }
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
    std::vector<std::pair<std::string, int64_t>> contigs;
    for (int t = 0; t < hdr->n_targets; ++t) {
        if (faidx_has_seq(fai.get(), hdr->target_name[t])) {
            int64_t rlen = faidx_seq_len(fai.get(), hdr->target_name[t]);
            contigs.push_back({hdr->target_name[t], std::min<int64_t>(hdr->target_len[t], rlen)});
        }
    }
    fai.reset(); idx.reset(); hdr.reset(); fp.reset();

    // Bounded-RAM two-pass streaming: out-of-order indexed binary spooler keeps RAM strictly O(threads),
    // immediately spooling per-chunk VcfRecords to disk while holding only 8-byte log_bf_net
    // scalars in RAM (~40 MB across a full 3.1 Gb human genome -> flat O(threads) peak RSS!).
    std::string spool_path = cfg.out_vcf + ".chiasm_spool.tmp";
    struct SpoolCleanup {
        std::string p;
        ~SpoolCleanup() { if (!p.empty()) std::remove(p.c_str()); }
    } spool_guard{spool_path};

    std::ofstream sp_out(spool_path, std::ios::binary);
    if (!sp_out) throw std::runtime_error("Cannot open temporary candidate spool: " + spool_path);
    std::vector<char> sp_wbuf(1 << 20);
    sp_out.rdbuf()->pubsetbuf(sp_wbuf.data(), static_cast<std::streamsize>(sp_wbuf.size()));

    std::vector<double> snp_lbfs, indel_lbfs, mos_lbfs, sv_lbfs;
    struct StrLbfObsG { float lbf; float dip; float bos; };
    std::array<std::vector<StrLbfObsG>, N_INDEL_STRATA> indel_str_lbfs;
    std::array<int64_t, N_INDEL_STRATA> indel_str_cov = {0, 0, 0, 0, 0, 0, 0};
    int64_t total_cov_bases = 0;
    [[maybe_unused]] int nt_call = std::max(1, cfg.threads);
    // Strictly O(threads) out-of-order indexed binary spooling: each worker immediately writes its completed chunk
    // to sp_out (recording chunk_offsets[ci]) and frees its ChunkResult -> zero cross-chunk RAM buffering even if
    // a centromeric chunk finishes late, while Pass 2 reads chunks 0..N-1 in exact deterministic genomic order!
    std::vector<int64_t> chunk_offsets(chunks.size(), -1);
    std::vector<std::vector<double>> chunk_snp_lbfs(chunks.size()), chunk_indel_lbfs(chunks.size());
    struct DipGtObs { uint8_t bk; uint8_t strat; uint32_t rec_idx; int dp; int64_t center_2bp; double lbf; float dip; float bos; double g1; double g2; };
    std::vector<std::vector<DipGtObs>> chunk_dip_gt(chunks.size());
    struct StrLbfObs { float lbf; float dip; float bos; };
    std::vector<std::array<std::vector<StrLbfObs>, N_INDEL_STRATA>> chunk_str_lbfs(chunks.size());
    std::vector<std::vector<double>> chunk_mos_lbfs(chunks.size()), chunk_sv_lbfs(chunks.size());
    std::exception_ptr worker_exc = nullptr;
    std::atomic<bool> worker_failed{false};

    #pragma omp parallel num_threads(nt_call)
    {
        WorkerHandles wh;
        try {
            wh.fp = open_alignment_file(cfg.bam_path, cfg.ref_path);
            wh.idx.reset(sam_index_load(wh.fp.get(), cfg.bam_path.c_str()));
            wh.fai.reset(fai_load(cfg.ref_path.c_str()));
        } catch (...) {
            #pragma omp critical(chiasm_spool)
            {
                if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
            }
        }
        #pragma omp for schedule(dynamic, 1)
        for (size_t ci = 0; ci < chunks.size(); ++ci) {
            if (worker_failed.load(std::memory_order_relaxed)) continue;
            try {
                ChunkResult cr = process_chunk(cfg.bam_path, cfg.ref_path,
                                               chunks[ci].chrom, chunks[ci].tid,
                                               chunks[ci].beg, chunks[ci].end, chunks[ci].clen,
                                               cm, cfg.paradigm, &wh);
                #pragma omp critical(chiasm_spool)
                {
                    if (!worker_failed.load(std::memory_order_relaxed)) {
                        total_cov_bases += cr.covered_bases;
                        for (int s = 0; s < N_INDEL_STRATA; ++s) indel_str_cov[s] += cr.indel_stratum_cov[s];
                        chunk_offsets[ci] = static_cast<int64_t>(sp_out.tellp());
                        uint32_t n_chunk_recs = static_cast<uint32_t>(cr.germ_cands.size() + cr.mos_cands.size() + cr.sv_cands.size());
                        sp_out.write(reinterpret_cast<const char*>(&n_chunk_recs), sizeof(n_chunk_recs));
                        for (uint32_t gi = 0; gi < static_cast<uint32_t>(cr.germ_cands.size()); ++gi) {
                            const auto& r = cr.germ_cands[gi];
                            uint8_t bk = (r.vclass == "INDEL") ? 1u : 0u;
                            if (bk == 1u) {
                                chunk_indel_lbfs[ci].push_back(r.log_bf_net);
                                chunk_str_lbfs[ci][std::min<int>(r.indel_stratum, N_INDEL_STRATA - 1)].push_back({static_cast<float>(r.log_bf_net), r.log_bf_dip_only, r.log_bio_over_str_only});
                            } else {
                                chunk_snp_lbfs[ci].push_back(r.log_bf_net);
                            }
                            if (!r.is_multiallelic && !r.is_mosaic && !r.is_sv && r.gt != "1" && r.gt != "0" &&
                                r.g_raw[1] > -1e20 && r.g_raw[2] > -1e20) {
                                chunk_dip_gt[ci].push_back({
                                    bk, static_cast<uint8_t>(std::min<int>(r.indel_stratum, N_INDEL_STRATA - 1)),
                                    gi, r.dp, r.orbit_center_2bp, r.log_bf_net, r.log_bf_dip_only, r.log_bio_over_str_only,
                                    r.g_raw[1], r.g_raw[2]
                                });
                            }
                            spool_write_rec(sp_out, bk, r);
                        }
                        for (const auto& r : cr.mos_cands) {
                            chunk_mos_lbfs[ci].push_back(r.log_bf_net);
                            spool_write_rec(sp_out, 2u, r);
                        }
                        for (const auto& r : cr.sv_cands) {
                            chunk_sv_lbfs[ci].push_back(r.log_bf_net);
                            spool_write_rec(sp_out, 3u, r);
                        }
                    }
                }
            } catch (...) {
                #pragma omp critical(chiasm_spool)
                {
                    if (!worker_exc) { worker_exc = std::current_exception(); worker_failed.store(true, std::memory_order_relaxed); }
                }
            }
        }
    }
    if (worker_exc) std::rethrow_exception(worker_exc);
    // Concatenate per-chunk scalar log-BFs in exact deterministic chunk order (guarantees 1t == 16t bit-exactness!)
    for (size_t ci = 0; ci < chunks.size(); ++ci) {
        snp_lbfs.insert(snp_lbfs.end(), chunk_snp_lbfs[ci].begin(), chunk_snp_lbfs[ci].end());
        indel_lbfs.insert(indel_lbfs.end(), chunk_indel_lbfs[ci].begin(), chunk_indel_lbfs[ci].end());
        for (int s = 0; s < N_INDEL_STRATA; ++s) {
            for (const auto& o : chunk_str_lbfs[ci][s]) indel_str_lbfs[s].push_back({o.lbf, o.dip, o.bos});
        }
        mos_lbfs.insert(mos_lbfs.end(), chunk_mos_lbfs[ci].begin(), chunk_mos_lbfs[ci].end());
        sv_lbfs.insert(sv_lbfs.end(), chunk_sv_lbfs[ci].begin(), chunk_sv_lbfs[ci].end());
    }
    chunk_snp_lbfs.clear(); chunk_indel_lbfs.clear(); chunk_str_lbfs.clear(); chunk_mos_lbfs.clear(); chunk_sv_lbfs.clear();
    sp_out.flush();
    if (!sp_out) throw std::runtime_error("Failed writing temporary candidate spool: " + spool_path);
    sp_out.close();

    total_cov_bases = std::max<int64_t>(1000, total_cov_bases);
    auto snp_gate   = CalibrationGate::fit(snp_lbfs,   total_cov_bases, 1e-3, 1e-7);
    auto indel_gate = CalibrationGate::fit(indel_lbfs, total_cov_bases, 1e-3, 1e-7);
    std::array<CalibrationGate, N_INDEL_STRATA> indel_sg{};
    // Self-consistent 2-pass fixed-point 3-hypothesis Bayes CalibrationGate per indel stratum:
    // uses lo_eff = max(snp_gate.log_prior_odds, g.log_prior_odds) so rare nonrep indels use their true
    // stratum prior odds without weakening dense-repeat strand defense.
    auto combine_3h = [](double orig_lbf, float dip_f, float bos_f, double lo_eff) -> double {
        if (bos_f > 1e8f) return orig_lbf;
        double a = static_cast<double>(dip_f), b = static_cast<double>(bos_f) + lo_eff;
        double mn = std::min(a, b);
        return mn - std::log1p(std::exp(-std::abs(a - b)));
    };
    const double lo_snp_ref = snp_gate.gate_open ? std::clamp(snp_gate.log_prior_odds, 6.0, 12.0) : 7.0;
    for (int s = 0; s < N_INDEL_STRATA; ++s) {
        std::vector<double> cur_lbfs(indel_str_lbfs[s].size());
        for (size_t i = 0; i < cur_lbfs.size(); ++i) cur_lbfs[i] = indel_str_lbfs[s][i].lbf;
        auto g = CalibrationGate::fit(cur_lbfs, std::max<int64_t>(1, indel_str_cov[s]), 1e-3, 1e-7);
        if (indel_gate.gate_open && g.gate_open && indel_str_cov[s] >= 100) {
            for (int it_fp = 0; it_fp < 2; ++it_fp) {
                double lo_eff = std::max(lo_snp_ref, g.log_prior_odds);
                for (size_t i = 0; i < cur_lbfs.size(); ++i)
                    cur_lbfs[i] = combine_3h(indel_str_lbfs[s][i].lbf, indel_str_lbfs[s][i].dip, indel_str_lbfs[s][i].bos, lo_eff);
                auto g2 = CalibrationGate::fit(cur_lbfs, std::max<int64_t>(1, indel_str_cov[s]), 1e-3, 1e-7);
                if (g2.gate_open) g = g2;
            }
            indel_sg[s] = g;
        } else {
            indel_sg[s] = indel_gate;
        }
        indel_str_lbfs[s].clear(); indel_str_lbfs[s].shrink_to_fit();
    }
    auto mos_gate   = CalibrationGate::fit(mos_lbfs,   total_cov_bases, 1e-3, 1e-7);
    int64_t n_sv_comp = std::max<int64_t>(500, total_cov_bases / 200);
    auto sv_gate    = CalibrationGate::fit(sv_lbfs,    n_sv_comp,       1e-3, 1e-6);
    // Per-contig 2-state neutral Kingman vs 1-state contig spatial diploid genotype prior:
    // strictly per-contig (zero cross-contig leak), exact repeat-orbit center_2bp ordering (RC-symmetric),
    // cavity excludes neighbors within one mean read/fragment length (L_excl), DP<=2 neutral emission, noBpost.
    std::vector<std::unordered_map<uint32_t, double>> chunk_prior_lo(chunks.size());
    {
        std::map<int, std::vector<CoalescentSiteIn>> by_tid;
        for (size_t ci = 0; ci < chunks.size(); ++ci) {
            const int ctid = chunks[ci].tid;
            for (const auto& o : chunk_dip_gt[ci]) {
                bool ok = false;
                if (o.bk == 0u) {
                    ok = (snp_gate.gate_open && snp_gate.phred_qual(o.lbf) >= 13.0);
                } else {
                    const auto& ig = indel_sg[o.strat];
                    double lbf_eff = o.lbf;
                    if (o.bos < 1e8f) {
                        double lo_eff = std::max(lo_snp_ref, ig.log_prior_odds);
                        lbf_eff = combine_3h(o.lbf, o.dip, o.bos, lo_eff);
                    }
                    ok = (indel_gate.gate_open && ig.gate_open && ig.phred_qual(lbf_eff) >= 13.0);
                }
                if (!ok) continue;
                by_tid[ctid].push_back({static_cast<uint32_t>(ci), o.rec_idx, o.center_2bp, o.dp, o.g1, o.g2});
            }
        }
        chunk_dip_gt.clear(); chunk_dip_gt.shrink_to_fit();

        // Derive read-disjoint exclusion span L_excl directly from Pass-0 read/template length (doubled coords!)
        const double excl_bp = cm.is_paired ? std::max(cm.mean_rlen, cm.ins_mean) : cm.mean_rlen;
        const int64_t l_excl_2bp = std::max<int64_t>(2, static_cast<int64_t>(std::llround(2.0 * excl_bp)));

        for (const auto& kv : by_tid) {
            const auto& csites = kv.second;
            // Per-contig HT-EM het fraction (used as 1-state contig candidate and < 20-site fallback)
            double pi_fb = 2.0 / 3.0;
            if (csites.size() >= 20) {
                double p = 0.5;
                for (int it = 0; it < 15; ++it) {
                    double lp1 = std::log(std::clamp(p, 1e-4, 1.0 - 1e-4));
                    double lp2 = std::log(std::clamp(1.0 - p, 1e-4, 1.0 - 1e-4));
                    double w_het = 0.0, w_hom = 0.0;
                    for (const auto& st : csites) {
                        int n = std::max(2, st.dp);
                        double p_det = (n >= 24) ? 1.0 : std::max(0.25, 1.0 - (1.0 + n) * std::ldexp(1.0, -n));
                        double a = st.g1 + lp1, b = st.g2 + lp2;
                        double mx = std::max(a, b);
                        double r_het = std::exp(a - mx) / (std::exp(a - mx) + std::exp(b - mx));
                        w_het += r_het / p_det;
                        w_hom += (1.0 - r_het);
                    }
                    p = std::clamp((w_het + 1.0) / (w_het + w_hom + 2.0), 0.002, 0.998);
                }
                pi_fb = p;
            }
            auto cout = solve_contig_coalescent_prior(csites, l_excl_2bp, pi_fb);
            for (size_t i = 0; i < csites.size(); ++i) {
                chunk_prior_lo[csites[i].chunk_idx][csites[i].rec_idx] = cout.site_log_odds[i];
            }
        }
    }
    auto apply_dip_gt_prior = [&](VcfRecord& r, double log_odds_het) {
        if (r.is_multiallelic || r.is_mosaic || r.is_sv || r.gt == "1" || r.gt == "0") return;
        if (r.g_raw[1] <= -1e20 || r.g_raw[2] <= -1e20) return;
        // Direct read-backed haplotype phasing (0|1 / 1|0) physically separates both alleles onto distinct molecules:
        // do not let a negative (hom-pushing) spatial prior overturn phased heterozygotes.
        if (r.ps_id > 0 && (r.gt == "0|1" || r.gt == "1|0") && log_odds_het < 0.0) return;
        const double log_pi_het = (log_odds_het >= 0.0)
            ? (-std::log1p(std::exp(-log_odds_het)))
            : (log_odds_het - std::log1p(std::exp(log_odds_het)));
        const double log_pi_hom = (log_odds_het <= 0.0)
            ? (-std::log1p(std::exp(log_odds_het)))
            : (-log_odds_het - std::log1p(std::exp(-log_odds_het)));
        double g1 = r.g_raw[1] + log_pi_het;
        double g2 = r.g_raw[2] + log_pi_hom;
        double mx = std::max(g1, g2);
        double g0 = std::min(r.g_raw[0], mx); // Defensive contract: emitted variant never has PL[0] < PL[best_gt]
        int best = (g1 >= g2) ? 1 : 2;
        if (best == 1 && r.gt == "1/1") { r.gt = "0/1"; r.ps_id = -1; }
        else if (best == 2 && (r.gt == "0/1" || r.gt == "1|0" || r.gt == "0|1")) { r.gt = "1/1"; r.ps_id = -1; }
        int p0 = std::min(9999, static_cast<int>(std::llround(-10.0 * (g0 - mx) / std::log(10.0))));
        int p1 = std::min(9999, static_cast<int>(std::llround(-10.0 * (g1 - mx) / std::log(10.0))));
        int p2 = std::min(9999, static_cast<int>(std::llround(-10.0 * (g2 - mx) / std::log(10.0))));
        if (best == 0) p0 = 0; else if (best == 1) p1 = 0; else p2 = 0;
        int second = (best == 1) ? std::min(p0, p2) : ((best == 2) ? std::min(p0, p1) : std::min(p1, p2));
        r.gq = std::clamp(second, 0, 99);
        r.pl_str = std::to_string(p0) + "," + std::to_string(p1) + "," + std::to_string(p2);
    };
    snp_lbfs.clear(); snp_lbfs.shrink_to_fit();
    indel_lbfs.clear(); indel_lbfs.shrink_to_fit();
    mos_lbfs.clear(); mos_lbfs.shrink_to_fit();
    sv_lbfs.clear(); sv_lbfs.shrink_to_fit();

    if (cfg.verbose) {
        std::cerr << "[CHIASM] Global E-Gates (cov=" << total_cov_bases << " bp):\n"
                  << "  SNP:      open=" << snp_gate.gate_open   << " E_bar=" << snp_gate.e_bar
                  << " pi1=" << snp_gate.pi_1   << " log_odds=" << snp_gate.log_prior_odds << "\n"
                  << "  Indel:    open=" << indel_gate.gate_open << " E_bar=" << indel_gate.e_bar
                  << " pi1=" << indel_gate.pi_1 << " log_odds=" << indel_gate.log_prior_odds << "\n"
                  << "  Mosaic:   open=" << mos_gate.gate_open   << " E_bar=" << mos_gate.e_bar
                  << " pi1=" << mos_gate.pi_1   << " log_odds=" << mos_gate.log_prior_odds << "\n"
                  << "  SV:       open=" << sv_gate.gate_open    << " E_bar=" << sv_gate.e_bar
                  << " pi1=" << sv_gate.pi_1    << " log_odds=" << sv_gate.log_prior_odds << "\n";
        const char* sn[7] = {"nonrep","hp3-5","hp6-8","hp9-12","hp13+","str3-5","str6+"};
        std::cerr << "  IndStrata:";
        for (int s = 0; s < N_INDEL_STRATA; ++s) {
            std::cerr << " " << sn[s] << "(cov=" << indel_str_cov[s] << ",pi=" << indel_sg[s].pi_1 << ",lo=" << indel_sg[s].log_prior_odds << ")";
        }
        std::cerr << "\n";
    }

    double mos_fwer_bar = std::max(16.0, std::log(static_cast<double>(total_cov_bases)) + std::log(1.0 / 1e-3));

    std::ofstream ofs(cfg.out_vcf);
    if (!ofs) throw std::runtime_error("Cannot open output VCF: " + cfg.out_vcf);
    std::vector<char> vcf_wbuf(1 << 20);
    ofs.rdbuf()->pubsetbuf(vcf_wbuf.data(), static_cast<std::streamsize>(vcf_wbuf.size()));

    ofs << "##fileformat=VCFv4.3\n";
    ofs << "##source=CHIASM-v" << CHIASM_VERSION << "\n";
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
    ofs << "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized Phred-scaled genotype posteriors (including fitted diploid pi_het prior); 0 at called GT\">\n";
    ofs << "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set identifier\">\n";
    ofs << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << cfg.sample_name << "\n";
    ofs << std::fixed << std::setprecision(2);

    std::ifstream sp_in(spool_path, std::ios::binary);
    if (!sp_in) throw std::runtime_error("Cannot reopen temporary candidate spool: " + spool_path);
    std::vector<char> sp_rbuf(1 << 20);
    sp_in.rdbuf()->pubsetbuf(sp_rbuf.data(), static_cast<std::streamsize>(sp_rbuf.size()));

    size_t n_emitted = 0;
    int last_emit_tid = -1;
    int64_t last_emit_pos0 = -1;
    std::string last_emit_ref, last_emit_alt;
    auto emit_rec = [&](const VcfRecord& r) {
        if (r.tid == last_emit_tid && r.pos0 < last_emit_pos0) {
            throw std::runtime_error("Internal VCF coordinate sort violation on " + r.chrom +
                                     ": pos " + std::to_string(r.pos0 + 1) +
                                     " emitted after " + std::to_string(last_emit_pos0 + 1));
        }
        if (r.tid == last_emit_tid && r.pos0 == last_emit_pos0 &&
            r.ref == last_emit_ref && r.alt == last_emit_alt) return;
        ofs << r.chrom << "\t" << (r.pos0 + 1) << "\t.\t" << r.ref << "\t" << r.alt << "\t"
            << r.qual << "\t" << r.filter << "\t"
            << "VCLASS=" << r.vclass << ";AF=" << std::setprecision(4) << r.af;
        if (r.is_multiallelic) ofs << "," << r.af2;
        ofs << std::setprecision(2)
            << ";SAF=" << r.s0_alt << "," << r.s1_alt << ";LOGBF=" << r.log_bf_net;
        if (r.is_sv) {
            ofs << ";SVTYPE=" << r.svtype << ";SVLEN=" << r.svlen << ";END=" << (r.end0 + 1)
                << ";DRATIO=" << r.depth_ratio;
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
        last_emit_ref = r.ref;
        last_emit_alt = r.alt;
        ++n_emitted;
    };
    auto vcf_rec_less = [](const VcfRecord& a, const VcfRecord& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos0 != b.pos0) return a.pos0 < b.pos0;
        if (a.ref != b.ref) return a.ref < b.ref;
        if (a.alt != b.alt) return a.alt < b.alt;
        return a.log_bf_net > b.log_bf_net;
    };
    const int64_t emit_pad = std::min<int64_t>(25000, std::max<int64_t>(2000, static_cast<int64_t>(cm.p99_rlen)));
    std::vector<VcfRecord> pending_tail;
    std::vector<VcfRecord> chunk_pass;
    for (size_t ci = 0; ci < chunks.size(); ++ci) {
        if (chunk_offsets[ci] < 0) throw std::runtime_error("Missing spooled chunk " + std::to_string(ci));
        sp_in.seekg(static_cast<std::streamoff>(chunk_offsets[ci]), std::ios::beg);
        uint32_t n_chunk_recs = 0;
        if (!sp_in.read(reinterpret_cast<char*>(&n_chunk_recs), sizeof(n_chunk_recs))) {
            throw std::runtime_error("Truncated candidate spool at chunk " + std::to_string(ci));
        }
        chunk_pass.clear();
        chunk_pass.reserve(n_chunk_recs);
        for (uint32_t k = 0; k < n_chunk_recs; ++k) {
            uint8_t bk = 0;
            VcfRecord r;
            if (!spool_read_rec(sp_in, bk, r)) {
                throw std::runtime_error("Truncated candidate record in spool");
            }
            if (bk == 0u) {
                r.qual = snp_gate.phred_qual(r.log_bf_net);
                if (snp_gate.gate_open && r.qual >= 13.0) {
                    auto pit = chunk_prior_lo[ci].find(k);
                    apply_dip_gt_prior(r, (pit != chunk_prior_lo[ci].end()) ? pit->second : 0.0);
                    r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                    r.filter = "PASS";
                    chunk_pass.push_back(std::move(r));
                }
            } else if (bk == 1u) {
                const auto& ig = indel_sg[std::min<int>(r.indel_stratum, N_INDEL_STRATA - 1)];
                if (!r.is_multiallelic && !r.is_mosaic && !r.is_sv && r.log_bio_over_str_only < 1e8f) {
                    double lo_eff = std::max(lo_snp_ref, ig.log_prior_odds);
                    r.log_bf_net = combine_3h(r.log_bf_net, r.log_bf_dip_only, r.log_bio_over_str_only, lo_eff);
                }
                r.qual = ig.phred_qual(r.log_bf_net);
                if (indel_gate.gate_open && ig.gate_open && r.qual >= 13.0) {
                    auto pit = chunk_prior_lo[ci].find(k);
                    apply_dip_gt_prior(r, (pit != chunk_prior_lo[ci].end()) ? pit->second : 0.0);
                    r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                    r.filter = "PASS";
                    chunk_pass.push_back(std::move(r));
                }
            } else if (bk == 2u) {
                double mq = mos_gate.phred_qual(r.log_bf_net);
                if (mos_gate.gate_open && mq >= 25.0 && r.log_bf_net >= mos_fwer_bar) {
                    r.qual = mq;
                    r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                    r.filter = "PASS";
                    chunk_pass.push_back(std::move(r));
                } else if (snp_gate.gate_open) {
                    double dip_q = snp_gate.phred_qual(r.log_bf_dip_net);
                    if (dip_q >= 13.0) {
                        r.is_mosaic = false;
                        r.vclass = "SNP";
                        r.log_bf_net = r.log_bf_dip_net;
                        r.qual = dip_q;
                        double d0 = r.g_dip_raw[0], d1 = r.g_dip_raw[1], d2 = r.g_dip_raw[2];
                        double dmax = std::max({d0, d1, d2});
                        auto to_pl = [&](double g) {
                            double raw = std::clamp(-10.0 * (g - dmax) / std::log(10.0), 0.0, 999.0);
                            return static_cast<int>(std::llround(raw));
                        };
                        std::array<int, 3> dpl = {to_pl(d0), to_pl(d1), to_pl(d2)};
                        if (dpl[1] == 0 || dpl[2] == 0) {
                            r.gt = (dpl[2] == 0) ? "1/1" : ((r.ps_id > 0) ? r.gt : "0/1");
                            r.pl_str = std::to_string(dpl[0]) + "," + std::to_string(dpl[1]) + "," + std::to_string(dpl[2]);
                            auto spl = dpl; std::sort(spl.begin(), spl.end());
                            r.gq = std::min(std::clamp(spl[1], 0, 99), std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                            r.filter = "PASS";
                            chunk_pass.push_back(std::move(r));
                        }
                    }
                }
            } else {
                r.qual = sv_gate.phred_qual(r.log_bf_net);
                if (sv_gate.gate_open && r.qual >= 13.0) {
                    r.gq = std::min(r.gq, std::clamp(static_cast<int>(std::floor(r.qual)), 0, 99));
                    r.filter = "PASS";
                    chunk_pass.push_back(std::move(r));
                }
            }
        }
        // Re-anchor any remaining phased records in chunk_pass whose PS anchor flipped 0|1 -> 1/1
        {
            std::unordered_map<int64_t, int64_t> new_ps_anchor;
            for (const auto& r : chunk_pass) {
                if (r.ps_id > 0) {
                    auto it = new_ps_anchor.find(r.ps_id);
                    if (it == new_ps_anchor.end() || (r.pos0 + 1) < it->second) new_ps_anchor[r.ps_id] = r.pos0 + 1;
                }
            }
            for (auto& r : chunk_pass) {
                if (r.ps_id > 0) {
                    auto it = new_ps_anchor.find(r.ps_id);
                    if (it != new_ps_anchor.end() && it->second != r.ps_id) r.ps_id = it->second;
                }
            }
        }
        if (!pending_tail.empty() && chunks[ci].tid != pending_tail.front().tid) {
            std::stable_sort(pending_tail.begin(), pending_tail.end(), vcf_rec_less);
            for (const auto& r : pending_tail) emit_rec(r);
            pending_tail.clear();
        }
        pending_tail.reserve(pending_tail.size() + chunk_pass.size());
        for (auto& r : chunk_pass) pending_tail.push_back(std::move(r));
        std::stable_sort(pending_tail.begin(), pending_tail.end(), vcf_rec_less);
        const bool same_next = (ci + 1 < chunks.size() && chunks[ci + 1].tid == chunks[ci].tid);
        const int64_t flush_before = same_next ? (chunks[ci].end - emit_pad) : INT64_MAX;
        size_t keep_from = 0;
        while (keep_from < pending_tail.size() && pending_tail[keep_from].pos0 < flush_before) {
            emit_rec(pending_tail[keep_from]);
            ++keep_from;
        }
        if (keep_from > 0) pending_tail.erase(pending_tail.begin(), pending_tail.begin() + static_cast<std::ptrdiff_t>(keep_from));
    }
    if (!pending_tail.empty()) {
        std::stable_sort(pending_tail.begin(), pending_tail.end(), vcf_rec_less);
        for (const auto& r : pending_tail) emit_rec(r);
        pending_tail.clear();
    }
    sp_in.close();
    ofs.flush();
    if (!ofs) throw std::runtime_error("Failed writing output VCF: " + cfg.out_vcf);
    ofs.close();

    double t1 = omp_get_wtime();
    if (cfg.verbose) {
        std::cerr << "[CHIASM] Done in " << (t1 - t0) << "s: emitted " << n_emitted << " PASS calls.\n";
    }
    return 0;
}

} // namespace chiasm
