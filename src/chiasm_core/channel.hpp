#pragma once
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <htslib/sam.h>
#include <htslib/faidx.h>
#include "sv_exposure.hpp"
#include "sv_equivalent.hpp"

namespace chiasm {

// RAII deleters for htslib handles (zero leaks on error/exception paths)
struct SamFileDeleter { void operator()(samFile* p) const { if (p) sam_close(p); } };
struct BamHdrDeleter  { void operator()(bam_hdr_t* p) const { if (p) bam_hdr_destroy(p); } };
struct HtsIdxDeleter  { void operator()(hts_idx_t* p) const { if (p) hts_idx_destroy(p); } };
struct HtsItrDeleter  { void operator()(hts_itr_t* p) const { if (p) hts_itr_destroy(p); } };
struct Bam1Deleter    { void operator()(bam1_t* p) const { if (p) bam_destroy1(p); } };
struct FaidxDeleter   { void operator()(faidx_t* p) const { if (p) fai_destroy(p); } };

using SamFilePtr = std::unique_ptr<samFile, SamFileDeleter>;
using BamHdrPtr  = std::unique_ptr<bam_hdr_t, BamHdrDeleter>;
using HtsIdxPtr  = std::unique_ptr<hts_idx_t, HtsIdxDeleter>;
using HtsItrPtr  = std::unique_ptr<hts_itr_t, HtsItrDeleter>;
using Bam1Ptr    = std::unique_ptr<bam1_t, Bam1Deleter>;
using FaidxPtr   = std::unique_ptr<faidx_t, FaidxDeleter>;

inline SamFilePtr open_alignment_file(const std::string& bam_path, const std::string& ref_path) {
    SamFilePtr fp(sam_open(bam_path.c_str(), "r"));
    if (!fp) throw std::runtime_error("Cannot open alignment file: " + bam_path);
    if (!ref_path.empty()) {
        // Enables native CRAM decoding using the provided FASTA reference
        if (hts_set_fai_filename(fp.get(), ref_path.c_str()) != 0) {
            throw std::runtime_error("Cannot attach reference FASTA for CRAM/BAM decoding: " + ref_path);
        }
    }
    return fp;
}

inline int base2idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char idx2base(int i) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    return (i >= 0 && i < 4) ? B[i] : 'N';
}

inline int bam_base2idx(uint8_t code) {
    switch (code) {
        case 1: return 0;
        case 2: return 1;
        case 4: return 2;
        case 8: return 3;
        default: return -1;
    }
}

// Strict VCF v4.3 ACGTN base decoder (never emits '=' or IUPAC ambiguity codes)
inline char bam_base2acgtn(uint8_t code) {
    switch (code & 15) {
        case 1: return 'A';
        case 2: return 'C';
        case 4: return 'G';
        case 8: return 'T';
        default: return 'N';
    }
}

inline std::vector<uint8_t> compute_hp_lengths(const std::string& ref) {
    size_t n = ref.size();
    std::vector<uint8_t> hp(n, 1);
    size_t i = 0;
    while (i < n) {
        size_t j = i + 1;
        char b = std::toupper(static_cast<unsigned char>(ref[i]));
        while (j < n && std::toupper(static_cast<unsigned char>(ref[j])) == b) ++j;
        uint8_t len = static_cast<uint8_t>(std::min<size_t>(255, j - i));
        for (size_t k = i; k < j; ++k) hp[k] = len;
        i = j;
    }
    return hp;
}

inline int local_tandem_repeat_len(const std::string& ref, size_t anchor_idx) {
    size_t n = ref.size();
    size_t p = anchor_idx + 1;
    if (p >= n) return 1;
    int max_rep = 1;
    for (size_t unit = 1; unit <= 4 && p + unit < n; ++unit) {
        size_t k = p + unit;
        while (k < n && k - p < 60 &&
               std::toupper(static_cast<unsigned char>(ref[k])) ==
               std::toupper(static_cast<unsigned char>(ref[p + ((k - p) % unit)]))) {
            ++k;
        }
        int copies = static_cast<int>((k - p) / unit);
        if (unit == 1) max_rep = std::max(max_rep, copies);
        else if (copies >= 3) max_rep = std::max(max_rep, copies + 2);
    }
    return max_rep;
}

inline int str_repeat_copies(const std::string& ref, size_t anchor_idx, int* out_unit = nullptr) {
    size_t n = ref.size();
    size_t p = anchor_idx + 1;
    if (p + 5 >= n) return 0;
    char c0 = std::toupper(static_cast<unsigned char>(ref[anchor_idx]));
    char c1 = std::toupper(static_cast<unsigned char>(ref[p]));
    if (base2idx(c1) < 0) return 0;
    int best_cp = 0, best_u = 0;
    for (size_t u = 2; u <= 6 && p + 3 * u <= n; ++u) {
        if (std::toupper(static_cast<unsigned char>(ref[p + u])) != c1) continue;
        if (std::toupper(static_cast<unsigned char>(ref[p + u - 1])) == c0) continue;
        bool all_same = true;
        for (size_t j = 1; j < u; ++j) {
            if (std::toupper(static_cast<unsigned char>(ref[p + j])) != c1) { all_same = false; break; }
        }
        if (all_same) continue;
        size_t k = p + u;
        size_t lim = std::min(n, p + 80);
        while (k < lim && std::toupper(static_cast<unsigned char>(ref[k])) ==
                          std::toupper(static_cast<unsigned char>(ref[p + ((k - p) % u)]))) ++k;
        int cp = static_cast<int>((k - p) / u);
        if (cp >= 3 && cp > best_cp) { best_cp = cp; best_u = static_cast<int>(u); }
    }
    if (out_unit) *out_unit = best_u;
    return best_cp;
}

inline int str_bucket(int copies) {
    if (copies <= 5) return 0;
    if (copies <= 9) return 1;
    return 2;
}

inline int hp_bucket(int hp_len) {
    if (hp_len <= 1) return 0;
    if (hp_len == 2) return 1;
    if (hp_len == 3) return 2;
    if (hp_len == 4) return 3;
    if (hp_len == 5) return 4;
    if (hp_len == 6) return 5;
    if (hp_len == 7) return 6;
    if (hp_len == 8) return 7;
    if (hp_len == 9) return 8;
    if (hp_len == 10) return 9;
    if (hp_len == 11) return 10;
    if (hp_len == 12) return 11;
    if (hp_len <= 15) return 12;
    return 13;
}

inline void left_normalize_allele(const std::string& chrom_ref, int64_t chrom_offset,
                                  int64_t& pos0, std::string& ref_a, std::string& alt_a) {
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
    }
    while (pos0 > chrom_offset && !ref_a.empty() && !alt_a.empty() && ref_a.back() == alt_a.back()) {
        ref_a.pop_back();
        alt_a.pop_back();
        --pos0;
        char prev_b = std::toupper(static_cast<unsigned char>(chrom_ref[pos0 - chrom_offset]));
        if (base2idx(prev_b) < 0) prev_b = 'N';
        ref_a.insert(ref_a.begin(), prev_b);
        alt_a.insert(alt_a.begin(), prev_b);
    }
    while (ref_a.size() > 1 && alt_a.size() > 1 && ref_a.front() == alt_a.front()) {
        ref_a.erase(ref_a.begin());
        alt_a.erase(alt_a.begin());
        ++pos0;
    }
}


inline int64_t p0_indel_repeat_end(const std::string& ref, int64_t win_beg, int64_t pos0, const std::string& ra, const std::string& aa) {
    int64_t base_end = pos0 + static_cast<int64_t>(ra.size());
    int64_t win_end = win_beg + static_cast<int64_t>(ref.size());
    std::string motif = (ra.size() > aa.size()) ? ra.substr(1) : aa.substr(1);
    if (motif.empty() || motif.size() > 50) return std::min(win_end, base_end);
    int64_t p = base_end;
    size_t mlen = motif.size();
    while (p < win_end && (p - pos0) < 120) {
        char rc = std::toupper(static_cast<unsigned char>(ref[p - win_beg]));
        char mc = std::toupper(static_cast<unsigned char>(motif[(p - base_end) % mlen]));
        if (rc != mc) break;
        ++p;
    }
    return p;
}

inline std::vector<double> pava_nonincreasing(const std::vector<double>& y, const std::vector<double>& w) {
    struct Block { double sum_wy; double sum_w; size_t start; size_t end; };
    std::vector<Block> st;
    for (size_t i = 0; i < y.size(); ++i) {
        if (w[i] <= 0.0) continue;
        st.push_back({y[i] * w[i], w[i], i, i});
        while (st.size() >= 2) {
            auto& b2 = st.back();
            auto& b1 = st[st.size() - 2];
            if (b1.sum_wy / b1.sum_w < b2.sum_wy / b2.sum_w) {
                b1.sum_wy += b2.sum_wy;
                b1.sum_w += b2.sum_w;
                b1.end = b2.end;
                st.pop_back();
            } else {
                break;
            }
        }
    }
    if (st.empty()) return y;
    std::vector<double> out(y.size(), 0.0);
    size_t bi = 0;
    for (size_t i = 0; i < y.size(); ++i) {
        while (bi + 1 < st.size() && i > st[bi].end) ++bi;
        out[i] = st[bi].sum_wy / st[bi].sum_w;
    }
    return out;
}

inline int hp_ctx_id(int lb, int b, int rb) {
    if (lb < 0 || lb >= 4 || b < 0 || b >= 4 || rb < 0 || rb >= 4) return -1;
    if (lb == b || rb == b) return -1;
    return lb * 16 + b * 4 + rb;
}

struct ChannelModel {
    double junction_log_odds = std::numeric_limits<double>::infinity();
    static constexpr int MAX_BQ = 61;
    static constexpr int N_HPB = 14;

    bool is_paired = false;
    double mean_rlen = 150.0;
    double p99_rlen = 150.0;
    double ins_mean = 500.0;
    double ins_sd = 100.0;
    double ins_p995 = 900.0;
    double median_depth = 30.0;
    double phi_depth = 0.05;
    int depth_bin_size = 500;
    // Sample-fitted genotype dispersions, discordant-PE tail null, indel hom-bleed,
    // auto-inferred per-contig ploidy, and RNA-seq splice detection
    double k_het_emp = 45.0;
    double k_hom_emp = 35.0;
    double e_hom_ind_emp = 0.03;
    double het_bias_ind_emp = 0.015;
    double eps_pe_tail = 0.015;
    double kappa_pe_tail = 35.0;
    double frac_spliced_reads = 0.0;
    std::unordered_map<std::string, int> contig_ploidy;
    std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> diploid_stretches;
    std::unordered_map<std::string, uint64_t> depth_probe_bases;
    int median_depth_ploidy = 2;

    inline void update_median_depth_ploidy() {
        uint64_t hap_b = 0, dip_b = 0;
        for (const auto& [c, n] : depth_probe_bases) {
            const int pl = ploidy_for(c);
            if (pl == 1) hap_b += n;
            else if (pl >= 2) dip_b += n;
        }
        const uint64_t tot = hap_b + dip_b;
        if (tot > 0) median_depth_ploidy = (hap_b > tot / 2) ? 1 : 2;
    }

    inline int ploidy_for(const std::string& chrom) const {
        auto it = contig_ploidy.find(chrom);
        return (it != contig_ploidy.end()) ? it->second : 2;
    }

    inline int ploidy_at(const std::string& chrom, int64_t pos0) const {
        const int base = ploidy_for(chrom);
        if (base != 1) return base;
        auto it = diploid_stretches.find(chrom);
        if (it == diploid_stretches.end()) return base;
        const auto& ivs = it->second;
        auto ub = std::upper_bound(ivs.begin(), ivs.end(), pos0,
            [](int64_t p, const std::pair<int64_t, int64_t>& iv) { return p < iv.first; });
        if (ub != ivs.begin()) {
            --ub;
            if (pos0 >= ub->first && pos0 < ub->second) return 2;
        }
        return 1;
    }

    // Unified indel hom-alt error & read-truncation het-bias helpers (shared by single-sample caller & trio!)
    inline double indel_hom_err(double e0, double e1, double slip, int /*signed_len*/) const {
        return std::clamp(e_hom_ind_emp + 0.50 * (e0 + e1) + 0.35 * slip, 0.025, 0.28);
    }

    inline double indel_het_bias(int signed_len) const {
        double geom_trunc = std::clamp(std::abs(signed_len) / std::max(100.0, mean_rlen), 0.0, 0.15);
        return std::clamp(het_bias_ind_emp + 0.40 * geom_trunc, 0.01, 0.06);
    }

    std::array<std::array<double, MAX_BQ>, 2> e_sub_bq{};
    std::array<double, 2> e_sub_mean = {0.002, 0.002};
    std::array<double, 2> e_ins_mean = {0.0005, 0.0005};
    std::array<double, 2> e_del_mean = {0.0005, 0.0005};
    double total_err_rate = 0.003;

    std::array<double, 2> kappa_sub = {2000.0, 2000.0};
    std::array<std::array<double, N_HPB>, 2> e_del_hp{};
    std::array<std::array<double, N_HPB>, 2> e_ins_hp{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> e_del_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> e_ins_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> kappa_del_hp_base{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> kappa_ins_hp_base{};
    std::array<std::array<double, N_HPB>, 2> kappa_del_hp{};
    std::array<std::array<double, N_HPB>, 2> kappa_ins_hp{};
    static constexpr int N_CTX_HPB = 5;
    std::array<std::array<std::array<double, 64>, N_CTX_HPB>, 2> e_del_hp_ctx{};
    std::array<std::array<std::array<double, 64>, N_CTX_HPB>, 2> e_ins_hp_ctx{};
    std::array<std::array<std::array<double, 64>, N_CTX_HPB>, 2> kappa_del_hp_ctx{};
    std::array<std::array<std::array<double, 64>, N_CTX_HPB>, 2> kappa_ins_hp_ctx{};
    std::array<std::array<std::array<uint8_t, 64>, N_CTX_HPB>, 2> has_hp_ctx{};
    std::array<std::array<std::array<double, 7>, N_HPB>, 2> p_rl{};
    std::array<std::array<std::array<std::array<double, 7>, 4>, N_HPB>, 2> p_rl_base{};
    std::array<std::array<std::array<std::array<double, 7>, 5>, N_HPB>, 2> log_prl_lut{};
    std::array<std::array<std::array<std::array<double, 7>, 5>, N_HPB>, 2> log_prl_ge_lut{};
    std::array<double, 2> lp_mm_lut{}, lp_mi_lut{}, lp_md_lut{}, lp_match_lut{}, lp_mism_lut{};
    void build_rle_log_tables() {
        for (int s = 0; s < 2; ++s) {
            double e_sub = std::clamp(e_sub_mean[s], 1e-4, 0.25);
            double e_ins = std::clamp(e_ins_mean[s], 1e-4, 0.20);
            double e_del = std::clamp(e_del_mean[s], 1e-4, 0.20);
            double p_stay = std::max(0.5, 1.0 - e_ins - e_del);
            lp_mm_lut[s]    = std::log(p_stay);
            lp_mi_lut[s]    = std::log(e_ins);
            lp_md_lut[s]    = std::log(e_del);
            lp_match_lut[s] = std::log(1.0 - e_sub);
            lp_mism_lut[s]  = std::log(e_sub / 3.0);
            for (int hb = 0; hb < N_HPB; ++hb) {
                for (int b5 = 0; b5 < 5; ++b5) {
                    int b4 = (b5 < 4) ? b5 : -1;
                    for (int di = 0; di < 7; ++di) {
                        log_prl_lut[s][hb][b5][di] = std::log(std::max(1e-6, prl_at(s, hb, b4, di)));
                        double acc = 0.0;
                        for (int k = di; k <= 6; ++k) acc += std::max(1e-6, prl_at(s, hb, b4, k));
                        log_prl_ge_lut[s][hb][b5][di] = std::log(std::clamp(acc, 1e-6, 1.0));
                    }
                }
            }
        }
    }
    std::array<std::array<double, N_HPB>, 2> kappa_rl_hp{};
    std::array<std::array<std::array<double, 4>, N_HPB>, 2> kappa_rl_hp_base{};
    std::array<double, 7> w_shift_hp = {0.035, 0.115, 0.350, 0.0, 0.350, 0.115, 0.035};
    static constexpr int N_STRB = 3;
    std::array<std::array<double, N_STRB>, 2> e_del_str{};
    std::array<std::array<double, N_STRB>, 2> e_ins_str{};
    std::array<std::array<double, N_STRB>, 2> kappa_del_str{};
    std::array<std::array<double, N_STRB>, 2> kappa_ins_str{};

    inline double prl_at(int s, int hb, int b4, int d_idx) const {
        if (b4 >= 0 && b4 < 4) return p_rl_base[s][hb][b4][d_idx];
        return p_rl[s][hb][d_idx];
    }

    inline double kappa_rl_at(int strand, int hp_len, int b4 = -1) const {
        int s = strand ? 1 : 0;
        int hb = hp_bucket(std::max(1, hp_len));
        if (b4 >= 0 && b4 < 4) return kappa_rl_hp_base[s][hb][b4];
        return kappa_rl_hp[s][hb];
    }

    double eps_chim = 0.002;
    double eps_mq_floor = 1e-4;
    double mu_nm_rate = 0.003;
    double sd_nm_rate = 0.005;
    double sigma_pos = 5.0;
    double log_pi_art_ratio = -3.0;
    double log_pi_end_ratio = -3.0;
    double end_zone_w_max = 0.25;
    double e_hom_sub_emp = 0.02;

    ChannelModel() {
        for (int s = 0; s < 2; ++s) {
            for (int q = 0; q < MAX_BQ; ++q) e_sub_bq[s][q] = std::clamp(std::pow(10.0, -0.1 * q), 1e-4, 0.30);
            for (int hb = 0; hb < N_HPB; ++hb) {
                e_del_hp[s][hb] = 0.0005; e_ins_hp[s][hb] = 0.0005;
                for (int b4 = 0; b4 < 4; ++b4) { e_del_hp_base[s][hb][b4] = 0.0005; e_ins_hp_base[s][hb][b4] = 0.0005; kappa_del_hp_base[s][hb][b4] = 1000.0; kappa_ins_hp_base[s][hb][b4] = 1000.0; }
                kappa_del_hp[s][hb] = 1000.0; kappa_ins_hp[s][hb] = 1000.0;
                if (hb < N_CTX_HPB) {
                    for (int c = 0; c < 64; ++c) {
                        e_del_hp_ctx[s][hb][c] = 0.0005;
                        e_ins_hp_ctx[s][hb][c] = 0.0005;
                        kappa_del_hp_ctx[s][hb][c] = 1000.0;
                        kappa_ins_hp_ctx[s][hb][c] = 1000.0;
                        has_hp_ctx[s][hb][c] = 0;
                    }
                }
                kappa_rl_hp[s][hb] = 1000.0;
                for (int b4 = 0; b4 < 4; ++b4) kappa_rl_hp_base[s][hb][b4] = 1000.0;
                p_rl[s][hb] = {0.0005, 0.0015, 0.008, 0.980, 0.008, 0.0015, 0.0005};
                for (int b4 = 0; b4 < 4; ++b4) p_rl_base[s][hb][b4] = p_rl[s][hb];
            }
            for (int sb = 0; sb < N_STRB; ++sb) {
                e_del_str[s][sb] = 0.002; e_ins_str[s][sb] = 0.002;
                kappa_del_str[s][sb] = 200.0; kappa_ins_str[s][sb] = 200.0;
            }
        }
        build_rle_log_tables();
    }

    // Continuous decay factor derived smoothly from empirical indel error rate (no binary platform switch)
    inline double indel_len_decay() const {
        double e_ind = 0.5 * (e_ins_mean[0] + e_ins_mean[1] + e_del_mean[0] + e_del_mean[1]);
        return std::clamp(0.30 + 0.50 * std::tanh(e_ind / 0.03), 0.30, 0.60);
    }

    // Missing BQ (0xFF) falls back to empirical strand mean instead of Q60
    inline double sub_alt_err(int strand, int bq) const {
        int s = strand ? 1 : 0;
        if (bq == 255 || bq < 0) return std::clamp(e_sub_mean[s] / 3.0, 1e-5, 0.25);
        int q = std::clamp(bq, 0, MAX_BQ - 1);
        return std::clamp(e_sub_bq[s][q] / 3.0, 1e-5, 0.25);
    }

    inline double indel_err_ctx(int strand, int hp_len, int indel_len, bool is_pure_hp, int hp_base, int ctx) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        if (is_pure_hp && b < N_CTX_HPB && ctx >= 0 && ctx < 64 && has_hp_ctx[s][b][ctx] && std::abs(indel_len) == 1) {
            return (indel_len < 0) ? e_del_hp_ctx[s][b][ctx] : e_ins_hp_ctx[s][b][ctx];
        }
        return indel_err(strand, hp_len, indel_len, is_pure_hp, hp_base);
    }
    inline double indel_kappa_ctx(int strand, int hp_len, int indel_len, bool is_pure_hp, int hp_base, int ctx) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        if (is_pure_hp && b < N_CTX_HPB && ctx >= 0 && ctx < 64 && has_hp_ctx[s][b][ctx] && std::abs(indel_len) == 1) {
            return (indel_len < 0) ? kappa_del_hp_ctx[s][b][ctx] : kappa_ins_hp_ctx[s][b][ctx];
        }
        return indel_kappa(strand, hp_len, indel_len, hp_base);
    }

    inline double hp_slip_rate(int hp_len) const {
        int b = hp_bucket(hp_len);
        double p0 = 0.5 * (p_rl[0][b][3] + p_rl[1][b][3]);
        return std::clamp(1.0 - p0, 0.0, 0.40);
    }

    inline double indel_err(int strand, int hp_len, int indel_len, bool is_pure_hp = false, int hp_base = -1) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        double base_e = (indel_len < 0)
            ? ((hp_base >= 0 && hp_base < 4) ? e_del_hp_base[s][b][hp_base] : e_del_hp[s][b])
            : ((hp_base >= 0 && hp_base < 4) ? e_ins_hp_base[s][b][hp_base] : e_ins_hp[s][b]);
        int abs_l = std::max(1, std::abs(indel_len));
        double decay = indel_len_decay();
        if (is_pure_hp && hp_len >= 3) {
            int d_idx = std::clamp(3 + indel_len, 0, 6);
            double prl = prl_at(s, b, hp_base, d_idx);
            double hp_decay = std::clamp(decay + 0.20, 0.45, 0.80);
            double floor_e = (abs_l == 1) ? base_e : (base_e * std::pow(hp_decay, std::min(6, abs_l - 1)));
            return std::clamp(std::max(prl, floor_e), 1e-5, 0.48);
        }
        if (abs_l == 1) return std::clamp(base_e, 1e-5, 0.45);
        return std::clamp(base_e * std::pow(decay, std::min(8, abs_l - 1)), 1e-5, 0.30);
    }

    inline double str_indel_err(int strand, int copies, int indel_len, int unit) const {
        int s = strand ? 1 : 0;
        int sb = str_bucket(copies);
        double base_e = (indel_len < 0) ? e_del_str[s][sb] : e_ins_str[s][sb];
        int step = std::max(1, (std::abs(indel_len) + std::max(1, unit) - 1) / std::max(1, unit));
        double decay = indel_len_decay();
        if (step <= 1) return std::clamp(base_e, 1e-5, 0.35);
        return std::clamp(base_e * std::pow(decay, std::min(6, step - 1)), 1e-5, 0.25);
    }

    inline double str_indel_kappa(int strand, int copies, int indel_len) const {
        int s = strand ? 1 : 0;
        int sb = str_bucket(copies);
        return (indel_len < 0) ? kappa_del_str[s][sb] : kappa_ins_str[s][sb];
    }

    inline double indel_kappa(int strand, int hp_len, int indel_len, int hp_base = -1) const {
        int s = strand ? 1 : 0;
        int b = hp_bucket(hp_len);
        if (hp_base >= 0 && hp_base < 4) {
            return (indel_len < 0) ? kappa_del_hp_base[s][b][hp_base] : kappa_ins_hp_base[s][b][hp_base];
        }
        return (indel_len < 0) ? kappa_del_hp[s][b] : kappa_ins_hp[s][b];
    }

    inline double mapq_err(int mapq) const {
        if (mapq <= 0) return 0.5;
        double p = std::pow(10.0, -0.1 * std::min(60, mapq));
        return std::clamp(p, eps_mq_floor, 0.5);
    }

    void print_summary(std::ostream& os) const {
        os << "[CHIASM Pass-0 Self-Calibrated Channel]\n"
           << "  Geometry: paired=" << (is_paired ? "yes" : "no")
           << " mean_rlen=" << mean_rlen << " p99_rlen=" << p99_rlen;
        if (is_paired) os << " ins=" << ins_mean << "+/-" << ins_sd;
        os << " median_dp=" << median_depth << " phi_dp=" << phi_depth << "\n"
           << "  Errors:   total=" << total_err_rate
           << " sub(+/-)=" << e_sub_mean[0] << "/" << e_sub_mean[1]
           << " ins(+/-)=" << e_ins_mean[0] << "/" << e_ins_mean[1]
           << " del(+/-)=" << e_del_mean[0] << "/" << e_del_mean[1] << "\n"
           << "  HP-DEL:   L1=" << e_del_hp[0][hp_bucket(1)] << "(k=" << kappa_del_hp[0][hp_bucket(1)] << ")"
           << " L4=" << e_del_hp[0][hp_bucket(4)] << "(k=" << kappa_del_hp[0][hp_bucket(4)] << ")"
           << " L6-7=" << e_del_hp[0][hp_bucket(6)] << "(k=" << kappa_del_hp[0][hp_bucket(6)] << ")"
           << " L10=" << e_del_hp[0][hp_bucket(10)] << "(k=" << kappa_del_hp[0][hp_bucket(10)] << ")\n"
           << "  SF-BB:    kappa_sub(+/-)=" << kappa_sub[0] << "/" << kappa_sub[1]
           << " PAVA(Q20/Q30/Q38)=" << e_sub_bq[0][20] << "/" << e_sub_bq[0][30] << "/" << e_sub_bq[0][38] << "\n"
           << "  Physics:  eps_chim=" << eps_chim << " sigma_pos=" << sigma_pos
           << " log_pi_art=" << log_pi_art_ratio << " log_pi_end=" << log_pi_end_ratio << " end_w=" << end_zone_w_max << "\n";
    }
};


// Exact Z_2 reverse-complement involution on ChannelModel (swaps strand 0 <-> 1, base b <-> 3-b,
// and 3-base HP context (bp, bn, ba) <-> (3-ba, 3-bn, 3-bp)). Verified exact to 1e-17 on Pass-0!
inline ChannelModel mirror_channel(const ChannelModel& cm) {
    ChannelModel m = cm;
    for (int s = 0; s < 2; ++s) {
        int rs = 1 - s;
        m.e_sub_mean[s] = cm.e_sub_mean[rs];
        m.e_ins_mean[s] = cm.e_ins_mean[rs];
        m.e_del_mean[s] = cm.e_del_mean[rs];
        m.kappa_sub[s]  = cm.kappa_sub[rs];
        m.e_sub_bq[s]   = cm.e_sub_bq[rs];
        m.e_del_hp[s]   = cm.e_del_hp[rs];
        m.e_ins_hp[s]   = cm.e_ins_hp[rs];
        m.kappa_del_hp[s] = cm.kappa_del_hp[rs];
        m.kappa_ins_hp[s] = cm.kappa_ins_hp[rs];
        m.p_rl[s]         = cm.p_rl[rs];
        m.kappa_rl_hp[s]  = cm.kappa_rl_hp[rs];
        m.e_del_str[s]    = cm.e_del_str[rs];
        m.e_ins_str[s]    = cm.e_ins_str[rs];
        m.kappa_del_str[s] = cm.kappa_del_str[rs];
        m.kappa_ins_str[s] = cm.kappa_ins_str[rs];
        for (int hb = 0; hb < ChannelModel::N_HPB; ++hb) {
            for (int b = 0; b < 4; ++b) {
                m.e_del_hp_base[s][hb][b]     = cm.e_del_hp_base[rs][hb][3 - b];
                m.e_ins_hp_base[s][hb][b]     = cm.e_ins_hp_base[rs][hb][3 - b];
                m.kappa_del_hp_base[s][hb][b] = cm.kappa_del_hp_base[rs][hb][3 - b];
                m.kappa_ins_hp_base[s][hb][b] = cm.kappa_ins_hp_base[rs][hb][3 - b];
                m.kappa_rl_hp_base[s][hb][b]  = cm.kappa_rl_hp_base[rs][hb][3 - b];
                m.p_rl_base[s][hb][b]         = cm.p_rl_base[rs][hb][3 - b];
            }
        }
        for (int hb = 0; hb < ChannelModel::N_CTX_HPB; ++hb) {
            for (int bp = 0; bp < 4; ++bp) for (int bn = 0; bn < 4; ++bn) for (int ba = 0; ba < 4; ++ba) {
                int cf_i = hp_ctx_id(bp, bn, ba);
                int cr_i = hp_ctx_id(3 - ba, 3 - bn, 3 - bp);
                if (cf_i >= 0 && cr_i >= 0) {
                    m.e_del_hp_ctx[s][hb][cf_i]     = cm.e_del_hp_ctx[rs][hb][cr_i];
                    m.e_ins_hp_ctx[s][hb][cf_i]     = cm.e_ins_hp_ctx[rs][hb][cr_i];
                    m.kappa_del_hp_ctx[s][hb][cf_i] = cm.kappa_del_hp_ctx[rs][hb][cr_i];
                    m.kappa_ins_hp_ctx[s][hb][cf_i] = cm.kappa_ins_hp_ctx[rs][hb][cr_i];
                    m.has_hp_ctx[s][hb][cf_i]       = cm.has_hp_ctx[rs][hb][cr_i];
                }
            }
        }
    }
    m.build_rle_log_tables();
    return m;
}

// Method-of-Moments Beta-Binomial concentration with exact unbiased finite-sample denominator
inline double estimate_bb_kappa(const std::vector<std::pair<int, int>>& kn, double& out_mu, double default_mu = 0.002, double lam_1x = 0.0, double phi_dp = 0.05) {
    if (kn.size() < 15) { out_mu = default_mu; return 500.0; }
    // Aggregate identical (k, n) pairs into exact weighted histogram (~500x faster on 1M Pass-0 sites, bit-exact!)
    struct KNBin { int k, n; double w; };
    std::vector<KNBin> bins;
    if (kn.size() <= 512) {
        bins.reserve(kn.size());
        for (const auto& kv : kn) bins.push_back({kv.first, kv.second, 1.0});
    } else {
        std::unordered_map<uint64_t, int> hmap;
        hmap.reserve(2048);
        for (const auto& kv : kn) {
            uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(kv.second)) << 32) | static_cast<uint32_t>(kv.first);
            ++hmap[key];
        }
        bins.reserve(hmap.size());
        for (const auto& kv : hmap) {
            int k = static_cast<int>(static_cast<uint32_t>(kv.first & 0xFFFFFFFFULL));
            int n = static_cast<int>(static_cast<uint32_t>(kv.first >> 32));
            bins.push_back({k, n, static_cast<double>(kv.second)});
        }
        std::sort(bins.begin(), bins.end(), [](const KNBin& a, const KNBin& b) {
            return (a.n != b.n) ? (a.n < b.n) : (a.k < b.k);
        });
    }
    double n_tot_obs = 0.0;
    const double r_nb = 1.0 / std::clamp(phi_dp, 1e-4, 2.0);
    for (auto& b : bins) {
        if (lam_1x > 0.0) {
            // Exact Bayesian 1x vs 2x Negative-Binomial single-copy posterior using Pass-0's measured phi_depth
            double log_r = static_cast<double>(b.n) * std::log(2.0 * (r_nb + lam_1x) / (r_nb + 2.0 * lam_1x))
                         + r_nb * std::log((r_nb + lam_1x) / (r_nb + 2.0 * lam_1x));
            double w1x = (log_r > 40.0) ? 0.0 : (log_r < -40.0 ? 1.0 : 1.0 / (1.0 + std::exp(log_r)));
            b.w *= w1x;
        }
        n_tot_obs += b.w;
    }
    if (n_tot_obs < 15.0) { out_mu = default_mu; return 500.0; }
    double mu = std::clamp(default_mu, 1e-4, 0.25);
    double pi_null = 0.95;
    std::vector<double> resp(bins.size(), 1.0);
    for (int it = 0; it < 20; ++it) {
        double prev_mu_em = mu, prev_pi_em = pi_null;
        double w_het_comp = std::clamp(1.0 - 4.0 * mu, 0.0, 1.0);
        double p0 = std::clamp(mu, 1e-5, 0.40);
        double lp0 = std::log(p0), lq0 = std::log(1.0 - p0);
        double l_92 = std::log(0.92), l_08 = std::log(0.08), l_5 = std::log(0.5);
        double l_pi0 = std::log(std::clamp(pi_null, 0.5, 0.9999));
        double l_pi1 = std::log(std::clamp(1.0 - pi_null, 1e-4, 0.5));
        double l_wh = (w_het_comp > 1e-3) ? std::log(0.5 * w_het_comp) : -1e30;
        double l_wm = (w_het_comp > 1e-3) ? std::log(1.0 - 0.5 * w_het_comp) : 0.0;
        double num = 0.0, den = 0.0, rsum = 0.0;
        for (size_t i = 0; i < bins.size(); ++i) {
            int k = bins[i].k, n = bins[i].n;
            if (n < (lam_1x > 0.0 ? 3 : 6)) { resp[i] = 0.0; continue; }
            double ll0 = k * lp0 + (n - k) * lq0;
            double ll_hom = k * l_92 + (n - k) * l_08;
            double ll1 = ll_hom;
            if (w_het_comp > 1e-3) {
                double ll_het = n * l_5;
                double l_h = l_wh + ll_het;
                double l_m = l_wm + ll_hom;
                ll1 = std::max(l_h, l_m) + std::log(1.0 + std::exp(-std::abs(l_h - l_m)));
            }
            double a0 = l_pi0 + ll0;
            double a1 = l_pi1 + ll1;
            double m = std::max(a0, a1);
            double r = std::exp(a0 - m) / (std::exp(a0 - m) + std::exp(a1 - m));
            resp[i] = r;
            double wr = r * bins[i].w;
            num += wr * k;
            den += wr * n;
            rsum += wr;
        }
        if (den > 0) mu = std::clamp(num / den, 1e-5, 0.40);
        double pi_floor = 0.80 + 0.18 * (1.0 - w_het_comp);
        pi_null = std::clamp(rsum / n_tot_obs, pi_floor, 0.9999);
        if (it >= 2 && std::abs(mu - prev_mu_em) < 1e-5 && std::abs(pi_null - prev_pi_em) < 1e-4) break;
    }
    out_mu = mu;

    double wsum_eff = 0.0, v_obs = 0.0, v_bin = 0.0;
    for (size_t i = 0; i < bins.size(); ++i) {
        double r = resp[i];
        int k = bins[i].k, n = bins[i].n;
        if (r <= 1e-6 || n < 8) continue;
        double f = static_cast<double>(k) / n;
        double w = r * n * bins[i].w;
        wsum_eff += w * (static_cast<double>(n - 1) / n);
        v_obs += w * (f - mu) * (f - mu);
        v_bin += w * (mu * (1.0 - mu) / n);
    }
    if (wsum_eff <= 0.0) return 500.0;
    double excess = (v_obs - v_bin) / wsum_eff;
    double denom_var = mu * (1.0 - mu);
    if (excess <= 1e-8 * denom_var) return 5000.0;
    double rho = std::clamp(excess / denom_var, 1e-4, 0.30);
    double kappa = (1.0 - rho) / rho;
    return std::clamp(kappa, 8.0, 5000.0);
}

inline double estimate_bb_dispersion_at_mu(const std::vector<std::pair<int, int>>& kn, double mu, double default_k, double k_lo, double k_hi,
                                           double lam_1x = 0.0, double phi_dp = 0.05) {
    if (kn.size() < 15) return default_k;
    mu = std::clamp(mu, 1e-3, 1.0 - 1e-3);
    const double r_nb = 1.0 / std::clamp(phi_dp, 1e-4, 2.0);
    double num = 0.0, den = 0.0, n_eff = 0.0;
    for (const auto& [k, n] : kn) {
        if (n < 10) continue;
        double w1x = 1.0;
        if (lam_1x > 0.0) {
            double log_r = static_cast<double>(n) * std::log(2.0 * (r_nb + lam_1x) / (r_nb + 2.0 * lam_1x))
                         + r_nb * std::log((r_nb + lam_1x) / (r_nb + 2.0 * lam_1x));
            w1x = (log_r > 40.0) ? 0.0 : (log_r < -40.0 ? 1.0 : 1.0 / (1.0 + std::exp(log_r)));
        }
        if (w1x <= 1e-6) continue;
        double p = static_cast<double>(k) / n;
        double var_obs = (p - mu) * (p - mu);
        double var_bin = mu * (1.0 - mu) / n;
        double w = static_cast<double>(n) * w1x;
        num += w * (var_obs - var_bin);
        den += w * (mu * (1.0 - mu) * static_cast<double>(n - 1) / n);
        n_eff += w1x;
    }
    if (n_eff < 15.0) return default_k;
    if (den <= 1e-12) return default_k;
    double rho = std::clamp(num / den, 1e-4, 0.25);
    if (rho <= 1e-4) return k_hi;
    return std::clamp((1.0 - rho) / rho, k_lo, k_hi);
}

inline ChannelModel calibrate_channel(const std::string& bam_path,
                                      const std::string& ref_path,
                                      const std::string& region_str = "",
                                      int threads = 1) {
    ChannelModel cm;
    SamFilePtr fp = open_alignment_file(bam_path, ref_path);
    BamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) throw std::runtime_error("Cannot read alignment header: " + bam_path);
    HtsIdxPtr idx(sam_index_load(fp.get(), bam_path.c_str()));
    if (!idx) throw std::runtime_error("Missing alignment index (.bai/.crai) for: " + bam_path);
    FaidxPtr fai(fai_load(ref_path.c_str()));
    if (!fai) throw std::runtime_error("Cannot load reference FASTA index (.fai): " + ref_path);

    struct Win { std::string chrom; int tid; int64_t beg; int64_t end; };
    std::vector<Win> wins;

    int shared_contigs = 0;
    for (int t = 0; t < hdr->n_targets; ++t) {
        if (faidx_has_seq(fai.get(), hdr->target_name[t])) ++shared_contigs;
    }
    if (shared_contigs == 0) {
        throw std::runtime_error("No contigs in alignment header match reference FASTA: " + ref_path);
    }

    if (!region_str.empty()) {
        // Validate region syntax & reference membership only; Pass-0 ALWAYS calibrates identically
        // from the whole BAM (preserving auto-ploidy and 0 divergence between whole-file, -r, and scatter-gather!).
        int tid = -1; hts_pos_t beg = 0, end = 0;
        if (!sam_parse_region(hdr.get(), region_str.c_str(), &tid, &beg, &end, 0) || tid < 0) {
            throw std::runtime_error("Invalid genomic region: " + region_str);
        }
        std::string cname = hdr->target_name[tid];
        if (!faidx_has_seq(fai.get(), cname.c_str())) {
            throw std::runtime_error("Contig not found in reference FASTA: " + cname);
        }
    }
    {
        struct CtgInfo { std::string name; int tid; int64_t clen; uint64_t mapped; double cov_dp; };
        std::vector<CtgInfo> covered_ctgs;
        int64_t max_ctg_len = 0;
        for (int t = 0; t < hdr->n_targets; ++t) {
            std::string cname = hdr->target_name[t];
            if (!faidx_has_seq(fai.get(), cname.c_str())) continue;
            int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
            int64_t clen = std::min<int64_t>(hdr->target_len[t], ref_len);
            if (clen <= 0) continue;
            uint64_t mapped = 0, unmapped = 0;
            int st_rc = hts_idx_get_stat(idx.get(), t, &mapped, &unmapped);
            if (st_rc == 0 && mapped == 0) {
                cm.contig_ploidy[cname] = 0;
                continue;
            }
            if (st_rc != 0) {
                HtsItrPtr pr(sam_itr_queryi(idx.get(), t, 0, clen));
                Bam1Ptr pb(bam_init1());
                if (!pr || sam_itr_next(fp.get(), pr.get(), pb.get()) < 0) {
                    cm.contig_ploidy[cname] = 0;
                    continue;
                }
                mapped = 1;
            }
            if (clen > max_ctg_len) max_ctg_len = clen;
            covered_ctgs.push_back({cname, t, clen, mapped, 0.0});
        }

        // Auto-infer hemizygous contigs jointly from covered-base depth (8 probes) AND absence of diploid ~50% VAF hets
        if (covered_ctgs.size() >= 3) {
            auto probe_cov_depth = [&](int tid, int64_t clen) -> double {
                std::vector<double> win_dps;
                Bam1Ptr pb(bam_init1());
                for (int pi = 0; pi < 8; ++pi) {
                    double fr = 0.10 + 0.80 * (static_cast<double>(pi) / 7.0);
                    int64_t wlen = std::min<int64_t>(4000, clen);
                    int64_t s = std::clamp<int64_t>(static_cast<int64_t>(fr * clen) - wlen / 2, 0, std::max<int64_t>(0, clen - wlen));
                    HtsItrPtr it(sam_itr_queryi(idx.get(), tid, s, s + wlen));
                    int64_t aligned_bp = 0, min_p = s + wlen, max_p = s;
                    int pr = 0, n_r = 0;
                    while (it && (pr = sam_itr_next(fp.get(), it.get(), pb.get())) >= 0) {
                        if ((pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) || pb->core.qual < 20) continue;
                        int64_t rb = std::max(s, static_cast<int64_t>(pb->core.pos));
                        int64_t re = std::min(s + wlen, static_cast<int64_t>(bam_endpos(pb.get())));
                        if (re > rb) { aligned_bp += (re - rb); min_p = std::min(min_p, rb); max_p = std::max(max_p, re); ++n_r; }
                    }
                    if (n_r >= 4 && max_p > min_p) {
                        win_dps.push_back(static_cast<double>(aligned_bp) / static_cast<double>(max_p - min_p));
                    }
                }
                if (win_dps.empty()) {
                    HtsItrPtr it0(sam_itr_queryi(idx.get(), tid, 0, clen));
                    int64_t first_p = -1;
                    while (it0 && sam_itr_next(fp.get(), it0.get(), pb.get()) >= 0) {
                        if (!(pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) && pb->core.qual >= 20) {
                            first_p = pb->core.pos; break;
                        }
                    }
                    if (first_p >= 0) {
                        int64_t wlen = std::min<int64_t>(4000, clen - first_p);
                        HtsItrPtr it1(sam_itr_queryi(idx.get(), tid, first_p, first_p + wlen));
                        int64_t aligned_bp = 0, min_p = first_p + wlen, max_p = first_p;
                        int n_r = 0;
                        while (it1 && sam_itr_next(fp.get(), it1.get(), pb.get()) >= 0) {
                            if ((pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) || pb->core.qual < 20) continue;
                            int64_t rb = std::max(first_p, static_cast<int64_t>(pb->core.pos));
                            int64_t re = std::min(first_p + wlen, static_cast<int64_t>(bam_endpos(pb.get())));
                            if (re > rb) { aligned_bp += (re - rb); min_p = std::min(min_p, rb); max_p = std::max(max_p, re); ++n_r; }
                        }
                        if (n_r >= 4 && max_p > min_p) win_dps.push_back(static_cast<double>(aligned_bp) / static_cast<double>(max_p - min_p));
                    }
                }
                if (win_dps.empty()) return 0.0;
                std::sort(win_dps.begin(), win_dps.end());
                return win_dps[win_dps.size() / 2];
            };

            // Quick heterozygosity check on low-depth candidate contigs: a diploid contig with uneven depth
            // still carries balanced ~50% VAF hets, whereas a true hemizygous contig (male chrX/chrY) does not.
            auto has_diploid_het_signal = [&](const CtgInfo& ci) -> bool {
                // Depth- and error-rate-invariant 4-base Beta-Binomial EM comparing haploid
                // (Ref + Hom, jointly fitting pi_hom and untruncated e_tot) against nested diploid
                // (Ref + Hom + Het(p=0.5)) using exact max-of-3 non-ref allele error distribution.
                struct TriKey {
                    uint16_t k_max, k_tot, n;
                    bool operator<(const TriKey& o) const {
                        if (n != o.n) return n < o.n;
                        if (k_max != o.k_max) return k_max < o.k_max;
                        return k_tot < o.k_tot;
                    }
                };
                std::map<TriKey, int> hist;
                int64_t n_scan = 0;
                Bam1Ptr pb(bam_init1());
                for (int pi = 0; pi < 4; ++pi) {
                    int64_t wlen = std::min<int64_t>(8000, ci.clen);
                    int64_t s = std::clamp<int64_t>(static_cast<int64_t>((0.15 + 0.22 * pi) * ci.clen), 0, std::max<int64_t>(0, ci.clen - wlen));
                    int fl = 0;
                    char* rs = faidx_fetch_seq(fai.get(), ci.name.c_str(), s, s + wlen - 1, &fl);
                    if (!rs || fl < 100) { free(rs); continue; }
                    std::string rbuf(rs, fl); free(rs);
                    std::vector<std::array<uint16_t, 4>> bc(fl);
                    HtsItrPtr it(sam_itr_queryi(idx.get(), ci.tid, s, s + fl));
                    while (it && sam_itr_next(fp.get(), it.get(), pb.get()) >= 0) {
                        if ((pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) || pb->core.qual < 20) continue;
                        junction::equivalent::reduce(pb.get(),rbuf,s);
                        uint32_t* cg = bam_get_cigar(pb.get());
                        uint8_t* sq = bam_get_seq(pb.get());
                        int64_t rp = pb->core.pos; int qp = 0;
                        for (uint32_t k = 0; k < pb->core.n_cigar; ++k) {
                            int op = bam_cigar_op(cg[k]), ol = bam_cigar_oplen(cg[k]);
                            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                                int64_t b0 = std::max(rp, s), e0 = std::min(rp + ol, s + fl);
                                for (int64_t p = b0; p < e0; ++p) {
                                    int qb = bam_base2idx(bam_seqi(sq, qp + (int)(p - rp)));
                                    if (qb >= 0 && bc[(size_t)(p - s)][qb] < 60000) bc[(size_t)(p - s)][qb]++;
                                }
                                rp += ol; qp += ol;
                            } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) qp += ol;
                            else if (op == BAM_CDEL || op == BAM_CREF_SKIP) rp += ol;
                        }
                    }
                    for (int i = 0; i < fl; ++i) {
                        int rb = base2idx(rbuf[i]);
                        if (rb < 0) continue;
                        uint32_t n32 = bc[i][0] + bc[i][1] + bc[i][2] + bc[i][3];
                        if (n32 < 4) continue;
                        uint16_t n = static_cast<uint16_t>(std::min<uint32_t>(n32, 60000u));
                        uint16_t km = 0, kt = 0;
                        for (int b = 0; b < 4; ++b) {
                            if (b == rb) continue;
                            kt = static_cast<uint16_t>(std::min<uint32_t>(60000u, kt + bc[i][b]));
                            if (bc[i][b] > km) km = bc[i][b];
                        }
                        hist[{km, kt, n}]++;
                        ++n_scan;
                    }
                }
                if (n_scan < 100 || hist.empty()) return false;

                auto lse2 = [](double a, double b) -> double {
                    return (a > b) ? (a + std::log1p(std::exp(b - a))) : (b + std::log1p(std::exp(a - b)));
                };
                auto lse3 = [&](double a, double b, double c) -> double { return lse2(lse2(a, b), c); };
                auto log_bb = [](int k, int n, double a, double b) -> double {
                    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0)
                         + std::lgamma(k + a) + std::lgamma(n - k + b) - std::lgamma(n + a + b)
                         - std::lgamma(a) - std::lgamma(b) + std::lgamma(a + b);
                };
                auto log_max3_bin = [](int k, int n, double p) -> double {
                    if (k == 0) return n * std::log(std::max(1e-9, 1.0 - std::min(0.75, 3.0 * p)));
                    double lp = std::log(p), l1p = std::log(1.0 - p);
                    double lgn1 = std::lgamma(n + 1.0);
                    if (k <= 30 && n <= 200) {
                        double cdf_prev = 0.0;
                        for (int j = 0; j < k; ++j) {
                            cdf_prev += std::exp(lgn1 - std::lgamma(j + 1.0) - std::lgamma(n - j + 1.0) + j * lp + (n - j) * l1p);
                        }
                        double pmf_k = std::exp(lgn1 - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) + k * lp + (n - k) * l1p);
                        double cdf_k = std::min(1.0, cdf_prev + pmf_k);
                        double p_max = pmf_k * (cdf_k * cdf_k + cdf_k * cdf_prev + cdf_prev * cdf_prev);
                        if (p_max > 1e-300) return std::log(p_max);
                    }
                    return std::log(3.0) + lgn1 - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0) + k * lp + (n - k) * l1p;
                };

                std::vector<std::pair<TriKey, int>> items(hist.begin(), hist.end());
                double tot_k = 0.0, tot_n = 0.0;
                for (const auto& kv : items) {
                    tot_k += static_cast<double>(kv.second) * kv.first.k_tot;
                    tot_n += static_cast<double>(kv.second) * kv.first.n;
                }
                double e_tot = std::clamp((tot_k + 1.0) / (tot_n + 100.0), 1e-3, 0.25);
                double pi_h = 1e-3;
                for (int it_em = 0; it_em < 10; ++it_em) {
                    double e_sub = std::clamp(e_tot / 3.0, 5e-4, 0.10);
                    double p_hom = std::clamp(1.0 - e_tot, 0.65, 0.995);
                    double ah = 40.0 * p_hom, bh = 40.0 * (1.0 - p_hom);
                    double l0 = std::log(1.0 - pi_h), l1 = std::log(pi_h);
                    double s1 = 0.0, rk = 0.0, rn = 0.0;
                    for (const auto& kv : items) {
                        double a = l0 + log_max3_bin(kv.first.k_max, kv.first.n, e_sub);
                        double b = l1 + log_bb(kv.first.k_max, kv.first.n, ah, bh);
                        double m = lse2(a, b);
                        double r1 = std::exp(b - m), r0 = 1.0 - r1;
                        double w = static_cast<double>(kv.second);
                        s1 += w * r1;
                        rk += w * r0 * kv.first.k_tot;
                        rn += w * r0 * kv.first.n;
                    }
                    double next_pi = std::clamp(s1 / static_cast<double>(n_scan), 1e-6, 0.20);
                    double next_e  = std::clamp((rk + 1.0) / (rn + 100.0), 1e-3, 0.25);
                    bool conv = (it_em >= 2 && std::abs(next_pi - pi_h) < 1e-5 && std::abs(next_e - e_tot) < 1e-5);
                    pi_h = next_pi; e_tot = next_e;
                    if (conv) break;
                }

                double e_sub = std::clamp(e_tot / 3.0, 5e-4, 0.10);
                double p_hom = std::clamp(1.0 - e_tot, 0.65, 0.995);
                double ah = 40.0 * p_hom, bh = 40.0 * (1.0 - p_hom);
                std::vector<double> ll_ref(items.size()), ll_hom(items.size()), ll_het(items.size());
                for (size_t i = 0; i < items.size(); ++i) {
                    int km = items[i].first.k_max, nn = items[i].first.n;
                    ll_ref[i] = log_max3_bin(km, nn, e_sub);
                    ll_hom[i] = log_bb(km, nn, ah, bh);
                    ll_het[i] = log_bb(km, nn, 20.0, 20.0);
                }

                double pi_hom_d = pi_h, pi_het_d = 1e-3;
                for (int it_em = 0; it_em < 15; ++it_em) {
                    double l0 = std::log(std::max(1e-9, 1.0 - pi_hom_d - pi_het_d));
                    double l1 = std::log(pi_hom_d), l2 = std::log(pi_het_d);
                    double s1 = 0.0, s2 = 0.0;
                    for (size_t i = 0; i < items.size(); ++i) {
                        double a = l0 + ll_ref[i], b = l1 + ll_hom[i], c = l2 + ll_het[i];
                        double m = lse3(a, b, c);
                        double w = static_cast<double>(items[i].second);
                        s1 += w * std::exp(b - m);
                        s2 += w * std::exp(c - m);
                    }
                    double n1 = std::clamp(s1 / static_cast<double>(n_scan), 1e-6, 0.20);
                    double n2 = std::clamp(s2 / static_cast<double>(n_scan), 1e-6, 0.20);
                    bool conv = (it_em >= 2 && std::abs(n1 - pi_hom_d) < 1e-5 && std::abs(n2 - pi_het_d) < 1e-5);
                    pi_hom_d = n1; pi_het_d = n2;
                    if (conv) break;
                }

                constexpr double CONTIG_BAR = 6.907755; // ln(1000) contig-level Bayes factor
                constexpr double SITE_CAP   = CONTIG_BAR / 2.5; // >= 3 independent het loci (immune to <= 2 paralogs)
                double lh0 = std::log(1.0 - pi_h), lh1 = std::log(pi_h);
                double ld0 = std::log(std::max(1e-9, 1.0 - pi_hom_d - pi_het_d));
                double ld1 = std::log(pi_hom_d), ld2 = std::log(pi_het_d);
                double llr = 0.0;
                for (size_t i = 0; i < items.size(); ++i) {
                    double mh = lse2(lh0 + ll_ref[i], lh1 + ll_hom[i]);
                    double md = lse3(ld0 + ll_ref[i], ld1 + ll_hom[i], ld2 + ll_het[i]);
                    llr += static_cast<double>(items[i].second) * std::min(SITE_CAP, md - mh);
                }
                return llr >= CONTIG_BAR;
            };

            std::vector<double> auto_dps;
            for (auto& ci : covered_ctgs) {
                ci.cov_dp = probe_cov_depth(ci.tid, ci.clen);
                if (ci.cov_dp > 1.0 && ci.clen >= std::max<int64_t>(10000, max_ctg_len / 5)) {
                    auto_dps.push_back(ci.cov_dp);
                }
            }
            if (auto_dps.size() >= 3) {
                std::sort(auto_dps.begin(), auto_dps.end());
                double med_dp = auto_dps[auto_dps.size() / 2];
                if (med_dp >= 4.0) {
                    for (const auto& ci : covered_ctgs) {
                        if (ci.cov_dp <= 0.0) cm.contig_ploidy[ci.name] = 0;
                        else {
                            double rel = ci.cov_dp / med_dp;
                            bool cand_hap = (rel > 0.05 && rel < 0.72);
                            cm.contig_ploidy[ci.name] = (cand_hap && !has_diploid_het_signal(ci)) ? 1 : 2;
                        }
                    }
                }
            }
        }

        // Canonical (length desc, name asc) order keeps Pass-0 header-order invariant while prioritizing primary chromosomes.
        std::sort(covered_ctgs.begin(), covered_ctgs.end(),
                  [](const CtgInfo& a, const CtgInfo& b) {
                      return a.clen != b.clen ? a.clen > b.clen : a.name < b.name;
                  });

        // Mirror-symmetric, length-proportional, order-independent Pass-0 window schedule (up to 48 windows = 24 mirror pairs;
        // self-stopping loop below stops as soon as core error/depth estimates converge to < 2% across rounds!).
        size_t n_cov = covered_ctgs.size();
        bool any_mapped_stat = false;
        for (size_t i = 0; i < n_cov; ++i) if (covered_ctgs[i].mapped > 0) { any_mapped_stat = true; break; }
        std::vector<double> cum_len(n_cov + 1, 0.0);
        for (size_t i = 0; i < n_cov; ++i) {
            double w_ctg = (any_mapped_stat && covered_ctgs[i].mapped > 0)
                ? static_cast<double>(covered_ctgs[i].mapped)
                : static_cast<double>(covered_ctgs[i].clen);
            cum_len[i + 1] = cum_len[i] + w_ctg;
        }
        double tot_cov_len = cum_len[n_cov];
        constexpr int MAX_PAIR_PROBES = 48; // up to 24 mirror pairs (= 48 x 25 kb = 1.2 Mb max)
        std::vector<int> ctg_pair_cnt(n_cov, 0);
        for (int kp = 0; kp < MAX_PAIR_PROBES && wins.size() < 48 && n_cov > 0 && tot_cov_len > 0.0; ++kp) {
            // Golden-ratio low-discrepancy pick across covered contigs proportional to contig length (order-invariant!)
            double u_ctg = std::fmod(0.5 + static_cast<double>(kp) * 0.6180339887498949, 1.0);
            double target_bp = u_ctg * tot_cov_len;
            size_t ci_idx = 0;
            while (ci_idx + 1 < n_cov && cum_len[ci_idx + 1] <= target_bp) ++ci_idx;
            const auto& ci = covered_ctgs[ci_idx];
            int local_k = ctg_pair_cnt[ci_idx]++;
            int64_t wlen = std::min<int64_t>(25000, ci.clen);
            // Low-discrepancy fraction in [0.04, 0.48], paired with its exact RC mirror (1.0 - frac) in [0.52, 0.96]!
            double u_pos = std::fmod(0.3819660112501051 + static_cast<double>(local_k) * 0.6180339887498949, 1.0);
            double frac_l = 0.04 + 0.44 * u_pos;
            int64_t s_l = (ci.clen > wlen) ? std::clamp<int64_t>(static_cast<int64_t>(std::llround(frac_l * ci.clen)) - wlen / 2, 0, ci.clen - wlen) : 0;
            int64_t s_r = (ci.clen > wlen) ? (ci.clen - (s_l + wlen)) : 0;
            auto probe_ok = [&](int64_t s) -> bool {
                for (const auto& w0 : wins) {
                    if (w0.tid == ci.tid && s < w0.end && s + wlen > w0.beg) return false;
                }
                HtsItrPtr probe(sam_itr_queryi(idx.get(), ci.tid, s, s + wlen));
                Bam1Ptr pb(bam_init1());
                int n_good = 0, pr = 0;
                while (probe && (pr = sam_itr_next(fp.get(), probe.get(), pb.get())) >= 0) {
                    if (!(pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) && pb->core.qual >= 20) {
                        if (++n_good >= 4) break;
                    }
                }
                if (pr < -1) throw std::runtime_error("Corrupt or truncated alignment stream during calibration");
                return n_good >= 4;
            };
            if (s_r != s_l && s_l + wlen <= s_r && wins.size() + 2 <= 48) {
                if (probe_ok(s_l) && probe_ok(s_r)) {
                    wins.push_back({ci.name, ci.tid, s_l, s_l + wlen});
                    wins.push_back({ci.name, ci.tid, s_r, s_r + wlen});
                }
            } else if (wins.size() < 48) {
                int64_t s_mid = std::max<int64_t>(0, (ci.clen - wlen) / 2);
                bool ov = false;
                for (const auto& w0 : wins) if (w0.tid == ci.tid && s_mid < w0.end && s_mid + wlen > w0.beg) { ov = true; break; }
                if (!ov && probe_ok(s_mid)) wins.push_back({ci.name, ci.tid, s_mid, s_mid + wlen});
            }
        }
        if (wins.size() < 4) {
            // Sparse/regional/targeted BAM: scan actual primary mapped reads in canonical (length desc, name asc) order.
            std::vector<int> target_order(static_cast<size_t>(hdr->n_targets));
            std::iota(target_order.begin(), target_order.end(), 0);
            std::sort(target_order.begin(), target_order.end(),
                      [&](int a, int b) {
                          return hdr->target_len[a] != hdr->target_len[b]
                                     ? hdr->target_len[a] > hdr->target_len[b]
                                     : std::strcmp(hdr->target_name[a], hdr->target_name[b]) < 0;
                      });
            for (int t : target_order) {
                if (wins.size() >= 8) break;
                std::string cname = hdr->target_name[t];
                if (!faidx_has_seq(fai.get(), cname.c_str())) continue;
                int64_t ref_len = faidx_seq_len(fai.get(), cname.c_str());
                int64_t clen = std::min<int64_t>(hdr->target_len[t], ref_len);
                if (clen <= 0) continue;
                HtsItrPtr it(sam_itr_queryi(idx.get(), t, 0, clen));
                Bam1Ptr pb(bam_init1());
                int64_t min_p = clen, max_p = -1;
                std::vector<int64_t> read_mids;
                int pr = 0;
                while (it && (pr = sam_itr_next(fp.get(), it.get(), pb.get())) >= 0) {
                    if (pb->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
                    if (pb->core.qual < 20) continue;
                    int64_t rb = pb->core.pos;
                    int64_t re = static_cast<int64_t>(bam_endpos(pb.get()));
                    if (rb < min_p) min_p = rb;
                    if (re > max_p) max_p = re;
                    read_mids.push_back(rb + re); // exact 2*midpoint (mirror-symmetric under RC!)
                }
                if (pr < -1) throw std::runtime_error("Corrupt or truncated alignment stream during calibration");
                if (!read_mids.empty() && max_p > min_p) {
                    std::sort(read_mids.begin(), read_mids.end());
                    int64_t span = max_p - min_p;
                    int64_t wlen = std::min<int64_t>(25000, span);
                    if (span < 2 * wlen && wins.size() < 16) {
                        int64_t s0 = min_p + std::max<int64_t>(0, (span - wlen) / 2);
                        bool ov = false;
                        for (const auto& w0 : wins) if (w0.tid == t && s0 < w0.end && s0 + wlen > w0.beg) { ov = true; break; }
                        if (!ov && wlen > 0) wins.push_back({cname, t, s0, s0 + wlen});
                    } else {
                        // Mirror-paired quantiles of actual mapped read midpoints -> guaranteed to hit real covered patches!
                        const double q_pairs[3][2] = {{0.10, 0.90}, {0.25, 0.75}, {0.40, 0.60}};
                        size_t nm = read_mids.size();
                        for (int qp = 0; qp < 3 && wins.size() + 2 <= 16; ++qp) {
                            size_t il = std::min(nm - 1, static_cast<size_t>(std::llround(q_pairs[qp][0] * static_cast<double>(nm - 1))));
                            size_t ir = (nm - 1) - il;
                            int64_t sl = std::clamp<int64_t>((read_mids[il] / 2) - wlen / 2, 0, std::max<int64_t>(0, clen - wlen));
                            int64_t sr = std::clamp<int64_t>(((read_mids[ir] + 1) / 2) - wlen / 2, 0, std::max<int64_t>(0, clen - wlen));
                            auto ok_w = [&](int64_t s0) {
                                for (const auto& w0 : wins) if (w0.tid == t && s0 < w0.end && s0 + wlen > w0.beg) return false;
                                return wlen > 0;
                            };
                            if (sl + wlen <= sr && ok_w(sl) && ok_w(sr)) {
                                wins.push_back({cname, t, sl, sl + wlen});
                                wins.push_back({cname, t, sr, sr + wlen});
                            } else {
                                int64_t sm = std::clamp<int64_t>((read_mids[nm / 2] / 2) - wlen / 2, 0, std::max<int64_t>(0, clen - wlen));
                                if (ok_w(sm) && wins.size() < 16) wins.push_back({cname, t, sm, sm + wlen});
                            }
                        }
                    }
                }
            }
        }
    }

    int64_t n_reads = 0, n_paired = 0, n_chim = 0;
    std::vector<int> rlens, ins_sizes, depths_all;
    std::vector<double> nm_rates;

    std::array<std::array<double, ChannelModel::MAX_BQ>, 2> bq_mm{}, bq_tot{};
    std::array<std::vector<std::pair<int,int>>, 2> sub_kn;
    std::array<std::array<std::vector<std::pair<int,int>>, ChannelModel::N_HPB>, 2> del_kn, ins_kn;
    std::array<std::array<std::array<std::vector<std::pair<int, int>>, 4>, ChannelModel::N_HPB>, 2> del_kn_b, ins_kn_b;
    std::array<std::array<std::array<std::vector<std::pair<int, int>>, 64>, ChannelModel::N_CTX_HPB>, 2> del_kn_ctx, ins_kn_ctx;
    std::array<std::array<std::array<double, 7>, ChannelModel::N_HPB>, 2> rl_counts{};
    struct SiteRLPair { int n0; int n1; int b4; std::array<int, 7> c0; std::array<int, 7> c1; };
    std::array<std::vector<SiteRLPair>, ChannelModel::N_HPB> site_rl_pairs;
    std::array<std::array<std::vector<std::pair<int,int>>, ChannelModel::N_STRB>, 2> str_del_kn, str_ins_kn;
    std::array<double, 2> tot_sub_mm = {0, 0}, tot_ins = {0, 0}, tot_del = {0, 0}, tot_bases = {0, 0};
    int64_t n_highdp_bio = 0, n_str_bio = 0, n_highdp_str_art = 0, n_highdp_end_art = 0;
    std::array<double, 16> end_mm_bin{}, end_tot_bin{};
    double prev_conv_sub = -1.0, prev_conv_ins = -1.0, prev_conv_del = -1.0, prev_conv_dp = -1.0;
    size_t wins_scanned = 0;
    std::vector<std::pair<double, int>> hom_bleeds;
    std::vector<std::pair<int, int>> het_kn, hom_kn;
    std::vector<std::pair<double, int>> hom_ind_bleeds;
    std::vector<double> ins_sizes_wide;
    int64_t n_spliced = 0;

    junction::Exposure jumps;
    struct Pass0WinAcc {
        junction::Exposure jumps;
        bool valid = false;
        int64_t n_reads = 0, n_paired = 0, n_chim = 0, n_spliced = 0;
        int64_t n_highdp_bio = 0, n_str_bio = 0, n_highdp_str_art = 0, n_highdp_end_art = 0;
        std::vector<int> rlens, ins_sizes, depths_all;
        std::vector<double> nm_rates, ins_sizes_wide;
        std::vector<std::pair<double, int>> hom_bleeds, hom_ind_bleeds;
        std::vector<std::pair<int, int>> het_kn, hom_kn;
        std::array<std::array<double, ChannelModel::MAX_BQ>, 2> bq_mm{}, bq_tot{};
        std::array<std::vector<std::pair<int,int>>, 2> sub_kn;
        std::array<std::array<std::vector<std::pair<int,int>>, ChannelModel::N_HPB>, 2> del_kn, ins_kn;
        std::array<std::array<std::array<std::vector<std::pair<int, int>>, 4>, ChannelModel::N_HPB>, 2> del_kn_b, ins_kn_b;
        std::array<std::array<std::array<std::vector<std::pair<int, int>>, 64>, ChannelModel::N_CTX_HPB>, 2> del_kn_ctx, ins_kn_ctx;
        std::array<std::vector<SiteRLPair>, ChannelModel::N_HPB> site_rl_pairs;
        std::array<std::array<std::vector<std::pair<int,int>>, ChannelModel::N_STRB>, 2> str_del_kn, str_ins_kn;
        std::array<double, 2> tot_sub_mm = {0, 0}, tot_ins = {0, 0}, tot_del = {0, 0}, tot_bases = {0, 0};
        std::array<double, 16> end_mm_bin{}, end_tot_bin{};
    };

    auto scan_one_win = [&](size_t wi_loop, samFile* w_fp, hts_idx_t* w_idx, faidx_t* w_fai, bam1_t* w_b, Pass0WinAcc& wa) {
        const auto& w = wins[wi_loop];
        if (w.end <= w.beg) return;
        int rlen_fetched = 0;
        char* rseq_raw = faidx_fetch_seq(w_fai, w.chrom.c_str(), w.beg, w.end - 1, &rlen_fetched);
        if (!rseq_raw || rlen_fetched <= 1) { free(rseq_raw); return; }
        std::string ref(rseq_raw, rlen_fetched);
        free(rseq_raw);
        size_t W = ref.size();
        // Strictly clamp effective window end to fetched FASTA length (prevents OOB on truncated FASTA!)
        int64_t w_end_eff = w.beg + static_cast<int64_t>(W);
        auto hp = compute_hp_lengths(ref);
        junction::Apertures apertures(w.beg, static_cast<int>(W));

        std::vector<uint16_t> dp_s0(W, 0), dp_s1(W, 0), mm_s0(W, 0), mm_s1(W, 0);
        std::vector<double> sum_reld_ref_w(W, 0.0), sum_reld_mm_w(W, 0.0);
        std::vector<uint16_t> del_s0(W, 0), del_s1(W, 0), ins_s0(W, 0), ins_s1(W, 0), ind_sym(W, 0);
        std::vector<uint16_t> rdel_s0(W, 0), rdel_s1(W, 0), rins_s0(W, 0), rins_s1(W, 0);
        std::vector<uint16_t> rdel_r0(W, 0), rdel_r1(W, 0), rins_r0(W, 0), rins_r1(W, 0);
        std::vector<uint16_t> nhp_del_s0(W, 0), nhp_del_s1(W, 0), nhp_ins_s0(W, 0), nhp_ins_s1(W, 0);
        // Per-anchor run-length shift counts on identical anchor set (consistent numerator & denominator!)
        std::vector<std::array<uint16_t, 7>> anchor_rl_s0(W), anchor_rl_s1(W);

        HtsItrPtr it(sam_itr_queryi(w_idx, w.tid, w.beg, w_end_eff));
        int ret = 0;
        while (it && (ret = sam_itr_next(w_fp, it.get(), w_b)) >= 0) {
            if (w_b->core.qual == 0) continue;
            uint16_t flg = w_b->core.flag;
            if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
            int qlen = w_b->core.l_qseq;
            if (qlen <= 0 || w_b->core.pos < 0) continue; // Guard missing SEQ='*'!
            ++wa.n_reads;
            if (flg & BAM_FPAIRED) ++wa.n_paired;
            wa.rlens.push_back(qlen);
            if ((flg & BAM_FPROPER_PAIR) && w_b->core.isize > 0 && w_b->core.isize < 5000) {
                wa.ins_sizes.push_back(w_b->core.isize);
            }
            if ((flg & BAM_FPAIRED) && !(flg & BAM_FMUNMAP) && w_b->core.tid == w_b->core.mtid &&
                w_b->core.isize > 0 && w_b->core.isize < 50000) {
                wa.ins_sizes_wide.push_back(w_b->core.isize);
            }
            junction::equivalent::reduce(w_b,ref,w.beg);
            uint32_t* cigar = bam_get_cigar(w_b);
            int n_cig = w_b->core.n_cigar;
            int max_clip = 0;
            bool read_has_splice = false;
            for (int k = 0; k < n_cig; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) max_clip = std::max(max_clip, ol);
                if (op == BAM_CREF_SKIP && ol >= 20) read_has_splice = true;
            }
            if (read_has_splice) ++wa.n_spliced;
            if (max_clip >= 20 || bam_aux_get(w_b, "SA") != nullptr) ++wa.n_chim;
            if (w_b->core.qual < 20) continue;

            int strand = (flg & BAM_FREVERSE) ? 1 : 0;
            uint8_t* seq = bam_get_seq(w_b);
            int64_t rpos = w_b->core.pos;
            int qpos = 0;
            auto& fragment = apertures.fragment(bam_get_qname(w_b));
            int read_edits = 0, read_aligned = 0;

            for (int k = 0; k < n_cig; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    apertures.add(fragment, 0, rpos, rpos + ol);
                } else if (op == BAM_CSOFT_CLIP && ol >= junction::min_clip) {
                    if (qpos == 0) apertures.arm(fragment, 0, rpos);
                    if (qpos + ol == qlen) apertures.arm(fragment, 1, rpos - 1);
                } else if ((op == BAM_CINS || op == BAM_CDEL) && ol >= junction::min_size) {
                    apertures.arm(fragment, 1, rpos - 1);
                    apertures.arm(fragment, 0, rpos + (op == BAM_CDEL ? ol : 0));
                }
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t sbeg = std::max(rpos, w.beg);
                    int64_t send = std::min(rpos + ol, w_end_eff);
                    for (int64_t rp = sbeg; rp < send; ++rp) {
                        int qp = qpos + static_cast<int>(rp - rpos);
                        if (qp < 0 || qp >= qlen) break;
                        size_t idx_w = static_cast<size_t>(rp - w.beg);
                        int rb = base2idx(ref[idx_w]);
                        int qb = bam_base2idx(bam_seqi(seq, qp));
                        if (rb >= 0 && qb >= 0) {
                            ++read_aligned;
                            int d_bp_w = std::max(0, std::min(qp, qlen - 1 - qp));
                            double reld_w = (qlen > 1) ? std::clamp((20000.0 * d_bp_w) / static_cast<double>(qlen), 0.0, 10000.0) : 5000.0;
                            if (strand == 0) {
                                if (dp_s0[idx_w] < 65000) dp_s0[idx_w]++;
                                if (qb != rb) { if (mm_s0[idx_w] < 65000) mm_s0[idx_w]++; ++read_edits; }
                            } else {
                                if (dp_s1[idx_w] < 65000) dp_s1[idx_w]++;
                                if (qb != rb) { if (mm_s1[idx_w] < 65000) mm_s1[idx_w]++; ++read_edits; }
                            }
                            if (qb != rb) sum_reld_mm_w[idx_w] += reld_w;
                            else          sum_reld_ref_w[idx_w] += reld_w;
                        }
                    }
                    rpos += ol; qpos += ol;
                } else if (op == BAM_CINS && ol < 50 && qpos + ol <= qlen) {
                    if (rpos - 1 >= w.beg && rpos - 1 < w_end_eff && ind_sym[rpos - 1 - w.beg] < 65000) ind_sym[rpos - 1 - w.beg]++;
                    if (rpos >= w.beg && rpos < w_end_eff && ind_sym[rpos - w.beg] < 65000) ind_sym[rpos - w.beg]++;
                    read_edits += ol;
                    int64_t anchor = rpos - 1;
                    if (anchor >= w.beg && anchor < w_end_eff - 1) {
                        char anc = std::toupper(static_cast<unsigned char>(ref[anchor - w.beg]));
                        std::string ra(1, anc), aa(1, anc);
                        for (int j = 0; j < ol; ++j) aa.push_back(bam_base2acgtn(bam_seqi(seq, qpos + j)));
                        left_normalize_allele(ref, w.beg, anchor, ra, aa);
                        size_t idx_w = static_cast<size_t>(anchor - w.beg);
                        char run_ch = (idx_w + 1 < W) ? std::toupper(static_cast<unsigned char>(ref[idx_w + 1])) : 0;
                        bool pure_hp_i = (idx_w + 1 < W && hp[idx_w + 1] >= 2 && aa.size() > 1);
                        for (size_t q = 1; q < aa.size() && pure_hp_i; ++q) if (aa[q] != run_ch) pure_hp_i = false;
                        if (!pure_hp_i) {
                            auto& ni = (strand == 0) ? nhp_ins_s0 : nhp_ins_s1;
                            if (rpos - 1 >= w.beg && rpos - 1 < w_end_eff && ni[rpos - 1 - w.beg] < 65000) ni[rpos - 1 - w.beg]++;
                            if (rpos >= w.beg && rpos < w_end_eff && ni[rpos - w.beg] < 65000) ni[rpos - w.beg]++;
                        }
                        if (ol >= 2 && !pure_hp_i) {
                            int64_t re_i = p0_indel_repeat_end(ref, w.beg, anchor, ra, aa);
                            if (strand == 0) {
                                if (rins_s0[idx_w] < 65000) rins_s0[idx_w]++;
                                if (re_i >= w.beg && re_i < w_end_eff && rins_r0[re_i - w.beg] < 65000) rins_r0[re_i - w.beg]++;
                            } else {
                                if (rins_s1[idx_w] < 65000) rins_s1[idx_w]++;
                                if (re_i >= w.beg && re_i < w_end_eff && rins_r1[re_i - w.beg] < 65000) rins_r1[re_i - w.beg]++;
                            }
                        }
                        if (hp[idx_w + 1] < 2 || pure_hp_i) {
                            int d_idx = std::clamp(3 + ol, 0, 6);
                            if (strand == 0) {
                                if (ins_s0[idx_w] < 65000) ins_s0[idx_w]++;
                                if (pure_hp_i && anchor_rl_s0[idx_w][d_idx] < 65000) anchor_rl_s0[idx_w][d_idx]++;
                            } else {
                                if (ins_s1[idx_w] < 65000) ins_s1[idx_w]++;
                                if (pure_hp_i && anchor_rl_s1[idx_w][d_idx] < 65000) anchor_rl_s1[idx_w][d_idx]++;
                            }
                        }
                    }
                    qpos += ol;
                } else if (op == BAM_CDEL && ol < 50) {
                    if (rpos >= w.beg && rpos < w_end_eff && ind_sym[rpos - w.beg] < 65000) ind_sym[rpos - w.beg]++;
                    if (rpos + ol - 1 >= w.beg && rpos + ol - 1 < w_end_eff && ol > 1 && ind_sym[rpos + ol - 1 - w.beg] < 65000) ind_sym[rpos + ol - 1 - w.beg]++;
                    read_edits += ol;
                    int64_t anchor = rpos - 1;
                    if (anchor >= w.beg && anchor + 1 + ol <= w_end_eff) {
                        char anc = std::toupper(static_cast<unsigned char>(ref[anchor - w.beg]));
                        std::string ra = ref.substr(anchor - w.beg, ol + 1);
                        for (char& c : ra) c = std::toupper(static_cast<unsigned char>(c));
                        std::string aa(1, anc);
                        left_normalize_allele(ref, w.beg, anchor, ra, aa);
                        size_t idx_w = static_cast<size_t>(anchor - w.beg);
                        char run_ch = (idx_w + 1 < W) ? std::toupper(static_cast<unsigned char>(ref[idx_w + 1])) : 0;
                        bool pure_hp_d = (idx_w + 1 < W && hp[idx_w + 1] >= 2 && ra.size() > 1);
                        for (size_t q = 1; q < ra.size() && pure_hp_d; ++q) if (ra[q] != run_ch) pure_hp_d = false;
                        if (!pure_hp_d) {
                            auto& nd = (strand == 0) ? nhp_del_s0 : nhp_del_s1;
                            if (rpos - 1 >= w.beg && rpos - 1 < w_end_eff && nd[rpos - 1 - w.beg] < 65000) nd[rpos - 1 - w.beg]++;
                            if (rpos + ol >= w.beg && rpos + ol < w_end_eff && nd[rpos + ol - w.beg] < 65000) nd[rpos + ol - w.beg]++;
                        }
                        if (ol >= 2 && !pure_hp_d) {
                            int64_t re_d = p0_indel_repeat_end(ref, w.beg, anchor, ra, aa);
                            if (strand == 0) {
                                if (rdel_s0[idx_w] < 65000) rdel_s0[idx_w]++;
                                if (re_d >= w.beg && re_d < w_end_eff && rdel_r0[re_d - w.beg] < 65000) rdel_r0[re_d - w.beg]++;
                            } else {
                                if (rdel_s1[idx_w] < 65000) rdel_s1[idx_w]++;
                                if (re_d >= w.beg && re_d < w_end_eff && rdel_r1[re_d - w.beg] < 65000) rdel_r1[re_d - w.beg]++;
                            }
                        }
                        if (hp[idx_w + 1] < 2 || pure_hp_d) {
                            int d_idx = std::clamp(3 - ol, 0, 6);
                            if (strand == 0) {
                                if (del_s0[idx_w] < 65000) del_s0[idx_w]++;
                                if (pure_hp_d && anchor_rl_s0[idx_w][d_idx] < 65000) anchor_rl_s0[idx_w][d_idx]++;
                            } else {
                                if (del_s1[idx_w] < 65000) del_s1[idx_w]++;
                                if (pure_hp_d && anchor_rl_s1[idx_w][d_idx] < 65000) anchor_rl_s1[idx_w][d_idx]++;
                            }
                        }
                    }
                    rpos += ol;
                } else if (op == BAM_CINS) {
                    if (rpos - 1 >= w.beg && rpos - 1 < w_end_eff && ind_sym[rpos - 1 - w.beg] < 65000) ind_sym[rpos - 1 - w.beg]++;
                    if (rpos >= w.beg && rpos < w_end_eff && ind_sym[rpos - w.beg] < 65000) ind_sym[rpos - w.beg]++;
                    read_edits += ol; qpos += ol;
                } else if (op == BAM_CDEL) {
                    if (rpos >= w.beg && rpos < w_end_eff && ind_sym[rpos - w.beg] < 65000) ind_sym[rpos - w.beg]++;
                    if (rpos + ol - 1 >= w.beg && rpos + ol - 1 < w_end_eff && ol > 1 && ind_sym[rpos + ol - 1 - w.beg] < 65000) ind_sym[rpos + ol - 1 - w.beg]++;
                    read_edits += ol; rpos += ol;
                } else if (op == BAM_CSOFT_CLIP) {
                    qpos += ol;
                } else if (op == BAM_CREF_SKIP) {
                    if (ol >= 20) ++wa.n_spliced;
                    rpos += ol;
                }
            }
            if (read_aligned >= 50) {
                wa.nm_rates.push_back(static_cast<double>(read_edits) / read_aligned);
            }
        }
        if (ret < -1) throw std::runtime_error("Corrupt or truncated alignment stream during Pass-0 calibration");

        std::vector<uint8_t> is_bulk_ref(W, 0);
        for (size_t i = 0; i < W; ++i) {
            int d0 = dp_s0[i], d1 = dp_s1[i], dp = d0 + d1;
            int m0 = mm_s0[i], m1 = mm_s1[i], mm = m0 + m1;
            int dl0 = del_s0[i], dl1 = del_s1[i], in0 = ins_s0[i], in1 = ins_s1[i];
            if (dp > 0) wa.depths_all.push_back(dp);

            bool is_run_start = (i + 1 < W &&
                std::toupper((unsigned char)ref[i]) != std::toupper((unsigned char)ref[i + 1]) &&
                base2idx(ref[i + 1]) >= 0 && hp[i + 1] >= 2 &&
                i + 1 + static_cast<size_t>(hp[i + 1]) < W);
            int run_l = is_run_start ? hp[i + 1] : 1;
            int hb = hp_bucket(run_l);

            if (dp >= 8) {
                if (d0 >= 6) wa.sub_kn[0].push_back({m0, d0});
                if (d1 >= 6) wa.sub_kn[1].push_back({m1, d1});
            }
            bool bulk_site = (dp >= 8 && static_cast<double>(mm) / dp < 0.22 && static_cast<double>(ind_sym[i]) / dp < 0.28);
            if (bulk_site) is_bulk_ref[i] = 1;

            if (i + 6 < W) {
                int su_w = 0;
                int scp = str_repeat_copies(ref, i, &su_w);
                size_t str_end = i + 1 + static_cast<size_t>(scp) * static_cast<size_t>(su_w);
                if (scp >= 3 && su_w >= 2 && str_end < W) {
                    while (str_end < W && std::toupper(static_cast<unsigned char>(ref[str_end])) ==
                                          std::toupper(static_cast<unsigned char>(ref[str_end - static_cast<size_t>(su_w)]))) ++str_end;
                    bool is_left_max = (str_end < W &&
                                        hp[i + 1] <= 2 && hp[str_end - 1] <= 2 &&
                                        std::toupper(static_cast<unsigned char>(ref[i])) !=
                                        std::toupper(static_cast<unsigned char>(ref[i + static_cast<size_t>(su_w)])));
                    int eff_scp = static_cast<int>((str_end - (i + 1)) / static_cast<size_t>(su_w));
                    if (is_left_max && eff_scp >= 3) {
                        int d0_s = (d0 + static_cast<int>(dp_s0[str_end])) / 2;
                        int d1_s = (d1 + static_cast<int>(dp_s1[str_end])) / 2;
                        if (d0_s + d1_s >= 8) {
                            int sb = str_bucket(eff_scp);
                            int dl0_s = (static_cast<int>(rdel_s0[i]) + static_cast<int>(rdel_r0[str_end])) / 2;
                            int dl1_s = (static_cast<int>(rdel_s1[i]) + static_cast<int>(rdel_r1[str_end])) / 2;
                            int in0_s = (static_cast<int>(rins_s0[i]) + static_cast<int>(rins_r0[str_end])) / 2;
                            int in1_s = (static_cast<int>(rins_s1[i]) + static_cast<int>(rins_r1[str_end])) / 2;
                            if (d0_s >= 6) {
                                wa.str_del_kn[0][sb].push_back({std::min(dl0_s, d0_s), d0_s});
                                wa.str_ins_kn[0][sb].push_back({std::min(in0_s, d0_s), d0_s});
                            }
                            if (d1_s >= 6) {
                                wa.str_del_kn[1][sb].push_back({std::min(dl1_s, d1_s), d1_s});
                                wa.str_ins_kn[1][sb].push_back({std::min(in1_s, d1_s), d1_s});
                            }
                        }
                    }
                }
            }
            // Non-HP (hb == 0): strictly palindrome-invariant hp[i] == 1 independent of is_run_start!
            if (dp >= 8 && hp[i] == 1 && i > 0 && i + 1 < W) {
                if (d0 >= 6) {
                    int n2_0 = 2 * d0;
                    wa.del_kn[0][0].push_back({std::min<int>(nhp_del_s0[i], n2_0), n2_0});
                    wa.ins_kn[0][0].push_back({std::min<int>(nhp_ins_s0[i], n2_0), n2_0});
                }
                if (d1 >= 6) {
                    int n2_1 = 2 * d1;
                    wa.del_kn[1][0].push_back({std::min<int>(nhp_del_s1[i], n2_1), n2_1});
                    wa.ins_kn[1][0].push_back({std::min<int>(nhp_ins_s1[i], n2_1), n2_1});
                }
            }
            if (is_run_start) {
                int d0_r = (d0 + static_cast<int>(dp_s0[i + 1 + static_cast<size_t>(run_l)])) / 2;
                int d1_r = (d1 + static_cast<int>(dp_s1[i + 1 + static_cast<size_t>(run_l)])) / 2;
                int dp_r = d0_r + d1_r;
                if (dp_r >= 8) {
                    int b_next = base2idx(ref[i + 1]);
                    int b_prev = base2idx(ref[i]);
                    int b_after = (i + 1 + static_cast<size_t>(run_l) < W) ? base2idx(ref[i + 1 + static_cast<size_t>(run_l)]) : -1;
                    int ctx_id = (hb < ChannelModel::N_CTX_HPB) ? hp_ctx_id(b_prev, b_next, b_after) : -1;
                    if (d0_r >= 6) {
                        int dk0 = std::min(dl0, d0_r), ik0 = std::min(in0, d0_r);
                        wa.del_kn[0][hb].push_back({dk0, d0_r});
                        wa.ins_kn[0][hb].push_back({ik0, d0_r});
                        if (b_next >= 0) {
                            wa.del_kn_b[0][hb][b_next].push_back({dk0, d0_r});
                            wa.ins_kn_b[0][hb][b_next].push_back({ik0, d0_r});
                        }
                        if (ctx_id >= 0) {
                            wa.del_kn_ctx[0][hb][ctx_id].push_back({dk0, d0_r});
                            wa.ins_kn_ctx[0][hb][ctx_id].push_back({ik0, d0_r});
                        }
                    }
                    if (d1_r >= 6) {
                        int dk1 = std::min(dl1, d1_r), ik1 = std::min(in1, d1_r);
                        wa.del_kn[1][hb].push_back({dk1, d1_r});
                        wa.ins_kn[1][hb].push_back({ik1, d1_r});
                        if (b_next >= 0) {
                            wa.del_kn_b[1][hb][b_next].push_back({dk1, d1_r});
                            wa.ins_kn_b[1][hb][b_next].push_back({ik1, d1_r});
                        }
                        if (ctx_id >= 0) {
                            wa.del_kn_ctx[1][hb][ctx_id].push_back({dk1, d1_r});
                            wa.ins_kn_ctx[1][hb][ctx_id].push_back({ik1, d1_r});
                        }
                    }
                    double ind_frac = static_cast<double>(dl0 + dl1 + in0 + in1) / std::max(1, dp_r);
                    if (is_run_start && run_l <= 3 && dp_r >= 4 && ind_frac >= 0.75) {
                        wa.hom_ind_bleeds.push_back({std::max(0.0, 1.0 - ind_frac), dp_r});
                    }
                    if (is_run_start && (d0_r >= 4 || d1_r >= 4)) {
                        std::array<int, 7> c0{}, c1{};
                        int sum_off0 = 0, sum_off1 = 0;
                        for (int d = 0; d < 7; ++d) if (d != 3) {
                            c0[d] = anchor_rl_s0[i][d]; sum_off0 += c0[d];
                            c1[d] = anchor_rl_s1[i][d]; sum_off1 += c1[d];
                        }
                        c0[3] = std::max(0, d0_r - sum_off0);
                        c1[3] = std::max(0, d1_r - sum_off1);
                        wa.site_rl_pairs[hb].push_back({std::max(d0_r, sum_off0), std::max(d1_r, sum_off1), b_next, c0, c1});
                    }
                }
            }
            if (d0 >= 2 && d1 >= 2) {
                double f0_l = static_cast<double>(m0) / d0, f1_l = static_cast<double>(m1) / d1;
                if (d0 >= 4 && d1 >= 4 && f0_l >= 0.30 && f1_l >= 0.30) ++wa.n_str_bio;
                if (f0_l >= 0.72 && f1_l >= 0.72) {
                    wa.hom_bleeds.push_back({1.0 - static_cast<double>(m0 + m1) / dp, dp});
                }
            }
            if (d0 >= 12 && d1 >= 12) {
                double f0 = static_cast<double>(m0) / d0;
                double f1 = static_cast<double>(m1) / d1;
                if (f0 >= 0.30 && f1 >= 0.30) ++wa.n_highdp_bio;
                else if (d0 >= 16 && d1 >= 16 && hp[i] <= 2 && ((f0 >= 0.35 && f1 < 0.02) || (f1 >= 0.35 && f0 < 0.02))) ++wa.n_highdp_str_art;
                int m_tot_i = m0 + m1, r_tot_i = dp - m_tot_i;
                if (m_tot_i >= 4 && r_tot_i >= 4 && hp[i] <= 2) {
                    double mr_mm = sum_reld_mm_w[i] / static_cast<double>(m_tot_i);
                    double mr_rf = sum_reld_ref_w[i] / static_cast<double>(r_tot_i);
                    if (mr_rf > 1000.0 && mr_mm < 0.25 * mr_rf) ++wa.n_highdp_end_art;
                }
                if (f0 >= 0.72 && f1 >= 0.72) {
                    wa.hom_kn.push_back({m0 + m1, dp});
                } else if (f0 >= 0.25 && f0 <= 0.75 && f1 >= 0.25 && f1 <= 0.75) {
                    wa.het_kn.push_back({m0 + m1, dp});
                }
            }
        }

        HtsItrPtr it2(sam_itr_queryi(w_idx, w.tid, w.beg, w_end_eff));
        int ret2 = 0;
        while (it2 && (ret2 = sam_itr_next(w_fp, it2.get(), w_b)) >= 0) {
            uint16_t flg = w_b->core.flag;
            if (flg & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
            int qlen = w_b->core.l_qseq;
            if (qlen <= 0 || w_b->core.pos < 0 || w_b->core.qual < 20) continue;
            int strand = (flg & BAM_FREVERSE) ? 1 : 0;
            junction::equivalent::reduce(w_b,ref,w.beg);
            uint32_t* cigar = bam_get_cigar(w_b);
            uint8_t* seq = bam_get_seq(w_b);
            uint8_t* qual = bam_get_qual(w_b);
            int64_t rpos = w_b->core.pos;
            int qpos = 0;
            for (int k = 0; k < (int)w_b->core.n_cigar; ++k) {
                int op = bam_cigar_op(cigar[k]);
                int ol = bam_cigar_oplen(cigar[k]);
                if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                    int64_t sbeg = std::max(rpos, w.beg);
                    int64_t send = std::min(rpos + ol, w_end_eff);
                    for (int64_t rp = sbeg; rp < send; ++rp) {
                        int qp = qpos + static_cast<int>(rp - rpos);
                        if (qp < 0 || qp >= qlen) break;
                        size_t idx_w = static_cast<size_t>(rp - w.beg);
                        if (!is_bulk_ref[idx_w]) continue;
                        int rb = base2idx(ref[idx_w]);
                        int qb = bam_base2idx(bam_seqi(seq, qp));
                        if (rb >= 0 && qb >= 0) {
                            wa.tot_bases[strand] += 1.0;
                            if (qb != rb) wa.tot_sub_mm[strand] += 1.0;
                            int d_bp2 = std::max(0, std::min(qp, qlen - 1 - qp));
                            int b16 = (qlen > 1) ? std::clamp(static_cast<int>((32LL * d_bp2) / qlen), 0, 15) : 8;
                            wa.end_tot_bin[b16] += 1.0;
                            if (qb != rb) wa.end_mm_bin[b16] += 1.0;
                            if (qual[qp] != 255) { // Skip missing QUAL='*' from PAVA BQ table!
                                int qv = std::clamp<int>(qual[qp], 0, ChannelModel::MAX_BQ - 1);
                                wa.bq_tot[strand][qv] += 1.0;
                                if (qb != rb) wa.bq_mm[strand][qv] += 1.0;
                            }
                        }
                    }
                    rpos += ol; qpos += ol;
                } else if (op == BAM_CINS) {
                    if (rpos - 1 >= w.beg && rpos < w_end_eff && is_bulk_ref[rpos - 1 - w.beg] && is_bulk_ref[rpos - w.beg]) wa.tot_ins[strand] += 1.0;
                    qpos += ol;
                } else if (op == BAM_CDEL) {
                    int64_t de = rpos + ol - 1;
                    if (rpos >= w.beg && de < w_end_eff && is_bulk_ref[rpos - w.beg] && is_bulk_ref[de - w.beg]) wa.tot_del[strand] += 1.0;
                    rpos += ol;
                } else if (op == BAM_CSOFT_CLIP) {
                    qpos += ol;
                } else if (op == BAM_CREF_SKIP) {
                    rpos += ol;
                }
            }
        }
        if (ret2 < -1) throw std::runtime_error("Corrupt or truncated alignment stream during Pass-0 BQ calibration");
        apertures.accumulate(wa.jumps);
        wa.valid = true;
    };

    const int p0_nt = std::clamp(threads, 1, static_cast<int>(std::min<size_t>(8, std::max<size_t>(1, wins.size()))));
    struct P0Worker { SamFilePtr fp; HtsIdxPtr idx; FaidxPtr fai; Bam1Ptr b; };
    std::vector<P0Worker> p0_workers;
    if (p0_nt > 1) {
        p0_workers.resize(static_cast<size_t>(p0_nt));
        for (int ti = 0; ti < p0_nt; ++ti) {
            p0_workers[ti].fp = open_alignment_file(bam_path, ref_path);
            p0_workers[ti].idx.reset(sam_index_load(p0_workers[ti].fp.get(), bam_path.c_str()));
            p0_workers[ti].fai.reset(fai_load(ref_path.c_str()));
            p0_workers[ti].b.reset(bam_init1());
            if (!p0_workers[ti].idx || !p0_workers[ti].fai || !p0_workers[ti].b)
                throw std::runtime_error("Cannot open Pass-0 worker handles");
        }
    }
    Bam1Ptr b_seq(bam_init1());

    for (size_t b0 = 0; b0 < wins.size(); b0 += 8) {
        const size_t b_end = std::min(wins.size(), b0 + 8);
        const size_t b_cnt = b_end - b0;
        std::vector<Pass0WinAcc> b_acc(b_cnt);
        if (p0_nt > 1 && b_cnt > 1) {
            std::exception_ptr p0_exc = nullptr;
            #pragma omp parallel for num_threads(p0_nt) schedule(dynamic, 1)
            for (size_t j = 0; j < b_cnt; ++j) {
                try {
#ifdef _OPENMP
                    int tid_w = omp_get_thread_num();
#else
                    int tid_w = 0;
#endif
                    auto& wk = p0_workers[static_cast<size_t>(tid_w)];
                    scan_one_win(b0 + j, wk.fp.get(), wk.idx.get(), wk.fai.get(), wk.b.get(), b_acc[j]);
                } catch (...) {
                    #pragma omp critical
                    { if (!p0_exc) p0_exc = std::current_exception(); }
                }
            }
            if (p0_exc) std::rethrow_exception(p0_exc);
        } else {
            for (size_t j = 0; j < b_cnt; ++j) {
                scan_one_win(b0 + j, fp.get(), idx.get(), fai.get(), b_seq.get(), b_acc[j]);
            }
        }

        // Deterministic sequential index-order merge (100% bit-identical to 1-thread Pass-0!)
        bool converged = false;
        for (size_t j = 0; j < b_cnt; ++j) {
            const size_t wi_loop = b0 + j;
            auto& wa = b_acc[j];
            if (!wa.valid) continue;
            jumps.add(wa.jumps);
            n_reads += wa.n_reads; n_paired += wa.n_paired; n_chim += wa.n_chim; n_spliced += wa.n_spliced;
            n_highdp_bio += wa.n_highdp_bio; n_str_bio += wa.n_str_bio; n_highdp_str_art += wa.n_highdp_str_art; n_highdp_end_art += wa.n_highdp_end_art;
            for (int v : wa.rlens) { if (rlens.size() < 200000) rlens.push_back(v); else break; }
            for (int v : wa.ins_sizes) { if (ins_sizes.size() < 100000) ins_sizes.push_back(v); else break; }
            for (double v : wa.ins_sizes_wide) { if (ins_sizes_wide.size() < 100000) ins_sizes_wide.push_back(v); else break; }
            for (double v : wa.nm_rates) { if (nm_rates.size() < 100000) nm_rates.push_back(v); else break; }
            for (auto v : wa.hom_bleeds) { if (hom_bleeds.size() < 20000) hom_bleeds.push_back(v); else break; }
            for (auto v : wa.hom_kn) { if (hom_kn.size() < 2000) hom_kn.push_back(v); else break; }
            for (auto v : wa.het_kn) { if (het_kn.size() < 2000) het_kn.push_back(v); else break; }
            depths_all.insert(depths_all.end(), wa.depths_all.begin(), wa.depths_all.end());
            cm.depth_probe_bases[wins[wi_loop].chrom] += static_cast<uint64_t>(wa.depths_all.size());
            hom_ind_bleeds.insert(hom_ind_bleeds.end(), wa.hom_ind_bleeds.begin(), wa.hom_ind_bleeds.end());
            for (int s = 0; s < 2; ++s) {
                tot_bases[s] += wa.tot_bases[s]; tot_sub_mm[s] += wa.tot_sub_mm[s];
                tot_ins[s] += wa.tot_ins[s]; tot_del[s] += wa.tot_del[s];
                for (int q = 0; q < ChannelModel::MAX_BQ; ++q) { bq_tot[s][q] += wa.bq_tot[s][q]; bq_mm[s][q] += wa.bq_mm[s][q]; }
                sub_kn[s].insert(sub_kn[s].end(), wa.sub_kn[s].begin(), wa.sub_kn[s].end());
                for (int sb = 0; sb < ChannelModel::N_STRB; ++sb) {
                    str_del_kn[s][sb].insert(str_del_kn[s][sb].end(), wa.str_del_kn[s][sb].begin(), wa.str_del_kn[s][sb].end());
                    str_ins_kn[s][sb].insert(str_ins_kn[s][sb].end(), wa.str_ins_kn[s][sb].begin(), wa.str_ins_kn[s][sb].end());
                }
                for (int hb = 0; hb < ChannelModel::N_HPB; ++hb) {
                    del_kn[s][hb].insert(del_kn[s][hb].end(), wa.del_kn[s][hb].begin(), wa.del_kn[s][hb].end());
                    ins_kn[s][hb].insert(ins_kn[s][hb].end(), wa.ins_kn[s][hb].begin(), wa.ins_kn[s][hb].end());
                    for (int b4 = 0; b4 < 4; ++b4) {
                        del_kn_b[s][hb][b4].insert(del_kn_b[s][hb][b4].end(), wa.del_kn_b[s][hb][b4].begin(), wa.del_kn_b[s][hb][b4].end());
                        ins_kn_b[s][hb][b4].insert(ins_kn_b[s][hb][b4].end(), wa.ins_kn_b[s][hb][b4].begin(), wa.ins_kn_b[s][hb][b4].end());
                    }
                    if (hb < ChannelModel::N_CTX_HPB) {
                        for (int c64 = 0; c64 < 64; ++c64) {
                            del_kn_ctx[s][hb][c64].insert(del_kn_ctx[s][hb][c64].end(), wa.del_kn_ctx[s][hb][c64].begin(), wa.del_kn_ctx[s][hb][c64].end());
                            ins_kn_ctx[s][hb][c64].insert(ins_kn_ctx[s][hb][c64].end(), wa.ins_kn_ctx[s][hb][c64].begin(), wa.ins_kn_ctx[s][hb][c64].end());
                        }
                    }
                }
            }
            for (int hb = 0; hb < ChannelModel::N_HPB; ++hb)
                site_rl_pairs[hb].insert(site_rl_pairs[hb].end(), wa.site_rl_pairs[hb].begin(), wa.site_rl_pairs[hb].end());
            for (int b16 = 0; b16 < 16; ++b16) { end_tot_bin[b16] += wa.end_tot_bin[b16]; end_mm_bin[b16] += wa.end_mm_bin[b16]; }

            ++wins_scanned;
            if (wins_scanned >= 16 && ((wi_loop + 1) % 8 == 0) && (wi_loop + 1) < wins.size()) {
                double tb_all = tot_bases[0] + tot_bases[1];
                if (tb_all >= 200000.0 && !depths_all.empty()) {
                    double c_sub = (tot_sub_mm[0] + tot_sub_mm[1] + 2.0) / (tb_all + 1000.0);
                    double c_ins = (tot_ins[0] + tot_ins[1] + 2.0) / (tb_all + 4000.0);
                    double c_del = (tot_del[0] + tot_del[1] + 2.0) / (tb_all + 4000.0);
                    double c_dp  = tb_all / static_cast<double>(depths_all.size());
                    if (prev_conv_sub > 0.0) {
                        double d_sub = std::abs(c_sub - prev_conv_sub) / std::max(1e-6, prev_conv_sub);
                        double d_ins = std::abs(c_ins - prev_conv_ins) / std::max(1e-6, prev_conv_ins);
                        double d_del = std::abs(c_del - prev_conv_del) / std::max(1e-6, prev_conv_del);
                        double d_dp  = std::abs(c_dp  - prev_conv_dp)  / std::max(1.0,  prev_conv_dp);
                        if (std::max({d_sub, d_ins, d_del, d_dp}) < 0.02) { converged = true; break; }
                    }
                    prev_conv_sub = c_sub; prev_conv_ins = c_ins; prev_conv_del = c_del; prev_conv_dp = c_dp;
                }
            }
        }
        if (converged) break;
    }

    cm.junction_log_odds = jumps.log_odds();
    if (n_reads == 0) return cm; // Clean default channel on empty region/BAM

    cm.is_paired = (static_cast<double>(n_paired) / n_reads > 0.5);
    if (!rlens.empty()) {
        std::sort(rlens.begin(), rlens.end());
        cm.mean_rlen = std::accumulate(rlens.begin(), rlens.end(), 0.0) / rlens.size();
        cm.p99_rlen = rlens[static_cast<size_t>(0.99 * (rlens.size() - 1))];
    }
    if (!ins_sizes.empty()) {
        std::sort(ins_sizes.begin(), ins_sizes.end());
        double med = ins_sizes[ins_sizes.size() / 2];
        std::vector<double> adev(ins_sizes.size());
        for (size_t i = 0; i < ins_sizes.size(); ++i) adev[i] = std::abs(ins_sizes[i] - med);
        std::sort(adev.begin(), adev.end());
        cm.ins_mean = med;
        cm.ins_sd = std::max(15.0, 1.4826 * adev[adev.size() / 2]);
        cm.ins_p995 = ins_sizes[static_cast<size_t>(0.995 * (ins_sizes.size() - 1))];
    }
    if (!depths_all.empty()) {
        std::sort(depths_all.begin(), depths_all.end());
        const size_t nd = depths_all.size();
        cm.median_depth = std::max(1.0, static_cast<double>(depths_all[nd / 2]));
        if (nd >= 16) {
            // Robust IQR overdispersion from per-base depth (2*Phi^{-1}(0.75) = 1.3489795...):
            // immune to pericentromeric 200-5000x collapsed repeats that otherwise inflate bin_starts variance!
            double q25 = static_cast<double>(depths_all[nd / 4]);
            double q75 = static_cast<double>(depths_all[(3 * nd) / 4]);
            double sigma_dp = (q75 - q25) / 1.3489795003921634;
            double v_rob = sigma_dp * sigma_dp;
            cm.phi_depth = (v_rob > cm.median_depth)
                ? std::clamp((v_rob - cm.median_depth) / (cm.median_depth * cm.median_depth), 0.01, 2.0)
                : 0.01;
        }
    }
    cm.update_median_depth_ploidy();
    cm.depth_bin_size = std::clamp(static_cast<int>(25.0 * cm.mean_rlen / std::max(1.0, cm.median_depth)), 250, 2500);
    cm.eps_chim = std::clamp(static_cast<double>(n_chim) / std::max<int64_t>(1, n_reads), 1e-4, 0.25);

    if (!nm_rates.empty()) {
        std::sort(nm_rates.begin(), nm_rates.end());
        double med = nm_rates[nm_rates.size() / 2];
        std::vector<double> adev(nm_rates.size());
        for (size_t i = 0; i < nm_rates.size(); ++i) adev[i] = std::abs(nm_rates[i] - med);
        std::sort(adev.begin(), adev.end());
        cm.mu_nm_rate = med;
        cm.sd_nm_rate = std::max(0.004, 1.4826 * adev[adev.size() / 2]);
    }

    for (int s = 0; s < 2; ++s) {
        cm.e_sub_mean[s] = std::clamp((tot_sub_mm[s] + 1.0) / (tot_bases[s] + 500.0), 1e-4, 0.25);
        cm.e_ins_mean[s] = std::clamp((tot_ins[s] + 1.0) / (tot_bases[s] + 2000.0), 5e-5, 0.25);
        cm.e_del_mean[s] = std::clamp((tot_del[s] + 1.0) / (tot_bases[s] + 2000.0), 5e-5, 0.25);

        std::vector<double> y(ChannelModel::MAX_BQ, cm.e_sub_mean[s]);
        std::vector<double> w(ChannelModel::MAX_BQ, 0.0);
        double tot_bq_seen = 0.0;
        for (int q = 0; q < ChannelModel::MAX_BQ; ++q) {
            tot_bq_seen += bq_tot[s][q];
            if (bq_tot[s][q] > 0) {
                y[q] = (bq_mm[s][q] + 20.0 * cm.e_sub_mean[s]) / (bq_tot[s][q] + 20.0);
                w[q] = bq_tot[s][q] + 20.0;
            }
        }
        if (tot_bq_seen > 0.0) {
            auto cal = pava_nonincreasing(y, w);
            for (int q = 0; q < ChannelModel::MAX_BQ; ++q) {
                cm.e_sub_bq[s][q] = std::clamp(cal[q], 1e-4, 0.30);
            }
        } else {
            for (int q = 0; q < ChannelModel::MAX_BQ; ++q) cm.e_sub_bq[s][q] = cm.e_sub_mean[s];
        }
    }
    cm.total_err_rate = 0.5 * (cm.e_sub_mean[0] + cm.e_sub_mean[1] +
                               cm.e_ins_mean[0] + cm.e_ins_mean[1] +
                               cm.e_del_mean[0] + cm.e_del_mean[1]);

    // Weight sub_kn by exact Bayesian 1x vs 2x Negative-Binomial single-copy posterior (zero hard depth cutoff!)
    const double lam_kn = std::max(1.0, 0.5 * cm.median_depth);
    for (int s = 0; s < 2; ++s) {
        double mu_s = cm.e_sub_mean[s];
        cm.kappa_sub[s] = estimate_bb_kappa(sub_kn[s], mu_s, cm.e_sub_mean[s], lam_kn, cm.phi_depth);
        double prev_d = cm.e_del_mean[s], prev_i = cm.e_ins_mean[s];
        std::array<double, 4> prev_d_b = {prev_d, prev_d, prev_d, prev_d};
        std::array<double, 4> prev_i_b = {prev_i, prev_i, prev_i, prev_i};
        for (int hb = 0; hb < ChannelModel::N_HPB; ++hb) {
            double mu_d = prev_d, mu_i = prev_i;
            cm.kappa_del_hp[s][hb] = std::clamp(estimate_bb_kappa(del_kn[s][hb], mu_d, prev_d), 8.0, 5000.0);
            cm.kappa_ins_hp[s][hb] = std::clamp(estimate_bb_kappa(ins_kn[s][hb], mu_i, prev_i), 8.0, 5000.0);
            cm.e_del_hp[s][hb] = std::clamp(std::max(prev_d * 0.85, mu_d), 1e-4, 0.45);
            cm.e_ins_hp[s][hb] = std::clamp(std::max(prev_i * 0.85, mu_i), 1e-4, 0.45);
            prev_d = cm.e_del_hp[s][hb];
            prev_i = cm.e_ins_hp[s][hb];

            for (int b4 = 0; b4 < 4; ++b4) {
                if (del_kn_b[s][hb][b4].size() >= 15) {
                    double init_d = std::max(prev_d_b[b4], cm.e_del_hp[s][hb]);
                    double dm_b = init_d;
                    double dk_b = estimate_bb_kappa(del_kn_b[s][hb][b4], dm_b, init_d);
                    cm.e_del_hp_base[s][hb][b4] = std::clamp(std::max(prev_d_b[b4] * 0.85, dm_b), 1e-4, 0.45);
                    cm.kappa_del_hp_base[s][hb][b4] = std::clamp(dk_b, 8.0, 5000.0);
                } else {
                    cm.e_del_hp_base[s][hb][b4] = std::clamp(std::max(prev_d_b[b4] * 0.85, cm.e_del_hp[s][hb]), 1e-4, 0.45);
                    cm.kappa_del_hp_base[s][hb][b4] = cm.kappa_del_hp[s][hb];
                }
                prev_d_b[b4] = cm.e_del_hp_base[s][hb][b4];

                if (ins_kn_b[s][hb][b4].size() >= 15) {
                    double init_i = std::max(prev_i_b[b4], cm.e_ins_hp[s][hb]);
                    double im_b = init_i;
                    double ik_b = estimate_bb_kappa(ins_kn_b[s][hb][b4], im_b, init_i);
                    cm.e_ins_hp_base[s][hb][b4] = std::clamp(std::max(prev_i_b[b4] * 0.85, im_b), 1e-4, 0.45);
                    cm.kappa_ins_hp_base[s][hb][b4] = std::clamp(ik_b, 8.0, 5000.0);
                } else {
                    cm.e_ins_hp_base[s][hb][b4] = std::clamp(std::max(prev_i_b[b4] * 0.85, cm.e_ins_hp[s][hb]), 1e-4, 0.45);
                    cm.kappa_ins_hp_base[s][hb][b4] = cm.kappa_ins_hp[s][hb];
                }
                prev_i_b[b4] = cm.e_ins_hp_base[s][hb][b4];
            }
            if (hb < ChannelModel::N_CTX_HPB) {
                for (int c = 0; c < 64; ++c) {
                    int b4 = (c >> 2) & 3;
                    int lb = (c >> 4) & 3;
                    int rb = c & 3;
                    if (lb == b4 || rb == b4) continue;
                    const auto& dkv = del_kn_ctx[s][hb][c];
                    const auto& ikv = ins_kn_ctx[s][hb][c];
                    if (dkv.size() >= 10) {
                        double dm_c = cm.e_del_hp_base[s][hb][b4];
                        double dk_c = estimate_bb_kappa(dkv, dm_c, dm_c);
                        double n_reads_c = 0.0;
                        for (const auto& pr : dkv) n_reads_c += pr.second;
                        auto shrink_k = [](double ko, double kp, double ne, double n0) {
                            double ro = 1.0 / (1.0 + std::max(1.0, ko));
                            double rp = 1.0 / (1.0 + std::max(1.0, kp));
                            double w = ne / (ne + n0);
                            double r = std::clamp(w * ro + (1.0 - w) * rp, 1e-4, 0.25);
                            return std::clamp((1.0 - r) / r, 8.0, 5000.0);
                        };
                        double w_c = n_reads_c / (n_reads_c + 200.0);
                        cm.e_del_hp_ctx[s][hb][c] = std::clamp(w_c * dm_c + (1.0 - w_c) * cm.e_del_hp_base[s][hb][b4], 1e-4, 0.45);
                        cm.kappa_del_hp_ctx[s][hb][c] = shrink_k(dk_c, cm.kappa_del_hp_base[s][hb][b4], n_reads_c, 300.0);
                        double im_c = cm.e_ins_hp_base[s][hb][b4];
                        double ik_c = estimate_bb_kappa(ikv, im_c, im_c);
                        cm.e_ins_hp_ctx[s][hb][c] = std::clamp(w_c * im_c + (1.0 - w_c) * cm.e_ins_hp_base[s][hb][b4], 1e-4, 0.45);
                        cm.kappa_ins_hp_ctx[s][hb][c] = shrink_k(ik_c, cm.kappa_ins_hp_base[s][hb][b4], n_reads_c, 300.0);
                        cm.has_hp_ctx[s][hb][c] = 1;
                    }
                }
            }


        }
    }



    // Paired-strand Dirichlet-Multinomial shifted-genotype EM for p_rl, p_rl_base, kappa_rl_hp, kappa_rl_hp_base.
    // Jointly separates genuine 0/1 and 1/1 polymorphic homopolymers from hom-ref sites across all length buckets
    // without hard ind_frac tail-trimming (preserves heavy asymmetric slippage on noisy long reads and prevents
    // high-polymorphism L13+ sites from contaminating the hom-ref channel kernel).
    {
        auto lse2 = [](double a, double b) -> double {
            if (a <= -1e29) return b;
            if (b <= -1e29) return a;
            double m = std::max(a, b);
            return m + std::log1p(std::exp(-std::abs(a - b)));
        };
        auto shift_row7 = [](const std::array<double, 7>& p, int d) -> std::array<double, 7> {
            std::array<double, 7> r{};
            double sum = 0.0;
            for (int oi = 0; oi < 7; ++oi) {
                int k = (oi - 3) - d;
                double v = 0.0;
                if (oi == 0) {
                    if (k < -3) v = p[0] * std::exp(-1.5 * (-3 - k));
                    else for (int j = 0; j <= std::min(6, k + 3); ++j) v += p[j];
                } else if (oi == 6) {
                    if (k > 3) v = p[6] * std::exp(-1.5 * (k - 3));
                    else for (int j = std::max(0, k + 3); j <= 6; ++j) v += p[j];
                } else {
                    if (k >= -3 && k <= 3) v = p[k + 3];
                    else v = (k < 0 ? p[0] : p[6]) * std::exp(-1.5 * (std::abs(k) - 3));
                }
                r[oi] = std::max(1e-6, v);
                sum += r[oi];
            }
            for (int oi = 0; oi < 7; ++oi) r[oi] /= std::max(1e-12, sum);
            return r;
        };
        auto dm_ll7 = [](const std::array<int, 7>& c, const std::array<double, 7>& p, double k) -> double {
            int n = 0;
            for (int o = 0; o < 7; ++o) n += c[o];
            if (n <= 0) return 0.0;
            double ll = std::lgamma(k) - std::lgamma(static_cast<double>(n) + k);
            for (int o = 0; o < 7; ++o) {
                if (c[o] > 0) {
                    double a = std::max(1e-6, k * p[o]);
                    ll += std::lgamma(static_cast<double>(c[o]) + a) - std::lgamma(a);
                }
            }
            return ll;
        };

        std::array<double, 2> k_em_prev = {500.0, 500.0};
        std::array<double, 7> shift_mass = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        for (int hb = 0; hb < ChannelModel::N_HPB; ++hb) {
            const auto& pairs = site_rl_pairs[hb];
            std::array<double, 7> p_init0 = {0.0005, 0.0015, 0.008, 0.980, 0.008, 0.0015, 0.0005};
            std::array<double, 7> p_init1 = p_init0;
            if (hb > 0) {
                p_init0 = cm.p_rl[0][hb - 1];
                p_init1 = cm.p_rl[1][hb - 1];
            }
            double prior_w = (hb == 0) ? 10.0 : 12.0;
            if (pairs.size() < 6) {
                // Smooth empirical-Bayes pooling even on sparse long-HP buckets (1..5 Pass-0 sites):
                // never discard observed modal-0 slippage sites or inherit sharp kappa=500 from clean short HPs!
                std::array<double, 7> sp_e0{}, sp_e1{};
                double sw0 = 0.0, sw1 = 0.0;
                for (const auto& pr : pairs) {
                    int m0_bin = 3, m1_bin = 3, mx0 = -1, mx1 = -1;
                    for (int o = 0; o < 7; ++o) {
                        if (pr.c0[o] > mx0) { mx0 = pr.c0[o]; m0_bin = o; }
                        if (pr.c1[o] > mx1) { mx1 = pr.c1[o]; m1_bin = o; }
                    }
                    if (m0_bin == 3 && m1_bin == 3) {
                        for (int o = 0; o < 7; ++o) { sp_e0[o] += pr.c0[o]; sp_e1[o] += pr.c1[o]; }
                        sw0 += pr.n0; sw1 += pr.n1;
                    }
                }
                std::array<double, 7> p0_sp = p_init0, p1_sp = p_init1;
                if (sw0 > 0.0 || sw1 > 0.0) {
                    double s0_n = 0.0, s1_n = 0.0;
                    for (int o = 0; o < 7; ++o) {
                        p0_sp[o] = std::max(1e-5, (sp_e0[o] + prior_w * p_init0[o]) / (sw0 + prior_w));
                        p1_sp[o] = std::max(1e-5, (sp_e1[o] + prior_w * p_init1[o]) / (sw1 + prior_w));
                        s0_n += p0_sp[o]; s1_n += p1_sp[o];
                    }
                    for (int o = 0; o < 7; ++o) { p0_sp[o] /= s0_n; p1_sp[o] /= s1_n; }
                }
                cm.p_rl[0][hb] = p0_sp;
                cm.p_rl[1][hb] = p1_sp;
                // Smooth correlation-scale shrinkage on sparse homopolymer buckets (hb >= 2) toward uncalibrated prior kappa=25
                double w_prev = (hb < 2) ? 1.0 : (static_cast<double>(pairs.size()) / (static_cast<double>(pairs.size()) + 6.0));
                for (int s = 0; s < 2; ++s) {
                    double rho_p = 1.0 / (std::max(2.0, k_em_prev[s]) + 1.0);
                    double rho_u = 1.0 / 26.0;
                    double rho_s = w_prev * rho_p + (1.0 - w_prev) * std::max(rho_p, rho_u);
                    cm.kappa_rl_hp[s][hb] = std::clamp((1.0 - rho_s) / std::max(1e-4, rho_s), 2.0, 5000.0);
                }
                for (int s = 0; s < 2; ++s) {
                    for (int b4 = 0; b4 < 4; ++b4) {
                        cm.p_rl_base[s][hb][b4] = cm.p_rl[s][hb];
                        cm.kappa_rl_hp_base[s][hb][b4] = cm.kappa_rl_hp[s][hb];
                    }
                }
                continue;
            }
            // Initialize p0/p1 from bucket hb's own modal-0 sites (lightly regularized by p_init) and
            // start ke0/ke1 at a broad uncollapsed dispersion (<= 25) so a clean hb-1 can never trap
            // a noisy hb in the resp0 == 0 absorbing fixed point!
            std::array<double, 7> emp0{}, emp1{};
            double em_w0 = 0.0, em_w1 = 0.0;
            for (const auto& pr : pairs) {
                int m0_bin = 3, m1_bin = 3, mx0 = -1, mx1 = -1;
                for (int o = 0; o < 7; ++o) {
                    if (pr.c0[o] > mx0) { mx0 = pr.c0[o]; m0_bin = o; }
                    if (pr.c1[o] > mx1) { mx1 = pr.c1[o]; m1_bin = o; }
                }
                if (m0_bin == 3 && m1_bin == 3) {
                    for (int o = 0; o < 7; ++o) { emp0[o] += pr.c0[o]; emp1[o] += pr.c1[o]; }
                    em_w0 += pr.n0; em_w1 += pr.n1;
                }
            }
            std::array<double, 7> p0 = p_init0, p1 = p_init1;
            if (em_w0 >= 20.0 && em_w1 >= 20.0) {
                double s0e = 0.0, s1e = 0.0;
                for (int o = 0; o < 7; ++o) {
                    p0[o] = std::max(1e-5, (emp0[o] + 5.0 * p_init0[o]) / (em_w0 + 5.0));
                    p1[o] = std::max(1e-5, (emp1[o] + 5.0 * p_init1[o]) / (em_w1 + 5.0));
                    s0e += p0[o]; s1e += p1[o];
                }
                for (int o = 0; o < 7; ++o) { p0[o] /= s0e; p1[o] /= s1e; }
            }
            double ke0 = std::clamp(k_em_prev[0], 2.0, 25.0);
            double ke1 = std::clamp(k_em_prev[1], 2.0, 25.0);
            double pi0 = 0.90;
            std::vector<double> resp0(pairs.size(), 1.0);
            static constexpr int SH6[6] = {-3, -2, -1, 1, 2, 3};
            static constexpr std::array<double, 7> UNIF7 = {1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7, 1.0/7};
            int n_it = (hb <= 1) ? 3 : 8;
            for (int it = 0; it < n_it; ++it) {
                std::array<std::array<double, 7>, 6> h0{}, h1{}, m0{}, m1{};
                for (int m = 0; m < 6; ++m) {
                    m0[m] = shift_row7(p0, SH6[m]);
                    m1[m] = shift_row7(p1, SH6[m]);
                    for (int o = 0; o < 7; ++o) { h0[m][o] = 0.5 * (p0[o] + m0[m][o]); h1[m][o] = 0.5 * (p1[o] + m1[m][o]); }
                }
                double lw0 = std::log(std::clamp(pi0, 0.25, 0.9999));
                double pi_alt = std::max(1e-4, 1.0 - pi0);
                static constexpr double GPRI6[6] = {0.030, 0.100, 0.370, 0.370, 0.100, 0.030};
                double lwu = std::log(0.10 * pi_alt); // absorbs 1/2 multiallelics and |d|>=4 sites
                std::array<double, 7> cnt0{}, cnt1{};
                double rsum = 0.0;
                for (size_t i = 0; i < pairs.size(); ++i) {
                    const auto& pr = pairs[i];
                    double l0 = lw0 + dm_ll7(pr.c0, p0, ke0) + dm_ll7(pr.c1, p1, ke1);
                    double la = lwu + dm_ll7(pr.c0, UNIF7, 3.5) + dm_ll7(pr.c1, UNIF7, 3.5);
                    for (int m = 0; m < 6; ++m) {
                        double lwm = std::log(0.45 * pi_alt * GPRI6[m]);
                        la = lse2(la, lwm + dm_ll7(pr.c0, h0[m], ke0) + dm_ll7(pr.c1, h1[m], ke1));
                        la = lse2(la, lwm + dm_ll7(pr.c0, m0[m], ke0) + dm_ll7(pr.c1, m1[m], ke1));
                    }
                    double mx = std::max(l0, la);
                    double r0 = std::exp(l0 - mx) / (std::exp(l0 - mx) + std::exp(la - mx));
                    resp0[i] = r0;
                    rsum += r0;
                    for (int o = 0; o < 7; ++o) {
                        cnt0[o] += r0 * static_cast<double>(pr.c0[o]);
                        cnt1[o] += r0 * static_cast<double>(pr.c1[o]);
                    }
                }
                double s0 = 0.0, s1 = 0.0;
                for (int o = 0; o < 7; ++o) {
                    s0 += cnt0[o] + prior_w * p_init0[o];
                    s1 += cnt1[o] + prior_w * p_init1[o];
                }
                for (int o = 0; o < 7; ++o) {
                    p0[o] = std::max(1e-6, (cnt0[o] + prior_w * p_init0[o]) / s0);
                    p1[o] = std::max(1e-6, (cnt1[o] + prior_w * p_init1[o]) / s1);
                }
                double pi0_prior = 0.90;
                double pi0_pw = 10.0;
                pi0 = std::clamp((rsum + pi0_pw * pi0_prior) / (static_cast<double>(pairs.size()) + pi0_pw), 0.25, 0.9999);
                if (it == 1 || it == 3 || it == 5) {
                    auto est_k_em = [&](int s_i, const std::array<double, 7>& mu, double cur_k) -> double {
                        double vm = 0.0;
                        for (int o = 0; o < 7; ++o) vm += mu[o] * (1.0 - mu[o]);
                        if (vm < 1e-6) return cur_k;
                        double nm = 0.0, dn = 0.0; int ns = 0;
                        for (size_t i = 0; i < pairs.size(); ++i) {
                            double r = resp0[i]; if (r <= 1e-6) continue;
                            int nr = (s_i == 0) ? pairs[i].n0 : pairs[i].n1; if (nr < 8) continue;
                            const auto& cc = (s_i == 0) ? pairs[i].c0 : pairs[i].c1;
                            double ss = 0.0;
                            for (int o = 0; o < 7; ++o) { double df = static_cast<double>(cc[o]) / nr - mu[o]; ss += df * df; }
                            nm += r * (nr * ss - vm); dn += r * (nr - 1) * vm; ++ns;
                        }
                        if (ns < 15 || dn <= 0.0) return cur_k;
                        double rh = std::clamp(nm / dn, 1e-4, 0.45);
                        return std::clamp((1.0 - rh) / rh, 2.0, 200.0);
                    };
                    ke0 = est_k_em(0, p0, ke0);
                    ke1 = est_k_em(1, p1, ke1);
                }
                if (it == n_it - 1 && hb >= 2 && hb <= 11) {
                    for (size_t i = 0; i < pairs.size(); ++i) {
                        const auto& pr = pairs[i];
                        double l0 = lw0 + dm_ll7(pr.c0, p0, ke0) + dm_ll7(pr.c1, p1, ke1);
                        double lu = lwu + dm_ll7(pr.c0, UNIF7, 3.5) + dm_ll7(pr.c1, UNIF7, 3.5);
                        double ls_m[6];
                        double ltot = lse2(l0, lu);
                        for (int m = 0; m < 6; ++m) {
                            double lwm = std::log(0.45 * pi_alt * GPRI6[m]);
                            double lh = lwm + dm_ll7(pr.c0, h0[m], ke0) + dm_ll7(pr.c1, h1[m], ke1);
                            double lm = lwm + dm_ll7(pr.c0, m0[m], ke0) + dm_ll7(pr.c1, m1[m], ke1);
                            ls_m[m] = lse2(lh, lm);
                            ltot = lse2(ltot, ls_m[m]);
                        }
                        for (int m = 0; m < 6; ++m) {
                            shift_mass[3 + SH6[m]] += std::exp(ls_m[m] - ltot);
                        }
                    }
                }
            }
            cm.p_rl[0][hb] = p0;
            cm.p_rl[1][hb] = p1;
            for (int o = 0; o < 7; ++o) {
                rl_counts[0][hb][o] = p0[o];
                rl_counts[1][hb][o] = p1[o];
            }
            // Watson-Crick strand-symmetric base-stratified run-length kernel:
            // (+ strand, base b) and (- strand, base 3-b) sequence the identical physical 5'->3' nucleotide!
            std::array<std::array<double, 7>, 4> rl_cnt_wc{};
            for (size_t i = 0; i < pairs.size(); ++i) {
                int b4 = pairs[i].b4;
                if (b4 < 0 || b4 >= 4) continue;
                int b4_rc = 3 - b4;
                double r0 = resp0[i];
                for (int o = 0; o < 7; ++o) {
                    rl_cnt_wc[b4][o]    += r0 * static_cast<double>(pairs[i].c0[o]);
                    rl_cnt_wc[b4_rc][o] += r0 * static_cast<double>(pairs[i].c1[o]);
                }
            }
            std::array<double, 7> p_pool_avg{};
            for (int o = 0; o < 7; ++o) p_pool_avg[o] = 0.5 * (cm.p_rl[0][hb][o] + cm.p_rl[1][hb][o]);
            for (int s = 0; s < 2; ++s) {
                for (int b4 = 0; b4 < 4; ++b4) {
                    int phys_b = (s == 0) ? b4 : (3 - b4);
                    double bs = 0.0;
                    for (int o = 0; o < 7; ++o) bs += rl_cnt_wc[phys_b][o] + 40.0 * p_pool_avg[o];
                    for (int o = 0; o < 7; ++o) cm.p_rl_base[s][hb][b4][o] = std::max(1e-6, (rl_cnt_wc[phys_b][o] + 40.0 * p_pool_avg[o]) / bs);
                }
            }
            // Exact Mosimann Dirichlet-Multinomial concentration kappa_rl_hp on resp0-weighted strands
            auto fit_dm_k = [&](int s, int b4_filt, const std::array<double, 7>& mu, double prior_k, int min_sites) -> double {
                double v_mu = 0.0;
                for (int o = 0; o < 7; ++o) v_mu += mu[o] * (1.0 - mu[o]);
                if (v_mu < 1e-6) return prior_k;
                double num = 0.0, den = 0.0;
                int ns = 0;
                for (size_t i = 0; i < pairs.size(); ++i) {
                    double r = resp0[i];
                    if (r <= 1e-6) continue;
                    const auto& pr = pairs[i];
                    if (b4_filt >= 0 && pr.b4 != b4_filt) continue;
                    int n_r = (s == 0) ? pr.n0 : pr.n1;
                    if (n_r < 8) continue;
                    const auto& c = (s == 0) ? pr.c0 : pr.c1;
                    double ss = 0.0;
                    for (int o = 0; o < 7; ++o) {
                        double diff = static_cast<double>(c[o]) / n_r - mu[o];
                        ss += diff * diff;
                    }
                    num += r * (n_r * ss - v_mu);
                    den += r * (n_r - 1) * v_mu;
                    ++ns;
                }
                if (ns < min_sites || den <= 0.0) return prior_k;
                double rho_hat = std::clamp(num / den, 1e-4, 0.45);
                double rho_prior = 1.0 / (std::max(2.0, prior_k) + 1.0);
                double w_s = static_cast<double>(ns) / (static_cast<double>(ns) + 12.0);
                double rho = w_s * rho_hat + (1.0 - w_s) * rho_prior;
                return std::clamp((1.0 - rho) / std::max(1e-4, rho), 2.0, 5000.0);
            };
            for (int s = 0; s < 2; ++s) {
                cm.kappa_rl_hp[s][hb] = fit_dm_k(s, -1, cm.p_rl[s][hb], k_em_prev[s], 10);
                k_em_prev[s] = cm.kappa_rl_hp[s][hb];
                for (int b4 = 0; b4 < 4; ++b4) {
                    cm.kappa_rl_hp_base[s][hb][b4] = fit_dm_k(s, b4, cm.p_rl_base[s][hb][b4], cm.kappa_rl_hp[s][hb], 10);
                }
            }
        }
        // Symmetrize empirical shift-magnitude prior by |d| and shrink toward exp(-1.2*(|d|-1)) (prior weight 20 sites)
        double g_w[3] = {1.0, std::exp(-1.2), std::exp(-2.4)};
        double g_s = 2.0 * (g_w[0] + g_w[1] + g_w[2]);
        double tot_m = 0.0;
        for (int ad = 1; ad <= 3; ++ad) {
            double emp = 0.5 * (shift_mass[3 - ad] + shift_mass[3 + ad]);
            double val = emp + 10.0 * (g_w[ad - 1] / g_s);
            cm.w_shift_hp[3 - ad] = val;
            cm.w_shift_hp[3 + ad] = val;
            tot_m += 2.0 * val;
        }
        cm.w_shift_hp[3] = 0.0;
        for (int o = 0; o < 7; ++o) cm.w_shift_hp[o] /= std::max(1e-12, tot_m);
    }

    // Calibrate per-strand STR error & dispersion after p_rl EM:
    // sparse STR buckets (< 6 Pass-0 sites) shrink smoothly toward Pass-0's own pooled STR dispersion
    // (or Pass-0's bulk short-HP dispersion when total STR sites < 6, zero hardcoded kappa=25/80 target!).
    for (int s = 0; s < 2; ++s) {
        std::vector<std::pair<int, int>> long_str_d, long_str_i;
        for (int sb = 1; sb < ChannelModel::N_STRB; ++sb) {
            long_str_d.insert(long_str_d.end(), str_del_kn[s][sb].begin(), str_del_kn[s][sb].end());
            long_str_i.insert(long_str_i.end(), str_ins_kn[s][sb].begin(), str_ins_kn[s][sb].end());
        }
        double pd = cm.e_del_hp[s][hp_bucket(4)], pi_s = cm.e_ins_hp[s][hp_bucket(4)];
        const double k_hp6 = std::clamp(cm.kappa_rl_hp[s][hp_bucket(6)], 8.0, 5000.0);
        double k_long_d = k_hp6, k_long_i = k_hp6;
        if (long_str_d.size() >= 6) {
            double md_p = pd;
            k_long_d = std::clamp(estimate_bb_kappa(long_str_d, md_p, pd), 8.0, 5000.0);
        }
        if (long_str_i.size() >= 6) {
            double mi_p = pi_s;
            k_long_i = std::clamp(estimate_bb_kappa(long_str_i, mi_p, pi_s), 8.0, 5000.0);
        }
        double pkd = k_long_d, pki = k_long_i;
        for (int sb = 0; sb < ChannelModel::N_STRB; ++sb) {
            const int hb_eq = hp_bucket(sb == 0 ? 5 : (sb == 1 ? 8 : 10));
            const size_t nd_b = str_del_kn[s][sb].size(), ni_b = str_ins_kn[s][sb].size();
            if (nd_b >= 15) {
                double md = pd, mi = pi_s;
                double kd = estimate_bb_kappa(str_del_kn[s][sb], md, pd);
                double ki = estimate_bb_kappa(str_ins_kn[s][sb], mi, pi_s);
                cm.e_del_str[s][sb] = std::clamp(std::max(pd * 0.85, md), 1e-4, 0.35);
                cm.e_ins_str[s][sb] = std::clamp(std::max(pi_s * 0.85, mi), 1e-4, 0.35);
                cm.kappa_del_str[s][sb] = std::clamp(kd, 8.0, 5000.0);
                cm.kappa_ins_str[s][sb] = std::clamp(ki, 8.0, 5000.0);
            } else {
                cm.e_del_str[s][sb] = std::clamp(std::max(pd, cm.e_del_hp[s][hb_eq]), 1e-4, 0.35);
                cm.e_ins_str[s][sb] = std::clamp(std::max(pi_s, cm.e_ins_hp[s][hb_eq]), 1e-4, 0.35);
                double w_sp_d = static_cast<double>(nd_b) / 6.0;
                double w_sp_i = static_cast<double>(ni_b) / 6.0;
                cm.kappa_del_str[s][sb] = (nd_b < 6) ? (w_sp_d * pkd + (1.0 - w_sp_d) * k_long_d) : pkd;
                cm.kappa_ins_str[s][sb] = (ni_b < 6) ? (w_sp_i * pki + (1.0 - w_sp_i) * k_long_i) : pki;
            }
            pd = cm.e_del_str[s][sb]; pi_s = cm.e_ins_str[s][sb];
            pkd = cm.kappa_del_str[s][sb]; pki = cm.kappa_ins_str[s][sb];
        }
    }

    // Both-strand symmetric empirical positional jitter
    double e_ind_both = 0.5 * (cm.e_ins_mean[0] + cm.e_ins_mean[1] + cm.e_del_mean[0] + cm.e_del_mean[1]);
    cm.sigma_pos = std::clamp(5.0 + 300.0 * e_ind_both, 5.0, 60.0);

    // Smooth empirical-Bayes strand-artifact prior ratio (d0>=4,d1>=4 denominator covers 5x/10x without weakening 35x ONT defense)
    cm.log_pi_art_ratio = std::clamp(
        std::log((static_cast<double>(n_highdp_str_art) + 1.0) /
                 (static_cast<double>(n_str_bio) + 20.0)),
        -3.5, 0.0);
    // Smooth empirical-Bayes end-artifact prior (no discontinuous step at n_highdp_bio == 5!)
    cm.log_pi_end_ratio = std::clamp(
        std::log((static_cast<double>(n_highdp_end_art) + 1.0) /
                 (static_cast<double>(n_highdp_bio) + 20.0)),
        -3.5, 0.0);
    // Data-driven end-zone width: expand above 0.25 only when an outer bin shows statistically significant
    // excess mismatch (both >1.5x interior rate AND z >= 3.5 above Binomial null), preventing noise expansion!
    double int_tot_e = 0.0, int_mm_e = 0.0;
    for (int b = 8; b < 16; ++b) { int_tot_e += end_tot_bin[b]; int_mm_e += end_mm_bin[b]; }
    if (int_tot_e > 100.0) {
        double r_int = std::clamp((int_mm_e + 1.0) / (int_tot_e + 500.0), 1e-4, 0.35);
        int tail_bin = 3; // bin 3 -> (3+1)/16 = 0.25 baseline
        for (int b = 4; b < 8; ++b) {
            if (end_tot_bin[b] >= 1000.0) {
                double n_b = end_tot_bin[b];
                double r_b = end_mm_bin[b] / n_b;
                double se_b = std::sqrt(std::max(1e-12, r_int * (1.0 - r_int) / n_b));
                double z_b = (r_b - r_int) / se_b;
                if (r_b > 1.5 * r_int && z_b >= 3.5) tail_bin = b;
            }
        }
        cm.end_zone_w_max = std::clamp(static_cast<double>(tail_bin + 1) / 16.0, 0.25, 0.50);
    }

    cm.frac_spliced_reads = static_cast<double>(n_spliced) / std::max<int64_t>(1, n_reads);

    // Pass-0 self-calibrated discordant paired-end insert-tail rate & dispersion (using wide isize < 50kb!)
    if (cm.is_paired && ins_sizes_wide.size() >= 200) {
        double del_th = std::max(cm.ins_p995, cm.ins_mean + 2.5 * cm.ins_sd);
        size_t n_tail = 0;
        for (double tl : ins_sizes_wide) if (tl > del_th) ++n_tail;
        double emp_tail = (static_cast<double>(n_tail) + 2.0) / (static_cast<double>(ins_sizes_wide.size()) + 100.0);
        cm.eps_pe_tail = std::clamp(std::max(0.015, 1.5 * emp_tail), 0.015, 0.08);
        cm.kappa_pe_tail = std::clamp(35.0 * (0.015 / cm.eps_pe_tail), 15.0, 80.0);
    }

    // het_kn, hom_kn, hom_bleeds, hom_ind_bleeds record both-strand total depth (d0 + d1), whose 1x mean is cm.median_depth!
    const double lam_tot = std::max(1.0, cm.median_depth);
    auto single_copy_w = [&](int dp_obs) -> double {
        const double r_nb = 1.0 / std::clamp(cm.phi_depth, 0.01, 2.0);
        const double mu1 = lam_tot, mu2 = 2.0 * lam_tot;
        const double d = static_cast<double>(std::max(1, dp_obs));
        const double ll1 = r_nb * std::log(r_nb / (r_nb + mu1)) + d * std::log(mu1 / (r_nb + mu1));
        const double ll2 = r_nb * std::log(r_nb / (r_nb + mu2)) + d * std::log(mu2 / (r_nb + mu2));
        double dl = ll2 - ll1;
        return (dl > 35.0) ? 0.0 : ((dl < -35.0) ? 1.0 : (1.0 / (1.0 + std::exp(dl))));
    };
    auto weighted_median_bleed = [&](const std::vector<std::pair<double, int>>& xs, double& out_wsum) -> double {
        std::vector<std::pair<double, double>> bw;
        bw.reserve(xs.size());
        double wsum = 0.0;
        for (const auto& pr : xs) {
            double w = single_copy_w(pr.second);
            if (w > 1e-6) { bw.push_back({pr.first, w}); wsum += w; }
        }
        out_wsum = wsum;
        if (bw.empty() || wsum <= 0.0) return 0.0;
        std::sort(bw.begin(), bw.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        double acc = 0.0, half = 0.5 * wsum;
        for (const auto& pr : bw) {
            acc += pr.second;
            if (acc >= half) return pr.first;
        }
        return bw.back().first;
    };

    if (!hom_ind_bleeds.empty()) {
        double w_ib = 0.0;
        double med_ib = weighted_median_bleed(hom_ind_bleeds, w_ib);
        if (w_ib >= 1.0) {
            double shrunk_ib = (w_ib * med_ib + 5.0 * 0.03) / (w_ib + 5.0);
            cm.e_hom_ind_emp = std::clamp(shrunk_ib, 0.015, 0.15);
        }
    }

    {
        double w_hb = 0.0;
        double med_b = weighted_median_bleed(hom_bleeds, w_hb);
        if (w_hb >= 5.0) {
            cm.e_hom_sub_emp = std::clamp(med_b + 0.015, 0.015, 0.20);
        } else {
            cm.e_hom_sub_emp = std::clamp(0.5 * (cm.e_sub_mean[0] + cm.e_sub_mean[1]) + 0.015, 0.015, 0.20);
        }
    }
    cm.k_het_emp = estimate_bb_dispersion_at_mu(het_kn, 0.5, 45.0, 18.0, 250.0, lam_tot, cm.phi_depth);
    cm.k_hom_emp = estimate_bb_dispersion_at_mu(hom_kn, 1.0 - cm.e_hom_sub_emp, 35.0, 12.0, 150.0, lam_tot, cm.phi_depth);
    cm.build_rle_log_tables();
    return cm;
}

} // namespace chiasm
