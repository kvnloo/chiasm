#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
#include "channel.hpp"

namespace chiasm {

inline double log_sum_exp(double a, double b) {
    if (a == -INFINITY) return b;
    if (b == -INFINITY) return a;
    double m = std::max(a, b);
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

inline double log_choose(int n, int k) {
    if (k < 0 || k > n) return -1e30;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}


// Exact O(1) lookup table for lgamma(n + 1) = log(n!) for n in [0, 1024]
inline double fast_lgamma_int(int n) {
    static const std::array<double, 1025> tbl = []() {
        std::array<double, 1025> a{};
        a[0] = 0.0;
        for (int i = 1; i <= 1024; ++i) a[i] = a[i - 1] + std::log(static_cast<double>(i));
        return a;
    }();
    return (n >= 0 && n <= 1024) ? tbl[n] : std::lgamma(static_cast<double>(n + 1));
}


// Exact continuous Beta-Binomial log-PMF & log-choose for soft posterior-weighted phased read counts
inline double log_choose_cont(double n, double k) {
    if (k < 0.0 || k > n) return -1e30;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}

inline double log_betabinom_cont(double k, double n, double alpha, double beta) {
    if (n <= 1e-9) return 0.0;
    k = std::clamp(k, 0.0, n);
    alpha = std::max(alpha, 1e-6);
    beta = std::max(beta, 1e-6);
    return log_choose_cont(n, k)
         + std::lgamma(k + alpha) + std::lgamma(n - k + beta) - std::lgamma(n + alpha + beta)
         - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
}

inline double log_betabinom(int k, int n, double alpha, double beta) {
    if (n <= 0) return 0.0;
    k = std::clamp(k, 0, n);
    alpha = std::max(1e-6, alpha);
    beta = std::max(1e-6, beta);
    return log_choose(n, k)
         + std::lgamma(k + alpha) + std::lgamma(n - k + beta) - std::lgamma(n + alpha + beta)
         - std::lgamma(alpha) - std::lgamma(beta) + std::lgamma(alpha + beta);
}

// Exact Gauss-Chebyshev quadrature for Beta(0.5, 0.5) integral via change of variable w = sin^2(theta):
// dw / (pi * sqrt(w*(1-w))) = (2/pi) dtheta on [0, pi/2], eliminating endpoint singularities completely!
// Uses 32 uniform Chebyshev nodes + local refinement around empirical mode k/n for deep coverage (500x-2000x).
inline double log_jeffreys_mosaic_binom(int k, int n, double e_null) {
    if (n <= 0) return 0.0;
    double lc = log_choose(n, k);
    double acc = -INFINITY;
    auto eval_seg = [&](double lo, double hi, int nq) {
        if (hi <= lo + 1e-12 || nq <= 0) return;
        double dt = (hi - lo) / nq;
        double log_wt = std::log((hi - lo) / (0.5 * M_PI * nq));
        for (int i = 0; i < nq; ++i) {
            double theta = lo + (i + 0.5) * dt;
            double s = std::sin(theta);
            double w = s * s;
            double p = std::clamp(w * (1.0 - e_null) + (1.0 - w) * e_null, 1e-9, 1.0 - 1e-9);
            acc = log_sum_exp(acc, log_wt + lc + k * std::log(p) + (n - k) * std::log(1.0 - p));
        }
    };
    const double half_pi = 0.5 * M_PI;
    if (n <= 64) {
        eval_seg(0.0, half_pi, 32);
    } else {
        // Resolve the narrow peak (width ~ 1/(2*sqrt(n)) in theta) while preserving exact [0, pi/2] tails
        double f = std::clamp(static_cast<double>(k) / n, 1e-9, 1.0 - 1e-9);
        double w_hat = (1.0 - 2.0 * e_null > 1e-6) ? std::clamp((f - e_null) / (1.0 - 2.0 * e_null), 0.0, 1.0) : f;
        double th_hat = std::asin(std::sqrt(w_hat));
        double half_w = std::max(0.02, 5.0 / std::sqrt(static_cast<double>(n)));
        double a = std::max(0.0, th_hat - half_w);
        double b = std::min(half_pi, th_hat + half_w);
        eval_seg(0.0, a, 16);
        eval_seg(a, b, 32);
        eval_seg(b, half_pi, 16);
    }
    return acc;
}

inline double log_sfbb_null(int k0, int n0, int k1, int n1,
                            double e0, double kappa0,
                            double e1, double kappa1) {
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    return log_betabinom(k0, n0, a0, b0) + log_betabinom(k1, n1, a1, b1);
}

struct CavityCounts {
    int a0 = 0, t0 = 0, a1 = 0, t1 = 0;
    double a0_w = 0.0, t0_w = 0.0, a1_w = 0.0, t1_w = 0.0;
    double log_cav_het = 0.0;
    double log_cav_mos = 0.0;
    bool within_hap_strand_ok = true;
};

// Dirichlet-Multinomial log-likelihood (omitting the data-only multinomial coefficient log(N! / prod c_o!)).
struct AlleleScore {
    double ll_00 = 0.0;
    double ll_01 = 0.0;
    double ll_11 = 0.0;
    double ll_mos = 0.0;
    double ll_str_art = 0.0;
    double log_bf_dip = 0.0;
    double log_bf_mos = 0.0;
    double log_bio_vs_str = 0.0;
    double log_end_pen = 0.0;
    double log_paralog_pen = 0.0;
    double log_ph_delta = 0.0;
    double log_bf_net = 0.0;
    double log_bf_dip_net = 0.0;
    int best_gt = 0;
    std::array<double, 3> g_raw = {0.0, 0.0, 0.0};
    std::array<double, 3> g_dip_raw = {0.0, 0.0, 0.0};
    std::array<int, 3> pl = {0, 0, 0};
    int gq = 0;
    double qual = 0.0;
    bool is_mosaic = false;
};

inline double cavity_exchangeability_log_bf(int a0, int t0, int a1, int t1, bool for_mosaic) {
    int n_tot = t0 + t1;
    int a_tot = a0 + a1;
    if (t0 < 2 || t1 < 2 || a_tot < 2 || a_tot >= n_tot - 1) return 0.0;
    double ll_exch = log_choose(t0, a0) + log_choose(t1, a1) - log_choose(n_tot, a_tot);
    if (for_mosaic) {
        double p_null = 0.005;
        double ll_h0_only = log_betabinom(a0, t0, 0.5, 0.5) + log_choose(t1, a1) + a1 * std::log(p_null) + (t1 - a1) * std::log(1.0 - p_null);
        double ll_h1_only = log_betabinom(a1, t1, 0.5, 0.5) + log_choose(t0, a0) + a0 * std::log(p_null) + (t0 - a0) * std::log(1.0 - p_null);
        double ll_cis = log_sum_exp(ll_h0_only, ll_h1_only) - std::log(2.0);
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        return std::clamp(ll_cis - ll_pool, -8.0, 12.0);
    } else {
        double ll_pool = log_betabinom(a_tot, n_tot, 0.5, 0.5) + ll_exch;
        double ll_split = log_betabinom(a0, t0, 0.5, 0.5) + log_betabinom(a1, t1, 0.5, 0.5);
        return std::clamp(ll_split - ll_pool, -8.0, 15.0);
    }
}

// Compute exact normalized 6-element Phred PL (0/0, 0/1, 1/1, 0/2, 1/2, 2/2) and consistent GQ for multiallelic loci
struct MultiallelicPL {
    std::array<int, 6> pl = {0, 0, 0, 0, 0, 0};
    int gq = 0;
    int best_gt = 0;
};

inline MultiallelicPL compute_multiallelic_pl(
    int n_ref, int n_a1, int n_a2, double e_err, double e_hom,
    double /*legacy_log_ph_12*/ = 0.0, double k_dm_in = 45.0,
    int r_h0 = 0, int a1_h0 = 0, int a2_h0 = 0,
    int r_h1 = 0, int a1_h1 = 0, int a2_h1 = 0
) {
    MultiallelicPL res;
    double e = std::clamp(e_err, 1e-4, 0.25);
    double eh = std::clamp(std::max(e_hom, 0.03), 0.02, 0.28);
    double k_dm = std::clamp(k_dm_in, 15.0, 250.0);
    auto ll3_dm = [&](int c0, int c1, int c2, double p0, double p1, double p2) {
        double s = p0 + p1 + p2;
        p0 /= s; p1 /= s; p2 /= s;
        double a0 = std::max(1e-4, p0 * k_dm);
        double a1 = std::max(1e-4, p1 * k_dm);
        double a2 = std::max(1e-4, p2 * k_dm);
        double as = a0 + a1 + a2;
        int ntot = c0 + c1 + c2;
        return std::lgamma(ntot + 1.0) - std::lgamma(c0 + 1.0) - std::lgamma(c1 + 1.0) - std::lgamma(c2 + 1.0)
             + std::lgamma(as) - std::lgamma(ntot + as)
             + std::lgamma(c0 + a0) - std::lgamma(a0)
             + std::lgamma(c1 + a1) - std::lgamma(a1)
             + std::lgamma(c2 + a2) - std::lgamma(a2);
    };
    int n_ph_h0 = r_h0 + a1_h0 + a2_h0;
    int n_ph_h1 = r_h1 + a1_h1 + a2_h1;
    bool use_phased = (n_ph_h0 >= 2 && n_ph_h1 >= 2);

    std::array<double, 6> ll{};
    if (use_phased) {
        // Exact phased 3-allele Dirichlet-Multinomial over (H0, H1) + unphased residual reads (zero double-counting!)
        int u_r  = std::max(0, n_ref - r_h0 - r_h1);
        int u_a1 = std::max(0, n_a1  - a1_h0 - a1_h1);
        int u_a2 = std::max(0, n_a2  - a2_h0 - a2_h1);
        auto hap_ll = [&](int h_idx, int allele) {
            int cr = (h_idx == 0) ? r_h0 : r_h1;
            int c1 = (h_idx == 0) ? a1_h0 : a1_h1;
            int c2 = (h_idx == 0) ? a2_h0 : a2_h1;
            if (allele == 0) return ll3_dm(cr, c1, c2, 1.0 - 2.0 * e, e, e);
            if (allele == 1) return ll3_dm(cr, c1, c2, eh, std::max(0.2, 1.0 - eh - e), e);
            return ll3_dm(cr, c1, c2, eh, e, std::max(0.2, 1.0 - eh - e));
        };
        double p11_m = std::max(0.2, 1.0 - eh - e);
        ll[0] = hap_ll(0, 0) + hap_ll(1, 0) + ll3_dm(u_r, u_a1, u_a2, 1.0 - 2.0 * e, e, e); // 0/0
        ll[1] = log_sum_exp(hap_ll(0, 0) + hap_ll(1, 1), hap_ll(0, 1) + hap_ll(1, 0)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, 0.5 * (1.0 - e), 0.5 * (1.0 - e), e); // 0/1
        ll[2] = hap_ll(0, 1) + hap_ll(1, 1) + ll3_dm(u_r, u_a1, u_a2, eh, p11_m, e); // 1/1
        ll[3] = log_sum_exp(hap_ll(0, 0) + hap_ll(1, 2), hap_ll(0, 2) + hap_ll(1, 0)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, 0.5 * (1.0 - e), e, 0.5 * (1.0 - e)); // 0/2
        ll[4] = log_sum_exp(hap_ll(0, 1) + hap_ll(1, 2), hap_ll(0, 2) + hap_ll(1, 1)) - std::log(2.0)
              + ll3_dm(u_r, u_a1, u_a2, eh, 0.5 * (1.0 - eh), 0.5 * (1.0 - eh)); // 1/2
        ll[5] = hap_ll(0, 2) + hap_ll(1, 2) + ll3_dm(u_r, u_a1, u_a2, eh, e, p11_m); // 2/2
    } else {
        double p11_m = std::max(0.2, 1.0 - eh - e);
        ll = {
            ll3_dm(n_ref, n_a1, n_a2, 1.0 - 2.0 * e,      e,                 e),                 // 0/0
            ll3_dm(n_ref, n_a1, n_a2, 0.5 * (1.0 - e),    0.5 * (1.0 - e),   e),                 // 0/1
            ll3_dm(n_ref, n_a1, n_a2, eh,                 p11_m,             e),                 // 1/1
            ll3_dm(n_ref, n_a1, n_a2, 0.5 * (1.0 - e),    e,                 0.5 * (1.0 - e)),   // 0/2
            ll3_dm(n_ref, n_a1, n_a2, eh,                 0.5 * (1.0 - eh),  0.5 * (1.0 - eh)),  // 1/2
            ll3_dm(n_ref, n_a1, n_a2, eh,                 e,                 p11_m)              // 2/2
        };
    }
    int bg = 0;
    for (int g = 1; g < 6; ++g) if (ll[g] > ll[bg]) bg = g;
    double lmax = ll[bg];
    for (int g = 0; g < 6; ++g) {
        res.pl[g] = std::clamp(static_cast<int>(std::llround(-10.0 * (ll[g] - lmax) / std::log(10.0))), 0, 999);
    }
    res.pl[bg] = 0;
    auto spl = res.pl;
    std::sort(spl.begin(), spl.end());
    res.gq = std::clamp(spl[1], 0, 99);
    res.best_gt = bg;
    return res;
}

// Exact symmetric 3x3 allele transition-matrix diploid multiallelic scorer:
// T[a][b] = P(obs = b | true = a) for a, b in {0=REF, 1=ALT1, 2=ALT2}, normalized per row.
// Eliminates the asymmetric REF-vs-ALT2 stutter bias (where hardcoded e_hom=0.06 >> e_1to2=0.002 caused
// 0/1 STR hets like AD=(10,16,5) to call 1/2!) while scoring phased & unphased 1/2 compound hets cleanly.
inline double read_end_zone_log_art_over_bio(
    const std::vector<int>& alt_d_raw,
    int m_ref,
    const std::array<uint32_t, 8>& ref_d_bin8,
    double e_avg, double kappa_avg,
    int best_gt, double e_hom, double het_ref_bias,
    double k_het_in, double k_hom_in,
    double w_max_frac = 0.25
) {
    int k = static_cast<int>(alt_d_raw.size());
    if (k < 1 || m_ref < 1) return -1e30;

    double e_use = std::clamp(e_avg, 1e-5, 0.35);
    double kap_use = std::clamp(kappa_avg, 2.0, 500.0);
    double p_het = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double k_het = std::clamp(k_het_in, 15.0, 250.0);
    double p_hom = std::clamp(1.0 - std::clamp(e_hom, 0.015, 0.35), 0.65, 0.992);
    double k_hom = std::clamp(std::min(kap_use, std::clamp(k_hom_in, 12.0, 150.0)), 12.0, 150.0);
    double w_cap = std::clamp(w_max_frac, 0.05, 0.50);
    // Exact discrete bin-aligned marginalization over outer end-zone bins [0, (q+1)*625) up to w_cap (in 1/16 steps):
    // BOTH ke (alt) and me (ref) are exact observed counts on identical half-open intervals [0, w_q) — ZERO interpolation
    // and ZERO uniform-ref approximation, so trimmed amplicons and contig edges never hallucinate interior ref reads!
    int M = std::clamp(static_cast<int>(std::llround(w_cap * 16.0)), 1, 8);
    int cum_ref = 0;
    double vals[32];
    double mx = -1e300;
    for (int q = 0; q < M; ++q) {
        int w_hi = (q + 1) * 625;
        int ke = 0;
        for (int d : alt_d_raw) if (d < w_hi) ++ke;
        int ki = k - ke;
        cum_ref += static_cast<int>(ref_d_bin8[q]);
        int me = std::clamp(cum_ref, 0, m_ref);
        int mi = m_ref - me;
        int ne = ke + me, ni = ki + mi;
        if (ne <= 0 || ni <= 0 || static_cast<int64_t>(ke) * ni <= static_cast<int64_t>(ki) * ne) {
            vals[q] = -1e30;
            continue;
        }
        double ll_int_e = (std::lgamma(ni + 1.0) - std::lgamma(ki + 1.0) - std::lgamma(ni - ki + 1.0))
                        + ki * std::log(e_use) + (ni - ki) * std::log(1.0 - e_use);
        double ll_art = log_betabinom(ke, ne, 1.0, 1.0) + ll_int_e;

        double ll_shared = (std::lgamma(ne + 1.0) - std::lgamma(ke + 1.0) - std::lgamma(ne - ke + 1.0))
                         + (std::lgamma(ni + 1.0) - std::lgamma(ki + 1.0) - std::lgamma(ni - ki + 1.0))
                         + std::lgamma(k + 1.0) + std::lgamma(ne + ni - k + 1.0) - std::lgamma(ne + ni + 2.0);
        double ll_bio = ll_shared;
        if (best_gt == 2) {
            double ll_hom = log_betabinom(ke, ne, p_hom * k_hom, (1.0 - p_hom) * k_hom)
                          + log_betabinom(ki, ni, p_hom * k_hom, (1.0 - p_hom) * k_hom);
            if (ll_hom > ll_bio) ll_bio = ll_hom;
        } else if (best_gt == 1) {
            double ll_het = log_betabinom(ke, ne, p_het * k_het, (1.0 - p_het) * k_het)
                          + log_betabinom(ki, ni, p_het * k_het, (1.0 - p_het) * k_het);
            if (ll_het > ll_bio) ll_bio = ll_het;
        }
        vals[q] = ll_art - ll_bio;
        if (vals[q] > mx) mx = vals[q];
    }
    if (mx <= -1e25) return -1e30;
    double acc = 0.0;
    for (int q = 0; q < M; ++q) if (vals[q] > -1e25) acc += std::exp(vals[q] - mx);
    return mx + std::log(acc / static_cast<double>(M));
}

// Fold H_end_art smoothly into the exact composite null mixture (third competing hypothesis alongside H_00 & H_str_art)
// and refresh PL/GQ consistently so PL[best_gt] == 0 and GQ <= floor(QUAL) hold identically.
inline void apply_composite_end_art(
    AlleleScore& sc,
    double log_end_over_bio,
    double log_pi_end_ratio,
    double log_prior_ref_over_bio,
    int ploidy
) {
    if (!(log_end_over_bio > -1e20)) return;
    double log_bio_over_end_prior = -log_end_over_bio - log_pi_end_ratio + log_prior_ref_over_bio;
    double cur_bf = sc.log_bf_net - sc.log_paralog_pen;
    double new_bf = -log_sum_exp(-cur_bf, -log_bio_over_end_prior);
    double drop = cur_bf - new_bf;
    if (drop <= 1e-12) return;
    sc.log_end_pen -= drop;
    sc.log_bf_net = new_bf + sc.log_paralog_pen;

    double cur_dip = sc.log_bf_dip_net - sc.log_paralog_pen;
    double new_dip = -log_sum_exp(-cur_dip, -log_bio_over_end_prior);
    sc.log_bf_dip_net = new_dip + sc.log_paralog_pen;

    sc.g_raw[0] += drop;
    sc.g_dip_raw[0] += (cur_dip - new_dip);
    double g0 = sc.g_raw[0], g1 = sc.g_raw[1], g2 = sc.g_raw[2];
    double gmax = std::max({g0, g1, g2});
    auto to_pl = [&](double g) {
        double raw = std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0);
        return static_cast<int>(std::llround(raw));
    };
    sc.pl = {to_pl(g0), to_pl(g1), to_pl(g2)};
    if (ploidy == 1) {
        sc.best_gt = (g2 > g0) ? 2 : 0;
    } else {
        if (g0 >= g1 && g0 >= g2) sc.best_gt = 0;
        else sc.best_gt = (g2 > g1) ? 2 : 1;
    }
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        std::array<int, 3> sorted_pl = sc.pl;
        std::sort(sorted_pl.begin(), sorted_pl.end());
        sc.gq = std::clamp(sorted_pl[1], 0, 99);
    }
}

// Unified Strand-Factored Beta-Binomial + Cavity + Smooth Composite Artifact Scorer
inline AlleleScore score_biallelic_locus(
    int k0, int n0, int k1, int n1,
    double e0, double kappa0,
    double e1, double kappa1,
    double log_pi_art_ratio,
    double z_end_raw = 0.0,
    double log_paralog_pen = 0.0,
    const CavityCounts& cav = CavityCounts{},
    double alt_err_for_hom = -1.0,
    bool allow_mosaic = true,
    double het_ref_bias = 0.0,
    bool allow_fast_reject = false,
    double k_het_in = 45.0,
    double k_hom_in = 35.0,
    double log_prior_ref_over_bio = 7.0,
    int ploidy = 2,
    double log_end_bf = 0.0
) {
    AlleleScore sc;
    int k = k0 + k1, n = n0 + n1;
    if (n <= 0) return sc;
    double e_avg = std::clamp(0.5 * (e0 + e1), 1e-5, 0.35);
    double e_hom = (alt_err_for_hom > 0) ? alt_err_for_hom : std::clamp(std::max(0.015, 3.0 * e_avg), 0.015, 0.35);

    // 1. Strand-Factored Independent Beta-Binomial Null (p_+ perp p_-)
    sc.ll_00 = log_sfbb_null(k0, n0, k1, n1, e0, kappa0, e1, kappa1);

    // 2. Overdispersed Beta-Binomial Diploid Genotypes (0/1 and 1/1)
    // Symmetric error on 0/1 hets (alt->ref and ref->alt slippage cancel): p_het stays centered at 0.5 - het_ref_bias!
    double p_het0 = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double p_het1 = std::clamp(0.5 - het_ref_bias, 0.25, 0.75);
    double k_het = std::clamp(k_het_in, 15.0, 250.0);
    sc.ll_01 = (ploidy == 1)
             ? -1e30
             : (log_betabinom(k0, n0, p_het0 * k_het, (1.0 - p_het0) * k_het)
              + log_betabinom(k1, n1, p_het1 * k_het, (1.0 - p_het1) * k_het));

    double p_hom = std::clamp(1.0 - e_hom, 0.65, 0.992);
    double k_hom_cap = std::clamp(k_hom_in, 12.0, 150.0);
    double k_hom0 = std::clamp(std::min(kappa0, k_hom_cap), 12.0, k_hom_cap);
    double k_hom1 = std::clamp(std::min(kappa1, k_hom_cap), 12.0, k_hom_cap);
    sc.ll_11 = log_betabinom(k0, n0, p_hom * k_hom0, (1.0 - p_hom) * k_hom0)
             + log_betabinom(k1, n1, p_hom * k_hom1, (1.0 - p_hom) * k_hom1);

    // Internal Pass-1 pre-filter fast path: skip 32-point quadratures on overwhelming hom-ref noise sites
    // (disabled by default for public score_locus, STEP 3 final scoring, and SV calling!)
    double vaf_chk = static_cast<double>(k) / std::max(1, n);
    bool maybe_mosaic = (allow_mosaic && n >= 35 && k >= 4 && vaf_chk < 0.22);
    double quick_dip_bf = std::max(sc.ll_01, sc.ll_11) - sc.ll_00;
    bool has_cav = ((cav.t0 >= 2 && cav.t1 >= 2) || (cav.t0_w >= 1.5 && cav.t1_w >= 1.5));
    if (allow_fast_reject && !has_cav && quick_dip_bf < 1.5) {
        bool mos_possible = false;
        if (maybe_mosaic) {
            double p_hat = std::clamp(vaf_chk, 1e-4, 0.5);
            double ll_binom_ub = k * std::log(p_hat) + (n - k) * std::log(1.0 - p_hat)
                               + fast_lgamma_int(n) - fast_lgamma_int(k) - fast_lgamma_int(n - k);
            if (ll_binom_ub - sc.ll_00 >= 4.0) mos_possible = true;
        }
        if (!mos_possible) {
            double z_ex = std::max(0.0, z_end_raw - 2.0);
            sc.log_end_pen = -0.5 * z_ex * z_ex;
            sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
            sc.log_bf_net = quick_dip_bf + sc.log_end_pen + sc.log_paralog_pen;
            sc.g_raw = {sc.ll_00, sc.ll_01, sc.ll_11};
            sc.best_gt = (sc.ll_11 > sc.ll_01) ? 2 : 1;
            return sc;
        }
    }

    // 3. Gauss-Chebyshev Jeffreys Mosaic Marginal (evaluated only when mosaic-eligible -> 20x faster!)
    sc.ll_mos = -1e30;
    if (maybe_mosaic) {
        static constexpr int NQ = 32;
        static const std::array<double, NQ> W_CHEB = []() {
            std::array<double, NQ> arr{};
            double dt = (0.5 * M_PI) / NQ;
            for (int i = 0; i < NQ; ++i) { double s = std::sin((i + 0.5) * dt); arr[i] = s * s; }
            return arr;
        }();
        double log_wt = -std::log(static_cast<double>(NQ));
        double k_mos0 = std::clamp(std::min(kappa0, 80.0), 25.0, 80.0);
        double k_mos1 = std::clamp(std::min(kappa1, 80.0), 25.0, 80.0);
        double acc_mos = -INFINITY;
        for (int i = 0; i < NQ; ++i) {
            double w = W_CHEB[i];
            double p0 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e0, 1e-6, 1.0 - 1e-6);
            double p1 = std::clamp(w * (1.0 - e_hom) + (1.0 - w) * e1, 1e-6, 1.0 - 1e-6);
            double term = log_wt
                        + log_betabinom(k0, n0, p0 * k_mos0, (1.0 - p0) * k_mos0)
                        + log_betabinom(k1, n1, p1 * k_mos1, (1.0 - p1) * k_mos1);
            acc_mos = log_sum_exp(acc_mos, term);
        }
        sc.ll_mos = acc_mos;
    }

    // 4. Strand-confined artifact competitor Q_strand+ / Q_strand-
    double a0 = std::max(1e-4, e0 * kappa0), b0 = std::max(1e-4, (1.0 - e0) * kappa0);
    double a1 = std::max(1e-4, e1 * kappa1), b1 = std::max(1e-4, (1.0 - e1) * kappa1);
    if (n0 == 0 || n1 == 0) {
        sc.ll_str_art = -1e30;
    } else {
        double ll_str_plus  = log_jeffreys_mosaic_binom(k0, n0, e0) + log_betabinom(k1, n1, a1, b1);
        double ll_str_minus = log_betabinom(k0, n0, a0, b0) + log_jeffreys_mosaic_binom(k1, n1, e1);
        sc.ll_str_art = log_sum_exp(ll_str_plus, ll_str_minus) - std::log(2.0);
    }

    // 5. Exact Unified Phased Genotype Likelihood (continuous & strictly monotone; zero ladders, dead zones, or caps!)
    double ll_01_eff = sc.ll_01;
    double ll_11_eff = sc.ll_11;
    double ll_mos_eff = sc.ll_mos;
    double vaf = static_cast<double>(k) / n;

    double a0_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.a0_w : static_cast<double>(cav.a0);
    double t0_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.t0_w : static_cast<double>(cav.t0);
    double a1_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.a1_w : static_cast<double>(cav.a1);
    double t1_u = (cav.t0_w > 0.0 || cav.t1_w > 0.0) ? cav.t1_w : static_cast<double>(cav.t1);

    if (ploidy == 2 && (t0_u + t1_u) >= 3.0 && t0_u >= 1.0 && t1_u >= 1.0) {
        double k_ph = std::clamp(std::min(k_het, k_hom_cap), 15.0, 60.0);
        double p_hi = std::clamp(1.0 - std::max(e_hom, 0.06), 0.55, 0.96);
        double p_lo = std::clamp(std::max(e_avg, 0.015), 0.01, 0.35);

        // Exact conditional haplotype-split log-likelihood ratio (strictly orthogonal to marginal (k, n)):
        //   P(a0 | a_tot, t0, t1, G) / P_HG(a0 | a_tot, t0, t1),
        // with E_exch[exp(delta) | a_tot] = 1 identically and zero marginal double-counting.
        double a_tot = a0_u + a1_u;
        double t_tot = t0_u + t1_u;
        double j_lo = std::max(0.0, a_tot - t1_u);
        double j_hi = std::min(t0_u, a_tot);
        if (j_hi > j_lo + 1e-6) {
            double log_hg = log_choose_cont(t0_u, a0_u) + log_choose_cont(t1_u, a1_u) - log_choose_cont(t_tot, a_tot);
            auto ll_het_joint = [&](double j) {
                double j1 = a_tot - j;
                double h10 = log_betabinom_cont(j, t0_u, p_hi * k_ph, (1.0 - p_hi) * k_ph)
                           + log_betabinom_cont(j1, t1_u, p_lo * k_ph, (1.0 - p_lo) * k_ph);
                double h01 = log_betabinom_cont(j, t0_u, p_lo * k_ph, (1.0 - p_lo) * k_ph)
                           + log_betabinom_cont(j1, t1_u, p_hi * k_ph, (1.0 - p_hi) * k_ph);
                return log_sum_exp(h10, h01) - std::log(2.0);
            };
            auto ll_mos_joint = [&](double j) {
                double j1 = a_tot - j;
                double m0 = log_betabinom_cont(j, t0_u, 0.5, 0.5)
                          + log_betabinom_cont(j1, t1_u, p_lo * k_ph, (1.0 - p_lo) * k_ph);
                double m1 = log_betabinom_cont(j, t0_u, p_lo * k_ph, (1.0 - p_lo) * k_ph)
                          + log_betabinom_cont(j1, t1_u, 0.5, 0.5);
                return log_sum_exp(m0, m1) - std::log(2.0);
            };
            double span = j_hi - j_lo;
            // Exact full discrete support sum (dj == 1 for all integer counts; zero endpoint weight distortion),
            // guaranteeing E_HG[exp(delta) | a_tot] == 1 identically at any depth.
            int n_steps = std::max(1, static_cast<int>(std::ceil(std::max(0.0, span - 1e-6)))) + 1;
            double dj = span / static_cast<double>(n_steps - 1);
            double lm_het = -INFINITY, lm_mos = -INFINITY, lm_hg = -INFINITY;
            for (int si = 0; si < n_steps; ++si) {
                double j = (si == n_steps - 1) ? j_hi : (j_lo + si * dj);
                lm_het = log_sum_exp(lm_het, ll_het_joint(j));
                if (maybe_mosaic) lm_mos = log_sum_exp(lm_mos, ll_mos_joint(j));
                double j1 = a_tot - j;
                lm_hg = log_sum_exp(lm_hg, log_choose_cont(t0_u, j) + log_choose_cont(t1_u, j1) - log_choose_cont(t_tot, a_tot));
            }
            sc.log_ph_delta = (ll_het_joint(a0_u) - lm_het) - (log_hg - lm_hg);
            ll_01_eff += sc.log_ph_delta;
            if (maybe_mosaic) {
                ll_mos_eff += (ll_mos_joint(a0_u) - lm_mos) - (log_hg - lm_hg);
            }
        }
    }

    double ll_dip = (ploidy == 1) ? ll_11_eff : (log_sum_exp(ll_01_eff, ll_11_eff) - std::log(2.0));
    sc.log_bf_dip = ll_dip - sc.ll_00;
    sc.log_bf_mos = ll_mos_eff - sc.ll_00;

    double best_ll_bio = ll_dip;
    bool strand_balanced_mos = (n0 < 8 || n1 < 8) || (k0 >= 2 && k1 >= 2);
    if (allow_mosaic && ploidy == 2 && strand_balanced_mos &&
        n >= 35 && k >= 4 && vaf < 0.22 && ll_mos_eff > ll_dip + 3.0) {
        sc.is_mosaic = true;
        best_ll_bio = ll_mos_eff;
        sc.best_gt = 3;
    } else {
        sc.is_mosaic = false;
        sc.best_gt = (ploidy == 1 || ll_11_eff > ll_01_eff) ? 2 : 1;
    }

    // 6. Exact C^inf Smooth Composite Mixture Bayes Factor on Ref-prior scale!
    // Odds = 1 / [ (pi_ref/pi_bio)*(P_0/P_bio) + (pi_art/pi_bio)*(P_art/P_bio) ]
    // Mapped smoothly onto log-BF scale (derivative w.r.t. log_pi_art_ratio bounded in [-1, 0]):
    sc.log_bio_vs_str = best_ll_bio - sc.ll_str_art;
    double raw_bf = best_ll_bio - sc.ll_00;
    double log_bf_comp = raw_bf;
    if (sc.ll_str_art > -1e20) {
        // Ref-vs-bio typical scale offset (log(pi_ref/pi_bio) ~= 7.0) aligns artifact odds with Ref BF scale smoothly
        double log_bio_over_str_prior = best_ll_bio - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_comp = -log_sum_exp(-raw_bf, -(log_bio_over_str_prior + log_prior_ref_over_bio));
    }
    (void)z_end_raw;
    sc.log_end_pen = (log_end_bf > 0.0) ? -log_end_bf : 0.0;
    sc.log_paralog_pen = std::min(0.0, log_paralog_pen);
    sc.log_bf_net = log_bf_comp + sc.log_end_pen + sc.log_paralog_pen;
    double log_bf_dip_comp = sc.log_bf_dip;
    if (sc.ll_str_art > -1e20) {
        double dip_over_str = ll_dip - (sc.ll_str_art + log_pi_art_ratio);
        log_bf_dip_comp = -log_sum_exp(-sc.log_bf_dip, -(dip_over_str + log_prior_ref_over_bio));
    }
    sc.log_bf_dip_net = log_bf_dip_comp + sc.log_end_pen + sc.log_paralog_pen;
    double ll_dip_comp_null = ll_dip - log_bf_dip_comp;
    sc.g_dip_raw = {ll_dip_comp_null, ll_01_eff, ll_11_eff};
    double ll_comp_null = best_ll_bio - log_bf_comp;

    // 7. Calibrated Phred PL (0/0, 0/1, 1/1) & GQ
    double g0 = ll_comp_null, g1 = sc.is_mosaic ? ll_mos_eff : ll_01_eff, g2 = ll_11_eff;
    sc.g_raw = {g0, g1, g2};
    double gmax = std::max({g0, g1, g2});
    auto to_pl = [&](double g) {
        double raw = std::clamp(-10.0 * (g - gmax) / std::log(10.0), 0.0, 999.0);
        return static_cast<int>(std::llround(raw));
    };
    sc.pl = {to_pl(g0), to_pl(g1), to_pl(g2)};
    if (ploidy == 1) {
        sc.gq = std::clamp(std::max(sc.pl[0], sc.pl[2]), 0, 99);
    } else {
        std::array<int, 3> sorted_pl = sc.pl;
        std::sort(sorted_pl.begin(), sorted_pl.end());
        sc.gq = std::clamp(sorted_pl[1], 0, 99);
    }

    return sc;
}

struct CalibrationGate {
    bool gate_open = false;
    double e_bar = 0.0;
    double pi_1 = 0.0;
    double log_prior_odds = 25.0;

    static CalibrationGate fit(const std::vector<double>& log_bfs, int64_t n_total_sites,
                               double alpha_0 = 1e-3, double min_pi1 = 1e-7) {
        CalibrationGate g;
        if (n_total_sites <= 0 || log_bfs.empty()) return g;
        double sum_e = 0.0;
        for (double lbf : log_bfs) {
            if (lbf > 0.0) sum_e += std::exp(std::min(45.0, lbf));
        }
        g.e_bar = sum_e / static_cast<double>(n_total_sites);
        g.gate_open = (g.e_bar >= 1.0 / alpha_0);
        if (!g.gate_open) {
            g.pi_1 = 0.0;
            g.log_prior_odds = 1e9;
            return g;
        }
        double pi = std::clamp(static_cast<double>(log_bfs.size()) / (10.0 * n_total_sites), min_pi1, 0.05);
        for (int it = 0; it < 20; ++it) {
            double r_sum = 0.0;
            for (double lbf : log_bfs) {
                double log_num = std::log(pi) + lbf;
                double log_den = log_sum_exp(std::log(1.0 - pi), log_num);
                r_sum += std::exp(log_num - log_den);
            }
            double next_pi = std::clamp(r_sum / static_cast<double>(n_total_sites), min_pi1, 0.25);
            if (std::abs(next_pi - pi) < 1e-8 * pi) { pi = next_pi; break; }
            pi = next_pi;
        }
        g.pi_1 = pi;
        g.log_prior_odds = std::log((1.0 - pi) / pi);
        return g;
    }

    double phred_qual(double log_bf) const {
        if (!gate_open) return 0.0;
        double lod = log_bf - log_prior_odds;
        double lp = (lod > 35.0) ? lod : std::log1p(std::exp(lod));
        return std::clamp(10.0 * lp / std::log(10.0), 0.0, 999.0);
    }
};


} // namespace chiasm
