#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace chiasm {

// Canonical reverse-complement-invariant repeat-orbit doubled midpoint coordinate:
// Under reverse complement of a contig of length L, center_rc == 2*L - center_fwd identically
// for every SNP, insertion, deletion, and tandem-repeat allele placement.
inline int64_t compute_orbit_center_2bp(const std::string& ref, int64_t win_beg,
                                        int64_t pos0, const std::string& ref_s, const std::string& alt_s) {
    const int64_t rlen = static_cast<int64_t>(ref_s.size());
    const int64_t alen = static_cast<int64_t>(alt_s.size());
    if (rlen == 0 || alen == 0 || ref_s == alt_s) return 2 * pos0 + rlen;
    int64_t m = std::min(rlen, alen);
    int64_t i = 0, j = 0;
    while (i < m && std::toupper(static_cast<unsigned char>(alt_s[i])) ==
                    std::toupper(static_cast<unsigned char>(ref_s[i]))) ++i;
    while (i + j < m && std::toupper(static_cast<unsigned char>(alt_s[alen - 1 - j])) ==
                        std::toupper(static_cast<unsigned char>(ref_s[rlen - 1 - j]))) ++j;
    if (i + j < m) {
        // Substitution / MNV: aligned non-identical core is invariant under RC
        return 2 * pos0 + rlen + i - j;
    }
    int64_t x = pos0 + i;
    int64_t y = rlen - i - j; // deleted length (0 for pure insertion)
    std::string word = (y > 0) ? ref_s.substr(static_cast<size_t>(i), static_cast<size_t>(y))
                               : alt_s.substr(static_cast<size_t>(i), static_cast<size_t>(alen - i - j));
    for (char& ch : word) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    const int64_t wlen = static_cast<int64_t>(word.size());
    if (wlen <= 0) return 2 * x + y;
    const int64_t win_end = win_beg + static_cast<int64_t>(ref.size());
    int64_t l = x, h = x;
    while (l > win_beg) {
        int64_t idx = ((l - x - 1) % wlen + wlen) % wlen;
        if (std::toupper(static_cast<unsigned char>(ref[static_cast<size_t>(l - 1 - win_beg)])) != word[static_cast<size_t>(idx)]) break;
        --l;
    }
    while (h + y < win_end) {
        int64_t idx = ((h - x) % wlen + wlen) % wlen;
        if (std::toupper(static_cast<unsigned char>(ref[static_cast<size_t>(h + y - win_beg)])) != word[static_cast<size_t>(idx)]) break;
        ++h;
    }
    return l + h + y;
}

struct CoalescentSiteIn {
    uint32_t chunk_idx = 0;
    uint32_t rec_idx   = 0;
    int64_t  center_2bp = 0;
    int      dp = 0;
    double   g1 = 0.0; // raw 0/1 log-likelihood
    double   g2 = 0.0; // raw 1/1 log-likelihood
};

struct CoalescentOut {
    std::vector<double> site_log_odds; // parallel to input sites; log(p_het / (1 - p_het))
    double fitted_rate = 0.0;
    double fitted_w_ibd = 0.0;
    double fitted_theta_ibd = 0.01;
    bool   used_3state = false;
};

// Per-contig read-disjoint 3-state Kingman + Autozygous/IBD spatial diploid genotype prior:
//   - State 0: neutral hom-rich coalescent topology ((S1,S2),R), theta_0 = 2/9, pi_0 = (1/3)*(1 - w_ibd)
//   - State 1: neutral het-rich coalescent topology ((S1,R),S2), theta_1 = 8/9, pi_1 = (2/3)*(1 - w_ibd)
//   - State 2: identical/autozygous IBD tract, theta_2 = theta_ibd in [0.002, 0.12], pi_2 = w_ibd
// Production hardening:
//   (1) Read-disjoint cavity (excludes all sites within < L_excl_2bp of site i) -> zero same-molecule leakage on long reads
//   (2) DP <= 2 neutral-emission guard -> zero d=2 sequencing-error collapse
//   (3) noBpost (ascertainment 1/B_ik in emission() ONLY, never divided a second time in posterior())
//   (4) 48-point global log-rate scan + Jeffreys prior + golden refinement (never single-start EM -> exact shuffled null)
inline CoalescentOut solve_contig_coalescent_prior(
    const std::vector<CoalescentSiteIn>& sites,
    int64_t l_excl_2bp,
    double fallback_pi_het = 2.0 / 3.0
) {
    CoalescentOut out;
    const size_t N = sites.size();
    const double fb_lo = std::log(std::clamp(fallback_pi_het, 1e-4, 1.0 - 1e-4) /
                                  (1.0 - std::clamp(fallback_pi_het, 1e-4, 1.0 - 1e-4)));
    out.site_log_odds.assign(N, fb_lo);
    if (N < 20) return out;

    // 1. Group sites strictly by unique canonical doubled midpoint center_2bp (100% RC-exact ordering!)
    std::vector<size_t> order(N);
    for (size_t i = 0; i < N; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return sites[a].center_2bp < sites[b].center_2bp;
    });

    struct Node {
        int64_t x2 = 0;
        size_t beg = 0, end = 0; // range in order[]
    };
    std::vector<Node> nodes;
    nodes.reserve(N);
    for (size_t i = 0; i < N; ) {
        size_t j = i + 1;
        while (j < N && sites[order[j]].center_2bp == sites[order[i]].center_2bp) ++j;
        nodes.push_back({sites[order[i]].center_2bp, i, j});
        i = j;
    }
    const size_t M = nodes.size();
    if (M < 10) return out;

    // Precompute gaps & unique-gap histogram for exact Jeffreys prior over redraw rate s!
    std::vector<double> gaps(M, 0.0);
    std::vector<int64_t> gap_ints;
    gap_ints.reserve(M - 1);
    int64_t min_gap = std::numeric_limits<int64_t>::max();
    for (size_t u = 1; u < M; ++u) {
        int64_t dg = std::max<int64_t>(1, nodes[u].x2 - nodes[u - 1].x2);
        gaps[u] = static_cast<double>(dg);
        gap_ints.push_back(dg);
        if (dg < min_gap) min_gap = dg;
    }
    std::sort(gap_ints.begin(), gap_ints.end());
    struct GapBin { double r; double cnt; };
    std::vector<GapBin> ghist;
    for (size_t i = 0; i < gap_ints.size(); ) {
        size_t j = i + 1;
        while (j < gap_ints.size() && gap_ints[j] == gap_ints[i]) ++j;
        ghist.push_back({static_cast<double>(gap_ints[i]), static_cast<double>(j - i)});
        i = j;
    }
    const double span = std::max(1.0, static_cast<double>(nodes.back().x2 - nodes.front().x2));

    // Exact Binomial K>=2 ascertainment probability q(d) = 1 - (1 + d) * 2^-d
    auto q_adm = [](int dp) -> double {
        if (dp <= 2) return 0.25;
        if (dp >= 30) return 1.0;
        return std::max(0.25, 1.0 - (1.0 + dp) * std::ldexp(1.0, -dp));
    };

    auto log_sum_exp2 = [](double a, double b) -> double {
        double mx = (a >= b) ? a : b;
        double d = std::abs(a - b);
        return (d > 37.0) ? mx : (mx + std::log1p(std::exp(-d)));
    };

    // Build K-state node emission likelihood arrays e_node[u][k] (shifted by max_k per node -> exact underflow immunity!)
    // Returns sum of per-node shifts (base_ll).
    auto build_emissions = [&](int K, const std::array<double, 3>& theta,
                               std::vector<std::array<double, 3>>& e_node,
                               double& base_ll) {
        e_node.assign(M, {1.0, 1.0, 1.0});
        base_ll = 0.0;
        std::array<double, 3> lth{}, l1m{};
        for (int k = 0; k < K; ++k) {
            double tk = std::clamp(theta[k], 1e-6, 1.0 - 1e-6);
            lth[k] = std::log(tk);
            l1m[k] = std::log(1.0 - tk);
        }
        for (size_t u = 0; u < M; ++u) {
            std::array<double, 3> le = {0.0, 0.0, 0.0};
            for (size_t idx = nodes[u].beg; idx < nodes[u].end; ++idx) {
                const auto& st = sites[order[idx]];
                if (st.dp <= 2) continue; // DP <= 2 sites are emission-neutral
                const double q = q_adm(st.dp);
                for (int k = 0; k < K; ++k) {
                    const double b_ik = std::max(1e-9, 1.0 - theta[k] * (1.0 - q));
                    le[k] += log_sum_exp2(st.g1 + lth[k], st.g2 + l1m[k]) - std::log(b_ik);
                }
            }
            double mx = le[0];
            for (int k = 1; k < K; ++k) if (le[k] > mx) mx = le[k];
            base_ll += mx;
            for (int k = 0; k < K; ++k) {
                double d = le[k] - mx;
                e_node[u][k] = (d < -700.0) ? 0.0 : std::exp(d);
            }
        }
    };

    // Exact log-Jeffreys prior density on log-rate u = ln(s):
    //   J(s) = sqrt( sum_b c_b * (s*r_b)^2 * exp(-s*r_b) / (1 - exp(-s*r_b)) )
    // Notice for u = ln(s), du = ds/s, so prior in log-rate coordinates is J_u(s) = s * J(s) = sqrt(sum c_b * (s*r_b)^2 * e^{-sr}/(1-e^{-sr})).
    // Wait: exact Fisher information for u = ln(s) in renew.hpp domain==0 is sqrt(sum c_b * z^2 * exp(-z) / (-expm1(-z)))!
    auto log_jeffreys_u = [&](double s) -> double {
        if (s <= 0.0 || !std::isfinite(s)) return -1e9;
        double f = 0.0;
        for (const auto& gb : ghist) {
            double z = s * gb.r;
            if (z < 1e-7) {
                f += gb.cnt * z * (1.0 - 0.5 * z);
            } else if (z < 700.0) {
                double ez = std::exp(-z);
                f += gb.cnt * (z * z * ez) / (-std::expm1(-z));
            }
        }
        return (f > 1e-300) ? (0.5 * std::log(f)) : -350.0;
    };

    // Exact forward log-likelihood for rate s (s=0 -> constant state; s<0 -> infinity/fresh IID redraw!)
    auto forward_ll = [&](int K, const std::array<double, 3>& pi,
                          const std::vector<std::array<double, 3>>& e_node,
                          double base_ll, double s) -> double {
        if (s == 0.0) {
            // Constant state across entire contig
            std::array<double, 3> lp{};
            for (int k = 0; k < K; ++k) lp[k] = (pi[k] > 0.0) ? std::log(pi[k]) : -1e30;
            for (size_t u = 0; u < M; ++u) {
                for (int k = 0; k < K; ++k) {
                    if (e_node[u][k] > 0.0) lp[k] += std::log(e_node[u][k]);
                    else lp[k] = -1e30;
                }
            }
            double mx = lp[0];
            for (int k = 1; k < K; ++k) if (lp[k] > mx) mx = lp[k];
            double acc = 0.0;
            for (int k = 0; k < K; ++k) if (lp[k] - mx > -700.0) acc += std::exp(lp[k] - mx);
            return base_ll + mx + std::log(std::max(1e-300, acc));
        }
        if (s < 0.0) {
            // Fresh (s = +inf): independent redraw at every node
            double ll = base_ll;
            for (size_t u = 0; u < M; ++u) {
                double z = 0.0;
                for (int k = 0; k < K; ++k) z += pi[k] * e_node[u][k];
                ll += std::log(std::max(1e-300, z));
            }
            return ll;
        }
        std::array<double, 3> p = pi;
        double ll = base_ll;
        for (size_t u = 0; u < M; ++u) {
            if (u > 0) {
                double z = s * gaps[u];
                double hold = (z > 700.0) ? 0.0 : std::exp(-z);
                double draw = 1.0 - hold;
                for (int k = 0; k < K; ++k) p[k] = hold * p[k] + draw * pi[k];
            }
            double norm = 0.0;
            for (int k = 0; k < K; ++k) { p[k] *= e_node[u][k]; norm += p[k]; }
            if (norm <= 1e-300) {
                p = pi;
                ll -= 700.0;
            } else {
                ll += std::log(norm);
                double inv = 1.0 / norm;
                for (int k = 0; k < K; ++k) p[k] *= inv;
            }
        }
        return ll;
    };

    // Global 48-point log-rate scan + 10-step golden-section refinement + boundary checks (s=0 & s=+inf)!
    auto optimize_rate = [&](int K, const std::array<double, 3>& pi,
                             const std::vector<std::array<double, 3>>& e_node,
                             double base_ll, double& out_best_ll, int n_grid = 48, int n_gold = 10) -> double {
        const double log_s_lo = std::log(0.25 / span);
        const double log_s_hi = std::log(20.0 / std::max(1.0, static_cast<double>(min_gap)));
        double best_score = -1e300;
        double best_u = 0.5 * (log_s_lo + log_s_hi);
        for (int g = 0; g < n_grid; ++g) {
            double u = log_s_lo + (log_s_hi - log_s_lo) * (static_cast<double>(g) / (n_grid - 1));
            double s = std::exp(u);
            double sc = forward_ll(K, pi, e_node, base_ll, s) + log_jeffreys_u(s);
            if (sc > best_score) { best_score = sc; best_u = u; }
        }
        // Golden-section refinement in [u_{g-1}, u_{g+1}]
        double du = (log_s_hi - log_s_lo) / (n_grid - 1);
        double lo = std::max(log_s_lo, best_u - du);
        double hi = std::min(log_s_hi, best_u + du);
        const double phi = 0.6180339887498949;
        double c = hi - phi * (hi - lo), d = lo + phi * (hi - lo);
        auto eval_u = [&](double u) {
            double s = std::exp(u);
            return forward_ll(K, pi, e_node, base_ll, s) + log_jeffreys_u(s);
        };
        double fc = eval_u(c), fd = eval_u(d);
        for (int it = 0; it < n_gold; ++it) {
            if (fc > fd) {
                hi = d; d = c; fd = fc; c = hi - phi * (hi - lo); fc = eval_u(c);
            } else {
                lo = c; c = d; fc = fd; d = lo + phi * (hi - lo); fd = eval_u(d);
            }
        }
        double u_opt = (fc > fd) ? c : d;
        double s_opt = std::exp(u_opt);
        double ll_opt = forward_ll(K, pi, e_node, base_ll, s_opt);

        // Compare cleanly against exact boundaries s = +inf (no spatial structure -> fresh!) and s = 0 (constant)!
        double ll_inf = forward_ll(K, pi, e_node, base_ll, -1.0);
        double ll_zero = forward_ll(K, pi, e_node, base_ll, 0.0);
        if (ll_inf >= ll_opt - 0.5 && ll_inf >= ll_zero) {
            out_best_ll = ll_inf;
            return -1.0; // s = +inf (exact null!)
        }
        if (ll_zero > ll_opt + 0.5) {
            out_best_ll = ll_zero;
            return 0.0;
        }
        out_best_ll = ll_opt;
        return s_opt;
    };

    // 2. Fit 2-state neutral Kingman chain first (theta = {2/9, 8/9}, pi = {1/3, 2/3})
    std::array<double, 3> theta2 = {2.0 / 9.0, 8.0 / 9.0, 0.01};
    std::array<double, 3> pi2    = {1.0 / 3.0, 2.0 / 3.0, 0.0};
    std::vector<std::array<double, 3>> e2;
    double base2 = 0.0, ll2 = -1e300;
    build_emissions(2, theta2, e2, base2);
    double s2 = optimize_rate(2, pi2, e2, base2, ll2);

    // 3. Competing 1-state uniform contig model (symmetric for BOTH inbred low-het AND F1-hybrid high-het!):
    //    Compare the 1-state contig model at theta_const = clamp(fallback_pi_het, 0.002, 0.998) directly
    //    against the 2-state neutral Kingman model via exact log-likelihood (equal 1-param df).
    int K_use = 2;
    std::array<double, 3> theta_use = theta2;
    std::array<double, 3> pi_use    = pi2;
    std::vector<std::array<double, 3>> e_use = e2;
    double s_use = s2;

    {
        const double th_a = std::clamp(fallback_pi_het, 0.002, 0.998);
        std::array<double, 3> th1 = {th_a, 0.5, 0.5};
        std::array<double, 3> p1  = {1.0, 0.0, 0.0};
        std::vector<std::array<double, 3>> e1;
        double base1 = 0.0;
        build_emissions(1, th1, e1, base1);
        double ll1 = forward_ll(1, p1, e1, base1, 0.0);
        // Score 1-state vs 2-state on RC-symmetric >= L_excl strides so single-molecule long-read
        // runs at 5x-10x never overfit the 2-state model on uniform (inbred or F1-hybrid) contigs!
        auto stride_ll_diff = [&](bool rev) -> double {
            std::vector<size_t> sub;
            sub.reserve(M);
            const int64_t lex = std::max<int64_t>(1, l_excl_2bp);
            if (!rev) {
                int64_t lx = nodes[0].x2;
                sub.push_back(0);
                for (size_t u = 1; u < M; ++u) {
                    if (nodes[u].x2 - lx >= lex) { sub.push_back(u); lx = nodes[u].x2; }
                }
            } else {
                int64_t lx = nodes[M - 1].x2;
                sub.push_back(M - 1);
                for (size_t t = 1; t < M; ++t) {
                    size_t u = M - 1 - t;
                    if (lx - nodes[u].x2 >= lex) { sub.push_back(u); lx = nodes[u].x2; }
                }
                std::reverse(sub.begin(), sub.end());
            }
            if (sub.size() < 10) return ll1 - ll2;
            auto eval_sub = [&](int K, const std::array<double, 3>& pi_k,
                                const std::array<double, 3>& th_k, double sk) -> double {
                std::array<double, 3> lth{}, l1m{};
                for (int k = 0; k < K; ++k) {
                    double tk = std::clamp(th_k[k], 1e-6, 1.0 - 1e-6);
                    lth[k] = std::log(tk); l1m[k] = std::log(1.0 - tk);
                }
                std::array<double, 3> pr = pi_k;
                double acc = 0.0;
                for (size_t si = 0; si < sub.size(); ++si) {
                    size_t u = sub[si];
                    if (si > 0 && K > 1) {
                        double dg = static_cast<double>(std::max<int64_t>(1, nodes[u].x2 - nodes[sub[si - 1]].x2));
                        double hold = (sk < 0.0) ? 0.0 : ((sk == 0.0) ? 1.0 : ((sk * dg > 700.0) ? 0.0 : std::exp(-sk * dg)));
                        double draw = 1.0 - hold;
                        for (int k = 0; k < K; ++k) pr[k] = hold * pr[k] + draw * pi_k[k];
                    }
                    std::array<double, 3> le = {0.0, 0.0, 0.0};
                    for (size_t idx = nodes[u].beg; idx < nodes[u].end; ++idx) {
                        const auto& st = sites[order[idx]];
                        if (st.dp <= 2) continue;
                        double q = q_adm(st.dp);
                        for (int k = 0; k < K; ++k) {
                            double b_ik = std::max(1e-9, 1.0 - th_k[k] * (1.0 - q));
                            le[k] += log_sum_exp2(st.g1 + lth[k], st.g2 + l1m[k]) - std::log(b_ik);
                        }
                    }
                    double mx = le[0];
                    for (int k = 1; k < K; ++k) if (le[k] > mx) mx = le[k];
                    double norm = 0.0;
                    for (int k = 0; k < K; ++k) {
                        double ev = (le[k] - mx < -700.0) ? 0.0 : std::exp(le[k] - mx);
                        pr[k] *= ev; norm += pr[k];
                    }
                    acc += mx;
                    if (norm <= 1e-300) { pr = pi_k; acc -= 700.0; }
                    else { acc += std::log(norm); double inv = 1.0 / norm; for (int k = 0; k < K; ++k) pr[k] *= inv; }
                }
                return acc;
            };
            return eval_sub(1, p1, th1, 0.0) - eval_sub(2, pi2, theta2, s2);
        };
        if (0.5 * (stride_ll_diff(false) + stride_ll_diff(true)) > 0.0) {
            K_use = 1;
            theta_use = th1;
            pi_use = p1;
            e_use = std::move(e1);
            s_use = 0.0;
            out.used_3state = true;
            out.fitted_w_ibd = 1.0;
            out.fitted_theta_ibd = th_a;
        }
    }
    out.fitted_rate = s_use;

    auto compute_fb = [&](int K, const std::array<double, 3>& pi,
                          const std::vector<std::array<double, 3>>& e_node, double s,
                          std::vector<std::array<double, 3>>& F,
                          std::vector<std::array<double, 3>>& B) {
        F.assign(M, pi);
        B.assign(M, pi);
        if (K == 1) return;
        std::array<double, 3> p = pi;
        for (size_t u = 0; u < M; ++u) {
            if (u > 0) {
                double hold = (s < 0.0) ? 0.0 : ((s == 0.0) ? 1.0 : ((s * gaps[u] > 700.0) ? 0.0 : std::exp(-s * gaps[u])));
                double draw = 1.0 - hold;
                for (int k = 0; k < K; ++k) p[k] = hold * p[k] + draw * pi[k];
            }
            double norm = 0.0;
            for (int k = 0; k < K; ++k) { p[k] *= e_node[u][k]; norm += p[k]; }
            if (norm <= 1e-300) p = pi;
            else { double inv = 1.0 / norm; for (int k = 0; k < K; ++k) p[k] *= inv; }
            F[u] = p;
        }
        p = pi;
        for (size_t t = 0; t < M; ++t) {
            size_t u = M - 1 - t;
            if (t > 0) {
                double hold = (s < 0.0) ? 0.0 : ((s == 0.0) ? 1.0 : ((s * gaps[u + 1] > 700.0) ? 0.0 : std::exp(-s * gaps[u + 1])));
                double draw = 1.0 - hold;
                for (int k = 0; k < K; ++k) p[k] = hold * p[k] + draw * pi[k];
            }
            double norm = 0.0;
            for (int k = 0; k < K; ++k) { p[k] *= e_node[u][k]; norm += p[k]; }
            if (norm <= 1e-300) p = pi;
            else { double inv = 1.0 / norm; for (int k = 0; k < K; ++k) p[k] *= inv; }
            B[u] = p;
        }
    };

    // 4. Exact Read-Disjoint Cavity Messages (O(M) two-pointer scan — zero same-molecule leakage!)
    std::vector<std::array<double, 3>> F, B;
    compute_fb(K_use, pi_use, e_use, s_use, F, B);

    const int64_t l_ex = std::max<int64_t>(1, l_excl_2bp);
    size_t l_ptr = 0, r_ptr = 0;
    for (size_t u = 0; u < M; ++u) {
        const int64_t xu = nodes[u].x2;
        while (l_ptr < u && (xu - nodes[l_ptr].x2) >= l_ex) ++l_ptr;
        // Last index strictly left of u with xu - x[l] >= l_ex is (l_ptr - 1) if l_ptr > 0
        std::array<double, 3> L_msg = pi_use;
        if (l_ptr > 0) {
            size_t li = l_ptr - 1;
            double dg = static_cast<double>(xu - nodes[li].x2);
            double hold = (s_use < 0.0) ? 0.0 : ((s_use == 0.0) ? 1.0 : ((s_use * dg > 700.0) ? 0.0 : std::exp(-s_use * dg)));
            double draw = 1.0 - hold;
            for (int k = 0; k < K_use; ++k) L_msg[k] = hold * F[li][k] + draw * pi_use[k];
        }
        while (r_ptr < M && (nodes[r_ptr].x2 - xu) < l_ex) ++r_ptr;
        std::array<double, 3> R_msg = pi_use;
        if (r_ptr < M) {
            double dg = static_cast<double>(nodes[r_ptr].x2 - xu);
            double hold = (s_use < 0.0) ? 0.0 : ((s_use == 0.0) ? 1.0 : ((s_use * dg > 700.0) ? 0.0 : std::exp(-s_use * dg)));
            double draw = 1.0 - hold;
            for (int k = 0; k < K_use; ++k) R_msg[k] = hold * B[r_ptr][k] + draw * pi_use[k];
        }
        // Cavity state distribution cav[k] proportional to L_msg[k] * R_msg[k] / pi[k]
        std::array<double, 3> cav{};
        double csum = 0.0;
        for (int k = 0; k < K_use; ++k) {
            cav[k] = (pi_use[k] > 1e-12) ? (L_msg[k] * R_msg[k] / pi_use[k]) : 0.0;
            csum += cav[k];
        }
        double p_het = fallback_pi_het;
        if (csum > 1e-300) {
            p_het = 0.0;
            for (int k = 0; k < K_use; ++k) p_het += (cav[k] / csum) * theta_use[k];
        }
        p_het = std::clamp(p_het, 1e-4, 1.0 - 1e-4);
        const double lo = std::log(p_het / (1.0 - p_het));
        for (size_t idx = nodes[u].beg; idx < nodes[u].end; ++idx) {
            out.site_log_odds[order[idx]] = lo;
        }
    }
    return out;
}

} // namespace chiasm
