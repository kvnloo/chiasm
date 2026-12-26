#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <vector>
#include "stats.hpp"

namespace chiasm {

// Sparse bipartite read-locus factor graph for Leave-One-Locus-Out Cavity Belief Propagation
struct PhaseObservation {
    uint32_t read_idx;  // compact read/template index in chunk
    uint32_t locus_idx; // compact candidate-locus index in chunk
    float llr;          // log P(read | Alt) - log P(read | Ref)
    uint8_t strand;     // 0=+, 1=-
    uint8_t is_alt;     // 1 if read supports alt allele, 0 if ref
};

struct CavityResult {
    struct LocusCavity {
        int a0 = 0, t0 = 0, a1 = 0, t1 = 0;
        double a0_w = 0.0, t0_w = 0.0, a1_w = 0.0, t1_w = 0.0;
        int a0_s0 = 0, t0_s0 = 0, a0_s1 = 0, t0_s1 = 0;
        int a1_s0 = 0, t1_s0 = 0, a1_s1 = 0, t1_s1 = 0;
        double log_cav_het = 0.0;
        double log_cav_mos = 0.0;
        bool within_hap_strand_ok = true;
        int8_t phase = 0;    // +1 => 1|0 (alt on H0), -1 => 0|1 (alt on H1), 0 => unphased
        int64_t ps_id = -1;  // phase block anchor position (1-based)

    };
    std::vector<LocusCavity> loci;
    std::vector<float> read_p_h0;
    std::vector<int64_t> read_ps_id;
};

inline CavityResult run_cavity_bp(
    uint32_t n_reads,
    uint32_t n_loci,
    const std::vector<int64_t>& locus_pos,
    const std::vector<uint8_t>& is_anchor_het,
    const std::vector<PhaseObservation>& obs
) {
    CavityResult res;
    res.loci.resize(n_loci);
    res.read_p_h0.assign(n_reads, 0.5f);
    res.read_ps_id.assign(n_reads, -1);
    if (n_reads == 0 || n_loci == 0 || obs.empty()) return res;

    std::vector<std::vector<uint32_t>> read_adj(n_reads);
    std::vector<std::vector<uint32_t>> locus_adj(n_loci);
    for (uint32_t e = 0; e < obs.size(); ++e) {
        // The read-side adjacency is used only for anchor couplings.
        // Index eligible neighbors once instead of rescanning every
        // ordinary call on every spanning molecule for every anchor.
        if (is_anchor_het[obs[e].locus_idx] && std::abs(obs[e].llr)>=1.0)
            read_adj[obs[e].read_idx].push_back(e);
        locus_adj[obs[e].locus_idx].push_back(e);
    }

    // Connected-component seeding via BFS from anchor hets so each phase block has a single Z_2 gauge.
    std::vector<double> phi_init(n_loci, 0.0);
    std::vector<int64_t> ps_block(n_loci, -1);
    std::vector<int32_t> comp_of(n_loci, -1);
    std::vector<uint8_t> visited(n_loci, 0);
    struct Comp {
        int64_t ps_id = -1;
        uint32_t root = 0;
        std::vector<uint32_t> loci;
    };
    std::vector<Comp> comps;

    // Order-independent Maximum-Weight Spanning Forest (Kruskal) over all pairwise anchor-het
    // phasing couplings |w(u,v)| >= 3.5: completely invariant under locus index reversal (RC)!
    // Kruskal uses the signed rounded strength and the forest uses its
    // sign only. Materialize this existing sort key once per edge rather
    // than twice per comparison; all retained strengths are far from 0.
    struct AncEdge { uint32_t u, v; int64_t key; };
    std::vector<AncEdge> anc_edges;
    std::vector<double> strength(n_loci);
    std::vector<uint32_t> tag(n_loci,n_loci), touched;
    for (uint32_t u = 0; u < n_loci; ++u) {
        if (!is_anchor_het[u]) continue;
        touched.clear();
        for (uint32_t eu : locus_adj[u]) {
            uint32_t r = obs[eu].read_idx;
            double lu = obs[eu].llr;
            if (std::abs(lu) < 1.0) continue;
            for (uint32_t ev : read_adj[r]) {
                uint32_t v = obs[ev].locus_idx;
                if (v <= u) continue;
                if (tag[v]!=u) {
                    tag[v]=u;
                    strength[v]=0.;
                    touched.push_back(v);
                }
                double lv = obs[ev].llr;
                double sgn = ((lu > 0) == (lv > 0)) ? 1.0 : -1.0;
                strength[v] += sgn * std::min(std::abs(lu), std::abs(lv));
            }
        }
        // Same addition order and sorted edge emission as an ordered map.
        std::sort(touched.begin(),touched.end());
        for (auto v:touched) {
            if (std::abs(strength[v])>=3.5) anc_edges.push_back({u,v,std::llround(strength[v]*1e6)});
        }
    }
    // Precompute locus degrees for exact RC-symmetric tie-breaking (strict weak ordering guaranteed!)
    std::vector<uint32_t> anc_deg(n_loci, 0);
    for (const auto& e : anc_edges) { anc_deg[e.u]++; anc_deg[e.v]++; }
    std::sort(anc_edges.begin(), anc_edges.end(), [&](const AncEdge& a, const AncEdge& b) {
        if (std::abs(a.key)!=std::abs(b.key)) return std::abs(a.key)>std::abs(b.key);
        if (a.key!=b.key) return a.key>b.key;
        int64_t da = std::abs(locus_pos[a.v] - locus_pos[a.u]);
        int64_t db = std::abs(locus_pos[b.v] - locus_pos[b.u]);
        if (da != db) return da < db;
        uint32_t a_lo = std::min(anc_deg[a.u], anc_deg[a.v]), a_hi = std::max(anc_deg[a.u], anc_deg[a.v]);
        uint32_t b_lo = std::min(anc_deg[b.u], anc_deg[b.v]), b_hi = std::max(anc_deg[b.u], anc_deg[b.v]);
        if (a_hi != b_hi) return a_hi > b_hi;
        return a_lo > b_lo;
    });
    std::vector<uint32_t> dsu_p(n_loci);
    std::iota(dsu_p.begin(), dsu_p.end(), 0);
    auto dsu_find = [&](uint32_t x) {
        while (dsu_p[x] != x) { dsu_p[x] = dsu_p[dsu_p[x]]; x = dsu_p[x]; }
        return x;
    };
    std::vector<std::vector<std::pair<uint32_t, int64_t>>> mst_adj(n_loci);
    for (const auto& e : anc_edges) {
        uint32_t ru = dsu_find(e.u), rv = dsu_find(e.v);
        if (ru != rv) {
            dsu_p[ru] = rv;
            mst_adj[e.u].push_back({e.v, e.key});
            mst_adj[e.v].push_back({e.u, e.key});
        }
    }
    std::vector<AncEdge>().swap(anc_edges);
    for (uint32_t b0 = 0; b0 < n_loci; ++b0) {
        if (!is_anchor_het[b0] || visited[b0] || mst_adj[b0].empty()) continue;
        int64_t block_ps = locus_pos[b0] + 1;
        std::vector<uint32_t> q;
        q.push_back(b0);
        visited[b0] = 1;
        phi_init[b0] = 1.0;
        ps_block[b0] = block_ps;
        for (size_t head = 0; head < q.size(); ++head) {
            uint32_t u = q[head];
            for (const auto& nb : mst_adj[u]) {
                uint32_t v = nb.first;
                if (!visited[v]) {
                    visited[v] = 1;
                    phi_init[v] = (nb.second > 0.0) ? phi_init[u] : -phi_init[u];
                    ps_block[v] = block_ps;
                    q.push_back(v);
                }
            }
        }
        int32_t cid = static_cast<int32_t>(comps.size());
        for (uint32_t u : q) comp_of[u] = cid;
        comps.push_back({block_ps, b0, std::move(q)});
    }

    // Exact O(|E|) gauge-safe edge-message Ising BP within each connected phase block:
    //   h_{r->b} = sum_{b' in c} v_{b'->r} - v_{b->r}
    //   u_{r->b} = atanh(tanh(J_e) * tanh(h_{r->b}))
    //   H_{b->r} = sum_{r'} u_{r'->b} - u_{r->b}
    //   v_{b->r} = atanh(tanh(J_e) * tanh(H_{b->r}))
    // Distinct phase blocks never share read sums, strictly preserving independent Z_2 gauges.
    // Only anchors ever send messages, and the incoming cavity is used
    // only within its locus. Store outgoing values contiguously in the
    // original component / locus / observation order, with one scratch
    // vector per component, not two arrays the size of every observation.
    std::vector<size_t> offset(n_loci);
    std::vector<double> v_b2r;
    size_t n_messages=0;
    for(const auto& c:comps) for(uint32_t b:c.loci)n_messages+=locus_adj[b].size();
    v_b2r.reserve(n_messages);
    std::vector<double> read_sum(n_reads, 0.0);
    std::vector<uint8_t> read_mark(n_reads, 0);
    std::vector<uint32_t> touched_reads;

    // Per-read (comp_id, total_v_sum) for reads touching each component (typically 0 or 1 entry per read).
    std::vector<std::vector<std::pair<int32_t, double>>> read_comp_h(n_reads);
    std::vector<double> read_best_abs(n_reads, 0.0);

    static constexpr double TANH_CAP = 1.0 - 1e-12;
    for (int32_t cid = 0; cid < static_cast<int32_t>(comps.size()); ++cid) {
        const auto& comp = comps[cid];
        size_t start=v_b2r.size(), size=0, width=0;
        for(uint32_t b:comp.loci) {
            size+=locus_adj[b].size();width=std::max(width,locus_adj[b].size());
        }
        std::vector<double> incoming(width);
        std::vector<uint32_t> read;read.reserve(size);
        touched_reads.clear();
        // Inverse cluster-density weighting (1/n_near within +-250 bp, strictly RC-symmetric):
        // prevents correlated SV soft-clip / paralog SNP clusters from drowning out flanking independent het SNPs!
        std::vector<double> loc_inv_w(comp.loci.size(), 1.0);
        {
            std::vector<int64_t> cpos; cpos.reserve(comp.loci.size());
            for (uint32_t b : comp.loci) cpos.push_back(locus_pos[b]);
            std::sort(cpos.begin(), cpos.end());
            for (size_t bi = 0; bi < comp.loci.size(); ++bi) {
                int64_t lp = locus_pos[comp.loci[bi]];
                auto it_l = std::lower_bound(cpos.begin(), cpos.end(), lp - 250);
                auto it_r = std::upper_bound(cpos.begin(), cpos.end(), lp + 250);
                int n_near = std::max<int>(1, static_cast<int>(it_r - it_l));
                loc_inv_w[bi] = 1.0 / static_cast<double>(n_near);
            }
        }
        // Cache the edge potential and both endpoints of the existing
        // clamped transfer function, not approximations to its interior.
        struct Edge {
            double weight, lo, hi;
            static double pass(double w,double h) {
                return std::atanh(std::clamp(w*std::tanh(h),-TANH_CAP,TANH_CAP));
            }
            explicit Edge(double j):weight(std::tanh(j)),lo(pass(weight,-20.)),hi(pass(weight,20.)) {}
            double operator()(double h) const {
                if(h<=-20.)return lo;
                if(h>=20.)return hi;
                return pass(weight,h);
            }
        };
        std::vector<Edge> potential;potential.reserve(size);
        for (size_t bi = 0; bi < comp.loci.size(); ++bi) {
            uint32_t b = comp.loci[bi];
            double iw = loc_inv_w[bi];
            offset[b]=v_b2r.size();
            for (uint32_t e : locus_adj[b]) {
                read.push_back(obs[e].read_idx);
                double J_e = std::clamp(0.5 * static_cast<double>(obs[e].llr) * iw, -12.0, 12.0);
                potential.emplace_back(J_e);
                v_b2r.push_back(phi_init[b]*J_e);
                uint32_t r = obs[e].read_idx;
                if (!read_mark[r]) { read_mark[r] = 1; touched_reads.push_back(r); }
            }
        }
        auto sum=[&]{
            for(uint32_t r:touched_reads)read_sum[r]=0.;
            for(size_t i=0;i<size;++i)read_sum[read[i]]+=v_b2r[start+i];
        };
        for (int sweep = 0; sweep < 300; ++sweep) {
            sum();
            double max_delta=0.;
            for(uint32_t b:comp.loci) {
                const size_t n=locus_adj[b].size(), first=offset[b]-start;
                double H_tot=0.;
                // All read sums are from the beginning of this sweep.
                // No other locus can touch this slice until the next sum.
                for(size_t j=0;j<n;++j) {
                    size_t i=first+j;
                    incoming[j]=potential[i](read_sum[read[i]]-v_b2r[start+i]);
                    H_tot+=incoming[j];
                }
                for(size_t j=0;j<n;++j) {
                    size_t i=first+j;
                    auto& old=v_b2r[start+i];
                    const double next=0.5*old+0.5*potential[i](H_tot-incoming[j]);
                    max_delta=std::max(max_delta,std::abs(next-old));
                    old=next;
                }
            }
            if (sweep >= 1 && max_delta < 1e-10) break;
        }
        sum();
        for (uint32_t r : touched_reads) {
            double h = read_sum[r];
            read_comp_h[r].push_back({cid, h});
            double ah = std::abs(h);
            if (ah > read_best_abs[r] + 1e-9 ||
                (std::abs(ah - read_best_abs[r]) <= 1e-9 && (res.read_ps_id[r] < 0 || comp.ps_id < res.read_ps_id[r]))) {
                read_best_abs[r] = ah;
                res.read_ps_id[r] = comp.ps_id;
                double lg = std::clamp(2.0 * h, -24.0, 24.0);
                res.read_p_h0[r] = static_cast<float>(1.0 / (1.0 + std::exp(-lg)));
            }
            read_sum[r] = 0.0;
            read_mark[r] = 0;
        }
    }

    auto get_read_h_in_comp = [&](uint32_t r, int32_t cid) -> double {
        for (const auto& pr : read_comp_h[r]) {
            if (pr.first == cid) return pr.second;
        }
        return 0.0;
    };

    // Strictly leave-one-locus-out cavity statistics for every candidate locus b within a single Z_2 gauge.
    for (uint32_t b = 0; b < n_loci; ++b) {
        auto& lc = res.loci[b];
        int32_t best_cid = comp_of[b];
        if (best_cid < 0) {
            std::map<int32_t, int> c_votes;
            for (uint32_t idx : locus_adj[b]) {
                uint32_t r = obs[idx].read_idx;
                for (const auto& pr : read_comp_h[r]) {
                    if (std::abs(pr.second) >= 0.15) c_votes[pr.first]++;
                }
            }
            int max_v = 0;
            for (const auto& kv : c_votes) {
                if (kv.second > max_v || (kv.second == max_v && best_cid >= 0 && comps[kv.first].ps_id < comps[best_cid].ps_id)) {
                    max_v = kv.second;
                    best_cid = kv.first;
                }
            }
        }
        if (best_cid < 0) continue;
        int64_t best_ps = comps[best_cid].ps_id;
        bool is_self_anc = (is_anchor_het[b] && comp_of[b] == best_cid);

        size_t first=offset[b];
        for (uint32_t idx : locus_adj[b]) {
            const auto& o = obs[idx];
            double h_tot = get_read_h_in_comp(o.read_idx, best_cid);
            double h_r2b = h_tot - (is_self_anc ? v_b2r[first++] : 0.0);
            if (std::abs(h_r2b) < 1e-4) continue;
            double p_h0 = 1.0 / (1.0 + std::exp(-std::clamp(2.0 * h_r2b, -24.0, 24.0)));
            double conf = std::abs(2.0 * p_h0 - 1.0);
            if (conf < 1e-4) continue;

            lc.t0_w += p_h0;
            lc.t1_w += (1.0 - p_h0);
            if (o.is_alt) {
                lc.a0_w += p_h0;
                lc.a1_w += (1.0 - p_h0);
            }
            if (conf >= 0.64) {
                if (p_h0 >= 0.5) {
                    lc.t0++; if (o.is_alt) lc.a0++;
                    if (o.strand == 0)      { lc.t0_s0++; if (o.is_alt) lc.a0_s0++; }
                    else if (o.strand == 1) { lc.t0_s1++; if (o.is_alt) lc.a0_s1++; }
                    else { lc.t0_s0++; lc.t0_s1++; if (o.is_alt) { lc.a0_s0++; lc.a0_s1++; } }
                } else {
                    lc.t1++; if (o.is_alt) lc.a1++;
                    if (o.strand == 0)      { lc.t1_s0++; if (o.is_alt) lc.a1_s0++; }
                    else if (o.strand == 1) { lc.t1_s1++; if (o.is_alt) lc.a1_s1++; }
                    else { lc.t1_s0++; lc.t1_s1++; if (o.is_alt) { lc.a1_s0++; lc.a1_s1++; } }
                }
            }
        }

        lc.log_cav_het = cavity_exchangeability_log_bf(lc.a0, lc.t0, lc.a1, lc.t1, false);
        lc.log_cav_mos = cavity_exchangeability_log_bf(lc.a0, lc.t0, lc.a1, lc.t1, true);

        if (best_ps >= 0 && (lc.t0 + lc.t1) >= 2) {
            double f0 = (lc.t0 > 0) ? static_cast<double>(lc.a0) / lc.t0 : 0.0;
            double f1 = (lc.t1 > 0) ? static_cast<double>(lc.a1) / lc.t1 : 0.0;
            if (f0 > f1 + 0.25 && lc.a0 >= 1) {
                lc.phase = +1;
                lc.ps_id = best_ps;
            } else if (f1 > f0 + 0.25 && lc.a1 >= 1) {
                lc.phase = -1;
                lc.ps_id = best_ps;
            }
        }
    }

    return res;
}

} // namespace chiasm
