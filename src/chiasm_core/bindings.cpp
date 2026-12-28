#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "channel.hpp"
#include "stats.hpp"
#include "rle_align.hpp"
#include "cavity_phase.hpp"
#include "sv_flow.hpp"
#include "caller.hpp"
#include "native_align.hpp"
#include "trio_joint.hpp"

namespace py = pybind11;

PYBIND11_MODULE(_core, m) {
    m.doc() = "CHIASM native C++20/OpenMP unified variant, SV, aligner, and joint trio calling core";

    py::class_<chiasm::ChannelModel>(m, "ChannelModel")
        .def(py::init<>())
        .def_readonly("is_paired", &chiasm::ChannelModel::is_paired)
        .def_readonly("mean_rlen", &chiasm::ChannelModel::mean_rlen)
        .def_readonly("p99_rlen", &chiasm::ChannelModel::p99_rlen)
        .def_readonly("ins_mean", &chiasm::ChannelModel::ins_mean)
        .def_readonly("ins_sd", &chiasm::ChannelModel::ins_sd)
        .def_readonly("median_depth", &chiasm::ChannelModel::median_depth)
        .def_readonly("k_het_emp", &chiasm::ChannelModel::k_het_emp)
        .def_readonly("k_hom_emp", &chiasm::ChannelModel::k_hom_emp)
        .def_readonly("eps_pe_tail", &chiasm::ChannelModel::eps_pe_tail)
        .def_readonly("frac_spliced_reads", &chiasm::ChannelModel::frac_spliced_reads)
        .def("ploidy_for", &chiasm::ChannelModel::ploidy_for)
                .def_readonly("phi_depth", &chiasm::ChannelModel::phi_depth)
        .def_readonly("total_err_rate", &chiasm::ChannelModel::total_err_rate)
        .def_readonly("eps_chim", &chiasm::ChannelModel::eps_chim)
        .def_readonly("sigma_pos", &chiasm::ChannelModel::sigma_pos)
        .def_readonly("log_pi_art_ratio", &chiasm::ChannelModel::log_pi_art_ratio)
        .def_readonly("log_pi_end_ratio", &chiasm::ChannelModel::log_pi_end_ratio)
        .def_readonly("end_zone_w_max", &chiasm::ChannelModel::end_zone_w_max)
        .def_readonly("e_hom_sub_emp", &chiasm::ChannelModel::e_hom_sub_emp)
        .def("sub_alt_err", &chiasm::ChannelModel::sub_alt_err)
        .def("indel_err", &chiasm::ChannelModel::indel_err,
             py::arg("strand"), py::arg("hp_len"), py::arg("indel_len"), py::arg("is_pure_hp") = false, py::arg("hp_base") = -1)
        .def("to_dict", [](const chiasm::ChannelModel& cm) {
            py::dict d;
            d["is_paired"] = cm.is_paired;
            d["mean_rlen"] = cm.mean_rlen;
            d["p99_rlen"] = cm.p99_rlen;
            d["ins_mean"] = cm.ins_mean;
            d["ins_sd"] = cm.ins_sd;
            d["median_depth"] = cm.median_depth;
            d["phi_depth"] = cm.phi_depth;
            d["k_het_emp"] = cm.k_het_emp;
            d["k_hom_emp"] = cm.k_hom_emp;
            d["total_err_rate"] = cm.total_err_rate;
            d["e_sub_mean"] = std::vector<double>{cm.e_sub_mean[0], cm.e_sub_mean[1]};
            d["e_ins_mean"] = std::vector<double>{cm.e_ins_mean[0], cm.e_ins_mean[1]};
            d["e_del_mean"] = std::vector<double>{cm.e_del_mean[0], cm.e_del_mean[1]};
            d["kappa_sub"] = std::vector<double>{cm.kappa_sub[0], cm.kappa_sub[1]};
            d["eps_chim"] = cm.eps_chim;
            d["sigma_pos"] = cm.sigma_pos;
            d["log_pi_art_ratio"] = cm.log_pi_art_ratio;
            d["log_pi_end_ratio"] = cm.log_pi_end_ratio;
            d["end_zone_w_max"] = cm.end_zone_w_max;
            d["e_hom_sub_emp"] = cm.e_hom_sub_emp;
            return d;
        });

    py::class_<chiasm::AlleleScore>(m, "AlleleScore")
        .def_readonly("ll_00", &chiasm::AlleleScore::ll_00)
        .def_readonly("ll_01", &chiasm::AlleleScore::ll_01)
        .def_readonly("ll_11", &chiasm::AlleleScore::ll_11)
        .def_readonly("ll_mos", &chiasm::AlleleScore::ll_mos)
        .def_readonly("ll_str_art", &chiasm::AlleleScore::ll_str_art)
        .def_readonly("log_bf_dip", &chiasm::AlleleScore::log_bf_dip)
        .def_readonly("log_bf_mos", &chiasm::AlleleScore::log_bf_mos)
        .def_readonly("log_bio_vs_str", &chiasm::AlleleScore::log_bio_vs_str)
        .def_readonly("log_bf_net", &chiasm::AlleleScore::log_bf_net)
        .def_readonly("best_gt", &chiasm::AlleleScore::best_gt)
        .def_readonly("gq", &chiasm::AlleleScore::gq)
        .def_readonly("is_mosaic", &chiasm::AlleleScore::is_mosaic);

    py::class_<chiasm::AlignStats>(m, "AlignStats")
        .def_readonly("n_queries", &chiasm::AlignStats::n_queries)
        .def_readonly("n_mapped", &chiasm::AlignStats::n_mapped)
        .def_readonly("n_primary", &chiasm::AlignStats::n_primary)
        .def_readonly("n_supplementary", &chiasm::AlignStats::n_supplementary)
        .def_readonly("elapsed_s", &chiasm::AlignStats::elapsed_s)
        .def("to_dict", [](const chiasm::AlignStats& s) {
            py::dict d;
            d["n_queries"] = s.n_queries;
            d["n_mapped"] = s.n_mapped;
            d["n_primary"] = s.n_primary;
            d["n_supplementary"] = s.n_supplementary;
            d["elapsed_s"] = s.elapsed_s;
            return d;
        });

    py::class_<chiasm::TrioJointSummary>(m, "TrioJointSummary")
        .def_readonly("n_total_calls", &chiasm::TrioJointSummary::n_total_calls)
        .def_readonly("n_snp", &chiasm::TrioJointSummary::n_snp)
        .def_readonly("n_mnv", &chiasm::TrioJointSummary::n_mnv)
        .def_readonly("n_indel", &chiasm::TrioJointSummary::n_indel)
        .def_readonly("n_sv", &chiasm::TrioJointSummary::n_sv)
        .def_readonly("n_asm_and_read", &chiasm::TrioJointSummary::n_asm_and_read)
        .def_readonly("n_asm_only", &chiasm::TrioJointSummary::n_asm_only)
        .def_readonly("n_read_only", &chiasm::TrioJointSummary::n_read_only)
        .def_readonly("n_paternal", &chiasm::TrioJointSummary::n_paternal)
        .def_readonly("n_maternal", &chiasm::TrioJointSummary::n_maternal)
        .def_readonly("n_both", &chiasm::TrioJointSummary::n_both)
        .def_readonly("n_denovo", &chiasm::TrioJointSummary::n_denovo)
        .def_readonly("n_mendelian_violation", &chiasm::TrioJointSummary::n_mendelian_violation)
        .def_readonly("n_untransmitted", &chiasm::TrioJointSummary::n_untransmitted)
        .def_readonly("elapsed_s", &chiasm::TrioJointSummary::elapsed_s)
        .def("to_dict", [](const chiasm::TrioJointSummary& s) {
            py::dict d;
            d["n_total_calls"] = s.n_total_calls;
            d["n_snp"] = s.n_snp;
            d["n_mnv"] = s.n_mnv;
            d["n_indel"] = s.n_indel;
            d["n_sv"] = s.n_sv;
            d["n_asm_and_read"] = s.n_asm_and_read;
            d["n_asm_only"] = s.n_asm_only;
            d["n_read_only"] = s.n_read_only;
            d["n_paternal"] = s.n_paternal;
            d["n_maternal"] = s.n_maternal;
            d["n_both"] = s.n_both;
            d["n_denovo"] = s.n_denovo;
            d["n_mendelian_violation"] = s.n_mendelian_violation;
            d["n_untransmitted"] = s.n_untransmitted;
            d["elapsed_s"] = s.elapsed_s;
            return d;
        });

    m.def("calibrate_channel", [](const std::string& bam_path, const std::string& ref_path, const std::string& region, int threads) {
        return chiasm::calibrate_channel_with_ploidy(bam_path, ref_path, region, threads, nullptr);
    }, py::arg("bam_path"), py::arg("ref_path"), py::arg("region") = "", py::arg("threads") = 1);

    m.def("run_call", [](const std::string& bam_path,
                         const std::string& ref_path,
                         const std::string& out_vcf,
                         const std::string& region,
                         const std::string& sample_name,
                         int threads,
                         const std::string& paradigm,
                         bool verbose,
                         bool small_only,
                         bool sv_only,
                         const std::vector<std::string>& more_bams) {
        chiasm::CallConfig cfg;
        cfg.bam_path = bam_path;
        cfg.more_bams = more_bams;
        cfg.ref_path = ref_path;
        cfg.out_vcf = out_vcf;
        cfg.region = region;
        cfg.sample_name = sample_name;
        cfg.threads = threads;
        cfg.verbose = verbose;
        cfg.small_only = small_only;
        cfg.sv_only = sv_only;
        if (paradigm == "unified") cfg.paradigm = chiasm::Paradigm::UNIFIED;
        else if (paradigm == "mdl") cfg.paradigm = chiasm::Paradigm::MDL;
        else if (paradigm == "flow") cfg.paradigm = chiasm::Paradigm::FLOW;
        else if (paradigm == "cavity") cfg.paradigm = chiasm::Paradigm::CAVITY;
        else throw std::invalid_argument("Unknown paradigm: " + paradigm);
        py::gil_scoped_release release;
        return chiasm::run_chiasm_call(cfg);
    }, py::arg("bam_path"), py::arg("ref_path"), py::arg("out_vcf"),
       py::arg("region") = "", py::arg("sample_name") = "SAMPLE",
       py::arg("threads") = 4, py::arg("paradigm") = "unified", py::arg("verbose") = false,
       py::arg("small_only") = false, py::arg("sv_only") = false,
       py::arg("more_bams") = std::vector<std::string>());

    m.def("run_sv", [](const std::string& bam_path,
                       const std::string& ref_path,
                       const std::string& out_vcf,
                       const std::string& region,
                       const std::string& sample_name,
                       int threads,
                       const std::string& paradigm,
                       bool verbose) {
        chiasm::CallConfig cfg;
        cfg.bam_path = bam_path;
        cfg.ref_path = ref_path;
        cfg.out_vcf = out_vcf;
        cfg.region = region;
        cfg.sample_name = sample_name;
        cfg.threads = threads;
        cfg.verbose = verbose;
        cfg.sv_only = true;
        if (paradigm == "unified") cfg.paradigm = chiasm::Paradigm::UNIFIED;
        else if (paradigm == "mdl") cfg.paradigm = chiasm::Paradigm::MDL;
        else if (paradigm == "flow") cfg.paradigm = chiasm::Paradigm::FLOW;
        else if (paradigm == "cavity") cfg.paradigm = chiasm::Paradigm::CAVITY;
        else throw std::invalid_argument("Unknown paradigm: " + paradigm);
        py::gil_scoped_release release;
        return chiasm::run_chiasm_call(cfg);
    }, py::arg("bam_path"), py::arg("ref_path"), py::arg("out_vcf"),
       py::arg("region") = "", py::arg("sample_name") = "SAMPLE",
       py::arg("threads") = 4, py::arg("paradigm") = "unified", py::arg("verbose") = false);

    m.def("native_align", [](const std::string& ref_fasta,
                             const std::string& query_path,
                             const std::string& out_bam,
                             const std::string& sample_name,
                             int hp_tag,
                             bool is_assembly,
                             int threads) {
        py::gil_scoped_release release;
        return chiasm::native_align_to_bam(ref_fasta, query_path, out_bam, sample_name, hp_tag, is_assembly, threads, nullptr);
    }, py::arg("ref_fasta"), py::arg("query_path"), py::arg("out_bam"),
       py::arg("sample_name") = "SAMPLE", py::arg("hp_tag") = 0,
       py::arg("is_assembly") = false, py::arg("threads") = 8);

    // Batch native alignment reusing a SINGLE reference minimizer index across hap1, hap2, proband, maternal, paternal!
    m.def("native_align_batch", [](const std::string& ref_fasta,
                                   const std::vector<std::tuple<std::string, std::string, std::string, int, bool>>& jobs,
                                   int threads) {
        py::gil_scoped_release release;
        chiasm::align_detail::MinimizerIndex idx;
        idx.build(ref_fasta, std::max(1, threads));
        std::vector<chiasm::AlignStats> results;
        results.reserve(jobs.size());
        for (const auto& j : jobs) {
            const auto& [qpath, obam, sname, hp, is_asm] = j;
            results.push_back(chiasm::native_align_to_bam(ref_fasta, qpath, obam, sname, hp, is_asm, threads, &idx));
        }
        return results;
    }, py::arg("ref_fasta"), py::arg("jobs"), py::arg("threads") = 8);

    m.def("run_trio_joint", [](const std::string& ref_path,
                               const std::string& hap1_bam,
                               const std::string& hap2_bam,
                               const std::string& proband_bam,
                               const std::string& maternal_bam,
                               const std::string& paternal_bam,
                               const std::string& out_vcf,
                               const std::string& region,
                               const std::string& proband_name,
                               const std::string& maternal_name,
                               const std::string& paternal_name,
                               bool assembly_is_trio_binned,
                               int threads,
                               bool verbose,
                               const std::array<std::vector<std::string>, 3>& more_bams) {
        chiasm::TrioJointConfig cfg;
        cfg.more = more_bams;
        cfg.ref_path = ref_path;
        cfg.hap1_bam = hap1_bam;
        cfg.hap2_bam = hap2_bam;
        cfg.proband_bam = proband_bam;
        cfg.maternal_bam = maternal_bam;
        cfg.paternal_bam = paternal_bam;
        cfg.out_vcf = out_vcf;
        cfg.region = region;
        cfg.proband_name = proband_name;
        cfg.maternal_name = maternal_name;
        cfg.paternal_name = paternal_name;
        cfg.assembly_is_trio_binned = assembly_is_trio_binned;
        cfg.threads = threads;
        cfg.verbose = verbose;
        py::gil_scoped_release release;
        return chiasm::run_trio_joint_call(cfg);
    }, py::arg("ref_path"), py::arg("hap1_bam"), py::arg("hap2_bam"),
       py::arg("proband_bam"), py::arg("maternal_bam") = "", py::arg("paternal_bam") = "",
       py::arg("out_vcf") = "", py::arg("region") = "",
       py::arg("proband_name") = "PROBAND", py::arg("maternal_name") = "MATERNAL",
       py::arg("paternal_name") = "PATERNAL", py::arg("assembly_is_trio_binned") = false,
       py::arg("threads") = 8, py::arg("verbose") = false,
       py::arg("more_bams") = std::array<std::vector<std::string>, 3>());

    m.def("log_betabinom", [](int k, int n, double alpha, double beta) -> double {
        if (n < 0 || k < 0 || k > n) throw py::value_error("log_betabinom requires 0 <= k <= n");
        if (!std::isfinite(alpha) || alpha <= 0.0) throw py::value_error("log_betabinom requires finite alpha > 0");
        if (!std::isfinite(beta) || beta <= 0.0) throw py::value_error("log_betabinom requires finite beta > 0");
        return chiasm::log_betabinom(k, n, alpha, beta);
    });
    m.def("log_sfbb_null", [](int k0, int n0, int k1, int n1, double e0, double kappa0, double e1, double kappa1) -> double {
        if (n0 < 0 || k0 < 0 || k0 > n0 || n1 < 0 || k1 < 0 || k1 > n1) throw py::value_error("log_sfbb_null requires 0 <= k <= n");
        if (!std::isfinite(e0) || e0 <= 0.0 || e0 >= 1.0 || !std::isfinite(e1) || e1 <= 0.0 || e1 >= 1.0)
            throw py::value_error("log_sfbb_null requires finite 0 < e < 1");
        if (!std::isfinite(kappa0) || kappa0 <= 0.0 || !std::isfinite(kappa1) || kappa1 <= 0.0)
            throw py::value_error("log_sfbb_null requires finite kappa > 0");
        return chiasm::log_sfbb_null(k0, n0, k1, n1, e0, kappa0, e1, kappa1);
    });
    m.def("score_locus", [](int k0, int n0, int k1, int n1,
                            double e0, double kappa0, double e1, double kappa1,
                            double log_pi_art_ratio, double z_end_raw,
                            int a0, int t0, int a1, int t1) {
        chiasm::CavityCounts cc;
        cc.a0 = a0; cc.t0 = t0; cc.a1 = a1; cc.t1 = t1;
        if (t0 >= 2 && t1 >= 2) {
            cc.log_cav_het = chiasm::cavity_exchangeability_log_bf(a0, t0, a1, t1, false);
            cc.log_cav_mos = chiasm::cavity_exchangeability_log_bf(a0, t0, a1, t1, true);
        }
        return chiasm::score_biallelic_locus(k0, n0, k1, n1, e0, kappa0, e1, kappa1,
                                             log_pi_art_ratio, z_end_raw, 0.0, cc);
    }, py::arg("k0"), py::arg("n0"), py::arg("k1"), py::arg("n1"),
       py::arg("e0"), py::arg("kappa0"), py::arg("e1"), py::arg("kappa1"),
       py::arg("log_pi_art_ratio") = -3.0, py::arg("z_end_raw") = 0.0,
       py::arg("a0") = 0, py::arg("t0") = 0, py::arg("a1") = 0, py::arg("t1") = 0);

    m.def("rle_forward_loglik", [](const std::string& read_seq, const std::string& hap_seq,
                                   const chiasm::ChannelModel& cm, int strand) {
        auto r = chiasm::rle_encode(read_seq);
        auto h = chiasm::rle_encode(hap_seq);
        return chiasm::rle_forward_loglik(r, h, cm, strand);
    }, py::arg("read_seq"), py::arg("hap_seq"), py::arg("channel"), py::arg("strand") = 0);

    m.def("convex_rl_deconvolve", &chiasm::convex_rl_deconvolve);
}
