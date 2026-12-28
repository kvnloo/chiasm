#include <cstdlib>
#include <iostream>
#include <string>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include "caller.hpp"
#include "trio_joint.hpp"

void print_usage() {
    std::cerr << "Usage: chiasm_cli [call|sv|small] -b <in.bam> -f <ref.fa> -o <out.vcf> "
              << "[-r chrom:beg-end] [-t threads] [-s sample] [--paradigm unified|mdl|flow|cavity] [-q]\n";
}

int main(int argc, char** argv) {
#if defined(__GLIBC__)
    mallopt(M_MMAP_THRESHOLD, 4 * 1024 * 1024);
    mallopt(M_TRIM_THRESHOLD, 4 * 1024 * 1024);
#endif
    // a family: -b child, -m mother, -p father (each may be given more than once, for several machines)
    if (argc > 1 && std::string(argv[1]) == "family") {
        chiasm::TrioJointConfig c;
        std::array<std::vector<std::string>, 3> f;
        for (int i = 2; i + 1 < argc; i += 2) {
            const std::string a = argv[i], v = argv[i + 1];
            if (a == "-b") f[0].push_back(v);
            else if (a == "-m") f[1].push_back(v);
            else if (a == "-p") f[2].push_back(v);
            else if (a == "-f") c.ref_path = v;
            else if (a == "-o") c.out_vcf = v;
            else if (a == "-r") c.region = v;
            else if (a == "-t") c.threads = std::stoi(v);
        }
        try {
            if (f[0].empty() || c.ref_path.empty() || c.out_vcf.empty())
                throw std::runtime_error("usage: family -b child.bam -m mother.bam -p father.bam -f ref.fa -o out.vcf");
            for (int z = 0; z < 3; ++z)
                if (!f[z].empty()) {
                    (z == 0 ? c.proband_bam : z == 1 ? c.maternal_bam : c.paternal_bam) = f[z][0];
                    c.more[z].assign(f[z].begin() + 1, f[z].end());
                }
            chiasm::run_trio_joint_call(c);
            return 0;
        } catch (const std::exception& ex) {
            std::cerr << "[CHIASM ERROR] " << ex.what() << "\n";
            return 2;
        }
    }
    chiasm::CallConfig cfg;
    int arg_start = 1;
    if (argc > 1) {
        std::string cmd = argv[1];
        if (cmd == "call") { arg_start = 2; }
        else if (cmd == "sv") { cfg.sv_only = true; arg_start = 2; }
        else if (cmd == "small") { cfg.small_only = true; arg_start = 2; }
    }
    for (int i = arg_start; i < argc; ++i) {
        std::string a = argv[i];
        if ((a == "-b" || a == "--bam") && i + 1 < argc) {
            if (cfg.bam_path.empty()) cfg.bam_path = argv[++i];
            else cfg.more_bams.push_back(argv[++i]);
        }
        else if ((a == "-f" || a == "--ref") && i + 1 < argc) cfg.ref_path = argv[++i];
        else if ((a == "-o" || a == "--out") && i + 1 < argc) cfg.out_vcf = argv[++i];
        else if ((a == "-r" || a == "--region") && i + 1 < argc) cfg.region = argv[++i];
        else if ((a == "-t" || a == "--threads") && i + 1 < argc) cfg.threads = std::stoi(argv[++i]);
        else if ((a == "-s" || a == "--sample") && i + 1 < argc) cfg.sample_name = argv[++i];
        else if (a == "--paradigm" && i + 1 < argc) {
            std::string p = argv[++i];
            if (p == "unified") cfg.paradigm = chiasm::Paradigm::UNIFIED;
            else if (p == "mdl") cfg.paradigm = chiasm::Paradigm::MDL;
            else if (p == "flow") cfg.paradigm = chiasm::Paradigm::FLOW;
            else if (p == "cavity") cfg.paradigm = chiasm::Paradigm::CAVITY;
            else { std::cerr << "Unknown paradigm: " << p << "\n"; return 1; }
        }
        else if (a == "-q" || a == "--quiet") cfg.verbose = false;
        else if (a == "-h" || a == "--help") { print_usage(); return 0; }
    }
    if (cfg.bam_path.empty() || cfg.ref_path.empty() || cfg.out_vcf.empty()) {
        print_usage();
        return 1;
    }
    try {
        return chiasm::run_chiasm_call(cfg);
    } catch (const std::exception& ex) {
        std::cerr << "[CHIASM ERROR] " << ex.what() << "\n";
        return 2;
    }
}
