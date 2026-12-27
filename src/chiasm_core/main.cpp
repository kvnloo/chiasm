#include <cstdlib>
#include <iostream>
#include <string>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include "caller.hpp"

void print_usage() {
    std::cerr << "Usage: chiasm_cli [call|sv|small] -b <in.bam> -f <ref.fa> -o <out.vcf> "
              << "[-r chrom:beg-end] [-t threads] [-s sample] [--paradigm unified|mdl|flow|cavity] [-q]\n";
}

int main(int argc, char** argv) {
#if defined(__GLIBC__)
    mallopt(M_MMAP_THRESHOLD, 4 * 1024 * 1024);
    mallopt(M_TRIM_THRESHOLD, 4 * 1024 * 1024);
#endif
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
        if ((a == "-b" || a == "--bam") && i + 1 < argc) cfg.bam_path = argv[++i];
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
