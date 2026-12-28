"""Command-line interface for CHIASM."""
from __future__ import annotations

import argparse
import json
import sys

from . import __version__, calibrate_channel, call_sv, call_trio_joint, call_variants, cuda_available


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="chiasm",
        description="CHIASM: Zero-tuning unified germline SNP, indel, and structural variant caller.",
    )
    parser.add_argument("--version", action="version", version=f"chiasm {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_call = sub.add_parser("call", help="Call germline SNPs, indels (<50 bp), and SVs (>=50 bp) with zero platform flags.")
    p_call.add_argument("-b", "--bam", required=True, action="append",
                        help="Indexed input BAM/CRAM file; give it again for reads of the same sample from another machine.")
    p_call.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_call.add_argument("-o", "--out", required=True, help="Output VCF v4.3 file path.")
    p_call.add_argument("-r", "--region", default="", help="Optional genomic region (chrom or chrom:start-end).")
    p_call.add_argument("-s", "--sample", default="SAMPLE", help="Sample name written to VCF header.")
    p_call.add_argument("-t", "--threads", type=int, default=4, help="OpenMP worker threads.")
    p_call.add_argument("--paradigm", default="unified", choices=["unified", "mdl", "flow", "cavity"],
                        help="Inference engine mode (default: unified).")
    p_call.add_argument("-v", "--verbose", action="store_true", help="Print Pass-0 calibration and E-gate diagnostics.")

    p_sm = sub.add_parser("small", help="Call germline SNPs and indels (< 50 bp) into VCF v4.3.")
    p_sm.add_argument("-b", "--bam", required=True, action="append",
                        help="Indexed input BAM/CRAM file; give it again for reads of the same sample from another machine.")
    p_sm.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_sm.add_argument("-o", "--out", required=True, help="Output VCF v4.3 file path.")
    p_sm.add_argument("-r", "--region", default="", help="Optional genomic region (chrom or chrom:start-end).")
    p_sm.add_argument("-s", "--sample", default="SAMPLE", help="Sample name written to VCF header.")
    p_sm.add_argument("-t", "--threads", type=int, default=4, help="OpenMP worker threads.")
    p_sm.add_argument("--paradigm", default="unified", choices=["unified", "mdl", "flow", "cavity"],
                      help="Inference engine mode (default: unified).")
    p_sm.add_argument("-v", "--verbose", action="store_true", help="Print calibration diagnostics.")

    p_sv = sub.add_parser("sv", help="Call structural variants (DEL, INS, INV, DUP >= 50 bp) into VCF v4.3.")
    p_sv.add_argument("-b", "--bam", required=True, help="Indexed input BAM/CRAM file.")
    p_sv.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_sv.add_argument("-o", "--out", required=True, help="Output VCF v4.3 file path.")
    p_sv.add_argument("-r", "--region", default="", help="Optional genomic region (chrom or chrom:start-end).")
    p_sv.add_argument("-s", "--sample", default="SAMPLE", help="Sample name written to VCF header.")
    p_sv.add_argument("-t", "--threads", type=int, default=4, help="OpenMP worker threads.")
    p_sv.add_argument("--paradigm", default="unified", choices=["unified", "mdl", "flow", "cavity"],
                      help="Inference engine mode (default: unified).")
    p_sv.add_argument("-v", "--verbose", action="store_true", help="Print calibration diagnostics.")

    p_trio = sub.add_parser("trio", help="Call a proband and one or both parents together into one phased multi-sample VCF.")
    for flag, name, who in (("-b", "--bam", "proband"), ("-m", "--mother", "mother"), ("-p", "--father", "father")):
        p_trio.add_argument(flag, name, required=flag == "-b", action="append", default=None,
                            help=f"Indexed BAM/CRAM file of the {who}; give it again for reads from another machine.")
    p_trio.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_trio.add_argument("-o", "--out", required=True, help="Output VCF v4.3 file path (.vcf or .vcf.gz).")
    p_trio.add_argument("-r", "--region", default="", help="Optional genomic region (chrom or chrom:start-end).")
    p_trio.add_argument("-s", "--samples", nargs=3, default=["PROBAND", "MATERNAL", "PATERNAL"], metavar=("PROBAND", "MOTHER", "FATHER"),
                        help="Sample names written to the VCF header.")
    p_trio.add_argument("-t", "--threads", type=int, default=8, help="OpenMP worker threads.")
    p_trio.add_argument("-v", "--verbose", action="store_true", help="Print what is learned from the reads.")

    p_cal = sub.add_parser("calibrate", help="Run Pass-0 zero-flag channel self-calibration and print JSON.")
    p_cal.add_argument("-b", "--bam", required=True, help="Indexed input BAM/CRAM file.")
    p_cal.add_argument("-f", "--ref", required=True, help="Indexed reference FASTA file.")
    p_cal.add_argument("-r", "--region", default="", help="Optional genomic region.")

    sub.add_parser("info", help="Print CHIASM build and hardware acceleration status.")

    args = parser.parse_args(argv)
    if args.cmd == "call":
        return call_variants(
            bam_path=args.bam,
            ref_path=args.ref,
            out_vcf=args.out,
            region=args.region,
            sample_name=args.sample,
            threads=args.threads,
            paradigm=args.paradigm,
            verbose=args.verbose,
        )
    if args.cmd == "small":
        return call_variants(
            bam_path=args.bam,
            ref_path=args.ref,
            out_vcf=args.out,
            region=args.region,
            sample_name=args.sample,
            threads=args.threads,
            paradigm=args.paradigm,
            verbose=args.verbose,
            small_only=True,
        )
    if args.cmd == "sv":
        return call_sv(
            bam_path=args.bam,
            ref_path=args.ref,
            out_vcf=args.out,
            region=args.region,
            sample_name=args.sample,
            threads=args.threads,
            paradigm=args.paradigm,
            verbose=args.verbose,
        )
    if args.cmd == "trio":
        names = dict(zip(("proband_name", "maternal_name", "paternal_name"), args.samples))
        call_trio_joint(args.ref, args.bam, args.out, maternal_bam=args.mother or "", paternal_bam=args.father or "", region=args.region,
                        threads=args.threads, verbose=args.verbose, **names)
        return 0
    if args.cmd == "calibrate":
        cm = calibrate_channel(args.bam, args.ref, args.region)
        print(json.dumps(cm.to_dict(), indent=2))
        return 0
    if args.cmd == "info":
        print(json.dumps({"version": __version__, "backend": "C++20/OpenMP", "cuda_available": cuda_available()}, indent=2))
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
