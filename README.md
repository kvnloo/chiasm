# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v2.1.0** · Unified, zero-tuning germline SNP, indel, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore R10.4.1+ (Q20+) reads — with zero training data and zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool variant pipelines (`Clair3`, `GATK`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP engine for BAM and CRAM files. It learns error physics, repeat slippage, allele balance, and copy number per file, then calls small variants (< 50 bp) via local haplotype assembly alongside SVs (≥ 50 bp) via homolog assembly.

## What's new in v2.1.0

- **Accelerated haplotype engine & batched whole-contig streaming:** SIMD-accelerated haplotype assembly and batched contig streaming speed up all 18 open benchmarks 1.33×–4.45× over v2.0.0 (0.63×–2.30× the wall time of v1.10.0: faster on 6 of 18 sets, up to 2.30× as long on the other 12) and cut full 249 Mb chr1 HiFi runtime 2.30× (577.7 s to 251.0 s on an AVX-512 node vs 223.6 s for v1.10.0) and peak memory 61% (7.93 GB to 3.08 GB, 70% below v1.10.0), while removing over 5,000 dead legacy lines.
- **Paired-end short-read SV engine (+12.37 pp Illumina SV):** Adds fragment-chart and bridge homolog reconstruction across Illumina paired ends, lifting HG002 chr21 Illumina 35× SV F1 from 0.4442 to 0.5679 (+31.40 pp > `Manta`, exact allele+GT 148 to 207 of 585), ONT SV to 0.9414 (+15.35 pp > `Sniffles2`), and HiFi SV to 0.9328 (+17.02 pp > `Sniffles2`) — sweeping 33/33 open GIAB benchmarks.
- **One unified CopyNumber estimator with 1-kb data-driven boundaries & BAM/CRAM parity:** Retires the legacy channel ploidy estimator so `chiasm call`, standalone `chiasm sv`, and `chiasm trio` share identical copy-number maps (0 haploid autosomal SVs on HG002/HG004 exomes in both `call` and `sv`; HG002 `call` exome indel rises +3.91 pp to 0.9659). Data-driven 1-kb boundary placement locates the GRCh38 male chrX PAR1 end (2,781,479) de novo at 2,781,857–2,782,161 (PAR1 SV F1 0.4841, non-PAR GT 1.0000), while coordinate-weighted calibration eliminates BAM vs CRAM call drift (35×: 0/105,936 calls differ; 5×: 0/90,854 calls differ with identical F1, while 48/5,970 lines on a 4-Mb 5× slice differ in non-call fields) and guarantees `AD <= DP`.

Full release history: [CHANGELOG.md](CHANGELOG.md).

## Install

Prebuilt wheels (Linux `manylinux_2_28` x86_64/aarch64, macOS arm64/x86_64) statically link `htslib` 1.21, so no compiler is needed.

```bash
pip install chiasm
chiasm call -b sample.bam -f reference.fa -o calls.vcf -t 16
```

## Quick start

```python
import chiasm

# Whole-genome unified germline small-variant (<50 bp) + SV (>=50 bp) calling
chiasm.call_variants("wgs.bam", "reference.fa", "calls.vcf", threads=16)

# Targeted exomes / capture panels (use small_only=True; or CLI `chiasm small`)
chiasm.call_variants("exome.bam", "reference.fa", "small.vcf", threads=16, small_only=True)
chiasm.call_variants("wgs.bam", "reference.fa", "sv.vcf", threads=16, sv_only=True)

# Bounded-RAM streaming alignment (FASTQ / FASTA / uBAM -> sorted, indexed BAM)
chiasm.align_to_bam("reference.fa", "reads.fq.gz", "sample.bam", sample_name="PROBAND", threads=16)

# Ploidy-aware Mendelian trio joint calling
chiasm.call_trio_joint(
    ref_path="reference.fa",
    proband_bam="proband.bam",
    maternal_bam="mother.bam",
    paternal_bam="father.bam",
    out_vcf="trio.vcf.gz",
    threads=16,
)
```

## How it works

![CHIASM v2.1.0 unified architecture and matched 6-thread runtime and memory scaling](figures/fig3_architecture_and_scaling.png)

*Figure 3: CHIASM unified architecture (A) and matched 6-thread wall-clock runtime and peak memory scaling across all 18 open benchmarks (B).*

1. **Self-calibration from the input BAM/CRAM.** CHIASM learns per-file substitution and context-dependent indel error laws, allele balance, paralog depth mixtures, and one unified copy-number map with 1-kb data-driven transition boundaries directly from the reads with zero platform flags.
2. **Local haplotype assembly for small variants (< 50 bp).** Active regions assemble candidate haplotypes jointly across SNPs, indels, and short tandem repeats with SIMD likelihood scoring, internal read-backed phasing, and closed-form repeat-length genotyping.
3. **Homolog assembly for structural variants (≥ 50 bp).** Long reads and paired short-read fragments assemble complete diploid structural alleles across clipped ends, split alignments, linked gaps, and paired-end bridges, registered with dual-affine alignment and scored jointly with depth evidence.
4. **Unified streamed VCF output.** Small variants (< 50 bp) and structural variants (≥ 50 bp) are partitioned cleanly at 50 bp (keeping small alleles opposite heterozygous SVs and preserving undeleted anchor-base SNPs), streamed per contig in deterministic coordinate order, and emitted as valid VCF v4.3.

Two companion tools ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that annotates inheritance (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`).

## Benchmarks

![CHIASM v2.1.0 GIAB small-variant and structural-variant benchmark summary](figures/fig1_giab_unified_benchmark.png)

*Figure 1 and tables below report verified unified CHIASM v2.1.0 results (`chiasm call`, 6 threads, zero platform flags) against GIAB v4.2.1 / CMRG v1.00 (`hap.py` + `vcfeval`) and GIAB HG002 T2T-Q100 v0.9 (`GRCh38_HG2-T2TQ100-V0.9_dipcall-z2k.vcf.gz`, `truvari bench` + exact allele+GT), leading all 33 metrics.*

### Open 15-Dataset Small-Variant Suite (Illumina 5×–60×, PacBio HiFi, ONT R10.4.1 SUP)

| Benchmark Dataset | CHIASM v2.1.0 SNP F1 | Best Incumbent SNP F1 | CHIASM v2.1.0 Indel F1 | Best Incumbent Indel F1 | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 CMRG HiFi Revio 48× | 0.9973 | 0.9835 | 0.9862 | 0.9146 | 51.7 | 899.2 |
| HG002 CMRG Illumina 35× | 0.9759 | 0.9648 | 0.9650 | 0.9451 | 61.1 | 1086.8 |
| HG002 CMRG ONT R10.4.1 | 0.9964 | 0.9752 | 0.8601 | 0.8278 | 88.5 | 1006.9 |
| HG004 chr20 Illumina 35× | 0.9975 | 0.9957 | 0.9962 | 0.9901 | 130.8 | 1525.1 |
| HG004 chr20 Illumina 10× | 0.9726 | 0.9556 | 0.9437 | 0.8828 | 76.0 | 897.8 |
| HG004 chr20 ONT R10.4.1 SUP | 0.9992 | 0.9986 | 0.8833 | 0.8732 | 133.7 | 1856.5 |
| HG004 chr20 HiFi Revio 36× | 0.9991 | 0.9990 | 0.9918 | 0.9798 | 69.5 | 1211.2 |
| HG004 chr21 Illumina 35× | 0.9974 | 0.9951 | 0.9950 | 0.9904 | 122.8 | 2753.6 |
| HG004 chr21 HiFi Revio 36× | 0.9996 | 0.9988 | 0.9949 | 0.9888 | 83.7 | 1161.7 |
| HG004 chr21 ONT R10.4.1 SUP | 0.9986 | 0.9951 | 0.9102 | 0.9054 | 154.7 | 1827.8 |
| HG004 chr20 Illumina 5× | 0.8709 | 0.8085 | 0.8086 | 0.7392 | 42.1 | 786.8 |
| HG004 chr20 Illumina 15× | 0.9910 | 0.9830 | 0.9759 | 0.9432 | 92.7 | 1072.5 |
| HG004 chr20 Illumina 30× | 0.9963 | 0.9952 | 0.9930 | 0.9839 | 120.7 | 1900.4 |
| HG004 chr20 Illumina 60× | 0.9971 | 0.9964 | 0.9949 | 0.9940 | 214.4 | 1820.1 |
| HG004 Full chr1 HiFi 36× | 0.9984 | 0.9979 | 0.9883 | 0.9834 | 251.0 | 3083.9 |
| **Mean (15 small-variant sets)** | **0.9858** | 0.9762 | **0.9525** | 0.9294 | — | — |

### Structural Variant Suite (HG002 chr21, GIAB T2T-Q100 v0.9 `dipcall-z2k`)

| SV Benchmark Dataset | CHIASM v2.1.0 SV F1 | CHIASM v2.0.0 SV F1 | Best Incumbent SV F1 | SV GT Conc. | Exact Allele+GT | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| HG002 chr21 SV Illumina 35× | 0.5679 | 0.4442 | 0.2539 | 0.9373 | 207 | 91.5 | 2896.2 |
| HG002 chr21 SV HiFi Revio 48× | 0.9328 | 0.9321 | 0.7626 | 0.9775 | 429 | 100.8 | 1492.1 |
| HG002 chr21 SV ONT R10.4.1 | 0.9414 | 0.9381 | 0.7879 | 0.9707 | 421 | 180.1 | 2919.5 |
| **Mean (3 SV sets)** | **0.8140** | 0.7715 | 0.6015 | 0.9618 | — | — | — |

*Tested incumbents: `Clair3 2.0.6`, `GATK 4.6.2.0`, `bcftools 1.25`, `FreeBayes 1.3.10`, `Manta 1.6.0`, `Sniffles2 2.8.1`, and `cuteSV 2.1.4`. Exact allele+GT counts (207, 429, 421 of 585) match left-normalized sequence alleles and genotypes against `dipcall-z2k`.*

### Adversarial Nulls, Invariants, and Safety Gates

![CHIASM v2.1.0 MHC/exome accuracy and 5-class adversarial negative-control summary](figures/fig2_paradigm_ablation_and_adversarial.png)

*Figure 2: CHIASM on WGS MHC (`chiasm call`) and 50× exomes (A), and negative-control, strand-symmetry, invariance, and haploid-chromosome verification (B).*

- **Depth & artifact controls:** 0 FP on pure-reference Illumina, HiFi, and ONT R10 controls, 5×–150× depth gradients, PCR jackpots, long-homopolymer slippage, clean and noisy (0.2% error) 4-alt and 8-alt 1-bp homopolymer open-gate traps (50/50 planted indels recalled), and short-read strand/read-end traps (50/50 hets recalled). At 5× Illumina pure reference a ~2e-6 rate (1 FP in 500 kb) remains; 0 FP on Illumina 10×–150×.
- **Role-swap, shuffle & seed stability:** 0 diffs on real 2 Mb Illumina `R1 <-> R2` swaps (3,684 calls), 0/152 on trio parent swaps, 0 diffs after real 2 Mb shuffles across Illumina/HiFi/ONT, 0 flips across 5 repeats and 1 vs 6 threads (4,722 calls), and 5-way bit-exact parity across `g++`/`clang-18` (+/-OpenMP) and `ASan+UBSan`. Active thinning varies 0.0181% on HG002 exome (44/242,507), 0.1153% on 60× chr20 (125/108,410), and 0/15 on WGS `chrM`.
- **Reverse-complement, CRAM & region invariance:** 0/0 diffs on 200 kb synthetic and 1–2 Mb Illumina/HiFi windows (1-Mb ONT: 2 SNP / 8 indel; 2-Mb ONT: 13 SNP / 7 indel, 4 ignoring genotype). Whole-chr20 RC shifts calibration-chunk draws: Illumina 35× 806 SNP / 375 indel (38/26 GIAB HC), HiFi 36× 2,623 / 892 (64/52 HC), ONT 3,834 / 2,823 (60/685 HC). BAM vs CRAM has 0/105,936 differing calls on chr20 35× and 0/90,854 on chr20 5× (identical `hap.py` SNP 0.8709 / indel 0.8086; 48/5,970 lines on 4-Mb 5× differ in non-call fields). Whole-vs-region (including single-chunk chrX PAR1 boundary `-r chrX:2600000-2800000` vs wide: 0/577 diffs) and split-half diffs are 0.
- **Structureless, haploid & memory-safety controls:** 0 FP across clean and noisy (0.25% error) structureless controls (0.25/1.0/4.0 Mb closed & open-gate, 50/50 hets recalled, plus 100 kb–1.2 Mb) and pure repeats; 7,405 haploid / 0 diploid / 0 het on HG002 chrY; 15/15 haploid `1` PASS on whole-genome HG002 chrM; clean exit under AddressSanitizer and UBSan.

## Trade-offs & Scope

- **ONT scope & exome mode:** Targets Illumina, HiFi, and ONT R10.4.1+ (Q20+) germline calling; legacy R9.4.1 small variants remain unsupported (SV 0.7969, 4.6× faster at 266.3 s). Both `chiasm small` (0.9870/0.9690 HG002, 0.9878/0.9710 HG004) and default `chiasm call` (0.9870/0.9659 HG002, 0.9881/0.9688 HG004) produce 0 haploid autosomal SVs, as does standalone `chiasm sv` (0/0 haploid autosomal SVs).
- **Male chrX PAR1 & non-PAR SVs:** Unified `chiasm call` and standalone `chiasm sv` share one `CopyNumber` estimator with 1-kb data-driven transition boundaries, producing byte-identical SV records on HG002 chrX:1–60 Mb (0/280 line diffs; PAR1 F1 0.4841, GT 0.9270, all three diploid `SHOX` DELs at 623–644 kb recovered, 202/203 PAR1 SVs and 9,386/9,426 small calls diploid with 1 haploid INS at low-mappability telomeric chrX:226,542; non-PAR F1 0.3987, GT 1.0000; de novo boundary at 2,781,857–2,782,161 vs GRCh38 2,781,479).
- **Full chr1 HiFi indel trade-off & memory profile:** Full 249 Mb chr1 HiFi runs 2.30× faster than v2.0.0 (251.0 s on an AVX-512 cloud node vs 577.7 s for v2.0.0 and 223.6 s for v1.10.0) at 61% less RAM (3.08 GB vs 7.93 GB in v2.0.0 and 10.18 GB in v1.10.0), while C/G 8–11 bp homopolymer EM calibration shifts full chr1 indel F1 from 0.9933 to 0.9883 (still +0.49 pp above best incumbent 0.9834; targeted for v2.2.0). Across the 18 open benchmarks at 6 threads, v2.1.0 is 1.33×–4.45× faster than v2.0.0 (0.63×–2.30× the wall time of v1.10.0: faster on 6 of 18 sets, up to 2.30× as long on the other 12), and uses lower RSS on 11 of 18 sets (modest +2 to +739 MB increases on seven Illumina chr20/chr21 sets, all <= 2.75 GB, supporting paired-end SV reconstruction). HG002 WGS MHC (30×) runs 2.63× faster than v2.0.0 (167.2 s vs 439.9 s for v2.0.0 and 48.4 s for v1.10.0) at 0.9893 SNP / 0.9868 indel F1.
- **Calibration-draw & known edge cases:** Across four calibration draws on Illumina and three on HiFi and ONT, shifting the 60-chunk draw shifts 2.94% of chr20 Illumina (0.121% HC), 3.39% HiFi (0.170% HC), and 14.6%/11.2% ONT on chr20/chr21 (1.34%/1.20% HC; F1 0.8829–0.8840 / 0.9094–0.9106 > Clair3). v1.x somatic mosaic calling is inactive; small-variant VCF `GT` is unphased (`0/1`) while heterozygous SVs may emit phased `GT` (`0|1`, `1|0`). 6 legacy test functions (7 of 202 tests) are `xfail` (see [CHANGELOG.md](CHANGELOG.md)). Standalone 16.5-kb 19,000× `chrM` shows thinning sensitivity (2/16 = 12.5%; whole-genome `chrM` is 15/15 haploid `1` with 0/15 thinning flips); split-read SVs ≤ 50 Mb.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the tables above report verified v2.1.0 numbers.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {2.1.0},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
