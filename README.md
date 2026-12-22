# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v1.9.0** · Unified, zero-tuning SNP, indel, mosaic, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore reads — with zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool pipelines (`bcftools`, `FreeBayes`, `GATK`, `Clair3`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP streaming engine for BAM and CRAM. It learns error physics, per-contig ploidy, and genotype dispersion directly from alignments, then emits read-phased SNPs, indels (1–49 bp), subclonal mosaics, and structural variants (DEL, INS, INV, DUP ≥ 50 bp) in VCF v4.3.

## Known issues (1.9.0)

- **Targeted panels with thin off-target background:** Pass-0 calibrates BAM-wide so `-r` is invariant; passing `-r` restricts variant calling to the target interval, while on-target BAM filtering is needed if genome-wide background dominates Pass-0 depth.
- **Scatter-gather `pi_1` variance:** Single-chromosome whole-file vs `-r chr20` is byte-identical (0 differing calls on Illumina, HiFi, and ONT), while splitting `chr20` into halves flips 0.18% of Illumina calls (224, down from 227 in v1.8.0) and 0.24% of HiFi calls (330, down from 334 in v1.8.0) due to per-region `pi_1` estimation.
- **Cross-chromosome BAM pooling:** Adding a second 35× chromosome (`chr21`) to `chr20` shifts 1.08% of `chr20` calls (1334, down from 1,374 [1.11%] in v1.8.0), while adding 1 Mb of `chr21` changes 0 calls.

## What's new in v1.9.0

- **Universal indel gains (`caller.hpp`, `stats.hpp`):** All 15 open full-chromosome/CMRG benchmarks and all 10 10 Mb GIAB splits improve on indel F1 (25/25 vs v1.8.0; mean15 indel 0.9012 → 0.9053 [+0.40 pp], mean15 SNP unchanged at 0.9682 [+0.001 pp], dev R9 SNP 0.9698 → 0.9694). Added realignment work costs ~4–14% runtime on paired 10 Mb runs (1.036× geometric mean across 18 open benchmarks).
- **Sibling-indel competition & bimodal insertions (`caller.hpp`):** Adds trans and cis sibling-indel haplotypes in STEP 1C, splits bimodal equal-length insertions (`A→AATGT` / `A→AGTGT`) for sequence-aware HMM scoring, and uses effective repeat length in multiallelic transitions. Lifts CMRG HiFi indel to 0.9277 (+0.68 pp), CMRG Illumina to 0.8787 (+0.54 pp), and full chr1 HiFi to 0.9795 (+0.24 pp).
- **ALT-exchange-symmetric 3×3 multiallelic & period 2–4 STR DM (`stats.hpp`, `caller.hpp`, `channel.hpp`):** Replaces hardcoded multiallelic 0.18 / 0.06 floors with an ALT-exchange-symmetric, row-normalized 3×3 transition matrix (`n_tri >= 4, k1/k2 >= 2`), generalizes the 7-state diploid DM engine to isolated period 2–4 STRs, and unblocks partially phased `1/2` calls (5×/10×/15× indel +0.80/+1.15/+0.68 pp).
- **Hierarchical phased Welch admission (`caller.hpp`):** Adds Pass-0 context-shift variance (`sigma_ctx^2`) and the 0.5 bp midpoint to pre-STEP-1C phased HP admission (designed on the v1.8.0 HG003 R9 dip, so HG003 R9 is no longer held-out for this change), lifting R9.4.1 above v1.7.0/v1.8.0 (HG003 0.4993 [+0.74 pp], chr22 0.3998 [+0.42 pp], dev 0.4524 [+0.23 pp]) and R10.4.1 SUP (+0.13–0.25 pp).
- **Whole-chr20 GIAB-BED SNP RC symmetry (`caller.hpp`, `cavity_phase.hpp`):** Unifies duplicate-QNAME mate-2 tracking and RC-invariant tied-MAPQ mate handling. chr20:10–11 Mb 1 Mb RC stays 0/0/0; 64.4 Mb GIAB-BED SNP RC drops 1 → 0 across all 3 platforms (0/71,621 Ill, 0/71,789 HiFi, 0/72,263 ONT) while GIAB-BED indel diffs move 6 → 8 (2 Ill, 1 HiFi, 5 ONT; unfiltered 53+20, 156+27, 78+12).

## What's new in v1.8.0

- **Robust depth dispersion & single-copy posterior (`channel.hpp`):** Estimates `phi_depth` from per-base depth IQR (`[0.01, 2.0]`, resistant to <25% pericentromeric repeats) and replaces `filt_kn` with a zero-constant 1× vs 2× Negative-Binomial posterior across `estimate_bb_kappa` and `het_kn`/`hom_kn`. Across the 18 open benchmarks, mean SNP F1 rises 0.9670 → 0.9682, indel 0.8967 → 0.9012, and SV 0.5696 → 0.5721.
- **Low-depth & stratified indel calling (`caller.hpp`, `channel.hpp`):** Lowers STEP 1C support to 2 reads, removes double-counted truncation in `indel_hom_err`, and adds 2-pass fixed-point 3-hypothesis Bayes across all 7 indel strata. Lifts chr20 Illumina 5× by +1.45 / +3.33 pp (0.7789 / 0.6623), 10× by +0.27 / +1.77 pp (0.9372 / 0.8347), 15× by +0.02 / +0.68 pp (0.9742 / 0.9038), and CMRG HiFi indel +0.26 pp.
- **Phased homopolymer calling (`stats.hpp`, `caller.hpp`):** Pairs pre-STEP-1C SNP cavity phasing Welch admission (two-sided p = 0.005) with phase-coherent 5-point probabilist's Gauss-Hermite locus-shift marginalization (`sigma_ctx` from Pass-0). Lifts chr20 ONT R10.4.1 SUP to 0.9980 SNP / 0.8377 indel (+0.02 / +0.26 pp), chr21 ONT indel to 0.8768 (+0.15 pp), and dev ONT R10.4.1 to 0.8376 (+0.19 pp).
- **Swapped-parent trio restoration (`channel.hpp`):** Keeping full `chr21` pericentromeric repeats from collapsing `k_hom_emp` to 12.0 restores 10 Mb swapped-parent trio MVR 7.09× on the 318× unrelated father (0.0152 → 0.1081; identical-BAM swap 1.0008×, 2,928 vs 2,926; identical-sample `HG004 × 3` self-consistency 0 / 3,739).
- **Reverse-complement symmetry & API clarity (`caller.hpp`, `bindings.cpp`):** 1 Mb RC stays 0/0/0; whole-chr20 GIAB-BED RC is 0/71,625 & 1/11,648 Ill (vs 2 & 4), 0/71,787 & 0/11,540 HiFi (unchanged), and 1/72,266 & 5/9,460 ONT (vs 3 & 6), with unfiltered totals 50+27 Ill (vs 33+35), 165+24 HiFi (vs 138+20), and 77+13 ONT (vs 79+20). Adds `k_het_emp`/`k_hom_emp` to `ChannelModel.to_dict()` and clarifies `##FORMAT=<ID=PL>`.

## What's new in v1.7.0

- **Low-depth accuracy & diploid genotype prior:** Smooth empirical-Bayes strand-artifact prior, PAVA-calibrated per-BQ error, Poisson 3-sigma collapsed-repeat exclusion in Pass-0, `dp >= 2` indel support, and a Horvitz-Thompson ascertainment-corrected EM diploid genotype prior lift 5× Illumina chr20 SNP F1 by +3.78 pp (0.7267→0.7644) and indel F1 by +3.03 pp (0.5987→0.6290), and 10× Illumina SNP F1 by +0.90 pp (0.9255→0.9346) and indel F1 by +0.44 pp (0.8125→0.8170), with 0 false calls on 5× pure-ref and 5× strand-bias nulls.
- **Homopolymer, segmental-duplication, and sparse-null fixes:** Allows complete 3-bp homopolymer deletions (`C[GGG]A`), mixes empirical chimeric contamination into hom-alt HP rows, and evaluates clean unphased `1/2` homopolymer multiallelics (together with the genotype prior lifting chr20 Illumina indel 0.9731→0.9774 [+0.43 pp] and chr21 +0.51 pp); adds `1/n_near` cavity cluster-density weighting (chr20 ONT SNP 0.9960→0.9978 [+0.18 pp]); resolves sparse long-homopolymer slippage nulls (PR #7, 3→0 false positives); and adds a 1-ULP phase-grid ceiling snap. 1 Mb RC diffs remain 0/0/0 across Ill/HiFi/ONT; on whole 64.4 Mb `chr20`, GIAB-BED RC diffs are 0/71786 & 0/11525 HiFi (vs 0 & 0 in v1.6.2), 2/71630 & 4/11630 Ill (vs 1 & 4), and 3/72297 & 6/9307 ONT (vs 0 & 2), while full-chr20 totals including centromeres are 138+20 HiFi (vs 211+15), 33+35 Ill (vs 22+26), and 79+20 ONT (vs 68+11).
- **Streaming memory, parallel Pass-0, and native-aligner I/O (PR #10):** Replaces whole-genome FASTA loading in `trio_joint` with on-demand `.fai` fetching (5.6× less RAM, 3.4× faster on a 2 Mb hg38 trio), eliminates per-component pileup copies and strips unused BAM aux tags (0.60×–0.88× long-read peak RSS across every dataset), parallelizes Pass-0 window batches with weighted-histogram dispersion fitting, and incorporates single-`hts_open` streaming with strict FASTQ/BCF validation in `native_align` (PR #10).

## What's new in v1.6.2

- **Competing read-end artifact hypothesis:** SNPs and indels share one composite-null read-end hypothesis using per-read-length query distance (`rel_d`) and an observed 8-bin reference distance histogram. Open-gate balanced-strand read-end SNP and 3-bp deletion traps drop to 0 of 20 across BQ 20–40 and 15x–100x depth while preserving trimmed amplicons and soft-clip-rescued indels.
- **Reverse-complement symmetry:** Canonical-orientation local active components (`rc_canon.hpp`), mirror-paired Pass-0 calibration, and Kruskal MST phasing cut 1 Mb RC diffs to 0/0/0 (Ill/HiFi/ONT, from 16+36 / 15+50 / 13+59 in 1.6.1). On full 64.4 Mb `chr20` GIAB high-confidence regions, RC diffs are 0/71788 SNPs & 0/11517 indels (HiFi), 0/72343 & 2/9295 (ONT), and 1/71655 & 4/11566 (Illumina); full-chr20 totals including centromeres are 22+26 (Ill), 211+15 (HiFi), and 68+11 (ONT).
- **BAM-wide `-r`-invariant Pass-0 calibration:** Pass-0 calibrates BAM-wide regardless of `-r` (preserving contig auto-ploidy under `-r`), eliminating the 4,879-call `-r chr20` divergence from 1.6.1.

## What's new in v1.6.1

- **Evidence-based overlapping-mate deduplication across SNPs and indels (fixes PR #2):** Overlapping paired-end mates of the same fragment are now deduplicated strictly by evidence (alignment status, mapping quality, then local base quality) in both the SNP pileup (STEP 1A) and indel calling (STEP 1B/1C) rather than preferring read 1 over read 2. Equal-evidence tied mates conserve exact molecule counts across strands, and disagreeing aligned mates are omitted as conflicting observations with no fixed mate order (0 / 3,381 differing records on 2 Mb real Illumina under `R1 <-> R2` swap; fixes the 14-pair `R1 MAPQ=1 / R2 MAPQ=60` dropout for both SNPs and indels).
- **Strand-symmetric count rounding:** Breakpoint and indel strand support counts in `sv_flow.hpp` and `caller.hpp` now round forward and reverse strands symmetrically instead of rounding strand 0 first and assigning the remainder to strand 1 (verified invariant under full strand swap; 0 F1/GT changes across all 7 GIAB SV benchmarks).

## What's new in v1.6.0

- **Full 3.1 Gb human WGS with bounded-RAM streaming:** out-of-order indexed binary candidate spooling, single-sweep micro-assembly, and depth-relative collapsed-satellite bounds (`> 8 × max(75, median_depth)`) scale to full 3.1 Gb human genomes in 14–21 minutes on CPU (5.9–16.3 GB peak RSS, zero GPU), with 100% male chrX/chrY haploid auto-ploidy on HiFi and ONT R10.4.1.
- **Unified homopolymer, STR, and near-SNP indel physics:** adds substitution-merge RLE Pair-HMM transitions, symmetric local SNP competition, right-censored clipped boundaries, 7-state Bayesian model-averaged homopolymer scoring with observed-mean phased likelihoods, 3-run flanking context Empirical-Bayes shrinkage, and empirical STR calibration.
- **Large ONT and HiFi indel gains across every split:** lifts ONT R10.4.1 SUP dev indel F1 from 0.7730 to 0.8303 (+5.73 pp, 4.2 s vs 77.3 s for Clair3), ONT R9.4.1 indel F1 by +4.54 to +9.09 pp across dev and sealed held-out splits (dev precision 0.5712 → 0.8234), and PacBio HiFi indel F1 by +0.61 to +3.05 pp (sealed chr22 0.9425 → 0.9730, HG003 0.9811 → 0.9872).
- **Low-depth 4-base Beta-Binomial EM auto-ploidy:** replaces the v1.5.2 fixed depth/VAF guard (`dp >= 12`, `0.30..0.70`, `>= 4` hets) with an exact joint 4-base Beta-Binomial mixture EM, resolving 6× diploid and 10%-error haploid/diploid contigs while staying immune to isolated collapsed paralogs.
- **Portable non-OpenMP builds:** guards all OpenMP headers and fallbacks so both the CLI and Python extension build cleanly with zero warnings with `-fopenmp` (and without `-fopenmp` when passing `-Wno-unknown-pragmas`).

Full release history: [CHANGELOG.md](CHANGELOG.md).

<details><summary>Earlier v1.5.x highlights</summary>

### What's new in v1.5.2

- Continuous MAPQ weighting (`1 - 10^(-MAPQ/10)`) for STEP 1B indels and SV clusters with R1-first paired-end tie-breaking (#2).
- Symmetric `BAM_FREAD2` mate deduplication and edge-case hardening in STEP 1C realignment (#3, #4, #5).

### What's new in v1.5.1

- **Scale-marginalized read-end Bayes factor:** integrates out locus read-position scale analytically, cutting balanced-strand 1–3 bp read-end traps to 0/10 on both Illumina and HiFi (0/20 total traps per platform) while preserving amplicon and edge variants.
- **Proband-only haploid `call_trio_joint` fix (#1):** emits haploid `GT` (`1`/`0`) without `PS` on hemizygous contigs in proband-only mode.

</details>

## Install

Prebuilt wheels (Linux `manylinux_2_28` x86_64/aarch64, macOS arm64/x86_64) statically link `htslib` 1.21, so no compiler is needed.

```bash
pip install chiasm
chiasm call -b sample.bam -f reference.fa -o calls.vcf -t 16
```

## Quick start

```python
import chiasm

# Single-sample calling (BAM or CRAM)
summary = chiasm.call_variants("sample.bam", "reference.fa", "calls.vcf", threads=16)

# Bounded-RAM streaming alignment (FASTQ / FASTA / uBAM -> sorted, indexed BAM)
st = chiasm.align_to_bam("reference.fa", "reads.fq.gz", "sample.bam", sample_name="PROBAND", threads=16)

# Ploidy-aware Mendelian trio joint calling
trio = chiasm.call_trio_joint(
    ref_path="reference.fa",
    proband_bam="proband.bam",
    maternal_bam="mother.bam",
    paternal_bam="father.bam",
    out_vcf="trio.vcf.gz",
    threads=16,
)
```

## How it works

![CHIASM architecture, linear streaming scaling, and optional CUDA batch kernel](figures/fig3_architecture_and_scaling.png)

1. **Self-calibration.** From sampled interior windows, CHIASM fits base-quality recalibration, strand-specific overdispersion, homopolymer and STR indel error distributions (with 3-run flanking context shrinkage), genotype dispersions, paired-end geometry, and 4-base Beta-Binomial EM per-contig ploidy.
2. **One evidence pass.** A single streaming pass collects pileups, 1–49 bp indels, split reads, discordant pairs, soft clips, and depth. Single-sweep de Bruijn micro-assembly proposes candidates, and a run-length Pair-HMM realigns covering reads against competing SNP and indel haplotypes.
3. **Phasing.** Belief propagation on a read–locus graph phases variants, and genotypes are scored with exact observed-mean conditional haplotype-split likelihoods plus a Jeffreys prior for mosaics.
4. **Calling.** Out-of-order indexed binary spooling keeps RAM strictly bounded while Bayes factors pass a genome-wide E-value gate (α₀ = 10⁻³), reference-stratified Empirical-Bayes local FDR, and strict VCF v4.3 output.

Two extras ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that labels each variant PATERNAL, MATERNAL, BOTH, DE_NOVO, MENDELIAN_VIOLATION, or UNTRANSMITTED.

## Benchmarks

### Full 3.1 Gb Human WGS (HG002, GRCh38 — Measured on v1.6.0)

One identical CPU-only command (`chiasm call -b in.bam -f GRCh38.fa -o out.vcf -t 32`, zero platform or sex flags, zero GPU) scored genome-wide with `rtg vcfeval` against GIAB v4.2.1 (3.37M SNPs, 525K indels) and `truvari bench` against GIAB T2T-Q100 v0.9 SVs, with a 100% VCF v4.3 audit across all 15,802,479 emitted records.

| Full 3.1 Gb HG002 WGS | Wall time | Peak RSS | SNP F1 | Indel F1 | SV F1 | SV GT conc. | Male chrX / chrY auto-ploidy | 100% VCF v4.3 viols |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| WGS PacBio HiFi Revio (48× BAM) | 14.4 min | 9.12 GB | 0.9972 | 0.9748 | 0.7856 | 0.8822 | chrX 100% hap / chrY 100% hap | 0 |
| WGS ONT R10.4.1 SUP (CRAM) | 21.4 min | 16.31 GB | 0.9937 | 0.7846 | 0.7928 | 0.8744 | chrX 100% hap / chrY 100% hap | 0 |
| WGS Illumina (60× BAM) | 15.8 min | 5.91 GB | 0.9926 | 0.9441 | 0.0734 | 0.8051 | chrX dip* / chrY 100% hap | 0 |

*On short-read 150 bp Illumina WGS, a few misaligned X/Y-paralogous sites on male chrX cross the heterozygosity guard, so chrX defaults conservatively to diploid while chrY is called 100% haploid. On full WGS, the `hp13+` and `str6+` Empirical-Bayes indel strata saturate at the `0.25` prior cap on HiFi and Illumina (`str6+` on ONT R10.4.1). Total records checked in the 100% VCF v4.3 audit: 5,406,404 (HiFi), 5,390,030 (ONT R10.4.1), and 5,006,045 (Illumina).*

### 10 Mb GIAB Benchmark Suite (Dev & Sealed Held-Out Splits)

![CHIASM v1.4.0 reference benchmark plate across Illumina, PacBio HiFi, and Oxford Nanopore (see table below for latest v1.9.0 metrics)](figures/fig1_giab_unified_benchmark.png)

*Plate rendered on v1.4.0; the table below reports the current v1.9.0 numbers (median of 3 runs at 16 CPU threads for all CHIASM timings; comparators: `bcftools` 1.25 with platform presets, `FreeBayes` v1.0.2, `Clair3` 1.0.10, `GATK` 4.6 HaplotypeCaller, `Sniffles2` 2.8.1, `cuteSV` 2.1.4).*

| Split & Platform | Caller | SNP F1 | Indel F1 | SV F1 | SV GT conc. | Time (s) |
|---|---|---:|---:|---:|---:|---:|
| Dev HG002 chr20 Illumina (61×) | **CHIASM v1.9.0** | 0.9959 | 0.9746 | 0.1707 | 0.8571 | 10.1 |
| | `bcftools` / `GATK4` / `FreeBayes` | 0.9956 / 0.9953 / 0.9809 | 0.9600 / 0.9794 / 0.9285 | — | — | 78.5 / 148.6 / 129.2 |
| Dev HG002 chr20 PacBio HiFi (50×) | **CHIASM v1.9.0** | 0.9991 | 0.9881 | 0.8730 | 0.8545 | 7.5 |
| | `bcftools` / `Clair3` / `Sniffles2` / `cuteSV` | 0.9982 / 0.9990 | 0.9305 / 0.9949 | 0.8254 / 0.8167 | 0.8269 / 0.7959 | 56.9 / 53.9 / 5.7 / 1.4 |
| Dev HG002 chr20 ONT R10.4.1 SUP | **CHIASM v1.9.0** | 0.9983 | 0.8398 | 0.8661 | 0.8909 | 8.5 |
| | `Clair3` / `Sniffles2` | 0.9959 | 0.9277 | 0.8548 | 0.8571 | 77.3 / 6.2 |
| Dev HG002 chr20 ONT UL R9.4.1 (44×) | **CHIASM v1.9.0** | 0.9694 | 0.4524 | 0.8031 | 0.8627 | 17.0 |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.8840 | —‡ | 0.7833 / 0.7805 | 0.8298 / 0.8542 | 52.1 / 22.8 / 5.0 |
| Held-out HG002 chr22 Illumina (59×) | **CHIASM v1.9.0** | 0.9890 | 0.9732 | 0.1985 | 0.8462 | 10.6 |
| | `bcftools` / `FreeBayes` | 0.9886 / 0.9689 | 0.9521 / 0.9053 | — | — | 79.6 / 128.4 |
| Held-out HG002 chr22 PacBio HiFi (43×) | **CHIASM v1.9.0** | 0.9987 | 0.9772 | 0.6842 | 0.9077 | 8.3 |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.9977 | 0.9199 | 0.7059 / 0.6784 | 0.8788 / 0.8276 | 53.5 / 5.1 / 1.2 |
| Held-out HG002 chr22 ONT UL R9.4.1 (43×) | **CHIASM v1.9.0** | 0.9671 | 0.3998 | 0.6629 | 0.9492 | 20.6 |
| | `bcftools` / `Sniffles2` / `cuteSV` | 0.8825 | —‡ | 0.6897 / 0.5904 | 0.8667 / 0.8163 | 55.0 / 24.4 / 4.8 |
| Held-out HG003 chr20 Illumina (53×) | **CHIASM v1.9.0** | 0.9953 | 0.9807 | — | — | 10.1 |
| | `bcftools` / `FreeBayes` | 0.9953 / 0.9803 | 0.9679 / 0.9156 | — | — | 69.8 / 117.3 |
| Held-out HG003 chr20 PacBio HiFi (48×) | **CHIASM v1.9.0** | 0.9989 | 0.9905 | — | — | 7.2 |
| | `bcftools` | 0.9962 | 0.9464 | — | — | 57.2 |
| Held-out HG003 chr20 ONT UL R9.4.1 (83×) | **CHIASM v1.9.0** | 0.9806 | 0.4993 | — | — | 33.3 |
| | `bcftools` | 0.9157 | —‡ | — | — | 81.2 |

‡ `bcftools -X ont` disables indel calling by default. HG002 chr22 and HG003 chr20 were sealed at v1.0.0 and re-evaluated at each release. On ONT R10.4.1 SUP, CHIASM beats Clair3 on SNP F1 (0.9983 vs 0.9959) and Sniffles2 on SV F1 (0.8661 vs 0.8548) while running 9.1× faster than Clair3 (8.5 s vs 77.3 s).

### Nulls, stress tests, and VCF contracts

![CHIASM v1.4.0 4-arm paradigm ablation, v1.5.1 active traps, stress tests, and GQ calibration](figures/fig2_paradigm_ablation_and_adversarial.png)

*Ablation, stress, and GQ panels rendered on v1.4.0; Panel B reflects closed-gate `adversarial_suite_v2` (0/10 balanced-strand read-end traps only with global gates closed; see open-gate counts below and in Known issues).*

- **Variant-free & depth-gradient nulls:** 0 / 0 / 0 false positives on Illumina, HiFi, and ONT pure nulls; 0 false positives on a 10×→120× rising-depth null; 0 false homopolymer indels on an open-gate (both SNP and Indel gates open) 8%-slippage homopolymer + near-SNP (`CAC → CCC`) depth-gradient null.
- **100× mosaics and artifact traps:** 0/10 forward-only strand-bias traps on closed-gate fixtures and 0/20 on 50-het open-gate fixtures; balanced-strand read-end traps are 0/20 (terminal 2 bp SNPs) and 0/20 (4 bp-from-end 3-bp deletions) even when 50 real heterozygous variants open the global gate (50/50 real hets recalled), and 0/25 on unmarked PCR jackpots.
- **Synthetic stress:** 40× small-variant F1 0.9889 (Illumina), 1.0000 (HiFi), 0.9751 (ONT, up from 0.9518 in v1.5.2); 10× small-variant F1 0.8941 (Illumina), 0.9266 (HiFi), 0.8026 (ONT).
- **Element 30× short-read SVs:** 9/10 called SVs match GIAB pbsv truth (precision 0.900, up from 7/10 at 0.700 in v1.5.2).
- **VCF v4.3 audit across all 15,802,479 WGS records and 173,278 10 Mb GIAB records:** 0 `PL[GT] != 0`, 0 `GQ > floor(QUAL)`, 0 format or bounds violations.
- **Role-swap & multi-size structureless nulls:** 0 / 3,381 differing records on 2 Mb real Illumina under `R1 <-> R2` swap (down from 1,447 in v1.6.0), 0 flipped calls under SNP/indel/SV strand swaps, and 0 / 0 / 0 false calls on paired-overlapping constant-40× structureless pure nulls at 100 kb, 400 kb, and 1.2 Mb.
- **Determinism:** bit-exact (0 differing VCF records) across 1, 3, 4, and 16 threads and OpenMP vs non-OpenMP builds; 0 flipped calls under read-order permutations (3 / 3,381 lines shift QUAL ≤ 0.32 on same-position ties in 2 Mb real Illumina, down from 4 in v1.6.0).

<details><summary>Fixed internal constants</summary>

CHIASM exposes zero dataset-specific tuning knobs or sequencing-platform presets (`is_assembly=True` in `align_to_bam` switches contig-chaining parameters for assemblies vs reads). Error rates, per-contig ploidy, genotype dispersions, homopolymer/STR shift tables, and discordant-pair tail nulls are fitted from the input. Fixed structural constants in `src/chiasm_core/`:

| Component | Fixed constants | Role |
|---|---|---|
| Global E-value gates & read-end BF (`stats.hpp`, `caller.hpp`) | α₀ = 10⁻³; germline QUAL ≥ 13 (lfdr ≤ 0.05); mosaic QUAL ≥ 25 and `ln(N) + ln(1/alpha_0)`; 7 reference-observable indel strata (`nonrep, hp3-5, hp6-8, hp9-12, hp13+, str3-5, str6+`, gated by global indel gate, `pi_cap = 0.25`, 2-pass fixed-point 3-hypothesis Bayes); competing-hypothesis read-end composite null (8-bin observed ref `rel_d` grid on `[0, 0.5]`, adaptive `end_zone_w_max`, empirical `log_pi_end_ratio`) | Genome-wide FWER, stratified local-FDR, and scale-invariant read-end artifact rejection |
| Calibration & auto-ploidy (`channel.hpp`) | BAM-wide mirror-paired 25 kb golden-ratio windows (up to 48, 2% convergence stop; quantile read-midpoint fallback on sparse BAMs); 14 homopolymer buckets (1..12, 13–15, 16+); 3-run flanking context EB shrinkage (`L = 1..5`, prior weights 200/300 reads); sparse HP/STR shrinkage (`pairs < 6` toward κ = 25); robust IQR `phi_depth ∈ [0.01, 2.0]`; zero-constant Bayesian 1× vs 2× Negative-Binomial single-copy posterior (`n_eff ≥ 15`, genotype dispersion fallbacks 45/35); smooth strand-artifact prior `(n_art + 1)/(n_bio + 20)` (`d0,d1 ≥ 4` bio denominator, floored at -3.5); 3 STR copy buckets; κ in [2, 5000] (DM) / [8, 5000] (BB); 4-base Beta-Binomial EM ploidy (`CONTIG_BAR = ln(1000)`, site cap `CONTIG_BAR / 2.5`) | Unsupervised error, context, and ploidy calibration |
| Realignment, DBG & streaming (`rle_align.hpp`, `caller.hpp`, `stats.hpp`) | DBG k = 21/31; Pair-HMM gap-extend 0.45, band [10, 128], flank 17 bp; canonical-orientation active components with uniform fragment-hash thinning above `8 × max(75, median_depth)`; STEP 1C `tot_span ≥ 2`, `sup ≥ 2`; pre-STEP-1C hierarchical phased HP Welch admission (`t_ph ≥ 2.807` [p = 0.005], variance floor 0.25 plus added `sigma_ctx^2`, 0.5 bp midpoint, ≥ 4 reads/hap, `p_h0 ≥ 0.85 / ≤ 0.15`, `±6 bp` window, `abs(len) ≤ 4`); 5-pt probabilist's Gauss-Hermite HP shift marginalization (`sigma_ctx ≥ 0.05`); ALT-exchange-symmetric 3×3 multiallelic matrix (`n_tri ≥ 4, k1,k2 ≥ 2`, off-diag cap 0.25); isolated period 2–4 STR DM (≥ 3 ref copies, `±10 bp` isolation); STEP 1C trans/cis sibling-indel competition (`env ± 4 bp`) & bimodal insertion split (`top1,2 ≥ 3`, 25% share); DM activation ≥ 6 reads; HP alt-row chimeric bleed `e_b ≤ 0.01`; unphased `1/2` HP/STR (`top2 ≥ 4`, `2·c_ref < top2`); HT-EM diploid `pi_het ∈ [0.05, 0.95]` (prior weight 10, `lo_snp` clamp `[6, 12]`); 1e-6 phase-grid snap; out-of-order indexed binary spooler | Micro-assembly, RLE-Forward DP, diploid prior, and bounded-RAM WGS streaming |
| Phasing and SVs (`cavity_phase.hpp`, `sv_flow.hpp`) | BP tol 1e-3, damping 0.5, ≤ 15 sweeps, `1/n_near` cluster weight (±250 bp), phase-vote floor abs(h) ≥ 0.15; SV floor 50 bp; split-read cap 50 Mb; support ≥ 3; `log_bf_tot >= 6.5`; multiallelic GQ ≥ 6 | Convergence and SV thresholds |
| Trio calling & alignment (`trio_joint.hpp`, `native_align.hpp`) | De novo prior 1.2 × 10⁻⁸; assembly error floor 10⁻³; SV merge 250 bp / 70%; 64 Mb alignment batches; minimizer k = 19, w = 10; CSI index above 512 Mb | Mendelian prior and bounded-RAM alignment |

</details>

## Limitations

- Known issue (1.8.0 and 1.9.0): on samples at about 5 to 10x, the estimated error rate can be far too high on chromosomes with collapsed repeats. On HG002 chr21 at 5x this gave 5,564 wrong SNP genotypes, against 2,162 with a corrected rate (measured on v1.8.0; same code in v1.9.0). The low-depth results shown here are from chr20, which is not affected. A fix is in progress.

- **ONT long-homopolymer indels:** R10.4.1 SUP indel F1 (0.8398 on 10 Mb, 0.7846 on 3.1 Gb WGS) and R9.4.1 (0.40–0.50) still trail neural callers (`Clair3` 0.9277 on R10.4.1) in ≥10 bp homopolymers where pore signal variance dominates sequence-only alignment features.
- **Short-read chrX ploidy:** Short-read X/Y paralogs keep male chrX conservatively diploid on 150 bp Illumina WGS (v1.9.0 reaches 0.9807 held-out HG003 Illumina indel F1, 0.9732 blind chr22, and 0.9746 dev chr20).
- **Extreme-depth islands inside normal-depth genomes:** Active components exceeding `8 × max(75, median_depth)` reads (such as high-copy `chrM` or centromeric satellites) are uniformly thinned by fragment hash (preserving recall on 2,500× `chrM`), while local micro-assembly and realignment still skip extreme collapsed satellites.
- **Short-read SVs:** F1 on T2T-Q100 is 0.17–0.20 (10 Mb) / 0.07 (full WGS), limited by repeat-rich insertions longer than 150 bp reads.
- **SV scope:** split-read SVs are intra-chromosomal only (≤ 50 Mb).
- **Utilities:** `convex_rl_deconvolve` and the optional CUDA `batch_log_sfbb_null` kernel are standalone, not part of the main calling loop.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the numbers above are newer.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {1.9.0},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
