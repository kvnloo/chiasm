# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v2.3.0** · Unified, zero-tuning germline SNP, indel, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore (R10.4.1+ and legacy R9.4.1) reads — with zero training data and zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool variant pipelines (`Clair3`, `GATK HaplotypeCaller`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP engine for BAM and CRAM files. It learns error physics, repeat slippage, allele balance, and copy number per file, then calls small variants (< 50 bp) via local haplotype assembly alongside SVs (≥ 50 bp) via homolog assembly. Every remaining numerical constant is audited openly in [`docs/constants.md`](docs/constants.md).

## What's new in v2.3.0

- **Continuous-tract split-read SV assembly (`caller.hpp`, `sv_survey.hpp`):** Connects primary and `SA:` supplementary arms across continuous structural tracts (using inclusive unplaced-gap boundary guards in `Alignment::spell()` and full-tract exposure ownership before symbolic proxy fallback), lifting official GIAB HG002 T2T-Q100 v0.9 SV F1 by **+1.42 pp** on PacBio HiFi Revio 48× (0.9328 to **0.9469**, +10 TPs, -6 FPs, GT 0.9816, +18.43 pp above Sniffles2) and **+0.54 pp** on ONT R10.4.1 (0.9406 to **0.9459**, +5 TPs, -1 FP, GT 0.9710, +15.80 pp above Sniffles2) while preserving Illumina 35× SV (0.5836 sliced, 0.6022 intact-mate 43 GB full-WGS chr21) with zero accuracy loss — raising mean 3-dataset SV F1 +0.65 pp to **0.8255** (+22.40 pp above best tested incumbents).
- **SIMD acceleration & compact in-memory tables (`alignment_grid.hpp`, `words.hpp`, `ordinal.hpp`, `sv_storage.hpp`, `hap/`):** Holds reads and tables more compactly in memory and adds explicit runtime-dispatched AVX-512/AVX2/scalar kernels (Suzuki–Kasahara `int8_t` antidiagonal DP, batch-packed `Tile<16/8/1>` Viterbi realignment, single-row anti-diagonal Polya-urn occupancy, fused `transit_<Exit>()` DP, transposed 8-wide reference-pile conditioning, AVX2 `base_errors`, and AVX-512 `vpopcntdq` prefix scanning, verified bit-exact by direct 9-kernel scalar/AVX2/AVX-512 parity tests). Across all 18 open GIAB benchmarks on uniform 6-thread AMD EPYC 9B14 nodes, v2.3.0 is **1.09×–1.50× faster in CPU time** (total 10698.7 s to 8453.6 s, **1.27× faster**; less CPU time in all 22 measured runs) and **1.04×–1.41× faster in wall time** against the quicker of two v2.2.0 runs (total 2068.3 s to 1763.6 s, **1.17× faster**; 1.32× against the v2.2.0 run on the same machine, which always went first), while cutting peak RSS on 16 of 18 open sets — led by full 249 Mb chr1 HiFi (wall 228.7 s to **190.6 s**, **1.20×** faster, peak RSS 3518 MB to **2029 MB**, **-42.3%**), chr21 Illumina SV (3174 MB to **1967 MB**, **-38.0%**), chr21 Illumina 35× (2854 MB to **1850 MB**, **-35.2%**), full-WGS chr21 (160.1 s to **97.3 s**, **1.65×** wall, **-33.4%** RSS), and full-WGS male chrX (135.8 s to **61.6 s**, **2.20×** wall), all against the quicker v2.2.0 run.
- **Repeat-bias & one-sided gap-quality haplotype modeling + two-sided anchor-edge bounds repair (`hap/`):** Adds one-sided gap/own quality weighting inside haplotype scoring, stronger repeat-bias modeling, and a symmetric two-sided anchor-margin deletion guard (`As + 30` / `Ae - 30`) fixing an out-of-bounds read-anchor crash on long deletions reaching window margins. Leads all **33 / 33** scores across 18 open GIAB sets (8 of 30 small-variant leads under 0.2 pp; smallest +0.016 pp on chr20 HiFi SNPs), lifting mean 15-dataset indel F1 **+0.08 pp** to **0.9563** (+2.68 pp over best tested incumbents) and mean SNP F1 to **0.9858**: HG002 CMRG ONT R10.4.1 indel rises **+0.34 pp** to **0.8827**, chr20 Illumina 5× indel rises **+0.23 pp** to **0.8154**, CMRG HiFi indel rises **+0.20 pp** to **0.9884**, chr20 ONT R10.4.1 indel rises **+0.16 pp** to **0.8934**, CMRG Illumina 35× indel rises **+0.13 pp** to **0.9635**, and legacy ONT R9.4.1 (chr20:10–20 Mb) indel jumps another **+2.05 pp** (0.4841 to **0.5045**, CPU 1026.9 s to 696.8 s, 1.47× faster) while un-xfailing `test_v162_readend_rc_pass0.py` (0/10 unpaired read-end trap FPs).
- **Audited constants registry (`docs/constants.md`):** Publishes a complete public audit of retired constants, tracked sensitivity targets, and `0.5× / 2.0×` perturbation sweeps across all four sequencing regimes.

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

![CHIASM v2.3.0: how it works, CPU time and peak memory against v2.2.0 in 22 runs, and clock time against two runs of v2.2.0](figures/fig3_architecture_and_scaling.png)

*Figure 3: How CHIASM works (A). CPU time and peak memory of v2.3.0 and v2.2.0, run on the same AMD EPYC 9B14 machine with 6 threads, on the 18 open sets and four more runs (B): less CPU time in all 22, less memory in 19. Clock time against two runs of v2.2.0 (C), because the version that runs first is slower.*

1. **Canonical orientation & self-calibration from the input BAM/CRAM.** CHIASM assigns each contig a canonical physical orientation chart, then learns 7-mer word indel rates, proportional-odds repeat slippage and lost-count laws, Polya-urn overdispersion, allele balance, paralog mixtures, and one unified copy-number map with 1-kb boundaries directly from the reads with zero platform flags.
2. **Learned-law realignment & local haplotype assembly (< 50 bp).** Multi-difference local read windows are realigned with batch-packed SIMD Viterbi under the learned word and repeat laws, then assembled jointly across SNPs, indels, and short tandem repeats with one-sided gap-quality weighting and internal read-backed phasing.
3. **Continuous-tract homolog & donor-bridged assembly for structural variants (≥ 50 bp).** Long reads (linking primary and `SA:` supplementary arms across continuous structural tracts) and paired short-read fragments assemble diploid structural alleles across clipped ends, split alignments, self-referential donor bridges, and batched discordant mates, registered with SIMD dual-affine alignment and scored jointly with exact observable exposure and depth evidence.
4. **Unified streamed VCF output.** Small variants (< 50 bp) and structural variants (≥ 50 bp) are partitioned cleanly at 50 bp, restored from the canonical physical frame to native coordinates, streamed per contig in deterministic order, and emitted as valid VCF v4.3.

Two companion tools ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that annotates inheritance (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`).

## Benchmarks

![Accuracy of CHIASM v2.3.0, v2.2.0 and the best other caller on 18 open GIAB sets, and of v2.3.0 and v2.2.0 on a whole-genome Illumina file and older ONT R9.4.1 reads](figures/fig1_giab_unified_benchmark.png)

*Figure 1: Small variants (A) and structural variants (B) of v2.3.0, v2.2.0 and the best other caller on the 18 open sets; whole-genome Illumina structural variants (C) and older ONT R9.4.1 reads (D) against earlier CHIASM versions. The figure and the tables below report verified unified CHIASM v2.3.0 results (`chiasm call`, 6 threads on uniform AMD EPYC 9B14 nodes, zero platform flags) against GIAB v4.2.1 / CMRG v1.00 (`hap.py` + `vcfeval`) and GIAB HG002 T2T-Q100 v0.9 (`GRCh38_HG2-T2TQ100-V0.9_dipcall-z2k.vcf.gz`, `truvari bench`), leading all 33 / 33 scores across 18 open sets.*

### Open 15-Dataset Small-Variant Suite (Illumina 5×–60×, PacBio HiFi, ONT R10.4.1 SUP)

| Benchmark Dataset | CHIASM v2.3.0 SNP F1 | Best Incumbent SNP F1 | CHIASM v2.3.0 Indel F1 | Best Incumbent Indel F1 | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 CMRG HiFi Revio 48× | 0.9978 | 0.9835 | 0.9884 | 0.9146 | 45.0 | 1102.1 |
| HG002 CMRG Illumina 35× | 0.9758 | 0.9648 | 0.9635 | 0.9451 | 54.8 | 1189.0 |
| HG002 CMRG ONT R10.4.1 | 0.9955 | 0.9752 | 0.8827 | 0.8278 | 79.5 | 1194.0 |
| HG004 chr20 Illumina 35× | 0.9974 | 0.9957 | 0.9962 | 0.9901 | 119.9 | 1403.5 |
| HG004 chr20 Illumina 10× | 0.9726 | 0.9556 | 0.9451 | 0.8828 | 42.1 | 1068.0 |
| HG004 chr20 ONT R10.4.1 SUP | 0.9993 | 0.9986 | 0.8934 | 0.8732 | 112.1 | 1514.3 |
| HG004 chr20 HiFi Revio 36× | 0.9992 | 0.9990 | 0.9924 | 0.9798 | 76.7 | 1298.0 |
| HG004 chr21 Illumina 35× | 0.9974 | 0.9951 | 0.9947 | 0.9904 | 93.1 | 1850.0 |
| HG004 chr21 HiFi Revio 36× | 0.9996 | 0.9988 | 0.9955 | 0.9888 | 86.9 | 1390.8 |
| HG004 chr21 ONT R10.4.1 SUP | 0.9988 | 0.9951 | 0.9168 | 0.9054 | 104.9 | 1525.5 |
| HG004 chr20 Illumina 5× | 0.8711 | 0.8085 | 0.8154 | 0.7392 | 32.2 | 842.8 |
| HG004 chr20 Illumina 15× | 0.9912 | 0.9830 | 0.9772 | 0.9432 | 53.2 | 1307.8 |
| HG004 chr20 Illumina 30× | 0.9964 | 0.9952 | 0.9932 | 0.9839 | 114.0 | 1755.2 |
| HG004 chr20 Illumina 60× | 0.9970 | 0.9964 | 0.9958 | 0.9940 | 186.8 | 2460.1 |
| HG004 Full chr1 HiFi 36× | 0.9984 | 0.9979 | 0.9940 | 0.9834 | 190.6 | 2029.3 |
| **Mean (15 small-variant sets)** | **0.9858** | 0.9762 | **0.9563** | 0.9294 | — | — |

### Structural Variant Suite (HG002 chr21, GIAB T2T-Q100 v0.9 `dipcall-z2k`)

| SV Benchmark Dataset | CHIASM v2.3.0 SV F1 | CHIASM v2.2.0 SV F1 | Best Incumbent SV F1 | SV GT Conc. | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 chr21 SV Illumina 35× | 0.5836 | 0.5836 | 0.2539 | 0.9213 | 98.0 | 1966.8 |
| HG002 chr21 SV HiFi Revio 48× | 0.9469 | 0.9328 | 0.7626 | 0.9816 | 106.3 | 1746.9 |
| HG002 chr21 SV ONT R10.4.1 | 0.9459 | 0.9406 | 0.7879 | 0.9710 | 167.3 | 3113.2 |
| **Mean (3 SV sets)** | **0.8255** | 0.8190 | 0.6015 | 0.9580 | — | — |

*Tested incumbents: `Clair3 2.0.6`, `GATK HaplotypeCaller 4.6.2.0`, `bcftools 1.25`, `FreeBayes 1.3.10`, `Manta 1.6.0`, `Sniffles2 2.8.1`, and `cuteSV 2.1.4`. Peak RSS is reported in MB = 1,024 × 1,024 bytes (MiB), matching Figure 3B (highest peak on the 18 open sets 3113.2 MB = 3.04 GiB). On intact-mate 43 GB full-WGS HG002 chr21 (where inter-chromosomal discordant mates are preserved), CHIASM v2.3.0 holds 0.6022 T2T-Q100 SV F1 (GT 0.9036) while running 1.65× faster in wall time (160.1 s to 97.3 s, against the quicker of two v2.2.0 runs) with 33.4% lower peak RSS (2961 MB to 1971 MB).*

### Adversarial Nulls, Invariants, and Safety Gates

![CHIASM v2.3.0: calls that change when all of chr20 is reversed, 29 negative controls with one false call, trio controls, and copy number](figures/fig2_paradigm_ablation_and_adversarial.png)

*Figure 2: Reversing every read of chr20 changes 0 of 422,268 calls (A). Five classes of negative control and software checks (B): one false call in 29 tests, a known one at 5× depth. Trio controls (C) and copy number (D).*

- **Depth & artifact controls:** 0 FP on pure-reference Illumina, HiFi, and ONT R10 controls, 5×–150× depth gradients, PCR jackpots, clean and noisy (0.2% error) 4-alt and 8-alt 1-bp homopolymer open-gate traps (0 FP within 20 bp of traps, 50/50 planted SNPs recalled), and short-read strand/read-end traps (50/50 hets recalled). `test_v162_readend_rc_pass0.py` is now un-xfailed and passes with 0/10 unpaired read-end trap FPs; one unit stress control carried forward from v2.1.0 remains an expected failure (`test_v170_loop3_lowdepth_and_n_rle.py`: 1 false call in 500 kb at 5× pure reference).
- **Whole-chromosome reverse-complement & input-order equivariance:** 0 / 422,268 detail diffs across all 64.4 Mb of human chr20 under simultaneous reverse-complementation, read renaming, tie reordering, and (Illumina) R1/R2 swap across Illumina 35× (0 / 137,092), HiFi 36× (0 / 137,779), and ONT R10.4.1 (0 / 147,397). Also 0 / 1,897 detail diffs on MC-tag-stripped 1-Mb real Illumina reads under AddressSanitizer and UBSan; 0 diffs on real 2 Mb Illumina (0 / 3,770), HiFi (0 / 3,840), and ONT (0 / 3,725) under RC, 0 on the same reads shuffled, and 0 / 3,708 under an Illumina R1/R2 swap; 0 / 3,711 diffs across lossless BGZF level-1 vs level-9 BAM recompression; 0 / 578 diffs on single-chunk chrX PAR1 `-r` region slices.
- **Determinism, CRAM, trio role-swap, SIMD & sanitizer parity:** 0 / 4,726 flips across 5 repeats and 1 vs 6 threads (0 / 12,378 on full-WGS chr21); 0 / 106,536 BAM vs CRAM call diffs on chr20 35× (2 / 91,131 = 0.002% at 5×, 0 `AD > DP` violations); 0.0000 MVR across 3,743 same-sample 2 Mb trio calls, 0 / 5,776 parent-role-swap diffs on real 30× chr22 reads (HG002 + HG003 + unrelated HG005: 4.26% MVR in both parent orders, rising to 6.97% when unrelated HG005 is placed as child); bit-exact parity across four `g++` builds (`-O3 +/-OpenMP`, `-O2`, and `ASan+UBSan`) on 200 kb of Illumina, HiFi, and ONT plus direct scalar/AVX2/AVX-512 parity across all 9 SIMD kernels; clean exit under AddressSanitizer, UBSan, and `_GLIBCXX_ASSERTIONS` with an 8 MB stack limit on pure-reference, R10, HiFi, Illumina, and R9 500 kb reads and MC-stripped 1 Mb reads; 47/47 unit tests pass under the same sanitizers (the R9 run and the unit tests also with `-ftrivial-auto-var-init=pattern`).
- **Structureless, exome & haploid controls:** 0 FP across clean and noisy (0.25% error) structureless controls (0.25 / 1.0 / 4.0 Mb closed & open-gate, 49–50/50 hets recalled, plus 100 kb–1.2 Mb); 0 haploid autosomal SVs across HG002 and HG004 50× exomes in `call`, `small`, and `sv` (0 `AD > DP`); 3,486 haploid / 0 het on HG002 chrY; 15 / 15 haploid on whole-genome HG002 chrM (standalone chrM-only BAM without nuclear depth anchor emits 14 / 14 diploid calls).

## Trade-offs & Scope

- **Honest per-dataset accuracy trades:** Under one unified zero-platform-flag model, CHIASM v2.3.0 leads all 33 / 33 scores across 18 open GIAB sets (8 of 30 small-variant leads under 0.2 pp) while raising mean 15-dataset indel F1 +0.08 pp (0.9555 to 0.9563) and mean 3-dataset SV F1 +0.65 pp (0.8190 to 0.8255), with mean SNP F1 level at 0.9858. Individual honest trades vs v2.2.0: chr20 Illumina 35× indel shifts -0.02 pp (0.9964 to 0.9962), chr21 Illumina 35× indel shifts -0.02 pp (0.9949 to 0.9947), HG002 cut-30× MHC indel shifts -0.15 pp (0.9766 to 0.9752, SNP 0.9795 to 0.9794), legacy ONT R9.4.1 SNP shifts -0.03 pp (0.9831 to 0.9827, while R9.4.1 indel jumps +2.05 pp to 0.5045; Clair3 still scores higher on R9.4.1 SNPs), and full-WGS male chrX PAR1 SV GT concordance shifts -0.68 pp (0.9122 to 0.9054, at identical 0.5382 PAR1 and 0.4626 non-PAR F1).
- **Matched-hardware runtime & memory profile:** All timings above were measured on uniform 6-thread AMD EPYC 9B14 nodes (`v2.2.0`, then `v2.3.0`, inside each container). Across the 18 open benchmarks, v2.3.0 cuts CPU time 1.09×–1.50× (total 10698.7 s to 8453.6 s, 1.27× faster). Wall time depends on run order: the program that runs first is slower. Against v2.2.0 running first, wall time falls 1.09×–1.63× (total 2320.6 s to 1763.6 s, 1.32×); against the same v2.2.0 binary running second in its own release test, 1.04×–1.41× (total 2068.3 s to 1763.6 s, 1.17×). v2.3.0 lowers peak RSS on 16 of 18 open sets (0.58×–1.23×; chr20 Illumina 10× +44 MB to 1068.0 MB and 15× +249 MB to 1307.8 MB; max across all 18 open sets drops from 3518.1 MB to 3113.2 MB). On legacy ONT R9.4.1 (chr20:10–20 Mb), batch-packed realignment raises peak RSS from 1633 MB to 3239 MB (wall 218.3 s to 224.8 s; 212.2 s when v2.2.0 ran second) while cutting CPU time 1.47× (1026.9 s to 696.8 s).
- **Male chrX PAR1 & non-PAR SVs (GIAB v5.0q):** Unified `chiasm call` and standalone `chiasm sv` produce byte-identical SV records on HG002 chrX:1–60 Mb (0 / 302 line diffs), recovering all four diploid `SHOX` deletions (623–648 kb), holding GIAB v5.0q PAR1 SV F1 at 0.5382 and non-PAR SV F1 at 0.4626 (1.0000 haploid GT concordance) at 2.20× faster wall time (135.8 s to 61.6 s, against the quicker of two v2.2.0 runs).
- **Test suite, constants audit & scope:** All 40 test files pass (211 passed, 8 skipped, 6 xfailed, 0 failed; `48/48` sdist headers, `twine check --strict` PASS; clean portable `-mno-avx512f -mno-avx2` compile). Audited constants and `0.5× / 2.0×` perturbation tables live in [`docs/constants.md`](docs/constants.md). v1.x somatic mosaic calling remains inactive; split-read SVs ≤ 50 Mb.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the tables above report verified v2.3.0 numbers.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {2.3.0},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
