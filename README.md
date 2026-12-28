# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v2.4.0** · Unified, zero-tuning germline SNP, indel, structural variant, multi-machine, and native Mendelian family calling across Illumina, PacBio HiFi, and Oxford Nanopore (R10.4.1+ and legacy R9.4.1) reads — with zero training data and zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool variant pipelines (`Clair3`, `GATK HaplotypeCaller`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP engine for BAM and CRAM files. It learns error physics, repeat slippage, allele balance, and copy number per file (or jointly across multiple sequencing technologies and family members), then calls small variants (< 50 bp) via local haplotype assembly alongside SVs (≥ 50 bp) via homolog assembly. The remaining numerical constants are tracked openly in [`docs/constants.md`](docs/constants.md).

## What's new in v2.4.0

- **Unified multi-machine & native joint family calling (`hap/hapkin.hpp`, `family.hpp`, `hap/hapengine.hpp`):** `chiasm small` and `chiasm call` accept multiple `-b` BAM/CRAM inputs from distinct sequencing technologies in one shared haplotype graph with exact input-order invariance (**0 / 51,315** line and PASS diffs between `[Illumina, HiFi]` and `[HiFi, Illumina]` on HG002 CMRG: indel F1 **0.9887**, SNP F1 **0.9971**, level with HiFi alone at 0.9882 / 0.9976). `chiasm family` / `chiasm.call_trio_joint()` jointly phases proband and parents with per-BAM name-based `@SQ` header remapping (supporting mismatched contig counts and reversed contig order), exact unconditional Mendelian priors (**120 / 120** synthetic de novo SNP + indel recall with **0 / 120** hallucinated parental heterozygotes, up from 13 / 120 recall and 97 / 120 hallucinated parents in v2.3.0), canonical SV parent-order symmetry (**0 / 237** full-chr22 SV parent-swap diffs and **0 / 5,840** 2 Mb parent-swap diffs), and `≥ 50` bp SV exclusion so small and structural calls never duplicate.
- **Divergence-invariant ploidy, focal copy-number segmentation & generalized paired-end calibration (`hap/hapengine.hpp`, `hap/happost.hpp`, `hap/hapchunk.hpp`, `channel.hpp`, `caller.hpp`, `sv_flow.hpp`):**
  - Removed the fixed `0.6` `hom:het` ratio cliff in contig ploidy inference, raising diploid `0/1` recall at `hom:het = 3.0:1` from **0 / 300 (0.0%)** to **300 / 300 (100.0%)** and on a lower-depth (`16×`) ROH autosome from **0 / 250 (0.0%)** to **248 / 250 (99.2%)** while preserving male WGS `chrX` PAR1 (**0.5382**) / non-PAR (**0.4626**, 4/4 *SHOX* deletions), `chrY` (**4,146** haploid / 0 het), and whole-genome `chrM` (**15** haploid / 0 het).
  - Added within-contig integer copy-number HMM segmentation (`CN ∈ {2..6}`) and covered-site homozygous reference-absence likelihood in `Foreign`, lifting clean focal `CN=4` gain recall from **0 / 48** to **45 / 48** (`1:3` SNPs), **15 / 20** to **20 / 20** (`1/1` SNPs), and **0 / 19** to **19 / 19** (`1/1` indels) while keeping **15 / 15** low-MAPQ paralogs filtered and lifting `HG004 chr20 Illumina 35×` SNP F1 to **0.9975** (108 FP).
  - Generalized paired-end insert-size calibration to bimodal libraries and BAMs lacking `BAM_FPROPER_PAIR`, raised the `0.08`/`0.12` caps on the tail rate to `0.49`, and computed exact template spans from `|isize|` under asymmetric read lengths (`R1=250 bp`, `R2=60 bp`) — reducing pure-reference false SV calls from **8–774 FPs/Mb** to **0.0 FPs/Mb** across all three regimes.
- **Noisy long-read heterozygous SV recovery & ONT R9.4.1 gains (`sv_survey.hpp`, `hap/`):** Removed redundant double-`k` flank expansion in `sv_survey.hpp`, recovering one `~30%` VAF Q20 ONT heterozygous deletion (`chr1:992,532`, 79 bp; **144 to 145 of 155** simulated SVs found, 2 FPs before and after) and lifting GIAB `HG002 chr21 T2T-Q100` ONT R10.4.1 SV F1 by **+0.43 pp** to **0.9503** (**554** TP, **27** FP; +16.24 pp above Sniffles2). Leads **32 / 33** open GIAB scores (HG004 chr20 HiFi SNP F1 0.9989 against 0.9990 for Clair3; mean 15-dataset indel F1 rises to **0.9564**, mean SNP F1 **0.9858**, mean 3-dataset SV F1 **0.8254**), while ONT R9.4.1 (`chr20:10–20 Mb`) indel F1 climbs another **+0.65 pp** (0.5045 to **0.5111**) with **-38.7%** lower peak RSS (3245 MB to **1989 MB**).
- **Build, hygiene & zero-cliff constants audit (`docs/constants.md`):** Guarded `omp_get_max_threads()` for non-OpenMP builds, fixed per-`N` splice-rate double-counting (`channel.hpp`), added strict `ValueError` domain validation on `chiasm._core.log_betabinom` and `log_sfbb_null`, and found 12 perturbed runs of 6 new constants flat on four 2 Mb read sets (`0.000 pp`, 0 null FPs).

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

![CHIASM v2.4.0: how it works, CPU time and peak memory against v2.3.0 in 22 runs, and clock time against two runs of v2.3.0](figures/fig3_architecture_and_scaling.png)

*Figure 3: How CHIASM works, for one person, several machines or a family (A). CPU time and peak memory of v2.4.0 and v2.3.0, run on the same AMD EPYC 9B14 machine with 6 threads, on the 18 open sets and four more runs (B): more CPU time in all 22, 7% in total on the 18 sets, and 39% less memory on ONT R9.4.1. Clock time against two runs of v2.3.0 (C), because the version that runs first is slower.*

1. **Canonical orientation & self-calibration from the input BAM/CRAM.** CHIASM assigns each contig a canonical physical orientation chart, then learns 7-mer word indel rates, proportional-odds repeat slippage and lost-count laws, Polya-urn overdispersion, allele balance, paralog mixtures, and one unified copy-number map with 1-kb boundaries directly from the reads with zero platform flags.
2. **Learned-law realignment & local haplotype assembly (< 50 bp).** Multi-difference local read windows are realigned with batch-packed SIMD Viterbi under the learned word and repeat laws, then assembled jointly across SNPs, indels, and short tandem repeats with one-sided gap-quality weighting and internal read-backed phasing.
3. **Continuous-tract homolog & donor-bridged assembly for structural variants (≥ 50 bp).** Long reads (linking primary and `SA:` supplementary arms across continuous structural tracts) and paired short-read fragments assemble diploid structural alleles across clipped ends, split alignments, self-referential donor bridges, and batched discordant mates, registered with SIMD dual-affine alignment and scored jointly with exact observable exposure and depth evidence.
4. **Unified streamed VCF output.** Small variants (< 50 bp) and structural variants (≥ 50 bp) are partitioned cleanly at 50 bp, restored from the canonical physical frame to native coordinates, streamed per contig in deterministic order, and emitted as valid VCF v4.3.

Two companion tools ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that annotates inheritance (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`).

## Benchmarks

![Accuracy of CHIASM v2.4.0, v2.3.0 and the best other caller on 18 open GIAB sets, of v2.4.0 and v2.3.0 on a whole-genome Illumina file and older ONT R9.4.1 reads, of two machines called together, and the parent-swap test of family calling](figures/fig1_giab_unified_benchmark.png)

*Figure 1: Small variants (A) and structural variants (B) of v2.4.0, v2.3.0 and the best other caller on the 18 open sets; whole-genome Illumina structural variants (C) and older ONT R9.4.1 reads (D) against earlier CHIASM versions; Illumina and HiFi reads of one person called together (E); calls that change when mother and father trade places (F). The figure and the tables below report verified unified CHIASM v2.4.0 results (`chiasm call`, 6 threads on uniform AMD EPYC 9B14 nodes, zero platform flags) against GIAB v4.2.1 / CMRG v1.00 (`hap.py` + `vcfeval`) and GIAB HG002 T2T-Q100 v0.9 (`GRCh38_HG2-T2TQ100-V0.9_dipcall-z2k.vcf.gz`, `truvari bench`), leading 32 of 33 scores across 18 open sets; the exception is HG004 chr20 HiFi SNP F1 0.9989 against 0.9990 for Clair3.*

### Open 15-Dataset Small-Variant Suite (Illumina 5×–60×, PacBio HiFi, ONT R10.4.1 SUP)

| Benchmark Dataset | CHIASM v2.4.0 SNP F1 | Best Incumbent SNP F1 | CHIASM v2.4.0 Indel F1 | Best Incumbent Indel F1 | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 CMRG HiFi Revio 48× | 0.9976 | 0.9835 | 0.9882 | 0.9146 | 57.9 | 1108.2 |
| HG002 CMRG Illumina 35× | 0.9760 | 0.9648 | 0.9642 | 0.9451 | 61.2 | 1193.5 |
| HG002 CMRG ONT R10.4.1 | 0.9955 | 0.9752 | 0.8802 | 0.8278 | 91.4 | 1215.4 |
| HG004 chr20 Illumina 35× | 0.9975 | 0.9957 | 0.9963 | 0.9901 | 127.8 | 1446.2 |
| HG004 chr20 Illumina 10× | 0.9726 | 0.9556 | 0.9458 | 0.8828 | 45.3 | 1073.3 |
| HG004 chr20 ONT R10.4.1 SUP | 0.9992 | 0.9986 | 0.8938 | 0.8732 | 127.0 | 1535.8 |
| HG004 chr20 HiFi Revio 36× | 0.9989 | 0.9990 | 0.9927 | 0.9798 | 90.3 | 1301.9 |
| HG004 chr21 Illumina 35× | 0.9972 | 0.9951 | 0.9948 | 0.9904 | 97.6 | 1838.7 |
| HG004 chr21 HiFi Revio 36× | 0.9996 | 0.9988 | 0.9952 | 0.9888 | 98.1 | 1413.2 |
| HG004 chr21 ONT R10.4.1 SUP | 0.9989 | 0.9951 | 0.9188 | 0.9054 | 119.5 | 1547.7 |
| HG004 chr20 Illumina 5× | 0.8711 | 0.8085 | 0.8160 | 0.7392 | 35.9 | 883.1 |
| HG004 chr20 Illumina 15× | 0.9912 | 0.9830 | 0.9776 | 0.9432 | 58.2 | 1237.3 |
| HG004 chr20 Illumina 30× | 0.9964 | 0.9952 | 0.9933 | 0.9839 | 116.3 | 1772.6 |
| HG004 chr20 Illumina 60× | 0.9970 | 0.9964 | 0.9954 | 0.9940 | 191.8 | 2441.7 |
| HG004 Full chr1 HiFi 36× | 0.9984 | 0.9979 | 0.9940 | 0.9834 | 197.7 | 2042.5 |
| **Mean (15 small-variant sets)** | **0.9858** | 0.9762 | **0.9564** | 0.9294 | — | — |

### Structural Variant Suite (HG002 chr21, GIAB T2T-Q100 v0.9 `dipcall-z2k`)

| SV Benchmark Dataset | CHIASM v2.4.0 SV F1 | CHIASM v2.3.0 SV F1 | Best Incumbent SV F1 | SV GT Conc. | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 chr21 SV Illumina 35× | 0.5799 | 0.5836 | 0.2539 | 0.9132 | 99.6 | 1935.0 |
| HG002 chr21 SV HiFi Revio 48× | 0.9460 | 0.9469 | 0.7626 | 0.9816 | 120.7 | 1785.9 |
| HG002 chr21 SV ONT R10.4.1 | 0.9503 | 0.9459 | 0.7879 | 0.9693 | 169.5 | 3302.7 |
| **Mean (3 SV sets)** | **0.8254** | 0.8255 | 0.6015 | 0.9547 | — | — |

*Tested incumbents: `Clair3 2.0.6`, `GATK HaplotypeCaller 4.6.2.0`, `bcftools 1.25`, `FreeBayes 1.3.10`, `Manta 1.6.0`, `Sniffles2 2.8.1`, and `cuteSV 2.1.4`. Peak RSS is reported in MB = 1,024 × 1,024 bytes (MiB) (highest peak on the 18 open sets 3302.7 MB = 3.23 GiB). On intact-mate 43 GB full-WGS HG002 chr21 (where inter-chromosomal discordant mates are preserved), CHIASM v2.4.0 scores 0.6000 T2T-Q100 SV F1 (279 TP, 66 FP, GT 0.8996, CPU 482.9 s, peak RSS 1969.6 MB).*

### Adversarial Nulls, Invariants, and Safety Gates

![CHIASM v2.4.0 against v2.3.0 on simulated hard cases, calls that change when all of chr20 is reversed, negative controls, trio controls, and copy number](figures/fig2_paradigm_ablation_and_adversarial.png)

*Figure 2: Twelve simulated hard cases, picked to show faults of v2.3.0, before and after (A). Reversing every read of chr20 changes 0 of 429,958 calls (B). Five classes of negative control and software checks (C): one false call in 32 tests, a known one at 5× depth. Trio controls (D) and copy number (E).*

- **Depth, artifact, multi-machine & paired-end controls:** 0 FP on pure-reference Illumina, HiFi, and ONT R10 controls, 3-technology multi-BAM and trio pure-reference controls, 5×–150× depth gradients, PCR jackpots, clean and noisy (0.2% error) 4-alt and 8-alt 1-bp homopolymer open-gate traps (0 FP within 20 bp of traps, 50/50 planted SNPs recalled), short-read strand/read-end traps (50/50 hets recalled), and 0.0 FPs/Mb on bimodal (70/30 350+750 bp), 1100-bp unflagged (no `BAM_FPROPER_PAIR`), and asymmetric read-length (`R1=250`, `R2=60`) pure-reference PE controls. `test_v162_readend_rc_pass0.py` passes with 0/10 unpaired read-end trap FPs; one unit stress control carried forward from v2.1.0 remains an expected failure (`test_v170_loop3_lowdepth_and_n_rle.py`: 1 false call in 500 kb at 5× pure reference).
- **Whole-chromosome reverse-complement & input-order equivariance:** 0 / 429,958 detail diffs across all 64.4 Mb of human chr20 under simultaneous reverse-complementation, read renaming, tie reordering, and (Illumina) R1/R2 swap across Illumina 35× (0 / 137,600), HiFi 36× (0 / 141,501), and ONT R10.4.1 (0 / 150,857). Also 0 / 51,315 line and PASS diffs between `[Illumina, HiFi]` and `[HiFi, Illumina]` on HG002 CMRG; 0 diffs on real 2 Mb Illumina (0 / 3,774), HiFi (0 / 3,843), and ONT (0 / 3,723) under RC, 0 on the same reads shuffled, and 0 / 3,711 under an Illumina R1/R2 swap; 0 / 3,711 diffs across lossless BGZF level-1 vs level-9 BAM recompression; 0 / 580 diffs on single-chunk chrX PAR1 `-r` region slices.
- **Determinism, CRAM, trio role-swap, SIMD & sanitizer parity:** 0 / 4,724 flips across 5 repeats and 1 vs 6 threads (0 / 12,383 on full-WGS chr21); 0 / 107,539 BAM vs CRAM call diffs on chr20 35× (5 / 91,363 = 0.005% at 5×, 0 `AD > DP` violations); 0.0000 MVR across 3,710 same-sample 2 Mb trio calls, 0 / 5,840 2 Mb parent-role-swap diffs (filter, genotypes and inheritance class; phase order left out) and 0 / 237 full-chr22 SV parent-swap diffs on real 30× chr22 reads (HG002 + HG003 + unrelated HG005: 8.99% MVR in both parent orders, rising to 9.91% when unrelated HG005 is placed as child); bit-exact parity across four `g++` builds (`-O3`, `-O2`, `-O3 -ffp-contract=off`, `-O3 -mno-avx512f -mno-avx2`) on 1 Mb of chr20 Illumina 35× plus direct scalar/AVX2/AVX-512 parity across all 9 SIMD kernels; clean exit under AddressSanitizer, UBSan, `_GLIBCXX_ASSERTIONS`, and `-ftrivial-auto-var-init=pattern` with an 8 MB stack limit on real 500 kb single-sample, multi-BAM, chr22 trio, and 4-BAM mismatched-`@SQ` trio runs.
- **Structureless, exome & haploid controls:** 0 FP across clean and noisy (0.25% error) structureless controls (0.25 / 1.0 / 4.0 Mb closed & open-gate, 49–50/50 hets recalled, plus 100 kb–1.2 Mb); 0 haploid autosomal SVs across HG002 and HG004 50× exomes in `call`, `small`, and `sv` (0 `AD > DP`); 4,146 haploid / 0 het on HG002 chrY; 15 / 15 haploid on whole-genome HG002 chrM (standalone chrM-only BAM without nuclear depth anchor emits 14 / 14 diploid calls).

## Trade-offs & Scope

- **Honest per-dataset accuracy trades:** Under one unified zero-platform-flag model, CHIASM v2.4.0 leads 32 of 33 scores across 18 open GIAB sets while raising mean 15-dataset indel F1 +0.013 pp (0.9563 to 0.9564), ONT R10.4.1 chr21 SV F1 +0.43 pp (0.9459 to 0.9503), and legacy ONT R9.4.1 indel F1 +0.65 pp (0.5045 to 0.5111), with mean SNP F1 level at 0.9858 (-0.002 pp) and mean 3-dataset SV F1 at 0.8254 (-0.011 pp). Individual honest trades vs v2.3.0: HG004 chr20 HiFi SNP shifts -0.025 pp (0.9992 to 0.9989, 56 to 93 FPs) and falls just below Clair3 (0.9990); Clair3 also still scores higher on R9.4.1 SNPs; chr21 Illumina 35× SV shifts -0.37 pp (0.5836 to 0.5799, -2 TPs, +1 FP) and full-WGS chr21 SV shifts -0.22 pp (0.6022 to 0.6000, -1 TP, +1 FP) from removing the redundant double-`k` flank expansion that recovered Q20 ONT heterozygous SVs and lifted GIAB ONT SV to 0.9503; HG002 CMRG ONT R10.4.1 indel shifts -0.24 pp (0.8827 to 0.8802); HG002 chr21 HiFi SV shifts -0.09 pp (-1 TP, 0 FP); and chr20 5× BAM-vs-CRAM shifts from 2 to 5 borderline low-depth calls (0 / 107,539 at 35×).
- **Matched-hardware runtime & memory profile:** All timings above were measured on uniform 6-thread AMD EPYC 9B14 nodes (`v2.3.0`, then `v2.4.0`, inside each container; wall time benefits from warm filesystem cache for the second run, so CPU time is the primary compute comparison). Generalized multi-machine/family haplotype scoring and within-contig CN segmentation add 7.3% total CPU time across the 18 open benchmarks (8559.1 s to 9184.3 s; +0.5% to +26.9% by set, and more in all 22 measured runs). Total wall time was 1905.9 s, against 2100.1 s for v2.3.0 run first and 1763.6 s for v2.3.0 run second in its own release test: 8% slower than the quicker run. Peak RSS stays under 3.23 GiB across all 18 sets, up 19% on chr21 ONT SV (2776 MB to 3303 MB), and falls by **38.7%** on ONT R9.4.1 (3245 MB to 1989 MB).
- **Male chrX PAR1 & non-PAR SVs (GIAB v5.0q):** Unified `chiasm call` and standalone `chiasm sv` produce byte-identical SV records on HG002 chrX:1–60 Mb (0 / 302 line diffs), recovering all four diploid `SHOX` deletions (623–648 kb) and holding GIAB v5.0q PAR1 SV F1 at 0.5382 and non-PAR SV F1 at 0.4626 (1.0000 haploid GT concordance).
- **Test suite, constants audit & scope:** All 42 test files pass (231 passed, 8 skipped, 6 xfailed, 0 failed; `50/50` sdist headers, `twine check --strict` PASS; clean default and portable `-mno-avx512f -mno-avx2` compiles). Audited constants and `0.5× / 2.0×` perturbation tables live in [`docs/constants.md`](docs/constants.md). In `chiasm call`, multi-BAM inputs jointly inform small-variant haplotype calling while SV assembly (`≥ 50 bp`) scans the primary BAM; v1.x somatic mosaic calling remains inactive; split-read SVs ≤ 50 Mb.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the tables above report verified v2.4.0 numbers.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {2.4.0},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
