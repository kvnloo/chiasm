# CHIASM

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/chiasm/blob/main/paper/CHIASM.pdf)

**v2.0.0** · Unified, zero-tuning germline SNP, indel, structural variant, and Mendelian trio calling across Illumina, PacBio HiFi, and Oxford Nanopore R10.4.1+ (Q20+) reads — with zero training data and zero sequencing-platform flags.

https://github.com/user-attachments/assets/c9483b35-04da-4ba7-bdba-04c5ec875510

CHIASM replaces multi-tool variant pipelines (`Clair3`, `GATK`, `bcftools`, `FreeBayes`, `Manta`, `Sniffles2`, `cuteSV`) with one native C++20/OpenMP engine for BAM and CRAM files. It learns error physics, repeat slippage, allele balance, and ploidy per file, then calls small variants (< 50 bp) via local haplotype assembly alongside SVs (≥ 50 bp) via homolog assembly.

## What's new in v2.0.0

- **De novo haplotype-assembly small-variant engine:** Replaces the v1.x pileup caller with local haplotype assembly, learned error/balance/copy-number laws, and internal phasing. Leads v1.10.0 and tested incumbents (`Clair3`, `GATK`, `bcftools`, `FreeBayes`) on all 30 small-variant metrics (9 leads < 0.2 pp, ties in practice; mean SNP +1.62 pp / +0.92 pp; indel +4.22 pp / +2.29 pp).
- **Sequence-resolved diploid structural-variant engine:** Assembles contiguous long-read and short-fragment homologs across linked alignment gaps with dual-affine allele registration and copy-number evidence. Sweeps all 3 SV benchmarks over `Manta` and `Sniffles2`: Illumina 35× SV rises 0.1269 to 0.4442 (+19.03 pp > `Manta`), HiFi to 0.9321 (+16.95 pp > `Sniffles2`), and ONT to 0.9381 (+15.02 pp > `Sniffles2`).
- **MHC, exome & unified-ploidy robustness plus VCF v4.3 fields:** Recovers 0.9889 SNP / 0.9856 indel F1 across the HG002 WGS MHC (`chr6:28.5–33.5 Mb`, vs v1.10.0 0.9821 / 0.9497), shares one per-contig ploidy map across small and SV calls (0 haploid autosomal SVs), emits measured `SAF`/`AD`/`AF`/`PL`, and adds `chiasm small` (recommended for exomes/panels) and `chiasm sv`.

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

![CHIASM v2.0.0 unified architecture and matched 6-thread runtime and memory scaling](figures/fig3_architecture_and_scaling.png)

*Figure 3: CHIASM v2.0.0 architecture (A) and matched 6-thread wall-clock runtime and peak memory versus v1.10.0 across all 18 open benchmarks (B).*

1. **Self-calibration from the input BAM/CRAM.** CHIASM learns per-file substitution and context-dependent indel error laws, allele balance, paralog depth mixtures, and one unified per-contig copy-number map directly from the reads with zero platform flags.
2. **Local haplotype assembly for small variants (< 50 bp).** Active regions assemble candidate haplotypes jointly across SNPs, indels, and short tandem repeats with internal read-backed phasing and closed-form repeat-length genotyping.
3. **Homolog assembly for structural variants (≥ 50 bp).** Long reads and paired short-read fragments assemble complete diploid structural alleles across clipped ends, split alignments, and linked gaps, registered with dual-affine alignment and scored jointly with depth evidence.
4. **Unified sorted VCF output.** Small variants (< 50 bp) and structural variants (≥ 50 bp) are partitioned cleanly at 50 bp (keeping small alleles opposite heterozygous SVs and preserving undeleted anchor-base SNPs), coordinate-sorted deterministically, and emitted as valid VCF v4.3.

Two companion tools ship in the same engine: a bounded-RAM minimizer aligner (`chiasm.align_to_bam`) and a 36-state Mendelian trio caller (`chiasm.call_trio_joint`) that annotates inheritance (`PATERNAL`, `MATERNAL`, `BOTH`, `DE_NOVO`, `MENDELIAN_VIOLATION`, `UNTRANSMITTED`).

## Benchmarks

![CHIASM v2.0.0 GIAB small-variant and structural-variant benchmark summary](figures/fig1_giab_unified_benchmark.png)

*Figure 1 and tables below report verified unified CHIASM v2.0.0 results (`chiasm call`, 6 threads, zero platform flags) against GIAB v4.2.1 / CMRG v1.00 (`hap.py` + `vcfeval`) and GIAB HG002 T2T-Q100 v0.9 (`GRCh38_HG2-T2TQ100-V0.9_dipcall-z2k.vcf.gz`, `truvari bench` + exact allele+GT), leading all 33 metrics.*

### Open 15-Dataset Small-Variant Suite (Illumina 5×–60×, PacBio HiFi, ONT R10.4.1 SUP)

| Benchmark Dataset | CHIASM v2.0.0 SNP F1 | Best Incumbent SNP F1 | CHIASM v2.0.0 Indel F1 | Best Incumbent Indel F1 | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| HG002 CMRG HiFi Revio 48× | 0.9973 | 0.9835 | 0.9850 | 0.9146 | 128.7 | 1022.5 |
| HG002 CMRG Illumina 35× | 0.9723 | 0.9648 | 0.9616 | 0.9451 | 128.9 | 1132.0 |
| HG002 CMRG ONT R10.4.1 | 0.9960 | 0.9752 | 0.8609 | 0.8278 | 257.5 | 1229.2 |
| HG004 chr20 Illumina 35× | 0.9972 | 0.9957 | 0.9955 | 0.9901 | 389.8 | 1469.3 |
| HG004 chr20 Illumina 10× | 0.9723 | 0.9556 | 0.9429 | 0.8828 | 126.5 | 661.1 |
| HG004 chr20 ONT R10.4.1 SUP | 0.9992 | 0.9986 | 0.8816 | 0.8732 | 377.8 | 2179.9 |
| HG004 chr20 HiFi Revio 36× | 0.9991 | 0.9990 | 0.9920 | 0.9798 | 305.6 | 1445.0 |
| HG004 chr21 Illumina 35× | 0.9954 | 0.9951 | 0.9938 | 0.9904 | 214.9 | 2719.5 |
| HG004 chr21 HiFi Revio 36× | 0.9996 | 0.9988 | 0.9946 | 0.9888 | 312.4 | 1405.0 |
| HG004 chr21 ONT R10.4.1 SUP | 0.9986 | 0.9951 | 0.9113 | 0.9054 | 426.5 | 2123.0 |
| HG004 chr20 Illumina 5× | 0.8700 | 0.8085 | 0.8081 | 0.7392 | 55.9 | 556.7 |
| HG004 chr20 Illumina 15× | 0.9910 | 0.9830 | 0.9755 | 0.9432 | 161.3 | 873.5 |
| HG004 chr20 Illumina 30× | 0.9963 | 0.9952 | 0.9928 | 0.9839 | 246.2 | 1161.7 |
| HG004 chr20 Illumina 60× | 0.9970 | 0.9964 | 0.9950 | 0.9940 | 374.9 | 1817.8 |
| HG004 Full chr1 HiFi 36× | 0.9983 | 0.9979 | 0.9933 | 0.9834 | 577.7 | 7925.1 |
| **Mean (15 small-variant sets)** | **0.9853** | 0.9762 | **0.9523** | 0.9294 | — | — |

### Structural Variant Suite (HG002 chr21, GIAB T2T-Q100 v0.9 `dipcall-z2k`)

| SV Benchmark Dataset | CHIASM v2.0.0 SV F1 | CHIASM v1.10.0 SV F1 | Best Incumbent SV F1 | SV GT Conc. | Exact Allele+GT | Runtime (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| HG002 chr21 SV Illumina 35× | 0.4442 | 0.1269 | 0.2539 | 0.9282 | 148 | 292.8 | 3075.8 |
| HG002 chr21 SV HiFi Revio 48× | 0.9321 | 0.7747 | 0.7626 | 0.9776 | 430 | 387.0 | 1782.2 |
| HG002 chr21 SV ONT R10.4.1 | 0.9381 | 0.8146 | 0.7879 | 0.9744 | 422 | 802.3 | 4341.1 |
| **Mean (3 SV sets)** | **0.7715** | 0.5721 | 0.6015 | 0.9600 | — | — | — |

*Tested incumbents: `Clair3 2.0.6`, `GATK 4.6.2.0`, `bcftools 1.25`, `FreeBayes 1.3.10`, `Manta 1.6.0`, `Sniffles2 2.8.1`, and `cuteSV 2.1.4`. Exact allele+GT counts (148, 430, 422 of 585) match left-normalized sequence alleles and genotypes against `dipcall-z2k`.*

### Adversarial Nulls, Invariants, and Safety Gates

![CHIASM v2.0.0 MHC/exome accuracy and 5-class adversarial negative-control summary](figures/fig2_paradigm_ablation_and_adversarial.png)

*Figure 2: CHIASM v2.0.0 vs v1.10.0 on WGS MHC (`chiasm call`) and 50× exomes (`chiasm small`; see note below for default `chiasm call` exome numbers) (A), and negative-control, whole-chr20 strand-symmetry, invariance, and haploid-chromosome tests (B).*

- **Depth & artifact controls:** 0 FP on pure-reference Illumina, HiFi, and ONT R10 controls, 5×–150× depth gradients, PCR jackpots, long-homopolymer slippage, and short-read strand/read-end traps (50/50 hets recalled). At 5× Illumina pure reference a ~2e-6 rate (1 FP in 500 kb) remains; 0 FP on Illumina 10×–150×.
- **Role-swap, shuffle & seed stability:** 0 diffs on real 2 Mb Illumina `R1 <-> R2` swaps (3,681 calls), 0/152 on trio parent swaps, 0 diffs after real 2 Mb shuffles across Illumina/HiFi/ONT, and 0 thread flips (4,719 calls). Active thinning varies 0.0196% on HG002 exome (47/240,223), 0.0957% on 60× chr20 (103/107,620), and 0/15 on WGS `chrM`.
- **Reverse-complement & region invariance:** 0/0 diffs on 200 kb synthetic and 1–2 Mb Illumina/HiFi windows, but whole-chr20 RC shifts calibration-chunk draws: Illumina 35× 1,749 SNP / 410 indel (69/19 GIAB HC, 2.0%), HiFi 36× 2,695 / 845 (68/56 HC, 3.2%), ONT 7,618 / 2,962 (40/728 HC, 9.2%, 6.5% GIAB indels). Whole-vs-region and split-half diffs are 0.
- **Structureless, haploid & memory-safety controls:** 0 FP across structureless controls (100 kb–1.2 Mb) and pure repeats; 7,201 haploid / 0 diploid / 0 het on HG002 chrY; 15/15 haploid `1` PASS on whole-genome HG002 chrM; clean exit under AddressSanitizer and UBSan.

## Limitations & v2.0.0 scope notes

- **ONT scope & exome mode:** Targets Illumina, HiFi, and ONT R10.4.1+ (Q20+) germline calling; legacy R9.4.1 small variants unsupported (SV holds 0.8062 vs 0.8031). Use `chiasm small` for exomes/panels (0.9868/0.9704 & 0.9873/0.9667; `chiasm call` has 0 haploid autosomes but exon-edge DELs lower indel F1 to 0.9268/0.9335; standalone `chiasm sv` uses legacy ploidy: 107/61 haploid autosomal calls).
- **Male chrX PAR1 & non-PAR SVs:** Unified `chiasm call` shares per-200-kb-stretch `CopyNumber` ploidy (and single-copy expected depth) between small variants and SVs, calling diploid male `chrX` PAR1 (0–2.8 Mb, 375 T2T-Q100 SVs) diploid with F1 0.398 and GT agreement 0.867 (recovering both `SHOX` deletions and phased het SVs, up from 0.077 / 0.875 in v1.10.0) while calling non-PAR `chrX` (2.8–60 Mb, 229 SVs) haploid `1` at F1 0.353 and GT agreement 1.000. Copy-number transitions follow the 200-kb stretch grid, so a short margin (~18 kb past the PAR1 end) shares its boundary stretch's ploidy.
- **Calibration-draw & CRAM sensitivity:** Across three draws, shifting the 60-chunk draw shifts 2.92% of chr20 Illumina (0.155% HC), 3.62% HiFi (0.272% HC), and 12.3%/15.3% ONT on chr20/chr21 (1.47%/0.96% HC; 10.3%/6.4% GIAB indels; 8/6 draws: 18.0%/18.7% all, 2.3%/1.4% HC; F1 0.8810–0.8858 / 0.9090–0.9114 > Clair3). BAM vs CRAM differs 1.09% (35×) / 3.20% (5×; indel F1 0.8063 vs 0.8081).
- **Known edge cases:** v1.x somatic mosaic calling is inactive; small-variant VCF `GT` is unphased (`0/1`) while heterozygous SVs may emit phased `GT` (`0|1`, `1|0`). 6 legacy test functions (7 of 176 tests) are `xfail` (see [CHANGELOG.md](CHANGELOG.md)). Standalone 16.5-kb 19,000× `chrM` shows forced-diploid NUMT `0/1` calls and thinning sensitivity (15 vs 10 PASS; whole-genome `chrM` is 15/15 haploid `1`); sparse uncaptured `chrM` in 3 of 7 50× exomes calls `1/1`.
- **Unified runtime & memory:** Unified `chiasm call` uses 22% less memory than v1.10.0 on 249 Mb chr1 at 6 threads (7.93 GB here, 8.21 GB prior build [19%–22% less], vs 10.18 GB; 1.3×–3.1× memory on the other 17 sets; 1.6×–4.2× slower across all 18, 2.6× on chr1; Figure 3). Dense HLA-DR runs slower (~507 s on 1 thread; 440 s vs 48 s on 30× MHC); split-read SVs ≤ 50 Mb.

`paper/CHIASM.pdf` reflects an earlier manuscript build; the tables above report verified v2.0.0 numbers.

## Citation

```bibtex
@software{tarashansky2026chiasm,
  author  = {Tarashansky, Alexander},
  title   = {CHIASM: Unified Zero-Tuning Variant and Structural Variant Calling},
  version = {2.0.0},
  year    = {2026},
  url     = {https://github.com/openevidence/chiasm}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
