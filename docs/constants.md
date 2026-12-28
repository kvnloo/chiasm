# Audited Constants & Sensitivity Registry

CHIASM has **zero user-facing tuning knobs** — every sequencing error curve, base-quality recalibration table, sequence-context substitution matrix, repeat length-bias and slippage law, overdispersion parameter, fragment-length distribution, and structural-variant likelihood model is estimated from each input BAM/CRAM itself during Pass 0.

Because a handful of dimensionless numerical constants, structural limits, and weakly informative priors still live in C++ source code, we audit every numeric literal in `src/chiasm_core/` and test non-derived empirical constants via systematic **0.5× / 2.0× perturbation sweeps** on real GIAB benchmarks and pure-reference null controls. Any constant whose 0.5× / 2.0× perturbation moves accuracy materially is tracked openly below until replaced by a derived, self-calibrating rule.

---

## 1. Recently Retired Constants

| Constant | Previous Location | Replacement | Release |
|---|---|---|---|
| `trial_bases = 200.0` (fixed trial read-base budget in structural-variant exposure) | `src/chiasm_core/sv_exposure.hpp` | Replaced by exact observable per-read span integration over the BAM's empirical read-length and insert-size distributions (`0` empirical knobs) | `v2.2.0` |
| `ehom_floor` (legacy hard floor on homozygous-reference error rate) | `src/chiasm_core/hap/` (pre-`v2.0`) | Superseded by the empirical-Bayes proportional-odds + Polya-urn haplotype engine | `v2.0.0` |

---

## 2. Open Tracked Sensitivity Targets (Priority Canonicalization List)

These three constants show meaningful benchmark movement under `0.5× / 2.0×` perturbation on at least one technology and remain tracked openly for first-principles derivation in future releases:

| Constant | Location | Default | Role | Measured `0.5× / 2.0×` Real-Data Delta (`0` Null FPs Throughout) |
|---|---|---|---|---|
| `Convention` gap-scoring parameters | `src/chiasm_core/sv_tract.hpp` (unified via `alignment_grid.hpp`) | Standard two-piece affine minimap2 convention | Breakpoint contig-to-reference alignment | Standard aligner convention; tracked for self-calibrated gap-cost derivation |
| `LONG` (`0.8`) | `src/chiasm_core/hap/haplay.hpp` | `0.8` | Realignment gap-to-mismatch scaling factor on long noisy reads | `CMRG ONT R10`: `+0.067 / +0.006 pp` INDEL; `CMRG Illumina`: `-0.041 / -0.026 pp`; `ONT R9.4.1 (10 Mb)`: `-11.155 pp` at `0.4` (`0.5×`), `-0.279 pp` at `0.9` |
| `LOSE0` (`1e-3`) | `src/chiasm_core/hap/happhase.hpp` | `1e-3` | Initial non-repeat deletion prior seed before EM learning | `CMRG ONT R10`: `-0.068 / +0.081 pp` INDEL; `CMRG Illumina`: `-0.026 / +0.111 pp`; `ONT R9.4.1 (10 Mb)`: `-1.189 pp` at `5e-4` (`0.5×`), `+0.162 pp` at `2e-3` (`2×`) |

---

## 3. Audited Flat, Infrastructure & Derived Constants (`v2.2.0` Sweep)

All seven new numeric literals introduced in `v2.2.0`'s haplotype engine were swept at `0.5×` and `2.0×` across three real GIAB benchmarks (`ONT R9.4.1 chr20:10–20 Mb`, `HG002 CMRG ONT R10.4.1`, and `HG002 CMRG Illumina 35×`) plus pure-reference Illumina null (`0` false calls across all 15 sweep arms):

| Constant | Location | Default | Sweep Values | `ONT R9.4.1` INDEL / SNP Δ | `CMRG ONT R10` INDEL / SNP Δ | `CMRG Ill 35×` INDEL / SNP Δ | Classification |
|---|---|---|---|---|---|---|---|
| `alike` update threshold | `hapengine.hpp` | `0.5` | `0.25 / 0.75` | `0.000 / 0.000 pp` | `0.000 / 0.000 pp` | `0.000 / 0.000 pp` | Flat (`HARMLESS_FLAT`) |
| Neighbouring-site window | `hapchunk.hpp` | `±10 bp` | `±5 / ±20 bp` | `0.000 / 0.000 pp` | `0.000 / 0.000 pp` | `0.000 / 0.000 pp` | Flat (`HARMLESS_FLAT`) |
| EM iteration ceiling | `happhase.hpp` | `12` | `6 / 24` | `-0.072 / +0.074 pp` | `-0.012 / -0.009 pp` | `0.000 / +0.015 pp` | Convergence ceiling (`INFRA`) |
| Homozygous-indel mask fraction | `hapengine.hpp` | `0.85` | `0.70 / 0.95` | `-0.148 / -0.286 pp` | `-0.233 / -0.088 pp` | `-0.013 / +0.029 pp` | Flat (`HARMLESS_FLAT`) |
| Realignment band half-width | `haplay.hpp` | `8 bp` | `4 / 16 bp` | `-0.604 / -1.181 pp` | `-0.149 / -0.324 pp` | `+0.055 / +0.041 pp` | Banding tile (`INFRA/TILE`) |

*(Baseline scores for the `v2.2.0` sweep: `ONT R9.4.1 10 Mb` `0.4841 / 0.9831`, `CMRG ONT R10` `0.8793 / 0.9955`, `CMRG Illumina 35×` `0.9615 / 0.9759`; `0` null false positives in all 15 arms.)*

---

## 4. Audited Constants in `v2.3.0` Haplotype Engine Additions

Every new numeric literal introduced in `v2.3.0`'s repeat bias-map, one-sided gap-quality weighting, stepwise allele-prior, and repeat-artefact laws was audited and perturbed at `0.5× / 2.0×` across 500-kb real slices spanning four sequencing technologies (`5,855` PASS calls total: Illumina 35× `1,393`, HiFi Revio `1,546`, ONT R10.4.1 `1,675`, ONT R9.4.1 `1,241`):

| Constant | Location | Default | Role | `0.5× / 2.0×` Perturbation Impact (`Ill / HiFi / R10 / R9` PASS Call Shifts) | Classification |
|---|---|---|---|---|---|
| `fit_sure` Dirichlet pseudo-prior | `hapengine.hpp` | `50.0` | Smooths empirical gap-quality ratio toward background quality histogram | `25`: `0 / 0 / 0 / 0`; `100`: `0 / 0 / 0 / 0` (`0.00%`) | Flat (`HARMLESS_FLAT`) |
| `md.sure` upper numerical ceiling | `hapengine.hpp` | `1e3` | +30 dB numerical cap on one-sided base-quality gap ratio (`>= 1.0` derived from one-sidedness) | `500`: `0 / 0 / 0 / 0`; `2000`: `0 / 0 / 0 / 0` (`0.00%`) | Flat (`HARMLESS_FLAT`) |
| Per-chunk gap calibration thinning cap | `hapengine.hpp` | `4000` | Bounds Pass-0 RAM/runtime for 1-bp gap quality calibration | `2000`: `0 / 0 / 0 / +1,-0`; `8000`: `0 / 0 / 0 / 0` (`<= 0.08%`) | Infrastructure (`INFRA/TILE`) |
| Local locus context flank | `hapchunk.hpp` | `±8 bp` | Context padding covering max 6-bp repeat motif plus flanking bases | `4`: `0 / 0 / 0 / 0`; `16`: `0 / 0 / 0 / 0` (`0.00%`) | Infrastructure (`INFRA/TILE`) |
| Compound repeat adjacency margin | `hapchunk.hpp` | `±3 bp` | Preserves compound haplotypes touching an unchanged repeat tract | `1`: `0 / +1,-0 / 0 / 0`; `6`: `0 / 0 / 0 / +2,-0` (`<= 0.16%`) | Flat (`HARMLESS_FLAT`) |
| Informative-read witness gate | `hapchunk.hpp` | `1.0` nat | Minimum read log-likelihood support to witness a repeat artefact | `0.5`: `0 / 0 / 0 / 0`; `2.0`: `0 / 0 / 0 / 0` (`0.00%`) | Flat (`HARMLESS_FLAT`) |
| Geometric slippage tail ratio | `happhase.hpp` | `0.3` | Initial geometric tail seed for repeat slippage before EM | `0.15`: `0 / 0 / 0 / +8,-12`; `0.60`: `0 / 0 / 0 / +8,-8` (`0%` Ill/HiFi/R10) | Flat (`HARMLESS_FLAT`) |
| Empirical-Bayes slope-change penalty | `happhase.hpp` | `log((2·NCL·(KC-1)+1)/(n+1))` | Laplace-smoothed MDL bend penalty in repeat bias Viterbi path | `0.5×`: `0 / 0 / 0 / +3,-5`; `2×`: `0 / 0 / 0 / +3,-5` (`0%` Ill/HiFi/R10) | Derived (`DERIVED`) |
| Kish effective sample weight | `happhase.hpp` | `(w / w2) / 2` | Ensures both strands of one diploid locus contribute total effective count `1.0` | Exact importance-sampling normalization | Derived (`DERIVED`) |
| Bayes posterior boundary | `hapchunk.hpp` | `0.5` | Symmetric 0–1 loss threshold between reference and variant | Exact Bayes decision boundary | Derived (`DERIVED`) |
| Indel-length power-law normalization | `hapchunk.hpp` | `0.5 · L^-1.6 / ζ(1.6)` | Prior probability of an indel of length `L` (`ζ(1.6) ≈ 2.286`) | Exact Riemann zeta normalization | Derived (`DERIVED`) |
| Phred alphabet / homopolymer width | `hapcore.hpp`, `hapengine.hpp` | `94` (`0..93`), `m <= 4` | Standard SAM/FASTQ Phred range and max non-repeat homopolymer placement (`tract_min_len(1) == 4`) | Structural format / mathematical bound | Derived (`DERIVED`) |

Zero new high-sensitivity constants were introduced in `v2.3.0`.

---

## v2.4.0 Added Constants & 0.5x / 2.0x Sensitivity Audit

In v2.4.0, one previously hardcoded heuristic constant was **retired**: the fixed `0.6` `hom:het` ratio in `CopyNumber::Tile::add` (`hapengine.hpp`). The `5000`-bp limit on flagged pairs (`channel.hpp`) stays, but insert sizes are now learned from all facing pairs up to `50000` bp when flagged pairs are scarce. The `0.08`/`0.12` caps on the paired-end tail rate (`channel.hpp`, `sv_flow.hpp`) were raised to `0.49`. Seven of the new numerical constants in `family.hpp`, `happost.hpp`, `hapchunk.hpp`, and `hapengine.hpp` were perturbed by `0.5x` and `2.0x` (`seg_cn_mq` upward to `50`, 1.67x, and `cn_rel_mq` to `0.95`, 1.36x) across 2-Mb real slices of Illumina 35x, PacBio HiFi 36x, ONT R10.4.1 SUP, and ONT R9.4.1 plus the pure-reference Illumina null (one baseline and 14 perturbed arms, uniform `AMD EPYC 9B14`): **every arm produced `0.000 pp` SNP/INDEL delta and `0` null false positives**. The sweep calls one person at a time, so it never reaches `family_phase`, and its slices were not picked for copy gains. Not swept yet: the focal copy-number prior (`0.99` / `0.0025`), its depth-spread floor (`0.18`), the `0.49` tail-rate cap, and the rule that switches insert-size learning away from flagged pairs (`200` pairs, 85%).

| Perturbation Arm | Illumina 2 Mb (SNP / INDEL pp) | HiFi 2 Mb (SNP / INDEL pp) | ONT R10 2 Mb (SNP / INDEL pp) | ONT R9 2 Mb (SNP / INDEL pp) | Null FPs | Classification |
|---|---|---|---|---|---:|---|
| `cn_err_floor_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `cn_err_floor_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `cn_rel_mq_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `cn_rel_mq_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `cn_roh_mix_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `cn_roh_mix_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `family_phase_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | Not reached by this sweep |
| `family_phase_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | Not reached by this sweep |
| `seg_cn_clip_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `seg_cn_clip_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `seg_cn_len_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `seg_cn_len_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `seg_cn_mq_0.5x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
| `seg_cn_mq_2.0x` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `+0.000 / +0.000` | `0` | `HARMLESS_FLAT` |
