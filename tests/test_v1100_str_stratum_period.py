import random
import re
from pathlib import Path

import pysam
import pytest

import chiasm

UNITS = {2: "AC", 3: "AGC", 4: "ACGT", 5: "ACGTC", 6: "ACGTCT"}
COPIES = 8
N_LOCI = 400
SPACING = 400
RL = 150


def _simulate(td: Path, period: int, depth: int, stutter: float, seed: int):
    """N_LOCI isolated STRs of one period; every 10th carries a het 1-unit deletion; het SNPs open the SNP gate."""
    rng = random.Random(seed)
    unit = UNITS[period]
    seq = []
    loci = []
    for _ in range(N_LOCI):
        for _ in range(SPACING):
            seq.append(rng.choice([b for b in "ACGT" if not seq or b != seq[-1]]))
        seq[-1] = "G"
        loci.append(len(seq) - 1)
        seq += list(unit * COPIES) + ["G"]
    seq += [rng.choice("ACGT") for _ in range(SPACING)]
    ref = "".join(seq)
    het = set(loci[::10])
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
    snps = [p - 200 for p in loci]
    haps = [ref, list(ref)]
    for p in snps:
        haps[1][p] = alt[ref[p]]
    haps[1] = "".join(haps[1])

    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": len(ref)}]}
    fa, bam = td / "ref.fa", td / "reads.bam"
    fa.write_text(f">c1\n{ref}\n")
    pysam.faidx(str(fa))
    starts = sorted(rng.randint(0, len(ref) - RL - 2 * period) for _ in range(len(ref) * depth // RL))
    li = 0
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out:
        for i, st in enumerate(starts):
            while li < len(loci) and loci[li] < st + 5:
                li += 1
            hap = rng.randint(0, 1)
            src, cut = haps[hap], 0
            if li < len(loci) and loci[li] < st + RL - 5:
                cut = period * (int(hap == 1 and loci[li] in het) + int(rng.random() < stutter))
            a = pysam.AlignedSegment()
            if cut:
                k = loci[li] + 1 - st
                a.query_sequence = src[st : st + k] + src[st + k + cut : st + RL + cut]
                a.cigartuples = [(0, k), (2, cut), (0, RL - k)]
            else:
                a.query_sequence = src[st : st + RL]
                a.cigartuples = [(0, RL)]
            a.query_name = f"r{i}"
            a.flag = 16 if rng.random() < 0.5 else 0
            a.reference_id = 0
            a.reference_start = st
            a.mapping_quality = 60
            a.query_qualities = pysam.qualitystring_to_array("F" * RL)
            out.write(a)
    pysam.index(str(bam))
    return fa, bam, loci, het


def _call(td: Path, fa: Path, bam: Path, loci, het):
    vcf = td / "out.vcf"
    chiasm.call_variants(str(bam), str(fa), str(vcf), threads=1, verbose=True)
    called = {r.pos - 1 for r in pysam.VariantFile(str(vcf)) if r.info["VCLASS"] == "INDEL"}
    return len(called & het), len(called - het)


@pytest.mark.parametrize("period", [2, 3, 4, 5, 6])
@pytest.mark.skip(reason="v2.0.0 breaking change: v1.10.0 IndStrata stderr log removed; STR error model is now in src/chiasm_core/hap/")
def test_v1100_str_prior_stratum_covers_every_period_of_the_str_error_model(period, tmp_path, capfd):
    """str_repeat_copies() scores period 2..6 STRs with the STR error model, so classify_indel_stratum()
    must give the same tracts an STR prior stratum: a period 5/6 tract left in 'nonrep' gets the prior odds
    of non-repeat sequence and loses most of its true het deletions."""
    fa, bam, loci, het = _simulate(tmp_path, period, depth=12, stutter=0.02, seed=11005)
    tp, fp = _call(tmp_path, fa, bam, loci, het)
    cov = int(re.search(r"str6\+\(cov=(\d+)", capfd.readouterr().err).group(1))
    assert cov >= 0.9 * N_LOCI, f"period {period}: {cov}/{N_LOCI} tracts in str6+"
    assert tp >= 0.6 * len(het), f"period {period}: {tp}/{len(het)} het deletions called"
    assert fp == 0, f"period {period}: {fp} false indel calls"
