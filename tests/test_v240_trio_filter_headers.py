"""Every FILTER and FORMAT/FT code in a TrioJoint VCF is declared in its header (VCF 4.3, 1.6.2)."""

from __future__ import annotations

import gzip
import random
import re

import pysam
import pytest

import chiasm
from test_v200_haplotype_engine import _seq
from test_v230_family import _bam, _fasta, _reads, _variants

DECLARED = {
    "PASS": "All filters passed",
    "LowGQ": "A variant is likely here, but this genotype is more likely wrong than right",
    "Paralog": "The supporting reads more likely come from another copy of this sequence elsewhere in the genome",
}


@pytest.fixture(scope="module")
def trio_vcfs(tmp_path_factory):
    """A proband, a mother and a father, read at 24x, 24x and 1x: in the duo, the thin reads of the father give a genotype that is more likely wrong than right."""
    d, rng = tmp_path_factory.mktemp("filter_headers"), random.Random(20260)
    ref = _seq(rng, 200_000)
    variants = _variants(rng, ref, 600)
    copies = [{p for p in variants if rng.random() < 0.45} for _ in range(4)]
    who = {"PROBAND": copies[:2], "MATERNAL": [copies[0], copies[2]], "PATERNAL": [copies[1], copies[3]]}
    depth = {"PROBAND": 24, "MATERNAL": 24, "PATERNAL": 1}
    fa = _fasta(d / "r.fa", {"c1": ref})
    bam = {p: _bam(d / f"{p}.bam", {"c1": ref}, _reads(rng, ref, c, variants, depth[p], 150, p[0])) for p, c in who.items()}
    out = {}
    for mode, kw in {
        "proband": {},
        "duo": {"paternal_bam": bam["PATERNAL"]},
        "trio": {"maternal_bam": bam["MATERNAL"], "paternal_bam": bam["PATERNAL"]},
    }.items():
        out[mode] = str(d / f"{mode}.vcf.gz")
        chiasm.call_trio_joint(fa, bam["PROBAND"], out[mode], threads=2, **kw)
    return out


def _raw_header(path):
    with gzip.open(path, "rt") as f:
        return [l.rstrip("\n") for l in f if l.startswith("##")]


def _codes(vcf):
    """FILTER column codes and FORMAT/FT codes of every record"""
    flt, ft = set(), set()
    for r in pysam.VariantFile(vcf):
        flt |= set(r.filter.keys())
        for s in r.samples.values():
            if "FT" in r.format.keys() and s["FT"] is not None:
                ft |= set(s["FT"].split(";")) if isinstance(s["FT"], str) else set(s["FT"])
    return flt, ft


@pytest.mark.parametrize("mode", ["proband", "duo", "trio"])
def test_header_declares_the_filters_it_can_write(trio_vcfs, mode):
    lines = _raw_header(trio_vcfs[mode])
    declared = {m.group(1): m.group(2) for l in lines if (m := re.fullmatch(r'##FILTER=<ID=([^,>]+),Description="([^"]*)">', l))}
    assert declared == DECLARED
    # the three lines come as the single-sample writer has them, before the first ##FORMAT
    for code, text in DECLARED.items():
        assert f'##FILTER=<ID={code},Description="{text}">' in lines
    assert max(i for i, l in enumerate(lines) if l.startswith("##FILTER")) < min(i for i, l in enumerate(lines) if l.startswith("##FORMAT"))
    assert set(pysam.VariantFile(trio_vcfs[mode]).header.filters.keys()) >= set(DECLARED)


@pytest.mark.parametrize("mode", ["proband", "duo", "trio"])
def test_every_code_in_the_records_is_declared(trio_vcfs, mode):
    vcf = trio_vcfs[mode]
    declared = set(pysam.VariantFile(vcf).header.filters.keys())
    flt, ft = _codes(vcf)
    print(mode, "FILTER codes", sorted(flt), "| FT codes", sorted(ft))
    assert flt and flt <= declared
    assert ft <= declared
    if mode != "proband":
        assert "FT" in pysam.VariantFile(vcf).header.formats
    if mode == "duo":
        # a genotype of the thinly read father that is more likely wrong than right
        assert "LowGQ" in ft
    if mode == "proband":
        assert not ft
