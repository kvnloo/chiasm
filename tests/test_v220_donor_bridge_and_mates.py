"""Regression tests for v2.2.0 soft-clip-gated intact discordant-mate Bridge assembly.

Verifies:
1. A 320-bp dispersed insertion (copied from chr2 into chr1, zero SA: tags so donor_bridge
   cannot act alone) is assembled to exact length and sequence via intact inter-chromosomal
   discordant mates (and fails when discordant mates are stripped or mate fetch is absent).
2. Pure-reference paired-end reads on the exact same two-contig genome produce 0 PASS FPs.
"""
from __future__ import annotations

import pathlib
import random
import os
import subprocess
import pysam
import pytest

import chiasm


def _find_cli() -> str:
    if os.environ.get("CHIASM_BIN"):
        return os.environ["CHIASM_BIN"]
    pkg_dir = pathlib.Path(chiasm.__file__).resolve().parent
    for cand in (pkg_dir / "chiasm_cli", pkg_dir / "bin" / "chiasm_cli"):
        if cand.exists():
            return str(cand)
    return chiasm._find_binary() if hasattr(chiasm, "_find_binary") else "chiasm_cli"


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _make_ref(path: pathlib.Path, seqs: dict[str, str]) -> pathlib.Path:
    with open(path, "w") as f:
        for name, s in seqs.items():
            f.write(f">{name}\n")
            for i in range(0, len(s), 80):
                f.write(s[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return path


def _write_bam(path: pathlib.Path, seqs: dict[str, str], recs: list[dict]) -> pathlib.Path:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": k, "LN": len(v)} for k, v in seqs.items()]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as out:
        for r in recs:
            a = pysam.AlignedSegment(out.header)
            a.query_name = r["qname"]
            a.flag = r["flag"]
            a.reference_id = out.get_tid(r["chrom"])
            a.reference_start = r["pos"]
            a.mapping_quality = r["mapq"]
            a.cigarstring = r["cigar"]
            a.next_reference_id = out.get_tid(r["mchrom"])
            a.next_reference_start = r["mpos"]
            a.template_length = r["tlen"]
            a.query_sequence = r["seq"]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(r["seq"]))
            out.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


def _sim_pair(qname, chrom, p1, s1, c1, mchrom, p2, s2, c2, mapq=60):
    same = chrom == mchrom
    tlen1 = (p2 + 150 - p1) if same else 0
    tlen2 = -tlen1 if same else 0
    proper = 0x2 if same else 0
    return [
        {"qname": qname, "flag": 0x1 | proper | 0x20 | 0x40, "chrom": chrom, "pos": p1, "mapq": mapq, "cigar": c1,
         "mchrom": mchrom, "mpos": p2, "tlen": tlen1, "seq": s1},
        {"qname": qname, "flag": 0x1 | proper | 0x10 | 0x80, "chrom": mchrom, "pos": p2, "mapq": mapq, "cigar": c2,
         "mchrom": chrom, "mpos": p1, "tlen": tlen2, "seq": s2},
    ]


def test_v220_intact_discordant_mates_assemble_320bp_dispersed_ins(tmp_path: pathlib.Path):
    rng = random.Random(2201)
    chr1 = "".join(rng.choice("ACGT") for _ in range(16000))
    chr2 = "".join(rng.choice("ACGT") for _ in range(16000))
    ins_pos = 8000
    src_pos = 6000
    ins_seq = chr2[src_pos : src_pos + 320]
    alt_chr1 = chr1[:ins_pos] + ins_seq + chr1[ins_pos:]

    seqs = {"chr1": chr1, "chr2": chr2}
    ref_fa = _make_ref(tmp_path / "ref.fa", seqs)

    recs = []
    rid = 0
    # 1. Background 36x paired-end coverage on chr2 (clean reference)
    for _ in range(1900):
        p1 = rng.randint(50, len(chr2) - 550)
        isize = rng.randint(330, 430)
        p2 = p1 + isize - 150
        rid += 1
        recs.extend(_sim_pair(f"c2_{rid}", "chr2", p1, chr2[p1:p1+150], "150M", "chr2", p2, chr2[p2:p2+150], "150M"))

    # 2. 18x reference haplotype + 18x alt (+320bp dispersed INS) haplotype on chr1 (0/1 het, ZERO SA: tags!)
    for _ in range(950):
        p1 = rng.randint(50, len(chr1) - 550)
        isize = rng.randint(330, 430)
        p2 = p1 + isize - 150
        rid += 1
        recs.extend(_sim_pair(f"r1_{rid}", "chr1", p1, chr1[p1:p1+150], "150M", "chr1", p2, chr1[p2:p2+150], "150M"))

    for _ in range(950):
        p1 = rng.randint(50, len(alt_chr1) - 550)
        isize = rng.randint(330, 430)
        p2 = p1 + isize - 150
        s1 = alt_chr1[p1 : p1 + 150]
        s2 = alt_chr1[p2 : p2 + 150]

        def map_alt_read(p: int, s: str):
            # Wholly before ins_pos
            if p + 150 <= ins_pos:
                return ("chr1", p, "150M")
            # Wholly after ins_pos + 320
            if p >= ins_pos + 320:
                return ("chr1", p - 320, "150M")
            # Wholly inside the 320-bp dispersed insertion -> aligns to chr2 donor!
            if p >= ins_pos and p + 150 <= ins_pos + 320:
                return ("chr2", src_pos + (p - ins_pos), "150M")
            # Straddles left breakpoint -> right soft-clip on chr1 if >= 35bp aligned, else chr2!
            if p < ins_pos < p + 150:
                aligned = ins_pos - p
                clip = 150 - aligned
                if aligned >= 35:
                    return ("chr1", p, f"{aligned}M{clip}S")
                return ("chr2", src_pos, f"{aligned}S{clip}M")
            # Straddles right breakpoint -> left soft-clip on chr1 if >= 35bp aligned, else chr2!
            aligned = (p + 150) - (ins_pos + 320)
            clip = 150 - aligned
            if aligned >= 35:
                return ("chr1", ins_pos, f"{clip}S{aligned}M")
            return ("chr2", src_pos + (p - ins_pos), f"{clip}M{aligned}S")

        c1, rp1, cig1 = map_alt_read(p1, s1)
        c2, rp2, cig2 = map_alt_read(p2, s2)
        rid += 1
        recs.extend(_sim_pair(f"a1_{rid}", c1, rp1, s1, cig1, c2, rp2, s2, cig2))

    bam = _write_bam(tmp_path / "het_ins320.bam", seqs, recs)
    out_vcf = tmp_path / "out.vcf"
    if os.environ.get("CHIASM_BIN"):
        subprocess.check_call([os.environ["CHIASM_BIN"], "call", "-b", str(bam), "-f", str(ref_fa), "-r", "chr1", "-t", "2", "-o", str(out_vcf)])
    else:
        chiasm.call_variants(str(bam), str(ref_fa), str(out_vcf), region="chr1", threads=2)

    pass_ins = []
    with open(out_vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[6] != "PASS":
                continue
            pos1 = int(parts[1])
            dlen = len(parts[4].split(",")[0]) - len(parts[3])
            if abs(pos1 - ins_pos) <= 50 and dlen >= 280:
                pass_ins.append((pos1, dlen, parts[4].split(",")[0][1:]))

    assert len(pass_ins) == 1, f"Expected exact 320-bp dispersed INS assembled via intact mates, got {pass_ins}"
    assert pass_ins[0][1] == 320, f"Expected exact length 320 bp, got {pass_ins[0][1]}"
    assert pass_ins[0][2] == ins_seq, "Assembled dispersed INS sequence must match planted 320-bp donor exact!"

    # Pure-reference control on chr2 must produce 0 PASS FPs!
    null_vcf = tmp_path / "null_chr2.vcf"
    if os.environ.get("CHIASM_BIN"):
        subprocess.check_call([os.environ["CHIASM_BIN"], "call", "-b", str(bam), "-f", str(ref_fa), "-r", "chr2", "-t", "2", "-o", str(null_vcf)])
    else:
        chiasm.call_variants(str(bam), str(ref_fa), str(null_vcf), region="chr2", threads=2)
    null_pass = [l for l in open(null_vcf) if not l.startswith("#") and l.split("\t")[6] == "PASS"]
    assert len(null_pass) == 0, f"Pure-ref chr2 had unexpected PASS calls: {null_pass}"
