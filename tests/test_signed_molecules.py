"""The same physical library in two coordinate systems and adjacent intervals."""
import random
from collections import Counter

import pytest

import chiasm

pysam = pytest.importorskip("pysam")


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def experiment(root, reverse):
    rng = random.Random(1654937)
    seq = list(rng.choices("ACGT", k=410381))
    seq[199996:200007] = "CGGATGTCATG"
    half = "".join(rng.choices("ACGT", k=201116))
    loci = {"unit12": "".join(seq), "unit3": half + rc(half)}
    contigs = list(loci)[::-1] if reverse else list(loci)
    stem = root / ("other" if reverse else "first")
    ref = stem.with_suffix(".fa")
    bam = stem.with_suffix(".bam")
    with ref.open("w") as f:
        for name in contigs:
            bases = rc(loci[name]) if reverse else loci[name]
            f.write(f">{name}\n{bases}\n")
    pysam.faidx(str(ref))
    molecules = []
    for name, text in loci.items():
        delta = 4 if name == "unit12" else 0
        alt = list(text)
        for p in range(190010, 210000, 837):
            alt[p] = "C" if alt[p] != "C" else "G"
        for serial in range(3000):
            start = rng.randint(189400, 210040)
            span = rng.randint(281, 509)
            left, right = 147, 152
            for mate, (pos, size) in enumerate([(start, left), (start + span - right, right)]):
                stop = pos + size
                seq = alt if serial % 2 else text
                seq = "".join(seq[pos:stop])
                cigar = [(0, size)]
                cut = 199999 - pos
                if delta and serial % 2 and 0 < cut < size - delta:
                    seq = seq[:cut] + seq[cut + delta:]
                    cigar = [(0, cut), (2, delta), (0, size - cut - delta)]
                read = pysam.AlignedSegment()
                read.query_name = f"{name}.{3000 - serial if reverse else serial}"
                read.reference_id = read.next_reference_id = contigs.index(name)
                read.reference_start = len(text) - stop if reverse else pos
                other, width = (start, left) if mate else (start + span - right, right)
                read.next_reference_start = len(text) - other - width if reverse else other
                read.flag = (147 if mate else 99) ^ (16 + 32 + 64 + 128 if reverse else 0)
                read.template_length = span if reverse == bool(mate) else -span
                read.mapping_quality = 60
                read.cigartuples = cigar[::-1] if reverse else cigar
                read.query_sequence = rc(seq) if reverse else seq
                qualities = [34 + j % 4 for j in range(len(seq))]
                read.query_qualities = qualities[::-1] if reverse else qualities
                molecules.append(read)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": key, "LN": len(loci[key])} for key in contigs]}
    if reverse:
        molecules.reverse()
    with pysam.AlignmentFile(str(bam), "wb", header=header) as f:
        for read in sorted(molecules, key=lambda a: (a.reference_id, a.reference_start)):
            f.write(read)
    pysam.index(str(bam))
    return loci, bam, ref


def measure(tmp_path, reverse):
    loci, bam, ref = experiment(tmp_path, reverse)
    out = bam.with_suffix(".vcf")

    def run(region):
        chiasm.call_variants(bam, ref, out, region=region, threads=1 if reverse else 3)
        return [line.rstrip().split("\t") for line in out.read_text().splitlines() if not line.startswith("#")]

    full = run("")
    calls = Counter()
    for line in full:
        name, pos, _, old, new, qual, status, info, fmt, sample = line
        n = len(loci[name])
        x = int(pos) - 1
        stats = dict(piece.split("=") for piece in info.split(";"))
        values = dict(zip(fmt.split(":"), sample.split(":")))
        if reverse:
            x, old, new = n - x - len(old), rc(old), rc(new)
            stats["SAF"] = ",".join(stats["SAF"].split(",")[::-1])
            if "PS" in values:
                values["PS"] = str(n + 1 - int(values["PS"]))
        assert loci[name][x:x + len(old)] == old
        while old and new and old[-1] == new[-1]:
            old, new = old[:-1], new[:-1]
        while old and new and old[0] == new[0]:
            x, old, new = x + 1, old[1:], new[1:]
        calls[name, x, old, new, qual, status, tuple(stats.items()), tuple(values.items())] += 1
    assert all(any(c[0] == name and c[5] == "PASS" for c in calls) for name in loci)
    assert any(len(c[2]) == 4 and not c[3] and c[5] == "PASS" for c in calls)
    for name in reversed(loci):
        for low, high in ((200001, 230000), (180001, 200000)):
            assert run(f"{name}:{low}-{high}") == [x for x in full if x[0] == name and low <= int(x[1]) <= high]
    return calls


def test_mirror_molecules_and_slices(tmp_path):
    assert measure(tmp_path, True) == measure(tmp_path, False)


