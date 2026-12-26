"""Reconstruct paired fragments where no alignment reports a structural gap."""
from __future__ import annotations

import random

import chiasm
import pysam
import pytest


def _rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def _key(ref, cut, deleted, inserted):
    word = ref[cut:cut + deleted] if deleted else inserted
    while cut > 1 and word[-1] == ref[cut - 1]:
        word = word[-1] + word[:-1]
        cut -= 1
    return cut, deleted, '' if deleted else word


def _library(folder, kind, mirror, rename, seed=53):
    rng = random.Random(seed)

    def draw(n):
        return ''.join(rng.choices('ACGT', k=n))

    ref = draw(42000)
    gaps = [(7117, 0, draw(93)), (15991, 142, ''), (26887, 0, draw(114)), (35217, 96, '')]
    ordinary = list(ref)
    # A shared substitution is not evidence for or against the presence
    # of a gap on just one homolog. Avoid leaving a pristine return read.
    if kind != 'aligned':
        for p, d, _ in gaps:
            for t in range(-2400, 2401, 111):
                j = p + t + (d if t >= 0 else 0)
                ordinary[j] = rng.choice([c for c in 'ACGT' if c != ref[j]])
    sequence = ''.join(ordinary)
    expected = []
    assignments = ((), ()) if kind == 'ordinary' else ((0, 2, 3), (1, 2, 3))
    for i, g in enumerate(gaps):
        dosage = sum(i in a for a in assignments)
        if dosage:
            expected.append((*_key(ref, *g), dosage))
    reads = []
    length = 151
    for side, indexes in enumerate(assignments):
        old, bases, blocks = 0, '', []
        for p, d, s in [gaps[i] for i in indexes] + [(len(sequence), 0, '')]:
            blocks.append((len(bases), len(bases) + p - old, old))
            bases += sequence[old:p] + s
            old = p + d

        def end(i):
            seq = bases[i:i + length]
            # Align the longer flank, either soft-clipping its partner or
            # absorbing the remaining letters into ordinary mismatches.
            spans = []
            for a, b, pos in blocks:
                lo, hi = max(a, i), min(b, i + length)
                if hi > lo:
                    spans.append((hi - lo, lo - i, pos + lo - a))
            w, left, x = max(spans)
            if kind == 'aligned':
                x, w, left = x - left, length, 0
            nm = sum(a != b for a, b in zip(ref[x:x + w], seq[left:left + w]))
            cigar = [(c, n) for c, n in [(4, left), (0, w), (4, length - left - w)] if n]
            if mirror:
                x, seq, cigar = len(ref) - x - w, _rc(seq), cigar[::-1]
            return x, w, seq, cigar, nm

        for i, start in enumerate(range(side + 1, len(bases) - 430, 14)):
            width = rng.randint(305, 420)
            left, right = end(start), end(start + width - length)
            if mirror:
                left, right = right, left
            assert left[0] <= right[0]
            reads.append((f'pair-{side}-{i}', left, right))
    if rename:
        random.Random(seed + 999).shuffle(reads)
    fa, bam = folder / 'r.fa', folder / 'reads.bam'
    fa.write_text('>primary\n' + (_rc(ref) if mirror else ref) + '\n')
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_references(['primary'], [len(ref)])
    rows = []
    for i, (name, a, b) in enumerate(reads):
        size = b[0] + b[1] - a[0]
        for reverse, (item, mate) in enumerate(((a, b), (b, a))):
            x, w, seq, cigar, nm = item
            r = pysam.AlignedSegment(header)
            r.query_name = f'other-{i}' if rename else name
            r.query_sequence = seq
            r.query_qualities = pysam.qualitystring_to_array('I' * length)
            r.reference_id = r.next_reference_id = 0
            r.reference_start, r.next_reference_start = x, mate[0]
            r.flag, r.mapping_quality = (147 if reverse else 99), 60
            r.template_length = -size if reverse else size
            r.cigartuples = cigar
            r.set_tag('NM', nm)
            rows.append(r)
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as writer:
        for r in sorted(rows, key=lambda q: q.reference_start):
            writer.write(r)
    pysam.index(str(bam))
    return ref, expected, fa, bam


@pytest.mark.parametrize('kind', ['aligned', 'linked', 'ordinary'])
@pytest.mark.parametrize('mirror,rename', [(False, False), (True, False), (False, True)])
def test_paired_fragment_allele_and_dosage(tmp_path, kind, mirror, rename):
    ref, expected, fa, bam = _library(tmp_path, kind, mirror, rename)
    out = tmp_path / 'calls.vcf'
    assert chiasm.call_variants(bam, fa, out, threads=3 if mirror or rename else 1) == 0
    observed = []
    with pysam.VariantFile(str(out)) as vcf:
        for row in vcf:
            if 'SVTYPE' not in row.info:
                continue
            sample = row.samples[0]
            gt = sum(sample['GT'])
            p, d, s = row.pos, len(row.ref) - 1, row.alts[0][1:]
            assert row.filter.keys() == ['PASS']
            assert row.ref[0] == row.alts[0][0] and bool(d) != bool(s)
            assert row.ref == (_rc(ref) if mirror else ref)[p - 1:p + d]
            assert row.info['SVLEN'] == len(s) - d
            assert sum(sample['AD']) == sample['DP']
            assert sum(row.info['SAF']) == sample['AD'][1]
            assert sample['PL'][gt] == 0
            if mirror:
                p, s = len(ref) - p - d, _rc(s)
            observed.append((*_key(ref, p, d, s), gt))
    assert sorted(observed) == sorted(expected)
