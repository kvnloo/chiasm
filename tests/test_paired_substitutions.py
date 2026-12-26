"""A pair of matching words can connect two loci that were never tandem."""
from __future__ import annotations

import random

import chiasm
import pysam
import pytest


def _rc(text):
    return text.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def _substitutions(folder, seed, depth, span, reverse, reorder):
    rng = random.Random(seed)
    n, length = 144000, 150
    bases = rng.choices('ACGT', k=n)
    shared = []
    for j, left in enumerate(range(2500, n - 1500, 3000)):
        right = left + rng.randint(245, 855)
        k = (10, 13, 17, 24, 36, 48, 67)[j % 7]
        bases[right:right + k] = bases[left:left + k]
        shared.append((left, right, k))

    # Vary allele dosage; neither chromosome has any insertions or deletions.
    copies = [bases.copy(), bases.copy()]
    for j, (left, right, k) in enumerate(shared):
        for p in range(left - 235, right + 235, 81):
            if left <= p < left + k or right <= p < right + k:
                continue
            c = rng.choice([x for x in 'ACGT' if x != bases[p]])
            for h in (0, 1):
                if j % 3 == 0 and h != rng.randrange(2):
                    continue
                if j % 3 == 2 and h == 1:
                    continue
                copies[h][p] = c
    ref = ''.join(bases)
    haplotypes = [''.join(s) for s in copies]
    assert all(len(s) == n and s != ref for s in haplotypes)
    if reverse:
        ref = _rc(ref)
        haplotypes = [_rc(s) for s in haplotypes]
    fa, bam = folder / 'ref.fa', folder / 'pairs.bam'
    fa.write_text('>primary\n' + ref + '\n')
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_references(['primary'], [n])
    pairs = []
    for i in range(round(n * depth / (2 * length))):
        width = max(length * 2, int(rng.gauss(span, span / 5)))
        a = rng.randint(0, n - width)
        b = a + width - length
        if reverse:
            a, b = n - b - length, n - a - length
        pairs.append((i, a, b, rng.randrange(2)))
    if reorder:
        random.Random(seed + 1031).shuffle(pairs)
    rows = []
    for j, (i, a, b, h) in enumerate(pairs):
        for rev, pos, mate in [(False, a, b), (True, b, a)]:
            row = pysam.AlignedSegment(header)
            row.query_name = f'other-{j}' if reorder else f'seq-{i}'
            s = haplotypes[h][pos:pos + length]
            row.query_sequence = s
            row.query_qualities = pysam.qualitystring_to_array('I' * length)
            row.reference_id = row.next_reference_id = 0
            row.reference_start, row.next_reference_start = pos, mate
            row.flag, row.mapping_quality = (147 if rev else 99), 60
            row.cigarstring = f'{length}M'
            row.template_length = (b - a + length) * (-1 if rev else 1)
            row.set_tag('NM', sum(x != y for x, y in zip(s, ref[pos:pos + length])))
            rows.append(row)
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as f:
        for row in sorted(rows, key=lambda r: r.reference_start):
            f.write(row)
    pysam.index(str(bam))
    return bam, fa


@pytest.mark.parametrize(('depth', 'span', 'seed'), [(10, 365, 4783), (15, 575, 6397)])
@pytest.mark.parametrize(('reverse', 'reorder'), [(False, False), (True, False), (False, True)])
def test_substitutions_around_shared_words(tmp_path, depth, span, seed, reverse, reorder):
    bam, fa = _substitutions(tmp_path, seed, depth, span, reverse, reorder)
    path = tmp_path / 'sample.vcf'
    assert chiasm.call_variants(bam, fa, path, threads=3 if reverse or reorder else 1) == 0
    with pysam.VariantFile(path) as calls:
        rows = [row for row in calls if 'PASS' in row.filter]
    assert any('SVTYPE' not in row.info for row in rows)
    assert not [(row.pos, row.info['SVTYPE']) for row in rows if 'SVTYPE' in row.info]


def _boundary_pair_library(folder, mirror):
    # The two tiles meet at 145000. Both chromosomes have one extra copy
    # of a 590-base segment. A 70-base match obscures the exact cut.
    rng = random.Random(172)
    n, length, start, period, homology = 290000, 150, 144720, 590, 70
    stop = start + period
    letters = rng.choices('ACGT', k=n)
    letters[stop:stop + homology] = letters[start:start + homology]
    ref = ''.join(letters)
    p = start - 310
    while p < stop + 310:
        p += rng.randint(55, 153)
        if start <= p < start + homology or stop <= p < stop + homology:
            continue
        letters[p] = rng.choice([x for x in 'ACGT' if x != letters[p]])
    sample = ''.join(letters)
    extra = sample[:stop] + sample[start:]
    assert sample != ref and extra[start:stop + period] == sample[start:stop] * 2

    fa, bam = folder / 'boundary.fa', folder / 'boundary.bam'
    fa.write_text('>primary\n' + (_rc(ref) if mirror else ref) + '\n')
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_references(['primary'], [n])

    def arm(pos):
        # Align the longer flank through the shared word, soft clipping
        # only a remainder that cannot map on that side of the junction.
        read = extra[pos:pos + length]
        if pos >= stop:
            x, left, size = pos - period, 0, length
        elif pos + length <= stop:
            x, left, size = pos, 0, length
        else:
            before = stop - pos
            limit = min(length, before + homology)
            if limit >= length - before:
                x, left, size = pos, 0, limit
            else:
                x, left, size = start, before, length - before
        assert read[left:left + size] == sample[x:x + size]
        nm = sum(a != b for a, b in zip(ref[x:x + size], read[left:left + size]))
        cigar = [(op, r) for op, r in [(4, left), (0, size), (4, length - left - size)] if r]
        if mirror:
            x, read, cigar = n - x - size, _rc(read), cigar[::-1]
        return x, size, cigar, read, nm

    rows = []
    outward = 0
    for i in range(2 * round(len(extra) * 30 / (4 * length))):
        span = max(2 * length, int(rng.gauss(370, 370 * .21)))
        k = rng.randrange(len(extra) - span)
        a, b = arm(k), arm(k + span - length)
        if mirror:
            a, b = b, a
        inward = a[0] < b[0]
        outward += int(not inward)
        extent = max(a[0] + a[1], b[0] + b[1]) - min(a[0], b[0])
        for rev, (end, mate) in enumerate([(a, b), (b, a)]):
            x, _, cigar, read, nm = end
            row = pysam.AlignedSegment(header)
            row.query_name = f'pair-{i}'
            row.query_sequence = read
            row.query_qualities = pysam.qualitystring_to_array('I' * length)
            row.reference_id = row.next_reference_id = 0
            row.reference_start, row.next_reference_start = x, mate[0]
            row.flag = (145 if rev else 97) + (2 if inward else 0)
            row.mapping_quality, row.cigartuples = 60, cigar
            row.template_length = extent if inward != bool(rev) else -extent
            row.set_tag('NM', nm)
            rows.append(row)
    assert outward > 0
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as f:
        for row in sorted(rows, key=lambda r: r.reference_start):
            f.write(row)
    pysam.index(str(bam))
    return bam, fa, ref, sample, extra


@pytest.mark.parametrize('mirror', [False, True])
def test_paired_copy_across_a_boundary(tmp_path, mirror):
    bam, fa, ref, sample, extra = _boundary_pair_library(tmp_path, mirror)

    def variants(file, region, threads):
        assert chiasm.call_variants(bam, fa, file, region=region, threads=threads) == 0
        with pysam.VariantFile(file) as records:
            return [r for r in records if 'SVTYPE' in r.info]

    record, = variants(tmp_path / 'whole.vcf', 'primary', 2)
    assert len(record.ref) == 1 and record.samples[0]['GT'] == (1, 1)
    cut, word = record.pos, record.alts[0][1:]
    if mirror:
        cut, word = len(ref) - cut, _rc(word)
    assert len(word) == len(extra) - len(sample)
    # A VCF rotates through the reference, not through the sample SNPs.
    # Verify the complete alternate chromosome at an equivalent cut.
    while cut and ref[cut - 1] == word[-1]:
        cut -= 1
        word = word[-1] + word[:-1]
    while sample[:cut] + word + sample[cut:] != extra:
        assert cut < len(ref) and word[0] == ref[cut]
        cut += 1
        word = word[1:] + word[0]
    query = f'primary:{record.pos}-{record.pos}'
    single, = variants(tmp_path / 'cut.vcf', query, 1)
    assert str(record) == str(single)
