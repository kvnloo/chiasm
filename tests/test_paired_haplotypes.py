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
    if kind == 'balanced':
        # Equal net length must not make a deletion and a nearby
        # insertion ordinary on one chromosome or invisible on both.
        gaps = []
        for p, n in ((7117, 68), (15991, 73), (26887, 90), (35217, 61)):
            gaps.extend([(p, n, ''), (p + n + 19, 0, draw(n))])
    if kind in ('array', 'marked'):
        # Expand two-copy arrays by one unit and contract three-copy
        # arrays by one. No junction k-mer has to be novel. In a marked
        # array a shared SNP can move a registration to a different repeat.
        # Require all sequences and doses once, after reference rotation.
        bases = list(ref)
        arrays = ((7117, 68, 2), (15991, 73, 3), (26887, 90, 2), (35217, 61, 3))
        for p, length, count in arrays:
            bases[p:p + length * count] = ref[p:p + length] * count
        ref = ''.join(bases)
        gaps = [(p, 0, ref[p:p + n]) if count == 2 else (p, n, '') for p, n, count in arrays]
    ordinary = list(ref)
    # A shared substitution is not evidence for or against the presence
    # of a gap on just one homolog. Avoid leaving a pristine return read.
    if kind not in ('aligned', 'array', 'balanced'):
        for p, d, _ in gaps:
            for t in range(-2400, 2401, 111):
                j = p + t + (d if t >= 0 else 0)
                ordinary[j] = rng.choice([c for c in 'ACGT' if c != ref[j]])
    sequence = ''.join(ordinary)
    expected = []
    assignments = ((), ()) if kind == 'ordinary' else ((0, 2, 3), (1, 2, 3))
    if kind == 'balanced':
        assignments = ((0, 1, 4, 5, 6, 7), (2, 3, 4, 5, 6, 7))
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
            if kind == 'missing':
                # Report an end that has less than half its bases aligned
                # as unmapped at the mate's position. Unplaced sequences
                # are stored in their original sequencing orientation.
                gone = 2 * w < length
                mate_gone = 2 * mate[1] < length
                assert not (gone and mate_gone)
                if gone:
                    r.flag = 1 | 4 | (128 if reverse else 64 | 32)
                    r.reference_start = mate[0]
                    r.mapping_quality = 0
                    r.template_length = 0
                    r.cigartuples = None
                    r.set_tag('NM', None)
                    if reverse:
                        r.query_sequence = _rc(seq)
                        r.query_qualities = pysam.qualitystring_to_array('I' * length)
                if mate_gone:
                    r.flag = 1 | 8 | (128 | 16 if reverse else 64)
                    r.template_length = 0
                    r.next_reference_start = x
            rows.append(r)
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as writer:
        for r in sorted(rows, key=lambda q: q.reference_start):
            writer.write(r)
    pysam.index(str(bam))
    if kind == 'missing':
        with pysam.AlignmentFile(str(bam)) as source:
            n = sum(r.is_unmapped for r in source.fetch(until_eof=True))
            assert n > 0
    return ref, expected, fa, bam


@pytest.mark.parametrize('kind', ['aligned', 'linked', 'missing', 'balanced', 'marked', 'ordinary'])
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


def test_contiguous_matches_across_cigar_operations(tmp_path):
    # A run of = and M blocks describes the identical observation to one
    # M block. Splitting it must not manufacture a local deficit in support.
    ref, expected, fa, bam = _library(tmp_path, 'array', False, False)
    split = tmp_path / 'split.bam'
    with pysam.AlignmentFile(bam) as src, pysam.AlignmentFile(split, 'wb', template=src) as dst:
        for read in src.fetch(until_eof=True):
            parts = []
            for op, n in read.cigartuples:
                if op == 0:
                    assert read.get_tag('NM') == 0
                    parts.extend((7 if j % 2 else 0, min(7, n - j)) for j in range(0, n, 7))
                else:
                    parts.append((op, n))
            read.cigartuples = parts
            dst.write(read)
    pysam.index(str(split))

    def calls(path):
        file = path.with_suffix('.vcf')
        assert chiasm.call_variants(path, fa, file, threads=2) == 0
        with pysam.VariantFile(file) as vcf:
            rows = [r for r in vcf if 'SVTYPE' in r.info]
        found = [(*_key(ref, r.pos, len(r.ref) - 1, r.alts[0][1:]), sum(r.samples[0]['GT'])) for r in rows]
        assert {e for e in expected if e[-1] == 2} <= set(found) <= set(expected)
        return [str(r) for r in rows]

    assert calls(bam) == calls(split)


def _mixed_panel(folder):
    # Deliberately out of lexical order. Three covered targets, with empty
    # targets before, between and after them. Each target has both gains
    # and losses of equal length. Mark the second homolog with
    # an ordinary distant substitution, outside every structural interval.
    names = ['empty', 'b2', 'b10', 'b', 'a', 'z']
    sources, expected, markers = {}, [], {}
    fa, bam = folder / 'panel.fa', folder / 'panel.bam'
    with fa.open('w') as f:
        for i, name in enumerate(names):
            if i in (1, 3, 4):
                part = folder / name
                part.mkdir()
                ref, changes, _, src = _library(part, 'balanced', False, False, seed=53 + i)
                sources[name] = (ref, src)
                markers[name] = 'ACGT'[('ACGT'.index(ref[611]) + 2) % 4]
                expected.extend((name, a, b, s, (0, 1) if n == 1 else (1, 1)) for a, b, s, n in changes)
            else:
                ref = 'C' * 42000
            f.write(f'>{name}\n{ref}\n')
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(names, [42000] * len(names))
    with pysam.AlignmentFile(str(bam), 'wb', header=hdr) as dst:
        for name, (_, src) in sources.items():
            with pysam.AlignmentFile(str(src)) as inp:
                for r in inp.fetch(until_eof=True):
                    if r.query_name.startswith('pair-1-') and r.reference_start <= 611 < r.reference_end:
                        assert r.cigartuples == [(0, 151)]
                        j = 611 - r.reference_start
                        s, q = r.query_sequence, r.query_qualities
                        r.query_sequence = s[:j] + markers[name] + s[j + 1:]
                        r.query_qualities = q
                        r.set_tag('NM', r.get_tag('NM') + 1)
                    fields = r.to_string().split('\t')
                    fields[0] = name + '-' + fields[0]
                    fields[2] = name
                    dst.write(pysam.AlignedSegment.fromstring('\t'.join(fields), hdr))
    pysam.index(str(bam))
    return fa, bam, names, sources, markers, expected


def test_full_output_in_header_order_across_empty_targets(tmp_path):
    fa, bam, names, sources, markers, expected = _mixed_panel(tmp_path)
    out = tmp_path / 'all.vcf'
    assert chiasm.call_variants(bam, fa, out, threads=1) == 0
    first = out.read_bytes()
    assert chiasm.call_variants(bam, fa, out, threads=3) == 0
    assert out.read_bytes() == first
    positions, changes, found = [], [], {}
    with pysam.VariantFile(str(out)) as vcf:
        assert list(vcf.header.contigs) == names
        for r in vcf:
            ref = sources[r.chrom][0]
            assert ref[r.start:r.start + len(r.ref)] == r.ref
            positions.append((names.index(r.chrom), r.pos))
            gt = tuple(sorted(r.samples[0]['GT']))
            if 'SVTYPE' in r.info:
                assert r.filter.keys() == ['PASS']
                changes.append((r.chrom, *_key(ref, r.pos, len(r.ref) - 1, r.alts[0][1:]), gt))
            elif r.start == 611:
                assert gt == (0, 1) and r.chrom not in found
                found[r.chrom] = r.alts[0]
    assert positions == sorted(positions)
    assert sorted(changes) == sorted(expected)
    assert found == markers
    with pytest.raises(RuntimeError):
        chiasm.call_variants(bam, fa, out, region='absent')
    assert out.read_bytes() == first
