"""Sequence-resolved structural alleles from clipped reads, not split tags."""
from __future__ import annotations

import random

import chiasm
import pysam
import pytest


def reverse_complement(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def normalize(ref, cut, removed, inserted):
    while cut > 1:
        b = ref[cut - 1]
        if removed:
            if b != ref[cut + removed - 1]:
                break
        else:
            if b != inserted[-1]:
                break
            inserted = b + inserted[:-1]
        cut -= 1
    return cut, ref[cut-1:cut + removed], ref[cut-1] + inserted


def random_sequence(rng, size):
    return ''.join(rng.choices('ACGT', k=size))


def library(seed, signal=True):
    rng = random.Random(seed)
    ref = random_sequence(rng, 24000)
    truth = [(6100, 198, ''), (17000, 0, random_sequence(rng, 90))] if signal else []
    length = 151
    reads = []
    for chromosome in (0, 1):
        changes = truth if chromosome else []
        bases, segments = [], []
        pos, k = 0, 0
        for cut, d, ins in changes + [(len(ref), 0, '')]:
            segment = ref[pos:cut]
            bases.extend([segment, ins])
            segments.append((k, k + len(segment), pos))
            pos = cut + d
            k += len(segment) + len(ins)
        sequence = ''.join(bases)
        for i, start in enumerate(range(2 + chromosome, len(sequence) - length, 7)):
            # Synthetic mapping reports the longer aligned flank. Never emit
            # CIGAR insertions/deletions, split tags or extra alignments.
            choices = []
            for a, b, p in segments:
                lo, hi = max(a, start), min(b, start + length)
                if hi > lo:
                    choices.append((hi - lo, lo - start, p + lo - a))
            aligned, left, p = max(choices)
            right = length - left - aligned
            cigar = [(op, n) for op, n in [(4, left), (0, aligned), (4, right)] if n]
            s = sequence[start:start + length]
            assert ref[p:p + aligned] == s[left:left + aligned]
            reads.append((p, (i + chromosome) % 2, cigar, s, f'r{chromosome}_{i}'))
    return ref, truth, reads


def write_case(folder, ref, reads, rc=False, shuffle=False, padding=0):
    folder.mkdir(parents=True, exist_ok=True)
    original_size = len(ref)
    if rc:
        ref = reverse_complement(ref)
    ref += 'N' * padding
    fa = folder/'r.fa'
    fa.write_text('>chr1\n' + ref + '\n')
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_references(['chr1'], [len(ref)])
    records = []
    order = list(reads)
    if shuffle:
        random.Random(543).shuffle(order)
    for i, (pos, strand, cigar, sequence, name) in enumerate(order):
        if rc:
            pos = original_size - pos - sum(n for op, n in cigar if op == 0)
            strand = 1 - strand
            cigar = list(reversed(cigar))
            sequence = reverse_complement(sequence)
        a = pysam.AlignedSegment(header)
        a.query_name = f'new-{i}' if shuffle else name
        a.query_sequence = sequence
        a.query_qualities = pysam.qualitystring_to_array('I'*len(sequence))
        a.reference_id = 0
        a.reference_start = pos
        a.flag = 16 if strand else 0
        a.mapping_quality = 60
        a.cigartuples = cigar
        a.set_tag('NM', 0)
        records.append(a)
    bam = folder/'reads.bam'
    records.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(bam), 'wb', header=header) as writer:
        for r in records:
            writer.write(r)
    pysam.index(str(bam))
    with pysam.AlignmentFile(str(bam)) as check:
        assert check.count('chr1', read_callback='nofilter') == len(records)
    return fa, bam


def check_calls(ref, out, rc=False):
    calls = []
    with pysam.VariantFile(out) as variants:
        for r in variants:
            if 'SVTYPE' not in r.info:
                continue
            sample = r.samples[0]
            cut = r.pos
            rr, aa = r.ref, r.alts[0]
            assert r.filter.keys() == ['PASS'] and rr[0] == aa[0]
            assert r.info['SVLEN'] == len(aa) - len(rr)
            gt = tuple(sorted(sample['GT']))
            assert sample['PL'][sum(gt)] == 0
            assert sum(sample['AD']) == sample['DP']
            assert sum(r.info['SAF']) == sample['AD'][1]
            assert (reverse_complement(ref) if rc else ref)[cut-1:cut-1+len(rr)] == rr
            d = len(rr) - 1
            ins = aa[1:]
            if rc:
                cut = len(ref) - cut - d
                ins = reverse_complement(ins)
            key = normalize(ref, cut, d, ins)
            calls.append((key, gt, sample['PL'], sample['AD'], float(r.qual), sample['GQ']))
    return sorted(calls)


def _run(folder, ref, region='', rc=False, threads=1):
    output = folder / f'variants-{region}.vcf'
    ret = chiasm.call_variants(folder / 'reads.bam', folder / 'r.fa', output,
                                region=region, threads=threads)
    assert ret == 0
    return check_calls(ref, str(output), rc)


@pytest.mark.parametrize('seed', [422, 6153])
def test_both_junctions_from_clipped_ends(tmp_path, seed):
    """The two short clipped flanks must recover a single exact allele."""
    ref, truth, reads = library(seed)
    expected = sorted(normalize(ref, *change) for change in truth)
    folder = tmp_path / 'forward'
    write_case(folder, ref, reads)
    calls = _run(folder, ref)
    assert [r[0] for r in calls] == expected
    assert all(r[1] == (0, 1) for r in calls)
    for label, params in [('reverse', {'rc': True}), ('shuffle', {'shuffle': True}),
                          ('padding', {'padding': 500000})]:
        other = tmp_path / label
        write_case(other, ref, reads, **params)
        assert _run(other, ref, rc=params.get('rc', False), threads=3) == calls
    # A seed at the exclusive end reports a VCF anchor one base earlier.
    # In repeats a still earlier anchor is equivalent. Restrict *outputs*,
    # never the collection of molecules that can support those outputs.
    for loc in (6100, 17000):
        both = [c for c in calls if c[0][0] <= loc]
        assert _run(folder, ref, region=f'chr1:1-{loc}') == both
        assert _run(folder, ref, region=f'chr1:{loc}-{loc}') == [
            c for c in calls if c[0][0] == loc]
        assert _run(folder, ref, region=f'chr1:{loc+1}-{loc+150}') == []


def test_fragment_not_clip_multiplicity(tmp_path):
    ref, truth, reads = library(422)
    # All clipped observations come from two templates. Repeated ends
    # cannot establish the same support as independent molecules.
    copies = [(p, s, c, seq, name if len(c) == 1 else f'copy{s}')
              for p, s, c, seq, name in reads]
    write_case(tmp_path / 'repeat', ref, copies)
    assert _run(tmp_path / 'repeat', ref) == []
    ref, _, reads = library(422, signal=False)
    write_case(tmp_path / 'null', ref, reads)
    assert _run(tmp_path / 'null', ref) == []
