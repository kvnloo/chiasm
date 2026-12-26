"""Continuous read sequences are measurements, even when a mapper divides one change."""
from __future__ import annotations

import random

import chiasm
import pysam
import pytest


def _rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def _fixture(folder, insertion, dosage, split, reverse=False, repeated=False, boundary=False,
             island=None):
    rng = random.Random(1928)
    if boundary:
        # The reported anchor moves left through an exact repeat. All
        # recorded gaps start on the other side of the tile boundary.
        ref = ''.join(rng.choices('ACGT', k=500_000))
        cut = 250_020
        motif = ref[cut-80:cut]
        ins = motif[:40] + motif[0] + motif[41:]
        ref = ref[:cut-80] + ins + ins + ins[0] + ref[cut+81:]
    else:
        ref = ''.join(rng.choices('ACGT', k=24_000))
        cut = 12_000
        # A single matched base can be placed either inside or at the end
        # of this exact 80-base change. Both alignments spell the same DNA.
        ref = ref[:cut+40] + ref[cut+80] + ref[cut+41:]
        ins = ''.join(rng.choices('ACGT', k=40)) + ref[cut] + ''.join(rng.choices('ACGT', k=39))
    drop = 0 if insertion else 80
    if not insertion:
        ins = ''
    if island:
        left_gap, middle, right_gap = island
        whole = left_gap + middle + right_gap
        observed, ins = (middle, whole) if insertion else (whole, middle)
        drop = len(observed)
        ref = ref[:cut] + observed + ref[cut+drop:]
    sample = ref[:cut] + ins + ref[cut+drop:]
    rows = []
    def add(start, name, strand, cigar, seq, nm):
        if reverse:
            start = len(ref) - start - sum(n for op, n in cigar if op in (0, 2))
            seq = _rc(seq)
            cigar = list(reversed(cigar))
            strand = 1 - strand
        rows.append((start, name, strand, cigar, seq, nm))
    for i, p in enumerate(range(0, len(ref)-1600, 50)):
        if p + 1600 < cut - 100 or p > cut + 180:
            add(p, f'flank{i}', i % 2, [(0, 1600)], ref[p:p+1600], 0)
    for j in range(32):
        p = cut - 600 - 11*j
        if j >= dosage*16:
            add(p, f'control{j}', j % 2, [(0, 1600)], ref[p:p+1600], 0)
            continue
        op = 1 if insertion else 2
        middle = [(op, 40), (0, 1), (op, 40)] if split else [(op, 80)]
        if island:
            middle = [(op, len(left_gap)), (0, len(island[1])), (op, len(right_gap))]
        left = cut-p
        right = 1600-left-int(split)-len(ins)
        cigar = [(0, left), *middle, (0, right)]
        seq = sample[p:p+1600]
        i, t = p, 0
        for code, n in cigar:
            if code == 0:
                assert seq[t:t+n] == ref[i:i+n]
            i += n if code != 1 else 0
            t += n if code != 2 else 0
        assert t == len(seq) == 1600
        name = f'observation{j % 2 if repeated else j}'
        add(p, name, j % 2, cigar, seq, abs(drop - len(ins)))
    if reverse:
        rng.shuffle(rows)
        ref, sample = _rc(ref), _rc(sample)
    folder.mkdir()
    fa, bam = folder/'ref.fa', folder/'reads.bam'
    fa.write_text('>primary\n' + ref + '\n')
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_references(['primary'], [len(ref)])
    with pysam.AlignmentFile(bam, 'wb', header=header) as out:
        for p, name, strand, cigar, seq, nm in sorted(rows, key=lambda x: x[0]):
            rec = pysam.AlignedSegment(header)
            rec.query_name, rec.query_sequence = name, seq
            rec.flag, rec.reference_id = 16 * strand, 0
            rec.reference_start, rec.mapping_quality = p, 60
            rec.cigartuples = cigar
            rec.query_qualities = pysam.qualitystring_to_array('I' * len(seq))
            rec.set_tag('NM', nm)
            out.write(rec)
    pysam.index(str(bam))
    return fa, bam, ref, sample


def _records(folder, fixture, threads, region=''):
    fa, bam, ref, sample = fixture
    out = folder / f'calls-{threads}.vcf'
    assert chiasm.call_variants(bam, fa, out, region=region, threads=threads) == 0
    calls = []
    with pysam.VariantFile(out) as vc:
        for r in vc:
            assert 'SVTYPE' in r.info, 'duplicate small call for part of the same edit'
            g = r.samples[0]
            alt = r.alts[0]
            assert r.filter.keys() == ['PASS']
            assert ref[r.start:r.start+len(r.ref)] == r.ref
            assert ref[:r.start] + alt + ref[r.start+len(r.ref):] == sample
            assert r.info['SVLEN'] == len(alt) - len(r.ref)
            assert sum(g['AD']) == g['DP']
            assert sum(r.info['SAF']) == g['AD'][1]
            dose = sum(g['GT'])
            assert g['PL'][dose] == 0 and g['GQ'] > 0
            calls.append((r.pos, r.info['SVLEN'], dose, g['AD'], g['PL']))
    return calls


@pytest.mark.parametrize('insertion', (False, True))
@pytest.mark.parametrize('dose', (1, 2))
def test_complete_tract_invariant_to_split(tmp_path, insertion, dose):
    calls = []
    for name, split, reverse in [('gap', False, False), ('split', True, False),
                                  ('reflection', True, True)]:
        d = tmp_path/name
        data = _fixture(d, insertion, dose, split, reverse)
        answer = _records(d, data, 1 if not split else 3)
        assert len(answer) == 1 and answer[0][2] == dose
        pos = answer[0][0]
        assert _records(d, data, 2, f'primary:{pos}-{pos}') == answer
        assert _records(d, data, 2, f'primary:{pos+1}-{pos+120}') == []
        calls.append(answer[0])
    assert calls[0] == calls[1]
    assert calls[1][1:] == calls[2][1:]


def test_repeated_alignments_not_independent_templates(tmp_path):
    d = tmp_path/'repeated'
    data = _fixture(d, True, 1, split=True, repeated=True)
    assert _records(d, data, 3) == []


@pytest.mark.parametrize('insertion', (False, True))
def test_anchor_outside_measurement_tile(tmp_path, insertion):
    answers = []
    for name, split in [('tandem', False), ('split', True)]:
        d = tmp_path/name
        data = _fixture(d, insertion, 1, split, boundary=True)
        answer = _records(d, data, 1)
        assert len(answer) == 1 and answer[0][2] == 1
        left = answer[0][0]
        assert left < 250_000
        assert _records(d, data, 2, f'primary:{left}-{left}') == answer
        assert _records(d, data, 3, f'primary:{left}-{left+200}') == answer
        answers.append(answer)
    assert answers[0] == answers[1]


@pytest.mark.parametrize('insertion', (False, True))
@pytest.mark.parametrize('width', (2, 6, 9, 17))
def test_retained_island_spelled_by_reported_alleles(tmp_path, insertion, width):
    # A fitted copy is not itself a noisy sequencing read. Deleting the
    # island and aligning it back as a short insertion is a legal script,
    # but reporting only the deletion would erase observed DNA.
    rng = random.Random(514)
    parts = tuple(''.join(rng.choices('ACGT', k=n)) for n in (67, width, 83))
    for flip in (False, True):
        d = tmp_path / str(flip)
        fa, bam, ref, sample = _fixture(d, insertion, 2, False, reverse=flip, island=parts)
        out = d / 'calls.vcf'
        assert chiasm.call_variants(bam, fa, out, threads=1+int(flip)) == 0
        bases, pos = [], 0
        with pysam.VariantFile(out) as vc:
            for r in vc:
                assert r.filter.keys() == ['PASS']
                assert r.samples[0]['GT'] == (1, 1)
                assert r.start >= pos and r.ref == ref[r.start:r.start+len(r.ref)]
                assert r.info['SVLEN'] == len(r.alts[0]) - len(r.ref)
                bases.extend([ref[pos:r.start], r.alts[0]])
                pos = r.start + len(r.ref)
        bases.append(ref[pos:])
        assert ''.join(bases) == sample
