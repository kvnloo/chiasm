"""An unlinked change in read density is not evidence of a particular junction."""
import random

import pytest

pysam = pytest.importorskip("pysam")

import chiasm


def _depth_fixture(folder, interior, dup, signal):
    rng = random.Random(8337)
    n = 320_000
    seq = ''.join(rng.choices('ACGT', k=n))
    a, b = 56_000, 264_000
    width = 1_000
    fa, bam = folder / 'ref.fa', folder / 'reads.bam'
    header = pysam.AlignmentHeader.from_references(['primary'], [n])
    fa.write_text('>primary\n' + seq + '\n')
    pysam.faidx(str(fa))
    records = []
    for p in range(0, n - width, 50):
        center = p + width // 2
        if interior == 'spike':
            copies = 22 if (a+b)//2 <= center < (a+b)//2 + (b-a)//10 else 2
        else:
            copies = interior if a <= center < b else 2
        for j in range(copies):
            read = pysam.AlignedSegment(header)
            read.query_name = f'b{p}-{j}'
            read.reference_id = 0
            read.reference_start = p
            read.flag = 16 * ((p // 50 + j) % 2)
            read.mapping_quality = 60
            read.query_sequence = seq[p:p + width]
            read.cigartuples = [(0,width)]
            read.query_qualities = pysam.qualitystring_to_array('I' * width)
            records.append(read)
    # Split the physical sequence at the left cut for a deletion, and
    # from the right cut back to the left for a tandem duplication.
    for j in range(signal):
        read = pysam.AlignedSegment(header)
        read.query_name = f'j{j}'
        read.reference_id = 0
        left = width//2 + j - signal//2
        read.reference_start = a if dup else a-left
        read.flag = 16 * (j % 2)
        read.mapping_quality = 60
        read.query_sequence = (seq[b-left:b] + seq[a:a + width-left]) if dup else (seq[a-left:a]+seq[b:b+width-left])
        read.cigartuples = [(4,left),(0,width-left)] if dup else [(0,left),(4,width-left)]
        read.query_qualities = pysam.qualitystring_to_array('I' * width)
        strand = '-' if read.flag else '+'
        cigar=f'{left}M{width-left}S' if dup else f'{left}S{width-left}M'
        read.set_tag('SA', f'primary,{b-left+1 if dup else b+1},{strand},{cigar},60,0;')
        records.append(read)
    records.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(bam,'wb',header=header) as out:
        for r in records:
            out.write(r)
    pysam.index(str(bam))
    return fa, bam


def _calls(folder, fa, bam, region, threads):
    out = folder / f'calls-{threads}.vcf'
    assert chiasm.call_variants(bam, fa, out, region=region, threads=threads) == 0
    with pysam.VariantFile(out) as variants:
        return [(r.info['SVTYPE'], r.pos, r.stop, r.info['SVLEN'], r.samples[0]['GT'],
                 r.info.get('DRATIO'), r.samples[0]['AD'], r.samples[0]['PL'], r.qual)
                for r in variants if r.info.get('SVTYPE') in ('DEL', 'DUP')]


@pytest.mark.parametrize(('kind', 'copies', 'splits', 'dosage'), [
    ('DEL', 0, 16, 2), ('DEL', 1, 16, 1), ('DEL', 2, 16, 0),
    ('DUP', 3, 20, 1), ('DUP', 4, 40, 2), ('DUP', 2, 4, 0),
    # Too few junctions for an amplification, even when the interval
    # average nearly matches four copies because of one deep subregion.
    ('DUP', 8, 4, 0), ('DUP', 'spike', 4, 0),
])
def test_depth_and_junction_agreement(tmp_path, kind, copies, splits, dosage):
    fa, bam = _depth_fixture(tmp_path, copies, kind == 'DUP', splits)
    with pysam.AlignmentFile(bam, 'rb') as f:
        assert sum(r.has_tag('SA') for r in f.fetch()) == splits
        depth = sum(1 for _ in f.fetch('primary', 170_000, 170_001))
        assert depth == 20 * (22 if copies == 'spike' else copies)
    full = _calls(tmp_path, fa, bam, 'primary:1-320000', 4)
    assert full == _calls(tmp_path, fa, bam, 'primary:55001-57000', 1)
    if not dosage:
        assert not full
        return
    call, = full
    assert call[:4] == (kind, 56_000, 264_000, -208_000 if kind == 'DEL' else 208_000)
    assert sum(call[4]) == dosage
    assert call[5] == pytest.approx(copies / 2, abs=0.02)
    assert call[6][1] == splits
    assert call[7][dosage] == min(call[7]) == 0
