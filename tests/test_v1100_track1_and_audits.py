import pytest
import random
import tempfile
from pathlib import Path
import pysam
import chiasm


def _write_bam(path: Path, ref_len: int, reads):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c1", "LN": ref_len}]}
    u = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(u), "wb", header=hdr) as out:
        for qn, pos, seq, cig, flag, mq in reads:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.reference_id = 0
            a.reference_start = pos
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.cigartuples = cig
            a.flag = flag
            a.mapping_quality = mq
            out.write(a)
    pysam.sort("-o", str(path), str(u))
    pysam.index(str(path))
    u.unlink()


@pytest.mark.skip(reason="v2.0.0 breaking change: read-backed phasing is internal; VCF emits diploid 0/1 without PS tags")
def test_v1100_unpaired_star_qname_snp_phasing_and_zero_switches():
    """Unpaired long reads carrying placeholder QNAME '*' (or merged unpaired BAMs with duplicate
    QNAMEs) must NOT merge distinct reads onto one rid: >= 70/100 het SNPs phased with 0 phase switches
    (genuinely bites v1.9.0 where qname_to_id collapsed all '*' reads onto rid=0 -> 0 phased SNPs!)."""
    rng = random.Random(11001)
    L = 120000
    seq = [rng.choice("ACGT") for _ in range(L)]
    ALT = {"A": "C", "C": "G", "G": "T", "T": "A"}
    snps = [4000 + i * 1000 for i in range(100)]
    ref_str = "".join(seq)

    reads = []
    for i in range(L * 30 // 3500):
        st = rng.randint(0, L - 3600)
        en = st + 3500
        hap = i & 1
        flg = 0x10 if ((i >> 1) & 1) else 0  # strictly unpaired!
        arr = list(ref_str[st:en])
        if hap == 1:
            for sp in snps:
                if st + 10 <= sp < en - 10:
                    arr[sp - st] = ALT[ref_str[sp]]
        reads.append(("*", st, "".join(arr), [(0, len(arr))], flg, 60))

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "ref.fa"
        fa.write_text(f">c1\n{ref_str}\n")
        pysam.faidx(str(fa))
        bam = Path(td) / "star.bam"
        _write_bam(bam, L, reads)
        vcf = Path(td) / "out.vcf"
        chiasm.call_variants(str(bam), str(fa), str(vcf), threads=4, verbose=False)
        phased = {}
        for r in pysam.VariantFile(str(vcf)):
            if r.filter.keys() not in (["PASS"], []):
                continue
            s = r.samples[0]
            if s.phased and s.get("PS") is not None:
                phased.setdefault(s["PS"], []).append(s["GT"])
    n_phased = sum(len(v) for v in phased.values())
    assert n_phased >= 70, f"Expected >=70 phased SNPs with QNAME='*', got {n_phased}"
    # Inside each phase block, all planted H1 SNPs must share the same phase (0 switches!)
    switches = sum(min(v.count((0, 1)), v.count((1, 0))) for v in phased.values())
    assert switches == 0, f"Expected 0 phase switches on '*' unpaired reads, got {switches}"
