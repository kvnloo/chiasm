"""CHIASM: Unified zero-tuning variant, structural variant, native lift, and joint trio calling."""
from __future__ import annotations

from typing import Sequence, Tuple, Union

from ._core import (
    AlignStats,
    AlleleScore,
    ChannelModel,
    TrioJointSummary,
    calibrate_channel,
    convex_rl_deconvolve,
    log_betabinom,
    log_sfbb_null,
    native_align,
    native_align_batch,
    rle_forward_loglik,
    run_call,
    run_sv,
    run_trio_joint,
    score_locus,
)
from .cuda_backend import batch_log_sfbb_null, cuda_available

try:
    from importlib.metadata import version as _pkg_version
    __version__ = _pkg_version("chiasm")
except Exception:
    __version__ = "2.4.0"

__all__ = [
    "__version__",
    "AlignStats",
    "AlleleScore",
    "ChannelModel",
    "TrioJointSummary",
    "align_to_bam",
    "align_batch_to_bam",
    "call_variants",
    "call_sv",
    "call_trio_joint",
    "calibrate_channel",
    "convex_rl_deconvolve",
    "log_betabinom",
    "log_sfbb_null",
    "rle_forward_loglik",
    "score_locus",
    "batch_log_sfbb_null",
    "cuda_available",
]


def align_to_bam(
    ref_path: str,
    query_path: str,
    out_bam: str,
    *,
    sample_name: str = "SAMPLE",
    hp_tag: int = 0,
    is_assembly: bool = False,
    threads: int = 8,
) -> AlignStats:
    """Lift unaligned FASTQ/FASTA/uBAM reads or assembled haplotypes directly to sorted indexed BAM."""
    return native_align(
        ref_fasta=str(ref_path),
        query_path=str(query_path),
        out_bam=str(out_bam),
        sample_name=str(sample_name),
        hp_tag=int(hp_tag),
        is_assembly=bool(is_assembly),
        threads=int(threads),
    )


def align_batch_to_bam(
    ref_path: str,
    jobs: Sequence[Tuple[str, str, str, int, bool]],
    *,
    threads: int = 8,
) -> list[AlignStats]:
    """Lift multiple FASTQ/FASTA/uBAM inputs to sorted indexed BAMs sharing one reference index."""
    return native_align_batch(
        ref_fasta=str(ref_path),
        jobs=[(str(q), str(b), str(s), int(hp), bool(is_asm)) for q, b, s, hp, is_asm in jobs],
        threads=int(threads),
    )


def _files(x: Union[str, Sequence[str]]) -> Tuple[str, list[str]]:
    """The files of one person: the first of them, and the others."""
    v = [str(y) for y in x] if isinstance(x, (list, tuple)) else [str(x)]
    if not v:
        raise ValueError("no file with reads")
    return v[0], v[1:]


# Note: multi-BAM inputs (`more_bams`) are modeled jointly in small-variant calling (`small_only=True` / `chiasm small`);
# unified `chiasm call` runs the SV stage (>= 50 bp) on the primary BAM.
def call_variants(
    bam_path: Union[str, Sequence[str]],
    ref_path: str,
    out_vcf: str,
    *,
    region: str = "",
    sample_name: str = "SAMPLE",
    threads: int = 4,
    paradigm: str = "unified",
    verbose: bool = False,
    small_only: bool = False,
    sv_only: bool = False,
) -> int:
    """Call SNPs, indels (<50 bp), and structural variants (>=50 bp DEL, INS, INV, DUP) into VCF v4.3.

    ``bam_path`` may be a list of files with reads of the same sample from different machines (for example long and short reads). Each machine is
    learned from its own reads, and small variants are called from all of them together; structural variants are read from the first file.
    """
    if small_only and sv_only:
        raise ValueError("small_only and sv_only cannot both be True")
    first, more = _files(bam_path)
    return run_call(
        bam_path=first,
        more_bams=more,
        ref_path=str(ref_path),
        out_vcf=str(out_vcf),
        region=str(region),
        sample_name=str(sample_name),
        threads=int(threads),
        paradigm=str(paradigm),
        verbose=bool(verbose),
        small_only=bool(small_only),
        sv_only=bool(sv_only),
    )


def call_sv(
    bam_path: str,
    ref_path: str,
    out_vcf: str,
    *,
    region: str = "",
    sample_name: str = "SAMPLE",
    threads: int = 4,
    paradigm: str = "unified",
    verbose: bool = False,
) -> int:
    """Call structural variants (DEL, INS, INV, DUP >= 50 bp) into VCF v4.3."""
    return run_sv(
        bam_path=str(bam_path),
        ref_path=str(ref_path),
        out_vcf=str(out_vcf),
        region=str(region),
        sample_name=str(sample_name),
        threads=int(threads),
        paradigm=str(paradigm),
        verbose=bool(verbose),
    )


def call_trio_joint(
    ref_path: str,
    proband_bam: Union[str, Sequence[str]],
    out_vcf: str,
    *,
    hap1_bam: str = "",
    hap2_bam: str = "",
    maternal_bam: Union[str, Sequence[str]] = "",
    paternal_bam: Union[str, Sequence[str]] = "",
    region: str = "",
    proband_name: str = "PROBAND",
    maternal_name: str = "MATERNAL",
    paternal_name: str = "PATERNAL",
    assembly_is_trio_binned: bool = False,
    threads: int = 8,
    verbose: bool = False,
) -> TrioJointSummary:
    """Call a proband and one or both of its parents together into one phased multi-sample VCF.

    The haplotypes of all of them are compared at once: what is inherited, what is new, and what the reads of all of them show alike although none
    has it. A person may be given as a list of files, one for each machine that has read it. Assembled haplotypes of the proband, if given, add
    evidence and the variants that no read shows.
    """
    people = [_files(x) for x in (proband_bam, maternal_bam, paternal_bam)]
    return run_trio_joint(
        ref_path=str(ref_path),
        hap1_bam=str(hap1_bam),
        hap2_bam=str(hap2_bam),
        proband_bam=people[0][0],
        maternal_bam=people[1][0],
        paternal_bam=people[2][0],
        more_bams=[more for _, more in people],
        out_vcf=str(out_vcf),
        region=str(region),
        proband_name=str(proband_name),
        maternal_name=str(maternal_name),
        paternal_name=str(paternal_name),
        assembly_is_trio_binned=bool(assembly_is_trio_binned),
        threads=int(threads),
        verbose=bool(verbose),
    )
