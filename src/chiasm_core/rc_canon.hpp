#pragma once
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <htslib/sam.h>
#include "channel.hpp"

namespace chiasm {

inline char rc_base_char(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'T': case 't': return 'A';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        default: return 'N';
    }
}

inline std::string rc_dna_str(const std::string& s) {
    std::string out(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) {
        out[i] = rc_base_char(s[s.size() - 1 - i]);
    }
    return out;
}

// 4-bit htslib BAM base complement table (A=1<->T=8, C=2<->G=4, N=15->15, exact involution!)
inline uint8_t bam_comp4(uint8_t c) {
    static constexpr uint8_t TBL[16] = {
        0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15
    };
    return TBL[c & 0xF];
}

// Strictly RC-symmetric canonical sequence hash on full read sequence (for thinning tie-breaks).
inline uint64_t canon_seq_hash_bam1(const bam1_t* b) {
    static constexpr uint8_t C4_T[16] = {0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15};
    uint64_t sf = 1469598103934665603ULL, sr = 1469598103934665603ULL;
    const uint8_t* sq = bam_get_seq(b);
    int ql = b->core.l_qseq;
    for (int qi = 0; qi < ql; ++qi) {
        sf ^= bam_seqi(sq, qi); sf *= 1099511628211ULL;
        sr ^= C4_T[bam_seqi(sq, ql - 1 - qi)]; sr *= 1099511628211ULL;
    }
    return std::min(sf, sr);
}

// Strip all aux tags (MM/ML/mv/fi/ri/MD/etc. — never read inside ActiveComp/STEP 1B/1C)
// while preserving QNAME, CIGAR, SEQ, QUAL, FLAG, MAPQ, and mate fields bit-identically!
inline Bam1Ptr strip_bam1_aux(const bam1_t* src) {
    Bam1Ptr dst(bam_init1());
    if (!dst) throw std::runtime_error("bam_init1 failed in strip_bam1_aux");
    const char* qn = bam_get_qname(src);
    const size_t l_qname = std::strlen(qn);
    const uint32_t n_cig = src->core.n_cigar;
    const uint32_t* scig = bam_get_cigar(src);
    const int32_t qlen = src->core.l_qseq;
    const uint8_t* sseq = bam_get_seq(src);
    const uint8_t* squal = bam_get_qual(src);
    static constexpr char B2C[16] = {'=','A','C','M','G','R','S','V','T','W','Y','H','K','D','B','N'};
    std::string seq_buf(static_cast<size_t>(std::max(0, qlen)), 'N');
    std::string qual_buf(static_cast<size_t>(std::max(0, qlen)), '\0');
    for (int32_t q = 0; q < qlen; ++q) {
        seq_buf[q] = B2C[bam_seqi(sseq, q) & 0xF];
        qual_buf[q] = static_cast<char>(squal[q]);
    }
    if (bam_set1(dst.get(), l_qname, qn, src->core.flag, src->core.tid, src->core.pos, src->core.qual,
                 n_cig, n_cig > 0 ? scig : nullptr,
                 src->core.mtid, src->core.mpos, src->core.isize,
                 static_cast<size_t>(std::max(0, qlen)),
                 qlen > 0 ? seq_buf.data() : nullptr,
                 qlen > 0 ? qual_buf.data() : nullptr, 0) < 0) {
        throw std::runtime_error("bam_set1 failed in strip_bam1_aux");
    }
    return dst;
}

// Exact Z_2 involution mapping a BAM alignment record into a local window [cb, ce):
//   - forward (flip == false): shifts pos by -cb (all sequence/cigar/qual/flag unchanged).
//   - mirrored (flip == true): pos' = ce - bam_endpos(src), reversed CIGAR, revcomp 4-bit SEQ,
//     reversed QUAL, flipped BAM_FREVERSE bit; preserves exact QNAME and MAPQ.
inline Bam1Ptr project_bam1_to_comp(const bam1_t* src, int64_t cb, int64_t ce, bool flip, int64_t comp_offset = 10000000LL) {
    Bam1Ptr dst(bam_init1());
    if (!dst) throw std::runtime_error("bam_init1 failed in project_bam1_to_comp");
    const char* qn = bam_get_qname(src);
    size_t l_qname = std::strlen(qn);
    uint32_t n_cig = src->core.n_cigar;
    int32_t qlen = src->core.l_qseq;
    const uint32_t* scig = bam_get_cigar(src);
    const uint8_t* sseq = bam_get_seq(src);
    const uint8_t* squal = bam_get_qual(src);

    std::vector<uint32_t> cig_buf(n_cig);
    std::string seq_buf(static_cast<size_t>(std::max(0, qlen)), 'N');
    std::string qual_buf(static_cast<size_t>(std::max(0, qlen)), '\0');

    static constexpr char B2C[16] = {'=','A','C','M','G','R','S','V','T','W','Y','H','K','D','B','N'};
    if (!flip) {
        for (uint32_t k = 0; k < n_cig; ++k) cig_buf[k] = scig[k];
        for (int32_t q = 0; q < qlen; ++q) {
            seq_buf[q] = B2C[bam_seqi(sseq, q) & 0xF];
            qual_buf[q] = static_cast<char>(squal[q]);
        }
    } else {
        for (uint32_t k = 0; k < n_cig; ++k) cig_buf[k] = scig[n_cig - 1 - k];
        for (int32_t q = 0; q < qlen; ++q) {
            seq_buf[q] = B2C[bam_comp4(bam_seqi(sseq, qlen - 1 - q))];
            qual_buf[q] = static_cast<char>(squal[qlen - 1 - q]);
        }
    }

    int64_t new_pos = comp_offset + (flip ? (ce - static_cast<int64_t>(bam_endpos(src)))
                                          : (static_cast<int64_t>(src->core.pos) - cb));
    uint16_t new_flag = flip ? static_cast<uint16_t>(src->core.flag ^ BAM_FREVERSE)
                             : src->core.flag;

    if (bam_set1(dst.get(), l_qname, qn, new_flag, 0, new_pos, src->core.qual,
                 n_cig, cig_buf.empty() ? nullptr : cig_buf.data(),
                 -1, -1, 0,
                 static_cast<size_t>(std::max(0, qlen)),
                 qlen > 0 ? seq_buf.data() : nullptr,
                 qlen > 0 ? qual_buf.data() : nullptr,
                 0) < 0) {
        throw std::runtime_error("bam_set1 failed in project_bam1_to_comp");
    }
    return dst;
}

} // namespace chiasm
