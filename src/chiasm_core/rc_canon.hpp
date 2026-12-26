#pragma once
#include <algorithm>
#include <array>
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
constexpr uint8_t bam_comp4(uint8_t c) {
    constexpr uint8_t TBL[16] = {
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
    // The auxiliary data are a trailing byte range. Do not unpack a long
    // read into ASCII and re-encode it for every component it crosses.
    bam1_t view=*src;
    const auto used=bam_get_aux(src)-src->data;
    if(used<0 || used>src->l_data) throw std::runtime_error("Invalid alignment layout");
    view.l_data=static_cast<int>(used);
    Bam1Ptr dst(bam_dup1(&view));
    if(!dst) throw std::runtime_error("Cannot copy packed alignment");
    const auto len=src->core.l_qseq;
    if(len&1) bam_get_seq(dst.get())[len/2]&=0xf0;
    return dst;
}

// Exact Z_2 involution mapping a BAM alignment record into a local window [cb, ce):
//   - forward (flip == false): shifts pos by -cb (all sequence/cigar/qual/flag unchanged).
//   - mirrored (flip == true): pos' = ce - bam_endpos(src), reversed CIGAR, revcomp 4-bit SEQ,
//     reversed QUAL, flipped BAM_FREVERSE bit; preserves exact QNAME and MAPQ.
inline Bam1Ptr project_bam1_to_comp(const bam1_t* src, int64_t cb, int64_t ce, bool flip, int64_t comp_offset = 10000000LL) {
    auto dst=strip_bam1_aux(src);
    auto& x=dst->core;
    x.pos = comp_offset+(flip ? ce-bam_endpos(src) : x.pos-cb);
    x.tid=0; x.mtid=-1; x.mpos=-1; x.isize=0;
    if(flip) {
        x.flag^=BAM_FREVERSE;
        auto* cigar=bam_get_cigar(dst.get());
        auto* qual=bam_get_qual(dst.get());
        auto* seq=bam_get_seq(dst.get());
        const int n=x.l_qseq, bytes=n/2+(n&1);
        std::reverse(cigar,cigar+x.n_cigar);
        std::reverse(qual,qual+n);
        // Each byte contains two successive bases. Reverse the bytes
        // while swapping and complementing the two 4-bit symbols. With
        // odd length the padding nibble is now first, so shift it out.
        static constexpr auto rc=[] {
            std::array<std::uint8_t,256> v{};
            for(size_t i=0;i<v.size();++i)
                v[i]=(bam_comp4(i&15)<<4) | bam_comp4(i>>4);
            return v;
        }();
        for(int a=0,b=bytes-1;a<=b;++a,--b) {
            const auto lo=rc[seq[a]],hi=rc[seq[b]];
            seq[a]=hi;seq[b]=lo;
        }
        if(n&1) {
            for(int i=0;i+1<bytes;++i)seq[i]=std::uint8_t((seq[i]<<4)|(seq[i+1]>>4));
            seq[bytes-1]<<=4;
        }
    }
    x.bin=hts_reg2bin(x.pos,bam_endpos(dst.get()),14,5);
    return dst;
}

} // namespace chiasm
