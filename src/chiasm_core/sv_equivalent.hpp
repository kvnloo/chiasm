#pragma once
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include <htslib/sam.h>
#include "sv_exposure.hpp"

namespace chiasm::junction::equivalent {
using Op=std::uint32_t;
using Path=std::vector<Op>;
inline constexpr auto longest=std::numeric_limits<Op>::max()>>BAM_CIGAR_SHIFT;
inline bool residue(int a) {return a==BAM_CMATCH || a==BAM_CEQUAL || a==BAM_CDIFF;}
inline void emit(Path& path,int op,size_t length) {
    if(!length) return;
    if(!path.empty() && bam_cigar_op(path.back())==unsigned(op) &&
            length<=longest-bam_cigar_oplen(path.back())) {
        path.back()+=Op(length)<<BAM_CIGAR_SHIFT;
    } else {
        if(length>longest) throw std::length_error("Overlong alignment operation");
        path.push_back(bam_cigar_gen(Op(length),op));
    }
}
struct Gap { size_t op, column, before; };
// A run of same-direction gaps is a long string S with some letters
// skipped. A is the aligned subsequence of S. Joining gaps i through j
// is lossless exactly when the prefix of A on the old i-register and
// the suffix on the new j-register cover all intervening columns. All
// aligned letter pairs (including mismatches) are then unchanged.
inline bool compact(std::span<const Op> v,std::string_view s,Path& out) {
    const int type=bam_cigar_op(v.front());
    std::string a;
    std::vector<Gap> gaps;
    size_t skipped=0;
    for(size_t i=0;i<v.size();++i) {
        size_t n=bam_cigar_oplen(v[i]);
        if(bam_cigar_op(v[i])==unsigned(type)) {
            gaps.push_back({i,a.size(),skipped}); skipped+=n;
        } else a.append(s.substr(a.size()+skipped,n));
    }
    const auto count=gaps.size();
    gaps.push_back({v.size(),a.size(),skipped});
    auto end=[&](size_t i,int sign) {
        size_t p=gaps[i].column,d=gaps[i+(sign<0)].before;
        while(sign>0?p<a.size():p>0) {
            auto x=sign>0?p:p-1;
            if(a[x]!=s[x+d] || a[x]=='N') break;
            if(sign>0) ++p; else --p;
        }
        return p;
    };
    auto join=[&](size_t i,size_t j,size_t cut) {
        const auto split=cut-gaps[i].column, n=gaps[j+1].before-gaps[i].before;
        size_t pos=0; bool placed=false;
        for(size_t u=gaps[i].op;u<gaps[j].op;++u) {
            auto code=bam_cigar_op(v[u]);
            if(code==unsigned(type)) continue;
            size_t width=bam_cigar_oplen(v[u]);
            if(!placed && pos+width>=split) {
                emit(out,code,split-pos);emit(out,type,n);placed=true;
                emit(out,code,pos+width-split);
            } else emit(out,code,width);
            pos+=width;
        }
        if(!placed) emit(out,type,n);
    };
    // No need for the partition search on a completely commutable run.
    const auto first=end(0,1);
    if(skipped<=longest && first>=end(count-1,-1)) {
        join(0,count-1,first);return true;
    }
    // Minimum gap starts, allowing a new operation only for a change
    // in the structural observation domain. Singleton steps retain the
    // original representation and any smaller independent indels.
    std::vector<size_t> front(count), cost(count+1), source(count+1), cut(count+1);
    for(size_t j=0;j<count;++j) {
        auto& score=cost[j+1]; score=cost[j]+1; source[j+1]=j;
        auto right=end(j,-1); front[j]=end(j,1);
        for(size_t i=0;i<j;++i) {
            const auto length=gaps[j+1].before-gaps[i].before;
            if(length<min_size) break;
            if(length>longest || front[i]<right || cost[i]+1>=score) continue;
            score=cost[i]+1;source[j+1]=i;cut[j+1]=std::min(front[i],gaps[j].column);
        }
    }
    if(cost[count]==count) return false;
    std::vector<size_t> path;
    for(size_t j=count;j;j=source[j]) path.push_back(j);
    for(auto p=path.rbegin();p!=path.rend();++p) {
        auto i=source[*p],j=*p-1;
        if(i) out.insert(out.end(),v.begin()+gaps[i-1].op+1,v.begin()+gaps[i].op);
        if(i==j) out.push_back(v[gaps[i].op]);
        else join(i,j,cut[*p]);
    }
    return true;
}

// Canonicalize in the private iterator record before the first consumer.
// The length of an operation is bounded by the SAM encoding. Neither the
// reference span, nor query, qualities or auxiliary bytes are rewritten.
inline bool reduce(bam1_t* b,std::string_view ref,std::int64_t origin) {
    auto n=b->core.n_cigar;
    if(n<2 || b->core.l_qseq<=0) return false;
    auto* cigar=bam_get_cigar(b);
    auto* bases=bam_get_seq(b);
    std::int64_t r=b->core.pos-origin,q=0;
    Path path;
    size_t last=0;
    for(size_t j=0;j<n;) {
        const int type=bam_cigar_op(cigar[j]);
        if(type!=BAM_CINS && type!=BAM_CDEL) {
            size_t width=bam_cigar_oplen(cigar[j++]);
            if(bam_cigar_type(type)&1) q+=width;
            if(bam_cigar_type(type)&2) r+=width;
            continue;
        }
        size_t i=j,stop=i,skip=0,letters=0;
        for(;j<n;++j) {
            const int code=bam_cigar_op(cigar[j]);
            auto width=bam_cigar_oplen(cigar[j]);
            if(code==type) {stop=j;skip+=width;}
            else if(residue(code)) letters+=width;
            else break;
        }
        auto k=j;
        size_t middle=letters;
        while(k>stop+1) middle-=bam_cigar_oplen(cigar[--k]);
        if(stop>i && skip>=min_size) {
            const auto offset=type==BAM_CDEL?r:q;
            const auto length=middle+skip;
            const auto size=type==BAM_CDEL?ref.size():size_t(b->core.l_qseq);
            if(offset>=0 && size_t(offset)<=size && length<=size-offset) {
                std::string s(length,'N');
                for(size_t z=0;z<length;++z) {
                    char a=type==BAM_CDEL?std::toupper((unsigned char)ref[offset+z]):seq_nt16_str[bam_seqi(bases,offset+z)];
                    if(a=='A'||a=='C'||a=='G'||a=='T') s[z]=a;
                }
                Path block;
                if(compact(std::span(cigar+i,stop+1-i),s,block)) {
                    path.insert(path.end(),cigar+last,cigar+i);
                    path.insert(path.end(),block.begin(),block.end());
                    last=stop+1;
                }
            }
        }
        q+=letters+(type==BAM_CINS?skip:0);r+=letters+(type==BAM_CDEL?skip:0);
    }
    if(!last) return false;
    path.insert(path.end(),cigar+last,cigar+n);
    if(path.size()>n) throw std::logic_error("Equivalent alignment grew");
    size_t delta=(n-path.size())*sizeof(Op),head=size_t(bases-b->data);
    if(head>size_t(b->l_data)) throw std::runtime_error("Truncated alignment");
    std::memcpy(cigar,path.data(),path.size()*sizeof(Op));
    std::memmove(bases-delta,bases,b->l_data-head);
    b->l_data-=int(delta);b->core.n_cigar=path.size();
    return true;
}
} // namespace chiasm::junction::equivalent
