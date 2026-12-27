#pragma once
#include "alignment_grid.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace chiasm::junction::tract {
using View = std::string_view;
struct Step {
    int i, j, length;  // cuts in the reference and copy; positive for insertion
    bool operator==(const Step&) const = default;
};

// Spell an inferred haplotype against the reference as an assembly, not as
// another sequencing read. Use one published coordinate convention for all
// technologies: minimap2 asm5 substitution and two-piece affine gap scores
// (-A1 -B19 -O39,81 -E3,1). These scores decide *representation*, not
// support. Skip only paths proven unable to tie the best score.
using Convention=::chiasm::paths::ContigLaw;
class Alignment:private ::chiasm::paths::Grid<Convention> {
    using Parent=::chiasm::paths::Grid<Convention>;
public:
    Alignment(View ref,View alt):Parent(ref,alt){}
    std::vector<Step> scan(int offset,int margin) const {
        std::vector<Step> out;
        walk(margin,[&](int i,int j,int sign){
            const int x=i+offset,y=j+offset;
            if(!out.empty()){
                auto& t=out.back();
                if((sign<0 && t.length<0 && t.i==x+1 && t.j==y) ||
                   (sign>0 && t.length>0 && t.j==y+1 && t.i==x)){
                    t={x,y,t.length+sign};return;
                }
            }
            out.push_back({x,y,sign});
        });
        std::reverse(out.begin(),out.end());
        return out;
    }
    // The net length imbalance is delta. A path with horizontal length
    // x has vertical length delta+x, at most m-x matches, and cannot
    // pay less than one gap opening in each direction. Its offset never
    // leaves [-x,delta+x]. Never exclude an offset that can even tie.
    std::vector<Step> trace(int offset) const {
        constexpr auto hit=Convention::hit,miss=Convention::miss;
        auto gap=Convention::gap;
        if(!m)return scan(offset,0);
        const int delta=n-m;
        auto bound=[&](int x){return std::int64_t(m-x)*hit+gap(delta+x)+gap(x);};
        auto paired=[&](int i,int j) {
            const auto a=reversed[n-1-i],b=other[j];
            return a=='N'||b=='N'?0:a==b?hit:miss;
        };
        // Score every placement of a single gap with a sliding sum.
        // If all multi-gap paths are worse, tracing pairs first from
        // the right picks the earliest maximizing cut on a tie.
        std::int64_t tail=gap(delta);
        for(int j=0;j<m;++j) tail+=paired(j+delta,j);
        auto best=tail;
        int cut=0;
        if(delta)for(int j=0;j<m;++j) {
            tail+=paired(j,j)-paired(j+delta,j);
            if(tail>best) {best=tail;cut=j+1;}
        }
        if(best>bound(1)) {
            if(!delta)return {};
            // Gap cost is concave: splitting off one letter is the
            // cheapest possible way to use two or more gaps of one sign.
            if(delta==1 || best>std::int64_t(m)*hit+gap(1)+gap(delta-1))
                return {{offset+cut,offset+cut,swap?delta:-delta}};
            return scan(offset,0);
        }
        auto width=[&](std::int64_t score) {
            int lo=0,hi=m;
            while(lo<hi) {
                const int mid=lo+(hi-lo+1)/2;
                if(bound(mid)>=score)lo=mid;else hi=mid-1;
            }
            return lo;
        };
        // The first strip is one checkpoint wide. Its actual path
        // bounds the width of a second solve when a second is needed.
        const auto margin=width(best);
        const int strip=int(std::ceil(std::sqrt(6.*(n+m))));
        if(strip>=margin)return scan(offset,margin);
        auto path=scan(offset,strip);
        std::int64_t score=0;
        int ai=0,aj=0;
        auto match=[&](int stop) {
            while(ai<stop) {score+=paired(ai,aj);++ai;++aj;}
        };
        for(auto [a,b,d]:path) {
            if(swap){std::swap(a,b);d=-d;}
            match(a-offset);
            if(aj!=b-offset)throw std::logic_error("Invalid assembly alignment");
            score+=gap(std::abs(d));
            ai+=std::max(-d,0);aj+=std::max(d,0);
        }
        match(n);
        if(aj!=m)throw std::logic_error("Incomplete assembly alignment");
        if(bound(strip+1)<score)return path;
        return scan(offset,width(score));
    }
};

struct Core { int lo; View ref,copy; };
inline Core core(View r,View s) {
    if(r.size()>=size_t(std::numeric_limits<int>::max()/2) ||
       s.size()>=size_t(std::numeric_limits<int>::max()/2))
        throw std::length_error("Tract too long for alignment coordinates");
    // Matching equal known ends can only help: slide a leading gap past
    // the paired base or shorten two opposite gaps. Unknowns are neutral.
    size_t lo=0,hi=0,m=std::min(r.size(),s.size());
    while(lo<m && r[lo]==s[lo] && r[lo]!='N') ++lo;
    while(lo+hi<m && r[r.size()-hi-1]==s[s.size()-hi-1] && s[s.size()-hi-1]!='N') ++hi;
    return {int(lo),r.substr(lo,r.size()-lo-hi),s.substr(lo,s.size()-lo-hi)};
}
inline std::vector<Step> gaps(View r,View s) {
    auto [lo,x,y]=core(r,s);
    return Alignment(x,y).trace(lo);
}
} // namespace chiasm::junction::tract
