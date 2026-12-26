#pragma once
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
struct Convention {
    static constexpr int hit=1, miss=-19;
    static constexpr int a=39, b=81, u=3, v=1;
    static constexpr int first=a+u, second=b+v;
    static int gap(int n) {
        return n ? -std::min<int64_t>(a+int64_t(u)*n,b+int64_t(v)*n) : 0;
    }
};

// Antidiagonal differences (Suzuki & Kasahara, BMC Bioinformatics 2018).
// H is the optimal prefix score. A lane holds vertical and horizontal
// differences U,V, plus four offsets from H to a gap in the *next* cell.
// Given the upper and left lanes, the diagonal predecessor cancels from
// all five scores. There is no absolute-score accumulator to overflow.
class Alignment : private Convention {
    using I = std::int8_t;
    using Byte = std::uint8_t;
    using Row = std::array<std::vector<I>,6>;
    // H grows by at most hit+first on extending a string by one letter:
    // remove its last gap letter, or replace the last pair by a singleton
    // gap. Conversely appending a gap costs first. Gap offsets are in
    // [-open-extension,-extension]. The smallest offset after subtracting
    // a difference is -second-first-hit; take max with -open BEFORE paying
    // extension. All differences and comparisons fit exactly in int8_t.
    static_assert(second+first+hit <= std::numeric_limits<I>::max());
    int n, m;
    bool transposed;
    std::string reversed;
    View other;

    static Row frontier(size_t size) {
        Row v;
        for(auto& row:v) row.resize(size);
        return v;
    }
    void boundary(Row& row,int d) const {
        if(d>std::max(n,m)) return;
        I delta=I(gap(d)-gap(d-1));
        if(d<=n) { row[0][0]=delta; row[4][0]=-first; row[5][0]=-second; }
        if(d<=m) { row[1][d]=delta; row[2][d]=-first; row[3][d]=-second; }
    }
    // Bits 0..2 name the winning predecessor: pair, two deletions, two
    // insertions. Bits 3..6 say whether a gap entering the next cell would
    // extend rather than open. Prefer pairs, then reference consumption,
    // and keep the older gap on ties (long piece first at crossover).
    template<bool Trace>
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((always_inline))
#endif
    static inline void advance(const Row& before,Row& after,const char* x,const char* y,
                               int lo,int hi,bool swap,Byte* trace) {
        const auto *u0=before[0].data(), *v0=before[1].data();
        const auto *p=before[2].data(), *q=before[3].data(), *r=before[4].data(), *s=before[5].data();
        auto *du=after[0].data(), *dv=after[1].data(), *dp=after[2].data(), *dq=after[3].data();
        auto *dr=after[4].data(), *ds=after[5].data();
        #pragma omp simd
        for(int j=lo;j<=hi;++j){
            const I up=v0[j], left=u0[j-1];
            const I e=I(p[j]+up), f=I(q[j]+up), g=I(r[j-1]+left), h=I(s[j-1]+left);
            const char l=x[j-lo], t=y[j-1];
            const I diag=l=='N'||t=='N'?0:l==t?hit:miss;
            const I del=std::max(e,f), ins=std::max(g,h);
            const I best=std::max(diag,std::max(del,ins));
            du[j]=I(best-up); dv[j]=I(best-left);
            const I ce=I(e-best), cf=I(f-best), cg=I(g-best), ch=I(h-best);
            dp[j]=I(std::max(I(-a),ce)-u); dq[j]=I(std::max(I(-b),cf)-v);
            dr[j]=I(std::max(I(-a),cg)-u); ds[j]=I(std::max(I(-b),ch)-v);
            if constexpr(Trace) {
                const Byte vert=1+(f==del), horiz=3+(h==ins);
                const Byte state=diag==best?0:(swap?del>ins:del>=ins)?vert:horiz;
                trace[j-lo]=state | ((ce>=-a)<<3) | ((cf>=-b)<<4) | ((cg>=-a)<<5) | ((ch>=-b)<<6);
            }
        }
    }
    using Kernel=void(*)(const Row&,Row&,const char*,const char*,int,int,bool,Byte*);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    template<bool Trace> __attribute__((target("avx2")))
    static void wide(const Row& x,Row& y,const char* r,const char* s,int lo,int hi,bool sw,Byte* tr) {
        advance<Trace>(x,y,r,s,lo,hi,sw,tr);
    }
#endif
    template<bool Trace> static Kernel kernel() {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("avx2")) return wide<Trace>;
#endif
        return advance<Trace>;
    }
public:
    Alignment(View ref,View copy):n(int(std::max(ref.size(),copy.size()))),m(int(std::min(ref.size(),copy.size()))),
            transposed(ref.size()<copy.size()), reversed(transposed?copy:ref), other(transposed?ref:copy) {
        std::reverse(reversed.begin(),reversed.end());
    }
    std::vector<Step> scan(int offset,int margin) const {
        std::vector<Step> out;
        if(!m){ if(n)out.push_back({offset,offset,transposed?n:-n});return out; }
        const auto pass=kernel<false>(), capture=kernel<true>();
        const int end=n+m;
        // A boundary costs six bytes per column; a trace costs one. Balance
        // saved boundaries against one strip of traceback at the minimum
        // of 6*(n+m)/stride+stride. A strip shorter than a cache line is
        // handled directly. Large square problems use O(n sqrt(n)) bytes.
        const int stride=std::min(end-1,std::max(64,int(std::ceil(std::sqrt(6.*end)))));
        const size_t columns=m+1;
        auto left=[&](int d){return std::max({1,d-n,(d-(n-m)-margin+1)/2});};
        auto right=[&](int d){return std::min({m,d-1,int((std::int64_t(d)+margin)/2)});};
        Row cur=frontier(columns), next=frontier(columns);
        boundary(cur,1);
        auto fill=[&](int d, Kernel step, Byte* tr) {
            // Difference i-j is fixed by the sum d and column j. At
            // the diagonal edges an excluded predecessor would first
            // open a gap from the diagonal and then a second one back.
            // This is strictly worse than even the lowest substitution;
            // its continuing gap is also dominated by reopening here.
            const int lo=left(d),hi=right(d);
            if(d-2*lo==n-m+margin) {
                cur[0][lo-1]=-first;cur[4][lo-1]=-first;cur[5][lo-1]=-second;
            }
            if(d-2*hi==-margin) {
                cur[1][hi]=-first;cur[2][hi]=-first;cur[3][hi]=-second;
            }
            boundary(next,d);
            step(cur,next,reversed.data()+(n-d+lo),other.data(),lo,hi,transposed,tr);
            cur.swap(next);
        };
        const int last=(end-2)/stride;
        // A difference frontier needs its predecessor column too. Save
        // only those columns which a later fill can actually read.
        const size_t pitch=std::min<size_t>(columns,2+(n-m)/2+margin);
        const size_t plane=pitch*cur.size();
        std::vector<I> checkpoints(last*plane);
        auto checkpoint=[&](int d,bool save) {
            const int start=left(d)-1,len=right(d)-start+1;
            auto* p=checkpoints.data()+size_t((d-2)/stride)*plane;
            for(auto& row:cur) {
                auto* q=row.data()+start;
                if(save)std::copy_n(q,len,p);else std::copy_n(p,len,q);
                p+=pitch;
            }
        };
        for(int d=2;d<2+last*stride;++d) {
            if((d-2)%stride==0) checkpoint(d,true);
            fill(d,pass,nullptr);
        }
        std::vector<Byte> records(pitch*stride);
        int i=n,j=m,state=0;
        auto gap_step=[&](bool vertical) {
            if(vertical)--i;else --j;
            auto x=i+offset,y=j+offset;
            int signed_length=vertical?-1:1;
            if(transposed){std::swap(x,y);signed_length=-signed_length;}
            if(!out.empty()) {
                auto& t=out.back();
                if((signed_length<0 && t.length<0 && t.i==x+1 && t.j==y) ||
                   (signed_length>0 && t.length>0 && t.j==y+1 && t.i==x)) {
                    t={x,y,t.length+signed_length}; return;
                }
            }
            out.push_back({x,y,signed_length});
        };
        for(int chunk=last;chunk>=0 && i && j;--chunk){
            const int first=2+chunk*stride;
            if(chunk!=last) checkpoint(first,false);
            for(int d=first; d<=i+j;++d)fill(d,capture,records.data()+(d-first)*pitch);
            while(i&&j&&i+j>=first) {
                const Byte choice=records[(i+j-first)*pitch+(j-left(i+j))];
                if(!state || !(choice & (1<<(state+2)))) state=choice&7;
                if(!state){--i;--j;}else gap_step(state<=2);
            }
        }
        while(i)gap_step(true);
        while(j)gap_step(false);
        std::reverse(out.begin(),out.end());
        return out;
    }
    // The net length imbalance is delta. A path with horizontal length
    // x has vertical length delta+x, at most m-x matches, and cannot
    // pay less than one gap opening in each direction. Its offset never
    // leaves [-x,delta+x]. Never exclude an offset that can even tie.
    std::vector<Step> trace(int offset) const {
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
                return {{offset+cut,offset+cut,transposed?delta:-delta}};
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
            if(transposed){std::swap(a,b);d=-d;}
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
