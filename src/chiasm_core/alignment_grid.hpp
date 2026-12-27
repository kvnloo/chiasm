#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
namespace chiasm::paths {
// The two conventions describe different operations already defined by
// the caller. The same frontier evaluates both, including their exact
// gap and predecessor priorities. No scores are rounded to fit a lane.
struct EditLaw {
    static constexpr int hit=1, miss=-4, a=6, u=1, b=a, v=u;
    static int gap(int n){return n?-a-u*n:0;}
};
struct ContigLaw {
    static constexpr int hit=1, miss=-19, a=39, u=3, b=81, v=1;
    static int gap(int n){return n?int(-std::min<std::int64_t>(a+std::int64_t(u)*n,b+std::int64_t(v)*n)):0;}
};
// U=H(i,j)-H(i-1,j), V=H(i,j)-H(i,j-1). Store the differences
// and the penalties of the next gap bases relative to H. Subtracting
// the common diagonal predecessor eliminates the absolute score.
// Adding a letter costs at most a+u and gains at most hit+a+u. The
// largest difference in a gap comparison is b+v+a+u+hit.
template<class Law>
class Grid {
    using I=std::int8_t;
    using Byte=std::uint8_t;
    static constexpr int a=Law::a,u=Law::u,b=Law::b,v=Law::v;
    static constexpr int hit=Law::hit,miss=Law::miss;
    static constexpr int first=a+u,second=b+v;
    static constexpr bool two=a!=b||u!=v;
    static_assert(hit==1 && first<=second && second+first+hit<=std::numeric_limits<I>::max());
    enum Field{U,V,P,R,Q,S};
    static constexpr int fields=two?6:4;
    using Row=std::array<I*,fields>;
    using Kernel=void(*)(const Row&,const Row&,const char*,const char*,int,int,bool,Byte*);
protected:
    int n,m;
    bool swap;
    std::string reversed;
    std::string_view other;
    static void boundary(const Row& r,int d,int n,int m){
        if(d>std::max(n,m))return;
        I t=I(Law::gap(d)-Law::gap(d-1));
        if(d<=n){r[U][0]=t;r[R][0]=-first;if constexpr(two)r[S][0]=-second;}
        if(d<=m){r[V][d]=t;r[P][d]=-first;if constexpr(two)r[Q][d]=-second;}
    }
    template<bool Trace>
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((always_inline))
#endif
    static inline void step(const Row& z,const Row& o,const char* x,const char* y,
                            int lo,int hi,bool sw,Byte* trace){
        #pragma omp simd
        for(int j=lo;j<=hi;++j){
            const I up=z[V][j],left=z[U][j-1];
            const I e=I(z[P][j]+up),g=I(z[R][j-1]+left);
            I f=e,h=g;
            if constexpr(two){f=I(z[Q][j]+up);h=I(z[S][j-1]+left);}
            const char l=x[j-lo],r=y[j-1];
            const I d=two&&(l=='N'||r=='N')?0:l==r?hit:miss;
            const I down=std::max(e,f),across=std::max(g,h);
            const I best=std::max(d,std::max(down,across));
            o[U][j]=I(best-up);o[V][j]=I(best-left);
            const I de=I(e-best),dg=I(g-best),df=I(f-best),dh=I(h-best);
            o[P][j]=I(std::max(I(-a),de)-u);o[R][j]=I(std::max(I(-a),dg)-u);
            if constexpr(two){o[Q][j]=I(std::max(I(-b),df)-v);o[S][j]=I(std::max(I(-b),dh)-v);}
            if constexpr(Trace){
                const int vertical=1+(two&&f==down),horizontal=3+(two&&h==across);
                const int state=d==best?0:(sw?down>across:down>=across)?vertical:horizontal;
                trace[j-lo]=Byte(state|((de>=-a+!two)<<3)|((two&&df>=-b)<<4)|
                                      ((dg>=-a+!two)<<5)|((two&&dh>=-b)<<6));
            }
        }
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    template<bool Trace> __attribute__((target("avx2")))
    static void lanes(const Row& z,const Row& o,const char* x,const char* y,
                      int lo,int hi,bool sw,Byte* rec){step<Trace>(z,o,x,y,lo,hi,sw,rec);}
    template<bool Trace> __attribute__((target("avx512bw")))
    static void packets(const Row& z,const Row& o,const char* x,const char* y,
                        int lo,int hi,bool sw,Byte* trace){
        using D=__m512i;
        constexpr int slab=sizeof(D);
        const D open=_mm512_set1_epi8(-a),open2=_mm512_set1_epi8(-b);
        const D cost=_mm512_set1_epi8(u),cost2=_mm512_set1_epi8(v);
        const D one=_mm512_set1_epi8(1),zero=_mm512_setzero_si512();
        for(int j=lo;j<=hi;j+=slab){
            int size=hi-j+1;
            __mmask64 take=size>=slab?~__mmask64(0):(__mmask64(1)<<size)-1;
            D up=_mm512_maskz_loadu_epi8(take,z[V]+j),left=_mm512_maskz_loadu_epi8(take,z[U]+j-1);
            D e=_mm512_add_epi8(up,_mm512_maskz_loadu_epi8(take,z[P]+j));
            D g=_mm512_add_epi8(left,_mm512_maskz_loadu_epi8(take,z[R]+j-1));
            D f=e,h=g;
            if constexpr(two){
                f=_mm512_add_epi8(up,_mm512_maskz_loadu_epi8(take,z[Q]+j));
                h=_mm512_add_epi8(left,_mm512_maskz_loadu_epi8(take,z[S]+j-1));
            }
            D l=_mm512_maskz_loadu_epi8(take,x+(j-lo)),r=_mm512_maskz_loadu_epi8(take,y+j-1);
            D d=_mm512_mask_blend_epi8(_mm512_cmpeq_epi8_mask(l,r),_mm512_set1_epi8(miss),one);
            if constexpr(two){
                const D unk=_mm512_set1_epi8('N');
                d=_mm512_mask_mov_epi8(d,_mm512_cmpeq_epi8_mask(l,unk)|_mm512_cmpeq_epi8_mask(r,unk),zero);
            }
            D down=_mm512_max_epi8(e,f),across=_mm512_max_epi8(g,h);
            D best=_mm512_max_epi8(d,_mm512_max_epi8(down,across));
            _mm512_mask_storeu_epi8(o[U]+j,take,_mm512_sub_epi8(best,up));
            _mm512_mask_storeu_epi8(o[V]+j,take,_mm512_sub_epi8(best,left));
            const D de=_mm512_sub_epi8(e,best),dg=_mm512_sub_epi8(g,best);
            const D df=_mm512_sub_epi8(f,best),dh=_mm512_sub_epi8(h,best);
            _mm512_mask_storeu_epi8(o[P]+j,take,_mm512_sub_epi8(_mm512_max_epi8(de,open),cost));
            _mm512_mask_storeu_epi8(o[R]+j,take,_mm512_sub_epi8(_mm512_max_epi8(dg,open),cost));
            if constexpr(two){
                _mm512_mask_storeu_epi8(o[Q]+j,take,_mm512_sub_epi8(_mm512_max_epi8(df,open2),cost2));
                _mm512_mask_storeu_epi8(o[S]+j,take,_mm512_sub_epi8(_mm512_max_epi8(dh,open2),cost2));
            }
            if constexpr(Trace){
                __mmask64 left_wins=sw?_mm512_cmpge_epi8_mask(across,down):_mm512_cmpgt_epi8_mask(across,down);
                D state=_mm512_mask_blend_epi8(left_wins,one,_mm512_set1_epi8(3));
                if constexpr(two){
                    auto far_piece=_mm512_cmpeq_epi8_mask(best,_mm512_mask_blend_epi8(left_wins,f,h));
                    state=_mm512_mask_add_epi8(state,far_piece,state,one);
                }
                state=_mm512_mask_mov_epi8(state,_mm512_cmpeq_epi8_mask(best,d),zero);
                D close=_mm512_set1_epi8(-a+!two);
                state=_mm512_mask_add_epi8(state,_mm512_cmpge_epi8_mask(de,close),state,_mm512_set1_epi8(8));
                state=_mm512_mask_add_epi8(state,_mm512_cmpge_epi8_mask(dg,close),state,_mm512_set1_epi8(32));
                if constexpr(two){
                    state=_mm512_mask_add_epi8(state,_mm512_cmpge_epi8_mask(df,open2),state,_mm512_set1_epi8(16));
                    state=_mm512_mask_add_epi8(state,_mm512_cmpge_epi8_mask(dh,open2),state,_mm512_set1_epi8(64));
                }
                _mm512_mask_storeu_epi8(trace+(j-lo),take,state);
            }
        }
    }
#endif
    template<bool Trace> static Kernel best(){
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("avx512bw"))return packets<Trace>;
        if(__builtin_cpu_supports("avx2"))return lanes<Trace>;
#endif
        return step<Trace>;
    }
public:
    Grid(std::string_view ref,std::string_view alt):
        n(int(std::max(ref.size(),alt.size()))),m(int(std::min(ref.size(),alt.size()))),
        swap(ref.size()<alt.size()),reversed(swap?alt:ref),other(swap?ref:alt){
        if(n<0||m<0||n>=std::numeric_limits<int>::max()/2)throw std::length_error("Alignment coordinates");
        std::reverse(reversed.begin(),reversed.end());
    }
    template<typename Report>
    std::int64_t walk(int margin,Report report)const{
        const auto pass=best<false>(),capture=best<true>();
        const int end=n+m;
        int i=n,j=m,state=0,last_gap=0;
        std::int64_t score=0;
        auto gap=[&](bool vertical){
            int sign=vertical?-1:1;
            if(vertical)--i;else --j;
            if constexpr(!two){score-=u+(last_gap!=sign?a:0);last_gap=sign;}
            if(swap)report(j,i,-sign);else report(i,j,sign);
        };
        if(!m){while(i)gap(true);return score;}
        margin=std::min(m,margin);
        // Store one frontier every h diagonals. The boundary and scratch
        // storage per slot are F*end/h and h bytes. A packed byte vector
        // gives the minimum useful trace dimension; a single short table
        // needs neither a checkpoint nor a second pass.
        constexpr int lanes=std::numeric_limits<std::uint64_t>::digits;
        const int h=std::min(end-1,std::max(lanes,int(std::ceil(std::sqrt(double(fields)*end)))));
        const size_t columns=size_t(m)+1;
        const size_t pitch=std::min<size_t>(columns,2+size_t(n-m)/2+margin);
        const int height=pitch*size_t(end-1)<=size_t(lanes*lanes)?end-1:h;
        const int last=(end-2)/height;
        const size_t stride=std::min<size_t>(pitch,height);
        const size_t plane=pitch*fields;
        std::vector<I> tape(2*columns*fields+plane*last);
        std::vector<Byte> trace(stride*height);
        Row here,there;
        for(int x=0;x<fields;++x){here[x]=tape.data()+columns*x;there[x]=here[x]+columns*fields;}
        auto left=[&](int d){return std::max({1,d-n,(d-(n-m)-margin+1)/2});};
        auto right=[&](int d){return std::min({m,d-1,int((std::int64_t(d)+margin)/2)});};
        auto checkpoint=[&](int piece,int d,bool save){
            I* edge=tape.data()+2*columns*fields+plane*piece;
            const int base=left(d)-1,len=right(d)-base+1;
            for(I* r:here){
                if(save)std::memcpy(edge,r+base,len);
                else std::memcpy(r+base,edge,len);
                edge+=pitch;
            }
        };
        boundary(here,1,n,m);
        auto sweep=[&](int d,int l,int r,Kernel advance,Byte* out){
            // An excluded predecessor at an outer strip boundary must
            // first pay for both gaps. Even the worst pair beats it.
            if(d-2*l==n-m+margin){
                here[U][l-1]=-first;here[R][l-1]=-first;
                if constexpr(two)here[S][l-1]=-second;
            }
            if(d-2*r==-margin){
                here[V][r]=-first;here[P][r]=-first;
                if constexpr(two)here[Q][r]=-second;
            }
            boundary(there,d,n,m);
            if(l<=r)advance(here,there,reversed.data()+(n-d+l),other.data(),l,r,swap,out);
            here.swap(there);
        };
        for(int piece=0;piece<last;++piece){
            const int start=2+piece*height;
            checkpoint(piece,start,true);
            for(int d=start;d<start+height;++d)sweep(d,left(d),right(d),pass,nullptr);
        }
        for(int piece=last;piece>=0&&i&&j;--piece){
            const int start=2+piece*height;
            if(piece!=last)checkpoint(piece,start,false);
            // The requested cell is now fixed. No prefix on ANY path to
            // (i,j) has a coordinate exceeding i or j. On diagonal d its
            // column is in [d-i,j]; both immediate predecessors (at d-1)
            // and the paired predecessor (d-2) obey the same inequality.
            const int stop_i=i,stop_j=j;
            auto first=[&](int d){return std::max(left(d),d-stop_i);};
            auto logrow=[&](int d){return trace.data()+stride*(d-start);};
            for(int d=start;d<=stop_i+stop_j;++d)
                sweep(d,first(d),std::min(stop_j,right(d)),capture,logrow(d));
            while(i&&j&&i+j>=start){
                int d=i+j;
                const Byte choice=logrow(d)[j-first(d)];
                if(!state||!(choice&(1<<(state+2))))state=choice&7;
                if(state)gap(state<=2);
                else{
                    --i;--j;
                    if constexpr(!two){
                        last_gap=0;
                        if(reversed[n-1-i]==other[j])score+=hit;
                        else{score+=miss;if(swap)report(j,i,0);else report(i,j,0);}
                    }
                }
            }
        }
        while(i)gap(true);
        while(j)gap(false);
        return score;
    }
};
} // namespace chiasm::paths
