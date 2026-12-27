#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
namespace chiasm::letters {
using Word=std::uint64_t;
constexpr unsigned bits=std::numeric_limits<Word>::digits;
// Count equal terminal octets. Unknown characters obey literal identity
// here. The two views may overlap and may have any alignment.
inline size_t shared(std::string_view a,std::string_view b,size_t used){
    const size_t n=std::min(a.size(),b.size());
    const char *x=a.data(),*y=b.data();
    while(used+sizeof(Word)<=n){
        Word u,v;const auto at=used+sizeof(Word);
        std::memcpy(&u,x+a.size()-at,sizeof(Word));
        std::memcpy(&v,y+b.size()-at,sizeof(Word));
        const Word diff=u^v;
        if(diff){
            if constexpr(std::endian::native==std::endian::little)return used+std::countl_zero(diff)/8;
            if constexpr(std::endian::native==std::endian::big)return used+std::countr_zero(diff)/8;
            break;
        }
        used=at;
    }
    while(used<n&&x[a.size()-used-1]==y[b.size()-used-1])++used;
    return used;
}
// A mask has a separate bit for every valid letter. A hole never
// becomes an A, even though its two value planes are zero.
struct Plane {
    Word low=0,high=0,known=0;
    static Plane direct(std::string_view s){
        Plane p;Word bit=1;
        for(char c:s){
            switch(c){
                case 'A':case 'a':p.known|=bit;break;
                case 'C':case 'c':p.known|=bit;p.low|=bit;break;
                case 'G':case 'g':p.known|=bit;p.high|=bit;break;
                case 'T':case 't':p.known|=bit;p.low|=bit;p.high|=bit;break;
            }
            bit<<=1;
        }
        return p;
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("avx2")))
    static Plane dense(std::string_view s){
        Plane p;size_t at=0;
        while(at+32<=s.size()){
            const auto row=_mm256_or_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(s.data()+at)),_mm256_set1_epi8(32));
            const auto a=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(row,_mm256_set1_epi8('a'))));
            const auto c=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(row,_mm256_set1_epi8('c'))));
            const auto g=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(row,_mm256_set1_epi8('g'))));
            const auto t=unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(row,_mm256_set1_epi8('t'))));
            p.low|=Word(c|t)<<at;p.high|=Word(g|t)<<at;p.known|=Word(a|c|g|t)<<at;at+=32;
        }
        if(at<s.size()){
            const auto tail=direct(s.substr(at));
            p.low|=tail.low<<at;p.high|=tail.high<<at;p.known|=tail.known<<at;
        }
        return p;
    }
#endif
    static Plane at(std::string_view s,size_t pos){
        if(pos>=s.size())return {};
        s=s.substr(pos,bits);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("avx2")&&s.size()>=32)return dense(s);
#endif
        return direct(s);
    }
};
// Store only a signed offset into the original text. A repeated key has
// a negative address. Every probe, collision or not, checks ALL octets;
// identity is never inferred from a hash or a machine-width prefix.
class Registers {
    std::string_view ref;
    size_t width;
    std::vector<int> positions;
    size_t slot(std::string_view k)const{
        const size_t mask=positions.size()-1;
        size_t p=std::hash<std::string_view>{}(k)&mask;
        for(;;p=(p+1)&mask){
            int x=positions[p];
            if(!x||k==ref.substr(size_t((x<0?-x:x)-1),width))return p;
        }
    }
public:
    Registers(std::string_view s,size_t k):ref(s),width(k){
        const size_t n=k>s.size()?0:s.size()-k+1;
        if(n>size_t(std::numeric_limits<int>::max()))throw std::length_error("Reference positions");
        positions.assign(std::bit_ceil(n*2+1),0);
        for(size_t i=0;i<n;++i){
            int& q=positions[slot(ref.substr(i,width))];
            if(!q)q=int(i+1);else if(q>0)q=-q;
        }
    }
    int operator()(std::string_view s)const{
        if(s.size()!=width)return -1;
        const int x=positions[slot(s)];return x<=0?-1:x-1;
    }
};
}
