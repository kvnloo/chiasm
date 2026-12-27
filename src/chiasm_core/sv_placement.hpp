#pragma once
#include "words.hpp"
#if defined(__x86_64__)
#include <immintrin.h>
#endif
#include "sv_paths.hpp"
#include <cstring>

namespace chiasm::junction {

// The two bit planes are byte-addressable. All starts with the same
// residue mod 8 share a single query shift. Scratch space and construction
// cost are per query, not per placement. Unknown read bases contribute no
// mismatches; unknown reference bases are excluded from opportunity counts.
class Probe {
    using Word=std::uint64_t;
    using Byte=unsigned char;
    static constexpr size_t bits=8*sizeof(Word);
    // Adjacent planes, so a vector load compares consecutive positions.
    // Even the last word uses the identical mask and zero padding.
    std::array<std::vector<Word>,8> phases;
    using Counter=int(*)(const Byte*,const Byte*,const Word*,size_t,int);
    Counter counter;
    static Word load(const Byte* p) {Word x;std::memcpy(&x,p,sizeof(x));return x;}
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((always_inline))
#endif
    static inline int tail(const Byte* a,const Byte* b,const Word* q,size_t n,int limit,size_t i,int d) {
        for(;i<n;++i) {
            auto x=load(a+i*sizeof(Word))^q[i],y=load(b+i*sizeof(Word))^q[n+i];
            d+=std::popcount((x|y)&q[n+n+i]);
            if(d>limit)return -1;
        }
        return d;
    }
    static int scan(const Byte* a,const Byte* b,const Word* q,size_t n,int limit) {
        return tail(a,b,q,n,limit,0,0);
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("popcnt")))
    static int hardware(const Byte* a,const Byte* b,const Word* q,size_t n,int limit) {
        return tail(a,b,q,n,limit,0,0);
    }
    __attribute__((target("avx2,popcnt")))
    static int wide(const Byte* a,const Byte* b,const Word* q,size_t n,int limit) {
        int d=0;
        size_t i=0;
        // Four vectors (two cache lines) sum to at most 32 per byte.
        // A partial mismatch sum can only increase on the rest of a read.
        constexpr size_t lanes=sizeof(__m256i)/sizeof(Word),step=lanes*lanes;
        if(limit>=int(lanes*bits)) {
            const auto pop=_mm256_setr_epi8(0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4,
                                            0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4);
            const auto half=_mm256_set1_epi8(15);
            for(;i+step<=n;i+=step) {
                auto total=_mm256_setzero_si256();
                for(size_t j=i;j<i+step;j+=lanes) {
                    auto x=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(a+j*sizeof(Word)));
                    auto y=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b+j*sizeof(Word)));
                    x=_mm256_xor_si256(x,_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q+j)));
                    y=_mm256_xor_si256(y,_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q+n+j)));
                    auto mask=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q+2*n+j));
                    auto z=_mm256_and_si256(_mm256_or_si256(x,y),mask);
                    auto left=_mm256_shuffle_epi8(pop,_mm256_and_si256(z,half));
                    auto right=_mm256_shuffle_epi8(pop,_mm256_and_si256(_mm256_srli_epi16(z,4),half));
                    total=_mm256_add_epi8(total,_mm256_add_epi8(left,right));
                }
                auto count=_mm256_sad_epu8(total,_mm256_setzero_si256());
                auto sum=_mm_add_epi64(_mm256_castsi256_si128(count),_mm256_extracti128_si256(count,1));
                d+=_mm_cvtsi128_si32(sum)+_mm_cvtsi128_si32(_mm_srli_si128(sum,8));
                if(d>limit)return -1;
            }
        }
        return tail(a,b,q,n,limit,i,d);
    }
#if defined(__AVX512VPOPCNTDQINTRIN_H_INCLUDED) || defined(__AVX512VPOPCNTDQINTRIN_H)
    __attribute__((target("avx512f,avx512vpopcntdq,popcnt")))
    static int wide512(const Byte* a,const Byte* b,const Word* q,size_t n,int limit) {
        int d=0;
        size_t i=0;
        constexpr size_t lanes=sizeof(__m512i)/sizeof(Word),step=2*lanes;
        if(limit>=int(lanes*bits)) {
            for(;i+step<=n;i+=step) {
                auto total=_mm512_setzero_si512();
                for(size_t j=i;j<i+step;j+=lanes) {
                    auto x=_mm512_xor_si512(_mm512_loadu_si512(a+j*sizeof(Word)),_mm512_loadu_si512(q+j));
                    auto y=_mm512_xor_si512(_mm512_loadu_si512(b+j*sizeof(Word)),_mm512_loadu_si512(q+n+j));
                    auto z=_mm512_and_si512(_mm512_or_si512(x,y),_mm512_loadu_si512(q+2*n+j));
                    total=_mm512_add_epi64(total,_mm512_popcnt_epi64(z));
                }
                d+=int(_mm512_reduce_add_epi64(total));
                if(d>limit)return -1;
            }
        }
        return tail(a,b,q,n,limit,i,d);
    }
#endif
#endif
    static Counter select() {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("popcnt")) {
#if defined(__AVX512VPOPCNTDQINTRIN_H_INCLUDED) || defined(__AVX512VPOPCNTDQINTRIN_H)
            if(__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512vpopcntdq"))return wide512;
#endif
            if(__builtin_cpu_supports("avx2"))return wide;
            return hardware;
        }
#endif
        return scan;
    }
public:
    size_t size;
    int64_t known=0;
    explicit Probe(std::string_view text):counter(select()),size(text.size()) {
        for(size_t shift=0;shift<phases.size();++shift) {
            const auto n=(size+shift+bits-1)/bits;
            auto& phase=phases[shift];
            phase.resize(n*3);
            if(!shift && std::endian::native==std::endian::little) {
                for(size_t i=0;i<n;++i){
                    const auto p=letters::Plane::at(text,i*bits);
                    phase[i]=p.low;phase[n+i]=p.high;phase[n+n+i]=p.known;known+=std::popcount(p.known);
                }
            } else if(shift && std::endian::native==std::endian::little) {
                const auto stride=phases[0].size()/3;
                for(size_t plane=0;plane<3;++plane) {
                    Word carry=0;
                    for(size_t j=0;j<n;++j) {
                        const auto v=j<stride ? phases[0][stride*plane+j] : 0;
                        phase[plane*n+j]=(v<<shift)|carry;
                        carry=v>>(bits-shift);
                    }
                }
            } else {
                auto* p=reinterpret_cast<Byte*>(phase.data());
                const size_t stride=n*sizeof(Word);
                for(size_t i=0;i<size;++i) {
                    int x=base2idx(text[i]);
                    if(x<0)continue;
                    known+=!shift;
                    const size_t pos=(i+shift)/8;
                    auto bit=static_cast<Byte>(1u<<((i+shift)%8));
                    p[2*stride+pos]|=bit;
                    if(x&1)p[pos]|=bit;
                    if(x&2)p[stride+pos]|=bit;
                }
            }
        }
    }
    int compare(const Byte* a,const Byte* b,size_t start,int limit) const {
        const auto& ph=phases[start%8];
        return counter(a+start/8,b+start/8,ph.data(),ph.size()/3,limit);
    }
    // Compare the first machine word of all eight aligned query phases
    // to one register load. A prefix mismatch count cannot decrease when
    // the full sequence is compared; the active distance limit only falls.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    template<class Visit>
    __attribute__((target("popcnt")))
    void screen(const Byte* a,const Byte* b,size_t starts,const int& limit,Visit& visit) const {
        auto load=[](const Byte* p){uint64_t v;std::memcpy(&v,p,sizeof(v));return v;};
        std::array<uint64_t,8> low,high,mask;
        for(size_t i=0;i<8;++i){
            const auto& x=phases[i];
            const auto n=x.size()/3;
            low[i]=x[0];high[i]=x[n];mask[i]=x[2*n];
        }
        for(size_t p=0;p<starts;p+=8){
            const auto x=load(a+p/8),y=load(b+p/8);
            unsigned bits=0;
            for(size_t i=0;i<8;++i) {
                const auto d=std::popcount(mask[i]&((low[i]^x)|(high[i]^y)));
                bits|=static_cast<unsigned>(d<=limit)<<i;
            }
            while (bits) {
                const auto i=p+std::countr_zero(bits);
                if (i>=starts) break;
                visit(i);
                bits&=bits-1;
            }
        }
    }
#endif
    template<class Visit>
    void reference(const Byte* a,const Byte* b,size_t starts,const int& limit,Visit& visit) const {
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (counter!=scan && size>=bits && limit < static_cast<int>(bits)) {screen(a,b,starts,limit,visit);return;}
#endif
        for(size_t i=0;i<starts;++i)visit(i);
    }
    static constexpr size_t padding = 64;
};

class Packed {
    friend class Spellings;
    friend class FlankRanks;
    friend class Registers;
    std::vector<unsigned char> low, high;
    std::vector<std::pair<size_t,size_t>> runs;
    size_t known = 0;
public:
    size_t size;
    explicit Packed(std::string_view text)
        : low((text.size()+7)/8 + Probe::padding), high(low.size()), size(text.size()) {
        size_t start=0;
        for(size_t i=0;i<size;i+=letters::bits){
            const auto p=letters::Plane::at(text,i);
            auto put=[&](auto& v,letters::Word x){
                if constexpr(std::endian::native==std::endian::little)std::memcpy(v.data()+i/8,&x,sizeof(x));
                else for(size_t j=0;j<sizeof(x);++j)v[i/8+j]=static_cast<unsigned char>(x>>(8*j));
            };
            put(low,p.low);put(high,p.high);known+=std::popcount(p.known);
            auto missing=~p.known;
            while(missing){
                const auto j=i+std::countr_zero(missing);
                if(j>=size)break;
                if(start<j)runs.emplace_back(start,j);
                start=j+1;missing&=missing-1;
            }
        }
        if(start<size)runs.emplace_back(start,size);
    }
    // The first and last queried base can lie in partial bytes. The
    // existing zero padding also covers the last two full prefix words.
    std::pair<std::uint64_t,std::uint64_t> planes(size_t start) const {
        auto take=[&](const auto& bits) {
            const auto* p=bits.data()+start/8;
            std::uint64_t word=0;
            if constexpr(std::endian::native==std::endian::little) std::memcpy(&word,p,sizeof(word));
            else for(size_t i=0;i<sizeof(word);++i) word|=std::uint64_t(p[i])<<(8*i);
            const auto shift=start%8;
            if(shift) word=(word>>shift)|(std::uint64_t(p[sizeof(word)])<<(64-shift));
            return word;
        };
        return {take(low),take(high)};
    }
    size_t starts(size_t n) const {
        size_t result = 0;
        for (auto [a,b] : runs) if (b-a >= n) result += b-a-n+1;
        return result;
    }
    int distance(const Probe& q, size_t start, int limit) const {
        if (known != size) {
            auto it = std::lower_bound(runs.begin(),runs.end(),start+q.size,
                                       [](auto ab, size_t pos){ return ab.second < pos; });
            if (it == runs.end() || start < it->first) return -1;
        }
        return q.compare(low.data(),high.data(),start,limit);
    }
};

// Prepack the first 16 letters at each reference register. The two bit
// planes are laid out by register, so simultaneous shifts are contiguous.
// Zero padding is used only in a lower bound, never to accept a sequence.
class Registers {
    static constexpr size_t pad=256;
    std::vector<uint16_t> a,b;
    static void fill(std::vector<uint16_t>& dst,const std::vector<unsigned char>& bits,size_t n) {
        dst.resize(n+2*pad+32);
        for (size_t j=0;j<n;++j) {
            uint32_t w;std::memcpy(&w,bits.data()+j/8,sizeof(w));
            dst[pad+j]=static_cast<uint16_t>(w>>(j%8));
        }
        for (size_t j=1;j<16;++j) dst[pad-j]=static_cast<uint16_t>(dst[pad]<<j);
    }
public:
    explicit Registers(const Packed& p) {
        fill(a,p.low,p.size);fill(b,p.high,p.size);
    }
    const uint16_t* low() const { return a.data()+pad; }
    const uint16_t* high() const { return b.data()+pad; }
};
// A group of B consecutive starts has a common lower bound on the
// amount of unchanged left and right flank covered by the read. Precompute
// distances for those flanks at every reference register. Byte ranks can
// represent any mismatch count up to 255. B is one SSE2 register in bytes.
class FlankRanks {
    using Byte=unsigned char;
    struct Block { unsigned lo=0, hi=0, known=0; };
    size_t stride=0, n=0, groups=0;
    std::vector<Byte> prefix,suffix;
    static constexpr size_t B=16;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    static __attribute__((target("avx2"))) inline __m256i mismatches(
            const uint16_t* a,const uint16_t* b,const Block& p) {
        auto x=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(a));
        auto y=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b));
        x=_mm256_xor_si256(x,_mm256_set1_epi16(static_cast<short>(p.lo)));
        y=_mm256_xor_si256(y,_mm256_set1_epi16(static_cast<short>(p.hi)));
        auto z=_mm256_and_si256(_mm256_or_si256(x,y),_mm256_set1_epi16(static_cast<short>(p.known)));
        const auto lut=_mm256_setr_epi8(0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4,
                                        0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4);
        auto mask=_mm256_set1_epi8(15);
        auto left=_mm256_shuffle_epi8(lut,_mm256_and_si256(z,mask));
        auto right=_mm256_shuffle_epi8(lut,_mm256_and_si256(_mm256_srli_epi16(z,4),mask));
        return _mm256_maddubs_epi16(_mm256_add_epi8(left,right),_mm256_set1_epi8(1));
    }
    __attribute__((target("avx2"))) void transpose(const Registers& r,size_t last,
                const std::array<Block,256/B>& mask) {
        constexpr size_t W=32;
        for (size_t end=0;end<=last;end+=W) {
            auto sum=_mm256_setzero_si256();
            const auto* a=r.low()+end;
            const auto* b=r.high()+end;
            for (size_t j=0;j<groups+(n%B!=0);++j) {
                a-=B;b-=B;
                auto x=mismatches(a,b,mask[j]);
                auto y=mismatches(a+B,b+B,mask[j]);
                auto z=_mm256_permute4x64_epi64(_mm256_packus_epi16(x,y),_MM_SHUFFLE(3,1,2,0));
                sum=_mm256_add_epi8(sum,z);
                if (j<groups)
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(suffix.data()+(j+1)*stride+end),sum);
            }
            for (size_t j=0;j<=groups;++j) {
                const auto* q=suffix.data()+j*stride+end;
                auto part=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(prefix.data()+j*stride+end),_mm256_sub_epi8(sum,part));
            }
        }
    }
#endif
    static unsigned read(const Byte* v,size_t start) {
        uint32_t word;
        std::memcpy(&word,v+start/8,sizeof(word));
        return word>>(start%8);
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("popcnt")))
#endif
    void build(std::string_view bases,const Packed& ref,const Registers& r) {
        n=bases.size();groups=n/B;
        stride=ref.size+n+2*B+1;
        prefix.resize(stride*(groups+1));suffix.resize(stride*(groups+1));
        std::array<Block,256/B> masks{};
        const auto remainder=n%B;
        for (size_t i=0;i<n;++i) {
            int b=base2idx(bases[i]);
            if (b<0) continue;
            auto& block=masks[(n-1-i)/B];
            unsigned bit=1u<<((B+i-remainder)%B);
            block.known|=bit;
            if (b&1) block.lo|=bit;
            if (b&2) block.hi|=bit;
        }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (__builtin_cpu_supports("avx2")) {transpose(r,n+ref.size,masks);return;}
#endif
        // Padding permits the same loop at both reference ends. No window
        // uses an overhang for a flank: the allele start itself fixes this.
        const size_t padding=(groups+1)*B/8;
        std::vector<Byte> lo(padding),hi(padding);
        lo.insert(lo.end(),ref.low.begin(),ref.low.end());
        hi.insert(hi.end(),ref.high.begin(),ref.high.end());
        for (size_t end=0;end<=n+ref.size;++end) {
            std::array<Byte,256/B> sums{};
            size_t pos=end+8*padding;
            unsigned total=0;
            for (size_t j=0;j<groups+(remainder!=0);++j) {
                pos-=B;
                auto a=masks[j];
                total+=std::popcount(a.known&((read(lo.data(),pos)^a.lo)|(read(hi.data(),pos)^a.hi)));
                if (j<groups) {
                    sums[j+1]=static_cast<Byte>(total);
                    suffix[(j+1)*stride+end]=sums[j+1];
                }
            }
            if (end>=n)
                for (size_t j=0;j<=groups;++j)
                    prefix[j*stride+end]=static_cast<Byte>(total-sums[j]);
        }
    }
    static unsigned admissible(const Byte* a,const Byte* b,int limit) {
#if defined(__x86_64__)
        auto x=_mm_loadu_si128(reinterpret_cast<const __m128i*>(a));
        auto y=_mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
        auto excess=_mm_subs_epu8(_mm_adds_epu8(x,y),_mm_set1_epi8(static_cast<char>(limit)));
        return static_cast<unsigned>(_mm_movemask_epi8(_mm_cmpeq_epi8(excess,_mm_setzero_si128())));
#else
        unsigned bits=0;
        for (size_t j=0;j<B;++j) if (a[j]+b[j]<=limit) bits|=1u<<j;
        return bits;
#endif
    }
public:
    FlankRanks(std::string_view bases,const Packed& ref,size_t work,const Registers& r) {
        if (std::endian::native!=std::endian::little || bases.size()>255 ||
            work<=(ref.size+bases.size())*(1+bases.size()/B)) return;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if (!__builtin_cpu_supports("popcnt")) return;
#endif
        build(bases,ref,r);
    }
    bool active() const { return n!=0; }
    template<class F>
    void visit(size_t at,size_t removed,size_t added,size_t first,size_t last,
               int limit,F& accept) const {
        for (size_t start=first;start<last;start+=B) {
            // Round both lengths inward: a prefix n-jB and suffix j'B.
            // They cannot overlap, and no inserted letter contributes.
            const size_t len=at>=start+B ? at-start-B+1 : 0;
            const size_t left=(n-len+B-1)/B;
            const size_t right=start+n>at+added ? (start+n-at-added)/B : 0;
            const auto* a=len && left<=groups ? prefix.data()+left*stride+start+n : suffix.data();
            const auto* b=right ? suffix.data()+right*stride+(start+n+removed-added) : suffix.data();
            unsigned bits=admissible(a,b,limit);
            while (bits) {
                size_t s=start+std::countr_zero(bits);
                if (s>=last) break;
                accept(s);
                bits&=bits-1;
            }
        }
    }
};

// A placement that survives the likelihood bound can have at most K
// mismatches. For a block of starts, partition a query tile into residue
// classes modulo a proposed repeat period. A base from class r can match
// only a base in target class r + start (mod period). Precompute the
// largest count available in EACH target class in ANY of the windows.
// The excess query counts are guaranteed mismatches, regardless of how
// (or even whether) the sequence repeats. Disjoint query tiles add bounds.
class PhaseCapacity {
    using Byte=unsigned char;
    static constexpr size_t B=256, S=128;
    static constexpr size_t K=32/4; // one vector of counts per tile
    using Bin=std::array<Byte,4*K>;
    int period=0;
    size_t base=0;
    std::vector<Bin> capacity;
    // Choose a candidate phase by autocorrelation in the vector width.
    static int lag(std::string_view s) {
        std::array<size_t,K+1> same{};
        for(size_t j=K;j<s.size();++j) for(size_t k=1;k<=K;++k) same[k]+=s[j]==s[j-k];
        return int(std::max_element(same.begin()+2,same.end())-same.begin());
    }
    static void move(Bin& hist,size_t phase,char x,int count) {
        auto b=base2idx(x);
        if(b>=0) hist[4*phase+b]+=count;
    }
#if defined(__x86_64__)
    static inline size_t excess(const Bin& query,const Bin& target) {
        auto half=[](const Byte* a,const Byte* b) {
            auto x=_mm_loadu_si128(reinterpret_cast<const __m128i*>(a));
            auto y=_mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
            return _mm_sad_epu8(_mm_subs_epu8(x,y),_mm_setzero_si128());
        };
        auto y=_mm_add_epi64(half(query.data(),target.data()),half(query.data()+16,target.data()+16));
        return _mm_cvtsi128_si32(y)+_mm_cvtsi128_si32(_mm_srli_si128(y,8));
    }
#else
    static size_t excess(const Bin& query,const Bin& target) {
        size_t x=0;for(size_t j=0;j<query.size();++j)x+=std::max(0,int(query[j])-target[j]);return x;
    }
#endif
public:
    PhaseCapacity(std::string_view text,size_t at,size_t n,size_t halo) {
        if(n<=halo || n<B) return;
        period=lag(text.substr(at,n));
        base=at>halo ? at-halo : 0;
        size_t last=std::min(text.size(),at+n+halo);
        // Include every partial last block of starts with an available
        // full query tile. For a partial group, build just valid windows.
        for(size_t i=base;i+B<=last;i+=S) {
            Bin current{};
            size_t r=0;
            for(size_t j=0;j<B;++j){move(current,r,text[i+j],1);if(++r==size_t(period))r=0;}
            Bin high=current;
            size_t q=0;
            for(size_t j=0;j<S-1 && i+B+j<last;++j){
                move(current,q,text[i+j],-1);
                int t=base2idx(text[i+B+j]);
                if(t>=0){auto k=4*r+t;high[k]=std::max(high[k],++current[k]);}
                if(++r==size_t(period))r=0;
                if(++q==size_t(period))q=0;
            }
            capacity.push_back(high);
        }
    }
    template<class Add>
    bool visit(std::string_view bases,size_t first,size_t last,int limit,Add& add) const {
        if(!period||bases.size()<B||first>=last||first<base)return false;
        size_t blocks=bases.size()/B;
        size_t maxidx=(last-1-base)/S+(blocks-1)*(B/S);
        if(maxidx>=capacity.size())return false;
        std::vector<Bin> pattern(blocks*period);
        for(size_t i=0;i<blocks;++i){
            auto& q=pattern[i];
            size_t r=0;
            for(size_t j=0;j<B;++j){move(q,r,bases[i*B+j],1);if(++r==size_t(period))r=0;}
            for(int t=1;t<period;++t)for(int r0=0;r0<period;++r0)
                std::copy_n(q.data()+4*r0,4,pattern[i+t*blocks].data()+4*((r0+t)%period));
        }
        for(size_t start=base+(first-base)/S*S;start<last;start+=S) {
            const auto* c=capacity.data()+(start-base)/S;
            unsigned allowed=0;
            for(int t=0;t<period;++t) {
                auto* q=pattern.data()+t*blocks;
                size_t n=0;
                for(size_t j=0;j<blocks;++j){
                    n+=excess(q[j],c[(B/S)*j]);
                    if(n>size_t(limit))break;
                }
                if(n<=size_t(limit))allowed|=1u<<t;
            }
            if(!allowed)continue;
            int phase=0;
            for(size_t s=start;s<last && s<start+S;++s){
                if(s>=first && (allowed&(1u<<phase)))add(s);
                if(++phase==period)phase=0;
            }
        }
        return true;
    }
};

struct Emission {
    double weight;
    double exposure;
};

class Spellings {
    struct Path {
        size_t at, removed, inserted;
        Packed bases;
        PhaseCapacity phase;
    };
    struct Match { size_t start; int distance; };
    struct Histogram {
        std::vector<int64_t> counts;
        int64_t total = 0;
        int least, largest = 0;
        explicit Histogram(size_t n) : counts(n + 1), least(static_cast<int>(n)) {}
        void add(int d, int sign) {
            counts[d] += sign;
            total += sign;
            least = std::min(least,d);
            largest = std::max(largest,d);
        }
        double log_mass(double log_error) const {
            if (!total) return -INFINITY;
            int best = least;
            while (!counts[best]) ++best;
            double mass = static_cast<double>(counts[best]);
            for (int d = best + 1; d <= largest; ++d)
                if (counts[d]) mass += counts[d] * std::exp(log_error * (d-best));
            return best * log_error + std::log(mass);
        }
    };
    Packed reference;
    Registers shifts;
    std::vector<Path> paths;
    size_t max_size;
    const double log_error, log_null;
public:
    size_t starts(size_t n) const { return reference.starts(n); }
    Spellings(const std::string& ref, int64_t origin, const std::vector<Edit>& edits, double error,
              size_t extra=0)
        : reference(ref), shifts(reference), max_size(ref.size()+extra), log_error(std::log(error / (3 * (1 - error)))),
          log_null(std::log(4 * (1 - error))) {
        for (const auto& e : edits) {
            const size_t p = static_cast<size_t>(e.start - origin);
            if (p > ref.size() || static_cast<size_t>(e.removed) > ref.size() - p)
                throw std::logic_error("Junction edit falls outside the local reference");
            std::string s = ref.substr(0,p) + e.inserted + ref.substr(p + e.removed);
            max_size = std::max(max_size,s.size());
            paths.push_back({p, static_cast<size_t>(e.removed), e.inserted.size(), Packed(s),
                             PhaseCapacity(s,p,e.inserted.size(),ref.size())});
        }
    }

    std::vector<Emission> emit(std::string_view bases, int mapq) const {
        const size_t n = bases.size();
        if (!n || !mapq || n > reference.size) return {};
        const size_t count = reference.starts(n);
        if (!count) return {};
        const Probe q(bases);
        if (!q.known) return {};
        const double wrong = std::pow(10., -0.1 * mapq);
        double background = std::log(count) - q.known * log_null;
        // Every nonempty mixture has a mapping-error floor w. Even if ALL
        // starts had d substitutions, their combined mass relative to the
        // normalizer is at most max_starts * exp(d*log_error - background).
        // End a search only below w times squared machine precision. This
        // bounds floating-point work, not the number of placements or paths.
        const double budget = std::log(wrong) + 2 * std::log(std::numeric_limits<double>::epsilon())
                              - std::log(max_size - n + 1);
        auto bound = [&]() {
            return static_cast<int>(std::min<double>(n, std::ceil((background + budget) / log_error)));
        };
        int limit = bound();
        std::vector<Match> hits;
        Histogram mass(n);
        const size_t starts = reference.size - n + 1;
        auto add_ref = [&](size_t i) {
            int d = reference.distance(q,i,limit);
            if (d < 0) return;
            hits.push_back({i,d});
            mass.add(d,1);
            if (d * log_error > background) { background = d * log_error; limit = bound(); }
        };
        q.reference(reference.low.data(),reference.high.data(),starts,limit,add_ref);
        std::vector<Emission> result;
        result.reserve(paths.size()+1);
        result.push_back({mass.log_mass(log_error), 1.});
        background = std::max(background,result.front().weight);
        limit = bound();

        // An overlapping window consists of a left flank, inserted letters
        // and a right flank. If the insertion is the longest part it is
        // checked directly. Otherwise one unchanged flank has length at
        // least ceil((n-max_insert)/2). Index necessary matches to both
        // ends of the query once; validate every survivor in full.
        size_t max_insert = 0, work = 0;
        for (const auto& p : paths) if (p.inserted <= n/3) {
            max_insert = std::max(max_insert, p.inserted);
            work += n - 1 + p.inserted;
        }
        const size_t flank = (n-max_insert+1)/2;
        FlankRanks grid(bases,reference,work,shifts);
        const bool index = !grid.active() && work > 2*(reference.size-flank+1) && flank > static_cast<size_t>(limit);
        std::vector<size_t> left, right;
        if (index) {
            Probe a(bases.substr(0,flank)), b(bases.substr(n-flank));
            for (size_t s = 0; s + flank <= reference.size; ++s) {
                if (reference.distance(a,s,limit) >= 0) left.push_back(s);
                if (reference.distance(b,s,limit) >= 0) right.push_back(s+flank);
            }
        }
        std::vector<int> changed;
        for (const auto& p : paths) {
            const auto opportunities = p.bases.starts(n);
            if (!opportunities) { result.push_back({-INFINITY,0.}); continue; }
            // The shared background cancels in integer histogram space:
            // remove changed reference windows and add the new ones only.
            const auto first = p.at >= n ? p.at - n + 1 : 0;
            auto from = std::lower_bound(hits.begin(),hits.end(),first,
                                         [](const auto& m, size_t x){ return m.start < x; });
            auto to = from;
            for (; to != hits.end() && to->start < p.at+p.removed; ++to) mass.add(to->distance,-1);
            const auto last = std::min(p.bases.size-n+1,p.at+p.inserted);
            changed.clear();
            auto add = [&](size_t s) {
                int d = p.bases.distance(q,s,limit);
                if (d >= 0) { changed.push_back(d); mass.add(d,1); }
            };
            if (grid.active()) {
                grid.visit(p.at,p.removed,p.inserted,first,last,limit,add);
            } else if (index && p.inserted <= max_insert) {
                const size_t split = p.at >= flank ? std::min(last,p.at-flank+1) : 0;
                for (auto i = std::lower_bound(left.begin(),left.end(),first);
                     i != left.end() && *i < split; ++i) add(*i);
                const auto delta = n + p.removed - p.inserted;
                for (auto i = std::lower_bound(right.begin(),right.end(),split+delta);
                     i != right.end() && *i < last+delta; ++i) add(*i-delta);
            } else {
                if(!p.phase.visit(bases,first,last,limit,add))
                    for (auto s = first; s < last; ++s) add(s);
            }
            // If neither the reference nor the new window contributed
            // a hit, this entire integer histogram is still the reference.
            double z = from==to && changed.empty() ? result.front().weight : mass.log_mass(log_error);
            result.push_back({z,static_cast<double>(opportunities)/count});
            for (int d : changed) mass.add(d,-1);
            for (; from != to; ++from) mass.add(from->distance,1);
            if (z > background) { background = z; limit = bound(); }
        }
        // Preserve the common sequence likelihood. The caller applies
        // each alignment's own error floor, including on identical mates.
        for (auto& x : result) x.weight = std::exp(x.weight-background);
        return result;
    }
};

}  // namespace chiasm::junction
