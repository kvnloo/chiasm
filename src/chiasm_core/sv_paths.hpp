#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <limits>
#include <numeric>
#include <map>
#include <memory>
#if defined(__SSE2__) && (defined(__GNUC__) || defined(__clang__))
#include <emmintrin.h>
#endif
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "channel.hpp"
#include "words.hpp"
#include "sv_exposure.hpp"
#include "sv_storage.hpp"
#include <span>
#include <atomic>

#include "stats.hpp"

namespace chiasm::junction {

// Coordinates are cuts between bases. The left-normalized edit replaces
// [start, start+removed) with inserted. 'right' is the largest equivalent
// start under rotation through a tandem repeat, not the end of the deletion.
struct Edit {
    int64_t start = 0;
    int64_t right = 0;
    int32_t removed = 0;
    std::string inserted;

    auto key() const { return std::tie(start, removed, inserted); }
    bool operator<(const Edit& b) const { return key() < b.key(); }
    bool operator==(const Edit& b) const { return key() == b.key(); }
};

inline int64_t halo(const ChannelModel& cm) {
    // Existing caller's reference envelope, also used by the chunk reader.
    return std::min<int64_t>(25000, std::max<int64_t>(2000, static_cast<int64_t>(cm.p99_rlen)));
}

inline int word_size(const ChannelModel& cm) {
    // First word length with less than one expected random match between the
    // queried read and the local library under independent equiprobable DNA.
    double pairs = std::max(1., cm.median_depth * (2 * halo(cm) + 1) * cm.mean_rlen);
    int k = 1;
    while (pairs >= 4.) { ++k; pairs *= 0.25; }
    return k;
}

inline double substitution(const ChannelModel& cm) {
    return 0.5 * (cm.e_sub_mean[0] + cm.e_sub_mean[1]);
}

inline void decode_letters(const std::uint8_t* q,std::span<char> bases) {
    // One byte holds two bases; non-ACGT codes always decode to N.
    static const auto decode=[] {
        std::array<std::array<char,2>,256> table{};
        for (size_t i=0;i<table.size();++i)
            table[i]={bam_base2acgtn(i>>4),bam_base2acgtn(i&15)};
        return table;
    }();
    for (size_t i=0;i<bases.size()/2;++i)
        std::memcpy(bases.data()+2*i,decode[q[i]].data(),2);
    if(bases.size()&1) bases.back()=decode[q[bases.size()/2]][0];

}
inline void decode_letters(const bam1_t* b,char* out){
    decode_letters(bam_get_seq(b),{out,size_t(b->core.l_qseq)});
}

// Keep literal paired nibbles, including noncanonical BAM characters.
// Expand only after template identity, conflicts and orientation are known.
inline const std::uint8_t* save_letters(const bam1_t* b,storage::Bytes& bytes){
    auto n=(size_t(b->core.l_qseq)+1)/2;
    auto* dest=bytes.append(n);std::memcpy(dest,bam_get_seq(b),n);return dest;
}

inline std::string bases_of(const bam1_t* b){
    std::string bases(b->core.l_qseq,'N');
    decode_letters(b,bases.data());
    return bases;
}

template<class Sequence> inline void reverse_complement(Sequence& s) {
    std::reverse(s.begin(), s.end());
    for (char& c : s) {
        int base = base2idx(c);
        if (base >= 0) c = idx2base(3 - base);
    }
}

inline std::string upper_reference(std::string_view s) {
    std::string x(s);
    for (char& b : x) b = idx2base(base2idx(b));
    return x;
}

inline void normalize(Edit& e, const std::string& ref, int64_t origin) {
    int64_t i = e.start - origin;
    const int64_t d = e.removed;
    int64_t n = static_cast<int64_t>(ref.size());
    if (i < 0 || i + d > n || (d > 0) == !e.inserted.empty())
        throw std::logic_error("Invalid junction edit");
    if (d) {
        while (i > 1 && ref[i - 1] != 'N' && ref[i - 1] == ref[i + d - 1]) --i;
        e.start = i + origin;
        while (i + d < n && ref[i] != 'N' && ref[i] == ref[i + d]) ++i;
    } else {
        auto& s = e.inserted;
        size_t shift = 0;
        while (i > 1 && ref[i - 1] != 'N' && ref[i - 1] == s[s.size() - 1 - shift % s.size()]) {
            ++shift; --i;
        }
        std::rotate(s.rbegin(), s.rbegin() + static_cast<ptrdiff_t>(shift % s.size()), s.rend());
        e.start = i + origin;
        size_t j = 0;
        while (i < n && ref[i] != 'N' && ref[i] == s[j % s.size()]) { ++j; ++i; }
    }
    e.right = i + origin;
}

// Project a closed walk onto one edit. Compare *all* internal split points,
// marginalizing over shifts that spell the same allele. The unknown inserted
// letters have the random-string likelihood, so only aligned letters score.
inline bool project(const std::string& ref, int64_t origin, int64_t begin, int64_t end,
                    const std::string& walk, double error, Edit& out) {
    const int64_t n = static_cast<int64_t>(walk.size());
    const int64_t delta = end - begin - n;
    const int64_t h = std::max<int64_t>(0, -delta);
    const int64_t aligned = n - h;
    if (std::abs(delta) < min_size || aligned < 2 || begin < origin ||
        end > origin + static_cast<int64_t>(ref.size()) ||
        std::abs(delta) > std::numeric_limits<int32_t>::max()) return false;
    const auto x = begin - origin, y = end - origin - aligned;
    const double match = std::log(4 * (1 - error)), miss = std::log(4 * error / 3);
    auto score = [&](int64_t q, int64_t t) {
        return (walk[q] == 'N' || ref[t] == 'N') ? 0. : (walk[q] == ref[t] ? match : miss);
    };
    std::vector<double> suffix(aligned);
    for (int64_t i = aligned - 1; i > 0; --i)
        suffix[i] = score(i + h, y + i) + (i + 1 < aligned ? suffix[i + 1] : 0.);
    double best = -INFINITY, mass = -INFINITY, prefix = 0.;
    int64_t group = 1, winner = 0;
    bool tied = false;
    for (int64_t j = 1; j < aligned; ++j) {
        prefix += score(j - 1, x + j - 1);
        mass = log_sum_exp(mass, prefix + suffix[j]);
        bool same = h ? (walk[j] == ref[x+j] && walk[j+h] == ref[x+j])
                      : (ref[x+j] == ref[y+j]);
        if (j + 1 < aligned && same) continue;
        if (mass > best) { best = mass; winner = group; tied = false; }
        else if (mass == best) tied = true;
        group = j + 1;
        mass = -INFINITY;
    }
    if (tied || !winner) return false;
    out = {begin + winner, begin + winner, static_cast<int32_t>(std::max<int64_t>(delta, 0)),
           walk.substr(static_cast<size_t>(winner), static_cast<size_t>(h))};
    if (out.inserted.find('N') != std::string::npos) return false;
    normalize(out, ref, origin);
    return out.start > origin && ref[out.start - 1 - origin] != 'N';
}

struct Read {
    int64_t begin, end;
    size_t molecule;
    storage::Letters bases;
    bool exact;
    bool unplaced=false;
    std::uint8_t quality=0;
    int leading=0,trailing=0;
};
struct Seed {
    int64_t cut;
    size_t read;
    int aligned, clip;
};

struct Library {
    std::vector<Read> reads;
    std::array<std::vector<Seed>, 2> seeds;
    storage::Directory directory;
    storage::Sequenced letters;
    storage::Array<storage::Directory::Key> live;
    std::vector<size_t> returns;

    std::set<Edit> edits;
    const int k;
    const int64_t pad;
    const double error;
    int64_t next = 0, last = -1;

    explicit Library(const ChannelModel& cm)
        : k(word_size(cm)),pad(halo(cm)),error(substitution(cm)) {}
    template<class Stream>
    void advance(const std::string& ref, int64_t origin, int64_t before,Stream& stream);
    template<class Stream>
    std::vector<Edit> finish(const std::string& ref, int64_t origin,Stream& stream) &&;

    template<class Stream>
    void observe(const bam1_t* b, const std::string& ref, int64_t origin,
                 int64_t lo, int64_t hi,Stream& stream,storage::Directory::Key* recorded=nullptr) {
        const auto& x = b->core;
        if (x.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP)) return;
        if (x.l_qseq <= k || x.pos < 0) return;
        auto a = x.pos, z = bam_endpos(b);
        const bool unplaced = x.flag & BAM_FUNMAP;
        if (unplaced && (x.flag & BAM_FMUNMAP)) return;
        if (!unplaced && x.n_cigar == 0) return;
        if (a < last) throw std::runtime_error("Assembly requires coordinate-sorted input");
        last = a;
        if (a >= next) {
            if (!reads.empty()) advance(ref,origin,a,stream);
            next = a + pad;
        }
        const auto key=directory.intern(bam_get_qname(b));
        if(recorded)*recorded=key;
        auto& slot=directory[key].active;
        if(slot==storage::Directory::absent){
            slot=std::uint32_t(live.size());
            live.push_back(key);
        }
        const size_t id=slot;
        size_t rid=reads.size();
        auto bases=letters.get(x.l_qseq);
        decode_letters(b,bases.data());
        Read r{a,z,id,std::move(bases),false,unplaced,x.qual};
        if (unplaced) {
            // A mate with no alignment has no strand information. Neither
            // orientation ever contributes an extra vote to the genotype.
            reads.push_back(r);
            reverse_complement(r.bases);
            reads.push_back(std::move(r));
            return;
        }
        const uint32_t* cigar = bam_get_cigar(b);
        // A gapless reference return may be written as one M or a mix
        // of M, = and X operations. Check the letters, not the block count.
        auto aligned=[](uint32_t word){
            auto op=bam_cigar_op(word);
            return op==BAM_CMATCH || op==BAM_CEQUAL || op==BAM_CDIFF;
        };
        if (x.qual && z - a == x.l_qseq && a >= origin &&
            std::all_of(cigar,cigar+x.n_cigar,aligned) &&
            z <= origin + static_cast<int64_t>(ref.size()) && ref.compare(a - origin, x.l_qseq, r.bases) == 0 &&
            std::string_view(r.bases).find('N') == std::string_view::npos) {
            r.exact = true;
            returns.push_back(rid);
        }
        for(int side:{0,1}) {
            int p=side?int(x.n_cigar)-1:0;
            if(bam_cigar_op(cigar[p])==BAM_CHARD_CLIP) p+=side?-1:1;
            if(p>=0 && uint32_t(p)<x.n_cigar && bam_cigar_op(cigar[p])==BAM_CSOFT_CLIP)
                (side?r.trailing:r.leading)=bam_cigar_oplen(cigar[p]);
        }
        stream.mark(b,r,rid,lo,hi,ref,origin);
        if (x.qual >= min_mapq) {
            for (int side : {0, 1}) {
                int64_t cut = side ? a : z;
                if (cut < lo || cut >= hi) continue;
                const int step = side ? 1 : -1;
                int p = side ? 0 : static_cast<int>(x.n_cigar) - 1;
                if (bam_cigar_op(cigar[p]) == BAM_CHARD_CLIP) p += step;
                auto inside = [&](int j) { return j >= 0 && static_cast<uint32_t>(j) < x.n_cigar; };
                if (!inside(p) || bam_cigar_op(cigar[p]) != BAM_CSOFT_CLIP) continue;
                int clip = bam_cigar_oplen(cigar[p]);
                if (clip < min_clip || clip >= x.l_qseq) continue;
                int64_t len = 0;
                for (p += step; inside(p); p += step) {
                    int op = bam_cigar_op(cigar[p]);
                    if (op != BAM_CMATCH && op != BAM_CEQUAL && op != BAM_CDIFF) break;
                    len += bam_cigar_oplen(cigar[p]);
                }
                if (len > 0 && clip + len <= x.l_qseq)
                    seeds[side].push_back({cut, rid, static_cast<int>(len), clip});
            }
        }
        reads.push_back(std::move(r));
    }
};

// Top context lengths for different physical templates. Sorting by length
// alone is sufficient: a tied template cannot change the third length.
struct Context {
    std::array<size_t, min_molecules> ids{};
    std::array<int, min_molecules> lengths{};
    int support() const { return lengths.back(); }
    void add(size_t id, int len) {
        if (len <= support()) return;
        int i = min_molecules - 1;
        for (int j = 0; j < min_molecules; ++j) {
            if (ids[j] != id || !lengths[j]) continue;
            if (len <= lengths[j]) return;
            i = j; break;
        }
        while (i > 0 && len > lengths[i - 1]) {
            lengths[i] = lengths[i - 1]; ids[i] = ids[i - 1]; --i;
        }
        lengths[i] = len; ids[i] = id;
    }
};

// A vertex is a suffix shared by at least three different molecules. Keep
// every occurrence at the greatest supported length, not just three reads.
// As long as three continue, no longer suffix can become supported: removing
// the newly appended base would contradict the previous maximum. Re-query
// the word index only when all branches lose this support. This makes long
// unambiguous reference stretches linear without giving up repeat context.
template<class Index>
class WalkIndex {
    static constexpr Index nil = std::numeric_limits<Index>::max();
    const std::vector<Read>& reads;
    const int k;
    const int64_t pad;
    // End is the cut after an anchor in the oriented spelling.
    struct Locus { Index read, end; };
    std::unordered_map<std::string_view,std::vector<Index>> returns;
    // The paired representation is exact even for a mix of very long
    // and very short reads whose indices do not fit together in one word.
    struct Bank {
        unsigned shift=0;
        Index mask=0;
        storage::Array<Index> compact;
        storage::Array<Locus> full;
        void init(size_t count,Index last,Index length){
            shift=std::bit_width(length);
            if(shift<std::numeric_limits<Index>::digits && last<=(nil>>shift)){
                mask=(Index{1}<<shift)-1;
                compact.resize(count);
            }else full.resize(count);
        }
        Locus operator[](Index i)const{
            if(compact.empty())return full[i];
            const Index x=compact[i];return {Index(x>>shift),Index(x&mask)};
        }
        void put(Index i,Locus x){
            if(compact.empty())full[i]=x;
            else compact[i]=Index((x.read<<shift)|x.end);
        }
        void exchange(Index i,Index j){
            if(compact.empty())std::swap(full[i],full[j]);
            else std::swap(compact[i],compact[j]);
        }
    } bank;
    using Contexts=std::array<Context,4>;
    storage::Array<Index> start;
    // Split a k-letter context and its next base into w+s letters.
    // The last possible endpoint of the w-letter anchor and the first
    // possible one are s-1 positions apart. Exactly one is on our grid,
    // also when the grid has been reflected in the other direction.
    unsigned width=0,stride=0;
    using Mask=std::uint64_t;
    static constexpr unsigned bits=std::numeric_limits<Mask>::digits;
    struct Plane { Mask base[4]{}; };
    storage::Array<Plane> planes;
    storage::Array<std::uint8_t> classes;
    std::vector<std::uint8_t> orientation;
    bool reflected=false;
    size_t bucket(std::string_view key)const{
        return std::hash<std::string_view>{}(key)&(start.size()-2);
    }
    void build(){
        size_t total=0;Index largest=0,last=0;
        for(auto i:members){
            size_t n=reads[i].bases.size();
            total+=n;largest=std::max(largest,Index(n));last=std::max(last,i);
        }
        width=(k+1)/2;stride=k+1-width;
        size_t count=1;
        while(total/stride/count>bits && int(std::bit_width(count))<=2*width)count*=2;
        start.assign(count+1,0);orientation.assign(count,0);
        auto visit=[&](auto emit){
            for(auto i:members){
                std::string_view s=reads[i].bases;
                for(size_t end=width;end<=s.size();end+=stride){
                    auto anchor=s.substr(end-width,width);
                    if(anchor.find('N')==std::string_view::npos)emit(bucket(anchor),i,Index(end));
                }
            }
        };
        visit([&](size_t key,Index,Index){++start[key];});
        for(size_t i=1;i<count;++i)start[i]+=start[i-1];
        start[count]=start[count-1];
        bank.init(start[count],last,largest);
        visit([&](size_t key,Index i,Index end){bank.put(--start[key],{i,end});});
        const size_t words=(size_t(start[count])+bits-1)/bits;
        if(words>planes.max_size()/stride)throw std::length_error("Assembly rank directory overflow");
        planes.resize(words*stride);
    }
    std::string_view prefix(Index i)const{
        auto h=bank[i];return {reads[h.read].bases.data(),h.end};
    }
    static unsigned code(std::string_view s,size_t d){
        return s.size()==d?0u:unsigned(2+base2idx(s[s.size()-1-d]));
    }
    // Order the left contexts, skipping unary paths and recursing only
    // into smaller siblings; the largest child uses the current frame.
    void arrange(Index a,Index b,size_t depth){
        while(b-a>1){
            auto p=prefix(a);
            size_t d=p.size();
            for(Index i=a+1;i<b && d>depth;++i)
                d=std::min(d,common(p,prefix(i),depth));
            std::array<Index,7> edge{};
            classes.resize(b-a);
            for(Index i=a;i<b;++i){
                auto c=code(prefix(i),d);
                classes[i-a]=std::uint8_t(c);++edge[c+1];
            }
            if(edge[1]==b-a)return;
            for(int i=1;i<=6;++i)edge[i]+=edge[i-1];
            auto next=edge;
            unsigned main=1;
            for(unsigned c=0;c<6;++c){
                if(c && edge[c+1]-edge[c]>edge[main+1]-edge[main])main=c;
                auto& j=next[c];
                while(j<edge[c+1]){
                    auto x=classes[j];
                    if(x==c){++j;continue;}
                    auto to=next[x]++;
                    std::swap(classes[j],classes[to]);bank.exchange(a+j,a+to);
                }
            }
            depth=d+1;
            for(unsigned c=1;c<6;++c)
                if(c!=main && edge[c+1]-edge[c]>1)arrange(a+edge[c],a+edge[c+1],depth);
            b=a+edge[main+1];a+=edge[main];
        }
    }
    static Mask below(unsigned n){return n==bits?~Mask{}:(Mask{1}<<n)-1;}
    // Bits are addressed by colexicographic rank. Ranges from adjacent
    // buckets can share a machine word, but never the same bits.
    size_t prepare(std::string_view key){
        size_t id;
        if(!reflected)id=bucket(key);
        else{
            std::string reverse(key.rbegin(),key.rend());
            id=bucket(reverse);
        }
        auto& tag=orientation[id];
        const std::uint8_t current=reflected?2:1;
        if(tag==current)return id;
        Index a=start[id],b=start[id+1];
        if((tag==2)!=reflected){
            for(Index j=a;j<b;++j){
                auto h=bank[j];
                h.end=Index(reads[h.read].bases.size()-h.end+width);
                bank.put(j,h);
            }
        }
        arrange(a,b,0);
        for(Index j=a;j<b;){
            unsigned offset=j%bits;
            auto head=planes.data()+size_t(j/bits)*stride;
            const auto n=unsigned(std::min<Index>(b-j,bits-offset));
            if(tag){
                const auto keep=~(below(n)<<offset);
                for(unsigned i=0;i<stride;++i)for(auto& mask:head[i].base)mask&=keep;
            }
            for(unsigned t=0;t<n;++t){
                const auto h=bank[j+t];
                const auto& s=reads[h.read].bases;
                const auto stop=std::min<size_t>(stride,s.size()-h.end);
                for(size_t i=0;i<stop;++i){
                    auto c=base2idx(s[h.end+i]);if(c<0)break;
                    head[i].base[c]|=Mask{1}<<(offset+t);
                }
            }
            j+=n;
        }
        tag=current;return id;
    }
    Index bound(Index a,Index b,std::string_view key,bool after)const{
        size_t low=0,high=0;
        while(a<b){
            Index mid=a+(b-a)/2;
            auto p=prefix(mid);
            auto d=common(p,key,std::min(low,high));
            if(d==key.size()?after:code(p,d)<code(key,d)){
                a=mid+1;low=d;
            }else{b=mid;high=d;}
        }
        return a;
    }
    // The fixed right context (not the proposed letter) is shared by
    // all four tests. Stop at a read end or an unknown base.
    Mask matching(const Plane* p,Mask valid,std::string_view tail)const{
        for(char c:tail){
            auto x=base2idx(c);if(x<0)return 0;
            valid&=(p++)->base[x];
            if(!valid)break;
        }
        return valid;
    }

    int64_t target(std::string_view walk, const Seed& seed, bool left) const {
        const auto found = returns.find(walk.substr(walk.size() - k));
        if (found == returns.end()) return -1;
        int64_t result = -1;
        for (auto i : found->second) {
            const auto& r = reads[i];
            if (r.begin < seed.cut - pad || r.end > seed.cut + pad ||
                r.molecule == reads[seed.read].molecule || !walk.ends_with(r.bases)) continue;
            const auto pos = left ? r.begin : r.end;
            if (result == -1) result = pos;
            else if (result != pos) return -1;
        }
        return result;
    }
    static size_t common(std::string_view walk, std::string_view prefix, size_t len) {
        return letters::shared(walk, prefix, len);
    }

    struct Frontier {
        using Mask=std::uint64_t;
        struct Word {Index first,lag;Mask live;};
        std::vector<Word> words;
        Index step=0;
        bool empty()const{return words.empty();}
        void clear(){words.clear();step=0;}
        void insert(Index j,Index lag){
            if(words.empty() || words.back().lag!=lag || j<words.back().first ||
               j-words.back().first>=std::numeric_limits<Mask>::digits)
                words.push_back({j,lag,1});
            else words.back().live|=Mask(1)<<(j-words.back().first);
        }
        template<class F> bool visit(const Bank& bank,F fn)const{
            for(auto w:words)while(w.live){
                auto h=bank[w.first+std::countr_zero(w.live)];
                h.end+=step+w.lag;
                if(!fn(h))return false;
                w.live&=w.live-1;
            }
            return true;
        }
        template<class F> void advance(const Bank& bank,Index count,F keep){
            size_t n=0;
            for(auto w:words){
                for(Mask bits=w.live;bits;bits&=bits-1){
                    auto h=bank[w.first+std::countr_zero(bits)];
                    h.end+=step+w.lag;
                    if(!keep(h))w.live&=~(bits&-bits);
                }
                if(w.live) words[n++]=w;
            }
            words.resize(n);step+=count;
        }
    };
    // To either side of the insertion rank, common suffix lengths
    // decrease monotonically. A tie can still change the outcome at the
    // current best length, but no strictly shorter word can do so.
    void search(Index a,Index b,bool descending,std::string_view context,
                std::string_view tail,int64_t lo,int64_t hi,Contexts& support,int& best){
        while(a<b){
            const Index from=descending?b-1:a;
            const Index first=(from/bits)*bits;
            const unsigned i=unsigned(std::max(first,a)-first);
            const unsigned j=unsigned(std::min<Index>(bits,b-first));
            auto ceiling=int(common(context,prefix(from),0)+tail.size());
            if(ceiling<best)break;
            const auto* p=planes.data()+size_t(first/bits)*stride;
            const Mask possible=matching(p,below(j)^below(i),tail);
            if(possible)for(int c=0;c<4;++c){
                if(support[c].support()>=ceiling)continue;
                for(Mask x=possible&p[tail.size()].base[c];x;){
                    const unsigned bit=descending?bits-1-std::countl_zero(x):std::countr_zero(x);
                    x^=Mask{1}<<bit;
                    const auto id=first+bit;
                    int d=id==from?ceiling:int(common(context,prefix(id),0)+tail.size());
                    if(d<best || d<=support[c].support())break;
                    auto row=bank[id].read;
                    if(eligible(row,lo,hi)){
                        add(support[c],row,d);
                        best=std::max(best,support[c].support());
                    }
                }
            }
            if(descending)b=first+i;
            else a=first+j;
        }
    }
    void look_up(std::string_view walk,int64_t lo,int64_t hi,Contexts& support){
        int best=k;
        for(unsigned r=0;r<stride;++r){
            auto context=walk.substr(0,walk.size()-r);
            auto tail=walk.substr(context.size());
            auto id=prepare(context.substr(context.size()-width));
            const auto a=start[id],b=start[id+1];
            const auto pivot=bound(a,b,context,false);
            search(a,pivot,true,context,tail,lo,hi,support,best);
            search(pivot,b,false,context,tail,lo,hi,support,best);
        }
    }

    // All occurrences at the same offset in identical strings spell
    // the same extension. Store the string once, but query eligibility
    // and distinct physical template IDs at the current seed coordinate.
    // If three IDs are present, any three suffice: at each length the
    // only predicate needed on their union is cardinality >= 3.
    // Return exactly the old overlap test. Record its first possible
    // change in increasing cut order, even on a negative observation.
    static constexpr int64_t forever=std::numeric_limits<int64_t>::max();
    int64_t until=forever;
    bool observe(const Read& r,int64_t lo,int64_t hi,int64_t& limit) const {
        if(r.end<=lo)return false;
        if(r.begin>=hi){
            limit=std::min(limit,r.begin-pad+1);return false;
        }
        if(r.end<=forever-pad)limit=std::min(limit,r.end+pad);
        return true;
    }
    struct Group {
        std::vector<Index> rows;
        std::array<size_t,min_molecules> witnesses;
        int n=0;
        int64_t after=forever;
        int64_t low=std::numeric_limits<int64_t>::min();
    };
    std::vector<Group> groups;
    std::vector<Index> group;
    std::vector<Index> members;
    bool eligible(Index row, int64_t low, int64_t high) {
        if(group[row]==nil)return observe(reads[row],low,high,until);
        auto& g=groups[group[row]];
        if(g.low!=low) {
            g.low=low;g.n=0;g.after=forever;
            for(auto i:g.rows) {
                const auto& r=reads[i];
                if(!observe(r,low,high,g.after))continue;
                auto end=g.witnesses.begin()+g.n;
                if(std::find(g.witnesses.begin(),end,r.molecule)!=end)continue;
                g.witnesses[g.n++]=r.molecule;
                if(g.n==min_molecules) break;
            }
        }
        until=std::min(until,g.after);
        return g.n;
    }
    void add(Context& c,Index row,int length) const {
        if(group[row]==nil)c.add(reads[row].molecule,length);
        else {
            const auto& g=groups[group[row]];
            for(int i=0;i<g.n;++i)c.add(g.witnesses[i],length);
        }
    }

    // At a supported length L the winner is uniquely determined by
    // the L-letter suffix alone. Every occurrence of that suffix with
    // the winning next letter is in the frontier: at a continuation,
    // deleting the last letter maps it to a previous winning occurrence.
    // So the least (read,begin) among them is canonical within this
    // seed, even if the suffix was reached from a different prefix. A
    // witness and L recover the literal string; this is an exact ID.
    using Witness=std::pair<Index,Index>;
    static void include(Witness& best,const Locus& h,int length) {
        best=std::min(best,Witness(h.read,Index(h.end-length)));
    }
    // Keep a range for each uninterrupted sequence of increasing lengths
    // at the same witness. A restart queries the ordered, disjoint ranges;
    // while growing we already know the next possible collision length.
    class History {
        using Key=std::pair<Witness,Index>;
        std::map<Key,Index> runs;
        decltype(runs.begin()) latest=runs.end();
        Index next=nil;
    public:
        bool seen(Witness w,Index n) {
            if(latest!=runs.end() && w==latest->first.first && n==latest->second+1) {
                if(n==next)return true;
                latest->second=n;
                return false;
            }
            Key key{w,n};
            auto it=runs.upper_bound(key);
            if(it!=runs.begin()) {
                auto last=std::prev(it);
                if(last->first.first==w && last->second>=n)return true;
            }
            next=it!=runs.end() && it->first.first==w ? it->first.second : nil;
            latest=runs.emplace_hint(it,key,n);
            return false;
        }
    };
    static int choose(const Contexts& support,int& length){
        int winner=-1;length=0;
        for(int c=0;c<4;++c){
            int candidate=support[c].support();
            if(candidate>length){winner=c;length=candidate;}
            else if(candidate==length)winner=-1;
        }
        return winner;
    }
    // A positive length with no winner denotes a tie. Zero support ends
    // this run but may permit a different, shorter suffix to restart.
    int advance(Frontier& frontier,int& length,Witness& witness) const {
        Contexts support;
        frontier.visit(bank,[&](Locus h){
            const int c=base2idx(reads[h.read].bases[h.end]);
            if(c>=0)add(support[c],h.read,length+1);
            return true;
        });
        const int winner=choose(support,length);
        if(winner<0)return -1;
        witness={nil,nil};
        frontier.advance(bank,1,[&](Locus h){
            const auto& s=reads[h.read].bases;
            if(base2idx(s[h.end])!=winner)return false;
            include(witness,h,length);
            return h.end+1<s.size();
        });
        return winner;
    }
    int restart(std::string_view walk,int64_t cut,Frontier& frontier,int& length,Witness& witness) {
        until=forever;
        Contexts support;
        const auto lo=cut-pad,hi=cut+pad;
        frontier.clear();
        look_up(walk,lo,hi,support);
        const int winner=choose(support,length);
        if(winner<0)return -1;
        witness={nil,nil};
        for(unsigned r=0;r<stride;++r){
            auto target=walk.substr(walk.size()-length,length-r);
            auto tail=walk.substr(walk.size()-r);
            auto id=prepare(target.substr(target.size()-width));
            auto a=bound(start[id],start[id+1],target,false);
            const auto b=bound(a,start[id+1],target,true);
            while(a<b){
                const Index first=(a/bits)*bits;
                const auto* p=planes.data()+size_t(first/bits)*stride;
                auto j=unsigned(std::min<Index>(bits,b-first));
                auto mask=matching(p,(below(j)^below(a%bits))&p[r].base[winner],tail);
                for(;mask;mask&=mask-1){
                    auto t=Index(first+std::countr_zero(mask));
                    auto h=bank[t];
                    if(!eligible(h.read,lo,hi))continue;
                    h.end+=r;
                    include(witness,h,length);
                    if(h.end+1<reads[h.read].bases.size())frontier.insert(t,r);
                }
                a=first+j;
            }
        }
        frontier.step=1;
        return winner;
    }
public:
    WalkIndex(const std::vector<Read>& r, const std::vector<size_t>& ids, size_t total, int k_, int64_t pad_)
        : reads(r), k(k_), pad(pad_), group(r.size(),nil) {
        std::unordered_map<std::string_view,Index> unique;
        (void)total;
        for(auto i:ids) {
            std::string_view s=reads[i].bases;
            if(reads[i].exact)returns[s.substr(s.size()-k)].push_back(static_cast<Index>(i));
            auto [p,fresh]=unique.try_emplace(s,static_cast<Index>(i));
            if(fresh) {
                members.push_back(p->second);
            } else {
                auto& g=group[p->second];
                if(g==nil) {
                    g=static_cast<Index>(groups.size());groups.emplace_back();
                    groups[g].rows.push_back(p->second);
                }
                groups[g].rows.push_back(static_cast<Index>(i));
            }
        }

        build();
    }

    void reflect(std::vector<Read>& storage,const std::vector<size_t>& ids) {
        rules.clear();
        returns.clear();
        for(auto i:ids) {
            auto& r=storage[i];
            std::reverse(r.bases.begin(),r.bases.end());
            if(r.exact) returns[std::string_view(r.bases).substr(r.bases.size()-k)].push_back(static_cast<Index>(i));
        }
        reflected=!reflected;
    }
    // All active witnesses agree through the returned prefix. If at
    // least three molecules survive the entire prefix, there can be no
    // competing branch at ANY length + 1 in it: deleting the last base
    // would have made that branch visible in the previous frontier.
    // A target or cycle is still tested after every letter.
    std::string_view unanimous(Frontier& frontier,int length,Witness& witness) const {
        std::string_view path;
        Context found;
        if(!frontier.visit(bank,[&](Locus h){
            auto s=std::string_view(reads[h.read].bases).substr(h.end);
            if(path.empty())path=s;
            if(s.front()!=path.front())return false;
            size_t n=std::min(s.size(),path.size()),i=0;
            if(s.data()!=path.data()){
                while(i+16<=n && !std::memcmp(s.data()+i,path.data()+i,16))i+=16;
                while(i<n&&s[i]==path[i])++i;
                n=i;
            }
            path=path.substr(0,n);
            if(!found.support())add(found,h.read,1);
            return true;
        }) || !found.support())return {};
        path=path.substr(0,path.find('N'));
        if(path.empty())return {};
        witness={nil,nil};
        frontier.advance(bank,Index(path.size()),[&](Locus h){
            include(witness,h,length+1);
            return h.end+path.size()<reads[h.read].bases.size();
        });
        return path;
    }
    // One restart and the complete interval of increasing context lengths
    // that follows it. The least occurrence of the supported suffix gives
    // its spelling, so no mutable rank or spelling buffer is retained.
    struct Run {Witness where;int last;};
    struct Program {
        std::vector<Run> runs;
        int64_t first=0,after=0;
        int length=0;
        bool exact=false,stop=true;
        void add(Witness w,int n){
            if(runs.empty() || w!=runs.back().where)runs.push_back({w,n});
            else runs.back().last=n;
        }
    };
    struct Colex {
        using is_transparent=void;
        bool operator()(std::string_view a,std::string_view b) const {
            size_t n=common(a,b,0);
            if(n==a.size())return n<b.size();
            return n<b.size() && a[a.size()-1-n]<b[b.size()-1-n];
        }
    };
    std::map<std::string,Program,Colex> rules;
    const Program& compile(std::string_view walk,int64_t cut) {
        // If no full match is required, the last L+1 letters establish
        // both support at L and absence of any longer support. With no
        // support at all, just k letters suffice. An unterminated key
        // rules out every strictly longer key in its suffix class, so
        // the predecessor in reversed lexical order is enough to test.
        auto it=rules.upper_bound(walk);
        while(it!=rules.begin()){
            auto p=std::prev(it);
            const auto& rule=p->second;
            if(cut>=rule.after){rules.erase(p);continue;}
            if(cut>=rule.first && (!rule.exact || walk.size()==p->first.size()) &&
               walk.ends_with(p->first))return rule;
            break;
        }
        Program rule;
        Frontier frontier;
        Witness w;
        int n=0;
        auto winner=restart(walk,cut,frontier,n,w);
        rule.first=cut;rule.after=until;rule.length=n;
        size_t count=n?size_t(n)+1:size_t(k);
        rule.exact=count>walk.size();
        const auto key=walk.substr(walk.size()-std::min(count,walk.size()));
        // At length L+1 every supporter had to be in the previous
        // winning frontier. Hence the extensions depend on the same
        // eligibility observations as the restart, not the walk prefix.
        while(winner>=0){
            rule.add(w,n);
            const auto extra=unanimous(frontier,n,w);
            if(!extra.empty()){
                n+=int(extra.size());
                rule.add(w,n);
            }
            winner=advance(frontier,n,w);
            rule.stop=n>0;
        }
        return rules.insert_or_assign(std::string(key),std::move(rule)).first->second;
    }
    void grow(const Seed& seed, bool left, const std::string& reference, int64_t origin,
              double error, std::set<Edit>& edits) {
        const auto& r = reads[seed.read];
        std::string walk = r.bases.substr(r.bases.size() - seed.clip - seed.aligned,
                                           seed.aligned + std::min(k, seed.clip));
        if (walk.size() < static_cast<size_t>(k) || walk.find('N', walk.size() - k) != std::string::npos) return;
        History history;
        const Program* rule=nullptr;
        size_t run=0;
        int len = 0;
        for (;;) {
            auto target = this->target(walk, seed, left);
            if (target >= 0) {
                int64_t a = left ? target : seed.cut - seed.aligned;
                int64_t b = left ? seed.cut + seed.aligned : target;
                if (left) std::reverse(walk.begin(), walk.end());
                Edit edit;
                if (project(reference, origin, a, b, walk, error, edit)) edits.insert(std::move(edit));
                return;
            }
            if(!rule || run==rule->runs.size()){
                if(rule && rule->stop)return;
                rule=&compile(walk,seed.cut);
                if(rule->runs.empty())return;
                len=rule->length;run=0;
            }
            const auto& step=rule->runs[run];
            if(history.seen(step.where,len))return;
            walk.push_back(reads[step.where.first].bases[step.where.second+len]);
            if(len==step.last)++run;
            ++len;
        }
    }
};

// A batch starts at cut u and ends before u + 2*pad. Every relevant
// read therefore starts strictly before u + 3*pad. Once we have reached
// that coordinate the batch is complete, even for a deletion whose second
// clipped end lies far ahead. Preserve the exact per-seed window in grow.
template<class Stream>
inline void Library::advance(const std::string& ref, int64_t origin, int64_t before,Stream& stream) {
    auto first_needed=stream.flush(reads,ref,origin,before);
    std::array<size_t,2> start{},end{};
    for(auto& v:seeds)std::sort(v.begin(),v.end(),[](auto a,auto b){return a.cut<b.cut;});
    for(;;) {
        auto first=std::numeric_limits<int64_t>::max();
        for(size_t s=0;s<2;++s) if(start[s]<seeds[s].size())first=std::min(first,seeds[s][start[s]].cut);
        if(first==std::numeric_limits<int64_t>::max() || first+3*pad>before)break;
        const int64_t lo=first-pad;
        int64_t hi=first+pad;
        for(size_t s=0;s<2;++s) {
            const auto& v=seeds[s];
            while(end[s]<v.size() && v[end[s]].cut-first<2*pad) {
                hi=std::max(hi,v[end[s]].cut+pad);
                ++end[s];
            }
        }
        // Both directions have precisely the same search text and
        // template identities. The index range is a superset: grow
        // still checks every occurrence at the seed's own coordinate.
        auto possible=[&](size_t i){return reads[i].begin>=lo && reads[i].end<=hi;};
        if(std::any_of(returns.begin(),returns.end(),possible)) {
            std::vector<size_t> ids;
            size_t total=0;
            for(size_t i=0;i<reads.size();++i) {
                auto& r=reads[i];
                if(r.begin>=hi || r.end<=lo)continue;
                ids.push_back(i);
                total+=r.bases.size();
            }
            auto grow=[&]<class Index>() {
                WalkIndex<Index> index(reads,ids,total,k,pad);
                for(size_t i=start[0];i<end[0];++i)index.grow(seeds[0][i],false,ref,origin,error,edits);
                if(start[1]<end[1]) {
                    index.reflect(reads,ids);
                    for(size_t i=start[1];i<end[1];++i)index.grow(seeds[1][i],true,ref,origin,error,edits);
                }
            };
            if(std::max(total,reads.size())<std::numeric_limits<uint32_t>::max())grow.template operator()<uint32_t>();
            else grow.template operator()<size_t>();
            if(start[1]<end[1])for(auto i:ids)std::reverse(reads[i].bases.begin(),reads[i].bases.end());
        }
        start=end;
    }
    for(size_t s=0;s<2;++s)seeds[s].erase(seeds[s].begin(),seeds[s].begin()+start[s]);
    if (before == std::numeric_limits<int64_t>::max()) return;
    // Only the earliest pending cut, or a new cut at/after 'before',
    // can set the left edge. Retain overlapping reads by *end*, not start.
    // In particular a lone long read never pins unrelated old reads.
    auto left = before;
    for (const auto& v:seeds) if (!v.empty()) left=std::min(left,v.front().cut);
    left=std::min(left-pad,first_needed);
    constexpr size_t absent = std::numeric_limits<size_t>::max();
    storage::Array<size_t> id(live.size(),absent);
    std::vector<size_t> at(reads.size(),absent);
    size_t n=0,m=0;
    returns.clear();
    for (size_t i=0;i<reads.size();++i) {
        auto& r=reads[i];
        if (r.end <= left) continue;
        if (id[r.molecule] == absent) id[r.molecule]=m++;
        r.molecule=id[r.molecule];
        if (r.exact) returns.push_back(n);
        if (n != i) reads[n]=std::move(r);
        at[i]=n++;
    }
    reads.resize(n);
    stream.remap(at);
    for (auto& v:seeds) for (auto& s:v) {
        s.read=at[s.read];
        if (s.read == absent) throw std::logic_error("Missing seed observation");
    }
    storage::Array<storage::Directory::Key> keep(m);
    for(size_t i=0;i<live.size();++i){
        auto& row=directory[live[i]];
        if(id[i]==absent)row.active=storage::Directory::absent;
        else {
            keep[id[i]]=live[i];
            row.active=std::uint32_t(id[i]);
        }
    }
    live.swap(keep);
}

template<class Stream>
inline std::vector<Edit> Library::finish(const std::string& ref,int64_t origin,Stream& stream) && {
    advance(ref,origin,std::numeric_limits<int64_t>::max(),stream);
    return {edits.begin(),edits.end()};
}

}  // namespace chiasm::junction
