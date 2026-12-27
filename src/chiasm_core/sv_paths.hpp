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
#include "sv_exposure.hpp"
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

inline std::string bases_of(const bam1_t* b) {
    const auto* q = bam_get_seq(b);
    std::string bases(b->core.l_qseq, 'N');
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
    return bases;
}

inline void reverse_complement(std::string& s) {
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
    std::string bases;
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
    std::unordered_map<std::string, size_t> names;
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
                 int64_t lo, int64_t hi,Stream& stream) {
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
        size_t id = names.try_emplace(bam_get_qname(b), names.size()).first->second;
        size_t rid = reads.size();
        Read r{a, z, id, bases_of(b), false, unplaced, x.qual};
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
            r.bases.find('N') == std::string::npos) {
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
    struct Hit { Index read, end; int length; };
    static constexpr Index nil = std::numeric_limits<Index>::max();
    const std::vector<Read>& reads;
    const int k;
    const int64_t pad;
    // Sparse seed index. Every k-mer ending at p contains exactly one
    // subword whose end is a sample boundary at or before p, no farther
    // than period-1 bases back. Query every residue and check the entire
    // word before counting a template. Cache only verified hot occurrences.
    size_t width0=0, period=0;
    struct Locus { Index read, end; };
    std::unordered_map<std::string_view, std::vector<Index>> returns;

    // Divide the sample matrix into a square grid: only one open page
    // per bucket is written at a time. Each page carries a vector of
    // short tags to screen the positions without dereferencing the read.
    // Tags are not evidence. Every hit still needs the entire word and
    // the same continuation, molecule and interval checks as before.
    struct Buckets {
        using Tag=std::uint16_t;
        static constexpr unsigned block=16; // one 32-byte tag vector
        struct Chain { Index last=nil,fill=block; };
        struct alignas(32) Tags {
            Tag value[block]{};
            unsigned locate(Tag word) const {
#if defined(__SSE2__) && (defined(__GNUC__) || defined(__clang__))
                auto q=_mm_set1_epi16(std::bit_cast<std::int16_t>(word));
                auto a=_mm_load_si128(reinterpret_cast<const __m128i*>(value));
                auto b=_mm_load_si128(reinterpret_cast<const __m128i*>(value+8));
                return _mm_movemask_epi8(_mm_packs_epi16(_mm_cmpeq_epi16(a,q),_mm_cmpeq_epi16(b,q)));
#else
                unsigned r=0;
                for(unsigned i=0;i<block;++i)r|=unsigned(value[i]==word)<<i;
                return r;
#endif
            }
        };
        unsigned shift=0;
        Index mask=0;
        size_t count=0;
        std::vector<Chain> first;
        std::vector<Index> prev;
        std::vector<Tags> pages;
        std::unique_ptr<Index[]> compact;
        std::unique_ptr<Locus[]> full;
        size_t size() const {return count;}
        static std::uint64_t hash(std::string_view x) {
            using Word=std::uint64_t;
            if(x.size()<sizeof(Word) || x.size()>2*sizeof(Word))return std::hash<std::string_view>{}(x);
            Word a,b;
            std::memcpy(&a,x.data(),sizeof(a));
            std::memcpy(&b,x.data()+x.size()-sizeof(b),sizeof(b));
            constexpr Word golden=0x9e3779b97f4a7c15ULL;
            auto m=a*golden^std::rotl(b*golden,29);
            return m^(m>>32);
        }
        size_t slot(std::uint64_t h) const {return (h>>16)&(first.size()-1);}
        Locus at(size_t i) const {
            if(!compact)return full[i];
            const auto v=compact[i];
            return {Index(v>>shift),Index(v&mask)};
        }
        struct Iterator {
            const Buckets& table;
            Index page;
            Tag word;
            unsigned hits;
            explicit operator bool() const {return hits;}
            size_t operator*() const {return size_t(page)*block+std::bit_width(hits)-1;}
            void skip(){
                while(!hits && page!=nil) {
                    page=table.prev[page];
                    if(page!=nil)hits=table.pages[page].locate(word);
                }
            }
            void operator++() {hits^=std::bit_floor(hits);skip();}
        };
        Iterator find(std::string_view key) const {
            auto x=hash(key);
            auto [page,used]=first[slot(x)];
            unsigned hits=page==nil?0:pages[page].locate(Tag(x))&((1u<<used)-1);
            Iterator r{*this,page,Tag(x),hits};r.skip();return r;
        }
        void build(const std::vector<Read>& reads,const std::vector<Index>& members,
                   size_t width,size_t step,size_t bound) {
            first.resize(size_t(1)<<(std::bit_width(bound)/2));
            Index last=0,maximum=0;
            for(auto i:members) {
                auto n=reads[i].bases.size();
                if(n<width)continue;
                last=std::max(last,i);
                maximum=std::max(maximum,static_cast<Index>(n));
                count+=1+(n-width)/step;
            }
            shift=std::bit_width(maximum);
            const size_t capacity=count/block+first.size();
            if(capacity>std::numeric_limits<size_t>::max()/block)throw std::length_error("Oversized posting table");
            prev.reserve(capacity);pages.reserve(capacity);
            auto scan=[&](auto place) {
                for(auto i:members) {
                    std::string_view s=reads[i].bases;
                    for(size_t end=width;end<=s.size();end+=step) {
                        auto key=hash(s.substr(end-width,width));auto& x=first[slot(key)];
                        if(x.fill==block) {
                            prev.push_back(x.last);pages.emplace_back();x.last=static_cast<Index>(pages.size()-1);x.fill=0;
                        }
                        pages[x.last].value[x.fill]=Tag(key);
                        place(size_t(x.last)*block+x.fill++,i,static_cast<Index>(end));
                    }
                }
            };
            if(shift<std::numeric_limits<Index>::digits && last<=(nil>>shift)) {
                mask=(Index{1}<<shift)-1;
                compact.reset(new Index[capacity*block]);
                scan([&](size_t at,Index i,Index end){compact[at]=(i<<shift)|end;});
            } else {
                full.reset(new Locus[capacity*block]);
                scan([&](size_t at,Index i,Index end){full[at]={i,end};});
            }
        }
    };
    Buckets samples,blocks;
    bool reflected=false;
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
        const size_t bound = std::min(walk.size(), prefix.size());
        constexpr size_t block = 64;
        while (len + block <= bound &&
               !std::memcmp(walk.data() + walk.size() - len - block,
                            prefix.data() + prefix.size() - len - block, block)) len += block;
        while (len < bound && walk[walk.size()-len-1] == prefix[prefix.size()-len-1]) ++len;
        return len;
    }

    using Contexts = std::array<Context, 4>;
    // A hot word may occur at many loci. Search its reversed prefixes
    // by next letter. Each node is a Patricia interval, built only if
    // reached. Its aggregate depth is the longest suffix shared by all
    // occurrences in that interval, never an estimate of read support.
    struct Node {
        Index begin, end, depth;
        std::array<Index,5> child{};
    };
    struct Cache {
        std::vector<Locus> id;
        std::vector<Node> nodes;
        std::array<Index,4> edge{};
    };
    std::unordered_map<std::string_view,Cache> hot;
    std::array<std::vector<Hit>,4> pending;
    std::vector<Locus> staging;
    std::vector<std::uint16_t> branches;

    auto prefix(Locus h) const {
        return std::string_view(reads[h.read].bases.data(),h.end);
    }
    static size_t letter(char c) { return static_cast<size_t>(1+base2idx(c)); }
    // A periodic suffix can peel off just one occurrence per level.
    // Instead of repartitioning a huge interval for every letter, form
    // a whole path through the trie in two streaming passes. Classify
    // each hit by the first place it differs from a pivot and the next
    // symbol there (zero marks the beginning of a read). All longer
    // matches stay in the contiguous tail, exactly the pivot's child.
    void split_node(Cache& x, Index at, Index shared) {
        constexpr size_t line=64; // at most one line of pivot bytes
        constexpr size_t letters=6; // end, unknown, A, C, G, T
        const Index begin=x.nodes[at].begin,end=x.nodes[at].end;
        const auto pivot=prefix(x.id[begin]);
        Index d=static_cast<Index>(pivot.size());
        for(Index j=begin+1;j<end && d>shared;++j)
            d=std::min(d,static_cast<Index>(common(pivot,prefix(x.id[j]),shared)));
        // Include the pivot's own terminator if within this slice.
        const auto width=std::min<size_t>({line,pivot.size()-d+1,(end-begin)/letters});
        const size_t last=width*letters;
        std::array<Index,letters*line+1> offset;
        std::fill_n(offset.begin(),last+1,0);
        branches.resize(end-begin);
        const auto key=pivot.substr(pivot.size()-std::min(pivot.size(),width+d));
        for(Index j=begin;j<end;++j){
            auto s=prefix(x.id[j]);
            size_t len=common(key,s,d);
            size_t c=len==d+width?last:(len-d)*letters+(len==s.size()?0:1+letter(s[s.size()-len-1]));
            ++offset[c];branches[j-begin]=c;
        }
        Index pos=0;
        for(size_t i=0;i<=last;++i){
            auto n=offset[i];offset[i]=pos;pos+=n;
        }
        for(size_t r=0;r<width;++r){
            auto h=r*letters;
            if(offset[h]==offset[h+letters])continue;
            x.nodes[at].depth=Index(d+r);
            for(size_t c=1;c<letters;++c) {
                if(offset[h+c]==offset[h+c+1])continue;
                x.nodes[at].child[c-1]=static_cast<Index>(x.nodes.size());
                x.nodes.push_back({Index(begin+offset[h+c]),Index(begin+offset[h+c+1]),nil});
            }
            if(d+r==pivot.size()) break;
            auto next=static_cast<Index>(x.nodes.size());
            x.nodes[at].child[letter(pivot[pivot.size()-d-r-1])]=next;
            x.nodes.push_back({Index(begin+offset[h+letters]),end,nil});
            at=next;
        }
        staging.resize(end-begin);
        for(Index j=begin;j<end;++j)staging[offset[branches[j-begin]]++]=x.id[j];
        std::copy(staging.begin(),staging.end(),x.id.begin()+begin);
    }
    void look_up(Cache& x, std::string_view walk, int64_t lo, int64_t hi,
                 Contexts& support, std::vector<Hit>& frontier) {
        std::vector<std::pair<Index,Index>> parents;
        for (size_t c=0;c<4;++c) {
            auto u=x.edge[c];
            const size_t start=frontier.size();
            Index shared=k;
            parents.clear();
            while (u) {
                const auto a=x.nodes[u].begin, b=x.nodes[u].end;
                if (size_t(b-a)*sizeof(Index) <= sizeof(Node)) {
                    // Scanning the leaf moves less data than another node.
                    for (Index j=a;j<b;++j) {
                        const auto& h=x.id[j];
                        if (eligible(h.read,lo,hi)) {
                            const int d=static_cast<int>(common(walk,prefix(x.id[j]),shared));
                            add(support[c],h.read,d);
                            frontier.push_back({h.read,h.end,d});
                        }
                    }
                    break;
                }
                if (x.nodes[u].depth==nil) split_node(x,u,shared);
                const auto& node=x.nodes[u];
                const auto d=std::min(node.depth,static_cast<Index>(common(walk,prefix(x.id[a]),shared)));
                parents.emplace_back(u,d);
                if (d<node.depth || d==walk.size()) break;
                u=node.child[letter(walk[walk.size()-d-1])];
                shared=d+1;
            }
            // On return all other children match exactly to the parent's
            // depth. The first interval with sufficient distinct in-range
            // templates decides the order statistic. No depth cutoff.
            for (auto it=parents.rbegin();it!=parents.rend() && !support[c].support();++it) {
                frontier.resize(start);
                const auto& node=x.nodes[it->first];
                for (Index j=node.begin;j<node.end;++j) {
                    if (eligible(x.id[j].read,lo,hi)) {
                        add(support[c],x.id[j].read,it->second);
                        const auto& h=x.id[j];
                        frontier.push_back({h.read,h.end,static_cast<int>(it->second)});
                    }
                }
            }
        }
    }

    // All occurrences at the same offset in identical strings spell
    // the same extension. Store the string once, but query eligibility
    // and distinct physical template IDs at the current seed coordinate.
    // If three IDs are present, any three suffice: at each length the
    // only predicate needed on their union is cardinality >= 3.
    struct Group {
        std::vector<Index> rows;
        std::array<size_t,min_molecules> witnesses;
        int n=0;
        int64_t low=std::numeric_limits<int64_t>::min();
    };
    std::vector<Group> groups;
    std::vector<Index> group;
    std::vector<Index> members;
    bool eligible(Index row, int64_t low, int64_t high) {
        if(group[row]==nil)return reads[row].begin<high && reads[row].end>low;
        auto& g=groups[group[row]];
        if(g.low!=low) {
            g.low=low;g.n=0;
            for(auto i:g.rows) {
                const auto& r=reads[i];
                if(r.begin>=high || r.end<=low)continue;
                auto end=g.witnesses.begin()+g.n;
                if(std::find(g.witnesses.begin(),end,r.molecule)!=end)continue;
                g.witnesses[g.n++]=r.molecule;
                if(g.n==min_molecules) break;
            }
        }
        return g.n;
    }
    void add(Context& c,Index row,int length) const {
        if(group[row]==nil)c.add(reads[row].molecule,length);
        else {
            const auto& g=groups[group[row]];
            for(int i=0;i<g.n;++i)c.add(g.witnesses[i],length);
        }
    }

    // A long matching suffix contains a complete block ending at one
    // of the last stride positions in either string. Store blocks on
    // a regular grid in each read and query every offset in the walk.
    // This is a search index only; a miss never rules out a shorter
    // supported match, and hits undergo the same literal comparisons.
    size_t visits = 0, stride = 0, width = 0;
    void build_blocks(size_t previous) {
        // A geometric midpoint between unit stride and the longest
        // stride supported by this context balances space and coverage.
        stride = static_cast<size_t>(std::sqrt(previous / double(k+1)));
        width = k * stride;
        size_t entries = 0;
        for (auto i : members) entries += reads[i].bases.size() / stride;
        blocks.build(reads,members,width,stride,entries);
    }
    bool find_blocks(std::string_view walk, int64_t lo, int64_t hi, Contexts& support,
                     std::vector<Hit>& frontier, size_t previous) {
        // Switch indexing strategy once the accumulated bucket visits
        // cover the input. At short context the word table is cheaper.
        if (!stride && visits >= samples.size() && previous >= size_t(k+1)*k)
            build_blocks(previous);
        if (!stride || walk.size() < width + stride - 1) return false;
        const size_t needed = width + stride - 1;
        for (size_t tail = 0; tail < stride; ++tail) {
            auto word = walk.substr(walk.size()-tail-width,width);
            for(auto i=blocks.find(word);i;++i) {
                auto h=blocks.at(*i);
                const auto& r = reads[h.read];
                if (!eligible(h.read,lo,hi)) continue;
                const size_t p = h.end + tail;
                if (p < needed || p >= r.bases.size()) continue;
                int c = base2idx(r.bases[p]);
                if (c < 0 || p < static_cast<size_t>(support[c].support())) continue;
                auto text = std::string_view(r.bases).substr(0,p);
                if (!text.ends_with(walk.substr(walk.size()-needed))) continue;
                int n = static_cast<int>(common(walk,text,needed));
                if (n >= support[c].support()) {
                    add(support[c],h.read,n);
                    frontier.push_back({h.read,static_cast<Index>(p),n});
                }
            }
        }
        for (const auto& edge : support) if (edge.support()) return true;
        frontier.clear();
        support = {};
        return false;
    }

    // At a supported length L the winner is uniquely determined by
    // the L-letter suffix alone. Every occurrence of that suffix with
    // the winning next letter is in the frontier: at a continuation,
    // deleting the last letter maps it to a previous winning occurrence.
    // So the least (read,begin) among them is canonical within this
    // seed, even if the suffix was reached from a different prefix. A
    // witness and L recover the literal string; this is an exact ID.
    using Witness=std::pair<Index,Index>;
    static void include(Witness& best,const Hit& h,int length) {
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
    int next(std::string_view walk, int64_t cut, std::vector<Hit>& frontier, int& length, Witness& witness) {
        const auto previous = length;
        Contexts support;
        auto choose = [&]() {
            int best = -1;
            length = 0;
            for (int c = 0; c < 4; ++c) {
                int len = support[c].support();
                if (len > length) { best = c; length = len; }
                else if (len == length) best = -1;
            }
            return best;
        };
        int winner = -1;
        if (!frontier.empty()) {
            for (auto& hit : frontier) {
                const auto& r = reads[hit.read];
                hit.length = length + 1;
                const int code = base2idx(r.bases[hit.end]);
                if (code >= 0) add(support[code],hit.read,hit.length);
            }
            winner = choose();
        }
        if (frontier.empty() || !length) {
            support = {};
            const auto lo = cut - pad, hi = cut + pad;
            frontier.clear();
            if (!find_blocks(walk,lo,hi,support,frontier,previous)) {
                auto word = walk.substr(walk.size() - k);
                auto cached=hot.find(word);
                if (cached!=hot.end()) {
                    look_up(cached->second,walk,lo,hi,support,frontier);
                } else {
                    for (auto& v:pending) v.clear();
                    std::string_view stable;
                    size_t n=0;
                    char rev_stack[128];
                    std::string rev_heap;
                    std::string_view rev_view;
                    if(reflected) {
                        if(word.size() <= sizeof(rev_stack)) {
                            for(size_t ri=0; ri<word.size(); ++ri) rev_stack[ri] = word[word.size()-1-ri];
                            rev_view = std::string_view(rev_stack, word.size());
                        } else {
                            rev_heap.assign(word.rbegin(), word.rend());
                            rev_view = rev_heap;
                        }
                    }
                    for(size_t lag=0;lag<period;++lag) {
                        auto target=reflected ? rev_view.substr(lag,width0)
                                              : word.substr(period-1-lag,width0);
                        for(auto p=samples.find(target);p;++p) {
                            ++visits;
                            auto h=samples.at(*p);
                            const auto& r=reads[h.read];
                            const size_t end=reflected ? r.bases.size()-h.end+width0+lag : h.end+lag;
                            if(end<size_t(k) || end>=r.bases.size()) continue;
                            auto text=std::string_view(r.bases.data(),end);
                            if (!text.ends_with(word)) continue;
                            int c=base2idx(r.bases[end]);
                            if (c<0) continue;
                            if (!n++) stable=text.substr(end-k);
                            pending[c].push_back({h.read,static_cast<Index>(end),0});
                            if (int(end)<support[c].support() || !eligible(h.read,lo,hi)) continue;
                            int d=static_cast<int>(common(walk,text,k));
                            if (d>=support[c].support()) {
                                add(support[c],h.read,d);
                                frontier.push_back({h.read,static_cast<Index>(end),d});
                            }
                        }
                    }
                    if (n*sizeof(Index)>sizeof(Cache)) {
                        auto& x=hot[stable];
                        x.id.reserve(n);
                        x.nodes.push_back({}); // null child
                        for (size_t c=0;c<4;++c) {
                            auto& v=pending[c];
                            if (v.empty()) continue;
                            x.edge[c]=static_cast<Index>(x.nodes.size());
                            auto a=static_cast<Index>(x.id.size());
                            for (auto h:v) {
                                x.id.push_back({h.read,h.end});
                            }
                            x.nodes.push_back({a,static_cast<Index>(x.id.size()),nil});
                        }
                    }
                }
            }
            winner = choose();
        }
        if (winner < 0) return -1;
        size_t count = 0;
        witness={nil,nil};
        for (auto hit : frontier) {
            const auto& s = reads[hit.read].bases;
            if (hit.length >= length && base2idx(s[hit.end]) == winner) {
                include(witness,hit,length);
                if(hit.end+1==s.size())continue;
                ++hit.end;
                frontier[count++] = hit;
            }
        }
        frontier.resize(count);
        return winner;
    }
public:
    WalkIndex(const std::vector<Read>& r, const std::vector<size_t>& ids, size_t total, int k_, int64_t pad_)
        : reads(r), k(k_), pad(pad_), group(r.size(),nil) {
        std::unordered_map<std::string_view,Index> unique;
        unique.reserve(ids.size());
        total=0;
        for(auto i:ids) {
            std::string_view s=reads[i].bases;
            if(reads[i].exact)returns[s.substr(s.size()-k)].push_back(static_cast<Index>(i));
            auto [p,fresh]=unique.try_emplace(s,static_cast<Index>(i));
            if(fresh) {
                members.push_back(p->second);
                total+=s.size();
            } else {
                auto& g=group[p->second];
                if(g==nil) {
                    g=static_cast<Index>(groups.size());groups.emplace_back();
                    groups[g].rows.push_back(p->second);
                }
                groups[g].rows.push_back(static_cast<Index>(i));
            }
        }

        // A word long enough for <1 expected random occurrence in the
        // searchable text. The stride affects work, never eligibility.
        width0=std::min<size_t>(k,1+(std::bit_width(total)-1)/2);
        period=k-width0+1;
        const size_t count=total/period+members.size();
        samples.build(reads,members,width0,period,count);
    }

    // Use the very same sample grid in both orientations. In the
    // reversed string, a matching k-mer starts at size - end, and
    // contains a sample at offset lag from that start. Include a
    // possible sample ending at size: it has a preceding character
    // even though there is no following character on the forward side.
    void reflect(std::vector<Read>& storage,const std::vector<size_t>& ids) {
        hot.clear();returns.clear();
        blocks={};visits=stride=width=0;
        reflected=true;
        for(auto i:ids) {
            auto& r=storage[i];
            std::reverse(r.bases.begin(),r.bases.end());
            if(r.exact) returns[std::string_view(r.bases).substr(r.bases.size()-k)].push_back(static_cast<Index>(i));
        }
    }
    // All active witnesses agree through the returned prefix. If at
    // least three molecules survive the entire prefix, there can be no
    // competing branch at ANY length + 1 in it: deleting the last base
    // would have made that branch visible in the previous frontier.
    // A target or cycle is still tested after every letter.
    std::string_view unanimous(std::vector<Hit>& frontier,int length,Witness& witness) const {
        if(frontier.empty())return {};
        auto tail=[&](const Hit& x){return std::string_view(reads[x.read].bases).substr(x.end);};
        auto path=tail(frontier.front());
        Context found;
        for(const auto& h:frontier) {
            auto s=tail(h);
            if(s.front()!=path.front())return {};
            size_t n=std::min(s.size(),path.size()),i=0;
            if(s.data()!=path.data()) {
                while(i+16<=n && !std::memcmp(s.data()+i,path.data()+i,16))i+=16;
                while(i<n && s[i]==path[i])++i;
                n=i;
            }
            path=path.substr(0,n);
            if(!found.support())add(found,h.read,1);
        }
        if(!found.support())return {};
        path=path.substr(0,path.find('N'));
        if(path.empty())return {};
        size_t n=0;
        witness={nil,nil};
        for(auto h:frontier) {
            include(witness,h,length+1);
            h.end+=static_cast<Index>(path.size());
            if(h.end<reads[h.read].bases.size())frontier[n++]=h;
        }
        frontier.resize(n);
        return path;
    }
    void grow(const Seed& seed, bool left, const std::string& reference, int64_t origin,
              double error, std::set<Edit>& edits) {
        const auto& r = reads[seed.read];
        std::string walk = r.bases.substr(r.bases.size() - seed.clip - seed.aligned,
                                           seed.aligned + std::min(k, seed.clip));
        if (walk.size() < static_cast<size_t>(k) || walk.find('N', walk.size() - k) != std::string::npos) return;
        History history;
        Witness current,following;
        std::string_view follow;
        std::vector<Hit> frontier;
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
            int best;
            if(follow.empty()) {
                best=next(walk,seed.cut,frontier,len,current);
                if(best<0 || !len)return;
                follow=unanimous(frontier,len,following);
            } else {
                current=following;
                best=base2idx(follow.front());
                follow.remove_prefix(1);
                ++len;
            }
            if(history.seen(current,len))return;
            walk.push_back(idx2base(best));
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
    std::vector<size_t> id(names.size(),absent),at(reads.size(),absent);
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
    for (auto it=names.begin();it!=names.end();) {
        const auto j=id[it->second];
        if (j==absent) it=names.erase(it);
        else { it->second=j; ++it; }
    }
}

template<class Stream>
inline std::vector<Edit> Library::finish(const std::string& ref,int64_t origin,Stream& stream) && {
    advance(ref,origin,std::numeric_limits<int64_t>::max(),stream);
    return {edits.begin(),edits.end()};
}

}  // namespace chiasm::junction
