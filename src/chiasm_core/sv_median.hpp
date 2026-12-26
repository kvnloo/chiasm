#pragma once
#include "sv_edit.hpp"
#include <map>
#include <utility>

namespace chiasm::junction::edit {

// A nonnegative binary64 posterior sum has an integer expansion in units
// of the smallest subnormal. A physical molecule contributes at most one;
// three sums, each with at most size_t::max() molecules, fit in this buffer.
class Count {
    using Float=std::numeric_limits<double>;
    using Word=std::uint64_t;
    static constexpr int bits=std::numeric_limits<Word>::digits;
    static constexpr int scale=Float::digits-Float::min_exponent;
    static constexpr int width=scale+std::numeric_limits<size_t>::digits+2;
    std::array<Word,(width+bits-1)/bits> v{};
    void add(size_t i, Word x) {
        if (!x) return;
        while (i < v.size()) {
            const auto prev=v[i]; v[i]+=x;
            if (v[i]>=prev) return;
            ++i; x=1;
        }
        throw std::overflow_error("Invalid sum of posterior weights");
    }
public:
    void push(double x) {
        static_assert(sizeof(double)==sizeof(Word) && Float::is_iec559 && Float::digits==53);
        if (!(x>=0.) || !std::isfinite(x)) throw std::domain_error("Invalid posterior weight");
        if (!x) return;
        constexpr Word lead=Word(1)<<(Float::digits-1);
        auto value=std::bit_cast<Word>(x); size_t exponent=value>>(Float::digits-1);
        Word mantissa=value&(lead-1);
        if (exponent) { --exponent; mantissa|=lead; }
        size_t digit=exponent/bits; int shift=int(exponent%bits);
        add(digit,mantissa<<shift);
        if(shift) add(digit+1,mantissa>>(bits-shift));
    }
    void push(const Count& p) {
        for(size_t j=0;j<v.size();++j) add(j,p.v[j]);
    }
    bool operator<(const Count& other) const {
        for(size_t j=v.size(); j-->0; ) if(v[j]!=other.v[j]) return v[j]<other.v[j];
        return false;
    }
};

// Only differences vote explicitly. Missing insertion slots and exact
// matches support the current letter. Retain it on a tie: every accepted
// change then strictly decreases this fixed-alignment cost, an upper bound
// on the sum of optimal edit distances at the next round.
struct Ballot {
    std::map<char,Count> changed;
    // With seen mass P and total T, even an adversarial assignment of
    // every unseen vote cannot dislodge a strict majority. Otherwise
    // S+B+2(T-P) <= T certifies the prior, where S is the observed mass
    // of changes and B its largest bucket. Compare 2P with T+S+B without
    // subtracting nearly equal doubles. All three masses fit in Count.
    void require(const Count& total,Count& needed) const {
        if(changed.empty())return;
        Count bound=total;
        const Count* high=nullptr;
        for(const auto& [c,w]:changed) {
            bound.push(w);
            if(!high || *high<w)high=&w;
        }
        Count majority=*high;
        majority.push(*high);
        if(total<majority)return;
        bound.push(*high);
        if(needed<bound)needed=bound;
    }
    char choose(const Count& total, char prior) const {
        Count sum;
        const Count* best=nullptr;
        char winner=prior;
        for(const auto& [c,w]:changed) {
            sum.push(w);
            if (!best || !(w < *best)) { best=&w; winner=c; }
        }
        if (!best) return prior;
        sum.push(*best);
        return total<sum ? winner : prior;
    }
};
inline std::string reflect(std::string s) {
    std::reverse(s.begin(),s.end());
    for(auto& c:s) switch(c){
        case 'A':c='T';break;case 'T':c='A';break;
        case 'C':c='G';break;case 'G':c='C';break;
    }
    return s;
}
inline int radius(size_t a, size_t b, double e) {
    return int(std::max(a,b)-std::min(a,b)+std::ceil(e*(a+b)));
}
struct Polish {
    size_t steps=0, aligned=0;
    bool certificate=false;
    std::string sequence;
};
inline Polish median(const std::string& seed, const std::vector<std::string>& words,
                     const std::vector<double>& mass, double e) {
    if (words.empty() || words.size()!=mass.size()) throw std::logic_error("Invalid posterior table");
    Polish result; result.sequence=seed;
    const auto high=size_t(std::max_element(mass.begin(),mass.end())-mass.begin());
    Count total;
    for(double w:mass) total.push(w);
    if (!mass[high]) return result;
    auto flipped=reflect(seed);
    bool reverse=flipped<seed;
    if (flipped==seed) {
        std::vector<std::pair<std::string,double>> forward, backward;
        for(size_t j=0;j<words.size();++j) {
            forward.emplace_back(words[j],mass[j]);
            backward.emplace_back(reflect(words[j]),mass[j]);
        }
        std::sort(forward.begin(),forward.end()); std::sort(backward.begin(),backward.end());
        if (forward==backward) return result;
        reverse=backward<forward;
    }
    Count twice; twice.push(mass[high]); twice.push(mass[high]);
    // By the triangle inequality a strict majority fixes the unique
    // minimizer of the weighted sum of distances, without any alignments.
    if (total<twice) { result.certificate=true; result.sequence=words[high]; return result; }
    std::vector<std::string> other;
    if(reverse) for(const auto& s:words) other.push_back(reflect(s));
    const auto& seq=reverse ? other : words;
    std::string current=reverse ? flipped : seed;
    std::string path;
    for (;;) {
        using Slots=std::vector<Ballot>;
        std::vector<Ballot> change(current.size());
        std::vector<Slots> added(current.size()+1);
        // Expensive, weakly assigned molecules need not be aligned if
        // every possible placement leads to the same consensus. The
        // estimated words per edit band only order the exact proofs.
        std::vector<size_t> order;
        std::vector<double> priority(seq.size());
        Count seen,needed=total;
        for(size_t h=0;h<seq.size();++h) {
            if(!mass[h])continue;
            if(seq[h]==current){seen.push(mass[h]);seen.push(mass[h]);continue;}
            const int band=radius(seq[h].size(),current.size(),e);
            priority[h]=mass[h]/(1+band/std::numeric_limits<std::uint64_t>::digits);
            order.push_back(h);
        }
        std::sort(order.begin(),order.end(),[&](size_t a,size_t b){return priority[a]>priority[b];});
        for(size_t h:order) {
            if(!(seen<needed)) {
                // An as-yet unseen insertion slot has S=B=0.
                needed=total;
                for(const auto& v:change)v.require(total,needed);
                for(const auto& slots:added)for(const auto& v:slots)v.require(total,needed);
                if(!(seen<needed))break;
            }
            const auto& s=seq[h]; double w=mass[h];seen.push(w);seen.push(w);
            // Removing an equal prefix preserves every suffix DP score.
            // At its boundary the remaining cost equals the length gap;
            // traceback prefers all mandatory gaps before a diagonal.
            size_t i=0;
            while(i<s.size() && i<current.size() && s[i]==current[i]) ++i;
            std::string_view q=std::string_view(s).substr(i), ref=std::string_view(current).substr(i);
            Rows(q).align(ref,radius(q.size(),ref.size(),e),&path); ++result.aligned;
            size_t j=i,t=0;
            for(char c:path) {
                if(c=='I') {
                    auto& a=added[j]; if(t==a.size()) a.emplace_back();
                    a[t++].changed[s[i++]].push(w);
                } else {
                    t=0;
                    if(c!='=') change[j].changed[c=='D'?'\0':s[i]].push(w);
                    i+=c!='D'; ++j;
                }
            }
            if (i!=s.size() || j!=current.size()) throw std::logic_error("Incomplete edit path");
        }
        std::string next;
        for (size_t j=0;j<=current.size();++j) {
            for (const auto& slot:added[j]) if (char c=slot.choose(total,0)) next.push_back(c);
            if (j<current.size()) if(char c=change[j].choose(total,current[j])) next.push_back(c);
        }
        if (next==current) break;
        current=std::move(next); ++result.steps;
    }
    result.sequence=reverse ? reflect(std::move(current)) : std::move(current);
    return result;
}
} // namespace chiasm::junction::edit
