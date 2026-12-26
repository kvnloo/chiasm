#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace chiasm::junction::edit {

// Unit-cost global alignment. Each bit is a first difference of the DP:
// row i minus row i-1 or column j minus column j-1, always in {-1,0,1}.
// A positive difference is an optimal predecessor in that direction.
class Rows {
    using Mask = std::uint64_t;
    static constexpr int bits = std::numeric_limits<Mask>::digits;
    struct Column {
        Mask up = ~Mask(0), down = 0;
        int change(Mask mask) const {
            return std::popcount(up & mask) - std::popcount(down & mask);
        }
    };
    struct Choice { Mask up, left; };
    struct Boundary {
        int first = 0, before = 0;
        std::vector<Column> cells;
    };
    struct Record { int first; size_t offset; };
    using Word = std::array<Mask, 5>;
    const int n;
    std::vector<Word> match;
    static int base(char b) {
        static constexpr auto code=[] {
            std::array<signed char,256> v{};v.fill(-1);
            v['A']=0;v['C']=1;v['G']=2;v['T']=3;v['N']=4;
            return v;
        }();
        const int x=code[static_cast<unsigned char>(b)];
        if(x<0)throw std::domain_error("Invalid sequence letter");
        return x;
    }
    static int length(std::string_view s) {
        if (s.size() > size_t(std::numeric_limits<int>::max()/2))
            throw std::length_error("Alignment index exceeds the integer range");
        return static_cast<int>(s.size());
    }
    // Horizontal differences are two bits. The incoming minus bit
    // is precisely the low carry of up + (eq & up); a positive bit
    // only shifts into a new vertical difference. Keep them separate
    // so one machine-word addition carries the dependency between words.
    struct Carry { Mask plus=1,minus=0; };
    static Carry extend(Mask eq, Carry carry, Column& c, Choice* out) {
        const Mask v=eq|c.down;
        const Mask sum=c.up+(eq&c.up)+carry.minus;
        const Mask left=c.down|~(sum|eq|c.up);
        const Mask right=c.up&(~sum|eq);
        const Mask p=(left<<1)|carry.plus;
        const Mask q=(right<<1)|carry.minus;
        c.up=q|~(v|p);
        c.down=p&v;
        if(out)*out={c.up,left};
        return {left>>(bits-1),right>>(bits-1)};
    }
    // Track 64 consecutive diagonals rather than a strip rounded to
    // machine words. On advancing a column the lowest diagonal falls
    // out and a new high difference comes in through a unit gap. The
    // outside values are feasible extensions, so no cost is lowered.
    // Every path costing < bits fits: with length gap delta the counts
    // of D and I cannot exceed (bits-1-delta)/2 and (bits-1+delta)/2.
    // Thus the recorded predecessor bits include ALL optimal ties.
    template<bool Trace>
    int narrow(std::string_view s,std::string* trace) const {
        const int m=length(s),delta=n-m,above=(bits-1-delta)/2;
        // At j=0 the vertical differences of |i| are -1 for i<=0,
        // +1 for i>0. Negative rows represent padding, never matches.
        const Mask neg=~Mask(0)>>(bits-1-above);
        Column current{~neg,neg};
        int before=above+1;
        std::unique_ptr<Choice[]> trail;
        if constexpr(Trace)trail.reset(new Choice[m]);
        for(int j=0;j<m;++j) {
            const int x=j+bits-above;
            const int word=x/bits,offset=x%bits,id=base(s[j]);
            Mask eq=match[word][id]>>offset;
            if(offset)eq|=match[word+1][id]<<(bits-offset);
            // The top boundary takes the previous column's first row
            // plus one gap. Its up bit always vanishes under that carry.
            before+=1-int(current.down&1);
            current.up=(current.up>>1)|(Mask(1)<<(bits-1));
            current.down>>=1;
            extend(eq,{},current,Trace?trail.get()+j:nullptr);
        }
        const int score=before+current.change(~Mask(0)>>(bits-1-(above+delta)));
        if constexpr(Trace) if(score<bits) {
            int a=n,b=m;
            while(a && b) {
                const auto& c=trail[b-1];
                const auto bit=Mask(1)<<(a-b+above);
                if(c.up&bit){trace->push_back('I');--a;}
                else if(c.left&bit){trace->push_back('D');--b;}
                else {
                    auto eq=match[1+(a-1)/bits][base(s[b-1])];
                    trace->push_back(eq&(Mask(1)<<((a-1)%bits))?'=':'X');
                    --a;--b;
                }
            }
            trace->append(a,'I');trace->append(b,'D');
            std::reverse(trace->begin(),trace->end());
        }
        return score;
    }
    struct Band { int above, below; };
    // A path with cost <= k cannot use more than (k-delta)/2
    // horizontal and (k+delta)/2 vertical steps, delta = n - m.
    // Uncomputed boundary values continue by actual unit moves, hence
    // upper bounds. Every admissible path lies entirely in the band.
    void step(int j, char b, Band band, Boundary& edge, std::vector<Column>& row,
              std::vector<Record>* records, std::vector<Choice>* history) const {
        int first = std::max(0, j-band.above-1)/bits;
        int end = (std::min(n, j+band.below)+bits-1)/bits;
        for (int i=edge.first; i<first; ++i) edge.before += row[i].change(~Mask(0));
        edge.first = first;
        ++edge.before;
        Choice* out = nullptr;
        if (history) {
            auto off = history->size(); records->push_back({first,off});
            history->resize(off+size_t(end-first)); out = history->data()+off;
        }
        const int id=base(b);
        Carry carry;
        for (int i=first; i<end; ++i)
            carry = extend(match[i+1][id],carry,row[i],out ? out+(i-first) : nullptr);
    }
    int scan(std::string_view s, int k, int stride, std::string* trace) const {
        const int m = length(s), d = n-m;
        const Band band{(k-d)/2,(k+d)/2};
        std::vector<Column> row(match.size());
        std::vector<Boundary> checkpoints;
        Boundary edge;
        std::vector<Record> records;
        std::vector<Choice> history;
        // In a narrow band a full traceback is linear in read length.
        // Keep it at one pass while each column fits in one cache line.
        const auto width=1+(k+bits-1)/bits;
        const bool direct=trace && width*sizeof(Choice)<=64;
        if(direct){stride=m;records.reserve(m);history.reserve(size_t(width)*m);}
        int written = 0;
        for (int j=0; j<m; ++j) {
            if (trace && !direct && j % stride == 0) {
                edge.cells.assign(row.begin()+edge.first,row.begin()+written);
                checkpoints.emplace_back(std::move(edge));
                edge.first=checkpoints.back().first; edge.before=checkpoints.back().before;
            }
            if(direct)step(j+1,s[j],band,edge,row,&records,&history);
            else step(j+1,s[j],band,edge,row,nullptr,nullptr);
            written = (std::min(n, j+1+band.below)+bits-1)/bits;
        }
        int result=edge.before;
        for (int i=edge.first; i<written; ++i) {
            int tail=std::min(bits,n-i*bits);
            result+=row[i].change(~Mask(0) >> (bits-tail));
        }
        if (!trace || result>k) return result;
        int a=n, b=m;
        for (int h=direct?1:int(checkpoints.size()); h-->0;) {
            const int first=h*stride, stop=std::min(m,first+stride);
            if(!direct){
            edge=std::move(checkpoints[h]);
            std::copy(edge.cells.begin(),edge.cells.end(),row.begin()+edge.first);
            const int start=edge.first+int(edge.cells.size());
            const int last=(std::min(n,stop+band.below)+bits-1)/bits;
            std::fill(row.begin()+start,row.begin()+last,Column{});
            history.clear(); records.clear();
            for (int j=first; j<stop; ++j)
                step(j+1,s[j],band,edge,row,&records,&history);
            }
            while (b>first) {
                if (a==0) { trace->push_back('D'); --b; continue; }
                const auto& r=records.at(b-first-1);
                int i=(a-1)/bits-r.first;
                if (i<0) throw std::logic_error("Edit path left its score band");
                const auto& p=history.at(r.offset+i);
                Mask bit=Mask(1)<<((a-1)%bits);
                if (p.up & bit) { trace->push_back('I'); --a; }
                else if (p.left & bit) { trace->push_back('D'); --b; }
                else {
                    trace->push_back(match[1+(a-1)/bits][base(s[b-1])] & bit ? '=' : 'X');
                    --a; --b;
                }
            }
        }
        trace->append(a,'I'); std::reverse(trace->begin(),trace->end());
        return result;
    }
public:
    explicit Rows(std::string_view q) : n(length(q)), match(2+(n+bits-1)/bits) {
        for (int i=0;i<n;++i) match[1+i/bits][base(q[i])] |= Mask(1) << (i%bits);
    }
    // The first radius is an allocation hint only. Double until the
    // returned cost certifies optimality; max(n,m) is always feasible.
    int align(std::string_view s, int hint, std::string* trace=nullptr,
              int stop=std::numeric_limits<int>::max()) const {
        const int m=length(s), limit=std::max(n,m);
        if (trace) trace->clear();
        const int radius=trace?limit:std::min(stop,limit);
        if(!trace && radius<=std::abs(n-m)) return radius;
        if (!m || !n) {
            if(trace)trace->append(limit,m?'D':'I');
            return limit;
        }
        const int stride=int(std::ceil(std::sqrt(double(m))));
        int k=std::clamp(hint,std::abs(n-m),radius);
        if(std::abs(n-m)<bits) {
            const int d=trace?narrow<true>(s,trace):narrow<false>(s,nullptr);
            if(d<bits || radius<bits)return std::min(d,radius);
            k=std::max(k,bits);
        }
        for (;;) {
            int d=scan(s,k,stride,trace);
            if (d<=k) return d;
            if (k==radius) {
                if(radius<limit) return radius; // true cost is above the requested threshold
                throw std::logic_error("Invalid edit bound");
            }
            k=std::min({radius,d,std::max(1,2*k)});
        }
    }
};
} // namespace chiasm::junction::edit
