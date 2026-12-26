#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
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
    // Minimum neighboring score in parallel. The carried horizontal
    // difference is the change of the cell immediately above this word.
    static int extend(Mask eq, int carry, Column& c, Choice* out) {
        const Mask v = eq | c.down;
        eq |= Mask(carry < 0);
        const Mask x = (((eq & c.up) + c.up) ^ c.up) | eq;
        const Mask left = c.down | ~(x | c.up);
        const Mask right = c.up & x;
        const Mask p = (left << 1) | Mask(carry > 0);
        const Mask q = (right << 1) | Mask(carry < 0);
        c.up = q | ~(v | p);
        c.down = p & v;
        if (out) *out = {c.up,left};
        return int(left >> (bits-1)) - int(right >> (bits-1));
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
        int id = base(b), carry = 1;
        for (int i=first; i<end; ++i)
            carry = extend(match[i][id],carry,row[i],out ? out+(i-first) : nullptr);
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
                    trace->push_back(match[(a-1)/bits][base(s[b-1])] & bit ? '=' : 'X');
                    --a; --b;
                }
            }
        }
        trace->append(a,'I'); std::reverse(trace->begin(),trace->end());
        return result;
    }
public:
    explicit Rows(std::string_view q) : n(length(q)), match((n+bits-1)/bits) {
        for (int i=0;i<n;++i) match[i/bits][base(q[i])] |= Mask(1) << (i%bits);
    }
    // The first radius is an allocation hint only. Double until the
    // returned cost certifies optimality; max(n,m) is always feasible.
    int align(std::string_view s, int hint, std::string* trace=nullptr) const {
        const int m=length(s), limit=std::max(n,m);
        if (trace) trace->clear();
        if (!m || !n) {
            if(trace)trace->append(limit,m?'D':'I');
            return limit;
        }
        const int stride=int(std::ceil(std::sqrt(double(m))));
        int k=std::clamp(hint,std::abs(n-m),limit);
        for (;;) {
            int d=scan(s,k,stride,trace);
            if (d<=k) return d;
            if (k==limit) throw std::logic_error("Invalid edit bound");
            k=std::min({limit,d,std::max(1,2*k)});
        }
    }
};
} // namespace chiasm::junction::edit
