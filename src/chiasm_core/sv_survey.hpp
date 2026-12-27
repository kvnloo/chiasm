#pragma once
#include "sv_registration.hpp"
#include "aligned.hpp"
#include <htslib/sam.h>
#include <span>
#include <charconv>
#include <compare>
#include <unordered_set>

namespace chiasm::junction::homolog {

struct Interval {
    std::int64_t first,last;
    bool operator==(const Interval&) const=default;
    bool contains(std::int64_t p) const {return first<=p && p<last;}
    Interval shifted(std::int64_t by) const {return {first+by,last+by};}
    void include(Interval x) {first=std::min(first,x.first);last=std::max(last,x.last);}
};
struct Event {
    Interval range, extent;
    size_t id;
    std::int64_t cut,delta=0;
    std::string changed;
};

// A long change admits many equivalent rotations. Score extensions in
// either direction against uncorrelated letters. Include the best shift,
// not just the first exact run: a single base change can break a repeat.
inline Event positions(std::string_view ref,int k,double e,std::int64_t begin,std::int64_t end,
                       std::string_view alt,Interval span,size_t name) {
    std::int64_t removed=end-begin,change=std::int64_t(alt.size())-removed;
    double hit=std::log(4.*(1.-e)),miss=std::log(4.*e/3.);
    auto extend=[&](int sign)->std::int64_t {
        if (!change) return 0;
        std::int64_t limit=sign<0?begin-span.first:span.last-end,best=0;
        double score=0,peak=0;
        // Remaining increments are at most log(4). Guard the future
        // sequential sum by the standard gamma_n absolute error bound
        // using the entire extension length and worst increment.
        const double scale=double(limit)*std::numeric_limits<double>::epsilon();
        const double guard=scale<.5 ? 2.*scale*double(limit)*std::max(hit,-miss) : INFINITY;
        // The best prefix is at least zero. Use blocks to bound the
        // last prefix that can reach zero, then evaluate every candidate
        // prefix in the original double-addition order. Only the bound,
        // never the score, groups letters. The same sequential-sum
        // allowance also covers both products and their sum for n>=64.
        // Ignoring N's in the bound cannot discard any legal prefix.
        std::int64_t needed=limit;
        constexpr std::int64_t line=64; // one cache line of text
        if(limit>=line && hit>0. && miss<0. && std::isfinite(guard)) {
            std::int64_t matches=0;
            needed=0;
            for(std::int64_t j=0;j<limit;) {
                const auto n=std::min(line,(j<change?std::min(change,limit):limit)-j);
                const auto optimistic=(matches+n)*hit+(j-matches)*miss+guard;
                if(optimistic>=0.) needed=j+n;
                const auto x=sign<0?begin-j-n:end+j;
                const auto* a=ref.data()+x;
                const auto* b=j<change?alt.data()+(sign<0?change-j-n:removed+j)
                                      :a-sign*std::abs(change);
                if(n==line) {
                    int same=0;
                    for(int h=0;h<line;++h) same+=a[h]==b[h];
                    matches+=same;
                } else {
                    for(std::int64_t h=0;h<n;++h) matches+=a[h]==b[h];
                }
                j+=n;
                if((matches+limit-j)*hit+(j-matches)*miss+guard<0.) break;
            }
        }
        for(std::int64_t j=0;j<needed;++j) {
            auto x=sign<0?begin-1-j:end+j;
            char a=ref[x];
            char b=j<change?alt[sign<0?change-1-j:removed+j]:ref[x-sign*std::abs(change)];
            if(a=='N' || b=='N') break;
            score+=a==b?hit:miss;
            if(score>peak) { peak=score;best=j+1; }
            if((j%64)==63 && score+double(limit-j)*hit+guard<peak) break;
        }
        return best;
    };
    auto l=std::max<std::int64_t>(0,begin-extend(-1)-k);
    auto r=std::min<std::int64_t>(ref.size(),end+extend(1)+k);
    // k-words not present as an unmodified exterior word in the new
    // spelling. Every word of this string intersects the altered tract
    // or the join left by a deletion.
    auto start=std::max<std::int64_t>(0,begin+1-k);
    std::string v(ref.substr(start,begin-start));
    v.append(alt);v.append(ref.substr(end,k-1));
    return {{l,r},{std::min(l,span.first),std::max(r,span.last)},name,begin,end-begin,std::move(v)};
}

// A direct change requires the same minimum number of independent
// physical templates as a report. A molecule can have multiple gaps or
// overlapping ends at the same cut; track its multiplicity explicitly.
inline std::vector<Interval> coincident(const std::vector<Event>& v) {
    std::vector<std::tuple<std::int64_t,size_t,int>> edges; edges.reserve(2*v.size());
    for(const auto& t:v) {
        edges.emplace_back(t.range.first,t.id,1);
        edges.emplace_back(t.range.last,t.id,-1);
    }
    std::sort(edges.begin(),edges.end());
    std::map<size_t,int> count;
    std::vector<Interval> result;
    for(size_t j=0;j<edges.size();) {
        auto cut=std::get<0>(edges[j]);
        bool was=count.size()>=min_molecules;
        do {
            auto [x,id,d]=edges[j++];
            if(!(count[id]+=d)) count.erase(id);
        } while(j<edges.size() && std::get<0>(edges[j])==cut);
        bool active=count.size()>=min_molecules;
        if(!was && active) result.push_back({cut,cut});
        if(was && !active) result.back().last=cut;
    }
    return result;
}

// Adjacent occurrences suffice to test uniqueness in any enclosing
// interval. Unknown bases never define an anchor. Search outward only
// as far as the observed molecules extend.
class Neighbors {
    const int k;
    std::string_view sequence;
    std::vector<std::int64_t> prev,next;
public:
    Neighbors(std::string_view s,int w):k(w),sequence(s),prev(s.size(),-1),next(s.size(),std::int64_t(s.size())) {
        // One position is sufficient for a key. At most half full; only
        // literal equality links occurrences, even if hashes collide.
        std::vector<std::int64_t> last(std::bit_ceil(s.size()*2),-1);
        std::int64_t known=0;
        for(std::int64_t j=0;j<std::int64_t(s.size());++j) {
            known=s[j]=='N'?0:known+1;
            auto i=j+1-k;
            if(i<0) continue;
            if(known<k) { prev[i]=next[i]=i; continue; }
            const auto token=s.substr(i,k);
            size_t h=std::hash<std::string_view>{}(token)&(last.size()-1);
            while(last[h]>=0 && s.substr(last[h],k)!=token) h=(h+1)&(last.size()-1);
            if(auto x=last[h];x>=0) {prev[i]=x;next[x]=i;}
            last[h]=i;
        }
    }
    Interval expand(Interval changes,Interval extent,const std::vector<std::string_view>& variants) const {
        auto [lo,hi]=extent;
        if(hi-lo<k) return extent;
        auto i=std::min(changes.first,hi-k),j=std::max(changes.last,lo+k);
        std::unordered_set<std::string_view> alternative;
        for(auto s:variants) for(std::size_t x=0;x+k<=s.size();++x)
            alternative.insert(s.substr(x,k));
        auto overlaps=[&](std::int64_t x){
            return prev[x]>=lo || next[x]<=hi-k || alternative.contains(sequence.substr(x,k));
        };
        while(i>lo&&overlaps(i))--i;
        while(j<hi&&overlaps(j-k))++j;
        return {i,j};
    }
};

struct Span {
    Interval range;
    std::int64_t owner;
};
struct Neighborhood {
    Interval range,extent;
    std::int64_t owner=std::numeric_limits<std::int64_t>::max();
    std::vector<std::string_view> variants;
};
// Form the shared cores before collecting their outer contexts. An
// alignment that brings multiple events into a core still contributes
// exactly one template to its coverage. The owner is a physical cut on
// a contributing read, so every end spanning the interval also spans it.
inline std::vector<Neighborhood> neighborhoods(const std::vector<Event>& events) {
    auto core=coincident(events);
    std::vector<Neighborhood> out;out.reserve(core.size());
    for(auto c:core) out.push_back({c,c});
    for(const auto& e:events) {
        auto it=std::lower_bound(core.begin(),core.end(),e.range.first,
                                 [](Interval s,std::int64_t pos){return s.last<=pos;});
        for(;it!=core.end() && it->first<e.range.last;++it) {
            auto& q=out[it-core.begin()];
            q.range.include(e.range);q.extent.include(e.extent);
            q.variants.push_back(e.changed);
            q.owner=std::min(q.owner,e.cut);
        }
    }
    return out;
}
// Lookup batches follow the input tiling only to bound memory. Every
// interval uses its own complete physical extent to test uniqueness.
template<class Fetch>
std::vector<Span> windows(const std::vector<Event>& events,int k,std::int64_t tile,Fetch fetch) {
    auto v=neighborhoods(events);
    for(size_t i=0;i<v.size();) {
        size_t j=i+1;
        const auto end=v[i].range.first+tile;
        auto cover=v[i].extent;
        while(j<v.size() && v[j].range.first<end) cover.include(v[j++].extent);
        auto ref=fetch(cover.first,cover.last);
        if(std::int64_t(ref.size())!=cover.last-cover.first) throw std::logic_error("Truncated anchor context");
        Neighbors index(ref,k);
        for(;i<j;++i) {
            auto& a=v[i];
            auto s=index.expand(a.range.shifted(-cover.first),a.extent.shifted(-cover.first),a.variants);
            a.range=s.shifted(cover.first);
        }
    }
    std::sort(v.begin(),v.end(),[](const auto& a,const auto& b){return a.range.first<b.range.first;});
    std::vector<Span> out;
    for(auto& q:v) {
        if(!out.empty() && q.range.first<=out.back().range.last) {
            out.back().range.include(q.range);
            out.back().owner=std::min(q.owner,out.back().owner);
        } else out.push_back({q.range,q.owner});
    }
    return out;
}

// Read/span coordinates here are relative to one reference buffer. A
// contiguous measurement never bridges a skip or treats a soft clip as
// observed interior sequence. Both ends are open at boundary insertions.
struct Alignment {
    std::int64_t first,last;
    std::string_view bases;
    std::span<const std::uint32_t> cigar;
    std::span<const Interval> unplaced;
    Alignment(const bam1_t* b,std::int64_t origin,std::string_view s):
        first(b->core.pos-origin),last(bam_endpos(b)-origin),bases(s),
        cigar(bam_get_cigar(b),b->core.n_cigar) {}
    Alignment()=default;
    // Each uninterrupted pair of exact k-base flanks defines one candidate
    // divergent tract. Repeated single-base matches in its interior do
    // not artificially break it into a string of shorter changes.
    void changes(std::string_view ref,int k,double e,size_t id,std::vector<Event>& out) const {
        const Interval span{std::max<std::int64_t>(first,0),
                            std::min<std::int64_t>(last,ref.size())};
        std::int64_t start=-1;
        int query=0;
        std::int64_t r=first;
        int q=0,run=0;
        auto flush=[&]{
            if(run>=k) {
                auto stop=r-run;
                int length=q-run-query;
                if(start>=0 && std::max<std::int64_t>(length,stop-start)>=min_size) {
                    auto u=bases.substr(query,length);
                    out.push_back(positions(ref,k,e,start,stop,u,span,id));
                }
                start=r; query=q;
            }
            run=0;
        };
        const auto lo=std::int64_t(0),hi=std::int64_t(ref.size());
        for(auto op:cigar) {
            int n=int(bam_cigar_oplen(op));
            switch(bam_cigar_op(op)) {
                case BAM_CMATCH: case BAM_CEQUAL: case BAM_CDIFF:
                    if(q<0 || n>int(bases.size())-q) throw std::runtime_error("Invalid alignment length");
                    for(int j=0;j<n;++j,++r,++q) {
                        if(r>=lo && r<hi && ref[r]!='N' && bases[q]==ref[r]) ++run;
                        else if(run) flush();
                    }
                    break;
                case BAM_CDEL: flush(); r+=n; break;
                case BAM_CINS:
                case BAM_CSOFT_CLIP:
                    if(q<0 || n>int(bases.size())-q) throw std::runtime_error("Invalid read consumption");
                    flush(); q+=n;
                    if(bam_cigar_op(op)==BAM_CSOFT_CLIP) start=-1;
                    break;
                case BAM_CREF_SKIP: flush(); start=-1; r+=n; break;
                case BAM_CHARD_CLIP: case BAM_CPAD: break;
                default: throw std::runtime_error("Unsupported alignment operation");
            }
        }
        flush();
        if(q!=int(bases.size())) throw std::runtime_error("Alignment does not consume its sequence");
    }

    bool spell(Interval r,std::string& out) const {
        if(r.first<first || r.last>last || r.first>=r.last) return false;
        // A transition between exact supplementary landmarks does
        // not localize a cut in its interior. A literal observation
        // crossing the entire unsupported interval is still defined.
        for(auto [a,b]:unplaced) {
            if((a<=r.first && r.first<b)||(a<r.last && r.last<=b))return false;
        }
        out.clear();
        std::int64_t p=first;
        int q=0;
        for(auto op:cigar) {
            if(p>=r.last) return true;
            auto h=bam_cigar_op(op);
            const int n=int(bam_cigar_oplen(op));
            const auto t=bam_cigar_type(h);
            if((t&2) && p+n>r.first) {
                if(h==BAM_CREF_SKIP) return false;
                if(t&1) {
                    std::int64_t x=std::max<std::int64_t>(r.first,p);
                    auto y=std::min<std::int64_t>(r.last,p+n);
                    out.append(bases,q+(x-p),y-x);
                }
            } else if(h==BAM_CINS && p>r.first) out.append(bases,q,n);
            if(t&1) q+=n;
            if(t&2) p+=n;
        }
        return p>=r.last;
    }
};

struct Context {
    std::int64_t origin;
    std::string_view reference;
    std::int64_t cap;
    std::int64_t left=0;
    std::string other;
    Context(std::int64_t x,std::string_view ref,std::int64_t length):origin(x),reference(ref),cap(length) {}
    // The halo sized for the pileup need not contain an entire alignment.
    // Cache its extensions geometrically but never clip a physical span.
    template<class Fetch>
    std::pair<std::int64_t,std::string_view> region(std::int64_t a,std::int64_t b,Fetch fetch) {
        const auto end=origin+std::int64_t(reference.size());
        if(a>=origin && b<=end) return {origin,reference};
        a=std::max<std::int64_t>(0,a);b=std::min(cap,b);
        if(other.empty() || a<left || b>left+std::int64_t(other.size())) {
            const auto previous_end=left+std::int64_t(other.size());
            const auto expand_left=std::max<std::int64_t>(0,origin-a);
            const auto expand_right=std::max<std::int64_t>(0,b-end);
            left=std::max<std::int64_t>(0,std::min(other.empty()?origin:left,origin-2*expand_left));
            const auto right=std::min(cap,std::max(previous_end,end+2*expand_right));
            other=fetch(left,right);
        }
        return {left,other};
    }
};
struct Mark {
    std::int64_t block;
    std::uint32_t ordinal;
    float phase;
};
struct Active {
    Interval region;
    std::vector<End> ends;
};
struct Registry {
    std::vector<Event> events;
    std::unordered_map<std::string,size_t> names;
    std::vector<Mark> marks;
    size_t rows=0;
    // Compact names globally only on reads with divergent tracts. Two
    // ends which fall in different tiles still denote the same template.
    void collect(std::vector<Event>& all,std::unordered_map<std::string_view,size_t>& index) const {
        std::vector<size_t> remap(names.size());
        for(const auto& [name,id]:names) remap[id]=index.try_emplace(name,index.size()).first->second;
        for(const auto& c:events) { all.push_back(c); all.back().id=remap[c.id]; }
    }
};
// Minimal containing intervals of surveyed SV events: a read that does not
// span any minimal event interval can never contribute phase to any cut.
class Footprints {
    std::vector<Interval> ranges;
public:
    explicit Footprints(const std::vector<Event>& events) {
        ranges.reserve(events.size());
        for (const auto& e : events) ranges.push_back(e.range);
        std::sort(ranges.begin(), ranges.end(), [](Interval a, Interval b) {
            return a.first != b.first ? a.first < b.first : a.last > b.last;
        });
        size_t n = 0;
        for (auto r : ranges) {
            while (n && ranges[n - 1].last >= r.last) --n;
            ranges[n++] = r;
        }
        ranges.resize(n);
    }
    bool spanned(std::int64_t start, std::int64_t end) const {
        auto q = std::lower_bound(ranges.begin(), ranges.end(), start,
                                  [](Interval r, std::int64_t x) { return r.first < x; });
        return q != ranges.end() && q->last <= end;
    }
};
// A supplementary alignment recovers coordinates of a clipped arm of
// this primary observation. Match its full physical length and orientation
// before checking any letter. Reversing the input also reverses the SA
// path; hard-clipped letters participate in coordinates, never inference.
class Arms {
    using I=std::int64_t;
    using S=std::string_view;
    struct Run {
        I r; int q,size;
        auto operator<=>(const Run&) const=default;
    };
    std::vector<std::uint32_t> ops;
    std::vector<Interval> unknown;
    struct Chain {
        std::vector<Run> zero;
        I length=0;
        void offer(Chain& x) {
            if(length<x.length || (length==x.length && x.zero<zero))std::swap(*this,x);
        }
        void add(I a,I b,int n,int k){
            if(n>=k){zero.push_back({a,int(b),n});length+=n;}
        }
    };
    static bool integer(S s,I& n){
        auto end=s.data()+s.size();
        auto [q,ec]=std::from_chars(s.data(),end,n);
        return ec==std::errc{}&&q==end;
    }
    struct Op { int n; char type; };
    static void segment(S rec,const bam1_t* b,const Alignment& m,int left,int right,
                        S ref,I off,I pad,int k,S name,const Axis& axis,Chain& before,Chain& after){
        std::array<S,5> fields;
        for(auto& x:fields){
            auto end=rec.find(',');if(!end||end==S::npos)return;
            x=rec.substr(0,end);rec.remove_prefix(end+1);
        }
        I r=0,mq=0,nm=0;
        if(fields[0]!=name||!integer(fields[1],r)||r<1||r>axis.length||
           !integer(fields[4],mq)||mq<=0||mq>255||!integer(rec,nm)||nm<0||
           (fields[2]!="+"&&fields[2]!="-"))return;
        if(bool(fields[2]=="-")!=bool(bool(b->core.flag&BAM_FREVERSE)!=axis.flip))return;
        --r;
        const I h0=bam_cigar_op(m.cigar.front())==BAM_CHARD_CLIP?bam_cigar_oplen(m.cigar.front()):0;
        const I h1=bam_cigar_op(m.cigar.back())==BAM_CHARD_CLIP?bam_cigar_oplen(m.cigar.back()):0;
        const I full=h0+I(m.bases.size())+h1;
        auto c=fields[3];I length=0,query=0;
        std::vector<Op> path;
        while(!c.empty()){
            int n=0;
            auto [q,ec]=std::from_chars(c.data(),c.data()+c.size(),n);
            if(ec!=std::errc{}||n<=0||q==c.data()+c.size())return;
            char op=*q;
            if(op=='M'||op=='='||op=='X'){query+=n;length+=n;}
            else if(op=='D')length+=n;
            else if(op=='I'||op=='H'||op=='S')query+=n;
            else return; // in particular never bridge a reference skip
            if(length>axis.length-r||query>full)return;
            path.push_back({n,op});c.remove_prefix(q-c.data()+1);
        }
        if(query!=full||!length)return;
        // The only legal clips are terminal soft clips, optionally
        // surrounded by terminal hard clips. Never interpolate one.
        for(size_t i=0;i<path.size();++i) {
            if(path[i].type=='H' && i && i+1<path.size())return;
            if(path[i].type=='S' && i && i+1<path.size() &&
               !(i==1 && path.front().type=='H') &&
               !(i+2==path.size() && path.back().type=='H'))return;
        }
        if(axis.flip){std::reverse(path.begin(),path.end());r=axis.length-r-length;}
        if(r>=m.last+pad||r+length<=m.first-pad)return;
        Chain front,back;
        I q=-h0;
        for(auto [n,op]:path){
            if(op=='M'||op=='='||op=='X'){
                I lo=std::max({I(0),-q,off-r,m.first-pad-r});
                I hi=std::min({I(n),I(m.bases.size())-q,off+I(ref.size())-r,m.last+pad-r});
                auto add=[&](I i,I end,Chain& chain){
                    int run=0;
                    for(;i<end;++i){
                        const char u=ref[r+i-off],v=m.bases[q+i];
                        if(u==v&&u!='N')++run;
                        else if(run){chain.add(r+i-run,q+i-run,run,k);run=0;}
                    }
                    if(run)chain.add(r+i-run,q+i-run,run,k);
                };
                add(lo,std::min({hi,m.first-r,I(left)-q}),front);
                add(std::max({lo,m.last-r,I(right)-q}),hi,back);
                r+=n;q+=n;
            }else if(op=='D')r+=n;
            else q+=n;
        }
        before.offer(front);after.offer(back);
    }
    void emit(I n,int op) {
        constexpr I high=std::numeric_limits<std::uint32_t>::max()>>BAM_CIGAR_SHIFT;
        while(n>0){auto s=std::min(n,high);ops.push_back(bam_cigar_gen(std::uint32_t(s),op));n-=s;}
    }
    void through(Run& at,I r,int q) {
        if(q<at.q || r<at.r)throw std::logic_error("Noncollinear read landmarks");
        if(r-at.r!=q-at.q && r>at.r)unknown.push_back({at.r,r});
        if(r-at.r==q-at.q)emit(q-at.q,BAM_CMATCH);
        else {emit(q-at.q,BAM_CINS);emit(r-at.r,BAM_CDEL);}
        at={r,q,0};
    }
    void advance(Run& at,std::vector<Run>& v){
        for(auto x:v){
            through(at,x.r,x.q);
            emit(x.size,BAM_CMATCH);
            at={x.r+x.size,x.q+x.size,0};
        }
    }
public:
    static int clip(std::span<const std::uint32_t> ops,bool right) {
        for(int j=0;j<int(ops.size());++j) {
            auto op=ops[right?ops.size()-j-1:j];
            if(bam_cigar_op(op)==BAM_CHARD_CLIP)continue;
            return bam_cigar_op(op)==BAM_CSOFT_CLIP?int(bam_cigar_oplen(op)):0;
        }
        return 0;
    }
    void extend(Alignment& m,S ref,I off,I pad,int k,const bam1_t* b,S name,const Axis& view){
        int n=int(m.bases.size()),l=clip(m.cigar,false),t=clip(m.cigar,true);
        if(std::max(l,t)<k||n<2*k||I(l)+t>=n)return;
        auto* tag=bam_aux_get(b,"SA");if(!tag||*tag!='Z')return;
        const char* text=bam_aux2Z(tag);if(!text)return;
        const char* endtag=reinterpret_cast<const char*>(b->data+b->l_data);
        const char* stop=std::find(text,endtag,'\0');
        if(stop==endtag)return;
        Chain a,z;
        for(S records(text,stop-text);!records.empty();){
            auto end=records.find(';');
            segment(records.substr(0,end),b,m,l,n-t,ref,off,pad,k,name,view,a,z);
            if(end==records.npos)break;
            records.remove_prefix(end+1);
        }
        auto& left=a.zero;auto& right=z.zero;
        if(left.empty()&&right.empty())return;
        ops.clear();unknown.clear();
        if(left.empty())emit(l,BAM_CSOFT_CLIP);
        else {
            Run p=left.front();emit(p.q,BAM_CSOFT_CLIP);
            advance(p,left);through(p,m.first,l);m.first=left.front().r;
        }
        for(auto c:m.cigar)if(bam_cigar_op(c)!=BAM_CSOFT_CLIP&&bam_cigar_op(c)!=BAM_CHARD_CLIP)ops.push_back(c);
        Run p{m.last,n-t,0};
        advance(p,right);
        emit(n-p.q,BAM_CSOFT_CLIP);m.last=p.r;
        m.cigar=ops;m.unplaced=unknown;
    }
};

class Survey {
    Arms arms;
    Registry data;
    std::vector<std::uint32_t> physical;
public:
    static bool eligible(const bam1_t* b) {
        return b->core.qual && b->core.n_cigar && b->core.l_qseq>0 && b->core.pos>=0 &&
               !(b->core.flag & (BAM_FUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FDUP|BAM_FQCFAIL));
    }
    template<class Fetch>
    void observe(const bam1_t* b,const Read* observed,std::uint32_t row,Context& buffer,
                 Interval core,int k,double e,std::int64_t pad,const std::string& chrom,const Axis& axis,Fetch fetch) {
        if(!eligible(b)) return;
        physical.push_back(row);
        // A complete registration needs two disjoint exact flanks.
        if(!observed || observed->exact || b->core.l_qseq<2*k) return;
        Alignment m(b,0,observed->bases);
        arms.extend(m,buffer.reference,buffer.origin,pad,k,b,chrom,axis);
        if(m.first+k>=core.last || m.last-k<core.first || std::max<std::int64_t>(m.last-m.first,b->core.l_qseq)<2*k+min_size) return;
        auto [origin,ref]=buffer.region(m.first-k,m.last+k,fetch);
        m.first-=origin;m.last-=origin;
        size_t before=data.events.size();
        m.changes(ref,k,e,0,data.events);
        size_t valid=before;
        for(size_t i=before;i<data.events.size();++i) {
            auto q=std::move(data.events[i]);q.cut+=origin;
            // A second genomic segment may confirm flanks of a
            // primary junction, but is not a second primary chart.
            if(q.cut+q.delta<b->core.pos || q.cut>bam_endpos(b))continue;
            if(!core.contains(q.cut)) continue;
            q.range=q.range.shifted(origin);
            q.extent=q.extent.shifted(origin);
            // Discovery and localization do not borrow one another's
            // address. Include a fresh word on the outside of the
            // complete support interval when the earlier word was used
            // for nomination. Use the resulting interval throughout.
            q.range.first=std::max<std::int64_t>(0,q.range.first-k);
            q.range.last=std::min<std::int64_t>(buffer.cap,q.range.last+k);
            q.extent.include(q.range);
            data.events[valid++]=std::move(q);
        }
        data.events.resize(valid);
        if(valid==before) return;
        size_t id=data.names.try_emplace(bam_get_qname(b),data.names.size()).first->second;
        for(size_t i=before;i<valid;++i) data.events[i].id=id;
    }
    template<class Covers>
    Registry finish(const std::vector<std::int64_t>& block,const std::vector<float>& phase,Covers covers) && {
        if(data.events.empty()) return {};
        const Footprints events(data.events);
        data.rows=physical.size();
        if(data.rows>std::numeric_limits<std::uint32_t>::max()) throw std::length_error("Oversized alignment tile");
        for(size_t j=0;j<physical.size();++j) {
            const auto id=physical[j];
            if(id<block.size() && block[id]>0 && id<phase.size() && phase[id]!=.5f && covers(id,events))
                data.marks.push_back({block[id],std::uint32_t(j),phase[id]});
        }
        return std::move(data);
    }
};
// The owner always lies in its interval, so an alignment which spells it
// must occur in the owner's alignment iterator. Reopen *that* iterator to
// retrieve bases and update phase by ordinal instead of retaining all reads.
inline std::vector<Active> measure(const Registry& registry,const std::vector<Interval>& queries,
                                   samFile* fp,hts_idx_t* index,int tid,Interval fetch,
                                   std::string_view chart, Axis view,std::int64_t pad,int k,const std::string& chrom) {
    Arms arms;
    std::vector<Active> out;
    for(auto r:queries) out.push_back({r,{}});
    if(out.empty()) return out;
    ReadRange itr(index,tid,fetch.first,fetch.last,view);
    Bam1Ptr b(bam_init1());
    if(!b) throw std::bad_alloc();
    size_t row=0,mark=0;
    std::unordered_map<std::string,size_t> names;
    int ret=0;
    while((ret=itr.next(fp,b.get()))>=0) {
        if(!Survey::eligible(b.get())) continue;
        std::int64_t block=-1;
        double phase=.5;
        if(mark<registry.marks.size() && registry.marks[mark].ordinal==row) {
            block=registry.marks[mark].block;phase=registry.marks[mark++].phase;
        }
        ++row;
        const std::span<const std::uint32_t> raw(bam_get_cigar(b.get()),b->core.n_cigar);
        auto start=b->core.pos-(Arms::clip(raw,false)>=k?pad:0);
        auto end=bam_endpos(b.get())+(Arms::clip(raw,true)>=k?pad:0);
        auto first=std::lower_bound(out.begin(),out.end(),start,
                       [](const auto& a,std::int64_t x){return a.region.first<x;});
        if(first==out.end() || first->region.last>end) continue;
        equivalent::reduce(b.get(),chart,fetch.first);
        auto bases=bases_of(b.get());
        Alignment m(b.get(),0,bases);
        arms.extend(m,chart,fetch.first,pad,k,b.get(),chrom,view);
        while(first!=out.end() && first->region.first<m.first) ++first;
        if(first==out.end() || first->region.last>m.last)continue;
        size_t name=names.try_emplace(bam_get_qname(b.get()),names.size()).first->second;
        const int strand=bool(b->core.flag&BAM_FREVERSE);
        for(;first!=out.end() && first->region.last<=m.last;++first) {
            std::string s;
            if(m.spell(first->region,s)) first->ends.push_back({name,std::move(s),block,phase,b->core.qual,strand,b->core.l_qseq});
        }
    }
    if(ret< -1 || row!=registry.rows || mark!=registry.marks.size())
        throw std::runtime_error("Alignment stream changed during variant inference");
    return out;
}
} // namespace chiasm::junction::homolog
