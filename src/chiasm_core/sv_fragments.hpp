#pragma once
#include <bit>
#include <optional>
#include "sv_incidence.hpp"
#include "sv_thread_index.hpp"

namespace chiasm::junction::fragment {

// A spelling and the gaps it implies. A companion spelling keeps the
// nearby substitutions and micro-indels but removes all structural gaps.
// Neither the spelling nor its components are observations: they are
// alternatives for the same template likelihood, evaluated only once.
struct Copy {
    Edit full;
    std::vector<Edit> changes;
    std::optional<Edit> ordinary;
    auto key() const { return std::tie(full,changes,ordinary); }
    bool operator<(const Copy& b) const { return key()<b.key(); }
};
using Copies=std::set<Copy>;

class Projection {
    using Anchor=Contexts::Anchor;
    using Chain=std::vector<Anchor>;
    const std::string& genome;
    int64_t origin,offset;
    const std::string ref;
    const std::string reflected;
    const bool reverse;
    const Contexts index;
    std::set<Edit> aligned;
    Copies proposals;

    static const std::array<double, 8192>& encode_lut() {
        static const std::array<double, 8192> lut = []() {
            std::array<double, 8192> t{};
            t[0] = 0.;
            for (int n = 1; n < 8192; ++n) t[n] = std::log(double(n)) + std::log1p(double(n));
            return t;
        }();
        return lut;
    }
    static Chain chain(const Chain& hits,double change) {
        // A nonempty positive length n has code length -log(1/n(n+1));
        // these probabilities telescope to one. Count overlapping exact
        // letters only once. A diagonal change pays the acquisition prior.
        const auto& elut = encode_lut();
        auto encode = [&](int n) -> double {
            if (n <= 0) return 0.;
            if (n < 8192) return elut[n];
            return std::log(double(n)) + std::log1p(double(n));
        };
        const double unit=std::log(4.);
        const int n=int(hits.size());
        std::vector<double> best(n);
        std::vector<int> parent(n,-1);
        int winner=-1;
        for(int i=0;i<n;++i) {
            const auto b=hits[i];
            best[i]=b.n*unit;
            for(int j=0;j<i;++j) {
                const auto a=hits[j];
                int dx=b.ref-a.end(), dy=b.query-a.stop();
                int shared=std::max(0,-std::min(dx,dy));
                if(shared>=std::min(a.n,b.n)) continue;
                int gap=std::abs(dx-dy);
                double penalty=encode(std::min(dx,dy)+shared);
                if(gap) penalty+=change+encode(gap);
                double score=best[j]+(b.n-shared)*unit-penalty;
                if(score>best[i]) { best[i]=score; parent[i]=j; }
            }
            if(winner<0 || best[i]>best[winner]) winner=i;
        }
        Chain out;
        for(int i=winner;i>=0;i=parent[i]) out.push_back(hits[i]);
        std::reverse(out.begin(),out.end());
        return out;
    }
    Edit centered(std::string_view r,std::string_view q,int64_t pos) const {
        auto [left,x,y]=tract::core(r,q);
        Edit e{pos+left,pos+left,int(x.size()),std::string(y)};
        if((!e.removed)!=e.inserted.empty()) normalize(e,genome,origin);
        return e;
    }
    void interval(const std::string& seq,Anchor a,Anchor b) {
        auto x=std::string_view(ref).substr(a.ref,b.end()-a.ref);
        auto y=std::string_view(seq).substr(a.query,b.stop()-a.query);
        const auto start=offset+a.ref;
        auto [left,r,q]=tract::core(x,y);
        if(std::max(r.size(),q.size())<size_t(min_size) || start+left<=origin ||
           r.find('N')!=r.npos || q.find('N')!=q.npos) return;
        Copy p;
        p.full=centered(x,y,start);
        if(!aligned.insert(p.full).second) return;
        auto loc=p.full.start;
        auto base=genome.substr(loc-origin,p.full.removed);
        const auto& alt=p.full.inserted;
        std::string ordinary;
        size_t before=0;
        for(auto [i,j,d]:homolog::gaps(base,alt)) {
            if(std::abs(d)<min_size) continue;
            ordinary.append(alt,before,size_t(j)-before);
            before=j+std::max(d,0);
            if(d<0) ordinary.append(base,i,-d);
            Edit e{loc+i,loc+i,std::max(0,-d),alt.substr(j,std::max(d,0))};
            normalize(e,genome,origin);
            if(e.start<=origin || genome[e.start-origin-1]=='N') return;
            p.changes.push_back(std::move(e));
        }
        if(p.changes.empty()) return;
        ordinary.append(alt,before);
        if(ordinary!=base && ordinary!=alt) p.ordinary=centered(base,ordinary,loc);
        std::sort(p.changes.begin(),p.changes.end());
        if(std::adjacent_find(p.changes.begin(),p.changes.end())!=p.changes.end()) return;
        for(const auto& e:p.changes) proposals.insert(Copy{e,{e},{}});
        proposals.insert(std::move(p));
    }
public:
    Projection(const std::string& genome,int64_t origin,int64_t lo,int64_t hi)
        : genome(genome),origin(origin),offset(lo),ref(genome.substr(lo-origin,hi-lo)),
          reflected(edit::reflect(ref)),reverse(reflected<ref),index(reverse?reflected:ref) {}
    Copies project(const std::set<std::string>& walks,int k,double prior) {
        for(const auto& seq:walks) {
            if(seq.size()>=size_t(std::numeric_limits<int>::max()/2))
                throw std::length_error("Fragment path exceeds alignment coordinates");
            auto v=chain(index.anchors(reverse?edit::reflect(seq):seq,k),prior);
            if(v.size()<2) continue;
            if(reverse) {
                std::reverse(v.begin(),v.end());
                for(auto& a:v) { a.ref=int(ref.size())-a.end(); a.query=int(seq.size())-a.stop(); }
            }
            // Adjacent anchors at *every* length scale. A pair becomes
            // adjacent when shorter interior anchors vanish. A monotone
            // stack visits each such pair exactly once in linear time.
            const int last=int(v.size())-1;
            auto scale=[&](int i){return i && i!=last ? v[i].n : std::numeric_limits<int>::max();};
            std::vector<int> stack;
            for(int j=0;j<=last;++j) {
                while(!stack.empty()) {
                    int i=stack.back();
                    interval(seq,v[i],v[j]);
                    if(scale(i)<=scale(j)) stack.pop_back();
                    if(scale(i)>=scale(j)) break;
                }
                stack.push_back(j);
            }
        }
        return std::move(proposals);
    }
};

// A spanning word of length h has (L-h+1) possible offsets, and survives
// with probability (1-error)^h. At a uniformly located discontinuity the
// shorter side of a read is the limiting flank. Half a read balances the
// two factors h and L+1-h. The expected number of intact starts is also
// the overlap correction: adjacent words on one read are not new votes.
class Occupancy {
    const double rate,dispersion,prior;
public:
    const bool haploid;
    const int width;
    const double span,expected,background,penalty;
    Occupancy(const ChannelModel& cm,bool one_copy)
        : rate(cm.mean_rlen),dispersion(cm.phi_depth),prior(cm.junction_log_odds),
          haploid(one_copy),width(int(std::ceil(rate/2))),
          span((rate-width+1)*std::pow(1.-substitution(cm),width)),
          expected(cm.expected_depth(one_copy ? 1 : 2)*span/rate),background(cm.eps_chim),
          penalty(-.5*std::log1p(expected)) {}
    // Negative-binomial log likelihood relative to its saturated value.
    double cost(double n,double mean) const {
        if(mean<=0.) return n ? -INFINITY : 0.;
        auto first=n ? n*(std::log(mean)-std::log(n)) : 0.;
        if(!dispersion) return first+n-mean;
        return first-(n+1./dispersion)*(std::log1p(mean*dispersion)-std::log1p(n*dispersion));
    }
    // A candidate can be present once or twice. In the one-copy case,
    // the other homolog may already carry the neighboring small edits.
    // Null, one-copy and two-copy likelihoods all include those letters;
    // words shared with the ordinary alternative are not gap support.
    struct Score {
        double ref=0.,small=0.,shared=0.,single=0.,linked=0.,both=0.,free=0.;
        int support=0;
    };
    void add(Score& score,int n,int full,double noise,int ordinary=0) const {
        double null=cost(n,noise);
        double unit=expected*(1.-background);
        auto law=[&](int x,int y) {return cost(n,noise+unit*(x+y)/2);};
        score.ref+=null;
        score.small+=law(ordinary,0);
        score.shared+=law(ordinary,ordinary);
        score.single+=law(full,0);
        score.linked+=law(full,ordinary);
        score.both+=law(full,full);
        score.free+=std::max(null,penalty);
        if(full>ordinary) score.support=std::max(score.support,n);
    }
    bool credible(const Score& s,double exposure) const {
        if(s.support<min_molecules || !(exposure>0.)) return false;
        auto mixture=[](double a,double b) {return a==b ? a : log_sum_exp(a,b)-std::log(2.);};
        double one=mixture(s.single/exposure,s.linked/exposure);
        double alternative=haploid ? s.both/exposure : mixture(one,s.both/exposure);
        double baseline=haploid ? std::max(s.ref,s.shared) : std::max({s.ref,s.small,s.shared});
        return alternative>std::max(baseline/exposure+prior,s.free/exposure);
    }
    bool marker(int n,double depth) const {
        Score score;
        add(score,n,1,depth*span/rate*background);
        return credible(score,1.);
    }
};

template<class Visit>
inline void windows(std::string_view s,int width,Visit visit) {
    size_t first=0;
    for(size_t j=0;j<s.size();++j) {
        if(s[j]=='N') first=j+1;
        if(j+1-first>=size_t(width)) visit(s.substr(j+1-width,width));
    }
}

// Membership queries use chiasm::junction::Incidence (transposed-word bitmask filter in sv_incidence.hpp).

// Restrict the dictionary to words proposed by some assembled copy. A
// read name contributes once even if both ends contain the word. Reference
// words are uninformative about novelty. For a repeated *new* word, use
// its multiplicity in this copy, not the number of alignments to a repeat.
inline void nominate(const Occupancy& model,const Copies& proposed,
        const std::string& genome,int64_t origin,int64_t lo,int64_t hi,
        const std::vector<Read>& reads,std::span<const size_t> ids,Copies& accepted) {
    struct Word {
        size_t last=std::numeric_limits<size_t>::max();
        int ordinary=0;
        int count=0,occurrences=0;
        bool reference=false;
    };
    std::vector<std::string> spells;
    spells.reserve(proposed.size());
    std::unordered_map<std::string_view,Word> pool;
    const int h=model.width;
    auto context=[&](const Edit& e){
        auto left=std::max<int64_t>(0,e.start-origin-h+1);
        return genome.substr(left,e.start-origin-left)+e.inserted+
               genome.substr(e.start-origin+e.removed,h-1);
    };
    for(const auto& p:proposed) {
        spells.push_back(context(p.full));
        windows(spells.back(),h,[&](auto k){ pool.try_emplace(k); });
    }
    size_t bases = size_t(hi - lo);
    for (auto id : ids) if (reads[id].quality) bases += reads[id].bases.size();
    Incidence markers(pool, size_t(h), bases);
    markers.scan(std::string_view(genome).substr(lo - origin, hi - lo),
                 [](size_t, Word& v) { v.reference = true; });
    // ids are grouped by molecule before the region is assembled.
    for (auto id : ids) {
        const auto& r = reads[id];
        if (!r.quality) continue;
        markers.scan(r.bases, [&](size_t, Word& v) {
            if (v.last != r.molecule) { ++v.count; v.last = r.molecule; }
        });
    }
    size_t j=0;
    std::vector<Word*> seen;
    for(const auto& p:proposed) {
        windows(spells[j++],h,[&](auto k){
            auto& v=pool.at(k);
            if(!v.reference && !v.occurrences++) seen.push_back(&v);
        });
        if(p.ordinary) windows(context(*p.ordinary),h,[&](auto k){
            if(auto it=pool.find(k);it!=pool.end() && it->second.occurrences)
                ++it->second.ordinary;
        });
        Occupancy::Score score;
        for(auto* v:seen) {
            model.add(score,v->count,v->occurrences,model.expected*model.background,v->ordinary);
            v->occurrences=v->ordinary=0;
        }
        if(model.credible(score,model.span)) accepted.insert(p);
        seen.clear();
    }
}

// A point query for every occurrence of a proposed marker. Visit mapped
// reads in molecule-major, then coordinate order. Each read covers an
// interval of queries; subtract overlaps of mates before taking prefix
// sums. The result is exact per cut, independent of the streaming batch.
struct Census {
    struct Point { int64_t cut; int delta=0; };
    std::vector<Point> queries;
    size_t previous=std::numeric_limits<size_t>::max(),until=0;
    size_t lower(int64_t x) const {
        return std::lower_bound(queries.begin(),queries.end(),x,
                   [](const Point& p,int64_t q){return p.cut<q;})-queries.begin();
    }
    void vote(size_t id,int64_t lo,int64_t hi) {
        auto a=lower(lo), b=lower(hi);
        if(previous==id) a=std::max(a,until);
        else { previous=id; until=0; }
        if(a>=b) return;
        ++queries[a].delta;
        if(b<queries.size()) --queries[b].delta;
        until=b;
    }
    void finish() {
        int n=0;
        for(auto& q:queries) { n+=q.delta; q.delta=n; }
    }
};


// Count exact, mapped two-anchor words with differences of prefix counts.
// A whole read advances the two endpoints once; an indel or mismatch
// interrupts the count.  No array lasts longer than one reference tile.
using Apertures=std::vector<std::pair<std::int64_t,std::int64_t>>;
class Depletion {
    const int width;
    const std::int64_t origin;
    const std::string_view ref;
    std::vector<int> difference;
    void interval(std::int64_t p,int n) {
        if(n<width) return;
        auto a=std::max<std::int64_t>(0,p-origin);
        auto b=std::min<std::int64_t>(ref.size(),p+n-width+1-origin);
        if(a<b){ ++difference[a]; --difference[b]; }
    }
public:
    Depletion(const ChannelModel& cm,std::int64_t lo,std::string_view text)
        : width(2*word_size(cm)),origin(lo),ref(text),
          difference(cm.is_paired && cm.mean_rlen>=width && !text.empty()?text.size()+1:0) {}
    void observe(const bam1_t* b,const Read& read) {
        if(difference.empty() || !read.quality || read.unplaced) return;
        if(read.exact) { interval(read.begin,int(read.bases.size()));return; }
        // An aligner may describe one exact run as any interleaving of
        // M and = operations. Only a gap, mismatch or unknown letter can
        // end it. In particular, do not discard a series of short M's.
        auto p=b->core.pos;
        int i=0,run=0;
        auto close=[&](std::int64_t end){
            if(run) interval(end-run,run);
            run=0;
        };
        const auto* cigar=bam_get_cigar(b);
        for(std::uint32_t t=0;t<b->core.n_cigar;++t) {
            int op=bam_cigar_op(cigar[t]),n=bam_cigar_oplen(cigar[t]);
            bool query=bam_cigar_type(op)&1,reference=bam_cigar_type(op)&2;
            if(query && n>int(read.bases.size())-i)
                throw std::runtime_error("Invalid CIGAR sequence length");
            if(query && reference) {
                for(int j=0;j<n;++j) {
                    auto x=p+j-origin;
                    if(x>=0 && x<std::int64_t(ref.size()) && ref[x]!='N' && ref[x]==read.bases[i+j]) ++run;
                    else close(p+j);
                }
            } else if(query || reference) close(p);
            if(query)i+=n;
            if(reference)p+=n;
        }
        close(p);
    }
    // Log-odds for a copy deficit vs expected depth, with the same
    // negative-binomial observation as the marker channel. Each read can
    // cover many consecutive offsets: divide by that expected exposure.
    void finish(const ChannelModel& cm,const std::string& chrom,std::int64_t first,std::int64_t last,
                Apertures& out) {
        if(difference.empty() || !std::isfinite(cm.junction_log_odds)) return;
        double span=(cm.mean_rlen-width+1)*std::pow(1.-substitution(cm),width);
        const double phi=cm.phi_depth;
        const double mu_d=cm.expected_depth(2)*span/cm.mean_rlen, mu_h=cm.expected_depth(1)*span/cm.mean_rlen;
        const double frac_d=(1.+cm.eps_chim)*.5, frac_h=cm.eps_chim;
        const double alt_d=mu_d*frac_d, alt_h=mu_h*frac_h;
        if(!(mu_d>0. && alt_d>0. && alt_d<mu_d && mu_h>0. && alt_h>0. && alt_h<mu_h)) return;
        const double lf_d=std::log(frac_d), lf_h=std::log(frac_h);
        const double st_d=phi?std::log((1.+alt_d*phi)/(1.+mu_d*phi)):0.;
        const double st_h=phi?std::log((1.+alt_h*phi)/(1.+mu_h*phi)):0.;
        const int n=int(ref.size());
        // Once the prefix count has consumed a difference, that slot is
        // free to hold the optimal tract's start for the backward pass.
        auto& from=difference;
        double inside=-INFINITY,complete=0.;
        int depth=0,begin=-1,age=0;
        for(int i=0;i+width<=n;++i) {
            depth+=difference[i];
            from[i]=-1;
            if(!i) for(int j=0;j<width-1;++j) age=ref[j]=='N'?0:age+1;
            age=ref[i+width-1]=='N'?0:age+1;
            if(age<width){inside=-INFINITY;continue;}
            if(inside<complete-cm.junction_log_odds){inside=complete-cm.junction_log_odds;begin=i;}
            const bool hap=(cm.ploidy_at(chrom,origin+i)==1);
            double gain=depth*(hap?lf_h:lf_d);
            if(phi) gain-=(depth+1./phi)*(hap?st_h:st_d);
            else gain+=(hap?(mu_h-alt_h):(mu_d-alt_d));
            inside+=gain/span;
            if(inside>complete){complete=inside;from[i]=begin;}
        }
        for(int i=n-width;i>=0;) {
            if(from[i]<0){--i;continue;}
            int j=from[i];
            if(origin+j>=first && origin+j<last) out.emplace_back(origin+j,origin+i+width);
            i=j-1;
        }
    }
};
class Stream {
    using Row=std::vector<Read>;
    const ChannelModel& model;
    std::string chrom;
    const Occupancy odds_dip;
    const Occupancy odds_hap;
    const int k,length;
    const int64_t pad,reach;
    std::vector<Seed> pending,active;
    Copies& output;
    Depletion depletion;
    Apertures detected;

    const Occupancy& odds_at(int64_t pos0) const {
        return (model.ploidy_at(chrom, pos0) == 1) ? odds_hap : odds_dip;
    }

    void identify(const Row& rows,std::span<const Seed> seeds,
                  const std::string& genome,int64_t origin) {
        if(seeds.empty()) return;
        int h=odds_dip.width;
        struct Request { Seed seed; Census* census; size_t i; };
        std::vector<Request> asks;
        std::unordered_map<std::string_view,Census> table;
        const auto limit=origin+int64_t(genome.size());
        for(auto& s:seeds) {
            const auto& text=rows[s.read].bases;
            if(text.size()<size_t(h)) continue;
            auto left=std::max(origin,s.cut-pad),right=std::min(limit,s.cut+pad);
            auto local=std::string_view(genome).substr(left-origin,right-left);
            // When h is odd, both central windows have the same claim.
            int first=std::clamp(s.aligned-(h+1)/2,0,int(text.size())-h);
            int last=std::clamp(s.aligned-h/2,0,int(text.size())-h);
            for(int i=first;i<=last;++i) {
                auto key=std::string_view(text).substr(i,h);
                if(key.find('N')!=key.npos || local.find(key)!=local.npos) continue;
                auto& entry=table[key];
                asks.push_back({s,&entry,entry.queries.size()});
                entry.queries.push_back({s.cut});
            }
        }
        if(asks.empty()) return;
        auto lo=std::max(origin,asks.front().seed.cut-reach);
        auto hi=std::min(limit,asks.back().seed.cut+reach);
        // Integrate the mapped footprint over a fragment's capture
        // interval. Include clipped letters at their aligned endpoint:
        // coverage precisely at a clipped cut can be arbitrarily low.
        thread_local std::vector<int64_t> area, clipped;
        area.assign(size_t(hi-lo+1), 0);
        clipped.assign(size_t(hi-lo+1), 0);
        constexpr auto none=std::numeric_limits<size_t>::max();
        thread_local std::vector<size_t> heads, next;
        heads.assign(rows.size(), none);
        next.assign(rows.size(), none);
        size_t bases = 0;
        for(size_t j=rows.size();j-->0;) {
            const auto& r=rows[j];
            auto a=std::max(r.begin,lo),b=std::min(r.end,hi);
            if(a>=b || r.unplaced) continue;
            ++area[a-lo]; --area[b-lo];
            if(a==r.begin) clipped[a-lo]+=r.leading;
            if(b==r.end) clipped[b-lo-1]+=r.trailing;
            // Exact containment theorem: for any cut c in [r.begin-reach+1, r.end+reach),
            // an exact reference read with r.end-r.begin <= pad-reach+1 lies completely
            // inside [c-pad, c+pad), so it can never contain any key absent from local ref.
            if(r.exact && r.end-r.begin<=pad-reach+1) continue;
            if(r.quality) { next[j]=heads.at(r.molecule); heads[r.molecule]=j; bases+=r.bases.size(); }
        }
        int64_t total=0,depth=0;
        for(size_t j=0;j<area.size();++j) {
            depth+=area[j]; area[j]=total;
            total+=depth+clipped[j];
        }
        Incidence queries(table, size_t(h), bases);
        for(auto i:heads) for(size_t id=i;id!=none;id=next[id]) {
            const auto& r=rows[id];
            queries.scan(r.bases,[&](size_t,Census& v){
                v.vote(r.molecule,r.begin-reach+1,r.end+reach);
            });
        }
        for(auto& [word,entry]:table) entry.finish();
        for(auto& q:asks) {
            auto a=std::max(lo,q.seed.cut-reach),b=std::min(hi,q.seed.cut+reach);
            double d=double(area[b-lo]-area[a-lo])/(b-a);
            if(odds_at(q.seed.cut).marker(q.census->queries[q.i].delta,d)) active.push_back(q.seed);
        }
    }
    void reconstruct(const Row& rows,std::span<const Seed> seeds,
                     const std::string& genome,int64_t origin) {
        int64_t a=seeds.front().cut,b=seeds.back().cut;
        if(model.is_paired) detected.emplace_back(a,b);
        auto lo=std::max(origin,a-pad),hi=std::min(origin+int64_t(genome.size()),b+pad);
        std::vector<size_t> ids;
        for(size_t i=0;i<rows.size() && rows[i].begin<b+reach;++i)
            if(rows[i].end>a-reach) ids.push_back(i);
        std::sort(ids.begin(),ids.end(),[&](size_t i,size_t j){return rows[i].molecule<rows[j].molecule;});
        auto local=std::string_view(genome).substr(lo-origin,hi-lo);
        auto walks=assemble(rows,ids,seeds,local,k,length);
        if(walks.empty()) return;
        auto proposals=Projection(genome,origin,lo,hi).project(walks,k,model.junction_log_odds);
        if(!proposals.empty()) nominate(odds_at(std::midpoint(a,b)),proposals,genome,origin,lo,hi,rows,ids,output);
    }
public:
    Stream(const ChannelModel& cm,std::string chrom_name,Copies& out,
           std::int64_t origin=0,std::string_view reference={})
        : model(cm),chrom(std::move(chrom_name)),odds_dip(cm,false),odds_hap(cm,true),k(word_size(cm)),length(int(std::round(cm.mean_rlen))),
          pad(halo(cm)),reach(std::min<int64_t>(pad,int64_t(std::ceil(std::max(cm.mean_rlen,cm.ins_mean))))),
          output(out),depletion(cm,origin,reference) {}

    Apertures apertures(std::int64_t first,std::int64_t last) && {
        depletion.finish(model,chrom,first,last,detected);
        return std::move(detected);
    }

    // These centers are for *paired* fragment extension. Unplaced mates
    // are already present in the library, in both possible orientations.
    void mark(const bam1_t* b,const Read& read,size_t rid,int64_t lo,int64_t hi,
              const std::string& genome,int64_t origin) {
        const auto& x=b->core;
        depletion.observe(b,read);
        if(!(x.flag&BAM_FPAIRED) || x.qual<min_mapq || read.exact || x.l_qseq<2*k) return;
        const int n=x.l_qseq;
        auto put=[&](int64_t p,int index){
            if(p<lo || p>=hi) return;
            int center=std::clamp(index,k,n-k);
            pending.push_back({p,rid,center,n-center});
        };
        if(read.leading>=min_clip) put(read.begin,read.leading);
        if(read.trailing>=min_clip) put(read.end,n-read.trailing);
        int64_t p=x.pos;
        int q=0,first=n,last=0;
        int64_t a=x.pos,z=x.pos,distance=0;
        auto note=[&](int64_t left,int64_t right,int start,int end){
            if(start<first) { first=start; a=left; }
            if(end>=last) { last=end; z=right; }
        };
        const auto* cigar=bam_get_cigar(b);
        for(uint32_t t=0;t<x.n_cigar;++t) {
            int op=bam_cigar_op(cigar[t]),w=bam_cigar_oplen(cigar[t]);
            bool query=bam_cigar_type(op)&1,reference=bam_cigar_type(op)&2;
            if(query && w>n-q) throw std::runtime_error("Invalid fragment CIGAR length");
            if(op==BAM_CINS || op==BAM_CDEL) {
                int64_t end=p+(reference?w:0);
                int stop=q+(query?w:0);
                note(p,end,q,stop); distance+=w;
                if(w>=k) { put(p,q); put(end,stop); }
            } else if(query && reference) {
                for(int j=0;j<w;++j) if(p+j>=origin && p+j-origin<int64_t(genome.size()) &&
                    genome[p+j-origin]!=read.bases[q+j]) {
                    note(p+j,p+j+1,q+j,q+j+1); ++distance;
                }
            }
            if(query) q+=w;
            if(reference) p+=w;
        }
        // A disrupted alignment can hide the breakpoint in several small
        // gaps and substitutions. Use its binomial deviance, not a fixed
        // mismatch count, to nominate the center of the disrupted tract.
        double y=std::min<int64_t>(n,distance), e=model.total_err_rate;
        if(first<=last && y>n*e && e>0. && e<1.) {
            double ll=y*std::log(y/(n*e));
            if(y<n) ll+=(n-y)*std::log((n-y)/(n*(1.-e)));
            if(ll>model.junction_log_odds) {
                put(std::midpoint(a,z),std::midpoint(first,last));
                put(std::midpoint(z,a),std::midpoint(last,first));
            }
        }
    }
    int64_t flush(const Row& rows,const std::string& ref,int64_t origin,int64_t before) {
        // All hits for a cut p have arrived at p+reach. Its connected
        // component is final only when the next reach has arrived too.
        auto frontier=before-reach;
        auto less=[](const Seed& a,const Seed& b){
            return std::tie(a.cut,a.read,a.aligned)<std::tie(b.cut,b.read,b.aligned);
        };
        if(!pending.empty()) {
            std::sort(pending.begin(),pending.end(),less);
            auto end=std::upper_bound(pending.begin(),pending.end(),frontier,
                         [](int64_t cut,const Seed& p){return cut<p.cut;});
            auto unique=std::unique(pending.begin(),end,[](auto& a,auto& b){
                return a.cut==b.cut && a.read==b.read && a.aligned==b.aligned;
            });
            identify(rows,{pending.begin(),unique},ref,origin);
            pending.erase(pending.begin(),end);
        }
        size_t i=0;
        while(i<active.size()) {
            size_t j=i+1;
            // A group has a common reference aperture precisely while
            // the span of its centers is at most two reference radii.
            while(j<active.size() && active[j].cut-active[j-1].cut<=reach &&
                  active[j].cut-active[i].cut<=2*pad) ++j;
            if(j==active.size() && active[j-1].cut+reach>frontier) break;
            reconstruct(rows,{active.data()+i,j-i},ref,origin);
            i=j;
        }
        active.erase(active.begin(),active.begin()+i);
        int64_t first=before;
        if(!pending.empty()) first=std::min(first,pending.front().cut);
        if(!active.empty()) first=std::min(first,active.front().cut);
        return first-reach;
    }
    void remap(std::span<const size_t> ids) {
        for(auto* list:{&pending,&active}) for(auto& q:*list) {
            q.read=ids[q.read];
            if(q.read==std::numeric_limits<size_t>::max())
                throw std::logic_error("Missing fragment center");
        }
    }
};

}  // namespace chiasm::junction::fragment
