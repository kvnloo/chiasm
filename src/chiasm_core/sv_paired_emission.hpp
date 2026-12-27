#pragma once
#include "sv_placement.hpp"

namespace chiasm::junction::fragment {

// A molecule is one draw, even when both of its ends are sequenced.
// The mapped end orients an unplaced mate. Without a local placement of
// either end, there is no information about this region.
class Templates {
public:

    // The sequence outside the chart is nuisance sequence, not known
    // to equal the reference. An alignment wholly in a common flank
    // supplies a possible origin there on every proposed chromosome.
    // Use the physical outer endpoint: a small indel can change the
    // projected length of an end but not this fragment endpoint.
    struct Origin {
        std::int64_t offset=0;
        bool right=false;
        double probability=0.;
        static Origin flank(const bam1_t* read,std::int64_t lo,std::int64_t hi,
                            std::int64_t first,std::int64_t last) {
            const auto& c=read->core;
            if(!c.qual || (c.flag&BAM_FUNMAP) || !c.n_cigar) return {};
            const auto end=bam_endpos(read);
            const bool right=c.pos>=last;
            if(!right && end>first) return {};
            const auto* cigar=bam_get_cigar(read);
            for(std::uint32_t j=0;j<c.n_cigar;++j) {
                const auto op=bam_cigar_op(cigar[j]);
                if(op==BAM_CINS || op==BAM_CDEL) {
                    if(bam_cigar_oplen(cigar[j])>=min_size) return {};
                } else if(op!=BAM_CMATCH && op!=BAM_CEQUAL && op!=BAM_CDIFF && op!=BAM_CPAD) return {};
            }
            const auto start=(c.flag&BAM_FREVERSE)?end-c.l_qseq:c.pos;
            return {start-(right?hi:lo),right,1.-std::pow(10.,-.1*c.qual)};
        }
    };
    struct End {
        std::string bases;
        int quality;
        bool reverse,missing;
        Origin origin;
    };
    struct Pair { int a,b; };
    std::vector<End> reads;
    std::vector<Pair> groups;
private:
    std::vector<std::vector<End>> by_id;
public:
    void add(std::string seq,size_t id,int quality,bool reverse,bool missing,Origin origin) {
        if(id>=by_id.size()) by_id.resize(id+1);
        by_id[id].push_back({std::move(seq),quality,reverse,missing,origin});
    }
    void finish() {
        for(auto& g:by_id) {
            if(g.empty() || g.size()>2) continue; // conflicting primary records
            if(std::none_of(g.begin(),g.end(),[](const End& x){return !x.missing && x.quality;})) continue;
            if(g.size()==2) {
                if(g.front().missing) std::swap(g.front(),g.back());
                auto& mate=g.back();
                if(mate.missing && mate.reverse==g.front().reverse) {
                    reverse_complement(mate.bases);
                    mate.reverse=!mate.reverse;
                }
                if(g.front().reverse && !mate.reverse) std::swap(g.front(),g.back());
            }
            const int i=int(reads.size());
            groups.push_back({i,g.size()==2?i+1:-1});
            for(auto& x:g) reads.push_back(std::move(x));
        }
        by_id.clear();
    }
};

// A mismatch in a prefix is also a mismatch of the whole read. Filter
// all distinct starts with two words of each bit plane before the full
// Packed comparison. This changes only throughput, never the distance.
struct Prefixes {
    struct Bits { std::uint64_t lo=0,hi=0; };
    struct Block { Bits bits; std::uint64_t mask=0; };
    struct Word { Bits a,b; };
    std::vector<Word> prefix;
    std::vector<int> hits;
    static Block encode(std::string_view s,size_t start) {
        Block q;
        for(size_t i=start;i<std::min(s.size(),start+64);++i) {
            const int c=base2idx(s[i]);
            if(c<0) continue;
            const auto bit=std::uint64_t(1)<<(i-start);
            q.mask|=bit;
            if(c&1) q.bits.lo|=bit;
            if(c&2) q.bits.hi|=bit;
        }
        return q;
    }
    void add(const Packed& text,size_t start) {
        auto [a,b]=text.planes(start);
        auto [c,d]=text.planes(start+64);
        // The query's masks ignore all letters outside its own length.
        prefix.push_back({{a,b},{c,d}});
    }
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((always_inline))
#endif
    static inline void scan(const Word* w,size_t n,Block a,Block b,int bound,std::vector<int>& out) {
        for(size_t i=0;i<n;++i) {
            auto x=((w[i].a.lo^a.bits.lo)|(w[i].a.hi^a.bits.hi))&a.mask;
            auto y=((w[i].b.lo^b.bits.lo)|(w[i].b.hi^b.bits.hi))&b.mask;
            if(std::popcount(x)+std::popcount(y)<=bound) out.push_back(int(i));
        }
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("popcnt")))
    static void fast(const Word* w,size_t n,Block a,Block b,int bound,std::vector<int>& out) {
        scan(w,n,a,b,bound,out);
    }
#endif
    void select(std::string_view s,int bound) {
        hits.clear();
        const auto a=encode(s,0),b=encode(s,64);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("popcnt")) return fast(prefix.data(),prefix.size(),a,b,bound,hits);
#endif
        scan(prefix.data(),prefix.size(),a,b,bound,hits);
    }
};
// Probability that an observed mismatch count was generated by the
// calibrated substitution channel rather than a contaminating read.
// Under the channel the count is beta-binomial. With no information
// about the mismatching fraction, integrating a uniform fraction gives
// a uniform count on 0..n. The two priors come from the chimera rate.
struct Reliability {
    std::vector<double> value;
    int last=-1;
    Reliability(const ChannelModel& cm,int n,int strand,double noise,double tolerance) {
        const double k=cm.kappa_sub[strand],a=k*cm.e_sub_mean[strand],b=k-a;
        double p=1.;
        for(int j=0;j<n;++j) p*=(b+j)/(k+j);
        for(int j=0;j<=n;++j) {
            const double signal=(n+1.)*p;
            value.push_back(signal/(signal+noise));
            if(value.back()>=tolerance) last=j;
            if(j!=n) p*=double(n-j)/(j+1)*(a+j)/(b+n-1-j);
        }
    }
};

// All copies on the chart share a dictionary of equal read-length words.
// Compare each word once; retain the list of its occurrences on each copy.
// An equally good start elsewhere on the molecule still contributes its
// full probability, including in a tandem repeat.
class Placements {
    struct Witness { int read; double weight; };
    struct Location { int start; size_t word; };
    struct Hit { int read,distance; };
    struct Column { int copy,start; std::vector<Hit> hits; };
    std::vector<std::vector<Witness>> found;
    std::vector<std::vector<Location>> locations;
    std::vector<int> best;
    const ChannelModel& model;
    const double noise,ratio,tolerance;
    const int padding;
    void scan(const std::vector<std::string>& paths,const std::vector<Packed>& packed,
              const Templates& data,int n,const std::vector<int>& batch) {
        std::vector<std::vector<int>> index(paths.size());
        std::vector<Column> distinct;
        Prefixes filter;
        {
            std::unordered_map<std::string_view,int> where;
            for(int i=0;i<int(paths.size());++i) {
                const std::string_view s=paths[i];
                int last=-1;
                auto& words=index[i];
                words.reserve(s.size());
                for(int j=0;j<int(s.size());++j) {
                    if(base2idx(s[j])<0) last=j;
                    if(j+1<n) continue;
                    const int x=j-n+1;
                    if(x<=last) { words.push_back(-1); continue; }
                    auto word=s.substr(x,n);
                    auto [it,fresh]=where.try_emplace(word,int(distinct.size()));
                    if(fresh) {
                        distinct.push_back({i,x,{}});
                        filter.add(packed[i],x);
                    } else {
                        // The first occurrence already has the same complete
                        // word. Every further equal letter certifies another
                        // equal word, including overlaps in the same copy.
                        // Consume the old indices in forward order: each is
                        // available strictly before its possible reuse.
                        const auto& source=distinct[it->second];
                        const auto& text=paths[source.copy];
                        const auto& old=index[source.copy];
                        int pos=source.start;
                        words.push_back(it->second);
                        while(j+1<int(s.size()) && pos+n<int(text.size()) &&
                              s[j+1]==text[pos+n] && base2idx(s[j+1])>=0) {
                            ++j;
                            words.push_back(old[++pos]);
                        }
                        continue;
                    }
                    words.push_back(it->second);
                }
            }
        }
        std::map<std::pair<int,int>,Reliability> table;
        for(int t:batch) {
            const auto& r=data.reads[t];
            Probe query(r.bases);
            if(!query.known) continue;
            auto key=std::make_pair(int(query.known),int(r.reverse));
            const auto& law=table.try_emplace(key,model,key.first,key.second,noise,tolerance).first->second;
            int bound=law.last;
            filter.select(r.bases,bound);
            for(int j:filter.hits) {
                auto& u=distinct[j];
                const int d=packed[u.copy].distance(query,u.start,bound);
                if(d<0) continue;
                if(d<best[t]) { best[t]=d; bound=std::min(bound,d+padding); }
                u.hits.push_back({t,d});
            }
            if(best[t]<=law.last) confidence[t]=law.value[best[t]];
        }
        std::vector<size_t> id(distinct.size());
        for(size_t j=0;j<distinct.size();++j) {
            id[j]=found.size();
            std::vector<Witness> hits;
            for(auto [q,d]:distinct[j].hits) if(d-best[q]<=padding)
                hits.push_back({q,std::pow(ratio,d-best[q])});
            if(hits.empty()) id[j]=SIZE_MAX;
            else found.push_back(std::move(hits));
        }
        for(size_t i=0;i<paths.size();++i) {
            for(int p=0;p<int(index[i].size());++p) {
                const int word=index[i][p];
                if(word>=0 && id[word]!=SIZE_MAX) locations[i].push_back({p,id[word]});
            }
        }
    }
public:
    std::vector<double> confidence;
    struct Start { std::int64_t offset; double weight; };
    using Rows=std::vector<std::vector<Start>>;
    Placements(const ChannelModel& cm,const Templates& reads,
               const std::vector<std::string>& paths,double width,double background)
        : locations(paths.size()),best(reads.reads.size(),std::numeric_limits<int>::max()),
          model(cm),noise(background),ratio(substitution(cm)/(3.*(1.-substitution(cm)))),
          // There are at most width^2 placements of a pair. An omitted
          // arm or tail can alter the total by less than roundoff in the
          // background. No fixed mismatch or seeding threshold is used.
          tolerance(std::numeric_limits<double>::epsilon()*noise/(width*width)),
          padding(int(std::ceil(std::log(tolerance)/std::log(ratio)))),confidence(best.size()) {
        const size_t min_length=2*word_size(cm);
        std::map<int,std::vector<int>> groups;
        for(int i=0;i<int(best.size());++i) {
            const size_t n=reads.reads[i].bases.size();
            if(n>=min_length && double(n)<=width) groups[int(n)].push_back(i);
        }
        std::vector<Packed> text;
        text.reserve(paths.size());
        for(const auto& s:paths) text.emplace_back(s);
        for(const auto& [n,batch]:groups) scan(paths,text,reads,n,batch);
    }
    void unpack(int i,Rows& rows) const {
        for(auto& row:rows) row.clear();
        for(auto [p,id]:locations[i]) for(auto [q,w]:found[id]) rows[q].push_back({p,w});
    }
};

struct Measurements {
    // Each column corresponds to one physical template. A missing or
    // displaced arm is marginalized, not taken as evidence against the
    // entire chromosome. Both ends must use compatible orientations.
    struct Draw {
        int a,b;
        double left,right,both;
    };
    std::vector<std::vector<double>> mass;
    std::vector<double> background,strand,offset;
    double precision=std::numeric_limits<double>::infinity();

    Measurements(const ChannelModel& cm,const Templates& data,const std::vector<std::string>& paths) {
        size_t width=1;
        for(const auto& s:paths) width=std::max(width,s.size());
        const double noise=cm.eps_chim/(1.-cm.eps_chim);
        Placements table(cm,data,paths,double(width),noise);
        std::vector<Draw> draws;
        for(auto [a,b]:data.groups) {
            const auto& x=data.reads[a];
            const double f=table.confidence[a],g=b<0?0.:table.confidence[b];
            if(!f && !g) continue;
            const bool facing=b>=0 && x.reverse!=data.reads[b].reverse;
            const double both=facing?f*g:0.;
            // On a same-strand pair at least one observed read has to
            // be displaced. Give it the same one-end observation law.
            draws.push_back({a,b,f*(1.-g),g*(1.-f),both});
            const auto q=std::max(x.quality,b<0?0:data.reads[b].quality);
            background.push_back(2.*(std::pow(10.,-.1*q)+noise+(1.-f)*(1.-g)));
            strand.push_back(facing?.5:double(x.reverse));
        }
        std::vector<double> density(width+1);
        const auto probability=[&](std::int64_t d){
            const double z=(d-cm.ins_mean)/cm.ins_sd;
            return std::exp(-.5*z*z);
        };
        for(size_t d=1;d<=width;++d) density[d]=probability(d);
        Placements::Rows hits(data.reads.size());
        std::vector<double> peak(draws.size());
        mass.assign(paths.size(),std::vector<double>(draws.size()));
        for(int i=0;i<int(paths.size());++i) {
            table.unpack(i,hits);
            // Profile the unknown letters at an end's observed flank
            // origin. Conditional on a correct alignment they can fit
            // as well as the best placement. Otherwise keep the ordinary
            // channel. This replaces one possible origin; it does not
            // add a second copy of its probability or a second vote.
            for(size_t r=0;r<data.reads.size();++r) {
                const auto& anchor=data.reads[r].origin;
                if(!anchor.probability) continue;
                const auto x=anchor.offset+(anchor.right?std::int64_t(paths[i].size()):0);
                auto& h=hits[r];
                auto it=std::find_if(h.begin(),h.end(),[&](const auto& u){return u.offset==x;});
                if(it==h.end()) h.push_back({x,anchor.probability});
                else it->weight+=anchor.probability*(1.-it->weight);
            }
            for(size_t j=0;j<draws.size();++j) {
                auto [a,b,left,right,both]=draws[j];
                double p=0.;
                if(left) for(const auto& t:hits[a]) p+=t.weight*left;
                if(right) for(const auto& t:hits[b]) p+=t.weight*right;
                if(both) {
                    const int n=int(data.reads[b].bases.size());
                    for(auto u:hits[a]) for(auto v:hits[b]) {
                        const std::int64_t span=v.offset+n-u.offset;
                        if(span>0) p+=u.weight*both*v.weight*(
                            span<std::int64_t(density.size())?density[span]:probability(span));
                    }
                }
                mass[i][j]=p;
                peak[j]=std::max(peak[j],p);
            }
        }
        // For each chromosome length, the available starts of a complete
        // pair change. The reference posterior on their common rate is
        // Gamma(shape + expected local pairs, rate + available starts).
        // The log density ratio on two proposed lengths is its log MGF.
        double count=0.;
        for(size_t j=0;j<draws.size();++j) if(draws[j].b>=0)
            count+=peak[j]/(peak[j]+background[j]*.5);
        const auto exposure=[&](const auto& s) { return std::max(0.,double(s.size())-cm.ins_mean+1.); };
        const double base=exposure(paths.front());
        double rate=cm.median_depth/(4.*cm.mean_rlen);
        if(cm.phi_depth>0.) {
            const double shape=1./cm.phi_depth;
            precision=shape+count;
            rate=precision/(shape/rate+2.*base);
        }
        // Exact observable complete-pair exposure: a pair spanning [p, p + ins_mean) on path s
        // appears as a locally-mapped complete pair (draws[j].b >= 0) iff BOTH its left and right
        // reads contain at least one local-reference word from paths[0]. Identical to exposure(s)
        // on deletions and local tandem repeats; eliminates spurious missing-pair penalties on novel
        // or dispersed (Alu/SVA/LINE) insertions whose interior reads map outside [lo, hi).
        const int kw = word_size(cm);
        const int rlen = std::max(kw, int(std::llround(cm.mean_rlen)));
        const int ispan = std::max(rlen, int(std::llround(cm.ins_mean)));
        std::unordered_set<std::string_view> ref_words;
        const std::string_view ref0 = paths.front();
        if (int(ref0.size()) >= kw) {
            ref_words.reserve(ref0.size());
            for (size_t p = 0; p + size_t(kw) <= ref0.size(); ++p) ref_words.insert(ref0.substr(p, size_t(kw)));
        }
        auto obs_exposure = [&](const std::string& s) -> double {
            const double raw = exposure(s);
            if (s.size() <= ref0.size() || int(s.size()) < ispan || ref_words.empty()) return raw;
            const int n = int(s.size());
            // Prefix sum of local-reference word hits in s
            std::vector<int> pref(n + 1, 0);
            for (int p = 0; p + kw <= n; ++p)
                pref[p + 1] = pref[p] + (ref_words.count(std::string_view(s).substr(size_t(p), size_t(kw))) ? 1 : 0);
            for (int p = std::max(0, n - kw + 1); p < n; ++p) pref[p + 1] = pref[p];
            // A read covering [q, q + rlen) is locally mappable iff pref[q + rlen - kw + 1] - pref[q] > 0
            const int rw = rlen - kw + 1;
            int obs = 0;
            for (int p = 0; p + ispan <= n; ++p) {
                const int r1 = p, r2 = p + ispan - rlen;
                if (pref[r1 + rw] > pref[r1] && pref[r2 + rw] > pref[r2]) ++obs;
            }
            return double(obs);
        };
        const double base_obs = obs_exposure(paths.front());
        for(const auto& s:paths) offset.push_back(rate*(base_obs - obs_exposure(s)));
    }
    double exposure(double shift) const {
        if(!std::isfinite(precision)) return shift;
        return -precision*std::log1p(-shift/precision);
    }
};
}  // namespace chiasm::junction::fragment
