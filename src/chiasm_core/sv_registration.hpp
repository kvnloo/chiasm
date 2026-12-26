#pragma once
#include "sv_paths.hpp"
#include "sv_tract.hpp"
#include "sv_homolog.hpp"

namespace chiasm::junction::homolog {

struct Registration {
    Edit change;
    std::int64_t block=0;
    int phase=0;
    std::array<double,3> mass{};
    std::array<double,2> alt{};
    double reference=0;
};
// Profile out the sequence context around a single change. A non-carrier
// is either the other observed copy or a carrying copy with just this edit
// reversed. Retaining all other edits is important in compound repeats.
struct Contrast {
    int present=std::numeric_limits<int>::max();
    int absent=std::numeric_limits<int>::max();
};
inline Registration genotype(const Edit& edit,const Sample& data,
                             const std::vector<Contrast>& table,double error,
                             double log_odds,bool haploid) {
    const double ratio=error/(3.*(1.-error));
    Registration result; result.change=edit;
    std::array<long double,4> ll{};
    for(size_t i=0;i<data.molecules();++i) {
        std::array<double,4> like{};
        std::array<double,2> strand{};
        for(size_t j=data.offsets[i];j<data.offsets[i+1];++j) {
            const Part& x=data.observations[j];
            auto [a,b]=table[x.word];
            const int floor=std::min(a,b);
            // A common normalization cancels in all genotype likelihood
            // ratios. Each resolved mismatch costs log((1-e)/(e/3)).
            auto probability=[&](int d){
                return x.share*(x.noise+(1.-x.noise)*std::pow(ratio,d-floor));
            };
            const double alt=probability(a),ref=probability(b);
            like[0]+=ref;
            like[1]+=x.phase*alt+(1.-x.phase)*ref;
            like[2]+=x.phase*ref+(1.-x.phase)*alt;
            like[3]+=alt;
            if (alt>ref) strand[x.strand]+=alt-ref;
        }
        // The signed contrast is the posterior excess under equal allele
        // odds. A tie carries no assignment mass. Opposing mates cancel.
        double delta=(like[3]-like[0])/(like[3]+like[0]);
        if(delta>0) {
            double total=strand[0]+strand[1];
            for(int s:{0,1}) result.alt[s]+=delta*(strand[s]/total);
        } else result.reference-=delta;
        for(size_t g=0;g<ll.size();++g) ll[g]+=std::log(like[g]);
    }
    result.mass[0]=double(ll[0])+log_odds;
    if(haploid) {
        result.mass[1]=-std::numeric_limits<double>::infinity();
        result.mass[2]=double(ll[3]);
    } else {
        // Conditional on non-reference, equal prior mass for the two
        // possible dosages, then equal orientation odds within dose one.
        result.mass[1]=log_sum_exp(double(ll[1]),double(ll[2]))-2.*std::log(2.);
        result.mass[2]=double(ll[3])-std::log(2.);
        result.block=data.block;
        result.phase=(ll[1]>ll[2])-(ll[2]>ll[1]);
    }
    return result;
}

// Produce a deterministic chart for the alignment tie order. The
// output steps are transformed back to forward genomic coordinates.
inline std::vector<tract::Step> gaps(const std::string& ref,const std::string& copy) {
    if(ref==copy) return {};
    auto a=edit::reflect(ref);
    bool reverse=a<ref || (a==ref && edit::reflect(copy)<copy);
    if (!reverse) return tract::gaps(ref,copy);
    auto steps=tract::gaps(a,edit::reflect(copy));
    std::reverse(steps.begin(),steps.end());
    for(auto& [x,y,d]:steps) {
        x=int(ref.size())-x-std::max(0,-d);
        y=int(copy.size())-y-std::max(0,d);
    }
    return steps;
}


struct Block {
    int i,j;    // cuts on the reference and inferred copy
    int ref,alt; // characters to consume on each
};

// In a single unanchored tract, can structural gaps alone spell every
// letter? After matching j letters of the shorter side, h is the number
// skipped in the longer side *beyond* the mandatory initial gap. Staying
// at h continues a match. From the least reachable h we can jump to any
// offset at least min_size further on. Reserve a final gap too: both ends
// differ after trimming, so neither terminal gap can be empty.
inline bool structural_tiling(std::string_view large,std::string_view small) {
    const size_t skip=min_size;
    if(large.size()-small.size()<2*skip) return false;
    const size_t n=large.size()-small.size()-2*skip+1;
    std::vector<unsigned char> reach(n);
    size_t first=0;
    for(size_t j=0;j<small.size();++j) {
        const size_t jump=j ? first+skip : 0;
        first=n;
        for(size_t h=0;h<n;++h) {
            reach[h]=(reach[h] || h>=jump) && large[skip+j+h]==small[j];
            if(reach[h] && h<first) first=h;
        }
        if(first==n) return false;
    }
    return true;
}

// The survey needs a full exact word on each side to resolve separate
// tracts. If the entire retained sequence is shorter than one such word,
// a split cannot be anchored. When structural edits alone explain it,
// report their literal joint allele. Keeping just the long gaps of an
// alignment here could discard the retained sequence as a small indel.
inline std::vector<Block> blocks(const std::string& ref,const std::string& copy,int k) {
    if(ref==copy) return {};
    auto [lo,r,s]=tract::core(ref,copy);
    auto [small,large]=r.size()<s.size()?std::pair(r,s):std::pair(s,r);
    if(!small.empty() && small.size()<size_t(k) &&
       small.find('N')==std::string_view::npos && structural_tiling(large,small))
        return {{lo,lo,int(r.size()),int(s.size())}};
    std::vector<Block> out;
    for(auto [i,j,d]:gaps(ref,copy))
        if(std::abs(d)>=min_size) out.push_back({i,j,std::max(0,-d),std::max(0,d)});
    return out;
}

template<class Normalize>
std::vector<Registration> project(const Sample& data,const std::vector<std::string>& copies,
                                   const std::string& ref,std::int64_t start,int k,
                                   double error,double log_odds,Normalize normalize) {
    // The two inferred homologs may have identical spelling. Profile
    // each distinct sequence once: all downstream operations over them
    // take minima. Keep the original ploidy and every template in the
    // physical likelihood, including when the two minima coincide.
    const size_t unique=copies.size()==2 && copies[0]==copies[1]?1:copies.size();
    using Steps=std::vector<Block>;
    std::map<Edit,std::array<Steps,2>> changes;
    for(size_t i=0;i<unique;++i) {
        auto& s=copies[i];
        for(auto step:blocks(ref,s,k)) {
            auto [x,y,d,h]=step;
            Edit t{start+x,start+x,d,s.substr(y,h)};
            // A trimmed replacement cannot rotate: its last letters differ.
            if(!d || !h) normalize(t);
            changes[t][i].push_back(step);
        }
    }
    std::vector<Registration> result;
    if(changes.empty()) return result;
    // Distances are profiled, not averaged. Query candidates in order of
    // the admissible length bound. A skipped distance either cannot lower
    // its own minimum or contributes less than the mapping-error floor
    // times squared machine precision on every affected template. In the
    // latter case adding it to the floor rounds back to the same double.
    const double ratio=error/(3.*(1.-error));
    double noise=1.;
    for(const Part& p:data.observations) noise=std::min(noise,p.noise);
    auto horizon=std::numeric_limits<int>::max();
    if(noise>=std::numeric_limits<double>::min() && ratio>0 && ratio<1.) {
        const double log_floor=std::log(noise)+2.*std::log(std::numeric_limits<double>::epsilon());
        horizon=int(std::min<double>(horizon,std::ceil(log_floor/std::log(ratio))));
    }
    auto distance=[&](std::string_view q,std::string_view s,int stop) {
        size_t a=0,b=0,n=std::min(q.size(),s.size());
        while(a<n && q[a]==s[a]) ++a;
        while(a+b<n && q[q.size()-1-b]==s[s.size()-1-b]) ++b;
        q=q.substr(a,q.size()-a-b);s=s.substr(a,s.size()-a-b);
        // Global edit distance is symmetric. Advance fewer columns when
        // the lengths differ; only the scalar optimum is used here.
        if(s.size()>q.size())std::swap(s,q);
        if(s.empty())return int(q.size());
        return edit::Rows(q).align(s,edit::radius(q.size(),s.size(),error),nullptr,stop);
    };
    std::vector<std::array<int,2>> known(data.words.size(),{-1,-1});
    for(const auto& [change,carriers]:changes) {
        std::vector<Contrast> table(data.words.size());
        std::array<std::string,2> restored;
        for(size_t i=0;i<unique;++i) {
            const auto& runs=carriers[i];
            if(runs.empty()) continue;
            restored[i]=copies[i];
            for(auto it=runs.rbegin();it!=runs.rend();++it) {
                auto [x,y,d,h]=*it;
                restored[i].replace(y,h,ref,x,d);
            }
        }
        for(size_t j=0;j<table.size();++j) {
            const auto& q=data.words[j];
            auto& costs=table[j];
            struct Target { int lower; std::string_view copy; int* best; int* cache; };
            std::array<Target,4> order;
            size_t count=0;
            auto visit=[&](const std::string& s,int& cost,int* cache) {
                if(cache && *cache>=0){cost=std::min(cost,*cache);return;}
                int lower=int(std::max(q.size(),s.size())-std::min(q.size(),s.size()));
                size_t k=count++;
                while(k && order[k-1].lower>lower){order[k]=order[k-1];--k;}
                order[k]={lower,s,&cost,cache};
            };
            for(size_t i=0;i<unique;++i) {
                bool carries=!carriers[i].empty();
                visit(copies[i],carries?costs.present:costs.absent,&known[j][i]);
                if(carries)visit(restored[i],costs.absent,nullptr);
            }
            for(size_t k=0;k<count;++k) {
                const auto& t=order[k];
                if(t.lower-std::min(costs.present,costs.absent)>=horizon) break;
                if(t.lower>=*t.best) continue;
                // The same bound applies *inside* the edit calculation.
                // Above it the probability already rounds to the floor.
                // A truncated value must never enter the cross-event cache.
                int stop=*t.best;
                const int low=std::min(costs.present,costs.absent);
                if(stop-low>horizon) stop=low+horizon;
                int d=distance(q,t.copy,stop);
                if(d<stop) {
                    *t.best=d;
                    if(t.cache)*t.cache=d;
                }
            }
        }
        result.push_back(genotype(change,data,table,error,log_odds,copies.size()==1));
    }
    return result;
}
} // namespace chiasm::junction::homolog
