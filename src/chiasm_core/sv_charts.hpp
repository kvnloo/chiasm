#pragma once
#include "sv_bridge.hpp"

namespace chiasm::junction::fragment {

// Every discovery route supplies a *spelling*, not another vote. Keep
// all equally valid positions in a tandem array. Two views of the same
// change can differ at the left and right ends simply by sliding it.
struct Spelling {
    std::int64_t first=0,last=0;
    Walks alleles;
    bool structural=false;

    // A deletion and an insertion can almost cancel in net length. Such
    // a spelling must join the structural component, not be copied as an
    // ordinary background into several independent fits. Either alignment
    // direction can supply the canonical tie order after flanks are added.
    static bool contains_change(std::string_view ref,std::string_view copy) {
        const auto core=tract::core(ref,copy);
        auto a=core.ref,b=core.copy;
        if(a.size()>b.size()) std::swap(a,b);
        if(b.size()<min_size) return false;
        int d=int(b.size()-a.size());
        if(d>=min_size) return true;
        // A long gap consumes at least min_size letters on one side and
        // min_size-d on the other. A single affine gap is no dearer than
        // a partition of it. Even matching every remaining letter cannot
        // beat this upper bound. Compare to a concrete one-gap alignment.
        using Law=tract::Convention;
        const auto high=std::int64_t(b.size()-min_size)*Law::hit+
                        Law::gap(min_size)+Law::gap(min_size-d);
        auto pair=[](char x,char y){return (x=='N'||y=='N')?0:x==y?Law::hit:Law::miss;};
        std::int64_t score=Law::gap(d);
        for(size_t i=0;i<a.size();++i) score+=pair(a[i],b[i+d]);
        if(score>high) return false;
        for(size_t i=0;i<a.size();++i) {
            score+=pair(a[i],b[i])-pair(a[i],b[i+d]);
            if(score>high) return false;
        }
        auto large=[](const auto& steps){
            for(auto s:steps) if(std::abs(s.length)>=min_size) return true;
            return false;
        };
        return large(tract::gaps(ref,copy)) ||
               large(tract::gaps(edit::reflect(std::string(ref)),edit::reflect(std::string(copy))));
    }

    static Spelling registered(const Edit& e,std::string_view ref) {
        Spelling w;
        w.first=e.start;
        w.last=e.right+e.removed;
        std::string text=e.inserted;
        text+=ref.substr(e.removed);
        w.structural=contains_change(ref,text);
        w.alleles.emplace(std::move(text),0.);
        return w;
    }
    static Spelling anchored(std::int64_t start,std::string_view ref,Walks walks) {
        Spelling w;
        size_t a=ref.size(),b=ref.size();
        for(const auto& [s,cost]:walks) {
            if(s==ref) continue;
            const size_t n=std::min(s.size(),ref.size());
            size_t left=0,right=0;
            while(left<n && s[left]==ref[left]) ++left;
            while(right<n && s[s.size()-1-right]==ref[ref.size()-1-right]) ++right;
            a=std::min({a,left,n-right});
            b=std::min({b,right,n-left});
        }
        for(const auto& [s,cost]:walks) if(s!=ref)
            w.alleles.emplace(s.substr(a,s.size()-a-b),cost);
        for(const auto& [s,cost]:w.alleles) if(contains_change(ref.substr(a,ref.size()-a-b),s)) {
            w.structural=true;
            break;
        }
        w.first=start+a;
        w.last=start+std::int64_t(ref.size()-b);
        return w;
    }
};


// One sample-wide coordinate annotation per position, not another source
// of molecular support. Conflicting letters carry no information. The
// small-variant candidates exist before regional reporting and filters.
using Markers=std::vector<std::pair<std::int64_t,char>>;
inline std::string marked(const Markers& markers,std::int64_t first,std::string_view ref) {
    auto it=std::lower_bound(markers.begin(),markers.end(),first,
                             [](auto x,auto p){return x.first<p;});
    std::string result;
    while(it!=markers.end() && it->first<first+std::int64_t(ref.size())) {
        const auto [p,c]=*it;
        do {++it;} while(it!=markers.end() && *it==std::pair(p,c));
        if(it!=markers.end() && it->first==p) {
            while(it!=markers.end() && it->first==p) ++it;
            continue;
        }
        if(result.empty()) result=ref;
        result[p-first]=c;
    }
    return result;
}

struct Chart {
    std::int64_t first,last;
    std::vector<size_t> parts;
    size_t hypotheses=0;
    void include(const std::vector<Spelling>& w,size_t i) {
        first=std::min(first,w[i].first);
        last=std::max(last,w[i].last);
        hypotheses+=w[i].alleles.size();
        parts.push_back(i);
    }
    // Compute the connected components of the *structural* intervals.
    // Ordinary differences are local alternatives, not bridges between
    // otherwise independent events. They may belong to several charts.
    static std::vector<Chart> group(std::vector<Spelling>& w,int flank,std::int64_t length) {
        std::sort(w.begin(),w.end(),[](const auto& x,const auto& y) {
            return std::tie(x.first,x.last)<std::tie(y.first,y.last);
        });
        std::vector<Chart> out;
        std::vector<size_t> ordinary;
        for(size_t i=0;i<w.size();++i) {
            const auto& s=w[i];
            if(s.alleles.empty()) continue;
            if(!s.structural) { ordinary.push_back(i); continue; }
            // A cut needs an identifying word on each side. Unless the
            // intervening segment holds both words without overlap, two
            // registrations share an anchor and cannot be independent.
            if(out.empty() || s.first-out.back().last>=flank)
                out.push_back({s.first,s.last,{}});
            out.back().include(w,i);
        }
        size_t i=0;
        std::vector<size_t> active;
        for(auto& chart:out) {
            const auto a=chart.first,b=chart.last;
            while(i<ordinary.size() && w[ordinary[i]].first<=b) active.push_back(ordinary[i++]);
            std::erase_if(active,[&](size_t j){ return w[j].last<a; });
            for(auto j:active) chart.include(w,j);
            chart.first=std::max<std::int64_t>(0,chart.first-flank);
            chart.last=std::min(length,chart.last+flank);
        }
        return out;
    }
    std::vector<std::string> spell(const std::vector<Spelling>& w,std::string_view ref) const {
        Walks seen;
        for(auto id:parts) {
            const auto& p=w[id];
            for(const auto& [allele,cost]:p.alleles) {
                std::string sequence(ref.substr(0,p.first-first));
                sequence+=allele;
                sequence+=ref.substr(p.last-first);
                if(sequence==ref) continue;
                auto [it,fresh]=seen.try_emplace(std::move(sequence),cost);
                if(!fresh) it->second=std::min(it->second,cost);
            }
        }
        // Use the route cost only as a deterministic ordering of exact
        // ties. All molecular evidence will be recomputed from scratch.
        std::vector<std::string> paths;
        paths.reserve(1+seen.size());
        paths.emplace_back(ref);
        std::vector<Walks::iterator> order;
        for(auto it=seen.begin();it!=seen.end();++it) order.push_back(it);
        std::stable_sort(order.begin(),order.end(),[](auto a,auto b) { return a->second<b->second; });
        for(auto it:order) paths.push_back(std::move(seen.extract(it).key()));
        return paths;
    }
};

// Ordinary substitutions and small gaps can themselves distinguish two
// paths. To measure an event on one background, create that very same
// sequence with only the event erased. The presence of a structural edit
// is not inferred from the improvement over the reference alone.
struct Chromosomes {
    struct Contrast { Edit change; int carrier,erased; };
    std::vector<std::string> paths;
    std::vector<int> eligible;
    std::vector<Contrast> events;
    std::vector<std::vector<int>> by_copy;
    std::map<Edit,std::vector<int>> by_change;

    // A shared substitution distinguishes repeat copies even though the
    // reference lacks it. Keep the order and size of *all* signed gaps,
    // but register each structural gap over the aligned runs on its two
    // sides, maximizing identity to the known ordinary letters. An aligned
    // base occurs in at most two such runs, so time and storage are linear.
    static auto place(const std::string& base,const std::string& s,std::string_view target) {
        auto steps=homolog::gaps(base,s);
        if(target.empty() || target==base || steps.empty()) return steps;
        // At fixed gap lengths the affine terms are constant. Moving one
        // step right replaces the pair after a gap by the one before it.
        // This difference telescopes even when both neighboring gaps move.
        // Maximize matches, minimizing total displacement on ties. Select
        // the extremal optimum in the canonical strand for remaining ties.
        using Score=std::pair<int,std::int64_t>;
        struct Row {int first;std::vector<int> parent;};
        std::vector<Row> trace;
        std::vector<Score> prior(1),now;
        auto rc=edit::reflect(base);
        bool right=rc<base || (rc==base && edit::reflect(s)<s);
        auto take=[&](const auto& v,int a,int b){
            return v[a]>v[b] || (v[a]==v[b] && right);
        };
        int previous=0;
        for(size_t t=0;t<steps.size();++t) {
            const int x=steps[t].i,y=steps[t].j,d=steps[t].length;
            const int a=std::max(-d,0),b=std::max(d,0);
            const int left=t?steps[t-1].i+std::max(0,-steps[t-1].length):0;
            const int last=t+1==steps.size()?int(base.size()):steps[t+1].i;
            const int separate=t && x>left;
            auto known=[&](int i) {
                const int j=y+(i-x);
                return base2idx(base[i])>=0 && base2idx(base[i+a])>=0 &&
                       base2idx(s[j])>=0 && base2idx(s[j+b])>=0;
            };
            auto gain=[&](int i) {
                const int j=y+(i-x);
                return int(s[j]==target[i])-int(s[j+b]==target[i+a]);
            };
            int lo=x,hi=x,value=0;
            if(std::abs(d)>=min_size) {
                while(lo>left+separate && known(lo-1)) value-=gain(--lo);
                while(hi<last-a-(t+1<steps.size() && last>x+a) && known(hi)) ++hi;
            }
            auto& row=trace.emplace_back(Row{lo,{}});
            now.clear();
            int best=0,j=1;
            for(int i=lo;i<=hi;++i) {
                while(j<int(prior.size()) && previous+j+separate<=i) {
                    if(take(prior,j,best)) best=j;
                    ++j;
                }
                row.parent.push_back(best);
                auto [sum,shift]=prior[best];
                now.emplace_back(sum+value,shift-std::abs(i-x));
                if(i<hi) value+=gain(i);
            }
            prior.swap(now);
            previous=lo+a;
        }
        int best=0;
        for(int i=1;i<int(prior.size());++i) if(take(prior,i,best)) best=i;
        for(size_t t=steps.size();t-->0;) {
            auto& q=steps[t];
            const auto& row=trace[t];
            const int pos=row.first+best;
            q.j+=pos-q.i;
            q.i=pos;
            best=row.parent[best];
        }
        return steps;
    }

    Chromosomes(std::int64_t first,const std::vector<std::string>& copies,
                const std::string& ref,std::int64_t origin,std::string_view context={}) {
        const size_t n=copies.size();
        std::map<std::string,int> ids;
        auto add=[&](const std::string& text) {
            auto [it,fresh]=ids.try_emplace(text,int(paths.size()));
            if(fresh) paths.push_back(text);
            return it->second;
        };
        by_copy.resize(n);
        const auto& base=copies.front();
        for(const auto& s:copies) eligible.push_back(add(s));
        for(size_t t=1;t<n;++t) {
            const auto& s=copies[t];
            std::string ordinary;
            size_t from=0;
            std::vector<Contrast> part;
            for(auto [i,j,d]:place(base,s,context)) {
                if(std::abs(d)<min_size) continue;
                const int a=std::max(-d,0),b=std::max(d,0);
                Edit e{first+i,first+i,a,s.substr(j,b)};
                normalize(e,ref,origin);
                if(e.start<=origin || ref[e.start-origin-1]=='N') continue;
                std::string revert=s.substr(0,j);
                revert.append(base,i,a);
                revert.append(s,j+b);
                ordinary.append(s,from,j-from);
                ordinary.append(base,i,a);
                from=j+b;
                part.push_back({std::move(e),int(t),add(revert)});
            }
            if(part.empty()) continue;
            ordinary.append(s,from);
            eligible.push_back(add(ordinary));
            // If a repeat alignment registers the same event twice on one
            // chromosome there is no single well-defined erasure for it.
            // Retain the spelling as a competitor, never report it twice.
            std::sort(part.begin(),part.end(),[](const auto& a,const auto& b){return a.change<b.change;});
            if(std::adjacent_find(part.begin(),part.end(),[](const auto& a,const auto& b){
                return a.change==b.change;
            })!=part.end()) continue;
            for(auto& v:part) {
                int id=int(events.size());
                by_copy[t].push_back(id);
                by_change[v.change].push_back(id);
                events.push_back(std::move(v));
            }
        }
        by_copy.resize(paths.size());
        std::sort(eligible.begin(),eligible.end());
        eligible.erase(std::unique(eligible.begin(),eligible.end()),eligible.end());
    }
};
}  // namespace chiasm::junction::fragment
