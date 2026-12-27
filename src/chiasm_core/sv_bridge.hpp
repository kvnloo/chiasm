#pragma once
#include <deque>
#include <queue>
#include "sv_fragments.hpp"

namespace chiasm::junction::fragment {

// Two paths can overlap by the same word that nominated one of them.
// For a join independent of that nomination, the two disjoint ends
// must each identify their source. With D observed copies plus the
// reference, at most (D+1)(2H+1) library starts are compared to each
// query start. The independent-base probability of either accidental
// anchor is bounded by twice that product times 4^-n. Use the same
// junction odds for spurious overlaps and for losing a real overlap.
inline int overlap(const ChannelModel& cm,bool haploid) {
    const double L=cm.mean_rlen,depth=cm.median_depth/(haploid?1.:2.);
    const double starts=(1.+cm.median_depth)*(2*halo(cm)+1);
    const double logRisk=std::log(2.*starts)+cm.junction_log_odds;
    int word=1;
    while(word<=L && logRisk+std::log(L-word+1.)>word*std::log(4.)) ++word;
    const double trials=std::log(std::max(L,cm.ins_mean));
    const auto enough=[&](int k) {
        const double mean=depth*(L-k)/L*std::pow(1.-substitution(cm),k+1);
        const double f=cm.phi_depth;
        return trials+cm.junction_log_odds<=(f?std::log1p(f*mean)/f:mean);
    };
    int a=2*word,b=std::max(a,int(std::ceil(L))-1);
    while(a<b) {
        const int k=std::midpoint(b,a);
        if(enough(k)) a=k;
        else b=k-1;
    }
    return a;
}

using Walks=std::map<std::string,double>;

// Sparse automaton on the reachable part of one orientation of the read
// library. A suffix class determines the possible continuations. It does
// NOT determine how much context has actually been traversed, so keep
// that length separately. Different visits to a repeat need not be merged.
class Bridge {
    struct Vertex {
        int state,length,suffix;
        size_t begin=0,end=0;
        int back=-1;
        double distance=INFINITY,remaining=INFINITY;
    };
    struct Edge { int from,to,previous,base;double cost; };
    using Rank=std::pair<double,size_t>;
    using Heap=std::priority_queue<Rank,std::vector<Rank>,std::greater<Rank>>;
    const Contexts& index;
    const int k,horizon;
    const double dispersion,target;
    std::vector<double> expected;
    std::vector<Vertex> nodes;
    std::vector<Edge> edges;
    std::unordered_map<std::uint64_t,int> slots;

    int anchor(std::string_view word) const {
        int v=0;
        for(char x:word) {
            int c=base2idx(x);
            if(c<0 || !(v=index.states[v].next[c])) return -1;
        }
        const auto& s=index.states[v];
        return s.owner==Contexts::recurrent && s.supplied==1?v:-1;
    }
    int locate(int v,int h) {
        while(index.states[index.states[v].parent].length>=h) v=index.states[v].parent;
        const auto key=(std::uint64_t(v)<<32)|std::uint32_t(h);
        auto [it,added]=slots.try_emplace(key,int(nodes.size()));
        if(added) {
            int s=v;
            while(index.states[index.states[s].parent].length>=k) s=index.states[s].parent;
            nodes.push_back({v,h,s});
        }
        return it->second;
    }
    // Let N1 and N2 count templates extending farther than the longest
    // single and replicated contexts. N1 is contained in N2. Conditional
    // on one Gamma-distributed start rate, require zero in N1 and at most
    // one in the complement. Integrating the shared rate avoids treating
    // every shorter word as another independent observation.
    double censored(int single,int repeat) const {
        const double a=expected[single],b=expected[repeat];
        double empty=dispersion?-std::log1p(b*dispersion)/dispersion:-b;
        return empty+std::log1p((b-a)/(1.+b*dispersion));
    }
    void expand(int id) {
        const int v=nodes[id].state,h=nodes[id].length,suffix=nodes[id].suffix;
        const auto& row=index.states;
        int degree=0;
        for(int t:row[suffix].next) degree+=t!=0;
        if(!degree) return;
        // Only the longest continuation matters on an unbranched edge.
        double high=-INFINITY;
        const size_t start=edges.size();
        for(int c=0;c<4;++c) {
            int t=row[suffix].next[c];
            if(!t) continue;
            int single=k,repeat=k,to=-1;
            for(int u=v;;u=row[u].parent) {
                if(int w=row[u].next[c]) {
                    int len=std::min(horizon,std::min(h,row[u].length)+1);
                    if(to<0) to=locate(w,len);
                    if(degree==1) break;
                    if(single==k && row[w].count) single=len;
                    if(row[w].owner==Contexts::recurrent) { repeat=len;break; }
                }
                if(u==suffix) break;
            }
            double weight=degree==1?0.:std::log(row[t].count+double(row[t].supplied))+censored(single,repeat);
            high=std::max(high,weight);
            edges.push_back({id,to,nodes[to].back,c,weight});
            nodes[to].back=int(edges.size())-1;
        }
        double total=0.;
        for(size_t j=start;j<edges.size();++j) total+=std::exp(edges[j].cost-high);
        const double norm=std::log(total);
        for(size_t j=start;j<edges.size();++j) edges[j].cost=norm+(high-edges[j].cost);
        nodes[id].begin=start;
        nodes[id].end=edges.size();
    }

    // Exact shortest cost to each reachable exit, then back to each prefix.
    // A route may revisit any state. A first arrival ends the route, so a
    // deterministic cycle either has no exit or never needs to be followed.
    double distances(int start,int end,double limit) {
        double best=INFINITY;
        Heap open,back;
        nodes[start].distance=0.;
        open.emplace(0.,start);
        while(!open.empty()) {
            auto [d,v]=open.top(); open.pop();
            if(d>nodes[v].distance)continue;
            if(d>best+limit)break;
            if(nodes[v].suffix==end) {
                best=std::min(best,d);
                nodes[v].remaining=0.;
                back.emplace(0.,v);
                continue;
            }
            expand(int(v));
            for(size_t i=nodes[v].begin;i<nodes[v].end;++i) {
                const auto& e=edges[i];
                const double next=d+e.cost;
                if(next<nodes[e.to].distance) {
                    nodes[e.to].distance=next;
                    open.emplace(next,e.to);
                }
            }
        }
        while(!back.empty()) {
            auto [d,v]=back.top();back.pop();
            if(d>nodes[v].remaining)continue;
            for(int i=nodes[v].back;i>=0;i=edges[i].previous) {
                const auto& e=edges[i];
                const double next=d+e.cost;
                if(next<nodes[e.from].remaining) {
                    nodes[e.from].remaining=next;
                    back.emplace(next,e.from);
                }
            }
        }
        return best;
    }
public:
    Bridge(const Contexts& input,int width,const ChannelModel& cm,bool haploid)
        : index(input),k(width),horizon(std::max(k+1,int(std::ceil(cm.mean_rlen)))),
          dispersion(cm.phi_depth),target(cm.median_depth*(cm.mean_rlen-k+1)/cm.mean_rlen*
                                          std::pow(1.-substitution(cm),k)),expected(horizon+1) {
        for(int t=k;t<=horizon;++t)
            expected[t]=(cm.median_depth/(haploid?1.:2.))*std::max(0.,cm.mean_rlen-t)/cm.mean_rlen*
                          std::pow(1.-substitution(cm),t+1);
    }
    // The anchor must have exactly one position in the local reference and
    // at least two independent observations. Rank possible cuts by how well
    // their actual counts match the measured coverage of both chromosomes.
    int flank(std::string_view text,int cut,int direction) const {
        int answer=-1;
        double best=-INFINITY;
        for(int p=cut;p>=0 && p+k<=int(text.size());p+=direction) {
            int v=anchor(text.substr(p,k));
            if(v<0)continue;
            double count=index.states[v].count;
            double score=count*std::log(target/count)+count-target;
            if(score>best){ answer=p;best=score; }
        }
        return answer;
    }
    Walks paths(std::string_view left,std::string_view right,double limit) {
        Walks result;
        int first=anchor(left),last=anchor(right);
        if(first<0 || last<0 || first==last) return result;
        const int root=locate(first,k);
        double optimum=distances(root,last,limit);
        if(!std::isfinite(optimum))return result;
        // At cost c, the finished mass is a lower bound on the mass of all
        // paths no less likely. An upper bound on the best remaining path
        // can only decrease. Count the next arrival provisionally, and
        // accept or reject an entire equal-cost set together.
        double accumulated=0.,rejected=INFINITY;
        const double pad=std::numeric_limits<double>::epsilon()*(1.+std::abs(optimum)+limit)*
                         std::max(size_t(1),edges.size());
        struct Prefix {int state,letter;size_t previous;double cost;};
        std::vector<Prefix> prefixes{{root,-1,0,0.}};
        std::vector<std::pair<size_t,double>> completed;
        Heap open;
        open.emplace(nodes[root].remaining,0);
        while(!open.empty()) {
            auto [lower,i]=open.top();open.pop();
            double relative=lower-optimum;
            if(relative>limit+pad || (accumulated>0. &&
               relative+std::log(accumulated+std::exp(-relative))>limit+pad)) {
                rejected=lower;break;
            }
            const auto& node=nodes[prefixes[i].state];
            const double cost=prefixes[i].cost;
            if(node.suffix==last) {
                accumulated+=std::exp(optimum-cost);
                completed.emplace_back(i,cost);
                continue;
            }
            for(size_t j=node.begin;j<node.end;++j) {
                const auto& e=edges[j];
                double next=cost+e.cost,bound=next+nodes[e.to].remaining;
                if(bound>optimum+limit+pad)continue;
                open.emplace(bound,prefixes.size());
                prefixes.push_back({e.to,e.base,i,next});
            }
        }
        for(auto [i,cost]:completed) if(cost+pad<rejected) {
            std::string s;
            for(;i;i=prefixes[i].previous) s+=idx2base(prefixes[i].letter);
            std::reverse(s.begin(),s.end());
            s.insert(0,left);
            result.emplace(std::move(s),cost-optimum);
        }
        return result;
    }
};

// The mapping decision belongs to a physical template. An unmapped mate
// may spell part of an extension in either orientation, but never supplies
// a second template. A pair with no mapping carries no local information.
class Evidence {
    struct Template { int quality=0;std::int64_t bases=0; };
    std::vector<Template> templates;
    storage::Sequenced pages;
    std::vector<Read> reads;
    std::vector<size_t> ids;
    storage::Letters keep(std::string_view v) {
        auto s = pages.get(v.size());
        if (!v.empty()) std::memcpy(s.data(), v.data(), v.size());
        return s;
    }
public:
    void add(std::string bases,size_t name,int quality,bool missing) {
        if(name>=templates.size())templates.resize(name+1);
        auto& t=templates[name];
        t.bases+=std::int64_t(bases.size());
        if(!missing)t.quality=std::max(t.quality,quality);
        if(missing) {
            reads.push_back({0,std::int64_t(bases.size()),name,keep(bases),false,true});
            reverse_complement(bases);
        }
        reads.push_back({0,std::int64_t(bases.size()),name,keep(bases),false,missing});
    }
    double exposure(double prior) const {
        double out=0.;
        for(auto t:templates) if(t.quality) {
            double error=std::pow(10.,-.1*t.quality);
            out+=t.bases*((1.-error)/(1.-error+error*std::exp(prior)));
        }
        return out;
    }
    double collect(double prior) {
        for(size_t i=0;i<reads.size();++i)
            if(templates[reads[i].molecule].quality) ids.push_back(i);
        return exposure(prior);
    }
    Walks assemble(std::string_view text,int& a,int& b,const ChannelModel& cm,
                   bool haploid,int k,double limit) const {
        int x=-1,y=-1;
        Walks forward,backward,merged;
        std::string left,right;
        {
            Contexts index(reads,ids,false,text);
            Bridge g(index,k,cm,haploid);
            x=g.flank(text,a-k,-1);
            y=g.flank(text,b,1);
            if(x<0 || y<0)return {};
            left=text.substr(x,k);
            right=text.substr(y,k);
            forward=g.paths(left,right,limit);
        }
        std::reverse(left.begin(),left.end());
        std::reverse(right.begin(),right.end());
        {
            Contexts index(reads,ids,true,text);
            Bridge g(index,k,cm,haploid);
            backward=g.paths(right,left,limit);
        }
        // Opposite orderings depend on the same molecules. Average their
        // relative probabilities; never multiply them as separate support.
        for(auto& [sequence,cost]:forward) merged.emplace(sequence,std::exp(-cost));
        for(auto& [sequence,cost]:backward) merged[std::string(sequence.rbegin(),sequence.rend())]+=std::exp(-cost);
        for(auto& [sequence,mass]:merged)mass=-std::log(.5*mass);
        a=x;b=y+k;
        return merged;
    }
};
}  // namespace chiasm::junction::fragment
