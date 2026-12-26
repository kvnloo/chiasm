#pragma once
#include "sv_charts.hpp"
#include "sv_paired_emission.hpp"

namespace chiasm::junction::fragment {

// Maximize the joint likelihood, not two independent classifications.
// A box encloses a set of spellings by the best possible start exposure
// and the largest probability of each molecule over that set. Every term
// is monotone. The bound can skip a whole rectangle of chromosome pairs
// without assuming the best chromosome on its own occurs in the optimum.
class Pairs {
public:
    struct Best {
        double score=-std::numeric_limits<double>::infinity();
        int first=-1,second=-1;
        void take(int a,int b,double q) {
            if(a>b) std::swap(a,b);
            if(q>score || (q==score && std::tie(a,b)<std::tie(first,second))) {
                score=q;
                first=a;
                second=b;
            }
        }
    };
private:
    const Measurements& data;
    std::vector<int> rows;
    std::vector<double> reference;
    struct Node {
        int start,width,left=-1,right=-1;
        std::vector<double> maximum;
        double high=0.;
    };
    struct Tree {
        const Pairs& pairs;
        std::vector<int> ids;
        std::vector<Node> nodes;
        Tree(const Pairs& p,const std::vector<int>& paths) : pairs(p),ids(paths) {
            const auto& m=pairs.data;
            std::sort(ids.begin(),ids.end(),[&](int i,int j) {
                if(m.offset[i]!=m.offset[j]) return m.offset[i]>m.offset[j];
                return m.mass[i]<m.mass[j];
            });
            nodes.reserve(2*ids.size());
            build(0,int(ids.size()));
        }
        int build(int start,int n) {
            int k=int(nodes.size());
            auto& u=nodes.emplace_back();
            u.start=start;
            u.width=n;
            u.maximum.resize(pairs.rows.size());
            if(n==1) {
                const int i=ids[start];
                u.high=pairs.data.offset[i];
                for(size_t t=0;t<pairs.rows.size();++t) u.maximum[t]=pairs.data.mass[i][pairs.rows[t]];
            } else {
                const int h=n/2;
                u.left=build(start,h);
                u.right=build(start+h,n-h);
                const auto& a=nodes[u.left];
                const auto& b=nodes[u.right];
                u.high=std::max(a.high,b.high);
                for(size_t t=0;t<u.maximum.size();++t) u.maximum[t]=std::max(a.maximum[t],b.maximum[t]);
            }
            return k;
        }
    };
    double ceiling(const Node& u,const Node& v) const {
        double q=data.exposure(u.high+v.high);
        double total=std::abs(q)+std::abs(u.high)+std::abs(v.high);
        for(size_t k=0;k<rows.size();++k) {
            int t=rows[k];
            double x=u.maximum[k]+v.maximum[k];
            if(x==2.*data.mass[0][t]) continue;
            double d=std::log((data.background[t]+x)/reference[t]);
            q+=d;
            total+=std::abs(d);
        }
        // Never prune overlapping roundoff intervals, including when
        // large positive and negative log likelihoods almost cancel.
        return q+32.*std::numeric_limits<double>::epsilon()*(rows.size()+1)*(1.+total);
    }
    Best optimize(const Tree& a,const Tree& b) const {
        Best best;
        auto visit=[&](auto&& self,int i,int j,double upper)->void {
            if(upper<best.score) return;
            const auto& u=a.nodes[i];
            const auto& v=b.nodes[j];
            if(u.width==1 && v.width==1) {
                int x=a.ids[u.start],y=b.ids[v.start];
                best.take(x,y,value(x,y));
                return;
            }
            // Split the larger range. Symmetry saves one rectangle on
            // the diagonal. Visit the most promising child first.
            std::tuple<double,int,int> next[3];
            int n=0;
            auto add=[&](int x,int y){next[n++]={ceiling(a.nodes[x],b.nodes[y]),x,y};};
            if(&a==&b && i==j) {
                add(u.left,u.left);
                add(u.right,u.right);
                add(u.left,u.right);
            } else if(u.width>=v.width) {
                add(u.left,j);
                add(u.right,j);
            } else {
                add(i,v.left);
                add(i,v.right);
            }
            for(int t=0;t<n;++t) {
                for(int r=t+1;r<n;++r) if(std::get<0>(next[r])>std::get<0>(next[t]))
                    std::swap(next[t],next[r]);
                auto [bound,x,y]=next[t];
                self(self,x,y,bound);
            }
        };
        visit(visit,0,0,std::numeric_limits<double>::infinity());
        return best;
    }
public:
    explicit Pairs(const Measurements& m) : data(m),reference(m.background.size()) {
        for(int t=0;t<int(reference.size());++t) {
            reference[t]=m.background[t]+2.*m.mass[0][t];
            for(const auto& copy:m.mass) if(copy[t]!=m.mass[0][t]) {
                rows.push_back(t);
                break;
            }
        }
    }
    double value(int i,int j) const {
        double q=data.exposure(data.offset[i]+data.offset[j]);
        for(int t:rows) {
            double x=data.mass[i][t]+data.mass[j][t];
            if(x!=2.*data.mass[0][t]) q+=std::log((data.background[t]+x)/reference[t]);
        }
        return q;
    }
    Best fit(const std::vector<int>& ids,bool haploid) const {
        if(ids.empty()) throw std::logic_error("No candidate chromosome");
        if(haploid || ids.size()==1) {
            Best best;
            for(int i:ids) best.take(i,i,value(i,i));
            return best;
        }
        const Tree tree(*this,ids);
        return optimize(tree,tree);
    }
    double between(const std::vector<int>& a,const std::vector<int>& b) const {
        if(a.empty() || b.empty()) throw std::logic_error("No alternate chromosome");
        return optimize(Tree(*this,a),Tree(*this,b)).score;
    }
    // Twice the symmetrized Poisson likelihood loss in the observable
    // template intensities, in units of the channel's own background.
    double separation(int i,int j) const {
        if(i==j) return 0.;
        double total=0.;
        for(int t:rows) {
            double a=data.mass[i][t]+.5*data.background[t];
            double b=data.mass[j][t]+.5*data.background[t];
            if(a!=b) total+=(a-b)*std::log(a/b);
        }
        return total;
    }
};

struct Fit {
    Edit change;
    std::array<double,3> mass;
    double reference=0.;
    std::array<double,2> alt{};
};

// The two fitted chromosomes nominate events. For each event, compare
// the best fit to the best pair without the event, including the exact
// same background with just the nominated edit removed. Nearby spellings
// of the same repeat can use different breakpoints. Treat two registrations
// as the same event only when keeping both and erasing both are closer in
// measured fragment intensities than either crossed pairing.
class Profile {
    const Measurements& data;
    const Chromosomes& panel;
    const bool haploid;
    const Pairs pairs;
    const Pairs::Best winner;
    std::map<std::pair<int,int>,double> distance;

    // For two exchangeable draws with unknown chromosome frequencies,
    // integrate out the frequencies under the categorical Jeffreys law,
    // Dirichlet(1/2,...,1/2). The common denominator cancels. A specific
    // duplicate has weight a(a+1), two different words have weight 2a^2
    // after summing both orders. This ratio is independent of how many
    // other spellings were recovered by the assembly.
    static double split_cost() {
        constexpr double a=1./2.;
        return std::log((1.+a)/(2.*a));
    }
    Pairs::Best nominate() const {
        auto fit=pairs.fit(panel.eligible,haploid);
        if(fit.first==fit.second) return fit;
        auto same=pairs.fit(panel.eligible,true);
        return fit.score-split_cost()>same.score?fit:same;
    }
    double apart(int i,int j) {
        if(i>j) std::swap(i,j);
        auto [p,fresh]=distance.try_emplace({i,j});
        if(fresh) p->second=pairs.separation(i,j);
        return p->second;
    }
    bool matches(int i,int erase,int h,int other) {
        return std::max(apart(i,h),apart(erase,other))<std::min(apart(i,other),apart(erase,h));
    }
    Fit measure(const Edit& e,double prior) {
        const auto& events=panel.events;
        std::vector<int> undo(panel.paths.size(),-1),present,absent;
        for(int id:panel.by_change.at(e)) undo[events[id].carrier]=events[id].erased;
        for(int i:panel.eligible) (undo[i]<0?absent:present).push_back(i);
        int a=winner.first,b=winner.second;
        if(undo[a]<0) std::swap(a,b);
        const bool two=undo[b]>=0;
        const int x=undo[a],y=two?undo[b]:b;
        // Compare dosage only among the actual spellings. Synthetic
        // erasures compete against presence, never nominate a genotype.
        double one=haploid?-std::numeric_limits<double>::infinity():
                   (two?pairs.between(present,absent):winner.score);
        double both=pairs.fit(present,haploid).score;
        // The junction prior applies to the profile evidence. The
        // frequency law above partitions that evidence between the
        // doses, not between presence and absence. Different backgrounds
        // may still carry exactly the same change on both chromosomes.
        const double evidence=std::max(one,both);
        one-=split_cost();
        both=std::max(both-split_cost(),pairs.fit(present,true).score);
        for(int i:present) if(undo[undo[i]]<0) absent.push_back(undo[i]);
        std::sort(absent.begin(),absent.end());
        absent.erase(std::unique(absent.begin(),absent.end()),absent.end());
        std::erase_if(absent,[&](int h) {
            if(h==x || (two && h==y)) return false;
            for(int id:panel.by_copy[h]) {
                const auto& t=events[id];
                if(bool(t.change.removed)!=bool(e.removed)) continue;
                if(matches(a,x,h,t.erased) || (two && a!=b && matches(b,y,h,t.erased))) return true;
            }
            return false;
        });
        // The event has one profile likelihood, partitioned by its
        // conditional dosage odds. Two nearly tied doses do not double
        // the evidence that the event exists.
        const double zero=pairs.fit(absent,haploid).score;
        const double norm=(std::max(one,both)-evidence)+std::log1p(std::exp(-std::abs(one-both)));
        Fit result{e,{zero+prior,one-norm,both-norm}};
        for(size_t t=0;t<data.background.size();++t) {
            const double with=data.mass[a][t]+(two?data.mass[b][t]:0.);
            const double without=data.mass[x][t]+(two?data.mass[y][t]:0.);
            const double d=(with-without)/(with+without+data.background[t]);
            if(d<0.) result.reference-=d;
            else {
                result.alt[0]+=d*(1.-data.strand[t]);
                result.alt[1]+=d*data.strand[t];
            }
        }
        return result;
    }
public:
    Profile(const Chromosomes& chrom,const Measurements& observations,bool single)
        : data(observations),panel(chrom),haploid(single),pairs(data),winner(nominate()) {}

    // Two discovery windows can observe different parts of one copy.
    // Test a single phase exchange between the fitted *observations*,
    // never recursive products of unobserved exchanges. A shared word
    // at equal distance from either anchor preserves both chromosome
    // lengths and every adjacency through the graph overlap. The new
    // panel still has to explain all the original molecules.
    bool complete(std::vector<std::string>& paths,size_t left,size_t right,size_t k) const {
        if(winner.first==winner.second) return false;
        auto sequence=[&](int i) {
            const auto& s=panel.paths[i];
            return std::string_view(s).substr(left,s.size()-left-right);
        };
        auto a=sequence(winner.first),b=sequence(winner.second);
        const auto n=std::min(a.size(),b.size()),before=paths.size();
        auto add=[&](std::string_view prefix,std::string_view suffix) {
            std::string s(prefix);
            s+=suffix;
            if(std::find(paths.begin(),paths.end(),s)==paths.end()) paths.push_back(std::move(s));
        };
        auto sweep=[&](size_t x,size_t y) {
            auto same=[&](size_t i){return a[x+i]==b[y+i] && base2idx(a[x+i])>=0;};
            for(size_t i=0;i<n;) {
                if(!same(i)) {++i;continue;}
                const auto start=i;
                while(i<n && same(i)) ++i;
                if(i-start>=k) {
                    add(a.substr(0,x+i),b.substr(y+i));
                    add(b.substr(0,y+i),a.substr(x+i));
                }
            }
        };
        sweep(0,0);
        if(a.size()!=b.size()) sweep(a.size()-n,b.size()-n);
        return paths.size()!=before;
    }
    std::vector<Fit> report(double prior) {
        std::set<Edit> selected;
        for(int i:{winner.first,winner.second}) for(int id:panel.by_copy[i])
            selected.insert(panel.events[id].change);
        std::vector<Fit> result;
        for(const auto& e:selected) result.push_back(measure(e,prior));
        return result;
    }
};
}  // namespace chiasm::junction::fragment
