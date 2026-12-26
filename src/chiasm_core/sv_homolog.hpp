#pragma once
#include <bit>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <functional>
#include <utility>
#include <vector>
#include "sv_median.hpp"

namespace chiasm::junction::homolog {

// Distance between two observed sequences is the L1 distance between
// their word multiplicities. Distinct end symbols preserve both anchors
// when the entire interior is deleted. Centering each coordinate at its
// median changes no distances; ubiquitous words cost very little work.
class Distances {
    using Index=std::uint64_t;
    using Entry=std::pair<size_t,size_t>;
    size_t n;
    std::vector<Index> d;
public:
    Index at(size_t i,size_t j) const { return d[i*n+j]; }
    Distances(const std::vector<std::string>& s,size_t k):n(s.size()) {
        if (!n || !k) throw std::invalid_argument("No complete sequence or empty word");
        if (n>d.max_size()/n) throw std::length_error("Too many different templates");
        d.resize(n*n);
        std::vector<std::string> padded(n);
        size_t positions=0;
        for(size_t i=0;i<n;++i) {
            padded[i]=std::string(k-1,'^')+s[i]+std::string(k-1,'$');
            positions+=padded[i].size()-k+1;
        }
        std::vector<Index> norm(n);
        auto overlap=[&](const std::vector<Entry>& v) {
            // For each sign, |x-y|=|x|+|y|-2 min(|x|,|y|).
            for(size_t j=0;j<v.size();++j) {
                auto [h,y]=v[j]; norm[h]+=y;
                for(size_t i=0;i<j;++i) d[h*n+v[i].first]+=std::min(v[i].second,y);
            }
        };
        std::vector<Entry> plus,minus;
        std::vector<size_t> ranks;
        auto count=[&](const std::vector<Entry>& v) {
            if (v.size()<=n/2) { overlap(v); return; }
            ranks.clear(); plus.clear(); minus.clear();
            for(auto p:v) ranks.push_back(p.second);
            auto t=ranks.begin()+(v.size()-1-(n-1)/2);
            std::nth_element(ranks.begin(),t,ranks.end());
            const auto mid=*t;
            size_t last=0;
            for(auto [i,x]:v) {
                while(last<i) minus.emplace_back(last++,mid);
                last=i+1;
                if(x<mid) minus.emplace_back(i,mid-x);
                if(x>mid) plus.emplace_back(i,x-mid);
            }
            while(last<n) minus.emplace_back(last++,mid);
            overlap(plus); overlap(minus);
        };
        // Each coordinate is one literal word. A chart with at most
        // 21 letters from the seven-symbol padded alphabet fits in one
        // 64-bit key. For a wider chart or other alphabet use literal
        // views. In either case collisions only affect lookup time.
        static constexpr auto codes=[] {
            std::array<std::uint8_t,256> a{};
            std::uint8_t i=0;
            for(unsigned char b:std::string_view("ACGTN^$")) a[b]=++i;
            return a;
        }();
        bool compact=k<=std::numeric_limits<Index>::digits/3;
        if(compact) for(const auto& t:s) for(unsigned char b:t) compact&=bool(codes[b]);
        auto build=[&]<class Offset,class Key>() {
            constexpr Offset nil=std::numeric_limits<Offset>::max();
            struct Column {Key key; Offset next,last;};
            struct Value {Offset row,next,count;};
            // One value per non-zero coordinate per row, not one entry
            // per base. Reverse insertion puts each list in row order.
            const auto bits=std::bit_width(positions|size_t(1))-1;
            std::vector<Offset> head(size_t(1)<<bits,nil);
            std::vector<Value> data;data.reserve(positions);
            std::vector<Column> columns;columns.reserve(positions);
            auto push=[&](size_t i,Key key,size_t h) {
                auto* slot=&head[h];
                for(;*slot!=nil;slot=&columns[*slot].next) if(columns[*slot].key==key)break;
                if(*slot==nil){*slot=Offset(columns.size());columns.push_back({key,nil,nil});}
                auto& last=columns[*slot].last;
                if(last!=nil && data[last].row==i) {++data[last].count;return;}
                data.push_back({Offset(i),last,1});last=Offset(data.size()-1);
            };
            for(size_t i=n;i-->0;) {
                const std::string_view t=padded[i];
                if constexpr(std::is_same_v<Key,Index>) {
                    const Index mask=(Index(1)<<(3*k))-1;
                    Index x=0;
                    for(size_t j=0;j<t.size();++j) {
                        x=((x<<3)|codes[static_cast<unsigned char>(t[j])])&mask;
                        if(j+1>=k) {
                            // Fibonacci hashing distributes consecutive labels
                            // across buckets; the complete key is still checked.
                            auto h=bits?(x*0x9e3779b97f4a7c15ULL)>>(64-bits):0;
                            push(i,x,h);
                        }
                    }
                } else for(size_t j=0;j+k<=t.size();++j) {
                    auto key=t.substr(j,k);push(i,key,std::hash<Key>{}(key)&(head.size()-1));
                }
            }
            std::vector<Entry> entries;entries.reserve(n);
            for(auto& c:columns) {
                auto& a=data[c.last];
                if(a.next==nil){norm[a.row]+=a.count;continue;}
                entries.clear();size_t single=0;
                for(Offset p=c.last;p!=nil;p=data[p].next) {
                    const auto& v=data[p];
                    entries.emplace_back(v.row,v.count);single+=v.count==1;
                }
                if(single<=n/2) {count(entries);continue;}
                // A majority of ones certifies the median without selection.
                if(single==n)continue;
                plus.clear();minus.clear();size_t last=0;
                for(auto [i,x]:entries) {
                    while(last<i)minus.emplace_back(last++,1);
                    last=i+1;
                    if(x>1)plus.emplace_back(i,x-1);
                }
                while(last<n)minus.emplace_back(last++,1);
                overlap(plus);overlap(minus);
            }
        };
        auto post=[&]<class Offset>() {
            if(compact)build.template operator()<Offset,Index>();
            else build.template operator()<Offset,std::string_view>();
        };
        if(std::max(positions,n)<std::numeric_limits<std::uint32_t>::max())post.template operator()<std::uint32_t>();
        else post.template operator()<size_t>();

        for(size_t i=0;i<n;++i) for(size_t j=0;j<i;++j)
            d[j*n+i]=d[i*n+j]=norm[i]+norm[j]-2*d[i*n+j];
    }
};

// One factor per physical molecule. If both mates measure this interval,
// they divide its unit mass, rather than manufacturing two observations.
struct End {
    size_t read;
    std::string bases;
    std::int64_t block;
    double phase;
    int quality, strand;
    int read_length=0;
    double misplacement() const { return std::pow(10.,-.1*quality); }
};
struct Part {
    size_t word;
    int strand;
    double share, phase, noise;
    double mapped() const { return (1.-noise)*share; }
    double weight(int h) const { return (h?1.-phase:phase)*mapped(); }
};
struct Sample {
    std::vector<std::string> words;
    std::vector<Part> observations;
    std::vector<size_t> offsets{0};
    std::int64_t block=-1;
    size_t molecules() const { return offsets.size()-1; }
    Sample(std::vector<End> ends,bool haploid) {
        auto key=[](const End& a) {
            return std::tie(a.read,a.bases,a.block,a.phase,a.quality,a.strand);
        };
        std::sort(ends.begin(),ends.end(),[&](const auto& a,const auto& b){return key(a)<key(b);});
        std::map<std::string_view,size_t> index;
        std::map<std::int64_t,long double> weight;
        for(size_t i=0;i<ends.size();) {
            size_t j=i+1;
            while(j<ends.size()&&ends[j].read==ends[i].read) ++j;
            for(;i<j;++i) {
                const auto& a=ends[i];
                index.emplace(a.bases,0);
                if (a.quality<=0 || !(a.phase>=0 && a.phase<=1) || a.strand<0 || a.strand>1)
                    throw std::domain_error("Invalid template measurement");
                if(!haploid && a.block>0)
                    weight[a.block]+=(1.-a.misplacement())*std::abs(2.*a.phase-1.)/(j-offsets.back());
            }
            offsets.push_back(j);
        }
        long double best=0;
        for(auto [b,w]:weight) if(w>best) { block=b; best=w; }
        for(auto& [s,id]:index) { id=words.size(); words.emplace_back(s); }
        for(size_t i=0;i<molecules();++i) {
            double share=1./(offsets[i+1]-offsets[i]);
            for(size_t j=offsets[i];j<offsets[i+1];++j) {
                const auto& a=ends[j];
                double p=haploid?1.:(block>0 && block==a.block?a.phase:.5);
                observations.push_back({index.at(a.bases),a.strand,share,p,a.misplacement()});
            }
        }
    }
};

// Treat normalized word mismatch as a waiting distance. A conditional
// exponential density with its rate drawn from Exp(r) gives r/(r+x)^2;
// normalization on [0,1] contributes (1+r). The scale r is the measured
// chance that at least one of two copies of a k-base word has an error.
class Likelihood {
    const Sample& data;
    size_t k;
    double r;
    Distances distance;
    struct Node {
        size_t count=0,allele=0,left=0,right=0;
        std::vector<double> envelope;
    };
    std::vector<Node> tree;
    std::vector<size_t> ids;
    size_t build(size_t begin,size_t end) {
        const size_t h=tree.size(); tree.emplace_back();
        Node& v=tree[h]; v.count=end-begin;
        v.envelope.resize(ids.size());
        if(v.count==1) {
            v.allele=ids[begin];
            for(size_t j=0;j<ids.size();++j) v.envelope[j]=density(v.allele,j);
            return h;
        }
        // Split near the median projection onto a long chord. This affects
        // work only; the upper bounds are valid for every partition.
        auto far=[&](size_t from) {
            size_t best=ids[begin];
            for(size_t i=begin+1;i<end;++i)
                if(distance.at(from,ids[i])>distance.at(from,best)) best=ids[i];
            return best;
        };
        size_t a=far(ids[begin]), b=far(a), mid=begin+v.count/2;
        auto key=[&](size_t i) {
            return std::pair{std::int64_t(distance.at(a,i))-std::int64_t(distance.at(b,i)),i};
        };
        std::nth_element(ids.begin()+begin,ids.begin()+mid,ids.begin()+end,
                         [&](size_t i,size_t j){return key(i)<key(j);});
        v.left=build(begin,mid); v.right=build(mid,end);
        for(size_t j=0;j<ids.size();++j)
            v.envelope[j]=std::max(tree[v.left].envelope[j],tree[v.right].envelope[j]);
        return h;
    }
    double score(const Node& a,const Node& b) const {
        long double value=0;
        for(size_t i=0;i<data.molecules();++i) {
            double p=0;
            for(size_t j=data.offsets[i];j<data.offsets[i+1];++j) {
                const auto& t=data.observations[j];
                const double signal=t.weight(0)*a.envelope[t.word]+t.weight(1)*b.envelope[t.word];
                p+=t.noise*t.share+signal;
            }
            value+=std::log(p);
        }
        return double(value);
    }
public:
    struct Fit {
        std::array<size_t,2> copy{};
        double value=-std::numeric_limits<double>::infinity();
    };
private:
    void visit(Fit& fit,size_t i,size_t j,bool haploid) const {
        auto& a=tree[i]; auto& b=tree[j];
        const double top=score(a,b);
        if(top<fit.value) return;
        if(a.count==1 && b.count==1) {
            const std::array<size_t,2> p{a.allele,b.allele};
            if(top>fit.value || p<fit.copy) fit={p,top};
            return;
        }
        if(haploid) {
            visit(fit,a.left,a.left,true); visit(fit,a.right,a.right,true);
        } else if(a.count>=b.count) {
            visit(fit,a.left,j,false); visit(fit,a.right,j,false);
        } else {
            visit(fit,i,b.left,false); visit(fit,i,b.right,false);
        }
    }
public:
    Likelihood(const Sample& x,size_t word,double error):data(x),k(word),
        r(-std::expm1(2.*k*std::log1p(-error))),distance(x.words,k),ids(x.words.size()) {
        if(!(r>0. && r<=1.)) throw std::domain_error("Invalid word survival probability");
        std::iota(ids.begin(),ids.end(),size_t{});
        tree.reserve(2*ids.size());
        build(0,ids.size());
    }
    double density(size_t a,size_t b) const {
        const size_t length=data.words[a].size()+data.words[b].size()+2*(k-1);
        double x=length?double(distance.at(a,b))/length:0.;
        return r*(1.+r)/((x+r)*(x+r));
    }
    Fit solve(bool haploid) const {
        Fit fit;
        visit(fit,0,0,haploid);
        if(!std::isfinite(fit.value)) throw std::logic_error("Unresolved homolog assignments");
        return fit;
    }
    // Posterior mass is normalized once per physical template, including
    // the chance it originates elsewhere in the genome.
    std::array<std::vector<double>,2> responsibilities(const Fit& fit) const {
        std::array<std::vector<double>,2> votes;
        for(auto& v:votes) v.resize(data.words.size());
        std::vector<std::array<double,2>> part;
        for(size_t i=0;i<data.molecules();++i) {
            double norm=0;
            size_t start=data.offsets[i],end=data.offsets[i+1]; part.resize(end-start);
            for(size_t j=start;j<end;++j) {
                const auto& t=data.observations[j];
                for(int c:{0,1}) part[j-start][c]=t.weight(c)*density(fit.copy[c],t.word);
                norm+=t.share*t.noise+(part[j-start][0]+part[j-start][1]);
            }
            for(size_t j=start;j<end;++j) for(int c:{0,1})
                votes[c][data.observations[j].word]+=part[j-start][c]/norm;
        }
        return votes;
    }
    std::vector<std::string> copies(bool haploid,double e) const {
        auto fit=solve(haploid); auto mass=responsibilities(fit);
        std::vector<std::string> out(haploid?1:2);
        for(size_t c=0;c<out.size();++c) {
            const auto& seed=data.words[fit.copy[c]];
            if(c && fit.copy[0]==fit.copy[c] && mass[0]==mass[c]) out[c]=out[0];
            else out[c]=edit::median(seed,data.words,mass[c],e).sequence;
        }
        return out;
    }
};
} // namespace chiasm::junction::homolog
