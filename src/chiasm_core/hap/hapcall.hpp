#pragma once
#include "hapcore.hpp"
#include <bit>
#include <numeric>
namespace hap {

// read evidence of one call. wa, wa2, wr: reads (weighted by mapping confidence) with the first and the second alternative and with the reference;
// na, na2, nr: their numbers; s0, s1: forward and reverse reads of an alternative
struct Feat {
    float wa = 0, wa2 = 0, wr = 0, ld = 0, vaf = 0, vaf1 = 0, vaf2 = 0, ka = 0, kr = 0, mqa = 0, mqr = 0, cla = 0;
    int na = 0, na2 = 0, nr = 0, s0_alt = 0, s1_alt = 0, s0_alt2 = 0, s1_alt2 = 0;
    // takes over what is written to the record
    void count(const Feat& f) {
        na = f.na;
        na2 = f.na2;
        nr = f.nr;
        s0_alt = f.s0_alt;
        s1_alt = f.s1_alt;
        s0_alt2 = f.s0_alt2;
        s1_alt2 = f.s1_alt2;
        vaf = f.vaf;
        vaf1 = f.vaf1;
        vaf2 = f.vaf2;
    }
    void swap_alts() {
        std::swap(wa, wa2);
        std::swap(vaf1, vaf2);
        std::swap(na, na2);
        std::swap(s0_alt, s0_alt2);
        std::swap(s1_alt, s1_alt2);
    }
};
// the same for all reads, and for those of each machine where there are several
struct Feats : Feat {
    std::vector<Feat> by;
    void count(const Feats& f) {
        Feat::count(f);
        for (size_t m = 0; m < by.size(); ++m) by[m].count(f.by[m]);
    }
    void swap_alts() {
        Feat::swap_alts();
        for (auto& f : by) f.swap_alts();
    }
};
// How a child has come by its genotype, once its parents have been asked. turn: log-odds that the first allele comes from the mother and the second from
// the father; born: that one of them is new
struct Descent {
    double turn = 0, born = NEG;
};
struct Call {
    int tid = 0;
    int32_t pos = 0;  // 0-based VCF position
    int successor = INT32_MAX;  // next cut on a carrying chromosome
    std::string ref;
    std::vector<std::string> alt;
    int g0 = 0, g1 = 0;  // genotype allele indices
    double qual = 0, gq = 0;
    int dp = 0, ploidy = 2;
    Feats ft;
    double origin = -50;  // origin: log-odds that the call is a difference of a foreign copy
    std::vector<int> pl;  // posterior of every genotype in the order of the VCF format, on the Phred scale, relative to the best one
    // Relatives write a place where one of them has changed alike, with the changes of all (see Engine::common). place: its number among these places, or
    // -1; ad: reads that show each allele
    int place = -1;
    std::vector<int> ad;
    Descent descent;
};
// log-probabilities to the Phred scale of the VCF format
inline std::vector<int> phred(const std::vector<double>& v) {
    const double m = *std::max_element(v.begin(), v.end());
    std::vector<int> r;
    for (double x : v) r.push_back((int)std::lround(std::min(999.0, -10 / 2.302585092994046 * (x - m))));
    return r;
}

// ---------------------------------------------------------------- local de Bruijn assembly
// A word and the next letter determine its successor. Reuse the actual
// transition on subsequent reads; only a new arc or the start of a walk
// needs a word lookup. Arc lists stay in discovery order, also on ties.
class Assembly {
    struct Node {
        const char* word;
        int first=-1, in=-1, count=0;
        bool from=false, to=false;
    };
    struct Edge {
        int source, dest, weight, previous, next=-1;
        bool ref=false, keep=false;
    };
    const int k;
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    std::vector<int> table;
    int sink=-1;

    int& slot(std::string_view key) {
        size_t mask=table.size()-1;
        size_t i=std::hash<std::string_view>{}(key)&mask;
        while(table[i]>=0 && std::string_view(nodes[table[i]].word,k)!=key) i=(i+1)&mask;
        return table[i];
    }
    int node(const char* s) {
        if(nodes.size()*2>=table.size()) {
            table.assign(table.size()*2,-1);
            for(size_t j=0;j<nodes.size();++j) slot({nodes[j].word,size_t(k)})=int(j);
        }
        auto& x=slot({s,size_t(k)});
        if(x<0) {
            x=int(nodes.size());
            nodes.push_back({s});
        }
        return x;
    }
    void connect(int a,int b,int previous,bool ref) {
        const int id=int(edges.size());
        if(previous<0) nodes[a].first=id;
        else edges[previous].next=id;
        edges.push_back({a,b,ref?0:1,nodes[b].in,-1,ref,ref});
        nodes[b].in=id;
        ++nodes[b].count;
    }
    void observe(const std::string& f) {
        if(int(f.size())<=k) return;
        int p=node(f.data());
        for(size_t i=k;i<f.size();++i) {
            int e=nodes[p].first,last=-1;
            while(e>=0 && nodes[edges[e].dest].word[k-1]!=f[i]) {
                last=e;
                e=edges[e].next;
            }
            if(e>=0) {
                ++edges[e].weight;
                p=edges[e].dest;
            } else {
                const int q=node(f.data()+i+1-k);
                connect(p,q,last,false);
                p=q;
            }
        }
    }
    // Every maximal chain leaving a non-unit vertex is unique: a
    // second way in would itself end the chain. On isolated cycles
    // only the original reference arcs remain.
    void prune(int minimum) {
        auto unit=[&](int v) {
            int x=nodes[v].first;
            return x>=0 && edges[x].next<0 && nodes[v].count==1;
        };
        for(int i=0;i<int(nodes.size());++i) if(!unit(i)) {
            for(int a=nodes[i].first;a>=0;a=edges[a].next) {
                bool keep=false;
                for(int k=a;;) {
                    auto& x=edges[k];
                    keep|=x.ref || x.weight>=minimum;
                    if(!unit(x.dest)) break;
                    k=nodes[x.dest].first;
                }
                if(keep) for(int k=a;;) {
                    auto& x=edges[k];
                    x.keep=true;
                    if(!unit(x.dest)) break;
                    k=nodes[x.dest].first;
                }
            }
        }
    }
    // Keep only paths from the first reference word to the last.
    void mark() {
        std::vector<int> stack{0};
        nodes[0].from=true;
        while(!stack.empty()) {
            int i=stack.back(); stack.pop_back();
            for(int a=nodes[i].first;a>=0;a=edges[a].next) {
                auto& e=edges[a];
                if(!e.keep || nodes[e.dest].from) continue;
                nodes[e.dest].from=true;
                stack.push_back(e.dest);
            }
        }
        stack.push_back(sink);
        nodes[sink].to=true;
        while(!stack.empty()) {
            int i=stack.back(); stack.pop_back();
            for(int a=nodes[i].in;a>=0;a=edges[a].previous) {
                auto& e=edges[a];
                if(!e.keep || nodes[e.source].to) continue;
                nodes[e.source].to=true;
                stack.push_back(e.source);
            }
        }
        for(auto& v:nodes) v.count=0;
        for(auto& e:edges) {
            e.keep &= nodes[e.source].from && nodes[e.dest].to;
            if(e.keep) ++nodes[e.dest].count;
        }
    }
public:
    explicit Assembly(int width):k(width) {}
    bool build(const std::string& ref,const std::vector<std::string>& fragments,int minw) {
        if(int(ref.size())<k+2) return false;
        sink=int(ref.size())-k;
        table.assign(std::bit_ceil(2*ref.size()),-1);
        nodes.reserve(ref.size()); edges.reserve(ref.size());
        for(int i=0;i<=sink;++i) {
            if(node(ref.data()+i)!=i) return false;
            if(i) connect(i-1,i,-1,true);
        }
        for(const auto& f:fragments) observe(f);
        prune(minw);
        mark();
        return true;
    }
    bool paths(int limit,std::vector<std::string>& out) const {
        std::vector<int> stack,order,in;
        size_t active=0;
        for(int i=0;i<int(nodes.size());++i) {
            auto& v=nodes[i];
            in.push_back(v.count);
            if(v.from && v.to) {
                ++active;
                if(!v.count) stack.push_back(i);
            }
        }
        while(!stack.empty()) {
            int i=stack.back(); stack.pop_back();
            order.push_back(i);
            for(int a=nodes[i].first;a>=0;a=edges[a].next)
                if(auto& e=edges[a];e.keep && --in[e.dest]==0) stack.push_back(e.dest);
        }
        if(order.size()!=active) return false;
        struct Path { double score; int prev, index; };
        std::vector<std::vector<Path>> best(nodes.size());
        std::vector<int> base(nodes.size()),parent(nodes.size(),-1);
        std::iota(base.begin(),base.end(),0);
        best[0].push_back({0,-1,-1});
        for(int i:order) {
            auto& v=best[base[i]];
            if(i==base[i] && v.size()>1) {
                std::stable_sort(v.begin(),v.end(),[](const Path& a,const Path& b){return a.score>b.score;});
                if(int(v.size())>limit) v.resize(limit);
            }
            double total=0; int n=0;
            for(int a=nodes[i].first;a>=0;a=edges[a].next)
                if(auto& e=edges[a];e.keep) {total+=e.weight+0.1; ++n;}
            for(int a=nodes[i].first;a>=0;a=edges[a].next) {
                auto& e=edges[a];
                if(!e.keep) continue;
                if(n==1 && nodes[e.dest].count==1) {
                    // log(1) is exactly zero: same scores and same tie order.
                    base[e.dest]=base[i];
                    parent[e.dest]=i;
                } else {
                    const double change=std::log((e.weight+0.1)/total);
                    for(int j=0;j<int(v.size());++j)
                        best[e.dest].push_back({v[j].score+change,i,j});
                }
            }
        }
        for(int j=0;j<int(best[base[sink]].size());++j) {
            std::string tail;
            for(int i=sink,rank=j;i!=0;) {
                tail.push_back(nodes[i].word[k-1]);
                if(parent[i]>=0) i=parent[i];
                else {
                    const auto& path=best[i][rank];
                    i=path.prev;rank=path.index;
                }
            }
            std::reverse(tail.begin(),tail.end());
            out.emplace_back(std::string(nodes[0].word,k)+tail);
        }
        return true;
    }
};
inline bool assemble_dir(const std::string& ref, const std::vector<std::string>& frags, int k, int minw, int maxpaths,
                         std::vector<std::string>& haps) {
    Assembly graph(k);
    return graph.build(ref,frags,minw) && graph.paths(maxpaths,haps);
}
inline std::string revc(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (auto& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : c;
    return r;
}
// always assembled in the orientation whose reference sequence sorts first, so both strands of a genome give the same haplotypes
inline bool assemble(const std::string& ref, const std::vector<std::string>& frags, int k, int minw, int maxpaths, std::vector<std::string>& haps) {
    const std::string rc = revc(ref);
    const bool turn = rc < ref;
    std::vector<std::string> f;
    f.reserve(frags.size());
    for (auto& x : frags) f.push_back(turn ? revc(x) : x);
    std::sort(f.begin(), f.end());
    if (!assemble_dir(turn ? rc : ref, f, k, minw, maxpaths, haps)) return false;
    if (turn)
        for (auto& h : haps) h = revc(h);
    return true;
}

// ---------------------------------------------------------------- confined-artifact evidence
// d = log P(read | alt) - log P(read | ref); rev: 0 forward, 1 reverse, 2 both strands agree; w: probability that the read belongs here; clip: a part
// of the read did not align; h = log P(this difference and its quality | a place where every read is wrong) - log P(read | ref)
struct ObsR {
    double d;
    uint8_t rev;
    int dend;
    uint64_t fam;
    double w = 1;
    bool clip = false;
    double h = 0;
};
// a second population of reads mixed in at a small unknown fraction c ~ Beta(1, b): log Bayes factor of "k of n reads come from it" against "none
// do", s = summed log-ratio of those k reads
inline double stray(double s, double k, double n, double b) { return s + lbeta(k + 1, n - k + b) - lbeta(1, b); }
// Error-prone place: behind some sequences the machine errs in a fraction c ~ Beta(1, b) of the reads, on the strand that reads the sequence in this
// direction and hardly ever on the other. These errors look like errors anywhere: their qualities are as low. A difference carried by good bases, or
// by both strands, is therefore no such place; one carried by poor bases of one strand most likely is. b: learned from the sample
struct Hot {
    double k[2] = {0, 0}, n[2] = {0, 0}, s[2] = {0, 0};
    // a base that both mates of a molecule show is no error of this kind
    void add(const ObsR& x) {
        if (x.rev > 1) return;
        n[x.rev] += x.w;
        if (x.d > 0) {
            k[x.rev] += x.w;
            s[x.rev] += x.h;
        }
    }
    double lr(double b) const { return lse(stray(s[0], k[0], n[0], b), stray(s[1], k[1], n[1], b)) - std::log(2.0); }
};
// log evidence (relative to all-ref) that alt support is confined to one suspicious read subset: [0] one strand, [1] ends of the reads, [2] one
// molecule family, [3] reads that align only in part, [4] a small unstructured fraction, [5] errors of an error-prone place
inline const std::array<double, NSTR>& strengths() {
    static const std::array<double, NSTR> c = [] {
        std::array<double, NSTR> c;
        for (int m = 0; m < NSTR; ++m) {
            const double z = std::sin(1.5707963267948966 * (m + 0.5) / NSTR);
            c[m] = z * z;
        }
        return c;
    }();
    return c;
}
// its reach runs in octaves from four bases to a quarter of a read
inline int reaches(int span) {
    int n = 0;
    for (double w = 4; w <= std::max(4.0, 0.25 * span); w *= 2) ++n;
    return n;
}
// span: length of a typical read; lend: log-frequency of every reach and strength of damage at read ends, side: of the rates of artefacts of one
// strand; cell, row: the evidence for each of them
inline std::array<double, NART> confined(const std::vector<ObsR>& o, int span, double b_stray, double b_hot, double apart,
                                         const std::vector<double>& lend, const std::array<double, NSTR>& side, std::vector<float>* cell = nullptr,
                                         std::array<float, NSTR>* row = nullptr) {
    const auto& CQ = strengths();
    const auto fams = families((int)o.size(), [&](int i) { return o[i].fam; });
    auto part = [&](auto in) {
        std::vector<Family> F;
        for (auto& f : fams) {
            Family x;
            for (int i : f)
                if (in(o[i])) (o[i].d > 0 ? x.a : x.b) += o[i].w;
            if (x.a + x.b > 0) F.push_back(x);
        }
        return F;
    };
    auto bb = [&](auto in) {  // the reads of a subset show it at any rate
        double k = 0, n = 0, s = 0;
        for (auto& x : o)
            if (in(x)) {
                n += x.w;
                if (x.d > 0) {
                    k += x.w;
                    s += x.d;
                }
            }
        if (!(k > 0)) return NEG;
        return s + drawn(k, n, part(in), apart, 0.5, 0.5);
    };
    std::array<double, NART> t;
    t.fill(NEG);
    int np = 0, nm = 0, nc = 0, N = (int)o.size();
    double k = 0, s = 0, nw = 0;
    for (auto& x : o) {
        if (x.rev < 2) (x.rev ? nm : np)++;
        nc += x.clip;
        nw += x.w;
        if (x.d > 0) {
            k += x.w;
            s += x.d;
        }
    }
    constexpr float NO_ROW = std::numeric_limits<float>::lowest();
    if (row) row->fill(NO_ROW);
    if (cell) cell->clear();
    if (!(k > 0)) return t;
    // the reads of one strand show it, at a rate of its own at every place. How often each rate occurs is learned from the sample
    if ((np && nm) || np + nm < N) {
        std::array<double, NSTR> z;
        z.fill(NEG);
        for (int v = 0; v < 2; ++v) {
            double k = 0, n = 0, s = 0;
            for (auto& x : o)
                if (x.rev == v) {
                    n += x.w;
                    if (x.d > 0) {
                        k += x.w;
                        s += x.d;
                    }
                }
            if (!(k > 0)) continue;
            const auto F = part([&](const ObsR& x) { return x.rev == v; });
            for (int q = 0; q < NSTR; ++q) {
                double y = s + k * std::log(CQ[q]) + (n - k) * std::log1p(-CQ[q]);
                for (auto& f : F) y += kin(f, CQ[q], apart);
                z[q] = lse(z[q], y);
            }
        }
        for (int q = 0; q < NSTR; ++q) {
            z[q] -= std::log(2.0);
            t[0] = lse(t[0], z[q] + side[q]);
            if (row && z[q] > NEG) (*row)[q] = (float)std::max(z[q], (double)NO_ROW);
        }
    }
    // Damage at read ends hits a read with chance c g(d), d bases from its end: g = 1 / (1 + (d / w)^4), with a strength c and a reach w of its own
    // at every place. How often each of them occurs is learned from the sample
    {
        const int nz = reaches(span);
        double z = NEG, w = 4;
        if (cell) cell->assign((size_t)nz * NSTR, 0.f);
        for (int l = 0; l < nz; ++l, w *= 2) {
            double x[NSTR], m[NSTR];
            std::fill(x, x + NSTR, 0.0);
            std::fill(m, m + NSTR, 1.0);
            int c = 0;
            auto fold = [&] {
                for (int q = 0; q < NSTR; ++q) {
                    x[q] += std::log(m[q]);
                    m[q] = 1;
                }
            };
            auto reach = [&](const ObsR& y) {
                const double r = y.dend / w, r2 = r * r;
                return y.w / (1 + r2 * r2);
            };
            // relative to the damaged state for reads with the alternative
            for (auto& y : o) {
                const double g = reach(y), e = y.d > 0 ? std::exp(-y.d) : 1, f = y.d > 0 ? 1 - e : -1;
                for (int q = 0; q < NSTR; ++q) m[q] *= e + CQ[q] * g * f;
                if (++c % 8 == 0) fold();
            }
            // a: reads that are damaged
            fold();
            for (auto& F : fams) {
                double g = 0, a[NSTR] = {};
                for (int i : F) {
                    const auto& y = o[i];
                    const double h = reach(y);
                    g += h / F.size();
                    if (const double e = std::exp(-y.d); y.d > 0)
                        for (int q = 0; q < NSTR; ++q) a[q] += CQ[q] * h / (CQ[q] * h + (1 - CQ[q] * h) * e);
                }
                for (int q = 0; q < NSTR; ++q) x[q] += kin({a[q], F.size() - a[q]}, CQ[q] * g, apart);
            }
            for (int q = 0; q < NSTR; ++q) {
                const size_t k = (size_t)l * NSTR + q;
                if (cell) (*cell)[k] = (float)(x[q] + s);
                z = lse(z, x[q] + s + (k < lend.size() ? lend[k] : -std::log((double)nz * NSTR)));
            }
        }
        t[1] = z;
    }
    // one molecule had it before it was copied
    for (auto& f : fams) {
        Family x;
        double s = 0;
        int m = 0;
        for (int i : f)
            if (o[i].d > 0) {
                ++m;
                x.a += o[i].w;
                s += o[i].d;
            } else x.b += o[i].w;
        if (m >= 2) t[2] = lse(t[2], s + std::log(apart) + lbeta(x.a, apart + x.b));
    }
    if (nc && nc < N) t[3] = bb([](const ObsR& x) { return x.clip; });
    t[4] = s + drawn(k, nw, part([](const ObsR&) { return true; }), apart, 1, b_stray);
    Hot H;
    for (auto& x : o) H.add(x);
    t[5] = H.lr(b_hot);
    return t;
}
}  // namespace hap
