#pragma once
#include <exception>
#include <optional>
#include "sv_genotype.hpp"

namespace chiasm::junction {

// A micro-indel crossing the same repeat orbit is a competing explanation
// for an apparent structural jump. Include every such observed gap; no
// small-variant call or significance threshold is used for this comparison.
inline void observe_gaps(const bam1_t* b, const std::string& seq,
                         const std::string& ref, int64_t lo, const std::vector<Edit>& paths,
                         std::set<Edit>& ordinary) {
    int64_t p = b->core.pos, q = 0;
    const auto* cigar = bam_get_cigar(b);
    for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
        const int op = bam_cigar_op(cigar[i]);
        const int n = bam_cigar_oplen(cigar[i]);
        const bool consumes = bam_cigar_type(op) & 1;
        if (consumes && q+n > b->core.l_qseq) throw std::runtime_error("Invalid mapped query length");
        if ((op == BAM_CINS || op == BAM_CDEL) && n > 0 && n < min_size &&
            p > lo && p + (op == BAM_CDEL ? n : 0) < lo + static_cast<int64_t>(ref.size())) {
            Edit e{p,p,op == BAM_CDEL ? n : 0,op == BAM_CINS ? seq.substr(q,n) : std::string{}};
            if (e.inserted.find('N') == std::string::npos) {
                normalize(e,ref,lo);
                for (const auto& a : paths) {
                    if (a.start <= e.right + e.removed && e.start <= a.right + a.removed) {
                        ordinary.insert(std::move(e));
                        break;
                    }
                }
            }
        }
        if (consumes) q += n;
        if (bam_cigar_type(op) & 2) p += n;
    }
    if (q != b->core.l_qseq) throw std::runtime_error("Invalid mapped query length");
}

// Can a structural hypothesis possibly attain the caller's evidence
// threshold? This is an upper bound on the *full* marginal, not a score.
// The prefix of the placement table includes the reference and all structural
// paths. Adding other paths can only reduce their common scale. Conditional
// mapping floors and the start exposures are unchanged.
class EvidenceBound {
    long double one=0., two=0.;
    const double noise;
    size_t copies;
public:
    EvidenceBound(double chimera, size_t ordinary)
        : noise(chimera/(1.-chimera)), copies(ordinary+1) {}
    void add(const Template& row, double floor, double low, double high,
             double max_density) {
        // For any ordinary allele, B (weight) is in [0,1], its start
        // exposure in [low,high]. Compare structural/ordinary against
        // reference/the SAME ordinary allele. The bound is fractional
        // linear in B, so its maximum occurs at an endpoint. For two
        // structural copies use the greater single-path density (their
        // pooled density is an exposure-weighted average) against ref/ref.
        double a=0., density=0., x=INFINITY;
        for (size_t j=1; j<row.path.size(); ++j) {
            const auto& p=row.path[j];
            a=std::max(a,p.weight());
            x=std::min(x,p.exposure);
            if (p.exposure>0.) density=std::max(density,p.weight()/p.exposure);
        }
        auto ratio=[&](double b){
            return (noise+(a+b)/(x+low))/(noise+(floor+b)/(1.+high));
        };
        // If no start is guaranteed, any nonzero density is still at
        // most the largest complete reference start count over the ends.
        const auto r=x+low>0. ? std::max(ratio(0.),ratio(1.)) : (noise+max_density)/noise;
        one+=row.count*std::log(r);
        two+=row.count*std::log((noise+density)/(noise+floor));
    }
    bool excludes(double target, bool haploid) const {
        // The null has m^2 ordered terms, of which m share the ordinary
        // homolog in the first comparison, and one is ref/ref. For a
        // haploid sample there are m terms. A convex combination of the
        // bounded alternatives cannot exceed the largest bound. Reserve
        // a whole double mantissa, never prune near a decision boundary.
        const auto l=std::log(double(copies));
        const auto upper=haploid ? two+l : std::max(one+l,two+2*l);
        return std::isfinite(upper) && upper < target+std::log(std::numeric_limits<double>::epsilon());
    }
};


// Count each template once at a breakpoint even if its sequenced ends
// overlap. A recurring ordinary gap competes if its observed count is
// more probable as one or two copies than as a placement error. This
// avoids enumerating a different homolog for every singleton error in a
// collapsed repeat. Counterfactuals from assembled copies already have
// independent recurrent word support and enter the same null panel.
class Ordinary {
    std::map<Edit,std::vector<size_t>> marks;
    std::vector<int64_t> last;
    std::vector<int64_t> depth;
    const int64_t origin;
public:
    Ordinary(int64_t lo,size_t length):depth(length+1),origin(lo) {}
    void observe(const bam1_t* b,const std::string& seq,const std::string& ref,
                 const std::vector<Edit>& paths,size_t id) {
        std::set<Edit> calls;
        observe_gaps(b,seq,ref,origin,paths,calls);
        for(const auto& e:calls) marks[e].push_back(id);
        auto a=std::max<int64_t>(b->core.pos-origin,0);
        auto z=std::min<int64_t>(bam_endpos(b)-origin,ref.size());
        if(a>=z) return;
        // Input is coordinate sorted. Only the rightmost occupied segment
        // for a template can overlap the next alignment of that template.
        if(id>=last.size()) last.resize(id+1);
        auto from=std::max(last[id],a);
        if(from<z) { ++depth[from]; --depth[z]; last[id]=z; }
    }
    void alternatives(double error,bool haploid,std::set<Edit>& out) {
        if(marks.empty()) return;
        std::partial_sum(depth.begin(),depth.end(),depth.begin());
        for(auto& [e,ids]:marks) {
            std::sort(ids.begin(),ids.end());
            double n=std::unique(ids.begin(),ids.end())-ids.begin();
            auto a=e.start-origin-1;
            auto b=std::min<int64_t>(depth.size()-2,e.right+e.removed-origin);
            double exposures=std::max(n,.5*(depth.at(a)+depth.at(b)));
            auto odds=[&](double f){
                return n*std::log(f/error)+(exposures-n)*std::log((1.-f)/(1.-error));
            };
            auto score=haploid ? odds(1.-error) : log_sum_exp(odds(.5),odds(1.-error))-std::log(2.);
            if(score>=0.) out.insert(e);
        }
    }
};

inline std::optional<Evidence> molecular_evidence(samFile* fp, hts_idx_t* idx, int tid, int64_t lo,
                                   const std::string& ref, const std::vector<Edit>& paths,
                                   double error, double chimera, bool haploid, double target,
                                   std::set<Edit> ordinary) {
    // A read sequence has one placement distribution. The end's mapping
    // confidence and strand belong to the observation, not the sequence.
    struct Profile {
        size_t rank = 0;
        int quality = 0;
        std::vector<Emission> options;
        std::string_view bases;
        bool active=false;
    };
    struct End {
        Profile* profile;
        int side, quality;
        auto key() const { return std::tie(profile->rank,side,quality); }
        bool operator<(const End& b) const { return key() < b.key(); }
        bool operator==(const End& b) const { return key() == b.key(); }
    };
    std::map<std::string,Profile> profiles;
    std::vector<std::vector<End>> fragments;
    size_t span = 0, valid = 0;
    for (char x : ref) {
        span = base2idx(x) < 0 ? 0 : span + 1;
        valid = std::max(valid,span);
    }
    {
        HtsItrPtr it(sam_itr_queryi(idx, tid, lo, lo+static_cast<int64_t>(ref.size())));
        Bam1Ptr b(bam_init1());
        if (!it || !b) throw std::runtime_error("Cannot read variant component");
        std::unordered_map<std::string,size_t> names;
        Ordinary competing(lo,ref.size());
        int ret;
        while ((ret = sam_itr_next(fp, it.get(), b.get())) >= 0) {
            const auto& x = b->core;
            if ((x.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP)) ||
                !x.qual || x.pos < 0 || x.l_qseq <= 0 || static_cast<size_t>(x.l_qseq) > valid) continue;
            auto seq = bases_of(b.get());
            if (seq.find_first_not_of('N') == std::string::npos) continue;
            equivalent::reduce(b.get(),ref,lo);
            auto& p = profiles[seq];
            p.quality = std::max(p.quality, static_cast<int>(x.qual));
            auto [where,added] = names.try_emplace(bam_get_qname(b.get()),fragments.size());
            competing.observe(b.get(),seq,ref,paths,where->second);
            if (added) fragments.emplace_back();
            fragments[where->second].push_back({&p, int(bool(x.flag & BAM_FREVERSE)), x.qual});
        }
        if (ret < -1) throw std::runtime_error("Truncated variant component input");
        competing.alternatives(chimera,haploid,ordinary);
    }
    if (fragments.empty()) return Evidence{};
    std::vector<Edit> options = paths;
    options.insert(options.end(),ordinary.begin(),ordinary.end());
    // Equal length changes have the same start opportunity in an unbroken
    // reference. Nearby breakpoints therefore give long identical runs.
    std::sort(options.begin()+paths.size(), options.end(), [](const auto& a, const auto& b) {
        const auto da = static_cast<int64_t>(a.inserted.size()) - a.removed;
        const auto db = static_cast<int64_t>(b.inserted.size()) - b.removed;
        return da == db ? a < b : da < db;
    });
    // Sort and group complete physical templates before evaluating them.
    // A read shared by several molecules retains the same placement law;
    // each observation then applies its own mapping error and strand.
    size_t rank=0;
    for (auto& [s,p]:profiles) { p.rank=rank++; p.bases=s; }
    for (auto& f:fragments) std::sort(f.begin(),f.end());
    std::sort(fragments.begin(),fragments.end());
    std::vector<size_t> starts;
    for (size_t i=0;i<fragments.size();++i)
        if (!i || fragments[i]!=fragments[i-1]) starts.push_back(i);
    starts.push_back(fragments.size());
    const size_t groups=starts.size()-1;
    auto evaluate=[&](const Spellings& spellings, auto&& visit) {
        // Balance batches against resident groups at the geometric mean;
        // memory for placements scales as paths times the square root of
        // template count. Each batch is independent of the inference order.
        const size_t batch=static_cast<size_t>(std::ceil(std::sqrt(groups)));
        std::vector<Profile*> pending;
        std::exception_ptr failure;
        for (size_t i=0;i<groups;i+=batch) {
            const auto stop=std::min(i+batch,groups);
            pending.clear();
            for (size_t j=i;j<stop;++j) {
                for (const auto& end:fragments[starts[j]]) {
                    auto* p=end.profile;
                    if (p->active) continue;
                    p->active=true;
                    pending.push_back(p);
                }
            }
            #pragma omp taskloop shared(spellings,pending,failure)
            for (size_t j=0;j<pending.size();++j) {
                try {
                    auto& p=*pending[j];
                    p.options=spellings.emit(p.bases,p.quality);
                    if (p.options.empty()) throw std::logic_error("Missing reference exposure");
                } catch (...) {
                    #pragma omp critical(chiasm_placement_failure)
                    { if (!failure) failure=std::current_exception(); }
                }
            }
            if (failure) std::rethrow_exception(failure);
            for (size_t j=i;j<stop;++j) {
                Template t;
                t.count=starts[j+1]-starts[j];
                for (const auto& e:fragments[starts[j]]) t.add(e.profile->options,e.side,e.quality);
                t.finish();
                visit(t,fragments[starts[j]]);
            }
            for (auto* p:pending) { p->active=false; std::vector<Emission>().swap(p->options); }
        }
    };
    // Compare the storage work for the prefix with the suffix that could
    // be avoided. This choice affects only whether to attempt a proof.
    const auto bases=[&](const Edit& e){return double(ref.size()+e.inserted.size()-e.removed);};
    double saved=0., prefix=ref.size();
    size_t plus=0, minus=0;
    for (const auto& e:paths) prefix+=bases(e);
    bool bounded=std::isfinite(target) && chimera>0. && chimera<1.;
    for (const auto& e:ordinary) {
        saved+=bases(e);
        plus=std::max(plus,e.inserted.size());
        minus=std::max(minus,size_t(e.removed));
        // A deletion spanning an unknown base can join two reference
        // runs. The simple exposure bound need not hold then.
        if (std::string_view(ref).substr(e.start-lo,e.removed).find('N')!=std::string_view::npos)
            bounded=false;
    }
    if (bounded && saved>prefix) {
        EvidenceBound bound(chimera,ordinary.size());
        const Spellings primary(ref,lo,paths,error,plus);
        evaluate(primary,[&](const Template& row,const auto& fragment){
            double q=1., n=INFINITY, largest=0.;
            for (const auto& e:fragment) {
                q*=std::pow(10.,-.1*e.quality);
                const auto s=double(primary.starts(e.profile->bases.size()));
                n=std::min(n,s); largest=std::max(largest,s);
            }
            // Inside a valid run, a d-letter edit adds or removes at
            // most d starts. The geometric mean lies between the extrema.
            bound.add(row,q,std::max(0.,1.-minus/n),1.+plus/n,largest);
        });
        if (bound.excludes(target,haploid)) return std::nullopt;
    }
    Genotypes fit(paths.size(),ordinary.size()+1,chimera,haploid);
    evaluate(Spellings(ref,lo,options,error),[&](const Template& t,const auto&){fit.add(t);});
    return fit.infer();
}

}  // namespace chiasm::junction
