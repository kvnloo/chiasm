#pragma once
#ifdef _OPENMP
#include <omp.h>
#endif
#include "sv_placement.hpp"

namespace chiasm::junction {

struct Template {
    struct State {
        double strand[2] = {1.,1.};
        double exposure = 1.;
        double weight() const { return strand[0] * strand[1]; }
    };
    std::vector<State> path;
    size_t count = 1;
    int ends = 0;
    void add(const std::vector<Emission>& obs, int side, int quality) {
        if (obs.empty()) return;
        if (!ends) path.resize(obs.size());
        ++ends;
        const double wrong = std::pow(10., -0.1 * quality);
        for (size_t i=0; i<path.size(); ++i) {
            const auto& e = obs[i];
            const double w = e.exposure ? wrong + (1.-wrong)*e.weight : 0.;
            path[i].strand[side] *= w;
            path[i].exposure *= e.exposure;
        }
    }
    void finish() {
        // One fragment start, even with two aligned ends. The geometric
        // mean is exactly the single exposure for equal-length mates.
        if (ends > 1) for (auto& x : path) x.exposure = std::pow(x.exposure, 1. / ends);
    }
};

// A component models one local jump on each homolog. Conditional on a change,
// one and two non-reference copies have equal mass; each non-reference copy
// chooses a distinct spelling uniformly (both copies may choose the same one).
// Ordered homolog assignments are collapsed only after summing their priors.
struct Hypothesis {
    size_t first, second;
    double mass;  // log likelihood ratio + log conditional genotype prior
};

struct Prediction {
    size_t path;  // nonzero: path 0 is the reference
    std::array<double, 3> dosage = {-INFINITY, -INFINITY, -INFINITY};
    std::array<double, 2> alternate = {};
    double reference = 0.;
    bool haploid;

    int support() const { return static_cast<int>(std::llround(alternate[0] + alternate[1])); }

    // Return log posterior masses on the same unnormalized scale. The first
    // class includes both the all-reference hypothesis and other edits.
    std::array<double, 3> posterior(double log_prior_odds) const {
        return {log_sum_exp(log_prior_odds, dosage[0]), dosage[1], dosage[2]};
    }
    double allele_bf(double log_prior_odds) const {
        return log_sum_exp(dosage[1], dosage[2]) - log_sum_exp(0., dosage[0] - log_prior_odds);
    }
};

struct Evidence {
    double log_bf = -INFINITY;
    bool tied = false;
    double shared_reference = 0.;
    std::vector<Prediction> winners;
    std::vector<Hypothesis> assignments;
};

// A run is an interval of consecutive alleles with *identical* mass
// and exposure for this template. Identical cells of the pair likelihood
// matrix form rectangles. Sweep their row boundaries, retaining only the
// column difference vector. This costs sum(runs^2) plus one pass over the
// diplotypes, not one pass over the diplotypes per physical molecule.
class Genotypes {
    struct Run {
        size_t first;
        double weight, exposure;
    };
    struct Row {
        std::vector<Run> runs;
        std::vector<Template::State> support;
        size_t count;
    };
    struct Change { size_t row, run; };
    std::vector<Row> rows;
    const size_t k, m;
    const double noise;
    const bool haploid;

    double score(const Row& row, const Run& a, const Run& b) const {
        double starts = a.exposure + b.exposure;
        double pair = starts ? (a.weight + b.weight)/starts : 0.;
        return std::log((noise + pair)/(noise + row.runs.front().weight));
    }

    struct Pair { size_t i, j; };

    // For a pair of alleles let e be its start exposure, u=w+noise*e,
    // q the reference u, and M the largest u for this molecule. Then
    //   log((u+v)/(2q)) <= h(u) + h(v),  h(u)=log((u+b)/(q+b)),
    // b=q above q, b=M below. With both above this follows from
    // (u-q)(v-q)>=0; replacing v<q by q costs at least -h(v), even if
    // u=M. AM-GM gives -log((e+f)/2)<=-(log e+log f)/2. Add the two
    // bounds over molecules using the same runs as the exact products.
    // At each row the already visited diagonal and reference pairs lower
    // bound the running log sum. A new summand below that by two log
    // machine epsilons adds exactly zero in log_sum_exp, with another
    // full mantissa in reserve. Never use a future best or condition the
    // null on a subset of paths. A failed bound uses the full sweep.
    bool plan(std::vector<Pair>& terms) const {
        if (haploid || !std::isnormal(noise) || noise<=0.) return false;
        double budget=0.;
        for (const auto& t:rows) {
            const auto nr=static_cast<double>(t.runs.size());
            budget+=nr*(nr-k-3);
        }
        if (budget<=0.) return false;
        struct Summary {
            long double upper=0., base=0., homo=0.;
            void push(const Summary& x) {
                upper+=x.upper; base+=x.base; homo+=x.homo;
            }
        };
        std::vector<Summary> v(k+m);
        for (const auto& row:rows) {
            const auto& ref=row.runs.front();
            if (ref.exposure!=1.) return false;
            const double q=ref.weight+noise;
            double high=q;
            for (const auto& r:row.runs) {
                if (!(r.exposure>0.)) return false;
                high=std::max(high,r.weight+noise*r.exposure);
            }
            Summary prev;
            for (const auto& r:row.runs) {
                const double u=r.weight+noise*r.exposure;
                const double b=u>=q ? q : high;
                const double h=std::log((u+b)/(q+b))-.5*std::log(r.exposure);
                Summary now{h, score(row,ref,r), score(row,r,r)};
                if (!std::isfinite(h) || !std::isfinite(now.base) || !std::isfinite(now.homo)) return false;
                v[r.first].push({(now.upper-prev.upper)*row.count,
                                 (now.base-prev.base)*row.count,
                                 (now.homo-prev.homo)*row.count});
                prev=now;
            }
        }
        for (size_t i=1;i<v.size();++i) v[i].push(v[i-1]);
        const double width=-2*std::log(std::numeric_limits<double>::epsilon());
        const double two=std::log(2.);
        long double lower=-INFINITY;
        auto path=[this](size_t i) { return i ? i+k : 0; };
        for (size_t y=0;y<m;++y) {
            const size_t j=path(y);
            for (size_t x=0;x<=y;++x) {
                const size_t i=path(x);
                if (v[i].upper+v[j].upper+(i==j ? 0. : two) < lower-width) continue;
                // Cost comparison only: if explicit products cost more
                // than rectangular run updates, use the latter for all.
                budget-=rows.size();
                if (budget<=0.) return false;
                terms.push_back({i,j});
            }
            lower=std::max({lower,v[j].homo,v[j].base+(y ? two : 0.)});
        }
        return true;
    }
    template<class Visit>
    void contract(const std::vector<Pair>& terms, Visit visit) const {
        const size_t n=k+m;
        // Accumulate at run boundaries. A structural allele is paired with
        // every path, including all ordinary edits, in the original order.
#ifdef _OPENMP
        const size_t batch=std::min(k,static_cast<size_t>(omp_get_num_threads()));
#else
        const size_t batch=std::min(k,static_cast<size_t>(1));
#endif
        std::vector<std::vector<long double>> lines(batch,std::vector<long double>(n));
        for (size_t start=1;start<=k;start+=batch) {
            const size_t active=std::min(batch,k+1-start);
            auto add_line=[&](size_t index) {
                auto& diff=lines[index];
                std::fill(diff.begin(),diff.end(),0.);
                const size_t j=start+index;
                for (const auto& row:rows) {
                    const auto& t=row.support[j];
                    const Run other{j,t.weight(),t.exposure};
                    long double prev=0.;
                    for (const auto& r:row.runs) {
                        long double now=score(row,r,other);
                        diff[r.first]+=(now-prev)*row.count;
                        prev=now;
                    }
                }
            };
            #pragma omp taskloop shared(add_line) grainsize(1) if(active>1)
            for (size_t j=0;j<active;++j) add_line(j);
            for (size_t j=0;j<active;++j) {
                long double s=0.;
                for (size_t i=0;i<n;++i) {
                    s+=lines[j][i];
                    if (i<=start+j) visit(i,start+j,static_cast<double>(s));
                    else if (i>k) visit(start+j,i,static_cast<double>(s));
                }
            }
        }
        // The remaining ordered terms share one column map per molecule.
        std::vector<const Run*> cells(n);
        std::vector<long double> products(terms.size());
        for (const auto& row:rows) {
            size_t end=n;
            for (auto p=row.runs.rbegin();p!=row.runs.rend();++p) {
                std::fill(cells.begin()+p->first,cells.begin()+end,&*p);
                end=p->first;
            }
            for (size_t i=0;i<terms.size();++i) {
                const auto [a,b]=terms[i];
                products[i]+=static_cast<long double>(score(row,*cells[a],*cells[b]))*row.count;
            }
        }
        for (size_t i=0;i<terms.size();++i)
            visit(terms[i].i,terms[i].j,static_cast<double>(products[i]));
    }
    template<class Visit>
    void sweep(Visit visit) const {
        std::vector<long double> diff(k+m);
        if (haploid) {
            for (const auto& row : rows) {
                long double last = 0.;
                for (const auto& a : row.runs) {
                    long double z = score(row,a,a);
                    diff[a.first] += (z - last) * row.count;
                    last = z;
                }
            }
            long double sum = 0.;
            for (size_t i = 0; i < diff.size(); ++i) {
                sum += diff[i];
                visit(i, i, static_cast<double>(sum));
            }
            return;
        }
        {
            std::vector<Pair> terms;
            if (plan(terms)) { contract(terms,visit); return; }
        }
        std::vector<std::vector<Change>> changes(k+m);
        for (size_t row=0;row<rows.size();++row) {
            const auto& runs=rows[row].runs;
            for (size_t r=0;r<runs.size();++r) changes[runs[r].first].push_back({row,r});
        }
        // When a template advances from run r-1 to r, its score at
        // (r-1,b) is the previous value in column run b. Carry it forward
        // instead of evaluating the same logarithm twice. Space is linear
        // in the run table, independent of the number of diplotypes.
        std::vector<size_t> offset;
        offset.reserve(rows.size());
        size_t total = 0;
        for (const auto& row : rows) {
            offset.push_back(total);
            total += row.runs.size();
        }
        std::vector<double> previous(total);
#ifdef _OPENMP
        const size_t team = omp_get_num_threads();
#else
        const size_t team = 1;
#endif
        for (size_t i = 0; i < diff.size(); ++i) {
            // Column runs are independent. Each additional stripe must
            // locate its first run (binary search) and evaluate at most
            // two scores at its left boundary. Amortize that overhead
            // against the number of score evaluations for this row.
            size_t work = 0, overhead = 0;
            for (auto c : changes[i]) {
                size_t n = rows[c.row].runs.size();
                work += n;
                overhead += std::bit_width(n) + 2;
            }
            size_t stripes = overhead ? std::clamp(work / overhead, size_t{1}, team) : 1;
            auto update = [&](size_t stripe) {
                const size_t lo = diff.size() * stripe / stripes;
                const size_t hi = diff.size() * (stripe + 1) / stripes;
                for (auto [t,r] : changes[i]) {
                    const auto& row = rows[t];
                    const auto& runs = row.runs;
                    auto b = runs.begin();
                    long double last = 0.;
                    if (lo) {
                        b = std::lower_bound(b,runs.end(),lo,
                                [](const auto& a, size_t j) { return a.first < j; });
                        if (b == runs.end() || b->first >= hi) continue;
                        // Run zero starts at zero. Do not read any other
                        // stripe's mutable state to recover this boundary.
                        last = score(row,runs[r],b[-1]);
                        if (r) last -= score(row,runs[r-1],b[-1]);
                    }
                    auto* cache = previous.data() + offset[t] + (b-runs.begin());
                    for (; b != runs.end() && b->first < hi; ++b, ++cache) {
                        double current = score(row,runs[r],*b);
                        long double z = current;
                        if (r) z -= *cache;
                        *cache = current;
                        diff[b->first] += (z - last) * row.count;
                        last = z;
                    }
                }
            };
            if (stripes == 1) update(0);
            else {
                #pragma omp taskloop shared(update) grainsize(1)
                for (size_t part = 0; part < stripes; ++part) update(part);
            }
            long double sum = 0.;
            for (size_t j = 0; j <= i; ++j) {
                sum += diff[j];
                visit(j, i, static_cast<double>(sum));
            }
        }
    }
public:
    // Path 0 is the reference, 1..k are structural alleles. The other
    // m-1 paths are distinct ordinary indels observed at these breakpoints.
    Genotypes(size_t structural, size_t ordinary, double chimera, bool one_copy)
        : k(structural), m(ordinary),
          noise(chimera / (1 - chimera)), haploid(one_copy) {}

    void add(const Template& t) {
        if (t.path.empty()) return;
        if (t.path.size() != k+m) throw std::logic_error("Incomplete molecule likelihood");
        Row row;
        row.count = t.count;
        row.support.assign(t.path.begin(), t.path.begin()+k+1);
        for (size_t j=0; j<t.path.size(); ++j) {
            const auto& v = t.path[j];
            if (j && row.runs.back().weight == v.weight() && row.runs.back().exposure == v.exposure) continue;
            row.runs.push_back({j, v.weight(), v.exposure});
        }
        row.runs.shrink_to_fit();
        rows.emplace_back(std::move(row));
    }

    Evidence infer() const {
        Evidence out;
        if (rows.empty() || !k) return out;
        const double log_k = std::log(static_cast<double>(k));
        const double log_m = std::log(static_cast<double>(m));
        const double log_two = std::log(2.);
        double null = -INFINITY;
        std::vector<double> single(k+1,-INFINITY);
        auto& pairs = out.assignments;
        // Under no structural change both copies are independent draws
        // from the reference and the observed ordinary gap spellings.
        // Under one structural change the remaining copy has the same law.
        sweep([&](size_t i, size_t j, double likelihood) {
            const bool a = i && i <= k, b = j && j <= k;
            if (!a && !b) {
                double prior = haploid ? -log_m : -2*log_m + (i!=j ? log_two : 0.);
                null = log_sum_exp(null, likelihood + prior);
            } else if (a && b) {
                double prior = haploid ? -log_k : -2*log_k - (i==j ? log_two : 0.);
                pairs.push_back({i,j,likelihood + prior});
            } else {
                const size_t s = a ? i : j;
                single[s] = log_sum_exp(single[s],likelihood - log_m);
            }
        });
        if (!haploid) for (size_t j=1; j<=k; ++j)
            pairs.push_back({0,j,single[j] - log_two - log_k});
        double maximum = -INFINITY;
        std::pair<size_t,size_t> best;
        for (auto& g : pairs) {
            g.mass -= null;
            out.log_bf = log_sum_exp(out.log_bf,g.mass);
            if (g.mass > maximum) {
                maximum = g.mass;
                best = {g.first,g.second};
                out.tied = false;
            } else if (g.mass == maximum) out.tied = true;
        }
        if (out.tied) return out;
        auto add = [&](size_t h, size_t other) {
            Prediction p{};
            p.path = h;
            p.haploid = haploid;
            for (const auto& g : pairs) {
                const size_t dosage = (g.first == h) + (g.second == h);
                p.dosage[dosage] = log_sum_exp(p.dosage[dosage], g.mass);
            }
            // A template earns only the probability contrast between this edit
            // and reference. Two different non-reference homologs divide that
            // credit in proportion to their sequence likelihoods. The two ends
            // of a fragment can share credit but cannot vote independently.
            auto contrast = [&](double a, double b) { return (a - b) / (a + b + 2 * noise); };
            long double forward = 0., reverse = 0., reference = 0.;
            for (const auto& t : rows) {
                const auto& a = t.support[h];
                const auto& r = t.support[0];
                double d = t.count * contrast(a.weight(), r.weight());
                if (d <= 0.) { reference -= d; continue; }
                if (other && other != h)
                    d *= a.weight() / (a.weight() + t.support[other].weight());
                double f = std::max(0., contrast(a.strand[0], r.strand[0]));
                double b = std::max(0., contrast(a.strand[1], r.strand[1]));
                if (f + b > 0.) {
                    forward += d * f / (f + b);
                    reverse += d * b / (f + b);
                }
            }
            p.reference = static_cast<double>(reference);
            p.alternate = {static_cast<double>(forward), static_cast<double>(reverse)};
            out.winners.push_back(p);
        };
        auto [a, b] = best;
        if (a && a != b) {
            add(a,b);
            // For a gap present in both winning spellings, reference
            // support is the contrast against the better of the two on
            // each molecule, not the sum of both reference contrasts.
            long double shared=0.;
            for(const auto& row:rows) {
                double alt=std::max(row.support[a].weight(),row.support[b].weight());
                double ref=row.support[0].weight();
                if(ref>alt) shared+=row.count*(ref-alt)/(ref+alt+2*noise);
            }
            out.shared_reference=static_cast<double>(shared);
        }
        add(b, a);
        return out;
    }
};

}  // namespace chiasm::junction
