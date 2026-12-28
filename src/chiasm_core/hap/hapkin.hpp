#pragma once
// Several persons called together: related ones, or two who only are of one species. Every person has an engine of its own, which reads, phases and judges
// the reads of this person. The engines of a chunk run side by side in threads of their own and meet wherever one of them decides something that the others
// can tell about: which changes are looked at, which haplotypes are compared, and how likely every pair of them is before the person's own reads
#include <condition_variable>
#include <mutex>
#include "happhase.hpp"
namespace hap {
// mother and father of every person, by number; -1: nothing is known of them, -2: they have no copy of this contig
typedef std::vector<std::array<int, 2>> Parents;

// So many threads work at a time. One that waits for its relatives leaves its seat to another
class Seats {
    std::mutex lock;
    std::condition_variable left;
    int free;

  public:
    explicit Seats(int n) : free(n) {}
    void take() {
        std::unique_lock<std::mutex> l(lock);
        left.wait(l, [&] { return free > 0; });
        --free;
    }
    void leave() {
        {
            std::lock_guard<std::mutex> l(lock);
            ++free;
        }
        left.notify_one();
    }
};
// Mutations per base and generation. All other rates of mutation are learned relative to that of substitutions
static constexpr double PER_GENERATION = 1.2e-8;
// The engines of one chunk. share: every engine brings something, and when all have come, f works on what they brought, in the order of the persons
class Meeting {
  public:
    const Parents& parents;

  private:
    Seats& seats;
    std::mutex lock;
    std::condition_variable turn;
    std::vector<void*> brought;
    std::vector<const char*> what;
    int in = 0;
    long round = 0;
    bool broken = false;

  public:
    struct Broken : std::runtime_error {
        Broken() : std::runtime_error("the engine of a relative has failed") {}
    };
    // What the reads of one place show against the truth is often a property of the place, and then the reads of all persons show it. Share of the repeats
    // that err alike in all of them; share of the artefacts that belong to the place, at single sites and in windows. And what tells about these shares:
    // log-odds of the former, repeat by repeat; how many artefacts of places there were, and of single persons. fresh: changes per base that a copy of the
    // genome of a child has and its parent has not, those included that most of the cells have come to share since
    struct Alike {
        double repeats = 0, artefacts[2] = {0, 0}, fresh = PER_GENERATION;
        std::vector<double> odds{};
        std::array<double, 2> place{0, 0}, person{0, 0};
        double now[2] = {0, 0};  // of the place at hand: chance of an artefact of the place, and number of those of single persons
        void count(int kind) {
            place[kind] += now[0];
            person[kind] += now[1];
        }
    };
    Alike alike;
    Meeting(const Parents& f, Seats& s) : parents(f), seats(s), brought(f.size()), what(f.size()) {}
    template <class T, class F>
    void share(int me, const char* name, T& mine, F f) {
        std::unique_lock<std::mutex> l(lock);
        if (broken) throw Broken();
        brought[me] = &mine;
        what[me] = name;
        if (++in < (int)brought.size()) {
            const long r = round;
            seats.leave();
            turn.wait(l, [&] { return round != r || broken; });
            const bool met = round != r;
            l.unlock();
            seats.take();
            if (!met) throw Broken();
            return;
        }
        in = 0;
        for (auto* w : what)
            if (std::strcmp(w, name)) {
                broken = true;
                turn.notify_all();
                throw std::logic_error(std::string("relatives meet for different reasons: ") + w + ", " + name);
            }
        std::vector<T*> all;
        for (auto* p : brought) all.push_back(static_cast<T*>(p));
        try {
            f(all);
        } catch (...) {
            broken = true;
            turn.notify_all();
            throw;
        }
        ++round;
        turn.notify_all();
    }
    // after an error: nobody waits any longer
    void fail() {
        std::lock_guard<std::mutex> l(lock);
        broken = true;
        turn.notify_all();
    }
};

// What one person knows of a place where n alleles are possible, the first of them that of the reference: log-odds of every pair of them before any read
// (prior, relative to two references), log-chance of its reads for every pair (reads), and, when the persons have met, what the others add to the
// log-odds of every pair (kin); all n x n and symmetric. fresh: log-chance that one copy changes from one allele to another within a generation
// A repeat errs in its own way at every place, and in the same way in the reads of all persons, if one kind of machine has read them. law: chance of
// every pair of effects on the two strands; by: how well the reads fit each of them, for every pair of alleles (at: its number, or -1)
struct Allele2 {
    int n = 0;
    std::vector<double> prior, reads, fresh, kin;
    std::vector<Told::Strands> by;
    std::vector<int> at_;
    const std::array<double, NSH * NSH>* law = nullptr;
    // What else than a change of the sample can show an allele in the reads of a person who has not got it. by: for each machine, an artefact. rate:
    // log-chance of it at a place; like: how much likelier it makes the reads than a pair of other alleles alone, as a logarithm: for every pair (a * n +
    // b). other: log-odds that a few of the cells have the allele, where all others have two copies of the reference. Artefacts often belong to the place,
    // and then the reads of all persons show them. active: chance that this is what the reads show, after all that all have said
    struct Rival {
        struct One {
            double rate;
            std::vector<double> like;
        };
        int allele;
        std::vector<One> by{};
        double other = NEG, active = 0;
        bool against(const std::array<int, 2>& t) const { return allele != t[0] && allele != t[1]; }
        // Log-odds that artefacts of any machine show the allele to a person with this pair, if the share `place` of them belongs to places and does not
        // count here
        double odds(int pair, double place) const {
            double s = 0;
            for (auto& y : by) s += lse(0, std::log1p(-place) + y.rate + y.like[pair]);
            return s > 0 ? s + std::log(-std::expm1(-s)) : NEG;
        }
        // By how much the reads are likelier if machine m has the artefact of the place, and the others may have one of their own
        double given(int pair, double place, int m) const {
            double s = 0;
            for (int k = 0; k < (int)by.size(); ++k) s += k == m ? by[k].like[pair] : lse(0, std::log1p(-place) + by[k].rate + by[k].like[pair]);
            return s;
        }
    };
    std::vector<Rival> rivals;  // in one order for all persons
    int kind = 0;               // 0: at a single site, 1: in a window
    std::vector<double> post;   // log-chance of every pair after all that all have said, relative to the best one
    int copies = 2;             // of the contig in this person, who with a single one has pairs of equal alleles only
    // of a child, for every pair: log-odds that the first allele comes from the mother and the second one from the father; and that one of them is new
    std::vector<double> turn, born;
    explicit Allele2(int n_ = 0, int copies_ = 2)
        : n(n_),
          prior(n_ * n_, NEG),
          reads(n_ * n_, 0.0),
          fresh(n_ * n_, NEG),
          kin(n_ * n_, NEG),
          post(n_ * n_, NEG),
          copies(copies_),
          turn(n_ * n_, 0.0),
          born(n_ * n_, NEG) {}
    double& at(std::vector<double>& v, int a, int b) { return v[(size_t)a * n + b]; }
    void put(std::vector<double>& v, int a, int b, double x) { v[(size_t)a * n + b] = v[(size_t)b * n + a] = x; }
};
// Copies of one species share their history: of n copies of a place, the reference among them, one more has an allele that k of them have with a chance in
// proportion to k, and a new one with a small one (Hoppe's urn). For the four copies of two parents this gives, relative to the chances of either pair by
// itself, the factor below. A child has one copy from each of its parents, or a single one, from the mother if she has any; now and then a copy has
// changed on the way. What the place itself adds to the reads of all persons, artefacts or a way to err, is summed over
inline void inherit(const Parents& parents, const std::vector<Allele2*>& P, Meeting::Alike& alike) {
    const int np = (int)P.size(), n = P[0]->n;
    // the two founders: the parents of the children, or two persons without; children: all others
    int who[2] = {-1, -1};
    std::vector<int> children;
    for (int p = 0; p < np; ++p)
        if (parents[p][0] >= 0 || parents[p][1] >= 0) {
            children.push_back(p);
            for (int z : {0, 1})
                if (parents[p][z] >= 0) who[z] = parents[p][z];
        }
    for (int p = 0; p < np && children.empty(); ++p) who[who[0] >= 0] = p;
    for (auto* x : P) std::fill(x->kin.begin(), x->kin.end(), 0.0);
    // By how much what else can show an allele raises the weight of a pair of a person, as a logarithm: nothing of the kind, or one of these causes
    auto raised = [&](const Allele2& x, const std::array<int, 2>& t, double place) {
        const int pair = t[0] * n + t[1];
        double s = 0;
        for (auto& r : x.rivals)
            if (r.against(t)) {
                s = lse(s, r.odds(pair, place));
                if (!pair) s = lse(s, r.other);
            }
        return s;
    };
    // Pairs of alleles that matter: within e^-50 of the best one by prior and reads and, where there are many, the best of them. w: their weight, with
    // all that can explain the reads
    struct Pairs {
        Allele2* x = nullptr;
        std::vector<std::array<int, 2>> v;
        std::vector<double> l, w, post, old, first;  // old: the part of post without a new allele; first: that with the first allele from the mother
        std::vector<const Told::Strands*> by;
        void scale() {
            const double top = l.empty() ? 0 : *std::max_element(l.begin(), l.end());
            for (double x : l) w.push_back(std::exp(x - top));
        }
    };
    auto pairs = [&](Allele2& x, bool own) {
        std::vector<std::pair<double, std::array<int, 2>>> v;
        Pairs r;
        r.x = &x;
        double top = NEG;
        for (int a = 0; a < n; ++a)
            for (int b = a; b < n; ++b)
                if (const double l = x.at(x.prior, a, b), m = x.at(x.reads, a, b); l > NEG && m > NEG) {
                    v.push_back({l + m + raised(x, {a, b}, 0), {a, b}});
                    top = std::max(top, v.back().first);
                }
        std::erase_if(v, [&](const auto& t) { return t.first < top - 50; });
        std::stable_sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        if (v.size() > 60) v.resize(60);
        for (auto& [l, t] : v) {
            // the genotype of a child follows from those of its parents, and not from its own prior
            r.v.push_back(t);
            r.l.push_back(l - top - (own ? x.at(x.prior, t[0], t[1]) : 0));
            const int k = x.at_.empty() ? -1 : x.at_[(size_t)t[0] * n + t[1]];
            r.by.push_back(k < 0 ? nullptr : &x.by[k]);
        }
        r.scale();
        r.post.assign(r.v.size(), 0.0);
        r.old = r.first = r.post;
        return r;
    };
    // a parent of whom nothing is known has as many copies as the child
    Allele2 none(n, children.empty() ? P[who[0]]->copies : P[children[0]]->copies);
    for (auto* x : P)
        if (none.prior[0] <= NEG || x->copies == none.copies) none.prior = x->prior;
    for (auto& r : P[0]->rivals) none.rivals.push_back({r.allele});
    std::array<Pairs, 2> F;
    std::vector<Pairs> K;
    for (int z : {0, 1}) F[z] = pairs(who[z] >= 0 ? *P[who[z]] : none, false);
    for (int c : children) K.push_back(pairs(*P[c], true));
    // Chance that a copy with allele a is passed on as b
    std::vector<double> move((size_t)n * n, 0.0);
    {
        Allele2& x = *P[children.empty() ? 0 : children[0]];
        for (int a = 0; a < n; ++a) {
            double stay = 1;
            for (int b = 0; b < n; ++b)
                if (a != b) stay -= move[(size_t)a * n + b] = std::exp(std::clamp(x.fresh[(size_t)a * n + b], -300.0, -3.0));
            move[(size_t)a * n + a] = std::max(0.5, stay);
        }
    }
    // Alleles come from one another. What a set of them costs, in log-odds, if each arose once and in the likeliest way: by itself, or from another one,
    // which saves what the prior of a pair is above that of two that arose apart
    auto mean = [](double x, double y) { return x > NEG && y > NEG ? 0.5 * (x + y) : std::max(x, y); };
    auto lone = [&](Allele2& x, int a) { return x.at(x.prior, x.copies == 2 ? 0 : a, a); };
    auto one = [&](int a) { return mean(lone(*F[0].x, a), lone(*F[1].x, a)); };
    auto two = [&](int a, int b) { return mean(F[0].x->at(F[0].x->prior, a, b), F[1].x->at(F[1].x->prior, a, b)); };
    auto cost = [&](const int* v, int k) {
        double s = 0, best[4] = {0, 0, 0, 0};
        bool in[4] = {};
        for (int i = 0; i < k; ++i) s += one(v[i]);
        for (int n = 0; n < k; ++n) {  // the tree with the largest savings
            int at = -1;
            for (int i = 0; i < k; ++i)
                if (!in[i] && (at < 0 || best[i] > best[at])) at = i;
            s += best[at];
            in[at] = true;
            for (int i = 0; i < k; ++i)
                if (const double x = in[i] ? NEG : two(v[at], v[i]); x > NEG) best[i] = std::max(best[i], x - one(v[at]) - one(v[i]));
        }
        return s;
    };
    // factor of the urn: k copies of an allele in one person, l in the other
    auto urns = [&](const std::array<int, 2>& x, const std::array<int, 2>& y) {
        static const double LF[6] = {0, 0, 0.6931471805599453, 1.791759469228055, 3.178053830347946, 4.787491742782046};  // log (n!)
        double s = 0;
        int rx = 0, ry = 0, d[4], m = 0;  // copies with the reference, and the other alleles
        const int seen[4] = {x[0], x[1], y[0], y[1]}, nx = F[0].x->copies, ny = F[1].x->copies;
        for (int i = 0; i < 4; ++i) {
            const int a = seen[i];
            if (std::find(seen, seen + i, a) != seen + i) continue;
            const int k = (x[0] == a) + (nx == 2 && x[1] == a), l = (y[0] == a) + (ny == 2 && y[1] == a);
            if (!a) {
                rx = k;
                ry = l;
                continue;
            }
            d[m++] = a;
            if (k && l) s += LF[k + l - 1] - LF[k - 1] - LF[l - 1];
        }
        auto own = [&](const std::array<int, 2>& t) {
            int v[2], k = 0;
            for (int i : {0, 1})
                if (t[i] && (!k || t[i] != v[0])) v[k++] = t[i];
            return cost(v, k);
        };
        return s + LF[rx + ry] - LF[rx] - LF[ry] + LF[nx] + LF[ny] - LF[nx + ny] + cost(d, m) - own(x) - own(y);
    };
    const size_t A = F[0].v.size(), B = F[1].v.size(), AB = A * B;
    std::vector<double> U(AB), R(AB), Q(AB), f(A), g(B), y(B);
    // all factors are relative to the largest one of their kind, so that no product leaves the range of numbers
    for (size_t i = 0; i < A; ++i)
        for (size_t j = 0; j < B; ++j) U[i * B + j] = urns(F[0].v[i], F[1].v[j]);
    {
        const double most = AB ? *std::max_element(U.begin(), U.end()) : 0;
        for (double& x : U) x = std::exp(x - most);
    }
    // What a child can get: allele a from its mother and b from its father. The chance of that is a product, so that the pairs of a child are summed over
    // allele by allele. of: the alleles of its pairs, -1: no copy, for a child with a single one; at: the numbers of both for every pair; up: chance that
    // a pair of either parent passes an allele on, in any way (0) and without a change (1); X, s: weights of its pairs, by both alleles, and what they come
    // to for every pair of its parents
    struct Child {
        std::vector<int> of;
        std::vector<std::array<int, 2>> at;
        std::vector<double> up[2][2], X, s;
    };
    std::vector<Child> kids(K.size());
    for (size_t k = 0; k < K.size(); ++k) {
        Child& x = kids[k];
        const bool one = K[k].x->copies == 1;
        for (auto& t : K[k].v)
            for (int a : {t[0], one ? -1 : t[1]}) x.of.push_back(a);
        std::sort(x.of.begin(), x.of.end());
        x.of.erase(std::unique(x.of.begin(), x.of.end()), x.of.end());
        auto nth = [&](int a) { return (int)(std::lower_bound(x.of.begin(), x.of.end(), a) - x.of.begin()); };
        for (auto& t : K[k].v) x.at.push_back({nth(t[0]), nth(one ? -1 : t[1])});
        // a single copy comes from the parent who has two or alone has any, else from either of them
        const auto& up = parents[children[k]];
        const int c0 = up[0] == -2 ? 0 : F[0].x->copies, c1 = up[1] == -2 ? 0 : F[1].x->copies;
        const double share = c0 == c1 ? 0.5 : c0 > c1;
        for (int z : {0, 1})
            for (int a : x.of)
                for (auto& t : F[z].v) {
                    const double w = z ? 1 : a < 0 ? 1 - share : one ? share : 1;
                    x.up[z][0].push_back(a < 0 ? w : w * 0.5 * (move[(size_t)t[0] * n + a] + move[(size_t)t[1] * n + a]));
                    x.up[z][1].push_back(a < 0 ? w : w * 0.5 * ((t[0] == a) + (t[1] == a)) * move[(size_t)a * n + a]);
                }
        x.s.resize(AB);
    }
    // Adds the weights of all that the persons can have. fit(x, i): what the place makes of the weight of pair i of a person; returns their sum
    std::vector<std::vector<double>> h(K.size());
    auto add = [&](double w, auto fit) {
        for (size_t i = 0; i < A; ++i) f[i] = F[0].w[i] * fit(F[0], i) * w;
        for (size_t j = 0; j < B; ++j) g[j] = F[1].w[j] * fit(F[1], j);
        for (size_t i = 0; i < A; ++i)
            for (size_t j = 0; j < B; ++j) R[i * B + j] = U[i * B + j] * f[i] * g[j];
        for (size_t k = 0; k < K.size(); ++k) {
            Child& x = kids[k];
            const size_t m = x.of.size();
            x.X.assign(m * m, 0.0);
            h[k].clear();
            for (size_t c = 0; c < K[k].v.size(); ++c) {
                const auto [a, b] = x.at[c];
                x.X[a * m + b] = x.X[b * m + a] = h[k].emplace_back(K[k].w[c] * fit(K[k], c));
            }
            std::fill(x.s.begin(), x.s.end(), 1e-300);
            for (size_t a = 0; a < m; ++a) {
                std::fill(y.begin(), y.end(), 0.0);
                for (size_t b = 0; b < m; ++b)
                    if (const double v = x.X[a * m + b]; v > 0)
                        for (size_t j = 0; j < B; ++j) y[j] += v * x.up[1][0][b * B + j];
                for (size_t i = 0; i < A; ++i)
                    if (const double p = x.up[0][0][a * A + i]; p > 0)
                        for (size_t j = 0; j < B; ++j) x.s[i * B + j] += p * y[j];
            }
            for (size_t t = 0; t < AB; ++t) R[t] *= x.s[t];
        }
        double all = 0;
        for (size_t i = 0; i < A; ++i)
            for (size_t j = 0; j < B; ++j) {
                F[0].post[i] += R[i * B + j];
                F[1].post[j] += R[i * B + j];
                all += R[i * B + j];
            }
        for (size_t k = 0; k < K.size(); ++k) {
            const Child& x = kids[k];
            const size_t m = x.of.size();
            for (size_t t = 0; t < AB; ++t) Q[t] = R[t] / x.s[t];
            for (int o : {0, 1}) {
                std::vector<double> W(m * B, 0.0);
                for (size_t a = 0; a < m; ++a)
                    for (size_t i = 0; i < A; ++i)
                        if (const double p = x.up[0][o][a * A + i]; p > 0)
                            for (size_t j = 0; j < B; ++j) W[a * B + j] += p * Q[i * B + j];
                for (size_t c = 0; c < K[k].v.size(); ++c) {
                    auto sum = [&](int a, int b) {
                        double s = 0;
                        for (size_t j = 0; j < B; ++j) s += W[a * B + j] * x.up[1][o][b * B + j];
                        return s;
                    };
                    const auto [a, b] = x.at[c];
                    const double first = sum(a, b), both = first + (a == b ? 0 : sum(b, a));
                    if (o) K[k].old[c] += h[k][c] * both;
                    else {
                        K[k].post[c] += h[k][c] * both;
                        K[k].first[c] += h[k][c] * first;
                    }
                }
            }
        }
        return all;
    };
    const auto told = [&](auto what) { return std::count_if(P.begin(), P.end(), what); };
    alike.now[0] = alike.now[1] = 0;
    if (const int nr = (int)P[0]->rivals.size()) {
        const double same = alike.artefacts[P[0]->kind];
        std::vector<Pairs*> all;
        for (auto& x : F) all.push_back(&x);
        for (auto& x : K) all.push_back(&x);
        // By person and pair: the weight as it is taken above, and without artefacts of the place
        std::vector<std::vector<double>> base, own;
        for (auto* x : all) {
            auto &u = base.emplace_back(), &v = own.emplace_back();
            for (auto& t : x->v) {
                u.push_back(raised(*x->x, t, 0));
                v.push_back(raised(*x->x, t, same));
            }
        }
        auto nth = [&](const Pairs& x) { return (size_t)(std::find(all.begin(), all.end(), &x) - all.begin()); };
        std::vector<double> part{add(1, [&](const Pairs& x, size_t i) { const size_t k = nth(x); return std::exp(own[k][i] - base[k][i]); })};
        // weight of the pairs that do not have the allele of rival r
        auto without = [](const Pairs& x, int r) {
            double s = 0;
            for (size_t i = 0; i < x.v.size(); ++i)
                if (x.x->rivals[r].against(x.v[i])) s += x.post[i];
            return s;
        };
        double person = 0, place = 0;
        for (size_t k = 0; k < all.size(); ++k)
            for (size_t i = 0; i < all[k]->v.size(); ++i)
                for (auto& r : all[k]->x->rivals)
                    if (r.against(all[k]->v[i])) {
                        const double p = all[k]->post[i] * std::exp(r.odds(all[k]->v[i][0] * n + all[k]->v[i][1], same) - own[k][i]);
                        r.active += p;
                        person += p;
                    }
        for (int r = 0; r < nr; ++r)
            for (int m = 0;; ++m) {
                double w = 0, k = 0;
                for (auto* x : P)
                    if (m < (int)x->rivals[r].by.size()) w += std::exp(x->rivals[r].by[m].rate), ++k;
                if (!k) break;
                // who has the allele does not show it
                auto shown = [&](const Pairs& x, size_t i) {
                    const size_t k = nth(x);
                    const auto& y = x.x->rivals[r];
                    return std::exp((y.against(x.v[i]) && !y.by.empty() ? y.given(x.v[i][0] * n + x.v[i][1], same, m) : own[k][i]) - base[k][i]);
                };
                double most = same * w / k;
                for (auto* x : all) {
                    double sum = 0;
                    for (size_t i = 0; i < x->v.size(); ++i) sum += x->w[i] * shown(*x, i);
                    most *= sum;
                }
                if (most < 1e-12 * part[0]) continue;  // no quality can tell
                std::vector<double> before;
                for (auto* x : all) before.push_back(without(*x, r));
                part.push_back(add(same * w / k, shown));
                place += part.back();
                for (size_t k = 0; k < all.size(); ++k) all[k]->x->rivals[r].active += without(*all[k], r) - before[k];
            }
        const double sum = part[0] + place;
        if (sum > 0) {
            alike.now[0] = place / sum;
            alike.now[1] = person / sum;
            for (auto* x : all)
                for (auto& r : x->x->rivals) r.active /= sum;
        }
    } else if (alike.repeats > 0 && told([](const Allele2* x) { return x->law; }) > 1) {
        const double same = alike.repeats, n = (double)told([](const Allele2* x) { return x->law; });
        const double apart = add(1 - same, [](const Pairs&, size_t) { return 1.0; });
        // The effects in the order of what each can add at most. A person without reads there has nothing to say of them
        std::vector<std::pair<double, std::array<int, 2>>> line;
        double rest = 0, one = 0;
        for (int q = 0; q < NSH; ++q)
            for (int p = 0; p < NSH; ++p) {
                double w = 0;
                for (auto* x : P)
                    if (x->law) w += (*x->law)[q * NSH + p] / n;
                auto most = [&](const Pairs& x) {
                    double s = 0;
                    for (size_t i = 0; i < x.v.size(); ++i)
                        if (x.by[i]) s += x.w[i] * (*x.by[i])[0][q] * (*x.by[i])[1][p];
                    if (x.x->law) w *= s;
                };
                for (auto& x : F) most(x);
                for (auto& x : K) most(x);
                line.push_back({same * w, {q, p}});
                rest += line.back().first;
            }
        std::sort(line.begin(), line.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        for (auto& [most, at] : line) {
            if (rest < 1e-12 * (apart + one)) break;  // no quality can tell
            rest -= most;
            const auto [q, p] = at;
            double w = 0;
            for (auto* x : P)
                if (x->law) w += (*x->law)[q * NSH + p] / n;
            one += add(same * w, [&](const Pairs& x, size_t i) { return !x.x->law ? 1.0 : x.by[i] ? (*x.by[i])[0][q] * (*x.by[i])[1][p] : 0.0; });
        }
        if (apart > 0 && one > 0) alike.odds.push_back(std::log(one / same) - std::log(apart / (1 - same)));
    } else add(1, [](const Pairs&, size_t) { return 1.0; });
    // what the others say of every pair of a person: all but its own reads and its own prior
    auto tell = [&](Pairs& x, bool own) {
        std::fill(x.x->kin.begin(), x.x->kin.end(), NEG);
        std::fill(x.x->post.begin(), x.x->post.end(), NEG);
        std::vector<double> s, l;
        for (size_t i = 0; i < x.v.size(); ++i) {
            l.push_back(x.post[i] > 0 ? std::log(x.post[i]) : NEG);
            s.push_back(l[i] > NEG ? l[i] - x.l[i] - (own ? x.x->at(x.x->prior, x.v[i][0], x.v[i][1]) : 0) : NEG);
        }
        const double a = *std::max_element(s.begin(), s.end()), b = *std::max_element(l.begin(), l.end());
        for (size_t i = 0; i < x.v.size(); ++i)
            if (l[i] > NEG) {
                x.x->put(x.x->kin, x.v[i][0], x.v[i][1], s[i] - a);
                x.x->put(x.x->post, x.v[i][0], x.v[i][1], l[i] - b);
            }
    };
    for (auto& x : K)
        for (size_t c = 0; c < x.v.size(); ++c)
            if (const double all = x.post[c]; all > 0) {
                const auto [a, b] = x.v[c];
                auto odds = [&](double y) { return std::log(std::max(y, 1e-300 * all)) - std::log(std::max(all - y, 1e-16 * all)); };
                x.x->at(x.x->turn, a, b) = odds(x.first[c]);
                if (a != b) x.x->at(x.x->turn, b, a) = -odds(x.first[c]);
                x.x->put(x.x->born, a, b, -odds(x.old[c]));
            }
    for (int z : {0, 1})
        if (who[z] >= 0) tell(F[z], false);
    for (auto& x : K) tell(x, true);
}
}  // namespace hap
