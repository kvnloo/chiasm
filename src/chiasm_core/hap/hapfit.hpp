#pragma once
#include "hapsimd.hpp"
namespace hap {
// ---------------------------------------------------------------- reads on haplotypes
// log P(part of a read | haplotype) for all haplotypes of a window: the sum over all alignments, within a band of diagonals, of a pair-HMM with the
// states M (base on base), I (bases of the read alone) and D (of the haplotype alone). A repeat can also be read as a whole at another length, by the
// law of slips; a path that reads it as it stands pays for that when it leaves the repeat.
// The haplotypes of a window are alike almost everywhere, and what they share is computed once. Each is cut in two at a place that lies in no repeat.
// Left parts are read from the start and right parts from the end, which is the same task turned round. Tables are filled column by column, and parts
// that begin alike share the columns of that beginning. The likelihood of a haplotype is a sum over the one column where its two parts meet
// part of a read: its index, its bases qs to qe, whether either end is tied to the reference, and where. If neither is, as in a read that lies wholly
// between the first and the last change, rl is the place of its base rr
struct Slice {
    int ri;
    int qs, qe;
    bool al, ar;
    int rl, rr;
    bool operator==(const Slice& o) const { return ri == o.ri && qs == o.qs && qe == o.qe && al == o.al && ar == o.ar && rl == o.rl && rr == o.rr; }
};

class Fitter {
    static constexpr int PAD = 8;
    static constexpr double INIT = 1e140;
    // repeats by start, and their order by end; rest: the bases from each column on, as a number. g: costs of gaps, by the strand of the read; near: the
    // bases before and behind every edge
    struct Part {
        std::vector<uint8_t> b;
        std::vector<Tract> tr;
        std::vector<int> by_end;
        std::vector<uint64_t> rest;
        std::array<Gaps, 2> g;
        std::array<std::vector<uint8_t>, 2> near;
        int size() const { return (int)b.size(); }
    };
    // different parts, sorted; share: columns that each has in common with the one before; of: the part of each haplotype
    struct Side {
        std::vector<Part> v;
        std::vector<int> share, of;
    };
    // a column: its three states, and the sum of the paths that ended before; top: highest row that was ever in use
    struct State {
        double *M = nullptr, *I = nullptr, *D = nullptr, fin = 0;
        int top = 0;
    };
    // chance that a repeat is read at its own length, by the row where the path leaves it
    typedef Model::Law Law;
    struct Whole {
        const Law* law;
        int len;
        std::vector<double> v;
    };
    // the read in one direction: chance of each base where the haplotype has A, C, G, T or N; expected errors up to a base; whether its start and its
    // end are tied, and to which column; its diagonals (column - row)
    struct Turn {
        std::vector<double> e, pe, gap, own;
        const double* E[5];
        std::vector<Whole> whole;
        size_t nw;
        bool tied0, tied1;
        int c0, lo, hi;
        std::vector<int> c1;
    };
    // along one part; pend: repeats that the path is in, and what will arrive behind them, by row
    struct Way {
        Turn& T;
        const Part& p;
        int c1;
        std::vector<std::pair<int, std::vector<double>>> pend;
    };

    const Model& md;
    const int mc;  // the number of this machine
    const Loops& K = loops();
    Costs c;
    const std::vector<Hap>* H = nullptr;
    int h0 = 0, h1 = 0;
    std::vector<int> cut;
    Side side[2];
    Turn turn[2];
    std::vector<double> ws, we, quarter, S;
    int n = 0;
    bool rev = false;
    std::vector<std::vector<double>> store, spare;
    std::vector<double*> idle;
    size_t width = 0;
    std::vector<State> done[2];
    std::vector<int> act, near, rep[2];

    static int copies(const Tract& t) { return std::min(KC - 1, (t.e - t.s) / t.u); }
    const Law& law(const Part& p, const Tract& t) const { return md.shown[slip_class(t.u, unit_code(p.b.data(), t), rev)][copies(t)]; }
    const double* whole(Turn& T, const Law& l, const Tract& t) {
        const int len = t.e - t.s, cp = copies(t);
        for (size_t i = 0; i < T.nw; ++i)
            if (const Whole& w = T.whole[i]; w.law == &l && w.len == len) return w.v.data();
        if (T.nw == T.whole.size()) T.whole.emplace_back();
        Whole& w = T.whole[T.nw++];
        w.law = &l;
        w.len = len;
        w.v.assign(n + 1, 1.0);
        for (int i = 1; i <= n; ++i) {
            const int k = std::min(i, len);
            w.v[i] = l[md.qbin((T.pe[i] - T.pe[i - k]) / k)][cp];
        }
        return w.v.data();
    }
    // rows of a column
    int low(const Turn& T, int j) const { return std::max(0, j - T.hi); }
    int high(const Turn& T, int j) const { return std::min(n, j - T.lo); }
    void open(State& s) {
        if (idle.empty()) {
            store.emplace_back(3 * width, 0.0);
            idle.push_back(store.back().data());
        }
        s.M = idle.back() + PAD;
        idle.pop_back();
        s.I = s.M + width;
        s.D = s.I + width;
        s.top = 0;
    }
    void close(State& s) {
        if (!s.M) return;
        for (double* p : {s.M, s.I, s.D}) std::fill(p - PAD, p + std::min(n, s.top) + PAD, 0.0);
        idle.push_back(s.M - PAD);
        s.M = nullptr;
    }
    std::vector<double>& wait(Way& y, int t) {
        if (spare.empty()) spare.emplace_back();
        y.pend.push_back({t, std::move(spare.back())});
        spare.pop_back();
        y.pend.back().second.assign(n + 1 + PAD, 0.0);
        return y.pend.back().second;
    }

    // a read that begins within a repeat that is longer here than in the haplotype
    void begin_inside(Way& y, int t, std::vector<double>& to) const {
        const Tract& R = y.p.tr[t];
        const int len = R.e - R.s, u = R.u, most = std::min(n, len + KD * u);
        const Law& l = law(y.p, R);
        for (int k = 1; k <= u; ++k) {
            double pr = INIT;
            for (int x = len + k, i = 0; x <= most && pr > INIT * 1e-30; x += u) {
                for (; i < x; ++i) pr *= y.T.E[y.p.b[R.e - 1 - (x - 1 - i) % u]][i];
                double tl = 0;
                const auto& q = l[md.qbin(y.T.pe[x] / x)];
                for (int d = (x - len + u - 1) / u; d <= KD; ++d) tl += q[d + copies(R)];
                to[x] += pr * tl;
            }
        }
    }
    // chance that a loss ends with the base before column j
    double leave(const Way& y, int j) const { return j ? c.gx * y.p.g[rev].lose[j - 1] : c.gx; }
    // paths that enter repeat t in this column and read it at another length
    void enter(Way& y, int t, State& s, int lo, int hi, std::vector<double>& to) {
        const Tract& R = y.p.tr[t];
        const int len = R.e - R.s, u = R.u, cp = len / u, rem = len - cp * u;
        S.assign(hi - lo + 8, 0.0);
        const double xd = leave(y, R.s);
        for (int i = lo; i <= hi; ++i) S[i - lo] = s.M[i] + s.I[i] * c.gx + s.D[i] * xd;
        // such a path passes the end of a repeat that began before and ends in this one: that one was read at its own length
        for (auto& q : y.pend)
            if (const Tract& o = y.p.tr[q.first]; o.s < R.s && o.e > R.s && o.e <= R.e) {
                const double* w = whole(y.T, law(y.p, o), o);
                for (int i = lo; i <= std::min(hi, n - (o.e - R.s)); ++i) S[i - lo] *= w[i + o.e - R.s];
            }
        const double* E[6];
        for (int k = 0; k < u; ++k) E[k] = y.T.E[y.p.b[R.s + k]];
        s.fin += K.cross(S.data(), {E, u, len, rem + u, 1 - cp, copies(R), &law(y.p, R), y.T.pe.data(), md.qedge.data()}, lo, hi, n, to.data(), !y.T.tied1);
    }
    // what starts and what ends in a column, and its insertions. An end that is not tied may be foreign: any number of random bases before the first
    // or behind the last one that belongs here. False if nothing can follow
    bool visit(Way& y, State& s, int j, int lo, int hi, const double* column = nullptr) {
        if (!y.T.tied0 || j == y.T.c0) {
            const int up = y.T.tied0 ? 0 : hi;
            if (y.pend.empty())
                for (int i = lo; i <= up; ++i) s.M[i] += ws[i];
            // who starts within a repeat shall not pay for its length when leaving it
            else {
                S.assign(ws.begin() + lo, ws.begin() + up + 1);
                for (auto& q : y.pend) {
                    const Tract& o = y.p.tr[q.first];
                    const double* w = whole(y.T, law(y.p, o), o) + o.e - j;
                    for (int i = lo; i <= std::min(up, n - o.e + j); ++i) S[i - lo] /= w[i];
                }
                for (int i = lo; i <= up; ++i) s.M[i] += S[i - lo];
            }
        }
        const Gaps& g = y.p.g[rev];
        c.xd = leave(y, j);
        const Gain gain{md.go_base / 4, md.ge / 4, g.left[j], g.right[j], y.T.E[y.p.near[0][j]], y.T.E[y.p.near[1][j]], y.T.own.data() + PAD};
        s.top = std::max(s.top, hi + 4);
        if (column) {
            const double* exit = y.T.tied1 ? nullptr : we.data() + PAD;
            const Costs st{g.stay[j], g.lose[j], g.on[j], c.gx, c.xd, y.T.gap.data() + PAD};
            const double term = K.transit(s.M, s.D, column, exit, lo, hi, gain, st);
            if (exit) s.fin += term;
            return true;
        }
        K.chain(s.M, s.I, lo, hi, gain);
        if (!y.T.tied1) {
            s.fin += K.exits(s.M, s.I, s.D, we.data() + PAD, lo, hi, c);
            return true;
        }
        if (j != y.c1) return true;
        if (hi == n) s.fin += s.M[n] + s.I[n] * c.gx + s.D[n] * c.xd;
        return false;
    }
    // from column j to column `to`, up to what arrives there. False if nothing can follow
    bool advance(Way& y, State& s, int j, int to) {
        const Turn& T = y.T;
        const auto& tr = y.p.tr;
        const auto& be = y.p.by_end;
        if (!s.M) {
            const int f = T.tied0 ? T.c0 : std::max(0, T.lo);
            if (f >= to) return true;
            j = f;
            open(s);
            for (int t = 0; t < (int)tr.size() && tr[t].s < j; ++t)
                if (tr[t].e > j) {
                    auto& w = wait(y, t);
                    if (!T.tied0 && j <= T.hi) begin_inside(y, t, w);
                }
        }
        size_t a = std::lower_bound(tr.begin(), tr.end(), j, [](const Tract& t, int x) { return t.s < x; }) - tr.begin(),
               e = std::upper_bound(be.begin(), be.end(), j, [&](int x, int t) { return x < tr[t].e; }) - be.begin();
        for (; j < to; ++j) {
            const int lo = low(T, j), hi = high(T, j);
            const bool expose = (a < tr.size() && tr[a].s == j) || (T.tied1 && j == y.c1);
            const double* column = T.E[y.p.b[j]];
            if (lo > n || !visit(y, s, j, lo, hi, expose ? nullptr : column)) return false;
            for (; a < tr.size() && tr[a].s == j; ++a) {
                auto& w = wait(y, (int)a);
                if (!T.tied0 && lo == 0) begin_inside(y, (int)a, w);
                enter(y, (int)a, s, lo, hi, w);
            }
            if (expose) {
                const Gaps& g = y.p.g[rev];
                K.step(s.M, s.I, s.D, column, lo, hi, {g.stay[j], g.lose[j], g.on[j], c.gx, leave(y, j), T.gap.data() + PAD});
            }
            s.M[lo] = 0;
            if (low(T, j + 1) > lo) s.I[lo] = s.D[lo] = 0;
            if (e == be.size() || tr[be[e]].e != j + 1) continue;
            const int up = high(T, j + 1), dn = low(T, j + 1);
            for (; e < be.size() && tr[be[e]].e == j + 1; ++e) {
                const Tract& t = tr[be[e]];
                const double* w = whole(y.T, law(y.p, t), t);
                for (int i = dn; i <= up; ++i) {
                    s.M[i] *= w[i];
                    s.D[i] *= w[i];
                }
            }
            for (size_t k = 0; k < y.pend.size();) {
                if (tr[y.pend[k].first].e != j + 1) {
                    ++k;
                    continue;
                }
                auto& w = y.pend[k].second;
                for (int i = dn; i <= up; ++i) s.M[i] += w[i];
                spare.push_back(std::move(w));
                y.pend.erase(y.pend.begin() + k);
            }
        }
        return true;
    }

    // ---- all parts of one side. act[a] to act[b - 1] have the first j columns in common, and s is what the read has there
    void grow(int d, int a, int b, State s, int j) {
        const Part& p = side[d].v[act[a]];
        Turn& T = turn[d];
        const bool one = b - a == 1;
        const int to = one ? p.size() : *std::min_element(near.begin() + a + 1, near.begin() + b);
        Way y{T, p, T.tied1 ? T.c1[act[a]] : -1, {}};
        bool live = advance(y, s, j, to);
        // paths that start or end where the parts meet belong to the left one
        if (live && one && d == 0) {
            if (!s.M && (T.tied0 ? T.c0 : std::max(0, T.lo)) == to) open(s);
            live = s.M && low(T, to) <= n && visit(y, s, to, low(T, to), high(T, to));
        }
        for (auto& q : y.pend) spare.push_back(std::move(q.second));
        if (!live) close(s);
        if (one || !live) {
            for (int k = a; k < b; ++k) done[d][act[k]] = s;
            return;
        }  // where nothing can follow, s is but the sum of what ended
        for (int k = a; k < b;) {
            int l = k + 1;
            while (l < b && near[l] > to) ++l;
            State x;
            x.fin = s.fin;
            if (s.M) {
                const int lo = low(T, to), hi = high(T, to);
                open(x);
                if (lo <= hi) {
                    std::copy(s.M + lo, s.M + hi + 1, x.M + lo);
                    std::copy(s.D + lo, s.D + hi + 1, x.D + lo);
                    x.top = hi;
                }
            }
            grow(d, k, l, x, to);
            k = l;
        }
        close(s);
    }
    void fill(int d) {
        const Side& P = side[d];
        const Turn& T = turn[d];
        const int np = (int)P.v.size(), v = std::max(0, T.lo);
        auto& r = rep[d];
        r.assign(np, -1);
        done[d].assign(np, State());
        act.clear();
        near.clear();
        std::unordered_map<uint64_t, int> seen;
        for (int k = 0, last = -1; k < np; ++k)
            if (T.c1[k] >= 0) {
                r[k] = k;
                // parts that are alike as far as the read can see them
                if (!T.tied0 && v > 0) {
                    const Part& p = P.v[k];
                    int x = std::min(v, p.size());
                    for (int t = (int)p.tr.size() - 1; t >= 0; --t)
                        if (p.tr[t].s < x && p.tr[t].e > x) x = p.tr[t].s;
                    const auto it = seen.emplace(mix64(p.rest[x] + mix64(v - x) + (T.tied1 ? mix64(mix64(T.c1[k] - x)) : 0)), k);
                    if (!it.second) {
                        r[k] = it.first->second;
                        continue;
                    }
                }
                int s = 0;
                if (last >= 0) {
                    s = P.share[last + 1];
                    for (int i = last + 2; i <= k; ++i) s = std::min(s, P.share[i]);
                }
                act.push_back(k);
                near.push_back(s);
                last = k;
            }
        if (!act.empty()) grow(d, 0, (int)act.size(), State(), 0);
    }

    // ---- parts
    Part part(const Hap& h, int at, bool turned) const {
        Part p;
        const Hap::Costs& own = h.by[mc];
        const int m = (int)h.b.size();
        if (turned) {
            p.b.assign(h.b.rbegin(), h.b.rend() - at);
            for (auto& t : own.tr)
                if (t.s > at) p.tr.push_back({m - t.e, m - t.s, t.u});
            std::sort(p.tr.begin(), p.tr.end(), [](const Tract& a, const Tract& b) { return a.s != b.s ? a.s < b.s : a.u < b.u; });
        } else {
            p.b.assign(h.b.begin(), h.b.begin() + at);
            for (auto& t : own.tr)
                if (t.e < at || at == m) p.tr.push_back(t);
        }
        for (int z : {0, 1}) {
            const Gaps& a = own.g[z];
            Gaps& o = p.g[z];
            auto base = [&](const std::vector<double>& x, std::vector<double>& y) {
                if (turned) y.assign(x.rbegin(), x.rend() - at);
                else y.assign(x.begin(), x.begin() + at);
            };
            auto edge = [&](const std::vector<double>& x, std::vector<double>& y) {
                if (turned) y.assign(x.rbegin(), x.rend() - at);
                else y.assign(x.begin(), x.begin() + at + 1);
            };
            base(a.lose, o.lose);
            base(a.stay, o.stay);
            edge(a.on, o.on);
            edge(turned ? a.right : a.left, o.left);
            edge(turned ? a.left : a.right, o.right);
        }
        for (int i = 0; i <= (turned ? m - at : at); ++i) {
            const int j = turned ? m - i : i;
            const uint8_t before = j ? h.b[j - 1] : 4, behind = j < m ? h.b[j] : 4;
            p.near[turned].push_back(before);
            p.near[!turned].push_back(behind);
        }
        p.by_end.resize(p.tr.size());
        for (size_t i = 0; i < p.tr.size(); ++i) p.by_end[i] = (int)i;
        std::stable_sort(p.by_end.begin(), p.by_end.end(), [&](int a, int b) { return p.tr[a].e < p.tr[b].e; });
        p.rest.assign(p.b.size() + 1, 1);
        auto bits = [](double x) { return std::bit_cast<uint64_t>(x); };
        for (int i = p.size() - 1; i >= 0; --i) {
            uint64_t x = p.b[i];
            for (auto& g : p.g) x = mix64(x + bits(g.lose[i]) + 3 * bits(g.stay[i]) + 5 * bits(g.on[i]) + 7 * bits(g.left[i]) + 11 * bits(g.right[i]));
            p.rest[i] = mix64(p.rest[i + 1] + x);
        }
        return p;
    }
    // number of columns for which one table serves two parts: they have the same bases there, the same costs and the same repeats, and none of these goes on
    // behind
    static int common(const Part& a, const Part& b) {
        int L = (int)(std::mismatch(a.b.begin(), a.b.begin() + std::min(a.b.size(), b.b.size()), b.b.begin()).first - a.b.begin());
        for (int z : {0, 1})
            for (auto x : {&Gaps::lose, &Gaps::stay, &Gaps::on, &Gaps::left, &Gaps::right}) {
                const auto &u = a.g[z].*x, &v = b.g[z].*x;
                L = (int)(std::mismatch(u.begin(), u.begin() + L, v.begin()).first - u.begin());
            }
        size_t i = 0;
        auto same = [](const Tract& x, const Tract& y) { return x.s == y.s && x.e == y.e && x.u == y.u; };
        while (i < a.tr.size() && i < b.tr.size() && same(a.tr[i], b.tr[i])) ++i;
        if (i < a.tr.size()) L = std::min(L, a.tr[i].s);
        if (i < b.tr.size()) L = std::min(L, b.tr[i].s);
        while (i-- > 0)
            if (a.tr[i].s < L && a.tr[i].e > L) L = a.tr[i].s;
        return L;
    }
    // where to cut: columns of either side are paid for as often as there are different parts so far. x: distance from the start of the reference,
    // the same place in all haplotypes
    int place() const {
        const int nh = h1 - h0, W = (int)(*H)[h0].r2h.size() - 1;
        std::vector<int> o(nh), bad(W + 2, 0), num[2];
        for (int i = 0; i < nh; ++i) o[i] = h0 + i;
        if (nh < 2) return W;
        for (int d : {0, 1}) {
            auto get = [&](int h, int i) {
                const auto& b = (*H)[h].b;
                return b[d ? b.size() - 1 - i : i];
            };
            auto same = [&](int g, int h) {
                const int m = (int)std::min((*H)[g].b.size(), (*H)[h].b.size());
                int i = 0;
                while (i < m && get(g, i) == get(h, i)) ++i;
                return i;
            };
            // num: different parts of a given length
            std::sort(o.begin(), o.end(), [&](int g, int h) {
                const int i = same(g, h), a = (int)(*H)[g].b.size(), b = (int)(*H)[h].b.size();
                return i == a || i == b ? a < b : get(g, i) < get(h, i);
            });
            num[d].assign(W + 2, 0);
            num[d][0] = 1;
            for (int i = 1; i < nh; ++i) ++num[d][std::min(W + 1, same(o[i - 1], o[i]) + 1)];
            for (int x = 1; x <= W + 1; ++x) num[d][x] += num[d][x - 1];
        }
        for (int h = h0; h < h1; ++h) {
            const auto& q = (*H)[h].r2h;
            for (auto& t : (*H)[h].by[mc].tr) {
                ++bad[std::lower_bound(q.begin(), q.end(), t.s) - q.begin()];
                --bad[std::upper_bound(q.begin(), q.end(), t.e) - q.begin()];
            }
        }
        std::vector<double> r(W + 2, 0);
        for (int x = 1; x <= W; ++x) r[x] = r[x - 1] + num[1][x];
        double l = 0, best = 1e300;
        int at = W, k = 0;
        for (int x = 0; x <= W; ++x) {
            if (x) l += num[0][x];
            k += bad[x];
            if ((!k || x == W) && l + r[W - x] < best) {
                best = l + r[W - x];
                at = x;
            }
        }
        return at;
    }

  public:
    int cut_at = 0;  // where the haplotypes are cut
    explicit Fitter(const Model& m, int mc = 0) : md(m), mc(mc) {}
    // haplotypes a to b - 1 of a window. at: where to cut them (tests)
    void set(const std::vector<Hap>& hs, int a, int b, int at = -1) {
        H = &hs;
        h0 = a;
        h1 = b;
        cut.assign(b - a, 0);
        cut_at = at < 0 ? place() : at;
        for (int h = a; h < b; ++h) cut[h - a] = hs[h].r2h[cut_at];
        for (int d : {0, 1}) {
            std::vector<std::pair<Part, int>> v;
            for (int h = a; h < b; ++h) v.push_back({part(hs[h], cut[h - a], d), h - a});
            std::stable_sort(v.begin(), v.end(), [](auto& p, auto& q) { return p.first.b < q.first.b; });
            Side& s = side[d];
            s.v.clear();
            s.share.clear();
            s.of.assign(b - a, 0);
            for (auto& p : v) {
                if (s.v.empty() || s.v.back().b != p.first.b || s.v.back().g != p.first.g) {
                    s.share.push_back(s.v.empty() ? 0 : common(s.v.back(), p.first));
                    s.v.push_back(std::move(p.first));
                }
                s.of[p.second] = (int)s.v.size() - 1;
            }
        }
    }
    // L: one number for each of the haplotypes. rs: start of the region; extra: how far a loose end may stray from its diagonal
    void fit(const Rd& rd, const Slice& sl, int rs, int extra, double* L) {
        const uint8_t *s = rd.s.data() + sl.qs, *q = rd.q.data() + sl.qs, *z = rd.z.data() + sl.qs;
        const auto& ER = err_table();
        n = sl.qe - sl.qs;
        rev = rd.rev;
        c = {1 - 2 * md.go_base, md.go_base, md.ge, 1 - md.ge, 1 - md.ge, nullptr};
        const size_t W = n + 3 * PAD;
        if (W > width) {
            store.clear();
            idle.clear();
            width = W + W / 2;
        }
        while (quarter.size() < W) {
            const double x = quarter.empty() ? 1 : quarter.back() / 4;
            quarter.push_back(x < 1e-150 ? 0 : x);
        }
        ws.assign(n + 1, 0.0);
        we.assign(W, 0.0);
        ws[0] = INIT;
        for (int i = 1; i < n; ++i) {
            ws[i] = INIT * md.tail * quarter[i];
            we[PAD + i] = md.tail * quarter[n - i];
        }
        we[PAD + n] = 1;
        for (int d : {0, 1}) {
            Turn& T = turn[d];
            T.nw = 0;
            T.tied0 = d ? sl.ar : sl.al;
            T.tied1 = d ? sl.al : sl.ar;
            T.e.assign(5 * W, 0.0);
            T.pe.assign(n + 1 + PAD, 0.0);
            T.gap.assign(W, 1.0);
            T.own.assign(W, 1.0);
            for (int b = 0; b < 5; ++b) T.E[b] = T.e.data() + b * W + PAD;
            for (int k = 0; k < n; ++k) {
                const int i = d ? n - 1 - k : k;
                const bool un = s[i] > 3 || q[i] < 3;
                const double e = ER[z[i]];
                for (int b = 0; b < 5; ++b) T.e[b * W + PAD + k] = un ? 0.25 : b == s[i] ? 1 - e : e / 3;
                T.pe[k + 1] = T.pe[k] + (q[i] < 3 ? 0.05 : md.eq[q[i]]);
                T.own[PAD + k] = md.sure[1][std::min<int>(q[i], 93)];
                if (const int j = d ? i + 1 : i - 1; k) T.gap[PAD + k] = md.sure[0][std::min<int>(std::min(q[i], q[j]), 93)];
            }
        }
        // diagonals. A loose end may stray further, though a gap longer than this always costs more than leaving the genome; a difference in length
        // between read and haplotype must be paid for by gaps, less what changes of repeat length can take up
        if (sl.al && sl.ar) extra = 10;
        else extra = 2 * std::min(extra, 12 + (int)((n * std::log(4.0) + std::max(0.0, std::log(md.go_base / md.tail))) / -std::log(md.ge)));
        // the diagonals that either end is on
        const int nh = h1 - h0;
        std::vector<double> most(nh, 0.0);
        double top = NEG;
        auto ends = [&](int k) {
            const Hap& h = (*H)[h0 + k];
            const int r = sl.ar ? h.r2h[sl.rr - rs] + 1 - n : 0, l = sl.al ? h.r2h[sl.rl - rs] : sl.ar ? r : h.r2h[sl.rl - rs] - (sl.rr - sl.qs);
            return std::array<int, 2>{l, sl.ar ? r : l};
        };
        if (sl.al && sl.ar) {
            double sure = 1;
            for (auto& x : md.sure) sure = std::max(sure, *std::max_element(x.begin(), x.end()));
            for (int k = 0; k < nh; ++k) {
                const auto x = ends(k);
                int gap = std::abs(x[0] - x[1]);
                for (auto& t : (*H)[h0 + k].by[mc].tr) gap -= std::max(KD * t.u, t.e - t.s);
                if (gap > 0)
                    most[k] = std::log(sure) + (md.words.known() ? std::log(0.5) + gap * std::log(std::max(0.5, md.ge))
                                                                 : std::log(md.go_base) + gap * std::log(md.ge));
            }
        }
        // a read may lie anywhere in the band of any haplotype
        auto meet = [&](const std::vector<int>& hs) {
            for (int d : {0, 1}) {
                turn[d].lo = 1 << 29;
                turn[d].hi = -(1 << 29);
                turn[d].c1.assign(side[d].v.size(), -1);
            }
            for (int k : hs) {
                const auto x = ends(k);
                const int m = (int)(*H)[h0 + k].b.size(), lo = std::min(x[0], x[1]) - extra, hi = std::max(x[0], x[1]) + extra;
                Turn &a = turn[0], &b = turn[1];
                a.lo = std::min(a.lo, lo);
                a.hi = std::max(a.hi, hi);
                b.lo = std::min(b.lo, m - n - hi);
                b.hi = std::max(b.hi, m - n - lo);
                a.c0 = x[0];
                b.c0 = m - n - x[1];
                a.c1[side[0].of[k]] = x[1] + n;
                b.c1[side[1].of[k]] = m - x[0];
            }
            for (int d : {0, 1}) fill(d);
            for (int k : hs) {
                const int x = cut[k], y = (int)(*H)[h0 + k].b.size() - x;
                const State &a = done[0][rep[0][side[0].of[k]]], &b = done[1][rep[1][side[1].of[k]]];
                double p = (a.fin + b.fin) * INIT;
                const int lo = std::max(low(turn[0], x), n - high(turn[1], y)), hi = std::min(high(turn[0], x), n - low(turn[1], y));
                const Part &u = side[0].v[side[0].of[k]], &v = side[1].v[side[1].of[k]];
                auto end = [&](const Part& q) { return q.size() ? c.gx * q.g[rev].lose.back() : c.gx; };
                if (a.M && b.M && lo <= hi)
                    p += this->K.meet(a.M, a.I, a.D, b.M, b.D, n, lo, hi,
                                      {c.stay, c.gx, end(u), end(v), c.gx * u.g[rev].on.back(), turn[0].gap.data() + PAD});
                L[k] = p > 0 ? std::log(p) - 2 * std::log(INIT) : -1e9;
            }
            for (auto& d : done)
                for (auto& s : d) close(s);
        };
        // haplotypes that cannot come within 60 of the best are not worth a table
        for (double x : most) top = std::max(top, x);
        std::vector<int> now, later;
        for (int k = 0; k < nh; ++k) (most[k] >= top - 60 ? now : later).push_back(k);
        meet(now);
        double best = NEG;
        for (int k : now) best = std::max(best, L[k]);
        now.clear();
        for (int k : later)
            if (most[k] >= best - 60) now.push_back(k);
            else L[k] = most[k];
        if (!now.empty()) meet(now);
    }
    double one(const std::vector<Hap>& hs, int h, const Rd& rd, const Slice& sl, int rs, int extra) {
        double x;
        set(hs, h, h + 1);
        fit(rd, sl, rs, extra, &x);
        return x;
    }
};
}  // namespace hap
