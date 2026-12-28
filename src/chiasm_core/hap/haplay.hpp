#pragma once
#include "happhase.hpp"
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
namespace hap {

// ---------------------------------------------------------------- reads laid anew
// The program that aligned the reads does not know how this machine errs. Where a read has lost a base of a run and shows a change beside it, the gap
// often comes to lie before the change and the change one base too far on, and reads that show the same change disagree about its place. Once the laws
// of the gaps are known, every stretch of a read with differences close to each other is aligned again. The new alignment is the likeliest one under
// the model that also judges the haplotypes (Viterbi's algorithm; see Fitter): short stretches lose and gain bases at the rate of their words, a repeat
// is read as a whole at another length. A difference may be an error of the machine or a change of the sample, whichever is likelier
template<int W> struct LayerVectors;
template<> struct LayerVectors<1> { typedef int Code __attribute__((vector_size(4))); typedef float Score __attribute__((vector_size(4))); };
template<> struct LayerVectors<8> { typedef int Code __attribute__((vector_size(32))); typedef float Score __attribute__((vector_size(32))); };
template<> struct LayerVectors<16> { typedef int Code __attribute__((vector_size(64))); typedef float Score __attribute__((vector_size(64))); };
class Layer {
    static constexpr int BAND = 8;   // diagonals on either side of those that the first alignment used
    static constexpr int WALL = 50;  // longer gaps stay where they are
    static constexpr float NO = -1e30f, TIE = 1e-4f;
    static constexpr double LONG = 0.8;  // the lengths of changes of the sample fall about as slowly (see gap_law)
    // Logarithms. lose, stay, on: see Gaps; before, behind: a base is gained at the edge that is like the one before it, or like the one behind
    struct Logs {
        std::vector<float> lose, stay, on, before, behind;
    };
    std::array<Logs, 2> L;
    std::array<Gaps, 2> G;
    // end of a gap; a base gained that is like none beside it; one more. The same for changes of the sample: a loss, a gain, one more of either
    float gx = 0, any = 0, again = 0, cut = 0, put = 0, cuts = 0, puts = 0;
    std::array<float, 94> hit{}, miss{};  // a base that agrees with the sample, and one that does not, by quality
    std::array<double, 94> err{};
    std::vector<float> law;  // logarithms of Model::shown
    int known = 0;           // see Model::laws
    enum { PAIR, LOSS, GAIN, CUT, PUT, JUMP };
    struct Jump {
        int i, k, s, j;
        uint8_t from;
    };
    const float* shown(const Model& md, const Tract& t, const std::vector<uint8_t>& b, bool rev) const {
        const int c = slip_class(t.u, unit_code(b.data(), t), rev), n = std::min(KC - 1, (t.e - t.s) / t.u);
        return &law[(size_t)(c * KC + n) * NQB * (KC + KD)];
    }
    // Each interval depends only on its observed read and the priced
    // reference. Re-align independent intervals in SIMD packs. Applying
    // the resulting paths remains a serial operation in physical order.
    struct Window {
        Rd* read;
        int a, b, qa, qb, lo, hi;
        size_t first = 0, last = 0;
        int n() const { return b - a; }
        int m() const { return qb - qa; }
    };
    std::vector<Window> work;
    std::vector<Blk> path, out;
    template<int W>
    struct Tile {
        using Code=typename LayerVectors<W>::Code;
        using Score=typename LayerVectors<W>::Score;
        struct alignas(W*sizeof(int)) Trace {
            Code bits;
            int operator[](int lane) const {return bits[lane];}
        };
        struct alignas(W*sizeof(float)) Cell {
            Score pair, loss, gain, cut, put, best;
            Code from;
        };
        struct alignas(W*sizeof(float)) Base {
            Code read;
            Score yes, no;
        };
        struct alignas(W*sizeof(float)) Edge {
            Code left, right;
            Score stay, lose, on, before, behind;
        };
        // A repeat may cross others. Its opening scores and winning states
        // become immutable on entry. Heads link entries and exits in the
        // reference's original order, including coincident endpoints.
        struct Gate {
            int lane, index, enter, leave;
            size_t first;
            int count;
        };
        std::vector<Cell> prior, next;
        std::vector<Base> bases;
        std::vector<Edge> edge;
        std::vector<Trace> trace;
        std::array<std::vector<double>, W> pe;
        std::array<std::vector<Jump>, W> jumps;
        std::array<std::vector<int>, W> active;
        std::vector<int> enter, leave;
        std::vector<Gate> gates;
        std::vector<float> open;
        std::vector<uint8_t> from;
        Code n, m, low, high, state;
        int rows, cols, lo, hi, width;
    };

    template<int W>
    static void unpack(Window& q, const Tile<W>& tab, int lane, std::vector<Blk>& way) {
        const auto& jumps = tab.jumps[lane];
        const int a = q.a, qa = q.qa, lo = tab.lo, w = tab.width;
        q.first = way.size();
        int i = q.n(), j = q.m(), st = tab.state[lane];
        auto pairs = [&](int p, int y, int l) {  // pairs of bases that end before those already there
            if (way.size() > q.first && way.back().r == a + p + l && way.back().q == qa + y + l) {
                way.back().r -= l;
                way.back().q -= l;
                way.back().len += l;
            } else way.push_back({a + p, qa + y, l});
        };
        while (i > 0 || j > 0) {
            const int k = j - i - lo + 1;
            const uint16_t c = tab.trace[(size_t)i * w + k][lane];
            if (st == PAIR && (c & 7) == JUMP) {
                auto x = jumps.rbegin();
                while (x->i != i || x->k != k) ++x;
                const int l = std::min(i - x->s, j - x->j);
                if (l) pairs(i - l, j - l, l);
                st = x->from;
                i = x->s;
                j = x->j;
            } else if (st == PAIR) {
                pairs(--i, --j, 1);
                st = c & 7;
            } else if (st == LOSS || st == CUT) {
                const int f = c >> (st == LOSS ? 3 : 5) & 3;
                --i;
                st = f == 3 ? st : f == 2 ? PUT : f == 1 ? GAIN : PAIR;
            } else {
                --j;
                st = c >> (st == GAIN ? 7 : 8) & 1 ? st : PAIR;
            }
            if (i < 0 || j < 0) throw std::logic_error("no way through a stretch of a read");
        }
        q.last = way.size();
        std::reverse(way.begin() + q.first, way.end());
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    using T16=Tile<16>;
    using I16=typename T16::Code;
    __attribute__((target("avx512f,avx512bw"),always_inline))
    static inline __mmask16 present(const T16& b,int i,int j) {
        const auto d=_mm512_set1_epi32(j-i);
        return _mm512_cmpge_epi32_mask(d,(__m512i)b.low)&_mm512_cmple_epi32_mask(d,(__m512i)b.high)&
               _mm512_cmpge_epi32_mask((__m512i)b.n,_mm512_set1_epi32(i))&
               _mm512_cmpge_epi32_mask((__m512i)b.m,_mm512_set1_epi32(j));
    }
    __attribute__((target("avx512f,avx512bw"),always_inline))
    inline void enter16(T16::Cell& t,T16::Trace& tr,const T16::Cell& diagonal,const T16::Cell& above,
                        const T16::Base& u,const T16::Edge& v,const T16& b,int i,int j) const {
        const auto live=present(b,i,j);
        const auto letter=_mm512_cmpeq_epi32_mask((__m512i)u.read,(__m512i)v.left);
        const auto known=_mm512_cmple_epi32_mask(_mm512_max_epi32((__m512i)u.read,(__m512i)v.left),_mm512_set1_epi32(3));
        const auto delta=_mm512_maskz_mov_ps(known,_mm512_mask_blend_ps(letter,u.no,u.yes));
        const auto unreachable=_mm512_set1_ps(NO),tie=_mm512_set1_ps(TIE);
        const auto s=_mm512_add_ps(_mm512_add_ps(diagonal.best,v.stay),delta);
        const auto g=_mm512_add_ps(above.gain,_mm512_set1_ps(gx));
        const auto take=_mm512_cmp_ps_mask(g,_mm512_add_ps(above.pair,tie),_CMP_GT_OQ);
        const auto first=_mm512_mask_blend_ps(take,above.pair,g);
        const auto later=_mm512_cmp_ps_mask(above.put,_mm512_add_ps(first,tie),_CMP_GT_OQ);
        const auto value=_mm512_mask_blend_ps(later,first,above.put);
        auto source=_mm512_maskz_set1_epi32(take,1);
        source=_mm512_mask_set1_epi32(source,later,2);
        const auto d=_mm512_add_ps(value,v.lose),e=_mm512_add_ps(above.loss,v.on);
        const auto p=_mm512_add_ps(value,_mm512_set1_ps(cut)),z=_mm512_add_ps(above.cut,_mm512_set1_ps(cuts));
        const auto a=_mm512_cmp_ps_mask(e,d,_CMP_GT_OQ),c=_mm512_cmp_ps_mask(z,p,_CMP_GT_OQ);
        t.pair=j?_mm512_mask_blend_ps(live,unreachable,s):unreachable;
        t.loss=_mm512_mask_blend_ps(live,unreachable,_mm512_mask_blend_ps(a,d,e));
        t.cut=_mm512_mask_blend_ps(live,unreachable,_mm512_mask_blend_ps(c,p,z));
        const auto x=_mm512_slli_epi32(_mm512_mask_set1_epi32(source,a,3),3);
        const auto y=_mm512_slli_epi32(_mm512_mask_set1_epi32(source,c,3),5);
        tr.bits=(I16)_mm512_or_si512(_mm512_or_si512(x,y),j?(__m512i)diagonal.from:_mm512_setzero_si512());
    }
    __attribute__((target("avx512f,avx512bw"),always_inline))
    inline void extend16(T16::Cell& t,T16::Trace& tr,const T16::Cell& before,
                        const T16::Base& u,const T16::Edge& v,const T16& b,int i,int j) const {
        const auto live=present(b,i,j);
        const auto unreachable=_mm512_set1_ps(NO),tie=_mm512_set1_ps(TIE),off=_mm512_set1_ps(gx);
        if(j){
            const auto left=_mm512_cmpeq_epi32_mask((__m512i)u.read,(__m512i)v.left);
            const auto right=_mm512_cmpeq_epi32_mask((__m512i)u.read,(__m512i)v.right);
            const auto x0=_mm512_set1_ps(any);
            const auto x1=_mm512_mask_blend_ps(left&_mm512_cmp_ps_mask(v.before,x0,_CMP_GT_OQ),x0,v.before);
            const auto x=_mm512_mask_blend_ps(right&_mm512_cmp_ps_mask(v.behind,x1,_CMP_GT_OQ),x1,v.behind);
            const auto d=_mm512_add_ps(before.pair,x),e=_mm512_add_ps(before.gain,_mm512_set1_ps(again));
            const auto p=_mm512_add_ps(before.pair,_mm512_set1_ps(put)),z=_mm512_add_ps(before.put,_mm512_set1_ps(puts));
            const auto a=_mm512_cmp_ps_mask(e,d,_CMP_GT_OQ),c=_mm512_cmp_ps_mask(z,p,_CMP_GT_OQ);
            t.gain=_mm512_mask_blend_ps(live,unreachable,_mm512_mask_blend_ps(a,d,e));
            t.put=_mm512_mask_blend_ps(live,unreachable,_mm512_mask_blend_ps(c,p,z));
            tr.bits|=(I16)_mm512_or_si512(_mm512_maskz_set1_epi32(a,128),_mm512_maskz_set1_epi32(c,256));
        }else t.gain=t.put=unreachable;
        const auto loss=_mm512_add_ps(t.loss,i?_mm512_add_ps(v.lose,off):unreachable);
        const auto gain=_mm512_add_ps(t.gain,off);
        const auto ld=_mm512_cmp_ps_mask(loss,_mm512_add_ps(t.pair,tie),_CMP_GT_OQ);
        const auto a=_mm512_mask_blend_ps(ld,t.pair,loss);
        const auto ig=_mm512_cmp_ps_mask(gain,_mm512_add_ps(a,tie),_CMP_GT_OQ);
        const auto y=_mm512_mask_blend_ps(ig,a,gain);
        const auto cd=_mm512_cmp_ps_mask(t.cut,_mm512_add_ps(y,tie),_CMP_GT_OQ);
        const auto end=_mm512_mask_blend_ps(cd,y,t.cut);
        const auto pi=_mm512_cmp_ps_mask(t.put,_mm512_add_ps(end,tie),_CMP_GT_OQ);
        t.best=_mm512_mask_blend_ps(live,unreachable,_mm512_mask_blend_ps(pi,end,t.put));
        auto winner=_mm512_maskz_set1_epi32(ld,LOSS);
        winner=_mm512_mask_set1_epi32(winner,ig,GAIN);
        winner=_mm512_mask_set1_epi32(winner,cd,CUT);
        t.from=(I16)_mm512_mask_set1_epi32(winner,pi,PUT);
    }
#endif
    // Only the lane index is independent: each mask below implements
    // exactly one scalar comparison in its original order. Source bits
    // travel with the selected scores; no horizontal sum or FMA is used.
    template<int W> __attribute__((always_inline))
    inline void vertical(typename Tile<W>::Cell& t, typename Tile<W>::Trace& tr,
                         const typename Tile<W>::Cell& diagonal, const typename Tile<W>::Cell& above,
                         const typename Tile<W>::Base& u, const typename Tile<W>::Edge& v,
                         const Tile<W>& b, int i, int j) const {
        using I=typename Tile<W>::Code;
        using F=typename Tile<W>::Score;
        const int h=j-i;
        const I live=(h>=b.low)&(h<=b.high)&(i<=b.n)&(j<=b.m);
        const F delta=((v.left>3)|(u.read>3)) ? F{} : (v.left==u.read ? u.yes : u.no);
        const F s=diagonal.best+v.stay+delta;
        const F g=above.gain+gx;
        const I take=g>above.pair+TIE;
        const F first=take ? g : above.pair;
        const I later=above.put>first+TIE;
        const F value=later ? above.put : first;
        const I source=later ? I{}+2 : (take&1);
        const F d=value+v.lose,e=above.loss+v.on;
        const F p=value+cut,z=above.cut+cuts;
        t.pair=j ? (live ? s : F{}+NO) : F{}+NO;
        t.loss=live ? (e>d ? e : d) : F{}+NO;
        t.cut=live ? (z>p ? z : p) : F{}+NO;
        tr.bits=(j ? diagonal.from : I{})|((e>d ? I{}+3 : source)<<3)|((z>p ? I{}+3 : source)<<5);
    }
    template<int W> __attribute__((always_inline))
    inline void horizontal(typename Tile<W>::Cell& t, typename Tile<W>::Trace& tr,
                           const typename Tile<W>::Cell& before,
                           const typename Tile<W>::Base& u, const typename Tile<W>::Edge& v,
                           const Tile<W>& b, int i, int j) const {
        using I=typename Tile<W>::Code;
        using F=typename Tile<W>::Score;
        const int h=j-i;
        const I live=(h>=b.low)&(h<=b.high)&(i<=b.n)&(j<=b.m);
        const F x0=F{}+any;
        const F x1=((u.read==v.left)&(v.before>x0)) ? v.before : x0;
        const F x=((u.read==v.right)&(v.behind>x1)) ? v.behind : x1;
        const F d=before.pair+x,e=before.gain+again,p=before.pair+put,z=before.put+puts;
        if(j){
            t.gain=live ? (e>d ? e : d) : F{}+NO;
            t.put=live ? (z>p ? z : p) : F{}+NO;
            tr.bits|=((e>d)&128)|((z>p)&256);
        } else t.gain=t.put=F{}+NO;
        const F loss=t.loss+(i ? v.lose+gx : F{}+NO);
        const F gain=t.gain+gx;
        const I ld=loss>t.pair+TIE;
        const F a=ld ? loss : t.pair;
        const I add=gain>a+TIE;
        const F y=add ? gain : a;
        const I cd=t.cut>y+TIE;
        const F end=cd ? t.cut : y;
        const I pi=t.put>end+TIE;
        t.best=live ? (pi ? t.put : end) : F{}+NO;
        t.from=pi ? I{}+int(PUT) : cd ? I{}+int(CUT) : add ? I{}+int(GAIN) : (ld&int(LOSS));
    }

    template<int W>
    void arrange(const ChunkData& C, Window* const* batch, Tile<W>& b) const {
        b.rows = b.cols = b.lo = b.hi = 0;
        for (int a = 0; a < W; ++a) {
            auto& q = *batch[a];
            b.rows = std::max(b.rows, b.n[a] = q.n());
            b.cols = std::max(b.cols, b.m[a] = q.m());
            b.lo = std::min(b.lo, b.low[a] = q.lo);
            b.hi = std::max(b.hi, b.high[a] = q.hi);
        }
        b.width = b.hi - b.lo + 3;
        b.prior.resize(b.width);
        b.next.resize(b.width);
        b.trace.resize(size_t(b.rows + 1) * b.width);
        b.bases.resize(b.cols + 1);
        b.edge.resize(b.rows + 1);
        b.enter.assign(b.rows + 1, -1);
        b.leave.assign(b.rows + 1, -1);
        b.gates.clear();
        size_t slots = 0;
        for (int a = 0; a < W; ++a) {
            auto& q = *batch[a];
            const Rd& r = *q.read;
            b.jumps[a].clear();
            b.active[a].clear();
            auto& pe = b.pe[a];
            pe.resize(q.m() + 1);
            pe[0] = 0;
            for (int j = 1; j <= q.m(); ++j) {
                auto& y = b.bases[j];
                const int pos = q.qa + j - 1, t = r.q[pos];
                y.read[a] = r.s[pos];
                y.yes[a] = hit[t];
                y.no[a] = miss[t];
                pe[j] = pe[j - 1] + err[t];
            }
            const int o = q.a - C.wb;
            auto& z = L[r.rev];
            for (int i = 0; i <= q.n(); ++i) {
                auto& v = b.edge[i];
                const int p = o + i;
                v.left[a] = p > 0 ? int(C.rb[p - 1]) : -1;
                v.right[a] = p < int(C.rb.size()) ? int(C.rb[p]) : -1;
                if (p > 0) {
                    v.stay[a] = z.stay[p - 1];
                    v.lose[a] = z.lose[p - 1];
                    v.on[a] = z.on[p - 1];
                    v.before[a] = z.before[p];
                }
                if (v.right[a] >= 0) v.behind[a] = z.behind[p];
            }
            auto t0 = std::lower_bound(C.tr.begin(), C.tr.end(), o, [](const Tract& t, int p) { return t.s < p; });
            auto t1 = t0;
            while (t1 != C.tr.end() && t1->s <= o + q.n()) ++t1;
            while (t1 != t0) {
                const auto& t = *--t1;
                if (t.e > o + q.n()) continue;
                const int s = t.s - o, e = t.e - o, j = int(b.gates.size());
                const int count = std::max(0, std::min(q.m(), s + q.hi) - std::max(0, s + q.lo) + 1);
                b.gates.push_back({a, int(t1 - C.tr.begin()), b.enter[s], b.leave[e], slots, count});
                b.enter[s] = b.leave[e] = j;
                slots += count;
            }
        }
        b.open.resize(slots);
        b.from.resize(slots);
    }

    static float length(const Model& md, const float* z, const std::vector<double>& pe,
                        int j, int x, int copies) {
        return z[md.qbin((pe[j] - pe[j - x]) / x) * (KC + KD) + copies];
    }
    template<int W>
    void open(const ChunkData& C, const Model& md, Window* const* batch, Tile<W>& b, int i) const {
        for (int idx = b.enter[i]; idx >= 0; idx = b.gates[idx].enter) {
            auto& g = b.gates[idx];
            const int a = g.lane;
            auto& q = *batch[a];
            const Tract& t = C.tr[g.index];
            const int start = std::max(0, i + q.lo);
            for (int h = 0; h < g.count; ++h) {
                auto& v = b.next[start + h - i - b.lo + 1];
                b.open[g.first + h] = v.best[a];
                b.from[g.first + h] = uint8_t(v.from[a]);
            }
            for (int other : b.active[a]) {
                const Tract& u = C.tr[other];
                if (u.s >= t.s || u.e > t.e) continue;
                const float* z = shown(md, u, C.rb, q.read->rev);
                for (int h = 0; h < g.count; ++h) {
                    const int e = std::min(q.m(), start + h + u.e - t.s);
                    if (e > 0) b.open[g.first + h] += length(md, z, b.pe[a], e, std::min(e, u.e - u.s), std::min(KC - 1, (u.e - u.s) / u.u));
                }
            }
            b.active[a].push_back(g.index);
        }
    }
    template<int W>
    void close(const ChunkData& C, const Model& md, Window* const* batch, Tile<W>& b, int i) const {
        // First charge each same-length traversal. All of them precede
        // any arriving jump, even for repeats with a common end.
        for (int idx = b.leave[i]; idx >= 0; idx = b.gates[idx].leave) {
            auto& g = b.gates[idx];
            const int a = g.lane;
            auto& q = *batch[a];
            const Tract& t = C.tr[g.index];
            const float* z = shown(md, t, C.rb, q.read->rev);
            for (int j = std::max(1, i + q.lo); j <= std::min(q.m(), i + q.hi); ++j) {
                auto& u = b.next[j - i - b.lo + 1];
                const float y = length(md, z, b.pe[a], j, std::min(j, t.e - t.s), std::min(KC - 1, (t.e - t.s) / t.u));
                u.pair[a] += y;
                u.loss[a] += y;
                u.cut[a] += y;
            }
        }
        for (int idx = b.leave[i]; idx >= 0; idx = b.gates[idx].leave) {
            auto& g = b.gates[idx];
            const int a = g.lane;
            auto& q = *batch[a];
            const auto& r = *q.read;
            const Tract& t = C.tr[g.index];
            const float* z = shown(md, t, C.rb, r.rev);
            const int size = t.e - t.s, cp = size / t.u, rem = size - cp * t.u;
            const int s = i - size, start = std::max(0, s + q.lo), cc = std::min(KC - 1, cp);
            for (int h = 0; h < g.count; ++h) {
                const int j = start + h;
                float v = b.open[g.first + h];
                if (v < NO / 2) continue;
                const int most = std::min({size + KD * t.u, q.m() - j, i + q.hi - j});
                int unit = 0, e = 0, next = rem + t.u;
                for (int x = 1; x <= most; ++x) {
                    const auto& u = b.bases[j + x];
                    const int y = u.read[a];
                    v += y > 3 ? 0.f : C.rb[t.s + unit] == y ? u.yes[a] : u.no[a];
                    if (++unit == t.u) unit = 0;
                    if (x != next) continue;
                    next += t.u;
                    if (++e == cp || j + x < i + q.lo) continue;
                    const int copies = e - cp + cc;
                    if (copies < 0 || copies >= KC + KD) continue;
                    const int k = j + x - i - b.lo + 1;
                    const float cand = v + length(md, z, b.pe[a], j + x, x, copies);
                    if (cand > b.next[k].pair[a] + TIE) {
                        b.next[k].pair[a] = cand;
                        auto& w = b.trace[size_t(i) * b.width + k].bits;
                        w[a] = (w[a] & ~7) | JUMP;
                        b.jumps[a].push_back({i, k, s, j, b.from[g.first + h]});
                    }
                }
            }
            auto& active = b.active[a];
            active.erase(std::find(active.begin(), active.end(), g.index));
        }
    }

    template<int W> __attribute__((always_inline))
    inline void walk(const ChunkData& C, const Model& md, Window* const* batch, Tile<W>& b) {
        arrange(C, batch, b);
        typename Tile<W>::Cell none{};
        using F=typename Tile<W>::Score;
        none.pair=none.loss=none.gain=none.cut=none.put=none.best=F{}+NO;
        for(int i=0;i<=b.rows;++i){
            auto& e=b.edge[i];
            const int jl=std::max(0,i+b.lo),jh=std::min(b.cols,i+b.hi);
            auto* trace=&b.trace[size_t(i)*b.width];
            const int first=jl-i-b.lo+1;
            b.next[first-1]=b.next[jh-i-b.lo+2]=none;
            const bool straight=i&&b.leave[i]<0;
            if(!straight){
                for(int j=jl;j<=jh;++j){
                    const int k=j-i-b.lo+1;
                    auto& t=b.next[k];
                    if(!i){
                        t=none;
                        if(!j)t.pair=F{};
                        trace[k].bits=typename Tile<W>::Code{};
                    } else vertical<W>(t,trace[k],b.prior[k],b.prior[k+1],b.bases[j],e,b,i,j);
                }
                if(b.leave[i]>=0)close(C,md,batch,b,i);
            }
            for(int j=jl;j<=jh;++j){
                const int k=j-i-b.lo+1;
                auto& t=b.next[k];
                if(straight)vertical<W>(t,trace[k],b.prior[k],b.prior[k+1],b.bases[j],e,b,i,j);
                horizontal<W>(t,trace[k],b.next[k-1],b.bases[j],e,b,i,j);
            }
            if (b.enter[i] >= 0) open(C, md, batch, b, i);
            for (int a = 0; a < W; ++a)
                if (i == b.n[a]) b.state[a] = b.next[b.m[a] - i - b.lo + 1].from[a];
            b.prior.swap(b.next);
        }
        for (int a = 0; a < W; ++a) unpack(*batch[a], b, a, path);
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("avx512f,avx512bw")))
    void wide(const ChunkData& C, const Model& md, Window* const* batch, Tile<16>& b) {
        constexpr int W=16;
        arrange(C, batch, b);
        typename Tile<W>::Cell none{};
        using F=typename Tile<W>::Score;
        none.pair=none.loss=none.gain=none.cut=none.put=none.best=F{}+NO;
        for(int i=0;i<=b.rows;++i){
            auto& e=b.edge[i];
            const int jl=std::max(0,i+b.lo),jh=std::min(b.cols,i+b.hi);
            auto* trace=&b.trace[size_t(i)*b.width];
            const int first=jl-i-b.lo+1;
            b.next[first-1]=b.next[jh-i-b.lo+2]=none;
            const bool straight=i&&b.leave[i]<0;
            if(!straight){
                for(int j=jl;j<=jh;++j){
                    const int k=j-i-b.lo+1;
                    auto& t=b.next[k];
                    if(!i){
                        t=none;
                        if(!j)t.pair=F{};
                        trace[k].bits=typename Tile<W>::Code{};
                    } else enter16(t,trace[k],b.prior[k],b.prior[k+1],b.bases[j],e,b,i,j);
                }
                if(b.leave[i]>=0)close(C,md,batch,b,i);
            }
            for(int j=jl;j<=jh;++j){
                const int k=j-i-b.lo+1;
                auto& t=b.next[k];
                if(straight)enter16(t,trace[k],b.prior[k],b.prior[k+1],b.bases[j],e,b,i,j);
                extend16(t,trace[k],b.next[k-1],b.bases[j],e,b,i,j);
            }
            if (b.enter[i] >= 0) open(C, md, batch, b, i);
            for (int a = 0; a < W; ++a)
                if (i == b.n[a]) b.state[a] = b.next[b.m[a] - i - b.lo + 1].from[a];
            b.prior.swap(b.next);
        }
        for (int a = 0; a < W; ++a) unpack(*batch[a], b, a, path);
    }
    __attribute__((target("avx2")))
    void medium(const ChunkData& C, const Model& md, Window* const* batch, Tile<8>& b) {
        walk(C, md, batch, b);
    }
#endif
    void align(const ChunkData& C, const Model& md) {
        std::vector<Window*> queue;
        queue.reserve(work.size());
        for (auto& q : work) queue.push_back(&q);
        auto shape = [](const Window* x) {
            return std::tuple(std::bit_width(unsigned(-x->lo)), std::bit_width(unsigned(x->hi)),
                              std::bit_width(unsigned(x->n())), std::bit_width(unsigned(x->m())));
        };
        std::sort(queue.begin(), queue.end(), [&](const Window* a, const Window* b) {
            if (shape(a) != shape(b)) return shape(a) < shape(b);
            return a->n() < b->n();
        });
        Tile<1> single;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        Tile<16> large;
        Tile<8> small;
        const bool avx512 = __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw");
        const bool avx2 = __builtin_cpu_supports("avx2");
#endif
        for (size_t j = 0; j < queue.size();) {
            auto p = queue.data() + j;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
            // In each dimension the largest member of a pack is less
            // than twice the smallest. A long tail cannot pad the rest.
            if (avx512 && queue.size() - j >= 16 && shape(p[0]) == shape(p[15])) {
                wide(C, md, p, large);
                j += 16;
                continue;
            }
            if (avx2 && queue.size() - j >= 8 && shape(p[0]) == shape(p[7])) {
                medium(C, md, p, small);
                j += 8;
                continue;
            }
#endif
            walk(C, md, p, single);
            ++j;
        }
    }
    // a difference: bases of the reference and of the read; how far it could reach if it were written otherwise
    struct Diff {
        int a, b, qa, qb, from, to;
        bool wide() const { return std::max(b - a, qb - qa) > WALL; }
    };
    std::vector<Diff> diffs;
    void plan(ChunkData& C, const Model& md, Rd& r) {
        const int W = (int)C.rb.size();
        diffs.clear();
        // where the runs and the repeats begin that end at the edge p or hold it, and where those end that begin there
        auto left = [&](int p) {
            if (p <= 0 || p > W) return p;
            int x = p - 1;
            while (x > 0 && C.rb[x - 1] == C.rb[x]) --x;
            if (const int t = C.tr_of[p - 1]; t >= 0) x = std::min(x, C.tr[t].s);
            return x;
        };
        auto right = [&](int p) {
            if (p < 0 || p >= W) return p;
            int x = p + 1;
            while (x < W && C.rb[x] == C.rb[x - 1]) ++x;
            if (const int t = C.tr_of[p]; t >= 0) x = std::max(x, C.tr[t].e);
            return x;
        };
        auto note = [&](int a, int b, int qa, int qb) {
            if (a >= C.wb && b <= C.we) diffs.push_back({a, b, qa, qb, left(a - C.wb) + C.wb - 4, right(b - C.wb) + C.wb + 4});
        };
        for (size_t k = 0; k < r.m.size(); ++k) {
            const Blk& x = r.m[k];
            for (int i = std::max(0, C.wb - x.r); i < x.len && x.r + i < C.we; ++i) {
                const int c = r.s[x.q + i], z = C.rb[x.r + i - C.wb];
                if (c != z && c < 4 && z < 4) note(x.r + i, x.r + i + 1, x.q + i, x.q + i + 1);
            }
            if (k + 1 < r.m.size()) note(x.r + x.len, r.m[k + 1].r, x.q + x.len, r.m[k + 1].q);
        }
        if (diffs.size() < 2) return;
        const auto& v = diffs;
        int r0 = std::max<int>(C.wb, r.m.front().r), r1 = std::min<int>(C.we, r.m.back().r + r.m.back().len);
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            const int ga = r.m[k].r + r.m[k].len, gb = r.m[k + 1].r;
            if (ga < C.wb && gb > C.wb) r0 = std::max(r0, gb);
            if (ga < C.we && gb > C.we) r1 = std::min(r1, ga);
        }
        for (size_t i = 0, j; i < v.size(); i = j) {
            int to = v[i].to;
            bool wide = v[i].wide();
            for (j = i + 1; j < v.size() && v[j].from <= to; ++j) {
                to = std::max(to, v[j].to);
                wide |= v[j].wide();
            }
            if (j - i < 2 || wide) continue;
            // between pairs of equal bases on either side
            const Diff &f = v[i], &l = v[j - 1];
            const int a = std::max({r0, f.from, i ? v[i - 1].b : r0}), b = std::min({r1, to, j < v.size() ? v[j].a : r1});
            if (a > f.a || b < l.b) continue;
            const int qa = f.qa - (f.a - a), qb = l.qb + (b - l.b);
            if (qa < 0 || qb > (int)r.s.size() || qa > qb) continue;
            int lo = 0, hi = 0;
            for (size_t k = i; k < j; ++k)
                for (int d : {v[k].qa - qa - (v[k].a - a), v[k].qb - qa - (v[k].b - a)}) {
                    lo = std::min(lo, d);
                    hi = std::max(hi, d);
                }
            work.push_back({&r, a, b, qa, qb, lo - BAND, hi + BAND});
        }
    }
    void stitch(ChunkData& C, Rd& r, size_t& next) {
        out.clear();
        auto add = [&](const Blk& x) {
            if (!out.empty() && out.back().r + out.back().len == x.r && out.back().q + out.back().len == x.q) out.back().len += x.len;
            else out.push_back(x);
        };
        size_t at = 0;             // block of the first alignment that is copied next,
        int done = r.m.front().r;  // and the base of the reference from which on
        auto copy = [&](int upto) {
            for (; at < r.m.size(); ++at) {
                Blk x = r.m[at];
                if (const int c = done - x.r; c > 0) x.r += c, x.q += c, x.len -= c;
                if (x.len <= 0) continue;
                const bool part = x.r + x.len > upto;
                if (part) x.len = upto - x.r;
                if (x.len > 0) add(x);
                if (part) return;
            }
        };
        while (next < work.size() && work[next].read == &r) {
            auto& q = work[next++];
            copy(q.a);
            for (size_t h = q.first; h < q.last; ++h) add(path[h]);
            done = q.b;
        }
        copy(1 << 30);
        if (out.size() > r.m.size()) r.m = C.store.take<Blk>(out.size());
        r.m.n = (uint32_t)out.size();
        std::copy(out.begin(), out.end(), r.m.begin());
    }

  public:
    // the reads of machine mc, or all
    void all(ChunkData& C, const Model& md, int mc = -1) {
        auto ln = [](double x) { return (float)std::log(std::max(x, 1e-12)); };
        if (known != md.laws) {
            known = md.laws;
            law.resize((size_t)NCL * KC * NQB * (KC + KD));
            size_t k = 0;
            for (auto& c : md.shown)
                for (auto& n : c)
                    for (auto& q : n)
                        for (double x : q) law[k++] = ln(x);
            const double pi = 0.5 * md.pi_indel;
            gx = ln(1 - md.ge);
            any = ln(md.go_base / 4);
            again = ln(md.ge / 4);
            cut = ln(pi * (1 - LONG));
            put = ln(pi * (1 - LONG) / 4);
            cuts = ln(LONG);
            puts = ln(LONG / 4);
            for (int q = 0; q < 94; ++q) {
                err[q] = q < 3 ? 0.05 : md.eq[q];
                const double e = q < 3 ? 0.5 : md.eq[q];
                hit[q] = ln(1 - e);
                miss[q] = ln(e / 3 + (1 - e) * md.pi_snp / 3);
            }
        }
        price(md, C.rb, C.tr, G);
        for (int z : {0, 1}) {
            auto to = [&](const std::vector<double>& x, std::vector<float>& y, double more) {
                y.resize(x.size());
                double was = -1;
                float l = 0;
                for (size_t i = 0; i < x.size(); ++i) {
                    if (x[i] != was) was = x[i], l = ln(was + more);
                    y[i] = l;
                }
            };
            to(G[z].lose, L[z].lose, 0);
            to(G[z].stay, L[z].stay, 0);
            to(G[z].on, L[z].on, 0);
            to(G[z].left, L[z].before, md.go_base / 4);
            to(G[z].right, L[z].behind, md.go_base / 4);
        }
        work.clear();
        path.clear();
        for (auto& r : C.rd)
            if (mc < 0 || r.mc == mc) plan(C, md, r);
        align(C, md);
        for (size_t next = 0; next < work.size();) stitch(C, *work[next].read, next);
    }
};
}  // namespace hap
