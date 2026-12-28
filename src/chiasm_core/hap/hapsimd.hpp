#pragma once
#include <bit>
#include "hapcore.hpp"
namespace hap {
// ---------------------------------------------------------------- inner loops, four numbers at a time
typedef double V4 __attribute__((vector_size(32)));
typedef double U4 __attribute__((vector_size(32), aligned(8), may_alias));
typedef int64_t L4 __attribute__((vector_size(32)));
#if defined(__clang__) || __GNUC__ >= 12
#define HAP_MIX(a, b, i, j, k, l) __builtin_shufflevector(a, b, i, j, k, l)
#else
#define HAP_MIX(a, b, i, j, k, l) __builtin_shuffle(a, b, L4{i, j, k, l})
#endif
#define HAP_AT(p) (*(U4*)(p))
#define HAP_OF(p) (*(const U4*)(p))
#define HAP_SUM(v) (((v)[0] + (v)[1]) + ((v)[2] + (v)[3]))
#define HAP_MAX(a, b) ((a) > (b) ? (a) : (b))
#define HAP_IN inline __attribute__((always_inline))
// ---- alignment (Fitter). Rows lo to hi of a column are in use, and the rows beside them are zero
// at a column: chance to go on without a gap, to lose the next base (go), or to go on losing (ge), and to come back from a gain (gx) or from a loss (xd)
struct Costs {
    double stay, go, ge, gx, xd;
    const double* gap = nullptr;  // by row: what the read says of a loss there
};
// at an edge between two bases: chance to gain a given base (any), one more of any kind (on), and on top of that the base before the edge (a), which
// the read shows with chance A, or the one behind it (b, B)
struct Gain {
    double any, on, a, b;
    const double *A, *B, *own;  // own: what the read says of a base as one that it gained
};
// where a left and a right part meet: a loss may end on the left (dl) or on the right side (dr), or go on across (dd), begun on either side
struct Seam {
    double stay, gx, dl, dr, dd;
    const double* gap;
};
// to the next column: M[i + 1] from all states at i, with the chance e of base i of the read; D[i] from M and D at i
HAP_IN void step_(double* M, const double* I, double* D, const double* e, int lo, int hi, const Costs& c) {
    for (int i = hi - 3; i > lo - 4; i -= 4) {
        const V4 m = HAP_OF(M + i), d = HAP_OF(D + i);
        HAP_AT(M + i + 1) = (m * c.stay + HAP_OF(I + i) * c.gx + d * c.xd) * HAP_OF(e + i);
        HAP_AT(D + i) = m * c.go * HAP_OF(c.gap + i) + d * c.ge;
    }
}
HAP_IN void chain_(const double* M, double* I, int lo, int hi, const Gain& c) {  // within a column: I[i + 1] = M[i] * gain[i] + I[i] * on
    const double r = c.on, r2 = r * r;
    const V4 R{r, r2, r2 * r, r2 * r2}, Z{};
    V4 P{};
    I[lo] = 0;
    for (int i = lo; i < hi; i += 4) {
        const V4 x = HAP_OF(M + i) * (c.any + c.a * HAP_OF(c.A + i) + c.b * HAP_OF(c.B + i)) * HAP_OF(c.own + i);
        const V4 y = x + HAP_MIX(x, Z, 4, 0, 1, 2) * r, d = y + HAP_MIX(y, Z, 4, 4, 0, 1) * r2 + P * R;
        P = HAP_MIX(d, d, 3, 3, 3, 3);
        HAP_AT(I + i + 1) = d;
    }
    HAP_AT(I + hi + 1) = Z;
}
// Fused chain_ + exits_ + step_ for v2.3.0 Gain + Costs: keeps I[] in registers!
template <bool Exit>
HAP_IN double transit_(double* M, double* D, const double* e, const double* w, int lo, int hi, const Gain& g, const Costs& c) {
    const double r = g.on, r2 = r * r;
    const V4 R{r, r2, r2 * r, r2 * r2}, Z{};
    V4 P{}, sum{}, m = HAP_OF(M + lo);
    for (int i = lo; i <= hi; i += 4) {
        const V4 x = m * (g.any + g.a * HAP_OF(g.A + i) + g.b * HAP_OF(g.B + i)) * HAP_OF(g.own + i);
        const V4 y = x + HAP_MIX(x, Z, 4, 0, 1, 2) * r;
        const V4 d = y + HAP_MIX(y, Z, 4, 4, 0, 1) * r2 + P * R;
        V4 ins = HAP_MIX(d, P, 4, 0, 1, 2);
        P = HAP_MIX(d, d, 3, 3, 3, 3);
        if (i + 3 > hi) {
            const L4 lane{0, 1, 2, 3};
            ins = (V4)((L4)ins & (lane <= std::int64_t(hi - i)));
        }
        const V4 del = HAP_OF(D + i);
        const V4 next = HAP_OF(M + i + 4);
        if constexpr (Exit) sum += (m + ins * c.gx + del * c.xd) * HAP_OF(w + i);
        HAP_AT(M + i + 1) = (m * c.stay + ins * c.gx + del * c.xd) * HAP_OF(e + i);
        HAP_AT(D + i) = m * c.go * HAP_OF(c.gap + i) + del * c.ge;
        m = next;
    }
    return HAP_SUM(sum);
}
HAP_IN double exits_(const double* M, const double* I, const double* D, const double* w, int lo, int hi, const Costs& c) {
    V4 s{};
    for (int i = lo; i <= hi; i += 4) s += (HAP_OF(M + i) + HAP_OF(I + i) * c.gx + HAP_OF(D + i) * c.xd) * HAP_OF(w + i);
    return HAP_SUM(s);
}
// a repeat read as `whole` units and more: x goes through the bases that follow each row in S, which are compared with the unit E[0], E[1], ...;
// where the path may leave, what arrives there is added to `to`, by the law of the copies shown (cp + d) at the quality of these bases (pe: expected
// errors up to a base, edge: borders of the quality strata). ends: what a read that ends in the repeat adds, or none
struct Repeat {
    const double* const* E;
    int u, len, next, d, cp;
    const Model::Law* law;
    const double *pe, *edge;
};
HAP_IN double cross_(double* S, const Repeat& r, int lo, int hi, int n, double* to, bool ends) {
    static thread_local std::vector<double> least;
    least.assign(hi - lo + 8, 0.0);
    double fin = 0;
    const int base = lo;
    double* L = least.data();
    for (int i = lo; i <= hi; i += 4) HAP_AT(L + (i - base)) = HAP_OF(S + (i - base)) * 1e-30;
    int next = r.next, d = r.d, k = 0;
    for (int x = 1; d <= KD; ++x) {
        hi = std::min(hi, n - x);
        while (lo <= hi && !(S[lo - base] > 0) && !(S[lo - base + 1] > 0) && !(S[lo - base + 2] > 0) && !(S[lo - base + 3] > 0)) lo += 4;
        if (lo > hi) break;
        const double* e = r.E[k] + x - 1;
        if (++k == r.u) k = 0;
        for (int i = lo; i <= hi; i += 4) {
            const V4 v = HAP_OF(S + (i - base)) * HAP_OF(e + i);
            HAP_AT(S + (i - base)) = (V4)((L4)v & (v > HAP_OF(L + (i - base))));
        }
        if (ends && x > r.len && hi == n - x && S[hi - base] > 0) {
            double t = 0;
            int b = 0;
            while (b < NQB - 1 && r.pe[n] - r.pe[hi] > r.edge[b] * x) ++b;
            for (int j = (x - r.len + r.u - 1) / r.u; j <= KD; ++j) t += (*r.law)[b][j + r.cp];
            fin += S[hi - base] * t;
        }
        if (x != next) continue;
        next += r.u;
        const int now = d++;
        if (now == 0 || now < -r.cp) continue;
        V4 q[NQB], f[NQB];
        for (int b = 0; b < NQB; ++b) {
            q[b] = V4{} + (*r.law)[b][now + r.cp];
            f[b] = V4{} + (b ? r.edge[b - 1] * x : 0);
        }
        for (int i = lo; i <= hi; i += 4) {
            const V4 v = HAP_OF(S + (i - base)), y = HAP_OF(r.pe + i + x) - HAP_OF(r.pe + i);
            L4 a = (L4)q[0];
            for (int b = 1; b < NQB; ++b) {
                const L4 m = y > f[b];
                a = ((L4)q[b] & m) | (a & ~m);
            }
            HAP_AT(to + i + x) = HAP_OF(to + i + x) + v * (V4)a;
        }
    }
    return fin;
}
// the column where a left part (M, I, D) and a right one (m, d; row n - i is the left one's row i) meet
HAP_IN double meet_(const double* M, const double* I, const double* D, const double* m, const double* d, int n, int lo, int hi, const Seam& c) {
    double z = 0;
    int i = lo;
    V4 s{};
    for (; i + 3 <= hi; i += 4) {
        const V4 a = HAP_OF(M + i), b = HAP_OF(D + i), x = HAP_OF(m + n - i - 3), y = HAP_OF(d + n - i - 3);
        s += HAP_MIX(x, x, 3, 2, 1, 0) * (a * c.stay + HAP_OF(I + i) * c.gx + b * c.dl) + HAP_MIX(y, y, 3, 2, 1, 0) * (a * c.dr + b * c.dd / HAP_OF(c.gap + i));
    }
    for (; i <= hi; ++i) z += m[n - i] * (M[i] * c.stay + I[i] * c.gx + D[i] * c.dl) + d[n - i] * (M[i] * c.dr + D[i] * c.dd / c.gap[i]);
    return z + HAP_SUM(s);
}
// ---- repeats (score_tract). Products over n reads, in Q lanes, a multiple of four: m = product of p a + (1 - p) b and, if asked for, u = product of
// (a + b) / 2; a and b go on by `step` from read to read. The largest lane is brought to one and its logarithm goes to s
template <int N>
HAP_IN double level_(V4 (&m)[N], int B) {
    V4 t = m[0];
    for (int k = 1; k < B; ++k) t = HAP_MAX(t, m[k]);
    const double x = std::max(std::max(t[0], t[1]), std::max(t[2], t[3]));
    if (!(x > 0)) return 0;
    for (int k = 0; k < B; ++k) m[k] = m[k] / x;
    return std::log(x);
}
HAP_IN void product_(const double* a, const double* b, size_t step, const double* p, int n, int Q, double* m, double* u, double* s) {
    V4 M[4] = {}, U[4] = {};
    const int B = Q / 4;
    for (int k = 0; k < B; ++k) M[k] = U[k] = V4{} + 1.0;
    s[0] = s[1] = 0;
    for (int r = 0; r < n; ++r, a += step, b += step) {
        const double x = p[r], y = 1 - x;
        for (int k = 0; k < B; ++k) {
            const V4 v = HAP_OF(a + 4 * k), w = HAP_OF(b + 4 * k);
            M[k] *= v * x + w * y;
            if (u) U[k] *= (v + w) * 0.5;
        }
        if (r % 24 == 23) {
            s[0] += level_(M, B);
            if (u) s[1] += level_(U, B);
        }
    }
    s[0] += level_(M, B);
    if (u) s[1] += level_(U, B);
    for (int k = 0; k < B; ++k) {
        HAP_AT(m + 4 * k) = M[k];
        if (u) HAP_AT(u + 4 * k) = U[k];
    }
}
// m[j] = product over reads of (1 - c[j]) x + c[j] y, j < 8; returns the logarithm that was taken out
HAP_IN double blend_(const double* x, const double* y, int n, const double* c, double* m) {
    V4 M[2] = {V4{} + 1.0, V4{} + 1.0};
    double s = 0;
    for (int r = 0; r < n; ++r) {
        for (int k = 0; k < 2; ++k) {
            const V4 v = HAP_OF(c + 4 * k);
            M[k] *= (1.0 - v) * x[r] + v * y[r];
        }
        if (r % 24 == 23) s += level_(M, 2);
    }
    s += level_(M, 2);
    for (int k = 0; k < 2; ++k) HAP_AT(m + 4 * k) = M[k];
    return s;
}
// ---- reads of one strand at one site that show the same change of length (score_tract). They slip alike: where i of t reads have slipped by k, the next
// one does with chance (p + i tau) / (1 + t tau), where p is the law of its class (Polya's urn). But which copy it comes from is drawn anew every time
struct Heap {
    int d, n;              // the change, and how many reads show it
    const double *law;     // mean chance of that among these reads, by the change of their copy: rows of lanes
    const double *lk, *p;  // the same for every read, and the chance that it comes from the first copy
    const int* alike;      // how many reads from this one on are the same in both
    const double* from[4]; // chance that j of the reads come from the first copy, j = 0 to n, by what is known of it (see Draw): FEW, ANY by lane
    double one;            // the chances are brought near one: they are multiplied by this for every read
};
// what is known of the copy of a read: its phase; nothing; or in every lane another share of the reads comes from the second copy, few or any
enum Draw { PHASED, EVEN, FEW, ANY };
// For two copies, rows x and y of the laws, whose changes differ by `by`: chance of all that the heaps show, in B times four lanes, which m is
// multiplied by. A slip is shown by the reads of the two copies in heaps that lie `by` apart, so that the heaps make chains. How many reads of a heap
// come from the first copy is summed over along the chain; a slip that reads of both copies show has the mean chance over all orders of these reads.
// share: of the second copy, by lane; at: the lane of the laws that is used then. Q: lanes of the laws, step: from read to read

// f(j,l) for adjacent heaps is independent of how copy counts are drawn.
// On diagonal n=j+l both predecessors live on n-1. Walk l downward so
// they survive in a single row. For any fixed l this still integrates
// over j in increasing order. In particular, no sum is reassociated.
struct Occupancy {
    const double *a, *b, *input;
    double *output, *row;
    int height, width;
    double one, two, tau;
};
template<int R,int N>
HAP_IN void occupy_(const Occupancy& z) {
    auto* __restrict__ f = z.row;
    auto* __restrict__ w = z.output;
    const auto* __restrict__ v = z.input;
    const auto* a = z.a;
    const auto* b = z.b;
    const int m=z.width, h=z.height;
    constexpr size_t jump=N*R;
    std::fill_n(w, size_t(m+1)*jump, 0.0);
    for(int k=0;k<R;++k) f[k]=1.;
    for(int k=0;k<N*R;++k) w[size_t(m)*jump+k]+=v[k];
    for(int n=1;n<=h+m;++n){
        int lo=std::max(0,n-h),hi=std::min(n,m);
        const double inv=1./n,shift=(n-1)*z.tau;
        if(hi==n){
            const double c=double(n)*inv*z.two;
            auto* cur=f+size_t(n)*R;
            auto* dest=w+size_t(m-n)*jump;
            #pragma omp simd
            for(int k=0;k<R;++k){
                const double q=c*(b[k]+shift)*cur[k-R];
                cur[k]=q;
                dest[k]+=v[k]*q;
                if constexpr(N==2)dest[k+R]+=v[k+R]*q;
            }
            --hi;
        }
        for(int l=hi;l>=std::max(1,lo);--l){
            const int j=n-l;
            const double u=double(j)*inv*z.one,c=double(l)*inv*z.two;
            auto* cur=f+size_t(l)*R;
            auto* dest=w+size_t(m-l)*jump;
            const auto* src=v+size_t(j)*jump;
            #pragma omp simd
            for(int k=0;k<R;++k){
                const double q=u*(a[k]+shift)*cur[k]+c*(b[k]+shift)*cur[k-R];
                cur[k]=q;
                dest[k]+=src[k]*q;
                if constexpr(N==2)dest[k+R]+=src[k+R]*q;
            }
        }
        if(!lo){
            const double u=double(n)*inv*z.one;
            auto* dest=w+size_t(m)*jump;
            const auto* src=v+size_t(n)*jump;
            #pragma omp simd
            for(int k=0;k<R;++k){
                const double q=u*(a[k]+shift)*f[k];
                f[k]=q;
                dest[k]+=src[k]*q;
                if constexpr(N==2)dest[k+R]+=src[k+R]*q;
            }
        }
    }
}
#if defined(__x86_64__)
template<int R,int N> __attribute__((target("avx512f")))
inline void occupy_wide(const Occupancy& z) { occupy_<R,N>(z); }
template<int R,int N> __attribute__((target("avx2")))
inline void occupy_medium(const Occupancy& z) { occupy_<R,N>(z); }
#endif
template<int R,int N>
inline void occupy(const Occupancy& z) {
#if defined(__x86_64__)
    if(R%8==0 && __builtin_cpu_supports("avx512f")) return occupy_wide<R,N>(z);
    if(__builtin_cpu_supports("avx2"))return occupy_medium<R,N>(z);
#endif
    occupy_<R,N>(z);
}
template <int B, int W, int N=1>
HAP_IN double urn_(const Heap* H, int nh, int x, int y, int by, double tau, int Q, size_t step, const double* share, int at, double* m,
                   double* alternate=nullptr, double* scale=nullptr) {
    constexpr int R=4*B;
    constexpr size_t stride=R*N;
    static_assert(N==1 || (N==2 && W==PHASED));
    static thread_local std::vector<double> mem;
    int most=0;
    for(int i=0;i<nh;++i)most=std::max(most,H[i].n);
    const size_t plane=size_t(most+1)*stride;
    mem.resize(2*plane+size_t(most+1)*R);
    double *v=mem.data(), *w=v+plane, *f=w+plane;
    auto row = [&](V4& r, const double* t, int c, int k) {
        if (W < FEW) r = HAP_OF(t + c * Q + 4 * k);
        else r = V4{} + t[c * Q + at];
    };
    auto drawn = [&](int d, V4& r, const Heap& g, int j, int k) {
        if (W < FEW) r = V4{} + g.from[d?EVEN:W][j];
        else r = HAP_OF(g.from[W] + j * R + 4 * k);
    };
    auto find = [&](int d) {
        for (int i = 0; i < nh; ++i)
            if (H[i].d == d) return i;
        return -1;
    };
    V4 M[N][B], z;
    double s[N]{};
    for (int d=0;d<N;++d){
        double* dst=d?alternate:m;
    for (int k = 0; k < B; ++k) M[d][k] = HAP_OF(dst + 4 * k);

    for (int i = 0; i < nh; ++i) {
        const Heap& h = H[i];
        // what every read shows for itself, next to the mean of its heap
        if (h.alike[0] == h.n) continue;
        V4 a[B], b[B], g[B];
        for (int k = 0; k < B; ++k) row(a[k], h.law, x, k), row(b[k], h.law, y, k);
        for (int r = 0, same; r < h.n; r += same) {
            same = h.alike[r];
            const double* t = h.lk + r * step;
            const double p = d || W == EVEN ? 0.5 : W == PHASED ? h.p[r] : 0;
            for (int k = 0; k < B; ++k) {
                const V4 q = W < FEW ? V4{} + p : 1.0 - HAP_OF(share + 4 * k), o = 1.0 - q;
                V4 u, w;
                row(u, t, x, k), row(w, t, y, k);
                g[k] = (q * u + o * w) / (q * a[k] + o * b[k]);
            }
            for (int i = 0; i < same; ++i) {
                for (int k = 0; k < B; ++k) M[d][k] *= g[k];
                if (i % 24 == 23) s[d] += level_(M[d], B);
            }
        }
        s[d] += level_(M[d], B);
    }
    }
    for (int i=0;i<nh;++i){
        if(!by){
            V4 a[B];
            for(int k=0;k<B;++k)row(a[k],H[i].law,x,k);
            for(int d=0;d<N;++d){
                for(int j=0;j<H[i].n;++j){
                    for(int k=0;k<B;++k)M[d][k]*=(a[k]+tau*j)*H[i].one;
                    if(j%24==23)s[d]+=level_(M[d],B);
                }
                s[d]+=level_(M[d],B);
            }
            continue;
        }
        if(find(H[i].d-by)>=0)continue;
        const Heap* h=H+i;
        V4 t[B],a[B],b[B];
        for(int k=0;k<B;++k)t[k]=V4{}+1.,row(b[k],h->law,y,k);
        for(int j=h->n;j>=0;--j){
            for(int k=0;k<B;++k){
                for(int d=0;d<N;++d){
                    drawn(d,z,*h,j,k);
                    HAP_AT(v+j*stride+d*R+4*k)=z*t[k];
                }
                t[k]*=(b[k]+tau*(h->n-j))*h->one;
            }
        }
        for(;;){
            for(int k=0;k<B;++k)t[k]=V4{}+1.,row(a[k],h->law,x,k);
            const int next=find(h->d+by);
            if(next<0){
                V4 e[N][B]{};
                for(int j=0;j<=h->n;++j)
                    for(int k=0;k<B;++k){
                        for(int d=0;d<N;++d)e[d][k]+=HAP_OF(v+j*stride+d*R+4*k)*t[k];
                        t[k]*=(a[k]+tau*j)*h->one;
                    }
                for(int d=0;d<N;++d){
                    for(int k=0;k<B;++k)M[d][k]*=e[d][k];
                    s[d]+=level_(M[d],B);
                }
                break;
            }
            const auto& g=H[next];
            double aa[R],bb[R];
            for(int k=0;k<B;++k){
                row(b[k],g.law,y,k);
                HAP_AT(aa+4*k)=a[k];HAP_AT(bb+4*k)=b[k];
            }
            occupy<R,N>({aa,bb,v,w,f,h->n,g.n,h->one,g.one,tau});
            for(int d=0;d<N;++d){
                V4 top{};
                for(int j=0;j<=g.n;++j)
                    for(int k=0;k<B;++k){
                        drawn(d,z,g,j,k);
                        auto* dst=w+j*stride+d*R+4*k;
                        const V4 q=HAP_OF(dst)*z;
                        HAP_AT(dst)=q;
                        top=HAP_MAX(top,q);
                    }
                const double u=std::max(std::max(top[0],top[1]),std::max(top[2],top[3]));
                if(u>0){
                    for(int j=0;j<=g.n;++j)
                        for(int k=0;k<B;++k){
                            auto* dst=w+j*stride+d*R+4*k;
                            HAP_AT(dst)=HAP_OF(dst)/u;
                        }
                    s[d]+=std::log(u);
                }
            }
            std::swap(v,w);h=&g;
        }
    }
    for(int k=0;k<B;++k)HAP_AT(m+4*k)=M[0][k];
    if constexpr(N==2){
        for(int k=0;k<B;++k)HAP_AT(alternate+4*k)=M[1][k];
        *scale=s[1];
    }
    return s[0];
}
HAP_IN double urns_(const Heap* H, int nh, int x, int y, int by, double tau, int Q, size_t step, Draw how, const double* share, int at, double* m, double* aux, double* amount) {
    if(aux){
        if (Q==4) return urn_<1,PHASED,2>(H,nh,x,y,by,tau,Q,step,share,at,m,aux,amount);
        if (Q==8) return urn_<2,PHASED,2>(H,nh,x,y,by,tau,Q,step,share,at,m,aux,amount);
        if (Q==12) return urn_<3,PHASED,2>(H,nh,x,y,by,tau,Q,step,share,at,m,aux,amount);
        if (Q==16) return urn_<4,PHASED,2>(H,nh,x,y,by,tau,Q,step,share,at,m,aux,amount);
    }
    if (how == FEW) return urn_<2, FEW>(H, nh, x, y, by, tau, Q, step, share, at, m);
    if (how == ANY) return urn_<2, ANY>(H, nh, x, y, by, tau, Q, step, share, at, m);
    if (how == EVEN)
        return Q == 4 ? urn_<1, EVEN>(H, nh, x, y, by, tau, Q, step, share, at, m) : Q == 8 ? urn_<2, EVEN>(H, nh, x, y, by, tau, Q, step, share, at, m)
               : Q == 12 ? urn_<3, EVEN>(H, nh, x, y, by, tau, Q, step, share, at, m) : urn_<4, EVEN>(H, nh, x, y, by, tau, Q, step, share, at, m);
    return Q == 4 ? urn_<1, PHASED>(H, nh, x, y, by, tau, Q, step, share, at, m) : Q == 8 ? urn_<2, PHASED>(H, nh, x, y, by, tau, Q, step, share, at, m)
           : Q == 12 ? urn_<3, PHASED>(H, nh, x, y, by, tau, Q, step, share, at, m) : urn_<4, PHASED>(H, nh, x, y, by, tau, Q, step, share, at, m);
}
// The same, in less time, but never less than that: as if every read of a heap found all others that may have the same slip there before it, and as if
// all reads of a heap were its mean. Where no slip is shared and the reads of a heap are alike and their copy is unknown, this is the chance itself
template <int B, int W>
HAP_IN double bound_(const Heap* H, int nh, int x, int y, int by, double tau, int Q, const double* share, int at, double* m) {
    auto row = [&](V4& r, const double* t, int c, int k) {
        if (W < FEW) r = HAP_OF(t + c * Q + 4 * k);
        else r = V4{} + t[c * Q + at];
    };
    V4 M[B];
    for (int k = 0; k < B; ++k) M[k] = HAP_OF(m + 4 * k);
    double s = 0;
    int c = 0;
    for (int i = 0; i < nh; ++i) {
        const Heap& h = H[i];
        V4 a[B], b[B];
        for (int k = 0; k < B; ++k) row(a[k], h.law, x, k), row(b[k], h.law, y, k);
        int near = 0;
        for (int j = 0; by && j < nh; ++j)
            if (H[j].d == h.d + by || H[j].d == h.d - by) near += H[j].n;
        for (int t = 0; t < h.n; ++t) {
            const double p = W == EVEN ? 0.5 : W == PHASED ? h.p[t] : 0, u = (t + near) * tau * (by && W < FEW ? std::max(p, 1 - p) : 1.0);
            for (int k = 0; k < B; ++k) {
                const V4 q = W < FEW ? V4{} + p : 1.0 - HAP_OF(share + 4 * k);
                M[k] *= (q * a[k] + (1.0 - q) * b[k] + u) * h.one;
            }
            if (++c % 24 == 0) s += level_(M, B);
        }
    }
    s += level_(M, B);
    for (int k = 0; k < B; ++k) HAP_AT(m + 4 * k) = M[k];
    return s;
}
HAP_IN double bounds_(const Heap* H, int nh, int x, int y, int by, double tau, int Q, Draw how, const double* share, int at, double* m) {
    if (how == FEW) return bound_<2, FEW>(H, nh, x, y, by, tau, Q, share, at, m);
    if (how == ANY) return bound_<2, ANY>(H, nh, x, y, by, tau, Q, share, at, m);
    if (how == EVEN)
        return Q == 4 ? bound_<1, EVEN>(H, nh, x, y, by, tau, Q, share, at, m) : Q == 8 ? bound_<2, EVEN>(H, nh, x, y, by, tau, Q, share, at, m)
               : Q == 12 ? bound_<3, EVEN>(H, nh, x, y, by, tau, Q, share, at, m) : bound_<4, EVEN>(H, nh, x, y, by, tau, Q, share, at, m);
    return Q == 4 ? bound_<1, PHASED>(H, nh, x, y, by, tau, Q, share, at, m) : Q == 8 ? bound_<2, PHASED>(H, nh, x, y, by, tau, Q, share, at, m)
           : Q == 12 ? bound_<3, PHASED>(H, nh, x, y, by, tau, Q, share, at, m) : bound_<4, PHASED>(H, nh, x, y, by, tau, Q, share, at, m);
}
// Chance of what a read shows at every effect of a site (see kern), v = e^-effect: a v / ((1 + low (v - 1)) (1 + high (v - 1))) + b; for a read that
// ends in the repeat a / (1 + low (v - 1)) + b
HAP_IN void shown_(double a, double b, double low, double high, bool ends, const double* v, int Q, double* t) {
    for (int k = 0; k < Q; k += 4) {
        const V4 x = HAP_OF(v + k), u = x - 1.0;
        V4 g = a / (1.0 + low * u);
        if (!ends) g *= x / (1.0 + high * u);
        HAP_AT(t + k) = HAP_MAX(g + b, V4{} + 1e-6);
    }
}
// a' J b
HAP_IN double form_(const double* J, const double* a, const double* b, int Q) {
    V4 t{};
    for (int q = 0; q < Q; ++q) {
        V4 v{};
        for (int p = 0; p < Q; p += 4) v += HAP_OF(J + q * Q + p) * HAP_OF(b + p);
        t += v * a[q];
    }
    return HAP_SUM(t);
}
HAP_IN double dot_(const double* x, const double* y, int n) {
    V4 a{}, b{}, c{}, d{};
    int i = 0;
    for (; i + 16 <= n; i += 16) {
        a += HAP_OF(x + i) * HAP_OF(y + i);
        b += HAP_OF(x + i + 4) * HAP_OF(y + i + 4);
        c += HAP_OF(x + i + 8) * HAP_OF(y + i + 8);
        d += HAP_OF(x + i + 12) * HAP_OF(y + i + 12);
    }
    for (; i + 4 <= n; i += 4) a += HAP_OF(x + i) * HAP_OF(y + i);
    a += b + (c + d);
    double s = HAP_SUM(a);
    for (; i < n; ++i) s += x[i] * y[i];
    return s;
}
HAP_IN double triple_(const double* x, const double* y, const double* z, int n) {
    V4 t{};
    for (int i = 0; i < n; i += 4) t += HAP_OF(x + i) * HAP_OF(y + i) * HAP_OF(z + i);
    return HAP_SUM(t);
}
// which copy a read comes from: adds p w / (p a + (1 - p) b) and (1 - p) w / (p a + (1 - p) b) to the two rows of its kind
HAP_IN void share_(const double* a, const double* b, size_t step, const double* p, const double* w, const int* kind, int n, int Q, double* C) {
    for (int r = 0; r < n; ++r, a += step, b += step) {
        if (kind[r] < 0) continue;
        const double x = p[r], y = 1 - x;
        double* t = C + (size_t)kind[r] * 2 * Q;
        for (int k = 0; k < Q; k += 4) {
            const V4 v = w[r] / (HAP_OF(a + k) * x + HAP_OF(b + k) * y);
            HAP_AT(t + k) = HAP_OF(t + k) + v * x;
            HAP_AT(t + Q + k) = HAP_OF(t + Q + k) + v * y;
        }
    }
}

// ---- pairs of haplotypes (window). ya, yb, y0: how well each of R reads (a multiple of four; beyond the last one all are one) fits the two and the
// reference; w: weight of each read, q: chance that it comes from the first copy
// logarithms of products over reads: of the best of the three fits, of the mean of both, with the copies known one way or the other, of what a read
// of another origin gains; k, m: reads that tell the two apart, and tell for the first; kr, mr: the same for the reference against both
struct PairSums {
    double top, even, k, m, one, two, stray, kr, mr;
};
HAP_IN double best_(const double* ya, const double* yb, const double* y0, int R) {
    V4 t = V4{} + 1.0;
    double s = 0;
    for (int r = 0; r < R; r += 4) {
        const V4 a = HAP_OF(ya + r), b = HAP_OF(yb + r), c = HAP_OF(y0 + r), m = HAP_MAX(a, b);
        t *= HAP_MAX(m, c);
        if (r % 32 == 28) {
            s += std::log(t[0] * t[1]) + std::log(t[2] * t[3]);
            t = V4{} + 1.0;
        }
    }
    return s + std::log(t[0] * t[1]) + std::log(t[2] * t[3]);
}
HAP_IN PairSums pair_(const double* ya, const double* yb, const double* y0, const double* w, const double* q, int R, bool phased, bool strays) {
    PairSums S{};
    V4 e = V4{} + 1.0, o = e, u = e, x = e, k{}, m{}, kr{}, mr{};
    const V4 one = V4{} + 1.0;
    auto level = [](V4& t) {
        const double l = std::log(t[0]) + std::log(t[1]) + std::log(t[2]) + std::log(t[3]);
        t = V4{} + 1.0;
        return l;
    };
    for (int r = 0; r < R; r += 4) {
        const V4 a = HAP_OF(ya + r), b = HAP_OF(yb + r), g = (a + b) * 0.5, f = HAP_OF(w + r) * (HAP_MAX(a, b) * 2 / (a + b) - 1.0);
        e *= g;
        m += f;
        k += (V4)((L4)f & (a > b));
        if (phased) {
            const V4 p = HAP_OF(q + r);
            o *= p * a + (one - p) * b;
            u *= p * b + (one - p) * a;
        }
        if (strays) {
            const V4 c = HAP_OF(y0 + r), y = HAP_MAX(a, b), h = HAP_OF(w + r) * (HAP_MAX(c, y) * 2 / (c + y) - 1.0);
            const L4 n = c > y * (1 + 1e-9);  // a read that fits both alike is no stray, whatever is left of it by rounding
            mr += h;
            kr += (V4)((L4)h & n);
            x *= (V4)(((L4)(c / g) & n) | ((L4)one & ~n));
        }
        if (r % 32 == 28) {
            S.even += level(e);
            if (phased) {
                S.one += level(o);
                S.two += level(u);
            }
            if (strays) S.stray += level(x);
        }
    }
    S.even += level(e);
    if (phased) {
        S.one += level(o);
        S.two += level(u);
    }
    if (strays) S.stray += level(x);
    S.k = HAP_SUM(k);
    S.m = HAP_SUM(m);
    S.kr = HAP_SUM(kr);
    S.mr = HAP_SUM(mr);
    return S;
}
// ---- a hidden chain (Ancestry) of K states, a multiple of four, that is redrawn from the law pi with chance br per step. gap: steps from the bin
// before to each of M bins, 0 where a track begins; st: how it begins; lam: rate of each state, ll: its logarithm
struct Chain {
    int K, M;
    const int* gap;
    const double *br, *pi, *st, *lam, *ll;
};
HAP_IN void fade_(double* v, double top, int K) {
    for (int k = 0; k < K; k += 4) {  // v -> e^(v - top), v <= top
        V4 y = top - HAP_OF(v + k);
        y = y < 700.0 ? y : V4{} + 700.0;
        const V4 o = V4{} + 6755399441055744.0, t = y * 1.4426950408889634 + o, n = t - o,
                 r = (n * 0.693147180369123816490 - y) + n * 1.90821492927058770002e-10;
        V4 p = V4{} + 1.0 / 479001600;
        for (double f :
             {1.0 / 39916800, 1.0 / 3628800, 1.0 / 362880, 1.0 / 40320, 1.0 / 5040, 1.0 / 720, 1.0 / 120, 1.0 / 24, 1.0 / 6, 0.5, 1.0, 1.0})
            p = p * r + f;
        HAP_AT(v + k) = p * (V4)((1023 - ((L4)t - (L4)o)) << 52);
    }
}
HAP_IN void onward_(const Chain& c, double* v, int n) {
    while (n-- > 0) {
        V4 s{};
        for (int k = 0; k < c.K; k += 4) s += HAP_OF(v + k) * HAP_OF(c.br + k);
        const double j = HAP_SUM(s);
        for (int k = 0; k < c.K; k += 4) {
            const V4 x = HAP_OF(v + k);
            HAP_AT(v + k) = x - x * HAP_OF(c.br + k) + j * HAP_OF(c.pi + k);
        }
    }
}
HAP_IN void back_(const Chain& c, double* v, int n) {
    while (n-- > 0) {
        V4 s{};
        for (int k = 0; k < c.K; k += 4) s += HAP_OF(v + k) * HAP_OF(c.pi + k);
        const double j = HAP_SUM(s);
        for (int k = 0; k < c.K; k += 4) {
            const V4 x = HAP_OF(v + k);
            HAP_AT(v + k) = x + (j - x) * HAP_OF(c.br + k);
        }
    }
}
HAP_IN double unit_(double* v, int K) {
    V4 s{};
    for (int k = 0; k < K; k += 4) s += HAP_OF(v + k);
    const double z = HAP_SUM(s);
    for (int k = 0; k < K; k += 4) HAP_AT(v + k) = HAP_OF(v + k) / z;
    return z;
}
// Forward: n differences in a bin where rate times y is expected; E: chance of that in every state, relative to the best one; A: states, by what the
// bins up to each one show. Returns the log-likelihood
HAP_IN double forward_(const Chain& c, const double* n, const double* y, double* E, double* A) {
    const int K = c.K;
    double L = 0;
    for (int s = 0; s < c.M; ++s) {
        double *e = E + (size_t)s * K, *a = A + (size_t)s * K;
        if (n[s] > 0 || y[s] > 0) {
            V4 m = V4{} - 1e300;
            for (int k = 0; k < K; k += 4) {
                const V4 v = HAP_OF(c.ll + k) * n[s] - HAP_OF(c.lam + k) * y[s];
                HAP_AT(e + k) = v;
                m = HAP_MAX(m, v);
            }
            const double top = std::max(std::max(m[0], m[1]), std::max(m[2], m[3]));
            fade_(e, top, K);
            L += top;
        } else
            for (int k = 0; k < K; k += 4) HAP_AT(e + k) = V4{} + 1.0;
        std::copy_n(c.gap[s] ? a - K : c.st, K, a);
        onward_(c, a, c.gap[s]);
        for (int k = 0; k < K; k += 4) HAP_AT(a + k) = HAP_OF(a + k) * HAP_OF(e + k);
        L += std::log(unit_(a, K));
    }
    return L;
}
// Backward: B: the same by the bins from each one on. To learn: into, redraws into every state, and behind them the states in which tracks begin;
// tot[0], redraws, tot[1], sum of the rates
HAP_IN void backward_(const Chain& c, const double* E, const double* A, double* B, double* into, double* tot) {
    const int K = c.K;
    for (int s = c.M - 1; s >= 0; --s) {
        const double *e = E + (size_t)s * K, *a = A + (size_t)s * K, *p = a - K;
        double* b = B + (size_t)s * K;
        const int g = s + 1 < c.M ? c.gap[s + 1] : 0;
        if (g) {
            std::copy_n(b + K, K, b);
            back_(c, b, g);
        } else std::fill_n(b, K, 1.0);
        if (into) {
            V4 z{}, r{};
            for (int k = 0; k < K; k += 4) {
                const V4 v = HAP_OF(a + k) * HAP_OF(b + k);
                z += v;
                r += v * HAP_OF(c.lam + k);
            }
            const double Z = HAP_SUM(z);
            tot[1] += HAP_SUM(r) / Z;
            if (!c.gap[s])
                for (int k = 0; k < K; k += 4) HAP_AT(into + K + k) = HAP_OF(into + K + k) + HAP_OF(a + k) * HAP_OF(b + k) / Z;
        }
        for (int k = 0; k < K; k += 4) HAP_AT(b + k) = HAP_OF(b + k) * HAP_OF(e + k);
        unit_(b, K);
        if (!into || !c.gap[s]) continue;
        V4 j{}, q{}, r{};
        for (int k = 0; k < K; k += 4) {
            const V4 x = HAP_OF(p + k), u = x * HAP_OF(c.br + k), v = HAP_OF(b + k);
            j += u;
            q += (x - u) * v;
            r += HAP_OF(c.pi + k) * v;
        }
        const double J = HAP_SUM(j), R = HAP_SUM(r), f = 1 / (HAP_SUM(q) + J * R);
        for (int k = 0; k < K; k += 4)
            HAP_AT(into + k) = HAP_OF(into + k) + (HAP_OF(c.pi + k) * HAP_OF(b + k) * J + HAP_OF(p + k) * HAP_OF(c.br + k) * R) * (0.5 * f);
        tot[0] += J * R * f;
    }
}
// the rate at every bin (at: its number) as told by all bins but itself and its two neighbours
HAP_IN void others_(const Chain& c, const int* at, const double* A, const double* B, double* rate) {
    const int K = c.K;
    double f[64], b[64];
    for (int s = 0, p = -1, q = 0; s < c.M; ++s) {
        while (p + 1 < c.M && at[p + 1] <= at[s] - 2) ++p;
        while (q < c.M && at[q] < at[s] + 2) ++q;
        std::copy_n(p < 0 ? c.st : A + (size_t)p * K, K, f);
        if (p >= 0) onward_(c, f, at[s] - at[p]);
        if (q < c.M) {
            std::copy_n(B + (size_t)q * K, K, b);
            back_(c, b, at[q] - at[s]);
        } else std::fill_n(b, K, 1.0);
        V4 z{}, r{};
        for (int k = 0; k < K; k += 4) {
            const V4 v = HAP_OF(f + k) * HAP_OF(b + k);
            z += v;
            r += v * HAP_OF(c.lam + k);
        }
        rate[s] = HAP_SUM(r) / HAP_SUM(z);
    }
}
// ---- errors along a read
typedef float F8 __attribute__((vector_size(32)));
typedef float G8 __attribute__((vector_size(32), aligned(4), may_alias));
// Error levels z (40 to a factor of ten) after what was seen around each base: errors S where M were expected change the chance of one more by the
// factor b (S + k) / (M + k)
HAP_IN void relevel_(uint8_t* z, const float* S, const float* M, int n, float k, float b) {
    // v = 2^ex m, with m near one
    for (int i = 0; i < n; ++i) {
        const float v = b * (S[i] + k) / (M[i] + k);
        int32_t u = std::bit_cast<int32_t>(v) - 0x3f3504f3;
        const float ex = (float)(u >> 23), m = std::bit_cast<float>((u & 0x7fffff) + 0x3f3504f3), t = (m - 1) / (m + 1), t2 = t * t;
        float x = (float)z[i] - 12.0411998f * (ex + 2.88539008f * t * (1 + t2 * (0.333333333f + t2 * (0.2f + t2 * 0.142857143f)))) + 0.5f;
        x = x > 0 ? x : 0;
        x = x < 255 ? x : 255;
        z[i] = (uint8_t)(int32_t)x;
    }
}
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2")))
inline void active_levels(uint8_t* z, const float* S, const float* M, int n, float k, float b) {
    const auto K = _mm256_set1_ps(k), B = _mm256_set1_ps(b);
    const auto base = _mm256_set1_epi32(0x3f3504f3);
    const auto one = _mm256_set1_ps(1.f), zero = _mm256_setzero_ps();
    int i = 0;
    for (; i + 8 <= n; i += 8) {
        const auto e = _mm256_add_ps(_mm256_loadu_ps(S + i), K), r = _mm256_add_ps(_mm256_loadu_ps(M + i), K);
        const auto v = _mm256_div_ps(_mm256_mul_ps(B, e), r);
        const auto u = _mm256_sub_epi32(_mm256_castps_si256(v), base);
        const auto ex = _mm256_cvtepi32_ps(_mm256_srai_epi32(u, 23));
        const auto m = _mm256_castsi256_ps(_mm256_add_epi32(_mm256_and_si256(u, _mm256_set1_epi32(0x7fffff)), base));
        const auto t = _mm256_div_ps(_mm256_sub_ps(m, one), _mm256_add_ps(m, one)), t2 = _mm256_mul_ps(t, t);
        auto poly = _mm256_add_ps(_mm256_set1_ps(0.2f), _mm256_mul_ps(t2, _mm256_set1_ps(0.142857143f)));
        poly = _mm256_add_ps(_mm256_set1_ps(0.333333333f), _mm256_mul_ps(t2, poly));
        poly = _mm256_add_ps(one, _mm256_mul_ps(t2, poly));
        auto change = _mm256_add_ps(ex, _mm256_mul_ps(_mm256_mul_ps(_mm256_set1_ps(2.88539008f), t), poly));
        const auto raw = _mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(z + i)));
        auto x = _mm256_sub_ps(_mm256_cvtepi32_ps(raw), _mm256_mul_ps(_mm256_set1_ps(12.0411998f), change));
        x = _mm256_min_ps(_mm256_max_ps(_mm256_add_ps(x, _mm256_set1_ps(.5f)), zero), _mm256_set1_ps(255.f));
        const auto q = _mm256_cvttps_epi32(x);
        const auto v16 = _mm_packus_epi32(_mm256_castsi256_si128(q), _mm256_extracti128_si256(q, 1));
        _mm_storel_epi64(reinterpret_cast<__m128i*>(z + i), _mm_packus_epi16(v16, v16));
    }
    if (i < n) relevel_(z + i, S + i, M + i, n - i, k, b);
}
#endif
// For eight ranges at once, and nk shapes: errors e and expected errors l around every base but not at the base itself, weighted by decay^distance;
// adds sum(l f) to B and sum(e log f) to A, where f = (S + kap) / (M + kap)
HAP_IN void lens_(const float* l, const float* e, int n, const float* decay, const double* kap, int nk, float* work, double* A, double* B) {
    const F8 d = *(const G8*)decay;
    F8 s{}, m{}, b[16]{};
    for (int i = 0; i < n; ++i) {
        *(G8*)(work + 16 * (size_t)i) = s;
        *(G8*)(work + 16 * (size_t)i + 8) = m;
        s = (s + e[i]) * d;
        m = (m + l[i]) * d;
    }
    s = m = F8{};
    for (int i = n - 1; i >= 0; --i) {
        const F8 S = *(const G8*)(work + 16 * (size_t)i) + s, M = *(const G8*)(work + 16 * (size_t)i + 8) + m;
        if (l[i] > 0)
            for (int k = 0; k < nk; ++k) {
                const float z = (float)kap[k];
                b[k] += l[i] * (S + z) / (M + z);
            }
        if (e[i] > 0)
            for (int t = 0; t < 8; ++t)
                for (int k = 0; k < nk; ++k) A[t * nk + k] += e[i] * std::log((S[t] + kap[k]) / (M[t] + kap[k]));
        s = (s + e[i]) * d;
        m = (m + l[i]) * d;
    }
    for (int t = 0; t < 8; ++t)
        for (int k = 0; k < nk; ++k) B[t * nk + k] += b[k][t];
}

// The same loops for any machine and for those with registers of four numbers; the results are the same
struct Loops {
    double (*transit)(double*, double*, const double*, const double*, int, int, const Gain&, const Costs&);
    void (*step)(double*, const double*, double*, const double*, int, int, const Costs&);
    void (*chain)(const double*, double*, int, int, const Gain&);
    double (*exits)(const double*, const double*, const double*, const double*, int, int, const Costs&);
    double (*cross)(double*, const Repeat&, int, int, int, double*, bool);
    double (*meet)(const double*, const double*, const double*, const double*, const double*, int, int, int, const Seam&);
    void (*product)(const double*, const double*, size_t, const double*, int, int, double*, double*, double*);
    double (*blend)(const double*, const double*, int, const double*, double*);
    double (*urn)(const Heap*, int, int, int, int, double, int, size_t, Draw, const double*, int, double*, double*, double*);
    double (*bound)(const Heap*, int, int, int, int, double, int, Draw, const double*, int, double*);
    void (*shown)(double, double, double, double, bool, const double*, int, double*);
    double (*form)(const double*, const double*, const double*, int);
    double (*dot)(const double*, const double*, int);
    double (*triple)(const double*, const double*, const double*, int);
    void (*share)(const double*, const double*, size_t, const double*, const double*, const int*, int, int, double*);
    void (*relevel)(uint8_t*, const float*, const float*, int, float, float);
    void (*lens)(const float*, const float*, int, const float*, const double*, int, float*, double*, double*);
    double (*best)(const double*, const double*, const double*, int);
    PairSums (*pair)(const double*, const double*, const double*, const double*, const double*, int, bool, bool);
    double (*forward)(const Chain&, const double*, const double*, double*, double*);
    void (*backward)(const Chain&, const double*, const double*, double*, double*, double*);
    void (*others)(const Chain&, const int*, const double*, const double*, double*);
};
#define HAP_LOOPS(name, how)                                                                                                                     \
    struct name {                                                                                                                                \
        how static double transit(double* M, double* D, const double* e, const double* w, int lo, int hi, const Gain& g, const Costs& c) { \
            if (w) return transit_<true>(M, D, e, w, lo, hi, g, c); \
            return transit_<false>(M, D, e, w, lo, hi, g, c); \
        } \
        how static void step(double* M, const double* I, double* D, const double* e, int lo, int hi, const Costs& c) {                           \
            step_(M, I, D, e, lo, hi, c);                                                                                                        \
        }                                                                                                                                        \
        how static void chain(const double* M, double* I, int lo, int hi, const Gain& c) { chain_(M, I, lo, hi, c); }                            \
        how static double exits(const double* M, const double* I, const double* D, const double* w, int lo, int hi, const Costs& c) {            \
            return exits_(M, I, D, w, lo, hi, c);                                                                                                \
        }                                                                                                                                        \
        how static double cross(double* S, const Repeat& r, int lo, int hi, int n, double* to, bool ends) {                                      \
            return cross_(S, r, lo, hi, n, to, ends);                                                                                            \
        }                                                                                                                                        \
        how static double meet(const double* M, const double* I, const double* D, const double* m, const double* d, int n, int lo, int hi,       \
                               const Seam& c) {                                                                                                  \
            return meet_(M, I, D, m, d, n, lo, hi, c);                                                                                           \
        }                                                                                                                                        \
        how static void product(const double* a, const double* b, size_t step, const double* p, int n, int Q, double* m, double* u, double* s) { \
            product_(a, b, step, p, n, Q, m, u, s);                                                                                              \
        }                                                                                                                                        \
        how static double blend(const double* x, const double* y, int n, const double* c, double* m) { return blend_(x, y, n, c, m); }           \
        how static double urn(const Heap* H, int nh, int x, int y, int by, double tau, int Q, size_t step, Draw w, const double* c, int at, \
                              double* m, double* aux, double* amount) {                                                  \
            return urns_(H,nh,x,y,by,tau,Q,step,w,c,at,m,aux,amount);                                                    \
        }                                                                                                                \
        how static double bound(const Heap* H, int nh, int x, int y, int by, double tau, int Q, Draw w, const double* c, int at, double* m) {    \
            return bounds_(H, nh, x, y, by, tau, Q, w, c, at, m);                                                                                \
        }                                                                                                                                        \
        how static void shown(double a, double b, double low, double high, bool ends, const double* v, int Q, double* t) {                       \
            shown_(a, b, low, high, ends, v, Q, t);                                                                                              \
        }                                                                                                                                        \
        how static double form(const double* J, const double* a, const double* b, int Q) { return form_(J, a, b, Q); }                           \
        how static double dot(const double* x, const double* y, int n) { return dot_(x, y, n); }                                                 \
        how static double triple(const double* x, const double* y, const double* z, int n) { return triple_(x, y, z, n); }                       \
        how static void share(const double* a, const double* b, size_t step, const double* p, const double* w, const int* kind, int n, int Q,    \
                              double* C) {                                                                                                       \
            share_(a, b, step, p, w, kind, n, Q, C);                                                                                             \
        }                                                                                                                                        \
        how static void relevel(uint8_t* z, const float* S, const float* M, int n, float k, float b) { relevel_(z, S, M, n, k, b); }             \
        how static void lens(const float* l, const float* e, int n, const float* decay, const double* kap, int nk, float* work, double* A,       \
                             double* B) {                                                                                                        \
            lens_(l, e, n, decay, kap, nk, work, A, B);                                                                                          \
        }                                                                                                                                        \
        how static double best(const double* a, const double* b, const double* c, int R) { return best_(a, b, c, R); }                           \
        how static PairSums pair(const double* a, const double* b, const double* c, const double* w, const double* q, int R, bool phased,        \
                                 bool strays) {                                                                                                  \
            return pair_(a, b, c, w, q, R, phased, strays);                                                                                      \
        }                                                                                                                                        \
        how static double forward(const Chain& c, const double* n, const double* y, double* E, double* A) { return forward_(c, n, y, E, A); }    \
        how static void backward(const Chain& c, const double* E, const double* A, double* B, double* into, double* tot) {                       \
            backward_(c, E, A, B, into, tot);                                                                                                    \
        }                                                                                                                                        \
        how static void others(const Chain& c, const int* at, const double* A, const double* B, double* rate) { others_(c, at, A, B, rate); }    \
    }
HAP_LOOPS(Plain, );
#if defined(__x86_64__)
HAP_LOOPS(Wide, __attribute__((target("avx2"))));
#endif
template <class T>
constexpr Loops loops_of() {
    return {T::transit, T::step, T::chain,   T::exits, T::cross, T::meet, T::product, T::blend, T::urn, T::bound, T::shown, T::form,  T::dot, T::triple,
            T::share, T::relevel, T::lens,  T::best,  T::pair, T::forward, T::backward, T::others};
}
inline const Loops& loops() {
    static const Loops L = [] {
#if defined(__x86_64__)
        if (__builtin_cpu_supports("avx2")) { auto k = loops_of<Wide>(); k.relevel = active_levels; return k; }
#endif
        return loops_of<Plain>();
    }();
    return L;
}
}  // namespace hap
