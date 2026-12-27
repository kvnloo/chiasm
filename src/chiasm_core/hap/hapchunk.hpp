#pragma once
#include "haplay.hpp"
#include "happhase.hpp"
#include "hapfit.hpp"
#include "../aligned.hpp"
#include <bit>
#include <functional>
#include <atomic>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
namespace hap {

// Number of other places of the reference that a read fits as well as the one where it lies, from the tag XA (contig, position, CIGAR and number of
// differences of every other place), which aligners write if they are few
inline int other_places(bam1_t* b) {
    const uint8_t *xa = bam_aux_get(b, "XA"), *nm = bam_aux_get(b, "NM");
    if (!xa || *xa != 'Z' || !nm) return 0;
    int clip = 0, n = 0;
    for (uint32_t k = 0; k < b->core.n_cigar; ++k) {
        const uint32_t c = bam_get_cigar(b)[k];
        if (bam_cigar_op(c) == BAM_CSOFT_CLIP || bam_cigar_op(c) == BAM_CHARD_CLIP) clip += bam_cigar_oplen(c);
    }
    for (const char* p = bam_aux2Z(xa); *p;) {
        const char *f[3] = {}, *q = p;
        int k = 0;
        for (; *q && *q != ';'; ++q)
            if (*q == ',' && k < 3) f[k++] = q + 1;
        if (k == 3) {
            int c = 0, l = 0;
            for (const char* z = f[1]; z + 1 < f[2]; ++z) {
                if (std::isdigit((unsigned char)*z)) l = 10 * l + (*z - '0');
                else {
                    if (*z == 'S' || *z == 'H') c += l;
                    l = 0;
                }
            }
            n += std::atoi(f[2]) <= bam_aux2i(nm) && c <= clip;
        }
        p = *q ? q + 1 : q;
    }
    return std::min(n, 255);
}
// Reads that fit several places equally well are given to one of them by lot. If the sample has all these places, nobody can tell where such a read
// belongs. If it has only one of them, as where the reference shows a sequence twice by mistake, or once more on an alternative contig, they all
// belong to that one, whatever its address is. The depth tells: one place shared by m addresses leaves each of them the m-th part of the usual depth.
// Returns the stretches of such reads, each with the chance that the sample has but one of the places. depth: that of a typical place of this contig,
// in `copies` copies; spread: how much depths differ from stretch to stretch (relative)
struct Shared {
    int a, b;
    double one;
};
inline std::vector<Shared> shared_places(const ChunkData& C, double depth, double spread, int copies) {
    // bases of the reads that start in a bin: of such reads, of others, and of the former times their other places
    constexpr int B = 500;
    const int nb = (C.we - C.wb) / B + 1;
    struct Bin {
        double a = 0, u = 0, m = 0;
        bool twice() const { return a > u; }
    };
    std::vector<Bin> v;
    std::vector<Shared> out;
    if (!(depth > 0)) return out;
    for (auto& r : C.rd)
        if (r.places && r.pos >= C.wb && r.pos < C.we) {
            v.resize(nb);
            break;
        }
    if (v.empty()) return out;
    for (auto& r : C.rd)
        if (r.pos >= C.wb && r.pos < C.we) {
            Bin& x = v[(r.pos - C.wb) / B];
            const double n = r.end - r.pos;
            (r.places ? x.a : x.u) += n;
            x.m += n * r.places;
        }
    // such bins at most 10 kb apart; the first and the last are covered in part
    for (int i = 0, j; i < nb; i = j) {
        j = i + 1;
        if (!v[i].twice()) continue;
        int last = i;
        for (; j < nb && j - last <= 20; ++j)
            if (v[j].twice()) last = j;
        j = last + 1;
        const int a = last - i > 2 ? i + 1 : i, b = last - i > 2 ? last - 1 : last;
        double A = 0, U = 0, M = 0, bins = 0;
        for (int k = a; k <= b; ++k)
            if (v[k].twice()) {
                A += v[k].a;
                U += v[k].u;
                M += v[k].m;
                bins += 1;
            }
        if (!(bins > 0)) continue;
        // c: copies of the sequence in the sample, from those of one place to those of all m of them, which is so in four of five cases. Where reads
        // have one place only, the depth is the usual one
        const double full = bins * B * depth, u = std::min(1.0, U / full), var = spread * spread + 150 / (A + U);
        const int most = std::max(copies + 1, (int)std::lround(copies * (1 + M / A)));
        double one = 0, all = 0;
        for (int c = copies; c <= most; ++c) {
            const double z = std::log((A + U) / full / (u + (1 - u) * c / most)),
                         l = (c == most ? 0.8 : 0.2 / (most - copies)) *
                             (0.9 * std::exp(-0.5 * z * z / var) / std::sqrt(6.2832 * var) + 0.05 * std::exp(-std::fabs(z)));
            all += l;
            if (c == copies) one = l;
        }
        out.push_back({C.wb + i * B, C.wb + (last + 1) * B, one / all});
    }
    return out;
}

inline void order_molecules(std::vector<Rd>& reads, int count) {
    auto key = [](const Rd& r) {
        return std::tuple(r.pos, r.end, r.rev, r.nh, r.mapq, r.places, r.paired,
                          r.fam, r.qb, r.qe, r.lclip, r.rclip, r.s.size(), r.m.size());
    };
    auto less = [&](const Rd& a, const Rd& b) {
        if (key(a) != key(b)) return key(a) < key(b);
        for (size_t i = 0; i < a.s.size(); ++i) {
            const int x = a.s[i] + 5 * a.q[i], y = b.s[i] + 5 * b.q[i];
            if (x != y) return x < y;
        }
        auto block = [](const Blk& x) { return std::tie(x.r, x.q, x.len); };
        for (size_t i = 0; i < a.m.size(); ++i)
            if (block(a.m[i]) != block(b.m[i])) return block(a.m[i]) < block(b.m[i]);
        return false;
    };
    std::sort(reads.begin(), reads.end(), less);
    std::vector<int> rank(reads.size()), next(reads.size()), first(count, -1), label(count, -1);
    for (size_t i = 1; i < reads.size(); ++i)
        rank[i] = less(reads[i - 1], reads[i]) ? int(i) : rank[i - 1];
    for (size_t i = reads.size(); i--;) {
        auto& head = first[reads[i].frag];
        next[i] = head;
        head = int(i);
    }
    auto by_molecule = [&](const Rd& a, const Rd& b) {
        int i = first[a.frag], j = first[b.frag];
        while (i >= 0 && j >= 0) {
            if (rank[i] != rank[j]) return rank[i] < rank[j];
            i = next[i];
            j = next[j];
        }
        return (i < 0) != (j < 0) ? i < 0 : a.frag < b.frag;
    };
    int n = 0;
    for (size_t i = 0, j; i < reads.size(); i = j) {
        for (j = i + 1; j < reads.size() && rank[i] == rank[j]; ++j) {}
        if (j > i + 1) std::sort(reads.begin() + i, reads.begin() + j, by_molecule);
        for (size_t p = i; p < j; ++p) {
            auto& f = reads[p].frag;
            if (label[f] < 0) label[f] = n++;
            f = label[f];
        }
    }
}

inline bool load_chunk(Files& F, int tid, int beg, int end, int pad, ChunkData& C, Frame frame) {
    C.tid = tid;
    C.chrom = F.hdr->target_name[tid];
    const int cl = C.len = F.length(tid);
    if (beg >= cl) return false;
    C.beg = beg;
    C.end = std::min(end, cl);
    C.wb = std::max(0, beg - pad);
    C.we = std::min(cl, end + pad);
    C.rd.clear();
    C.store.clear();
    static const std::array<std::array<uint8_t, 2>, 256> TWO = [] {
        std::array<std::array<uint8_t, 2>, 256> t;
        for (int i = 0; i < 256; ++i) t[i] = {NT16_4[i >> 4], NT16_4[i & 15]};
        return t;
    }();
    std::vector<Blk> m;
    chiasm::ReadRange it(F.idx, tid, C.wb, C.we, frame);
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> read(bam_init1(), &bam_destroy1);
    if (!read) throw std::bad_alloc();
    auto* b = read.get();
    std::unordered_map<std::string, int> fr;
    int nf = 0;
    while (it.next(F.fp, b) >= 0) {
        int fl = b->core.flag;
        if (fl & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) continue;
        if (b->core.l_qseq <= 0) continue;
        Rd r;
        r.pos = b->core.pos;
        r.mapq = b->core.qual;
        r.rev = bam_is_rev(b) ? 1 : 0;
        r.first = (fl & BAM_FREAD2) ? 0 : 1;
        r.paired = fl & BAM_FPAIRED;
        r.mpos = (r.paired && !(fl & BAM_FMUNMAP) && b->core.mtid == tid) ? b->core.mpos : -1;
        r.tlen = b->core.isize;
        const int nq = b->core.l_qseq;
        const uint8_t *sq = bam_get_seq(b), *bq = bam_get_qual(b);
        const uint32_t* cg = bam_get_cigar(b);
        int nc = b->core.n_cigar;
        int rp = r.pos, qp = 0;
        m.clear();
        for (int k = 0; k < nc; ++k) {
            int op = bam_cigar_op(cg[k]), l = bam_cigar_oplen(cg[k]);
            if (op == BAM_CHARD_CLIP || op == BAM_CPAD) continue;
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                if (!m.empty() && m.back().r + m.back().len == rp && m.back().q + m.back().len == qp) m.back().len += l;
                else m.push_back({rp, qp, l});
                rp += l;
                qp += l;
            } else if (op == BAM_CDEL || op == BAM_CREF_SKIP) rp += l;
            else if (op == BAM_CINS) qp += l;
            else if (op == BAM_CSOFT_CLIP) {
                if (rp == r.pos && m.empty()) r.lclip = l;
                else r.rclip = l;
                qp += l;
            }
        }
        if (m.empty()) continue;
        r.m = C.store.take<Blk>(m.size());
        std::copy(m.begin(), m.end(), r.m.begin());
        r.s = C.store.take<uint8_t>(nq);
        r.q = C.store.take<uint8_t>(nq);
        for (int i = 0; i < nq / 2; ++i) std::memcpy(&r.s[2 * i], &TWO[sq[i]], 2);
        if (nq & 1) r.s[nq - 1] = TWO[sq[nq / 2]][0];
        for (int i = 0; i < nq; ++i) r.q[i] = bq[i] == 255 ? 25 : std::min<uint8_t>(93, bq[i]);
        r.end = rp;
        r.qb = 0;
        r.qe = nq;
        if (r.paired && r.mpos >= 0 && r.tlen != 0 && std::abs(r.tlen) < 5 * nq + 1000) {  // drop read-through adapter bases
            if (!r.rev && r.tlen > 0) {
                int e = r.pos + r.tlen;
                if (e < r.end + r.rclip && e <= r.end) {
                    int rp2;
                    int q = q_le(r, e - 1, rp2);
                    if (q >= 0) r.qe = q + 1;
                    r.rclip = 0;
                }
            } else if (r.rev && r.tlen < 0) {
                int s = r.end + r.tlen;
                if (s > r.pos - r.lclip && s >= r.pos) {
                    int rp2;
                    int q = q_ge(r, s, rp2);
                    if (q >= 0) r.qb = q;
                    r.lclip = 0;
                }
            }
        }
        r.w = 1.0 - std::pow(10.0, -0.1 * r.mapq);
        if (!r.mapq) r.places = (uint8_t)other_places(b);
        // fingerprint of the read's bases and qualities, the same number on either strand of the genome
        uint64_t h1 = 1469598103934665603ULL, h2 = h1;
        for (int i = 0; i < nq; ++i) {
            h1 = (h1 ^ (r.s[i] + 5 * r.q[i])) * 1099511628211ULL;
            const int k = nq - 1 - i;
            h2 = (h2 ^ ((r.s[k] > 3 ? 4 : 3 - r.s[k]) + 5 * r.q[k])) * 1099511628211ULL;
        }
        r.nh = mix64(mix64(h1) + mix64(h2));
        // copies of one molecule share its ends. Of a single read only the start is an end of the molecule: where it stops depends on the insertions
        // and deletions that it carries
        r.fam = (r.paired && r.tlen != 0 && r.mpos >= 0)
                    ? mix64(((uint64_t)std::min(r.pos, r.mpos) << 24) ^ (uint64_t)std::abs(r.tlen))
                    : mix64(((uint64_t)(r.rev ? r.end + r.rclip : r.pos - r.lclip + (1 << 20)) << 1) ^ (uint64_t)r.rev);
        if (r.paired) {
            auto x = fr.emplace(bam_get_qname(b), nf);
            if (x.second) ++nf;
            r.frag = x.first->second;
        } else r.frag = nf++;
        C.rd.push_back(std::move(r));
    }
    if (C.rd.empty()) return false;
    order_molecules(C.rd, nf);
    const int W = C.we - C.wb;
    C.on.clear();
    C.cov.clear();
    for (auto& r : C.rd) {
        if (const int a = std::max(0, r.pos - C.wb), b = std::min(W, r.end - C.wb); b > a) {
            if (!C.cov.empty() && a <= C.cov.back()[1]) C.cov.back()[1] = std::max(C.cov.back()[1], b);
            else C.cov.push_back({a, b});
        }
        const int a = std::max(0, r.pos - 1000 - C.wb), b = std::min(W, r.end + 1000 - C.wb);
        if (b <= a) continue;
        if (!C.on.empty() && a <= C.on.back()[1]) C.on.back()[1] = std::max(C.on.back()[1], b);
        else C.on.push_back({a, b});
    }
    static const std::array<uint8_t, 256> CODE = [] {
        std::array<uint8_t, 256> t;
        for (int i = 0; i < 256; ++i) t[i] = (uint8_t)b2i((char)i);
        return t;
    }();
    C.ref.assign(W, 'N');
    C.rb.assign(W, 4);
    for (auto& w : C.on) {
        const int a = std::max(0, w[0] - 1000), b = std::min(W, w[1] + 1000);
        int l = 0;
        const int x = frame.start(C.wb + a, C.wb + b);
        char* s = faidx_fetch_seq(F.fai, C.chrom.c_str(), x, x + (b - a) - 1, &l);
        if (!s || l != b - a) {
            std::free(s);
            throw std::runtime_error("Incomplete reference: " + C.chrom);
        }
        for (int k = 0; k < l; ++k) {
            const uint8_t c = frame.flip ? Frame::comp(CODE[(uint8_t)s[l - 1 - k]]) : CODE[(uint8_t)s[k]];
            C.rb[a + k] = c;
            C.ref[a + k] = "ACGTN"[c];
        }
        free(s);
    }
    // overlapping mates: keep one observation per molecule, from the mate that is less likely to be wrong, in the base or in its place. A base that
    // both show has the sum of their qualities, and with it an error rate of its own
    {
        std::vector<int> f1(nf, -1);
        static const std::array<double, 256> ER = [] {
            std::array<double, 256> t;
            for (int i = 0; i < 256; ++i) t[i] = std::pow(10.0, -0.1 * i);
            return t;
        }();
        for (int i = 0; i < (int)C.rd.size(); ++i) {
            Rd& r = C.rd[i];
            if (!r.paired) continue;
            int& o = f1[r.frag];
            if (o < 0) {
                o = i;
                continue;
            }
            Rd& a = C.rd[o];
            if (a.end <= r.pos) continue;
            a.mate = i;
            r.mate = o;
            for (Rd* x : {&a, &r})
                if (x->fl.empty()) {
                    x->fl = C.store.take<uint8_t>(x->s.size());
                    std::fill(x->fl.begin(), x->fl.end(), 0);
                }
            for (auto& bl : r.m)
                for (auto& al : a.m)
                    for (int p = std::max(bl.r, al.r), end = std::min(bl.r + bl.len, al.r + al.len); p < end; ++p) {
                        const int qa = al.q + (p - al.r), qr = bl.q + (p - bl.r);
                        uint8_t &x = a.q[qa], &y = r.q[qr];
                        if (qa < a.qb || qa >= a.qe || qr < r.qb || qr >= r.qe) continue;
                        const double ea = ER[x] + ER[a.mapq], er = ER[y] + ER[r.mapq];
                        if (a.s[qa] == r.s[qr]) {
                            bool ka = ea != er ? ea < er : (a.adist(qa) != r.adist(qr) ? a.adist(qa) > r.adist(qr) : a.nh >= r.nh);
                            if (std::min(x, y) >= 3 && a.rev != r.rev) {
                                a.fl[qa] |= 2;
                                r.fl[qr] |= 2;
                                (ka ? x : y) = (uint8_t)std::min(93, x + y);
                            }
                            (ka ? r.fl[qr] : a.fl[qa]) |= 1;
                        } else {
                            const int d = (int)std::lround(10 * std::log10(er / ea));
                            x = d >= 20 ? std::min<int>(x, d) : 0;
                            y = d <= -20 ? std::min<int>(y, -d) : 0;
                            if (!x) a.s[qa] = 4;
                            if (!y) r.s[qr] = 4;
                        }
                    }
        }
    }
    C.tr = find_tracts(C.rb.data(), W, C.on);
    C.tr_of.assign(W, -1);
    for (int i = 0; i < (int)C.tr.size(); ++i)
        for (int p = C.tr[i].s; p < C.tr[i].e; ++p) {
            int& o = C.tr_of[p];
            if (o < 0 || C.tr[i].e - C.tr[i].s > C.tr[o].e - C.tr[o].s) o = i;
        }
    C.nfrag = nf;
    C.laid = 0;
    C.index();
    return true;
}

struct Pile {
    float A[4] = {0, 0, 0, 0}, H[4] = {0, 0, 0, 0};
    float R = 0, HR = 0;
    uint16_t c[4] = {0, 0, 0, 0};
    uint16_t n = 0;
};
inline void base_ll(double w, double e, double& lr_ref_het, double& lr_ref_hom, double& la_het, double& la_hom) {
    double rr = w * (1 - e) + (1 - w) * 0.9, ra = w * e / 3 + (1 - w) * 0.3;  // P(ref base|ref), P(alt base|ref)
    double hr = 0.5 * rr + 0.5 * (w * e / 3 + (1 - w) * 0.9), ha = 0.5 * ra + 0.5 * (w * (1 - e) + (1 - w) * 0.3);
    double mr = w * e / 3 + (1 - w) * 0.9, ma = w * (1 - e) + (1 - w) * 0.3;
    lr_ref_het = std::log(hr / rr);
    lr_ref_hom = std::log(mr / rr);
    la_het = std::log(ha / ra);
    la_hom = std::log(ma / ra);
}
struct Item {
    int a, b;
    int kind;
    int idx;
    double llr;
};  // kind 0 SNP 1 indel 2 clip

struct Mers;
struct Engine {
    // how ancestry age varies in this genome; marks calls with the log-odds that they belong to a foreign copy
    const Ancestry* age = nullptr;
    std::function<void(std::vector<Call>&)> judge;
    Ancestry::Track now;
    bool aged = false, wide = false;  // ages along the current chunk, once known; wide: also report calls outside the core
    // recurrent mismatches and aligned length per fragment, smoothed raw depth; places of candidates, and the bases around every place
    const Model& md;
    const GPrior& gp;
    Phaser ph;
    bool phasing = true;
    std::vector<float> kf, lf;
    std::vector<int> cova;
    std::vector<char> rec;
    std::vector<int16_t> fw, rv;
    Fitter fitter;
    std::vector<Call> calls;
    Store zstore;
    Mers* mers = nullptr;
    Engine(const Model& m, const GPrior& g) : md(m), gp(g), fitter(m) {}
    static double stay(const Model& md, int cls, int c) {
        double x = 0;
        for (int b = 0; b < NQB; ++b) x += md.shown[cls][c][b][c];
        return x / NQB;
    }

    // log prior of a heterozygous substitution to base a at offset-free position p
    // log of the local rate of one-copy and of both-copy differences at [a, b) relative to the genome's average
    std::array<double, 2> around(int a, int b) const {
        if (!aged) return {0, 0};
        const auto r = Ancestry::at(now, a, b);
        return {std::log(r[0]), std::log(r[1])};
    }
    // log-odds against an even split that na new differences on copy A and nb on copy B fall this way, if the copies have drawn s before (Polya's
    // urn)
    static double urn(const std::array<double, 2>& s, int na, int nb) {
        double l = 0;
        for (int i = 0; i < na; ++i) l += std::log(2 * (s[0] + i) / (s[0] + s[1] + i));
        for (int i = 0; i < nb; ++i) l += std::log(2 * (s[1] + i) / (s[0] + s[1] + na + i));
        return l;
    }
    void open_track(const ChunkData& C, Ancestry::Track& t, int a, int b, int ploidy) const {
        Ancestry::open(t, a, b);
        bool any = false;
        for (auto& w : C.on) {
            for (int i = std::max(0, (w[0] + C.wb - t.beg) / Ancestry::BIN); i <= (w[1] + C.wb - t.beg) / Ancestry::BIN && i < (int)t.on.size(); ++i)
                t.on[i] = 1;
        }
        for (auto& w : C.cov) {
            for (int p = std::max(w[0], a - C.wb); p < std::min(w[1], b - C.wb); ++p)
                if (const Pile& P = pl[p]; P.n && C.rb[p] < 4) {
                    const auto v = age->chance(P.n, (P.H[0] + P.H[1] + P.H[2] + P.H[3] - P.HR) / P.n);
                    any |= v[0] > 0 || v[1] > 0;
                    if (ploidy == 2) Ancestry::add(t.x[0], t, p + C.wb, v[0] / Ancestry::BIN);
                    Ancestry::add(t.x[1], t, p + C.wb, v[1] / Ancestry::BIN);
                }
        }
        if (!any) t = Ancestry::Track();
    }  // where no difference would be noticed, the average rate holds
    static void tally(Ancestry::Track& t, const Call& c, double w) {
        if (c.ref.size() == 1 && c.alt[0].size() == 1) Ancestry::add(t.n[c.g0 == c.g1 ? 1 : 0], t, c.pos, w * (1 - std::pow(10.0, -0.1 * c.qual)));
    }
    // first look at a chunk: its substitutions under the average prior, and from them the age of the ancestry along it
    void look(const ChunkData& C, const std::vector<Item>& it, int ploidy) {
        open_track(C, now, C.wb, C.we, ploidy);
        std::vector<Call> keep;
        keep.swap(calls);
        wide = true;
        for (auto& x : it)
            if (x.kind == 0) snp_site(C, C.covering(x.a, x.a + 1), x.a, ploidy);
        wide = false;
        judge(calls);
        for (auto& c : calls) tally(now, c, 1 - sigm(c.origin));
        calls.swap(keep);
        age->infer(now);
        aged = true;
    }
    double snp_lp(const ChunkData& C, int p, int a) const {
        const int i = p - C.wb, W = (int)C.rb.size(), k = Model::mut_class(i > 0 ? C.rb[i - 1] : 4, C.rb[i], i + 1 < W ? C.rb[i + 1] : 4, a);
        return std::log(md.pi_snp / 3 / (1 + md.r_hom) * (k < 0 ? 1.0 : md.mut[k]));
    }
    // Insertions and deletions outside repeats, up to their rate: law of the variants, or of the machine's errors. Each kind makes up half of them;
    // the lengths of variants fall with the power 1.6, those of errors as gaps do in the reads. Which bases are inserted tells nothing: whatever put
    // them there, the first read that shows them had to show some
    // 2.286: sum of the powers
    double gap_law(const Ev& e, bool err) const { return gap_law(e.rl ? e.rl : (int)e.alt.size(), err); }
    double gap_law(int L, bool err) const {
        return std::log(0.5) + (err ? std::log1p(-md.ge) + (L - 1) * std::log(md.ge) : -1.6 * std::log((double)L) - std::log(2.286));
    }
    double ev_lp(const ChunkData& C, const Ev& e) const {
        const double ls = std::log(md.pi_snp / 3 / (1 + md.r_hom));
        if (e.snp()) return snp_lp(C, e.pos, b2i(e.alt[0]));
        if (e.rl > 0 && !e.alt.empty()) return ls + std::log(0.05) * (std::max<int>(e.rl, e.alt.size()) - 1 > 3 ? 1.5 : 1);
        int L = e.rl > 0 ? e.rl : (int)e.alt.size();
        double best = std::log(md.pi_indel / (1 + md.r_hom)) + gap_law(e, false);
        int t = C.tract_of(e);
        if (t >= 0) {
            const Tract& T = C.tr[t];
            int cp = std::min(KC - 1, (T.e - T.s) / T.u), d = L / T.u;
            const int k = e.rl ? -d : d, pc = pair_class(T.u, C.rb[T.s]);
            best = std::max(best, unit_lp(pc, cp, k));
        }
        return best;
    }
    // log-odds of one change of a repeat of c copies by k copies on one copy of the genome
    double unit_lp(int pc, int c, int k) const {
        return std::abs(k) <= TG && c + k >= 0 ? std::log(gp.one(pc, c) * gp.step[pc][c][TG + k] + 1e-12) : NEG;
    }
    // log-odds that one change, on one copy of the genome, has turned the sequence x into y: a substitution, or bases that are lost or gained, as units
    // of a repeat or otherwise
    double step_lp(const std::vector<uint8_t>& x, const std::vector<uint8_t>& y) const {
        const int n = (int)x.size(), m = (int)y.size(), l = std::min(n, m);
        int i = 0, j = 0;
        while (i < l && x[i] == y[i]) ++i;
        while (j < l - i && x[n - 1 - j] == y[m - 1 - j]) ++j;
        const int lost = n - i - j, won = m - i - j, len = lost + won;
        if (lost == 1 && won == 1) {
            const int k = Model::mut_class(i > 0 ? x[i - 1] : 4, x[i], i + 1 < n ? x[i + 1] : 4, y[i]);
            return std::log(md.pi_snp / 3 / (1 + md.r_hom) * (k < 0 ? 1.0 : md.mut[k]));
        }
        if ((lost && won) || !len) return NEG;
        Tract R{0, 0, 0};
        for (auto& T : find_tracts(x.data(), n, {{std::max(0, i - 1), std::min(n, i + 1)}})) {
            if (len % T.u || i < T.s || i + lost > T.e || T.e - T.s < R.e - R.s || (T.e - T.s == R.e - R.s && T.u >= R.u)) continue;
            bool pure = true;
            for (int k = 0; k < won && pure; ++k) pure = y[i + k] == x[T.s + (i - T.s + k) % T.u];
            if (pure) R = T;
        }
        const double any = std::log(md.pi_indel / (1 + md.r_hom)) + gap_law(len, false);
        return R.u ? std::max(any, unit_lp(pair_class(R.u, x[R.s]), std::min(KC - 1, (R.e - R.s) / R.u), (won - lost) / R.u)) : any;
    }
    // A place of a window: changes that touch each other or the same repeat. at: what every haplotype has there, 0 for the reference; of n such
    // alleles, pair: log-odds that the two copies have these two, by: that one change after the other has turned the first into the second
    struct Locus {
        int n = 1;
        std::vector<int> at;
        std::vector<double> pair, by;
    };
    // An allele can have come about in several ways: by the changes that it is written with; from the reference with one repeat changed, by one more
    // change; from other alleles of the place, by one more change each. And two copies that both have changed, but not alike, may have shared what one of them
    // has before one more change made the other. The likeliest way stands for all. `all`: the changes, in order; alp: log-odds of each on one copy; ev:
    // which of them every haplotype has; once, both: what is to be added for a change on one copy, or on both
    std::vector<Locus> loci(const ChunkData& C, int As, int Ae, const std::vector<Ev>& all, const std::vector<double>& alp, const std::vector<std::vector<int>>& ev,
                            double once, double both) const {
        std::vector<Locus> out;
        const int nh = (int)ev.size();
        auto span = [&](const Ev& e) {
            const int a = e.pos, b = e.rl > 0 && !e.alt.empty() ? e.pos + e.rl : std::max(e.pos + e.rl, right_ext(C.ref, C.wb, e));
            std::array<int, 2> x{a, b};
            C.tracts_at(a - C.wb, b - C.wb, [&](int i) { x = {std::min(x[0], C.tr[i].s + C.wb), std::max(x[1], C.tr[i].e + C.wb)}; });
            return x;
        };
        std::vector<int> next(nh, 0);  // the first change of every haplotype that is not yet dealt with
        for (int i = 0, j; i < (int)all.size(); i = j) {
            auto [from, to] = span(all[i]);
            for (j = i + 1; j < (int)all.size(); ++j) {
                const auto x = span(all[j]);
                if (x[0] > to) break;
                from = std::min(from, x[0]);
                to = std::max(to, x[1]);
            }
            Locus l;
            l.at.assign(nh, 0);
            std::map<std::vector<int>, int> known{{{}, 0}};
            std::vector<std::vector<int>> has{{}};
            for (int h = 0; h < nh; ++h) {
                std::vector<int> v;
                for (int& k = next[h]; k < (int)ev[h].size() && ev[h][k] < j; ++k) v.push_back(ev[h][k]);
                const auto [it, fresh] = known.insert({v, (int)has.size()});
                if (fresh) has.push_back(v);
                l.at[h] = it->second;
            }
            const int n = l.n = (int)has.size(), lo = std::max(As, from - 8), hi = std::min(Ae, to + 8);
            // the sequences, with a few bases on either side
            std::vector<std::vector<uint8_t>> seq(n);
            for (int x = 0; x < n; ++x) {
                int p = lo;
                for (int k : has[x]) {
                    const Ev& e = all[k];
                    for (; p < e.pos; ++p) seq[x].push_back(C.rb[p - C.wb]);
                    for (char c : e.alt) seq[x].push_back(b2i(c));
                    p += e.rl;
                }
                for (; p < hi; ++p) seq[x].push_back(C.rb[p - C.wb]);
            }
            l.pair.assign(n * n, 0.0);
            l.by.assign(n * n, 0.0);
            for (int x = 1; x < n; ++x)
                for (int y = 1; y < n; ++y)
                    if (x != y) l.by[x * n + y] = step_lp(seq[x], seq[y]);
            // log-odds of every allele, and in how many changes
            std::vector<std::pair<double, int>> own(n, {0.0, 0});
            for (int x = 1; x < n; ++x) {
                for (int k : has[x]) own[x].first += alp[k];
                own[x].second = (int)has[x].size();
                if (has[x].size() == 1 && (all[has[x][0]].snp() || !all[has[x][0]].rl || all[has[x][0]].alt.empty())) continue;
                C.tracts_at(from - C.wb, to - C.wb, [&](int i) {
                    const Tract& T = C.tr[i];
                    const int s = T.s + C.wb - lo, c = std::min(KC - 1, (T.e - T.s) / T.u);
                    if (s < 0 || T.e + C.wb > hi) return;
                    for (int k = -std::min(TG, (T.e - T.s) / T.u); k <= TG; ++k) {
                        if (!k) continue;
                        auto z = seq[0];
                        if (k < 0) z.erase(z.begin() + s, z.begin() + s - k * T.u);
                        else
                            for (int q = 0; q < k; ++q) z.insert(z.begin() + s, C.rb.begin() + T.s, C.rb.begin() + T.s + T.u);
                        own[x] = std::max(own[x], {unit_lp(pair_class(T.u, C.rb[T.s]), c, k) + step_lp(z, seq[x]), 2});
                    }
                });
            }
            for (bool better = true; better;) {
                better = false;
                for (int x = 1; x < n; ++x)
                    for (int y = 1; y < n; ++y)
                        if (const double v = own[y].first + std::min(0.0, l.by[y * n + x]); x != y && v > own[x].first) {
                            own[x] = {v, own[y].second + 1};
                            better = true;
                        }
            }
            auto apart = [&](int x) { return own[x].first + own[x].second * once; };
            auto shared = [&](int x) { return own[x].first + own[x].second * both; };
            for (int x = 1; x < n; ++x) {
                l.pair[x] = l.pair[x * n] = apart(x);
                l.pair[x * n + x] = shared(x);
                l.by[x] = own[x].first;
                for (int y = 1; y < x; ++y) {
                    double some = 0, xy = 0, yx = 0;
                    for (int k : has[x]) {
                        const bool c = std::binary_search(has[y].begin(), has[y].end(), k);
                        some += alp[k] + (c ? both : once);
                        if (!c) yx += alp[k];
                    }
                    for (int k : has[y])
                        if (!std::binary_search(has[x].begin(), has[x].end(), k)) {
                            some += alp[k] + once;
                            xy += alp[k];
                        }
                    l.pair[x * n + y] = l.pair[y * n + x] =
                        std::max({some, apart(x) + apart(y), shared(x) + l.by[x * n + y] + once, shared(y) + l.by[y * n + x] + once});
                    l.by[x * n + y] = std::max(l.by[x * n + y], xy);
                    l.by[y * n + x] = std::max(l.by[y * n + x], yx);
                }
            }
            out.push_back(std::move(l));
        }
        return out;
    }
    bool build_hap(const ChunkData& C, int As, int Ae, const std::vector<Ev>& ev, Hap& h) const {
        h.ev = ev;
        h.b.clear();
        h.r2h.assign(Ae - As + 1, 0);
        int p = As;
        for (auto& e : ev) {
            if (e.pos < p || e.pos + e.rl > Ae) return false;
            for (; p < e.pos; ++p) {
                h.r2h[p - As] = (int)h.b.size();
                h.b.push_back(C.rb[p - C.wb]);
            }
            for (int k = 0; k < e.rl; ++k) h.r2h[p + k - As] = (int)h.b.size();
            for (char c : e.alt) h.b.push_back(b2i(c));
            p += e.rl;
        }
        for (; p < Ae; ++p) {
            h.r2h[p - As] = (int)h.b.size();
            h.b.push_back(C.rb[p - C.wb]);
        }
        h.r2h[Ae - As] = (int)h.b.size();
        h.lp = 0;
        for (auto& e : ev) h.lp += ev_lp(C, e);
        return true;
    }

    // Pricing depends on the final sequence, not on its discovery or rank.
    void price_hap(Hap& h) const {
        h.tr = find_tracts(h.b.data(), (int)h.b.size(), {{0, (int)h.b.size()}});
        {
            std::vector<Tract> k;
            for (auto& T : h.tr) {
                int c = std::min(KC - 1, (T.e - T.s) / T.u);
                const int code = unit_code(h.b.data(), T);
                if (1 - std::min(stay(md, slip_class(T.u, code), c), stay(md, slip_class(T.u, code, true), c)) > 3 * md.go_base * (T.e - T.s))
                    k.push_back(T);
            }
            h.tr.swap(k);
        }
        price(md, h.b, h.tr, h.g);
    }

    double set_lp(const ChunkData& C, const std::vector<Ev>& v) const {
        double x = 0;
        for (auto& e : v) x += ev_lp(C, e);
        return x;
    }
    // tie-breaking key of an event set that is the same number on either strand of the genome
    uint64_t sym_key(const ChunkData& C, const std::vector<Ev>& v) const {
        uint64_t t = 0;
        auto hs = [](const std::string& x) {
            uint64_t h = 1469598103934665603ULL;
            for (char c : x) {
                h ^= (uint8_t)c;
                h *= 1099511628211ULL;
            }
            return mix64(h);
        };
        // an insertion can start at any phase of its ambiguous interval
        auto rot = [](const std::string& x) {
            std::string b = x;
            for (size_t i = 1; i < x.size() && x.size() <= 400; ++i) {
                std::string y = x.substr(i) + x.substr(0, i);
                if (y < b) b = y;
            }
            return b;
        };
        for (size_t i = 0; i < v.size(); ++i) {
            const Ev& e = v[i];
            bool sub = e.rl > 0 && !e.alt.empty();
            int hi = sub ? e.pos + e.rl : std::max(e.pos + e.rl, right_ext(C.ref, C.wb, e));
            if (!sub && i + 1 < v.size()) hi = std::max(e.pos + e.rl, std::min(hi, v[i + 1].pos));
            int a = std::max(0, e.pos - C.wb - 40), b = std::min((int)C.ref.size(), hi - C.wb + 40);
            std::string x = C.ref.substr(a, b - a), l = "|" + std::to_string(e.rl) + "|";
            t += sub ? std::min(hs(x + l + e.alt), hs(revc(x) + l + revc(e.alt)))
                     : std::min(hs(x + l + rot(e.alt)), hs(revc(x) + l + rot(revc(e.alt))));
        }
        return t;
    }
    std::vector<Ev> canon(const ChunkData& C, int As, int Ae, const std::string& seq) const {
        std::vector<Ev> f, b;
        align_events(C.ref, C.wb, As, Ae, seq, f, b);
        if (f == b) return f;
        double x = set_lp(C, f), y = set_lp(C, b);
        if (std::fabs(x - y) > 1e-9) return y > x ? b : f;
        return sym_key(C, b) < sym_key(C, f) ? b : f;
    }
    // calls are made this far outside the core of a chunk as well, for neighbours to be judged alike from both sides of its border; only those in the
    // core are kept
    static constexpr int BEYOND = 200;
    bool here(const ChunkData& C, int pos) const { return wide || (pos >= C.beg - BEYOND && pos < C.end + BEYOND); }
    void emit(const ChunkData& C, int pos, const std::string& r, const std::vector<std::string>& alts, int g0, int g1, double q, double gq, int dp,
              const Feat& ft, std::vector<int> pl, int successor = INT32_MAX) {
        if (!here(C, pos)) return;
        Call c;
        c.tid = C.tid;
        c.pos = pos;
        c.successor = successor;
        c.ref = r;
        c.alt = alts;
        c.g0 = g0;
        c.g1 = g1;
        c.qual = q;
        c.gq = gq;
        c.dp = dp;
        c.ft = ft;
        c.ploidy = ploidy_now;
        c.pl = std::move(pl);
        // two different alternatives: list them in an order that does not depend on the strand of the reference (shorter first, then by content)
        if (alts.size() == 2 && g0 + g1 == 3) {
            auto key = [&](const std::string& a) {
                if (a.size() == r.size()) return std::min(a, revc(a));
                std::string b = a.substr(std::min<size_t>(1, a.size())), m = b;
                for (int z = 0; z < 2; ++z) {
                    std::string y = z ? revc(b) : b;
                    for (size_t i = 0; i < y.size() && y.size() <= 400; ++i) m = std::min(m, y.substr(i) + y.substr(0, i));
                }
                return m;
            };
            if (alts[1].size() < alts[0].size() || (alts[1].size() == alts[0].size() && key(alts[1]) < key(alts[0]))) {
                std::swap(c.alt[0], c.alt[1]);
                c.ft.swap_alts();
                if (c.pl.size() == 6) {
                    std::swap(c.pl[1], c.pl[3]);
                    std::swap(c.pl[2], c.pl[5]);
                }
            }
            c.g0 = 1;
            c.g1 = 2;
        }
        calls.push_back(std::move(c));
    }

    // log-ratio of P(a wrong base of this quality | a place where the read is wrong) to P(the same | an ordinary place): wrong bases have quality q
    // with probability P(q) e(q) / mean e. w: probability that the read belongs here
    double hot(const Rd& r, int q, double w) const {
        return std::log((w * md.eq[r.q[q]] / md.e_mean + (1 - w) * 0.3) / (w * r.err(q) / 3 + (1 - w) * 0.3));
    }
    // The families of reads as they show two alleles; like(i): likelihood of read i on either copy, and its weight
    template <class L>
    static std::vector<Family> split(const std::vector<std::vector<int>>& fams, L like) {
        std::vector<Family> v;
        for (auto& f : fams) {
            Family x;
            for (int i : f) {
                const std::array<double, 3> l = like(i);
                x.add(l[0], l[1], l[2]);
            }
            v.push_back(x);
        }
        return v;
    }
    // What families add to the likelihood of two alleles if reads are known by other sites, where their draws are paid, to come from the first copy
    // with chance first(i)
    template <class L, class P>
    static double paid(const std::vector<std::vector<int>>& fams, L like, P first, double apart) {
        double t = 0;
        for (auto& f : fams) {
            Family now, was;
            for (int i : f) {
                const std::array<double, 3> l = like(i);
                const double q = first(i);
                now.add(q * l[0], (1 - q) * l[1], l[2]);
                was.add(q, 1 - q, l[2]);
            }
            t += kin(now, 0.5, apart) - kin(was, 0.5, apart);
        }
        return t;
    }
    // closed-form genotype at an isolated substitution site
    // per-site log evidence relative to "all reads show the reference": heterozygous, homozygous, the confined artefacts, and what the learned shapes
    // need: counts and summed log-ratios of alternative and reference reads
    // law, err: of a gap, how likely it is among variants, and among errors; fam: families of reads with the same ends; few: less than four reads are
    // there, too few to tell errors from variants
    struct SiteL {
        double het, hom, art[4], ka, sa, kr, sr, n;
        Hot hot;
        int call = -1;
        double w = 1;
        int mc = -1;
        std::vector<float> cell{};
        std::array<float, NSTR> row{};
        double law = 0, err = 0;
        std::vector<Family> fam{};
        bool few = false;
    };
    static bool few_at(const ChunkData& C, const std::vector<int>& cover) {
        int n = 0;
        for (int i : cover) n += C.rd[i].w >= 0.99;
        return n < 4;
    }
    std::vector<SiteL>* sites = nullptr;
    // Where both mates of a molecule show the same, the one that shows it farther from its ends counts: whichever of them is kept, the evidence is
    // the same.
    // What a read says about artefacts where a change can be written over [a, b); d: log-odds that the read shows it; longer: does the change alter
    // the length of the sequence? gone: bases that it takes away. A clip at a change of length is part of the change: the read goes on behind it
    ObsR witness(const Rd& R, int a, int b, double d, bool longer, int gone) const {
        auto near = [&](int p) { return longer && std::abs(p - std::clamp(p, a, b)) <= 25; };
        const bool cl = near(R.pos), cr = near(R.end);
        int r1, r2;
        const int q1 = q_le(R, a - 1, r1), q2 = q_ge(R, b, r2), first = R.m.front().q, last = R.m.back().q + R.m.back().len;
        ObsR z;
        z.d = d;
        z.rev = q1 >= 0 && q2 >= 0 && R.strand(q1) == 2 && R.strand(q2) == 2 ? 2 : R.rev;
        const int l = cl ? R.lclip : 0, r = cr ? R.rclip : 0;
        z.dend = R.edist((q1 < 0 ? 0 : q1 + 1 - first) + l, (q2 < 0 ? 0 : last - q2) + r, last - first + l + r, d > 0 ? 0 : gone);
        z.fam = R.fam;
        z.w = std::min<double>(R.w, 1 - md.eps_map);
        z.clip = (R.lclip > 5 && !cl) || (R.rclip > 5 && !cr);
        return z;
    }
    typedef std::array<double, 2> Two;
    // Chance that a read of either strand shows this change where the sample has the sequence b of n bases: `gone` bases lost at p, or `in` gained before
    // it, in their leftmost placement; places: at how many places they can be
    std::array<double, 2> slips(const uint8_t* b, int n, int p, int gone, const std::string& in, int places) const {
        const int L = gone ? gone : (int)in.size();
        const double gx = 1 - md.ge, g = md.go_base * gx * std::pow(md.ge, L - 1) * (places + (gone ? L : 0)) * (gone ? 1 : std::exp2(-2.0 * L));
        std::array<double, 2> r{g, g};
        if (!md.words.known() || p < 1 || p + gone + 1 >= n) return r;
        auto run = [&](int q) {
            std::array<int, 2> x{q, q + 1};
            while (x[0] > 0 && b[x[0] - 1] == b[q]) --x[0];
            while (x[1] < n && b[x[1]] == b[q]) ++x[1];
            return x;
        };
        // a unit less or more of the run at q; longer runs follow the law of repeats
        auto unit = [&](int q, bool more, int z) {
            const auto [s, e] = run(q);
            const int m = e - s;
            if (b[q] > 3) return -1.0;
            if (m > Words::RUN) {
                const auto& K = md.shown[slip_class(1, b[q], z)][std::min(m, KC - 1)][NQB / 2];
                return K[std::min(m, KC - 1) + (more ? 1 : -1)];
            }
            const int w = Words::at(b, n, s, e, 1, z);
            return w < 0 ? -1.0 : (double)md.words.rate[more][w];
        };
        for (int z = 0; z < 2; ++z) {
            double x = -1;
            if (gone) {
                const auto [s, e] = run(p);
                if (p + gone <= e) x = unit(p, false, z) * std::pow(md.ge, gone - 1);
                else if (gone == 2 && p + 3 < n && b[p] == b[p + 2] && b[p + 1] == b[p + 3]) {
                    int f = p + 4;
                    while (f < n && b[f] == b[f - 2]) ++f;
                    if (const int w = f - p < 6 ? Words::at(b, n, p, f, 2, z) : -1; w >= 0) x = md.words.rate[0][w];
                }
                if (x < 0) {
                    // the bases at either end tell how readily a loss begins and ends there
                    auto root = [&](int q) {
                        const auto [s, e] = run(q);
                        const double y = e - s > Words::RUN ? -1 : unit(q, false, z);
                        return y < 0 ? md.go_base : std::min(0.5, y / ((e - s) * gx));
                    };
                    x = std::sqrt(root(p) * root(p + gone - 1)) * gx * std::pow(md.ge, gone - 1) * places;
                }
            } else if (L == 1) {
                const int c = b2i(in[0]);
                if (b[p] == c) x = unit(p, true, z);
                else if (b[p - 1] == c) x = unit(p - 1, true, z);
            }
            if (x >= 0) r[z] = x;
        }
        return r;
    }
    // the same for a change of the reference, and for the way back from it
    std::array<std::array<double, 2>, 2> machine(const ChunkData& C, const Ev& e) const {
        const int L = e.rl ? e.rl : (int)e.alt.size(), p = e.pos - C.wb, W = (int)C.rb.size(), places = right_ext(C.ref, C.wb, e) - e.pos - e.rl + 1,
                  a = std::max(0, p - 12), z = std::min(W, p + e.rl + places + 12);
        std::array<std::array<double, 2>, 2> r;
        r[0] = slips(C.rb.data(), W, p, e.rl, e.alt, places);
        static thread_local std::vector<uint8_t> v;
        v.assign(C.rb.begin() + a, C.rb.begin() + p);
        for (char c : e.alt) v.push_back(b2i(c));
        v.insert(v.end(), C.rb.begin() + p + e.rl, C.rb.begin() + z);
        r[1] = e.rl ? slips(v.data(), (int)v.size(), p - a, 0, C.ref.substr(p, L), places) : slips(v.data(), (int)v.size(), p - a, L, "", places);
        return r;
    }
    // log-odds of a hidden substitution against the change of length e that k reads of either strand show, as far as these reads tell
    double hides(const ChunkData& C, const Ev& e, const Hidden& h, const Two& k) const {
        const int a = std::max(C.wb, std::min({e.pos, h.sub.pos, h.slip.pos}) - 45),
                  z = std::min(C.wb + (int)C.ref.size(), std::max({right_ext(C.ref, C.wb, e), h.sub.pos, h.slip.pos + h.slip.rl}) + 45);
        std::string t = C.ref.substr(a - C.wb, z - a);
        t[h.sub.pos - a] = h.sub.alt[0];
        Ev d = h.slip;
        left_norm(t, a, d, a);
        const int places = right_ext(t, a, d) - d.pos - d.rl + 1;
        std::vector<uint8_t> v;
        for (char c : t) v.push_back(b2i(c));
        const auto p = slips(v.data(), (int)v.size(), d.pos - a, d.rl, d.alt, places);
        // the repeat as those reads show it
        v.clear();
        for (char c : t.substr(0, d.pos - a) + d.alt + t.substr(d.pos - a + d.rl)) v.push_back(b2i(c));
        const int n = (int)v.size(), at = d.pos - a;
        double l = ev_lp(C, h.sub) - ev_lp(C, e);
        for (int r = 0; r < 2; ++r) {
            double keep = 1;
            if (at >= 0 && at < n && (d.rl ? d.rl : (int)d.alt.size()) == 1 && v[at] < 4 && v[at] == b2i(d.rl ? t[at] : d.alt[0])) {
                const int c = v[at];
                int s = at, f = at + 1;
                while (s > 0 && v[s - 1] == c) --s;
                while (f < n && v[f] == c) ++f;
                const int m = std::min(f - s, KC - 1);
                if (m > Words::RUN) keep = md.shown[slip_class(1, c, r)][m][NQB / 2][m];
                else if (const int w = md.words.known() ? Words::at(v.data(), n, s, f, 1, r) : -1; w >= 0) keep = 1 - md.words.rate[0][w] - md.words.rate[1][w];
            }
            l += k[r] * std::log(std::clamp(p[r], 1e-12, 1.0) / std::clamp(keep, 0.05, 1.0));
        }
        return l;
    }
    // insertions and deletions in the alignments, each under its leftmost placement, with the reads that show it
    typedef std::map<Ev, std::vector<int>> Changes;
    static void changes_of(const ChunkData& C, int i, Changes& evs) {
        const Rd& r = C.rd[i];
        for (size_t k = 0; k + 1 < r.m.size(); ++k) {
            const Blk& b = r.m[k];
            const Blk& d = r.m[k + 1];
            int dl = d.r - (b.r + b.len), il = d.q - (b.q + b.len);
            int rp = b.r + b.len;
            if (rp <= (C.wb ? C.wb + 2 : 0) || rp + dl >= (C.we < C.len ? C.we - 2 : C.len)) continue;
            if (dl > 1000) continue;
            if (dl > 0) {
                Ev e{rp, dl, ""};
                left_norm(C.ref, C.wb, e, C.wb + 1);
                evs[e].push_back(i);
            }
            if (il > 0) {
                Ev e{rp, 0, ""};
                for (int x = 0; x < il; ++x) e.alt.push_back(i2b(r.s[b.q + b.len + x]));
                if (e.alt.find('N') == std::string::npos) {
                    left_norm(C.ref, C.wb, e, C.wb + 1);
                    evs[e].push_back(i);
                }
            }
        }
    }
    // insertions and deletions outside repeats as sites to learn from, judged by the alignments as they stand
    void gap_sites(const ChunkData& C, std::vector<SiteL>& out) const {
        Changes evs;
        for (int i = 0; i < (int)C.rd.size(); ++i)
            if (C.rd[i].w > 0) changes_of(C, i, evs);
        for (auto& kv : evs) {
            const Ev& e = kv.first;
            if (e.pos < C.beg || e.pos >= C.end || C.tract_of(e) >= 0) continue;
            const int L = e.rl ? e.rl : (int)e.alt.size(), a = e.pos - 4, b = right_ext(C.ref, C.wb, e) + 4;
            // chance that the machine makes this change, or the opposite one
            std::array<double, 2> pm, pb;
            if (md.words.known()) {
                const auto x = machine(C, e);
                for (int z = 0; z < 2; ++z) {
                    pm[z] = std::clamp(x[0][z], 1e-12, 0.8);
                    pb[z] = std::clamp(x[1][z], 1e-12, 0.8);
                }
            } else {
                const double g = md.go_base * (1 - md.ge) * std::pow(md.ge, L - 1) * (b - a - 7), c = std::exp2(-2.0 * L);
                pm.fill(std::clamp(e.rl ? g : g * c, 1e-12, 0.45));
                pb.fill(std::clamp(e.rl ? g * c : g, 1e-12, 0.45));
            }
            SiteL s{};
            std::vector<ObsR> o;
            // d: what a read says about the change. Those that show it come first: every other read counts against it, and most changes can be
            // dropped after a few
            auto says = [&](const Rd& r, bool alt) {
                const double w = std::min<double>(r.w, 1 - md.eps_map);
                const double m = pm[r.rev], k = pb[r.rev];
                return alt ? std::log((w * (1 - k) + (1 - w) * 0.3) / (w * m + (1 - w) * 0.3))
                           : std::log((w * k + (1 - w) * 0.9) / (w * (1 - m) + (1 - w) * 0.9));
            };
            double het = 0, hom = 0;
            for (int i : kv.second) {
                const double d = says(C.rd[i], true);
                het += std::log(0.5 * std::exp(d) + 0.5);
                hom += d;
            }
            struct Seen {
                int i;
                bool alt;
                double d;
            };
            std::vector<Seen> seen;
            const auto cover = C.covering(a, b);
            s.few = few_at(C, cover);
            for (int i : cover) {
                const Rd& r = C.rd[i];
                int rp;
                if (r.w <= 0 || r.from() > a || r.to() < b) continue;
                const int q1 = q_le(r, e.pos - 1, rp), q2 = q_ge(r, b - 4, rp);
                if (q1 < 0 || q2 < 0 || r.shadow(q1) || r.shadow(q2)) continue;
                const bool alt = std::binary_search(kv.second.begin(), kv.second.end(), i);
                // another change here
                if (!alt) {
                    const auto k = std::partition_point(r.m.begin(), r.m.end(), [&](const Blk& m) { return m.r + m.len < a; });
                    if (k != r.m.end() && k + 1 != r.m.end() && k[1].r <= b) continue;
                }
                const double d = says(r, alt);
                seen.push_back({i, alt, d});
                if (!alt) {
                    het += std::log(0.5 * std::exp(d) + 0.5);
                    hom += d;
                    if (std::max(het, hom) < 2) break;
                }
            }
            if (std::max(het, hom) < 2) continue;
            for (auto& x : seen) {
                const Rd& r = C.rd[x.i];
                const double w = std::min<double>(r.w, 1 - md.eps_map), d = x.d;
                const bool alt = x.alt;
                s.het += std::log(0.5 * std::exp(d) + 0.5);
                s.hom += d;
                if (alt) {
                    s.ka += w;
                    s.sa += d;
                } else {
                    s.kr += w;
                    s.sr -= d;
                }
                ObsR z = witness(r, e.pos, b - 4, d, true, e.rl);
                z.h = d;
                if (r.mate >= 0 && C.rd[r.mate].from() <= a && C.rd[r.mate].to() >= b &&
                    alt == std::binary_search(kv.second.begin(), kv.second.end(), r.mate))
                    z.dend = std::max(z.dend, witness(C.rd[r.mate], e.pos, b - 4, d, true, e.rl).dend);
                o.push_back(z);
            }
            if (!(s.ka > 0) || std::max(s.het, s.hom) < 2) continue;
            s.fam = split(families((int)o.size(), [&](int i) { return o[i].fam; }),
                          [&](int i) { return std::array<double, 3>{std::exp(o[i].d), 1, o[i].w}; });
            s.n = s.ka + s.kr;
            const auto cf = confined(o, (int)md.span, md.b_stray, md.b_ghot, md.apart, md.lend, md.gside, nullptr, &s.row);
            for (int k = 0; k < 4; ++k) s.art[k] = cf[k];
            for (auto& x : o) s.hot.add(x);
            s.law = gap_law(e, false);
            s.err = gap_law(e, true);
            out.push_back(std::move(s));
        }
    }
    // chance that such a site is heterozygous, by the learned rates
    double het_gap(const SiteL& x) const {
        const double v = std::log(md.pi_indel / (1 + md.r_hom)) + x.law, het = v + x.het + md.even_gap.spread(x.ka, x.n, x.fam, md.apart);
        double all = lse(0, lse(het, v + std::log(md.r_hom) + x.hom));
        for (int c = 0; c < NART; ++c)
            all = lse(all, std::log(md.pi_gap[c]) +
                               (c < 4 ? x.art[c] + x.law
                                      : (c == 4 ? x.sa + drawn(x.ka, x.n, x.fam, md.apart, 1, md.b_stray) : x.hot.lr(md.b_ghot)) + x.err));
        return std::exp(het - all);
    }
    // returns 1 variant, 0 no variant, -1 errors of one strand. late: how much likelier the bases are if the change arose after the zygote
    int snp_site(const ChunkData& C, const std::vector<int>& cover, int p, int ploidy, bool do_emit = true, int* altb = nullptr,
                 int* hetb = nullptr, double* late = nullptr) {
        int rb = C.rb[p - C.wb];
        if (rb > 3) return 0;
        std::vector<std::pair<int, ObsR>> ob;
        std::vector<int> who;
        std::vector<std::array<double, 4>> P;  // P[r][base] = P(read base | true base)
        const int blk = ph.block_at(p, p + 1);
        std::vector<double> pr_;
        bool phd = false;
        if (hetb) *hetb = -1;
        // the error rates of the bases hold where the sample has the base of the reference; where it has base b, the error x is likelier or rarer by
        // the ratio of the two contexts
        int ctx[2] = {0, 0};
        {
            const int j = p - C.wb;
            bool ok = !md.cx5.empty() && j >= 2 && j + 2 < (int)C.rb.size();
            for (int k = -2; k <= 2 && ok; ++k) {
                const int b = k ? C.rb[j + k] : 0, d = k ? C.rb[j - k] : 3;
                ok = b < 4 && d < 4;
                ctx[0] = ctx[0] * 4 + b;
                ctx[1] = ctx[1] * 4 + 3 - d;
            }
            if (!ok) ctx[0] = -1;
        }
        auto turned = [&](bool rev, int b, int x) {
            if (ctx[0] < 0 || b == rb) return 1.0;
            const float* f = &md.cx5[(size_t)ctx[rev] * 4 + (rev ? 3 - x : x)];
            return (double)f[64 * (rev ? 3 - b : b)] / f[64 * (rev ? 3 - rb : rb)];
        };
        for (int i : cover) {
            const Rd& r = C.rd[i];
            int rp;
            int q = q_ge(r, p, rp);
            if (q < 0 || rp != p) continue;
            if (q < r.qb || q >= r.qe) continue;
            if (r.q[q] < 3 || r.s[q] > 3 || r.shadow(q)) continue;
            double e = r.err(q), w = std::min<double>(r.w, 1 - md.eps_map);
            int x = r.s[q];
            std::array<double, 4> a;
            for (int b = 0; b < 4; ++b) {
                const double eb = std::min(0.75, e * turned(r.rev, b, x));
                a[b] = w * (b == x ? 1 - eb : eb / 3) + (1 - w) * (x == rb ? 0.9 : 0.3);
            }
            P.push_back(a);
            who.push_back(i);
            pr_.push_back(ph.p(r.frag, blk, p, p + 1));
            if (std::fabs(pr_.back() - 0.5) > 1e-6) phd = true;
            ObsR o;
            o.d = 0;
            o.rev = r.strand(q);
            o.dend = r.adist(q);
            if (o.rev == 2) {
                const Rd& t = C.rd[r.mate];
                const int k = q_ge(t, p, rp);
                if (k >= 0 && rp == p) o.dend = std::max(o.dend, t.adist(k));
            }
            o.fam = r.fam;
            o.w = w;
            o.clip = r.lclip + r.rclip > 5;
            o.h = hot(r, q, w);
            ob.push_back({x, o});
        }
        // log-odds that the older branch is A, or B
        const int n = (int)P.size();
        if (n < 1) return 0;
        const auto nb = around(p, p + 1);
        const double q1 = phd ? urn(ph.share(p, p + 1, blk, md.turn), 1, 0) : 0, q2 = phd ? std::log(2 - std::exp(q1)) : 0;
        const double lost = phd ? md.misphased(turns(C, who, p, p + 1)) : 1;
        double ls[4];
        for (int b = 0; b < 4; ++b) ls[b] = b == rb ? 0 : snp_lp(C, p, b);
        const double lrh = std::log(md.r_hom), l0 = std::log1p(-md.phi_hom), l1 = std::log(md.phi_hom);
        double lp[4][4], hr[4], hk[4], ht[4], best = NEG, l00 = 0;
        int b1 = rb, b2 = rb;
        double cn[4] = {0, 0, 0, 0}, nw = 0;
        for (int i = 0; i < n; ++i) {
            cn[ob[i].first] += ob[i].second.w;
            nw += ob[i].second.w;
        }
        double hs_[4] = {NEG, NEG, NEG, NEG}, odd[4] = {NEG, NEG, NEG, NEG}, few = NEG;
        // likelihood of the bases of all reads, given the two copies
        const auto fams = families(n, [&](int i) { return ob[i].second.fam; });
        auto pair = [&](int a, int b) {
            double s = 0;
            for (auto& x : P) s += std::log(0.5 * x[a] + 0.5 * x[b]);
            if (a == b) return s;
            if (sites && (a == rb || b == rb)) hs_[a == rb ? b : a] = s;
            auto like = [&](int i) { return std::array<double, 3>{P[i][a], P[i][b], ob[i].second.w}; };
            s += md.even.spread(cn[a], cn[a] + cn[b], split(fams, like), md.apart);
            if (!phd) return s;
            double t = 0, t2 = 0;
            for (int i = 0; i < n; ++i) {
                t += std::log(pr_[i] * P[i][a] + (1 - pr_[i]) * P[i][b]);
                t2 += std::log(pr_[i] * P[i][b] + (1 - pr_[i]) * P[i][a]);
            }
            if (!fams.empty()) {
                t += paid(fams, like, [&](int i) { return pr_[i]; }, md.apart);
                t2 += paid(fams, like, [&](int i) { return 1 - pr_[i]; }, md.apart);
            }
            const bool x = b == rb, y = a == rb;
            const double all = phase_mix(lse(t + (x ? q1 : y ? q2 : 0), t2 + (x ? q2 : y ? q1 : 0)) - std::log(2.0), s, lost);
            const int c = x ? a : b;
            if ((!x && !y) || !fams.empty() || cn[c] <= 0) return all;
            // A change that arose after the zygote stands on one copy, but only in a share of the molecules (Jeffreys' law). The genotype is that of
            // most cells: if fewer than half of them have the change, it is that of the reference
            double most = NEG;
            few = NEG;
            for (const double f : jeffreys())
                for (int z = 0; z < 2; ++z) {
                    double v = 0, m = 1;
                    for (int i = 0; i < n; ++i) {
                        m *= P[i][rb] + (z ? pr_[i] : 1 - pr_[i]) * f * (P[i][c] - P[i][rb]);
                        if (i % 32 == 31 || i + 1 == n) v += std::log(m), m = 1;
                    }
                    (f > 0.5 ? most : few) = lse(f > 0.5 ? most : few, v);
                }
            const double u = std::log(2.0 * NJF);
            odd[c] = lse(most, few) - u - all;
            few += std::log(md.late) - u;
            return lse(all + std::log1p(-md.late), most + std::log(md.late) - u);
        };
        double part = NEG;  // some cells have a change, but not most
        for (int a = 0; a < 4; ++a)
            for (int b = a; b < 4; ++b) {
                if (ploidy == 1 && a != b) {
                    lp[a][b] = NEG;
                    continue;
                }
                few = NEG;
                double s = pair(a, b);
                if (few > NEG) part = lse(part, few + ls[a == rb ? b : a] + nb[0]);
                if (a == b && a != rb) {
                    double k = 0, t = 0;
                    for (int i = 0; i < n; ++i)
                        if (ob[i].first == rb) {
                            k += ob[i].second.w;
                            t += std::log(P[i][rb] / P[i][a]);
                        }
                    hr[a] = s;
                    hk[a] = k;
                    ht[a] = t;
                    s = lse(s + l0, s + stray(t, k, nw, md.b_hom) + l1);
                }
                lp[a][b] = s + ((a == rb && b == rb) ? 0
                                                     : (a == b ? ls[a] + lrh + nb[1]
                                                               : ((a == rb || b == rb) ? ls[a == rb ? b : a] + nb[0]
                                                                                       : ls[a] + ls[b] + 2 * std::log1p(md.r_hom) + 1.0 + nb[0] +
                                                                                             lse(nb[0], nb[1]) - std::log(2.0))));
                if (a == rb && b == rb) l00 = s;
                if (lp[a][b] > best) {
                    best = lp[a][b];
                    b1 = a;
                    b2 = b;
                }
            }
        if (late) *late = b1 != b2 && (b1 == rb || b2 == rb) ? odd[b1 == rb ? b2 : b1] : NEG;
        // the strongest non-reference base, for the artefact competitors
        int c1 = b1, c2 = b2;
        if (c1 == rb && c2 == rb) {
            double m = NEG;
            for (int a = 0; a < 4; ++a)
                if (a != rb) {
                    double v = std::max(lp[std::min(a, rb)][std::max(a, rb)], lp[a][a]);
                    if (v > m) {
                        m = v;
                        c1 = a;
                    }
                }
        }
        // damage that makes two different bases makes each of them half of the time
        std::vector<ObsR> o;
        for (int i = 0; i < n; ++i) {
            int x = ob[i].first;
            ObsR y = ob[i].second;
            bool alt = (x != rb && (x == c1 || x == c2));
            y.d = x != rb && !alt ? 0
                                  : std::log((c1 != rb && c2 != rb ? 0.5 * (P[i][c1] + P[i][c2])
                                                                   : P[i][alt        ? x
                                                                          : c1 == rb ? c2
                                                                                     : c1]) /
                                             P[i][rb]);
            o.push_back(y);
        }
        std::vector<float> cell;
        std::array<float, NSTR> row;
        row.fill(std::numeric_limits<float>::lowest());
        auto cf = confined(o, (int)md.span, md.b_stray, md.b_hot, md.apart, md.lend, md.side, sites ? &cell : nullptr, &row);
        double art = l00 + md.art(cf), sp = l00 + lse(cf[0] + std::log(md.pi_art[0] / 3), cf[5] + std::log(md.pi_art[5] / 3));
        if (sites) {
            int z = c1 == rb ? c2 : c1;
            double sa = 0;
            Hot H;
            for (auto& x : o) {
                H.add(x);
                if (x.d > 0) sa += x.d;
            }
            sites->push_back({hs_[z] - l00, hr[z] - l00, {cf[0], cf[1], cf[2], cf[3]}, cn[z], sa, hk[z], ht[z], cn[z] + cn[rb], H});
            const int i = p - C.wb;
            sites->back().cell = std::move(cell);
            sites->back().row = row;
            sites->back().fam = split(fams, [&](int j) { return std::array<double, 3>{P[j][z], P[j][rb], ob[j].second.w}; });
            sites->back().mc = Model::mut_class(i > 0 ? C.rb[i - 1] : 4, rb, i + 1 < (int)C.rb.size() ? C.rb[i + 1] : 4, z);
        }
        if (b1 == rb && b2 == rb) {
            if (altb) *altb = c1;
            return (sp > std::max(l00, part) && sp > art - 0.7) ? -1 : 0;
        }
        double pnr = NEG;
        for (int a = 0; a < 4; ++a)
            for (int b = a; b < 4; ++b)
                if (!(a == rb && b == rb)) pnr = lse(pnr, lp[a][b]);
        double pr0 = lse(lse(lp[rb][rb], art), part), all = lse(pr0, pnr), post_v = std::exp(pnr - all), post_g = std::exp(best - all);
        if (post_v < 0.5) {
            if (altb) *altb = b1 == rb ? b2 : b1;
            return (art > std::max(pnr, part) && sp > art - 0.7) ? -1 : 0;
        }
        if (hetb && (b1 == rb) != (b2 == rb)) *hetb = b1 == rb ? b2 : b1;
        if (!do_emit) return 1;
        double q = std::min(990.0, -10 / LN10 * (pr0 - all)), gq = std::min(99.0, -10 / LN10 * std::log(std::max(1e-10, 1 - post_g)));
        const bool two = b1 != rb && b2 != rb && b1 != b2;
        const int al = b1 == rb ? b2 : b1;
        std::vector<int> wa, wb, wr;
        for (int i = 0; i < n; ++i) {
            const int x = ob[i].first;
            if (x == rb) wr.push_back(who[i]);
            else if (x == al) wa.push_back(who[i]);
            else if (two && x == b2) wb.push_back(who[i]);
        }
        auto L = [&](int a, int b) { return a == rb && b == rb ? pr0 : lp[std::min(a, b)][std::max(a, b)]; };
        const std::string R(1, i2b(rb)), X(1, i2b(al)), Y(1, i2b(b2));
        const Feat ft = feats(C, wa, wb, wr, p, 1);
        if (two) emit(C, p, R, {X, Y}, 1, 2, q, gq, n, ft, phred({L(rb, rb), L(rb, al), L(al, al), L(rb, b2), L(al, b2), L(b2, b2)}));
        else
            emit(C, p, R, {X}, b1 == b2 ? 1 : 0, 1, q, gq, n, ft,
                 ploidy == 1 ? phred({L(rb, rb), L(al, al)}) : phred({L(rb, rb), L(rb, al), L(al, al)}));
        return 1;
    }
    // read evidence of a call: reads with the first and the second alternative and with the reference; self: how many of the differences of an
    // alternative read belong to the call itself
    Feat feats(const ChunkData& C, const std::vector<int>& a1, const std::vector<int>& a2, const std::vector<int>& ref_, int p, double self) const {
        Feat f;
        double a = 0, al = 0, b = 0, bl = 0;
        f.na = (int)a1.size();
        f.na2 = (int)a2.size();
        f.nr = (int)ref_.size();
        const int na = f.na + f.na2;
        int sd[2][3] = {{0, 0, 0}, {0, 0, 0}};
        for (int k = 0; k < 2; ++k)
            for (int i : k ? a2 : a1) {
                const Rd& r = C.rd[i];
                a += std::max(0.0, kf[r.frag] - self);
                al += lf[r.frag];
                f.mqa += r.mapq;
                f.cla += (r.lclip + r.rclip > 5);
                (k ? f.wa2 : f.wa) += r.w;
                int rp;
                const int q = q_ge(r, p, rp), st = q < 0 ? r.rev : r.strand(q);
                ++sd[k][st];
            }
        // where both mates show a base, each strand gets half
        for (int k = 0; k < 2; ++k) {
            const int both = sd[k][2], half = both / 2, odd = both & 1, first = sd[k][0] <= sd[k][1];
            (k ? f.s0_alt2 : f.s0_alt) = sd[k][0] + half + odd * first;
            (k ? f.s1_alt2 : f.s1_alt) = sd[k][1] + half + odd * !first;
        }
        for (int i : ref_) {
            const Rd& r = C.rd[i];
            b += kf[r.frag];
            bl += lf[r.frag];
            f.wr += r.w;
            f.mqr += r.mapq;
        }
        if (na) {
            f.mqa /= na;
            f.cla /= na;
            f.ka = 1000 * a / std::max(1.0, al);
        }
        if (f.nr) {
            f.mqr /= f.nr;
            f.kr = 1000 * b / std::max(1.0, bl);
        }
        const float t = std::max(1e-3f, f.wa + f.wa2 + f.wr);
        f.vaf1 = f.wa / t;
        f.vaf2 = f.wa2 / t;
        f.vaf = f.vaf1 + f.vaf2;
        f.ld = std::log2(std::max(0.5, (double)cova[std::clamp(p - C.wb, 0, (int)cova.size() - 1)]) / md.depth);
        return f;
    }
    // The phase of a neighbourhood is wrong now and then (lost: chance of that here); the unphased likelihood then still holds
    static double phase_mix(double phased, double unphased, double lost) { return lse(phased + std::log1p(-lost), unphased + std::log(lost)); }
    double turns(const ChunkData& C, const std::vector<int>& cover, int a, int b) const {
        std::vector<int> f;
        for (int i : cover) f.push_back(C.rd[i].frag);
        return ph.lost(std::move(f), ph.block_at(a, b), a, b);
    }

    struct Reg {
        size_t i, j;
        int a, b;
        bool ns;
    };  // evidence items [i, j) within bases [a, b); ns: more than isolated substitutions
    std::vector<Reg> regs;
    int own = -1;  // all regions of the current chunk in order, and the one being solved
    // true if another region will judge this difference. A window may see beyond its region while it compares whole haplotypes, but it only reports
    // what no other region covers
    bool elsewhere(const Ev& e, int end) const {
        if (own < 0) return false;
        const int m = e.pos + end;
        const bool sub = e.rl && !e.alt.empty();
        int k = (int)(std::upper_bound(regs.begin(), regs.end(), m, [](int x, const Reg& g) { return x < 2 * g.a; }) - regs.begin()) - 1;
        for (int t = k; t >= 0 && t >= k - 1; --t)
            if (t != own && m >= 2 * regs[t].a && m <= 2 * regs[t].b && (sub || regs[t].ns)) return true;
        return false;
    }
    static constexpr int WMAX = 1500;  // longest stretch that is solved as a whole
    // PROBE: only report how far the candidate differences of this window reach (they decide which windows must be solved together). TOGETHER: judge
    // the changes `active` and nothing else, in every combination
    // Discovery precedes region merging. Keep only ordered edits, never
    // alignments or pricing tables. Widening or merging invalidates the
    // whole plan, including its choice of molecules.
    struct Plan {
        struct Proposal { std::vector<Ev> edits; double support; };
        std::vector<Proposal> paths;
        bool ready = false;
    };
    enum Way { SOLVE, PROBE, TOGETHER };
    void window(const ChunkData& C, const std::vector<int>& cover0, int& ca, int& cb, const std::vector<Ev>& active, int ploidy, Way way = SOLVE, Plan* plan = nullptr) {
        if (cb - ca > WMAX) return;
        const int pad = 100, MARG = 10;
        int As = std::max(C.wb + 1, ca - pad), Ae = std::min(C.we - 1, cb + pad);
        if (Ae - As < 40) return;
        std::vector<int> cover;
        for (int i : cover0) {
            const Rd& r = C.rd[i];
            if (r.w <= 0) continue;
            if (r.from() < cb + 5 && r.to() > ca - 5) cover.push_back(i);
        }
        // at most 300 reads, and fewer in a long window, but never less than a usual depth
        const size_t most = std::clamp(120000 / (Ae - As), 80, 300);
        // whole molecules in an order that depends on nothing but their content; copies of the same content are told apart by their number, so that
        // no allele is taken or left as a block
        if (cover.size() > most) {
            std::map<int, std::vector<int>> mol;
            for (int i : cover) mol[C.rd[i].frag].push_back(i);
            typedef std::pair<uint64_t, const std::vector<int>*> K;
            std::vector<K> v;
            for (auto& m : mol) {
                uint64_t h = 0;
                for (int i : m.second) h += mix64(C.rd[i].nh);
                v.push_back({h, &m.second});
            }
            auto place = [&](const K& a) {
                std::array<int64_t, 3> t{0, 0, 0};
                for (int i : *a.second) {
                    const Rd& r = C.rd[i];
                    t[0] += r.mapq;
                    t[1] += r.end - r.pos;
                    t[2] += r.pos;
                }
                return t;
            };
            std::sort(v.begin(), v.end(), [&](const K& a, const K& b) { return a.first != b.first ? a.first < b.first : place(a) < place(b); });
            uint64_t last = 0, copy = 0;
            for (auto& x : v) {
                copy = x.first == last ? copy + 1 : 0;
                last = x.first;
                x.first = mix64(x.first + mix64(copy));
            }
            std::sort(v.begin(), v.end(), [](const K& a, const K& b) { return a.first < b.first; });
            cover.clear();
            for (auto& x : v) {
                if (cover.size() >= most) break;
                cover.insert(cover.end(), x.second->begin(), x.second->end());
            }
            std::sort(cover.begin(), cover.end());
        }
        if (cover.size() < 1) return;
        int n = (int)cover.size();
        int minw = n <= 12 ? 1 : (n <= 80 ? 2 : 2 + n / 80);
        std::string rs = C.ref.substr(As - C.wb, Ae - As);
        // one past the last position at which difference i of a haplotype could equally be written: along the reference, up to its next difference
        auto evend = [&](const std::vector<Ev>& v, size_t i) {
            const Ev& e = v[i];
            if (e.rl && !e.alt.empty()) return e.pos + e.rl;
            int x = std::max(e.pos + e.rl, right_ext(C.ref, C.wb, e));
            if (i + 1 < v.size()) x = std::max(e.pos + e.rl, std::min(x, v[i + 1].pos));
            return x;
        };
        std::vector<Hap> H;
        const int P = 25;
        std::vector<Slice> S, twin;
        std::map<std::vector<uint8_t>, int> seen;
        // far: how far losses reach that take, wherever they are written, bases at which the reads are tied: only a wider region can judge them
        std::array<int, 2> far{ca, cb};
        if (plan && plan->ready) {
            for (const auto& p : plan->paths) {
                Hap h;
                if (!build_hap(C, As, Ae, p.edits, h)) throw std::logic_error("Invalid local assembly plan");
                h.sup = p.support;
                seen.emplace(h.b, (int)H.size());
                H.push_back(std::move(h));
            }
        } else {
            // ---- candidate event sets
            std::map<std::vector<Ev>, double> cand;
            cand[{}] = 1e9;
            // indels anywhere in the assembled region stay (the region then grows to cover them); substitutions only next to the resulting core; tracts
            // already solved in closed form are left alone
            auto add = [&](std::vector<Ev> v, double sup) {
                std::vector<Ev> k;
                int lo = ca, hi = cb;
                for (size_t i = 0; i < v.size(); ++i) {
                    const Ev& e = v[i];
                    if (e.rl && !e.alt.empty()) continue;
                    int t = C.tract_of(e);
                    if ((t >= 0 && solved.count(t)) || of_long(e)) continue;
                    const int z = evend(v, i);
                    if (z < As + 30 || e.pos > Ae - 30) continue;
                    if (e.rl && (z - e.rl < As + 30 || e.pos + e.rl > Ae - 30)) {
                        far = {std::min(far[0], z - e.rl), std::max(far[1], e.pos + e.rl)};
                        continue;
                    }
                    lo = std::min(lo, e.pos);
                    hi = std::max(hi, z);
                    k.push_back(e);
                }
                for (auto& e : v)
                    if (e.rl && !e.alt.empty() && e.pos + e.rl >= lo - MARG && e.pos <= hi + MARG) k.push_back(e);
                std::sort(k.begin(), k.end());
                cand[k] += sup;
            };
            // and with every change of length that a slip makes of a substitution, the substitution
            std::map<Ev, std::vector<Ev>> behind;
            std::map<Ev, Two> shows;  // reads of either strand that show a change of length
            auto propose = [&](const std::vector<Ev>& v, double sup) {
                add(v, sup);
                std::vector<Ev> all = v;
                int n = 0;
                for (size_t i = 0; i < v.size(); ++i) {
                    if (v[i].rl && !v[i].alt.empty()) continue;
                    auto x = behind.try_emplace(v[i]);
                    if (x.second) {
                        Ev e = v[i];
                        left_norm(C.ref, C.wb, e, C.wb + 1);
                        const auto k = shows.find(e);
                        if (k != shows.end())
                            for (auto& h : hidden(C.ref, C.wb, e))
                                if (hides(C, e, h, k->second) > -6) x.first->second.push_back(h.sub);
                    }
                    for (auto& e : x.first->second) {
                        auto w = v;
                        w[i] = e;
                        add(w, sup);
                    }
                    if (!x.first->second.empty()) {
                        all[i] = x.first->second[0];
                        ++n;
                    }
                }
                if (n > 1) add(all, sup);
            };
            if (way == TOGETHER) {
                std::vector<std::vector<Ev>> sets;
                for (size_t k = 1; k < (size_t)1 << active.size(); ++k) {
                    sets.emplace_back();
                    for (size_t i = 0; i < active.size(); ++i)
                        if (k >> i & 1) sets.back().push_back(active[i]);
                    cand[sets.back()] = 2;
                }
                // a length change that can be written on either side of another change may lie on its far side
                for (auto& e : active)
                    if (!(e.rl && !e.alt.empty())) {
                        const int z = evend({e}, 0), by = z - e.pos - e.rl;
                        if (by <= 0 || std::none_of(active.begin(), active.end(), [&](const Ev& f) { return e < f && f.pos < z; })) continue;
                        Ev far{e.pos + by, e.rl, e.alt};
                        if (!e.alt.empty()) std::rotate(far.alt.begin(), far.alt.begin() + by % e.alt.size(), far.alt.end());
                        for (auto v : sets)
                            if (auto it = std::find(v.begin(), v.end(), e); it != v.end()) {
                                *it = far;
                                std::sort(v.begin(), v.end());
                                Hap h;
                                if (!build_hap(C, As, Ae, v, h)) continue;
                                std::string q;
                                for (auto b : h.b) q.push_back(i2b(b));
                                cand.emplace(canon(C, As, Ae, q), 1);
                            }
                    }
            } else {
                std::vector<std::string> fr;
                for (int i : cover) {
                    const Rd& r = C.rd[i];
                    if (r.w < 0.5) continue;
                    int rp, q0, q1;
                    if (r.pos <= As) {
                        q0 = q_ge(r, As, rp);
                    } else q0 = r.qb;
                    if (r.end >= Ae) {
                        q1 = q_le(r, Ae - 1, rp) + 1;
                    } else q1 = r.qe;
                    if (q0 < 0 || q1 <= q0) continue;
                    q0 = std::max(q0, r.qb);
                    q1 = std::min(q1, r.qe);
                    std::string cur;
                    for (int k = q0; k < q1; ++k) {
                        if (r.s[k] > 3 || (r.q[k] < 8 && r.q[k] != 0)) {
                            if (cur.size() > 20) fr.push_back(cur);
                            cur.clear();
                        } else cur.push_back(i2b(r.s[k]));
                    }
                    if (cur.size() > 20) fr.push_back(cur);
                }
                // differences of the reads. A length change is counted under its leftmost placement; the read's own sequence is built from its alignment as
                // it stands, for a change may only be moved along the reference, not across another difference of the read
                struct Own {
                    Ev at, key;
                };
                std::map<Ev, int> sup;
                std::vector<std::vector<Own>> own;
                for (int i : cover) {
                    const Rd& r = C.rd[i];
                    std::vector<Own> v;
                    if (r.pos > ca - 2 || r.end < cb + 2) continue;
                    const int lo = std::max(C.wb, ca - MARG), hi = std::min(C.we, cb + MARG);
                    for (size_t k = 0; k < r.m.size(); ++k) {
                        const Blk& b = r.m[k];
                        if (b.r + b.len > lo && b.r < hi)
                            for (int x = std::max(0, lo - b.r); x < b.len && b.r + x < hi; ++x) {
                                int c = r.s[b.q + x];
                                if (c < 4 && r.q[b.q + x] >= 10 && c != C.rb[b.r + x - C.wb]) {
                                    Ev e{b.r + x, 1, std::string(1, i2b(c))};
                                    v.push_back({e, e});
                                }
                            }
                        if (k + 1 < r.m.size()) {
                            const Blk& d = r.m[k + 1];
                            int dl = d.r - (b.r + b.len), il = d.q - (b.q + b.len);
                            if (d.r < ca - MARG || b.r + b.len > cb + MARG || b.r + b.len <= C.wb || d.r >= C.we) continue;
                            auto put = [&](const Ev& e) {
                                Ev l = e;
                                left_norm(C.ref, C.wb, l, C.wb + 1);
                                v.push_back({e, l});
                            };
                            if (il > 0) {
                                Ev e{b.r + b.len, 0, ""};
                                for (int x = 0; x < il; ++x) e.alt.push_back(i2b(r.s[b.q + b.len + x]));
                                if (e.alt.find('N') == std::string::npos) put(e);
                            }
                            if (dl > 0) put({b.r + b.len, dl, ""});
                        }
                    }
                    for (auto& e : v) {
                        sup[e.key]++;
                        if (!(e.key.rl && !e.key.alt.empty())) shows.try_emplace(e.key, Two{0, 0}).first->second[r.rev] += 1;
                    }
                    own.push_back(std::move(v));
                }
                for (int k = 21; k <= 91; k += 10) {
                    std::vector<std::string> hs;
                    if (!assemble(rs, fr, k, minw, 48, hs)) continue;
                    double sc = 5;
                    for (auto& h : hs) {
                        // A repeat that has not changed by its own law is not for an assembled haplotype to change, unless something else has changed there, too.
                        // Gains of more than TG units are beyond that law
                        const auto v = canon(C, As, Ae, h);
                        std::vector<Ev> w;
                        for (size_t i = 0; i < v.size(); ++i) {
                            bool keep = v[i].rl && !v[i].alt.empty();
                            if (!keep) {
                                Ev e = v[i];
                                left_norm(C.ref, C.wb, e, C.wb + 1);
                                const auto j = alike.find(C.tract_of(e));
                                keep = j == alike.end() || (int)e.alt.size() > TG * C.tr[j->first].u;
                                for (size_t k = 0; k < v.size() && !keep; ++k) keep = k != i && v[k].pos <= j->second[1] + 3 && v[k].pos + v[k].rl >= j->second[0] - 3;
                            }
                            if (keep) w.push_back(v[i]);
                        }
                        propose(w, sc);
                        sc *= 0.95;
                    }
                    break;
                }
                std::map<Ev, bool> judged;
                auto fits = [&](const Ev& e) {
                    auto x = judged.try_emplace(e, false);
                    if (x.second) x.first->second = plausible(C, e);
                    return x.first->second;
                };
                std::map<std::string, std::vector<Ev>> form;
                for (auto& v : own) {
                    std::vector<Ev> at, key;
                    bool len = false;
                    for (auto& e : v)
                        if (sup[e.key] >= minw && fits(e.key)) {
                            at.push_back(e.at);
                            key.push_back(e.key);
                            len |= !(e.at.rl && !e.at.alt.empty());
                        }
                    if (key.empty()) continue;
                    std::sort(key.begin(), key.end());
                    if (key.size() == 1 || !len) {
                        propose(key, 1);
                        continue;
                    }
                    std::string q;
                    int p = As;
                    bool ok = true;
                    for (auto& e : at) {
                        if (e.pos < p || e.pos + e.rl > Ae) {
                            ok = false;
                            break;
                        }
                        q.append(C.ref, p - C.wb, e.pos - p);
                        q += e.alt;
                        p = e.pos + e.rl;
                    }
                    if (!ok) continue;
                    q.append(C.ref, p - C.wb, Ae - p);
                    auto it = form.find(q);
                    if (it == form.end()) it = form.emplace(q, canon(C, As, Ae, q)).first;
                    propose(it->second, 1);
                }
                for (auto& kv : sup)
                    if (kv.second >= minw && fits(kv.first)) propose({kv.first}, 0.5);
                for (auto& e : active) add({e}, 0.5);
            }
            // ---- build haplotypes
            std::vector<std::pair<double, const std::vector<Ev>*>> ord;
            for (auto& kv : cand) ord.push_back({-kv.second, &kv.first});
            std::vector<std::pair<double, uint64_t>> tie;
            std::vector<int> ox(ord.size());
            for (size_t x = 0; x < ord.size(); ++x) {
                ox[x] = (int)x;
                tie.push_back({-set_lp(C, *ord[x].second), sym_key(C, *ord[x].second)});
            }
            std::stable_sort(ox.begin(), ox.end(), [&](int a, int b) {
                return ord[a].first != ord[b].first
                           ? ord[a].first < ord[b].first
                           : (std::fabs(tie[a].first - tie[b].first) > 1e-9 ? tie[a].first < tie[b].first : tie[a].second < tie[b].second);
            });
            {
                auto t = ord;
                for (size_t x = 0; x < ox.size(); ++x) ord[x] = t[ox[x]];
            }
            for (auto& o : ord) {
                if (H.size() >= 40) break;
                Hap h;
                if (!build_hap(C, As, Ae, *o.second, h)) continue;
                h.sup = -o.first;
                if (way != TOGETHER && h.ev.size() > 1) {
                    std::string q(h.b.size(), 'N');
                    for (size_t k = 0; k < q.size(); ++k) q[k] = i2b(h.b[k]);
                    auto c = canon(C, As, Ae, q);
                    if (!(c == h.ev) && set_lp(C, c) >= h.lp - 1e-9) {
                        Hap g;
                        if (build_hap(C, As, Ae, c, g) && g.b == h.b) {
                            g.sup = h.sup;
                            h = std::move(g);
                        }
                    }
                }
                auto it = seen.find(h.b);
                if (it != seen.end()) {
                    if (it->second != 0 && h.lp > H[it->second].lp) {
                        double s = H[it->second].sup;
                        H[it->second] = h;
                        H[it->second].sup = s;
                    }
                    continue;
                }
                seen[h.b] = (int)H.size();
                H.push_back(std::move(h));
            }
            if (plan && way == PROBE) {
                plan->ready = true;
                for (const auto& h : H) plan->paths.push_back({h.ev, h.sup});
            }
        }
        auto reach_core = [&] {
            for (auto& h : H)
                for (size_t i = 0; i < h.ev.size(); ++i) {
                    ca = std::max(As + 30, std::min(ca, h.ev[i].pos));
                    cb = std::min(Ae - 30, std::max(cb, evend(h.ev, i)));
                }
        };
        reach_core();
        if (way == PROBE) {
            if (far[1] - far[0] <= WMAX) {
                ca = std::min(ca, far[0]);
                cb = std::max(cb, far[1]);
            }
            return;
        }
        if (H.size() < 2) return;
        for (auto& h : H) price_hap(h);
        struct PR {
            int a, b;
            double ll, lp;
        };
        std::vector<PR> G;
        PR best{0, 0, 0, 0};
        int nh = 0, nr = 0;
        std::vector<double> Lm, Y, art;
        std::vector<char> alive;
        // all changes that a haplotype may have, in order, with the log-chance of each; bits: which haplotype has which, longer: which alter the
        // length
        std::vector<Ev> all;
        std::vector<double> alp;
        std::vector<uint64_t> bits, longer_;
        size_t nw = 0;
        auto id = [&](const Ev& e) {
            const auto x = std::lower_bound(all.begin(), all.end(), e);
            return x != all.end() && *x == e ? (int)(x - all.begin()) : -1;
        };
        auto enroll = [&] {
            all.clear();
            for (auto& h : H) all.insert(all.end(), h.ev.begin(), h.ev.end());
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            nw = all.size() / 64 + 1;
            bits.assign(H.size() * nw, 0);
            longer_.assign(nw, 0);
            alp.clear();
            for (size_t i = 0; i < all.size(); ++i) {
                alp.push_back(ev_lp(C, all[i]));
                if (!all[i].snp()) longer_[i / 64] |= 1ull << i % 64;
            }
            for (size_t h = 0; h < H.size(); ++h)
                for (auto& e : H[h].ev) {
                    const int i = id(e);
                    bits[h * nw + i / 64] |= 1ull << i % 64;
                }
        };
        auto with = [&](int h, int i) { return i >= 0 && (bits[h * nw + i / 64] >> i % 64 & 1); };
        auto has = [&](int h, const Ev& e) { return with(h, id(e)); };
        // one past the last position at which the change could equally be written
        auto reach = [&](const Ev& e) { return e.rl > 0 && !e.alt.empty() ? e.pos + e.rl : std::max(e.pos + e.rl, right_ext(C.ref, C.wb, e)); };
        // A change that no read shows would win if every haplotype with a change that the reads do show had both. The winners are therefore judged
        // again beside themselves without each of their changes, until nothing new comes up
        for (;;) {
            // ---- read slices
            const auto had = S;
            const int nh0 = nh;
            std::vector<double> L0;
            L0.swap(Lm);
            std::map<int, int> fs;
            S.clear();
            twin.clear();
            for (int i : cover) {
                const Rd& r = C.rd[i];
                Slice s;
                s.ri = i;
                int xL = ca - P, xR = cb - 1 + P;
                auto intract = [&](int p) { return p >= C.wb && p < C.we && C.tr_of[p - C.wb] >= 0; };
                s.al = false;
                s.ar = false;
                s.qs = r.qb;
                s.qe = r.qe;
                s.rl = s.rr = 0;
                int t = std::max(As, xL);
                for (int k = 0; k < 15 && t > As + 1 && intract(t); ++k) --t;
                if (r.pos <= t) {
                    int rp;
                    int q = q_ge(r, t, rp);
                    if (q >= r.qb && rp < ca) {
                        s.al = true;
                        s.qs = q;
                        s.rl = rp;
                    }
                }
                t = std::min(Ae - 1, xR);
                for (int k = 0; k < 15 && t < Ae - 2 && intract(t); ++k) ++t;
                if (r.end > t) {
                    int rp;
                    int q = q_le(r, t, rp);
                    if (q >= 0 && q < r.qe && rp >= cb) {
                        s.ar = true;
                        s.qe = q + 1;
                        s.rr = rp;
                    }
                }
                if (s.qe - s.qs < 12) continue;
                // tied to the longest matched block that lies outside the core, at its outer end; if there is none, to the middle of the longest one
                // inside
                if (!s.al && !s.ar) {
                    int bl = -1, bv = 0, in = -1;
                    for (int k = 0; k < (int)r.m.size(); ++k) {
                        const Blk& b = r.m[k];
                        int a = std::max(b.r, As), e = std::min(b.r + b.len, Ae);
                        int left = std::min(e, ca) - a, right = e - std::max(a, cb);
                        if (left > bv) {
                            bv = left;
                            bl = k * 2;
                        }
                        if (right > bv) {
                            bv = right;
                            bl = k * 2 + 1;
                        }
                        if (e - a >= 20 && (in < 0 || b.len > r.m[in].len)) in = k;
                    }
                    if (bl < 0 || bv < 8) {
                        if (in < 0) continue;
                        const Blk& b = r.m[in];
                        s.rl = std::clamp(b.r + b.len / 2, As, Ae - 1);
                        s.rr = b.q + (s.rl - b.r);
                        if (s.rr < r.qb || s.rr >= r.qe) continue;
                    } else {
                        const Blk& b = r.m[bl / 2];
                        if (bl % 2 == 0) {
                            int p = std::max(b.r, As);
                            s.al = true;
                            s.rl = p;
                            s.qs = b.q + (p - b.r);
                            if (s.qs < r.qb) continue;
                        } else {
                            int p = std::min(b.r + b.len, Ae) - 1;
                            s.ar = true;
                            s.rr = p;
                            s.qe = b.q + (p - b.r) + 1;
                            if (s.qe > r.qe) continue;
                        }
                    }
                }
                // a loose end reaches no further than the shortest haplotype does, so that every haplotype is judged on the same bases
                {
                    int l = 1 << 29, t = l;
                    const int at = s.al || !s.ar ? s.rl : s.rr, q = s.al ? s.qs : s.ar ? s.qe - 1 : s.rr;
                    for (auto& h : H) {
                        l = std::min(l, h.r2h[at - As]);
                        t = std::min(t, (int)h.b.size() - h.r2h[at - As]);
                    }
                    if (!s.al) s.qs = std::max(s.qs, q - l);
                    if (!s.ar) s.qe = std::min(s.qe, q + t);
                }
                if (s.qe - s.qs < 12 || s.qe - s.qs > 1500) continue;
                // of two mates the one is kept that shows more; twin: the other one
                if (r.paired) {
                    auto it = fs.find(r.frag);
                    if (it != fs.end()) {
                        Slice &o = S[it->second], &t = twin[it->second];
                        auto sc = [&](const Slice& z) {
                            const Rd& R = C.rd[z.ri];
                            double x = 0;
                            for (int k = z.qs; k < z.qe; ++k) x += 1 - R.err(k);
                            return R.w * ((z.al ? 1000 : 0) + (z.ar ? 1000 : 0) + x);
                        };
                        const double a = sc(s), b = sc(o);
                        t = s;
                        if (a > b || (a == b && r.nh > C.rd[o.ri].nh)) std::swap(o, t);
                        continue;
                    }
                    fs[r.frag] = (int)S.size();
                }
                S.push_back(s);
                twin.push_back(Slice());
                twin.back().ri = -1;
            }
            nh = (int)H.size();
            nr = (int)S.size();
            if (nr < 1) return;
            enroll();
            const int blk = ph.block_at(ca, cb);
            std::vector<double> pr_(nr);
            bool phd = false;
            for (int r = 0; r < nr; ++r) {
                pr_[r] = ph.p(C.rd[S[r].ri].frag, blk, ca - 2, cb + 2);
                if (std::fabs(pr_[r] - 0.5) > 1e-6) phd = true;
            }
            double loose = 1;  // chance that the phase does not hold here
            if (phd) {
                std::vector<int> f;
                for (auto& x : S) f.push_back(C.rd[x.ri].frag);
                loose = md.misphased(ph.lost(std::move(f), blk, ca - 2, cb + 2));
            }
            // top: log-likelihood of every read on the haplotype that fits it best
            std::vector<double> top(nr);
            Lm.assign(nr * nh, 0.0);
            Y.assign(nr * nh, 0.0);
            int maxd = 0;
            for (auto& h : H) maxd = std::max(maxd, std::abs((int)h.b.size() - (int)H[0].b.size()));
            // what is known from the round before is kept
            for (int again : {1, 0}) {
                const int from = again ? nh0 : 0;
                bool set = false;
                for (int r = 0; r < nr; ++r)
                    if ((r < (int)had.size() && had[r] == S[r]) == again) {
                        std::copy(L0.begin() + r * (again ? nh0 : 0), L0.begin() + (again ? (r + 1) * nh0 : 0), Lm.begin() + r * nh);
                        if (from == nh) continue;
                        if (!set) fitter.set(H, from, nh);
                        set = true;
                        fitter.fit(C.rd[S[r].ri], S[r], As, 12 + maxd, &Lm[r * nh + from]);
                    }
            }
            auto here = [&](int r) { return std::min<double>(C.rd[S[r].ri].w, 1 - md.eps_map); };  // chance that a read belongs here
            // ---- diploid posterior over haplotype pairs. A haplotype whose support looks more like an artefact is withdrawn and the others are judged
            // without it; its pairs keep the share that they have if it is real (lost), and the others have the rest (sure: its logarithm)
            std::vector<PR> lost;
            double tot = NEG, sure = 0;
            best = {0, 0, 0, 0};
            G.clear();
            alive.assign(nh, 1);
            art.assign(nh, NEG);
            const double lrh = std::log(md.r_hom), hl0 = std::log1p(-md.phi_hom), hl1 = std::log(md.phi_hom);
            const auto nb = around(ca, cb);
            const auto old = ph.share(ca, cb, blk, md.turn);
            // prior of a pair of haplotypes; na, nz: changes that only the first, only the second has; uneven: do the two differ in length?
            struct Prior {
                double lp = 0;
                int na = 0, nz = 0;
                bool uneven = false;
            };
            std::vector<std::vector<int>> which(nh);
            for (int h = 0; h < nh; ++h)
                for (auto& e : H[h].ev) which[h].push_back(id(e));
            const auto places = loci(C, As, Ae, all, alp, which, nb[0], lrh + nb[1]);
            auto prior = [&](int a, int b) {
                Prior p;
                const uint64_t *x = &bits[a * nw], *y = &bits[b * nw];
                for (size_t w = 0; w < nw; ++w) {
                    p.na += std::popcount(x[w] & ~y[w]);
                    p.nz += std::popcount(y[w] & ~x[w]);
                    p.uneven |= ((x[w] ^ y[w]) & longer_[w]) != 0;
                }
                for (auto& l : places) p.lp += l.pair[l.at[a] * l.n + l.at[b]];
                return p;
            };
            std::vector<Prior> pri((size_t)nh * nh);
            for (int a = 0; a < nh; ++a)
                for (int b = a; b < nh; ++b)
                    if (ploidy == 2 || a == b) pri[(size_t)a * nh + b] = prior(a, b);
            // How well every read fits every haplotype (Y); V: the same by haplotype, vw, vq: weights of the reads, and chance that they come from the
            // first copy, filled up to a multiple of four with reads that say nothing
            const int R4 = (nr + 3) / 4 * 4;
            std::vector<double> V((size_t)nh * R4, 1.0), vw(R4, 0.0), vq(R4, 0.5);
            for (int r = 0; r < nr; ++r) {
                vw[r] = C.rd[S[r].ri].w;
                vq[r] = pr_[r];
            }
            auto weigh = [&] {
                for (int r = 0; r < nr; ++r) {
                    top[r] = NEG;
                    for (int h = 0; h < nh; ++h)
                        if (alive[h]) top[r] = std::max(top[r], Lm[r * nh + h]);
                    const double w = here(r);
                    for (int h = 0; h < nh; ++h)
                        V[(size_t)h * R4 + r] = Y[r * nh + h] = alive[h] ? w * std::exp(Lm[r * nh + h] - top[r]) + (1 - w) : 1e-300;
                }
            };
            const auto fams = families(nr, [&](int r) { return C.rd[S[r].ri].fam; });
            const Loops& K = loops();
            std::vector<std::pair<double, std::pair<int, int>>> line;
            // log-likelihood of a pair of haplotypes
            auto fit_pair = [&](int a, int b) {
                const Prior& p = pri[(size_t)a * nh + b];
                const bool strays = a && b && alive[0];
                const PairSums t = K.pair(&V[(size_t)a * R4], &V[(size_t)b * R4], V.data(), vw.data(), vq.data(), R4, phd && a != b, strays);
                double l = t.even;
                if (a != b) {
                    auto like = [&](int r) { return std::array<double, 3>{Y[r * nh + a], Y[r * nh + b], C.rd[S[r].ri].w}; };
                    l += (p.uneven ? md.even_gap : md.even).spread(t.k, t.m, split(fams, like), md.apart);
                    if (phd) {
                        double t1 = t.one, t2 = t.two;
                        if (!fams.empty()) {
                            t1 += paid(fams, like, [&](int r) { return pr_[r]; }, md.apart);
                            t2 += paid(fams, like, [&](int r) { return 1 - pr_[r]; }, md.apart);
                        }
                        l = phase_mix(lse(t1 + urn(old, p.na, p.nz), t2 + urn(old, p.nz, p.na)) - std::log(2.0), l, loose);
                    }
                }
                // a few reads of another origin, showing the reference, may sit on two non-reference copies
                return strays ? lse(l + hl0, l + hl1 + stray(t.stray, t.kr, t.mr, md.b_hom)) : l;
            };
            for (int round = 0; round < nh + 1; ++round) {
                weigh();
                G.clear();
                tot = NEG;
                // No pair can be likelier than if every read came from the haplotype that fits it best. Pairs are taken in this order, and those that
                // stay a factor of 10^-104 behind the best one, which no quality can tell, are left out
                line.clear();
                for (int a = 0; a < nh; ++a)
                    if (alive[a])
                        for (int b = a; b < nh; ++b)
                            if (alive[b] && (ploidy == 2 || a == b)) {
                                const Prior& p = pri[(size_t)a * nh + b];
                                line.push_back({p.lp + (p.na + p.nz + 2) * 0.6931471805599453 +
                                                    K.best(&V[(size_t)a * R4], &V[(size_t)b * R4], &V[alive[0] ? 0 : (size_t)a * R4], R4),
                                                {a, b}});
                            }
                std::sort(line.begin(), line.end(),
                          [](const auto& x, const auto& y) { return x.first != y.first ? x.first > y.first : x.second < y.second; });
                double ahead = NEG;
                for (auto& x : line) {
                    if (x.first < ahead - 240) break;
                    const auto [a, b] = x.second;
                    const double l = fit_pair(a, b), p = l + pri[(size_t)a * nh + b].lp;
                    G.push_back({a, b, l, p});
                    ahead = std::max(ahead, p);
                }
                std::sort(G.begin(), G.end(), [](const PR& x, const PR& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
                for (auto& x : G) tot = lse(tot, x.lp);
                size_t mi = 0;
                for (size_t i = 1; i < G.size(); ++i)
                    if (G[i].lp > G[mi].lp) mi = i;
                best = G[mi];
                bool killed = false;
                for (int t = 0; t < (best.a == best.b ? 1 : 2) && !killed; ++t) {
                    const int h = t ? best.b : best.a, oth = best.a == best.b ? 0 : (t ? best.a : best.b);
                    if (h == 0) continue;
                    // [fa, fb): where the differences of this haplotype can be written
                    double pe = 0;
                    int fa = 1 << 30, fb = -1, nd = 0, gone = 0;
                    bool longer = false;
                    const Ev* gap = nullptr;
                    for (auto& e : H[h].ev)
                        if (!has(oth, e)) {
                            longer |= !e.snp();
                            gone += std::max(0, e.rl - (int)e.alt.size());
                            fa = std::min(fa, e.pos);
                            fb = std::max(fb, reach(e));
                            ++nd;
                            if (!e.snp() && (!e.rl || e.alt.empty())) gap = C.tract_of(e) < 0 ? &e : nullptr;
                        }
                    if (nd != 1) gap = nullptr;
                    if (fb < 0) continue;
                    for (auto& l : places) pe += l.by[l.at[oth] * l.n + l.at[h]];
                    // The reads of this haplotype may be an artefact, on a genome that has the other one twice, or, where that one is not the reference,
                    // beside the reference
                    art[h] = NEG;
                    for (int k = 0; k < (oth ? 2 : 1); ++k) {
                        double base = k ? NEG : pri[(size_t)oth * nh + oth].lp;
                        if (k && alive[0]) base = fit_pair(0, oth) + pri[oth].lp;
                        if (!(base > NEG)) continue;
                        std::vector<ObsR> o;
                        for (int r = 0; r < nr; ++r) {
                            const double y = k ? 0.5 * (Y[r * nh] + Y[r * nh + oth]) : Y[r * nh + oth], d = std::log(Y[r * nh + h] / y);
                            if (!k) base += std::log(y);
                            if (std::fabs(d) < 1.0) continue;
                            const Rd& R = C.rd[S[r].ri];
                            ObsR z = witness(R, fa, fb, d, longer, gone);
                            // log-chance of the qualities of these bases among errors, relative to all bases
                            if (gap) z.h = d;
                            else if (!longer && d > 0) {
                                double u = 0;
                                for (auto& e : H[h].ev)
                                    if (!has(oth, e)) {
                                        int rp;
                                        const int q = q_ge(R, e.pos, rp);
                                        if (q >= 0 && rp == e.pos && R.s[q] == b2i(e.alt[0]) && R.q[q] >= 3) u += std::log(md.eq[R.q[q]] / md.e_mean);
                                    }
                                z.h = std::log((here(r) * std::exp(Lm[r * nh + h] - top[r] + u) + 1 - here(r)) / y);
                            }
                            if (const Slice& w = twin[r]; w.ri >= 0 && C.rd[w.ri].from() <= fa && C.rd[w.ri].to() >= fb) {
                                auto fit = [&](int x) { return fitter.one(H, x, C.rd[w.ri], w, As, 12 + maxd); };
                                const double u = fit(oth), v = fit(h) - (k ? lse(u, fit(0)) - std::log(2.0) : u);
                                if (v * d > 0 && std::fabs(v) >= 1) z.dend = std::max(z.dend, witness(C.rd[w.ri], fa, fb, d, longer, gone).dend);
                            }
                            o.push_back(z);
                        }
                        const auto cf =
                            confined(o, (int)md.span, md.b_stray, gap ? md.b_ghot : md.b_hot, md.apart, md.lend, gap ? md.gside : md.side);
                        double v;
                        // of several differences at once, one is the artefact
                        if (gap) {
                            v = NEG;
                            for (int c = 0; c < NART; ++c) v = lse(v, cf[c] + std::log(md.pi_gap[c]) + gap_law(*gap, c >= 4));
                        } else v = md.art(cf) + (nd == 1 && !longer ? 0 : pe - std::log(md.pi_snp / 3 / (1 + md.r_hom)));
                        art[h] = lse(art[h], base + v);
                    }
                    double ph = NEG;
                    for (auto& x : G)
                        if (x.a == h || x.b == h) ph = lse(ph, x.lp);
                    if (art[h] > ph) {
                        alive[h] = 0;
                        killed = true;
                        for (auto& x : G)
                            if (x.a == h || x.b == h)
                                lost.push_back({x.a, x.b, x.ll, sure + x.lp - ph - std::log1p(std::exp(std::min(art[h] - ph, 700.0)))});
                        sure -= std::log1p(std::exp(ph - art[h]));
                    }
                }
                if (!killed) break;
            }
            for (auto& x : G) x.lp += sure - tot;
            for (double& x : art) x += sure - tot;
            if (!lost.empty()) {
                G.insert(G.end(), lost.begin(), lost.end());
                for (auto& x : G)
                    if (x.lp > best.lp + sure - tot) best = {x.a, x.b, x.ll, x.lp - sure + tot};
                if (!alive[best.a] || !alive[best.b]) {
                    alive[best.a] = alive[best.b] = 1;
                    weigh();
                }
            }
            if (best.a == 0 && best.b == 0) return;
            if (best.a < nh0 && best.b < nh0) break;  // none of the new ones has won
            for (int h : {best.a, best.b})
                if (const auto ev = H[h].ev; ev.size() > 1)
                    for (size_t i = 0; i < ev.size(); ++i) {
                        auto v = ev;
                        v.erase(v.begin() + i);
                        Hap g;
                        if (!build_hap(C, As, Ae, v, g) || seen.count(g.b)) continue;
                        price_hap(g);
                        g.sup = H[h].sup;
                        seen[g.b] = (int)H.size();
                        H.push_back(std::move(g));
                    }
            if ((int)H.size() == nh) break;
            reach_core();
        }
        // ---- marginal genotype of every event in the winning pair
        std::set<Ev> evs(H[best.a].ev.begin(), H[best.a].ev.end());
        evs.insert(H[best.b].ev.begin(), H[best.b].ev.end());
        struct Out {
            Ev e;
            int gt;
            bool ha, hb;
            double q, gq, ar;
        };
        std::vector<Out> outs;
        // allele number of a haplotype with respect to one difference, or two that exclude each other; posterior of every genotype, summed over the
        // haplotype pairs that show it; reads that clearly show each allele
        auto allele = [&](int h, int e, int f) { return with(h, e) ? 1 : with(h, f) ? 2 : 0; };
        // ar: artefacts that look like the difference
        auto likes = [&](const Ev& e, const Ev* f, double ar) {
            const int i = id(e), j = f ? id(*f) : -1;
            std::vector<double> l(f ? 6 : 3, NEG);
            for (auto& x : G) {
                int u = allele(x.a, i, j), v = allele(x.b, i, j);
                if (u > v) std::swap(u, v);
                double& y = l[v * (v + 1) / 2 + u];
                y = lse(y, x.lp);
            }
            l[0] = lse(l[0], ar);
            if (ploidy == 1) l = {l[0], l[2]};
            return phred(l);
        };
        // does a read lie over a change, or stop at it?
        auto over = [&](const Slice& x, int a, int b) {
            const Rd& R = C.rd[x.ri];
            return R.from() < std::max(b, a + 1) && R.to() > a;
        };
        auto depth = [&](int a, int b) {
            int n = 0;
            for (auto& x : S) n += over(x, a, b);
            return n;
        };
        // The reads of either allele, by their fit to the two haplotypes of the answer and to the reference. What is written counts those over the
        // change; the test for foreign copies takes in those that tell by another change of the window
        auto reads = [&](const Ev& e, const Ev* f, int h) {
            const int i = id(e), j = f ? id(*f) : -1, end = std::max(reach(e), f ? reach(*f) : 0), mid = (e.pos + reach(e)) / 2;
            std::vector<int> v[3], u[3];
            double self = 0;
            for (auto& z : H[h].ev) self += z.snp();
            for (int r = 0; r < nr; ++r) {
                double m[3] = {0, 0, 0};
                for (int x : {0, best.a, best.b}) {
                    double& y = m[allele(x, i, j)];
                    y = std::max(y, Y[r * nh + x]);
                }
                for (int k = 0; k < 3; ++k)
                    if (m[k] > 3 * std::max(m[(k + 1) % 3], m[(k + 2) % 3])) {
                        v[k].push_back(S[r].ri);
                        if (over(S[r], e.pos, end)) u[k].push_back(S[r].ri);
                    }
            }
            Feat t = feats(C, v[1], v[2], v[0], mid, self);
            t.count(feats(C, u[1], u[2], u[0], mid, self));
            return t;
        };
        for (auto& e : evs) {
            double g[3] = {NEG, NEG, NEG};
            const int ie = id(e);
            for (auto& x : G) {
                const int c = with(x.a, ie) + with(x.b, ie);
                g[c] = lse(g[c], x.lp);
            }
            int gt = (has(best.a, e) ? 1 : 0) + (has(best.b, e) ? 1 : 0);
            double ar = has(best.a, e) ? art[best.a] : art[best.b];
            if (gt == 2 && best.a != best.b) ar = NEG;
            double nul = lse(g[0], ar), all = lse(nul, lse(g[1], g[2]));
            double pv = 1 - std::exp(nul - all), pg = std::exp(g[gt] - all);
            if (pv < 0.5) continue;
            {
                const auto& w = H[has(best.a, e) ? best.a : best.b].ev;
                if (elsewhere(e, evend(w, std::find(w.begin(), w.end(), e) - w.begin()))) continue;
            }
            outs.push_back({e, gt, has(best.a, e), has(best.b, e), std::min(990.0, -10 / LN10 * (nul - all)),
                            std::min(99.0, -10 / LN10 * std::log(std::max(1e-10, 1 - pg))), ar});
        }
        auto successor = [&](const Out& o) {
            int stop = INT32_MAX;
            auto visit = [&](int h) {
                const auto& edits = H[h].ev;
                auto at = std::find(edits.begin(), edits.end(), o.e);
                if (at != edits.end() && ++at != edits.end()) stop = std::min(stop, at->pos);
            };
            if (o.ha) visit(best.a);
            if (o.hb) visit(best.b);
            return stop;
        };
        // ---- VCF representation: length changes include the base before them, or the one behind them at the start of a contig; same-anchor alleles
        // merged
        struct V {
            int pos;
            std::string r, a;
            const Out* o;
        };
        std::vector<V> vs;
        for (auto& o : outs) {
            V v;
            v.o = &o;
            const Ev& e = o.e;
            if (e.rl > 0 && !e.alt.empty()) {
                v.pos = e.pos;
                v.r = C.ref.substr(e.pos - C.wb, e.rl);
                v.a = e.alt;
            } else {
                const int o = e.pos - C.wb;
                const bool left = o > 0;
                const std::string an(1, C.ref[left ? o - 1 : e.rl]), x = C.ref.substr(o, e.rl);
                v.pos = e.pos - left;
                v.r = left ? an + x : x + an;
                v.a = left ? an + e.alt : e.alt + an;
            }
            vs.push_back(v);
        }
        std::sort(vs.begin(), vs.end(), [](const V& a, const V& b) { return a.pos != b.pos ? a.pos < b.pos : a.r.size() < b.r.size(); });
        for (size_t i = 0; i < vs.size(); ++i) {
            // two overlapping changes written at the same place, one on each copy: one record with two alternatives, as certain to be variable as the
            // surer of them and as certain of its genotype as the other
            if (i + 1 < vs.size() && vs[i + 1].pos == vs[i].pos && (vs[i + 1].o->e.pos < reach(vs[i].o->e) || vs[i + 1].o->e.pos == vs[i].o->e.pos) &&
                vs[i].o->gt == 1 && vs[i + 1].o->gt == 1 && vs[i].o->ha != vs[i + 1].o->ha) {
                const int p0 = vs[i].pos, p1 = std::max(p0 + (int)vs[i].r.size(), vs[i + 1].pos + (int)vs[i + 1].r.size());
                std::string R = C.ref.substr(p0 - C.wb, p1 - p0);
                auto full = [&](const V& v) { return R.substr(0, v.pos - p0) + v.a + R.substr(v.pos - p0 + v.r.size()); };
                std::string x = full(vs[i]), y = full(vs[i + 1]);
                while (R.size() > 1 && x.size() > 1 && y.size() > 1 && R.back() == x.back() && R.back() == y.back()) {
                    R.pop_back();
                    x.pop_back();
                    y.pop_back();
                }
                const Ev &e = vs[i].o->e, &f = vs[i + 1].o->e;
                emit(C, p0, R, {x, y}, 1, 2, std::max(vs[i].o->q, vs[i + 1].o->q), std::min(vs[i].o->gq, vs[i + 1].o->gq),
                     depth(e.pos, std::max(reach(e), reach(f))), reads(e, &f, best.a), likes(e, &f, NEG),
                     std::min(successor(*vs[i].o), successor(*vs[i + 1].o)));
                ++i;
                continue;
            }
            const Out& o = *vs[i].o;
            emit(C, vs[i].pos, vs[i].r, {vs[i].a}, o.gt == 2 || ploidy == 1 ? 1 : 0, 1, o.q, o.gq, depth(o.e.pos, reach(o.e)),
                 reads(o.e, nullptr, o.ha ? best.a : best.b), likes(o.e, nullptr, o.ar), successor(o));
        }
    }

    struct Lone {
        int a, b, unit;
    };
    std::vector<Lone> lone;  // very long repeats of the current chunk
    // is it a length change of one of them?
    bool of_long(const Ev& e) const {
        for (auto& g : lone)
            if (e.pos >= g.a && e.pos + e.rl <= g.b && 2 * std::abs((int)e.alt.size() - e.rl) >= g.unit) return true;
        return false;
    }
    // the changed lengths of a genotype: one, or two that differ
    static std::array<int, 2> changes(const TR& r) { return {r.s1 ? r.s1 : r.s2, r.s1 && r.s2 && r.s1 != r.s2 ? r.s2 : 0}; }
    // Writes the genotype r of the repeat [s, e) of the chunk, whose unit has u bases. v: reads that show the reference and either change; n: number
    // of reads
    void write_repeat(const ChunkData& C, int s, int e, int u, const TR& r, const std::vector<int> (&v)[3], int n, int ploidy) {
        // left: the change is written with the base before the repeat
        const double q = std::min(990.0, -10 / LN10 * r.l0), gq = std::min(99.0, -10 / LN10 * std::log(std::max(1e-10, 1 - r.post)));
        const auto a = changes(r);
        const bool left = s > 0;
        const Feat ft = feats(C, v[1], v[2], v[0], C.wb + (s + e) / 2, 0);
        const int mn = std::min({0, a[0], a[1]}), at = C.wb + s - left;
        if (!left && s - mn * u >= (int)C.ref.size()) return;
        // with the base before the repeat, or behind the removed copies at the start of a contig
        const std::string an(1, C.ref[left ? s - 1 : -mn * u]), un = C.ref.substr(s, u);
        auto al = [&](int k) {
            std::string z;
            for (int i = mn; i < k; ++i) z += un;
            return left ? an + z : z + an;
        };
        if (a[1])
            emit(C, at, al(0), {al(a[0]), al(a[1])}, 1, 2, q, gq, n, ft,
                 phred({r.lp(0, 0), r.lp(0, a[0]), r.lp(a[0], a[0]), r.lp(0, a[1]), r.lp(a[0], a[1]), r.lp(a[1], a[1])}));
        else
            emit(C, at, al(0), {al(a[0])}, r.s1 == r.s2 ? 1 : 0, 1, q, gq, n, ft,
                 ploidy == 1 ? phred({r.lp(0, 0), r.lp(a[0], a[0])}) : phred({r.lp(0, 0), r.lp(0, a[0]), r.lp(a[0], a[0])}));
    }
    // lengths of the branches copy A, copy B and common of the family tree at a place
    std::array<double, 3> branches(int a, int b) const {
        const auto nb = around(a, b);
        const auto z = ph.share(a, b, ph.block_at(a, b), md.turn);
        const double h = gp.mu[0] * std::exp(nb[0]) / (z[0] + z[1]);
        return {h * z[0], h * z[1], gp.mu[1] * std::exp(nb[1])};
    }
    // The length of a repeat [a, b) that is too long to be solved as sequence. A change can be written, and is found, anywhere in it; every read that
    // spans it shows a sum of changes, in steps of its unit. u: a multiple of the unit
    void long_repeat(const ChunkData& C, int a, int b, int u, int ploidy) {
        // the changes found may all be of several units
        for (int p = 1; 2 * p <= u; ++p)
            if (u % p == 0 && std::equal(C.ref.begin() + (a - C.wb), C.ref.begin() + (b - C.wb - p), C.ref.begin() + (a - C.wb + p))) u = p;
        const int s = a - C.wb, left = s > 0;
        if (!here(C, a - left)) return;
        const int lo = std::max(C.wb, a - 5), hi = std::min(C.we, b + 5), blk = ph.block_at(a, b);
        std::vector<TO> o;
        const auto cv = C.covering(a - 5, b + 5);
        for (int i : cv) {
            const Rd& r = C.rd[i];
            if (r.w <= 0 || r.from() > lo || r.to() < hi) continue;
            int x = 0;
            for (size_t k = 1; k < r.m.size(); ++k) {
                const auto &p = r.m[k - 1], &n = r.m[k];
                const int g = (n.q - p.q - p.len) - (n.r - p.r - p.len);
                if (p.r + p.len >= lo && n.r <= hi && 2 * std::abs(g) >= u) x += g;
            }
            TO t{};
            t.d = (int)std::lround(x / (double)u);
            t.st = r.rev;
            t.p = ph.p(r.frag, blk, a - 2, b + 2);
            t.w = std::min<double>(r.w, 1 - md.eps_map);
            t.ri = i;
            o.push_back(t);
        }
        if (o.empty()) return;
        const TR r = score_long(gp, o, (b - a) / u, ploidy, branches(a, b), md.misphased(turns(C, cv, a - 2, b + 2)));
        if ((!r.s1 && !r.s2) || r.pv < 0.5) return;
        const auto c = changes(r);
        std::vector<int> v[3];
        for (auto& x : o) {
            const int g = std::abs(x.d), g1 = std::abs(x.d - c[0]), g2 = std::abs(x.d - c[1]);
            v[c[1] && g2 < std::min(g, g1) ? 2 : g1 < g].push_back(x.ri);
        }
        write_repeat(C, s, b - C.wb, u, r, v, (int)o.size(), ploidy);
    }

    // what the reads say about the length of a repeat
    TLoc locus(const ChunkData& C, const Tract& T, const std::vector<int>& cover) const {
        const int a = T.s + C.wb, b = T.e + C.wb;
        TLoc L;
        L.u = T.u;
        L.base = unit_code(C.rb.data(), T);
        L.cp = std::min((T.e - T.s) / T.u, KC - 1);
        L.cx = C.flanks(T);
        L.br = branches(a, b);
        L.turns = turns(C, cover, a - 2, b + 2);
        tract_obs(C, md, &ph, T, cover, L.o);
        return L;
    }
    // The law of a repeat knows errors of one strand and places that err more often than others. Changes that only show near the ends of reads, in copies
    // of one molecule or in reads that align only in part are artefacts of a repeat as well as of any other place: their log-odds, len: bases of the
    // change
    static double confined_repeat(const Model& md, const std::vector<ObsR>& o, int len) {
        const auto cf = confined(o, (int)md.span, md.b_stray, md.b_ghot, md.apart, md.lend, md.gside);
        double v = NEG;
        for (int c : {1, 2, 3}) v = lse(v, cf[c] + std::log(md.pi_gap[c]));
        return v + std::log(0.5) - 1.6 * std::log((double)std::max(1, len)) - std::log(2.286);
    }
    // log-chance of the genotype r of a repeat before any read, relative to that of two unchanged copies
    double chance_of(const ChunkData& C, const TR& r, const Tract& T, const std::array<double, 3>& br, int ploidy) const {
        const Branches t(gp, pair_class(T.u, unit_code(C.rb.data(), T)), std::min((T.e - T.s) / T.u, KC - 1), br, ploidy);
        return std::log((t.pair(r.s1, r.s2) + (r.s1 != r.s2 ? t.pair(r.s2, r.s1) : 0.0) + 1e-300) / t.pair(0, 0));
    }
    // pure repeat-length evidence is genotyped in closed form; anything mixed stays with the haplotype engine
    void tract_stage(const ChunkData& C, std::vector<Item>& it, const std::vector<Ev>& el, int ploidy) {
        std::vector<char> used(it.size(), 0);
        std::map<int, std::vector<int>> byT;
        for (size_t i = 0; i < it.size(); ++i)
            if (it[i].kind == 1) {
                int t = C.tract_of(el[it[i].idx]);
                if (t >= 0) byT[t].push_back((int)i);
            }
        for (auto& kv : byT) {
            const Tract& T = C.tr[kv.first];
            int gs = T.s + C.wb, ge = T.e + C.wb;
            if (gs < C.beg - BEYOND - 30 || gs > C.end + BEYOND + 30) continue;
            std::set<int> mine(kv.second.begin(), kv.second.end());
            bool mixed = false;
            // the length of a repeat too long for a window is judged on its own
            for (size_t i = 0; i < it.size() && !mixed; ++i) {
                if (it[i].b < gs - 3) continue;
                if (it[i].a > ge + 3) break;
                if (mine.count((int)i)) continue;
                const Item& x = it[i];
                if (x.kind == 0 ? (x.a >= gs - 3 && x.a < ge + 3 && x.llr > 6 && ge - gs < WMAX - 200) : true) mixed = true;
            }
            if (mixed) continue;
            auto cv = C.covering(gs - 1, ge + 1);
            // left: the change is written with the base before the repeat
            for (int i : kv.second) used[i] = 1;
            solved.insert(kv.first);
            const bool left = T.s > 0;
            if (!here(C, gs - left)) continue;
            const TLoc Q = locus(C, T, cv);
            const auto& o = Q.o;
            if (o.empty()) continue;
            const int cp = (T.e - T.s) / T.u;
            TR r = score_loc(md, gp, Q, ploidy);
            const double cm[2] = {md.context(T.u, C.rb[T.s], Q.cp, Q.cx.data(), false), md.context(T.u, C.rb[T.s], Q.cp, Q.cx.data(), true)};
            if ((!r.s1 && !r.s2) || r.pv < 0.5) continue;
            const auto a = changes(r);
            std::vector<int> v[3];
            std::vector<ObsR> w;
            const int g1 = r.s1 ? 1 + (r.s1 != a[0]) : 0, g2 = r.s2 ? 1 + (r.s2 != a[0]) : 0;
            double same = 0;  // how much better the reads fit two unchanged copies than those of the answer, at a place without effects of its own
            for (auto& x : o)
                if (!x.cens) {
                    double l[3];
                    for (int k = 0; k < 3; ++k) {
                        const int s = k ? a[k - 1] : 0;
                        l[k] = kern(md, x.cls, cp + s, x.qb, x.d - s, false, std::exp(-cm[x.st]));
                    }
                    v[a[1] && l[2] > std::max(l[0], l[1]) ? 2 : l[1] > l[0]].push_back(x.ri);
                    const double b = (1 - x.w) * 0.05, d = std::log((x.w * (a[1] ? std::max(l[1], l[2]) : l[1]) + b) / (x.w * l[0] + b));
                    if (std::fabs(d) >= 1) w.push_back(witness(C.rd[x.ri], gs, ge, d, true, T.u * std::max({0, -a[0], -a[1]})));
                    same += std::log((x.w * l[0] + b) / (x.w * 0.5 * (l[g1] + l[g2]) + b));
                }
            r.doubt(same + confined_repeat(md, w, T.u * std::abs(a[0])) - chance_of(C, r, T, Q.br, ploidy));
            if (r.pv < 0.5) continue;
            write_repeat(C, T.s, T.e, T.u, r, v, (int)o.size(), ploidy);
        }
        std::vector<Item> k;
        for (size_t i = 0; i < it.size(); ++i)
            if (!used[i]) k.push_back(it[i]);
        it.swap(k);
    }
    // pileup of the current chunk; clean heterozygous and homozygous substitutions in its core
    int ploidy_now = 2;
    std::vector<Pile> pl;
    std::vector<std::array<int, 2>> piled;
    int nhet = 0, nhom = 0;
    // everything both calibration and calling need: pileup, candidate substitutions, per-molecule difference counts, smoothed depth, phase
    void prepare(ChunkData& C, std::vector<Item>& it) {
        const int W = C.we - C.wb;
        aged = false;
        settle_errors(C);
        it.clear();
        C.each_covered([&](int p) {
            const Pile& P = pl[p];
            if (!P.n) return;
            int rb = C.rb[p];
            double m = NEG;
            for (int b = 0; b < 4; ++b)
                if (b != rb && P.c[b]) m = std::max(m, std::max((double)P.A[b] + P.R, (double)P.H[b] + P.HR));
            if (m > 2.0) it.push_back({p + C.wb, p + C.wb + 1, 0, -1, m});
        });
        kf.assign(C.nfrag, 0);
        lf.assign(C.nfrag, 0);
        if ((int)cova.size() < W) {
            cova.resize(W);
            rec.resize(W, 0);
        }
        for (auto& x : it)
            if (x.llr > 5) rec[x.a - C.wb] = 1;
        for (auto& r : C.rd)
            for (auto& b : r.m) {
                lf[r.frag] += b.len;
                for (int x = std::max(0, C.wb - b.r), y = std::min(b.len, C.we - b.r), p = b.r - C.wb; x < y; ++x)
                    if (rec[p + x]) {
                        const int q = b.q + x, c = r.s[q];
                        if (c < 4 && r.q[q] >= 10 && !r.shadow(q) && c != C.rb[p + x] && pl[p + x].c[c] >= 3) kf[r.frag] += 1;
                    }
            }
        // depth, smoothed over 200 bases on either side
        for (auto& x : it) rec[x.a - C.wb] = 0;
        std::vector<int> d;
        std::vector<int64_t> sum;
        size_t i = 0;
        for (auto& w : C.on) {
            const int n = w[1] - w[0];
            d.assign(n + 1, 0);
            for (; i < C.rd.size() && std::max(0, C.rd[i].pos - C.wb) < w[1]; ++i) {
                d[std::max(0, C.rd[i].pos - C.wb) - w[0]]++;
                d[std::min(W, C.rd[i].end - C.wb) - w[0]]--;
            }
            int c = 0;
            sum.assign(n + 1, 0);
            for (int p = 0; p < n; ++p) {
                c += d[p];
                sum[p + 1] = sum[p] + c;
            }
            for (int p = 0; p < n; ++p) {
                const int a = std::max(0, p - 200), b = std::min(n, p + 201), m = b - a;
                cova[w[0] + p] = (int)((2 * (sum[b] - sum[a]) + m) / (2 * m));
            }
        }
        ph.clear();
        solved.clear();
        nhet = nhom = 0;
        std::vector<Phaser::Het> hs;
        for (auto& x : it) {
            const Pile& P = pl[x.a - C.wb];
            int rb = C.rb[x.a - C.wb], ab = -1;
            for (int c = 0; c < 4; ++c)
                if (c != rb && (ab < 0 || P.c[c] > P.c[ab])) ab = c;
            bool in = x.a >= C.beg && x.a < C.end;
            if (P.c[ab] >= 4 && P.c[ab] >= 0.85 * P.n && in) ++nhom;
            if (!clean_het(C, P, x.a, rb, ab, 2)) continue;
            if (in) ++nhet;
            hs.push_back({x.a, (uint8_t)rb, (uint8_t)ab});
        }
        if (phasing) {
            ph.H.swap(hs);
            ph.run(C);
        }
    }
    // share of the heterozygous sites at which d reads show either allele twice or more often
    static double both(double d) { return std::max(0.0, 1 - (1 + d) * std::exp2(1 - d)); }
    // How many places of a stretch have each depth, one by one up to 32 reads, then sixteen steps to an octave. A place counts as far as its reads
    // can show a heterozygous site, so that places with a stray read or two do not count, however many they are. seen: number of positions at which
    // the reads can show one
    struct Depth {
        std::array<float, 224> n{};
        std::array<float, 224> raw{};
        double seen = 0, cov = 0;
        static constexpr int NB = 224;
        static double at(double b) { return b <= 32 ? b : 32 * std::exp2((b - 32) / 16); }
        void place(double x, double k) {
            const int bin = x < 32 ? (int)(x + 0.5) : std::min(NB - 1, 32 + (int)std::lround(16 * std::log2(x / 32)));
            n[bin] += (float)(k * both(x));
            raw[bin] += (float)k;
            seen += k * both(x);
            cov += k;
        }
        void add(const Depth& o) {
            for (int b = 0; b < NB; ++b) {
                n[b] += o.n[b];
                raw[b] += o.raw[b];
            }
            seen += o.seen;
            cov += o.cov;
        }
        // of `seen`, what places with less than x reads contribute
        double below(double x) const {
            double w = 0;
            for (int b = 0; b < NB && at(b) < x; ++b) w += n[b];
            return w;
        }
        // of covered bases `cov`, what places with less than x reads contribute
        double cov_below(double x) const {
            double w = 0;
            for (int b = 0; b < NB && at(b) < x; ++b) w += raw[b];
            return w;
        }
        // a place counts by its reads, but never by more than `most`
        double weight(double most) const {
            double w = 0;
            for (int b = 0; b < NB; ++b) w += n[b] * std::min(at(b), most);
            return w;
        }
        double median(double most) const {
            double h = 0.5 * weight(most);
            for (int b = 0; b < NB; ++b) {
                const double w = n[b] * std::min(at(b), most);
                if (w > 0 && h <= w) {
                    const double lo = at(b - 0.5), hi = at(b + 0.5);
                    return lo + (hi - lo) * h / w;
                }
                h -= w;
            }
            return 0;
        }
    };
    // every twentieth place of the part to call
    static Depth core_depth(const ChunkData& C) {
        static thread_local std::vector<double> d;
        Depth D;
        size_t i = 0;
        for (auto& w : C.cov) {
            d.assign(w[1] - w[0] + 1, 0.0);
            for (; i < C.rd.size() && std::max(0, C.rd[i].pos - C.wb) < w[1]; ++i) {
                d[std::max(0, C.rd[i].pos - C.wb) - w[0]] += C.rd[i].w;
                d[std::min(C.we, C.rd[i].end) - C.wb - w[0]] -= C.rd[i].w;
            }
            double x = 0;
            for (int p = w[0]; p < w[1]; ++p) {
                x += d[p - w[0]];
                if (const int k = p + C.wb; k >= C.beg && k < C.end && (k - C.beg) % 20 == 0 && x > 1) D.place(x, 20);
            }
        }
        return D;
    }
    // calibration view of one chunk: substitution sites with their class evidence, substitution calls, repeat observations
    void collect(ChunkData& C, std::vector<TLoc>& out, std::vector<SiteL>& sl, std::vector<SiteL>& gl, Ancestry::Track& tk,
                 std::array<double, NTURN>& tu) {
        // every phased substitution as told by its neighbours
        std::vector<Item> it;
        prepare(C, it);
        open_track(C, tk, C.beg, C.end, 2);
        for (size_t j = 0; j < ph.P.size(); ++j)
            if (ph.bk[j] >= 0)
                for (int t = 0; t < NTURN; ++t) {
                    const auto s = ph.share(ph.P[j], ph.P[j] + 1, ph.bk[j], TURN[t]);
                    tu[t] += std::log(s[ph.ori[j] > 0 ? 0 : 1] / (s[0] + s[1]));
                }
        const int W = C.we - C.wb;
        sites = &sl;
        ploidy_now = 2;
        for (auto& x : it)
            if (x.a >= C.beg && x.a < C.end) {
                const size_t n0 = calls.size(), n1 = sl.size();
                const auto cover = C.covering(x.a, x.a + 1);
                snp_site(C, cover, x.a, 2);
                if (sl.size() > n1) {
                    sl.back().few = few_at(C, cover);
                    if (calls.size() > n0) sl.back().call = (int)n0;
                }
            }
        sites = nullptr;
        gap_sites(C, gl);
        for (auto& T : C.tr) {
            int gs = T.s + C.wb, ge = T.e + C.wb;
            if (gs < C.beg || gs >= C.end || T.s < 8 || T.e + 8 >= W) continue;
            int cp = (T.e - T.s) / T.u;
            if (cp >= KC) continue;
            if (C.rb[T.s] > 3) continue;
            TLoc L = locus(C, T, C.covering(gs - 5, ge + 5));
            if (L.o.size() < 4 || L.o.size() >= 400) continue;
            L.pos = (gs + ge) / 2;
            for (int t = 0; t < NTURN; ++t) {
                const auto z = ph.share(gs, ge, ph.block_at(gs, ge), TURN[t]);
                L.qg[t] = (float)(z[0] / (z[0] + z[1]));
            }
            out.push_back(std::move(L));
        }
    }
    // a substitution that is heterozygous without any help from phase and balanced enough to separate the two copies
    bool clean_het(const ChunkData& C, const Pile& P, int pos, int rb, int ab, int ploidy) {
        double het = P.A[ab] + P.R, hom = P.H[ab] + P.HR;
        int nr = P.c[rb], na = P.c[ab];
        if (nr < 2 || na < 2 || het < 10 || het < hom + 3 || nr + na < 0.9 * P.n || na < 0.22 * (nr + na) || nr < 0.22 * (nr + na)) return false;
        int hb = -1;
        auto* sv = sites;
        sites = nullptr;
        snp_site(C, C.covering(pos, pos + 1), pos, ploidy, false, nullptr, &hb);
        sites = sv;
        return hb == ab;
    }
    // what a base says at every error level, by the weight of its read
    struct Says : std::array<std::array<double, 4>, NEL> {std::array<double,NEL> ref,hom;};
    std::map<double, Says> says;
    const Says& of_weight(double w) {
        const auto x = says.try_emplace(w);
        if (x.second)
            for (int z = 0; z < NEL; ++z) {
                auto& t = x.first->second[z];
                base_ll(w, err_table()[z], t[0], t[1], t[2], t[3]);
                x.first->second.ref[z]=t[0];x.first->second.hom[z]=t[1];
            }
        return x.first->second;
    }
    void pileup(const ChunkData& C) {
        for (auto& w : piled) std::fill(pl.begin() + w[0], pl.begin() + w[1], Pile());
        piled = C.cov;
        if (pl.size() < C.rb.size()) pl.resize(C.rb.size());
        for (auto& r : C.rd)
            if (r.w > 0) {
                const Says& T = of_weight(std::min<double>(r.w, 1 - md.eps_map));
                C.each_base(r, [&](int p, int i) {
                    const int c = r.s[i], rb = C.rb[p];
                    if (r.q[i] < 3 || c > 3 || rb > 3 || r.shadow(i)) return;
                    const auto& t = T[r.z[i]];
                    Pile& P = pl[p];
                    P.n += P.n < 65000;
                    P.c[c] += P.c[c] < 65000;
                    if (c == rb) {
                        P.R += t[0];
                        P.HR += t[1];
                    } else {
                        P.A[c] += t[2];
                        P.H[c] += t[3];
                    }
                });
            }
    }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    __attribute__((target("avx2")))
    static void base_errors_avx2(uint8_t* dst, const uint8_t* sq, const uint8_t* qq, const int16_t* X,
                                 int n, int strand_xor, const int* words, int pitch) {
        const auto three = _mm256_set1_epi32(3), four = _mm256_set1_epi32(4), one = _mm256_set1_epi32(1);
        const auto strand = _mm256_set1_epi32(strand_xor), vpitch = _mm256_set1_epi32(pitch);
        const auto mask255 = _mm256_set1_epi32(255);
        int j = 0;
        for (; j + 8 <= n; j += 8) {
            const auto c = _mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(sq + j)));
            const auto q = _mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(qq + j)));
            const auto f = _mm256_cvtepi16_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(X + j)));
            const auto valid = _mm256_and_si256(_mm256_cmpgt_epi32(four, c), _mm256_cmpgt_epi32(f, _mm256_set1_epi32(-1)));
            const auto g = _mm256_xor_si256(c, strand);
            const auto key = _mm256_and_si256(valid, _mm256_add_epi32(one, _mm256_add_epi32(_mm256_slli_epi32(f, 2), g)));
            const auto term = _mm256_add_epi32(_mm256_mullo_epi32(key, vpitch), _mm256_srli_epi32(q, 2));
            auto lev = _mm256_i32gather_epi32(words, term, 4);
            lev = _mm256_and_si256(_mm256_srlv_epi32(lev, _mm256_slli_epi32(_mm256_and_si256(q, three), 3)), mask255);
            const auto old = _mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(dst + j)));
            const auto out = _mm256_blendv_epi8(old, lev, valid);
            const auto a = _mm_packus_epi32(_mm256_castsi256_si128(out), _mm256_extracti128_si256(out, 1));
            _mm_storel_epi64(reinterpret_cast<__m128i*>(dst + j), _mm_packus_epi16(a, a));
        }
        for (; j < n; ++j) {
            const int k = X[j], c = sq[j];
            if (k < 0 || c > 3) continue;
            const int key = 1 + (k << 2) + (c ^ strand_xor);
            const int q = qq[j];
            const uint32_t w = std::bit_cast<uint32_t>(words[key * pitch + (q >> 2)]);
            dst[j] = uint8_t((w >> (8 * (q & 3))) & 255u);
        }
    }
#endif
    // error level of every base: calibrated quality times the factor of its sequence context
    void base_errors(ChunkData& C) {
        static constexpr int PITCH = (94 + 3) / 4;
        uint8_t lv[94];
        float lq[94];
        auto level = [](double e) { return (float)(-40 * std::log10(e / 0.75)); };
        for (int q = 0; q < 94; ++q) {
            lv[q] = err_level(md.eq[q]);
            lq[q] = level(md.eq[q]) + 0.5f;
        }
        const bool cx = !md.cx5.empty();
        std::vector<float> lc;
        std::vector<int> words;
        if (cx) {
            lc.resize(md.cx5.size());
            for (size_t k = 0; k < lc.size(); ++k) lc[k] = (float)(-40 * std::log10(std::max(1e-12, (double)md.cx5[k])));
            C.fives(fw, rv);
            words.resize((md.cx5.size() + 1) * PITCH);
            for (int t = 0; t < PITCH; ++t) {
                uint32_t w = 0;
                for (int q = 4 * t; q < std::min(94, 4 * t + 4); ++q) w |= uint32_t(lv[q]) << (8 * (q & 3));
                words[t] = std::bit_cast<int>(w);
            }
            for (size_t i = 0; i < lc.size(); ++i) {
                const float d = lc[i];
                for (int t = 0; t < PITCH; ++t) {
                    uint32_t w = 0;
                    for (int q = 4 * t; q < std::min(94, 4 * t + 4); ++q)
                        w |= uint32_t((uint8_t)std::clamp(lq[q] + d, 0.f, 255.f)) << (8 * (q & 3));
                    words[(i + 1) * PITCH + t] = std::bit_cast<int>(w);
                }
            }
        }
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        const bool use_avx2 = cx && __builtin_cpu_supports("avx2");
#endif
        zstore.clear();
        for (auto& r : C.rd) {
            const int n = (int)r.q.size();
            r.z = zstore.take<uint8_t>(n);
            for (int i = 0; i < n; ++i) r.z[i] = lv[r.q[i]];
            if (!cx) continue;
            const auto& X = r.rev ? rv : fw;
            const int sx = r.rev ? 3 : 0;
            for (auto& b : r.m) {
                const int xa = std::max(0, C.wb - b.r), xe = std::min(b.len, C.we - b.r);
                if (xa >= xe) continue;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
                if (use_avx2 && xe - xa >= 8) {
                    base_errors_avx2(r.z.data() + b.q + xa, r.s.data() + b.q + xa, r.q.data() + b.q + xa,
                                     X.data() + b.r + xa - C.wb, xe - xa, sx, words.data(), PITCH);
                    continue;
                }
#endif
                for (int x = xa; x < xe; ++x) {
                    const int p = b.r + x - C.wb, i = b.q + x, k = X[p], c = r.s[i];
                    if (k < 0 || c > 3) continue;
                    r.z[i] = (uint8_t)std::clamp(lq[r.q[i]] + lc[(size_t)k * 4 + (c ^ sx)], 0.f, 255.f);
                }
            }
        }
    }
    // the errors of one molecule as seen from each of its bases: lam = expected, ew = probability that a mismatch is an error and not a variant of
    // the sample; both 0 where the base says nothing
    struct Trace {
        std::vector<float> lam, ew, S, M;
    };
    // least: smallest number of reads at a position that says something
    void trace(const ChunkData& C, const Rd& r, Trace& t, int least = 0) const {
        const int n = (int)r.s.size();
        t.lam.assign(n, 0.f);
        t.ew.assign(n, 0.f);
        const double lp = std::log(md.pi_snp / 3);
        const auto& ER = err_table();
        C.each_base(r, [&](int p, int i) {
            const int c = r.s[i], rb = C.rb[p];
            if (r.q[i] < 3 || c > 3 || rb > 3 || r.shadow(i) || pl[p].n < least) return;
            t.lam[i] = (float)ER[r.z[i]];
            if (c != rb) {
                const Pile& P = pl[p];
                const double m = std::max((double)P.A[c] + P.R, (double)P.H[c] + P.HR) + lp;
                t.ew[i] = (float)(1 / (1 + std::exp(std::clamp(m, -40.0, 40.0))));
                if (P.c[c] == 0) t.ew[i] = 0;
            }
        });
    }
    // errors (S) and expected errors (M) around every base but not of the base itself, weighted by exp(-distance / tau)
    static void around(Trace& t, double tau) {
        const int n = (int)t.lam.size();
        const float d = (float)std::exp(-1.0 / tau);
        t.S.assign(n, 0.f);
        t.M.assign(n, 0.f);
        float s = 0, m = 0;
        for (int i = 0; i < n; ++i) {
            t.S[i] = s;
            t.M[i] = m;
            s = (s + t.ew[i]) * d;
            m = (m + t.lam[i]) * d;
        }
        s = m = 0;
        for (int i = n - 1; i >= 0; --i) {
            t.S[i] += s;
            t.M[i] += m;
            s = (s + t.ew[i]) * d;
            m = (m + t.lam[i]) * d;
        }
    }
    // everything known about the error probability of each base, then the pileup it implies
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    struct IncidenceBits {
        int ref,query;
        uint64_t known,equal;
    };
    struct Incidence {
        std::vector<IncidenceBits> words;
        std::vector<size_t> begin;
        // Bit j denotes the pair (p+j,q+j). Only valid letters have
        // bits. Word boundaries never change membership or ordering.
        __attribute__((target("avx512f,avx512bw,avx512vl,avx2"))) void place(const ChunkData& C) {
            words.clear();begin.clear();begin.reserve(C.rd.size()+1);
            const auto three=_mm512_set1_epi8(3),one=_mm512_set1_epi8(1);
            for(const auto& r:C.rd) {
                begin.push_back(words.size());
                for(const auto& b:r.m){
                    int x=std::max({0,C.wb-b.r,r.qb-b.q});
                    const int last=std::min({b.len,C.we-b.r,r.qe-b.q});
                    while(x<last){
                        const int count=std::min(last-x,64),p=b.r+x-C.wb,q=b.q+x;
                        const uint64_t active=~uint64_t{}>>(64-count);
                        auto u=_mm512_maskz_loadu_epi8(active,r.s.data()+q);
                        auto v=_mm512_maskz_loadu_epi8(active,C.rb.data()+p);
                        auto w=_mm512_maskz_loadu_epi8(active,r.q.data()+q);
                        uint64_t live=_mm512_cmple_epu8_mask(_mm512_max_epu8(u,v),three)&
                                      _mm512_cmpge_epu8_mask(w,three);
                        if(!r.fl.empty())live&=~_mm512_test_epi8_mask(_mm512_maskz_loadu_epi8(active,r.fl.data()+q),one);
                        if(live)words.push_back({p,q,live,live&_mm512_cmpeq_epi8_mask(u,v)});
                        x+=count;
                    }
                }
            }
            begin.push_back(words.size());
        }
    };
    // A pile's three reference statistics are mutable at nearly every
    // position. Place neighboring positions next to one another. Updates
    // to the other three letters are sparse. No addition ever crosses a
    // lane: each float accumulator sees the same double in read order.
    struct Plane {
        std::vector<float> R,H;
        std::vector<uint16_t> covered;
        void clear(const ChunkData& C) {
            if(C.rb.size()+32>R.size()) {
                R.resize(C.rb.size()+32);H.resize(R.size());covered.resize(R.size());
            }
            for(auto [i,j]:C.cov){
                std::fill(R.begin()+i,R.begin()+j,0.f);
                std::fill(H.begin()+i,H.begin()+j,0.f);
                std::fill(covered.begin()+i,covered.begin()+j,0);
            }
        }
        __attribute__((target("avx512f,avx512bw,avx512vl,avx2"))) inline __attribute__((always_inline)) void add(int p,const uint8_t* z,
                                           uint64_t mask,const Says& T) {
            auto plus=_mm512_set1_epi16(1);
            for(int j=0;j<64&&mask>>j;j+=32) {
                auto* loc=covered.data()+p+j;
                auto n=_mm512_loadu_si512(loc);
                _mm512_storeu_si512(loc,_mm512_mask_adds_epu16(n,mask>>j,n,plus));
            }
            while(mask){
                const int j=std::countr_zero(mask)&~7;
                __mmask8 a=mask>>j;
                const auto key=_mm256_cvtepu8_epi32(_mm_maskz_loadu_epi8(a,z+j));
                const auto ref=_mm512_i32gather_pd(key,T.ref.data(),8);
                const auto hom=_mm512_i32gather_pd(key,T.hom.data(),8);
                auto* r=R.data()+p+j;auto* h=H.data()+p+j;
                auto r1=_mm512_add_pd(_mm512_cvtps_pd(_mm256_loadu_ps(r)),ref);
                auto h1=_mm512_add_pd(_mm512_cvtps_pd(_mm256_loadu_ps(h)),hom);
                _mm256_mask_storeu_ps(r,a,_mm512_cvtpd_ps(r1));
                _mm256_mask_storeu_ps(h,a,_mm512_cvtpd_ps(h1));
                mask&=~(uint64_t(255)<<j);
            }
        }
    };
    __attribute__((target("avx512f,avx512bw,avx512vl,avx2"))) void column_pile(const ChunkData& C,const Incidence& tape,Plane& dense) {
        for(auto& w:piled)std::fill(pl.begin()+w[0],pl.begin()+w[1],Pile());
        piled=C.cov;
        if(pl.size()<C.rb.size())pl.resize(C.rb.size());
        dense.clear(C);
        for(size_t i=0;i<C.rd.size();++i) {
            const auto& r=C.rd[i];if(!(r.w>0))continue;
            const auto& T=of_weight(std::min<double>(r.w,1-md.eps_map));
            for(size_t t=tape.begin[i];t<tape.begin[i+1];++t){
                const auto& a=tape.words[t];
                dense.add(a.ref,r.z.data()+a.query,a.equal,T);
                uint64_t others=a.known&~a.equal;
                while(others){
                    int j=std::countr_zero(others);others&=others-1;
                    int q=a.query+j,c=r.s[q];
                    auto& P=pl[a.ref+j];const auto& v=T[r.z[q]];
                    P.c[c]+=P.c[c]<65000;
                    P.A[c]+=v[2];P.H[c]+=v[3];
                }
            }
        }
        // min(K,sum n) = min(K,sum min(K,n)). A counter saturating at
        // the hardware limit before this projection gives the same sum.
        C.each_covered([&](int p){
            auto& P=pl[p];P.R=dense.R[p];P.HR=dense.H[p];
            if(C.rb[p]<4)P.c[C.rb[p]]=std::min<int>(65000,dense.covered[p]);
            P.n=uint16_t(std::min(65000,P.c[0]+P.c[1]+P.c[2]+P.c[3]));
        });
    }
    // Transpose eight independent timelines. The high byte of each
    // code selects its null (unobserved) or calibrated expectation;
    // the low byte is the original level, even for shadowed bases.
    struct ErrorFront {
        std::vector<uint8_t> live,flat;
        std::vector<uint16_t> code;
        std::vector<float> signal,S,M;
        std::array<float,2*NEL> expectation{};
        ErrorFront(){for(int i=0;i<NEL;++i)expectation[NEL+i]=float(err_table()[i]);}
        __attribute__((target("avx512f,avx512bw,avx512vl,avx2"))) inline __attribute__((always_inline)) static void transpose(__m128i (&v)[8]){
            __m128i a[8],b[8];
            for(int j=0;j<8;j+=2){a[j]=_mm_unpacklo_epi16(v[j],v[j+1]);a[j+1]=_mm_unpackhi_epi16(v[j],v[j+1]);}
            for(int j:{0,4})for(int i=0;i<2;++i){
                b[j+2*i]=_mm_unpacklo_epi32(a[j+i],a[j+i+2]);
                b[j+2*i+1]=_mm_unpackhi_epi32(a[j+i],a[j+i+2]);
            }
            for(int j=0;j<4;++j){
                v[2*j]=_mm_unpacklo_epi64(b[j],b[j+4]);
                v[2*j+1]=_mm_unpackhi_epi64(b[j],b[j+4]);
            }
        }
        __attribute__((target("avx512f,avx512bw,avx512vl,avx2"))) void update(const ChunkData& C,const Model& md,const Incidence& tape,
                           const std::vector<Pile>& pl,const size_t* ids,int count) {
            static_assert(NEL==256);
            size_t n=0;
            for(int lane=0;lane<count;++lane)n=std::max(n,C.rd[ids[lane]].z.size());
            if(!n)return;
            size_t h=(n+7)&~size_t(7),all=8*h;
            code.resize(all);flat.resize(all);S.resize(all);M.resize(all);
            signal.assign(all,0.f);live.assign(all,0);
            const double lp=std::log(md.pi_snp/3);
            const auto one=_mm512_set1_epi8(1);
            for(int a=0;a<count;++a){
                auto i=ids[a];const auto& r=C.rd[i];
                for(size_t t=tape.begin[i];t<tape.begin[i+1];++t){
                    const auto& v=tape.words[t];
                    _mm512_mask_storeu_epi8(live.data()+a*h+v.query,v.known,one);
                    uint64_t bits=v.known&~v.equal;
                    while(bits){
                        const int j=std::countr_zero(bits);bits&=bits-1;
                        const int q=v.query+j,b=r.s[q];const auto& P=pl[v.ref+j];
                        const double p=std::max(double(P.A[b])+P.R,double(P.H[b])+P.HR)+lp;
                        signal[size_t(q)*8+a]=P.c[b]?float(1/(1+std::exp(std::clamp(p,-40.,40.)))):0.f;
                    }
                }
            }
            const auto decay=_mm256_set1_ps(float(std::exp(-1./md.th_tau)));
            auto s=_mm256_setzero_ps(),m=s;
            for(size_t top=0;top<h;top+=8){
                __m128i x[8];
                for(int a=0;a<8;++a){
                    x[a]=_mm_setzero_si128();
                    if(a>=count)continue;
                    auto z=C.rd[ids[a]].z;
                    if(top>=z.size())continue;
                    auto mask=(1U<<std::min<size_t>(z.size()-top,8))-1;
                    auto raw=_mm_maskz_loadu_epi8(mask,z.data()+top);
                    auto use=_mm_loadl_epi64(reinterpret_cast<const __m128i*>(live.data()+a*h+top));
                    x[a]=_mm_unpacklo_epi8(raw,use);
                }
                transpose(x);
                for(int a=0;a<8;++a){
                    const size_t i=(top+a)*8;
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(code.data()+i),x[a]);
                    _mm_storel_epi64(reinterpret_cast<__m128i*>(flat.data()+i),_mm_cvtepi16_epi8(x[a]));
                    auto lam=_mm256_i32gather_ps(expectation.data(),_mm256_cvtepu16_epi32(x[a]),4);
                    _mm256_storeu_ps(S.data()+i,s);_mm256_storeu_ps(M.data()+i,m);
                    s=_mm256_mul_ps(_mm256_add_ps(s,_mm256_loadu_ps(signal.data()+i)),decay);
                    m=_mm256_mul_ps(_mm256_add_ps(m,lam),decay);
                }
            }
            s=m=_mm256_setzero_ps();
            for(size_t j=h;j--;){
                size_t i=8*j;
                const auto key=_mm_loadu_si128(reinterpret_cast<const __m128i*>(code.data()+i));
                auto lam=_mm256_i32gather_ps(expectation.data(),_mm256_cvtepu16_epi32(key),4);
                _mm256_storeu_ps(S.data()+i,_mm256_add_ps(_mm256_loadu_ps(S.data()+i),s));
                _mm256_storeu_ps(M.data()+i,_mm256_add_ps(_mm256_loadu_ps(M.data()+i),m));
                s=_mm256_mul_ps(_mm256_add_ps(s,_mm256_loadu_ps(signal.data()+i)),decay);
                m=_mm256_mul_ps(_mm256_add_ps(m,lam),decay);
            }
            // Calling the common vector leveler on the concatenated
            // positions does not introduce a dependence between them.
            for(size_t i=0;i<all;){
                const auto end=std::min<size_t>(all-i,std::numeric_limits<int>::max()/8*8);
                loops().relevel(flat.data()+i,S.data()+i,M.data()+i,int(end),float(md.th_k),float(md.th_b));
                i+=end;
            }
            for(size_t top=0;top<h;top+=8){
                __m128i x[8];
                for(int a=0;a<8;++a)x[a]=_mm_cvtepu8_epi16(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(flat.data()+(top+a)*8)));
                transpose(x);
                for(int a=0;a<count;++a){
                    auto z=C.rd[ids[a]].z;if(top>=z.size())continue;
                    auto mask=(1U<<std::min<size_t>(z.size()-top,8))-1;
                    _mm_mask_storeu_epi8(z.data()+top,mask,_mm_cvtepi16_epi8(x[a]));
                }
            }
        }
    };
    void condition(ChunkData& C,const Incidence& tape) {
        struct Queue {size_t index[8];int n=0;};
        std::array<Queue,1+std::numeric_limits<size_t>::digits> shape;
        ErrorFront block;
        for(size_t i=0;i<C.rd.size();++i){
            auto& q=shape[std::bit_width(C.rd[i].z.size())];
            q.index[q.n++]=i;
            if(q.n==8){block.update(C,md,tape,pl,q.index,q.n);q.n=0;}
        }
        for(auto& q:shape)if(q.n)block.update(C,md,tape,pl,q.index,q.n);
    }
#endif
    void settle_errors(ChunkData& C) {
        base_errors(C);
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
        if(__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx2")){
            Incidence tape;tape.place(C);
            Plane dense;
            column_pile(C,tape,dense);
            if(md.th_k>1e8)return;
            condition(C,tape);
            column_pile(C,tape,dense);
            return;
        }
#endif
        pileup(C);
        if (md.th_k > 1e8) return;
        Trace t;
        for (auto& r : C.rd) {
            trace(C, r, t);
            around(t, md.th_tau);
            loops().relevel(r.z.data(), t.S.data(), t.M.data(), (int)r.z.size(), (float)md.th_k, (float)md.th_b);
        }
        pileup(C);
    }
    // The changes that a call stands for, each without the bases that it shares with the reference
    static std::vector<Ev> changes_in(const Call& c) {
        std::vector<Ev> v;
        for (auto& a : c.alt) {
            size_t r = c.ref.size(), q = a.size(), k = 0;
            while (r && q && c.ref[r - 1] == a[q - 1]) --r, --q;
            while (k < r && k < q && c.ref[k] == a[k]) ++k;
            v.push_back({c.pos + (int)k, (int)(r - k), a.substr(k, q - k)});
        }
        return v;
    }
    // Calls that touch are judged once more together: a repeat judged on its own, a single site and a window can each have taken the same difference
    // of the reads for a change of their own, none knowing of the others. by: who made each call
    void agree(const ChunkData& C, std::vector<int> by, int ploidy) {
        struct At {
            int a, b;
            size_t i;
            std::vector<Ev> ev;
            bool len;
        };
        std::vector<At> v;
        std::vector<char> gone(calls.size(), 0);
        std::vector<Call> more;
        for (size_t i = 0; i < calls.size(); ++i) {
            At x{1 << 30, 0, i, changes_in(calls[i]), false};
            for (auto& e : x.ev) {
                x.a = std::min(x.a, e.pos);
                x.b = std::max(x.b, e.rl && !e.alt.empty() ? e.pos + e.rl : std::max(e.pos + e.rl, right_ext(C.ref, C.wb, e)));
                x.len |= !e.snp();
            }
            v.push_back(std::move(x));
        }
        std::sort(v.begin(), v.end(), [](const At& x, const At& y) { return x.a != y.a ? x.a < y.a : x.b != y.b ? x.b < y.b : x.i < y.i; });
        auto judge = [&](auto&& self, size_t i, size_t j) -> void {
            if (j - i < 2) return;
            std::set<Ev> all;
            bool len = false, two = false;
            for (size_t k = i; k < j; ++k) {
                all.insert(v[k].ev.begin(), v[k].ev.end());
                len |= v[k].len;
                two |= by[v[k].i] != by[v[i].i];
            }
            if (!len || !two) return;
            if (all.size() > 5) {  // too many for every combination: cut where the gap is widest, in the middle if several are
                size_t at = i + 1;
                int wide = -(1 << 30), mid = 1 << 30, e = v[i].b;
                for (size_t k = i + 1; k < j; e = std::max(e, v[k].b), ++k) {
                    const int g = v[k].a - e, m = std::abs((int)(2 * k) - (int)(i + j));
                    if (g > wide || (g == wide && m < mid)) {
                        wide = g;
                        mid = m;
                        at = k;
                    }
                }
                self(self, i, at);
                self(self, at, j);
                return;
            }
            int a = v[i].a, b = v[i].b;
            for (size_t k = i; k < j; ++k) b = std::max(b, v[k].b);
            if (b - a > WMAX) return;
            std::vector<Call> was;
            was.swap(calls);
            window(C, C.covering(a - 5, b + 5), a, b, {all.begin(), all.end()}, ploidy, TOGETHER);
            std::vector<Call> now;
            now.swap(calls);
            calls.swap(was);
            if (now.empty()) return;
            std::set<Ev> left;
            for (auto& c : now)
                for (auto& e : changes_in(c)) left.insert(e);
            if (std::includes(left.begin(), left.end(), all.begin(), all.end())) return;
            for (size_t k = i; k < j; ++k) gone[v[k].i] = 1;
            for (auto& c : now) more.push_back(std::move(c));
        };
        for (size_t i = 0, j; i < v.size(); i = j) {
            int e = v[i].b;
            for (j = i + 1; j < v.size() && v[j].a - e <= 10; ++j) e = std::max(e, v[j].b);
            judge(judge, i, j);
        }
        std::vector<Call> k;
        for (size_t i = 0; i < gone.size(); ++i)
            if (!gone[i]) k.push_back(std::move(calls[i]));
        for (auto& c : more) k.push_back(std::move(c));
        calls.swap(k);
    }
    std::set<int> solved;  // tracts of this chunk that the closed-form genotyper has taken
    std::map<int, std::array<int, 2>> alike;  // and those that have not changed by their own law, although reads show it: start and end
    std::set<Ev> likely;   // insertions and deletions that the reads of this chunk show more often than the machine alone would make them
    // log Bayes factor of "any share of the reads shows it" against "the machine makes it with chance p in a read": k of n reads show it
    static double any_share(double k, double n, double p) { return lbeta(k + 1, n - k + 1) - k * std::log(p) - (n - k) * std::log1p(-p); }
    // Can this change of single reads be more than an error? Only such changes make up haplotypes
    bool plausible(const ChunkData& C, const Ev& e) const {
        if (e.snp()) {
            const Pile& P = pl[e.pos - C.wb];
            const int c = b2i(e.alt[0]);
            if (c > 3 || !P.c[c]) return false;
            const double k = P.c[c], n = P.n;
            return std::max({(double)P.A[c] + P.R, (double)P.H[c] + P.HR, lbeta(k + 1, n - k + 1) + P.H[c]}) + std::log(md.pi_snp / 3) > -6;
        }
        return (e.rl && !e.alt.empty()) || likely.count(e);
    }
    void run(ChunkData& C, int ploidy) {
        const int W = C.we - C.wb;
        std::vector<Item> it;
        std::vector<Ev> elist;
        prepare(C, it);
        if (age) look(C, it, ploidy);
        ploidy_now = ploidy;
        // where reads begin and end
        Changes evs;
        std::map<int, int> clipL, clipR;
        std::vector<int> from, to, from2[2], to2[2];
        auto upto = [](const std::vector<int>& v, int x) { return (int)(std::upper_bound(v.begin(), v.end(), x) - v.begin()); };
        for (int i = 0; i < (int)C.rd.size(); ++i) {
            const Rd& r = C.rd[i];
            if (r.w <= 0) continue;
            from.push_back(std::max(0, r.pos - C.wb));
            to.push_back(std::clamp(r.end - C.wb, 0, W));
            from2[r.rev].push_back(from.back());
            to2[r.rev].push_back(to.back());
            changes_of(C, i, evs);
            auto good = [&](int a, int b) {
                double s = 0;
                for (int k = a; k < b; ++k) s += r.q[k];
                return b > a && s / (b - a) >= 18;
            };
            if (r.w >= 0.99) {
                if (r.lclip >= 10 && good(r.qb, r.lclip)) clipL[r.pos]++;
                if (r.rclip >= 10 && good(r.qe - r.rclip, r.qe)) clipR[r.end]++;
            }
        }
        for (auto* v : {&from, &to, &from2[0], &from2[1], &to2[0], &to2[1]}) std::sort(v->begin(), v->end());
        auto spanning = [&](int a, int b) {
            int x = std::clamp(a - 4 - C.wb, 0, W), y = std::clamp(b + 3 - C.wb, 0, W);
            return std::max(0, upto(from, x) - upto(to, y));
        };
        // indel evidence: (a) length changes of one repeat tract pooled over its reads, (b) one recurrent event, (c) large indels pooled over
        // placement jitter
        {
            std::vector<std::pair<Ev, std::vector<int>>> L(evs.begin(), evs.end());
            std::vector<int> re(L.size()), tof(L.size(), -1);
            auto test = [&](double k, int n, double e) {
                e = std::clamp(e, 1e-6, 0.97);
                n = std::max(n, (int)std::ceil(k));
                double het = ploidy == 1 ? NEG : k * std::log(0.5 / e + 0.5) + (n - k) * std::log(0.5 + 0.5 * e),
                       hom = k * std::log(0.97 / e) + (n - k) * std::log(0.03 / (1 - e));
                return std::max(het, hom);
            };
            auto wt = [&](const std::vector<int>& v) {
                double k = 0;
                for (int y : v) k += C.rd[y].w;
                return k;
            };
            auto push = [&](const Ev& e, int a, int b, double llr) {
                it.push_back({std::min(a, e.pos), std::max({b, right_ext(C.ref, C.wb, e), e.pos + e.rl}), 1, (int)elist.size(), llr});
                elist.push_back(e);
            };
            likely.clear();
            alike.clear();
            std::map<int, std::vector<size_t>> byT;
            std::vector<size_t> big;
            for (size_t i = 0; i < L.size(); ++i) {
                const Ev& e = L[i].first;
                re[i] = right_ext(C.ref, C.wb, e);
                int t = C.tract_of(e), len = e.rl ? e.rl : (int)e.alt.size();
                if (t >= 0) {
                    tof[i] = t;
                    byT[t].push_back(i);
                }
                if (len >= 5 && (t < 0 || len > TG * C.tr[t].u)) big.push_back(i);
            }
            for (auto& kv : byT) {
                const Tract& T = C.tr[kv.first];
                int a = T.s + C.wb, b = T.e + C.wb, c = std::min(KC - 1, (T.e - T.s) / T.u), sc = slip_class(T.u, unit_code(C.rb.data(), T));
                double k = 0;
                for (size_t x : kv.second) k += wt(L[x].second);
                double llr = test(k, spanning(a, b), 1 - 0.5 * (stay(md, sc, c) + stay(md, slip_class(T.u, unit_code(C.rb.data(), T), true), c)));
                if (llr + std::log(md.pi_rep[sc][c]) > -6 && llr > -3) {
                    // Whether a repeat has changed is for its own law to say, which knows about its site and how alike its reads are; a window judges
                    // what stands around it. It is changed if that is more likely than not, and every length that this law leaves possible is tried,
                    // also one that no alignment has written: where two repeats meet, an aligner may give the gain of one to the other
                    const TLoc Q = locus(C, T, C.covering(a - 1, b + 1));
                    if (Q.o.empty()) continue;
                    const TR R = score_loc(md, gp, Q, ploidy);
                    if (R.pv < 0.5) {
                        alike[kv.first] = {a, b};
                        continue;
                    }
                    const auto each = R.each();
                    for (int d = -TG; d <= TG; ++d) {
                        if (!d || each[d + TG] < sigm(-6)) continue;
                        Ev e{a, d < 0 ? -d * T.u : 0, ""};
                        for (int x = 0; x < d * T.u; ++x) e.alt.push_back(i2b(C.rb[T.s + x % T.u]));
                        left_norm(C.ref, C.wb, e, C.wb + 1);
                        push(e, a, b, llr);
                        likely.insert(e);
                    }
                }
            }
            for (size_t i = 0; i < L.size(); ++i)
                if (tof[i] < 0) {
                    const Ev& e = L[i].first;
                    int len = e.rl ? e.rl : (int)e.alt.size();
                    double llr;
                    if (md.words.known()) {
                        // by strand, against what the machine makes of this very place
                        const auto p = machine(C, e)[0];
                        double het = 0, hom = 0, any = 0;
                        Two k{0, 0}, m{0, 0};
                        for (int y : L[i].second) k[C.rd[y].rev] += C.rd[y].w;
                        const int x = std::clamp(e.pos - 4 - C.wb, 0, W), y = std::clamp(re[i] + 3 - C.wb, 0, W);
                        for (int z = 0; z < 2; ++z) {
                            const double r = std::clamp(p[z], 1e-6, 0.8), n = std::max(k[z], (double)(upto(from2[z], x) - upto(to2[z], y)));
                            het += k[z] * std::log(0.5 / r + 0.5) + (n - k[z]) * std::log(0.5 + 0.5 * r);
                            hom += k[z] * std::log(std::max(1.0, 0.97 / r)) + (n - k[z]) * std::log(0.03 / (1 - r));
                            m[z] = n;
                            if (n > 0) any += any_share(k[z], n, r);
                        }
                        llr = ploidy == 1 ? hom : std::max(het, hom);
                        if (std::max(llr, any) + std::log(md.pi_indel) > -6) likely.insert(e);
                    } else llr = test(wt(L[i].second), spanning(e.pos, re[i]), md.go_base * std::pow(md.ge, len - 1) * (re[i] - e.pos + 1));
                    if (llr + std::log(md.pi_indel) > -6) push(e, e.pos, re[i], llr);
                }
            for (size_t i = 0; i < big.size();) {
                size_t j = i;
                int a = L[big[i]].first.pos, b = re[big[i]];
                double k = 0;
                while (j < big.size() && L[big[j]].first.pos <= b + 10) {
                    b = std::max(b, re[big[j]]);
                    k += wt(L[big[j]].second);
                    ++j;
                }
                double r = md.go_base * std::pow(md.ge, 4.0) * (b - a + 10);
                // a repeat that has changed by more than its own law covers: how often does the machine itself show that?
                for (size_t x = i; x < j; ++x)
                    if (const int t = tof[big[x]]; t >= 0) {
                        const Tract& T = C.tr[t];
                        const int c = std::min(KC - 1, (T.e - T.s) / T.u);
                        for (bool z : {false, true}) {
                            const auto& p = md.shown[slip_class(T.u, unit_code(C.rb.data(), T), z)][c][NQB / 2];
                            double s = 0;
                            for (int n = 0; n < KC + KD; ++n)
                                if (std::abs(n - c) > TG && (n < c) == (L[big[x]].first.rl > 0)) s += p[n];
                            r = std::max(r, s);
                        }
                    }
                double llr = test(k, spanning(a, b), r);
                if (llr + std::log(md.pi_indel) > -6)
                    for (size_t x = i; x < j; ++x) {
                        push(L[big[x]].first, a, b, llr);
                        likely.insert(L[big[x]].first);
                    }
                i = j;
            }
        }
        for (auto* cm : {&clipL, &clipR})
            for (auto& kv : *cm) {
                const int at = std::clamp(kv.first - C.wb - (cm == &clipR ? 1 : 0), 0, W - 1), n = upto(from, at) - upto(to, at);
                double k = kv.second;
                if (k < 2 && n > 12) continue;
                double e = 2e-3;
                double het = k * std::log(0.5 / e) + (n - k) * std::log(0.5);
                if (het > 0) it.push_back({kv.first - 1, kv.first + 1, 2, -1, het});
            }
        auto covering = [&](int a, int b) { return C.covering(a, b); };
        auto by_a = [](const Item& x, const Item& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; };
        std::sort(it.begin(), it.end(), by_a);
        {
            std::vector<Item> keep;
            for (auto& x : it) {
                if (x.kind == 0) {
                    auto cv = covering(x.a, x.a + 1);
                    int ab = -1;
                    if (snp_site(C, cv, x.a, ploidy, false, &ab) < 0 && ab >= 0) {
                        // One change can often be written in two ways, as a gap before a new base or behind it, say, and the reads of either strand may
                        // prefer different ones. So a base that most of its reads show beside the same change of length is not judged by itself
                        std::vector<int> with;
                        for (int y : cv) {
                            int rp;
                            const int q = q_ge(C.rd[y], x.a, rp);
                            if (q >= 0 && rp == x.a && C.rd[y].s[q] == ab) with.push_back(y);
                        }
                        const bool beside = std::any_of(it.begin(), it.end(), [&](const Item& g) {
                            if (g.kind != 1 || g.a > x.a + 10 || g.b < x.a - 10) return false;
                            const auto v = evs.find(elist[g.idx]);
                            auto has = [&](int y) { return v != evs.end() && std::binary_search(v->second.begin(), v->second.end(), y); };
                            return 2 * std::count_if(with.begin(), with.end(), has) > (long)with.size();
                        });
                        if (beside) {
                            keep.push_back(x);
                            continue;
                        }
                        for (int y : cv) {
                            Rd& r = C.rd[y];
                            int rp;
                            int q = q_ge(r, x.a, rp);
                            if (q >= 0 && rp == x.a && r.s[q] == ab) {
                                r.q[q] = 0;
                                r.s[q] = 4;
                            }
                        }
                        continue;
                    }
                }
                keep.push_back(x);
            }
            it.swap(keep);
        }
        // by: who made a call, the number of the window or, for repeats and single sites, a number of its own
        tract_stage(C, it, elist, ploidy);
        std::vector<int> by;
        auto made = [&](int window) {
            while (by.size() < calls.size()) by.push_back(window < 0 ? -1 - (int)by.size() : window);
        };
        made(-1);
        // active regions: neighbouring evidence is solved jointly; regions whose candidate haplotypes reach into each other are merged first
        std::vector<Reg> R;
        // changes that can be written over more than WMAX bases show very long repeats. All length changes in there of at least half a unit are
        // theirs; what else lies in them stands on its own
        lone.clear();
        for (auto& x : it)
            if (x.kind == 1 && x.b - x.a > WMAX) {
                const Ev& c = elist[x.idx];
                const int a = c.pos, b = std::max(c.pos + c.rl, right_ext(C.ref, C.wb, c)), u = std::abs((int)c.alt.size() - c.rl);
                if (b - a <= WMAX) continue;
                if (lone.empty() || a > lone.back().b) lone.push_back({a, b, u});
                else {
                    auto& g = lone.back();
                    g.a = std::min(g.a, a);
                    g.b = std::max(g.b, b);
                    g.unit = std::min(g.unit, u);
                }
            }
        if (!lone.empty()) {
            std::vector<Item> k;
            for (auto& x : it) {
                if (x.kind == 1) {
                    const Ev& c = elist[x.idx];
                    if (of_long(c)) continue;
                    if (x.b - x.a > WMAX) {
                        x.a = c.pos;
                        x.b = std::max(c.pos + c.rl, right_ext(C.ref, C.wb, c));
                    }
                }
                k.push_back(x);
            }
            it.swap(k);
            std::sort(it.begin(), it.end(), by_a);
        }
        // a run of evidence longer than 400 bases is cut at its widest gap (the most central one if several are equally wide), again and again
        auto cut = [&](auto&& self, size_t i, size_t j) -> void {
            int b = it[i].b, mid = 0;
            size_t at = j;
            int wide = -1;
            for (size_t k = i; k < j; ++k) b = std::max(b, it[k].b);
            if (b - it[i].a > 400)
                for (int e = it[i].b, k = (int)i + 1; k < (int)j; e = std::max(e, it[k].b), ++k) {
                    const int gap = it[k].a - e, m = std::abs(it[k].a + e - it[i].a - b);
                    if (gap >= 0 && (gap > wide || (gap == wide && m < mid))) {
                        wide = gap;
                        mid = m;
                        at = k;
                    }
                }
            if (at < j) {
                self(self, i, at);
                self(self, at, j);
                return;
            }
            bool ns = j - i >= 3;
            for (size_t k = i; k < j; ++k) ns |= it[k].kind != 0;
            R.push_back({i, j, it[i].a, b, ns});
        };
        for (size_t i = 0; i < it.size();) {
            size_t j = i + 1;
            for (int e = it[i].b; j < it.size() && it[j].a - e <= 10; ++j) e = std::max(e, it[j].b);
            cut(cut, i, j);
            i = j;
        }
        auto events_of = [&](const Reg& g) {
            std::vector<Ev> act;
            for (size_t x = g.i; x < g.j; ++x) {
                if (it[x].kind == 1) act.push_back(elist[it[x].idx]);
                else if (it[x].kind == 0) {
                    int p = it[x].a - C.wb;
                    for (int c = 0; c < 4; ++c)
                        if (c != C.rb[p] && pl[p].c[c] >= 2) act.push_back({it[x].a, 1, std::string(1, i2b(c))});
                }
            }
            return act;
        };
        std::vector<Reg> M;
        std::vector<Plan> plans;
        for (auto& g : R) {
            Reg h = g;
            Plan plan;
            if (g.ns && g.b >= C.beg - 1000 && g.a <= C.end + 1000) window(C, covering(g.a - 5, g.b + 5), h.a, h.b, events_of(g), ploidy, PROBE, &plan);
            while (!M.empty() && h.a <= M.back().b && (M.back().ns || h.ns) && std::max(h.b, M.back().b) - std::min(h.a, M.back().a) <= WMAX) {
                h.a = std::min(h.a, M.back().a);
                h.b = std::max(h.b, M.back().b);
                h.i = M.back().i;
                h.ns = true;
                M.pop_back();
                plans.pop_back();
            }
            if (h.i != g.i || h.a != g.a || h.b != g.b) plan = {};
            M.push_back(h);
            plans.push_back(std::move(plan));
        }
        regs.swap(M);
        for (own = 0; own < (int)regs.size(); ++own) {
            const Reg& g = regs[own];
            if (g.b < C.beg - BEYOND || g.a > C.end + BEYOND) continue;
            // where evidence overlaps without a gap over more than WMAX bases, reads of many places have piled up: no two haplotypes explain them,
            // and only the substitutions are judged, one by one
            if (!g.ns || g.b - g.a > WMAX) {
                for (size_t x = g.i; x < g.j; ++x)
                    if (it[x].kind == 0 && here(C, it[x].a)) snp_site(C, covering(it[x].a, it[x].a + 1), it[x].a, ploidy);
                made(-1);
            } else {
                int a = g.a, b = g.b;
                window(C, covering(a - 5, b + 5), a, b, events_of(g), ploidy, SOLVE, &plans[own]);
                made(own);
            }
        }
        own = -1;
        for (auto& g : lone) long_repeat(C, g.a, g.b, g.unit, ploidy);
        made(-1);
        agree(C, by, ploidy);
        calls.erase(std::remove_if(calls.begin(), calls.end(), [&](const Call& c) { return c.pos < C.beg || c.pos >= C.end; }), calls.end());
    }
};
}  // namespace hap
