#pragma once
#include "hap/hapframe.hpp"
#include <cerrno>
#include <filesystem>
#include <limits>
#include <system_error>
#include <unistd.h>

namespace chiasm {
// All likelihoods, from an aliased k-mer to a long split alignment, see
// reads in the same reference frame. A file-specific coordinate enters
// only at indexed I/O and on the way out to VCF.
using Axis = hap::Frame;

inline std::string read_ref(faidx_t* fa, const std::string& name, int64_t lo, int64_t hi, Axis axis) {
    auto s = Axis::fetch(fa, name.c_str(), axis.start(lo, hi), axis.stop(lo, hi));
    if (axis.flip) std::reverse(s.begin(), s.end());
    for (auto& x : s) {
        const int k = hap::b2i(x);
        x = hap::i2b(axis.flip ? Axis::comp(k) : k);
    }
    return s;
}

class ReadRange {
    struct Destroy {
        void operator()(bam1_t* p) const { bam_destroy1(p); }
    };
    using Row = std::unique_ptr<bam1_t, Destroy>;
    struct Owned {
        hts_pos_t pos;
        Row row;
    };
    std::vector<Owned> rows;
    size_t next_row = 0;
    hts_idx_t* index;
    int tid;
    int64_t begin, stop, cursor;
    Axis axis;

    // A mapped mate is described by its start, not its end. In an
    // alignment with MC this is exact, including clips and deletions.
    static int64_t mate_span(const bam1_t* b) {
        uint8_t* mc = bam_aux_get(b, "MC");
        if (!mc || *mc != 'Z') return 0;
        const char* s = bam_aux2Z(mc);
        int64_t span = 0, n = 0;
        for (; *s; ++s) {
            if (*s >= '0' && *s <= '9') {
                n = 10 * n + *s - '0';
                if (n > INT32_MAX) return 0;
            } else {
                if (!n) return 0;
                switch (*s) {
                    case 'M': case 'D': case 'N': case '=': case 'X':
                        span += n;
                        if (span > INT32_MAX) return 0;
                        break;
                    case 'I': case 'S': case 'H': case 'P':
                        break;
                    default:
                        return 0;
                }
                n = 0;
            }
        }
        return n ? 0 : span;
    }
    static unsigned complement(unsigned x) {
        return ((x & 1) << 3) | ((x & 2) << 1) | ((x & 4) >> 1) | ((x & 8) >> 3);
    }
    // MC is optional. A primary span is known iff all opposite primaries
    // at its stated start with this exact name agree. A page describes
    // observations, never the assumption that two names can occur once.
    struct Partners {
        const Axis::Source& source;
        std::array<std::pair<int, std::shared_ptr<const hap::Endpoints::Page>>, 2> pages;
        explicit Partners(const Axis::Source& s) : source(s) {}
        // Thread-local reused HTS handle keyed by (bam, ref): avoids reloading .bai/.crai per chunk!
        static hap::Files& tls_file(const std::string& bam, const std::string& ref) {
            struct Handle { std::string bam, ref; std::unique_ptr<hap::Files> f; };
            thread_local Handle h;
            if (!h.f || h.bam != bam || h.ref != ref) {
                auto nf = std::make_unique<hap::Files>();
                nf->open(bam, ref);
                h = {bam, ref, std::move(nf)};
            }
            return *h.f;
        }
        int64_t span(const bam1_t* b) {
            const auto& c = b->core;
            const int64_t number = c.mpos / Axis::block;
            auto& slot = pages[size_t(number) % pages.size()];
            if (!slot.second || slot.first != c.mtid || slot.second->number != number) {
                slot.first = c.mtid;
                slot.second = source.endpoints->get(c.mtid, number, [&](hap::Endpoints::Page& data) {
                    auto& file = tls_file(source.bam, source.ref);
                    const int64_t a = number * Axis::block;
                    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
                        sam_itr_queryi(file.idx, c.mtid, a, a + Axis::block), &hts_itr_destroy);
                    Row other(bam_init1());
                    if (!it || !other) throw std::runtime_error("Cannot read primary mate location");
                    int ret;
                    while ((ret = sam_itr_next(file.fp, it.get(), other.get())) >= 0) {
                        const auto& x = other->core;
                        if (x.pos < a || x.pos >= a + Axis::block || !(x.flag & BAM_FPAIRED) ||
                            (x.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY))) continue;
                        data.add(x.pos, bam_endpos(other.get()) - x.pos,
                                 x.flag & (BAM_FREAD1 | BAM_FREAD2), bam_get_qname(other.get()));
                    }
                    if (ret < -1) throw std::runtime_error("Truncated interval at primary mate location");
                });
            }
            return slot.second->span(c.mpos, c.flag & (BAM_FREAD1 | BAM_FREAD2), bam_get_qname(b));
        }
    };
    std::unique_ptr<Partners> partners;
    void place_mate(bam1_t* b) {
        auto& c=b->core;
        if (!(c.flag&BAM_FPAIRED) || c.mtid!=tid || c.mpos<0) return;
        if (c.flag&BAM_FMUNMAP) {
            c.mpos=axis.start(c.pos,bam_endpos(b));
            return;
        }
        auto span=mate_span(b);
        if (!span) {
            if (!axis.source) throw std::logic_error("Missing alignment source for mate");
            if (!partners) partners=std::make_unique<Partners>(*axis.source);
            span=partners->span(b);
        }
        // Both coordinates are needed for a point in this chart. A mate
        // missing from the file, or one with ambiguous primary spans, has
        // no measured interval in either orientation. Keep the end itself.
        if (!span) c.mpos=-1;
        else if (axis.flip) c.mpos=axis.length-c.mpos-span;
        if (axis.flip) c.flag ^= BAM_FMREVERSE;
    }
    void reflect(bam1_t* b) {
        auto& c=b->core;
        const int64_t right=bam_endpos(b);
        place_mate(b);
        c.pos = axis.length - right;
        if (c.flag & BAM_FUNMAP) return;
        c.flag ^= BAM_FREVERSE;
        if (c.mtid == tid) c.isize = -c.isize;
        auto* cg = bam_get_cigar(b);
        std::reverse(cg, cg + c.n_cigar);
        auto* q = bam_get_qual(b);
        std::reverse(q, q + c.l_qseq);
        auto* s = bam_get_seq(b);
        for (int i = 0, j = c.l_qseq - 1; i <= j; ++i, --j) {
            const auto a = complement(bam_seqi(s, i)), b0 = complement(bam_seqi(s, j));
            bam_set_seqi(s, i, b0);
            bam_set_seqi(s, j, a);
        }
    }
    static bool content_less(const Owned& x, const Owned& y) {
        if (x.pos != y.pos) return x.pos < y.pos;
        const bam1_t* a = x.row.get();
        const bam1_t* b = y.row.get();
        auto key = [](const bam1_core_t& c) {
            return std::tuple(c.flag & ~(BAM_FREAD1 | BAM_FREAD2), c.qual, c.l_qseq,
                              c.n_cigar, c.mtid == c.tid, c.isize, c.mtid == c.tid ? c.mpos : -1);
        };
        if (key(a->core) != key(b->core)) return key(a->core) < key(b->core);
        if (int cmp = std::memcmp(bam_get_cigar(a), bam_get_cigar(b), 4 * size_t(a->core.n_cigar))) return cmp < 0;
        auto n = a->core.l_qseq;
        if (int cmp = std::memcmp(bam_get_seq(a), bam_get_seq(b), n / 2)) return cmp < 0;
        if ((n & 1) && bam_seqi(bam_get_seq(a), n-1) != bam_seqi(bam_get_seq(b), n-1))
            return bam_seqi(bam_get_seq(a), n-1) < bam_seqi(bam_get_seq(b), n-1);
        return std::memcmp(bam_get_qual(a), bam_get_qual(b), n) < 0;
    }
    using Iter = std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)>;
    Iter forward{nullptr, &hts_itr_destroy};
    Row ahead;
    int64_t slab = Axis::block;

    // A coordinate-sorted file is already in traversal order unless the
    // contig was reflected. Sorting one group of equal starts suffices.
    void tie_group(samFile* fp) {
        if (!forward) {
            forward.reset(sam_itr_queryi(index,tid,begin,stop));
            if (!forward) throw std::runtime_error("Could not open indexed alignment interval");
        }
        rows.clear();
        next_row = 0;
        if (ahead) rows.push_back({ahead->core.pos, std::move(ahead)});
        for (;;) {
            auto b = acquire();
            int ret = sam_itr_next(fp,forward.get(),b.get());
            if (ret < -1) throw std::runtime_error("Incomplete alignment interval");
            if (ret < 0) {
                cursor = stop;
                break;
            }
            place_mate(b.get());
            if (!rows.empty() && b->core.pos != rows.front().pos) {
                ahead = std::move(b);
                break;
            }
            rows.push_back({b->core.pos, std::move(b)});
        }
        if (rows.size() > 1) std::stable_sort(rows.begin(),rows.end(),content_less);
    }
    Row spare;
    Row acquire() {
        if (!spare) spare.reset(bam_init1());
        if (!spare) throw std::bad_alloc();
        return std::move(spare);
    }
    // The reference coordinate after reflection depends on bam_endpos(),
    // not the order of starts in the file. Keep the exact input (including
    // the auxiliary field) in a byte stream and sort only offsets. Memory
    // for decoded rows is then determined by one group of tied starts.
    class Payload {
        static constexpr size_t buffer = 64U << 20; // in-RAM slab budget before optional spill
        int fd = -1;
        off_t written = 0;
        std::vector<uint8_t> tail, staging;
        static void error(const char* what) {
            const int code = errno;
            throw std::system_error(code, std::generic_category(), what);
        }
        void move_bytes(uint8_t* data, size_t n, off_t at, bool save) {
            while (n) {
                const size_t count = std::min(n, size_t(std::numeric_limits<ssize_t>::max()));
                const ssize_t got = save ? ::pwrite(fd, data, count, at) : ::pread(fd, data, count, at);
                if (got < 0 && errno == EINTR) continue;
                if (got < 0) error("Alignment buffer I/O");
                if (!got) throw std::runtime_error("Short alignment buffer I/O");
                at += got;
                data += got;
                n -= size_t(got);
            }
        }
        void flush() {
            if (fd < 0) {
                auto name = (std::filesystem::temp_directory_path() / "align-XXXXXX").string();
                fd = ::mkstemp(name.data());
                if (fd < 0) error("Cannot open temporary alignment buffer");
                if (::unlink(name.c_str()) < 0) error("Cannot unlink temporary alignment buffer");
            }
            move_bytes(tail.data(), tail.size(), written, true);
            written += tail.size();
            tail.clear();
        }
        static constexpr size_t prefix = sizeof(bam1_core_t) + sizeof(bam1_t::id);
    public:
        Payload() = default;
        Payload(const Payload&) = delete;
        Payload& operator=(const Payload&) = delete;
        ~Payload() { if (fd >= 0) ::close(fd); }
        void reset() { tail.clear(); written = 0; }
        off_t put(const bam1_t& b) {
            if (b.l_data < 0) throw std::runtime_error("Negative alignment size");
            const size_t n = prefix + size_t(b.l_data);
            if (!tail.empty() && tail.size() + n > buffer) flush();
            const off_t start = written + off_t(tail.size());
            if (uintmax_t(n) > uintmax_t(std::numeric_limits<off_t>::max()-start))
                throw std::overflow_error("Alignment data exceeds file offset range");
            const size_t p = tail.size();
            tail.resize(p+n);
            auto* ptr = tail.data() + p;
            std::memcpy(ptr, &b.core, sizeof(b.core));
            std::memcpy(ptr+sizeof(b.core), &b.id, sizeof(b.id));
            if (b.l_data) std::memcpy(ptr+prefix, b.data, b.l_data);
            return start;
        }
        void get(off_t start, int bytes, bam1_t* dest) {
            const size_t n = prefix + size_t(bytes);
            uint8_t* ptr;
            if (start >= written) {
                ptr = tail.data() + size_t(start-written);
            } else {
                if (staging.size() < n) staging.resize(n);
                ptr = staging.data();
                move_bytes(ptr, n, start, false);
            }
            bam1_t view{};
            std::memcpy(&view.core, ptr, sizeof(view.core));
            std::memcpy(&view.id, ptr+sizeof(view.core), sizeof(view.id));
            view.data = ptr + prefix;
            view.m_data = view.l_data = bytes;
            if (!bam_copy1(dest, &view)) throw std::bad_alloc();
            dest->id = view.id;
        }
    } payload;
    struct Address { int64_t pos; off_t offset; int length; };
    std::vector<Address> order;
    size_t head = 0;

    void materialize() {
        rows.clear();
        next_row = 0;
        const auto pos = order[head].pos;
        do {
            const auto& a = order[head++];
            auto b = acquire();
            payload.get(a.offset, a.length, b.get());
            reflect(b.get());
            rows.push_back({pos, std::move(b)});
        } while (head != order.size() && order[head].pos == pos);
        if (rows.size() > 1) std::stable_sort(rows.begin(), rows.end(), content_less);
    }
    void fill(samFile* fp) {
        if (!axis.flip) return tie_group(fp);
        // Reflection sorts ends instead of starts. Consume the reversed
        // order in slabs as wide as the finest ordinary BAM index bins,
        // growing them to accommodate long reads. This affects only I/O.
        const int64_t last = std::min(stop,cursor+slab);
        slab = Axis::block;
        Iter it(sam_itr_queryi(index, tid, axis.start(cursor, last), axis.stop(cursor, last)), &hts_itr_destroy);
        if (!it) throw std::runtime_error("Could not open indexed alignment interval");
        rows.clear();
        next_row = 0;
        payload.reset();
        order.clear();
        head = 0;
        for (;;) {
            auto b = acquire();
            int ret = sam_itr_next(fp, it.get(), b.get());
            if (ret < -1) throw std::runtime_error("Incomplete alignment interval");
            if (ret < 0) break;
            const auto& c = b->core;
            const int64_t pos = axis.length - bam_endpos(b.get());
            slab = std::max<int64_t>(slab,c.l_qseq);
            if (cursor != begin && pos < cursor) continue;
            order.push_back({pos, payload.put(*b), b->l_data});
            spare = std::move(b);
        }
        std::sort(order.begin(), order.end(), [](auto a, auto b) {
            return std::tie(a.pos,a.offset) < std::tie(b.pos,b.offset);
        });
        cursor = last;
    }
public:
    ReadRange(hts_idx_t* i, int t, int64_t a, int64_t b, Axis f)
        : index(i), tid(t), begin(a), stop(b), cursor(a), axis(f) {}
    int next(samFile* fp, bam1_t* b) {
        while (next_row == rows.size()) {
            if (head != order.size()) { materialize(); continue; }
            if (cursor >= stop) return -1;
            fill(fp);
        }
        auto& p = rows[next_row++].row;
        std::swap(*b, *p);
        spare = std::move(p);
        return 0;
    }
};
}  // namespace chiasm
