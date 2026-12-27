#pragma once
#include "hapcall.hpp"
#include "hapends.hpp"

namespace hap {
struct Files {
    // length of a contig as far as both the reads' file and the reference know it; 0: not in the reference
    int length(int t) const {
        return faidx_has_seq(fai, hdr->target_name[t]) ? (int)std::min<int64_t>(hdr->target_len[t], faidx_seq_len(fai, hdr->target_name[t])) : 0;
    }
    samFile* fp = nullptr;
    bam_hdr_t* hdr = nullptr;
    hts_idx_t* idx = nullptr;
    faidx_t* fai = nullptr;
    void open(const std::string& bam, const std::string& ref) {
        fp = sam_open(bam.c_str(), "r");
        if (!fp) throw std::runtime_error("cannot open " + bam);
        hts_set_fai_filename(fp, ref.c_str());
        hdr = sam_hdr_read(fp);
        if (!hdr) throw std::runtime_error("cannot read the header of " + bam);
        idx = sam_index_load(fp, bam.c_str());
        if (!idx) throw std::runtime_error("no index for " + bam);
        fai = fai_load(ref.c_str());
        if (!fai) throw std::runtime_error("no fasta index for " + ref);
    }
    ~Files() {
        if (idx) hts_idx_destroy(idx);
        if (hdr) bam_hdr_destroy(hdr);
        if (fp) sam_close(fp);
        if (fai) fai_destroy(fai);
    }
};

// Coordinates are intervals between bases. An entire alignment, its mate,
// the calibration grid and all assembly contexts use the same frame. Only
// indexed reads at the input boundary and VCF records at output are in
// file coordinates. The orientation is a property of the data, not a
// choice between two inferences.
struct Frame {
    int length = 0;
    bool flip = false;
    struct Source {
        std::string bam,ref;
        std::shared_ptr<Endpoints> endpoints=std::make_shared<Endpoints>();
    };
    std::shared_ptr<const Source> source{};
    int start(int b, int e) const { return flip ? length - e : b; }
    int stop(int b, int e) const { return flip ? length - b : e; }
    static int comp(int x) { return x < 4 ? 3 - x : 4; }
    static constexpr int block = 1 << 14;  // reference I/O in tiles, not an inference window
    static std::string fetch(faidx_t* fai, const char* name, int b, int e) {
        int n = 0;
        std::unique_ptr<char, decltype(&std::free)> s(faidx_fetch_seq(fai, name, b, e - 1, &n), &std::free);
        if (!s || n != e - b) throw std::runtime_error(std::string("Incomplete reference: ") + name);
        return {s.get(), static_cast<size_t>(n)};
    }
    // The sequence/structural boundary is an output contract. An allele
    // may move to an earlier VCF anchor across an arbitrarily long tandem
    // repeat, but the length it changes by is a period of that repeat.
    // For each possible period, continue to the first differing base.
    // Looking one period past the reporting edge also includes right
    // padding when the indel was observed just beyond that edge.
    static constexpr int structural = 50;
    int tail(faidx_t* fai, const char* name, int last) const {
        if (last >= length) return length;
        int hi = last;
        for (int step = 1; step < structural; ++step) {
            int p = last + std::min(step, length - last);
            while (p < length) {
                const int n = std::min(block, length - p);
                const auto s = fetch(fai, name, p - step, p + n);
                int j = 0;
                while (j < n && b2i(s[j]) == b2i(s[step + j])) ++j;
                p += j;
                if (j != n) break;
            }
            hi = std::max(hi, p);
            if (hi == length) break;
        }
        return hi;
    }
    // Count the directions in which a gap can move one base without
    // changing either aligned symbol. For a deletion compare the two
    // exposed reference bases; for an insertion compare the read. A
    // reflection interchanges right and left. Include all primary
    // alignments, including those with no usable SNP observations.
    static int64_t direction(faidx_t* fai, const char* name, int length,
                             samFile* fp, hts_idx_t* idx, int tid, int first, int last, bool right) {
        const int lo=right?length-last:first, hi=right?length-first:last;
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(sam_itr_queryi(idx,tid,lo,hi), &hts_itr_destroy);
        std::unique_ptr<bam1_t, decltype(&bam_destroy1)> b(bam_init1(), &bam_destroy1);
        if (!it || !b) throw std::runtime_error("Could not read gap placements");
        std::array<std::string,2> pages;
        int at[2]{-1,-1};
        auto ref=[&](int64_t p){
            const int page = int(p / block), slot = page % 2;
            if (page != at[slot]) {
                const int first = page*block;
                pages[slot] = fetch(fai,name,first,first+std::min(block,length-first));
                at[slot] = page;
            }
            return int(seq_nt16_table[static_cast<unsigned char>(pages[slot][p % block])]);
        };
        auto both=[](uint32_t c){ return bam_cigar_type(bam_cigar_op(c))==3 && bam_cigar_oplen(c)>0; };
        int64_t sum=0;
        int ret;
        while ((ret=sam_itr_next(fp,it.get(),b.get()))>=0) {
            const auto& r=b->core;
            if (r.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
            const auto middle=r.pos+bam_endpos(b.get())-1;
            const auto center=length-1LL;
            if ((middle>center)!=right) continue;
            const auto twice=right?2*center-middle:middle;
            if(twice<2LL*first || twice>=2LL*last) continue;
            const auto* ops=bam_get_cigar(b.get());
            const auto* seq=bam_get_seq(b.get());
            int64_t p=r.pos,q=0;
            for (uint32_t j=0;j<r.n_cigar;++j) {
                const int op=bam_cigar_op(ops[j]), w=bam_cigar_oplen(ops[j]);
                if (j && j+1<r.n_cigar && (op==BAM_CINS || op==BAM_CDEL) && both(ops[j-1]) && both(ops[j+1])) {
                    if (op==BAM_CINS) {
                        if (q>0 && q+w<r.l_qseq)
                            sum += (bam_seqi(seq,q)==bam_seqi(seq,q+w)) - (bam_seqi(seq,q-1)==bam_seqi(seq,q+w-1));
                    } else if (p>0 && p+w<length) {
                        sum += (ref(p)==ref(p+w)) - (ref(p-1)==ref(p+w-1));
                    }
                }
                if (bam_cigar_type(op)&1) q+=w;
                if (bam_cigar_type(op)&2) p+=w;
            }
        }
        if (ret < -1) throw std::runtime_error("Incomplete alignment orientation scan");
        return sum;
    }
    // When gap placement is neutral, compare a reference to its reverse complement, starting with its
    // outer pair. Neither coordinate order nor case is evidence.
    static Frame neutral(faidx_t* fai, const char* name, int length, samFile* fp, hts_idx_t* idx, int tid) {
        for (int i = 0, n; i < (length + 1LL) / 2; i += n) {
            n = std::min(block, int((length + 1LL) / 2) - i);
            const auto l = fetch(fai, name, i, i + n), r = fetch(fai, name, length - i - n, length - i);
            for (int j = 0; j < n; ++j) {
                const int a = b2i(l[j]), b = comp(b2i(r[n - 1 - j]));
                if (a != b) return {length, b < a};
            }
        }
        // A palindromic reference alone has no direction. Compare the
        // multisets of molecule placements, using the sequence in instrument
        // order as a last key. A true reflection symmetry supplies no sign.
        std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(sam_itr_queryi(idx, tid, 0, length), &hts_itr_destroy);
        std::unique_ptr<bam1_t, decltype(&bam_destroy1)> b(bam_init1(), &bam_destroy1);
        if (!it || !b) throw std::runtime_error("Could not read alignment orientation");
        using Key = std::tuple<int, int, bool, uint8_t, std::string>;
        std::map<Key, int64_t> delta;
        int ret;
        while ((ret = sam_itr_next(fp, it.get(), b.get())) >= 0) {
            const auto& c = b->core;
            if ((c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FDUP | BAM_FQCFAIL)) || !c.l_qseq) continue;
            const int lo = c.pos, hi = bam_endpos(b.get());
            const bool rev = bam_is_rev(b.get());
            std::string key;
            const auto* seq = bam_get_seq(b.get());
            const auto* qual = bam_get_qual(b.get());
            for (int j = 0; j < c.l_qseq; ++j) {
                const int k = rev ? c.l_qseq - j - 1 : j;
                const int x = NT16_4[bam_seqi(seq, k)];
                key += char(rev ? comp(x) : x);
                key += char(qual[k]);
            }
            const uint32_t* cg = bam_get_cigar(b.get());
            for (uint32_t j = 0; j < c.n_cigar; ++j) {
                const uint32_t w = cg[rev ? c.n_cigar - 1 - j : j];
                char buf[4];
                std::memcpy(buf, &w, 4);
                key.append(buf, 4);
            }
            ++delta[{lo, hi, rev, c.qual, key}];
            --delta[{length - hi, length - lo, !rev, c.qual, key}];
        }
        if (ret < -1) throw std::runtime_error("Incomplete palindromic contig");
        for (const auto& [key, d] : delta)
            if (d) return {length, d < 0};
        return {length, false};
    }
};

struct OutputFrame {
    int tid = -1, begin = 0;
    std::string ref;
    char base(int p, int contig, Frame frame, faidx_t* fai, const char* name) {
        if (tid != contig || p < begin || p - begin >= (int)ref.size()) {
            tid = contig;
            begin = p / Frame::block * Frame::block;
            const int end = begin + std::min(frame.length - begin, Frame::block);
            ref = Frame::fetch(fai, name, frame.start(begin, end), frame.stop(begin, end));
            if (frame.flip) {
                std::reverse(ref.begin(), ref.end());
                for (char& x : ref) x = i2b(Frame::comp(b2i(x)));
            }
        }
        return i2b(b2i(ref[p - begin]));
    }
    // A simple allele in the inference frame carries its left VCF
    // anchor. In the reflected genome this becomes *right* padding.
    // Shift a joint allele by s bases iff all its extended strings
    // (the strings prefixed by the reference) share the last s symbols.
    // The next edit on each fitted copy is an additional exact boundary:
    // shifting through it would change the composed haplotype.
    void restore(Call& c, const Frame& frame, faidx_t* fai, const char* name) {
        if (!frame.flip) return;
        c.pos = frame.length - c.pos - int(c.ref.size());
        c.ref = revc(c.ref);
        for (auto& a : c.alt) a = revc(a);
        std::swap(c.ft.s0_alt, c.ft.s1_alt);
        std::swap(c.ft.s0_alt2, c.ft.s1_alt2);
        const bool padded = c.ref.size() == 1 || std::any_of(c.alt.begin(), c.alt.end(), [](const auto& a) { return a.size() == 1; });
        if (!padded || !c.pos) return;
        const Frame file{frame.length,false};
        const int floor=int(std::max<int64_t>(0,int64_t(frame.length)-int64_t(c.successor)-1));
        auto letter = [&](const std::string& a,int offset) {
            const auto j=int(a.size())-offset;
            return j>=0 ? a[j] : base(c.pos+j,c.tid,file,fai,name);
        };
        int n=0;
        while (c.pos-n>floor) {
            const auto x=letter(c.ref,n+1);
            if (n && x=='N') break;
            if (!std::all_of(c.alt.begin(),c.alt.end(),[&](const auto& a){return letter(a,n+1)==x;})) break;
            ++n;
        }
        if (!n) return;
        c.pos-=n;
        auto rotate = [&](std::string& s) {
            const int w=std::min(n,int(s.size()));
            std::string prefix(w,'N');
            for(int j=0;j<w;++j) prefix[j]=base(c.pos+j,c.tid,file,fai,name);
            s=prefix+s.substr(0,s.size()-w);
        };
        rotate(c.ref);
        for (auto& a:c.alt) rotate(a);
    }
};
}  // namespace hap
