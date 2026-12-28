#pragma once
// Small variants of a family: what the haplotype engine has called for the proband and its parents together (hap::collect_germline), as lines of the
// multi-sample VCF. Structural variants, and what only an assembly shows, are added by trio_joint.hpp
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include "hap/hapengine.hpp"

namespace chiasm::kin {

// The class of a genotype of the proband by its origin. from: +1 if the alleles are written as father | mother in the order (g1, g0), -1 in the order (g0,
// g1), 0 if it cannot be told
struct Heritage {
    std::string name;
    int from = 0;
};
// c, m, f: calls of the proband, its mother and its father (null: not given)
inline Heritage heritage(const hap::Call& c, const hap::Call* m, const hap::Call* f) {
    auto told = [](const hap::Call* p) { return p && p->g0 >= 0; };
    auto has = [&](int a) { return (told(m) && (m->g0 == a || m->g1 == a)) || (told(f) && (f->g0 == a || f->g1 == a)); };
    if (c.g0 < 0) return {};
    const auto& [turn, born] = c.descent;
    if (born > 0) {
        for (int x : {c.g0, c.g1})
            if (x && !has(x)) return {"DE_NOVO"};
        return {"MENDELIAN_VIOLATION"};
    }
    if (!c.g0 && !c.g1) return {"UNTRANSMITTED"};
    // the likelier way counts if it is so by ten to one
    const int from = c.g0 == c.g1 && c.ploidy == 2 ? 0 : (turn >= std::log(10.0)) - (turn <= -std::log(10.0));
    if (c.ploidy == 1) return {from > 0 ? "MATERNAL" : from < 0 ? "PATERNAL" : "BOTH"};
    return {c.g0 || !from ? "BOTH" : from > 0 ? "PATERNAL" : "MATERNAL", from};
}

struct Line {
    int64_t pos;
    size_t start;
};
// the lines of one contig, in order
struct Lines {
    std::vector<Line> at;
    std::string text;
};
struct Counts {
    int snp = 0, mnv = 0, indel = 0, both_evidence = 0, reads_only = 0;
    std::map<std::string, int> heritage;
};

// A place as a line of the VCF. r: the calls of the proband, its mother, its father (absent: null); in_assembly: does the assembly of the proband
// have allele k as well, on its first (1), second (2) or both haplotypes (3)? binned: its first haplotype is that of the father. Empty if no call
// of anybody passes
inline std::string line(const std::string& chrom, const hap::Call& c, const hap::Call* m, const hap::Call* f, const std::vector<int>& in_assembly, bool binned,
                        Counts& n) {
    std::vector<const hap::Call*> who{&c};
    if (m) who.push_back(m);
    if (f) who.push_back(f);
    double qual = 0;
    bool pass = false, any_assembly = false, doubt = false;
    for (auto* p : who)
        if (p->g0 > 0 || p->g1 > 0) {
            if (hap::call_filter(*p) == "PASS") pass = true, qual = std::max(qual, p->qual);
            else doubt = true;
        }
    if (!pass) return {};
    // Keep the genomic size partition clean: alleles >= 50 bp belong to the SV stage (VT=SV), not VT=INDEL
    if (std::all_of(c.alt.begin(), c.alt.end(), [&](const auto& a) { return std::abs(static_cast<int>(a.size()) - static_cast<int>(c.ref.size())) >= hap::Frame::structural; })) return {};
    bool single = c.ref.size() == 1, longer = false;
    for (auto& a : c.alt) {
        single &= a.size() == 1;
        longer |= a.size() != c.ref.size();
    }
    for (int k : in_assembly) any_assembly |= k > 0;
    ++(single ? n.snp : longer ? n.indel : n.mnv);
    ++(any_assembly ? n.both_evidence : n.reads_only);
    Heritage h = heritage(c, m, f);
    if (!h.name.empty()) ++n.heritage[h.name];
    if (!h.from && binned && c.g0 != c.g1) {
        auto on = [&](int g) { return g ? in_assembly[g - 1] : 0; };
        const int a = on(c.g0), b = on(c.g1);
        if (a == 1 || b == 2) h.from = -1;
        if (a == 2 || b == 1) h.from = h.from ? 0 : 1;
    }
    std::ostringstream o;
    o << std::fixed << std::setprecision(1) << chrom << '\t' << c.pos + 1 << "\t.\t" << c.ref << '\t';
    for (size_t k = 0; k < c.alt.size(); ++k) o << (k ? "," : "") << c.alt[k];
    o << '\t' << std::clamp(qual, 0.0, 999.0) << "\tPASS\tVT=" << (single ? "SNP" : longer ? "INDEL" : "MNV")
      << ";EVIDENCE=" << (any_assembly ? "ASM+READ" : "READ");
    if (!h.name.empty()) o << ";INHERITANCE=" << h.name;
    if (h.name == "DE_NOVO") o << ";DNQ=" << std::min(990.0, hap::lse(0, c.descent.born) * 10 / std::log(10.0));
    const bool phased = c.ploidy == 2 && c.g0 >= 0 && (h.from || c.g0 == c.g1), block = phased && c.g1 > 0;
    o << "\tGT:GQ:DP:AD:PL" << (doubt ? ":FT" : "") << (block ? ":PS" : "");
    for (auto* p : who) {
        o << '\t';
        if (p->g0 < 0) o << (p->ploidy == 1 ? "." : "./.");
        else if (p->ploidy == 1) o << p->g1;
        else if (p == &c && phased) o << (h.from > 0 ? c.g1 : c.g0) << '|' << (h.from > 0 ? c.g0 : c.g1);
        else o << p->g0 << '/' << p->g1;
        o << ':' << std::clamp((int)p->gq, 0, 99) << ':' << std::max(0, p->dp) << ':';
        if (p->ad.empty()) o << '.';
        for (size_t k = 0; k < p->ad.size(); ++k) o << (k ? "," : "") << p->ad[k];
        o << ':';
        if (p->pl.empty()) o << '.';
        for (size_t k = 0; k < p->pl.size(); ++k) o << (k ? "," : "") << p->pl[k];
        if (doubt) {
            std::string t = p->g1 > 0 ? hap::call_filter(*p) : "PASS";
            o << ':' << t;
        }
        if (block) o << ':' << (p == &c ? "1" : ".");
    }
    o << '\n';
    return o.str();
}
}  // namespace chiasm::kin
