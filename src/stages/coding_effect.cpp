// fsf coding-effect: drop-in for FusionAnnotator util/fusion_to_coding_region_effect.pl with
// FusionCodingEffect.pm (FusionAnnotator b261840), default mode (first result per fusion).
//
// For each fusion it tries every pair of left and right coding sequences (from prot_info), cuts
// them at the breakpoints, joins the parts, translates the result, calls it INFRAME or FRAMESHIFT
// from the codon phases, and lists the Pfam domains kept on each side. The best pair (INFRAME
// first, then the longest protein; ties in input order) fills the ten new columns.
//
// Values keep their original text: coordinates from the database print as stored, computed ones
// as Perl prints numbers.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/delim.hpp"
#include "core/log.hpp"
#include "core/gene_spans.hpp"
#include "core/json_dom.hpp"
#include "core/pair_table.hpp"

namespace fsf {
namespace {

// A Perl scalar that is used as a number but printed as text.
struct Num {
    double v = 0;
    std::string text;
    static Num of_text(const std::string& t) { return Num{std::strtod(t.c_str(), nullptr), t}; }
    static Num of_value(double x) { return Num{x, perl_number(x)}; }
    bool is_dot() const { return text == "."; }
};

Num scalar(const JsonValue* v) {
    if (!v || v->kind == JsonValue::Null) return Num{0, ""};
    if (v->is_scalar()) return Num::of_text(v->text);
    return Num{0, ""};
}

std::string str(const JsonValue* v) { return v && v->is_scalar() ? v->text : ""; }

struct Segment {
    std::string chr, orient;
    Num lend, rend, rel_lend, rel_rend, phase_beg, phase_end;
};

struct Cds {
    std::string id, seq;
    std::vector<Segment> segments;
};

struct Result {
    std::string cds_left_id, cds_right_id, cds_left_range, cds_right_range, type, cds_seq, pep, model, left_domains, right_domains;
};

int64_t perl_mod3(double x) { int64_t i = int64_t(x); int64_t m = i % 3; return m < 0 ? m + 3 : m; }

// sort { $a->{lend} <=> $b->{lend} } (stable)
std::vector<Segment> by_lend(std::vector<Segment> s) {
    std::stable_sort(s.begin(), s.end(), [](const Segment& a, const Segment& b) { return a.lend.v < b.lend.v; });
    return s;
}

bool breakpoint_overlaps(const Cds& c, double coord) {
    for (const Segment& s : by_lend(c.segments))
        if (s.lend.v <= coord && coord <= s.rend.v) return true;
    return false;
}

// split_cds_at_breakpoint()
void split_at(const Cds& c, const Num& coord, std::vector<Segment>& left, std::vector<Segment>& right) {
    left.clear();
    right.clear();
    for (const Segment& s : by_lend(c.segments)) {
        if (s.rend.v <= coord.v) { left.push_back(s); continue; }
        if (s.lend.v >= coord.v) { right.push_back(s); continue; }
        if (!(coord.v >= s.lend.v && coord.v <= s.rend.v)) die("Error, shouldn't get here");
        Segment nl = s, nr = s;
        if (s.orient == "+") {
            nl.rend = coord;
            nl.rel_rend = Num::of_value(s.rel_lend.v + (coord.v - s.lend.v));
            nl.phase_end = Num{0, "."};
            if (!s.phase_beg.is_dot()) nl.phase_end = Num::of_value(double(perl_mod3(s.phase_beg.v + (coord.v - s.lend.v))));
            nr.lend = coord;
            nr.rel_lend = nl.rel_rend;
            nr.phase_beg = nl.phase_end;
            if (!s.phase_beg.is_dot()) {
                const int64_t supposed = perl_mod3(nr.phase_beg.v + (nr.rel_rend.v - nr.rel_lend.v));
                if (double(supposed) != nr.phase_end.v) die("Error, phases don't match (cds %s, breakpoint %s)", c.id.c_str(), coord.text.c_str());
            }
        } else {
            nr.lend = coord;
            nr.rel_rend = Num::of_value(s.rel_lend.v + (s.rend.v - coord.v));
            nr.phase_end = Num{0, "."};
            if (!s.phase_beg.is_dot()) nr.phase_end = Num::of_value(double(perl_mod3(s.phase_beg.v + (s.rend.v - coord.v))));
            nl.rend = coord;
            nl.rel_lend = nr.rel_rend;
            nl.phase_beg = nr.phase_end;
            if (!s.phase_beg.is_dot()) {
                if (nr.phase_end.v != double(perl_mod3(nr.phase_beg.v + nr.rend.v - nr.lend.v)) ||
                    nl.phase_end.v != double(perl_mod3(nl.phase_beg.v + nl.rend.v - nl.lend.v)))
                    die("Error, phases don't match (cds %s, breakpoint %s)", c.id.c_str(), coord.text.c_str());
            }
        }
        left.push_back(nl);
        right.push_back(nr);
    }
}

// split(/:/, $breakpoint) -> (chr, coord, orient)
void parse_breakpoint(const std::string& b, Num& coord, std::string& orient) {
    std::vector<std::string> parts;
    size_t start = 0;
    for (size_t i = 0; i <= b.size(); i++)
        if (i == b.size() || b[i] == ':') { parts.push_back(b.substr(start, i - start)); start = i + 1; }
    while (!parts.empty() && parts.back().empty()) parts.pop_back();
    coord = Num::of_text(parts.size() > 1 ? parts[1] : "");
    orient = parts.size() > 2 ? parts[2] : "";
}

std::vector<Segment> partner_segments(const Cds& c, const std::string& breakpoint, bool left_partner) {
    Num coord;
    std::string orient;
    parse_breakpoint(breakpoint, coord, orient);
    if (!breakpoint_overlaps(c, coord.v)) return {};
    std::vector<Segment> l, r;
    split_at(c, coord, l, r);
    // left partner: '+' keeps the segments left of the break, '-' the right ones reversed;
    // right partner: '+' keeps the right ones, '-' the left ones reversed.
    if (orient == "+") return left_partner ? l : r;
    std::vector<Segment>& keep = left_partner ? r : l;
    std::reverse(keep.begin(), keep.end());
    return keep;
}

std::string segments_to_string(const std::vector<Segment>& in) {
    std::vector<Segment> s = by_lend(in);
    const std::string& orient = s[0].orient;
    if (orient.empty() || orient == "0") die("Error: segment without an orientation (%s)", s[0].chr.c_str());
    std::string out = s[0].chr + "|" + orient;
    for (const Segment& g : s) {
        const Num& pl = orient == "+" ? g.phase_beg : g.phase_end;
        const Num& pr = orient == "+" ? g.phase_end : g.phase_beg;
        out += "|[" + pl.text + "]" + g.lend.text + "-" + g.rend.text + "[" + pr.text + "]";
    }
    return out;
}

// Perl substr($s, $off) and substr($s, $off, $len) for the cases used here.
std::string perl_substr(const std::string& s, int64_t off, int64_t len = INT64_MAX) {
    const int64_t n = int64_t(s.size());
    if (off < 0) off += n;
    if (off < 0 || off > n) return "";
    if (len < 0) len = std::max<int64_t>(0, n - off + len);
    return s.substr(size_t(off), size_t(std::min(len, n - off)));
}

// Nuc_translator::translate_sequence() with the universal code, frames 1-3.
std::string translate(const std::string& seq_in, int frame) {
    static const char* const kCodons[64][2] = {
        {"AAA", "K"}, {"AAC", "N"}, {"AAG", "K"}, {"AAT", "N"}, {"ACA", "T"}, {"ACC", "T"}, {"ACG", "T"}, {"ACT", "T"},
        {"AGA", "R"}, {"AGC", "S"}, {"AGG", "R"}, {"AGT", "S"}, {"ATA", "I"}, {"ATC", "I"}, {"ATG", "M"}, {"ATT", "I"},
        {"CAA", "Q"}, {"CAC", "H"}, {"CAG", "Q"}, {"CAT", "H"}, {"CCA", "P"}, {"CCC", "P"}, {"CCG", "P"}, {"CCT", "P"},
        {"CGA", "R"}, {"CGC", "R"}, {"CGG", "R"}, {"CGT", "R"}, {"CTA", "L"}, {"CTC", "L"}, {"CTG", "L"}, {"CTT", "L"},
        {"GAA", "E"}, {"GAC", "D"}, {"GAG", "E"}, {"GAT", "D"}, {"GCA", "A"}, {"GCC", "A"}, {"GCG", "A"}, {"GCT", "A"},
        {"GGA", "G"}, {"GGC", "G"}, {"GGG", "G"}, {"GGT", "G"}, {"GTA", "V"}, {"GTC", "V"}, {"GTG", "V"}, {"GTT", "V"},
        {"TAA", "*"}, {"TAC", "Y"}, {"TAG", "*"}, {"TAT", "Y"}, {"TCA", "S"}, {"TCC", "S"}, {"TCG", "S"}, {"TCT", "S"},
        {"TGA", "*"}, {"TGC", "C"}, {"TGG", "W"}, {"TGT", "C"}, {"TTA", "L"}, {"TTC", "F"}, {"TTG", "L"}, {"TTT", "F"}};
    std::string seq = seq_in;
    for (char& c : seq) { c = char(std::toupper(static_cast<unsigned char>(c))); if (c == 'U') c = 'T'; }
    std::string pep;
    for (size_t i = size_t(frame - 1); i < seq.size(); i += 3) {
        const std::string codon = seq.substr(i, 3);
        if (codon.size() < 3) break;
        char aa = 'X';
        for (const auto& kv : kCodons)
            if (codon == kv[0]) { aa = kv[1][0]; break; }
        pep.push_back(aa);
    }
    return pep;
}

// get_translation_phase(): {0 => 0, 1 => 2, 2 => 1}{$phase} + 1 (an unknown key counts as 0).
int translation_frame(const Num& phase) {
    if (phase.text == "1") return 3;
    if (phase.text == "2") return 2;
    return 1;
}

class CodingEffect {
public:
    CodingEffect(const PairTable& prot_info, const PairTable* pfam) : prot_(prot_info), pfam_(pfam) {}

    Table run(Table t) const {
        const int lg = t.need("LeftGene", "coding effect input"), lb = t.need("LeftBreakpoint", "coding effect input"),
                  rg = t.need("RightGene", "coding effect input"), rb = t.need("RightBreakpoint", "coding effect input");
        t.need("#FusionName", "coding effect input");
        for (const char* c : {"CDS_LEFT_ID", "CDS_LEFT_RANGE", "CDS_RIGHT_ID", "CDS_RIGHT_RANGE", "PROT_FUSION_TYPE",
                              "FUSION_MODEL", "FUSION_CDS", "FUSION_TRANSL", "PFAM_LEFT", "PFAM_RIGHT"})
            t.cols.push_back(c);
        for (Row& r : t.rows) {
            std::vector<Result> res = examine(gene_id(r[size_t(lg)]), r[size_t(lb)], gene_id(r[size_t(rg)]), r[size_t(rb)]);
            if (res.empty()) {
                for (int i = 0; i < 10; i++) r.push_back(".");
                continue;
            }
            auto prio = [](const std::string& type) { return type == "INFRAME" ? 1 : type == "FRAMESHIFT" ? 2 : type == "NA" ? 3 : type == "." ? 4 : 0; };
            std::stable_sort(res.begin(), res.end(), [&](const Result& a, const Result& b) {
                if (prio(a.type) != prio(b.type)) return prio(a.type) < prio(b.type);
                return a.pep.size() > b.pep.size();
            });
            const Result& x = res[0];
            for (const std::string* v : {&x.cds_left_id, &x.cds_left_range, &x.cds_right_id, &x.cds_right_range, &x.type,
                                         &x.model, &x.cds_seq, &x.pep, &x.left_domains, &x.right_domains})
                r.push_back(*v);
        }
        return t;
    }

private:
    static std::string gene_id(const std::string& g) { size_t c = g.rfind('^'); return c == std::string::npos ? g : g.substr(c + 1); }   // s/^.*\^//

    // decode_my_json(): the stored JSON for a key, or false (with the Perl's warning when asked).
    static bool lookup(const PairTable& t, const std::string& key, JsonValue& out, bool warn) {
        sv v;
        if (!t.find(key, "", v) || v.empty() || v == "0") {
            if (warn) fsf::warn("coding effect: no protein entry for %s (its coding-effect columns are left as .)", key.c_str());
            return false;
        }
        if (!json_parse(v, out)) {
            fsf::warn("coding effect: the stored entry for %s isn't valid JSON; skipped", key.c_str());
            return false;
        }
        return true;
    }

    static std::vector<Cds> cds_list(const JsonValue& v) {
        std::vector<Cds> out;
        if (v.kind != JsonValue::Array) return out;
        for (const JsonValue& o : v.items) {
            Cds c;
            c.id = str(o.get("cds_id"));
            c.seq = str(o.get("cds_seq"));
            if (const JsonValue* segs = o.get("phased_segments"); segs && segs->kind == JsonValue::Array)
                for (const JsonValue& s : segs->items) {
                    Segment g;
                    g.chr = str(s.get("chr"));
                    g.orient = str(s.get("orient"));
                    g.lend = scalar(s.get("lend"));
                    g.rend = scalar(s.get("rend"));
                    g.rel_lend = scalar(s.get("rel_lend"));
                    g.rel_rend = scalar(s.get("rel_rend"));
                    g.phase_beg = scalar(s.get("phase_beg"));
                    g.phase_end = scalar(s.get("phase_end"));
                    c.segments.push_back(std::move(g));
                }
            out.push_back(std::move(c));
        }
        return out;
    }

    std::vector<Result> examine(const std::string& gene_left, const std::string& break_left, const std::string& gene_right,
                                const std::string& break_right) const {
        JsonValue jl, jr;
        const bool hl = lookup(prot_, gene_left, jl, true);
        const bool hr = lookup(prot_, gene_right, jr, true);
        if (!hl || !hr) return {};
        std::vector<Cds> left = cds_list(jl), right = cds_list(jr);
        std::vector<Result> results;
        for (const Cds& cl : left)
            for (const Cds& cr : right) {
                std::vector<Segment> ls = partner_segments(cl, break_left, true);
                std::vector<Segment> rs = partner_segments(cr, break_right, false);
                if (ls.empty() || rs.empty()) continue;
                const Segment& initial_left = ls.front();
                const Segment& terminal_left = ls.back();
                const Num& left_end_phase = terminal_left.phase_end;
                const Num& left_rel_rend = terminal_left.rel_rend;
                std::string left_part = perl_substr(cl.seq, 0, int64_t(left_rel_rend.v));
                const Segment& initial_right = rs.front();
                const Num& right_beg_phase = initial_right.phase_beg;
                const Num& right_rel_lend = initial_right.rel_lend;
                std::string right_part = perl_substr(cr.seq, int64_t(right_rel_lend.v) - 1);
                for (char& c : left_part) c = char(std::tolower(static_cast<unsigned char>(c)));
                for (char& c : right_part) c = char(std::toupper(static_cast<unsigned char>(c)));
                Result x;
                x.cds_seq = left_part + right_part;
                x.pep = translate(x.cds_seq, translation_frame(initial_left.phase_beg));
                x.type = "NA";
                if (!left_end_phase.is_dot() && !right_beg_phase.is_dot())
                    x.type = double(perl_mod3(left_end_phase.v + 1)) == right_beg_phase.v ? "INFRAME" : "FRAMESHIFT";
                x.model = segments_to_string(ls) + "<==>" + segments_to_string(rs);
                x.left_domains = domains(cl.id, left_rel_rend, true);
                x.right_domains = domains(cr.id, right_rel_lend, false);
                if (x.left_domains.empty() || x.left_domains == "0") x.left_domains = ".";
                if (x.right_domains.empty() || x.right_domains == "0") x.right_domains = ".";
                x.cds_left_id = cl.id;
                x.cds_right_id = cr.id;
                x.cds_left_range = "1-" + left_rel_rend.text;
                x.cds_right_range = right_rel_lend.text + "-" + std::to_string(cr.seq.size());
                results.push_back(std::move(x));
            }
        return results;
    }

    // get_pfam_domains()
    std::string domains(const std::string& cds_id, const Num& coord, bool left) const {
        if (!pfam_) return "";
        JsonValue v;
        if (!lookup(*pfam_, cds_id, v, false) || v.kind != JsonValue::Array) return "";
        struct Hit { Num start, end; std::string domain, evalue; bool start_partial = false, end_partial = false; };
        std::vector<Hit> sel;
        for (const JsonValue& h : v.items) {
            Hit x{scalar(h.get("query_start")), scalar(h.get("query_end")), str(h.get("hmmer_domain")), str(h.get("domain_evalue"))};
            if ((left && x.end.v <= coord.v) || (!left && x.start.v >= coord.v)) {
                sel.push_back(x);
            } else if (x.start.v < coord.v && coord.v < x.end.v) {
                if (left) { x.end = coord; x.end_partial = true; }
                else { x.start = coord; x.start_partial = true; }
                x.domain += "-PARTIAL";
                sel.push_back(x);
            }
        }
        std::stable_sort(sel.begin(), sel.end(), [](const Hit& a, const Hit& b) { return a.start.v < b.start.v; });
        std::string out;
        for (size_t i = 0; i < sel.size(); i++) {
            if (i) out += '^';
            out += sel[i].domain + "|" + (sel[i].start_partial ? "~" : "") + sel[i].start.text + "-" + sel[i].end.text +
                   (sel[i].end_partial ? "~" : "") + "|" + sel[i].evalue;
        }
        return out;
    }

    const PairTable& prot_;
    const PairTable* pfam_;
};

}  // namespace

Table add_coding_effect(Table t, const PairTable& prot_info, const PairTable* pfam) {
    return CodingEffect(prot_info, pfam).run(std::move(t));
}

// fsf coding-effect --fusions <file> --genome_lib_dir <dir>   (stdout)
int cmd_coding_effect(int argc, char** argv) {
    std::string file, lib;
    bool help = false, show_all = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusions", &file);
    opt.str("genome-lib-dir", &lib);
    opt.flag("show-all", &show_all);
    if (!opt.parse(argc, argv) || help || file.empty() || lib.empty()) {
        std::fputs("usage: fsf coding-effect --fusions <file> --genome-lib-dir <dir>\n", stderr);
        return 255;
    }
    if (show_all) die("fsf coding-effect: --show-all isn't ported (STAR-Fusion doesn't use it)");
    const std::string prep = prep_dir(lib);
    PairTable prot, pfam;
    prot.open(prep + "/prot_info.fsf", PairTableKind::KeyValue, lib);
    pfam.open(prep + "/pfam_domains.fsf", PairTableKind::KeyValue, lib);
    Table out = add_coding_effect(read_table(file), prot, &pfam);
    TableWriter w("-", out.cols);
    for (const Row& r : out.rows) w.row(r);
    return 0;
}

}  // namespace fsf
