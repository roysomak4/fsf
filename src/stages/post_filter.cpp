#include "stages/post_filter.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/mapped_file.hpp"
#include "core/log.hpp"
#include "core/out_buf.hpp"
#include "ankerl/unordered_dense.h"
#include "core/gene_spans.hpp"

namespace fsf {
namespace {

double perl_num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

std::string fmt(const char* f, double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, f, v);
    return buf;
}

// split(/:/, $s) into its first three fields.
void split3(const std::string& s, std::string out[3]) {
    size_t start = 0;
    for (int i = 0; i < 3; i++) {
        size_t c = s.find(':', start);
        out[i] = start <= s.size() ? s.substr(start, c == std::string::npos ? std::string::npos : c - start) : "";
        start = c == std::string::npos ? s.size() + 1 : c + 1;
    }
}

// Nuc_translator::reverse_complement: reverse, then tr/ACGTacgtyrkmYRKM/TGCAtgcarymkRYMK/
std::string reverse_complement(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) {
        switch (c) {
            case 'A': c = 'T'; break; case 'C': c = 'G'; break; case 'G': c = 'C'; break; case 'T': c = 'A'; break;
            case 'a': c = 't'; break; case 'c': c = 'g'; break; case 'g': c = 'c'; break; case 't': c = 'a'; break;
            case 'y': c = 'r'; break; case 'r': c = 'y'; break; case 'k': c = 'm'; break; case 'm': c = 'k'; break;
            case 'Y': c = 'R'; break; case 'R': c = 'Y'; break; case 'K': c = 'M'; break; case 'M': c = 'K'; break;
            default: break;
        }
    }
    return r;
}

// SeqUtil::compute_entropy (v1.15.1: upper-cased first). The Perl adds the terms in hash order;
// fsf adds them in character order. The result is printed with 4 decimals.
double entropy(const std::string& seq) {
    long counts[256] = {};
    for (char c : seq) counts[static_cast<unsigned char>(std::toupper(static_cast<unsigned char>(c)))]++;
    const double n = double(seq.size());
    double e = 0;
    for (int c = 0; c < 256; c++)
        if (counts[c]) {
            const double p = double(counts[c]) / n;
            e += p * (std::log(1 / p) / std::log(2));
        }
    return e;
}

std::string perl_substr_last2(const std::string& s) { return s.size() <= 2 ? s : s.substr(s.size() - 2); }

constexpr int64_t kAnchor = 15;   // $ANCHOR_SEQ_LENGTH

// examine_breakpoint_seq(): (dinucleotide, entropy text).
void examine_breakpoint(const FastaIndex& g, const std::string& breakpoint, bool left, std::string& dinuc, std::string& ent) {
    std::string part[3];
    split3(breakpoint, part);
    const std::string& chr = part[0];
    const std::string& orient = part[2];
    if (orient.empty() || orient == "0") { dinuc = "?"; ent = "NA"; return; }
    const int64_t coord = int64_t(perl_num(part[1]));
    std::string seq, anchor;
    // get_substr($chr, $start - 1, $len) asks samtools for $start .. $start + $len - 1.
    auto fetch = [&](int64_t start) {
        if (!g.fetch(chr, start, start + kAnchor + 2 - 1, seq))
            die("Error, command: samtools faidx ref_genome.fa %s:%lld-%lld died (no such sequence)", chr.c_str(),
                (long long)start, (long long)(start + kAnchor + 1));
    };
    // Left on '+' and right on '-': the 15 bases up to the breakpoint, then the 2 after.
    // Right on '+' and left on '-': the 2 bases before, then the 15 from the breakpoint.
    const bool upstream = (orient == "+") == left;
    if (orient == "+" || orient == "-") {
        if (upstream) {
            fetch(coord - kAnchor + 1);
            dinuc = perl_substr_last2(seq);
            anchor = seq.substr(0, std::min<size_t>(seq.size(), size_t(kAnchor)));
        } else {
            fetch(coord - 2);
            dinuc = seq.substr(0, std::min<size_t>(seq.size(), 2));
            anchor = seq.size() > 2 ? seq.substr(2) : "";
        }
        if (orient == "-") {
            dinuc = reverse_complement(dinuc);
            anchor = reverse_complement(anchor);
        }
    } else {
        // An orientation other than + or -: the Perl leaves both undefined (printed as empty) and
        // computes the entropy of an empty sequence, 0.
        dinuc.clear();
        anchor.clear();
    }
    ent = fmt("%.4f", entropy(anchor));
}

}  // namespace

Table add_ffpm(Table t, double total) {
    // Without est_J/est_S columns (--no_filter) the Perl reads them as undefined, i.e. 0.
    const int ej = t.col("est_J"), es = t.col("est_S");
    t.cols.push_back("FFPM");
    for (Row& r : t.rows) {
        const std::string jf = fmt("%.4f", (ej < 0 ? 0 : perl_num(r[size_t(ej)])) / total * 1e6);
        const std::string sf = fmt("%.4f", (es < 0 ? 0 : perl_num(r[size_t(es)])) / total * 1e6);
        r.push_back(perl_number(perl_num(jf) + perl_num(sf)));
    }
    return t;
}

Table add_splice_info(Table t, const FastaIndex& g) {
    const int lb = t.need("LeftBreakpoint", "splice info input"), rb = t.need("RightBreakpoint", "splice info input");
    for (const char* c : {"LeftBreakDinuc", "LeftBreakEntropy", "RightBreakDinuc", "RightBreakEntropy"}) t.cols.push_back(c);
    for (Row& r : t.rows) {
        std::string ld, le, rd, re;
        examine_breakpoint(g, r[size_t(lb)], true, ld, le);
        examine_breakpoint(g, r[size_t(rb)], false, rd, re);
        r.push_back(ld);
        r.push_back(le);
        r.push_back(rd);
        r.push_back(re);
    }
    return t;
}

// ---- annotation, RT-artifact and FFPM filters --------------------------------------------------

void annotation_filter(const Table& in, Table& pass, Table& fail, const AnnotRule& rule) {
    pass.cols = in.cols;
    pass.rows.clear();
    fail.cols = in.cols;
    fail.cols.push_back("Annot_Fail_Reason");
    fail.rows.clear();
    // A missing column reads as undef in the Perl, which matches nothing.
    const int nm = in.col("#FusionName"), an = in.col("annots"), lb = in.col("LeftBreakpoint"),
              rb = in.col("RightBreakpoint");
    static const std::string kNone;
    auto cell = [&](const Row& r, int c) -> const std::string& { return c < 0 ? kNone : r[size_t(c)]; };
    for (const Row& r : in.rows) {
        std::string reason = annot_rule_reject_reason(rule, cell(r, nm), cell(r, an), cell(r, lb), cell(r, rb));
        if (reason.empty()) {
            pass.rows.push_back(r);
        } else {
            fail.rows.push_back(r);
            fail.rows.back().push_back(std::move(reason));
        }
    }
}

namespace {
bool is_word(char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; }

// $s =~ /\b($tag)\b/ for any of the tags.
bool has_word(const std::string& s, const char* const* tags, size_t n) {
    for (size_t t = 0; t < n; t++) {
        const std::string tag = tags[t];
        for (size_t pos = s.find(tag); pos != std::string::npos; pos = s.find(tag, pos + 1)) {
            const bool left = pos == 0 || !is_word(s[pos - 1]);
            const bool right = pos + tag.size() == s.size() || !is_word(s[pos + tag.size()]);
            if (left && right) return true;
        }
    }
    return false;
}

std::string upper(std::string s) {
    for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
    return s;
}
}  // namespace

void rt_artifact_filter(const Table& in, Table& pass, Table& filtered, const AnnotRule& rule) {
    static const char* const kFreePass[] = {"Mitelman", "chimerdb_omim", "chimerdb_pubmed", "ChimerKB", "ChimerPub",
                                            "Cosmic", "HaasMedCancer"};
    const int jc = in.need("JunctionReadCount", "RT-artifact input"), ld = in.need("LeftBreakDinuc", "RT-artifact input"),
              rd = in.need("RightBreakDinuc", "RT-artifact input"), nm = in.need("#FusionName", "RT-artifact input"),
              an = in.need("annots", "RT-artifact input");
    std::vector<const Row*> rows;
    for (const Row& r : in.rows) rows.push_back(&r);
    // reverse sort { JunctionReadCount <=> } (stable)
    std::stable_sort(rows.begin(), rows.end(), [&](const Row* a, const Row* b) {
        return perl_num((*a)[size_t(jc)]) < perl_num((*b)[size_t(jc)]);
    });
    std::reverse(rows.begin(), rows.end());
    pass.cols = filtered.cols = in.cols;
    pass.rows.clear();
    filtered.rows.clear();
    ankerl::unordered_dense::set<std::string> passed, failed;
    for (const Row* r : rows) {
        const std::string& name = (*r)[size_t(nm)];
        if (failed.count(name)) { filtered.rows.push_back(*r); continue; }
        const std::string combo = upper((*r)[size_t(ld)]) + upper((*r)[size_t(rd)]);
        const bool ok = combo == "GTAG" || combo == "GCAG" || combo == "ATAC" || name.find('@') != std::string::npos ||
                        has_word((*r)[size_t(an)], kFreePass, sizeof kFreePass / sizeof *kFreePass) ||
                        name.find("IGH") != std::string::npos || name.find("DUX4") != std::string::npos ||
                        annot_rule_junction_exception(rule, name);
        if (ok) {
            passed.insert(name);
            pass.rows.push_back(*r);
        } else {
            if (!passed.count(name)) failed.insert(name);
            filtered.rows.push_back(*r);
        }
    }
}

Table min_ffpm_filter(const Table& in, double min_ffpm) {
    const int f = in.need("FFPM", "min-FFPM input");
    Table out;
    out.cols = in.cols;
    for (const Row& r : in.rows)
        if (perl_num(r[size_t(f)]) >= min_ffpm) out.rows.push_back(r);
    return out;
}

Table exclude_columns(const Table& in, const std::vector<std::string>& names) {
    std::vector<size_t> keep;
    Table out;
    for (size_t i = 0; i < in.cols.size(); i++)
        if (std::find(names.begin(), names.end(), in.cols[i]) == names.end()) { keep.push_back(i); out.cols.push_back(in.cols[i]); }
    for (const Row& r : in.rows) {
        Row o;
        for (size_t i : keep) o.push_back(r[i]);
        out.rows.push_back(std::move(o));
    }
    return out;
}

// ---- FusionAnnotator ------------------------------------------------------------------------

namespace {
bool perl_true(const std::string& s) { return !s.empty() && s != "0"; }

std::vector<std::string> split_on(const std::string& s, const std::string& sep) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t k = s.find(sep, start);
        out.push_back(s.substr(start, k == std::string::npos ? std::string::npos : k - start));
        if (k == std::string::npos) break;
        start = k + sep.size();
    }
    while (!out.empty() && out.back().empty()) out.pop_back();   // split drops trailing empty fields
    return out;
}
}  // namespace

std::string FusionAnnotator::get(const std::string& key, const char* suffix) const {
    sv v;
    return annot_.find(key, suffix, v) ? std::string(v) : std::string();
}

// get_distance_annotation()
void FusionAnnotator::distance(const std::string& a, const std::string& b, std::vector<std::string>& out) const {
    const std::string ca = get(a, "COORDS"), cb = get(b, "COORDS");
    if (!perl_true(ca) || !perl_true(cb)) return;
    auto parse = [](const std::string& c, std::string& chr, double& lend, double& rend, std::string& orient) {
        std::string part[3];
        split3(c, part);
        chr = part[0];
        orient = part[2];
        std::string coords = part[1].substr(0, part[1].find(','));   // s/\,.*$//
        std::vector<std::string> lr = split_on(coords, "-");
        lend = lr.size() > 0 ? perl_num(lr[0]) : 0;
        rend = lr.size() > 1 ? perl_num(lr[1]) : 0;
    };
    std::string chr_a, chr_b, or_a, or_b;
    double la, ra, lb, rb;
    parse(ca, chr_a, la, ra, or_a);
    parse(cb, chr_b, lb, rb, or_b);
    if (chr_a == chr_b) {
        double c[4] = {la, ra, lb, rb};
        std::sort(c, c + 4);
        const double dist = c[2] - c[1];
        const std::string d = perl_number(dist);
        out.push_back("INTRACHROMOSOMAL[" + chr_a + ":" + fmt("%.2f", dist / 1e6) + "Mb]");
        if (dist > 0 && dist <= double(max_dist_)) {
            if (la < rb && ra > lb) out.push_back("NEIGHBORS_OVERLAP:" + or_a + ":" + or_b + ":[" + d + "]");
            else if (or_a != or_b) out.push_back("LOCAL_INVERSION:" + or_a + ":" + or_b + ":[" + d + "]");
            else if (or_a == "+" && lb < ra) out.push_back("LOCAL_REARRANGEMENT:" + or_a + ":[" + d + "]");
            else if (or_a == "-" && rb > la) out.push_back("LOCAL_REARRANGEMENT:" + or_a + ":[" + d + "]");
            else out.push_back("NEIGHBORS[" + d + "]");
        }
    } else {
        out.push_back("INTERCHROMOSOMAL[" + chr_a + "--" + chr_b + "]");
    }
}

bool FusionAnnotator::annotate(const std::string& fusion_name, std::string& out) const {
    std::string fusion = fusion_name;
    if (size_t bar = fusion.rfind('|'); bar != std::string::npos) fusion = fusion.substr(bar + 1);   // s/^.*\|//
    // split(/--|\:\:/, $fusion): the first two parts.
    std::vector<std::string> parts;
    {
        size_t start = 0;
        while (true) {
            size_t k1 = fusion.find("--", start), k2 = fusion.find("::", start);
            size_t k = std::min(k1, k2);
            parts.push_back(fusion.substr(start, k == std::string::npos ? std::string::npos : k - start));
            if (k == std::string::npos) break;
            start = k + 2;
        }
        while (!parts.empty() && parts.back().empty()) parts.pop_back();
    }
    const std::string gene_a = parts.size() > 0 ? parts[0] : "", gene_b = parts.size() > 1 ? parts[1] : "";
    if (!perl_true(gene_a) || !perl_true(gene_b)) return false;
    // get_annotations(), simple mode.
    std::vector<std::string> genes_a = split_on(gene_a, ","), genes_b = split_on(gene_b, ",");
    std::vector<std::string> simple;
    for (const std::vector<std::string>* list : {&genes_a, &genes_b})
        for (const std::string& g : *list)
            if (std::string v = get(g, "SIMPLE"); perl_true(v)) simple.push_back(v);
    for (const std::string& a : genes_a)
        for (const std::string& b : genes_b) {
            if (a == b) simple.push_back("SELFIE");
            const std::string fusion_key = a + "--" + b;
            if (std::string v = get(fusion_key, "SIMPLE"); perl_true(v)) simple.push_back(v);
            distance(a, b, simple);
            sv bp;
            if (blast_.find(a, b, bp) && perl_true(std::string(bp))) simple.push_back("BLASTPAIR:" + std::string(bp));
        }
    out.clear();
    for (size_t i = 0; i < simple.size(); i++) { if (i) out += ';'; out += simple[i]; }
    return true;
}

Table FusionAnnotator::annotate_table(Table t, int name_col) const {
    t.cols.push_back("annots");
    std::string a;
    for (Row& r : t.rows) {
        // The Perl re-joins split(/\t/) fields, which drops trailing empty fields.
        while (!r.empty() && r.back().empty()) r.pop_back();
        const std::string name = size_t(name_col) < r.size() ? r[size_t(name_col)] : "";
        if (!annotate(name, a)) continue;   // passed through unchanged
        r.push_back(perl_true(a) ? a : ".");
    }
    return t;
}

namespace {
void write_table(const Table& t, const std::string& path) {
    TableWriter w(path, t.cols);
    for (const Row& r : t.rows) w.row(r);
}
}  // namespace

// fsf ffpm <fusions> <num_total_rnaseq_frags>   (output to stdout)
int cmd_ffpm(int argc, char** argv) {
    if (argc < 3 || std::string(argv[2]).empty() || std::string(argv[2]) == "0") {
        std::fputs("\n\n\tusage: fsf ffpm finspector.fusion_predictions.final.abridged num_total_rnaseq_frags\n\n", stderr);
        return 255;
    }
    write_table(add_ffpm(read_table(argv[1]), perl_num(argv[2])), "-");
    return 0;
}

// fsf annotate --genome_lib_dir <dir> --annotate <file>   (FusionAnnotator --annotate; stdout)
int cmd_annotate(int argc, char** argv) {
    std::string lib, file;
    long max_dist = 100000, name_col = 0;
    bool help = false, full = false, no_header = false, recip = false, debug = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("genome-lib-dir", &lib);
    opt.str("annotate", &file);
    opt.integer("max-neighbor-dist", &max_dist);
    opt.integer("fusion-name-col|C", &name_col);
    opt.flag("full", &full);
    opt.flag("no-add-header-column", &no_header);
    opt.flag("include-reciprocal", &recip);
    opt.flag("debug|d", &debug);
    if (!opt.parse(argc, argv) || help || lib.empty() || file.empty()) {
        std::fputs("usage: fsf annotate --genome-lib-dir <dir> --annotate <fusions file>\n", stderr);
        return 255;
    }
    if (full || recip || no_header)
        die("fsf annotate supports the default mode only (STAR-Fusion's use); --full, --include-reciprocal and "
            "--no-add-header-column aren't ported");
    const std::string prep = prep_dir(lib);
    PairTable annot, blast;
    annot.open(prep + "/fusion_annot.fsf", PairTableKind::FusionAnnot, lib);
    blast.open(prep + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
    sv placeholder;
    if (!annot.find("geneABC--geneXYZ", "", placeholder) || !perl_true(std::string(placeholder)))
        die("\n\t*** Error, FusionAnnot lib doesnt appear to be working. Rebuilding fusion annot lib will be required");
    FusionAnnotator fa(annot, blast, max_dist);
    // Line by line, as the Perl: the first line gets "\tannots"; lines without a word character are
    // dropped; a line whose name doesn't parse is passed through; others get their annotation.
    MappedFile in = MappedFile::open_or_die(file.c_str());
    OutBuf out(1);
    bool first = true;
    std::vector<sv> f(4096);
    std::string ann;
    for (const char* p = in.begin(); p < in.end();) {
        const char* s = p;
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(in.end() - p)));
        p = nl ? nl + 1 : in.end();
        const sv raw(s, size_t(p - s));
        const sv line = nl ? raw.substr(0, raw.size() - 1) : raw;
        if (first) { out.put(line).put("\tannots\n"); first = false; continue; }
        bool word = false;
        for (char c : line) word = word || std::isalnum(static_cast<unsigned char>(c)) || c == '_';
        if (!word) continue;
        int n = split_tabs(line, f.data(), int(f.size()));
        const std::string name = name_col < n ? std::string(f[size_t(name_col)]) : "";
        if (!fa.annotate(name, ann)) { out.put(raw); continue; }
        for (int i = 0; i < n; i++) { if (i) out.put('\t'); out.put(f[size_t(i)]); }
        out.put('\t').put(perl_true(ann) ? sv(ann) : sv(".")).put('\n');
    }
    return 0;
}

// fsf annot-filter --fusions <file> --genome_lib_dir <dir>   (writes <file>.annot_filter.pass/.fail)
int cmd_annot_filter(int argc, char** argv) {
    std::string file, lib, custom;
    double min_ffpm = -1;
    bool help = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusions", &file);
    opt.str("genome-lib-dir", &lib);
    opt.number("min-ffpm", &min_ffpm);
    opt.str("custom-exclusions", &custom);
    if (!opt.parse(argc, argv) || help || file.empty() || lib.empty()) {
        std::fputs("usage: fsf annot-filter --fusions <file> --genome-lib-dir <dir>\n", stderr);
        return 255;
    }
    if (min_ffpm >= 0 || !custom.empty()) die("fsf annot-filter: --min-ffpm and --custom-exclusions aren't ported (STAR-Fusion doesn't pass them)");
    const AnnotRule rule = load_annot_rule(lib);
    Table pass, fail;
    annotation_filter(read_table(file), pass, fail, rule);
    write_table(pass, file + ".annot_filter.pass");
    write_table(fail, file + ".annot_filter.fail");
    note("done, see %s.annot_filter.pass", file.c_str());
    return 0;
}

// fsf rt-filter --fusions <file> --genome_lib_dir <dir>   (writes <file>.RTartifact.pass/.filtered)
int cmd_rt_filter(int argc, char** argv) {
    std::string file, lib;
    bool help = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusions", &file);
    opt.str("genome-lib-dir", &lib);
    if (!opt.parse(argc, argv) || help || file.empty() || lib.empty()) {
        std::fputs("usage: fsf rt-filter --fusions <file> --genome-lib-dir <dir>\n", stderr);
        return 255;
    }
    const AnnotRule rule = load_annot_rule(lib);
    Table pass, filtered;
    rt_artifact_filter(read_table(file), pass, filtered, rule);
    write_table(pass, file + ".RTartifact.pass");
    write_table(filtered, file + ".RTartifact.filtered");
    note("filter_likely_RT_artifacts: (pass: %zu, filtered: %zu)", pass.rows.size(), filtered.rows.size());
    return 0;
}

// fsf min-ffpm <file> <min_FFPM>   (writes <file>.minFFPM.<min_FFPM>.pass)
int cmd_min_ffpm(int argc, char** argv) {
    if (argc < 3 || std::string(argv[2]).empty() || std::string(argv[2]) == "0") {
        std::fputs("\n\n\tusage: fsf min-ffpm fusion_predictions.tsv  min_FFPM\n\n", stderr);
        return 255;
    }
    write_table(min_ffpm_filter(read_table(argv[1]), perl_num(argv[2])), std::string(argv[1]) + ".minFFPM." + argv[2] + ".pass");
    return 0;
}

// fsf column-exclusions <file> <comma-delim-headers>   (stdout)
int cmd_column_exclusions(int argc, char** argv) {
    if (argc < 3) {
        std::fputs("\n\tusage: fsf column-exclusions inputFile.tab comma-delim-headers-exclude\n\n", stderr);
        return 255;
    }
    std::vector<std::string> names = split_on(argv[2], ",");
    write_table(exclude_columns(read_table(argv[1]), names), "-");
    return 0;
}

// fsf splice-info <fusions> <genome_lib_dir>   (output to stdout)
int cmd_splice_info(int argc, char** argv) {
    if (argc < 3) {
        std::fputs("usage: fsf splice-info fusion_prediction_summary.dat genome_lib_dir\n\n", stderr);
        return 255;
    }
    FastaIndex g;
    g.open(std::string(argv[2]) + "/ref_genome.fa");
    write_table(add_splice_info(read_table(argv[1]), g), "-");
    return 0;
}

}  // namespace fsf
