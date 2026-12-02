// Phase 5 step 4: FusionInspector's fusion calling on the contig evidence, from the junction and
// spanning info files to the fusion table. Drop-ins for the FusionInspector v2.10.0 scripts (as
// shipped in STAR-Fusion v1.15.1) that fsf didn't have yet:
//   fsf fi-coalesce        util/coalesce_junction_and_spanning_info.pl
//   fsf fi-em              util/fusion_EM_runner.pl (the EM is filter.cpp's fusion_em)
//   fsf fi-frag-filter     util/filter_fusions_by_frag_thresholds.pl
//   fsf fi-splice-info     util/append_breakpoint_junction_info_via_FI_contigs.pl
//   fsf fi-filter          FusionFilter/blast_and_promiscuity_filter.pl (FI's older FusionFilter;
//                          filter.cpp's BLAST and promiscuity filters in their FI mode)
//   fsf fi-microh          util/misc/find_microhomologies_by_kmer_matches.pl
//   fsf fi-microh-dist     util/misc/append_microH_distance.py
//   fsf fi-ffpm            util/incorporate_FFPM_into_final_report.pl (validate mode only)
// Annotation, coding effect and column exclusions are the same scripts STAR-Fusion runs
// (`fsf annotate`, `fsf coding-effect`, `fsf column-exclusions`).
//
// Where the Perl's output order is hash order, fsf uses a fixed rule:
//   - fi-coalesce: fusions in the order they first appear (junction files, then spanning files),
//     read lists in first-seen order;
//   - fi-microh: contigs in GTF order (and, when two genes start at the same contig position, the
//     one first in the GTF is GeneA);
//   - fi-splice-info and the EM: sums in a fixed order (see fi_entropy and fusion_em).
#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <string>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/delim.hpp"
#include "core/gene_spans.hpp"
#include "core/log.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "stages/fi.hpp"
#include "stages/post_filter.hpp"
#include "zlib.h"

namespace fsf {
namespace {

double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
bool perl_true(const std::string& s) { return !s.empty() && s != "0"; }

std::string fmt2(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.2f", v);
    return b;
}

// split(/,/, $s), dropping trailing empty fields.
std::vector<std::string> split_commas(const std::string& s) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); i++)
        if (i == s.size() || s[i] == ',') { out.push_back(s.substr(start, i - start)); start = i + 1; }
    while (!out.empty() && out.back().empty()) out.pop_back();
    return out;
}

std::string join(const std::vector<std::string>& v, const char* sep) {
    std::string out;
    for (size_t i = 0; i < v.size(); i++) { if (i) out += sep; out += v[i]; }
    return out;
}

std::vector<std::string> split_list(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); i++)
        if (i == s.size() || s[i] == sep) { out.push_back(s.substr(start, i - start)); start = i + 1; }
    return out;
}

void write_table(const Table& t, const std::string& path) {
    TableWriter w(path, t.cols);
    for (const Row& r : t.rows) w.row(r);
}

// Perl's substr($s, $off, $len) (len >= 0) or substr($s, $off) (len < 0): nullopt where Perl
// returns undef (the range lies wholly outside the string).
std::optional<sv> perl_substr(sv s, int64_t pos, int64_t len = -1) {
    const int64_t n = int64_t(s.size());
    if (pos < 0 && n) pos += n;
    if (pos > n) return std::nullopt;
    int64_t end;
    if (len >= 0) end = pos < 0 ? pos + len : std::min(n, pos + len);
    else end = n;
    if (end < 0) {
        if (pos < 0) return std::nullopt;
        end = 0;
    } else if (pos < 0) {
        pos = 0;
    }
    if (end < pos) end = pos;
    if (end > n) end = n;
    return s.substr(size_t(pos), size_t(end - pos));
}

// Fasta_reader::retrieve_all_seqs_hash: a later record with the same accession replaces the earlier one.
ankerl::unordered_dense::map<std::string, std::string> read_fasta(const std::string& path) {
    ankerl::unordered_dense::map<std::string, std::string> seqs;
    for (auto& [acc, seq] : fi_read_fasta(path)) seqs[acc] = std::move(seq);
    return seqs;
}

std::string leftover_text(const Options& opt) {
    std::string all;
    for (const std::string& a : opt.leftover()) { if (!all.empty()) all += ' '; all += a; }
    return all;
}

// ---- fi-coalesce --------------------------------------------------------------------------------

// A set of read names that remembers first-insertion order.
struct ReadSet {
    std::vector<std::string> order;
    ankerl::unordered_dense::set<std::string> seen;
    void add(const std::string& r) { if (seen.insert(r).second) order.push_back(r); }
    bool empty() const { return order.empty(); }
};

struct CoalescedFusion {
    std::string token[7];   // LeftGene .. SpliceType
    ReadSet junction, spanning, left_contrary, right_contrary;
    bool has_spanning = false;   // exists $fusion_info{$fusion}->{'spanning'}
};

std::string strip_mate(std::string r) {   // s|/[12]$||
    if (r.size() >= 2 && r[r.size() - 2] == '/' && (r.back() == '1' || r.back() == '2')) r.resize(r.size() - 2);
    return r;
}

}  // namespace

// fsf fi-coalesce junction_info_A[,B...] spanning_info_A[,B...] [PSEUDOCOUNT]   (stdout)
int cmd_fi_coalesce(int argc, char** argv) {
    const char* usage = "\n\tusage: fsf fi-coalesce junction_info_A.txt,[junction_info_B.txt,...] "
                        "spanning_info_A.txt,[spanning_info_B.txt,...] [PSEUDOCOUNT=0]\n\n";
    if (argc < 3 || !perl_true(argv[1]) || !perl_true(argv[2])) { std::fputs(usage, stderr); return 255; }
    std::string pseudo_text = "0";
    if (argc > 3 && perl_true(argv[3])) pseudo_text = argv[3];
    const double pseudo = num(pseudo_text);

    // A fusion exists once a read has been added to it (the Perl's hash entries are made by the
    // increments); LargeAnchorSupport is kept apart, by fusion, from every junction row.
    std::vector<CoalescedFusion> fusions;
    ankerl::unordered_dense::map<std::string, size_t> index;
    ankerl::unordered_dense::map<std::string, std::string> ldas_of;
    static const char* const kTokenCols[7] = {"LeftGene", "LeftLocalBreakpoint", "LeftBreakpoint", "RightGene",
                                              "RightLocalBreakpoint", "RightBreakpoint", "SpliceType"};
    auto key_of = [](const Row& r, const int* tc) {
        std::string key;
        for (int i = 0; i < 7; i++) { if (i) key += '\t'; key += r[size_t(tc[i])]; }
        return key;
    };
    auto fusion_for = [&](const std::string& key, const Row& r, const int* tc) -> CoalescedFusion& {
        auto [it, inserted] = index.emplace(key, fusions.size());
        if (inserted) {
            fusions.emplace_back();
            for (int i = 0; i < 7; i++) fusions.back().token[i] = r[size_t(tc[i])];
        }
        return fusions[it->second];
    };
    for (const std::string& file : split_commas(argv[1])) {
        const Table t = read_table(file);
        int tc[7];
        for (int i = 0; i < 7; i++) tc[i] = t.need(kTokenCols[i], file);
        const int ldas = t.need("LargeAnchorSupport", file), reads = t.need("JunctionReads", file);
        for (const Row& r : t.rows) {
            const std::string key = key_of(r, tc);
            for (const std::string& read : split_commas(r[size_t(reads)])) fusion_for(key, r, tc).junction.add(read);
            ldas_of[key] = r[size_t(ldas)];
        }
    }
    for (const std::string& file : split_commas(argv[2])) {
        const Table t = read_table(file);
        int tc[7];
        for (int i = 0; i < 7; i++) tc[i] = t.need(kTokenCols[i], file);
        const int frags = t.need("SpanningFrags", file), nl = t.need("NumCounterFusionLeft", file),
                  lreads = t.need("CounterFusionLeftReads", file), nr = t.need("NumCounterFusionRight", file),
                  rreads = t.need("CounterFusionRightReads", file);
        for (const Row& r : t.rows) {
            const std::string key = key_of(r, tc);
            for (const std::string& read : split_commas(r[size_t(frags)])) {
                CoalescedFusion& f = fusion_for(key, r, tc);
                f.spanning.add(read);
                f.has_spanning = true;
            }
            if (num(r[size_t(nl)]) > 0)
                for (const std::string& read : split_commas(r[size_t(lreads)])) fusion_for(key, r, tc).left_contrary.add(read);
            if (num(r[size_t(nr)]) > 0)
                for (const std::string& read : split_commas(r[size_t(rreads)])) fusion_for(key, r, tc).right_contrary.add(read);
        }
    }

    TableWriter w("-", {"#FusionName", "JunctionReadCount", "SpanningFragCount", "LeftGene", "LeftLocalBreakpoint",
                        "LeftBreakpoint", "RightGene", "RightLocalBreakpoint", "RightBreakpoint", "SpliceType",
                        "LargeAnchorSupport", "JunctionReads", "SpanningFrags", "NumCounterFusionLeft",
                        "CounterFusionLeftReads", "NumCounterFusionRight", "CounterFusionRightReads", "FAR_left",
                        "FAR_right"});
    for (CoalescedFusion& f : fusions) {
        std::string ldas = "NO";   // $fusion_large_breakpoint_anchored{$fusion} || "NO"
        {
            std::string key;
            for (int i = 0; i < 7; i++) { if (i) key += '\t'; key += f.token[i]; }
            auto it = ldas_of.find(key);
            if (it != ldas_of.end() && perl_true(it->second)) ldas = it->second;
        }
        const std::vector<std::string>& jreads = f.junction.order;
        ankerl::unordered_dense::set<std::string> frags;   // count_frags(), and the reads to discard
        for (const std::string& r : jreads) frags.insert(strip_mate(r));
        std::vector<std::string> span;
        if (f.has_spanning)
            for (const std::string& r : f.spanning.order) {
                if (frags.count(r)) note("discarding spanning read %s: found among merged junction reads", r.c_str());
                else span.push_back(r);
            }
        const size_t nj = frags.size(), ns = span.size();
        const size_t nl = f.left_contrary.order.size(), nr = f.right_contrary.order.size();
        const double support = double(nj) + double(ns) + pseudo;
        if (double(nl) + pseudo == 0 || double(nr) + pseudo == 0)
            die("Illegal division by zero (coalesce_junction_and_spanning_info.pl FAR, %s)", f.token[0].c_str());
        auto symbol = [](const std::string& g) { return g.substr(0, g.find('^')); };
        Row r;
        r.push_back(symbol(f.token[0]) + "--" + symbol(f.token[3]));
        r.push_back(std::to_string(nj));
        r.push_back(std::to_string(ns));
        for (int i = 0; i < 7; i++) r.push_back(f.token[i]);
        r.push_back(ldas);
        r.push_back(join(jreads, ","));
        r.push_back(join(span, ","));
        r.push_back(std::to_string(nl));
        r.push_back(nl ? join(f.left_contrary.order, ",") : ".");
        r.push_back(std::to_string(nr));
        r.push_back(nr ? join(f.right_contrary.order, ",") : ".");
        r.push_back(fmt2(support / (double(nl) + pseudo)));
        r.push_back(fmt2(support / (double(nr) + pseudo)));
        w.row(r);
    }
    return 0;
}

// ---- fi-em ---------------------------------------------------------------------------------------

// fsf fi-em fusions.tsv   (stdout)
int cmd_fi_em(int argc, char** argv) {
    if (argc < 2 || !perl_true(argv[1])) { std::fputs("\n\tusage: fsf fi-em fusions.tsv\n\n", stderr); return 255; }
    Table t = read_table(argv[1]);
    const std::string what = argv[1];
    const int name = t.need("#FusionName", what), lb = t.need("LeftBreakpoint", what), rb = t.need("RightBreakpoint", what),
              lg = t.need("LeftGene", what), rg = t.need("RightGene", what), jr = t.need("JunctionReads", what),
              sf = t.need("SpanningFrags", what);
    std::vector<std::string> iso(t.rows.size());
    std::vector<EmEntry> entries;
    entries.reserve(t.rows.size());
    for (size_t i = 0; i < t.rows.size(); i++) {
        const Row& r = t.rows[i];
        iso[i] = r[size_t(name)] + "::" + r[size_t(lg)] + "::" + r[size_t(lb)] + "::" + r[size_t(rg)] + "::" + r[size_t(rb)];
        entries.push_back({&iso[i], &r[size_t(jr)], &r[size_t(sf)]});
    }
    std::vector<std::string> est_j, est_s;
    fusion_em(entries, est_j, est_s);

    // The Perl sets $row->{est_J} and {est_S}; the writer prints only the header's columns.
    int ej = t.col("est_J"), es = t.col("est_S");
    if (ej < 0) {
        // (@column_headers[0..2], "est_J", "est_S", @column_headers[3..$#column_headers])
        std::vector<std::string> cols;
        for (size_t i = 0; i < t.cols.size(); i++) {
            if (i == 3) { cols.push_back("est_J"); cols.push_back("est_S"); }
            cols.push_back(t.cols[i]);
        }
        if (t.cols.size() <= 3) { cols.push_back("est_J"); cols.push_back("est_S"); }
        const size_t at = std::min<size_t>(3, t.cols.size());
        for (Row& r : t.rows) {
            r.insert(r.begin() + long(at), {std::string(), std::string()});
        }
        t.cols = cols;
        ej = int(at);
        es = ej + 1;
    }
    for (size_t i = 0; i < t.rows.size(); i++) {
        t.rows[i][size_t(ej)] = est_j[i];
        if (es >= 0) t.rows[i][size_t(es)] = est_s[i];
    }
    write_table(t, "-");
    return 0;
}

// ---- fi-frag-filter ------------------------------------------------------------------------------

// fsf fi-frag-filter --min_junction_reads N --min_sum_frags N --min_novel_junction_support N
//     --min_spanning_frags_only N --fusion_preds <file> [--require_LDAS 0|1]   (stdout)
int cmd_fi_frag_filter(int argc, char** argv) {
    const long unset = LONG_MIN;
    long min_j = unset, min_sum = unset, min_novel = unset, min_span_only = unset, require_ldas = 1;
    std::string preds;
    bool help = false;
    Options opt;
    opt.flag("h", &help);
    opt.integer("min-junction-reads", &min_j);
    opt.integer("min-sum-frags", &min_sum);
    opt.integer("min-novel-junction-support", &min_novel);
    opt.integer("min-spanning-frags-only", &min_span_only);
    opt.str("fusion-preds", &preds);
    opt.integer("require-ldas", &require_ldas);
    if (!opt.parse(argc, argv)) return 255;
    if (min_j == unset || min_sum == unset || min_novel == unset || min_span_only == unset || preds.empty()) {
        std::fputs("usage: fsf fi-frag-filter --min-junction-reads <int> --min-sum-frags <int> "
                   "--min-novel-junction-support <int> --min-spanning-frags-only <int> --fusion-preds <file> "
                   "[--require-ldas 0|1]\n", stderr);
        return 255;
    }
    const Table t = read_table(preds);
    const int ej = t.col("est_J"), es = t.col("est_S");
    const int jc = t.col("JunctionReadCount"), sc = t.col("SpanningFragCount");
    const int splice = t.col("SpliceType"), ldas = t.col("LargeAnchorSupport");
    if (ej < 0 && jc < 0) die("Error, JunctionReadCount not defined for entry in %s", preds.c_str());
    if (es < 0 && sc < 0) die("Error, SpanningFragCount not defined for entry in %s", preds.c_str());
    TableWriter w("-", t.cols);
    for (const Row& r : t.rows) {
        const double J = num(r[size_t(ej >= 0 ? ej : jc)]);
        const double S = num(r[size_t(es >= 0 ? es : sc)]);
        if (J < double(min_j)) continue;
        if (J + S < double(min_sum)) continue;
        if (J == 0 && S < double(min_span_only)) continue;
        if (splice >= 0 && r[size_t(splice)] == "INCL_NON_REF_SPLICE" && J < double(min_novel)) continue;
        // require big anchors when no spanning support exists: $large_breakpoint_anchored !~ /YES/
        if (S == 0 && require_ldas && (ldas < 0 || r[size_t(ldas)].find("YES") == std::string::npos)) continue;
        w.row(r);
    }
    return 0;
}

// ---- fi-splice-info ------------------------------------------------------------------------------

namespace {
constexpr int64_t kAnchor = 15;   // $ANCHOR_SEQ_LENGTH

void examine_breakpoint(const std::string& coord_text, const std::string& seq, bool left, std::string& dinuc,
                        std::string& entropy_text) {
    const int64_t coord = int64_t(num(coord_text));
    std::optional<sv> sub, d, anchor;
    if (left) {
        const int64_t start = coord - kAnchor + 1;
        sub = perl_substr(seq, start - 1, kAnchor + 2);
        if (sub) { d = perl_substr(*sub, -2); anchor = perl_substr(*sub, 0, kAnchor); }
        else { d = perl_substr("", -2); anchor = perl_substr("", 0, kAnchor); }
    } else {
        const int64_t start = coord - 2;
        sub = perl_substr(seq, start - 1, kAnchor + 2);
        const sv s = sub ? *sub : sv();
        d = perl_substr(s, 0, 2);
        anchor = perl_substr(s, 2);
    }
    dinuc = d ? std::string(*d) : std::string();
    char b[64];
    std::snprintf(b, sizeof b, "%.4f", fi_entropy(anchor ? *anchor : sv()));
    entropy_text = b;
}
}  // namespace

// fsf fi-splice-info FI_fusion_prediction_summary.dat FI.contigs.fa   (stdout)
int cmd_fi_splice_info(int argc, char** argv) {
    if (argc < 3 || !perl_true(argv[1]) || !perl_true(argv[2])) {
        std::fputs("usage: fsf fi-splice-info FI_fusion_prediction_summary.dat FI.contigs.fa\n\n", stderr);
        return 255;
    }
    Table t = read_table(argv[1]);
    const auto seqs = read_fasta(argv[2]);
    const int name = t.need("#FusionName", argv[1]), lb = t.need("LeftLocalBreakpoint", argv[1]),
              rb = t.need("RightLocalBreakpoint", argv[1]);
    for (const char* c : {"LeftBreakDinuc", "LeftBreakEntropy", "RightBreakDinuc", "RightBreakEntropy"}) t.cols.push_back(c);
    for (Row& r : t.rows) {
        auto it = seqs.find(r[size_t(name)]);
        if (it == seqs.end() || !perl_true(it->second))
            die("Error, cannot find fusion contig genomic sequence for [%s] ", r[size_t(name)].c_str());
        std::string ld, le, rd, re;
        examine_breakpoint(r[size_t(lb)], it->second, true, ld, le);
        examine_breakpoint(r[size_t(rb)], it->second, false, rd, re);
        r.push_back(ld);
        r.push_back(le);
        r.push_back(rd);
        r.push_back(re);
    }
    write_table(t, "-");
    return 0;
}

// ---- fi-filter -----------------------------------------------------------------------------------

// fsf fi-filter --fusion_preds <file> --out_prefix <prefix> --genome_lib_dir <dir>
//     [--max_promiscuity 10] [--min_pct_dom_promiscuity 20]
int cmd_fi_filter(int argc, char** argv) {
    std::string preds, out_prefix, lib;
    long max_prom = 10, min_pct = 20;
    bool help = false, exclude_overlap = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusion-preds", &preds);
    opt.str("out-prefix", &out_prefix);
    opt.integer("max-promiscuity", &max_prom);
    opt.integer("min-pct-dom-promiscuity", &min_pct);
    opt.str("genome-lib-dir", &lib);
    opt.flag("exclude-loci-overlap-check", &exclude_overlap);
    if (!opt.parse(argc, argv)) return 255;
    if (!opt.leftover().empty()) die("Error, dont recognize arguments: %s", leftover_text(opt).c_str());
    if (help || preds.empty() || lib.empty() || out_prefix.empty()) {
        std::fputs("usage: fsf fi-filter --fusion-preds <file> --out-prefix <prefix> --genome-lib-dir <dir> "
                   "[--max-promiscuity 10] [--min-pct-dom-promiscuity 20]\n", stderr);
        return 255;
    }
    if (exclude_overlap) die("fsf fi-filter: --exclude-loci-overlap-check is not supported (FusionInspector doesn't use it)");
    fi_blast_promisc_filter(read_table(preds), preds, out_prefix, lib, max_prom, min_pct);
    return 0;
}

// ---- fi-microh -----------------------------------------------------------------------------------

namespace {

struct GeneStruct {
    std::string id;
    int64_t lend = 0, rend = 0;
    std::vector<std::pair<int64_t, int64_t>> exons, collapsed;
};

// Overlap_piler::simple_coordsets_collapser on coordsets sorted by lend: overlapping (not merely
// adjacent) sets merge into their span; spans in coordinate order.
std::vector<std::pair<int64_t, int64_t>> collapse(const std::vector<std::pair<int64_t, int64_t>>& sorted) {
    std::vector<std::pair<int64_t, int64_t>> out;
    for (auto [l, r] : sorted) {
        if (l > r) std::swap(l, r);
        if (!out.empty() && out.back().first <= r && out.back().second >= l) {
            out.back().first = std::min(out.back().first, l);
            out.back().second = std::max(out.back().second, r);
        } else {
            out.push_back({l, r});
        }
    }
    return out;
}

}  // namespace

// fsf fi-microh --fasta finspector.fa --gtf finspector.gtf [--kmer_size 10]   (stdout)
int cmd_fi_microh(int argc, char** argv) {
    std::string fasta, gtf;
    long k = 10;
    bool help = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fasta", &fasta);
    opt.str("gtf", &gtf);
    opt.integer("kmer-size", &k);
    if (!opt.parse(argc, argv)) return 255;
    if (help || fasta.empty() || gtf.empty()) {
        std::fputs("usage: fsf fi-microh --fasta <finspector.fa> --gtf <finspector.gtf> [--kmer-size 10]\n", stderr);
        return 255;
    }
    const auto seqs = read_fasta(fasta);

    // parse_gene_pair_info(): exon coordinates per contig and gene, in GTF order.
    struct Contig { std::string name; std::vector<std::string> gene_order; ankerl::unordered_dense::map<std::string, std::vector<std::pair<int64_t, int64_t>>> genes; };
    std::vector<Contig> contigs;
    ankerl::unordered_dense::map<std::string, size_t> contig_index;
    {
        MappedFile f = MappedFile::open_or_die(gtf.c_str());
        const char* p = f.begin();
        while (p < f.end()) {
            sv line = next_line(p, f.end());
            if (!line.empty() && line[0] == '#') continue;
            if (std::none_of(line.begin(), line.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; })) continue;
            std::vector<std::string> x = split_list(std::string(line), '\t');
            while (!x.empty() && x.back().empty()) x.pop_back();
            if (x.size() < 3 || x[2] != "exon") continue;
            const std::string info = x.size() > 8 ? x[8] : std::string();
            size_t at = info.find("gene_id \"");
            std::string gene_id;
            while (at != std::string::npos) {   // /gene_id \"([^\"]+)\";/
                const size_t s = at + 9, e = info.find('"', s);
                if (e != std::string::npos && e > s && e + 1 < info.size() && info[e + 1] == ';') { gene_id = info.substr(s, e - s); break; }
                at = info.find("gene_id \"", at + 1);
            }
            if (gene_id.empty()) die("Error, cannot parse gene info from %s", info.c_str());
            std::vector<std::string> pts = split_list(gene_id, '^');
            if (pts.size() > 2) gene_id = pts[1];   // A1BG-AS1--APOA2^A1BG-AS1^ENSG00000268895.4
            auto [it, inserted] = contig_index.emplace(x[0], contigs.size());
            if (inserted) contigs.push_back(Contig{x[0], {}, {}});
            Contig& c = contigs[it->second];
            auto [g, new_gene] = c.genes.try_emplace(gene_id);
            if (new_gene) c.gene_order.push_back(gene_id);
            g->second.push_back({int64_t(num(x[3])), int64_t(num(x[4]))});
        }
    }

    OutBuf out(1);
    out.put("contig\tfeature_type\tlend\trend\n");
    for (const Contig& c : contigs) {
        if (c.gene_order.size() != 2) {
            die("Error, didn't extract exactly two genes from gtf file.  Contig: %s, with %zu genes: %s\n", c.name.c_str(),
                c.gene_order.size(), join(c.gene_order, ", ").c_str());
        }
        std::vector<GeneStruct> gs;
        for (const std::string& id : c.gene_order) {
            GeneStruct g;
            g.id = id;
            g.exons = c.genes.at(id);
            std::stable_sort(g.exons.begin(), g.exons.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            g.collapsed = collapse(g.exons);
            g.lend = g.collapsed.front().first;
            g.rend = g.collapsed.back().second;
            gs.push_back(std::move(g));
        }
        std::stable_sort(gs.begin(), gs.end(), [](const GeneStruct& a, const GeneStruct& b) { return a.lend < b.lend; });

        auto it = seqs.find(c.name);
        std::string seq = it == seqs.end() ? std::string() : it->second;
        for (char& ch : seq) ch = char(std::toupper(static_cast<unsigned char>(ch)));
        if (!perl_true(seq)) die("Error, cannot find seq for %s", c.name.c_str());

        ankerl::unordered_dense::set<std::string> seen;
        for (int gi = 0; gi < 2; gi++) {
            const char* label = gi == 0 ? "GeneA" : "GeneB";
            for (const auto& [l, r] : gs[size_t(gi)].exons) {
                if (!seen.insert(std::string(label) + "::" + std::to_string(l) + "::" + std::to_string(r)).second) continue;
                out.put(c.name).put('\t').put(label).put('\t').put_int(l).put('\t').put_int(r).put('\n');
            }
        }

        // find_microhomologies(): k-mers at 0-based offsets lend-K+1 .. rend of the collapsed exons.
        ankerl::unordered_dense::map<sv, std::vector<int64_t>> kmer_pos_a;
        auto kmer_at = [&](int64_t i) { std::optional<sv> s = perl_substr(seq, i, k); return s ? *s : sv(); };
        for (const auto& [l, r] : gs[0].collapsed)
            for (int64_t i = l - k + 1; i <= r; i++) kmer_pos_a[kmer_at(i)].push_back(i);
        for (const auto& [l, r] : gs[1].collapsed)
            for (int64_t i = l - k + 1; i <= r; i++) {
                auto hit = kmer_pos_a.find(kmer_at(i));
                if (hit == kmer_pos_a.end()) continue;
                for (int64_t a : hit->second) out.put(c.name).put("\tMicroH\t").put_int(a).put('\t').put_int(i).put('\n');
            }
    }
    return 0;
}

// ---- fi-microh-dist ------------------------------------------------------------------------------

// fsf fi-microh-dist microH.dat.tsv fusions.tsv   (stdout)
int cmd_fi_microh_dist(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr, "usage: %s microH.dat.tsv fusions.tsv\n\n", argv[0]);
        return 1;
    }
    constexpr int64_t kMicroHSize = 10, kMaxDist = 10000, kWindow = 100;
    ankerl::unordered_dense::map<std::string, std::vector<std::pair<int64_t, int64_t>>> microh;
    {
        MappedFile f = MappedFile::open_or_die(argv[1]);
        const char* p = f.begin();
        while (p < f.end()) {
            std::string line(next_line(p, f.end()));
            while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back()))) line.pop_back();   // rstrip()
            std::vector<std::string> v = split_list(line, '\t');
            if (v.size() > 1 && v[1] == "MicroH") {
                if (v.size() < 4) die("%s: a MicroH line without lend and rend: %s", argv[1], line.c_str());
                microh[v[0]].push_back({std::strtoll(v[2].c_str(), nullptr, 10), std::strtoll(v[3].c_str(), nullptr, 10)});
            }
        }
    }
    Table t = read_table(argv[2]);
    // csv.DictReader / DictWriter with tab delimiters: quotes would be parsed and re-quoted, which
    // fsf doesn't copy. FusionInspector's tables have none at this stage.
    for (const std::string& c : t.cols)
        if (c.find('"') != std::string::npos) die("fsf fi-microh-dist: %s has a double quote in its header", argv[2]);
    for (const Row& r : t.rows)
        for (const std::string& v : r)
            if (v.find('"') != std::string::npos || v.find('\r') != std::string::npos)
                die("fsf fi-microh-dist: %s has a field with a double quote or carriage return, which fsf doesn't handle as Python's csv module does", argv[2]);
    const int name = t.need("#FusionName", argv[2]), lb = t.need("LeftLocalBreakpoint", argv[2]),
              rb = t.need("RightLocalBreakpoint", argv[2]);
    // Rows grouped by fusion name, the groups in first-seen order.
    std::vector<std::string> names;
    ankerl::unordered_dense::map<std::string, std::vector<size_t>> groups;
    for (size_t i = 0; i < t.rows.size(); i++) {
        auto [it, inserted] = groups.try_emplace(t.rows[i][size_t(name)]);
        if (inserted) names.push_back(it->first);
        it->second.push_back(i);
    }
    t.cols.push_back("microh_brkpt_dist");
    t.cols.push_back("num_microh_near_brkpt");
    TableWriter w("-", t.cols);
    static const std::vector<std::pair<int64_t, int64_t>> none;
    for (const std::string& n : names) {
        auto mit = microh.find(n);
        const auto& list = mit == microh.end() ? none : mit->second;
        for (size_t i : groups[n]) {
            Row& r = t.rows[i];
            const int64_t a = std::strtoll(r[size_t(lb)].c_str(), nullptr, 10), b = std::strtoll(r[size_t(rb)].c_str(), nullptr, 10);
            std::vector<int64_t> d{kMaxDist};
            for (const auto& [ma, mb] : list) {
                const int64_t da = std::min(std::llabs(ma - a), std::llabs(ma + kMicroHSize - 1 - a));
                const int64_t db = std::min(std::llabs(mb - b), std::llabs(mb + kMicroHSize - 1 - b));
                d.push_back(int64_t(std::sqrt(double(da * da + db * db))));
            }
            std::sort(d.begin(), d.end());
            int64_t within = 0;
            if (d[0] < kMaxDist)
                for (int64_t x : d) { if (x < kWindow) within++; else break; }
            r.push_back(std::to_string(d[0]));
            r.push_back(std::to_string(within));
            w.row(r);
        }
    }
    return 0;
}

// ---- fi-ffpm -------------------------------------------------------------------------------------

// Lines in a FASTQ (gzipped or not) / 4, as `gunzip -c f | wc -l` / 4; a comma-separated list is summed.
static double fastq_fragments(const std::string& list) {
    double total = 0;
    for (const std::string& f : split_list(list, ',')) {
        gzFile gz = gzopen(f.c_str(), "rb");   // reads gzip and plain files alike
        if (!gz) die("cannot open %s: %s", f.c_str(), std::strerror(errno));
        gzbuffer(gz, 1 << 20);
        std::vector<char> buf(1 << 22);
        long long lines = 0;
        for (;;) {
            const int n = gzread(gz, buf.data(), unsigned(buf.size()));
            if (n < 0) { int e; die("cannot read %s: %s", f.c_str(), gzerror(gz, &e)); }
            if (n == 0) break;
            const char* p = buf.data();
            const char* end = p + n;
            while ((p = static_cast<const char*>(std::memchr(p, '\n', size_t(end - p))))) { lines++; p++; }
        }
        gzclose(gz);
        total += double(lines) / 4;
    }
    return total;
}

// "Number of input reads |\tN" from STAR's Log.final.out, or -1 when the file or line is missing.
static double star_input_reads(const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "r");
    if (!f) return -1;
    char line[512];
    double n = -1;
    while (std::fgets(line, sizeof line, f)) {
        const char* k = std::strstr(line, "Number of input reads |");
        if (!k) continue;
        char* e = nullptr;
        const long long v = std::strtoll(k + std::strlen("Number of input reads |"), &e, 10);
        if (e != k + std::strlen("Number of input reads |")) n = double(v);
        break;
    }
    std::fclose(f);
    return n;
}

static std::string ffpm_value(const std::string& j, const std::string& s, double total) {
    // compute_FFPM(): sprintf("%.4f", count / total * 1e6) for each, then their numeric sum.
    auto one = [&](const std::string& c) {
        char b[64];
        std::snprintf(b, sizeof b, "%.4f", num(c) / total * 1e6);
        return std::strtod(b, nullptr);
    };
    return perl_number(one(j) + one(s));
}

// fsf fi-ffpm [--star-log Log.final.out] left.fq[,left2.fq] fusions.tsv   (stdout)
// Drop-in for util/incorporate_FFPM_into_final_report.pl. The fragment count is the left FASTQ's
// line count / 4; with --star-log, STAR's "Number of input reads" for the same reads is used
// instead when the log has it (the same number, without decompressing the FASTQ again).
int cmd_fi_ffpm(int argc, char** argv) {
    std::string star_log;
    int i = 1;
    if (i + 1 < argc && std::strcmp(argv[i], "--star-log") == 0) { star_log = argv[i + 1]; i += 2; }
    if (argc - i != 2) {
        std::fputs("\n\tusage: fsf fi-ffpm [--star-log Log.final.out] left.fq finspector.fusion_predictions.final.abridged\n\n", stderr);
        return 255;
    }
    const std::string fq = argv[i], fusions = argv[i + 1];
    double total = star_log.empty() ? -1 : star_input_reads(star_log);
    if (total >= 0) note("total frags in %s: %s (from %s)", fq.c_str(), perl_number(total).c_str(), star_log.c_str());
    else {
        total = fastq_fragments(fq);
        note("total frags in %s: %s", fq.c_str(), perl_number(total).c_str());
    }
    if (total <= 0) die("fsf fi-ffpm: %s has no reads", fq.c_str());
    Table t = read_table(fusions);
    int j = t.col("est_J"), s = t.col("est_S");
    if (j < 0) j = t.col("JunctionReadCount");
    if (s < 0) s = t.col("SpanningFragCount");
    t.cols.push_back("FFPM");
    TableWriter w("-", t.cols);
    static const std::string none;
    for (Row& r : t.rows) {
        const std::string& jv = j >= 0 && size_t(j) < r.size() ? r[size_t(j)] : none;
        const std::string& sv_ = s >= 0 && size_t(s) < r.size() ? r[size_t(s)] : none;
        r.resize(t.cols.size() - 1);
        r.push_back(ffpm_value(jv, sv_, total));
        w.row(r);
    }
    return 0;
}

}  // namespace fsf
