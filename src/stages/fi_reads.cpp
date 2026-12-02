// Phase 5 step 3: FusionInspector's junction and spanning reads from the fusion-contig BAM.
//
//   fsf fi-junction-reads   drop-in for util/get_fusion_JUNCTION_reads_from_fusion_contig_bam.pl
//       stdout: the junction reads' SAM records; writes <bam>.fusion_junction_info
//   fsf fi-spanning-reads   drop-in for util/get_fusion_SPANNING_reads_from_bam.from_chim_summary.pl
//       stdout: the spanning fragments' SAM records; writes <bam>.fusion_spanning_info and
//       <bam>.failed_reads_during_span_analysis
//
// Each BAM record is formatted with htslib's sam_format1(), the text `samtools view` gives the
// Perl, so the Perl's regexes on the whole line (NH:i:, NM:i:, RG:Z:) see the same text. The BAM is
// read once and kept in memory (the Perl reads it three times through samtools).
//
// With --threads N (fsf inspect passes its --cpu) the BAM is decompressed and formatted on N
// threads, and each record is judged on its own in parallel; what depends on the records before it
// (junction tokens in first-seen order, the spanning fragments' per-contig tally and per-position
// counter) is then gathered in BAM order, so the output is the same for any N.
//
// Where the Perl's result depends on hash or interval-tree order, fsf uses a fixed order:
//  - none for exon hits: they come in Set::IntervalTree's fetch order, rebuilt from the GTF
//    insertion order with interval_tree_fetch_ranks() (as `fsf map` does). The order matters only
//    for an exact score tie between two different exon pairs, which fsf counts on stderr;
//  - .fusion_junction_info rows: by read count, descending, ties in first-seen order reversed
//    (the Perl: reverse of a sort over hash keys);
//  - spanning fragments within a list: in BAM order (the Perl: hash order);
//  - entropy terms: added in character order.
// The Perl's DB_File side files (<bam>.read_align_counts.idx{,.ok}, <bam>.spanning_reads_want.idx)
// are not written; nothing reads them.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <atomic>
#include <map>
#include <thread>
#include <string>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/common.hpp"
#include "core/log.hpp"
#include "core/exon_index.hpp"
#include "core/pair_table.hpp"
#include "htslib/sam.h"

#include "stages/fi.hpp"
namespace fsf {
namespace {

// ---------------------------------------------------------------- SAM records (SAM_entry.pm)

struct Rec {
    sv line, qname, rname, cigar, rnext, seq;
    int flag = 0;
    int64_t pos = 0;
};

struct Bam {
    std::vector<std::string> lines;
    std::vector<Rec> recs;
};

// Runs fn(begin, end, chunk) over [0, n) in `chunks` contiguous chunks on up to `threads` threads.
template <class F>
void parallel_chunks(size_t n, size_t chunks, int threads, F fn) {
    if (threads <= 1 || chunks <= 1) {
        for (size_t c = 0; c < chunks; c++) fn(n * c / chunks, n * (c + 1) / chunks, c);
        return;
    }
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < threads; t++)
        pool.emplace_back([&] {
            for (size_t c; (c = next.fetch_add(1)) < chunks;) fn(n * c / chunks, n * (c + 1) / chunks, c);
        });
    for (std::thread& t : pool) t.join();
}

std::vector<sv> split_all_tabs(sv s, size_t cap) {
    std::vector<sv> f;
    size_t p = 0;
    while (f.size() + 1 < cap) {
        size_t q = s.find('\t', p);
        if (q == sv::npos) break;
        f.push_back(s.substr(p, q - p));
        p = q + 1;
    }
    f.push_back(s.substr(p));
    return f;
}

int64_t perl_num(sv s) {   // Perl's numeric value of a leading integer
    int64_t v = 0;
    size_t i = 0;
    bool neg = false;
    while (i < s.size() && (s[i] == ' ' || s[i] == '\t')) i++;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) neg = s[i++] == '-';
    while (i < s.size() && is_digit(s[i])) v = v * 10 + (s[i++] - '0');
    return neg ? -v : v;
}

void load_bam(const std::string& path, Bam& bam, int threads) {
    samFile* in = sam_open(path.c_str(), "r");
    if (!in) die("Error, cannot open file %s", path.c_str());
    if (threads > 1 && hts_set_threads(in, threads) != 0) die("cannot start %d threads", threads);
    sam_hdr_t* hdr = sam_hdr_read(in);
    if (!hdr) die("cannot read the header of %s", path.c_str());
    // Records are read in batches and formatted as SAM text in parallel, in order.
    const size_t kBatch = threads > 1 ? 1 << 16 : 1;
    std::vector<bam1_t*> batch(kBatch);
    for (bam1_t*& b : batch) b = bam_init1();
    bool bad_format = false;
    int r = 0;
    while (r >= 0) {
        size_t n = 0;
        while (n < kBatch && (r = sam_read1(in, hdr, batch[n])) >= 0) n++;
        const size_t base = bam.lines.size();
        bam.lines.resize(base + n);
        std::atomic<bool> bad{false};
        parallel_chunks(n, threads > 1 ? size_t(threads) * 4 : 1, n > 1 ? threads : 1, [&](size_t lo, size_t hi, size_t) {
            kstring_t ks = KS_INITIALIZE;
            for (size_t i = lo; i < hi; i++) {
                ks.l = 0;
                if (sam_format1(hdr, batch[i], &ks) < 0) { bad = true; break; }
                bam.lines[base + i].assign(ks.s, ks.l);
            }
            ks_free(&ks);
        });
        if (bad) { bad_format = true; break; }
    }
    if (bad_format) die("cannot format a record of %s", path.c_str());
    if (r < -1) die("error reading %s", path.c_str());
    for (bam1_t* b : batch) bam_destroy1(b);
    sam_hdr_destroy(hdr);
    sam_close(in);
    bam.recs.resize(bam.lines.size());
    std::atomic<size_t> malformed{SIZE_MAX};
    parallel_chunks(bam.lines.size(), threads > 1 ? size_t(threads) * 8 : 1, threads, [&](size_t lo, size_t hi, size_t) {
        for (size_t i = lo; i < hi; i++) {
            Rec& rc = bam.recs[i];
            rc.line = bam.lines[i];
            std::vector<sv> f = split_all_tabs(rc.line, 12);
            if (f.size() < 11) {
                for (size_t m = malformed.load(); i < m && !malformed.compare_exchange_weak(m, i);) {}
                return;
            }
            rc.qname = f[0];
            rc.flag = int(perl_num(f[1]));
            rc.rname = f[2];
            rc.pos = perl_num(f[3]);
            rc.cigar = f[5];
            rc.rnext = f[6];
            rc.seq = f[9];
        }
    });
    if (malformed != SIZE_MAX) die("malformed SAM record: %s", bam.lines[malformed].c_str());
}

// get_core_read_name(): s|/\d$||
sv core_name(sv qname) {
    if (qname.size() >= 2 && is_digit(qname.back()) && qname[qname.size() - 2] == '/') return qname.substr(0, qname.size() - 2);
    return qname;
}

// reconstruct_full_read_name()
std::string full_name(const Rec& r) {
    std::string n(core_name(r.qname));
    if (r.flag & 0x40) n += "/1";
    else if (r.flag & 0x80) n += "/2";
    return n;
}

struct Seg { int64_t g_l, g_r, r_l, r_r; };

// get_alignment_coords(): the M blocks as genome and read ranges; read ranges are counted from the
// read's 5' end, so (r_l > r_r) on the minus strand. The Perl's /(\d+)([A-Z])/g skips '=' blocks.
void alignment_coords(const Rec& r, std::vector<Seg>& out) {
    out.clear();
    int64_t g = r.pos - 1, q = 0;
    const sv c = r.cigar;
    size_t i = 0;
    while (i < c.size()) {
        if (!is_digit(c[i])) { i++; continue; }
        size_t j = i;
        int64_t len = 0;
        while (j < c.size() && is_digit(c[j])) len = len * 10 + (c[j++] - '0');
        if (j >= c.size() || c[j] < 'A' || c[j] > 'Z') { i = j; continue; }
        const char code = c[j];
        i = j + 1;
        switch (code) {
            case 'M': out.push_back({g + 1, g + len, q + 1, q + len}); g += len; q += len; break;
            case 'D': case 'N': g += len; break;
            case 'I': case 'S': case 'H': q += len; break;
            default: die("Error, cannot parse cigar code [%c] %.*s", code, int(r.line.size()), r.line.data());
        }
    }
    if (r.flag & 0x10) {
        const int64_t n = int64_t(r.seq.size());
        if (n == 0) die("Error, no read length obtained from entry: %.*s", int(r.line.size()), r.line.data());
        for (Seg& s : out) { s.r_l = n - s.r_l + 1; s.r_r = n - s.r_r + 1; }
    }
}

int64_t alignment_length(const std::vector<Seg>& segs) {
    int64_t n = 0;
    for (const Seg& s : segs) n += std::llabs(s.g_r - s.g_l) + 1;
    return n;
}

void genome_span(const std::vector<Seg>& segs, int64_t& lo, int64_t& hi) {
    lo = INT64_MAX; hi = INT64_MIN;
    for (const Seg& s : segs) { lo = std::min({lo, s.g_l, s.g_r}); hi = std::max({hi, s.g_l, s.g_r}); }
}

// $line =~ /TAG(\d+)/
bool find_int_tag(sv line, sv tag, int64_t& v) {
    for (size_t p = line.find(tag); p != sv::npos; p = line.find(tag, p + 1)) {
        size_t i = p + tag.size();
        if (i < line.size() && is_digit(line[i])) {
            v = 0;
            while (i < line.size() && is_digit(line[i])) v = v * 10 + (line[i++] - '0');
            return true;
        }
    }
    return false;
}

bool is_perl_space(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v'; }

// $line =~ /RG:Z:(\S+)/
std::string read_group(sv line) {
    for (size_t p = line.find("RG:Z:"); p != sv::npos; p = line.find("RG:Z:", p + 1)) {
        size_t i = p + 5, j = i;
        while (j < line.size() && !is_perl_space(line[j])) j++;
        if (j > i) return std::string(line.substr(i, j - i));
    }
    return "";
}

// alignment_has_excessive_soft_clipping(): /^(\d+)[SH]/ and /(\d+)[SH]$/
bool excessive_clipping(sv cigar, long max_clip) {
    size_t i = 0;
    int64_t v = 0;
    while (i < cigar.size() && is_digit(cigar[i])) v = v * 10 + (cigar[i++] - '0');
    if (i > 0 && i < cigar.size() && (cigar[i] == 'S' || cigar[i] == 'H') && v > max_clip) return true;
    if (!cigar.empty() && (cigar.back() == 'S' || cigar.back() == 'H')) {
        size_t j = cigar.size() - 1;
        while (j > 0 && is_digit(cigar[j - 1])) j--;
        if (j < cigar.size() - 1) {
            v = 0;
            for (size_t k = j; k < cigar.size() - 1; k++) v = v * 10 + (cigar[k] - '0');
            if (v > max_clip) return true;
        }
    }
    return false;
}

// SeqUtil::compute_entropy (FusionInspector's copy: no upper-casing). Terms in character order.
double entropy(sv s) {
    long counts[256] = {};
    for (char c : s) counts[static_cast<unsigned char>(c)]++;
    const double n = double(s.size());
    double e = 0;
    for (int c = 0; c < 256; c++)
        if (counts[c]) {
            const double p = double(counts[c]) / n;
            e += p * (std::log(1 / p) / std::log(2));
        }
    return e;
}

std::string perl_g(double v) {   // Perl's default number formatting
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.15g", v);
    return buf;
}

sv gene_symbol(sv label) { size_t k = label.find('^'); return k == sv::npos ? label : label.substr(0, k); }

// Overlap_piler::simple_coordsets_collapser(), then the summed length of the collapsed spans.
int64_t union_length(std::vector<std::pair<int64_t, int64_t>> v) {
    std::stable_sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    int64_t total = 0;
    size_t i = 0;
    while (i < v.size()) {
        int64_t l = v[i].first, r = v[i].second;
        size_t j = i + 1;
        while (j < v.size() && l <= v[j].second && r >= v[j].first) { l = std::min(l, v[j].first); r = std::max(r, v[j].second); j++; }
        total += r - l + 1;
        i = j;
    }
    return total;
}

// ---------------------------------------------------------------- contig GTF

struct Exon {
    int64_t lend, rend;
    uint32_t gene;          // index into Scaffold::genes
    std::string chr;
    int64_t end5, end3;     // orig_coord_info, oriented
    char orient;
    uint32_t fetch_rank = 0;   // position in the Perl's interval-tree fetch order
};

struct Scaffold {
    std::vector<Exon> exons;                       // GTF order
    std::vector<uint32_t> by_lend;                 // exons with lend != rend (the Perl's tree), by lend
    int64_t max_len = 0;
    std::vector<std::string> genes;                // FI_gene_label, first-seen order
    ankerl::unordered_dense::map<std::string, uint32_t> gene_idx;
    std::vector<int64_t> gene_lend, gene_rend;
    // the spanning script's view
    std::vector<std::pair<int64_t, int64_t>> exon_bounds;   // unique "lend-rend"
    ankerl::unordered_dense::map<int64_t, std::string> orig_at;   // contig coord -> "chr:coord:orient"
    // left and right genes and the bounds between them, once computed
    bool bounds_done = false;
    uint32_t left = 0, right = 0;
    int64_t bound_left = 0, bound_right = 0;
};

// $info =~ /KEY \"([^\"]+)\"/
bool quoted_attr(sv info, sv key_quote, sv& val) {
    for (size_t p = info.find(key_quote); p != sv::npos; p = info.find(key_quote, p + 1)) {
        size_t i = p + key_quote.size();
        size_t q = info.find('"', i);
        if (q != sv::npos && q > i) { val = info.substr(i, q - i); return true; }
    }
    return false;
}

// $info =~ /orig_coord_info \"([^,]+),(\d+),(\d+),([+-])\"/ (each part matches only one way)
bool orig_coord_attr(sv info, sv& chr, int64_t& l, int64_t& r, char& o) {
    const sv key = "orig_coord_info \"";
    auto digits = [&](size_t& k, int64_t& v) {
        const size_t s = k;
        v = 0;
        while (k < info.size() && is_digit(info[k])) v = v * 10 + (info[k++] - '0');
        return k > s;
    };
    auto at = [&](size_t k, char c) { return k < info.size() && info[k] == c; };
    for (size_t p = info.find(key); p != sv::npos; p = info.find(key, p + 1)) {
        const size_t i = p + key.size();
        size_t k = i;
        while (k < info.size() && info[k] != ',') k++;
        if (k == i || !at(k, ',')) continue;
        chr = info.substr(i, k - i);
        k++;
        if (!digits(k, l) || !at(k, ',')) continue;
        k++;
        if (!digits(k, r) || !at(k, ',')) continue;
        k++;
        if (!(at(k, '+') || at(k, '-')) || !at(k + 1, '"')) continue;
        o = info[k];
        return true;
    }
    return false;
}

using ScaffoldMap = ankerl::unordered_dense::map<std::string, Scaffold>;

// parse_gtf_file() of both scripts. `junction_style` selects the junction script's
// orig_coord_info regex (the spanning script takes any quoted value and splits it on commas).
void parse_gtf(const std::string& path, ScaffoldMap& scaffolds, std::vector<std::string>& order, bool junction_style) {
    FILE* fh = std::fopen(path.c_str(), "r");
    if (!fh) die("Error, cannot open file %s", path.c_str());
    std::string text;
    {
        char buf[1 << 16];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof buf, fh)) > 0) text.append(buf, n);
        std::fclose(fh);
    }
    const char* p = text.data();
    const char* end = p + text.size();
    sv f[10];
    while (p < end) {
        sv line = next_line(p, end);
        const int n = split_tabs(line, f, 10);
        if (n < 3 || f[2] != "exon") continue;
        const sv info = n > 8 ? f[8] : sv();
        sv label;
        if (!quoted_attr(info, "FI_gene_label \"", label))
            die("Error, cannot parse FI_gene_label from %.*s", int(info.size()), info.data());
        const int64_t lend = perl_num(f[3]), rend = perl_num(f[4]);
        Exon e{lend, rend, 0, "", 0, 0, '+'};
        if (junction_style) {
            sv chr;
            int64_t ol, orr;
            char o;
            if (!orig_coord_attr(info, chr, ol, orr, o))
                die("Error, cannot parse original coordinate info from %.*s", int(info.size()), info.data());
            e.chr = std::string(chr);
            e.orient = o;
            e.end5 = o == '+' ? ol : orr;
            e.end3 = o == '+' ? orr : ol;
        }
        const std::string scaff(f[0]);
        auto it = scaffolds.find(scaff);
        if (it == scaffolds.end()) { it = scaffolds.emplace(scaff, Scaffold()).first; order.push_back(scaff); }
        Scaffold& s = it->second;
        auto g = s.gene_idx.find(std::string(label));
        if (g == s.gene_idx.end()) {
            g = s.gene_idx.emplace(std::string(label), uint32_t(s.genes.size())).first;
            s.genes.emplace_back(label);
            s.gene_lend.push_back(std::min(lend, rend));
            s.gene_rend.push_back(std::max(lend, rend));
        }
        e.gene = g->second;
        s.gene_lend[e.gene] = std::min({s.gene_lend[e.gene], lend, rend});
        s.gene_rend[e.gene] = std::max({s.gene_rend[e.gene], lend, rend});
        if (!junction_style) {
            sv oc;
            if (!quoted_attr(info, "orig_coord_info \"", oc))
                die("Error, cannot parse orig_coord_info from %.*s", int(info.size()), info.data());
            std::vector<sv> parts;
            size_t a = 0;
            while (true) { size_t b = oc.find(',', a); parts.push_back(oc.substr(a, b == sv::npos ? sv::npos : b - a)); if (b == sv::npos) break; a = b + 1; }
            while (parts.size() < 4) parts.push_back(sv());
            const std::string chr(parts[0]), ori(parts[3]);
            s.orig_at[lend] = chr + ":" + std::string(parts[1]) + ":" + ori;
            s.orig_at[rend] = chr + ":" + std::string(parts[2]) + ":" + ori;
            bool seen = false;
            for (const auto& eb : s.exon_bounds) if (eb.first == lend && eb.second == rend) { seen = true; break; }
            if (!seen) s.exon_bounds.emplace_back(lend, rend);
        }
        s.exons.push_back(std::move(e));
    }
    for (auto& [name, s] : scaffolds) {
        std::vector<int32_t> keys;
        for (uint32_t i = 0; i < s.exons.size(); i++)
            if (s.exons[i].lend != s.exons[i].rend) {
                s.by_lend.push_back(i);
                keys.push_back(int32_t(s.exons[i].lend));
                s.max_len = std::max(s.max_len, s.exons[i].rend - s.exons[i].lend);
            }
        const std::vector<uint32_t> ranks = interval_tree_fetch_ranks(keys);
        for (size_t k = 0; k < s.by_lend.size(); k++) s.exons[s.by_lend[k]].fetch_rank = ranks[k];
        std::stable_sort(s.by_lend.begin(), s.by_lend.end(), [&](uint32_t a, uint32_t b) { return s.exons[a].lend < s.exons[b].lend; });
    }
}

// The gene structs sorted by lend, partition_gene_structs() when there are more than two, and
// the bounds between the left and right genes.
// Returns the error the Perl dies with, or "" once the bounds are set.
std::string try_bounds(const std::string& name, Scaffold& s) {
    if (s.bounds_done) return "";
    std::vector<uint32_t> g(s.genes.size());
    for (uint32_t i = 0; i < g.size(); i++) g[i] = i;
    std::stable_sort(g.begin(), g.end(), [&](uint32_t a, uint32_t b) { return s.gene_lend[a] < s.gene_lend[b]; });
    if (g.size() < 2) return "Error, fusion contig " + name + " has fewer than two genes";
    if (g.size() > 2) {
        const sv sym = gene_symbol(s.genes[g[0]]);
        std::vector<uint32_t> left{g[0]}, right;
        for (size_t i = 1; i < g.size(); i++) (gene_symbol(s.genes[g[i]]) == sym ? left : right).push_back(g[i]);
        if (right.empty()) return "Error, couldn't partition gene structs across contig breakpoint: " + name;
        std::stable_sort(left.begin(), left.end(), [&](uint32_t a, uint32_t b) { return s.gene_rend[a] < s.gene_rend[b]; });
        std::stable_sort(right.begin(), right.end(), [&](uint32_t a, uint32_t b) { return s.gene_lend[a] < s.gene_lend[b]; });
        g = {left.back(), right.front()};
    }
    s.left = g[0];
    s.right = g[1];
    s.bound_left = s.gene_rend[s.left];
    s.bound_right = s.gene_lend[s.right];
    if (s.bound_left > s.bound_right)
        return "Error, bounds out of order: " + std::to_string(s.bound_left) + " ! <  " + std::to_string(s.bound_right);
    s.bounds_done = true;
    return "";
}

void compute_bounds(const std::string& name, Scaffold& s) {
    const std::string e = try_bounds(name, s);
    if (!e.empty()) die("%s", e.c_str());
}



// ---------------------------------------------------------------- BLAST seq-similar regions

}  // namespace

// $BLAST_ALIGNS_IDX->get_value("A--B"), decoded. The key is tried at each "--" in turn.
bool seq_similar(const PairTable& t, sv key, SeqSim& out) {
    for (size_t k = key.find("--"); k != sv::npos; k = key.find("--", k + 1)) {
        sv v;
        if (!t.find(key.substr(0, k), key.substr(k + 2), v)) continue;
        const int32_t* c = reinterpret_cast<const int32_t*>(v.data());
        const uint32_t na = uint32_t(c[0]), nb = uint32_t(c[1]);
        if (na == kPlaceholderCount) die("malformed JSON string for %.*s (the genome library's test entry)", int(key.size()), key.data());
        out.a.clear(); out.b.clear();
        const int32_t* r = c + 2;
        for (uint32_t i = 0; i < na; i++, r += 2) out.a.emplace_back(r[0], r[1]);
        for (uint32_t i = 0; i < nb; i++, r += 2) out.b.emplace_back(r[0], r[1]);
        return true;
    }
    return false;
}

namespace {

// The common tail of both scripts' exceedingly_overlaps_homologous_segment().
bool mostly_seq_similar(const std::vector<std::pair<int64_t, int64_t>>& read_coords, int64_t read_len,
                        const std::vector<std::pair<int64_t, int64_t>>& sim, bool sim_outer) {
    std::vector<std::pair<int64_t, int64_t>> ov;
    auto add = [&](int64_t rl, int64_t rr, int64_t gl, int64_t gr) {
        if (gl < rr && gr > rl) {
            int64_t c[4] = {rl, rr, gl, gr};
            std::sort(c, c + 4);
            ov.emplace_back(c[1], c[2]);
        }
    };
    if (sim_outer) {
        for (const auto& s : sim)
            for (const auto& r : read_coords) add(r.first, r.second, std::min(s.first, s.second), std::max(s.first, s.second));
    } else {
        for (const auto& r : read_coords)
            for (const auto& s : sim) add(r.first, r.second, std::min(s.first, s.second), std::max(s.first, s.second));
    }
    if (ov.empty()) return false;
    return double(union_length(ov)) / double(read_len) > 0.5;
}

void write_all(FILE* f, const std::string& s, const char* what) {
    if (!s.empty() && std::fwrite(s.data(), 1, s.size(), f) != s.size()) die("cannot write %s", what);
}

// ================================================================ junction reads

struct Hit { const Exon* e; int64_t g_l, g_r, r5, r3; };

struct JunctionOpts {
    long min_per_id = 96, min_small = 10, min_large = 25, max_clip = 10;
    double min_entropy = 1.2;
    bool no_seq_sim = false, ignore_num_hits = false;
    int threads = 1;
};

// get_junction_coord_token(); "" if no candidate. Counts exact score ties between different
// tokens in `ties`.
std::string junction_token(const Scaffold& s, std::vector<Hit> hits, long& ties, int64_t& brkpt_a) {
    std::stable_sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.g_l < b.g_l; });
    struct Cand { size_t i, j; int64_t di, dj; double score; };
    std::vector<Cand> cands;
    for (size_t i = 0; i + 1 < hits.size(); i++) {
        const sv gi = gene_symbol(s.genes[hits[i].e->gene]);
        for (size_t j = i + 1; j < hits.size(); j++) {
            if (!(hits[i].e->rend < hits[j].e->lend)) continue;
            const sv gj = gene_symbol(s.genes[hits[j].e->gene]);
            if (gi != gj && (std::llabs(hits[i].r3 - hits[j].r5) == 1 || std::llabs(hits[i].r5 - hits[j].r3) == 1)) {
                const int64_t di = hits[i].g_r - hits[i].e->rend, dj = hits[j].g_l - hits[j].e->lend;
                cands.push_back({i, j, di, dj, std::sqrt(double(di) * double(di) + double(dj) * double(dj))});
            }
        }
    }
    if (cands.empty()) return "";
    std::stable_sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) { return a.score < b.score; });
    auto token = [&](const Cand& c) {
        const Hit& hi = hits[c.i];
        const Hit& hj = hits[c.j];
        const int64_t lb = hi.e->orient == '+' ? hi.e->end3 + c.di : hi.e->end3 - c.di;
        const int64_t rb = hj.e->orient == '+' ? hj.e->end5 + c.dj : hj.e->end5 - c.dj;
        char buf[96];
        std::string t = s.genes[hi.e->gene];
        std::snprintf(buf, sizeof buf, "\t%lld\t", (long long)hi.g_r);
        t += buf;
        std::snprintf(buf, sizeof buf, ":%lld:%c\t", (long long)lb, hi.e->orient);
        t += hi.e->chr + buf + s.genes[hj.e->gene];
        std::snprintf(buf, sizeof buf, "\t%lld\t", (long long)hj.g_l);
        t += buf;
        std::snprintf(buf, sizeof buf, ":%lld:%c\t", (long long)rb, hj.e->orient);
        t += hj.e->chr + buf + (c.score == 0 ? "ONLY_REF_SPLICE" : "INCL_NON_REF_SPLICE");
        return t;
    };
    std::string best = token(cands[0]);
    for (size_t k = 1; k < cands.size() && cands[k].score == cands[0].score; k++)
        if (token(cands[k]) != best) { ties++; break; }
    brkpt_a = hits[cands[0].i].g_r;
    return best;
}

// The junction script's convert_from_FI_contig_to_genome_coordinates().
std::vector<std::pair<int64_t, int64_t>> to_genome(const std::vector<Seg>& segs, const std::vector<const Exon*>& exons) {
    std::vector<std::pair<int64_t, int64_t>> out;
    for (const Seg& sg : segs) {
        const int64_t lo = std::min(sg.g_l, sg.g_r), hi = std::max(sg.g_l, sg.g_r);
        const Exon* m = nullptr;
        for (const Exon* e : exons)
            if (e->lend <= hi && e->rend >= lo) { m = e; break; }
        if (!m) continue;
        const int64_t dl = lo - m->lend, dr = m->rend - hi;
        if (m->orient == '+') out.emplace_back(m->end5 + dl, m->end3 - dr);
        else out.emplace_back(m->end5 - dl, m->end3 + dr);
    }
    if (out.empty()) die("Error, couldn't find overlapping exon struct for read coords");
    return out;
}

bool junction_seq_similar(const std::vector<std::pair<int64_t, int64_t>>& sim, const std::vector<Seg>& segs,
                          const std::vector<const Exon*>& exons) {
    std::vector<std::pair<int64_t, int64_t>> g = to_genome(segs, exons);
    int64_t len = 0;
    for (auto& c : g) {
        if (c.first > c.second) std::swap(c.first, c.second);
        len += c.second - c.first + 1;
    }
    return mostly_seq_similar(g, len, sim, false);
}

bool anchor_entropy_ok(sv seq, const Seg& sg, double min_e) {
    const int64_t lo = std::min(sg.r_l, sg.r_r), hi = std::max(sg.r_l, sg.r_r);
    const int64_t start = lo - 1, n = int64_t(seq.size());
    sv sub;
    if (start >= 0 && start <= n) sub = seq.substr(size_t(start), size_t(std::min(hi - lo + 1, n - start)));
    return entropy(sub) >= min_e;
}

int run_junction(const std::string& gtf, const std::string& bam_path, const std::string& lib, const JunctionOpts& o) {
    PairTable align_coords;
    align_coords.open(prep_dir(lib) + "/align_coords.fsf", PairTableKind::AlignCoords, lib);

    note("parsing GTF file: %s", gtf.c_str());
    ScaffoldMap scaffolds;
    std::vector<std::string> scaffold_order;
    parse_gtf(gtf, scaffolds, scaffold_order, true);

    Bam bam;
    load_bam(bam_path, bam, o.threads);

    // count_read_alignments_among_fusion_contigs()
    ankerl::unordered_dense::map<std::string, long> n_on_contigs;
    for (const Rec& r : bam.recs)
        if (r.rname.find("--") != sv::npos) n_on_contigs[full_name(r)]++;

    note("parsing %s", bam_path.c_str());
    // Bounds of every contig up front (the Perl computes them at a contig's first candidate read
    // and dies there if they can't be set: kept as that record's error).
    ankerl::unordered_dense::map<std::string, std::string> bounds_error;
    for (auto& [name, sc] : scaffolds) {
        std::string e = try_bounds(name, sc);
        if (!e.empty()) bounds_error[name] = std::move(e);
    }

    // Each record is judged on its own (in parallel); what passes is gathered in BAM order below.
    struct Pass { size_t ri; std::string token, name; int64_t llen, rlen; };
    struct Chunk { std::vector<Pass> pass; long ties = 0; size_t err_ri = SIZE_MAX; std::string err; };
    const size_t n_rec = bam.recs.size();
    const size_t n_chunks = o.threads > 1 ? std::min<size_t>(n_rec / 4096 + 1, size_t(o.threads) * 8) : 1;
    std::vector<Chunk> chunks(n_chunks);
    parallel_chunks(n_rec, n_chunks, o.threads, [&](size_t begin, size_t end, size_t ci) {
        Chunk& ch = chunks[ci];
        std::string prev_scaff;
        const Scaffold* sc = nullptr;
        std::vector<Seg> segs;
        std::vector<Hit> hits;
        auto error = [&](size_t ri, std::string msg) { ch.err_ri = ri; ch.err = std::move(msg); };
        for (size_t ri = begin; ri < end; ri++) {
            const Rec& r = bam.recs[ri];
            if (r.flag & 0x400) continue;
            const std::string full = full_name(r);
            int64_t nh, nm;
            if (!find_int_tag(r.line, "NH:i:", nh))
                return error(ri, "Error, cannot extract hit count (NH:i:) from sam entry: " + std::string(r.line));
            if (!o.ignore_num_hits) {
                auto it = n_on_contigs.find(full);
                if (nh != (it == n_on_contigs.end() ? 0 : it->second)) continue;
            }
            if (!find_int_tag(r.line, "NM:i:", nm))
                return error(ri, "Error, cannot extract read mismatch count from NM tag of line " + std::string(r.line));
            alignment_coords(r, segs);
            const int64_t alen = alignment_length(segs);
            if (!alen) continue;
            if (double(alen - nm) / double(alen) * 100 < double(o.min_per_id)) continue;
            if (excessive_clipping(r.cigar, o.max_clip)) continue;

            if (r.rname != prev_scaff) {
                auto it = scaffolds.find(std::string(r.rname));
                if (it == scaffolds.end()) continue;   // not a fusion contig
                auto be = bounds_error.find(it->first);
                if (be != bounds_error.end()) return error(ri, be->second);
                sc = &it->second;
                prev_scaff = std::string(r.rname);
            }
            int64_t span_l, span_r;
            genome_span(segs, span_l, span_r);
            if (!(span_l < sc->bound_left && span_r > sc->bound_right)) continue;

            // hits_exon_bound(): 1-base blocks are skipped without taking their read range
            hits.clear();
            size_t rd = 0;
            for (const Seg& sg : segs) {
                if (sg.g_l == sg.g_r) continue;
                const int64_t r5 = segs[rd].r_l, r3 = segs[rd].r_r;   // rd <= this segment's index
                rd++;
                const int64_t from = sg.g_l - sc->max_len;
                auto it = std::lower_bound(sc->by_lend.begin(), sc->by_lend.end(), from,
                                           [&](uint32_t e, int64_t v) { return sc->exons[e].lend < v; });
                const size_t first = hits.size();
                for (; it != sc->by_lend.end() && sc->exons[*it].lend < sg.g_r; ++it) {
                    const Exon& e = sc->exons[*it];
                    if (sg.g_l < e.rend) hits.push_back({&e, sg.g_l, sg.g_r, r5, r3});
                }
                std::sort(hits.begin() + first, hits.end(), [](const Hit& a, const Hit& b) { return a.e->fetch_rank < b.e->fetch_rank; });
            }
            if (hits.size() < 2) continue;
            {
                ankerl::unordered_dense::set<sv> genes;
                for (const Hit& h : hits) genes.insert(gene_symbol(sc->genes[h.e->gene]));
                if (genes.size() < 2) continue;
            }
            int64_t brkpt_a = 0;
            std::string token = junction_token(*sc, hits, ch.ties, brkpt_a);
            if (token.empty()) continue;

            // divide_junction_read_at_breakpoint()
            std::vector<Seg> left, right;
            for (const Seg& sg : segs) (sg.g_r <= brkpt_a ? left : right).push_back(sg);
            auto by_read = [](const Seg& a, const Seg& b) { return a.r_l < b.r_l; };
            std::vector<Seg> lr = left, rr = right;
            std::stable_sort(lr.begin(), lr.end(), by_read);
            std::stable_sort(rr.begin(), rr.end(), by_read);
            // an empty side reads as undef in the Perl: anchor length 1, which fails
            const int64_t llen = lr.empty() ? 1 : std::llabs(lr.back().r_r - lr.back().r_l) + 1;
            const int64_t rlen = rr.empty() ? 1 : std::llabs(rr.front().r_r - rr.front().r_l) + 1;
            if (!(llen >= o.min_small && rlen >= o.min_small) || lr.empty() || rr.empty()) continue;
            if (!(anchor_entropy_ok(r.seq, lr.back(), o.min_entropy) && anchor_entropy_ok(r.seq, rr.front(), o.min_entropy))) continue;

            // sequence similarity between the gene pair at the mapped locations
            std::vector<sv> tf = split_all_tabs(token, 8);
            const sv gene_a = tf[0], gene_b = tf[3];
            const std::string pair = std::string(gene_symbol(gene_a)) + "--" + std::string(gene_symbol(gene_b));
            SeqSim sim;
            if (!o.no_seq_sim && seq_similar(align_coords, pair, sim)) {
                std::vector<const Exon*> ea, eb;
                for (const Hit& h : hits) {
                    if (sc->genes[h.e->gene] == gene_a) ea.push_back(h.e);
                    if (sc->genes[h.e->gene] == gene_b) eb.push_back(h.e);
                }
                if (junction_seq_similar(sim.a, left, ea) || junction_seq_similar(sim.b, right, eb)) continue;
            }
            const std::string rg = read_group(r.line);
            ch.pass.push_back({ri, std::move(token), rg.empty() ? full : "&" + rg + "@" + full, llen, rlen});
        }
    });

    std::vector<char> capture(n_rec, 0);
    ankerl::unordered_dense::map<std::string, uint32_t> token_idx;
    std::vector<std::string> tokens;
    std::vector<std::vector<std::string>> token_reads;
    std::vector<long> large_left, large_right;
    long ties = 0;
    for (Chunk& ch : chunks) {
        // A record the Perl would die on: everything before it in this chunk was gathered.
        for (Pass& ps : ch.pass) {
            if (ps.ri > ch.err_ri) break;
            capture[ps.ri] = 1;
            auto t = token_idx.find(ps.token);
            if (t == token_idx.end()) {
                t = token_idx.emplace(ps.token, uint32_t(tokens.size())).first;
                tokens.push_back(std::move(ps.token));
                token_reads.emplace_back();
                large_left.push_back(0);
                large_right.push_back(0);
            }
            token_reads[t->second].push_back(std::move(ps.name));
            if (ps.llen >= o.min_large) large_left[t->second]++;
            if (ps.rlen >= o.min_large) large_right[t->second]++;
        }
        if (!ch.err.empty()) die("%s", ch.err.c_str());
        ties += ch.ties;
    }
    if (ties) note("%ld reads had an exact score tie between different junction tokens", ties);

    std::string out;
    for (size_t i = 0; i < bam.recs.size(); i++)
        if (capture[i]) { out.append(bam.recs[i].line); out.push_back('\n'); }
    write_all(stdout, out, "stdout");
    std::fflush(stdout);

    note("writing fusion junction support info");
    std::vector<uint32_t> ord(tokens.size());
    for (uint32_t i = 0; i < ord.size(); i++) ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) { return token_reads[a].size() < token_reads[b].size(); });
    std::reverse(ord.begin(), ord.end());
    std::string info = "LeftGene\tLeftLocalBreakpoint\tLeftBreakpoint\tRightGene\tRightLocalBreakpoint\tRightBreakpoint\t"
                       "SpliceType\tJunctionReadCount\tLargeAnchorSupport\tJunctionReads\n";
    for (uint32_t i : ord) {
        info += tokens[i];
        info += "\t" + std::to_string(token_reads[i].size()) + "\t" + ((large_left[i] && large_right[i]) ? "YES" : "NO") + "\t";
        for (size_t k = 0; k < token_reads[i].size(); k++) { if (k) info += ','; info += token_reads[i][k]; }
        info += '\n';
    }
    const std::string info_path = bam_path + ".fusion_junction_info";
    FILE* f = std::fopen(info_path.c_str(), "w");
    if (!f) die("Error, cannot write to file: %s", info_path.c_str());
    write_all(f, info, info_path.c_str());
    if (std::fclose(f) != 0) die("cannot write %s", info_path.c_str());
    return 0;
}

// ================================================================ spanning reads

struct SpanOpts {
    long min_per_id = 96, max_clip = 10;
    double min_entropy = 1.2;
    bool no_seq_sim = false, ignore_num_hits = false;
    int threads = 1;
};

constexpr int64_t kFuzz = 5;
constexpr long kMaxReadsPerPos = 10000;

struct Mate {
    int64_t span_l, span_r;
    char strand;
    std::string rg;
    int64_t nh, contig_hits;
};

struct Frag {
    std::string core;
    long count = 0;
    bool has[2] = {false, false};
    Mate m[2];
};

struct SpanState {
    ScaffoldMap scaffolds;
    ankerl::unordered_dense::map<std::string, std::vector<std::string>> fusion_junctions;   // fusion -> "a-b", file order
    ankerl::unordered_dense::map<std::string, std::string> breakpoint_info;                 // "fusion|a-b" -> 7 fields
    ankerl::unordered_dense::map<std::string, std::string> spanning_only_info;              // scaffold -> 7 fields
    ankerl::unordered_dense::set<std::string> want;                                         // "scaffold|core"
    std::string table;
};

// capture_spanning_frags(); `buffer_scaffold` is the scaffold the fragments were collected on.
void capture_spanning_frags(SpanState& st, const std::string& scaffold, const std::string& buffer_scaffold,
                            const std::vector<Frag>& frags, bool ignore_num_hits) {
    note("spanning read extraction for %s", scaffold.c_str());
    auto si = st.scaffolds.find(scaffold);
    if (si == st.scaffolds.end() || !si->second.bounds_done)
        die("Can't use an undefined value as an ARRAY reference (no gene bounds for %s)", scaffold.c_str());
    const int64_t bl = si->second.bound_left, br = si->second.bound_right;
    if (scaffold != buffer_scaffold) return;   // the Perl looks the fragments up under the wrong scaffold

    std::map<std::string, std::vector<std::string>> spanning;
    std::map<std::string, std::pair<std::vector<std::string>, std::vector<std::string>>> contrary;
    // The contig's junction breakpoints, parsed once: per breakpoint, its key and its read lists
    // (moved into the maps above at the end, so each list keeps the fragments' order).
    struct Bp { int64_t l, r; std::string key; std::vector<std::string> span, left, right; bool has_span = false, has_contrary = false; };
    std::vector<Bp> bp_list;
    if (auto bps = st.fusion_junctions.find(scaffold); bps != st.fusion_junctions.end())
        for (const std::string& bp : bps->second) {
            const size_t d = bp.find('-');
            bp_list.push_back({perl_num(sv(bp).substr(0, d)), perl_num(sv(bp).substr(d + 1)), scaffold + "|" + bp, {}, {}, {}});
        }
    // Lists per breakpoint keep the Perl's order only when no two lists share a key: a breakpoint
    // listed twice, or one whose key is the spanning-only key. Then each fragment goes straight to
    // the maps, as the Perl does.
    const std::string bounds_key = scaffold + "|" + std::to_string(bl) + "-" + std::to_string(br);
    bool shared_keys = false;
    {
        ankerl::unordered_dense::set<std::string> seen{bounds_key};
        for (const Bp& bp : bp_list)
            if (!seen.insert(bp.key).second) { shared_keys = true; break; }
    }
    for (const Frag& fr : frags) {
        if (fr.count > 2) continue;
        std::vector<Mate> pc;
        for (int k = 0; k < 2; k++) if (fr.has[k]) pc.push_back(fr.m[k]);
        if (pc.size() == 1) { pc.push_back(pc[0]); pc[0].strand = '+'; pc[1].strand = '-'; }
        std::stable_sort(pc.begin(), pc.end(), [](const Mate& a, const Mate& b) { return a.span_l < b.span_l; });
        const int64_t ll = pc[0].span_l, lr = pc[0].span_r, rl = pc[1].span_l, rr = pc[1].span_r;
        const std::string rg = pc[0].rg;
        if (!(pc[0].strand == '+' && pc[1].strand == '-')) continue;
        bool is_span = false;
        if (lr <= bl && rl >= br &&
            (ignore_num_hits || (pc[0].nh == pc[0].contig_hits && pc[1].nh == pc[1].contig_hits))) {
            is_span = true;
            st.want.insert(scaffold + "|" + fr.core);
        }
        const std::string frag = rg.empty() ? fr.core : "&" + rg + "@" + fr.core;
        bool assigned = false;
        for (Bp& bp : bp_list) {
            if (is_span) {
                if (lr <= bp.l + kFuzz && bp.r - kFuzz < rl) {
                    if (shared_keys) spanning[bp.key].push_back(frag);
                    else { bp.span.push_back(frag); bp.has_span = true; }
                    assigned = true;
                }
            } else if (ll < bp.l && bp.l < rr && rr < br) {
                if (shared_keys) contrary[bp.key].first.push_back(frag);
                else { bp.left.push_back(frag); bp.has_contrary = true; }
            } else if (ll < bp.r && bp.r < rr && ll > bl) {
                if (shared_keys) contrary[bp.key].second.push_back(frag);
                else { bp.right.push_back(frag); bp.has_contrary = true; }
            }
        }
        if (is_span && !assigned) spanning[bounds_key].push_back(frag);
    }
    // Each key has one list here, so moving the lists in gives the Perl's maps.
    for (Bp& bp : bp_list) {
        if (bp.has_span) spanning[bp.key] = std::move(bp.span);
        if (bp.has_contrary) contrary[bp.key] = {std::move(bp.left), std::move(bp.right)};
    }

    std::vector<std::string> keys;
    for (const auto& [k, v] : spanning) keys.push_back(k);
    for (const auto& [k, v] : contrary) if (!spanning.count(k)) keys.push_back(k);
    std::sort(keys.begin(), keys.end());
    for (const std::string& key : keys) {
        const size_t bar = key.find('|');
        const std::string fusion = key.substr(0, bar);
        std::string info;
        if (auto b = st.breakpoint_info.find(key); b != st.breakpoint_info.end()) info = b->second;
        else if (auto so = st.spanning_only_info.find(fusion); so != st.spanning_only_info.end()) info = so->second;
        else die("Error, no fusion info for [%s] ", fusion.c_str());
        static const std::vector<std::string> none;
        const std::vector<std::string>& sp = spanning.count(key) ? spanning[key] : none;
        const std::vector<std::string>& cl = contrary.count(key) ? contrary[key].first : none;
        const std::vector<std::string>& cr = contrary.count(key) ? contrary[key].second : none;
        auto join = [](const std::vector<std::string>& v) {
            std::string s;
            for (size_t i = 0; i < v.size(); i++) { if (i) s += ','; s += v[i]; }
            return s;
        };
        auto join_dot = [&](const std::vector<std::string>& v) { std::string s = join(v); return (s.empty() || s == "0") ? std::string(".") : s; };
        st.table += info + "\t" + std::to_string(sp.size()) + "\t" + join(sp) + "\t" + std::to_string(cl.size()) + "\t" +
                    join_dot(cl) + "\t" + std::to_string(cr.size()) + "\t" + join_dot(cr) + "\n";
    }
}

int run_spanning(const std::string& gtf, const std::string& bam_path, const std::string& junction_info,
                 const std::string& lib, const SpanOpts& o) {
    PairTable align_coords;
    align_coords.open(prep_dir(lib) + "/align_coords.fsf", PairTableKind::AlignCoords, lib);

    SpanState st;
    std::vector<std::string> scaffold_order;
    parse_gtf(gtf, st.scaffolds, scaffold_order, false);
    for (const std::string& name : scaffold_order) {
        Scaffold& s = st.scaffolds[name];
        compute_bounds(name, s);
        auto orig = [&](int64_t c) { auto it = s.orig_at.find(c); return it == s.orig_at.end() ? std::string() : it->second; };
        st.spanning_only_info[name] = s.genes[s.left] + "\t" + std::to_string(s.bound_left) + "\t" + orig(s.bound_left) + "\t" +
                                      s.genes[s.right] + "\t" + std::to_string(s.bound_right) + "\t" + orig(s.bound_right) +
                                      "\tNO_JUNCTION_READS_IDENTIFIED";
    }

    // the junction-read breakpoints
    ankerl::unordered_dense::set<std::string> junction_reads;
    {
        FILE* fh = std::fopen(junction_info.c_str(), "r");
        if (!fh) die("error, cannot open file %s", junction_info.c_str());
        std::string text;
        char buf[1 << 16];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof buf, fh)) > 0) text.append(buf, n);
        std::fclose(fh);
        const char* p = text.data();
        const char* end = p + text.size();
        if (p >= end) die("Error, no header row read.");
        std::vector<sv> hdr = split_all_tabs(next_line(p, end), 64);
        auto col = [&](const char* name) {
            for (size_t i = 0; i < hdr.size(); i++) if (hdr[i] == name) return int(i);
            die("Error, %s lacks column %s", junction_info.c_str(), name);
        };
        const int cLG = col("LeftGene"), cLL = col("LeftLocalBreakpoint"), cLB = col("LeftBreakpoint"), cRG = col("RightGene"),
                  cRL = col("RightLocalBreakpoint"), cRB = col("RightBreakpoint"), cST = col("SpliceType"), cJR = col("JunctionReads");
        sv f[64];
        while (p < end) {
            sv line = next_line(p, end);
            if (line.empty()) break;   // <$fh> returns "\n", which is true, but has no fields: the Perl dies
            const int nf = split_tabs(line, f, 64);
            if (nf != int(hdr.size())) die("Error, line: [%.*s] is lacking %zu fields", int(line.size()), line.data(), hdr.size());
            const sv reads = f[cJR];
            for (size_t a = 0; a <= reads.size();) {
                size_t b = reads.find(',', a);
                if (b == sv::npos) b = reads.size();
                sv rd = reads.substr(a, b - a);
                if (rd.size() >= 2 && rd[rd.size() - 2] == '/' && (rd.back() == '1' || rd.back() == '2')) rd.remove_suffix(2);
                if (!rd.empty()) junction_reads.insert(std::string(rd));
                a = b + 1;
            }
            const std::string fusion = std::string(gene_symbol(f[cLG])) + "--" + std::string(gene_symbol(f[cRG]));
            const std::string bp = std::string(f[cLL]) + "-" + std::string(f[cRL]);
            st.fusion_junctions[fusion].push_back(bp);
            st.breakpoint_info[fusion + "|" + bp] = std::string(f[cLG]) + "\t" + std::string(f[cLL]) + "\t" + std::string(f[cLB]) + "\t" +
                                                    std::string(f[cRG]) + "\t" + std::string(f[cRL]) + "\t" + std::string(f[cRB]) + "\t" +
                                                    std::string(f[cST]);
        }
    }

    Bam bam;
    load_bam(bam_path, bam, o.threads);
    note("counting read alignments among fusion contigs");
    ankerl::unordered_dense::map<std::string, long> n_on_contigs;
    for (const Rec& r : bam.recs)
        if (r.rname.find("--") != sv::npos) n_on_contigs[full_name(r)]++;

    st.table = "LeftGene\tLeftLocalBreakpoint\tLeftBreakpoint\tRightGene\tRightLocalBreakpoint\tRightBreakpoint\tSpliceType\t"
               "SpanningFragCount\tSpanningFrags\tNumCounterFusionLeft\tCounterFusionLeftReads\tNumCounterFusionRight\t"
               "CounterFusionRightReads\n";
    // Each record is judged on its own (in parallel): a failure line, or the mate it gives. The
    // fragments are then gathered in BAM order, where the contig changes and the per-position
    // counter depend on every record before.
    struct Pass { int64_t pos; std::string full, core; int pair_end; Mate m; };
    struct Event { size_t ri; uint32_t pass; };   // a non-duplicate record on a fusion contig
    static constexpr uint32_t kNoPass = UINT32_MAX;
    struct Chunk { std::string failed; std::vector<Pass> pass; std::vector<Event> events; size_t err_ri = SIZE_MAX; std::string err; };
    const size_t n_rec = bam.recs.size();
    const size_t n_chunks = o.threads > 1 ? std::min<size_t>(n_rec / 4096 + 1, size_t(o.threads) * 8) : 1;
    std::vector<Chunk> chunks(n_chunks);
    parallel_chunks(n_rec, n_chunks, o.threads, [&](size_t begin, size_t end, size_t ci) {
        Chunk& ch = chunks[ci];
        std::vector<Seg> segs;
        SeqSim sim;
        std::string prev_name;
        const Scaffold* sp = nullptr;
        bool looked = false;
        for (size_t ri = begin; ri < end; ri++) {
            const Rec& r = bam.recs[ri];
            if (!looked || r.rname != prev_name) {
                looked = true;
                auto si = st.scaffolds.find(std::string(r.rname));
                sp = si == st.scaffolds.end() ? nullptr : &si->second;
                prev_name = std::string(r.rname);
            }
            if (!sp) continue;
            const Scaffold& s = *sp;
            const std::string& scaffold = prev_name;
            const sv read_name = r.qname;
            auto fail = [&](const char* why, const std::string& extra = std::string()) {
                ch.failed += scaffold;
                ch.failed += '\t';
                ch.failed += read_name;
                ch.failed += '\t';
                ch.failed += why;
                if (!extra.empty()) { ch.failed += '\t'; ch.failed += extra; }
                ch.failed += '\n';
            };
            if (r.flag & 0x400) { fail("duplicate"); continue; }
            ch.events.push_back({ri, kNoPass});
            int64_t nm, nh;
            if (!find_int_tag(r.line, "NM:i:", nm)) {
                ch.err_ri = ri;
                ch.err = "Error, cannot extract mismatch count from NM tag of line: " + std::string(r.line);
                return;
            }
            alignment_coords(r, segs);
            const int64_t alen = alignment_length(segs);
            if (!alen) { fail("no_align_length"); continue; }
            const double per_id = double(alen - nm) / double(alen) * 100;
            if (per_id < double(o.min_per_id)) { fail("low_per_id", perl_g(per_id)); continue; }
            if (!find_int_tag(r.line, "NH:i:", nh)) {
                ch.err_ri = ri;
                ch.err = "Error, cannot extract hit count (NH:i:) from " + std::string(r.line);
                return;
            }
            if (scaffold.find("IGH") == std::string::npos && excessive_clipping(r.cigar, o.max_clip)) {
                fail("excessive_softclipping", std::string(r.cigar));
                continue;
            }
            const bool paired = r.flag & 0x1;
            if (!((paired && (r.rnext == r.rname || r.rnext == "=")) || !paired)) { fail("discordant_pair"); continue; }
            if (junction_reads.count(std::string(core_name(r.qname)))) { fail("known_junction_read"); continue; }
            int64_t span_l, span_r;
            genome_span(segs, span_l, span_r);
            if (!(span_r <= s.bound_left || span_l >= s.bound_right)) { fail("overlaps_breakpoint"); continue; }
            const bool left_side = span_r <= s.bound_left;
            const char strand = (r.flag & 0x10) ? '-' : '+';
            const double ent = entropy(r.seq);
            if (!(ent >= o.min_entropy)) { fail("low_entropy", perl_g(ent)); continue; }

            // get_overlapping_exons(): (segment, exon) pairs; the order doesn't change the result
            std::vector<std::pair<int64_t, int64_t>> read_genome;
            bool any = false;
            const bool check_sim = !o.no_seq_sim;
            bool have_sim = false, sim_looked = false;
            for (const Seg& sg : segs)
                for (const auto& eb : s.exon_bounds)
                    if (eb.first < sg.g_r && eb.second > sg.g_l) {
                        any = true;
                        if (!check_sim) continue;
                        if (!sim_looked) { have_sim = seq_similar(align_coords, scaffold, sim); sim_looked = true; }
                        if (!have_sim) continue;
                        // convert_from_FI_contig_to_genome_coordinates() via orig_coord_info
                        const int64_t lo = std::min(sg.g_l, sg.g_r), hi = std::max(sg.g_l, sg.g_r);
                        auto at = [&](int64_t c) {
                            auto it = s.orig_at.find(c);
                            if (it == s.orig_at.end()) return int64_t(0);
                            const std::string& v = it->second;
                            const size_t a = v.find(':');
                            if (a == std::string::npos) return int64_t(0);
                            return perl_num(sv(v).substr(a + 1));
                        };
                        const int64_t e5 = at(eb.first), e3 = at(eb.second);
                        const int64_t dl = lo - eb.first, dr = eb.second - hi;
                        int64_t nl, nr;
                        if (e5 < e3) { nl = e5 + dl; nr = e3 - dr; }
                        else { nl = e5 - dl; nr = e3 + dr; }
                        read_genome.emplace_back(std::min(nl, nr), std::max(nl, nr));
                    }
            if (!any) { fail("lacks_exon_overlap"); continue; }
            if (have_sim) {
                int64_t len = 0;
                for (const Seg& sg : segs) len += std::max(sg.g_l, sg.g_r) - std::min(sg.g_l, sg.g_r) + 1;
                if (mostly_seq_similar(read_genome, len, left_side ? sim.a : sim.b, true)) { fail("seq_similar_region_alignment"); continue; }
            }

            Pass ps;
            ps.pos = r.pos;
            ps.full = full_name(r);
            ps.core = ps.full;
            ps.pair_end = 1;
            const std::string& full = ps.full;
            if (full.size() >= 3 && full[full.size() - 2] == '/' && (full.back() == '1' || full.back() == '2')) {
                const std::string c = full.substr(0, full.size() - 2);
                bool no_space = !c.empty();
                for (char chr : c) if (is_perl_space(chr)) { no_space = false; break; }
                if (no_space) { ps.core = c; ps.pair_end = full.back() - '0'; }
            }
            auto hc = n_on_contigs.find(full);
            ps.m = {span_l, span_r, strand, read_group(r.line), nh, hc == n_on_contigs.end() ? 0 : hc->second};
            ch.events.back().pass = uint32_t(ch.pass.size());
            ch.pass.push_back(std::move(ps));
        }
    });
    for (const Chunk& ch : chunks)
        if (!ch.err.empty()) die("%s", ch.err.c_str());

    // Runs of records on one contig, in BAM order: the fragment tally restarts at each, so the
    // runs are tallied in parallel and handed to capture_spanning_frags() in order.
    std::string failed;
    for (const Chunk& ch : chunks) failed += ch.failed;
    struct Run { std::string scaffold; std::vector<const Event*> events; const Chunk* chunk_of_first = nullptr; std::vector<Frag> frags; };
    std::vector<Run> runs;
    std::vector<const Chunk*> event_chunk;
    for (const Chunk& ch : chunks)
        for (const Event& ev : ch.events) {
            const sv rname = bam.recs[ev.ri].rname;
            if (runs.empty() || rname != runs.back().scaffold) runs.push_back({std::string(rname), {}, nullptr, {}});
            runs.back().events.push_back(&ev);
            event_chunk.push_back(&ch);
        }
    {
        // which chunk each event's Pass lives in
        size_t k = 0;
        std::vector<std::vector<const Chunk*>> owner(runs.size());
        for (size_t ri = 0; ri < runs.size(); ri++) {
            owner[ri].reserve(runs[ri].events.size());
            for (size_t e = 0; e < runs[ri].events.size(); e++) owner[ri].push_back(event_chunk[k++]);
        }
        parallel_chunks(runs.size(), runs.size(), o.threads, [&](size_t lo, size_t hi, size_t) {
            for (size_t ri = lo; ri < hi; ri++) {
                Run& run = runs[ri];
                ankerl::unordered_dense::map<std::string, uint32_t> frag_idx;
                int64_t prev_pos = 0;
                long pos_counter = 0;
                for (size_t e = 0; e < run.events.size(); e++) {
                    const Event& ev = *run.events[e];
                    if (ev.pass == kNoPass) continue;
                    const Pass& ps = owner[ri][e]->pass[ev.pass];
                    if (ps.pos == prev_pos) pos_counter++;
                    else pos_counter = 1;
                    auto fi = frag_idx.find(ps.core);
                    if (pos_counter < kMaxReadsPerPos || fi != frag_idx.end()) {
                        if (fi == frag_idx.end()) {
                            fi = frag_idx.emplace(ps.core, uint32_t(run.frags.size())).first;
                            run.frags.emplace_back();
                            run.frags.back().core = ps.core;
                        }
                        Frag& fr = run.frags[fi->second];
                        fr.count++;
                        fr.has[ps.pair_end - 1] = true;
                        fr.m[ps.pair_end - 1] = ps.m;
                    }
                    prev_pos = ps.pos;
                }
            }
        });
    }
    // buffer_scaffold is the contig of the last new fragment: the run's own when it has fragments.
    std::string scaffold = n_rec ? std::string(bam.recs.back().rname) : std::string(), buffer_scaffold;
    std::vector<Frag> frags;
    for (size_t ri = 0; ri < runs.size(); ri++) {
        if (!frags.empty()) capture_spanning_frags(st, runs[ri - 1].scaffold, buffer_scaffold, frags, o.ignore_num_hits);
        frags = std::move(runs[ri].frags);
        if (!frags.empty()) buffer_scaffold = runs[ri].scaffold;
    }
    // The Perl's last call passes the last record's scaffold (whatever it was) and no --ignore_num_hits.
    if (!frags.empty()) capture_spanning_frags(st, scaffold, buffer_scaffold, frags, false);

    auto write_file = [](const std::string& path, const std::string& text) {
        FILE* f = std::fopen(path.c_str(), "w");
        if (!f) die("Error, cannot write to %s", path.c_str());
        write_all(f, text, path.c_str());
        if (std::fclose(f) != 0) die("cannot write %s", path.c_str());
    };
    write_file(bam_path + ".fusion_spanning_info", st.table);
    write_file(bam_path + ".failed_reads_during_span_analysis", failed);

    if (!st.want.empty()) {
        std::string out;
        for (const Rec& r : bam.recs)
            if (st.want.count(std::string(r.rname) + "|" + std::string(core_name(r.qname)))) { out.append(r.line); out.push_back('\n'); }
        write_all(stdout, out, "stdout");
    }
    std::fflush(stdout);
    return 0;
}

}  // namespace

double fi_entropy(sv s) { return entropy(s); }

int cmd_fi_junction_reads(int argc, char** argv) {
    std::string gtf, bam, lib;
    JunctionOpts o;
    bool help = false, debug = false;
    Options opt;
    opt.flag("help|h", &help);
    opt.str("gtf-file", &gtf);
    opt.str("bam", &bam);
    opt.str("genome-lib-dir", &lib);
    opt.integer("min-align-per-id", &o.min_per_id);
    opt.integer("max-end-clip", &o.max_clip);
    opt.integer("min-small-anchor", &o.min_small);
    opt.integer("min-large-anchor", &o.min_large);
    opt.number("min-seq-entropy", &o.min_entropy);
    opt.flag("no-seq-sim-filter", &o.no_seq_sim);
    opt.flag("ignore-num-hits", &o.ignore_num_hits);
    opt.flag("debug|d", &debug);
    long threads = 1;
    opt.integer("threads|@", &threads);
    if (!opt.parse(argc, argv) || help || gtf.empty() || bam.empty() || lib.empty()) {
        std::fputs("usage: fsf fi-junction-reads --gtf-file <contigs.gtf> --bam <contigs.bam> --genome-lib-dir <dir> > junc_reads.sam\n"
                   "         [--min-align-per-id 96] [--min-small-anchor 10] [--min-large-anchor 25] [--max-end-clip 10]\n"
                   "         [--min-seq-entropy 1.2] [--no-seq-sim-filter] [--ignore-num-hits] [--threads N]\n"
                   "  Also writes <bam>.fusion_junction_info.\n", stderr);
        return 2;
    }
    o.threads = int(threads);
    return run_junction(gtf, bam, lib, o);
}

int cmd_fi_spanning_reads(int argc, char** argv) {
    std::string gtf, bam, junction_info, lib;
    SpanOpts o;
    bool help = false, debug = false;
    Options opt;
    opt.flag("help|h", &help);
    opt.str("gtf-file", &gtf);
    opt.str("bam", &bam);
    opt.str("junction-info", &junction_info);
    opt.str("genome-lib-dir", &lib);
    opt.integer("min-align-per-id", &o.min_per_id);
    opt.integer("max-end-clip", &o.max_clip);
    opt.number("min-seq-entropy", &o.min_entropy);
    opt.flag("no-seq-sim-filter", &o.no_seq_sim);
    opt.flag("ignore-num-hits", &o.ignore_num_hits);
    opt.flag("debug|d", &debug);
    long threads = 1;
    opt.integer("threads|@", &threads);
    if (!opt.parse(argc, argv) || help || gtf.empty() || bam.empty() || junction_info.empty() || lib.empty()) {
        std::fputs("usage: fsf fi-spanning-reads --gtf-file <contigs.gtf> --bam <contigs.bam> --junction-info <bam.fusion_junction_info>\n"
                   "         --genome-lib-dir <dir> > span_reads.sam\n"
                   "         [--min-align-per-id 96] [--max-end-clip 10] [--min-seq-entropy 1.2] [--no-seq-sim-filter] [--ignore-num-hits] [--threads N]\n"
                   "  Also writes <bam>.fusion_spanning_info and <bam>.failed_reads_during_span_analysis.\n", stderr);
        return 2;
    }
    o.threads = int(threads);
    return run_spanning(gtf, bam, junction_info, lib, o);
}

}  // namespace fsf
