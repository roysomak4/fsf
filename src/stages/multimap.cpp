// fsf multimap: drop-in for STAR-Fusion v1.15.1 util/STAR-Fusion.handle_multimapping_reads.
//
// Reads the map stage's output, groups consecutive lines by read name, and writes a read's lines
// to stdout if they pass, or to --filt_file under a "#<reasons>" line otherwise. A read fails when,
// checked in this order:
//   1. no more than -M percent of its alignments have gene hits on both sides;
//   2. any alignment pairs the same gene on both sides (selfie), genes whose spans overlap by more
//      than 50% of the shorter one, or aligns inside a region the two genes share by sequence
//      similarity (align_coords table);
//   3. the genes hit on the left (or the right) across its alignments are under 50% pairwise
//      homologous (a BLAST pair, or overlapping spans).
// Messages and numbers are written as the Perl writes them.
//
// fsf runs it on --CPU threads (default 8; the Perl stage has one), each on a byte range of the
// input cut at a change of read name, so no read is split; outputs are joined in input order and
// are identical to a single-threaded run.
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <deque>
#include <fcntl.h>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/cigar.hpp"
#include "core/log.hpp"
#include "core/file_util.hpp"
#include "core/gene_spans.hpp"
#include "core/json_scan.hpp"
#include "core/junction.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/pair_table.hpp"
#include "stages/records.hpp"

namespace fsf {
namespace {

constexpr double kMinHomologyCongruence = 50;   // $MIN_MM_HOMOLOGY_CONGRUENCE
constexpr double kMaxPctLocusOverlap = 50;      // $MAX_PCT_LOCUS_OVERLAP
constexpr int kMaxFields = 64;

const char* kUsage =
    "\n##################################################################################################\n\n"
    "Removes chimeric reads that have the following properties:\n\n"
    "    -both chim ends hit the same gene (selfie)\n"
    "    -less than -M percent of the mappings hit any 2 genes (indication of non-specific mappings)\n\n"
    "###################################################################################################\n"
    "#\n"
    "#  Required:\n"
    "#\n"
    "#    --annotated-junctions|J <string>     annotated junctions file, chimeric reads mapped to genes\n"
    "#\n"
    "#    --genome-lib-dir <string>            CTAT genome lib dir\n"
    "#\n"
    "#    --filt-file <string>                 file to write the problematic reads to (those removed).\n"
    "#                                         The primary output (passing reads) is to stdout.\n"
    "#\n"
    "# Optional:\n"
    "#\n"
    "#    --min-pct-mm-nonspecific|M <int>     min pct of multimapping reads that should map to 2 genes\n"
    "#                                         (avoids multimapping reads that lack specificity)\n"
    "#                                           value must be between [1,100] (default: 50)\n"
    "#\n"
    "#    --cpu <int>                          threads (fsf only; default: 8)\n"
    "#\n"
    "###################################################################################################\n\n";

// Gene symbol from a hit's gene_id: s/\^.*$//
sv symbol_of(sv gene_id) {
    size_t caret = gene_id.find('^');
    return caret == sv::npos ? gene_id : gene_id.substr(0, caret);
}

// One alignment of a read, as the filter sees it. From a file line, the gene IDs are decoded from
// its JSON columns; from a map record, they come from its hits.
struct MMLine {
    sv rst_a, cigar_a, rst_b, cigar_b;
    bool has_cigars = false;          // the line has 14 or more columns
    bool left_dot = true, right_dot = true;   // the JSON column is "."
    bool left_gene_id = false, right_gene_id = false;   // the JSON column contains "gene_id"
    uint32_t lb = 0, ln = 0, rb = 0, rn = 0;   // gene IDs: ids[lb, lb+ln) and ids[rb, rb+rn)
};

// One read: its alignments, with the gene IDs they name.
struct MMGroup {
    std::vector<MMLine> lines;
    std::vector<sv> ids;
    std::deque<std::string> decoded;   // storage for IDs decoded from JSON
    void clear() { lines.clear(); ids.clear(); decoded.clear(); }
};

class MultimapFilter {
public:
    MultimapFilter(long min_pct, const GeneSpans& spans, const PairTable& blast_pairs, const PairTable& align_coords)
        : min_pct_(double(min_pct)), blast_pairs_(blast_pairs), align_coords_(align_coords), spans_(spans) {}

    // examine_reads(): the reasons a read fails, or "" if it passes.
    std::string examine(const MMGroup& g) {
        // 1. compute_pct_alns_mapping_to_gene_pairs()
        int paired = 0;
        for (const MMLine& l : g.lines)
            if (l.left_gene_id && l.right_gene_id) paired++;
        const double pct = double(paired) / double(g.lines.size()) * 100;
        if (pct <= min_pct_) {
            char buf[96];
            std::snprintf(buf, sizeof buf, "only Pct (%.2f%%) of alignments had paired gene anchors", pct);
            return buf;
        }
        // 2. contains_selfie_or_homology_region_match()
        std::string fail = selfie_or_homology(g);
        if (!fail.empty()) return "Contains selfie, homology, or repeat match (" + fail + ").";
        // 3. compute_pct_homology_congruence()
        left_.clear();
        right_.clear();
        for (const MMLine& l : g.lines) {
            if (!l.left_dot) for (uint32_t k = 0; k < l.ln; k++) left_.emplace(symbol_of(g.ids[l.lb + k]));
            if (!l.right_dot) for (uint32_t k = 0; k < l.rn; k++) right_.emplace(symbol_of(g.ids[l.rb + k]));
        }
        const double lc = congruence(left_), rc = congruence(right_);
        if (lc < kMinHomologyCongruence || rc < kMinHomologyCongruence)
            return "Fails mulitmapper homology congruence (Left: " + perl_number(lc) + ", Right: " + perl_number(rc) + ")";
        return "";
    }

private:
    std::string selfie_or_homology(const MMGroup& g) {
        for (const MMLine& l : g.lines) {
            if (!l.has_cigars || l.left_dot || l.right_dot) continue;
            int64_t rst_a, rst_b;
            if (!parse_i64(l.rst_a, rst_a) || !parse_i64(l.rst_b, rst_b)) die("non-numeric alignment start in a junction line");
            char bad = 0;
            if (parse_chimeric_cigar(rst_a, l.cigar_a, coords_a_, &bad) != CigarStatus::Ok ||
                parse_chimeric_cigar(rst_b, l.cigar_b, coords_b_, &bad) != CigarStatus::Ok)
                die("Error, cannot parse cigar code [%c]", bad);
            for (uint32_t i = 0; i < l.ln; i++) {
                const sv left = symbol_of(g.ids[l.lb + i]);
                for (uint32_t j = 0; j < l.rn; j++) {
                    const sv right = symbol_of(g.ids[l.rb + j]);
                    if (left == right) return "selfie: " + std::string(left);
                    const double pct = spans_.pct_overlap_shorter(left, right);
                    if (pct > kMaxPctLocusOverlap)
                        return "genes overlap on the genome (" + perl_number(pct) + " of shorter len): " +
                               std::string(left) + ", " + std::string(right);
                    std::string found = seq_similar_region(left, right);
                    if (!found.empty()) return "alignment in seq-similar region between genes: " + found;
                }
            }
        }
        return "";
    }

    // check_read_alignment_to_seq_similar_region()
    std::string seq_similar_region(sv left, sv right) {
        const std::vector<AlignedBlock>* ca = &coords_a_;
        const std::vector<AlignedBlock>* cb = &coords_b_;
        if (left > right) { std::swap(left, right); std::swap(ca, cb); }
        sv v;
        if (!align_coords_.find(left, right, v)) return "";
        const int32_t* c = reinterpret_cast<const int32_t*>(v.data());
        const uint32_t n_a = uint32_t(c[0]), n_b = uint32_t(c[1]);
        if (n_a == kPlaceholderCount)
            die("malformed JSON string for gene pair %.*s--%.*s (the genome library's test entry)",
                int(left.size()), left.data(), int(right.size()), right.data());
        const int32_t* ra = c + 2;
        const int32_t* rb = ra + 2 * n_a;
        std::string hit = any_overlap(*ca, ra, n_a);
        if (!hit.empty()) return std::string(left) + "/" + std::string(right) + " seq_similar overlap on " + std::string(left) + ": " + hit;
        hit = any_overlap(*cb, rb, n_b);
        if (!hit.empty()) return std::string(left) + "/" + std::string(right) + " seq_similar overlap on " + std::string(right) + ": " + hit;
        return "";
    }

    // any_coordsets_overlap()
    static std::string any_overlap(const std::vector<AlignedBlock>& genome, const int32_t* ranges, uint32_t n) {
        for (const AlignedBlock& g : genome)
            for (uint32_t k = 0; k < n; k++) {
                const int64_t al = ranges[2 * k], ar = ranges[2 * k + 1];
                if (g.genome_lend < ar && g.genome_rend > al) {
                    char buf[128];
                    std::snprintf(buf, sizeof buf, "align[%lld-%lld] overlaps seqSimRegion[%lld-%lld]", (long long)al,
                                  (long long)ar, (long long)g.genome_lend, (long long)g.genome_rend);
                    return buf;
                }
            }
        return "";
    }

    // compute_gene_homology_congruence(): the share of gene pairs that are BLAST pairs or overlap.
    double congruence(const ankerl::unordered_dense::set<std::string>& genes) {
        if (genes.size() < 2) return 100;
        const auto& g = genes.values();
        long comparisons = 0, homologous = 0;
        for (size_t i = 0; i + 1 < g.size(); i++)
            for (size_t j = i + 1; j < g.size(); j++) {
                comparisons++;
                if (blast_pairs_.contains(g[i], g[j]) || blast_pairs_.contains(g[j], g[i]) || spans_.overlapping(g[i], g[j]))
                    homologous++;
            }
        return double(homologous) / double(comparisons) * 100;
    }

    double min_pct_;
    const PairTable& blast_pairs_;
    const PairTable& align_coords_;
    const GeneSpans& spans_;
    std::vector<AlignedBlock> coords_a_, coords_b_;
    ankerl::unordered_dense::set<std::string> left_, right_;
};

// Adds one map-stage text line (with or without its newline) to a group, decoding its JSON.
void add_text_line(MMGroup& g, sv raw, std::vector<std::string>& scratch) {
    if (!raw.empty() && raw.back() == '\n') raw.remove_suffix(1);
    sv f[kMaxFields];
    int n = split_tabs(raw, f, kMaxFields);
    if (n > kMaxFields) die("too many columns in [%.*s]", int(raw.size()), raw.data());
    MMLine l;
    if (n >= 14) { l.has_cigars = true; l.rst_a = f[10]; l.cigar_a = f[11]; l.rst_b = f[12]; l.cigar_b = f[13]; }
    if (n >= 2) {
        const sv jl = f[n - 2], jr = f[n - 1];
        l.left_gene_id = jl.find("gene_id") != sv::npos;
        l.right_gene_id = jr.find("gene_id") != sv::npos;
        l.left_dot = jl == ".";
        l.right_dot = jr == ".";
        auto decode = [&](sv json, uint32_t& b, uint32_t& cnt) {
            size_t k;
            if (!json_gene_ids(json, scratch, k)) die("Error trying to decode json string:\n%.*s", int(json.size()), json.data());
            b = uint32_t(g.ids.size());
            cnt = uint32_t(k);
            for (size_t i = 0; i < k; i++) { g.decoded.push_back(scratch[i]); g.ids.push_back(g.decoded.back()); }
        };
        if (!l.left_dot) decode(jl, l.lb, l.ln);
        if (!l.right_dot) decode(jr, l.rb, l.rn);
    } else {
        l.left_dot = l.right_dot = false;   // the Perl would read undefined columns: no genes, no "gene_id"
    }
    g.lines.push_back(l);
}

// Read name (column 10) of a line, without its newline.
sv read_name(sv line) {
    if (!line.empty() && line.back() == '\n') line.remove_suffix(1);
    sv f[11];
    int n = split_tabs(line, f, 11);
    return n > 9 ? f[9] : sv();
}

// The line containing p: [start, end) including its newline.
sv line_at(const char* begin, const char* end, const char* p) {
    const char* s = p;
    while (s > begin && s[-1] != '\n') s--;
    const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(end - p)));
    return sv(s, size_t((nl ? nl + 1 : end) - s));
}

// A chunk start at or after `guess`: a line start whose read name differs from the previous
// non-comment line's, so the Perl would also have ended a read there.
const char* cut_at(const MappedFile& in, const char* guess) {
    const char* b = in.begin();
    const char* e = in.end();
    if (guess <= b) return b;
    if (guess >= e) return e;
    const char* p = guess;
    if (p[-1] != '\n') {
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(e - p)));
        p = nl ? nl + 1 : e;
    }
    // Previous non-comment line.
    sv prev_name;
    bool have_prev = false;
    for (const char* q = p; q > b;) {
        sv l = line_at(b, e, q - 1);
        q = l.data();
        if (l[0] != '#') { prev_name = read_name(l); have_prev = true; break; }
    }
    if (!have_prev) return p;
    while (p < e) {
        sv l = line_at(b, e, p);
        if (l[0] != '#' && read_name(l) != prev_name) break;
        p = l.data() + l.size();
    }
    return p;
}

// One thread: reads in [begin, end), passing reads to `pass`, failing ones to `fail`.
void filter_range(MultimapFilter& filter, const MappedFile& in, const char* begin, const char* end, OutBuf& pass, OutBuf& fail) {
    std::vector<sv> lines;
    MMGroup group;
    std::vector<std::string> scratch;
    sv prev_read;
    bool have_prev = false;
    auto flush = [&] {
        group.clear();
        for (sv l : lines) add_text_line(group, l, scratch);
        std::string reasons = filter.examine(group);
        if (reasons.empty()) {
            for (sv l : lines) pass.put(l);
        } else {
            fail.put('#').put(reasons).put('\n');
            for (sv l : lines) fail.put(l);
            fail.put('\n');
        }
        lines.clear();
    };
    const char* released = begin;
    for (const char* p = begin; p < end;) {
        // Everything before the current read's first line is done with.
        const char* keep = lines.empty() ? p : lines.front().data();
        if (keep - released >= (16 << 20)) { in.release(released, keep); released = keep; }
        const char* start = p;
        const char* nl = static_cast<const char*>(std::memchr(p, '\n', size_t(end - p)));
        p = nl ? nl + 1 : end;
        sv line(start, size_t(p - start));   // with its newline
        if (line[0] == '#') continue;
        sv read = read_name(line);
        if (have_prev && read != prev_read && !lines.empty()) flush();
        lines.push_back(line);
        prev_read = read;
        have_prev = true;
    }
    if (!lines.empty()) flush();
}

}  // namespace

int cmd_multimap(int argc, char** argv) {
    std::string junctions, lib, filt, pass_file;
    long min_pct = 50, cpu = 8;
    bool help = false, debug = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("annotated-junctions|J", &junctions);
    opt.integer("min-pct-mm-nonspecific|M", &min_pct);
    opt.str("filt-file", &filt);
    opt.str("genome-lib-dir", &lib);
    opt.flag("d", &debug);
    opt.integer("cpu", &cpu);
    opt.str("pass-file", &pass_file);   // fsf only: write passing reads here instead of stdout
    if (!opt.parse(argc, argv) || help || junctions.empty() || lib.empty() || filt.empty() || min_pct < 1 || min_pct > 100) {
        std::fputs(kUsage, stderr);
        return 255;
    }
    if (cpu < 1) die("--cpu must be at least 1");
    GeneSpans spans;
    spans.load(lib + "/ref_annot.gtf.gene_spans");
    const std::string prep = prep_dir(lib);
    PairTable blast_pairs, align_coords;
    blast_pairs.open(prep + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
    align_coords.open(prep + "/align_coords.fsf", PairTableKind::AlignCoords, lib);
    MappedFile in = MappedFile::open_or_die(junctions.c_str());
    int filt_fd = create_or_die(filt);
    note("parsing %s, organizing read mapping info", junctions.c_str());

    std::vector<const char*> cuts{in.begin()};
    for (long t = 1; t < cpu; t++)
        cuts.push_back(std::max(cuts.back(), cut_at(in, in.begin() + in.size() / size_t(cpu) * size_t(t))));
    cuts.push_back(in.end());
    std::vector<std::string> pass_parts(static_cast<size_t>(cpu)), fail_parts(static_cast<size_t>(cpu));
    std::vector<std::thread> threads;
    for (long t = 0; t < cpu; t++) {
        pass_parts[size_t(t)] = filt + ".fsf_pass_" + std::to_string(t + 1);
        fail_parts[size_t(t)] = filt + ".fsf_fail_" + std::to_string(t + 1);
        threads.emplace_back([&, t] {
            MultimapFilter filter(min_pct, spans, blast_pairs, align_coords);
            int pfd = create_or_die(pass_parts[size_t(t)]), ffd = create_or_die(fail_parts[size_t(t)]);
            {
                OutBuf pass(pfd), fail(ffd);
                filter_range(filter, in, cuts[size_t(t)], cuts[size_t(t) + 1], pass, fail);
            }
            ::close(pfd);
            ::close(ffd);
        });
    }
    for (auto& th : threads) th.join();
    if (pass_file.empty()) {
        join_parts(1, pass_parts.data(), pass_parts.size());
    } else {
        int pfd = create_or_die(pass_file);
        join_parts(pfd, pass_parts.data(), pass_parts.size());
        if (::close(pfd) != 0) die("cannot close %s: %s", pass_file.c_str(), std::strerror(errno));
    }
    join_parts(filt_fd, fail_parts.data(), fail_parts.size());
    if (::close(filt_fd) != 0) die("cannot close %s: %s", filt.c_str(), std::strerror(errno));
    
    return 0;
}

void run_multimap(const MapResult& m, long min_pct, long cpu, const GeneSpans& spans, const PairTable& blast_pairs,
                  const PairTable& align_coords, std::vector<char>& pass, OutBuf* fail_out) {
    const size_t n = m.recs.size();
    pass.assign(n, 0);
    auto name_of = [&](size_t i) { return read_name(m.line(m.recs[i])); };
    // Thread ranges start where the read name changes, so no read is split.
    const size_t threads_n = size_t(std::max(1L, cpu));
    std::vector<size_t> cuts{0};
    for (size_t t = 1; t < threads_n; t++) {
        size_t c = std::max(cuts.back(), n * t / threads_n);
        while (c > 0 && c < n && name_of(c) == name_of(c - 1)) c++;
        cuts.push_back(std::min(c, n));
    }
    cuts.push_back(n);
    std::vector<std::string> fails(threads_n);
    std::vector<std::thread> threads;
    for (size_t t = 0; t < threads_n; t++)
        threads.emplace_back([&, t] {
            MultimapFilter filter(min_pct, spans, blast_pairs, align_coords);
            MMGroup g;
            OutBuf fail(-1);
            size_t i = cuts[t];
            const char* released = nullptr;
            while (i < cuts[t + 1]) {
                const sv name = name_of(i);
                size_t j = i + 1;
                while (j < cuts[t + 1] && name_of(j) == name) j++;
                g.clear();
                for (size_t k = i; k < j; k++) {
                    const MapRec& r = m.recs[k];
                    sv f[kJunctionCols];
                    split_tabs(m.line(r), f, kJunctionCols);
                    MMLine l;
                    l.has_cigars = true;
                    l.rst_a = f[10]; l.cigar_a = f[11]; l.rst_b = f[12]; l.cigar_b = f[13];
                    l.left_dot = r.na == 0;
                    l.right_dot = r.nb == 0;
                    l.left_gene_id = r.na > 0;
                    l.right_gene_id = r.nb > 0;
                    l.lb = uint32_t(g.ids.size());
                    l.ln = r.na;
                    for (uint32_t h = 0; h < r.na; h++) g.ids.push_back(m.index.genes.name(m.hits[r.hit + h].exon->gene));
                    l.rb = uint32_t(g.ids.size());
                    l.rn = r.nb;
                    for (uint32_t h = 0; h < r.nb; h++) g.ids.push_back(m.index.genes.name(m.hits[r.hit + r.na + h].exon->gene));
                    g.lines.push_back(l);
                }
                std::string reasons = filter.examine(g);
                if (reasons.empty()) {
                    for (size_t k = i; k < j; k++) pass[k] = 1;
                } else if (fail_out) {
                    fail.put('#').put(reasons).put('\n');
                    write_map_lines(m, i, j, fail);
                    fail.put('\n');
                }
                // The junction text of finished records isn't needed again until predict.
                const char* upto = m.junctions.data() + m.recs[i].off;
                if (!released) released = upto;
                else if (upto > released && upto - released >= (16 << 20)) { m.junctions.release(released, upto); released = upto; }
                i = j;
            }
            fails[t] = std::move(fail.raw());
        });
    for (auto& th : threads) th.join();
    if (fail_out)
        for (std::string& f : fails) fail_out->put(f);
}

}  // namespace fsf
