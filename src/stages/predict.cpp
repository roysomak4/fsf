// fsf predict: drop-in for STAR-Fusion v1.15.1 util/STAR-Fusion.predict (with patch 0001).
//
// Reads the multimap filter's passing alignments, pairs each alignment's left and right gene hits
// (same sense; antisense pairs are swapped), and collects per fusion gene pair: junction reads by
// breakpoint (with the reference-splice and long-anchor flags) and spanning fragments. It writes
//   <prefix>.fusion_candidates.preliminary   one row per breakpoint, or one spanning-only row
//   <prefix>.junction_read_names             fusion, breakpoint, read
//   <prefix>.spanning_frag_names             fusion, fragment
//
// Content is the Perl's. Where the Perl's order comes from hash order, fsf uses a fixed rule
// (the Perl output changes with PERL_HASH_SEED there too):
//   - fusions in byte order of their complex name (geneA_id--geneB_id);
//   - a fusion's breakpoints with the reference-splice flag first (the Perl "count" sort counts
//     the breakpoint hash's keys: 2 with the flag, 1 without), then by breakpoint text;
//   - read and fragment names in byte order, in the files and in the comma lists;
//   - candidates sorted by score, LeftBreakpoint, RightBreakpoint, all descending, as the Perl's
//     `reverse sort`; equal keys by complex name, ascending.
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <string>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/cigar.hpp"
#include "core/log.hpp"
#include "core/file_util.hpp"
#include "core/intern.hpp"
#include "core/json_scan.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/delim.hpp"
#include "core/junction.hpp"
#include "stages/records.hpp"

namespace fsf {
namespace {

constexpr double kLongAnchorSize = 25;   // $LONG_ANCHOR_SIZE
constexpr int kMaxFields = 64;

const char* kUsage =
    "\n###################################################################################\n"
    "#\n"
    "#  fsf predict: drop-in for STAR-Fusion.predict (v1.15.1)\n"
    "#\n"
    "#  Required:\n"
    "#\n"
    "#    --annotated-junction|J <string>     annotated Chimeric.out.junction file incl gene mappings\n"
    "#\n"
    "#\n"
    "#  Optional:\n"
    "#\n"
    "#    --out-prefix|O <string>         output file prefix (default: star-fusion)\n"
    "#    \n"
    "#    --no-remove-dups                do not remove duplicate reads\n"
    "#\n"
    "#    --brktp-fuzz-dist <int>         spanning read alignment allowed to extend beyond the breakpoint by this amount\n"
    "#                                        (default: 5) \n"
    "#\n"
    "###################################################################################\n\n";

struct Span { int64_t left_lend, left_rend, right_lend, right_rend; };

struct Breakpoint {
    uint32_t text;   // "chrL:posL:orientL;chrR:posR:orientR" in `bp_texts`
    bool only_ref_splice = false, long_left = false, long_right = false;
    std::vector<uint32_t> reads;
};

struct Fusion {
    uint32_t left_gene = 0, right_gene = 0;   // gene IDs, from the last alignment seen
    uint32_t left_coord = 0, right_coord = 0; // "chr:pt_align", from the last alignment seen
    std::vector<uint32_t> span_reads;         // first-seen order, unique
    std::vector<uint32_t> breakpoints;        // indexes into `bps`
};

struct Candidate {
    uint32_t fusion;
    int64_t junction_count, spanning_count, score;
    std::string left_coords, right_coords;
    const char* splice_type;
    std::vector<uint32_t> junction_reads, spanning_reads;
    bool ldas;
};

// Perl's numeric value of a string like "12345" (its leading number; 0 if none).
int64_t perl_int(sv s) {
    std::string t(s);
    return int64_t(std::strtod(t.c_str(), nullptr));
}

double perl_num(sv s) {
    std::string t(s);
    return std::strtod(t.c_str(), nullptr);
}

uint64_t key2(uint32_t a, uint32_t b) { return (uint64_t(a) << 32) | b; }

struct Hash128 {
    uint64_t a, b;
    bool operator==(const Hash128& o) const { return a == o.a && b == o.b; }
};
struct Hash128Hash {
    using is_avalanching = void;
    uint64_t operator()(const Hash128& h) const { return h.a; }
};

class Predictor {
public:
    Predictor(bool remove_dups, int64_t fuzz) : remove_dups_(remove_dups), fuzz_(fuzz) {}

    // get_chimeric_reads_to_genes(), one line (chomped).
    // get_chimeric_reads_to_genes(), one map-stage text line (chomped).
    void add_line(sv line) {
        int n = split_tabs(line, f_, kMaxFields);
        if (n > kMaxFields) die("too many columns in [%.*s]", int(line.size()), line.data());
        if (n < 14) return;   // the Perl would index past the end; such lines can't come from fsf multimap
        const sv jl = f_[n - 2], jr = f_[n - 1];
        add(f_, f_[n - 3], [&](std::vector<MapHit>& a, std::vector<MapHit>& b) {
            hits_a_.hits.clear();
            hits_b_.hits.clear();
            if (jl != "." && !json_map_hits(jl, hits_a_)) die("error, malformed JSON, json: %.*s", int(jl.size()), jl.data());
            if (jr != "." && !json_map_hits(jr, hits_b_)) die("error, malformed JSON, json: %.*s", int(jr.size()), jr.data());
            a.swap(hits_a_.hits);
            b.swap(hits_b_.hits);
        });
    }

    // The same for one record of the in-memory map stage.
    void add_record(const MapResult& m, const MapRec& r) {
        sv f[kJunctionCols];
        split_tabs(m.line(r), f, kJunctionCols);
        add(f, f[20], [&](std::vector<MapHit>& a, std::vector<MapHit>& b) {
            a.clear();
            b.clear();
            if (!pt_align_text(f[1], f[2], true, pt_a_) || !pt_align_text(f[4], f[5], false, pt_b_))
                die("non-numeric breakpoint for read %.*s", int(f[9].size()), f[9].data());
            for (uint32_t h = 0; h < uint32_t(r.na) + r.nb; h++) {
                const MapHit2& x = m.hits[r.hit + h];
                const bool side_a = h < r.na;
                MapHit y;
                y.gene_id = m.index.genes.name(x.exon->gene);
                y.sense = x.sense ? sv("sense") : sv("antisense");
                y.chr = side_a ? f[0] : f[3];
                y.pt_align = side_a ? sv(pt_a_) : sv(pt_b_);
                y.exon_orient = x.exon->orient_text;
                y.delta = double(x.delta);
                y.anchor_length = double(side_a ? r.anchor_a : r.anchor_b);
                (side_a ? a : b).push_back(y);
            }
        });
    }

    // The body of get_chimeric_reads_to_genes() for one alignment: f holds at least columns 1-14;
    // get_hits fills the left and right hits (only called for alignments that aren't duplicates).
    template <class GetHits>
    void add(const sv* f, sv read_group, GetHits&& get_hits) {
        const sv junction_type = f[6];
        sv read_name = f[9];
        if (!read_group.empty() && !is_digit(read_group[0]) && read_group != "GRPundef") {
            name_buf_.assign("&").append(read_group).append("@").append(read_name);
            read_name = name_buf_;
        }
        // %seen on join($;, chrA, rstA, cigarA, chrB, rstB, cigarB): 128-bit hash of that token.
        token_.clear();
        for (int i : {0, 10, 11, 3, 12, 13}) { token_.append(f[i]); token_.push_back('\x1c'); }
        const Hash128 th{ankerl::unordered_dense::detail::wyhash::hash(token_.data(), token_.size()),
                         ankerl::unordered_dense::detail::wyhash::mix(
                             ankerl::unordered_dense::detail::wyhash::hash(token_.data() + 1, token_.size() - 1),
                             0x9E3779B97F4A7C15ull ^ token_.size())};
        if (!seen_.insert(th).second && remove_dups_) return;

        int64_t rst_a, rst_b;
        if (!parse_i64(f[10], rst_a) || !parse_i64(f[12], rst_b))
            die("non-numeric alignment start for read %.*s", int(f[9].size()), f[9].data());
        char bad = 0;
        if (parse_chimeric_cigar(rst_a, f[11], blocks_a_, &bad) != CigarStatus::Ok ||
            parse_chimeric_cigar(rst_b, f[13], blocks_b_, &bad) != CigarStatus::Ok)
            die("Error, cannot parse cigar code [%c]", bad);
        const int64_t a_lend = blocks_a_.empty() ? 0 : blocks_a_.front().genome_lend;
        const int64_t a_rend = blocks_a_.empty() ? 0 : blocks_a_.back().genome_rend;
        const int64_t b_lend = blocks_b_.empty() ? 0 : blocks_b_.front().genome_lend;
        const int64_t b_rend = blocks_b_.empty() ? 0 : blocks_b_.back().genome_rend;

        get_hits(la_, lb_);
        if (la_.empty() || lb_.empty()) return;

        const bool spanning = perl_num(junction_type) == -1;   // $junction_type == -1
        uint32_t read = Interner::npos;
        for (const MapHit& la : la_)
            for (const MapHit& rb : lb_) {
                if (la.sense != rb.sense) continue;   // consistent orientation
                const MapHit* left = &la;
                const MapHit* right = &rb;
                Span span{a_lend, a_rend, b_lend, b_rend};
                if (la.sense == "antisense") {
                    std::swap(left, right);
                    span = {b_lend, b_rend, a_lend, a_rend};
                }
                if (read == Interner::npos) read = reads_.intern(read_name);
                buf_.assign(left->gene_id).append("--").append(right->gene_id);
                const uint32_t fid = fusion_names_.intern(buf_);
                if (fid == fusions_.size()) fusions_.emplace_back();
                Fusion& fu = fusions_[fid];
                fu.left_gene = genes_.intern(left->gene_id);
                fu.right_gene = genes_.intern(right->gene_id);
                buf_.assign(left->chr).append(":").append(left->pt_align);
                fu.left_coord = coords_.intern(buf_);
                buf_.assign(right->chr).append(":").append(right->pt_align);
                fu.right_coord = coords_.intern(buf_);

                if (spanning) {
                    auto [it, inserted] = span_index_.emplace(key2(fid, read), uint32_t(spans_.size()));
                    if (inserted) { spans_.push_back(span); fu.span_reads.push_back(read); }
                    else spans_[it->second] = span;   // a later alignment of the same fragment replaces it
                    continue;
                }
                buf_.assign(left->chr).append(":").append(left->pt_align).append(":").append(left->exon_orient)
                    .append(";").append(right->chr).append(":").append(right->pt_align).append(":").append(right->exon_orient);
                const uint32_t text = bp_texts_.intern(buf_);
                auto [it, inserted] = bp_index_.emplace(key2(fid, text), uint32_t(bps_.size()));
                if (inserted) { Breakpoint nb; nb.text = text; bps_.push_back(std::move(nb)); fu.breakpoints.push_back(it->second); }
                Breakpoint& bp = bps_[it->second];
                if (bp_reads_.insert(key2(it->second, read)).second) bp.reads.push_back(read);
                if (left->delta + right->delta == 0) bp.only_ref_splice = true;
                if (left->anchor_length >= kLongAnchorSize) bp.long_left = true;
                if (right->anchor_length >= kLongAnchorSize) bp.long_right = true;
            }
    }

    // Writes the three outputs; with files == false, only fills *prelim (if given) with the
    // candidates table as it would be read back from <prefix>.fusion_candidates.preliminary.
    void write(const std::string& prefix, bool files = true, Table* prelim = nullptr) {
        const std::vector<uint32_t> read_rank = reads_.byte_order_ranks();
        auto by_name = [&](std::vector<uint32_t>& v) {
            std::sort(v.begin(), v.end(), [&](uint32_t a, uint32_t b) { return read_rank[a] < read_rank[b]; });
        };
        const std::vector<uint32_t> fusion_rank = fusion_names_.byte_order_ranks();
        std::vector<uint32_t> order(fusions_.size());
        for (uint32_t i = 0; i < order.size(); i++) order[fusion_rank[i]] = i;

        int jfd = files ? create_or_die(prefix + ".junction_read_names") : -1;
        int sfd = files ? create_or_die(prefix + ".spanning_frag_names") : -1;
        std::vector<Candidate> cands;
        {
            OutBuf junc(jfd), span(sfd);
            for (uint32_t fid : order) {
                Fusion& fu = fusions_[fid];
                const sv fname = fusion_names_.name(fid);
                by_name(fu.span_reads);
                for (uint32_t r : fu.span_reads) span.put(fname).put('\t').put(reads_.name(r)).put('\n');
                if (fu.breakpoints.empty()) {
                    // Spanning-only candidate.
                    Candidate c{fid, 0, int64_t(fu.span_reads.size()), int64_t(fu.span_reads.size()),
                                std::string(coords_.name(fu.left_coord)), std::string(coords_.name(fu.right_coord)),
                                "NO_JUNCTION_READS_IDENTIFIED", {}, fu.span_reads, false};
                    cands.push_back(std::move(c));
                    continue;
                }
                std::sort(fu.breakpoints.begin(), fu.breakpoints.end(), [&](uint32_t a, uint32_t b) {
                    if (bps_[a].only_ref_splice != bps_[b].only_ref_splice) return bps_[a].only_ref_splice;
                    return bp_texts_.name(bps_[a].text) < bp_texts_.name(bps_[b].text);
                });
                for (uint32_t bi : fu.breakpoints) {
                    Breakpoint& bp = bps_[bi];
                    const sv text = bp_texts_.name(bp.text);
                    by_name(bp.reads);
                    for (uint32_t r : bp.reads) junc.put(fname).put('\t').put(text).put('\t').put(reads_.name(r)).put('\n');
                    const size_t semi = text.find(';');
                    const sv lc = text.substr(0, semi), rc = semi == sv::npos ? sv() : text.substr(semi + 1);
                    sv lp[3], rp[3];
                    split_colon(lc, lp);
                    split_colon(rc, rp);
                    const int64_t lbrk = perl_int(lp[1]), rbrk = perl_int(rp[1]);
                    std::vector<uint32_t> local;
                    for (uint32_t r : fu.span_reads) {
                        const Span& s = spans_[span_index_.find(key2(fid, r))->second];
                        if (consistent_left(lbrk, lp[2], s.left_lend, s.left_rend) &&
                            consistent_right(rbrk, rp[2], s.right_lend, s.right_rend))
                            local.push_back(r);
                    }
                    const int64_t j = int64_t(bp.reads.size()), sc = int64_t(local.size());
                    Candidate c{fid, j, sc, 4 * j + sc, std::string(lc), std::string(rc),
                                bp.only_ref_splice ? "ONLY_REF_SPLICE" : "INCL_NON_REF_SPLICE",
                                bp.reads, std::move(local), bp.long_left && bp.long_right};
                    cands.push_back(std::move(c));
                }
            }
        }
        if (files) { ::close(jfd); ::close(sfd); }

        std::stable_sort(cands.begin(), cands.end(), [&](const Candidate& a, const Candidate& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.left_coords != b.left_coords) return a.left_coords > b.left_coords;
            if (a.right_coords != b.right_coords) return a.right_coords > b.right_coords;
            return fusion_rank[a.fusion] < fusion_rank[b.fusion];
        });

        if (prelim) {
            prelim->cols = {"#FusionName", "JunctionReadCount", "SpanningFragCount", "SpliceType", "LeftGene", "LeftBreakpoint",
                            "RightGene", "RightBreakpoint", "JunctionReads", "SpanningFrags", "LargeAnchorSupport"};
            prelim->rows.clear();
            std::string list;
            for (const Candidate& c : cands) {
                const Fusion& fu = fusions_[c.fusion];
                const sv lg = genes_.name(fu.left_gene), rg = genes_.name(fu.right_gene);
                Row r;
                r.push_back(clean(std::string(symbol(lg)) + "--" + std::string(symbol(rg))));
                r.push_back(std::to_string(c.junction_count));
                r.push_back(std::to_string(c.spanning_count));
                r.push_back(c.splice_type);
                r.push_back(clean(std::string(lg)));
                r.push_back(clean(c.left_coords));
                r.push_back(clean(std::string(rg)));
                r.push_back(clean(c.right_coords));
                r.push_back(clean(joined(c.junction_reads)));
                r.push_back(clean(joined(c.spanning_reads)));
                r.push_back(c.ldas ? "YES_LDAS" : "NO_LDAS");
                prelim->rows.push_back(std::move(r));
            }
        }
        if (!files) return;
        int pfd = create_or_die(prefix + ".fusion_candidates.preliminary");
        {
            OutBuf o(pfd);
            o.put("#FusionName\tJunctionReadCount\tSpanningFragCount\tSpliceType\tLeftGene\tLeftBreakpoint\t"
                  "RightGene\tRightBreakpoint\tJunctionReads\tSpanningFrags\tLargeAnchorSupport\n");
            std::string list;
            for (const Candidate& c : cands) {
                const Fusion& fu = fusions_[c.fusion];
                const sv lg = genes_.name(fu.left_gene), rg = genes_.name(fu.right_gene);
                field(o, symbol(lg)); o.put("--"); field(o, symbol(rg)); o.put('\t');
                o.put_int(c.junction_count).put('\t').put_int(c.spanning_count).put('\t').put(c.splice_type).put('\t');
                field(o, lg); o.put('\t'); field(o, c.left_coords); o.put('\t');
                field(o, rg); o.put('\t'); field(o, c.right_coords); o.put('\t');
                join_reads(o, c.junction_reads, list); o.put('\t');
                join_reads(o, c.spanning_reads, list); o.put('\t');
                o.put(c.ldas ? "YES_LDAS" : "NO_LDAS").put('\n');
            }
        }
        if (::close(pfd) != 0) die("cannot close %s.fusion_candidates.preliminary: %s", prefix.c_str(), std::strerror(errno));
    }

private:
    // split(/:/, "chr:pos:orient") into its first three parts.
    static void split_colon(sv s, sv (&out)[3]) {
        for (int i = 0; i < 3; i++) {
            size_t c = s.find(':');
            out[i] = s.substr(0, c);
            s = c == sv::npos ? sv() : s.substr(c + 1);
        }
    }
    // spanning_read_consistent_with_LEFT_breakpoint() / ..._RIGHT_breakpoint()
    bool consistent_left(int64_t brk, sv orient, int64_t lend, int64_t rend) const {
        return (orient == "+" && rend - fuzz_ <= brk) || (orient == "-" && lend + fuzz_ >= brk);
    }
    bool consistent_right(int64_t brk, sv orient, int64_t lend, int64_t rend) const {
        return (orient == "+" && lend + fuzz_ >= brk) || (orient == "-" && rend - fuzz_ <= brk);
    }
    // The gene symbol: split(/\^/, $gene_id) first part.
    static sv symbol(sv gene_id) { return gene_id.substr(0, gene_id.find('^')); }
    // DelimParser::Writer replaces tabs and newlines inside a field with spaces.
    static void field(OutBuf& o, sv s) {
        if (s.find_first_of("\t\n") == sv::npos) { o.put(s); return; }
        for (char ch : s) o.put(ch == '\t' || ch == '\n' ? ' ' : ch);
    }
    // What DelimParser::Writer writes for a field: tabs and newlines become spaces.
    static std::string clean(std::string s) {
        for (char& c : s) if (c == '\t' || c == '\n') c = ' ';
        return s;
    }
    std::string joined(const std::vector<uint32_t>& reads) const {
        std::string t;
        for (size_t i = 0; i < reads.size(); i++) { if (i) t.push_back(','); t.append(reads_.name(reads[i])); }
        if (t.empty() || t == "0") t = ".";
        return t;
    }
    // join(",", @reads) || "."
    void join_reads(OutBuf& o, const std::vector<uint32_t>& reads, std::string& tmp) const {
        tmp.clear();
        for (size_t i = 0; i < reads.size(); i++) {
            if (i) tmp.push_back(',');
            tmp.append(reads_.name(reads[i]));
        }
        if (tmp.empty() || tmp == "0") tmp = ".";
        field(o, tmp);
    }

    bool remove_dups_;
    int64_t fuzz_;
    sv f_[kMaxFields];
    std::string name_buf_, token_, buf_;
    std::vector<AlignedBlock> blocks_a_, blocks_b_;
    MapHitScratch hits_a_, hits_b_;
    std::vector<MapHit> la_, lb_;
    std::string pt_a_, pt_b_;
    ankerl::unordered_dense::set<Hash128, Hash128Hash> seen_;
    Interner reads_, fusion_names_, genes_, coords_, bp_texts_;
    std::vector<Fusion> fusions_;
    std::vector<Span> spans_;
    ankerl::unordered_dense::map<uint64_t, uint32_t> span_index_, bp_index_;
    std::vector<Breakpoint> bps_;
    ankerl::unordered_dense::set<uint64_t> bp_reads_;
};

}  // namespace

int cmd_predict(int argc, char** argv) {
    std::string junctions, prefix = "star-fusion";
    bool help = false, no_remove_dups = false, fuzz_flag = false, debug = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("chimeric-junction|J", &junctions);
    opt.str("out-prefix|O", &prefix);
    opt.flag("no-remove-dups", &no_remove_dups);
    // Declared as a flag ('brktp_fuzz_dist' without =i) in the Perl, so giving it sets the
    // distance to 1 and leaves any number after it unused.
    opt.flag("brktp-fuzz-dist", &fuzz_flag);
    opt.flag("d", &debug);
    if (!opt.parse(argc, argv) || help || junctions.empty()) {
        std::fputs(kUsage, stderr);
        return 255;
    }
    note("parsing fusion evidence: %s", junctions.c_str());
    Predictor pr(!no_remove_dups, fuzz_flag ? 1 : 5);
    MappedFile in = MappedFile::open_or_die(junctions.c_str());
    const char* released = in.begin();
    for (const char* p = in.begin(); p < in.end();) {
        if (p - released >= (16 << 20)) { in.release(released, p); released = p; }
        sv line = next_line(p, in.end());
        pr.add_line(line);
    }
    note("writing fusion candidates to %s.fusion_candidates.preliminary", prefix.c_str());
    pr.write(prefix);
    return 0;
}

Table run_predict(const MapResult& m, const std::vector<char>& pass, bool remove_dups, const std::string& prefix, bool write_files) {
    Predictor pr(remove_dups, 5);
    const char* released = m.junctions.begin();
    for (size_t i = 0; i < m.recs.size(); i++) {
        if (pass[i]) pr.add_record(m, m.recs[i]);
        // Records come in file order within each thread's range, so text behind this one is done.
        const char* here = m.junctions.data() + m.recs[i].off;
        if (here > released && here - released >= (16 << 20)) { m.junctions.release(released, here); released = here; }
        else if (here < released) released = here;
    }
    Table t;
    pr.write(prefix, write_files, &t);
    return t;
}

}  // namespace fsf
