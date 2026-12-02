// fsf fi-contigs: drop-in for FusionInspector's util/fusion_pair_to_mini_genome_join.pl (FI 3418788).
// Same options and outputs: <out_prefix>.fa (one contig per fusion pair: geneA's region, 1000 Ns,
// geneB's region, each gene on its own strand, with 60-column lines), <out_prefix>.gtf (the two
// genes' exon and CDS lines in contig coordinates) and <out_prefix>.fa.fai (what `samtools faidx`
// writes).
//
// The Perl parses the whole of ref_annot.gtf for the genes it wants; fsf reads each gene's block
// from fi_gene_gtf.fsf (`fsf prep-lib`), which holds what that parse returns per gene (see
// build_fi_gene_gtf in prep_lib.cpp, including the rule for tied loci). The genome is read through
// its .fai, as `samtools faidx <fa> chr:lend-rend` prints it.
//
// Kept from the Perl:
//   - Fusion names are the first word of each line that isn't blank or a '#' comment, split at the
//     last "--" or "::" with something on both sides; geneA eq geneB is skipped.
//   - Readthrough names (a gene with '-') are split into their part pairs only if every part pair
//     has annotation and the list built so far is non-empty, so the first pair is never split.
//   - Pairs are processed sorted by geneA (stable), each "geneA--geneB" once.
//   - A pair whose gene spans more than 100 Mb, or whose flanked region runs off its chromosome,
//     is reported and skipped.
//   - Intron shrinking (--shrink_introns): exons and CDS pile into overlap clusters (touching ends
//     don't overlap); each gap longer than --max_intron_length keeps its first half and last half
//     less 5 bases each with 10 Ns between, so it is exactly that long; the leading flank is kept.
#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <cctype>
#include <cstring>
#include <unistd.h>
#include <string>
#include <atomic>
#include <thread>
#include <vector>

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "ankerl/unordered_dense.h"
#include "core/fasta_index.hpp"
#include "core/log.hpp"
#include "core/out_buf.hpp"
#include "core/pair_table.hpp"
#include "zlib.h"

namespace fsf {
namespace {

struct Row {
    std::vector<std::string> f;   // the GTF fields (Perl split(/\t/))
    int64_t lend = 0, rend = 0;   // fields 4 and 5 as numbers
};

// The Perl's gene GTF text as rows.
std::vector<Row> parse_rows(const std::string& text) {
    std::vector<Row> rows;
    sv x[16];
    for (const char* p = text.data(), *end = text.data() + text.size(); p < end;) {
        sv line = next_line(p, end);
        if (line.empty()) continue;   // split(/\n/) gives no empty lines here
        int n = split_tabs(line, x, 16);
        if (n > 16 || n < 9) die("fi_gene_gtf.fsf: malformed GTF line [%.*s]", int(line.size()), line.data());
        Row r;
        r.f.assign(x, x + n);
        if (!parse_i64(x[3], r.lend) || !parse_i64(x[4], r.rend))
            die("fi_gene_gtf.fsf: bad coordinates in [%.*s]", int(line.size()), line.data());
        rows.push_back(std::move(r));
    }
    return rows;
}

void append_rows(const std::vector<Row>& rows, std::string& out) {
    char num[24];
    for (const Row& r : rows) {
        for (size_t i = 0; i < r.f.size(); i++) {
            if (i) out += '\t';
            if (i == 3 || i == 4) {
                int len = std::snprintf(num, sizeof num, "%lld", static_cast<long long>(i == 3 ? r.lend : r.rend));
                out.append(num, size_t(len));
            } else {
                out += r.f[i];
            }
        }
        out += '\n';
    }
}

// Nuc_translator::reverse_complement: reverse, then tr/ACGTacgtyrkmYRKM/TGCAtgcarymkRYMK/.
void reverse_complement(std::string& s) {
    std::reverse(s.begin(), s.end());
    static char map[256];
    static bool init = false;
    if (!init) {
        for (int i = 0; i < 256; i++) map[i] = char(i);
        const char* from = "ACGTacgtyrkmYRKM";
        const char* to = "TGCAtgcarymkRYMK";
        for (int i = 0; from[i]; i++) map[static_cast<unsigned char>(from[i])] = to[i];
        init = true;
    }
    for (char& c : s) c = map[static_cast<unsigned char>(c)];
}

struct GeneContig {
    std::vector<Row> rows;
    std::string seq;
};

class Builder {
public:
    Builder(const PairTable& table, const FastaIndex& genome, long flank) : table_(table), genome_(genome), flank_(flank) {}

    bool has(sv gene) const { sv v; return !gene.empty() && table_.find(gene, "", v); }

    // get_gene_contig_gtf(): the gene's rows in coordinates of its flanked region, read on the
    // gene's strand. Returns false, with `err` set, where the Perl dies inside its eval.
    bool gene_contig(sv gene, GeneContig& out, std::string& err) const {
        sv packed;
        if (!table_.find(gene, "", packed) || packed.size() < 4) die("fi_gene_gtf.fsf: no block for %.*s", int(gene.size()), gene.data());
        uint32_t raw;
        std::memcpy(&raw, packed.data(), 4);
        std::string text(raw, '\0');
        uLongf got = raw;
        if (uncompress(reinterpret_cast<Bytef*>(text.data()), &got, reinterpret_cast<const Bytef*>(packed.data() + 4),
                       uLong(packed.size() - 4)) != Z_OK || got != raw)
            die("fi_gene_gtf.fsf: corrupt block for %.*s", int(gene.size()), gene.data());
        out.rows = parse_rows(text);

        // get_gene_span_info(): chr and strand of the first row; rows on another chr or strand are
        // dropped (the table groups by both, so none are).
        const Row& first = out.rows.front();
        const std::string chr = first.f[0], strand = first.f[6];
        int64_t lo = std::min(first.lend, first.rend), hi = std::max(first.lend, first.rend);
        std::vector<Row> kept;
        for (Row& r : out.rows) {
            if (r.f[0] != chr || r.f[6] != strand) continue;
            lo = std::min(lo, std::min(r.lend, r.rend));
            hi = std::max(hi, std::max(r.lend, r.rend));
            kept.push_back(std::move(r));
        }
        out.rows = std::move(kept);
        if (hi - lo > 100000000) { err = "Error - no gene spans 100M bases in length.... likely problem"; return false; }

        // get_genomic_region_sequence()
        const int64_t reg_lend = lo - flank_, reg_rend = hi + flank_;
        if (!genome_.fetch(chr, reg_lend, reg_rend, out.seq) || int64_t(out.seq.size()) != reg_rend - reg_lend + 1) {
            err = "Error, didn't extract required sequence from genome, " + chr + ", " + std::to_string(reg_lend) + ", " +
                  std::to_string(reg_rend) + ", instead got seq of length " + std::to_string(out.seq.size());
            return false;
        }
        if (strand == "-") reverse_complement(out.seq);

        // transform_gtf_coordinates()
        const int64_t len = int64_t(out.seq.size());
        for (Row& r : out.rows) {
            int64_t l = r.lend - reg_lend + 1, e = r.rend - reg_lend + 1;
            if (strand == "-") {
                l = len - l + 1;
                e = len - e + 1;
                if (l > e) std::swap(l, e);
            }
            r.lend = l;
            r.rend = e;
            r.f[6] = "+";
        }
        return true;
    }

private:
    const PairTable& table_;
    const FastaIndex& genome_;
    long flank_;
};

// shrink_introns(): rows sorted by start (stable), piled by Overlap_piler (inclusive overlap,
// so touching rows are separate piles), introns capped at max_intron.
void shrink_introns(GeneContig& g, long max_intron) {
    std::stable_sort(g.rows.begin(), g.rows.end(), [](const Row& a, const Row& b) { return a.lend < b.lend; });
    // Overlap_piler sorts its nodes by min(lend, rend), stably, and clusters runs that overlap.
    std::vector<size_t> order(g.rows.size());
    for (size_t i = 0; i < order.size(); i++) order[i] = i;
    auto lo = [&](size_t i) { return std::min(g.rows[i].lend, g.rows[i].rend); };
    auto hi = [&](size_t i) { return std::max(g.rows[i].lend, g.rows[i].rend); };
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return lo(a) < lo(b); });
    struct Pile { std::vector<size_t> rows; int64_t lend, rend, length, new_lend, new_rend; };
    std::vector<Pile> piles;
    {
        size_t start = 0;
        int64_t el = lo(order[0]), er = hi(order[0]);
        auto close = [&](size_t end) {
            Pile p;
            p.rows.assign(order.begin() + long(start), order.begin() + long(end));
            piles.push_back(std::move(p));
        };
        for (size_t i = 1; i < order.size(); i++) {
            const int64_t l = lo(order[i]), r = hi(order[i]);
            if (el <= r && er >= l) { el = std::min(el, l); er = std::max(er, r); }
            else { close(i); start = i; el = l; er = r; }
        }
        close(order.size());
    }
    for (Pile& p : piles) {
        p.lend = INT64_MAX;
        p.rend = INT64_MIN;
        for (size_t i : p.rows) {
            p.lend = std::min({p.lend, g.rows[i].lend, g.rows[i].rend});
            p.rend = std::max({p.rend, g.rows[i].lend, g.rows[i].rend});
        }
        p.length = p.rend - p.lend + 1;
        p.new_lend = p.lend;
        p.new_rend = p.rend;
    }
    std::stable_sort(piles.begin(), piles.end(), [](const Pile& a, const Pile& b) { return a.lend < b.lend; });
    for (size_t i = 1; i < piles.size(); i++) {
        int64_t intron = piles[i].lend - piles[i - 1].rend - 1;
        if (intron > max_intron) intron = max_intron;
        piles[i].new_lend = piles[i - 1].new_rend + intron + 1;
        piles[i].new_rend = piles[i].new_lend + piles[i].length - 1;
    }

    // Perl substr() with an offset or length past the end clips; mirror that.
    const std::string& seq = g.seq;
    auto substr = [&](int64_t off, int64_t len) -> std::string {
        if (off < 0 || off > int64_t(seq.size()) || len <= 0) return std::string();
        return seq.substr(size_t(off), size_t(len));
    };
    std::vector<Row> rows;
    std::string new_seq;
    int64_t prev_rend = 0;
    for (const Pile& p : piles) {
        const int64_t delta = p.lend - p.new_lend;
        const int64_t intron = p.lend - prev_rend - 1;
        if (prev_rend == 0 || intron < max_intron) {
            new_seq += substr(prev_rend, intron);
        } else {
            int64_t left = max_intron / 2, right = max_intron - left;
            left -= 5;
            right -= 5;
            std::string s = substr(prev_rend, left);
            s.append(10, 'N');
            s += substr(p.lend - 1 - right, right);
            if (int64_t(s.size()) != max_intron) die("Error, intron length is off: %zu vs. %ld (max)", s.size(), max_intron);
            new_seq += s;
        }
        for (size_t i : p.rows) {
            Row r = g.rows[i];
            r.lend -= delta;
            r.rend -= delta;
            rows.push_back(std::move(r));
        }
        new_seq += substr(p.lend - 1, p.length);
        prev_rend = p.rend;
    }
    if (prev_rend < int64_t(seq.size())) new_seq += seq.substr(size_t(prev_rend));
    g.rows = std::move(rows);
    g.seq = std::move(new_seq);
}

// Perl split(/-/, $gene): leading empty fields kept, trailing ones dropped.
std::vector<sv> split_dash(sv s) {
    std::vector<sv> parts;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); i++)
        if (i == s.size() || s[i] == '-') { parts.push_back(s.substr(start, i - start)); start = i + 1; }
    while (!parts.empty() && parts.back().empty()) parts.pop_back();
    return parts;
}

// /^(\S+)(--|::)(\S+)$/ on a whitespace-free word: the greedy first group splits at the last
// separator that leaves at least one character on each side.
bool split_fusion(sv w, std::string& a, std::string& b) {
    if (w.size() < 4) return false;
    for (size_t i = w.size() - 3; i >= 1; i--) {
        if ((w[i] == '-' && w[i + 1] == '-') || (w[i] == ':' && w[i + 1] == ':')) {
            a.assign(w.substr(0, i));
            b.assign(w.substr(i + 2));
            return true;
        }
    }
    return false;
}

void read_fusions(const std::string& files, std::vector<std::pair<std::string, std::string>>& pairs) {
    size_t start = 0;
    while (start <= files.size()) {
        size_t comma = files.find(',', start);
        if (comma == std::string::npos) comma = files.size();
        const std::string file = files.substr(start, comma - start);
        start = comma + 1;
        if (file.empty()) continue;
        gzFile gz = gzopen(file.c_str(), "rb");
        if (!gz) die("Error, cannot open file %s", file.c_str());
        std::string line;
        std::vector<char> buf(1 << 16);
        while (true) {
            line.clear();
            bool got = false;
            while (gzgets(gz, buf.data(), int(buf.size()))) {
                got = true;
                line.append(buf.data());
                if (line.back() == '\n') break;
            }
            if (!got) break;
            if (!line.empty() && line[0] == '#') continue;
            bool word = false;
            for (char c : line) if (std::isalnum(static_cast<unsigned char>(c)) || c == '_') { word = true; break; }
            if (!word) continue;
            // split(/\s+/): the first field, which is empty when the line starts with whitespace.
            size_t e = 0;
            while (e < line.size() && !std::isspace(static_cast<unsigned char>(line[e]))) e++;
            const sv w(line.data(), e);
            std::string a, b;
            if (!split_fusion(w, a, b)) die("Error, cannot parse %.*s as a fusion-gene candidate.", int(w.size()), w.data());
            if (a == b) continue;   // no selfies
            pairs.emplace_back(std::move(a), std::move(b));
        }
        gzclose(gz);
        if (comma == files.size()) break;
    }
}

std::string dir_of(const std::string& path) {
    size_t s = path.rfind('/');
    return s == std::string::npos ? "." : s == 0 ? "/" : path.substr(0, s);
}

}  // namespace

int cmd_fi_contigs(int argc, char** argv) {
    std::string fusions, gtf, genome_fa, out_prefix = "geneMergeContig." + std::to_string(getpid());
    bool help = false, shrink = false;
    long max_intron = 1000, flank = 1000, top = 0;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusions", &fusions);
    opt.str("gtf", &gtf);
    opt.str("genome-fa", &genome_fa);
    opt.flag("shrink-introns", &shrink);
    opt.integer("max-intron-length", &max_intron);
    opt.integer("genome-flank", &flank);
    opt.str("out-prefix", &out_prefix);
    opt.integer("top-candidates-only", &top);
    if (!opt.parse(argc, argv) || help || fusions.empty() || gtf.empty() || genome_fa.empty()) {
        std::fputs("usage: fsf fi-contigs --fusions <file[,file...]> --gtf <ref_annot.gtf> --genome-fa <ref_genome.fa>\n"
                   "         [--shrink-introns [--max-intron-length 1000]] [--genome-flank 1000] [--out-prefix <prefix>]\n"
                   "  Gene structures come from fi_gene_gtf.fsf (fsf prep-lib), built from the --gtf file.\n", stderr);
        return help ? 0 : 2;
    }
    const std::string lib = dir_of(gtf);
    const size_t slash = gtf.rfind('/');
    if (gtf.substr(slash == std::string::npos ? 0 : slash + 1) != "ref_annot.gtf")
        die("--gtf %s: fi-contigs reads gene structures from fi_gene_gtf.fsf, which `fsf prep-lib` builds from the "
            "genome library's ref_annot.gtf", gtf.c_str());
    PairTable table;
    table.open(prep_dir(lib) + "/fi_gene_gtf.fsf", PairTableKind::GeneGtf, lib);
    FastaIndex genome;
    genome.open(genome_fa);

    std::vector<std::pair<std::string, std::string>> pairs;
    read_fusions(fusions, pairs);
    if (top > 0 && long(pairs.size()) > top) pairs.resize(size_t(top));   // stops reading at `top` in the Perl

    Builder builder(table, genome, flank);

    // Split readthru fusions into composite genes (see the header for the first-pair quirk).
    std::vector<std::pair<std::string, std::string>> split;
    for (const auto& [left, right] : pairs) {
        std::vector<std::pair<std::string, std::string>> parts;
        bool all_ok = true;
        for (sv l : split_dash(left))
            for (sv r : split_dash(right)) {
                if (builder.has(l) && builder.has(r) && l != r) parts.emplace_back(std::string(l), std::string(r));
                else all_ok = false;
            }
        if (all_ok && !split.empty()) split.insert(split.end(), parts.begin(), parts.end());
        else split.emplace_back(left, right);
    }
    std::stable_sort(split.begin(), split.end(), [](const auto& a, const auto& b) { return a.first < b.first; });

    // Each gene's contig depends on that gene alone, so build every gene the pairs use once,
    // in parallel: the genome reads are latency-bound on a network share.
    struct Built { bool ok = false; GeneContig g; std::string err; };
    ankerl::unordered_dense::map<std::string, uint32_t> gene_slot;
    std::vector<std::string> genes;
    for (const auto& [left, right] : split)
        if (builder.has(left) && builder.has(right))
            for (const std::string* g : {&left, &right})
                if (gene_slot.emplace(*g, uint32_t(genes.size())).second) genes.push_back(*g);
    std::vector<Built> built(genes.size());
    {
        std::atomic<size_t> next{0};
        auto work = [&] {
            for (size_t i; (i = next++) < genes.size();) {
                Built& b = built[i];
                b.ok = builder.gene_contig(genes[i], b.g, b.err);
                if (b.ok && shrink) shrink_introns(b.g, max_intron);
            }
        };
        const size_t nt = std::min<size_t>(16, genes.size());
        std::vector<std::thread> pool;
        for (size_t t = 1; t < nt; t++) pool.emplace_back(work);
        work();
        for (auto& th : pool) th.join();
    }

    const std::string fa_tmp = out_prefix + ".fa.tmp", gtf_tmp = out_prefix + ".gtf.tmp";
    FILE* fa = std::fopen(fa_tmp.c_str(), "w");
    if (!fa) die("Error, cannot write to %s", fa_tmp.c_str());
    FILE* go = std::fopen(gtf_tmp.c_str(), "w");
    if (!go) die("Error, cannot write to %s", gtf_tmp.c_str());
    std::string fai;
    uint64_t fa_off = 0;
    ankerl::unordered_dense::set<std::string> seen;
    for (const auto& [left, right] : split) {
        const std::string token = left + "--" + right;
        if (!seen.insert(token).second) continue;
        if (!builder.has(left)) { warn("FusionInspector: no GTF annotation for %s; %s skipped", left.c_str(), token.c_str()); continue; }
        if (!builder.has(right)) { warn("FusionInspector: no GTF annotation for %s; %s skipped", right.c_str(), token.c_str()); continue; }
        const Built& ba = built[gene_slot.at(left)];
        const Built& bb = built[gene_slot.at(right)];
        if (!ba.ok || !bb.ok) {   // the Perl's eval reports the first failure
            warn("FusionInspector: %s; %s skipped", (!ba.ok ? ba.err : bb.err).c_str(), token.c_str());
            continue;
        }
        GeneContig a = ba.g, b = bb.g;
        const int64_t shift = int64_t(a.seq.size()) + 1000;
        for (Row& r : b.rows) { r.lend += shift; r.rend += shift; }

        std::string contig = a.seq;
        contig.append(1000, 'N');
        contig += b.seq;
        std::string rec = ">" + token + "\n";
        const uint64_t seq_off = fa_off + rec.size();
        for (size_t i = 0; i < contig.size(); i += 60) {
            rec.append(contig, i, 60);
            rec += '\n';
        }
        if (std::fwrite(rec.data(), 1, rec.size(), fa) != rec.size()) die("write %s: %s", fa_tmp.c_str(), std::strerror(errno));
        fa_off += rec.size();
        fai += token + "\t" + std::to_string(contig.size()) + "\t" + std::to_string(seq_off) + "\t60\t61\n";

        // set_gtf_scaffold_name(): column 1 is the contig; the first `transcript_id "` and
        // `gene_id "` in column 9 get "<contig>^" after the quote.
        std::string text;
        for (std::vector<Row>* rows : {&a.rows, &b.rows})
            for (Row& r : *rows) {
                r.f[0] = token;
                std::string& info = r.f[8];
                for (const char* key : {"transcript_id \"", "gene_id \""}) {
                    size_t at = info.find(key);
                    if (at != std::string::npos) info.insert(at + std::strlen(key), token + "^");
                }
            }
        append_rows(a.rows, text);
        append_rows(b.rows, text);
        if (std::fwrite(text.data(), 1, text.size(), go) != text.size()) die("write %s: %s", gtf_tmp.c_str(), std::strerror(errno));
    }
    if (std::fclose(fa) != 0 || std::fclose(go) != 0) die("cannot finish %s: %s", fa_tmp.c_str(), std::strerror(errno));
    if (fa_off == 0) die("Error, no fusion contigs written");
    if (std::rename(fa_tmp.c_str(), (out_prefix + ".fa").c_str()) != 0 ||
        std::rename(gtf_tmp.c_str(), (out_prefix + ".gtf").c_str()) != 0)
        die("cannot rename the outputs: %s", std::strerror(errno));
    const std::string fai_path = out_prefix + ".fa.fai";
    FILE* fi = std::fopen(fai_path.c_str(), "w");
    if (!fi || std::fwrite(fai.data(), 1, fai.size(), fi) != fai.size() || std::fclose(fi) != 0)
        die("cannot write %s", fai_path.c_str());
    return 0;
}

}  // namespace fsf
