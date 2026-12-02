// fsf prep-lib: one-time conversion of a CTAT genome library's Berkeley DB indexes into fsf pair
// tables (src/core/pair_table.hpp), built from the same text files the DB files were built from:
//   blast_pairs.dat.gz                          -> blast_pairs.fsf   (as FusionFilter index_blast_pairs.pl)
//   trans.blast.align_coords.align_coords.dat   -> align_coords.fsf  (as isoform_blast_mapping_indexer.pl)
//   ref_annot.gtf                               -> fi_gene_gtf.fsf   (FusionInspector's gene blocks, below)
//
// fsf _dump-pairs <table.fsf>: prints a table as "geneA--geneB<TAB>value", for that check.
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <atomic>
#include <functional>
#include <algorithm>
#include <cctype>
#include <vector>

#include "ankerl/unordered_dense.h"

#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/annot_rule.hpp"
#include "core/log.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/bdb_reader.hpp"
#include "core/pair_table.hpp"
#include "core/progress.hpp"
#include "zlib.h"

namespace fsf {
namespace {

uint64_t file_size_or_die(const std::string& path) {
    struct stat st;
    if (stat(path.c_str(), &st) != 0) die("cannot find %s: %s", path.c_str(), std::strerror(errno));
    return uint64_t(st.st_size);
}

// Perl numeric value of a string such as "100.00" (leading number, else 0).
double perl_num(sv s) {
    std::string t(s);
    return std::strtod(t.c_str(), nullptr);
}

// index_blast_pairs.pl: DelimParser rows of blast_pairs.dat.gz; pairs whose larger of
// pct_query_len and pct_target_len is below 25 are skipped; each kept pair is stored under
// "A--B" and "B--A" with the token "{A|B|pID:<avg_per_id>|E:<min_Evalue>}".
void build_blast_pairs(const std::string& lib, const std::string& out_dir) {
    const std::string src = lib + "/blast_pairs.dat.gz";
    const uint64_t src_size = file_size_or_die(src);
    gzFile gz = gzopen(src.c_str(), "rb");
    if (!gz) die("cannot open %s", src.c_str());
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(1 << 16);
    std::string line;
    auto read_line = [&]() -> bool {   // a whole line, with its '\n' if there is one
        line.clear();
        while (gzgets(gz, buf.data(), int(buf.size()))) {
            line.append(buf.data());
            if (!line.empty() && line.back() == '\n') return true;
        }
        return !line.empty();
    };
    if (!read_line()) die("Error, no header row read from %s", src.c_str());
    if (line.back() == '\n') line.pop_back();
    std::vector<sv> header(64);
    int nh = split_tabs(line, header.data(), int(header.size()));
    std::vector<std::string> cols(header.begin(), header.begin() + std::min(nh, 64));
    auto col = [&](const char* name) {
        for (size_t i = 0; i < cols.size(); i++) if (cols[i] == name) return int(i);
        die("%s has no column %s", src.c_str(), name);
    };
    const int cA = col("#query_gene_acc"), cB = col("target_gene_acc"), cId = col("avg_per_id"),
              cE = col("min_Evalue"), cQ = col("pct_query_len"), cT = col("pct_target_len");

    PairTableBuilder b;
    long stored = 0, skipped = 0;
    std::vector<sv> f(cols.size() + 1);
    std::string token;
    while (read_line()) {
        // split(/\t/, $line) with the newline still on, then chomp the last field.
        int n = split_tabs(line, f.data(), int(f.size()));
        if (n != int(cols.size())) die("Error, line: [%s] is lacking %zu fields", line.c_str(), cols.size());
        sv& last = f[size_t(n - 1)];
        if (!last.empty() && last.back() == '\n') last.remove_suffix(1);
        if (std::max(perl_num(f[size_t(cQ)]), perl_num(f[size_t(cT)])) < 25) { skipped++; continue; }
        token.assign("{").append(f[size_t(cA)]).append("|").append(f[size_t(cB)]).append("|pID:")
             .append(f[size_t(cId)]).append("|E:").append(f[size_t(cE)]).append("}");
        b.put(f[size_t(cA)], f[size_t(cB)], token);
        b.put(f[size_t(cB)], f[size_t(cA)], token);
        stored++;
    }
    gzclose(gz);
    b.put("geneABC", "geneXYZ", "__placeholder_testval__");   // as the indexer, for sanity checks
    b.write(out_dir + "/blast_pairs.fsf", PairTableKind::BlastPairs, "blast_pairs.dat.gz", src_size);
    note("stored %ld blast pairs; skipped %ld as having < 25 align pct overlap (%zu keys)\n",
                 stored, skipped, b.size());
}

// One JSON coordinate list as written by encode_json(\@ranges): [["l","r"],...] (numbers may be
// quoted or bare). Appends (l, r) pairs to out; false if malformed.
bool parse_ranges(sv s, std::vector<int32_t>& out, uint32_t& count) {
    size_t i = 0;
    auto skip = [&](char c) { if (i < s.size() && s[i] == c) { i++; return true; } return false; };
    auto num = [&](int32_t& v) {
        bool q = skip('"');
        size_t st = i;
        while (i < s.size() && (is_digit(s[i]) || s[i] == '-')) i++;
        int64_t x;
        if (!parse_i64(s.substr(st, i - st), x) || x < INT32_MIN || x > INT32_MAX) return false;
        v = int32_t(x);
        return !q || skip('"');
    };
    count = 0;
    if (!skip('[')) return false;
    if (skip(']')) return i == s.size();
    do {
        int32_t l, r;
        if (!skip('[') || !num(l) || !skip(',') || !num(r) || !skip(']')) return false;
        out.push_back(l);
        out.push_back(r);
        count++;
    } while (skip(','));
    return skip(']') && i == s.size();
}

void build_align_coords(const std::string& lib, const std::string& out_dir) {
    const std::string src = lib + "/trans.blast.align_coords.align_coords.dat";
    MappedFile in = MappedFile::open_or_die(src.c_str());
    PairTableBuilder b;
    std::vector<int32_t> coords;
    std::string value;
    sv f[4];
    long lines = 0;
    for (const char* p = in.begin(); p < in.end();) {
        sv line = next_line(p, in.end());
        lines++;
        if (split_tabs(line, f, 4) != 4) die("%s line %ld: expected 4 columns", src.c_str(), lines);
        coords.assign(2, 0);
        uint32_t na, nb;
        if (!parse_ranges(f[1], coords, na) || !parse_ranges(f[3], coords, nb))
            die("%s line %ld: cannot parse coordinates", src.c_str(), lines);
        coords[0] = int32_t(na);
        coords[1] = int32_t(nb);
        b.put(f[0], f[2], sv(reinterpret_cast<const char*>(coords.data()), coords.size() * 4));
    }
    // build_chr_gene_alignment_index.pl also stores this non-JSON test value.
    const uint32_t placeholder[2] = {kPlaceholderCount, kPlaceholderCount};
    b.put("geneABC", "geneXYZ", sv(reinterpret_cast<const char*>(placeholder), sizeof placeholder));
    b.write(out_dir + "/align_coords.fsf", PairTableKind::AlignCoords, "trans.blast.align_coords.align_coords.dat",
            in.size());
    note("stored %zu aligned gene pairs from %ld lines\n", b.size(), lines);
}

// build_fusion_annot_db_index.pl: the placeholder, "<gene>$;COORDS" for every gene span (keyed by
// gene name when it has one), then "<key>$;SIMPLE" for each line of fusion_annot_lib.gz whose
// simple annotation isn't ".". (Its COMPLEX values are only read by FusionAnnotator --full.)
void build_fusion_annot(const std::string& lib, const std::string& out_dir) {
    PairTableBuilder b;
    b.put("geneABC--geneXYZ", "", "__placeholder_testval__");
    {
        MappedFile spans = MappedFile::open_or_die((lib + "/ref_annot.gtf.gene_spans").c_str());
        sv x[7];
        std::string value;
        for (const char* p = spans.begin(); p < spans.end();) {
            sv line = next_line(p, spans.end());
            int n = split_tabs(line, x, 7);
            for (int i = n; i < 7; i++) x[i] = sv();
            sv gene = x[0];
            if (!x[5].empty() && x[5] != "0" && x[5] != ".") gene = x[5];
            value.assign(x[1]).append(":").append(x[2]).append("-").append(x[3]).append(":").append(x[4]);
            b.put(gene, "COORDS", value);
        }
    }
    const std::string src = lib + "/fusion_annot_lib.gz";
    const uint64_t src_size = file_size_or_die(src);
    gzFile gz = gzopen(src.c_str(), "rb");
    if (!gz) die("cannot open %s", src.c_str());
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(1 << 16);
    std::string line;
    long lines = 0, simple = 0;
    sv x[3];
    while (true) {
        line.clear();
        bool got = false;
        while (gzgets(gz, buf.data(), int(buf.size()))) {
            got = true;
            line.append(buf.data());
            if (line.back() == '\n') break;
        }
        if (!got) break;
        if (!line.empty() && line.back() == '\n') line.pop_back();
        lines++;
        int n = split_tabs(line, x, 3);
        for (int i = n; i < 3; i++) x[i] = sv();
        if (x[1] != ".") { b.put(x[0], "SIMPLE", x[1]); simple++; }
    }
    gzclose(gz);
    b.write(out_dir + "/fusion_annot.fsf", PairTableKind::FusionAnnot, "fusion_annot_lib.gz", src_size);
    note("stored %ld simple annotations from %ld lines (%zu keys in all)\n", simple, lines, b.size());
}

// A Berkeley DB file copied key for key (the coding-effect step's protein and Pfam databases, which
// are built by scripts whose inputs aren't kept in the library).
void build_from_bdb(const std::string& lib, const std::string& db_name, const std::string& out_dir, const std::string& out_name) {
    const std::string src = lib + "/" + db_name;
    const uint64_t src_size = file_size_or_die(src);
    PairTableBuilder b;
    bdb_btree_each(src, [&](sv k, sv v) { b.put(k, "", v); });
    b.write(out_dir + "/" + out_name, PairTableKind::KeyValue, db_name, src_size);
    note("copied %zu keys from %s\n", b.size(), db_name.c_str());
}


// FusionInspector's fusion_pair_to_mini_genome_join.pl reads the whole of ref_annot.gtf on every
// run (most of the run time when the library is on network storage) to collect the exon and CDS lines of
// the fusion genes. This table holds, for every gene id and gene name, the block that script's
// extract_gene_gtfs() + clean_gene_GTFs() would return for it, so a run reads a few pages.
//
// extract_gene_gtfs(): for each exon/CDS line, gene_id and gene_name are the first
// `gene_id "..."` / `gene_name "..."` attributes. When both exist and differ, the first match of
// the gene id (as a Perl regex) in column 9 becomes "name^id", and the label is "name^id"; else
// the label is the name, or the id. The line gets ` FI_gene_label "<label>";
// orig_coord_info "<chr>,<lend>,<rend>,<strand>";` and is filed under the gene id, and under the
// gene name when that is set and differs, in a group per (chr, gene_type, strand).
// clean_gene_GTFs(): a key with one group takes it; else each group scores 1 if its text has
// `gene_type "protein_coding"`, then -1 if it has ` tag "PAR";`, and the highest score wins.
// Ties: the Perl takes the last of the tied groups in hash-key order, which changes with
// PERL_HASH_SEED; fsf takes the first in GTF order.
namespace fi_gtf {

// First `<name> "<value>"` with a non-empty value, as /name \"([^\"]+)\"/.
bool attr(sv info, sv name, sv& value) {
    std::string pat(name);
    pat += " \"";
    for (size_t pos = 0; (pos = info.find(pat, pos)) != sv::npos; pos++) {
        size_t v = pos + pat.size();
        size_t q = info.find('"', v);
        if (q == sv::npos) return false;
        if (q > v) { value = info.substr(v, q - v); return true; }
    }
    return false;
}

// First match of `pat` used as a Perl regex in `text`, for gene ids, whose only metacharacter in
// practice is '.'. Other metacharacters are matched literally (counted by the caller).
size_t regex_find(sv text, sv pat) {
    if (pat.empty()) return 0;
    for (size_t i = 0; i + pat.size() <= text.size(); i++) {
        size_t k = 0;
        while (k < pat.size() && (pat[k] == '.' || pat[k] == text[i + k])) k++;
        if (k == pat.size()) return i;
    }
    return sv::npos;
}

bool has_regex_meta(sv s) { return s.find_first_of("\\^$|()[]{}*+?") != sv::npos; }

struct Line { uint64_t off; uint32_t len; };
struct Group { sv chr, gene_type, strand; std::vector<uint32_t> lines; };

// Appends one exon/CDS line as extract_gene_gtfs() files it, with its trailing "\n".
void format_line(sv line, std::string& out, long& meta_ids) {
    sv x[10];
    int n = split_tabs(line, x, 10);
    for (int i = n; i < 10; i++) x[i] = sv();
    sv info = x[8], gene_id, gene_name;
    const bool has_id = attr(info, "gene_id", gene_id);
    const bool has_name = attr(info, "gene_name", gene_name);
    std::string label;
    std::string new_info;
    bool edited = false;
    if (has_name) {
        label.assign(gene_name);
        if (has_id && gene_id != gene_name) {
            if (has_regex_meta(gene_id)) meta_ids++;
            new_info.assign(info);
            size_t at = regex_find(info, gene_id);
            if (at != sv::npos) new_info.replace(at, gene_id.size(), std::string(gene_name) + "^" + std::string(gene_id));
            edited = true;
            label.assign(gene_name).append("^").append(gene_id);
        }
    } else if (has_id) {
        label.assign(gene_id);
    }
    // join("\t", split(/\t/, $line)): trailing empty fields are gone.
    for (int i = 0; i < n; i++) {
        if (i) out += '\t';
        if (i == 8 && edited) out += new_info; else out.append(x[i]);
    }
    out.append(" FI_gene_label \"").append(label).append("\";");
    out.append(" orig_coord_info \"").append(x[0]).append(",").append(x[3]).append(",")
       .append(x[4]).append(",").append(x[6]).append("\";\n");
}

}  // namespace fi_gtf

void build_fi_gene_gtf(const std::string& lib, const std::string& out_dir) {
    using namespace fi_gtf;
    const std::string src = lib + "/ref_annot.gtf";
    MappedFile gtf = MappedFile::open_or_die(src.c_str());
    std::vector<Line> lines;
    std::vector<uint8_t> line_score;    // bit 0: gene_type "protein_coding", bit 1: ` tag "PAR";`
    ankerl::unordered_dense::map<std::string, std::vector<Group>> keys;
    sv x[10];
    for (const char* p = gtf.begin(); p < gtf.end();) {
        const char* start = p;
        sv line = next_line(p, gtf.end());
        if (!line.empty() && line[0] == '#') continue;
        bool word = false;
        for (char c : line) if (std::isalnum(static_cast<unsigned char>(c)) || c == '_') { word = true; break; }
        if (!word) continue;
        int n = split_tabs(line, x, 10);
        for (int i = n; i < 10; i++) x[i] = sv();
        if (x[2] != "exon" && x[2] != "CDS") continue;
        sv info = x[8], gene_id, gene_name, gene_type;
        const bool has_id = attr(info, "gene_id", gene_id);
        const bool has_name = attr(info, "gene_name", gene_name);
        attr(info, "gene_type", gene_type);
        const uint32_t idx = uint32_t(lines.size());
        lines.push_back({uint64_t(start - gtf.begin()), uint32_t(line.size())});
        uint8_t sc = 0;
        if (line.find("gene_type \"protein_coding\"") != sv::npos) sc |= 1;
        if (line.find(" tag \"PAR\";") != sv::npos) sc |= 2;
        line_score.push_back(sc);
        auto file = [&](sv key) {
            if (key.empty()) return;   // never looked up: fusion gene names are non-empty
            auto& groups = keys[std::string(key)];
            for (Group& g : groups)
                if (g.chr == x[0] && g.gene_type == gene_type && g.strand == x[6]) { g.lines.push_back(idx); return; }
            groups.push_back({x[0], gene_type, x[6], {idx}});
        };
        if (has_id) file(gene_id);
        if (has_name && gene_name != gene_id) file(gene_name);
    }

    // Choose each key's group, then build, compress and store each distinct block once.
    struct Item { std::string key; const std::vector<uint32_t>* lines; };
    std::vector<Item> items;
    items.reserve(keys.size());
    long ties = 0;
    std::vector<std::string> tied_keys;
    for (auto& [key, groups] : keys) {
        size_t best = 0;
        if (groups.size() > 1) {
            int best_score = 0;
            for (size_t i = 0; i < groups.size(); i++) {
                uint8_t any = 0;
                for (uint32_t l : groups[i].lines) any |= line_score[l];
                int score = (any & 2) ? -1 : (any & 1) ? 1 : 0;
                if (i == 0 || score > best_score) { best = i; best_score = score; }
            }
            int n_best = 0;
            for (size_t i = 0; i < groups.size(); i++) {
                uint8_t any = 0;
                for (uint32_t l : groups[i].lines) any |= line_score[l];
                int score = (any & 2) ? -1 : (any & 1) ? 1 : 0;
                n_best += score == best_score;
            }
            if (n_best > 1) { ties++; tied_keys.push_back(key); }
        }
        items.push_back({key, &groups[best].lines});
    }
    std::sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.key < b.key; });

    // Distinct line lists (a gene id and its name usually share one).
    struct VecHash {
        uint64_t operator()(const std::vector<uint32_t>* v) const {
            return ankerl::unordered_dense::detail::wyhash::hash(v->data(), v->size() * 4);
        }
    };
    struct VecEq {
        bool operator()(const std::vector<uint32_t>* a, const std::vector<uint32_t>* b) const { return *a == *b; }
    };
    ankerl::unordered_dense::map<const std::vector<uint32_t>*, uint32_t, VecHash, VecEq> distinct;
    std::vector<const std::vector<uint32_t>*> blocks;
    std::vector<uint32_t> item_block(items.size());
    for (size_t i = 0; i < items.size(); i++) {
        auto [it, inserted] = distinct.emplace(items[i].lines, uint32_t(blocks.size()));
        if (inserted) blocks.push_back(items[i].lines);
        item_block[i] = it->second;
    }

    std::vector<std::string> packed(blocks.size());
    std::atomic<long> meta_ids{0};
    auto pack = [&](size_t b) {
        std::string text;
        long meta = 0;
        for (uint32_t l : *blocks[b]) format_line(sv(gtf.begin() + lines[l].off, lines[l].len), text, meta);
        meta_ids += meta;
        uLongf cap = compressBound(uLong(text.size()));
        std::string& out = packed[b];
        out.resize(4 + cap);
        const uint32_t raw = uint32_t(text.size());
        std::memcpy(out.data(), &raw, 4);
        if (compress2(reinterpret_cast<Bytef*>(out.data() + 4), &cap, reinterpret_cast<const Bytef*>(text.data()),
                      uLong(text.size()), 6) != Z_OK)
            die("zlib compress failed");
        out.resize(4 + cap);
    };
    {
        const unsigned nt = std::max(1u, std::min(16u, std::thread::hardware_concurrency()));
        std::vector<std::thread> pool;
        std::atomic<size_t> next{0};
        for (unsigned t = 0; t < nt; t++)
            pool.emplace_back([&] { for (size_t b; (b = next++) < blocks.size();) pack(b); });
        for (auto& th : pool) th.join();
    }

    if (meta_ids) warn("%ld gene ids hold regex metacharacters other than '.'", long(meta_ids));
    PairTableBuilder tb;
    std::vector<uint64_t> block_off(blocks.size());
    std::vector<uint32_t> block_len(blocks.size());
    uint64_t packed_bytes = 0;
    for (size_t b = 0; b < blocks.size(); b++) {
        block_off[b] = tb.append_value(packed[b]);
        block_len[b] = uint32_t(packed[b].size());
        packed_bytes += packed[b].size();
        std::string().swap(packed[b]);
    }
    for (size_t i = 0; i < items.size(); i++)
        tb.put_at(items[i].key, "", block_off[item_block[i]], block_len[item_block[i]]);
    tb.write(out_dir + "/fi_gene_gtf.fsf", PairTableKind::GeneGtf, "ref_annot.gtf", gtf.size());
    // The tied keys, for comparisons with the Perl (whose pick for them depends on PERL_HASH_SEED).
    std::sort(tied_keys.begin(), tied_keys.end());
    std::string tie_text;
    for (const std::string& k : tied_keys) tie_text += k + "\n";
    const std::string tie_path = out_dir + "/fi_gene_gtf.ties.txt";
    FILE* tf = std::fopen(tie_path.c_str(), "w");
    if (!tf || std::fwrite(tie_text.data(), 1, tie_text.size(), tf) != tie_text.size() || std::fclose(tf) != 0)
        die("cannot write %s", tie_path.c_str());
    note("stored %zu gene keys (%zu distinct blocks, %.1f MB compressed) from %zu exon/CDS lines; "
                 "%ld keys with tied loci (first in GTF order kept; listed in fi_gene_gtf.ties.txt)\n",
                 items.size(), blocks.size(), double(packed_bytes) / 1e6, lines.size(), ties);
}

}  // namespace

int cmd_prep_lib(int argc, char** argv) {
    std::string lib, out_dir, only;
    bool help = false, force = false;
    Options opt;
    opt.flag("h|help", &help);
    opt.str("genome-lib-dir", &lib);
    opt.str("out-dir", &out_dir);
    opt.str("only", &only);
    opt.flag("force", &force);
    if (!opt.parse(argc, argv) || help || lib.empty()) {
        std::fputs("usage: fsf prep-lib --genome-lib-dir <ctat_genome_lib> [--out-dir <dir>] [--only <table>] [--force]\n"
                   "  Writes annot_filter_rule.conf, blast_pairs.fsf, align_coords.fsf, fusion_annot.fsf, prot_info.fsf, pfam_domains.fsf\n"
                   "  and fi_gene_gtf.fsf to --out-dir, default $FSF_PREP_DIR or <genome_lib_dir>/fsf_prep. Run once per genome library.\n"
                   "  --only <name>  build just that table (e.g. fi_gene_gtf, annot_rule)\n"
                   "  --force        replace a hand-edited annot_filter_rule.conf\n", stderr);
        return help ? 0 : 2;
    }
    if (out_dir.empty()) out_dir = prep_dir(lib);
    if (mkdir(out_dir.c_str(), 0755) != 0 && errno != EEXIST) die("cannot create %s: %s", out_dir.c_str(), std::strerror(errno));
    {
        std::vector<std::string> args = {"prep-lib"};
        for (int i = 1; i < argc; i++) args.push_back(argv[i]);
        log_open(out_dir, "fsf " + shell_join(args), "prep-lib.log", false);
    }
    const auto t_start = std::chrono::steady_clock::now();
    std::printf("fsf prep-lib  %s -> %s\n", lib.c_str(), out_dir.c_str());
    std::fflush(stdout);
    note("writing tables to %s", out_dir.c_str());
    auto want = [&](const char* name) { return only.empty() || only == name; };
    if (!only.empty() && only != "blast_pairs" && only != "align_coords" && only != "fusion_annot" && only != "prot_info" &&
        only != "pfam_domains" && only != "fi_gene_gtf" && only != "annot_rule")
        die("--only: unknown table %s", only.c_str());
    // The tables share nothing, so each is built on a thread of its own: a run waits mostly on
    // reading the library, and network storage serves parallel reads faster than one (one NFS
    // server measured: 150 MB/s for one stream, 320 MB/s for two). Peak memory (GENCODE v44 library):
    // 5.0 GB, against 4.9 GB one at a time (the big steps don't peak together).
    struct Job { const char* name; std::function<void()> run; };
    const std::vector<Job> jobs = {
        {"align_coords", [&] { build_align_coords(lib, out_dir); }},   // longest first
        {"prot_info", [&] { build_from_bdb(lib, "ref_annot.prot_info.dbm", out_dir, "prot_info.fsf"); }},
        {"fi_gene_gtf", [&] { build_fi_gene_gtf(lib, out_dir); }},
        {"fusion_annot", [&] { build_fusion_annot(lib, out_dir); }},
        {"pfam_domains", [&] { build_from_bdb(lib, "pfam_domains.dbm", out_dir, "pfam_domains.fsf"); }},
        {"blast_pairs", [&] { build_blast_pairs(lib, out_dir); }},
    };
    std::vector<std::string> names;
    std::vector<const Job*> todo;
    if (want("annot_rule")) names.push_back("annot_rule");
    for (const Job& j : jobs)
        if (want(j.name)) { names.push_back(j.name); todo.push_back(&j); }
    bool rule_ok = true;
    {
        Progress progress(names);
        // The rule first, so an untranslatable one is reported at once; the tables are still built.
        size_t first = 0;
        if (want("annot_rule")) {
            progress.start(0);
            rule_ok = prep_annot_rule(lib, out_dir, force);
            progress.done(0, rule_ok, rule_ok ? "" : "needs a hand-written config");
            first = 1;
        }
        std::vector<std::thread> threads;
        for (size_t k = 0; k < todo.size(); k++) {
            const size_t step = first + k;
            progress.start(step);
            threads.emplace_back([&progress, step, job = todo[k]] {
                job->run();
                progress.done(step);
            });
        }
        for (std::thread& t : threads) t.join();
    }
    if (!rule_ok)
        die("%s%s/%s still has to be written by hand (see the warning above)", only.empty() ? "the tables are built, but " : "",
            out_dir.c_str(), kAnnotRuleFile);
    std::printf("done in %s -> %s   log: prep-lib.log\n",
                format_duration(std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count()).c_str(), out_dir.c_str());
    return 0;
}

int cmd_dump_pairs(int argc, char** argv) {
    if (argc < 2) { std::fputs("usage: fsf _dump-pairs <table.fsf>\n", stderr); return 2; }
    MappedFile f = MappedFile::open_or_die(argv[1]);
    if (f.size() < sizeof(PairTableHeader)) die("not a pair table");
    const auto* h = reinterpret_cast<const PairTableHeader*>(f.data());
    PairTable t;
    t.open(argv[1], PairTableKind(h->kind), "/nonexistent");
    OutBuf o(1);
    sv a, b, v;
    for (uint64_t i = 0; i < t.size(); i++) {
        t.entry(i, a, b, v);
        if (PairTableKind(h->kind) == PairTableKind::FusionAnnot) o.put(a).put('\t').put(b).put('\t');
        else if (PairTableKind(h->kind) == PairTableKind::KeyValue) o.put(a).put('\t');
        else o.put(a).put("--").put(b).put('\t');
        if (PairTableKind(h->kind) == PairTableKind::AlignCoords) {
            const int32_t* c = reinterpret_cast<const int32_t*>(v.data());
            uint32_t na = uint32_t(c[0]), nb = uint32_t(c[1]);
            if (na == kPlaceholderCount) { o.put("RAW:__placeholder_testval__\n"); continue; }
            for (uint32_t k = 0; k < na + nb; k++) {
                if (k == na) o.put('\t');
                else if (k) o.put(',');
                o.put_int(c[2 + 2 * k]).put('-').put_int(c[3 + 2 * k]);
            }
            if (nb == 0) o.put('\t');
        } else if (PairTableKind(h->kind) == PairTableKind::FusionAnnot || PairTableKind(h->kind) == PairTableKind::KeyValue) {
            o.put(v);
        } else {
            o.put(v);
        }
        o.put('\n');
    }
    return 0;
}

}  // namespace fsf

namespace fsf {
// fsf _dump-bdb <file.db>: every key and value of a Berkeley DB B-tree, as "key<TAB>value" (for
// checking core/bdb_reader against Perl's DB_File).
int cmd_dump_bdb(int argc, char** argv) {
    if (argc < 2) { std::fputs("usage: fsf _dump-bdb <file>\n", stderr); return 2; }
    OutBuf o(1);
    bdb_btree_each(argv[1], [&](sv k, sv v) { o.put(k).put('\t').put(v).put('\n'); });
    return 0;
}
}  // namespace fsf
