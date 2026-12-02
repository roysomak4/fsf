// Phase 5 step 5, part a: FusionInspector's IGV tracks on the fusion contigs. Drop-ins for:
//   fsf fi-cytoband        util/fasta_and_gtf_to_cytoband.pl
//   fsf fi-gene-bed        util/gtf_gene_to_bed.pl (PerlLib GTF_utils + Gene_obj::to_BED_format)
//   fsf fi-bed-tabix       `sort -k1,1 -k2,2n`, `bgzip -f` and `tabix -p bed` on that BED
//   fsf fi-pfam            util/get_pfam_domain_info.pl (Pfam hits from pfam_domains.fsf)
//   fsf fi-seqsimilar      util/get_seq_similar_region_FI_coordinates.pl (align_coords.fsf)
//   fsf fi-gff3-to-bed     util/transcript_gff3_to_bed.pl
//
// Where the Perl's output order is hash order, fsf uses a fixed one:
//   - fi-gene-bed: transcripts in GTF order (FusionInspector sorts the file next anyway);
//   - fi-pfam and fi-seqsimilar: contigs in GTF order, transcripts and Pfam domains in first-seen
//     order. The match ids (pfam_match_N, seqsimilar_N) count in that order, so they differ from a
//     Perl run's (which differ between Perl runs too);
//   - fi-gff3-to-bed: features in first-seen order within each scaffold (scaffolds sorted, as in
//     the Perl).
//   - fi-cytoband: genes starting at the same contig position stay in GTF order.
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <string>
#include <unistd.h>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/gene_spans.hpp"
#include "core/log.hpp"
#include "core/json_dom.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/pair_table.hpp"
#include "htslib/bgzf.h"
#include "htslib/tbx.h"
#include "stages/fi.hpp"

namespace fsf {

std::vector<std::pair<std::string, std::string>> fi_read_fasta(const std::string& path) {
    std::vector<std::pair<std::string, std::string>> out;
    MappedFile f = MappedFile::open_or_die(path.c_str());
    const char* p = f.begin();
    while (p < f.end()) {
        sv line = next_line(p, f.end());
        if (!line.empty() && line[0] == '>') {
            size_t k = 1;
            while (k < line.size() && !std::isspace(static_cast<unsigned char>(line[k]))) k++;
            out.emplace_back(std::string(line.substr(1, k - 1)), std::string());
        } else if (!out.empty()) {
            std::string& s = out.back().second;
            for (char c : line)
                if (!std::isspace(static_cast<unsigned char>(c))) s.push_back(c);
        }
    }
    return out;
}

namespace {

double num(sv s) { return std::strtod(std::string(s).c_str(), nullptr); }
bool perl_true(sv s) { return !s.empty() && s != "0"; }

// split(/\t/, $line): trailing empty fields dropped.
std::vector<sv> split_tabs_perl(sv line, char sep = '\t') {
    std::vector<sv> out;
    size_t start = 0;
    for (size_t i = 0; i <= line.size(); i++)
        if (i == line.size() || line[i] == sep) { out.push_back(line.substr(start, i - start)); start = i + 1; }
    while (!out.empty() && out.back().empty()) out.pop_back();
    return out;
}

// $info =~ /KEY "([^"]+)"/ (close = true) or /KEY "([^"]+)/ (close = false): the leftmost match.
std::optional<std::string> attr(sv info, sv key, bool close) {
    const std::string pat = std::string(key) + " \"";
    for (size_t at = info.find(pat); at != sv::npos; at = info.find(pat, at + 1)) {
        const size_t s = at + pat.size();
        size_t e = s;
        while (e < info.size() && info[e] != '"') e++;
        if (e == s) continue;                    // [^"]+ needs a character
        if (close && e == info.size()) continue; // no closing quote
        return std::string(info.substr(s, e - s));
    }
    return std::nullopt;
}

bool has_word_char(sv line) {   // /\w/
    return std::any_of(line.begin(), line.end(), [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; });
}

using Span = std::pair<int64_t, int64_t>;

// Overlap_piler::simple_coordsets_collapser: overlapping (not merely touching) spans merge; the
// result is in coordinate order. Empty input gives one span of undefined coordinates (nullopt).
std::optional<std::vector<Span>> collapse(std::vector<Span> v) {
    if (v.empty()) return std::nullopt;
    for (Span& s : v) if (s.first > s.second) std::swap(s.first, s.second);
    std::stable_sort(v.begin(), v.end(), [](const Span& a, const Span& b) { return a.first < b.first; });
    std::vector<Span> out;
    for (const Span& s : v) {
        if (!out.empty() && out.back().first <= s.second && out.back().second >= s.first) {
            out.back().first = std::min(out.back().first, s.first);
            out.back().second = std::max(out.back().second, s.second);
        } else {
            out.push_back(s);
        }
    }
    return out;
}

// ---- Gene_obj::to_BED_format --------------------------------------------------------------------

struct End { int64_t end5, end3; };

// A Gene_obj made by populate_gene_object(\%CDS, \%mRNA) (each a hash end5 -> end3), printed by
// to_BED_format. The coordinates are distinct by end5, as hash keys are.
std::string bed_line(const std::string& scaffold, const std::string& trans_id, const std::string& gene_id,
                     const std::string& com_name_in, const std::string& score, const std::vector<End>& mrna,
                     const std::vector<End>& cds, bool join_adjacent) {
    // refine_gene_object(): each mRNA exon gets the CDS piece it contains.
    if (mrna.size() < cds.size())
        die("fsf: transcript %s has more CDS pieces than exons (Gene_obj's 'mRNA exons < CDS exons' case), which fsf doesn't handle",
            trans_id.c_str());
    struct Exon { End e; std::optional<End> c; };
    std::vector<Exon> exons;
    for (const End& m : mrna) {
        const int64_t m1 = std::min(m.end5, m.end3), m2 = std::max(m.end5, m.end3);
        Exon x{m, std::nullopt};
        int n = 0;
        for (const End& c : cds) {
            const int64_t c1 = std::min(c.end5, c.end3), c2 = std::max(c.end5, c.end3);
            if (c1 >= m1 && c2 <= m2) { if (!n++) x.c = c; }
        }
        if (n > 1) die("fsf: an exon of %s contains %d CDS pieces; the Perl keeps one in hash order", trans_id.c_str(), n);
        exons.push_back(x);
    }
    // trivial_refinement(): strand from the first exon (by end5) that isn't a single base.
    std::stable_sort(exons.begin(), exons.end(), [](const Exon& a, const Exon& b) { return a.e.end5 < b.e.end5; });
    std::string strand = "0";
    for (const Exon& x : exons) if (x.e.end5 != x.e.end3) { strand = x.e.end5 < x.e.end3 ? "+" : "-"; break; }
    if (join_adjacent) {   // join_adjacent_exons(): GTF_utils has already joined adjacent pieces
        std::vector<Exon> ordered = exons;
        if (strand == "-") std::reverse(ordered.begin(), ordered.end());
        for (size_t i = 1; i < ordered.size(); i++) {
            const End& p = ordered[i - 1].e;
            const End& n = ordered[i].e;
            if ((strand == "+" && p.end3 == n.end5 - 1) || (strand == "-" && p.end3 == n.end5 + 1))
                die("fsf: adjacent exons left in %s after joining, which fsf doesn't expect", trans_id.c_str());
        }
    }
    int64_t gmin = INT64_MAX, gmax = INT64_MIN, cmin = INT64_MAX, cmax = INT64_MIN;
    bool has_cds = false;
    for (const Exon& x : exons) {
        gmin = std::min({gmin, x.e.end5, x.e.end3});
        gmax = std::max({gmax, x.e.end5, x.e.end3});
        if (x.c) { has_cds = true; cmin = std::min({cmin, x.c->end5, x.c->end3}); cmax = std::max({cmax, x.c->end5, x.c->end3}); }
    }
    if (!has_cds) { cmin = gmin; cmax = gmax; }
    std::vector<Span> coords;
    for (const Exon& x : exons) coords.push_back({std::min(x.e.end5, x.e.end3), std::max(x.e.end5, x.e.end3)});
    const int64_t glend = coords.front().first, grend = coords.back().second;
    std::string com_name = gene_id.empty() ? com_name_in : gene_id + ";" + com_name_in;
    com_name = trans_id.empty() ? "ID=" + com_name : "ID=" + trans_id + ";" + com_name;
    for (char& ch : com_name) if (ch == ' ') ch = '_';
    std::string lengths, starts;
    for (size_t i = 0; i < coords.size(); i++) {
        if (i) { lengths += ','; starts += ','; }
        lengths += std::to_string(coords[i].second - coords[i].first + 1);
        starts += std::to_string(coords[i].first - glend);
    }
    return scaffold + "\t" + std::to_string(glend - 1) + "\t" + std::to_string(grend) + "\t" + com_name + "\t" + score + "\t" +
           strand + "\t" + std::to_string(cmin - 1) + "\t" + std::to_string(cmax) + "\t0\t" + std::to_string(coords.size()) +
           "\t" + lengths + "\t" + starts + "\n";
}

// GTF_utils::_join_overlapping_coords: the pieces' spans merged where they overlap or touch,
// given back as end5 -> end3 in the pieces' orientation ('-' when none can be told).
std::vector<End> join_pieces(const std::vector<End>& pieces, const std::string& what) {
    char orient = 0;
    std::vector<Span> spans;
    for (const End& p : pieces) {
        const char o = p.end5 < p.end3 ? '+' : p.end5 > p.end3 ? '-' : 0;
        if (o && !orient) orient = o;
        else if (o && o != orient) die("Error, conflicting orientation info: %s", what.c_str());
        spans.push_back({std::min(p.end5, p.end3), std::max(p.end5, p.end3)});
    }
    std::vector<Span> piles = *collapse(spans);
    std::vector<Span> joined{piles.front()};
    for (size_t i = 1; i < piles.size(); i++) {
        if (piles[i].first == joined.back().second + 1) joined.back().second = piles[i].second;
        else joined.push_back(piles[i]);
    }
    std::vector<End> out;
    for (const Span& s : joined) out.push_back(orient == '+' ? End{s.first, s.second} : End{s.second, s.first});
    return out;
}

// A hash end5 -> end3 filled in order: a later end5 replaces the earlier value.
void hash_put(std::vector<End>& v, End e) {
    for (End& x : v) if (x.end5 == e.end5) { x.end3 = e.end3; return; }
    v.push_back(e);
}

std::string usage_die(const char* text) { std::fputs(text, stderr); std::exit(255); }

}  // namespace

// ---- fi-cytoband ---------------------------------------------------------------------------------

// fsf fi-cytoband genome.fasta annotations.gtf   (stdout)
int cmd_fi_cytoband(int argc, char** argv) {
    if (argc < 3 || !perl_true(argv[1]) || !perl_true(argv[2])) usage_die("\n\n\tusage: fsf fi-cytoband genome.fasta annotations.gtf\n\n");
    struct Gene { std::string id; int64_t lend = INT64_MAX, rend = INT64_MIN; };
    ankerl::unordered_dense::map<std::string, std::vector<Gene>> genes;   // contig -> genes in GTF order
    ankerl::unordered_dense::map<std::string, size_t> gene_index;          // "contig|name" -> index in its contig
    {
        MappedFile f = MappedFile::open_or_die(argv[2]);
        const char* p = f.begin();
        while (p < f.end()) {
            sv line = next_line(p, f.end());
            std::vector<sv> x = split_tabs_perl(line);
            const sv info = x.size() > 8 ? x[8] : sv();
            std::optional<std::string> id = attr(info, "gene_id", false);
            if (!id) die("Error, cannot parse gene_id info from %.*s", int(info.size()), info.data());
            if (auto name = attr(info, "gene_name", false)) id = name;
            const std::string contig(x.size() > 0 ? x[0] : sv());
            const std::string key = contig + "|" + *id;
            auto [it, inserted] = gene_index.try_emplace(key, genes[contig].size());
            if (inserted) genes[contig].push_back(Gene{key, INT64_MAX, INT64_MIN});
            Gene& g = genes[contig][it->second];
            for (int k : {3, 4}) {
                const int64_t v = x.size() > size_t(k) ? int64_t(num(x[size_t(k)])) : 0;
                g.lend = std::min(g.lend, v);
                g.rend = std::max(g.rend, v);
            }
        }
    }
    OutBuf out(1);
    for (auto& [acc, seq] : fi_read_fasta(argv[1])) {
        auto it = genes.find(acc);
        if (it == genes.end()) die("Error, no genes on %s", acc.c_str());
        std::vector<Gene> gs = it->second;
        std::stable_sort(gs.begin(), gs.end(), [](const Gene& a, const Gene& b) { return a.lend < b.lend; });
        int64_t prev = 1;
        for (const Gene& g : gs) {
            out.put(acc).put('\t').put_int(prev).put('\t').put_int(g.lend).put("\tspacer_").put_int(prev).put("\tgneg\n");
            out.put(acc).put('\t').put_int(g.lend).put('\t').put_int(g.rend).put('\t').put(g.id).put("\tgpos100\n");
            prev = g.rend;
        }
        out.put(acc).put('\t').put_int(prev).put('\t').put_int(int64_t(seq.size())).put("\tspacer_").put_int(prev).put("\tgneg\n");
    }
    return 0;
}

// ---- fi-gene-bed ---------------------------------------------------------------------------------

// GTF_utils::GTF_to_gene_objs + to_BED_format for every transcript: BED lines in GTF order.
std::string fi_gene_bed(const std::string& gtf) {
    struct Tx { std::string seq, gene, id; std::vector<End> cds, mrna; bool coding = true; std::string type; };
    std::vector<Tx> txs;
    ankerl::unordered_dense::map<std::string, size_t> tx_index;   // seq \x1f gene \x1f [type \x1f] transcript
    ankerl::unordered_dense::map<std::string, std::string> seq_of, name_of;
    MappedFile f = MappedFile::open_or_die(gtf.c_str());
    const char* p = f.begin();
    while (p < f.end()) {
        sv line = next_line(p, f.end());
        if (!has_word_char(line) || line[0] == '#') continue;
        std::vector<sv> x = split_tabs_perl(line);
        x.resize(std::max<size_t>(x.size(), 9));
        const std::string seqname(x[0]);
        const int64_t lend = int64_t(num(x[3])), rend = int64_t(num(x[4]));
        const End e = x[6] == "+" ? End{lend, rend} : End{rend, lend};
        std::optional<std::string> gene = attr(x[8], "gene_id", true);
        if (!gene) die("Error, cannot get gene_id from %.*s of line\n%.*s", int(x[8].size()), x[8].data(), int(line.size()), line.data());
        auto sit = seq_of.find(*gene);
        if (sit != seq_of.end() && sit->second != seqname) *gene = seqname + "|" + *gene;   // unique per scaffold
        seq_of[*gene] = seqname;
        std::optional<std::string> tid = attr(x[8], "transcript_id", true);
        if (!tid) die("Error, cannot get transcript_id from %.*s of line\n%.*s", int(x[8].size()), x[8].data(), int(line.size()), line.data());
        if (auto name = attr(x[8], "name", true)) name_of[*gene] = *name;
        const sv type = x[2];
        if (type == "transcript" || type == "gene" || type == "Selenocysteine") continue;
        const bool cds = type == "CDS" || type == "stop_codon" || type == "start_codon";
        const bool mrna = type == "exon" || type.find("UTR") != sv::npos;
        std::string key = seqname + '\x1f' + *gene + '\x1f';
        if (!cds && !mrna) key += std::string(type) + '\x1f';
        key += *tid;
        auto [it, inserted] = tx_index.try_emplace(key, txs.size());
        if (inserted) txs.push_back(Tx{seqname, *gene, *tid, {}, {}, cds || mrna, cds || mrna ? "" : std::string(type)});
        Tx& t = txs[it->second];
        if (cds) { t.cds.push_back(e); t.mrna.push_back(e); }
        else if (mrna) t.mrna.push_back(e);
        else hash_put(t.mrna, e);   // noncoding feature: $coords{$end5} = $end3
    }
    std::string out;
    for (const Tx& t : txs) {
        auto nit = name_of.find(t.gene);
        const std::string com = nit != name_of.end() && perl_true(nit->second) ? nit->second : t.id;
        if (t.coding) {
            std::vector<End> cds = t.cds.empty() ? std::vector<End>{} : join_pieces(t.cds, t.id);
            std::vector<End> mrna = join_pieces(t.mrna, t.id);
            out += bed_line(t.seq, t.id, t.gene, com, "0", mrna, cds, true);
        } else {
            out += bed_line(t.seq, t.id, t.gene, com, "0", t.mrna, {}, false);
        }
    }
    return out;
}

// fsf fi-gene-bed file.gtf   (stdout)
int cmd_fi_gene_bed(int argc, char** argv) {
    if (argc < 2 || !perl_true(argv[1])) usage_die("usage: fsf fi-gene-bed file.GTF > file.bed\n\n");
    note("parsing GTF file: %s", argv[1]);
    OutBuf out(1);
    out.put(fi_gene_bed(argv[1]));
    return 0;
}

// ---- fi-bed-tabix --------------------------------------------------------------------------------

// sort -k1,1 -k2,2n (C locale) on BED text, then bgzip to `gz_path` and a tabix -p bed index.
void fi_bed_tabix(const std::string& bed_text, const std::string& gz_path) {
    std::vector<sv> lines;
    for (const char* p = bed_text.data(); p < bed_text.data() + bed_text.size();) lines.push_back(next_line(p, bed_text.data() + bed_text.size()));
    auto key1 = [](sv l) { size_t k = 0; while (k < l.size() && l[k] != ' ' && l[k] != '\t') k++; return l.substr(0, k); };
    auto key2 = [&](sv l) {   // field 2 under sort's blank-separated fields, read as a number
        size_t k = key1(l).size();
        while (k < l.size() && (l[k] == ' ' || l[k] == '\t')) k++;
        return std::strtod(std::string(l.substr(k, 32)).c_str(), nullptr);
    };
    std::stable_sort(lines.begin(), lines.end(), [&](sv a, sv b) {
        const int c = key1(a).compare(key1(b));
        if (c) return c < 0;
        const double x = key2(a), y = key2(b);
        if (x != y) return x < y;
        return a < b;
    });
    BGZF* fp = bgzf_open(gz_path.c_str(), "w");
    if (!fp) die("cannot write %s: %s", gz_path.c_str(), std::strerror(errno));
    for (sv l : lines)
        if (bgzf_write(fp, l.data(), l.size()) < 0 || bgzf_write(fp, "\n", 1) < 0) die("cannot write %s", gz_path.c_str());
    if (bgzf_close(fp) != 0) die("cannot write %s", gz_path.c_str());
    if (tbx_index_build(gz_path.c_str(), 0, &tbx_conf_bed) != 0) die("cannot index %s", gz_path.c_str());
}

// fsf fi-bed-tabix finspector.bed   (writes finspector.bed.sorted.bed.gz and .tbi)
int cmd_fi_bed_tabix(int argc, char** argv) {
    if (argc < 2) usage_die("usage: fsf fi-bed-tabix file.bed   (writes file.bed.sorted.bed.gz and its .tbi)\n");
    MappedFile f = MappedFile::open_or_die(argv[1]);
    fi_bed_tabix(std::string(f.view()), std::string(argv[1]) + ".sorted.bed.gz");
    return 0;
}

// ---- fi-pfam -------------------------------------------------------------------------------------

std::string fi_pfam_gff3(const std::string& finspector_gtf, const PairTable& pfam) {
    struct Cds { int64_t lend, rend, rel_lend = 0, rel_rend = 0; };
    struct Contig { std::string name; std::vector<std::string> tx_order; ankerl::unordered_dense::map<std::string, std::vector<Cds>> tx; };
    std::vector<Contig> contigs;
    ankerl::unordered_dense::map<std::string, size_t> contig_index;
    {
        MappedFile f = MappedFile::open_or_die(finspector_gtf.c_str());
        const char* p = f.begin();
        while (p < f.end()) {
            sv line = next_line(p, f.end());
            if (!has_word_char(line)) continue;
            std::vector<sv> x = split_tabs_perl(line);
            x.resize(std::max<size_t>(x.size(), 9));
            if (x[2] != "CDS") continue;
            std::optional<std::string> tid = attr(x[8], "transcript_id", true);
            if (!tid) continue;
            std::vector<sv> pts = split_tabs_perl(*tid, '^');
            const std::string t = pts.empty() ? std::string() : std::string(pts.back());
            auto [it, inserted] = contig_index.try_emplace(std::string(x[0]), contigs.size());
            if (inserted) contigs.push_back(Contig{std::string(x[0]), {}, {}});
            Contig& c = contigs[it->second];
            auto [tit, new_tx] = c.tx.try_emplace(t);
            if (new_tx) c.tx_order.push_back(t);
            tit->second.push_back(Cds{int64_t(num(x[3])), int64_t(num(x[4]))});
        }
    }
    std::string out;
    long counter = 0;
    for (Contig& c : contigs) {
        std::vector<std::string> acc_order;
        ankerl::unordered_dense::map<std::string, std::vector<Span>> by_acc;
        for (const std::string& t : c.tx_order) {
            sv v;
            if (!pfam.find(t, "", v) || !perl_true(v)) continue;
            JsonValue j;
            if (!json_parse(v, j)) { warn("Pfam track: the stored entry for %s isn't valid JSON; skipped", t.c_str()); continue; }
            if (j.kind != JsonValue::Array || j.items.empty()) continue;
            // assign_rel_coords(): CDS pieces in contig order, numbered along the CDS.
            std::vector<Cds>& pieces = c.tx[t];
            std::vector<size_t> order(pieces.size());
            for (size_t i = 0; i < order.size(); i++) order[i] = i;
            std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return pieces[a].lend < pieces[b].lend; });
            int64_t prev = 0;
            for (size_t i : order) {
                pieces[i].rel_lend = prev + 1;
                pieces[i].rel_rend = prev + (pieces[i].rend - pieces[i].lend + 1);
                prev = pieces[i].rel_rend;
            }
            for (const JsonValue& h : j.items) {
                const JsonValue* d = h.get("hmmer_domain");
                const JsonValue* qs = h.get("query_start");
                const JsonValue* qe = h.get("query_end");
                const std::string dom = d ? d->text : std::string();
                const double pl = (qs ? num(qs->text) : 0) * 3, pr = (qe ? num(qe->text) : 0) * 3;
                for (const Cds& s : pieces) {
                    if (pl < double(s.rel_rend) && pr > double(s.rel_lend)) {
                        const double e5 = pl <= double(s.rel_lend) ? double(s.lend) : pl - double(s.rel_lend) + double(s.lend);
                        const double e3 = pr >= double(s.rel_rend) ? double(s.rend) : double(s.rend) - (double(s.rel_rend) - pr);
                        auto [ait, new_acc] = by_acc.try_emplace(dom);
                        if (new_acc) acc_order.push_back(dom);
                        ait->second.push_back({int64_t(e5), int64_t(e3)});
                        if (double(int64_t(e5)) != e5 || double(int64_t(e3)) != e3)
                            die("fsf fi-pfam: a non-integer Pfam coordinate for %s (%s)", t.c_str(), dom.c_str());
                    }
                }
            }
        }
        for (const std::string& acc : acc_order) {
            counter++;
            const std::vector<Span> spans = *collapse(by_acc[acc]);   // never empty here
            for (const Span& s : spans)
                out += c.name + "\tPfam\tmatch\t" + std::to_string(s.first) + "\t" + std::to_string(s.second) + "\t.\t+\t.\tID=pfam_match_" +
                       std::to_string(counter) + "; Target=" + acc + "\n";
        }
    }
    return out;
}

// fsf fi-pfam --finspector_gtf <gtf> --genome_lib_dir <dir>   (stdout)
int cmd_fi_pfam(int argc, char** argv) {
    std::string gtf, lib;
    Options opt;
    opt.str("finspector-gtf", &gtf);
    opt.str("genome-lib-dir", &lib);
    if (!opt.parse(argc, argv)) return 255;
    if (gtf.empty() || lib.empty()) usage_die("usage: fsf fi-pfam --finspector-gtf <finspector.gtf> --genome-lib-dir <dir>\n");
    PairTable pfam;
    pfam.open(prep_dir(lib) + "/pfam_domains.fsf", PairTableKind::KeyValue, lib);
    OutBuf out(1);
    out.put(fi_pfam_gff3(gtf, pfam));
    return 0;
}

// ---- fi-seqsimilar -------------------------------------------------------------------------------

std::string fi_seqsimilar_gff3(const std::string& finspector_gtf, const PairTable& align_coords) {
    struct Map { int64_t clend, crend, glend, grend; std::string orient; };
    struct Contig { std::string name; ankerl::unordered_dense::map<std::string, std::vector<Map>> genes; };
    std::vector<Contig> contigs;
    ankerl::unordered_dense::map<std::string, size_t> contig_index;
    {
        ankerl::unordered_dense::set<std::string> seen;
        MappedFile f = MappedFile::open_or_die(finspector_gtf.c_str());
        const char* p = f.begin();
        while (p < f.end()) {
            sv line = next_line(p, f.end());
            if (!has_word_char(line)) continue;
            std::vector<sv> x = split_tabs_perl(line);
            x.resize(std::max<size_t>(x.size(), 9));
            if (x[2] != "exon") continue;
            std::optional<std::string> gene = attr(x[8], "gene_name", true);
            if (!gene) gene = attr(x[8], "gene_id", false);
            if (!gene) die("Error, couldn't extract gene_name or gene_id from %.*s", int(x[8].size()), x[8].data());
            std::optional<std::string> orig = attr(x[8], "orig_coord_info", true);
            if (!orig) die("Error, couldn't extract orig coords from %.*s", int(x[8].size()), x[8].data());
            const std::string token = std::string(x[0]) + "^" + *gene + "^" + std::string(x[3]) + "^" + std::string(x[4]) + "^" + *orig;
            if (!seen.insert(token).second) continue;
            std::vector<sv> g = split_tabs_perl(*orig, ',');
            g.resize(std::max<size_t>(g.size(), 4));
            auto [it, inserted] = contig_index.try_emplace(std::string(x[0]), contigs.size());
            if (inserted) contigs.push_back(Contig{std::string(x[0]), {}});
            contigs[it->second].genes[*gene].push_back(
                Map{int64_t(num(x[3])), int64_t(num(x[4])), int64_t(num(g[1])), int64_t(num(g[2])), std::string(g[3])});
        }
    }
    std::string out;
    long counter = 0;
    auto regions = [](const std::vector<Span>& sim, const std::vector<Map>* maps) {
        std::vector<Span> pairs;
        for (Span s : sim) {
            if (s.first > s.second) std::swap(s.first, s.second);
            if (!maps) continue;
            for (const Map& m : *maps) {
                const int64_t cl = std::min(m.clend, m.crend), cr = std::max(m.clend, m.crend);
                const int64_t gl = std::min(m.glend, m.grend), gr = std::max(m.glend, m.grend);
                if (gl < s.second && gr > s.first) {
                    int64_t c[4] = {gl, s.first, gr, s.second};
                    std::sort(c, c + 4);
                    const int64_t ld = c[1] - gl, rd = gr - c[2];
                    if (m.orient == "+") pairs.push_back({cl + ld, cr - rd});
                    else pairs.push_back({cl + rd, cr - ld});
                }
            }
        }
        return collapse(pairs);
    };
    auto write = [&](const std::string& contig, const std::optional<std::vector<Span>>& rs) {
        const std::string tail = "\t.\t+\t.\tID=seqsimilar_" + std::to_string(counter) + "; Target=blastpair\n";
        if (!rs) { out += contig + "\tseqsimilar\tmatch\t\t" + tail; return; }   // the Perl's [undef, undef]
        for (const Span& s : *rs) out += contig + "\tseqsimilar\tmatch\t" + std::to_string(s.first) + "\t" + std::to_string(s.second) + tail;
    };
    for (const Contig& c : contigs) {
        SeqSim sim;
        if (!seq_similar(align_coords, c.name, sim)) continue;
        std::vector<sv> parts;   // split(/--/, $contig)
        for (size_t s = 0;;) {
            size_t k = c.name.find("--", s);
            parts.push_back(sv(c.name).substr(s, k == std::string::npos ? std::string::npos : k - s));
            if (k == std::string::npos) break;
            s = k + 2;
        }
        while (!parts.empty() && parts.back().empty()) parts.pop_back();
        const std::string ga = parts.size() > 0 ? std::string(parts[0]) : "", gb = parts.size() > 1 ? std::string(parts[1]) : "";
        auto find = [&](const std::string& g) -> const std::vector<Map>* { auto it = c.genes.find(g); return it == c.genes.end() ? nullptr : &it->second; };
        ++counter;
        write(c.name, regions(sim.a, find(ga)));
        ++counter;
        write(c.name, regions(sim.b, find(gb)));
    }
    return out;
}

// fsf fi-seqsimilar --finspector_gtf <gtf> --genome_lib_dir <dir>   (stdout)
int cmd_fi_seqsimilar(int argc, char** argv) {
    std::string gtf, lib;
    Options opt;
    opt.str("finspector-gtf", &gtf);
    opt.str("genome-lib-dir", &lib);
    if (!opt.parse(argc, argv)) return 255;
    if (gtf.empty() || lib.empty()) usage_die("usage: fsf fi-seqsimilar --finspector-gtf <finspector.gtf> --genome-lib-dir <dir>\n");
    PairTable align_coords;
    align_coords.open(prep_dir(lib) + "/align_coords.fsf", PairTableKind::AlignCoords, lib);
    OutBuf out(1);
    out.put(fi_seqsimilar_gff3(gtf, align_coords));
    return 0;
}

// ---- fi-gff3-to-bed ------------------------------------------------------------------------------

std::string fi_gff3_to_bed(const std::string& gff3_text, double min_per_id) {
    struct Feat { std::string scaff, gene, trans; std::vector<End> coords; bool empty_coords = false; };
    std::vector<Feat> feats;
    ankerl::unordered_dense::map<std::string, size_t> index;
    struct Info { double sum_len = 0, sum_per_id_len = 0; bool has_per_id = false; };
    ankerl::unordered_dense::map<std::string, Info> info_of;
    const char* p = gff3_text.data();
    const char* end = p + gff3_text.size();
    while (p < end) {
        sv line = next_line(p, end);
        if (!has_word_char(line)) continue;
        std::vector<sv> x = split_tabs_perl(line);
        const bool ok = x.size() >= 8 && x.size() > 8 && x[8].find("ID=") != sv::npos &&
                        (x[8].find("Name=") != sv::npos || x[8].find("Target=") != sv::npos);
        if (!ok) { note("ignoring line: %.*s", int(line.size()), line.data()); continue; }
        if (x[2] == "expressed_sequence_match") continue;
        ankerl::unordered_dense::map<std::string, std::string> atts;
        for (sv part : split_tabs_perl(x[8], ';')) {
            std::string s(part);
            // s/^\s+|\s+$//  (the first match only)
            size_t a = 0;
            while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) a++;
            if (a > 0) s.erase(0, a);
            else { size_t b = s.size(); while (b > 0 && std::isspace(static_cast<unsigned char>(s[b - 1]))) b--; s.resize(b); }
            s.erase(std::remove(s.begin(), s.end(), '"'), s.end());
            std::vector<sv> kv = split_tabs_perl(s, '=');
            const std::string att = kv.size() > 0 ? std::string(kv[0]) : "", val = kv.size() > 1 ? std::string(kv[1]) : "";
            if (!atts.emplace(att, val).second) die("Error, already defined attribute %s in %.*s", att.c_str(), int(line.size()), line.data());
        }
        std::string gene = atts["ID"];
        if (!perl_true(gene)) die("Error, no gene_id at %.*s", int(line.size()), line.data());
        if (perl_true(atts["Parent"])) gene = atts["Parent"];
        std::string trans = perl_true(atts["Target"]) ? atts["Target"] : atts["Name"];
        if (!perl_true(trans)) die("Error, no trans_id at %.*s", int(line.size()), line.data());
        {   // the first word (split /\s+/, shift)
            size_t k = 0;
            while (k < trans.size() && !std::isspace(static_cast<unsigned char>(trans[k]))) k++;
            trans.resize(k);
        }
        const std::string scaff(x[0]);
        const std::string key = scaff + '\x1f' + gene + '\x1f' + trans;
        auto [it, inserted] = index.try_emplace(key, feats.size());
        if (inserted) feats.push_back(Feat{scaff, gene, trans, {}});
        Feat& f = feats[it->second];
        if (x[3].empty() || x[4].empty()) {
            if (!(x[3].empty() && x[4].empty())) die("fsf fi-gff3-to-bed: a feature with one coordinate missing: %.*s", int(line.size()), line.data());
            f.empty_coords = true;
        } else {
            const int64_t l = int64_t(num(x[3])), r = int64_t(num(x[4]));
            hash_put(f.coords, x[6] == "+" ? End{l, r} : End{r, l});
        }
        const int64_t seg = x[3].empty() ? 1 : std::llabs(int64_t(num(x[4])) - int64_t(num(x[3]))) + 1;
        Info& in = info_of[trans];
        in.sum_len += double(seg);
        if (x[5] != ".") { in.sum_per_id_len += double(seg) * num(x[5]); in.has_per_id = true; }
    }
    std::vector<size_t> order(feats.size());
    for (size_t i = 0; i < order.size(); i++) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return feats[a].scaff < feats[b].scaff; });
    std::string out;
    for (size_t i : order) {
        const Feat& f = feats[i];
        const Info& in = info_of[f.trans];
        if (in.has_per_id && in.sum_per_id_len / in.sum_len < min_per_id) continue;
        if (f.empty_coords) {
            if (!f.coords.empty()) die("fsf fi-gff3-to-bed: %s mixes empty and real coordinates", f.gene.c_str());
            // What Gene_obj makes of the coordinate pair ("", ""): one exon at 0.
            std::string name = "ID=" + f.trans + ";" + f.gene + ";" + f.gene + " " + f.trans;
            for (char& ch : name) if (ch == ' ') ch = '_';
            out += f.scaff + "\t-1\t\t" + name + "\t.\t0\t-1\t\t0\t1\t1\t0\n";
            continue;
        }
        out += bed_line(f.scaff, f.trans, f.gene, f.gene + " " + f.trans, ".", f.coords, f.coords, false);
    }
    return out;
}

// fsf fi-gff3-to-bed alignments.gff3 [min_per_id]   (stdout)
int cmd_fi_gff3_to_bed(int argc, char** argv) {
    if (argc < 2 || !perl_true(argv[1])) usage_die("usage: fsf fi-gff3-to-bed alignments.gff3 [min_per_id]\n\n");
    const double min_per_id = argc > 2 && perl_true(argv[2]) ? num(argv[2]) : 0;
    MappedFile f = MappedFile::open_or_die(argv[1]);
    OutBuf out(1);
    out.put(fi_gff3_to_bed(std::string(f.view()), min_per_id));
    return 0;
}

}  // namespace fsf
