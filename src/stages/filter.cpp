// fsf filter: drop-in for STAR-Fusion v1.15.1 util/STAR-Fusion.filter, including the FusionFilter
// scripts it runs (blast_and_promiscuity_filter.pl -> blast_filter.pl, promiscuity_filter.pl) and
// column_exclusions.pl, all in one process. Writes the same files:
//   <prefix>.filter.intermediates_dir/<base>.pre_blast_filter (+ .filt_info)
//     .pre_blast_filter.post_blast_filter (+ .info)
//     .pre_blast_filter.post_blast_filter.post_promisc_filter (+ .info)
//     .post_blast_and_promiscuity_filter (+ .abridged)
//   <prefix>.fusion_candidates.preliminary.filtered  (symlink to the last)
//
// The Perl's sorts here are deterministic; fsf follows them exactly. Two things depend on Perl
// hash order, and are fixed in fsf:
//   - the order of BLAST reasons inside FilterReason (^^^-joined; compared as a set);
//   - the order of floating-point additions in the EM. fsf adds in byte order of compatibility
//     class. Results are printed with 2 decimals, so only a value exactly at a rounding boundary
//     could differ.
// The genome library's AnnotFilterRule.pm (its junction-read exception) comes from the rule file
// prep-lib makes from it (core/annot_rule.hpp).
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "ankerl/unordered_dense.h"
#include "cli/commands.hpp"
#include "cli/options.hpp"
#include "core/delim.hpp"
#include "core/log.hpp"
#include "core/file_util.hpp"
#include "core/gene_spans.hpp"
#include "core/intern.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/pair_table.hpp"
#include "stages/post_filter.hpp"

namespace fsf {
namespace {

struct Params {
    long min_novel_junction_support = 3;
    double min_alt_pct_junction = 10;
    long aggregate_novel_junction_dist = 5;
    long min_junction_reads = 0;
    long min_sum_frags = 2;
    long min_spanning_frags_only = 5;
    long require_ldas = 1;
    long max_promiscuity = 10;
    long min_pct_dom_prom = 20;
    bool no_single_fusion_per_breakpoint = false;
    bool skip_em = false;
    // FusionInspector's nested FusionFilter (aba6843): J/S from `est_J || JunctionReadCount || 0`,
    // junction reads weighted 4x for every splice type in the BLAST filter, and a fatal error on a
    // fusion with no support in the promiscuity filter.
    bool fi_mode = false;
    AnnotRule annot_rule;   // for fusion_has_junction_reads_exception()
};

constexpr double kNonRefSplicePenalty = 0.5;   // $NON_REF_SPLICE_SCORE_PENALTY_FACTOR

// ---- Perl helpers -----------------------------------------------------------------------------

double perl_num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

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

// join(",", sort(split(/,/, $s)))
std::string sorted_list(const std::string& s) {
    std::vector<std::string> v = split_commas(s);
    std::sort(v.begin(), v.end());
    return join(v, ",");
}

bool perl_true(const std::string& s) { return !s.empty() && s != "0"; }

// join(...) || "."
std::string or_dot(std::string s) { return (s.empty() || s == "0") ? "." : s; }

bool contains_yes(const std::string& s) {   // =~ /YES/i
    for (size_t i = 0; i + 3 <= s.size(); i++)
        if (std::toupper((unsigned char)s[i]) == 'Y' && std::toupper((unsigned char)s[i + 1]) == 'E' &&
            std::toupper((unsigned char)s[i + 2]) == 'S')
            return true;
    return false;
}

// Perl's reverse(sort { cmp } @list) with a stable sort: sort ascending by `less`, then reverse.
template <class T, class Less>
void perl_reverse_sort(std::vector<T>& v, Less less) {
    std::stable_sort(v.begin(), v.end(), less);
    std::reverse(v.begin(), v.end());
}

// ---- the fusion records of STAR-Fusion.filter --------------------------------------------------

struct Fusion {
    Row row;                       // stage-1 layout (input columns with est_J, est_S after the 3rd)
    std::string name, splice_type, geneA, geneB, brkptA, brkptB;
    std::string junction_reads, spanning_frags, ldas;
    std::string J_text, S_text;    // as Perl would print $fusion->{J}, {S}
    double J = 0, S = 0;
    bool has_est = false;
    std::string est_J, est_S;      // sprintf("%.2f") strings once the EM has run
    double score = 0;
    std::string isoform_name;
};

struct Cols {
    int name, jcount, scount, est_j, est_s, splice, lgene, lbrk, rgene, rbrk, jreads, sfrags, ldas;
};

std::string int_text(long long v) { return std::to_string(v); }

class Filter {
public:
    Filter(const Params& p, const PairTable& blast_pairs, const GeneSpans& spans) : p_(p), blast_pairs_(blast_pairs), spans_(spans) {}

    // Returns the post_blast_and_promiscuity_filter table. With write_files == false nothing is
    // written (the in-memory `fsf run`).
    Table run(const Table& in, const std::string& out_prefix, bool write_files) {
        const std::string preds_file = "fusion predictions";
        const std::string base = out_prefix.substr(out_prefix.rfind('/') + 1);
        const std::string dir = out_prefix + ".filter.intermediates_dir";
        if (write_files) mkdir_p(dir);
        const std::string ip = dir + "/" + base;
        const std::string stage1 = ip + ".pre_blast_filter";
        auto out = [&](const std::string& path) { return write_files ? path : std::string(); };
        // @column_headers = (@column_headers[0..2], "est_J", "est_S", @column_headers[3..$#column_headers])
        for (size_t i = 0; i < in.cols.size(); i++) {
            if (i == 3) { cols_.push_back("est_J"); cols_.push_back("est_S"); }
            cols_.push_back(in.cols[i]);
        }
        if (in.cols.size() <= 3) { cols_.push_back("est_J"); cols_.push_back("est_S"); }
        auto need = [&](const char* n) {
            int k = -1;
            for (size_t i = 0; i < cols_.size(); i++) if (cols_[i] == n) k = int(i);
            if (k < 0) die("Error, %s doesn't include key: [%s]", preds_file.c_str(), n);
            return k;
        };
        c_ = {need("#FusionName"), need("JunctionReadCount"), need("SpanningFragCount"), need("est_J"), need("est_S"),
              need("SpliceType"), need("LeftGene"), need("LeftBreakpoint"), need("RightGene"), need("RightBreakpoint"),
              need("JunctionReads"), need("SpanningFrags"), need("LargeAnchorSupport")};
        std::vector<std::string> filter_cols = cols_;
        filter_cols.push_back("Note");

        std::vector<Fusion> fusions;
        for (const Row& r : in.rows) {
            Fusion f;
            f.row.assign(cols_.size(), std::string());
            for (size_t i = 0; i < in.cols.size(); i++) f.row[i < 3 ? i : i + 2] = r[i];
            f.row[size_t(c_.jreads)] = sorted_list(f.row[size_t(c_.jreads)]);   // ensure consistent read ordering
            f.row[size_t(c_.sfrags)] = sorted_list(f.row[size_t(c_.sfrags)]);
            f.name = f.row[size_t(c_.name)];
            f.J_text = f.row[size_t(c_.jcount)];
            f.S_text = f.row[size_t(c_.scount)];
            f.J = perl_num(f.J_text);
            f.S = perl_num(f.S_text);
            f.splice_type = f.row[size_t(c_.splice)];
            f.geneA = f.row[size_t(c_.lgene)];
            f.brkptA = f.row[size_t(c_.lbrk)];
            f.geneB = f.row[size_t(c_.rgene)];
            f.brkptB = f.row[size_t(c_.rbrk)];
            f.junction_reads = f.row[size_t(c_.jreads)];
            f.spanning_frags = f.row[size_t(c_.sfrags)];
            f.ldas = f.row[size_t(c_.ldas)];
            score(f);
            fusions.push_back(std::move(f));
        }

        {
            TableWriter filt(out(stage1 + ".filt_info"), filter_cols);
            TableWriter s1(out(stage1), cols_);
            sort_fusions(fusions);
            fusions = merge_neighboring_nonref_splice(std::move(fusions), filt);
            sort_fusions(fusions);
            fusions = remove_insufficient_support(std::move(fusions), filt);
            if (!p_.no_single_fusion_per_breakpoint) fusions = best_per_breakpoint(std::move(fusions), filt);
            if (!p_.skip_em) em(fusions);
            sort_fusions(fusions);
            if (!p_.skip_em) {
                bool removed = false;
                fusions = remove_minor_nonref_isoforms(std::move(fusions), filt, removed);
                if (removed) em(fusions);
            }
            for (Fusion& f : fusions) {
                Row r = f.row;
                long long jn = 0, sn = 0;
                std::string jr = f.junction_reads, sf = f.spanning_frags;
                if (jr != ".") { auto v = split_commas(jr); std::sort(v.begin(), v.end()); jn = (long long)v.size(); jr = join(v, ","); }
                if (sf != ".") { auto v = split_commas(sf); std::sort(v.begin(), v.end()); sn = (long long)v.size(); sf = join(v, ","); }
                r[size_t(c_.name)] = f.name;
                r[size_t(c_.jcount)] = int_text(jn);
                r[size_t(c_.scount)] = int_text(sn);
                r[size_t(c_.splice)] = f.splice_type;
                r[size_t(c_.lgene)] = f.geneA;
                r[size_t(c_.lbrk)] = f.brkptA;
                r[size_t(c_.rgene)] = f.geneB;
                r[size_t(c_.rbrk)] = f.brkptB;
                r[size_t(c_.jreads)] = jr;
                r[size_t(c_.sfrags)] = sf;
                r[size_t(c_.ldas)] = f.ldas;
                r[size_t(c_.est_j)] = f.has_est ? f.est_J : "NA";
                r[size_t(c_.est_s)] = f.has_est ? f.est_S : "NA";
                s1.row(r);
                stage1_rows_.push_back(r);
                r.push_back("Retained");
                filt.row(r);
            }
        }

        // blast_and_promiscuity_filter.pl
        const std::string post_blast = stage1 + ".post_blast_filter";
        // (The Perl checks each output with -s; they always hold a header line, so the checks never fire.)
        std::vector<Row> blast_pass = blast_filter(stage1_rows_, out(post_blast));
        const std::string post_promisc = post_blast + ".post_promisc_filter";
        std::vector<Row> final_rows = promiscuity_filter(blast_pass, out(post_promisc));
        Table result;
        result.cols = cols_;
        result.rows = final_rows;
        if (!write_files) return result;
        {
            TableWriter w(ip + ".post_blast_and_promiscuity_filter", cols_);   // cp post_promisc_filter
            for (const Row& r : final_rows) w.row(r);
        }
        {
            // column_exclusions.pl ... JunctionReads,SpanningFrags > ...abridged
            std::vector<std::string> keep_cols;
            std::vector<size_t> keep;
            for (size_t i = 0; i < cols_.size(); i++)
                if (cols_[i] != "JunctionReads" && cols_[i] != "SpanningFrags") { keep.push_back(i); keep_cols.push_back(cols_[i]); }
            TableWriter w(ip + ".post_blast_and_promiscuity_filter.abridged", keep_cols);
            for (const Row& r : final_rows) {
                Row a;
                for (size_t i : keep) a.push_back(r[i]);
                w.row(a);
            }
        }
        // ln -sf ...post_blast_and_promiscuity_filter <prefix>.fusion_candidates.preliminary.filtered
        const std::string link = out_prefix + ".fusion_candidates.preliminary.filtered";
        ::unlink(link.c_str());
        if (::symlink((ip + ".post_blast_and_promiscuity_filter").c_str(), link.c_str()) != 0)
            die("cannot create symlink %s: %s", link.c_str(), std::strerror(errno));
        return result;
    }

    // FusionInspector's FusionFilter/blast_and_promiscuity_filter.pl (p_.fi_mode set): blast_filter.pl
    // on `preds_path`, promiscuity_filter.pl on its output, then the copy to
    // <out_prefix>.post_blast_and_promiscuity_filter, keeping the input's columns.
    Table run_fi(const Table& in, const std::string& preds_path, const std::string& out_prefix) {
        cols_ = in.cols;
        auto col = [&](const char* n) { return in.col(n); };
        c_ = Cols{};
        c_.name = in.need("#FusionName", "fusion predictions");
        c_.jcount = col("JunctionReadCount");
        c_.scount = col("SpanningFragCount");
        c_.est_j = col("est_J");
        c_.est_s = col("est_S");
        c_.splice = col("SpliceType");
        const std::string post_blast = preds_path + ".post_blast_filter";
        std::vector<Row> blast_pass = blast_filter(in.rows, post_blast);
        std::vector<Row> final_rows = promiscuity_filter(blast_pass, post_blast + ".post_promisc_filter");
        Table result;
        result.cols = cols_;
        result.rows = std::move(final_rows);
        TableWriter w(out_prefix + ".post_blast_and_promiscuity_filter", cols_);
        for (const Row& r : result.rows) w.row(r);
        return result;
    }

private:
    static void mkdir_p(const std::string& path) {
        for (size_t i = 1; i <= path.size(); i++)
            if (i == path.size() || path[i] == '/') {
                std::string d = path.substr(0, i);
                if (::mkdir(d.c_str(), 0755) != 0 && errno != EEXIST) die("cannot create %s: %s", d.c_str(), std::strerror(errno));
            }
    }

    // score_fusion()
    static void score(Fusion& f) {
        const double j = f.has_est ? std::strtod(f.est_J.c_str(), nullptr) : f.J;
        const double s = f.has_est ? std::strtod(f.est_S.c_str(), nullptr) : f.S;
        double sc = j * 4 + s;
        if (f.splice_type != "ONLY_REF_SPLICE") sc *= kNonRefSplicePenalty;
        f.score = sc;
    }

    // sort_fusions(): reverse sort { score <=> || brkptA cmp || brkptB cmp || b.name cmp a.name ||
    //                                b.LeftGene cmp a.LeftGene || b.RightGene cmp a.RightGene }
    void sort_fusions(std::vector<Fusion>& v) const {
        perl_reverse_sort(v, [&](const Fusion& a, const Fusion& b) {
            if (a.score != b.score) return a.score < b.score;
            if (a.brkptA != b.brkptA) return a.brkptA < b.brkptA;
            if (a.brkptB != b.brkptB) return a.brkptB < b.brkptB;
            if (a.name != b.name) return b.name < a.name;
            const std::string& la = a.row[size_t(c_.lgene)];
            const std::string& lb = b.row[size_t(c_.lgene)];
            if (la != lb) return lb < la;
            return b.row[size_t(c_.rgene)] < a.row[size_t(c_.rgene)];
        });
    }

    // A filtered fusion's row for the .filt_info file: '#' + name, est values, and the note.
    Row noted(const Fusion& f, const std::string& est_j, const std::string& est_s, const std::string& note) const {
        Row r = f.row;
        r[size_t(c_.est_j)] = est_j;
        r[size_t(c_.est_s)] = est_s;
        r[size_t(c_.name)] = "#" + r[size_t(c_.name)];
        r.push_back(note);
        return r;
    }

    static int64_t second_to_last_coord(const std::string& brkpt) {
        std::vector<std::string> parts;
        size_t start = 0;
        for (size_t i = 0; i <= brkpt.size(); i++)
            if (i == brkpt.size() || brkpt[i] == ':') { parts.push_back(brkpt.substr(start, i - start)); start = i + 1; }
        while (!parts.empty() && parts.back().empty()) parts.pop_back();   // split drops trailing empties
        return parts.size() >= 2 ? int64_t(std::strtod(parts[parts.size() - 2].c_str(), nullptr)) : 0;
    }

    bool within_range(const Fusion& a, const Fusion& b) const {
        const double dl = std::fabs(double(second_to_last_coord(a.brkptA) - second_to_last_coord(b.brkptA)));
        const double dr = std::fabs(double(second_to_last_coord(a.brkptB) - second_to_last_coord(b.brkptB)));
        return dl <= double(p_.aggregate_novel_junction_dist) && dr <= double(p_.aggregate_novel_junction_dist);
    }

    // merge_fusions(): the union of reads (spanning fragments that are also junction reads drop out).
    void merge_into(Fusion& keep, const Fusion& sub) const {
        std::vector<std::string> j, s;
        ankerl::unordered_dense::set<std::string> jset, sset;
        for (const std::string* list : {static_cast<const std::string*>(&keep.junction_reads), &sub.junction_reads})
            for (std::string& r : split_commas(*list))
                if (r != "." && jset.insert(r).second) j.push_back(r);
        for (const std::string* list : {static_cast<const std::string*>(&keep.spanning_frags), &sub.spanning_frags})
            for (std::string& r : split_commas(*list))
                if (r != "." && !jset.count(r) && sset.insert(r).second) s.push_back(r);
        if (!contains_yes(keep.ldas)) keep.ldas = sub.ldas;
        std::sort(j.begin(), j.end());   // the Perl joins in hash order; the final output sorts
        std::sort(s.begin(), s.end());
        keep.J = double(j.size());
        keep.S = double(s.size());
        keep.J_text = int_text((long long)j.size());
        keep.S_text = int_text((long long)s.size());
        keep.junction_reads = or_dot(join(j, ","));
        keep.spanning_frags = or_dot(join(s, ","));
        score(keep);
    }

    std::vector<Fusion> merge_neighboring_nonref_splice(std::vector<Fusion> in, TableWriter& filt) const {
        std::vector<Fusion> ret;
        std::vector<std::string> names;
        ankerl::unordered_dense::map<std::string, std::vector<Fusion>> groups;
        for (Fusion& f : in) {
            if (f.splice_type == "INCL_NON_REF_SPLICE") {
                auto [it, inserted] = groups.try_emplace(f.name);
                if (inserted) names.push_back(f.name);
                it->second.push_back(std::move(f));
            } else {
                ret.push_back(std::move(f));
            }
        }
        std::sort(names.begin(), names.end());
        for (const std::string& n : names) {
            std::vector<Fusion> group = std::move(groups[n]);
            sort_fusions(group);
            size_t next = 0;
            while (next < group.size()) {
                Fusion top = std::move(group[next++]);
                std::vector<Fusion> remaining;
                for (size_t i = next; i < group.size(); i++) {
                    if (within_range(top, group[i])) {
                        filt.row(noted(group[i], "NA", "NA", "Merged"));
                        merge_into(top, group[i]);
                    } else {
                        remaining.push_back(std::move(group[i]));
                    }
                }
                ret.push_back(std::move(top));
                group = std::move(remaining);
                next = 0;
            }
        }
        return ret;
    }

    std::vector<Fusion> remove_insufficient_support(std::vector<Fusion> in, TableWriter& filt) const {
        std::vector<Fusion> ret;
        for (Fusion& f : in) {
            std::string est_j = "NA", est_s = "NA";
            double J = f.J, S = f.S;
            std::string J_text = f.J_text, S_text = f.S_text;
            if (f.has_est) {
                est_j = f.est_J; est_s = f.est_S;
                J = std::strtod(est_j.c_str(), nullptr); S = std::strtod(est_s.c_str(), nullptr);
                J_text = est_j; S_text = est_s;
            }
            const double sum = J + S;
            if (sum < double(p_.min_sum_frags)) {
                filt.row(noted(f, est_j, est_s, "FILTERED DUE TO sum_support(" + perl_number(sum) +
                                                    ") < min_support_required:" + int_text(p_.min_sum_frags)));
                continue;
            }
            if (f.splice_type == "INCL_NON_REF_SPLICE" && J < double(p_.min_novel_junction_support)) {
                filt.row(noted(f, est_j, est_s, "FILTERED DUE TO *novel* junction support " + f.J_text + " < " +
                                                    int_text(p_.min_novel_junction_support)));
                continue;
            }
            if (J < double(p_.min_junction_reads) && !annot_rule_junction_exception(p_.annot_rule, f.name)) {
                filt.row(noted(f, est_j, est_s, "FILTERED DUE TO junction read support " + J_text + " < " +
                                                    int_text(p_.min_junction_reads)));
                continue;
            }
            if (J < 0.5 && S < double(p_.min_spanning_frags_only)) {
                filt.row(noted(f, est_j, est_s, "FILTERED DUE TO only spanning reads and num spanning frags " + S_text +
                                                    " < " + int_text(p_.min_spanning_frags_only)));
                continue;
            }
            if (S < 0.5 && p_.require_ldas && !contains_yes(f.ldas)) {
                filt.row(noted(f, est_j, est_s, "FILTERED DUE TO no spanning reads and no long double anchor support at breakpoint"));
                continue;
            }
            ret.push_back(std::move(f));
        }
        return ret;
    }

    std::vector<Fusion> best_per_breakpoint(std::vector<Fusion> in, TableWriter& filt) const {
        std::vector<Fusion> ret;
        ankerl::unordered_dense::set<std::string> seen;
        for (Fusion& f : in) {
            if (!seen.insert(f.brkptA + "^^^" + f.brkptB).second)
                filt.row(noted(f, "NA", "NA", "better scoring fusion selected for this breakpoint"));
            else
                ret.push_back(std::move(f));
        }
        return ret;
    }

    // EM_assign_reads_and_penalize_multimaps() with FusionEM.pm.
    void em(std::vector<Fusion>& fusions) const {
        std::vector<EmEntry> entries;
        entries.reserve(fusions.size());
        for (Fusion& f : fusions) {
            f.isoform_name = f.name + "::" + f.geneA + "::" + f.brkptA + "::" + f.geneB + "::" + f.brkptB;
            entries.push_back({&f.isoform_name, &f.junction_reads, &f.spanning_frags});
        }
        std::vector<std::string> est_j, est_s;
        fusion_em(entries, est_j, est_s);
        for (size_t i = 0; i < fusions.size(); i++) {
            fusions[i].est_J = std::move(est_j[i]);
            fusions[i].est_S = std::move(est_s[i]);
            fusions[i].has_est = true;
            score(fusions[i]);
        }
    }

    std::vector<Fusion> remove_minor_nonref_isoforms(std::vector<Fusion> in, TableWriter& filt, bool& removed) const {
        perl_reverse_sort(in, [](const Fusion& a, const Fusion& b) {
            const double ja = std::strtod(a.est_J.c_str(), nullptr), jb = std::strtod(b.est_J.c_str(), nullptr);
            if (ja != jb) return ja < jb;
            return std::strtod(a.est_S.c_str(), nullptr) < std::strtod(b.est_S.c_str(), nullptr);
        });
        std::vector<Fusion> ret;
        ankerl::unordered_dense::map<std::string, std::string> dominant;   // name -> est_J of the dominant isoform
        for (Fusion& f : in) {
            const double j = std::strtod(f.est_J.c_str(), nullptr);
            auto it = dominant.find(f.name);
            if (it != dominant.end() && std::strtod(it->second.c_str(), nullptr) > 0) {
                const double pct = j / std::strtod(it->second.c_str(), nullptr) * 100;
                if (pct < p_.min_alt_pct_junction) {
                    filt.row(noted(f, f.est_J, f.est_S, "FILTERED DUE TO ONLY " + perl_number(pct) +
                                                            " % of dominant isoform support (" + it->second + ")"));
                    removed = true;
                    continue;
                }
            } else {
                dominant[f.name] = f.est_J;
            }
            ret.push_back(std::move(f));
        }
        return ret;
    }

    // J and S as blast_filter.pl and promiscuity_filter.pl read them: est_J/est_S unless "NA",
    // else the counts; a value without a digit counts as 0.
    void read_js(const Row& r, double& J, double& S) const {
        if (p_.fi_mode) {
            // my $J = $row->{est_J} || $row->{JunctionReadCount} || 0;  then "NA" -> 0
            auto val = [&](int est, int count) {
                static const std::string zero = "0";
                const std::string* v = &zero;
                if (est >= 0 && perl_true(r[size_t(est)])) v = &r[size_t(est)];
                else if (count >= 0 && perl_true(r[size_t(count)])) v = &r[size_t(count)];
                return *v == "NA" ? 0.0 : perl_num(*v);
            };
            J = val(c_.est_j, c_.jcount);
            S = val(c_.est_s, c_.scount);
            return;
        }
        const std::string& ej = r[size_t(c_.est_j)];
        const std::string& es = r[size_t(c_.est_s)];
        const std::string& jt = ej == "NA" ? r[size_t(c_.jcount)] : ej;
        const std::string& st = es == "NA" ? r[size_t(c_.scount)] : es;
        auto has_digit = [](const std::string& s) { return std::any_of(s.begin(), s.end(), [](char c) { return is_digit(c); }); };
        J = has_digit(jt) ? perl_num(jt) : 0;
        S = has_digit(st) ? perl_num(st) : 0;
    }

    // ($geneA, $geneB) = split(/--/, $fusion_name)
    static void split_name(const std::string& name, std::string& a, std::string& b) {
        std::vector<std::string> parts;
        size_t start = 0;
        while (true) {
            size_t k = name.find("--", start);
            parts.push_back(name.substr(start, k == std::string::npos ? std::string::npos : k - start));
            if (k == std::string::npos) break;
            start = k + 2;
        }
        while (!parts.empty() && parts.back().empty()) parts.pop_back();
        a = parts.size() > 0 ? parts[0] : "";
        b = parts.size() > 1 ? parts[1] : "";
    }

    struct Scored { Row row; std::string name, geneA, geneB; double score, J, S, sum_js; };

    std::vector<Scored> scored_rows(const std::vector<Row>& rows, bool amplify_by_splice) const {
        std::vector<Scored> v;
        for (const Row& r : rows) {
            Scored s;
            s.row = r;
            s.name = r[size_t(c_.name)];
            split_name(s.name, s.geneA, s.geneB);
            read_js(r, s.J, s.S);
            const double amp = amplify_by_splice ? (c_.splice >= 0 && r[size_t(c_.splice)] == "ONLY_REF_SPLICE" ? 4 : 1) : 4;
            s.score = 0 + amp * s.J + s.S;
            s.sum_js = 0 + s.J + s.S;
            v.push_back(std::move(s));
        }
        // reverse sort { score <=> || b.name cmp a.name }
        perl_reverse_sort(v, [](const Scored& a, const Scored& b) {
            if (a.score != b.score) return a.score < b.score;
            return b.name < a.name;
        });
        return v;
    }

    std::string seq_similar(const std::string& a, const std::string& b) const {
        sv v;
        if (blast_pairs_.find(a, b, v) || blast_pairs_.find(b, a, v)) return std::string(v);
        return "";
    }

    // blast_filter.pl
    std::vector<Row> blast_filter(const std::vector<Row>& rows, const std::string& out_path) const {
        std::vector<Scored> v = scored_rows(rows, !p_.fi_mode);
        std::vector<std::string> info_cols = cols_;
        info_cols.push_back("FilterReason");
        TableWriter pass(out_path, cols_), info(out_path.empty() ? "" : out_path + ".info", info_cols);
        // Partners in first-seen order (the Perl iterates hash keys; only FilterReason's order depends on it).
        ankerl::unordered_dense::map<std::string, std::vector<std::string>> a_to_b, b_to_a;
        ankerl::unordered_dense::set<std::string> a_to_b_seen, b_to_a_seen, approved;
        std::vector<Row> out;
        for (Scored& f : v) {
            const std::string pair = f.geneA + '\x1f' + f.geneB;
            std::vector<std::string> reasons;
            if (!approved.count(pair)) {
                std::string hit = seq_similar(f.geneA, f.geneB);
                if (!hit.empty()) {
                    reasons = {hit, "SEQ_SIMILAR_PAIR"};
                } else {
                    if (auto it = a_to_b.find(f.geneA); it != a_to_b.end())
                        for (const std::string& alt_b : it->second) {
                            std::string h = seq_similar(f.geneB, alt_b);
                            const bool overlapping = spans_.overlapping(f.geneB, alt_b);
                            if (!h.empty() && !overlapping) { reasons.push_back(h); reasons.push_back("ALREADY_EXAMINED:" + f.geneA + "--" + alt_b); }
                        }
                    if (auto it = b_to_a.find(f.geneB); it != b_to_a.end())
                        for (const std::string& alt_a : it->second) {
                            std::string h = seq_similar(alt_a, f.geneA);
                            const bool overlapping = spans_.overlapping(alt_a, f.geneA);
                            if (!h.empty() && !overlapping) { reasons.push_back(h); reasons.push_back("ALREADY_EXAMINED:" + alt_a + "--" + f.geneB); }
                        }
                }
            }
            if (!reasons.empty()) {
                Row r = f.row;
                r.push_back(join(reasons, "^^^"));
                info.row(r);
            } else {
                pass.row(f.row);
                out.push_back(f.row);
                approved.insert(pair);
            }
            if (a_to_b_seen.insert(pair).second) a_to_b[f.geneA].push_back(f.geneB);
            if (b_to_a_seen.insert(f.geneB + '\x1f' + f.geneA).second) b_to_a[f.geneB].push_back(f.geneA);
        }
        return out;
    }

    // promiscuity_filter.pl
    std::vector<Row> promiscuity_filter(const std::vector<Row>& rows, const std::string& out_path) const {
        std::vector<Scored> v = scored_rows(rows, false);
        std::vector<std::string> info_cols = cols_;
        info_cols.push_back("FilterReason");
        TableWriter pass(out_path, cols_), info(out_path.empty() ? "" : out_path + ".info", info_cols);
        const long maxp = p_.max_promiscuity;
        auto partners = [](const std::vector<Scored>& fs) {
            ankerl::unordered_dense::map<std::string, std::vector<std::string>> m;
            ankerl::unordered_dense::set<std::string> seen;
            for (const Scored& f : fs) {
                if (seen.insert(f.geneA + '\x1f' + f.geneB).second) m[f.geneA].push_back(f.geneB);
                if (seen.insert(f.geneB + '\x1f' + f.geneA).second) m[f.geneB].push_back(f.geneA);
            }
            return m;
        };
        auto is_prom = [&](size_t a, size_t b) { return long(a) > maxp || long(b) > maxp; };

        // filter_promiscuous_low_pct_prom_dom()
        ankerl::unordered_dense::map<std::string, double> max_support;
        for (const Scored& f : v) {
            // FusionInspector's copy: my $sum_support = $fusion->{sum_JS} or confess ...
            if (p_.fi_mode && f.sum_js == 0) die("Error, no sum_JS for fusion %s", f.name.c_str());
            for (const std::string* g : {&f.geneA, &f.geneB}) {
                auto it = max_support.find(*g);
                if (it == max_support.end() || it->second < f.sum_js) max_support[*g] = f.sum_js;
            }
        }
        auto part = partners(v);
        std::vector<Scored> stage;
        for (Scored& f : v) {
            const size_t na = part[f.geneA].size(), nb = part[f.geneB].size();
            if (is_prom(na, nb)) {
                const double max_partner = std::max(max_support[f.geneA], max_support[f.geneB]);
                if (max_partner == 0) die("Illegal division by zero (promiscuity filter, %s)", f.name.c_str());
                char pct[64];
                std::snprintf(pct, sizeof pct, "%.1f", f.sum_js / max_partner * 100);
                if (std::strtod(pct, nullptr) < double(p_.min_pct_dom_prom)) {
                    Row r = f.row;
                    r.push_back("FILTERED DUE TO reached max promiscuity (" + int_text(maxp) + "), num_partners(" + f.geneA + ")=" +
                                int_text((long long)na) + " and num_partners(" + f.geneB + ")=" + int_text((long long)nb) +
                                " AND having only " + pct + " support (" + perl_number(f.sum_js) + ") of max partner support (" +
                                perl_number(max_partner) + ")\n");
                    info.row(r);
                    continue;
                }
            }
            stage.push_back(std::move(f));
        }

        // filter_remaining_promiscuous_fusions()
        auto part2 = partners(stage);
        std::vector<Row> out;
        for (Scored& f : stage) {
            size_t na = part2[f.geneA].size(), nb = part2[f.geneB].size();
            if (is_prom(na, nb)) {
                if (long(na) > maxp) na = loci_count(part2[f.geneA]);
                if (long(nb) > maxp) nb = loci_count(part2[f.geneB]);
            }
            if (is_prom(na, nb)) {
                Row r = f.row;
                r.push_back("FILTERED DUE TO reached max promiscuity (" + int_text(maxp) + "), num_partners(" + f.geneA + ")=" +
                            int_text((long long)na) + " and num_partners(" + f.geneB + ")=" + int_text((long long)nb) + "\n");
                info.row(r);
            } else {
                pass.row(f.row);
                out.push_back(f.row);
            }
        }
        return out;
    }

    // reassess_loci_count(): distinct chr:int(midpoint / 1e5) over the genes.
    size_t loci_count(const std::vector<std::string>& genes) const {
        ankerl::unordered_dense::set<std::string> loci;
        for (const std::string& g : genes) {
            const GeneSpan* s = spans_.find(g);
            if (!s) die("Error, no gene span info stored for gene %s", g.c_str());
            const double mid = (double(s->lend) + double(s->rend)) / 2;
            const double interval = std::trunc(mid / 1e5);
            loci.insert(std::string(s->chr) + ":" + perl_number(interval));
        }
        return loci.size();
    }

    const Params& p_;
    const PairTable& blast_pairs_;
    const GeneSpans& spans_;
    std::vector<std::string> cols_;
    Cols c_{};
    std::vector<Row> stage1_rows_;
};

}  // namespace

// FusionEM.pm, as filter.cpp's EM and FusionInspector's fusion_EM_runner.pl use it.
void fusion_em(const std::vector<EmEntry>& entries, std::vector<std::string>& est_j_out, std::vector<std::string>& est_s_out) {
    Interner reads, isoforms;
    struct Tx { ankerl::unordered_dense::set<uint32_t> j, s; std::vector<uint32_t> all; };
    std::vector<Tx> tx;              // by isoform id; a later entry with the same name replaces it
    std::vector<uint32_t> iso_of(entries.size());
    std::vector<std::vector<uint32_t>> compat;   // read -> isoforms, in first-added order
    auto add_compat = [&](uint32_t read, uint32_t iso) {
        if (read >= compat.size()) compat.resize(read + 1);
        std::vector<uint32_t>& v = compat[read];
        if (std::find(v.begin(), v.end(), iso) == v.end()) v.push_back(iso);
    };
    for (size_t i = 0; i < entries.size(); i++) {
        const EmEntry& e = entries[i];
        const uint32_t iso = isoforms.intern(*e.name);
        iso_of[i] = iso;
        if (iso == tx.size()) tx.emplace_back();
        Tx t;
        if (*e.junction_reads != ".")
            for (std::string& r : split_commas(*e.junction_reads)) {
                if (r.size() >= 2 && r[r.size() - 2] == '/' && (r.back() == '1' || r.back() == '2')) r.resize(r.size() - 2);   // s|/[12]$||
                uint32_t id = reads.intern(r);
                if (t.j.insert(id).second) t.all.push_back(id);
            }
        if (*e.spanning_frags != ".")
            for (std::string& r : split_commas(*e.spanning_frags)) {
                uint32_t id = reads.intern(r);
                if (!t.j.count(id) && t.s.insert(id).second) t.all.push_back(id);
                else if (t.j.count(id)) t.s.insert(id);
            }
        tx[iso] = std::move(t);
        // The Perl collects compatibility over every added transcript, including replaced ones.
        for (uint32_t r : tx[iso].all) add_compat(r, iso);
    }
    // Compatibility classes: the sorted names of the transcripts a read is compatible with.
    const std::vector<uint32_t> iso_rank = isoforms.byte_order_ranks();
    struct Class { std::vector<uint32_t> tx; std::vector<uint32_t> reads; std::string key; };
    ankerl::unordered_dense::map<std::string, uint32_t> class_index;
    std::vector<Class> classes;
    for (uint32_t r = 0; r < compat.size(); r++) {
        if (compat[r].empty()) continue;
        std::vector<uint32_t> t = compat[r];
        std::sort(t.begin(), t.end(), [&](uint32_t a, uint32_t b) { return iso_rank[a] < iso_rank[b]; });
        std::string key;
        for (size_t k = 0; k < t.size(); k++) { if (k) key += "--SEP--"; key += isoforms.name(t[k]); }
        auto [it, inserted] = class_index.emplace(key, uint32_t(classes.size()));
        if (inserted) classes.push_back(Class{t, {}, key});
        classes[it->second].reads.push_back(r);
    }
    compat.clear();
    std::sort(classes.begin(), classes.end(), [](const Class& a, const Class& b) { return a.key < b.key; });

    const size_t n_iso = isoforms.size();
    double total = 0;
    std::vector<double> counts(n_iso, 0), expr(n_iso, 0);
    for (const Class& c : classes) {
        const double cnt = double(c.reads.size());
        total += cnt;
        for (uint32_t t : c.tx) counts[t] += cnt / double(c.tx.size());
    }
    auto set_expr = [&] { for (size_t t = 0; t < n_iso; t++) expr[t] = counts[t] / total; };
    auto loglik = [&] {
        double ll = 0;
        for (const Class& c : classes) {
            double sum = 0;
            for (uint32_t t : c.tx) sum += expr[t];
            ll += double(c.reads.size()) * std::log(sum);
        }
        return ll;
    };
    if (!classes.empty()) set_expr();
    double ll = loglik();
    note("EM: starting log likelihood: %f", ll);
    for (int round = 0; round <= 1000;) {
        round++;
        const double prev = ll;
        std::fill(counts.begin(), counts.end(), 0.0);
        for (const Class& c : classes) {
            const double cnt = double(c.reads.size());
            double sum = 0;
            for (uint32_t t : c.tx) sum += expr[t];
            for (uint32_t t : c.tx) counts[t] += cnt * (expr[t] / sum);
        }
        if (!classes.empty()) set_expr();
        ll = loglik();
        if (ll - prev < 1e-4) {
            note("EM: stopping at round %d (insufficient improvement in likelihood)", round);
            break;
        }
    }
    std::vector<double> est_j(n_iso, 0), est_s(n_iso, 0);
    for (const Class& c : classes) {
        double sum = 0;
        for (uint32_t t : c.tx) sum += expr[t];
        for (uint32_t r : c.reads)
            for (uint32_t t : c.tx) {
                const double rel = expr[t] / sum;
                if (tx[t].j.count(r)) est_j[t] += rel;
                else if (tx[t].s.count(r)) est_s[t] += rel;
                else die("Error, not finding readname %.*s stored as J or S for fusion %.*s", int(reads.name(r).size()),
                         reads.name(r).data(), int(isoforms.name(t).size()), isoforms.name(t).data());
            }
    }
    char buf[64];
    est_j_out.assign(entries.size(), std::string());
    est_s_out.assign(entries.size(), std::string());
    for (size_t i = 0; i < entries.size(); i++) {
        std::snprintf(buf, sizeof buf, "%.2f", est_j[iso_of[i]]);
        est_j_out[i] = buf;
        std::snprintf(buf, sizeof buf, "%.2f", est_s[iso_of[i]]);
        est_s_out[i] = buf;
    }
}

namespace {

std::string full_path(const std::string& p) {
    if (!p.empty() && p[0] == '/') return p;
    char buf[PATH_MAX];
    if (!::getcwd(buf, sizeof buf)) die("cannot get the working directory: %s", std::strerror(errno));
    return std::string(buf) + "/" + p;
}

}  // namespace

int cmd_filter(int argc, char** argv) {
    Params p;
    std::string preds, junctions, out_prefix, tmpdir = "/tmp", lib;
    bool help = false, debug = false;
    Options opt;
    opt.flag("h", &help);
    opt.str("fusion-preds", &preds);
    opt.str("chimeric-junction|J", &junctions);
    opt.str("out-prefix", &out_prefix);
    opt.str("tmpdir", &tmpdir);
    opt.integer("min-novel-junction-support", &p.min_novel_junction_support);
    opt.number("min-alt-pct-junction", &p.min_alt_pct_junction);
    opt.integer("aggregate-novel-junction-dist", &p.aggregate_novel_junction_dist);
    opt.integer("min-junction-reads", &p.min_junction_reads);
    opt.integer("min-sum-frags", &p.min_sum_frags);
    opt.integer("min-spanning-frags-only", &p.min_spanning_frags_only);
    opt.integer("require-ldas", &p.require_ldas);
    opt.integer("max-promiscuity", &p.max_promiscuity);
    opt.integer("min-pct-dom-promiscuity", &p.min_pct_dom_prom);
    opt.str("genome-lib-dir", &lib);
    opt.flag("no-single-fusion-per-breakpoint", &p.no_single_fusion_per_breakpoint);
    opt.flag("skip-em", &p.skip_em);
    opt.flag("d", &debug);
    if (!opt.parse(argc, argv)) return 255;
    if (!opt.leftover().empty()) {
        std::string all;
        for (const std::string& a : opt.leftover()) { if (!all.empty()) all += ' '; all += a; }
        die("Error, dont recognize arguments: %s", all.c_str());
    }
    if (help || preds.empty() || lib.empty() || out_prefix.empty() || junctions.empty()) {
        std::fputs("usage: fsf filter --fusion-preds <file> -J <Chimeric.out.junction> --out-prefix <prefix> "
                   "--genome-lib-dir <dir> [STAR-Fusion.filter options]\n", stderr);
        return 255;
    }
    p.annot_rule = load_annot_rule(lib);
    GeneSpans spans;
    spans.load(lib + "/ref_annot.gtf.gene_spans");
    PairTable blast_pairs;
    blast_pairs.open(prep_dir(lib) + "/blast_pairs.fsf", PairTableKind::BlastPairs, lib);
    Filter f(p, blast_pairs, spans);
    f.run(read_table(full_path(preds)), full_path(out_prefix), true);
    return 0;
}

Table fi_blast_promisc_filter(const Table& preds, const std::string& preds_path, const std::string& out_prefix,
                             const std::string& genome_lib_dir, long max_promiscuity, long min_pct_dom_promiscuity) {
    Params p;
    p.fi_mode = true;
    p.max_promiscuity = max_promiscuity;
    p.min_pct_dom_prom = min_pct_dom_promiscuity;
    GeneSpans spans;
    spans.load(genome_lib_dir + "/ref_annot.gtf.gene_spans");
    PairTable blast_pairs;
    blast_pairs.open(prep_dir(genome_lib_dir) + "/blast_pairs.fsf", PairTableKind::BlastPairs, genome_lib_dir);
    Filter f(p, blast_pairs, spans);
    return f.run_fi(preds, preds_path, out_prefix);
}

Table run_filter_table(const Table& preliminary, const FilterParams& fp, const std::string& genome_lib_dir,
                       const std::string& out_prefix, bool write_files) {
    Params p;
    p.min_novel_junction_support = fp.min_novel_junction_support;
    p.min_alt_pct_junction = fp.min_alt_pct_junction;
    p.aggregate_novel_junction_dist = fp.aggregate_novel_junction_dist;
    p.min_junction_reads = fp.min_junction_reads;
    p.min_sum_frags = fp.min_sum_frags;
    p.min_spanning_frags_only = fp.min_spanning_frags_only;
    p.require_ldas = fp.require_ldas;
    p.max_promiscuity = fp.max_promiscuity;
    p.min_pct_dom_prom = fp.min_pct_dom_prom;
    p.no_single_fusion_per_breakpoint = fp.no_single_fusion_per_breakpoint;
    p.skip_em = fp.skip_em;
    p.annot_rule = fp.annot_rule;
    GeneSpans spans;
    spans.load(genome_lib_dir + "/ref_annot.gtf.gene_spans");
    PairTable blast_pairs;
    blast_pairs.open(prep_dir(genome_lib_dir) + "/blast_pairs.fsf", PairTableKind::BlastPairs, genome_lib_dir);
    Filter f(p, blast_pairs, spans);
    return f.run(preliminary, out_prefix, write_files);
}

}  // namespace fsf
