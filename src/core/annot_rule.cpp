#include "core/annot_rule.hpp"

#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <sys/stat.h>
#include <unistd.h>

#include "core/common.hpp"
#include "core/mapped_file.hpp"
#include "core/pair_table.hpp"
#include "core/log.hpp"
#include "core/sha256.hpp"

namespace fsf {
namespace {

bool word_char(char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; }

bool starts_with(sv s, sv p) { return s.substr(0, p.size()) == p; }

// $gene =~ /^IG[HKVL]/
bool is_ig_gene(const std::string& g) {
    return g.size() >= 3 && g[0] == 'I' && g[1] == 'G' && std::strchr("HKVL", g[2]) != nullptr;
}

// $s =~ /chrM:/i
bool has_chrM(const std::string& s) {
    for (size_t i = 0; i + 5 <= s.size(); i++)
        if (std::tolower(static_cast<unsigned char>(s[i])) == 'c' && std::tolower(static_cast<unsigned char>(s[i + 1])) == 'h' &&
            std::tolower(static_cast<unsigned char>(s[i + 2])) == 'r' && std::tolower(static_cast<unsigned char>(s[i + 3])) == 'm' &&
            s[i + 4] == ':')
            return true;
    return false;
}

std::vector<std::string> split_words(sv s) {
    std::vector<std::string> out;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) i++;
        size_t j = i;
        while (j < s.size() && !std::isspace(static_cast<unsigned char>(s[j]))) j++;
        if (j > i) out.emplace_back(s.substr(i, j - i));
        i = j;
    }
    return out;
}

std::string join(const std::vector<std::string>& v, const char* sep) {
    std::string out;
    for (size_t i = 0; i < v.size(); i++) { if (i) out += sep; out += v[i]; }
    return out;
}

// ---- recognizing AnnotFilterRule.pm -------------------------------------------------------------
// The shapes CTAT libraries ship, after normalized_perl(). '\x01' marks text read into the rule.
constexpr sv kPrefix = "package AnnotFilterRule;use strict;use warnings;";
constexpr sv kSuffix = "1;";
// examine_fusion_prediction(): FusionFilter's boilerplate (keeps everything) ...
constexpr sv kExamineNone = "sub examine_fusion_prediction{my($fusion_result_row)=@_;return(0);}";
// ... or CTAT_HumanFusionLib's human rule, with its two tag lists.
constexpr sv kExamineHuman =
    "my@FREE_PASS=qw(\x01);my@FILTER_FLAGS=qw(\x01);"
    "sub examine_fusion_prediction{my($fusion_result_row)=@_;my@filter_reasons;"
    "my$fusion_annot=$fusion_result_row->{'annots'};"
    "if($fusion_annot){foreach my$free_pass_annot(@FREE_PASS){if($fusion_annot=~/$free_pass_annot/){return(0);}}"
    "my@removal_flags_found;foreach my$removal_flag(@FILTER_FLAGS){if($fusion_annot=~/$removal_flag/)"
    "{push(@removal_flags_found,$removal_flag);}}"
    "if(@removal_flags_found){push(@filter_reasons,\"possible red herring as found in: \".join(\",\",@removal_flags_found));}}"
    "if($fusion_result_row->{'LeftBreakpoint'}=~/chrM:/i||$fusion_result_row->{'RightBreakpoint'}=~/chrM:/i)"
    "{push(@filter_reasons,\"involves a mitochondrial gene\");}"
    "my$fusion_name=$fusion_result_row->{'#FusionName'};"
    "if($fusion_name=~/HLA/){push(@filter_reasons,\"involves HLA gene\");}"
    "my($geneA,$geneB)=split(/--/,$fusion_name);"
    "if($geneA=~/^IG[HKVL]/&&$geneB=~/^IG[HKVL]/){push(@filter_reasons,\"immunoglobulin gene rearrangement\");}"
    "if(@filter_reasons){return(join(\"; \",@filter_reasons));}else{return(0);}}";
// fusion_has_junction_reads_exception(): none, or $fusion =~ /.../ || ... conditions.
constexpr sv kExceptionNone = "sub fusion_has_junction_reads_exception{my($fusion)=@_;return(0);}";
constexpr sv kExceptionSome = "sub fusion_has_junction_reads_exception{my($fusion)=@_;if(\x01){return(1);}return(0);}";

// The whole of `text` against a template; fills the marked parts. A part runs to the first
// occurrence of the template text after it (the last one to the template's end).
bool match_template(sv text, sv tmpl, std::vector<std::string>& caps) {
    caps.clear();
    size_t m = tmpl.find('\x01');
    const sv first = tmpl.substr(0, m);
    if (m == sv::npos) return text == first;
    if (!starts_with(text, first)) return false;
    size_t pos = first.size();
    while (m != sv::npos) {
        const size_t m2 = tmpl.find('\x01', m + 1);
        const sv next = tmpl.substr(m + 1, m2 == sv::npos ? sv::npos : m2 - m - 1);
        size_t at;
        if (m2 == sv::npos) {
            if (text.size() < pos + next.size() || text.substr(text.size() - next.size()) != next) return false;
            at = text.size() - next.size();
        } else {
            at = text.find(next, pos);
            if (at == sv::npos) return false;
        }
        caps.emplace_back(text.substr(pos, at - pos));
        pos = at + next.size();
        m = m2;
    }
    return pos == text.size();
}

// A qw() tag list. Tags are used as regexes (=~ /$tag/), so only plain words are accepted, for
// which a regex match is a substring match.
bool read_tags(const std::string& list, std::vector<std::string>& out, std::string& why) {
    out = split_words(list);
    for (const std::string& t : out)
        for (char c : t)
            if (!word_char(c)) { why = "tag '" + t + "' isn't a plain word"; return false; }
    return true;
}

// $fusion =~ /RE/ || ... with each RE of the form ^?(literal|.*)*$? -> whole-name patterns.
bool read_exceptions(const std::string& conds, std::vector<std::string>& out, std::string& why) {
    out.clear();
    sv rest = conds;
    while (true) {
        const size_t bar = rest.find("||");
        const sv cond = rest.substr(0, bar);
        constexpr sv kHead = "$fusion=~/";
        if (!starts_with(cond, kHead) || cond.size() < kHead.size() + 1 || cond.back() != '/') {
            why = "junction-read exception condition '" + std::string(cond) + "' isn't $fusion =~ /.../";
            return false;
        }
        const sv re = cond.substr(kHead.size(), cond.size() - kHead.size() - 1);
        size_t i = 0, end = re.size();
        const bool at_start = !re.empty() && re[0] == '^';
        if (at_start) i = 1;
        const bool at_end = end > i && re[end - 1] == '$';
        if (at_end) end--;
        std::string g = at_start ? "" : "*";
        while (i < end) {
            if (re.substr(i, 2) == ".*") { g += '*'; i += 2; continue; }
            const char c = re[i];
            if (!word_char(c) && c != '-') {
                why = "junction-read exception /" + std::string(re) + "/ uses regex syntax fsf doesn't translate";
                return false;
            }
            g += c;
            i++;
        }
        if (!at_end) g += '*';
        out.push_back(g);
        if (bar == sv::npos) break;
        rest = rest.substr(bar + 2);
    }
    return true;
}

std::string read_file(const std::string& path) {
    MappedFile f = MappedFile::open_or_die(path.c_str());
    return std::string(f.view());
}

bool file_exists(const std::string& path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0;
}

void write_file_atomic(const std::string& path, const std::string& text) {
    const std::string tmp = path + ".tmp";
    FILE* f = std::fopen(tmp.c_str(), "w");
    if (!f) die("cannot write %s: %s", tmp.c_str(), std::strerror(errno));
    const bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size();
    if (std::fclose(f) != 0 || !ok) die("cannot write %s: %s", tmp.c_str(), std::strerror(errno));
    if (std::rename(tmp.c_str(), path.c_str()) != 0) die("cannot rename %s: %s", tmp.c_str(), std::strerror(errno));
}

std::string rule_source(const std::string& lib) {
    const std::string path = lib + "/AnnotFilterRule.pm";
    struct stat st;
    if (stat(path.c_str(), &st) != 0 || st.st_size == 0)
        die("Error, cannot locate required %s  ... be sure to use a more modern version of the companion CTAT_GENOME_LIB ",
            path.c_str());
    return path;
}

std::string describe(const AnnotRule& r) {
    if (r.free_pass_tags.empty() && r.red_herring_tags.empty() && !r.reject_mitochondrial && r.reject_name_contains.empty() &&
        !r.reject_ig_pairs && r.junction_read_exceptions.empty())
        return "rejects nothing, exempts nothing";
    char buf[256];
    std::snprintf(buf, sizeof buf, "%zu free-pass tags, %zu red-herring tags, chrM %s, name checks [%s], IG pairs %s, %zu junction-read exceptions",
                  r.free_pass_tags.size(), r.red_herring_tags.size(), r.reject_mitochondrial ? "rejected" : "kept",
                  join(r.reject_name_contains, " ").c_str(), r.reject_ig_pairs ? "rejected" : "kept",
                  r.junction_read_exceptions.size());
    return buf;
}

}  // namespace

// ---- the rule ------------------------------------------------------------------------------------

std::string annot_rule_reject_reason(const AnnotRule& rule, const std::string& name, const std::string& annots,
                                     const std::string& left_brk, const std::string& right_brk) {
    std::vector<std::string> reasons;
    if (!annots.empty() && annots != "0") {   // Perl truth of $fusion_annot
        for (const std::string& t : rule.free_pass_tags)
            if (annots.find(t) != std::string::npos) return "";   // a free pass skips every other check
        std::vector<std::string> found;
        for (const std::string& t : rule.red_herring_tags)
            if (annots.find(t) != std::string::npos) found.push_back(t);
        if (!found.empty()) reasons.push_back("possible red herring as found in: " + join(found, ","));
    }
    if (rule.reject_mitochondrial && (has_chrM(left_brk) || has_chrM(right_brk))) reasons.push_back("involves a mitochondrial gene");
    for (const std::string& t : rule.reject_name_contains)
        if (name.find(t) != std::string::npos) reasons.push_back("involves " + t + " gene");
    if (rule.reject_ig_pairs) {
        // my ($geneA, $geneB) = split(/--/, $fusion_name): trailing empty fields are dropped, and
        // an undefined gene matches nothing.
        std::vector<std::string> genes;
        for (size_t start = 0;;) {
            const size_t p = name.find("--", start);
            genes.push_back(name.substr(start, p == std::string::npos ? std::string::npos : p - start));
            if (p == std::string::npos) break;
            start = p + 2;
        }
        while (!genes.empty() && genes.back().empty()) genes.pop_back();
        if (genes.size() >= 2 && is_ig_gene(genes[0]) && is_ig_gene(genes[1])) reasons.push_back("immunoglobulin gene rearrangement");
    }
    return join(reasons, "; ");
}

bool annot_rule_junction_exception(const AnnotRule& rule, const std::string& name) {
    for (const std::string& p : rule.junction_read_exceptions)
        if (glob_match(p, name)) return true;
    return false;
}

bool glob_match(sv p, sv s) {
    size_t pi = 0, si = 0, star = sv::npos, mark = 0;
    while (si < s.size()) {
        if (pi < p.size() && p[pi] == '*') { star = pi++; mark = si; }
        else if (pi < p.size() && p[pi] == s[si]) { pi++; si++; }
        else if (star != sv::npos) { pi = star + 1; si = ++mark; }
        else return false;
    }
    while (pi < p.size() && p[pi] == '*') pi++;
    return pi == p.size();
}

// ---- AnnotFilterRule.pm ------------------------------------------------------------------------------

std::string normalized_perl(sv text) {
    std::string out;
    char quote = 0;
    bool comment = false, space = false;
    for (char c : text) {
        if (comment) { if (c == '\n') comment = false; continue; }
        if (quote) { out.push_back(c); if (c == quote) quote = 0; continue; }
        if (c == '#') { comment = space = true; continue; }
        if (c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v') { space = true; continue; }
        if (space && !out.empty() && word_char(out.back()) && word_char(c)) out.push_back(' ');
        space = false;
        if (c == '\'' || c == '"') quote = c;
        out.push_back(c);
    }
    return out;
}

bool annot_rule_from_perl(sv text, AnnotRule& rule, std::string& why) {
    const std::string norm = normalized_perl(text);
    rule = AnnotRule();
    std::vector<std::string> caps;
    for (sv examine : {kExamineNone, kExamineHuman})
        for (sv exception : {kExceptionNone, kExceptionSome}) {
            const std::string tmpl = std::string(kPrefix) + std::string(examine) + std::string(exception) + std::string(kSuffix);
            if (!match_template(norm, tmpl, caps)) continue;
            size_t k = 0;
            if (examine == kExamineHuman) {
                if (!read_tags(caps[k++], rule.free_pass_tags, why) || !read_tags(caps[k++], rule.red_herring_tags, why))
                    return false;
                rule.reject_mitochondrial = true;
                rule.reject_name_contains = {"HLA"};
                rule.reject_ig_pairs = true;
            }
            if (exception == kExceptionSome && !read_exceptions(caps[k++], rule.junction_read_exceptions, why)) return false;
            return true;
        }
    why = "its code isn't FusionFilter's boilerplate or CTAT_HumanFusionLib's human rule";
    return false;
}

// ---- annot_filter_rule.conf ------------------------------------------------------------------

std::string annot_rule_config_text(const AnnotRule& r, const std::string& source_path, const std::string& source_sha256) {
    auto yes = [](bool b) { return b ? "yes" : "no"; };
    std::string s;
    s += "# fsf annotation filter rule: what the genome library's AnnotFilterRule.pm does, as fsf run,\n";
    s += "# filter, annot-filter and rt-filter apply it. Made by fsf prep-lib from\n";
    s += "# " + source_path + "\n";
    s += "# You can edit this file. prep-lib then keeps it (--force replaces it), and fsf notes the edit.\n";
    s += "# Tags match anywhere in the annots column. Patterns match the whole fusion name; * = any text.\n";
    s += "format = 1\n";
    s += "source_sha256 = " + source_sha256 + "\n";
    s += "\n# A fusion with any of these tags passes, whatever else is true of it:\n";
    s += "free_pass_tags = " + join(r.free_pass_tags, " ") + "\n";
    s += "# A fusion with any of these tags fails (\"possible red herring as found in: ...\"):\n";
    s += "red_herring_tags = " + join(r.red_herring_tags, " ") + "\n";
    s += "# Fail fusions with a breakpoint on chrM (\"involves a mitochondrial gene\"):\n";
    s += std::string("reject_mitochondrial = ") + yes(r.reject_mitochondrial) + "\n";
    s += "# Fail fusions whose name contains any of these (\"involves <text> gene\"):\n";
    s += "reject_name_contains = " + join(r.reject_name_contains, " ") + "\n";
    s += "# Fail fusions of two genes whose names start IGH, IGK, IGV or IGL (\"immunoglobulin gene rearrangement\"):\n";
    s += std::string("reject_ig_pairs = ") + yes(r.reject_ig_pairs) + "\n";
    s += "# Fusions that pass the junction-read requirement without junction reads:\n";
    s += "junction_read_exceptions = " + join(r.junction_read_exceptions, " ") + "\n";
    s += "\n# Checksum of the text above, so fsf can tell a hand-edited file. Leave it; edits are fine.\n";
    s += "content_sha256 = " + sha256_hex(s) + "\n";
    return s;
}

AnnotRuleConfig parse_annot_rule_config(sv text, const std::string& path) {
    AnnotRuleConfig c;
    bool have_format = false, content_ok = false;
    std::vector<std::string> seen;
    size_t pos = 0;
    int lineno = 0;
    while (pos < text.size()) {
        const size_t nl = text.find('\n', pos);
        const size_t line_start = pos;
        sv line = text.substr(pos, nl == sv::npos ? sv::npos : nl - pos);
        pos = nl == sv::npos ? text.size() : nl + 1;
        lineno++;
        while (!line.empty() && std::isspace(static_cast<unsigned char>(line.front()))) line.remove_prefix(1);
        while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back()))) line.remove_suffix(1);
        if (line.empty() || line[0] == '#') continue;
        content_ok = false;   // only the last line may be the checksum
        const size_t eq = line.find('=');
        if (eq == sv::npos) die("%s line %d: expected key = value", path.c_str(), lineno);
        sv key = line.substr(0, eq), value = line.substr(eq + 1);
        while (!key.empty() && std::isspace(static_cast<unsigned char>(key.back()))) key.remove_suffix(1);
        const std::vector<std::string> words = split_words(value);
        const std::string k(key);
        for (const std::string& s : seen)
            if (s == k) die("%s line %d: %s given twice", path.c_str(), lineno, k.c_str());
        seen.push_back(k);
        auto one = [&]() -> std::string {
            if (words.size() != 1) die("%s line %d: %s takes one value", path.c_str(), lineno, k.c_str());
            return words[0];
        };
        auto flag = [&]() {
            const std::string v = one();
            if (v != "yes" && v != "no") die("%s line %d: %s must be yes or no", path.c_str(), lineno, k.c_str());
            return v == "yes";
        };
        if (k == "format") {
            if (one() != "1") die("%s line %d: unknown format %s (this fsf reads format 1)", path.c_str(), lineno, words[0].c_str());
            have_format = true;
        } else if (k == "source_sha256") c.source_sha256 = one();
        else if (k == "free_pass_tags") c.rule.free_pass_tags = words;
        else if (k == "red_herring_tags") c.rule.red_herring_tags = words;
        else if (k == "reject_mitochondrial") c.rule.reject_mitochondrial = flag();
        else if (k == "reject_name_contains") c.rule.reject_name_contains = words;
        else if (k == "reject_ig_pairs") c.rule.reject_ig_pairs = flag();
        else if (k == "junction_read_exceptions") c.rule.junction_read_exceptions = words;
        else if (k == "content_sha256") content_ok = one() == sha256_hex(text.substr(0, line_start));
        else die("%s line %d: unknown key %s", path.c_str(), lineno, k.c_str());
    }
    if (!have_format) die("%s: no 'format = 1' line; is this an fsf annotation filter rule?", path.c_str());
    c.edited = !content_ok;
    return c;
}

AnnotRule load_annot_rule(const std::string& lib) {
    const std::string src = rule_source(lib);
    const std::string path = prep_dir(lib) + "/" + kAnnotRuleFile;
    if (!file_exists(path) && file_exists(path + ".draft"))
        die("missing %s: prep-lib couldn't translate %s and wrote %s.draft; set it to what the Perl rule does and "
            "rename it to %s", path.c_str(), src.c_str(), path.c_str(), path.c_str());
    if (!file_exists(path))
        die("missing %s: run `fsf prep-lib --genome-lib-dir %s --only annot_rule` (fsf can't run the library's "
            "AnnotFilterRule.pm; prep-lib turns it into this file)", path.c_str(), lib.c_str());
    const AnnotRuleConfig c = parse_annot_rule_config(read_file(path), path);
    const bool same_source = c.source_sha256 == sha256_hex(read_file(src));
    if (!c.edited && !same_source)
        die("%s was made from a different AnnotFilterRule.pm than %s has now: rerun `fsf prep-lib --genome-lib-dir %s "
            "--only annot_rule`", path.c_str(), lib.c_str(), lib.c_str());
    if (c.edited) {
        note("annotation filter rule: hand-edited %s", path.c_str());
        if (!same_source)
            warn("%s has changed since %s was made from it (its source_sha256 differs); using the edited rule as is",
                 src.c_str(), path.c_str());
    }
    return c.rule;
}

bool prep_annot_rule(const std::string& lib, const std::string& out_dir, bool force) {
    const std::string src = rule_source(lib);
    const std::string text = read_file(src);
    const std::string sha = sha256_hex(text);
    const std::string path = out_dir + "/" + kAnnotRuleFile, draft = path + ".draft";
    if (file_exists(path)) {
        const AnnotRuleConfig old = parse_annot_rule_config(read_file(path), path);
        if (old.edited && !force) {
            note("keeping hand-edited %s (--force replaces it)", path.c_str());
            if (old.source_sha256 != sha)
                warn("%s has changed since %s was made from it; check the edited rule against it", src.c_str(), path.c_str());
            return true;
        }
    }
    AnnotRule rule;
    std::string why;
    if (annot_rule_from_perl(text, rule, why)) {
        write_file_atomic(path, annot_rule_config_text(rule, src, sha));
        ::unlink(draft.c_str());
        note("wrote %s: %s", path.c_str(), describe(rule).c_str());
        return true;
    }
    // Not a rule fsf knows: a do-nothing draft with the source's checksum, for the user to fill in.
    std::string d = annot_rule_config_text(AnnotRule(), src, sha);
    d.erase(d.rfind("\n# Checksum"));   // no checksum: the finished file counts as hand-edited
    d += "\n";
    write_file_atomic(draft, d);
    ::unlink(path.c_str());
    warn("%s isn't a rule fsf can translate (%s).\n"
         "  Wrote %s, which rejects nothing. Set it to what the Perl rule does, then rename it to\n"
         "  %s. fsf run won't start until that file exists.",
                 src.c_str(), why.c_str(), draft.c_str(), path.c_str());
    return false;
}

}  // namespace fsf
