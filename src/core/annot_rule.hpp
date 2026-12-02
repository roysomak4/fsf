// The genome library's annotation filter rule (AnnotFilterRule.pm), as data.
//
// AnnotFilterRule.pm is Perl code, which fsf can't run. `fsf prep-lib` recognizes the rule shapes
// CTAT libraries ship (FusionFilter's accept-everything boilerplate, CTAT_HumanFusionLib's human
// rule, with whatever tag lists and exception patterns the file has) and writes what the rule does
// to <prep dir>/annot_filter_rule.conf. fsf run, filter, annot-filter and rt-filter read only that
// file. It records the SHA-256 of the .pm it was made from, and of its own text, so fsf can tell a
// stale file (the library's rule changed since prep-lib) from a hand-edited one (kept as is).
#pragma once
#include <string>
#include <string_view>
#include <vector>

namespace fsf {

constexpr const char* kAnnotRuleFile = "annot_filter_rule.conf";

// What AnnotFilterRule::examine_fusion_prediction() and fusion_has_junction_reads_exception() do.
// The default rule rejects nothing and exempts nothing (the boilerplate).
struct AnnotRule {
    std::vector<std::string> free_pass_tags;      // any of these in annots: keep, skip every other check
    std::vector<std::string> red_herring_tags;    // "possible red herring as found in: <tags found>"
    bool reject_mitochondrial = false;            // a breakpoint matching /chrM:/i
    std::vector<std::string> reject_name_contains;   // "involves <text> gene"
    bool reject_ig_pairs = false;                 // both genes /^IG[HKVL]/
    std::vector<std::string> junction_read_exceptions;   // whole-name patterns, '*' = any text
};

// "" to keep the fusion, otherwise the reasons ("; "-joined), as the human rule gives them.
std::string annot_rule_reject_reason(const AnnotRule& rule, const std::string& fusion_name, const std::string& annots,
                                     const std::string& left_breakpoint, const std::string& right_breakpoint);
bool annot_rule_junction_exception(const AnnotRule& rule, const std::string& fusion_name);

// Whole-string match; '*' matches any text (including none).
bool glob_match(std::string_view pattern, std::string_view s);

// Perl source with comments removed and whitespace dropped, except one space where it separates
// two word characters. Text inside '...' and "..." is kept as is.
std::string normalized_perl(std::string_view text);

// Reads an AnnotFilterRule.pm of a shape fsf knows. On failure returns false and says why.
bool annot_rule_from_perl(std::string_view text, AnnotRule& rule, std::string& why);

// The config file's text (ends with its content_sha256 line).
std::string annot_rule_config_text(const AnnotRule& rule, const std::string& source_path, const std::string& source_sha256);

struct AnnotRuleConfig {
    AnnotRule rule;
    std::string source_sha256;
    bool edited = false;   // its content_sha256 line is missing or doesn't match its text
};
// Dies with the line number on a syntax error or unknown key.
AnnotRuleConfig parse_annot_rule_config(std::string_view text, const std::string& path);

// For fsf run and the drop-in stages: the rule in <prep dir>/annot_filter_rule.conf. Dies if it is
// missing, or if it was generated from a different AnnotFilterRule.pm than the library has now; a
// hand-edited file is used with a note on stderr (and a warning if the .pm changed).
AnnotRule load_annot_rule(const std::string& genome_lib_dir);

// For fsf prep-lib: writes <out_dir>/annot_filter_rule.conf from the library's rule. Keeps a
// hand-edited file unless `force`. For a rule fsf doesn't recognize, writes
// annot_filter_rule.conf.draft (the do-nothing rule, to be filled in by hand), prints what to do,
// and returns false.
bool prep_annot_rule(const std::string& genome_lib_dir, const std::string& out_dir, bool force);

}  // namespace fsf
