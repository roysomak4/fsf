// The STAR-Fusion v1.15.1 steps after `filter`, as functions over in-memory tables (for `fsf run`)
// and as drop-in commands for the Perl scripts (for checking each step alone).
#pragma once
#include <string>

#include "core/annot_rule.hpp"
#include "core/delim.hpp"
#include "core/fasta_index.hpp"
#include "core/pair_table.hpp"

namespace fsf {

// util/incorporate_FFPM_into_final_report.pl: appends FFPM = FFPM(est_J) + FFPM(est_S), each part
// count / total * 1e6 rounded to 4 decimals, the sum printed as Perl prints a number.
Table add_ffpm(Table t, double total_frags);

// util/append_breakpoint_junction_info.pl: appends LeftBreakDinuc, LeftBreakEntropy,
// RightBreakDinuc, RightBreakEntropy from the genome sequence at each breakpoint.
Table add_splice_info(Table t, const FastaIndex& genome);

// STAR-Fusion.filter (with FusionFilter's BLAST and promiscuity filters) on a candidates table:
// returns the post_blast_and_promiscuity_filter table; with write_files, also writes every file the
// stand-alone stage writes. Defined in filter.cpp.
struct FilterParams {
    long min_novel_junction_support = 3;
    double min_alt_pct_junction = 10;
    long aggregate_novel_junction_dist = 5, min_junction_reads = 0, min_sum_frags = 2, min_spanning_frags_only = 5;
    long require_ldas = 1, max_promiscuity = 10, min_pct_dom_prom = 20;
    bool no_single_fusion_per_breakpoint = false, skip_em = false;
    AnnotRule annot_rule;   // for the junction-read exception (load_annot_rule())
};
Table run_filter_table(const Table& preliminary, const FilterParams& p, const std::string& genome_lib_dir,
                       const std::string& out_prefix, bool write_files);

// FusionInspector's FusionFilter/blast_and_promiscuity_filter.pl (FusionFilter aba6843, older than
// STAR-Fusion's): writes <preds_path>.post_blast_filter (+ .info), .post_blast_filter.post_promisc_filter
// (+ .info) and <out_prefix>.post_blast_and_promiscuity_filter, and returns the last. Defined in
// filter.cpp.
Table fi_blast_promisc_filter(const Table& preds, const std::string& preds_path, const std::string& out_prefix,
                             const std::string& genome_lib_dir, long max_promiscuity, long min_pct_dom_promiscuity);

// FusionEM.pm: one entry per add_fusion_transcript() call (name, comma-joined junction reads and
// spanning frags, "." for none; junction reads lose a trailing /1 or /2; a later entry with the same
// name replaces the earlier one's reads). Gives each entry's estimated J and S as sprintf("%.2f").
// Prints the EM's progress lines to stderr. Defined in filter.cpp.
struct EmEntry { const std::string* name; const std::string* junction_reads; const std::string* spanning_frags; };
void fusion_em(const std::vector<EmEntry>& entries, std::vector<std::string>& est_j, std::vector<std::string>& est_s);

// FusionFilter util/filter_by_annotation_rules.pl: rows the rule rejects go to `fail` with the
// reason in an extra Annot_Fail_Reason column; the rest to `pass`. The rule comes from
// load_annot_rule() (core/annot_rule.hpp).
void annotation_filter(const Table& in, Table& pass, Table& fail, const AnnotRule& rule);

// util/filter_likely_RT_artifacts.pl: rows sorted by JunctionReadCount (descending; ties in
// reverse input order); a row passes with a GT-AG, GC-AG or AT-AC breakpoint, an '@' in its name,
// a cancer-database tag in annots, IGH/DUX4 in its name, or the rule's junction-read exception.
// Once a fusion name fails, its later rows fail too.
void rt_artifact_filter(const Table& in, Table& pass, Table& filtered, const AnnotRule& rule);

// util/filter_by_min_FFPM.pl: rows with FFPM >= min_ffpm.
Table min_ffpm_filter(const Table& in, double min_ffpm);

// util/column_exclusions.pl: the table without the named columns.
Table exclude_columns(const Table& in, const std::vector<std::string>& names);

// FusionAnnotator util/fusion_to_coding_region_effect.pl (default mode): appends CDS_LEFT_ID ..
// PFAM_RIGHT. Defined in coding_effect.cpp. `pfam` may be null (no Pfam table).
Table add_coding_effect(Table t, const PairTable& prot_info, const PairTable* pfam);

// util/get_FUSION_EVIDENCE_fastqs.pl: writes <prefix>.fusion_evidence_reads_1.fq (and _2.fq when
// right_fq is given) with the reads of the predictions. Defined in evidence_reads.cpp.
void extract_evidence_reads(const Table& predictions, const std::string& left_fq, const std::string& right_fq,
                            const std::string& prefix);

// FusionAnnotator --annotate (FusionAnnotator b261840): the annotation text for one fusion name, or
// "" if there is none (the Perl then prints ".").
class FusionAnnotator {
public:
    FusionAnnotator(const PairTable& annot, const PairTable& blast_pairs, long max_neighbor_dist = 100000)
        : annot_(annot), blast_(blast_pairs), max_dist_(max_neighbor_dist) {}
    // Returns false if the name isn't in geneA--geneB (or geneA::geneB) form; the Perl then passes
    // the line through unchanged.
    bool annotate(const std::string& fusion_name, std::string& out) const;
    // A table with an "annots" column appended (as the Perl does to each line).
    Table annotate_table(Table t, int name_col = 0) const;

private:
    std::string get(const std::string& key, const char* suffix) const;
    void distance(const std::string& a, const std::string& b, std::vector<std::string>& out) const;
    const PairTable& annot_;
    const PairTable& blast_;
    long max_dist_;
};

}  // namespace fsf
