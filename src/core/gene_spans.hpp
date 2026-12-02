// ref_annot.gtf.gene_spans, loaded as PerlLib/Gene_overlap_check.pm (v1.15.1) loads it: each
// line's span is stored under its gene symbol (column 6) and its gene ID (column 1), later lines
// replacing earlier ones.
#pragma once
#include <cstdint>
#include <string>

#include "ankerl/unordered_dense.h"
#include "core/common.hpp"
#include "core/mapped_file.hpp"

namespace fsf {

struct GeneSpan {
    sv chr;
    int64_t lend, rend;
};

class GeneSpans {
public:
    void load(const std::string& path);
    // nullptr if the gene has no span (the Perl confesses: callers die with its message).
    const GeneSpan* find(sv gene) const {
        auto it = spans_.find(gene);
        return it == spans_.end() ? nullptr : &it->second;
    }
    // are_genes_overlapping(): same chromosome and A.lend < B.rend && A.rend > B.lend.
    // Dies if either gene has no span.
    bool overlapping(sv a, sv b) const;
    // pct_overlap_shorter_length(): 0 if not overlapping, else the overlap of the two spans as a
    // percentage of the shorter one, computed as the Perl does.
    double pct_overlap_shorter(sv a, sv b) const;

private:
    const GeneSpan& get(sv gene) const;
    MappedFile file_;
    ankerl::unordered_dense::map<sv, GeneSpan> spans_;
};

// Perl's default string form of a number (an NV printed with %.15g, as in "66.6666666666667").
std::string perl_number(double v);

}  // namespace fsf
