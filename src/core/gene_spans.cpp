#include "core/gene_spans.hpp"

#include <algorithm>
#include <cstdio>

namespace fsf {

void GeneSpans::load(const std::string& path) {
    file_ = MappedFile::open_or_die(path.c_str());
    sv x[6];
    for (const char* p = file_.begin(); p < file_.end();) {
        sv line = next_line(p, file_.end());
        int n = split_tabs(line, x, 6);
        if (n < 6) die("%s: expected at least 6 columns in [%.*s]", path.c_str(), int(line.size()), line.data());
        int64_t a, b;
        if (!parse_i64(x[2], a) || !parse_i64(x[3], b)) die("%s: non-integer span in [%.*s]", path.c_str(), int(line.size()), line.data());
        GeneSpan s{x[1], std::min(a, b), std::max(a, b)};
        spans_[x[5]] = s;   // symbol first, then ID, as the Perl stores them
        spans_[x[0]] = s;
    }
}

const GeneSpan& GeneSpans::get(sv gene) const {
    const GeneSpan* s = find(gene);
    if (!s) die("Error, no gene span info found for %.*s", int(gene.size()), gene.data());
    return *s;
}

bool GeneSpans::overlapping(sv a, sv b) const {
    const GeneSpan& A = get(a);
    const GeneSpan& B = get(b);
    return A.chr == B.chr && A.lend < B.rend && A.rend > B.lend;
}

double GeneSpans::pct_overlap_shorter(sv a, sv b) const {
    if (!overlapping(a, b)) return 0;
    const GeneSpan& A = get(a);
    const GeneSpan& B = get(b);
    const int64_t len_a = A.rend - A.lend + 1, len_b = B.rend - B.lend + 1;
    const int64_t shorter = len_a < len_b ? len_a : len_b;
    int64_t c[4] = {A.lend, A.rend, B.lend, B.rend};
    std::sort(c, c + 4);
    const int64_t overlap = c[2] - c[1] + 1;
    return double(overlap) / double(shorter) * 100;
}

std::string perl_number(double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.15g", v);
    return buf;
}

}  // namespace fsf
