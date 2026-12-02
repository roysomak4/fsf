#include "core/junction.hpp"

namespace fsf {

const char* check_junction_header(sv file) {
    // Perl: my $header_line = <$fh>; my @vals = split(/\t/, $header_line);  (no chomp)
    size_t nl = file.find('\n');
    sv first = nl == sv::npos ? file : file.substr(0, nl + 1);
    sv f[1];
    int n = split_tabs(first, f, 1);
    if (n == 0 || f[0] != "chr_donorA")
        return "doesn't have a header line consistent with expectations - doesn't start with chr_donorA. "
               "Check that your version of STAR is compatible.";
    if (n != kJunctionCols)
        return "doesn't have 21 columns as is expected. Check that your version of STAR is compatible.";
    return nullptr;
}

static bool take_digits(sv& s, int64_t& out) {
    size_t i = 0;
    while (i < s.size() && is_digit(s[i])) i++;
    if (i == 0 || !parse_i64(s.substr(0, i), out)) return false;
    s.remove_prefix(i);
    return true;
}

static bool take_literal(sv& s, sv lit) {
    if (s.substr(0, lit.size()) != lit) return false;
    s.remove_prefix(lit.size());
    return true;
}

bool parse_nreads_trailer(sv file, ReadCounts& out) {
    // `tail -n1`: the text after the last newline, ignoring one newline at the very end.
    sv body = file;
    if (!body.empty() && body.back() == '\n') body.remove_suffix(1);
    size_t nl = body.rfind('\n');
    sv s = nl == sv::npos ? body : body.substr(nl + 1);
    return take_literal(s, "# Nreads ") && take_digits(s, out.total) &&
           take_literal(s, "\tNreadsUnique ") && take_digits(s, out.unique) &&
           take_literal(s, "\tNreadsMulti ") && take_digits(s, out.multi);
}

LineKind classify_junction_line(sv line, sv (&f)[kJunctionCols]) {
    if (!line.empty() && line[0] == '#') return LineKind::Comment;
    if (line.substr(0, 16) == "chr_donorA\tbrkpt") return LineKind::Header;
    int n = split_tabs(line, f, kJunctionCols);
    return n == kJunctionCols ? LineKind::Data : LineKind::WrongFields;
}

bool parse_junction_core(const sv (&f)[kJunctionCols], JunctionCore& out) {
    out.a.chr = f[0];
    out.a.strand = f[2];
    out.b.chr = f[3];
    out.b.strand = f[5];
    out.junction_type = f[6];
    out.read_name = f[9];
    out.a.cigar = f[11];
    out.b.cigar = f[13];
    if (!parse_i64(f[1], out.a.breakpoint) || !parse_i64(f[4], out.b.breakpoint) ||
        !parse_i64(f[10], out.a.aln_start) || !parse_i64(f[12], out.b.aln_start))
        return false;
    // $coordA = ($orientA eq '+') ? --$coordA : ++$coordA;  and the reverse for B.
    out.a.breakpoint += out.a.strand == "+" ? -1 : 1;
    out.b.breakpoint += out.b.strand == "+" ? 1 : -1;
    return true;
}

}  // namespace fsf
