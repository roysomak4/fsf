// STAR Chimeric.out.junction: header and trailer checks, and per-line parsing with the same
// rules as STAR-Fusion v1.15.1's map stage.
#pragma once
#include <cstdint>

#include "core/common.hpp"

namespace fsf {

constexpr int kJunctionCols = 21;

// v1.15.1 map stage: the first line, split on tabs *with its newline still attached*, must start
// with "chr_donorA" and have exactly 21 fields. Returns nullptr if fine, else an error message.
const char* check_junction_header(sv file);

// v1.15.1 driver: the file's last line (as `tail -n1` prints it) must match
// /^# Nreads (\d+)\tNreadsUnique (\d+)\tNreadsMulti (\d+)/. Returns false if it doesn't.
struct ReadCounts { int64_t total = 0, unique = 0, multi = 0; };
bool parse_nreads_trailer(sv file, ReadCounts& out);

enum class LineKind {
    Data,        // 21 fields after Perl split: a chimeric alignment
    Comment,     // starts with '#'
    Header,      // starts with "chr_donorA\tbrkpt"
    WrongFields  // any other line: Perl skips it silently (`next if @x != 21`)
};

// Classifies one line (without '\n') and, for Data, fills `f` with its 21 fields. Mirrors the
// map stage loop: the '#' and header checks run on the raw line, then the field count is taken
// with Perl's split (trailing empty fields dropped).
LineKind classify_junction_line(sv line, sv (&f)[kJunctionCols]);

// The columns the map stage uses, parsed. Breakpoints are moved one base onto the aligned
// segment, as the Perl does: A's coordinate -1 on '+', +1 on '-'; B's +1 on '+', -1 on '-'.
struct JunctionSide {
    sv chr;
    int64_t breakpoint;   // adjusted
    sv strand;            // column 3 / 6, compared as a whole string, as Perl's `eq` does
    int64_t aln_start;    // column 11 / 13
    sv cigar;             // column 12 / 14
};
struct JunctionCore {
    JunctionSide a, b;
    sv read_name;         // column 10
    sv junction_type;     // column 7
};

// False if a numeric column isn't an integer (Perl would treat it as 0 with a warning; we refuse).
bool parse_junction_core(const sv (&f)[kJunctionCols], JunctionCore& out);

}  // namespace fsf
