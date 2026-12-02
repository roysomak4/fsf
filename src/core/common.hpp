// Small shared helpers: fatal errors, integer parsing, line iteration, Perl-compatible split.
#pragma once
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace fsf {

using sv = std::string_view;

// Prints "error: <message>" to stderr (and fsf.log, see core/log.hpp) and exits with status 1.
// A leading "Error," in the message is dropped. The only error path in hot code.
[[noreturn]] void die(const char* fmt, ...) __attribute__((format(printf, 1, 2)));

// Called once by die() before it prints (Progress uses it to finish its status lines).
extern void (*g_before_die)();

// Strict decimal integer: optional '+' or '-', then digits, nothing else. False on overflow.
bool parse_i64(sv s, int64_t& out);

// Returns the next line without its '\n' and advances p past it. A final line without '\n'
// is returned too. Precondition: p < end.
inline sv next_line(const char*& p, const char* end) {
    const char* start = p;
    const char* nl = static_cast<const char*>(__builtin_memchr(p, '\n', size_t(end - p)));
    if (nl) { p = nl + 1; return sv(start, size_t(nl - start)); }
    p = end;
    return sv(start, size_t(end - start));
}

// Perl's split(/\t/, $s): splits on every tab, keeps leading empty fields, drops trailing
// empty fields, and returns an empty list for an empty string. Stores at most `cap` fields
// in `out` and returns the full field count (which may be larger than cap).
int split_tabs(sv s, sv* out, int cap);

inline bool is_digit(char c) { return c >= '0' && c <= '9'; }

}  // namespace fsf
