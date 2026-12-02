#include "core/common.hpp"

#include <cstdarg>
#include <cstdio>
#include <cstdlib>

namespace fsf {

bool parse_i64(sv s, int64_t& out) {
    size_t i = 0;
    bool neg = false;
    if (i < s.size() && (s[i] == '+' || s[i] == '-')) { neg = s[i] == '-'; i++; }
    if (i == s.size()) return false;
    uint64_t v = 0;
    for (; i < s.size(); i++) {
        if (!is_digit(s[i])) return false;
        uint64_t d = uint64_t(s[i] - '0');
        if (v > (uint64_t(INT64_MAX) - d) / 10) return false;
        v = v * 10 + d;
    }
    out = neg ? -int64_t(v) : int64_t(v);
    return true;
}

int split_tabs(sv s, sv* out, int cap) {
    // Trailing empty fields are dropped, so trim trailing tabs first: what remains splits with
    // every field kept.
    size_t n = s.size();
    while (n > 0 && s[n - 1] == '\t') n--;
    if (n == 0) return 0;
    int count = 0;
    size_t start = 0;
    for (size_t i = 0; i <= n; i++) {
        if (i == n || s[i] == '\t') {
            if (count < cap) out[count] = s.substr(start, i - start);
            count++;
            start = i + 1;
        }
    }
    return count;
}

}  // namespace fsf
