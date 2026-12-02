// JSON output that matches JSON::XS->new()->encode (no spaces, no pretty-printing).
#pragma once
#include "core/out_buf.hpp"

namespace fsf {

// A JSON string with JSON::XS's escapes: \" \\ \b \f \n \r \t, other bytes below 0x20 as \u00xx
// (lower-case hex). Bytes from 0x7f up pass through, as JSON::XS does without the ascii flag.
// The escaped body of a JSON string, without the quotes.
inline void put_json_escaped(OutBuf& o, sv s) {
    static const char hex[] = "0123456789abcdef";
    size_t run = 0;
    for (size_t i = 0; i < s.size(); i++) {
        unsigned char c = static_cast<unsigned char>(s[i]);
        if (c >= 0x20 && c != '"' && c != '\\') continue;
        o.put(s.substr(run, i - run));
        run = i + 1;
        switch (c) {
            case '"': o.put("\\\""); break;
            case '\\': o.put("\\\\"); break;
            case '\b': o.put("\\b"); break;
            case '\f': o.put("\\f"); break;
            case '\n': o.put("\\n"); break;
            case '\r': o.put("\\r"); break;
            case '\t': o.put("\\t"); break;
            default: {
                char u[6] = {'\\', 'u', '0', '0', hex[c >> 4], hex[c & 15]};
                o.put(sv(u, 6));
            }
        }
    }
    o.put(s.substr(run));
}

inline void put_json_string(OutBuf& o, sv s) {
    o.put('"');
    put_json_escaped(o, s);
    o.put('"');
}

}  // namespace fsf
