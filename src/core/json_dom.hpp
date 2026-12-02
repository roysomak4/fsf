// A small JSON document model, for the few records a stage looks up (prot_info, Pfam). Numbers
// and strings keep their text, so values print exactly as the Perl printed them.
#pragma once
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "core/common.hpp"

namespace fsf {

struct JsonValue {
    enum Kind { Null, True, False, Number, String, Array, Object } kind = Null;
    std::string text;                                           // Number: its digits; String: decoded
    std::vector<JsonValue> items;                               // Array
    std::vector<std::pair<std::string, JsonValue>> members;     // Object, in document order

    // Object member (the last one with that key, as a Perl hash keeps), or nullptr.
    const JsonValue* get(sv key) const;
    bool is_scalar() const { return kind == Number || kind == String; }
};

// Parses a whole document; false if malformed.
bool json_parse(sv text, JsonValue& out);

}  // namespace fsf
