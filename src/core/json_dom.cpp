#include "core/json_dom.hpp"

namespace fsf {

const JsonValue* JsonValue::get(sv key) const {
    const JsonValue* found = nullptr;
    for (const auto& m : members)
        if (m.first == key) found = &m.second;
    return found;
}

namespace {

struct Parser {
    sv s;
    size_t i = 0;
    void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) i++; }
    bool lit(sv w) { if (s.substr(i, w.size()) != w) return false; i += w.size(); return true; }
    static void utf8(std::string& o, unsigned cp) {
        if (cp < 0x80) o.push_back(char(cp));
        else if (cp < 0x800) { o.push_back(char(0xC0 | (cp >> 6))); o.push_back(char(0x80 | (cp & 63))); }
        else if (cp < 0x10000) { o.push_back(char(0xE0 | (cp >> 12))); o.push_back(char(0x80 | ((cp >> 6) & 63))); o.push_back(char(0x80 | (cp & 63))); }
        else { o.push_back(char(0xF0 | (cp >> 18))); o.push_back(char(0x80 | ((cp >> 12) & 63))); o.push_back(char(0x80 | ((cp >> 6) & 63))); o.push_back(char(0x80 | (cp & 63))); }
    }
    bool hex4(unsigned& v) {
        if (i + 4 > s.size()) return false;
        v = 0;
        for (int k = 0; k < 4; k++) {
            char c = s[i++];
            v <<= 4;
            if (c >= '0' && c <= '9') v |= unsigned(c - '0');
            else if (c >= 'a' && c <= 'f') v |= unsigned(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= unsigned(c - 'A' + 10);
            else return false;
        }
        return true;
    }
    bool str(std::string& o) {
        if (i >= s.size() || s[i] != '"') return false;
        i++;
        o.clear();
        while (i < s.size()) {
            char c = s[i++];
            if (c == '"') return true;
            if (c != '\\') { o.push_back(c); continue; }
            if (i >= s.size()) return false;
            char e = s[i++];
            switch (e) {
                case '"': o.push_back('"'); break;
                case '\\': o.push_back('\\'); break;
                case '/': o.push_back('/'); break;
                case 'b': o.push_back('\b'); break;
                case 'f': o.push_back('\f'); break;
                case 'n': o.push_back('\n'); break;
                case 'r': o.push_back('\r'); break;
                case 't': o.push_back('\t'); break;
                case 'u': {
                    unsigned cp;
                    if (!hex4(cp)) return false;
                    if (cp >= 0xD800 && cp < 0xDC00 && i + 1 < s.size() && s[i] == '\\' && s[i + 1] == 'u') {
                        i += 2;
                        unsigned lo;
                        if (!hex4(lo)) return false;
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                    }
                    utf8(o, cp);
                    break;
                }
                default: return false;
            }
        }
        return false;
    }
    bool value(JsonValue& v, int depth) {
        if (depth > 128) return false;
        ws();
        if (i >= s.size()) return false;
        char c = s[i];
        if (c == '"') { v.kind = JsonValue::String; return str(v.text); }
        if (c == '{') {
            i++;
            v.kind = JsonValue::Object;
            ws();
            if (i < s.size() && s[i] == '}') { i++; return true; }
            while (true) {
                ws();
                std::string key;
                if (!str(key)) return false;
                ws();
                if (i >= s.size() || s[i] != ':') return false;
                i++;
                v.members.emplace_back(std::move(key), JsonValue());
                if (!value(v.members.back().second, depth + 1)) return false;
                ws();
                if (i < s.size() && s[i] == ',') { i++; continue; }
                if (i < s.size() && s[i] == '}') { i++; return true; }
                return false;
            }
        }
        if (c == '[') {
            i++;
            v.kind = JsonValue::Array;
            ws();
            if (i < s.size() && s[i] == ']') { i++; return true; }
            while (true) {
                v.items.emplace_back();
                if (!value(v.items.back(), depth + 1)) return false;
                ws();
                if (i < s.size() && s[i] == ',') { i++; continue; }
                if (i < s.size() && s[i] == ']') { i++; return true; }
                return false;
            }
        }
        if (lit("true")) { v.kind = JsonValue::True; return true; }
        if (lit("false")) { v.kind = JsonValue::False; return true; }
        if (lit("null")) { v.kind = JsonValue::Null; return true; }
        size_t st = i;
        if (i < s.size() && s[i] == '-') i++;
        while (i < s.size() && (is_digit(s[i]) || s[i] == '.' || s[i] == 'e' || s[i] == 'E' || s[i] == '+' || s[i] == '-')) i++;
        if (i == st) return false;
        v.kind = JsonValue::Number;
        v.text = std::string(s.substr(st, i - st));
        return true;
    }
};

}  // namespace

bool json_parse(sv text, JsonValue& out) {
    Parser p{text};
    out = JsonValue();
    if (!p.value(out, 0)) return false;
    p.ws();
    return p.i == text.size();
}

}  // namespace fsf
