#include "core/json_scan.hpp"

#include <cstdlib>

namespace fsf {
namespace {

struct Reader {
    sv s;
    size_t i = 0;

    void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) i++; }
    bool eat(char c) { ws(); if (i < s.size() && s[i] == c) { i++; return true; } return false; }

    static void put_utf8(std::string& o, unsigned cp) {
        if (cp < 0x80) o.push_back(char(cp));
        else if (cp < 0x800) { o.push_back(char(0xC0 | (cp >> 6))); o.push_back(char(0x80 | (cp & 63))); }
        else if (cp < 0x10000) {
            o.push_back(char(0xE0 | (cp >> 12))); o.push_back(char(0x80 | ((cp >> 6) & 63))); o.push_back(char(0x80 | (cp & 63)));
        } else {
            o.push_back(char(0xF0 | (cp >> 18))); o.push_back(char(0x80 | ((cp >> 12) & 63)));
            o.push_back(char(0x80 | ((cp >> 6) & 63))); o.push_back(char(0x80 | (cp & 63)));
        }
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
    // A string; decoded into *out if given.
    bool string(std::string* out) {
        if (!eat('"')) return false;
        if (out) out->clear();
        while (i < s.size()) {
            char c = s[i++];
            if (c == '"') return true;
            if (static_cast<unsigned char>(c) < 0x20) return false;
            if (c != '\\') { if (out) out->push_back(c); continue; }
            if (i >= s.size()) return false;
            char e = s[i++];
            char d;
            switch (e) {
                case '"': d = '"'; break;
                case '\\': d = '\\'; break;
                case '/': d = '/'; break;
                case 'b': d = '\b'; break;
                case 'f': d = '\f'; break;
                case 'n': d = '\n'; break;
                case 'r': d = '\r'; break;
                case 't': d = '\t'; break;
                case 'u': {
                    unsigned cp;
                    if (!hex4(cp)) return false;
                    if (cp >= 0xD800 && cp < 0xDC00 && i + 1 < s.size() && s[i] == '\\' && s[i + 1] == 'u') {
                        i += 2;
                        unsigned lo;
                        if (!hex4(lo) || lo < 0xDC00 || lo > 0xDFFF) return false;
                        cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                    }
                    if (out) put_utf8(*out, cp);
                    continue;
                }
                default: return false;
            }
            if (out) out->push_back(d);
        }
        return false;
    }
    bool literal(sv w) {
        ws();
        if (s.substr(i, w.size()) != w) return false;
        i += w.size();
        return true;
    }
    bool number() {
        ws();
        size_t st = i;
        if (i < s.size() && s[i] == '-') i++;
        while (i < s.size() && ((s[i] >= '0' && s[i] <= '9') || s[i] == '.' || s[i] == 'e' || s[i] == 'E' || s[i] == '+' || s[i] == '-')) i++;
        return i > st;
    }
    bool value(int depth) {
        if (depth > 64) return false;
        ws();
        if (i >= s.size()) return false;
        switch (s[i]) {
            case '"': return string(nullptr);
            case '{': {
                i++;
                if (eat('}')) return true;
                do { if (!string(nullptr) || !eat(':') || !value(depth + 1)) return false; } while (eat(','));
                return eat('}');
            }
            case '[': {
                i++;
                if (eat(']')) return true;
                do { if (!value(depth + 1)) return false; } while (eat(','));
                return eat(']');
            }
            case 't': return literal("true");
            case 'f': return literal("false");
            case 'n': return literal("null");
            default: return number();
        }
    }
};

// A string value as a view: into the text when it has no escapes, else decoded into `pool`.
bool string_view_value(Reader& r, std::deque<std::string>& pool, sv& out) {
    r.ws();
    if (r.i >= r.s.size() || r.s[r.i] != '"') return false;
    size_t start = r.i + 1, j = start;
    while (j < r.s.size() && r.s[j] != '"' && r.s[j] != '\\') j++;
    if (j < r.s.size() && r.s[j] == '"') {
        out = r.s.substr(start, j - start);
        r.i = j + 1;
        return true;
    }
    pool.emplace_back();
    if (!r.string(&pool.back())) return false;
    out = pool.back();
    return true;
}

// A scalar's text: a string's contents, or a number's/literal's own characters.
bool scalar_text(Reader& r, std::deque<std::string>& pool, sv& out) {
    r.ws();
    if (r.i < r.s.size() && r.s[r.i] == '"') return string_view_value(r, pool, out);
    size_t start = r.i;
    if (!r.value(1)) return false;
    out = r.s.substr(start, r.i - start);
    return true;
}

double number_of(sv t) {
    std::string tmp(t);
    return std::strtod(tmp.c_str(), nullptr);
}

}  // namespace

bool json_map_hits(sv json, MapHitScratch& sc) {
    sc.hits.clear();
    sc.decoded.clear();
    Reader r{json};
    std::string key;
    if (!r.eat('[')) return false;
    if (r.eat(']')) { r.ws(); return r.i == json.size(); }
    do {
        if (!r.eat('{')) return false;
        MapHit h;
        if (!r.eat('}')) {
            do {
                if (!r.string(&key) || !r.eat(':')) return false;
                sv t;
                if (key == "gene_id") { if (!scalar_text(r, sc.decoded, h.gene_id)) return false; }
                else if (key == "sense_or_antisense") { if (!scalar_text(r, sc.decoded, h.sense)) return false; }
                else if (key == "chr") { if (!scalar_text(r, sc.decoded, h.chr)) return false; }
                else if (key == "pt_align") { if (!scalar_text(r, sc.decoded, h.pt_align)) return false; }
                else if (key == "delta") { if (!scalar_text(r, sc.decoded, t)) return false; h.delta = number_of(t); }
                else if (key == "anchor_length") { if (!scalar_text(r, sc.decoded, t)) return false; h.anchor_length = number_of(t); }
                else if (key == "exon") {
                    if (!r.eat('{')) return false;
                    if (!r.eat('}')) {
                        do {
                            if (!r.string(&key) || !r.eat(':')) return false;
                            if (key == "orient") { if (!scalar_text(r, sc.decoded, h.exon_orient)) return false; }
                            else if (!r.value(2)) return false;
                        } while (r.eat(','));
                        if (!r.eat('}')) return false;
                    }
                } else if (!r.value(1)) {
                    return false;
                }
            } while (r.eat(','));
            if (!r.eat('}')) return false;
        }
        sc.hits.push_back(h);
    } while (r.eat(','));
    if (!r.eat(']')) return false;
    r.ws();
    return r.i == json.size();
}

bool json_gene_ids(sv json, std::vector<std::string>& out, size_t& count) {
    Reader r{json};
    count = 0;
    std::string key;
    if (!r.eat('[')) return false;
    if (r.eat(']')) { r.ws(); return r.i == json.size(); }
    do {
        if (!r.eat('{')) return false;
        if (count == out.size()) out.emplace_back();
        std::string& gene = out[count++];
        gene.clear();
        if (!r.eat('}')) {
            do {
                if (!r.string(&key) || !r.eat(':')) return false;
                r.ws();
                if (key == "gene_id" && r.i < json.size() && json[r.i] == '"') {
                    if (!r.string(&gene)) return false;
                } else if (!r.value(1)) {
                    return false;
                }
            } while (r.eat(','));
            if (!r.eat('}')) return false;
        }
    } while (r.eat(','));
    if (!r.eat(']')) return false;
    r.ws();
    return r.i == json.size();
}

}  // namespace fsf
