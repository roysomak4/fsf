#include "core/exon_index.hpp"

#include <algorithm>

#include "ankerl/unordered_dense.h"
#include "core/mapped_file.hpp"

namespace fsf {

static bool perl_space(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v'; }

sv perl_gene_id(sv info, std::vector<char>& buf) {
    // Leftmost "gene_id " followed by at least one non-space; \S+ is greedy, so the capture runs
    // to the next whitespace (and keeps any ';'). The optional ;? after it never changes $1.
    size_t from = 0;
    while (true) {
        size_t p = info.find("gene_id ", from);
        if (p == sv::npos) return "NA";
        size_t s = p + 8, e = s;
        while (e < info.size() && !perl_space(info[e])) e++;
        if (e > s) {
            buf.clear();
            for (size_t i = s; i < e; i++)
                if (info[i] != '"' && info[i] != '\'') buf.push_back(info[i]);
            return sv(buf.data(), buf.size());
        }
        from = p + 1;
    }
}

std::vector<uint32_t> interval_tree_fetch_ranks(const std::vector<int32_t>& keys) {
    // A port of TreeInsertHelp, LeftRotate, RightRotate and insert() from Set-IntervalTree-0.12's
    // interval_tree.h, keeping only what decides the tree's shape. Node 0 is `nil`, node 1 the
    // `root` sentinel (the real root is its left child); key i is node i + 2.
    const uint32_t n = uint32_t(keys.size()), NIL = 0, ROOT = 1;
    std::vector<uint32_t> L(n + 2, NIL), R(n + 2, NIL), P(n + 2, NIL);
    std::vector<uint8_t> red(n + 2, 0);
    auto key = [&](uint32_t v) { return v == ROOT ? INT64_MAX : int64_t(keys[v - 2]); };
    auto rotate_left = [&](uint32_t x) {
        uint32_t y = R[x];
        R[x] = L[y];
        if (L[y] != NIL) P[L[y]] = x;
        P[y] = P[x];
        if (x == L[P[x]]) L[P[x]] = y; else R[P[x]] = y;
        L[y] = x;
        P[x] = y;
    };
    auto rotate_right = [&](uint32_t y) {
        uint32_t x = L[y];
        L[y] = R[x];
        if (R[x] != NIL) P[R[x]] = y;
        P[x] = P[y];
        if (y == L[P[y]]) L[P[y]] = x; else R[P[y]] = x;
        R[x] = y;
        P[y] = x;
    };
    for (uint32_t i = 0; i < n; i++) {
        const uint32_t z = i + 2;
        uint32_t y = ROOT, x = L[ROOT];
        while (x != NIL) { y = x; x = key(x) > key(z) ? L[x] : R[x]; }
        P[z] = y;
        if (y == ROOT || key(y) > key(z)) L[y] = z; else R[y] = z;
        red[z] = 1;
        x = z;
        while (red[P[x]]) {
            uint32_t p = P[x], g = P[p];
            if (p == L[g]) {
                uint32_t u = R[g];
                if (red[u]) { red[p] = 0; red[u] = 0; red[g] = 1; x = g; }
                else {
                    if (x == R[p]) { x = p; rotate_left(x); }
                    red[P[x]] = 0; red[P[P[x]]] = 1; rotate_right(P[P[x]]);
                }
            } else {
                uint32_t u = L[g];
                if (red[u]) { red[p] = 0; red[u] = 0; red[g] = 1; x = g; }
                else {
                    if (x == L[p]) { x = p; rotate_right(x); }
                    red[P[x]] = 0; red[P[P[x]]] = 1; rotate_left(P[P[x]]);
                }
            }
        }
        red[L[ROOT]] = 0;
    }
    // fetch_node(): a stack seeded with root->right then root->left; pop, report, push right, push left.
    std::vector<uint32_t> rank(n), stack{R[ROOT], L[ROOT]};
    uint32_t next = 0;
    while (!stack.empty()) {
        uint32_t v = stack.back();
        stack.pop_back();
        if (v == NIL) continue;
        rank[v - 2] = next++;
        stack.push_back(R[v]);
        stack.push_back(L[v]);
    }
    return rank;
}

void ChrExons::build() {
    {
        std::vector<int32_t> keys(ex.size());
        for (size_t i = 0; i < ex.size(); i++) keys[i] = ex[i].lend;
        std::vector<uint32_t> rank = interval_tree_fetch_ranks(keys);
        for (size_t i = 0; i < ex.size(); i++) ex[i].fetch_rank = rank[i];
    }
    std::sort(ex.begin(), ex.end(), [](const Exon& a, const Exon& b) {
        return a.lend != b.lend ? a.lend < b.lend : a.seq < b.seq;
    });
    max_end.assign(ex.size(), 0);
    build_rec(0, int32_t(ex.size()));
}

int32_t ChrExons::build_rec(int32_t lo, int32_t hi) {
    if (lo >= hi) return INT32_MIN;
    int32_t mid = lo + (hi - lo) / 2;
    int32_t m = std::max({ex[mid].rend, build_rec(lo, mid), build_rec(mid + 1, hi)});
    return max_end[mid] = m;
}

namespace {
// Dedup key: Perl's join("^", $gene_id, $lend, $rend, $orient), compared as strings.
struct TokenKey {
    uint32_t gene;
    sv lend, rend, orient;
    bool operator==(const TokenKey& o) const {
        return gene == o.gene && lend == o.lend && rend == o.rend && orient == o.orient;
    }
};
struct TokenHash {
    using is_avalanching = void;
    uint64_t operator()(const TokenKey& k) const {
        using ankerl::unordered_dense::detail::wyhash::mix;
        auto h = [](sv s) { return ankerl::unordered_dense::hash<sv>{}(s); };
        uint64_t x = mix(k.gene, 0x9E3779B97F4A7C15ull);
        x = mix(x ^ h(k.lend), 0xe7037ed1a0b428dbull);
        x = mix(x ^ h(k.rend), 0xa0761d6478bd642full);
        return mix(x ^ h(k.orient), 0x8ebc6af09c88c6e3ull);
    }
};
}  // namespace

void ExonIndex::load(const char* path) {
    file_ = MappedFile::open_or_die(path);
    const MappedFile& f = file_;
    ankerl::unordered_dense::set<TokenKey, TokenHash> seen;
    std::vector<char> gbuf;
    const char* p = f.begin();
    const char* end = f.end();
    uint32_t seq = 0;
    while (p < end) {
        sv line = next_line(p, end);
        stats.lines++;
        sv x[9];
        int n = split_tabs(line, x, 9);
        if (n < 3 || x[2] != "exon") continue;
        stats.exon_lines++;
        sv chr = x[0];
        sv lend_s = n > 3 ? x[3] : sv(), rend_s = n > 4 ? x[4] : sv(), orient = n > 6 ? x[6] : sv();
        sv gene_name = n > 8 ? perl_gene_id(x[8], gbuf) : sv("NA");
        uint32_t gene = genes.intern(gene_name);
        // The tree exists for every chromosome with an exon line, even if nothing is inserted.
        uint32_t cid = chroms.intern(chr);
        if (cid >= by_chr.size()) by_chr.resize(cid + 1);
        // lend/rend/orient point into the mapped file, which the index keeps.
        if (!seen.insert(TokenKey{gene, lend_s, rend_s, orient}).second) { stats.duplicates++; continue; }
        int64_t lend, rend;
        if (!parse_i64(lend_s, lend) || !parse_i64(rend_s, rend))
            die("%s: non-integer exon coordinates in line %lld", path, (long long)stats.lines);
        if (!(rend - lend > 1)) { stats.too_short++; continue; }   // insert(...) if ($rend - $lend > 1)
        if (lend < INT32_MIN || rend > INT32_MAX) die("%s: exon coordinate out of range", path);
        char o = orient == "+" ? '+' : orient == "-" ? '-' : '?';
        by_chr[cid].ex.push_back({int32_t(lend), int32_t(rend), gene, seq++, 0, o, lend_s, rend_s, orient});
        stats.inserted++;
    }
    for (ChrExons& c : by_chr) c.build();
}

}  // namespace fsf
