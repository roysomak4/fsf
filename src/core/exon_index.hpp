// Exon interval index over ref_annot.gtf.mini.sortu, loaded as the v1.15.1 map stage's
// build_interval_tree() does, and queried with Set::IntervalTree's overlap rule.
#pragma once
#include <cstdint>
#include <vector>

#include "core/common.hpp"
#include "core/intern.hpp"
#include "core/mapped_file.hpp"

namespace fsf {

struct Exon {
    int32_t lend, rend;   // 1-based, from GTF columns 4 and 5
    uint32_t gene;        // ID in ExonIndex::genes
    uint32_t seq;         // load order among inserted exons; tie-break for equal lend
    uint32_t fetch_rank;  // position in Set::IntervalTree's fetch order (pre-order of its red-black tree)
    char orient;          // '+', '-', or '?' for anything else in column 7
    // Columns 4, 5 and 7 as written in the file: the map stage's JSON prints them as strings.
    sv lend_text, rend_text, orient_text;
};

// Per-chromosome exons sorted by lend, with an implicit balanced tree over the array: node
// `mid` of range [lo,hi) is (lo+hi)/2 and max_end[mid] is the largest rend in that range.
struct ChrExons {
    std::vector<Exon> ex;
    std::vector<int32_t> max_end;

    // Sorts and indexes `ex`, which must still be in insertion order (it computes fetch_rank).
    void build();

    // Calls f(const Exon&) for every exon overlapping [l, r) in Set::IntervalTree's sense:
    // exon.lend < r && exon.rend > l (half-open, so touching ends don't overlap).
    // Order: ascending lend, then load order. Set::IntervalTree returns the same set in
    // `fetch_rank` order; callers that need Perl's order sort the hits by it.
    template <class F>
    void for_each_overlap(int64_t l, int64_t r, F&& f) const { query(0, int32_t(ex.size()), l, r, f); }

private:
    int32_t build_rec(int32_t lo, int32_t hi);
    template <class F>
    void query(int32_t lo, int32_t hi, int64_t l, int64_t r, F& f) const {
        while (lo < hi) {
            int32_t mid = lo + (hi - lo) / 2;
            if (max_end[mid] <= l) return;          // nothing in [lo,hi) ends after l
            query(lo, mid, l, r, f);
            const Exon& e = ex[mid];
            if (e.lend >= r) return;                // this and everything to the right start too late
            if (e.rend > l) f(e);
            lo = mid + 1;                           // tail-iterate on the right half
        }
    }
};

struct ExonIndexStats {
    int64_t lines = 0, exon_lines = 0, duplicates = 0, too_short = 0, inserted = 0;
};

class ExonIndex {
public:
    // Loads the file; dies on I/O errors.
    void load(const char* mini_sortu_path);

    // Exons of `chr`, or nullptr if the chromosome has no annotation.
    const ChrExons* chr(sv name) const {
        uint32_t id = chroms.find(name);
        return id == Interner::npos ? nullptr : &by_chr[id];
    }

    Interner chroms, genes;
    std::vector<ChrExons> by_chr;   // indexed by chroms ID
    ExonIndexStats stats;

private:
    MappedFile file_;   // kept: Exon text fields point into it
};

// Exposed for tests. For keys inserted in this order into Set::IntervalTree 0.12's red-black
// tree (CLRS insertion, equal keys to the right), returns each key's pre-order position, which is
// the order its fetch() returns overlapping intervals in.
std::vector<uint32_t> interval_tree_fetch_ranks(const std::vector<int32_t>& keys_in_insert_order);

// Exposed for tests: Perl's `if ($info =~ /gene_id (\S+);?/) { $gene_id = $1; s/["']//g }`,
// "NA" if no match. Writes the cleaned ID into buf and returns a view of it.
sv perl_gene_id(sv info, std::vector<char>& buf);

}  // namespace fsf
