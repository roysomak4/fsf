// A small strict JSON reader for the map stage's hit lists: [{"gene_id":"...",...},...].
#pragma once
#include <deque>
#include <string>
#include <vector>

#include "core/common.hpp"

namespace fsf {

// Reads a JSON array of objects and stores each object's top-level "gene_id" string (decoded;
// empty if absent or not a string) in out[0..count). Returns false on malformed JSON or if the
// value isn't an array of objects. `out` keeps its strings between calls to avoid allocation.
bool json_gene_ids(sv json, std::vector<std::string>& out, size_t& count);

// One hit of the map stage's JSON, with the fields the predict stage reads. Strings point into the
// JSON text, or into `MapHitScratch::decoded` when they had escapes. Numbers keep their text
// (pt_align is printed as Perl would stringify it: a JSON number's own digits, or the string).
struct MapHit {
    sv gene_id, sense, chr, pt_align, exon_orient;
    double delta = 0, anchor_length = 0;
};
struct MapHitScratch {
    std::vector<MapHit> hits;
    std::deque<std::string> decoded;   // stable addresses
};

// Parses a hit list into scratch.hits (cleared first). False on malformed JSON.
bool json_map_hits(sv json, MapHitScratch& scratch);

}  // namespace fsf
