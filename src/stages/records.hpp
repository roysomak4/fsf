// In-memory hand-off between the first stages of `fsf run` (map -> multimap -> predict), in place
// of the Perl's text files. A record is one line the map stage processed, held as its position in
// the memory-mapped Chimeric.out.junction plus its exon hits. The text files can still be written
// from these records, byte-identical to the stand-alone stages.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "core/common.hpp"
#include "core/exon_index.hpp"
#include "core/gene_spans.hpp"
#include "core/mapped_file.hpp"
#include "core/out_buf.hpp"
#include "core/pair_table.hpp"

namespace fsf {

// One kept exon hit of one side (see find_exon_junction_matches in map.cpp).
struct MapHit2 {
    const Exon* exon;
    int64_t delta;
    bool sense;
    bool pt_exon_is_lend;   // which exon end pt_exon prints
};

// One processed line: [off, off + len) of the junction file (without its newline; for the Perl's
// thread-boundary duplicate this is the tail of a line), and its hits: na for side A then nb for
// side B, starting at `hit` in MapResult::hits.
struct MapRec {
    uint64_t off;
    uint32_t len;
    uint32_t hit;
    uint16_t na, nb;
    int32_t anchor_a, anchor_b;
};

struct MapResult {
    MappedFile junctions;
    ExonIndex index;
    std::vector<MapRec> recs;       // in the order the Perl's output file has them
    std::vector<MapHit2> hits;
    sv line(const MapRec& r) const { return sv(junctions.data() + r.off, r.len); }
};

// The map stage (STAR-Fusion.map_chimeric_reads_to_genes) into memory.
void run_map(const std::string& junctions, const std::string& genome_lib_dir, long cpu, MapResult& out);

// Writes the map stage's output file from the records (using `cpu` threads).
void write_map_file(const MapResult& m, const std::string& output, long cpu);

// Writes records [begin, end) as the map stage's text lines.
void write_map_lines(const MapResult& m, size_t begin, size_t end, OutBuf& out);

// The text form of one side's breakpoint after the Perl ++/-- (what pt_align prints), for side A
// (left) or B. Returns false if the coordinate isn't numeric.
bool pt_align_text(sv raw_coord, sv strand, bool side_a, std::string& out);

// Multimap filter over records: sets pass[i] for each record that passes. With fail_out, writes
// the failing reads as the stand-alone stage writes its --filt_file.
void run_multimap(const MapResult& m, long min_pct, long cpu, const GeneSpans& spans, const PairTable& blast_pairs,
                  const PairTable& align_coords, std::vector<char>& pass, OutBuf* fail_out);

// The predict stage over the records that passed the multimap filter: returns the candidates table
// (as <prefix>.fusion_candidates.preliminary would read back) and, with write_files, writes the
// stage's three files.
struct Table;
Table run_predict(const MapResult& m, const std::vector<char>& pass, bool remove_dups, const std::string& prefix, bool write_files);

}  // namespace fsf
