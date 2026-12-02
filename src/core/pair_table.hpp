// Gene-pair lookup tables written by `fsf prep-lib` and memory-mapped by the stages. They replace
// the genome library's Berkeley DB files, keyed "geneA--geneB":
//   blast_pairs.fsf    <- blast_pairs.idx (built from blast_pairs.dat.gz)
//   align_coords.fsf   <- trans.blast.align_coords.align_coords.dbm (built from its .dat)
//   fusion_annot.fsf   <- fusion_annot_lib.idx: keys "<gene or geneA--geneB>$;<SIMPLE|COORDS>" are
//                         stored as the pair (prefix, suffix) (built from ref_annot.gtf.gene_spans
//                         and fusion_annot_lib.gz; COMPLEX values, used only by --full, are left out)
//   prot_info.fsf      <- ref_annot.prot_info.dbm, read directly (core/bdb_reader.hpp)
//   pfam_domains.fsf   <- pfam_domains.dbm, read directly
//   fi_gene_gtf.fsf    <- ref_annot.gtf: FusionInspector's per-gene exon/CDS block (no DB file;
//                         replaces fusion_pair_to_mini_genome_join.pl's full GTF parse)
//
// File layout, all integers little-endian, the same on every architecture:
//   Header (below)
//   names:    the gene names, concatenated, in byte order
//   name_off: uint32[n_genes + 1], start of each name in `names` (the last is its total length)
//   a_start:  uint64[n_genes + 1], first entry whose a is that gene (so a lookup searches only
//             gene a's entries and touches a page or two, not the whole table)
//   entries:  Entry[n_entries], sorted by (a, b), where a and b index the sorted names
//   values:   the value bytes; an entry's value is values[off, off + len)
#pragma once
#include <cstdint>
#include <string>
#include <vector>

#include "core/common.hpp"
#include "core/intern.hpp"
#include "core/mapped_file.hpp"

namespace fsf {

static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "pair tables are little-endian on disk");

struct PairTableHeader {
    char magic[8];            // "FSFPAIR\0"
    uint32_t version;         // 2
    uint32_t kind;            // PairTableKind
    uint64_t n_genes, n_entries;
    uint64_t names_off, names_len, name_off_off, a_start_off, entries_off, values_off, values_len;
    uint64_t source_size;     // size of the text file it was built from, to detect a stale table
    char source_name[64];     // that file's name inside the genome library
};

struct PairTableEntry {
    uint32_t a, b;
    uint64_t off;
    uint32_t len, reserved;
};
static_assert(sizeof(PairTableEntry) == 24);

enum class PairTableKind : uint32_t {
    BlastPairs = 1,    // value: the "{A|B|pID:..|E:..}" token the BLAST pair index stores
    AlignCoords = 2,   // value: uint32 nA, uint32 nB, then nA + nB (lend, rend) int32 pairs;
                       // nA = nB = kPlaceholderCount marks the builder's non-JSON test entry
    FusionAnnot = 3,   // value: the annotation text (SIMPLE) or "chr:lend-rend:orient" (COORDS)
    KeyValue = 4,      // a plain key (stored as the pair (key, "")) and its value, copied from a
                       // Berkeley DB file: prot_info.fsf (ref_annot.prot_info.dbm), pfam_domains.fsf
    GeneGtf = 5,       // a gene id or gene name (stored as the pair (key, "")) and its GTF block:
                       // uint32 uncompressed length, then the block as one zlib stream
};
constexpr uint32_t kPlaceholderCount = UINT32_MAX;

class PairTableBuilder {
public:
    // Adds or replaces (as a later DB store would) the value for "a--b".
    void put(sv a, sv b, sv value);
    // For values shared by several keys: append_value() stores the bytes once and returns their
    // offset; put_at() points "a--b" at bytes stored earlier.
    uint64_t append_value(sv value) { uint64_t off = values_.size(); values_.append(value.data(), value.size()); return off; }
    void put_at(sv a, sv b, uint64_t off, uint32_t len);
    // Writes the table atomically (temp file + rename). Dies on I/O errors.
    void write(const std::string& path, PairTableKind kind, const std::string& source_name, uint64_t source_size);
    size_t size() const { return entries_.size(); }

private:
    struct Raw { uint32_t a, b; uint64_t off; uint32_t len; };
    Interner genes_;
    std::vector<Raw> entries_;
    std::string values_;
    ankerl::unordered_dense::map<uint64_t, uint32_t> index_;   // (a << 32 | b) -> entry
};

class PairTable {
public:
    // Maps the table; dies if it is missing, malformed, of another kind, or older than its source
    // (`source_dir`/source_name has a different size).
    void open(const std::string& path, PairTableKind kind, const std::string& source_dir);
    // Thread-safe; share one table between threads. Every kReleaseEvery lookups a thread makes, it
    // drops the table's mapped pages from resident memory. The kernel maps file pages in 64 KB blocks around each fault,
    // so random lookups would otherwise count most of a 1.4 GB table as this process's memory
    // (it is shared page cache, re-mapped by a cheap minor fault when touched again).
    bool find(sv a, sv b, sv& value) const;
    static constexpr uint32_t kReleaseEvery = 1 << 12;
    bool contains(sv a, sv b) const { sv v; return find(a, b, v); }

    uint64_t size() const { return hdr_ ? hdr_->n_entries : 0; }
    // For dumps and checks: entry i as names and value.
    void entry(uint64_t i, sv& a, sv& b, sv& value) const;

private:
    uint32_t gene_id(sv name) const;   // UINT32_MAX if absent
    sv name(uint32_t id) const;
    MappedFile file_;
    const PairTableHeader* hdr_ = nullptr;
    const char* names_ = nullptr;
    const uint32_t* name_off_ = nullptr;
    const uint64_t* a_start_ = nullptr;
    const PairTableEntry* entries_ = nullptr;
    const char* values_ = nullptr;
};

// Where prep-lib writes and the stages read the tables: $FSF_PREP_DIR if set, else
// <genome_lib_dir>/fsf_prep.
std::string prep_dir(const std::string& genome_lib_dir);

}  // namespace fsf
