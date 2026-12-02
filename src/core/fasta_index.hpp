// Random access to an indexed FASTA (its .fai), giving what `samtools faidx fa chr:lend-rend`
// prints as one string: 1-based inclusive coordinates, case kept, the start clamped to 1 and the
// end to the sequence length.
#pragma once
#include <string>

#include "ankerl/unordered_dense.h"
#include "core/common.hpp"
#include "core/mapped_file.hpp"

namespace fsf {

class FastaIndex {
public:
    FastaIndex() = default;
    ~FastaIndex();
    FastaIndex(const FastaIndex&) = delete;
    FastaIndex& operator=(const FastaIndex&) = delete;

    // Opens `fasta` and reads `fasta`.fai; dies if either is missing or malformed.
    void open(const std::string& fasta);
    // False if the sequence name isn't in the index (samtools fails then). Thread-safe.
    bool fetch(sv chr, int64_t lend, int64_t rend, std::string& out) const;

private:
    struct Entry { int64_t length, offset, line_bases, line_width; };
    // One pread() per fetch: on a network share (CIFS or NFS), faulting a
    // memory map in page by page costs a round trip per page.
    int fd_ = -1;
    int64_t fa_size_ = 0;
    std::string path_;
    MappedFile fai_;
    ankerl::unordered_dense::map<std::string, Entry> index_;
};

}  // namespace fsf
