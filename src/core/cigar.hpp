// STAR chimeric CIGARs, parsed as PerlLib/ChimericCigarParser.pm does.
#pragma once
#include <cstdint>
#include <vector>

#include "core/common.hpp"

namespace fsf {

// One aligned (M) block: 1-based inclusive genome and read coordinates.
struct AlignedBlock {
    int64_t genome_lend, genome_rend;
    int64_t read_lend, read_rend;
};

enum class CigarStatus { Ok, BadOp };

// get_genome_coords_via_cigar(): scans for /(\d+)([A-Zp])/g, so characters outside such tokens
// are skipped. Note this means a STAR gap like "-12p" counts as +12. M adds a block; D, N and p
// advance the genome; I, S and H advance the read. Any other A-Z letter is an error in Perl
// (confess), reported here as BadOp with the letter in *bad_op. `out` is cleared first.
CigarStatus parse_chimeric_cigar(int64_t aln_start, sv cigar, std::vector<AlignedBlock>& out,
                                 char* bad_op = nullptr);

}  // namespace fsf
