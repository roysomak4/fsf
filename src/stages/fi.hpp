// Pieces shared between the FusionInspector stages.
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "core/common.hpp"
#include "core/pair_table.hpp"

namespace fsf {

// FusionInspector's PerlLib/SeqUtil::compute_entropy (no upper-casing, unlike STAR-Fusion's copy):
// Shannon entropy in bits of the characters of `s`, 0 for an empty string. The terms are added in
// character order (the Perl adds them in hash order). Defined in fi_reads.cpp.
double fi_entropy(sv s);

// The sequence-similar regions of a gene pair from align_coords.fsf (the genome library's
// trans.blast.align_coords.align_coords.dbm): genome coordinates in gene A and in gene B. The key
// "A--B" is tried at each "--" in turn. Dies on the library builder's placeholder entry (the Perl
// can't decode it either). Defined in fi_reads.cpp.
struct SeqSim { std::vector<std::pair<int64_t, int64_t>> a, b; };
bool seq_similar(const PairTable& t, sv key, SeqSim& out);

// Fasta_reader: (accession, sequence) records in file order; the accession is the header's first
// word, whitespace is removed from the sequence. Defined in fi_tracks.cpp.
std::vector<std::pair<std::string, std::string>> fi_read_fasta(const std::string& path);

// The FusionInspector track builders, as text (fi_tracks.cpp).
std::string fi_gene_bed(const std::string& gtf);
void fi_bed_tabix(const std::string& bed_text, const std::string& gz_path);
std::string fi_pfam_gff3(const std::string& finspector_gtf, const PairTable& pfam);
std::string fi_seqsimilar_gff3(const std::string& finspector_gtf, const PairTable& align_coords);
std::string fi_gff3_to_bed(const std::string& gff3_text, double min_per_id);

}  // namespace fsf
