#pragma once
#include "aligner.hpp"
#include "ref_index.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace fast_optitype {

// Compact ILP input model produced by pairing + pruning
struct CompactModel {
    // Surviving minimal frequent allele indices (indices into RefIndex::alleles)
    std::vector<uint16_t> allele_ids;
    // Unique loci present among allele_ids (e.g. 'A','B','C','G','H','J')
    std::vector<char> loci;
    // For each allele a in [0..allele_ids.size()): index into loci
    std::vector<int> allele_locus_idx;
    // For each allele a: 4-digit group index
    std::vector<int> allele_4digit_idx;
    std::vector<std::string> four_digit_names;
    std::vector<std::vector<int>> groups_4digit; // group_idx -> list of local allele indices
    // Reconstruction penalty per allele (0.01 if '_' in id else 0.0)
    std::vector<double> reconst_penalty;

    // Compact read patterns (all non-empty)
    // read_weights[r] = occurrence count (or count * unpaired_weight)
    std::vector<double> read_weights;
    // Sparse coverage: read_alleles[r] = sorted list of local allele indices covering read r
    std::vector<std::vector<int>> read_alleles;
    // Transpose: allele_reads[a] = list of read indices covered by local allele a
    std::vector<std::vector<int>> allele_reads;

    // Diagnostics (matching OptiType verbose output)
    size_t n_paired = 0;
    size_t n_unpaired = 0;
    size_t n_discordant = 0;
    size_t n_unique_rows = 0;
    size_t n_unique_cols = 0;
};

// Pairing information preserved for exact calculate_coverage() PDF generation
struct PairingState {
    bool is_paired_mode = false;
    // For single-end: only r1_reads/r1_hits are used, every read is unpaired (pairing=2).
    // For paired-end: each unique qname has a pairing category:
    //   1 = paired (active alleles = intersection of R1 & R2)
    //   2 = unpaired (only R1 or only R2)
    //   3 = discordant/mispaired (both R1 & R2 mapped, intersection empty; active = union)
    AlignResult r1;
    AlignResult r2;

    // For paired-end: per read in r1 and r2, pairing_type (1, 2, or 3)
    // and for paired reads (type 1), whether each hit in r1/r2 is in the intersection!
    std::vector<uint8_t> r1_pair_type; // 1=paired, 2=unpaired, 3=discordant
    std::vector<uint8_t> r2_pair_type;
    // For each hit index h in r1.hits / r2.hits: 1 if active in pairing matrix, else 0
    std::vector<uint8_t> r1_hit_active;
    std::vector<uint8_t> r2_hit_active;
};

// Perform OptiType 1.3.1 pairing, is_frequent filtering, deterministic pruning, and compact model creation.
// Moves res1 (and res2 if is_paired) into out_pairing_state for downstream coverage calculation.
bool build_compact_model(const RefIndex& idx,
                         AlignResult&& res1,
                         AlignResult&& res2,
                         bool is_paired,
                         double unpaired_weight,
                         bool use_discordant,
                         bool verbose,
                         CompactModel& out_model,
                         PairingState& out_pairing);

} // namespace fast_optitype
