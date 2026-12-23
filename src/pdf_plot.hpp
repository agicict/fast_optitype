#pragma once
#include "ilp_solver.hpp"
#include "pairing_prune.hpp"
#include "ref_index.hpp"
#include <string>
#include <vector>

namespace fast_optitype {

struct AlleleCoverage {
    uint16_t allele_id = 0;
    int max_ambiguity = 1;
    int seq_length = 0;
    // Flattened 4D tensor: [mismatch (0..1)][pairing (0..2)][ambig (0..max_ambig-1)][pos (0..seq_length-1)]
    std::vector<int> counts;

    inline int& at(int mis, int pair_idx, int ambig_idx, int pos) noexcept {
        return counts[((mis * 3 + pair_idx) * max_ambiguity + ambig_idx) * seq_length + pos];
    }
    inline int at(int mis, int pair_idx, int ambig_idx, int pos) const noexcept {
        return counts[((mis * 3 + pair_idx) * max_ambiguity + ambig_idx) * seq_length + pos];
    }
};

// Compute exact OptiType 1.3.1 coverage matrices (matching hlatyper.py calculate_coverage()).
std::vector<AlleleCoverage> calculate_coverage_matrices(
    const PairingState& pairing,
    const RefIndex& idx,
    const TypingSolution& top_solution);

// Render exact 6-panel stacked log-scale coverage plot directly to vector PDF (~2 ms, zero matplotlib).
bool write_coverage_pdf(const std::string& pdf_path,
                        const std::vector<AlleleCoverage>& cov_mats,
                        const RefIndex& idx);

} // namespace fast_optitype
