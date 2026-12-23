#pragma once
#include "pairing_prune.hpp"
#include "ref_index.hpp"
#include <string>
#include <vector>

namespace fast_optitype {

struct TypingSolution {
    // Selected global allele indices (into RefIndex::alleles), including H/G/J if present
    std::vector<uint16_t> selected_alleles;
    // Selected local allele indices (into CompactModel::allele_ids)
    std::vector<int> selected_local;
    // Locus assignments matching OptiType output columns (global allele_id or -1 if absent)
    int32_t A1 = -1, A2 = -1;
    int32_t B1 = -1, B2 = -1;
    int32_t C1 = -1, C2 = -1;
    double nof_reads = 0.0;
    double objective = 0.0;
};

// Solve the exact OptiType 1.3.1 MILP for `enumerate` solutions (optimal + top enumerate-1 suboptimal)
// using k-decomposed Bounded-Variable 2-Phase Simplex + Branch-and-Bound.
// Provably mathematically equivalent to OptiType 1.3.1 model.py (Pyomo + CBC).
bool solve_optitype_ilp(const CompactModel& model,
                        const RefIndex& idx,
                        double beta,
                        int t_max_allele,
                        int enumerate_count,
                        bool verbose,
                        std::vector<TypingSolution>& out_solutions);

} // namespace fast_optitype
