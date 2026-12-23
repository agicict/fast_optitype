#include "ilp_solver.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <numeric>

namespace fast_optitype {

namespace {

static constexpr double EPS = 1e-9;
static constexpr double PIV_EPS = 1e-10;
static constexpr double INF_UB = 1e30;

struct LinearCut {
    // sum_a coeff[a] * x[a] >= rhs  (coeff over all N alleles in CompactModel)
    std::vector<double> coeff;
    double rhs = 0.0;
};

enum VarStat : uint8_t {
    AT_LB = 0,
    AT_UB = 1,
    BASIC = 2
};

// Bounded-variable 2-phase simplex solver:
// Maximize c^T x subject to A x = b, 0 <= x_j <= ub[j].
// Assumes initial basis `B[0..m-1]` is identity columns with `xval[i] >= 0` and `xval[i] <= ub[B[i]]`,
// and all non-basic variables start at AT_LB (0).
struct BoundedSimplex {
    int m = 0; // rows
    int n = 0; // total columns (real + slack + artificial)
    std::vector<double> T;     // m * n row-major
    std::vector<double> xval;  // m (current value of basic var B[i])
    std::vector<int> B;        // m (basic var index per row)
    std::vector<double> ub;    // n
    std::vector<VarStat> stat; // n
    std::vector<double> obj;   // n
    std::vector<double> rc;    // n

    void recompute_rc() {
        rc.assign(n, 0.0);
        for (int j = 0; j < n; ++j) rc[j] = obj[j];
        for (int i = 0; i < m; ++i) {
            double cb = obj[B[i]];
            if (std::fabs(cb) < 1e-15) continue;
            const double* row = T.data() + static_cast<size_t>(i) * n;
            for (int j = 0; j < n; ++j) {
                rc[j] -= cb * row[j];
            }
        }
        for (int i = 0; i < m; ++i) rc[B[i]] = 0.0;
    }

    double current_obj() const {
        double val = 0.0;
        for (int i = 0; i < m; ++i) val += obj[B[i]] * xval[i];
        for (int j = 0; j < n; ++j) {
            if (stat[j] == AT_UB) val += obj[j] * ub[j];
        }
        return val;
    }

    void pivot(int p, int e, bool leave_to_ub, double delta) {
        int l = B[p];
        double piv = T[static_cast<size_t>(p) * n + e];
        double inv_piv = 1.0 / piv;
        double* prow = T.data() + static_cast<size_t>(p) * n;

        // Update xval for all basic rows before modifying column e
        double sign_move = (stat[e] == AT_LB) ? 1.0 : -1.0; // dx_e = sign_move * delta
        for (int i = 0; i < m; ++i) {
            if (i == p) continue;
            double a_ie = T[static_cast<size_t>(i) * n + e];
            if (a_ie != 0.0) {
                xval[i] -= a_ie * (sign_move * delta);
                if (xval[i] < 0.0 && xval[i] > -1e-9) xval[i] = 0.0;
                if (ub[B[i]] < INF_UB && xval[i] > ub[B[i]] && xval[i] < ub[B[i]] + 1e-9) {
                    xval[i] = ub[B[i]];
                }
            }
        }
        double new_xe = (stat[e] == AT_LB) ? delta : (ub[e] - delta);
        if (new_xe < 0.0) new_xe = 0.0;
        if (ub[e] < INF_UB && new_xe > ub[e]) new_xe = ub[e];
        xval[p] = new_xe;

        // Normalize pivot row
        for (int j = 0; j < n; ++j) prow[j] *= inv_piv;
        prow[e] = 1.0;

        // Eliminate column e from other rows (sparse skip!)
        for (int i = 0; i < m; ++i) {
            if (i == p) continue;
            double* irow = T.data() + static_cast<size_t>(i) * n;
            double factor = irow[e];
            if (std::fabs(factor) < 1e-15) {
                irow[e] = 0.0;
                continue;
            }
            for (int j = 0; j < n; ++j) {
                if (prow[j] != 0.0) irow[j] -= factor * prow[j];
            }
            irow[e] = 0.0;
        }

        // Update reduced costs
        double rce = rc[e];
        for (int j = 0; j < n; ++j) {
            if (prow[j] != 0.0) rc[j] -= rce * prow[j];
        }
        rc[e] = 0.0;

        stat[l] = leave_to_ub ? AT_UB : AT_LB;
        stat[e] = BASIC;
        B[p] = e;
    }

    // Run primal bounded-variable simplex. Returns true if optimal, false if unbounded/iter limit.
    bool optimize(int active_cols) {
        recompute_rc();
        int degen_streak = 0;
        const int max_iters = std::max(5000, (m + n) * 40);

        for (int iter = 0; iter < max_iters; ++iter) {
            bool use_bland = (degen_streak >= 25);
            int enter = -1;
            double best_rc = EPS;

            if (use_bland) {
                for (int j = 0; j < active_cols; ++j) {
                    if (stat[j] == AT_LB && rc[j] > EPS) { enter = j; break; }
                    if (stat[j] == AT_UB && rc[j] < -EPS) { enter = j; break; }
                }
            } else {
                for (int j = 0; j < active_cols; ++j) {
                    if (stat[j] == AT_LB && rc[j] > best_rc) {
                        best_rc = rc[j];
                        enter = j;
                    } else if (stat[j] == AT_UB && -rc[j] > best_rc) {
                        best_rc = -rc[j];
                        enter = j;
                    }
                }
            }

            if (enter < 0) return true; // Optimal!

            bool increasing = (stat[enter] == AT_LB);
            double min_delta = ub[enter]; // bound flip limit
            int leave_row = -1;
            bool leave_to_ub = false;
            int leave_var_idx = std::numeric_limits<int>::max();

            for (int i = 0; i < m; ++i) {
                double a = T[static_cast<size_t>(i) * n + enter];
                if (std::fabs(a) < PIV_EPS) continue;
                // dx_basic = -a * dx_enter
                // If increasing (dx_enter = +delta): dx_basic = -a * delta
                // If decreasing (dx_enter = -delta): dx_basic = +a * delta
                double rate = increasing ? -a : a;
                if (rate < -PIV_EPS) {
                    // Basic var decreases toward 0
                    double d = xval[i] / (-rate);
                    if (d < 0.0) d = 0.0;
                    if (d < min_delta - 1e-11 ||
                        (std::fabs(d - min_delta) <= 1e-11 &&
                         (leave_row < 0 || (use_bland && B[i] < leave_var_idx) ||
                          (!use_bland && std::fabs(a) > std::fabs(T[static_cast<size_t>(leave_row) * n + enter]))))) {
                        min_delta = d;
                        leave_row = i;
                        leave_to_ub = false;
                        leave_var_idx = B[i];
                    }
                } else if (rate > PIV_EPS && ub[B[i]] < INF_UB) {
                    // Basic var increases toward ub[B[i]]
                    double d = (ub[B[i]] - xval[i]) / rate;
                    if (d < 0.0) d = 0.0;
                    if (d < min_delta - 1e-11 ||
                        (std::fabs(d - min_delta) <= 1e-11 &&
                         (leave_row < 0 || (use_bland && B[i] < leave_var_idx) ||
                          (!use_bland && std::fabs(a) > std::fabs(T[static_cast<size_t>(leave_row) * n + enter]))))) {
                        min_delta = d;
                        leave_row = i;
                        leave_to_ub = true;
                        leave_var_idx = B[i];
                    }
                }
            }

            if (min_delta >= INF_UB * 0.5) return false; // Unbounded

            if (leave_row < 0) {
                // Bound flip on entering variable (0 pivots!)
                double sign_move = increasing ? 1.0 : -1.0;
                for (int i = 0; i < m; ++i) {
                    double a = T[static_cast<size_t>(i) * n + enter];
                    if (a != 0.0) {
                        xval[i] -= a * (sign_move * ub[enter]);
                        if (xval[i] < 0.0 && xval[i] > -1e-9) xval[i] = 0.0;
                        if (ub[B[i]] < INF_UB && xval[i] > ub[B[i]] && xval[i] < ub[B[i]] + 1e-9) {
                            xval[i] = ub[B[i]];
                        }
                    }
                }
                stat[enter] = increasing ? AT_UB : AT_LB;
                degen_streak = 0;
            } else {
                if (min_delta < 1e-11) ++degen_streak;
                else degen_streak = 0;
                pivot(leave_row, enter, leave_to_ub, min_delta);
            }
        }
        return false;
    }
};

struct NodeLPResult {
    bool feasible = false;
    double obj = -1e100;
    std::vector<double> x_sol; // size N
};

// Evaluate exact integer objective & reads for a binary vector x (size N) and fixed k
static void eval_integer_sol(const CompactModel& model, double alpha_k,
                             const std::vector<uint8_t>& x,
                             double& out_obj, double& out_reads) {
    double reads = 0.0;
    for (size_t r = 0; r < model.read_weights.size(); ++r) {
        for (int a : model.read_alleles[r]) {
            if (x[a]) {
                reads += model.read_weights[r];
                break;
            }
        }
    }
    double pen = 0.0;
    for (size_t a = 0; a < x.size(); ++a) {
        if (x[a]) pen += model.reconst_penalty[a];
    }
    out_reads = reads;
    out_obj = alpha_k * reads - pen;
}

static bool check_cuts_satisfied(const std::vector<LinearCut>& cuts, const std::vector<uint8_t>& x) {
    for (const auto& c : cuts) {
        double lhs = 0.0;
        for (size_t a = 0; a < x.size(); ++a) {
            if (x[a]) lhs += c.coeff[a];
        }
        if (lhs < c.rhs - 1e-6) return false;
    }
    return true;
}

// Propagate fixed bounds (lb, ub in {0, 1}) and solve the reduced fixed-k LP relaxation.
static NodeLPResult solve_fixed_k_lp(const CompactModel& model,
                                     int k, int t_max, double alpha_k,
                                     const std::vector<LinearCut>& cuts,
                                     std::vector<uint8_t> lb,
                                     std::vector<uint8_t> ub) {
    NodeLPResult res;
    const int N = static_cast<int>(model.allele_ids.size());
    const int G = static_cast<int>(model.loci.size());
    const int target_total = G + k;

    // 1. Domain propagation to fixed point
    bool changed = true;
    while (changed) {
        changed = false;
        int tot_ones = 0, tot_free = 0;
        for (int a = 0; a < N; ++a) {
            if (lb[a] > ub[a]) return res;
            if (lb[a] == 1) ++tot_ones;
            else if (ub[a] == 1) ++tot_free;
        }
        int need = target_total - tot_ones;
        if (need < 0 || need > tot_free) return res;
        if (need == 0 && tot_free > 0) {
            for (int a = 0; a < N; ++a) if (lb[a] == 0 && ub[a] == 1) { ub[a] = 0; changed = true; }
            continue;
        }
        if (need == tot_free && tot_free > 0) {
            for (int a = 0; a < N; ++a) if (lb[a] == 0 && ub[a] == 1) { lb[a] = 1; changed = true; }
            continue;
        }

        // Locus bounds propagation
        std::vector<int> l_ones(G, 0), l_free(G, 0);
        for (int a = 0; a < N; ++a) {
            int g = model.allele_locus_idx[a];
            if (lb[a] == 1) ++l_ones[g];
            else if (ub[a] == 1) ++l_free[g];
        }
        int min_possible_total = 0, max_possible_total = 0;
        for (int g = 0; g < G; ++g) {
            if (l_ones[g] > t_max || l_ones[g] + l_free[g] < 1) return res;
            min_possible_total += std::max(1, l_ones[g]);
            max_possible_total += std::min(t_max, l_ones[g] + l_free[g]);
        }
        if (target_total < min_possible_total || target_total > max_possible_total) return res;

        for (int g = 0; g < G; ++g) {
            if (l_ones[g] == t_max && l_free[g] > 0) {
                for (int a = 0; a < N; ++a) {
                    if (model.allele_locus_idx[a] == g && lb[a] == 0 && ub[a] == 1) {
                        ub[a] = 0; changed = true;
                    }
                }
            } else if (l_ones[g] == 0 && l_free[g] == 1) {
                for (int a = 0; a < N; ++a) {
                    if (model.allele_locus_idx[a] == g && lb[a] == 0 && ub[a] == 1) {
                        lb[a] = 1; changed = true;
                    }
                }
            }
        }

        // Cut feasibility check
        for (const auto& c : cuts) {
            double max_lhs = 0.0;
            for (int a = 0; a < N; ++a) {
                if (c.coeff[a] > 0.0) max_lhs += c.coeff[a] * ub[a];
                else if (c.coeff[a] < 0.0) max_lhs += c.coeff[a] * lb[a];
            }
            if (max_lhs < c.rhs - 1e-6) return res;
        }
    }

    // Collect free alleles
    std::vector<int> free_alleles;
    std::vector<int> global_to_free(N, -1);
    int tot_ones = 0;
    double const_obj = 0.0;
    for (int a = 0; a < N; ++a) {
        if (lb[a] == 1) {
            ++tot_ones;
            const_obj -= model.reconst_penalty[a];
        } else if (ub[a] == 1) {
            global_to_free[a] = static_cast<int>(free_alleles.size());
            free_alleles.push_back(a);
        }
    }
    const int nf = static_cast<int>(free_alleles.size());
    const int need = target_total - tot_ones;

    // If all variables are fixed, verify directly!
    if (nf == 0) {
        if (need != 0) return res;
        if (!check_cuts_satisfied(cuts, lb)) return res;
        double obj_v = 0.0, reads_v = 0.0;
        eval_integer_sol(model, alpha_k, lb, obj_v, reads_v);
        res.feasible = true;
        res.obj = obj_v;
        res.x_sol.resize(N);
        for (int a = 0; a < N; ++a) res.x_sol[a] = static_cast<double>(lb[a]);
        return res;
    }

    // Reduce reads: covered -> const_obj; single-free-allele -> fold into obj_x; multi -> LP row
    std::vector<double> obj_x(nf, 0.0);
    for (int f = 0; f < nf; ++f) obj_x[f] = -model.reconst_penalty[free_alleles[f]];

    struct RedRead {
        double weight;
        std::vector<int> free_cols;
    };
    std::vector<RedRead> red_reads;
    red_reads.reserve(model.read_weights.size());

    for (size_t r = 0; r < model.read_weights.size(); ++r) {
        bool covered = false;
        std::vector<int> fcols;
        for (int a : model.read_alleles[r]) {
            if (lb[a] == 1) { covered = true; break; }
            if (global_to_free[a] >= 0) fcols.push_back(global_to_free[a]);
        }
        double w = alpha_k * model.read_weights[r];
        if (covered) {
            const_obj += w;
        } else if (fcols.size() == 1) {
            obj_x[fcols[0]] += w;
        } else if (fcols.size() >= 2) {
            red_reads.push_back({w, std::move(fcols)});
        }
    }
    const int nr = static_cast<int>(red_reads.size());

    // Build rows:
    // Type 0 (<=, slack basic):
    //   - nr coverage rows: y_r - sum x_f + s_r = 0
    //   - locus upper bounds (where l_ones[g] + l_free[g] > t_max): sum x_f + s = t_max - l_ones[g]
    //   - cuts with rem_rhs <= 0: -sum c_f x_f + s = -rem_rhs >= 0
    // Type 1 (>=, surplus + artificial basic):
    //   - locus lower bounds (where l_ones[g] == 0): sum x_f - s + art = 1
    //   - cuts with rem_rhs > 0: sum c_f x_f - s + art = rem_rhs
    // Type 2 (=, artificial basic):
    //   - total cardinality: sum x_f + art = need
    struct RowDef {
        int kind; // 0: <= (slack), 1: >= (surplus+art), 2: = (art)
        double rhs;
        std::vector<std::pair<int, double>> entries; // (col_idx in [0..nf+nr-1], coeff)
    };
    std::vector<RowDef> rows;
    rows.reserve(nr + 2 * G + 1 + cuts.size());

    // Coverage rows
    for (int r = 0; r < nr; ++r) {
        RowDef rd;
        rd.kind = 0;
        rd.rhs = 0.0;
        rd.entries.push_back({nf + r, 1.0});
        for (int f : red_reads[r].free_cols) rd.entries.push_back({f, -1.0});
        rows.push_back(std::move(rd));
    }

    // Locus rows
    std::vector<int> l_ones(G, 0);
    std::vector<std::vector<int>> l_free_cols(G);
    for (int a = 0; a < N; ++a) {
        int g = model.allele_locus_idx[a];
        if (lb[a] == 1) ++l_ones[g];
        else if (global_to_free[a] >= 0) l_free_cols[g].push_back(global_to_free[a]);
    }
    for (int g = 0; g < G; ++g) {
        if (l_free_cols[g].empty()) continue;
        int rem_ub = t_max - l_ones[g];
        if (rem_ub < static_cast<int>(l_free_cols[g].size())) {
            RowDef rd;
            rd.kind = 0;
            rd.rhs = static_cast<double>(rem_ub);
            for (int f : l_free_cols[g]) rd.entries.push_back({f, 1.0});
            rows.push_back(std::move(rd));
        }
        if (l_ones[g] == 0) {
            RowDef rd;
            rd.kind = 1;
            rd.rhs = 1.0;
            for (int f : l_free_cols[g]) rd.entries.push_back({f, 1.0});
            rows.push_back(std::move(rd));
        }
    }

    // Exact cardinality row: sum x_f = need
    {
        RowDef rd;
        rd.kind = 2;
        rd.rhs = static_cast<double>(need);
        for (int f = 0; f < nf; ++f) rd.entries.push_back({f, 1.0});
        rows.push_back(std::move(rd));
    }

    // Enumeration cut rows
    for (const auto& c : cuts) {
        double rem_rhs = c.rhs;
        for (int a = 0; a < N; ++a) {
            if (lb[a] == 1) rem_rhs -= c.coeff[a];
        }
        if (rem_rhs <= 0.0) {
            // Check if already trivially satisfied by all x_f in [0,1]
            double min_lhs = 0.0;
            for (int f = 0; f < nf; ++f) {
                double cf = c.coeff[free_alleles[f]];
                if (cf < 0.0) min_lhs += cf;
            }
            if (min_lhs >= rem_rhs - 1e-9) continue; // always satisfied!
            RowDef rd;
            rd.kind = 0;
            rd.rhs = -rem_rhs;
            for (int f = 0; f < nf; ++f) {
                double cf = c.coeff[free_alleles[f]];
                if (cf != 0.0) rd.entries.push_back({f, -cf});
            }
            rows.push_back(std::move(rd));
        } else {
            RowDef rd;
            rd.kind = 1;
            rd.rhs = rem_rhs;
            for (int f = 0; f < nf; ++f) {
                double cf = c.coeff[free_alleles[f]];
                if (cf != 0.0) rd.entries.push_back({f, cf});
            }
            rows.push_back(std::move(rd));
        }
    }

    const int m = static_cast<int>(rows.size());
    int n_slacks = 0, n_arts = 0;
    for (const auto& rd : rows) {
        if (rd.kind == 0) ++n_slacks;
        else if (rd.kind == 1) { ++n_slacks; ++n_arts; }
        else ++n_arts;
    }

    const int col_slack_start = nf + nr;
    const int col_art_start = col_slack_start + n_slacks;
    const int n_total = col_art_start + n_arts;

    BoundedSimplex lp;
    lp.m = m;
    lp.n = n_total;
    lp.T.assign(static_cast<size_t>(m) * n_total, 0.0);
    lp.xval.assign(m, 0.0);
    lp.B.assign(m, 0);
    lp.ub.assign(n_total, INF_UB);
    lp.stat.assign(n_total, AT_LB);
    lp.obj.assign(n_total, 0.0);

    for (int j = 0; j < nf + nr; ++j) lp.ub[j] = 1.0;

    int cur_slack = col_slack_start;
    int cur_art = col_art_start;
    for (int i = 0; i < m; ++i) {
        double* row = lp.T.data() + static_cast<size_t>(i) * n_total;
        for (const auto& e : rows[i].entries) row[e.first] += e.second;
        lp.xval[i] = rows[i].rhs;
        if (rows[i].kind == 0) {
            row[cur_slack] = 1.0;
            lp.B[i] = cur_slack;
            lp.stat[cur_slack] = BASIC;
            ++cur_slack;
        } else if (rows[i].kind == 1) {
            row[cur_slack] = -1.0;
            ++cur_slack;
            row[cur_art] = 1.0;
            lp.B[i] = cur_art;
            lp.stat[cur_art] = BASIC;
            ++cur_art;
        } else {
            row[cur_art] = 1.0;
            lp.B[i] = cur_art;
            lp.stat[cur_art] = BASIC;
            ++cur_art;
        }
    }

    // Phase 1: minimize sum of artificials (maximize -sum(art))
    if (n_arts > 0) {
        std::fill(lp.obj.begin(), lp.obj.end(), 0.0);
        for (int a = col_art_start; a < n_total; ++a) lp.obj[a] = -1.0;
        if (!lp.optimize(n_total)) return res;
        if (lp.current_obj() < -1e-6) return res; // Infeasible!

        // Drive any zero-valued artificials out of basis
        for (int i = 0; i < m; ++i) {
            if (lp.B[i] >= col_art_start) {
                const double* row = lp.T.data() + static_cast<size_t>(i) * n_total;
                int pivot_col = -1;
                double best_abs = 1e-8;
                for (int j = 0; j < col_art_start; ++j) {
                    if (lp.stat[j] != BASIC && std::fabs(row[j]) > best_abs) {
                        best_abs = std::fabs(row[j]);
                        pivot_col = j;
                    }
                }
                if (pivot_col >= 0) {
                    lp.pivot(i, pivot_col, false, 0.0);
                }
            }
        }
    }

    // Phase 2: original objective over non-artificial columns [0..col_art_start-1]
    std::fill(lp.obj.begin(), lp.obj.end(), 0.0);
    for (int f = 0; f < nf; ++f) lp.obj[f] = obj_x[f];
    for (int r = 0; r < nr; ++r) lp.obj[nf + r] = red_reads[r].weight;
    // Any remaining artificial stuck at 0 in a redundant row gets 0 objective (cannot move)
    if (!lp.optimize(col_art_start)) return res;

    // Extract x solution
    res.feasible = true;
    res.obj = const_obj + lp.current_obj();
    res.x_sol.assign(N, 0.0);
    for (int a = 0; a < N; ++a) res.x_sol[a] = static_cast<double>(lb[a]);
    for (int f = 0; f < nf; ++f) {
        if (lp.stat[f] == AT_UB) res.x_sol[free_alleles[f]] = 1.0;
        else if (lp.stat[f] == AT_LB) res.x_sol[free_alleles[f]] = 0.0;
    }
    for (int i = 0; i < m; ++i) {
        int b = lp.B[i];
        if (b < nf) res.x_sol[free_alleles[b]] = lp.xval[i];
    }
    return res;
}

// Fast greedy + 1-swap heuristic for fixed k to get a strong initial incumbent
static void heuristic_fixed_k(const CompactModel& model,
                              int k, int t_max, double alpha_k,
                              const std::vector<LinearCut>& cuts,
                              double& best_obj,
                              std::vector<uint8_t>& best_x) {
    const int N = static_cast<int>(model.allele_ids.size());
    const int G = static_cast<int>(model.loci.size());
    std::vector<std::vector<int>> locus_alleles(G);
    for (int a = 0; a < N; ++a) locus_alleles[model.allele_locus_idx[a]].push_back(a);

    // Check feasibility of k
    int max_k = 0;
    for (int g = 0; g < G; ++g) max_k += std::min(t_max, static_cast<int>(locus_alleles[g].size())) - 1;
    if (k < 0 || k > max_k) return;

    std::vector<uint8_t> x(N, 0);
    std::vector<int> cov_cnt(model.read_weights.size(), 0);
    std::vector<int> l_cnt(G, 0);

    // Pick best 1 allele per locus first
    for (int g = 0; g < G; ++g) {
        int best_a = locus_alleles[g][0];
        double best_gain = -1e100;
        for (int a : locus_alleles[g]) {
            double gain = -model.reconst_penalty[a];
            for (int r : model.allele_reads[a]) {
                if (cov_cnt[r] == 0) gain += alpha_k * model.read_weights[r];
            }
            if (gain > best_gain) { best_gain = gain; best_a = a; }
        }
        x[best_a] = 1;
        l_cnt[g] = 1;
        for (int r : model.allele_reads[best_a]) ++cov_cnt[r];
    }

    // Add k additional alleles greedily respecting t_max
    for (int step = 0; step < k; ++step) {
        int best_a = -1;
        double best_gain = -1e100;
        for (int a = 0; a < N; ++a) {
            if (x[a]) continue;
            int g = model.allele_locus_idx[a];
            if (l_cnt[g] >= t_max) continue;
            double gain = -model.reconst_penalty[a];
            for (int r : model.allele_reads[a]) {
                if (cov_cnt[r] == 0) gain += alpha_k * model.read_weights[r];
            }
            if (gain > best_gain) { best_gain = gain; best_a = a; }
        }
        if (best_a < 0) return;
        x[best_a] = 1;
        ++l_cnt[model.allele_locus_idx[best_a]];
        for (int r : model.allele_reads[best_a]) ++cov_cnt[r];
    }

    // 1-swap local search (same locus or across loci maintaining sum=G+k and 1<=l_cnt<=t_max)
    double cur_obj = 0.0, cur_reads = 0.0;
    eval_integer_sol(model, alpha_k, x, cur_obj, cur_reads);
    for (int pass = 0; pass < 10; ++pass) {
        bool improved = false;
        for (int a_out = 0; a_out < N; ++a_out) {
            if (!x[a_out]) continue;
            int g_out = model.allele_locus_idx[a_out];
            // Temporarily remove a_out
            x[a_out] = 0;
            --l_cnt[g_out];
            double loss = -model.reconst_penalty[a_out];
            for (int r : model.allele_reads[a_out]) {
                if (--cov_cnt[r] == 0) loss += alpha_k * model.read_weights[r];
            }

            int best_in = a_out;
            double best_gain = loss;
            for (int a_in = 0; a_in < N; ++a_in) {
                if (x[a_in] || a_in == a_out) continue;
                int g_in = model.allele_locus_idx[a_in];
                if (l_cnt[g_out] == 0 && g_in != g_out) continue; // must stay >= 1 in g_out
                if (l_cnt[g_in] >= t_max) continue;
                double gain = -model.reconst_penalty[a_in];
                for (int r : model.allele_reads[a_in]) {
                    if (cov_cnt[r] == 0) gain += alpha_k * model.read_weights[r];
                }
                if (gain > best_gain + 1e-9) {
                    best_gain = gain;
                    best_in = a_in;
                }
            }
            x[best_in] = 1;
            ++l_cnt[model.allele_locus_idx[best_in]];
            for (int r : model.allele_reads[best_in]) ++cov_cnt[r];
            if (best_in != a_out) {
                cur_obj += (best_gain - loss);
                improved = true;
            }
        }
        if (!improved) break;
    }

    if (check_cuts_satisfied(cuts, x)) {
        eval_integer_sol(model, alpha_k, x, cur_obj, cur_reads);
        if (cur_obj > best_obj + 1e-9) {
            best_obj = cur_obj;
            best_x = x;
        }
    }
}

// Branch-and-Bound for fixed k with global incumbent `best_obj`
static void solve_bnb_fixed_k(const CompactModel& model,
                              int k, int t_max, double alpha_k,
                              const std::vector<LinearCut>& cuts,
                              double& best_obj,
                              std::vector<uint8_t>& best_x,
                              int& nodes_explored) {
    const int N = static_cast<int>(model.allele_ids.size());

    struct BnBNode {
        std::vector<uint8_t> lb;
        std::vector<uint8_t> ub;
        double parent_ub;
    };

    // Depth-first / best-first stack
    std::vector<BnBNode> stack;
    stack.push_back({std::vector<uint8_t>(N, 0), std::vector<uint8_t>(N, 1), 1e100});

    while (!stack.empty()) {
        BnBNode node = std::move(stack.back());
        stack.pop_back();
        if (node.parent_ub <= best_obj + 1e-7) continue;

        ++nodes_explored;
        NodeLPResult lpr = solve_fixed_k_lp(model, k, t_max, alpha_k, cuts, node.lb, node.ub);
        if (!lpr.feasible || lpr.obj <= best_obj + 1e-7) continue;

        // Check integrality of x_sol
        int branch_var = -1;
        double best_frac = 0.0;
        for (int a = 0; a < N; ++a) {
            double v = lpr.x_sol[a];
            double frac = std::min(v, 1.0 - v);
            if (frac > 1e-6) {
                // Prefer closest to 0.5
                if (frac > best_frac) {
                    best_frac = frac;
                    branch_var = a;
                }
            }
        }

        if (branch_var < 0) {
            // Integer feasible! Verify exact objective & cuts
            std::vector<uint8_t> x_int(N, 0);
            for (int a = 0; a < N; ++a) x_int[a] = (lpr.x_sol[a] >= 0.5) ? 1 : 0;
            if (check_cuts_satisfied(cuts, x_int)) {
                double exact_obj = 0.0, exact_reads = 0.0;
                eval_integer_sol(model, alpha_k, x_int, exact_obj, exact_reads);
                if (exact_obj > best_obj + 1e-9) {
                    best_obj = exact_obj;
                    best_x = std::move(x_int);
                }
            }
            continue;
        }

        // Branch on branch_var: push 0-child first, 1-child second (explore 1-child first!)
        BnBNode c0{node.lb, node.ub, lpr.obj};
        c0.ub[branch_var] = 0;
        BnBNode c1{node.lb, node.ub, lpr.obj};
        c1.lb[branch_var] = 1;

        if (lpr.x_sol[branch_var] >= 0.5) {
            stack.push_back(std::move(c0));
            stack.push_back(std::move(c1));
        } else {
            stack.push_back(std::move(c1));
            stack.push_back(std::move(c0));
        }
    }
}

// Build exact OptiType 1.3.1 model.py enumeration no-good cut (lines 155-172)
static LinearCut build_enumeration_cut(const CompactModel& model,
                                       const RefIndex& idx,
                                       const std::vector<uint8_t>& x_sol) {
    const int N = static_cast<int>(model.allele_ids.size());
    LinearCut cut;
    cut.coeff.assign(N, 0.0);
    cut.rhs = 1.0;

    std::vector<uint8_t> in_indices(N, 0);
    std::vector<uint8_t> encountered_4digit(model.four_digit_names.size(), 0);

    for (int j = 0; j < N; ++j) {
        char loc = idx.alleles[model.allele_ids[j]].locus;
        if (loc == 'H' || loc == 'J' || loc == 'G') {
            in_indices[j] = 1;
            continue;
        }
        if (x_sol[j]) {
            int f4 = model.allele_4digit_idx[j];
            if (encountered_4digit[f4]) continue;
            encountered_4digit[f4] = 1;
            // expr += (1.0 - (x[j] + sum_{i in group(f4), x_sol[i]==0} x[i]))
            cut.rhs -= 1.0;
            cut.coeff[j] -= 1.0;
            for (int i_al : model.groups_4digit[f4]) {
                if (!x_sol[i_al]) {
                    cut.coeff[i_al] -= 1.0;
                }
                in_indices[i_al] = 1;
            }
        }
    }
    for (int j = 0; j < N; ++j) {
        if (!in_indices[j]) {
            cut.coeff[j] += 1.0;
        }
    }
    return cut;
}

} // anonymous namespace

bool solve_optitype_ilp(const CompactModel& model,
                        const RefIndex& idx,
                        double beta,
                        int t_max_allele,
                        int enumerate_count,
                        bool verbose,
                        std::vector<TypingSolution>& out_solutions) {
    out_solutions.clear();
    const int N = static_cast<int>(model.allele_ids.size());
    const int G = static_cast<int>(model.loci.size());
    if (N == 0 || G == 0) return false;

    std::vector<int> locus_sizes(G, 0);
    for (int a = 0; a < N; ++a) ++locus_sizes[model.allele_locus_idx[a]];
    int max_k = 0;
    for (int g = 0; g < G; ++g) {
        if (locus_sizes[g] < 1) return false;
        max_k += std::min(t_max_allele, locus_sizes[g]) - 1;
    }

    std::vector<LinearCut> cuts;
    cuts.reserve(enumerate_count);

    for (int e = 0; e < enumerate_count; ++e) {
        double best_obj = -1e100;
        std::vector<uint8_t> best_x;

        // 1. Run fast heuristic across all k to get strong global incumbent immediately!
        std::vector<std::pair<double, int>> k_order;
        for (int k = max_k; k >= 0; --k) {
            double alpha_k = 1.0 - beta * static_cast<double>(k);
            double prev_best = best_obj;
            heuristic_fixed_k(model, k, t_max_allele, alpha_k, cuts, best_obj, best_x);
            k_order.push_back({(best_obj > prev_best ? best_obj : -1e90), k});
        }
        // Sort k so most promising k values are proved optimal first (tightening global bound!)
        std::sort(k_order.begin(), k_order.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first > b.first;
            return a.second > b.second;
        });

        // 2. Exact Branch-and-Bound across all k = 0..max_k
        int total_nodes = 0;
        for (const auto& kv : k_order) {
            int k = kv.second;
            double alpha_k = 1.0 - beta * static_cast<double>(k);
            solve_bnb_fixed_k(model, k, t_max_allele, alpha_k, cuts, best_obj, best_x, total_nodes);
        }

        if (best_x.empty()) {
            if (e == 0) {
                std::cerr << "Optimal solution hasn't been obtained. This is a terminal problem.\n";
                return false;
            }
            break; // No more feasible enumerations
        }

        // Compute exact reads & objective matching OptiType 1.3.1
        int sel_count = 0;
        for (int a = 0; a < N; ++a) if (best_x[a]) ++sel_count;
        int k_opt = sel_count - G;
        double alpha_opt = 1.0 - beta * static_cast<double>(k_opt);
        double exact_obj = 0.0, exact_reads = 0.0;
        eval_integer_sol(model, alpha_opt, best_x, exact_obj, exact_reads);

        if (verbose) {
            std::cout << "ILP enum " << e << ": obj=" << exact_obj
                      << " reads=" << exact_reads << " hetero=" << k_opt
                      << " bnb_nodes=" << total_nodes << "\n";
        }

        TypingSolution sol;
        sol.nof_reads = exact_reads;
        sol.objective = exact_obj;
        std::vector<int32_t> loc_A, loc_B, loc_C;
        for (int a = 0; a < N; ++a) {
            if (!best_x[a]) continue;
            sol.selected_local.push_back(a);
            uint16_t gid = model.allele_ids[a];
            sol.selected_alleles.push_back(gid);
            char loc = idx.alleles[gid].locus;
            if (loc == 'A') loc_A.push_back(gid);
            else if (loc == 'B') loc_B.push_back(gid);
            else if (loc == 'C') loc_C.push_back(gid);
        }
        auto assign_pair = [](const std::vector<int32_t>& v, int32_t& x1, int32_t& x2) {
            if (v.size() == 1) { x1 = v[0]; x2 = v[0]; }
            else if (v.size() >= 2) { x1 = v[0]; x2 = v[1]; }
        };
        assign_pair(loc_A, sol.A1, sol.A2);
        assign_pair(loc_B, sol.B1, sol.B2);
        assign_pair(loc_C, sol.C1, sol.C2);

        out_solutions.push_back(std::move(sol));

        // Add enumeration cut for next solution
        if (e + 1 < enumerate_count) {
            cuts.push_back(build_enumeration_cut(model, idx, best_x));
        }
    }

    return !out_solutions.empty();
}

} // namespace fast_optitype
