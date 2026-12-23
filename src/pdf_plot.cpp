#include "pdf_plot.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <unordered_map>
#include <zlib.h>

namespace fast_optitype {

std::vector<AlleleCoverage> calculate_coverage_matrices(
    const PairingState& pairing,
    const RefIndex& idx,
    const TypingSolution& top_solution) {

    // Extract unique non-null alleles from [A1, A2, B1, B2, C1, C2] (matching OptiTypePipeline.py)
    std::vector<uint16_t> alleles_to_plot;
    int32_t raw_six[6] = {
        top_solution.A1, top_solution.A2,
        top_solution.B1, top_solution.B2,
        top_solution.C1, top_solution.C2
    };
    for (int i = 0; i < 6; ++i) {
        if (raw_six[i] < 0) continue;
        uint16_t aid = static_cast<uint16_t>(raw_six[i]);
        if (std::find(alleles_to_plot.begin(), alleles_to_plot.end(), aid) == alleles_to_plot.end()) {
            alleles_to_plot.push_back(aid);
        }
    }

    const size_t n_plot = alleles_to_plot.size();
    if (n_plot == 0) return {};

    // Map global allele_id -> plot index [0..n_plot-1]
    std::vector<int> aid_to_pidx(idx.alleles.size(), -1);
    for (size_t i = 0; i < n_plot; ++i) aid_to_pidx[alleles_to_plot[i]] = static_cast<int>(i);

    // Compute per-read hit_counts across alleles_to_plot (matching hlatyper.py calculate_coverage!)
    // For single-end: hit_count = number of alleles_to_plot hit by read.
    // For paired-end:
    //   - paired (type 1): hit_count = number of active (intersection) alleles_to_plot hit
    //   - unpaired (type 2): hit_count = number of alleles_to_plot hit
    //   - discordant (type 3): pairing = bin_m = b_1 + b_2 -> hit_count = |(A1 U A2) ∩ alleles_to_plot|!
    std::vector<int> r1_hit_cnt(pairing.r1.reads.size(), 0);
    std::vector<int> r2_hit_cnt(pairing.r2.reads.size(), 0);
    int max_ambiguity = 1;

    if (!pairing.is_paired_mode) {
        for (size_t i = 0; i < pairing.r1.reads.size(); ++i) {
            const auto& r = pairing.r1.reads[i];
            int hc = 0;
            for (uint32_t k = 0; k < r.hit_count; ++k) {
                if (aid_to_pidx[pairing.r1.hits[r.hit_offset + k].allele_id] >= 0) ++hc;
            }
            r1_hit_cnt[i] = hc;
            if (hc > max_ambiguity) max_ambiguity = hc;
        }
    } else {
        // Need discordant mate union counts for type 3 reads
        std::unordered_map<std::string, uint8_t> disc_mask;
        for (size_t i = 0; i < pairing.r1.reads.size(); ++i) {
            if (pairing.r1_pair_type[i] == 3) {
                uint8_t mask = 0;
                const auto& r = pairing.r1.reads[i];
                for (uint32_t k = 0; k < r.hit_count; ++k) {
                    int pi = aid_to_pidx[pairing.r1.hits[r.hit_offset + k].allele_id];
                    if (pi >= 0) mask |= static_cast<uint8_t>(1u << pi);
                }
                disc_mask[r.qname] |= mask;
            }
        }
        for (size_t i = 0; i < pairing.r2.reads.size(); ++i) {
            if (pairing.r2_pair_type[i] == 3) {
                uint8_t mask = 0;
                const auto& r = pairing.r2.reads[i];
                for (uint32_t k = 0; k < r.hit_count; ++k) {
                    int pi = aid_to_pidx[pairing.r2.hits[r.hit_offset + k].allele_id];
                    if (pi >= 0) mask |= static_cast<uint8_t>(1u << pi);
                }
                disc_mask[r.qname] |= mask;
            }
        }

        auto fill_counts = [&](const AlignResult& ar,
                               const std::vector<uint8_t>& ptypes,
                               const std::vector<uint8_t>& hactive,
                               std::vector<int>& out_hc) {
            for (size_t i = 0; i < ar.reads.size(); ++i) {
                int hc = 0;
                if (ptypes[i] == 3) {
                    hc = __builtin_popcount(static_cast<unsigned>(disc_mask[ar.reads[i].qname]));
                } else {
                    const auto& r = ar.reads[i];
                    for (uint32_t k = 0; k < r.hit_count; ++k) {
                        uint32_t hi = r.hit_offset + k;
                        if (hactive[hi] && aid_to_pidx[ar.hits[hi].allele_id] >= 0) ++hc;
                    }
                }
                out_hc[i] = hc;
                if (hc > max_ambiguity) max_ambiguity = hc;
            }
        };
        fill_counts(pairing.r1, pairing.r1_pair_type, pairing.r1_hit_active, r1_hit_cnt);
        fill_counts(pairing.r2, pairing.r2_pair_type, pairing.r2_hit_active, r2_hit_cnt);
    }

    // Initialize coverage matrices
    std::vector<AlleleCoverage> mats(n_plot);
    for (size_t pi = 0; pi < n_plot; ++pi) {
        mats[pi].allele_id = alleles_to_plot[pi];
        mats[pi].max_ambiguity = max_ambiguity;
        int slen = idx.alleles[alleles_to_plot[pi]].feature_len;
        if (slen <= 0) slen = idx.alleles[alleles_to_plot[pi]].seq_len;
        mats[pi].seq_length = slen;
        mats[pi].counts.assign(static_cast<size_t>(2) * 3 * max_ambiguity * slen, 0);
    }

    auto accumulate_end = [&](const AlignResult& ar,
                              const std::vector<uint8_t>& ptypes,
                              const std::vector<uint8_t>& hactive,
                              const std::vector<int>& hcnts) {
        for (size_t i = 0; i < ar.reads.size(); ++i) {
            int hc = hcnts[i];
            if (hc <= 0) continue;
            const auto& r = ar.reads[i];
            int mis = (r.mismatches > 0) ? 1 : 0;
            int p_idx = static_cast<int>(ptypes[i]) - 1; // 0=paired, 1=unpaired, 2=mispaired
            if (p_idx < 0 || p_idx > 2) continue;
            int amb_idx = hc - 1;
            int rlen = r.read_len;

            for (uint32_t k = 0; k < r.hit_count; ++k) {
                uint32_t hi = r.hit_offset + k;
                if (!hactive[hi]) continue; // skip non-intersection hits of paired reads!
                int pi = aid_to_pidx[ar.hits[hi].allele_id];
                if (pi < 0) continue;
                int start = static_cast<int>(ar.hits[hi].pos_1based) - 1;
                int end = std::min(mats[pi].seq_length, start + rlen);
                if (start < 0) start = 0;
                if (start >= end) continue;
                int* base = &mats[pi].at(mis, p_idx, amb_idx, 0);
                for (int p = start; p < end; ++p) ++base[p];
            }
        }
    };

    accumulate_end(pairing.r1, pairing.r1_pair_type, pairing.r1_hit_active, r1_hit_cnt);
    if (pairing.is_paired_mode) {
        accumulate_end(pairing.r2, pairing.r2_pair_type, pairing.r2_hit_active, r2_hit_cnt);
    }

    // Sort by allele type_str (matching hlatyper.py plot_coverage allele_sorter)
    std::sort(mats.begin(), mats.end(), [&](const AlleleCoverage& a, const AlleleCoverage& b) {
        return idx.alleles[a.allele_id].type_str < idx.alleles[b.allele_id].type_str;
    });
    return mats;
}

// ============================================================================
// Pure C++ Vector PDF 1.4 Renderer (matching OptiType 1.3.1 plot_coverage)
// ============================================================================

static std::string pdf_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        if (c == '(' || c == ')' || c == '\\') out.push_back('\\');
        out.push_back(c);
    }
    return out;
}

static std::string fmt_f(double v) {
    char buf[48];
    snprintf(buf, sizeof(buf), "%.2f", v);
    return buf;
}

static inline void append_f2(std::string& out, double v) {
    if (v < 0.0) { out.push_back('-'); v = -v; }
    long long scaled = static_cast<long long>(v * 100.0 + 0.5);
    long long ip = scaled / 100;
    int fp = static_cast<int>(scaled % 100);
    char tmp[32];
    int n = 0;
    if (ip == 0) {
        tmp[n++] = '0';
    } else {
        while (ip > 0) { tmp[n++] = static_cast<char>('0' + (ip % 10)); ip /= 10; }
        for (int a = 0, b = n - 1; a < b; ++a, --b) std::swap(tmp[a], tmp[b]);
    }
    tmp[n++] = '.';
    tmp[n++] = static_cast<char>('0' + (fp / 10));
    tmp[n++] = static_cast<char>('0' + (fp % 10));
    out.append(tmp, static_cast<size_t>(n));
}

bool write_coverage_pdf(const std::string& pdf_path,
                        const std::vector<AlleleCoverage>& cov_mats,
                        const RefIndex& idx) {
    if (cov_mats.empty()) return false;

    // Count distinct loci
    std::vector<char> unique_loci;
    for (const auto& cm : cov_mats) {
        char loc = idx.alleles[cm.allele_id].locus;
        if (std::find(unique_loci.begin(), unique_loci.end(), loc) == unique_loci.end()) {
            unique_loci.push_back(loc);
        }
    }
    const int n_loci = static_cast<int>(unique_loci.size());
    const int columns = 2;
    const int subplot_rows = 3 * n_loci + 1;

    // Exact OptiType figure dimensions: box_size = (7, 1) inches -> 72 pt/in
    const double page_w = 7.0 * columns * 72.0;          // 1008 pt
    const double page_h = 1.0 * subplot_rows * 72.0;     // 720 pt for 3 loci

    // Exact OptiType 12 area colors (RGB in [0, 1])
    static const double AREA_COLORS[12][3] = {
        {0.26, 0.76, 0.26}, // 0: perfect, paired, unique
        {0.40, 0.84, 0.40}, // 1: perfect, paired, shared
        {0.99, 0.75, 0.20}, // 2: perfect, unpaired, unique
        {0.99, 0.75, 0.20}, // 3: perfect, mispaired, unique
        {0.99, 0.85, 0.35}, // 4: perfect, unpaired, shared
        {0.99, 0.85, 0.35}, // 5: perfect, mispaired, shared
        {0.99, 0.23, 0.23}, // 6: mismatch, paired, unique
        {0.99, 0.49, 0.49}, // 7: mismatch, paired, shared
        {0.14, 0.55, 0.72}, // 8: mismatch, unpaired, unique
        {0.14, 0.55, 0.72}, // 9: mismatch, mispaired, unique
        {0.33, 0.70, 0.88}, // 10: mismatch, unpaired, shared
        {0.33, 0.70, 0.88}  // 11: mismatch, mispaired, shared
    };

    std::ostringstream cs;
    // White page background
    cs << "1 1 1 rg 0 0 " << fmt_f(page_w) << " " << fmt_f(page_h) << " re f\n";

    // Layout geometry (tight_layout equivalent in points)
    const double margin_l = 42.0;
    const double margin_r = 16.0;
    const double margin_t = 16.0;
    const double margin_b = 14.0;
    const double legend_h = 56.0;
    const double col_gap = 40.0;
    const double row_gap = 28.0;

    const double panel_w = (page_w - margin_l - margin_r - col_gap) / 2.0;
    const double avail_h = page_h - margin_t - margin_b - legend_h - row_gap * n_loci;
    const double panel_h = avail_h / std::max(1, n_loci);

    char prev_locus = 0;
    int i_locus = -1;
    int i_allele_in_locus = 0;

    for (const auto& cm : cov_mats) {
        const auto& meta = idx.alleles[cm.allele_id];
        if (prev_locus != meta.locus) {
            ++i_locus;
            i_allele_in_locus = 0;
            prev_locus = meta.locus;
        } else {
            i_allele_in_locus = 1;
        }

        // Panel bounding box in PDF coords (origin bottom-left)
        const double px0 = margin_l + i_allele_in_locus * (panel_w + col_gap);
        const double py1 = page_h - margin_t - i_locus * (panel_h + row_gap);
        const double py0 = py1 - panel_h;
        const int seq_len = cm.seq_length;
        const int Npts = seq_len + 2; // zero padded at 0 and seq_len+1

        // Compute the 12 stacked series matching plot_coverage()
        std::vector<double> shared_w(cm.max_ambiguity, 0.0);
        for (int a = 1; a < cm.max_ambiguity; ++a) shared_w[a] = 1.0 / (a + 1.0);

        // cum[s][x] = cumulative height after adding series s (s = 0..11)
        std::vector<std::vector<double>> cum(12, std::vector<double>(Npts, 0.0));
        double max_y = 1.0;

        for (int x = 0; x < Npts; ++x) {
            double vals[12] = {0.0};
            if (x >= 1 && x <= seq_len) {
                int p = x - 1;
                vals[0] = cm.at(0, 0, 0, p) + 0.001;
                vals[2] = cm.at(0, 1, 0, p);
                vals[3] = cm.at(0, 2, 0, p);
                vals[6] = cm.at(1, 0, 0, p);
                vals[8] = cm.at(1, 1, 0, p);
                vals[9] = cm.at(1, 2, 0, p);

                double s00 = 0, s01 = 0, s02 = 0, s10 = 0, s11 = 0, s12 = 0;
                for (int a = 1; a < cm.max_ambiguity; ++a) {
                    double w = shared_w[a];
                    s00 += w * cm.at(0, 0, a, p);
                    s01 += w * cm.at(0, 1, a, p);
                    s02 += w * cm.at(0, 2, a, p);
                    s10 += w * cm.at(1, 0, a, p);
                    s11 += w * cm.at(1, 1, a, p);
                    s12 += w * cm.at(1, 2, a, p);
                }
                vals[1] = s00;
                vals[4] = s01;
                vals[5] = s02;
                vals[7] = s10;
                vals[10] = s11;
                vals[11] = s12;
            } else {
                vals[0] = 0.001;
            }
            double acc = 0.0;
            for (int s = 0; s < 12; ++s) {
                acc += vals[s];
                cum[s][x] = acc;
            }
            if (acc > max_y) max_y = acc;
        }

        // Exact OptiType log axis limits: match matplotlib's linear y2 autoscale (rounds up to nice major tick)
        // before set_yscale('log') and set_ylim(bottom=0.5).
        const double y_min = 0.5;
        auto nice_ceil_linear = [](double v) -> double {
            if (v <= 10.0) return 10.0;
            double mag = std::pow(10.0, std::floor(std::log10(v)));
            double step = (v / mag <= 2.0) ? (mag * 0.2) : (v / mag <= 5.0) ? (mag * 0.5) : mag;
            return std::ceil(v / step) * step;
        };
        const double y_max = nice_ceil_linear(std::max(2.0, max_y));
        const double log_min = std::log10(y_min);
        const double log_max = std::log10(y_max);
        const double log_span = std::max(1e-6, log_max - log_min);

        auto map_x = [&](double xv) -> double {
            return px0 + (xv / static_cast<double>(seq_len)) * panel_w;
        };
        auto map_y = [&](double yv) -> double {
            double lv = std::log10(std::max(yv, y_min * 0.5));
            double frac = (lv - log_min) / log_span;
            if (frac < 0.0) frac = 0.0;
            if (frac > 1.0) frac = 1.0;
            return py0 + frac * panel_h;
        };

        // Clip interior of panel
        cs << "q " << fmt_f(px0) << " " << fmt_f(py0) << " " << fmt_f(panel_w) << " " << fmt_f(panel_h) << " re W n\n";

        // 1. Exon shading (facecolor='black', alpha=0.1 on white => rgb 0.90, 0.90, 0.90)
        cs << "0.90 0.90 0.90 rg\n";
        for (uint16_t ei = 0; ei < meta.exon_count; ++ei) {
            const auto& es = idx.exon_spans[meta.exon_offset + ei];
            double ex0 = map_x(es.start);
            double ex1 = map_x(es.start + es.length);
            cs << fmt_f(ex0) << " " << fmt_f(py0) << " " << fmt_f(ex1 - ex0) << " " << fmt_f(panel_h) << " re f\n";
        }

        // 2. Stacked area polygons (draw bottom-to-top for every non-empty band)
        for (int s = 0; s < 12; ++s) {
            // Check if series s has any visible area above y_min
            bool visible = false;
            for (int x = 0; x < Npts; ++x) {
                double lo = (s == 0) ? 0.0 : cum[s - 1][x];
                double hi = cum[s][x];
                if (hi > lo + 1e-6 && hi > y_min) { visible = true; break; }
            }
            if (!visible) continue;

            // Simplify top & bottom curves by skipping collinear horizontal runs
            std::vector<std::pair<int, double>> top_pts, bot_pts;
            top_pts.reserve(Npts);
            bot_pts.reserve(Npts);
            for (int x = 0; x < Npts; ++x) {
                double hi = map_y(cum[s][x]);
                if (top_pts.size() >= 2 &&
                    std::fabs(top_pts.back().second - hi) < 0.05 &&
                    std::fabs(top_pts[top_pts.size() - 2].second - hi) < 0.05) {
                    top_pts.back().first = x;
                } else {
                    top_pts.emplace_back(x, hi);
                }
                double lo = (s == 0) ? py0 : map_y(cum[s - 1][x]);
                if (bot_pts.size() >= 2 &&
                    std::fabs(bot_pts.back().second - lo) < 0.05 &&
                    std::fabs(bot_pts[bot_pts.size() - 2].second - lo) < 0.05) {
                    bot_pts.back().first = x;
                } else {
                    bot_pts.emplace_back(x, lo);
                }
            }

            std::string pbuf;
            pbuf.reserve((top_pts.size() + bot_pts.size()) * 16 + 64);
            append_f2(pbuf, AREA_COLORS[s][0]); pbuf.push_back(' ');
            append_f2(pbuf, AREA_COLORS[s][1]); pbuf.push_back(' ');
            append_f2(pbuf, AREA_COLORS[s][2]); pbuf.append(" rg\n");
            append_f2(pbuf, map_x(top_pts[0].first)); pbuf.push_back(' ');
            append_f2(pbuf, top_pts[0].second); pbuf.append(" m\n");
            for (size_t i = 1; i < top_pts.size(); ++i) {
                append_f2(pbuf, map_x(top_pts[i].first)); pbuf.push_back(' ');
                append_f2(pbuf, top_pts[i].second); pbuf.append(" l\n");
            }
            for (size_t i = bot_pts.size(); i > 0; --i) {
                append_f2(pbuf, map_x(bot_pts[i - 1].first)); pbuf.push_back(' ');
                append_f2(pbuf, bot_pts[i - 1].second); pbuf.append(" l\n");
            }
            pbuf.append("h f\n");
            cs << pbuf;
        }

        // End clip
        cs << "Q\n";

        // 3. Panel axes border (black, 0.8 pt)
        cs << "0 0 0 RG 0 0 0 rg 0.8 w "
           << fmt_f(px0) << " " << fmt_f(py0) << " " << fmt_f(panel_w) << " " << fmt_f(panel_h) << " re S\n";

        // 4. X-axis ticks & labels
        int x_step = (seq_len > 800) ? 200 : 100;
        for (int xv = 0; xv <= seq_len; xv += x_step) {
            double tx = map_x(xv);
            cs << fmt_f(tx) << " " << fmt_f(py0) << " m " << fmt_f(tx) << " " << fmt_f(py0 - 3.5) << " l S\n";
            std::string lbl = std::to_string(xv);
            double approx_w = lbl.size() * 5.2;
            cs << "BT /F1 9 Tf " << fmt_f(tx - approx_w * 0.5) << " " << fmt_f(py0 - 13.0) << " Td (" << lbl << ") Tj ET\n";
        }

        // 5. Log Y-axis major & minor ticks (10^0, 10^1, 10^2, ...)
        int max_pow = static_cast<int>(std::floor(log_max));
        for (int p = 0; p <= max_pow; ++p) {
            double val = std::pow(10.0, p);
            double ty = map_y(val);
            // Major tick on left (matching matplotlib tick_params)
            cs << fmt_f(px0) << " " << fmt_f(ty) << " m " << fmt_f(px0 - 4.0) << " " << fmt_f(ty) << " l S\n";
            // Label: "10" + superscript p
            cs << "BT /F1 9 Tf " << fmt_f(px0 - 22.0) << " " << fmt_f(ty - 3.0) << " Td (10) Tj ET\n";
            cs << "BT /F1 6.5 Tf " << fmt_f(px0 - 11.5) << " " << fmt_f(ty + 0.5) << " Td (" << p << ") Tj ET\n";
            // Minor ticks (2..9 * 10^p)
            for (int m = 2; m <= 9; ++m) {
                double mv = m * val;
                if (mv > y_max) break;
                double mty = map_y(mv);
                cs << fmt_f(px0) << " " << fmt_f(mty) << " m " << fmt_f(px0 - 2.0) << " " << fmt_f(mty) << " l S\n";
            }
        }
        // Minor ticks below 10^0 down to 0.5
        for (int m = 5; m <= 9; ++m) {
            double mv = m * 0.1;
            if (mv < y_min) continue;
            double mty = map_y(mv);
            cs << fmt_f(px0) << " " << fmt_f(mty) << " m " << fmt_f(px0 - 2.0) << " " << fmt_f(mty) << " l S\n";
        }

        // 6. Plot title at top-left (matching plot.text(.015, 0.97, plot_title, fontsize=10))
        cs << "BT /F1 10 Tf 0 0 0 rg "
           << fmt_f(px0 + 0.015 * panel_w) << " " << fmt_f(py1 - 13.0)
           << " Td (" << pdf_escape(meta.plot_title) << ") Tj ET\n";
    }

    // 7. Bottom Legend (exact 4 columns x 2 rows matching hlatyper.py lines 659-678)
    const double leg_x0 = margin_l;
    const double leg_w = page_w - margin_l - margin_r;
    const double leg_y0 = margin_b;
    const double leg_h = 38.0;
    struct LegItem { double x_pct; int row; int col_idx; const char* text; };
    static const LegItem LEG_ITEMS[8] = {
        {0.00, 1, 0,  "paired, no mismatches, unique"},
        {0.00, 0, 1,  "paired, no mismatches, ambiguous"},
        {0.25, 1, 2,  "unpaired, no mismatches, unique"},
        {0.25, 0, 4,  "unpaired, no mismatches, ambiguous"},
        {0.50, 1, 6,  "paired, mismatched, unique"},
        {0.50, 0, 7,  "paired, mismatched, ambiguous"},
        {0.75, 1, 8,  "unpaired, mismatched, unique"},
        {0.75, 0, 10, "unpaired, mismatched, ambiguous"}
    };
    const double box_w = leg_w * 0.02;
    const double box_h = leg_h * 0.5;
    for (const auto& li : LEG_ITEMS) {
        double bx = leg_x0 + li.x_pct * leg_w;
        double by = leg_y0 + li.row * box_h;
        cs << fmt_f(AREA_COLORS[li.col_idx][0]) << " "
           << fmt_f(AREA_COLORS[li.col_idx][1]) << " "
           << fmt_f(AREA_COLORS[li.col_idx][2]) << " rg "
           << fmt_f(bx) << " " << fmt_f(by) << " " << fmt_f(box_w) << " " << fmt_f(box_h) << " re f\n";
        cs << "BT /F1 9 Tf 0 0 0 rg "
           << fmt_f(bx + leg_w * 0.025) << " " << fmt_f(by + box_h * 0.35)
           << " Td (" << li.text << ") Tj ET\n";
    }

    // Compress PDF content stream with fast zlib FlateDecode (level 1 -> ~2ms vs ~40ms at level 6)
    std::string raw_stream = cs.str();
    uLongf comp_bound = compressBound(static_cast<uLong>(raw_stream.size()));
    std::vector<uint8_t> comp_stream(comp_bound);
    bool compressed = (compress2(comp_stream.data(), &comp_bound,
                                 reinterpret_cast<const Bytef*>(raw_stream.data()),
                                 static_cast<uLong>(raw_stream.size()), 1) == Z_OK);
    if (compressed) comp_stream.resize(comp_bound);

    // Assemble valid PDF 1.4 file with exact xref offsets
    std::ofstream fout(pdf_path, std::ios::binary);
    if (!fout) return false;

    std::vector<size_t> offsets;
    auto write_str = [&](const std::string& s) { fout.write(s.data(), static_cast<std::streamsize>(s.size())); };
    auto cur_off = [&]() -> size_t { return static_cast<size_t>(fout.tellp()); };

    write_str("%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");

    // Obj 1: Catalog
    offsets.push_back(cur_off());
    write_str("1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n");

    // Obj 2: Pages
    offsets.push_back(cur_off());
    write_str("2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n");

    // Obj 3: Page
    offsets.push_back(cur_off());
    {
        std::ostringstream o3;
        o3 << "3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 "
           << fmt_f(page_w) << " " << fmt_f(page_h)
           << "] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>\nendobj\n";
        write_str(o3.str());
    }

    // Obj 4: Font (Helvetica)
    offsets.push_back(cur_off());
    write_str("4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n");

    // Obj 5: Content stream
    offsets.push_back(cur_off());
    if (compressed) {
        std::ostringstream o5;
        o5 << "5 0 obj\n<< /Length " << comp_stream.size() << " /Filter /FlateDecode >>\nstream\n";
        write_str(o5.str());
        fout.write(reinterpret_cast<const char*>(comp_stream.data()), static_cast<std::streamsize>(comp_stream.size()));
        write_str("\nendstream\nendobj\n");
    } else {
        std::ostringstream o5;
        o5 << "5 0 obj\n<< /Length " << raw_stream.size() << " >>\nstream\n";
        write_str(o5.str());
        write_str(raw_stream);
        write_str("\nendstream\nendobj\n");
    }

    // XRef table
    size_t xref_off = cur_off();
    {
        std::ostringstream xr;
        xr << "xref\n0 " << (offsets.size() + 1) << "\n0000000000 65535 f \n";
        for (size_t off : offsets) {
            char line[32];
            snprintf(line, sizeof(line), "%010zu 00000 n \n", off);
            xr << line;
        }
        xr << "trailer\n<< /Size " << (offsets.size() + 1) << " /Root 1 0 R >>\nstartxref\n"
           << xref_off << "\n%%EOF\n";
        write_str(xr.str());
    }

    return fout.good();
}

} // namespace fast_optitype
