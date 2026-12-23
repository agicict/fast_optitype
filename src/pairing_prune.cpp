#include "pairing_prune.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <unordered_map>

namespace fast_optitype {

static inline uint64_t splitmix64(uint64_t x) noexcept {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static uint64_t hash_bitvec(const uint64_t* words, size_t nwords) noexcept {
    uint64_t h = 0x123456789abcdef0ULL ^ static_cast<uint64_t>(nwords);
    for (size_t w = 0; w < nwords; ++w) {
        if (words[w] != 0) {
            h ^= splitmix64(words[w] ^ (static_cast<uint64_t>(w) * 0x9e3779b97f4a7c15ULL));
        }
    }
    return h;
}

static bool equal_bitvec(const uint64_t* a, const uint64_t* b, size_t nwords) noexcept {
    return memcmp(a, b, nwords * sizeof(uint64_t)) == 0;
}

// Helper: deduplicate a list of sorted uint16_t allele hits per read (safety for duplicate read IDs in input)
static void deduplicate_read_qnames(AlignResult& ar) {
    // Check if any duplicate qname exists; in OptiType pysam_to_hdf, duplicate qnames merge hits (last pos wins)
    std::unordered_map<std::string, size_t> seen;
    seen.reserve(ar.reads.size() * 2 + 16);
    bool has_dup = false;
    for (size_t i = 0; i < ar.reads.size(); ++i) {
        if (!seen.emplace(ar.reads[i].qname, i).second) {
            has_dup = true;
            break;
        }
    }
    if (!has_dup) return;

    // Merge duplicate qnames preserving first occurrence order
    struct Acc {
        std::string qname;
        uint16_t read_len;
        uint16_t mismatches;
        std::unordered_map<uint16_t, uint16_t> pos;
    };
    std::vector<Acc> merged;
    std::unordered_map<std::string, size_t> idx_map;
    idx_map.reserve(ar.reads.size() * 2);
    for (const auto& r : ar.reads) {
        auto it = idx_map.find(r.qname);
        size_t mi;
        if (it == idx_map.end()) {
            mi = merged.size();
            idx_map.emplace(r.qname, mi);
            merged.push_back({r.qname, r.read_len, r.mismatches, {}});
        } else {
            mi = it->second;
        }
        for (uint32_t k = 0; k < r.hit_count; ++k) {
            const auto& h = ar.hits[r.hit_offset + k];
            merged[mi].pos[h.allele_id] = h.pos_1based;
        }
    }
    ar.clear();
    ar.reads.reserve(merged.size());
    for (auto& a : merged) {
        MappedRead mr;
        mr.qname = std::move(a.qname);
        mr.read_len = a.read_len;
        mr.mismatches = a.mismatches;
        mr.hit_offset = static_cast<uint32_t>(ar.hits.size());
        mr.hit_count = static_cast<uint32_t>(a.pos.size());
        for (const auto& kv : a.pos) ar.hits.push_back({kv.first, kv.second});
        ar.reads.push_back(std::move(mr));
    }
}

bool build_compact_model(const RefIndex& idx,
                         AlignResult&& res1,
                         AlignResult&& res2,
                         bool is_paired,
                         double unpaired_weight,
                         bool use_discordant,
                         bool verbose,
                         CompactModel& out_model,
                         PairingState& out_pairing) {
    out_model = CompactModel{};
    out_pairing = PairingState{};
    out_pairing.is_paired_mode = is_paired;

    deduplicate_read_qnames(res1);
    if (is_paired) deduplicate_read_qnames(res2);

    out_pairing.r1 = std::move(res1);
    if (is_paired) out_pairing.r2 = std::move(res2);

    // 1. Exact OptiTypePipeline.py paired-end last-character read ID pruning rule:
    //    if len(set([r[-1] for r in id1])) == 1 and len(set([r[-1] for r in id2])) == 1: cut_last_char
    if (is_paired && !out_pairing.r1.reads.empty() && !out_pairing.r2.reads.empty()) {
        auto all_same_last = [](const std::vector<MappedRead>& reads) -> bool {
            if (reads.empty() || reads[0].qname.empty()) return false;
            char c0 = reads[0].qname.back();
            for (const auto& r : reads) {
                if (r.qname.empty() || r.qname.back() != c0) return false;
            }
            return true;
        };
        if (all_same_last(out_pairing.r1.reads) && all_same_last(out_pairing.r2.reads)) {
            for (auto& r : out_pairing.r1.reads) r.qname.pop_back();
            for (auto& r : out_pairing.r2.reads) r.qname.pop_back();
            // Re-deduplicate in case trimming caused collisions (rare)
            deduplicate_read_qnames(out_pairing.r1);
            deduplicate_read_qnames(out_pairing.r2);
        }
    }

    // Map global allele_id -> frequent column index [0..n_freq-1] (or -1 if not frequent)
    const size_t n_all_alleles = idx.alleles.size();
    std::vector<int32_t> freq_col_of(n_all_alleles, -1);
    std::vector<uint16_t> freq_alleles;
    freq_alleles.reserve(4096);
    for (uint16_t ai = 0; ai < static_cast<uint16_t>(n_all_alleles); ++ai) {
        if (idx.alleles[ai].is_frequent) {
            freq_col_of[ai] = static_cast<int32_t>(freq_alleles.size());
            freq_alleles.push_back(ai);
        }
    }
    const size_t n_freq = freq_alleles.size();

    // 2. Build paired / unpaired / discordant rows (restricted to frequent alleles for ILP,
    //    while preserving full pairing flags on ALL alleles in out_pairing for exact coverage plots!)
    struct SparseRow {
        double weight; // 1.0 for paired/single-end, unpaired_weight for weak hits
        std::vector<uint16_t> freq_cols; // sorted frequent column indices
    };
    std::vector<SparseRow> strong_rows;
    std::vector<SparseRow> weak_rows;

    if (!is_paired) {
        out_pairing.r1_pair_type.assign(out_pairing.r1.reads.size(), 2); // unpaired
        out_pairing.r1_hit_active.assign(out_pairing.r1.hits.size(), 1);
        strong_rows.reserve(out_pairing.r1.reads.size());
        for (const auto& r : out_pairing.r1.reads) {
            SparseRow sr;
            sr.weight = 1.0;
            for (uint32_t k = 0; k < r.hit_count; ++k) {
                int32_t fc = freq_col_of[out_pairing.r1.hits[r.hit_offset + k].allele_id];
                if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
            }
            std::sort(sr.freq_cols.begin(), sr.freq_cols.end());
            strong_rows.push_back(std::move(sr));
        }
        out_model.n_unpaired = out_pairing.r1.reads.size();
    } else {
        out_pairing.r1_pair_type.assign(out_pairing.r1.reads.size(), 2);
        out_pairing.r2_pair_type.assign(out_pairing.r2.reads.size(), 2);
        out_pairing.r1_hit_active.assign(out_pairing.r1.hits.size(), 1);
        out_pairing.r2_hit_active.assign(out_pairing.r2.hits.size(), 1);

        std::unordered_map<std::string, size_t> r2_by_name;
        r2_by_name.reserve(out_pairing.r2.reads.size() * 2 + 16);
        for (size_t i = 0; i < out_pairing.r2.reads.size(); ++i) {
            r2_by_name[out_pairing.r2.reads[i].qname] = i;
        }

        std::vector<uint8_t> r2_seen(out_pairing.r2.reads.size(), 0);
        // Temporary marker array over all alleles for O(deg) intersection
        std::vector<uint32_t> mark(n_all_alleles, 0);
        uint32_t cur_tag = 0;

        for (size_t i1 = 0; i1 < out_pairing.r1.reads.size(); ++i1) {
            const auto& r1 = out_pairing.r1.reads[i1];
            auto it2 = r2_by_name.find(r1.qname);
            if (it2 == r2_by_name.end()) {
                // Only in R1 -> unpaired
                out_pairing.r1_pair_type[i1] = 2;
                out_model.n_unpaired++;
                if (unpaired_weight > 0.0) {
                    SparseRow sr;
                    sr.weight = unpaired_weight;
                    for (uint32_t k = 0; k < r1.hit_count; ++k) {
                        int32_t fc = freq_col_of[out_pairing.r1.hits[r1.hit_offset + k].allele_id];
                        if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
                    }
                    std::sort(sr.freq_cols.begin(), sr.freq_cols.end());
                    weak_rows.push_back(std::move(sr));
                }
                continue;
            }

            size_t i2 = it2->second;
            r2_seen[i2] = 1;
            const auto& r2 = out_pairing.r2.reads[i2];

            // Mark R1 hits
            if (++cur_tag == 0) { std::fill(mark.begin(), mark.end(), 0); cur_tag = 1; }
            for (uint32_t k = 0; k < r1.hit_count; ++k) {
                mark[out_pairing.r1.hits[r1.hit_offset + k].allele_id] = cur_tag;
            }

            // Check intersection with R2 hits (over ALL alleles, matching create_paired_matrix BEFORE is_frequent!)
            std::vector<uint16_t> inter_all;
            for (uint32_t k = 0; k < r2.hit_count; ++k) {
                uint16_t aid = out_pairing.r2.hits[r2.hit_offset + k].allele_id;
                if (mark[aid] == cur_tag) {
                    inter_all.push_back(aid);
                }
            }

            if (!inter_all.empty()) {
                // PAIRED hit
                out_model.n_paired++;
                out_pairing.r1_pair_type[i1] = 1;
                out_pairing.r2_pair_type[i2] = 1;
                // Mark ONLY intersection alleles as active for r1 and r2 hits (matches hlatyper.py!)
                if (++cur_tag == 0) { std::fill(mark.begin(), mark.end(), 0); cur_tag = 1; }
                for (uint16_t aid : inter_all) mark[aid] = cur_tag;
                for (uint32_t k = 0; k < r1.hit_count; ++k) {
                    uint32_t hi = r1.hit_offset + k;
                    out_pairing.r1_hit_active[hi] = (mark[out_pairing.r1.hits[hi].allele_id] == cur_tag) ? 1 : 0;
                }
                for (uint32_t k = 0; k < r2.hit_count; ++k) {
                    uint32_t hi = r2.hit_offset + k;
                    out_pairing.r2_hit_active[hi] = (mark[out_pairing.r2.hits[hi].allele_id] == cur_tag) ? 1 : 0;
                }

                SparseRow sr;
                sr.weight = 1.0;
                sr.freq_cols.reserve(inter_all.size());
                for (uint16_t aid : inter_all) {
                    int32_t fc = freq_col_of[aid];
                    if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
                }
                std::sort(sr.freq_cols.begin(), sr.freq_cols.end());
                strong_rows.push_back(std::move(sr));
            } else {
                // DISCORDANT / MISPAIRED hit (union of R1 & R2)
                out_model.n_discordant++;
                out_pairing.r1_pair_type[i1] = 3;
                out_pairing.r2_pair_type[i2] = 3;
                // All hits in R1 and R2 are active in bin_m = b_1 + b_2!
                if (unpaired_weight > 0.0 && use_discordant) {
                    SparseRow sr;
                    sr.weight = unpaired_weight;
                    for (uint32_t k = 0; k < r1.hit_count; ++k) {
                        int32_t fc = freq_col_of[out_pairing.r1.hits[r1.hit_offset + k].allele_id];
                        if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
                    }
                    for (uint32_t k = 0; k < r2.hit_count; ++k) {
                        int32_t fc = freq_col_of[out_pairing.r2.hits[r2.hit_offset + k].allele_id];
                        if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
                    }
                    std::sort(sr.freq_cols.begin(), sr.freq_cols.end());
                    sr.freq_cols.erase(std::unique(sr.freq_cols.begin(), sr.freq_cols.end()), sr.freq_cols.end());
                    weak_rows.push_back(std::move(sr));
                }
            }
        }

        // Reads only in R2 -> unpaired
        for (size_t i2 = 0; i2 < out_pairing.r2.reads.size(); ++i2) {
            if (r2_seen[i2]) continue;
            out_pairing.r2_pair_type[i2] = 2;
            out_model.n_unpaired++;
            if (unpaired_weight > 0.0) {
                const auto& r2 = out_pairing.r2.reads[i2];
                SparseRow sr;
                sr.weight = unpaired_weight;
                for (uint32_t k = 0; k < r2.hit_count; ++k) {
                    int32_t fc = freq_col_of[out_pairing.r2.hits[r2.hit_offset + k].allele_id];
                    if (fc >= 0) sr.freq_cols.push_back(static_cast<uint16_t>(fc));
                }
                std::sort(sr.freq_cols.begin(), sr.freq_cols.end());
                weak_rows.push_back(std::move(sr));
            }
        }

        if (out_model.n_paired < static_cast<size_t>(out_pairing.r1.reads.size() * 0.1)) {
            fprintf(stderr,
                    "\nWARNING: Less than 10%% of reads could be paired. Consider an appropriate unpaired_weight setting "
                    "in your config file (currently %.3f), because you may need to resort to using unpaired reads.\n",
                    unpaired_weight);
        }
        if (verbose) {
            std::cout << "Alignment pairing completed. " << out_model.n_paired << " paired, "
                      << out_model.n_unpaired << " unpaired, " << out_model.n_discordant << " discordant\n";
        }
    }

    // Combine strong_rows + weak_rows for pruning (exact OptiTypePipeline.py behavior)
    std::vector<const SparseRow*> all_rows;
    all_rows.reserve(strong_rows.size() + weak_rows.size());
    for (const auto& r : strong_rows) all_rows.push_back(&r);
    for (const auto& r : weak_rows) all_rows.push_back(&r);

    const size_t n_rows = all_rows.size();
    if (n_rows == 0) {
        std::cerr << "Error: no aligned reads available for HLA typing.\n";
        return false;
    }

    // 3. Deterministic prune_identical_alleles (column-wise bitsets over n_rows)
    const size_t row_words = (n_rows + 63) >> 6;
    std::vector<uint64_t> col_bits(n_freq * row_words, 0ULL);
    for (size_t ri = 0; ri < n_rows; ++ri) {
        const size_t w = ri >> 6;
        const uint64_t mask = 1ULL << (ri & 63);
        for (uint16_t fc : all_rows[ri]->freq_cols) {
            col_bits[static_cast<size_t>(fc) * row_words + w] |= mask;
        }
    }

    std::vector<uint16_t> uniq_cols; // indices into freq_alleles [0..n_freq-1]
    uniq_cols.reserve(1024);
    {
        std::unordered_map<uint64_t, std::vector<uint16_t>> col_hash_buckets;
        col_hash_buckets.reserve(2048);
        for (uint16_t fc = 0; fc < static_cast<uint16_t>(n_freq); ++fc) {
            const uint64_t* ptr = col_bits.data() + static_cast<size_t>(fc) * row_words;
            uint64_t h = hash_bitvec(ptr, row_words);
            auto& bkt = col_hash_buckets[h];
            bool dup = false;
            for (uint16_t prev_fc : bkt) {
                if (equal_bitvec(ptr, col_bits.data() + static_cast<size_t>(prev_fc) * row_words, row_words)) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                bkt.push_back(fc);
                uniq_cols.push_back(fc);
            }
        }
    }
    const size_t n_ucols = uniq_cols.size();

    // Map freq_col -> uniq_col index (or -1)
    std::vector<int32_t> freq_to_ucol(n_freq, -1);
    for (size_t j = 0; j < n_ucols; ++j) freq_to_ucol[uniq_cols[j]] = static_cast<int32_t>(j);

    // 4. Deterministic prune_identical_reads (row-wise bitsets over n_ucols)
    const size_t col_words = (n_ucols + 63) >> 6;
    std::vector<uint64_t> row_bits(n_rows * col_words, 0ULL);
    for (size_t ri = 0; ri < n_rows; ++ri) {
        uint64_t* rptr = row_bits.data() + ri * col_words;
        for (uint16_t fc : all_rows[ri]->freq_cols) {
            int32_t uc = freq_to_ucol[fc];
            if (uc >= 0) rptr[uc >> 6] |= (1ULL << (uc & 63));
        }
    }

    std::vector<size_t> uniq_rows;
    uniq_rows.reserve(1024);
    {
        std::unordered_map<uint64_t, std::vector<size_t>> row_hash_buckets;
        row_hash_buckets.reserve(2048);
        for (size_t ri = 0; ri < n_rows; ++ri) {
            const uint64_t* ptr = row_bits.data() + ri * col_words;
            uint64_t h = hash_bitvec(ptr, col_words);
            auto& bkt = row_hash_buckets[h];
            bool dup = false;
            for (size_t prev_ri : bkt) {
                if (equal_bitvec(ptr, row_bits.data() + prev_ri * col_words, col_words)) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                bkt.push_back(ri);
                uniq_rows.push_back(ri);
            }
        }
    }
    const size_t n_urows = uniq_rows.size();
    out_model.n_unique_rows = n_urows;
    out_model.n_unique_cols = n_ucols;
    if (verbose) {
        std::cout << "Size of mtx with unique rows and columns: (" << n_urows << ", " << n_ucols << ")\n";
    }

    // 5. Bitset-accelerated exact prune_overshadowed_alleles (< 1 ms!)
    // Build compact column bitsets over ONLY uniq_rows:
    // Column j is overshadowed iff exists k with popcount(k) > popcount(j) and (col[j] & ~col[k]) == 0!
    const size_t urow_words = (n_urows + 63) >> 6;
    std::vector<uint64_t> ucol_bits(n_ucols * urow_words, 0ULL);
    std::vector<uint32_t> ucol_pop(n_ucols, 0);

    for (size_t uri = 0; uri < n_urows; ++uri) {
        const size_t orig_ri = uniq_rows[uri];
        const size_t w = uri >> 6;
        const uint64_t mask = 1ULL << (uri & 63);
        for (uint16_t fc : all_rows[orig_ri]->freq_cols) {
            int32_t uc = freq_to_ucol[fc];
            if (uc >= 0) {
                ucol_bits[static_cast<size_t>(uc) * urow_words + w] |= mask;
            }
        }
    }
    for (size_t j = 0; j < n_ucols; ++j) {
        uint32_t pc = 0;
        const uint64_t* ptr = ucol_bits.data() + j * urow_words;
        for (size_t w = 0; w < urow_words; ++w) pc += static_cast<uint32_t>(__builtin_popcountll(ptr[w]));
        ucol_pop[j] = pc;
    }

    // Order columns by popcount descending so superiors are always before subordinates
    std::vector<size_t> order(n_ucols);
    for (size_t j = 0; j < n_ucols; ++j) order[j] = j;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return ucol_pop[a] > ucol_pop[b];
    });

    std::vector<uint8_t> overshadowed(n_ucols, 0);
    for (size_t oi = 0; oi < n_ucols; ++oi) {
        size_t ci = order[oi];
        uint32_t pi = ucol_pop[ci];
        const uint64_t* bi = ucol_bits.data() + ci * urow_words;
        for (size_t oj = 0; oj < oi; ++oj) {
            size_t cj = order[oj];
            if (ucol_pop[cj] <= pi) break; // strictly greater popcount required
            const uint64_t* bj = ucol_bits.data() + cj * urow_words;
            bool subset = true;
            for (size_t w = 0; w < urow_words; ++w) {
                if ((bi[w] & ~bj[w]) != 0ULL) { subset = false; break; }
            }
            if (subset) {
                overshadowed[ci] = 1;
                break;
            }
        }
    }

    // Collect minimal non-overshadowed alleles sorted by allele ID string
    // (matches Pandas Index.difference() deterministic order!)
    out_model.allele_ids.clear();
    for (size_t j = 0; j < n_ucols; ++j) {
        if (!overshadowed[j]) {
            out_model.allele_ids.push_back(freq_alleles[uniq_cols[j]]);
        }
    }
    std::sort(out_model.allele_ids.begin(), out_model.allele_ids.end(), [&](uint16_t a, uint16_t b) {
        return idx.alleles[a].id < idx.alleles[b].id;
    });

    const size_t n_min = out_model.allele_ids.size();
    if (verbose) {
        std::cout << "Keeping only the minimal number of required alleles (" << n_min << ",)\n";
    }
    if (n_min == 0) {
        std::cerr << "Error: no candidate HLA alleles survived pruning.\n";
        return false;
    }

    // 6. Populate loci, 4-digit groups, and reconstruction penalties
    std::vector<int32_t> freq_to_min(n_freq, -1);
    for (size_t m = 0; m < n_min; ++m) {
        uint16_t aid = out_model.allele_ids[m];
        freq_to_min[freq_col_of[aid]] = static_cast<int32_t>(m);
    }

    std::unordered_map<char, int> locus_to_idx;
    std::unordered_map<std::string, int> f4_to_idx;
    out_model.allele_locus_idx.resize(n_min);
    out_model.allele_4digit_idx.resize(n_min);
    out_model.reconst_penalty.resize(n_min);

    for (size_t m = 0; m < n_min; ++m) {
        const auto& meta = idx.alleles[out_model.allele_ids[m]];
        auto lit = locus_to_idx.find(meta.locus);
        int lidx;
        if (lit == locus_to_idx.end()) {
            lidx = static_cast<int>(out_model.loci.size());
            locus_to_idx[meta.locus] = lidx;
            out_model.loci.push_back(meta.locus);
        } else {
            lidx = lit->second;
        }
        out_model.allele_locus_idx[m] = lidx;

        auto fit = f4_to_idx.find(meta.four_digit);
        int fidx;
        if (fit == f4_to_idx.end()) {
            fidx = static_cast<int>(out_model.four_digit_names.size());
            f4_to_idx[meta.four_digit] = fidx;
            out_model.four_digit_names.push_back(meta.four_digit);
            out_model.groups_4digit.emplace_back();
        } else {
            fidx = fit->second;
        }
        out_model.allele_4digit_idx[m] = fidx;
        out_model.groups_4digit[fidx].push_back(static_cast<int>(m));

        out_model.reconst_penalty[m] = meta.is_reconstructed ? 0.01 : 0.0;
    }

    // 7. Create compact model (collapse identical read patterns over minimal_alleles, summing weights)
    const size_t min_words = (n_min + 63) >> 6;
    std::vector<uint64_t> tmp_bits(min_words, 0ULL);
    std::vector<std::vector<uint64_t>> pattern_bits;
    std::unordered_map<uint64_t, std::vector<size_t>> pat_buckets;
    pat_buckets.reserve(1024);

    auto add_rows = [&](const std::vector<SparseRow>& rows) {
        for (const auto& sr : rows) {
            std::fill(tmp_bits.begin(), tmp_bits.end(), 0ULL);
            bool any = false;
            for (uint16_t fc : sr.freq_cols) {
                int32_t m = freq_to_min[fc];
                if (m >= 0) {
                    tmp_bits[m >> 6] |= (1ULL << (m & 63));
                    any = true;
                }
            }
            if (!any) continue; // remove all-zero rows (matches get_compact_model)
            uint64_t h = hash_bitvec(tmp_bits.data(), min_words);
            auto& bkt = pat_buckets[h];
            int found = -1;
            for (size_t pid : bkt) {
                if (equal_bitvec(tmp_bits.data(), pattern_bits[pid].data(), min_words)) {
                    found = static_cast<int>(pid);
                    break;
                }
            }
            if (found >= 0) {
                out_model.read_weights[found] += sr.weight;
            } else {
                size_t pid = pattern_bits.size();
                pattern_bits.push_back(tmp_bits);
                bkt.push_back(pid);
                out_model.read_weights.push_back(sr.weight);
                std::vector<int> al;
                for (size_t w = 0; w < min_words; ++w) {
                    uint64_t bits = tmp_bits[w];
                    while (bits) {
                        int b = __builtin_ctzll(bits);
                        al.push_back(static_cast<int>((w << 6) | b));
                        bits &= (bits - 1);
                    }
                }
                out_model.read_alleles.push_back(std::move(al));
            }
        }
    };

    add_rows(strong_rows);
    if (!weak_rows.empty()) add_rows(weak_rows);

    out_model.allele_reads.assign(n_min, {});
    for (size_t r = 0; r < out_model.read_alleles.size(); ++r) {
        for (int a : out_model.read_alleles[r]) {
            out_model.allele_reads[a].push_back(static_cast<int>(r));
        }
    }
    return !out_model.read_weights.empty();
}

} // namespace fast_optitype
