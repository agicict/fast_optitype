#include "aligner.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>

namespace fast_optitype {

static std::once_flag g_inv14_once;

// Multi-word 64-bit Myers bit-vector semi-global edit distance.
// Matches SeqAn/RazerS3 semantics: N in query matches NOTHING (peq=0 for all A/C/G/T).
// Text is guaranteed uppercase ACGT (RefIndex).
template <int WORDS>
static int myers_semiglobal_fixed(const char* query, int m,
                                  const char* text, int n,
                                  int max_err,
                                  std::vector<int>& out_ends,
                                  bool razers3_diag_end,
                                  int* out_true_score) {
    uint64_t peq[4][WORDS];
    for (int c = 0; c < 4; ++c) {
        for (int w = 0; w < WORDS; ++w) peq[c][w] = 0ULL;
    }
    for (int i = 0; i < m; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(query[i])];
        if (b < 4) {
            peq[b][i >> 6] |= (1ULL << (i & 63));
        }
    }
    const uint8_t last_qb = BASE_TO_2BIT[static_cast<uint8_t>(query[m - 1])];

    uint64_t vp[WORDS];
    uint64_t vn[WORDS];
    for (int w = 0; w < WORDS; ++w) {
        vp[w] = ~0ULL;
        vn[w] = 0ULL;
    }
    const uint64_t last_mask = 1ULL << ((m - 1) & 63);
    int score = m;
    int best = max_err + 1;
    int best_true = max_err + 1;
    out_ends.clear();

    for (int j = 0; j < n; ++j) {
        uint8_t tc = BASE_TO_2BIT[static_cast<uint8_t>(text[j])];
        int d_m1_prev = 0;
        if (razers3_diag_end) {
            d_m1_prev = score - ((vp[WORDS - 1] & last_mask) ? 1 : 0) + ((vn[WORDS - 1] & last_mask) ? 1 : 0);
        }
        uint64_t carry_hp = 0;
        uint64_t carry_hn = 0;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t eq = (tc < 4) ? peq[tc][w] : 0ULL;
            uint64_t xh = eq | carry_hn;
            uint64_t d0 = (((xh & vp[w]) + vp[w]) ^ vp[w]) | xh | vn[w];
            uint64_t hp = vn[w] | ~(d0 | vp[w]);
            uint64_t hn = vp[w] & d0;

            if (w == WORDS - 1) {
                if (hp & last_mask) ++score;
                else if (hn & last_mask) --score;
            }

            uint64_t next_hp = hp >> 63;
            uint64_t next_hn = hn >> 63;
            uint64_t hp_sh = (hp << 1) | carry_hp;
            uint64_t hn_sh = (hn << 1) | carry_hn;
            vp[w] = hn_sh | ~(d0 | hp_sh);
            vn[w] = hp_sh & d0;
            carry_hp = next_hp;
            carry_hn = next_hn;
        }
        int eff_score = razers3_diag_end ? (d_m1_prev + ((tc < 4 && tc == last_qb) ? 0 : 1)) : score;
        if (eff_score <= max_err) {
            if (eff_score < best) {
                best = eff_score;
                best_true = score;
                out_ends.clear();
                out_ends.push_back(j + 1); // exclusive end
            } else if (eff_score == best) {
                if (score < best_true) best_true = score;
                out_ends.push_back(j + 1);
            }
        }
    }
    if (out_true_score) *out_true_score = best_true;
    return best;
}

static int myers_semiglobal_dynamic(const char* query, int m,
                                    const char* text, int n,
                                    int max_err,
                                    std::vector<int>& out_ends,
                                    bool razers3_diag_end,
                                    int* out_true_score) {
    const int W = (m + 63) >> 6;
    std::vector<uint64_t> peq(4 * W, 0ULL);
    for (int i = 0; i < m; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(query[i])];
        if (b < 4) {
            peq[b * W + (i >> 6)] |= (1ULL << (i & 63));
        }
    }
    const uint8_t last_qb = BASE_TO_2BIT[static_cast<uint8_t>(query[m - 1])];
    std::vector<uint64_t> vp(W, ~0ULL), vn(W, 0ULL);
    const uint64_t last_mask = 1ULL << ((m - 1) & 63);
    int score = m;
    int best = max_err + 1;
    int best_true = max_err + 1;
    out_ends.clear();

    for (int j = 0; j < n; ++j) {
        uint8_t tc = BASE_TO_2BIT[static_cast<uint8_t>(text[j])];
        int d_m1_prev = 0;
        if (razers3_diag_end) {
            d_m1_prev = score - ((vp[W - 1] & last_mask) ? 1 : 0) + ((vn[W - 1] & last_mask) ? 1 : 0);
        }
        uint64_t carry_hp = 0;
        uint64_t carry_hn = 0;
        for (int w = 0; w < W; ++w) {
            uint64_t eq = (tc < 4) ? peq[tc * W + w] : 0ULL;
            uint64_t xh = eq | carry_hn;
            uint64_t d0 = (((xh & vp[w]) + vp[w]) ^ vp[w]) | xh | vn[w];
            uint64_t hp = vn[w] | ~(d0 | vp[w]);
            uint64_t hn = vp[w] & d0;

            if (w == W - 1) {
                if (hp & last_mask) ++score;
                else if (hn & last_mask) --score;
            }
            uint64_t next_hp = hp >> 63;
            uint64_t next_hn = hn >> 63;
            uint64_t hp_sh = (hp << 1) | carry_hp;
            uint64_t hn_sh = (hn << 1) | carry_hn;
            vp[w] = hn_sh | ~(d0 | hp_sh);
            vn[w] = hp_sh & d0;
            carry_hp = next_hp;
            carry_hn = next_hn;
        }
        int eff_score = razers3_diag_end ? (d_m1_prev + ((tc < 4 && tc == last_qb) ? 0 : 1)) : score;
        if (eff_score <= max_err) {
            if (eff_score < best) {
                best = eff_score;
                best_true = score;
                out_ends.clear();
                out_ends.push_back(j + 1);
            } else if (eff_score == best) {
                if (score < best_true) best_true = score;
                out_ends.push_back(j + 1);
            }
        }
    }
    if (out_true_score) *out_true_score = best_true;
    return best;
}

int myers_semiglobal_best(const char* query, int m,
                          const char* text, int n,
                          int max_err,
                          std::vector<int>& best_end_positions,
                          bool razers3_diag_end,
                          int* out_true_score) {
    if (m <= 0 || n <= 0) { best_end_positions.clear(); return max_err + 1; }
    if (m <= 64)  return myers_semiglobal_fixed<1>(query, m, text, n, max_err, best_end_positions, razers3_diag_end, out_true_score);
    if (m <= 128) return myers_semiglobal_fixed<2>(query, m, text, n, max_err, best_end_positions, razers3_diag_end, out_true_score);
    if (m <= 192) return myers_semiglobal_fixed<3>(query, m, text, n, max_err, best_end_positions, razers3_diag_end, out_true_score);
    if (m <= 256) return myers_semiglobal_fixed<4>(query, m, text, n, max_err, best_end_positions, razers3_diag_end, out_true_score);
    return myers_semiglobal_dynamic(query, m, text, n, max_err, best_end_positions, razers3_diag_end, out_true_score);
}

// Reverse Myers scan from text[end_pos - 1] backwards to find leftmost begin_pos achieving target_err.
// Notice: Global edit distance from text[begin..end_pos) to query[0..m) (with end pinned at end_pos):
// In reverse Myers, D[0, j] = j (NOT 0!) because alignment MUST start at text[end_pos - 1] (pinned)!
// That means initial horizontal delta at row 0 is +1 (carry_hp = 1, carry_hn = 0)!
template <int WORDS>
static int myers_find_begin_fixed(const char* query, int m,
                                  const char* text, int end_pos,
                                  int target_err) {
    uint64_t peq[4][WORDS];
    for (int c = 0; c < 4; ++c) {
        for (int w = 0; w < WORDS; ++w) peq[c][w] = 0ULL;
    }
    // Reversed query: rev_q[i] = query[m - 1 - i]
    for (int i = 0; i < m; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(query[m - 1 - i])];
        if (b < 4) {
            peq[b][i >> 6] |= (1ULL << (i & 63));
        }
    }

    uint64_t vp[WORDS];
    uint64_t vn[WORDS];
    for (int w = 0; w < WORDS; ++w) {
        vp[w] = ~0ULL;
        vn[w] = 0ULL;
    }
    const uint64_t last_mask = 1ULL << ((m - 1) & 63);
    int score = m;
    int max_steps = std::min(end_pos, m + target_err);
    int best_begin = std::max(0, end_pos - m);

    for (int step = 0; step < max_steps; ++step) {
        uint8_t tc = BASE_TO_2BIT[static_cast<uint8_t>(text[end_pos - 1 - step])];
        uint64_t carry_hp = 1; // Pinned at end_pos: D[0, step+1] = step + 1 = D[0, step] + 1
        uint64_t carry_hn = 0;
        for (int w = 0; w < WORDS; ++w) {
            uint64_t eq = (tc < 4) ? peq[tc][w] : 0ULL;
            uint64_t xh = eq | carry_hn;
            uint64_t d0 = (((xh & vp[w]) + vp[w]) ^ vp[w]) | xh | vn[w];
            uint64_t hp = vn[w] | ~(d0 | vp[w]);
            uint64_t hn = vp[w] & d0;

            if (w == WORDS - 1) {
                if (hp & last_mask) ++score;
                else if (hn & last_mask) --score;
            }
            uint64_t next_hp = hp >> 63;
            uint64_t next_hn = hn >> 63;
            uint64_t hp_sh = (hp << 1) | carry_hp;
            uint64_t hn_sh = (hn << 1) | carry_hn;
            vp[w] = hn_sh | ~(d0 | hp_sh);
            vn[w] = hp_sh & d0;
            carry_hp = next_hp;
            carry_hn = next_hn;
        }
        if (score <= target_err) {
            // Leftmost (furthest back) begin position matching SeqAn findBegin
            best_begin = end_pos - 1 - step;
        }
    }
    return best_begin;
}

static int myers_find_begin_dynamic(const char* query, int m,
                                    const char* text, int end_pos,
                                    int target_err) {
    const int W = (m + 63) >> 6;
    std::vector<uint64_t> peq(4 * W, 0ULL);
    for (int i = 0; i < m; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(query[m - 1 - i])];
        if (b < 4) {
            peq[b * W + (i >> 6)] |= (1ULL << (i & 63));
        }
    }
    std::vector<uint64_t> vp(W, ~0ULL), vn(W, 0ULL);
    const uint64_t last_mask = 1ULL << ((m - 1) & 63);
    int score = m;
    int max_steps = std::min(end_pos, m + target_err);
    int best_begin = std::max(0, end_pos - m);

    for (int step = 0; step < max_steps; ++step) {
        uint8_t tc = BASE_TO_2BIT[static_cast<uint8_t>(text[end_pos - 1 - step])];
        uint64_t carry_hp = 1;
        uint64_t carry_hn = 0;
        for (int w = 0; w < W; ++w) {
            uint64_t eq = (tc < 4) ? peq[tc * W + w] : 0ULL;
            uint64_t xh = eq | carry_hn;
            uint64_t d0 = (((xh & vp[w]) + vp[w]) ^ vp[w]) | xh | vn[w];
            uint64_t hp = vn[w] | ~(d0 | vp[w]);
            uint64_t hn = vp[w] & d0;
            if (w == W - 1) {
                if (hp & last_mask) ++score;
                else if (hn & last_mask) --score;
            }
            uint64_t next_hp = hp >> 63;
            uint64_t next_hn = hn >> 63;
            uint64_t hp_sh = (hp << 1) | carry_hp;
            uint64_t hn_sh = (hn << 1) | carry_hn;
            vp[w] = hn_sh | ~(d0 | hp_sh);
            vn[w] = hp_sh & d0;
            carry_hp = next_hp;
            carry_hn = next_hn;
        }
        if (score <= target_err) {
            best_begin = end_pos - 1 - step;
        }
    }
    return best_begin;
}

int myers_find_begin(const char* query, int m,
                     const char* text, int end_pos,
                     int target_err) {
    if (target_err == 0) return end_pos - m;
    if (m <= 64)  return myers_find_begin_fixed<1>(query, m, text, end_pos, target_err);
    if (m <= 128) return myers_find_begin_fixed<2>(query, m, text, end_pos, target_err);
    if (m <= 192) return myers_find_begin_fixed<3>(query, m, text, end_pos, target_err);
    if (m <= 256) return myers_find_begin_fixed<4>(query, m, text, end_pos, target_err);
    return myers_find_begin_dynamic(query, m, text, end_pos, target_err);
}

static inline bool encode_kmer(const char* s, int k, uint32_t& out) noexcept {
    uint32_t v = 0;
    for (int i = 0; i < k; ++i) {
        uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(s[i])];
        if (b > 3) return false;
        v = (v << 2) | b;
    }
    out = v;
    return true;
}

static inline void make_revcomp(const char* seq, int len, std::string& out) {
    out.resize(len);
    for (int i = 0; i < len; ++i) {
        out[i] = COMP_BASE[static_cast<uint8_t>(seq[len - 1 - i])];
    }
}

struct TileHitRec {
    uint32_t tile_id;
    uint16_t local_begin;
};

// Verify one strand against Unique Tiles using either k=16 (L >= 34) or k=14 (14 <= L <= 33).
// When is_rev_strand=true, `q` is rc(orig_read) for seeding against forward tiles, while `orig_q`
// is the original read aligned against rc(tile_window) to match SeqAn 2.4.0 RazerS3 exact strand symmetry!
static void verify_strand_tiled(const RefIndex& idx,
                                AlignerWorkspace& ws,
                                const char* q, const char* orig_q, int L, int max_err, int k,
                                bool is_rev_strand,
                                int& best_err,
                                std::vector<TileHitRec>& best_tile_hits,
                                std::vector<int>& tmp_ends) {
    const int p = max_err + 1;
    const int seg_len = L / p;

    ws.touched_tiles.clear();
    if (static_cast<int>(ws.buckets.size()) <= p) ws.buckets.resize(p + 1);

    // Uppercase copy of query for fast memcmp full-segment seed verification
    char q_up[512];
    for (int i = 0; i < L; ++i) {
        char c = q[i];
        q_up[i] = (c >= 'a' && c <= 'z') ? static_cast<char>(c - 'a' + 'A') : c;
    }

    int bad_seeds = 0;
    for (int s = 0; s < p; ++s) {
        int so = s * seg_len;
        // Check if entire seg_len segment is pure ACGT; if any N in [so, so+seg_len), segment has >=1 error!
        bool seg_has_n = false;
        uint32_t km = 0;
        for (int i = 0; i < seg_len; ++i) {
            uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(q_up[so + i])];
            if (b > 3) { seg_has_n = true; break; }
            if (i < k) km = (km << 2) | b;
        }
        if (seg_has_n) {
            ++bad_seeds;
            if (bad_seeds > best_err) {
                for (uint32_t tid : ws.touched_tiles) {
                    ws.tile_hits[tid] = 0;
                    ws.tile_last_seed[tid] = 0xFFFF;
                }
                return;
            }
            continue;
        }
        const uint32_t* posts = nullptr;
        uint32_t cnt = 0;
        if (k == 16) {
            const Kmer16InvSlot* slot = idx.lookup_inv16(km);
            if (!slot) continue;
            posts = idx.inv16_postings.data() + slot->post_offset;
            cnt = slot->post_count;
        } else {
            const Kmer14InvSlot* slot = idx.lookup_inv14(km);
            if (!slot) continue;
            posts = idx.inv14_postings.data() + slot->post_offset;
            cnt = slot->post_count;
        }

        const uint16_t s16 = static_cast<uint16_t>(s);
        const int extra_len = seg_len - k;
        const char* q_extra = q_up + so + k;
        for (uint32_t i = 0; i < cnt; ++i) {
            uint32_t packed = posts[i];
            uint32_t tid = packed >> 10;
            uint32_t to = packed & 1023u;
            // Full seg_len-bp exact seed check (100% Pigeonhole-exact, eliminates ~99% of false tiles!)
            if (extra_len > 0) {
                const TileInfo& ti = idx.tiles[tid];
                if (to + static_cast<uint32_t>(seg_len) > ti.len) continue;
                const char* tseq = idx.tile_seqs.data() + ti.seq_offset;
                if (memcmp(tseq + to + k, q_extra, static_cast<size_t>(extra_len)) != 0) continue;
            }
            int16_t diag = static_cast<int16_t>(static_cast<int>(to) - so);
            if (ws.tile_hits[tid] == 0) {
                ws.touched_tiles.push_back(tid);
                ws.tile_hits[tid] = 1;
                ws.tile_last_seed[tid] = s16;
                ws.tile_min_diag[tid] = diag;
                ws.tile_max_diag[tid] = diag;
            } else {
                if (ws.tile_last_seed[tid] != s16) {
                    ws.tile_hits[tid]++;
                    ws.tile_last_seed[tid] = s16;
                }
                if (diag < ws.tile_min_diag[tid]) ws.tile_min_diag[tid] = diag;
                if (diag > ws.tile_max_diag[tid]) ws.tile_max_diag[tid] = diag;
            }
        }
    }

    if (ws.touched_tiles.empty()) return;

    // Bucket touched tiles by hit_count
    const int min_req_init = std::max(1, p - best_err);
    for (int c = min_req_init; c <= p; ++c) ws.buckets[c].clear();

    for (uint32_t tid : ws.touched_tiles) {
        int hc = ws.tile_hits[tid];
        if (hc >= min_req_init) {
            ws.buckets[hc].push_back(tid);
        }
    }

    // Tiny L1d-resident window dedup cache (eliminates redundant Myers calls across conserved HLA tiles, esp. RNA!)
    struct WinCacheEntry {
        const char* ptr = nullptr;
        uint64_t hash = 0;
        uint16_t len = 0;
        int16_t d = 0;
        int16_t true_sc = 0;
        uint8_t n_ends = 0;
        int16_t ends[8];
    };
    WinCacheEntry wcache[128];
    auto hash_win = [](const char* s, int len) noexcept -> uint64_t {
        uint64_t h = 0xcbf29ce484222325ULL ^ static_cast<uint64_t>(len);
        int i = 0;
        for (; i + 8 <= len; i += 8) {
            uint64_t v;
            memcpy(&v, s + i, 8);
            h ^= v;
            h *= 0x100000001b3ULL;
        }
        for (; i < len; ++i) {
            h ^= static_cast<uint8_t>(s[i]);
            h *= 0x100000001b3ULL;
        }
        return h ^ (h >> 33);
    };

    // Check buckets from highest hit count down to p - best_err (adaptive tightening!)
    for (int hc = p; hc >= 1; --hc) {
        if (hc < p - best_err) break;
        const auto& bkt = ws.buckets[hc];
        for (uint32_t tid : bkt) {
            // Re-check dynamic bound in case best_err tightened mid-bucket
            if (hc < p - best_err) break;
            const TileInfo& ti = idx.tiles[tid];
            const char* tseq = idx.tile_seqs.data() + ti.seq_offset;
            int tlen = ti.len;
            int min_d = ws.tile_min_diag[tid];
            int max_d = ws.tile_max_diag[tid];

            // Fast exact 0-error check when hc == p and bad_seeds == 0
            if (hc == p && bad_seeds == 0) {
                bool exact_found = false;
                int d_lo = std::max(0, min_d);
                int d_hi = std::min(tlen - L, max_d);
                if (d_lo == d_hi && d_lo >= 0 && d_lo + L <= tlen) {
                    if (memcmp(tseq + d_lo, q_up, static_cast<size_t>(L)) == 0) {
                        if (0 < best_err) {
                            best_err = 0;
                            best_tile_hits.clear();
                        }
                        best_tile_hits.push_back({tid, static_cast<uint16_t>(d_lo)});
                        exact_found = true;
                    }
                }
                if (exact_found) continue;
                if (best_err == 0) {
                    for (int d = d_lo; d <= d_hi; ++d) {
                        if (memcmp(tseq + d, q_up, static_cast<size_t>(L)) == 0) {
                            best_tile_hits.push_back({tid, static_cast<uint16_t>(d)});
                        }
                    }
                    continue;
                }
            }

            // General exact Myers verification on window [win_start, win_end)
            // Matches SeqAn 2.4.0 RazerS3 exact strand symmetry:
            //   fwd: align orig_q against tseq[win_start..win_end) with razers3_diag_end=true
            //   rev: align orig_q against rc(tseq[win_start..win_end)) with razers3_diag_end=true
            int cur_max = best_err;
            int win_start = std::max(0, min_d - cur_max - 1);
            int win_end = std::min(tlen, max_d + L + cur_max + 1);
            if (win_end <= win_start) continue;

            int win_len = win_end - win_start;
            const char* wptr = tseq + win_start;
            uint64_t wh = hash_win(wptr, win_len);
            WinCacheEntry& ce = wcache[wh & 127u];

            int true_sc = cur_max + 1;
            int d = cur_max + 1;
            bool cache_hit = (ce.ptr != nullptr && ce.hash == wh && ce.len == static_cast<uint16_t>(win_len) &&
                              memcmp(ce.ptr, wptr, static_cast<size_t>(win_len)) == 0);
            if (cache_hit) {
                if (ce.d > cur_max) continue;
                if (ce.n_ends <= 8) {
                    d = ce.d;
                    true_sc = ce.true_sc;
                    tmp_ends.resize(ce.n_ends);
                    for (uint8_t i = 0; i < ce.n_ends; ++i) tmp_ends[i] = ce.ends[i];
                } else {
                    cache_hit = false;
                }
            }

            if (!cache_hit) {
                if (!is_rev_strand) {
                    d = myers_semiglobal_best(q_up, L, wptr, win_len, cur_max, tmp_ends, true, &true_sc);
                } else {
                    char rc_win[TILE_W + 8];
                    for (int i = 0; i < win_len; ++i) {
                        rc_win[i] = COMP_BASE[static_cast<uint8_t>(tseq[win_end - 1 - i])];
                    }
                    d = myers_semiglobal_best(orig_q, L, rc_win, win_len, cur_max, tmp_ends, true, &true_sc);
                }
                ce.ptr = wptr;
                ce.hash = wh;
                ce.len = static_cast<uint16_t>(win_len);
                ce.d = static_cast<int16_t>(d);
                ce.true_sc = static_cast<int16_t>(true_sc);
                if (d <= cur_max && tmp_ends.size() <= 8) {
                    ce.n_ends = static_cast<uint8_t>(tmp_ends.size());
                    for (size_t i = 0; i < tmp_ends.size(); ++i) ce.ends[i] = static_cast<int16_t>(tmp_ends[i]);
                } else {
                    ce.n_ends = (d > cur_max) ? 0 : 255;
                }
            }

            if (d <= best_err) {
                if (d < best_err) {
                    best_err = d;
                    best_tile_hits.clear();
                }
                if (!is_rev_strand) {
                    int fb_err = std::min(d, true_sc);
                    int prev_begin = -1;
                    for (int rel_end : tmp_ends) {
                        int local_end = win_start + rel_end;
                        int local_begin = myers_find_begin(q_up, L, tseq, local_end, fb_err);
                        if (local_begin != prev_begin) {
                            best_tile_hits.push_back({tid, static_cast<uint16_t>(local_begin)});
                            prev_begin = local_begin;
                        }
                    }
                } else {
                    int prev_begin = -1;
                    for (int rel_end : tmp_ends) {
                        int local_begin = win_end - rel_end;
                        if (local_begin >= 0 && local_begin != prev_begin) {
                            best_tile_hits.push_back({tid, static_cast<uint16_t>(local_begin)});
                            prev_begin = local_begin;
                        }
                    }
                }
            }
        }
    }

    // Reset touched tiles
    for (uint32_t tid : ws.touched_tiles) {
        ws.tile_hits[tid] = 0;
        ws.tile_last_seed[tid] = 0xFFFF;
    }
}

// Fallback for reads shorter than 14 bp or longer than MAX_TILE_READ_LEN (248 bp)
static void align_direct_full(const RefIndex& idx,
                              AlignerWorkspace& ws,
                              const char* qname, size_t qname_len,
                              const char* seq, int L, int max_err,
                              AlignResult& out) {
    make_revcomp(seq, L, ws.rc_buf);
    const char* strands[2] = {seq, ws.rc_buf.c_str()};
    int best_err = max_err;
    std::vector<AlleleHit> hits_buf;
    std::vector<int> tmp_ends;

    for (int st = 0; st < 2; ++st) {
        const char* q = strands[st];
        for (uint32_t ai = 0; ai < idx.alleles.size(); ++ai) {
            const auto& m = idx.alleles[ai];
            const char* aseq = idx.allele_seqs.data() + m.seq_offset;
            int true_sc = best_err + 1;
            int d = myers_semiglobal_best(q, L, aseq, m.seq_len, best_err, tmp_ends, true, &true_sc);
            if (d <= best_err) {
                if (d < best_err) {
                    best_err = d;
                    hits_buf.clear();
                }
                int fb_err = std::min(d, true_sc);
                int prev_b = -1;
                for (int ep : tmp_ends) {
                    int b = myers_find_begin(q, L, aseq, ep, fb_err);
                    if (b != prev_b) {
                        hits_buf.push_back({static_cast<uint16_t>(ai), static_cast<uint16_t>(b + 1)});
                        prev_b = b;
                    }
                }
            }
        }
    }

    if (hits_buf.empty() || hits_buf.size() > 99999u) return;

    // Deduplicate per allele (keep highest pos matching sorted SAM overwrite)
    ws.hit_alleles.clear();
    for (const auto& h : hits_buf) {
        if (ws.allele_pos[h.allele_id] == 0) {
            ws.hit_alleles.push_back(h.allele_id);
        }
        if (h.pos_1based > ws.allele_pos[h.allele_id]) {
            ws.allele_pos[h.allele_id] = h.pos_1based;
        }
    }
    uint32_t hit_off = static_cast<uint32_t>(out.hits.size());
    for (uint16_t aid : ws.hit_alleles) {
        out.hits.push_back({aid, ws.allele_pos[aid]});
        ws.allele_pos[aid] = 0;
    }
    MappedRead mr;
    mr.qname.assign(qname, qname_len);
    mr.read_len = static_cast<uint16_t>(L);
    mr.mismatches = static_cast<uint16_t>(best_err);
    mr.hit_offset = hit_off;
    mr.hit_count = static_cast<uint32_t>(ws.hit_alleles.size());
    out.reads.push_back(std::move(mr));
}

void align_single_read(const RefIndex& idx,
                       AlignerWorkspace& ws,
                       const char* qname, size_t qname_len,
                       const char* seq, int L,
                       AlignResult& out) {
    if (L <= 0) return;
    const int max_err = razers3_max_errors(L);

    // Very short or very long reads -> direct fallback (100% exact)
    if (L < 14 || L > static_cast<int>(MAX_TILE_READ_LEN)) {
        // For L > 248, still run Stage 1 14-mer filter first!
        if (L > static_cast<int>(MAX_TILE_READ_LEN)) {
            const int p = max_err + 1;
            const int seg = L / p;
            bool pass1 = false;
            int bad = 0;
            for (int s = 0; s < p; ++s) {
                uint32_t k14 = 0;
                if (!encode_kmer(seq + s * seg, 14, k14)) {
                    if (++bad > max_err) return;
                    continue;
                }
                if (idx.has_kmer14(k14)) { pass1 = true; break; }
            }
            if (!pass1) return;
        }
        align_direct_full(idx, ws, qname, qname_len, seq, L, max_err, out);
        return;
    }

    const int p = max_err + 1;
    const int seg = L / p;

    // ===== STAGE 1: 32 MB L3-cache-resident 14-mer bitset (both strands) =====
    bool pass1 = false;
    int bad14 = 0;
    for (int s = 0; s < p; ++s) {
        uint32_t k14 = 0;
        if (!encode_kmer(seq + s * seg, 14, k14)) {
            if (++bad14 > max_err) return;
            continue;
        }
        if (idx.has_kmer14(k14)) {
            pass1 = true;
            break;
        }
    }
    if (!pass1) return;

    // ===== STAGE 2: 16-mer hash filter with strand mask (for L >= 34) =====
    uint8_t strand_mask = 3u;
    int k_verify = 14;
    if (L >= 34) {
        k_verify = 16;
        strand_mask = 0u;
        int bad16 = 0;
        for (int s = 0; s < p; ++s) {
            uint32_t k16 = 0;
            if (!encode_kmer(seq + s * seg, 16, k16)) {
                if (++bad16 > max_err) return;
                continue;
            }
            strand_mask |= idx.lookup_kmer16_strand(k16);
        }
        if (strand_mask == 0u) return;
    } else {
        std::call_once(g_inv14_once, [&]() { idx.ensure_inv14_built(); });
    }

    // ===== STAGE 3: Unique-Tile seeded exact Myers verification =====
    int best_err = max_err;
    std::vector<TileHitRec> fwd_hits, rev_hits;
    std::vector<int> tmp_ends;
    tmp_ends.reserve(16);

    int fwd_best = max_err + 1;
    if (strand_mask & 1u) {
        verify_strand_tiled(idx, ws, seq, seq, L, max_err, k_verify, false, best_err, fwd_hits, tmp_ends);
        if (!fwd_hits.empty()) fwd_best = best_err;
    }

    if (strand_mask & 2u) {
        make_revcomp(seq, L, ws.rc_buf);
        int before_rev_best = best_err;
        verify_strand_tiled(idx, ws, ws.rc_buf.c_str(), seq, L, max_err, k_verify, true, best_err, rev_hits, tmp_ends);
        if (!rev_hits.empty() && best_err < before_rev_best) {
            fwd_hits.clear();
        } else if (!rev_hits.empty() && !fwd_hits.empty() && best_err < fwd_best) {
            fwd_hits.clear();
        }
    }

    if (fwd_hits.empty() && rev_hits.empty()) return;

    // Expand tile hits -> allele hits with exact tile ownership deduplication
    ws.hit_alleles.clear();
    uint32_t total_alignments = 0;

    auto expand_hits = [&](const std::vector<TileHitRec>& thits) {
        for (const auto& th : thits) {
            const TileInfo& ti = idx.tiles[th.tile_id];
            const TileOcc* occs = idx.tile_occs.data() + ti.occ_offset;
            for (uint32_t i = 0; i < ti.occ_count; ++i) {
                const TileOcc& occ = occs[i];
                if (th.local_begin < TILE_S || occ.is_last_tile) {
                    uint16_t pos1 = static_cast<uint16_t>(occ.tile_start + th.local_begin + 1);
                    ++total_alignments;
                    uint16_t aid = occ.allele_id;
                    if (ws.allele_pos[aid] == 0) {
                        ws.hit_alleles.push_back(aid);
                        ws.allele_pos[aid] = pos1;
                    } else if (pos1 > ws.allele_pos[aid]) {
                        ws.allele_pos[aid] = pos1;
                    }
                }
            }
        }
    };

    expand_hits(fwd_hits);
    expand_hits(rev_hits);

    // RazerS3 -m 99999 -pa (purge-ambiguous)
    if (total_alignments > 99999u || ws.hit_alleles.empty()) {
        for (uint16_t aid : ws.hit_alleles) ws.allele_pos[aid] = 0;
        ws.hit_alleles.clear();
        return;
    }

    uint32_t hit_off = static_cast<uint32_t>(out.hits.size());
    out.hits.reserve(hit_off + ws.hit_alleles.size());
    for (uint16_t aid : ws.hit_alleles) {
        out.hits.push_back({aid, ws.allele_pos[aid]});
        ws.allele_pos[aid] = 0;
    }

    MappedRead mr;
    mr.qname.assign(qname, qname_len);
    mr.read_len = static_cast<uint16_t>(L);
    mr.mismatches = static_cast<uint16_t>(best_err);
    mr.hit_offset = hit_off;
    mr.hit_count = static_cast<uint32_t>(ws.hit_alleles.size());
    out.reads.push_back(std::move(mr));
}

} // namespace fast_optitype
