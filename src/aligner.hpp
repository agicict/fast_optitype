#pragma once
#include "ref_index.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace fast_optitype {

struct AlleleHit {
    uint16_t allele_id;
    uint16_t pos_1based; // SAM 1-based start position (matches aln.reference_start + 1)
};

struct MappedRead {
    std::string qname;
    uint16_t read_len;
    uint16_t mismatches; // exact edit distance (NM tag)
    uint32_t hit_offset; // offset into AlignResult::hits
    uint32_t hit_count;  // number of distinct alleles hit
};

struct AlignResult {
    std::vector<MappedRead> reads;
    std::vector<AlleleHit> hits;

    void clear() {
        reads.clear();
        hits.clear();
    }

    void merge_from(AlignResult& other) {
        uint32_t base = static_cast<uint32_t>(hits.size());
        hits.insert(hits.end(), other.hits.begin(), other.hits.end());
        reads.reserve(reads.size() + other.reads.size());
        for (auto& r : other.reads) {
            r.hit_offset += base;
            reads.push_back(std::move(r));
        }
        other.clear();
    }
};

// Thread-local scratch workspace to guarantee zero heap allocations on non-HLA reads
struct AlignerWorkspace {
    std::vector<uint8_t> tile_hits;
    std::vector<uint16_t> tile_last_seed;
    std::vector<int16_t> tile_min_diag;
    std::vector<int16_t> tile_max_diag;
    std::vector<uint32_t> touched_tiles;
    std::vector<std::vector<uint32_t>> buckets;
    std::vector<uint16_t> allele_pos;      // indexed by allele_id, 0 = not hit
    std::vector<uint16_t> hit_alleles;
    std::string rc_buf;

    void init(size_t num_tiles, size_t num_alleles) {
        tile_hits.assign(num_tiles, 0);
        tile_last_seed.assign(num_tiles, 0xFFFF);
        tile_min_diag.assign(num_tiles, 0);
        tile_max_diag.assign(num_tiles, 0);
        touched_tiles.clear();
        touched_tiles.reserve(4096);
        buckets.resize(32);
        allele_pos.assign(num_alleles, 0);
        hit_alleles.clear();
        hit_alleles.reserve(4096);
        rc_buf.reserve(512);
    }
};

// Exact razers3 -i 97 max error threshold: floor(L * (1.0 - 97.0 / 100.0))
inline int razers3_max_errors(int read_len) noexcept {
    return static_cast<int>(read_len * (1.0 - 97.0 / 100.0));
}

// Myers 64-bit bit-vector semi-global edit distance.
// Exposed for direct unit/property testing against O(m*n) DP oracle.
// When razers3_diag_end=true, enforces SeqAn 2.4.0 RazerS3 end-of-alignment rule:
// alignment ends with query[m-1] aligned diagonally to text[j] (reproducing exact RazerS3 right-end NM).
int myers_semiglobal_best(const char* query, int m,
                          const char* text, int n,
                          int max_err,
                          std::vector<int>& best_end_positions,
                          bool razers3_diag_end = false,
                          int* out_true_score = nullptr);

// Reverse Myers findBegin: given alignment ending at text[0..end_pos) with distance target_err,
// returns the leftmost 0-based begin position in text achieving edit distance == target_err.
int myers_find_begin(const char* query, int m,
                     const char* text, int end_pos,
                     int target_err);

// Ultra-fast inline Stage 1 (L2 Bloom + 14-mer bitset) prefilter: returns false for 99.83% of non-HLA reads
// in ~8 ns with zero heap allocations and before parsing qname!
inline bool passes_stage1_prefilter(const RefIndex& idx, const char* seq, int L) noexcept {
    if (L < 14) return L > 0;
    const int max_err = razers3_max_errors(L);
    const int p = max_err + 1;
    const int seg = L / p;
    const uint64_t* bloom = idx.bloom14.data();
    const uint64_t* bset = idx.kmer14_bitset.data();
    int bad = 0;
    for (int s = 0; s < p; ++s) {
        const uint8_t* sp = reinterpret_cast<const uint8_t*>(seq + s * seg);
        uint32_t v = 0;
        uint32_t any_bad = 0;
        // Unrolled 14-base 2-bit pack (branchless!)
        uint8_t b0 = BASE_TO_2BIT[sp[0]];   any_bad |= b0; v = b0;
        uint8_t b1 = BASE_TO_2BIT[sp[1]];   any_bad |= b1; v = (v << 2) | b1;
        uint8_t b2 = BASE_TO_2BIT[sp[2]];   any_bad |= b2; v = (v << 2) | b2;
        uint8_t b3 = BASE_TO_2BIT[sp[3]];   any_bad |= b3; v = (v << 2) | b3;
        uint8_t b4 = BASE_TO_2BIT[sp[4]];   any_bad |= b4; v = (v << 2) | b4;
        uint8_t b5 = BASE_TO_2BIT[sp[5]];   any_bad |= b5; v = (v << 2) | b5;
        uint8_t b6 = BASE_TO_2BIT[sp[6]];   any_bad |= b6; v = (v << 2) | b6;
        uint8_t b7 = BASE_TO_2BIT[sp[7]];   any_bad |= b7; v = (v << 2) | b7;
        uint8_t b8 = BASE_TO_2BIT[sp[8]];   any_bad |= b8; v = (v << 2) | b8;
        uint8_t b9 = BASE_TO_2BIT[sp[9]];   any_bad |= b9; v = (v << 2) | b9;
        uint8_t b10 = BASE_TO_2BIT[sp[10]]; any_bad |= b10; v = (v << 2) | b10;
        uint8_t b11 = BASE_TO_2BIT[sp[11]]; any_bad |= b11; v = (v << 2) | b11;
        uint8_t b12 = BASE_TO_2BIT[sp[12]]; any_bad |= b12; v = (v << 2) | b12;
        uint8_t b13 = BASE_TO_2BIT[sp[13]]; any_bad |= b13; v = (v << 2) | b13;
        if (__builtin_expect(any_bad > 3u, 0)) {
            if (++bad > max_err) return false;
            continue;
        }
        uint32_t bh = (v * 0x9E3779B1u) >> 10;
        if (__builtin_expect((bloom[bh >> 6] >> (bh & 63)) & 1ULL, 0)) {
            if ((bset[v >> 6] >> (v & 63)) & 1ULL) return true;
        }
    }
    return false;
}

// Align a single read (clipped qname, seq pointer, seq_len).
// Extremely fast inline Stage 1 + Stage 2 rejection; Stage 3 Myers exact verification only on candidates.
void align_single_read(const RefIndex& idx,
                       AlignerWorkspace& ws,
                       const char* qname, size_t qname_len,
                       const char* seq, int seq_len,
                       AlignResult& out);

} // namespace fast_optitype
