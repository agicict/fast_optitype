#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace fast_optitype {

static constexpr uint32_t INDEX_MAGIC = 0x464F5054; // "FOPT"
static constexpr uint32_t INDEX_VERSION = 1;
static constexpr uint32_t TILE_W = 384;
static constexpr uint32_t TILE_S = 128;
static constexpr uint32_t MAX_TILE_READ_LEN = 248; // L + floor(0.03*L) <= 255 < TILE_W - TILE_S = 256
static constexpr uint32_t KMER14_BITS = 28;
static constexpr uint32_t KMER14_WORDS = (1u << KMER14_BITS) / 64u; // 4,194,304 uint64_t = 32 MB

struct ExonSpan {
    uint16_t start;  // 1-based padded start (matching OptiType plot_coverage i_start=1)
    uint16_t length;
};

struct AlleleMeta {
    std::string id;          // e.g. "HLA00001" or "HLA02169_HLA00001"
    std::string type_str;    // e.g. "A*01:01:01:01"
    std::string four_digit;  // e.g. "A*01:01"
    std::string plot_title;  // e.g. "A*01:01:01:01" or "A*01:01 (introns from ...)"
    char locus;              // 'A','B','C','E','F','G','H','J','K','L','V'
    uint8_t flags;
    uint8_t is_frequent;     // matches OptiTypePipeline.py is_frequent()
    uint8_t is_reconstructed;// '_' in id
    uint16_t seq_len;        // length in FASTA reference
    uint16_t feature_len;    // sum of feature lengths in features_used (for coverage plot)
    uint32_t seq_offset;     // offset in RefIndex::allele_seqs
    uint32_t exon_offset;    // offset in RefIndex::exon_spans
    uint16_t exon_count;     // count in RefIndex::exon_spans
};

struct TileOcc {
    uint16_t allele_id;
    uint16_t tile_start;
    uint8_t is_last_tile;
    uint8_t pad;
};

struct TileInfo {
    uint32_t seq_offset;     // offset in RefIndex::tile_seqs
    uint16_t len;
    uint32_t occ_offset;     // offset in RefIndex::tile_occs
    uint32_t occ_count;
};

// Stage 2 hash entry: key = (kmer16 << 2) | strand_mask (strand_mask in {1,2,3}, so 0 = empty)
// Stage 3 inverted index hash entry: maps forward 16-mer -> (posting_offset, posting_count)
struct Kmer16InvSlot {
    uint32_t key_plus1;      // kmer16 + 1? No, use 64-bit or separate flag; wait: kmer16 is 32-bit, so pack with count!
    uint32_t post_offset;
    uint32_t post_count;     // 0 means empty slot! (Every indexed k-mer has post_count >= 1)
};

// Same for 14-mer inverted index (used for short reads 14 <= L <= 33)
struct Kmer14InvSlot {
    uint32_t key;            // 28-bit kmer14
    uint32_t post_offset;
    uint32_t post_count;     // 0 means empty slot!
};

struct RefIndex {
    bool is_rna = false;
    std::vector<AlleleMeta> alleles;
    std::string allele_seqs;           // concatenated ACGT uppercase sequences
    std::vector<ExonSpan> exon_spans;

    // Stage 0: 512 KB L2-cache-resident 14-mer Bloom pre-filter (2^22 bits = 65536 uint64_t, 97.75% L2 reject!)
    static constexpr uint32_t BLOOM14_WORDS = (1u << 22) / 64u;
    std::vector<uint64_t> bloom14;

    // Stage 1: 32 MB L3-cache-resident 14-mer bitset (reconstructed in <1ms from kmer14_list)
    std::vector<uint32_t> kmer14_list;
    std::vector<uint64_t> kmer14_bitset;

    // Stage 2: Open-addressing hash table of 16-mers (both strands, (kmer16 << 2) | strand_mask; 0 = empty)
    uint32_t kmer16_filter_mask = 0;
    std::vector<uint64_t> kmer16_filter_table;

    // Stage 3: Unique tiles + inverted indexes (forward strand of tiles only)
    std::vector<TileInfo> tiles;
    std::string tile_seqs;
    std::vector<TileOcc> tile_occs;

    // 16-mer inverted index into tiles: postings hold (tile_id << 10) | local_offset
    uint32_t inv16_mask = 0;
    std::vector<Kmer16InvSlot> inv16_table;
    std::vector<uint32_t> inv16_postings;

    // 14-mer inverted index into tiles (built lazily only if short reads 14 <= L <= 33 exist)
    mutable uint32_t inv14_mask = 0;
    mutable std::vector<Kmer14InvSlot> inv14_table;
    mutable std::vector<uint32_t> inv14_postings;
    void ensure_inv14_built() const;

    // Fast lookup helpers: L2-resident 512KB Bloom pre-filter before 32MB exact 14-mer bitset!
    inline bool has_kmer14(uint32_t k14) const noexcept {
        uint32_t bh = (k14 * 0x9E3779B1u) >> 10; // 22-bit index into 512 KB L2-resident Bloom
        if (!((bloom14[bh >> 6] >> (bh & 63)) & 1ULL)) return false;
        return (kmer14_bitset[k14 >> 6] >> (k14 & 63)) & 1ULL;
    }

    inline uint8_t lookup_kmer16_strand(uint32_t k16) const noexcept {
        uint32_t h = (k16 * 0x9E3779B1u) & kmer16_filter_mask;
        while (true) {
            uint64_t v = kmer16_filter_table[h];
            if (v == 0) return 0;
            if (static_cast<uint32_t>(v >> 2) == k16) return static_cast<uint8_t>(v & 3ULL);
            h = (h + 1) & kmer16_filter_mask;
        }
    }

    inline const Kmer16InvSlot* lookup_inv16(uint32_t k16) const noexcept {
        uint32_t h = (k16 * 0x9E3779B1u) & inv16_mask;
        while (true) {
            const Kmer16InvSlot& s = inv16_table[h];
            if (s.post_count == 0) return nullptr;
            if (s.key_plus1 == k16) return &s;
            h = (h + 1) & inv16_mask;
        }
    }

    inline const Kmer14InvSlot* lookup_inv14(uint32_t k14) const noexcept {
        uint32_t h = (k14 * 0x9E3779B1u) & inv14_mask;
        while (true) {
            const Kmer14InvSlot& s = inv14_table[h];
            if (s.post_count == 0) return nullptr;
            if (s.key == k14) return &s;
            h = (h + 1) & inv14_mask;
        }
    }

    bool build_from_files(const std::string& fasta_path,
                          const std::string& table_tsv_path,
                          const std::string& features_tsv_path,
                          bool rna_mode);

    bool save_binary(const std::string& bin_path) const;
    bool load_binary(const std::string& bin_path);
};

// Base encoding LUT: A=0, C=1, G=2, T=3, other=4
extern const uint8_t BASE_TO_2BIT[256];
extern const char COMP_BASE[256];

inline uint32_t revcomp_kmer(uint32_t kmer, int k) noexcept {
    uint32_t rc = 0;
    for (int i = 0; i < k; ++i) {
        rc = (rc << 2) | (3u - (kmer & 3u));
        kmer >>= 2;
    }
    return rc;
}

} // namespace fast_optitype
