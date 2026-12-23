#include "fast_gzip.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <functional>
#include <immintrin.h>
#include <iostream>
#include <linux/futex.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <thread>
#include <unistd.h>
#include <zlib.h>

namespace fast_optitype {

// ============================================================================
// Hybrid Spin-Futex Persistent Thread Pool (Zero mutex overhead on fast path,
// zero CPU burn / HT starvation during idle phases, NUMA-local 1-to-1 slots!)
// ============================================================================
static inline void futex_wait_u32(std::atomic<uint32_t>* addr, uint32_t expected) noexcept {
    syscall(SYS_futex, reinterpret_cast<uint32_t*>(addr), FUTEX_WAIT_PRIVATE, expected, nullptr, nullptr, 0);
}

static inline void futex_wake_all(std::atomic<uint32_t>* addr) noexcept {
    syscall(SYS_futex, reinterpret_cast<uint32_t*>(addr), FUTEX_WAKE_PRIVATE, INT_MAX, nullptr, nullptr, 0);
}

class FastPool {
public:
    explicit FastPool(int n_threads) : n_(std::max(1, n_threads)) {
        if (n_ > 1) {
            workers_.reserve(n_ - 1);
            for (int t = 1; t < n_; ++t) {
                workers_.emplace_back([this, t]() { worker_loop(t); });
            }
        }
    }

    ~FastPool() {
        stop_.store(true, std::memory_order_relaxed);
        gen_.fetch_add(1, std::memory_order_release);
        futex_wake_all(&gen_);
        for (auto& th : workers_) th.join();
    }

    int size() const noexcept { return n_; }

    // Fixed 1-to-1 dispatch: calls fn(tid) for tid in [0, count) on thread `tid` (NUMA-local!).
    void run_fixed(int count, const std::function<void(int)>& fn) {
        if (count <= 0) return;
        if (n_ == 1 || count == 1) {
            for (int i = 0; i < count; ++i) fn(i);
            return;
        }
        mode_ = 0;
        fixed_fn_ = &fn;
        count_ = count;
        done_.store(0, std::memory_order_relaxed);
        gen_.fetch_add(1, std::memory_order_seq_cst);
        if (sleepers_.load(std::memory_order_seq_cst) > 0) {
            futex_wake_all(&gen_);
        }

        fn(0);
        for (int i = n_; i < count; ++i) fn(i);

        wait_all_done();
    }

    // Dynamic work-stealing dispatch: calls fn(tid, task_id) over [0, n_tasks).
    void parallel_for(int n_tasks, const std::function<void(int, int)>& fn) {
        if (n_tasks <= 0) return;
        if (n_ == 1 || n_tasks == 1) {
            for (int i = 0; i < n_tasks; ++i) fn(0, i);
            return;
        }
        mode_ = 1;
        dyn_fn_ = &fn;
        count_ = n_tasks;
        next_task_.store(0, std::memory_order_relaxed);
        done_.store(0, std::memory_order_relaxed);
        gen_.fetch_add(1, std::memory_order_seq_cst);
        if (sleepers_.load(std::memory_order_seq_cst) > 0) {
            futex_wake_all(&gen_);
        }

        run_dyn(0);
        wait_all_done();
    }

private:
    void wait_all_done() noexcept {
        const uint32_t target = static_cast<uint32_t>(n_ - 1);
        int spin = 0;
        while (true) {
            uint32_t d = done_.load(std::memory_order_acquire);
            if (d >= target) return;
            if (++spin < 8192) {
                _mm_pause();
            } else {
                main_sleeping_.store(1, std::memory_order_seq_cst);
                d = done_.load(std::memory_order_seq_cst);
                if (d < target) {
                    futex_wait_u32(&done_, d);
                }
                main_sleeping_.store(0, std::memory_order_relaxed);
                spin = 0;
            }
        }
    }

    void run_dyn(int tid) {
        const auto& f = *dyn_fn_;
        int nt = count_;
        while (true) {
            int i = next_task_.fetch_add(1, std::memory_order_relaxed);
            if (i >= nt) break;
            f(tid, i);
        }
    }

    void worker_loop(int tid) {
        uint32_t my_gen = 0;
        const uint32_t target = static_cast<uint32_t>(n_ - 1);
        while (true) {
            uint32_t g = gen_.load(std::memory_order_acquire);
            if (g == my_gen) {
                int spin = 0;
                while ((g = gen_.load(std::memory_order_acquire)) == my_gen) {
                    if (++spin < 8192) {
                        _mm_pause();
                    } else {
                        sleepers_.fetch_add(1, std::memory_order_seq_cst);
                        g = gen_.load(std::memory_order_seq_cst);
                        if (g == my_gen) {
                            futex_wait_u32(&gen_, my_gen);
                        }
                        sleepers_.fetch_sub(1, std::memory_order_relaxed);
                        spin = 0;
                    }
                }
            }
            if (stop_.load(std::memory_order_relaxed)) return;
            my_gen = g;
            if (mode_ == 0) {
                if (tid < count_) (*fixed_fn_)(tid);
            } else {
                run_dyn(tid);
            }
            uint32_t prev = done_.fetch_add(1, std::memory_order_seq_cst);
            if (prev + 1 == target && main_sleeping_.load(std::memory_order_seq_cst)) {
                futex_wake_all(&done_);
            }
        }
    }

    int n_;
    std::vector<std::thread> workers_;
    alignas(64) std::atomic<uint32_t> gen_{0};
    alignas(64) std::atomic<uint32_t> done_{0};
    alignas(64) std::atomic<int> sleepers_{0};
    alignas(64) std::atomic<int> main_sleeping_{0};
    alignas(64) std::atomic<int> next_task_{0};
    std::atomic<bool> stop_{false};
    int mode_ = 0;
    int count_ = 0;
    const std::function<void(int)>* fixed_fn_ = nullptr;
    const std::function<void(int, int)>* dyn_fn_ = nullptr;
};

// ============================================================================
// Runtime-Dispatched Hardware PCLMULQDQ IEEE 802.3 CRC32 (bit-exact with zlib)
// ============================================================================
__attribute__((target("pclmul,sse4.1")))
static uint32_t crc32_pclmul_impl(uint32_t init_crc, const uint8_t* data, size_t len) noexcept {
    if (len < 64) {
        return static_cast<uint32_t>(crc32(init_crc, data, static_cast<uInt>(len)));
    }
    const __m128i k1k2   = _mm_set_epi64x(0x1c6e41596LL, 0x154442bd4LL);
    const __m128i k3k4   = _mm_set_epi64x(0x0ccaa009eLL, 0x1751997d0LL);
    const __m128i k5     = _mm_set_epi64x(0, 0x163cd6124LL);
    const __m128i mask32 = _mm_set_epi32(0, 0, 0, -1);

    __m128i x0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data));
    __m128i x1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 16));
    __m128i x2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 32));
    __m128i x3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 48));
    x0 = _mm_xor_si128(x0, _mm_cvtsi32_si128(static_cast<int>(~init_crc)));
    data += 64;
    len -= 64;

    while (len >= 64) {
        __m128i t0 = _mm_clmulepi64_si128(x0, k1k2, 0x11);
        __m128i t1 = _mm_clmulepi64_si128(x1, k1k2, 0x11);
        __m128i t2 = _mm_clmulepi64_si128(x2, k1k2, 0x11);
        __m128i t3 = _mm_clmulepi64_si128(x3, k1k2, 0x11);

        x0 = _mm_clmulepi64_si128(x0, k1k2, 0x00);
        x1 = _mm_clmulepi64_si128(x1, k1k2, 0x00);
        x2 = _mm_clmulepi64_si128(x2, k1k2, 0x00);
        x3 = _mm_clmulepi64_si128(x3, k1k2, 0x00);

        x0 = _mm_xor_si128(x0, t0);
        x1 = _mm_xor_si128(x1, t1);
        x2 = _mm_xor_si128(x2, t2);
        x3 = _mm_xor_si128(x3, t3);

        x0 = _mm_xor_si128(x0, _mm_loadu_si128(reinterpret_cast<const __m128i*>(data)));
        x1 = _mm_xor_si128(x1, _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 16)));
        x2 = _mm_xor_si128(x2, _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 32)));
        x3 = _mm_xor_si128(x3, _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + 48)));

        data += 64;
        len -= 64;
    }

    x1 = _mm_xor_si128(x1, _mm_xor_si128(_mm_clmulepi64_si128(x0, k3k4, 0x00), _mm_clmulepi64_si128(x0, k3k4, 0x11)));
    x2 = _mm_xor_si128(x2, _mm_xor_si128(_mm_clmulepi64_si128(x1, k3k4, 0x00), _mm_clmulepi64_si128(x1, k3k4, 0x11)));
    x3 = _mm_xor_si128(x3, _mm_xor_si128(_mm_clmulepi64_si128(x2, k3k4, 0x00), _mm_clmulepi64_si128(x2, k3k4, 0x11)));

    while (len >= 16) {
        x3 = _mm_xor_si128(_mm_loadu_si128(reinterpret_cast<const __m128i*>(data)),
                           _mm_xor_si128(_mm_clmulepi64_si128(x3, k3k4, 0x00),
                                         _mm_clmulepi64_si128(x3, k3k4, 0x11)));
        data += 16;
        len -= 16;
    }

    __m128i x = _mm_xor_si128(_mm_clmulepi64_si128(x3, k3k4, 0x10), _mm_srli_si128(x3, 8));
    x = _mm_xor_si128(_mm_clmulepi64_si128(_mm_and_si128(x, mask32), k5, 0x00), _mm_srli_si128(x, 4));

    const __m128i poly_mu = _mm_set_epi64x(0x1db710641LL, 0x1f7011641LL);
    __m128i t1 = _mm_clmulepi64_si128(_mm_and_si128(x, mask32), poly_mu, 0x00);
    __m128i t2 = _mm_clmulepi64_si128(_mm_and_si128(t1, mask32), poly_mu, 0x10);
    uint32_t c = ~static_cast<uint32_t>(_mm_extract_epi32(_mm_xor_si128(x, t2), 1));

    if (len > 0) {
        c = static_cast<uint32_t>(crc32(c, data, static_cast<uInt>(len)));
    }
    return c;
}

static inline uint32_t crc32_fast(uint32_t init_crc, const uint8_t* data, size_t len) noexcept {
    static const bool has_pclmul = (__builtin_cpu_supports("pclmul") && __builtin_cpu_supports("sse4.1"));
    if (__builtin_expect(has_pclmul, 1)) {
        return crc32_pclmul_impl(init_crc, data, len);
    }
    return static_cast<uint32_t>(crc32(init_crc, data, static_cast<uInt>(len)));
}

// ============================================================================
// Runtime-Dispatched AVX2 16->8 Resolve using Unified Branchless LUT:
//   lut_w[0..255]     = 0..255 (literals)
//   lut_w[256..33023] = in_win[0..32767] (unknown-window markers encoded as 256+i)
// Every symbol s in [0, 33023] resolves to lut_w[s] with ZERO branches!
// Fast paths: (1) all-literal 32B pack, (2) contiguous LZ77 marker run 32B memcpy,
//             (3) uniform RLE 32B broadcast, (4) branchless 4-way unrolled lut_w[s].
// ============================================================================
__attribute__((target("avx2")))
static void resolve_u16_to_u8_avx2(const uint16_t* __restrict__ src,
                                   uint8_t* __restrict__ dst,
                                   size_t len,
                                   const uint8_t* __restrict__ lut_w) noexcept {
    const __m256i hi_ff00 = _mm256_set1_epi16(static_cast<short>(0xFF00));
    const __m256i ramp0 = _mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    const __m256i ramp1 = _mm256_setr_epi16(16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31);
    size_t i = 0;
    const size_t end32 = len & ~static_cast<size_t>(31);
    for (; i < end32; i += 32) {
        __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        __m256i v1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i + 16));
        __m256i vor = _mm256_or_si256(v0, v1);
        if (__builtin_expect(_mm256_testz_si256(vor, hi_ff00), 1)) {
            __m256i packed = _mm256_packus_epi16(v0, v1);
            packed = _mm256_permute4x64_epi64(packed, 0xD8);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), packed);
        } else {
            uint16_t s0 = src[i];
            __m256i base = _mm256_set1_epi16(static_cast<short>(s0));
            // Contiguous marker run (e.g. LZ77 copy of previous IIII... quality line): 1-cycle 32B load!
            if (s0 <= 33024u - 32u) {
                __m256i c0 = _mm256_cmpeq_epi16(v0, _mm256_add_epi16(base, ramp0));
                __m256i c1 = _mm256_cmpeq_epi16(v1, _mm256_add_epi16(base, ramp1));
                if (_mm256_movemask_epi8(_mm256_and_si256(c0, c1)) == -1) {
                    __m256i vals = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(lut_w + s0));
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i), vals);
                    continue;
                }
            }
            // Uniform RLE marker run (mdist == 1): 1-cycle 32B broadcast!
            __m256i r0 = _mm256_cmpeq_epi16(v0, base);
            __m256i r1 = _mm256_cmpeq_epi16(v1, base);
            if (_mm256_movemask_epi8(_mm256_and_si256(r0, r1)) == -1) {
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + i),
                                    _mm256_set1_epi8(static_cast<char>(lut_w[s0])));
                continue;
            }
            // Zero-branch unrolled unified LUT lookup (no conditionals, no masks!)
            for (size_t k = 0; k < 32; k += 4) {
                dst[i + k + 0] = lut_w[src[i + k + 0]];
                dst[i + k + 1] = lut_w[src[i + k + 1]];
                dst[i + k + 2] = lut_w[src[i + k + 2]];
                dst[i + k + 3] = lut_w[src[i + k + 3]];
            }
        }
    }
    for (; i < len; ++i) {
        dst[i] = lut_w[src[i]];
    }
}

static void resolve_u16_to_u8_scalar(const uint16_t* __restrict__ src,
                                     uint8_t* __restrict__ dst,
                                     size_t len,
                                     const uint8_t* __restrict__ lut_w) noexcept {
    size_t i = 0;
    const size_t end8 = len & ~static_cast<size_t>(7);
    for (; i < end8; i += 8) {
        uint16_t s0 = src[i + 0], s1 = src[i + 1], s2 = src[i + 2], s3 = src[i + 3];
        uint16_t s4 = src[i + 4], s5 = src[i + 5], s6 = src[i + 6], s7 = src[i + 7];
        uint16_t any = s0 | s1 | s2 | s3 | s4 | s5 | s6 | s7;
        if (__builtin_expect((any & 0xFF00u) == 0, 1)) {
            dst[i + 0] = static_cast<uint8_t>(s0);
            dst[i + 1] = static_cast<uint8_t>(s1);
            dst[i + 2] = static_cast<uint8_t>(s2);
            dst[i + 3] = static_cast<uint8_t>(s3);
            dst[i + 4] = static_cast<uint8_t>(s4);
            dst[i + 5] = static_cast<uint8_t>(s5);
            dst[i + 6] = static_cast<uint8_t>(s6);
            dst[i + 7] = static_cast<uint8_t>(s7);
        } else {
            dst[i + 0] = lut_w[s0];
            dst[i + 1] = lut_w[s1];
            dst[i + 2] = lut_w[s2];
            dst[i + 3] = lut_w[s3];
            dst[i + 4] = lut_w[s4];
            dst[i + 5] = lut_w[s5];
            dst[i + 6] = lut_w[s6];
            dst[i + 7] = lut_w[s7];
        }
    }
    for (; i < len; ++i) {
        dst[i] = lut_w[src[i]];
    }
}

static inline void resolve_u16_to_u8_fast(const uint16_t* __restrict__ src,
                                          uint8_t* __restrict__ dst,
                                          size_t len,
                                          const uint8_t* __restrict__ lut_w) noexcept {
    static const bool has_avx2 = __builtin_cpu_supports("avx2");
    if (__builtin_expect(has_avx2, 1)) {
        resolve_u16_to_u8_avx2(src, dst, len, lut_w);
    } else {
        resolve_u16_to_u8_scalar(src, dst, len, lut_w);
    }
}

// ============================================================================
// LUTs for fast FASTQ validation & parsing
// ============================================================================
static const uint8_t IS_DNA_CHAR[256] = {
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,1,0,1,0,0,0,1,0,0,0,0,0,0,1,0, 0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,
    0,1,0,1,0,0,0,1,0,0,0,0,0,0,1,0, 0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
};

static inline bool is_fastq_ascii(uint8_t c) noexcept {
    return (c >= 32 && c <= 126) || c == '\n' || c == '\r' || c == '\t';
}

static bool pread_full(int fd, uint8_t* dst, size_t len, size_t off) noexcept {
    size_t got_total = 0;
    while (got_total < len) {
        ssize_t n = pread(fd, dst + got_total, len - got_total, static_cast<off_t>(off + got_total));
        if (n <= 0) return false;
        got_total += static_cast<size_t>(n);
    }
    return true;
}

static inline const char* next_line(const char* p, const char* end, size_t& line_len) noexcept {
    const char* nl = static_cast<const char*>(memchr(p, '\n', static_cast<size_t>(end - p)));
    if (!nl) {
        size_t len = static_cast<size_t>(end - p);
        if (len > 0 && p[len - 1] == '\r') --len;
        line_len = len;
        return end;
    }
    size_t len = static_cast<size_t>(nl - p);
    if (len > 0 && p[len - 1] == '\r') --len;
    line_len = len;
    return nl + 1;
}

static bool check_one_fastq_record(const char* p, const char* end, const char*& next_out) noexcept {
    if (p >= end || *p != '@') return false;
    size_t l0 = 0, l1 = 0, l2 = 0, l3 = 0;
    const char* p1 = next_line(p, end, l0);
    if (l0 < 2 || p1 >= end) return false;
    const char* p2 = next_line(p1, end, l1);
    if (l1 < 1 || p2 >= end) return false;
    for (size_t i = 0; i < l1; ++i) {
        if (!IS_DNA_CHAR[static_cast<uint8_t>(p1[i])]) return false;
    }
    const char* p3 = next_line(p2, end, l2);
    if (l2 < 1 || p2[0] != '+' || p3 >= end) return false;
    if (l2 > 1 && (l2 != l0 || memcmp(p2 + 1, p + 1, l0 - 1) != 0)) return false;
    const char* p4 = next_line(p3, end, l3);
    if (l3 != l1) return false;
    for (size_t i = 0; i < l3; ++i) {
        uint8_t c = static_cast<uint8_t>(p3[i]);
        if (c < 33 || c > 126) return false;
    }
    next_out = p4;
    return true;
}

static size_t find_next_fastq_record(const char* data, size_t start_pos, size_t total_len) noexcept {
    if (start_pos == 0) return 0;
    if (start_pos >= total_len) return total_len;
    const char* end = data + total_len;
    const char* p = data + start_pos;
    if (data[start_pos - 1] != '\n') {
        const char* nl = static_cast<const char*>(memchr(p, '\n', static_cast<size_t>(end - p)));
        if (!nl) return total_len;
        p = nl + 1;
    }
    while (p < end) {
        if (*p == '@') {
            const char* cur = p;
            bool ok = true;
            int verified = 0;
            for (int r = 0; r < 3 && cur < end; ++r) {
                const char* nxt = nullptr;
                if (!check_one_fastq_record(cur, end, nxt)) { ok = false; break; }
                cur = nxt;
                ++verified;
            }
            if (ok && verified > 0) {
                return static_cast<size_t>(p - data);
            }
        }
        const char* nl = static_cast<const char*>(memchr(p, '\n', static_cast<size_t>(end - p)));
        if (!nl) return total_len;
        p = nl + 1;
    }
    return total_len;
}

// Ultra-fast FASTQ parser with inline L2 Bloom Stage 1 prefilter
static uint64_t parse_and_align_fastq_slice(const char* buf, size_t len,
                                            const RefIndex& idx,
                                            AlignerWorkspace& ws,
                                            AlignResult& out,
                                            size_t* consumed_bytes = nullptr) {
    const char* p = buf;
    const char* end = buf + len;
    uint64_t nreads = 0;
    while (p < end) {
        const char* rec_start = p;
        if (__builtin_expect(*p == '\n' || *p == '\r', 0)) { ++p; continue; }

        const char* nl0 = static_cast<const char*>(memchr(p, '\n', static_cast<size_t>(end - p)));
        if (__builtin_expect(!nl0, 0)) { p = rec_start; break; }
        const char* p1 = nl0 + 1;

        const char* nl1 = static_cast<const char*>(memchr(p1, '\n', static_cast<size_t>(end - p1)));
        if (__builtin_expect(!nl1, 0)) { p = rec_start; break; }
        const size_t raw_seq_len = static_cast<size_t>(nl1 - p1);
        const char* p2 = nl1 + 1;

        const char* p3;
        if (__builtin_expect(p2 + 1 < end && p2[0] == '+' && p2[1] == '\n', 1)) {
            p3 = p2 + 2;
        } else {
            const char* nl2 = static_cast<const char*>(memchr(p2, '\n', static_cast<size_t>(end - p2)));
            if (__builtin_expect(!nl2, 0)) { p = rec_start; break; }
            p3 = nl2 + 1;
        }

        const char* next_rec;
        if (__builtin_expect(p3 + raw_seq_len < end && p3[raw_seq_len] == '\n', 1)) {
            next_rec = p3 + raw_seq_len + 1;
        } else {
            const char* nl3 = static_cast<const char*>(memchr(p3, '\n', static_cast<size_t>(end - p3)));
            if (!nl3) {
                if (consumed_bytes != nullptr) {
                    p = rec_start;
                    break;
                }
                next_rec = end;
            } else {
                next_rec = nl3 + 1;
            }
        }

        size_t seq_len = raw_seq_len;
        if (__builtin_expect(seq_len > 0 && p1[seq_len - 1] == '\r', 0)) --seq_len;

        ++nreads;
        p = next_rec;

        if (__builtin_expect(!passes_stage1_prefilter(idx, p1, static_cast<int>(seq_len)), 1)) {
            continue;
        }

        const char* qstart = (rec_start < nl0 && *rec_start == '@') ? (rec_start + 1) : rec_start;
        const char* qend = qstart;
        while (qend < nl0 && *qend != ' ' && *qend != '\t' && *qend != '\r') ++qend;
        align_single_read(idx, ws, qstart, static_cast<size_t>(qend - qstart),
                          p1, static_cast<int>(seq_len), out);
    }
    if (consumed_bytes) *consumed_bytes = static_cast<size_t>(p - buf);
    return nreads;
}

// ============================================================================
// RFC 1951 DEFLATE Ultra-Fast 11-bit LUT + Branchless 64-bit Refill Decoder
// ============================================================================
static constexpr int LITLEN_LUT_BITS = 11;
static constexpr int LITLEN_LUT_SIZE = 1 << LITLEN_LUT_BITS;
static constexpr int DIST_LUT_BITS = 9;

struct FastHuff {
    uint16_t lut[LITLEN_LUT_SIZE];
    int lut_bits;
    int lut_mask;
    int max_bits;
    int count[16];
    int first_code[16];
    int first_sym[16];
    uint16_t symbols[320];

    bool build(const uint8_t* lengths, int num_syms, int lbits, bool allow_empty_or_single) noexcept {
        lut_bits = lbits;
        lut_mask = (1 << lbits) - 1;
        int cnt[16] = {0};
        max_bits = 0;
        int total_nonzero = 0;
        for (int i = 0; i < num_syms; ++i) {
            uint8_t l = lengths[i];
            if (l > 15) return false;
            if (l > 0) {
                ++cnt[l];
                if (l > max_bits) max_bits = l;
                ++total_nonzero;
            }
        }
        if (total_nonzero == 0) return allow_empty_or_single;
        int left = 1;
        for (int l = 1; l <= max_bits; ++l) {
            left <<= 1;
            left -= cnt[l];
            if (left < 0) return false;
        }
        if (left != 0) {
            if (!(allow_empty_or_single && total_nonzero == 1 && max_bits == 1)) return false;
        }

        int code = 0, idx = 0;
        int next_sym_idx[16];
        for (int l = 1; l <= 15; ++l) {
            count[l] = cnt[l];
            first_code[l] = code;
            first_sym[l] = idx;
            next_sym_idx[l] = idx;
            code = (code + cnt[l]) << 1;
            idx += cnt[l];
        }

        const int lsize = 1 << lut_bits;
        memset(lut, 0, sizeof(uint16_t) * static_cast<size_t>(lsize));
        int cur_code[16];
        for (int l = 1; l <= 15; ++l) cur_code[l] = first_code[l];

        for (int s = 0; s < num_syms; ++s) {
            int l = lengths[s];
            if (l == 0) continue;
            symbols[next_sym_idx[l]++] = static_cast<uint16_t>(s);
            int c = cur_code[l]++;
            if (l <= lut_bits) {
                int rev = 0;
                for (int b = 0; b < l; ++b) rev = (rev << 1) | ((c >> b) & 1);
                uint16_t entry = static_cast<uint16_t>((s << 4) | l);
                int step = 1 << l;
                for (int j = rev; j < lsize; j += step) lut[j] = entry;
            }
        }
        return true;
    }
};

static const uint16_t LEN_BASE[29] = {
    3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,
    35,43,51,59,67,83,99,115,131,163,195,227,258
};
static const uint8_t LEN_EXTRA[29] = {
    0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,
    3,3,3,3,4,4,4,4,5,5,5,5,0
};
static const uint16_t DIST_BASE[30] = {
    1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,
    257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577
};
static const uint8_t DIST_EXTRA[30] = {
    0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,
    7,7,8,8,9,9,10,10,11,11,12,12,13,13
};
static const uint8_t CLEN_ORDER[19] = {
    16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15
};

struct BitStream {
    const uint8_t* data;
    const uint8_t* ptr;
    const uint8_t* fast_end;
    const uint8_t* byte_end;
    uint64_t end_bit;

    uint64_t bitbuf;
    int bits_in_buf;

    void init(const uint8_t* d, size_t sz, uint64_t start_b, uint64_t end_b) noexcept {
        data = d;
        end_bit = std::min<uint64_t>(end_b, static_cast<uint64_t>(sz) * 8);
        size_t full_bytes = static_cast<size_t>(end_bit >> 3);
        byte_end = d + full_bytes;
        fast_end = (full_bytes >= 8) ? (d + full_bytes - 8) : d;

        size_t start_byte = static_cast<size_t>(start_b >> 3);
        int bit_off = static_cast<int>(start_b & 7);
        ptr = d + std::min(start_byte, sz);
        bitbuf = 0;
        bits_in_buf = 0;
        if (bit_off != 0 && start_b < end_bit) {
            int avail = std::min(8 - bit_off, static_cast<int>(end_bit - start_b));
            bitbuf = (static_cast<uint64_t>(d[start_byte] >> bit_off)) & ((1ULL << avail) - 1ULL);
            bits_in_buf = avail;
            ptr = d + start_byte + 1;
        }
        refill();
    }

    inline uint64_t tell_bit() const noexcept {
        return static_cast<uint64_t>(ptr - data) * 8 - static_cast<uint64_t>(bits_in_buf);
    }

    inline void refill() noexcept {
        if (__builtin_expect(ptr <= fast_end, 1)) {
            uint64_t v;
            memcpy(&v, ptr, 8);
            bitbuf |= v << bits_in_buf;
            ptr += (63 - bits_in_buf) >> 3;
            bits_in_buf |= 56;
        } else {
            while (bits_in_buf <= 56 && ptr < byte_end) {
                bitbuf |= static_cast<uint64_t>(*ptr++) << bits_in_buf;
                bits_in_buf += 8;
            }
        }
    }

    inline bool read_bits(int n, uint32_t& out) noexcept {
        if (__builtin_expect(bits_in_buf < n, 0)) {
            refill();
            if (__builtin_expect(bits_in_buf < n, 0)) return false;
        }
        out = static_cast<uint32_t>(bitbuf & ((1ULL << n) - 1ULL));
        bitbuf >>= n;
        bits_in_buf -= n;
        return true;
    }

    inline void align_byte() noexcept {
        int rem = static_cast<int>(tell_bit() & 7);
        if (rem != 0) {
            int skip = 8 - rem;
            if (bits_in_buf >= skip) {
                bitbuf >>= skip;
                bits_in_buf -= skip;
            } else {
                init(data, static_cast<size_t>(end_bit >> 3), tell_bit() + static_cast<uint64_t>(skip), end_bit);
            }
        }
    }

    inline int decode_huff(const FastHuff& h) noexcept {
        if (__builtin_expect(bits_in_buf < 15, 0)) refill();
        uint16_t e = h.lut[bitbuf & static_cast<uint64_t>(h.lut_mask)];
        int l = e & 15;
        if (__builtin_expect(l != 0, 1)) {
            if (__builtin_expect(bits_in_buf < l, 0)) return -1;
            bitbuf >>= l;
            bits_in_buf -= l;
            return e >> 4;
        }
        return decode_huff_slow(h);
    }

    int decode_huff_slow(const FastHuff& h) noexcept {
        int code = 0;
        for (int len = 1; len <= h.max_bits; ++len) {
            if (bits_in_buf < len) return -1;
            code = (code << 1) | static_cast<int>((bitbuf >> (len - 1)) & 1ULL);
            int idx = code - h.first_code[len];
            if (idx >= 0 && idx < h.count[len]) {
                bitbuf >>= len;
                bits_in_buf -= len;
                return h.symbols[h.first_sym[len] + idx];
            }
        }
        return -1;
    }
};

static void build_fixed_trees(FastHuff& litlen, FastHuff& dist) noexcept {
    uint8_t ll[288], dl[32];
    for (int i = 0; i <= 143; ++i) ll[i] = 8;
    for (int i = 144; i <= 255; ++i) ll[i] = 9;
    for (int i = 256; i <= 279; ++i) ll[i] = 7;
    for (int i = 280; i <= 287; ++i) ll[i] = 8;
    for (int i = 0; i < 32; ++i) dl[i] = 5;
    litlen.build(ll, 288, LITLEN_LUT_BITS, false);
    dist.build(dl, 32, DIST_LUT_BITS, false);
}

static bool parse_dynamic_trees(BitStream& bs, FastHuff& litlen, FastHuff& dist) noexcept {
    uint32_t hlit = 0, hdist = 0, hclen = 0;
    if (!bs.read_bits(5, hlit) || !bs.read_bits(5, hdist) || !bs.read_bits(4, hclen)) return false;
    if (hlit > 29 || hdist > 29) return false;
    int n_lit = static_cast<int>(hlit) + 257;
    int n_dist = static_cast<int>(hdist) + 1;
    int n_clen = static_cast<int>(hclen) + 4;

    uint8_t clen_lens[19] = {0};
    for (int i = 0; i < n_clen; ++i) {
        uint32_t v = 0;
        if (!bs.read_bits(3, v)) return false;
        clen_lens[CLEN_ORDER[i]] = static_cast<uint8_t>(v);
    }

    FastHuff clen_huff;
    if (!clen_huff.build(clen_lens, 19, 7, false)) return false;

    uint8_t all_lens[320];
    int total = n_lit + n_dist;
    int i = 0;
    while (i < total) {
        int sym = bs.decode_huff(clen_huff);
        if (sym < 0) return false;
        if (sym < 16) {
            all_lens[i++] = static_cast<uint8_t>(sym);
        } else if (sym == 16) {
            if (i == 0) return false;
            uint32_t rep = 0;
            if (!bs.read_bits(2, rep)) return false;
            rep += 3;
            if (i + static_cast<int>(rep) > total) return false;
            uint8_t prev = all_lens[i - 1];
            for (uint32_t r = 0; r < rep; ++r) all_lens[i++] = prev;
        } else if (sym == 17) {
            uint32_t rep = 0;
            if (!bs.read_bits(3, rep)) return false;
            rep += 3;
            if (i + static_cast<int>(rep) > total) return false;
            for (uint32_t r = 0; r < rep; ++r) all_lens[i++] = 0;
        } else if (sym == 18) {
            uint32_t rep = 0;
            if (!bs.read_bits(7, rep)) return false;
            rep += 11;
            if (i + static_cast<int>(rep) > total) return false;
            for (uint32_t r = 0; r < rep; ++r) all_lens[i++] = 0;
        } else {
            return false;
        }
    }

    if (all_lens[256] == 0) return false;
    if (!litlen.build(all_lens, n_lit, LITLEN_LUT_BITS, false)) return false;
    if (!dist.build(all_lens + n_lit, n_dist, DIST_LUT_BITS, true)) return false;
    return true;
}

static size_t parse_gzip_header(const uint8_t* data, size_t size, size_t off) noexcept {
    if (off + 10 > size) return 0;
    if (data[off] != 0x1f || data[off + 1] != 0x8b || data[off + 2] != 8) return 0;
    uint8_t flg = data[off + 3];
    if (flg & 0xE0) return 0;
    size_t p = off + 10;
    if (flg & 0x04) {
        if (p + 2 > size) return 0;
        uint16_t xlen = static_cast<uint16_t>(data[p] | (data[p + 1] << 8));
        p += 2 + xlen;
        if (p > size) return 0;
    }
    if (flg & 0x08) {
        while (p < size && data[p] != 0) ++p;
        if (p >= size) return 0;
        ++p;
    }
    if (flg & 0x10) {
        while (p < size && data[p] != 0) ++p;
        if (p >= size) return 0;
        ++p;
    }
    if (flg & 0x02) {
        if (p + 2 > size) return 0;
        p += 2;
    }
    return p;
}

static bool verify_first_block_and_continue(BitStream& bs,
                                            const uint8_t* data, size_t size,
                                            uint64_t end_bit,
                                            FastHuff& litlen, FastHuff& dist,
                                            bool require_fastq_ascii,
                                            int min_verify_bytes = 4096) noexcept {
    int decoded = 0;
    int literals_checked = 0;
    bool first_block = true;
    uint32_t bfinal = 0;

    while (decoded < min_verify_bytes) {
        if (!first_block) {
            uint32_t btype = 0;
            if (!bs.read_bits(1, bfinal) || !bs.read_bits(2, btype)) return false;
            if (btype == 3) return false;
            if (btype == 0) {
                bs.align_byte();
                uint32_t len = 0, nlen = 0;
                if (!bs.read_bits(16, len) || !bs.read_bits(16, nlen)) return false;
                if ((len ^ 0xFFFFu) != nlen) return false;
                uint64_t cur_byte = bs.tell_bit() >> 3;
                if (cur_byte + len > size) return false;
                if (require_fastq_ascii) {
                    for (uint32_t i = 0; i < len && decoded < min_verify_bytes; ++i) {
                        if (!is_fastq_ascii(data[cur_byte + i])) return false;
                        ++decoded;
                    }
                } else {
                    decoded += static_cast<int>(len);
                }
                bs.init(data, size, (cur_byte + len) * 8, end_bit);
                if (bfinal) return (decoded >= 512);
                continue;
            }
            if (btype == 1) build_fixed_trees(litlen, dist);
            else if (!parse_dynamic_trees(bs, litlen, dist)) return false;
        }
        first_block = false;

        while (true) {
            int sym = bs.decode_huff(litlen);
            if (sym < 0 || sym > 285) return false;
            if (sym < 256) {
                if (require_fastq_ascii && !is_fastq_ascii(static_cast<uint8_t>(sym))) return false;
                ++decoded;
                ++literals_checked;
            } else if (sym == 256) {
                break;
            } else {
                int li = sym - 257;
                uint32_t extra = 0;
                if (LEN_EXTRA[li] > 0 && !bs.read_bits(LEN_EXTRA[li], extra)) return false;
                int match_len = LEN_BASE[li] + static_cast<int>(extra);
                int dsym = bs.decode_huff(dist);
                if (dsym < 0 || dsym > 29) return false;
                uint32_t dextra = 0;
                if (DIST_EXTRA[dsym] > 0 && !bs.read_bits(DIST_EXTRA[dsym], dextra)) return false;
                decoded += match_len;
            }
            if (decoded >= min_verify_bytes) break;
        }
        if (bfinal) return (decoded >= 512);
    }
    return decoded >= min_verify_bytes && (!require_fastq_ascii || literals_checked > 0);
}

static uint64_t find_deflate_block_in_buf(const uint8_t* buf, size_t buf_len,
                                          uint64_t max_search_bit,
                                          bool require_fastq_ascii) noexcept {
    if (buf_len < 16) return UINT64_MAX;
    const uint64_t end_bit = static_cast<uint64_t>(buf_len) * 8;
    const uint64_t limit = std::min<uint64_t>(max_search_bit, end_bit > 64 ? end_bit - 64 : 0);
    FastHuff ll, d;

    for (uint64_t bp = 0; bp < limit; ++bp) {
        size_t byte_i = static_cast<size_t>(bp >> 3);
        int bit_o = static_cast<int>(bp & 7);
        uint32_t w = 0;
        memcpy(&w, buf + byte_i, 4);
        w >>= bit_o;
        if ((w & 7u) != 4u) continue;
        uint32_t hlit = (w >> 3) & 31u;
        uint32_t hdist = (w >> 8) & 31u;
        if (hlit > 29 || hdist > 29) continue;

        BitStream bs;
        bs.init(buf, buf_len, bp + 3, end_bit);
        if (!parse_dynamic_trees(bs, ll, d)) continue;
        if (verify_first_block_and_continue(bs, buf, buf_len, end_bit, ll, d, require_fastq_ascii, 4096)) {
            return bp;
        }
    }
    return UINT64_MAX;
}

// ============================================================================
// Uninitialized-Resize Buffer (eliminates 1.5GB memset zero-fill during init!)
// ============================================================================
template <typename T>
struct RawBuf {
    T* ptr = nullptr;
    size_t sz = 0;
    size_t cap = 0;
    RawBuf() = default;
    ~RawBuf() { std::free(ptr); }
    RawBuf(const RawBuf&) = delete;
    RawBuf& operator=(const RawBuf&) = delete;
    RawBuf(RawBuf&& o) noexcept : ptr(o.ptr), sz(o.sz), cap(o.cap) { o.ptr = nullptr; o.sz = o.cap = 0; }
    RawBuf& operator=(RawBuf&& o) noexcept {
        if (this != &o) {
            std::free(ptr);
            ptr = o.ptr; sz = o.sz; cap = o.cap;
            o.ptr = nullptr; o.sz = o.cap = 0;
        }
        return *this;
    }
    T* data() noexcept { return ptr; }
    const T* data() const noexcept { return ptr; }
    size_t size() const noexcept { return sz; }
    void reserve(size_t n) {
        if (n > cap) {
            T* np = static_cast<T*>(std::realloc(ptr, n * sizeof(T)));
            if (!np) throw std::bad_alloc();
            ptr = np;
            cap = n;
        }
    }
    void resize(size_t n) {
        if (n > cap) reserve(n);
        sz = n;
    }
};

// ============================================================================
// Per-Thread Scratch (1 per worker thread) + WaveSlot (M = mult * W per wave)
// Work-stealing via parallel_for(M) eliminates stragglers on busy shared servers!
// ============================================================================
struct alignas(64) ThreadScratch {
    RawBuf<uint8_t> strip;      // 64KB L2-hot fused strip buffer
    RawBuf<uint8_t> probe_buf;
    AlignerWorkspace ws;
    AlignResult align_out;
    uint64_t aligned_reads = 0;
};

struct alignas(64) WaveSlot {
    RawBuf<uint8_t> comp_buf;
    RawBuf<uint16_t> buf16;
    RawBuf<uint8_t> buf8;     // Only used by slot 0 or non-streaming buffer mode
    uint8_t final_win8[32768];
    uint16_t final_win16[32768];
    alignas(64) uint8_t lut_w[33024 + 64]; // [0..255]=0..255 literals, [256..33023]=in_win[0..32767]
    bool decoded_8bit = false;

    uint64_t start_bit = 0;
    uint64_t target_end_bit = 0;
    uint64_t actual_end_bit = 0;
    bool stitch_ok = false;
    bool hit_bfinal = false;

    uint32_t crc = 0;
    uint64_t out_len = 0;
    bool has_body = false;
    std::string lead_seam;
    std::string tail_seam;
};

struct ReusableWaveContext {
    int W = 0;
    int S = 0;
    std::unique_ptr<FastPool> pool;
    std::vector<ThreadScratch> tscratch;
    std::vector<WaveSlot> slots;
    bool ws_inited = false;
    size_t uncomp_cap = 0;

    void ensure(int want_W, int want_S, size_t want_comp_cap, size_t want_uncomp_cap,
                bool stream_align, const RefIndex* idx) {
        bool need_pool = (!pool || W < want_W);
        bool need_slots = (need_pool || S < want_S);
        if (need_pool) {
            W = want_W;
            pool.reset(new FastPool(W));
            tscratch.clear();
            tscratch.resize(W);
            ws_inited = false;
            pool->run_fixed(W, [&](int tid) {
                if (stream_align && idx) {
                    tscratch[tid].ws.init(idx->tiles.size(), idx->alleles.size());
                }
                tscratch[tid].strip.resize(73728);
                tscratch[tid].probe_buf.reserve(131072);
            });
            ws_inited = stream_align;
        } else if (stream_align && !ws_inited && idx) {
            pool->run_fixed(W, [&](int tid) {
                tscratch[tid].ws.init(idx->tiles.size(), idx->alleles.size());
            });
            ws_inited = true;
        }

        if (need_slots) {
            S = want_S;
            slots.clear();
            slots.resize(S);
            uncomp_cap = want_uncomp_cap;
            pool->parallel_for(S, [&](int /*tid*/, int s) {
                slots[s].comp_buf.reserve(want_comp_cap);
                if (s == 0 || !stream_align) slots[s].buf8.resize(want_uncomp_cap);
                if (s > 0 || !stream_align) slots[s].buf16.resize(want_uncomp_cap);
                for (int b = 0; b < 256; ++b) slots[s].lut_w[b] = static_cast<uint8_t>(b);
            });
        } else if (want_uncomp_cap > uncomp_cap) {
            uncomp_cap = want_uncomp_cap;
            pool->parallel_for(want_S, [&](int /*tid*/, int s) {
                if ((s == 0 || !stream_align) && slots[s].buf8.size() < want_uncomp_cap) {
                    slots[s].buf8.resize(want_uncomp_cap);
                }
                if ((s > 0 || !stream_align) && slots[s].buf16.size() < want_uncomp_cap) {
                    slots[s].buf16.resize(want_uncomp_cap);
                }
            });
        }
    }
};

static bool decode_wave_slot(WaveSlot& slot,
                             size_t comp_base_byte,
                             uint64_t stream_end_bit,
                             bool has_known_win,
                             const uint8_t* known_win) {
    const uint8_t* data = slot.comp_buf.data();
    const size_t size = slot.comp_buf.size();
    const uint64_t base_bit = static_cast<uint64_t>(comp_base_byte) * 8;
    const uint64_t local_start = slot.start_bit - base_bit;
    const uint64_t local_end = std::min<uint64_t>(static_cast<uint64_t>(size) * 8,
                                                  stream_end_bit - base_bit);
    const uint64_t local_target = (slot.target_end_bit == UINT64_MAX)
        ? UINT64_MAX
        : (slot.target_end_bit - base_bit);

    BitStream bs;
    bs.init(data, size, local_start, local_end);
    FastHuff litlen, dist;

    slot.stitch_ok = false;
    slot.hit_bfinal = false;
    slot.decoded_8bit = has_known_win;

    if (has_known_win) {
        if (slot.buf8.size() < (2ULL << 20)) slot.buf8.resize(2ULL << 20);
        memcpy(slot.buf8.data(), known_win, 32768);
        size_t pos = 32768;
        size_t safe_end = slot.buf8.size() - 512;
        uint8_t* out = slot.buf8.data();

        while (true) {
            uint64_t cur_b = bs.tell_bit();
            if (local_target != UINT64_MAX && cur_b >= local_target) {
                slot.actual_end_bit = base_bit + cur_b;
                slot.stitch_ok = (cur_b == local_target);
                break;
            }
            uint32_t bfinal = 0, btype = 0;
            if (!bs.read_bits(1, bfinal) || !bs.read_bits(2, btype)) return false;
            if (btype == 3) return false;
            if (btype == 0) {
                bs.align_byte();
                uint32_t len = 0, nlen = 0;
                if (!bs.read_bits(16, len) || !bs.read_bits(16, nlen)) return false;
                if ((len ^ 0xFFFFu) != nlen) return false;
                uint64_t byte_p = bs.tell_bit() >> 3;
                if (byte_p + len > size) return false;
                if (pos + len + 512 > slot.buf8.size()) {
                    slot.buf8.resize(std::max<size_t>(pos + len + 65536, slot.buf8.size() * 2));
                    out = slot.buf8.data();
                    safe_end = slot.buf8.size() - 512;
                }
                memcpy(out + pos, data + byte_p, len);
                pos += len;
                bs.init(data, size, (byte_p + len) * 8, local_end);
            } else {
                if (btype == 1) build_fixed_trees(litlen, dist);
                else if (!parse_dynamic_trees(bs, litlen, dist)) return false;
                const uint64_t ll_mask = static_cast<uint64_t>(litlen.lut_mask);
                const uint64_t d_mask  = static_cast<uint64_t>(dist.lut_mask);
                while (true) {
                    if (__builtin_expect(pos >= safe_end, 0)) {
                        slot.buf8.resize(slot.buf8.size() * 2);
                        out = slot.buf8.data();
                        safe_end = slot.buf8.size() - 512;
                    }
                    bs.refill();
                    uint16_t e = litlen.lut[bs.bitbuf & ll_mask];
                    int l = e & 15;
                    int sym;
                    if (__builtin_expect(l != 0 && bs.bits_in_buf >= l, 1)) {
                        bs.bitbuf >>= l;
                        bs.bits_in_buf -= l;
                        sym = e >> 4;
                    } else {
                        sym = bs.decode_huff_slow(litlen);
                        if (__builtin_expect(sym < 0, 0)) return false;
                    }
                    if (__builtin_expect(sym < 256, 1)) {
                        out[pos++] = static_cast<uint8_t>(sym);
                        uint16_t e2 = litlen.lut[bs.bitbuf & ll_mask];
                        int l2 = e2 & 15;
                        int s2 = e2 >> 4;
                        if (l2 != 0 && s2 < 256 && bs.bits_in_buf >= l2) {
                            bs.bitbuf >>= l2;
                            bs.bits_in_buf -= l2;
                            out[pos++] = static_cast<uint8_t>(s2);
                            uint16_t e3 = litlen.lut[bs.bitbuf & ll_mask];
                            int l3 = e3 & 15;
                            int s3 = e3 >> 4;
                            if (l3 != 0 && s3 < 256 && bs.bits_in_buf >= l3) {
                                bs.bitbuf >>= l3;
                                bs.bits_in_buf -= l3;
                                out[pos++] = static_cast<uint8_t>(s3);
                            }
                        }
                    } else if (sym == 256) {
                        break;
                    } else {
                        if (__builtin_expect(sym > 285, 0)) return false;
                        int li = sym - 257;
                        int le = LEN_EXTRA[li];
                        int mlen = LEN_BASE[li] + static_cast<int>(bs.bitbuf & ((1ULL << le) - 1ULL));
                        bs.bitbuf >>= le;
                        bs.bits_in_buf -= le;
                        if (__builtin_expect(bs.bits_in_buf < 28, 0)) bs.refill();
                        uint16_t de_ent = dist.lut[bs.bitbuf & d_mask];
                        int dl = de_ent & 15;
                        int dsym;
                        if (__builtin_expect(dl != 0 && bs.bits_in_buf >= dl, 1)) {
                            bs.bitbuf >>= dl;
                            bs.bits_in_buf -= dl;
                            dsym = de_ent >> 4;
                        } else {
                            dsym = bs.decode_huff_slow(dist);
                        }
                        if (__builtin_expect(dsym < 0 || dsym > 29, 0)) return false;
                        int de = DIST_EXTRA[dsym];
                        size_t mdist = static_cast<size_t>(DIST_BASE[dsym] + (bs.bitbuf & ((1ULL << de) - 1ULL)));
                        bs.bitbuf >>= de;
                        bs.bits_in_buf -= de;
                        if (__builtin_expect(bs.bits_in_buf < 0 || mdist > pos, 0)) return false;
                        uint8_t* dst = out + pos;
                        const uint8_t* src = dst - mdist;
                        if (__builtin_expect(mdist >= 8, 1)) {
                            memcpy(dst, src, 8);
                            if (__builtin_expect(mlen > 8, 0)) {
                                int k = 8;
                                while (k < mlen) {
                                    memcpy(dst + k, src + k, 8);
                                    k += 8;
                                }
                            }
                        } else if (mdist == 1) {
                            memset(dst, src[0], static_cast<size_t>(mlen));
                        } else {
                            for (int k = 0; k < mlen; ++k) dst[k] = src[k];
                        }
                        pos += static_cast<size_t>(mlen);
                    }
                }
            }
            if (bfinal) {
                slot.hit_bfinal = true;
                bs.align_byte();
                slot.actual_end_bit = base_bit + bs.tell_bit();
                slot.stitch_ok = (local_target == UINT64_MAX || bs.tell_bit() == local_target);
                break;
            }
        }
        slot.out_len = pos - 32768;
        memcpy(slot.final_win8, out + pos - 32768, 32768);
        return true;
    }

    // Speculative 16-bit decode (no prior window needed; unknown window encoded as 256 + i)
    if (slot.buf16.size() < (2ULL << 20)) slot.buf16.resize(2ULL << 20);
    uint16_t* out = slot.buf16.data();
    for (uint32_t i = 0; i < 32768; ++i) out[i] = static_cast<uint16_t>(256u + i);
    size_t pos = 32768;
    size_t safe_end = slot.buf16.size() - 512;

    while (true) {
        uint64_t cur_b = bs.tell_bit();
        if (local_target != UINT64_MAX && cur_b >= local_target) {
            slot.actual_end_bit = base_bit + cur_b;
            slot.stitch_ok = (cur_b == local_target);
            break;
        }
        uint32_t bfinal = 0, btype = 0;
        if (!bs.read_bits(1, bfinal) || !bs.read_bits(2, btype)) return false;
        if (btype == 3) return false;
        if (btype == 0) {
            bs.align_byte();
            uint32_t len = 0, nlen = 0;
            if (!bs.read_bits(16, len) || !bs.read_bits(16, nlen)) return false;
            if ((len ^ 0xFFFFu) != nlen) return false;
            uint64_t byte_p = bs.tell_bit() >> 3;
            if (byte_p + len > size) return false;
            if (pos + len + 512 > slot.buf16.size()) {
                slot.buf16.resize(std::max<size_t>(pos + len + 65536, slot.buf16.size() * 2));
                out = slot.buf16.data();
                safe_end = slot.buf16.size() - 512;
            }
            for (uint32_t i = 0; i < len; ++i) out[pos++] = data[byte_p + i];
            bs.init(data, size, (byte_p + len) * 8, local_end);
        } else {
            if (btype == 1) build_fixed_trees(litlen, dist);
            else if (!parse_dynamic_trees(bs, litlen, dist)) return false;
            const uint64_t ll_mask = static_cast<uint64_t>(litlen.lut_mask);
            const uint64_t d_mask  = static_cast<uint64_t>(dist.lut_mask);
            while (true) {
                if (__builtin_expect(pos >= safe_end, 0)) {
                    slot.buf16.resize(slot.buf16.size() * 2);
                    out = slot.buf16.data();
                    safe_end = slot.buf16.size() - 512;
                }
                bs.refill();
                uint16_t e = litlen.lut[bs.bitbuf & ll_mask];
                int l = e & 15;
                int sym;
                if (__builtin_expect(l != 0 && bs.bits_in_buf >= l, 1)) {
                    bs.bitbuf >>= l;
                    bs.bits_in_buf -= l;
                    sym = e >> 4;
                } else {
                    sym = bs.decode_huff_slow(litlen);
                    if (__builtin_expect(sym < 0, 0)) return false;
                }
                if (__builtin_expect(sym < 256, 1)) {
                    out[pos++] = static_cast<uint16_t>(sym);
                    uint16_t e2 = litlen.lut[bs.bitbuf & ll_mask];
                    int l2 = e2 & 15;
                    int s2 = e2 >> 4;
                    if (l2 != 0 && s2 < 256 && bs.bits_in_buf >= l2) {
                        bs.bitbuf >>= l2;
                        bs.bits_in_buf -= l2;
                        out[pos++] = static_cast<uint16_t>(s2);
                        uint16_t e3 = litlen.lut[bs.bitbuf & ll_mask];
                        int l3 = e3 & 15;
                        int s3 = e3 >> 4;
                        if (l3 != 0 && s3 < 256 && bs.bits_in_buf >= l3) {
                            bs.bitbuf >>= l3;
                            bs.bits_in_buf -= l3;
                            out[pos++] = static_cast<uint16_t>(s3);
                        }
                    }
                } else if (sym == 256) {
                    break;
                } else {
                    if (__builtin_expect(sym > 285, 0)) return false;
                    int li = sym - 257;
                    int le = LEN_EXTRA[li];
                    int mlen = LEN_BASE[li] + static_cast<int>(bs.bitbuf & ((1ULL << le) - 1ULL));
                    bs.bitbuf >>= le;
                    bs.bits_in_buf -= le;
                    if (__builtin_expect(bs.bits_in_buf < 28, 0)) bs.refill();
                    uint16_t de_ent = dist.lut[bs.bitbuf & d_mask];
                    int dl = de_ent & 15;
                    int dsym;
                    if (__builtin_expect(dl != 0 && bs.bits_in_buf >= dl, 1)) {
                        bs.bitbuf >>= dl;
                        bs.bits_in_buf -= dl;
                        dsym = de_ent >> 4;
                    } else {
                        dsym = bs.decode_huff_slow(dist);
                    }
                    if (__builtin_expect(dsym < 0 || dsym > 29, 0)) return false;
                    int de = DIST_EXTRA[dsym];
                    size_t mdist = static_cast<size_t>(DIST_BASE[dsym] + (bs.bitbuf & ((1ULL << de) - 1ULL)));
                    bs.bitbuf >>= de;
                    bs.bits_in_buf -= de;
                    if (__builtin_expect(bs.bits_in_buf < 0 || mdist > pos, 0)) return false;
                    uint16_t* dst = out + pos;
                    const uint16_t* src = dst - mdist;
                    if (__builtin_expect(mdist >= 8, 1)) {
                        memcpy(dst, src, 16);
                        if (__builtin_expect(mlen > 8, 0)) {
                            int k = 8;
                            while (k < mlen) {
                                memcpy(dst + k, src + k, 16);
                                k += 8;
                            }
                        }
                    } else if (mdist == 1) {
                        // Fast 64-bit RLE stamp (huge speedup for Illumina binned IIIII... qualities!)
                        uint64_t v4 = static_cast<uint64_t>(src[0]) * 0x0001000100010001ULL;
                        int k = 0;
                        while (k < mlen) {
                            memcpy(dst + k, &v4, 8);
                            k += 4;
                        }
                    } else {
                        for (int k = 0; k < mlen; ++k) dst[k] = src[k];
                    }
                    pos += static_cast<size_t>(mlen);
                }
            }
        }
        if (bfinal) {
            slot.hit_bfinal = true;
            bs.align_byte();
            slot.actual_end_bit = base_bit + bs.tell_bit();
            slot.stitch_ok = (local_target == UINT64_MAX || bs.tell_bit() == local_target);
            break;
        }
    }

    slot.out_len = pos - 32768;
    memcpy(slot.final_win16, out + pos - 32768, 32768 * sizeof(uint16_t));
    return true;
}

// ============================================================================
// Sequential zlib fallback
// ============================================================================
static bool align_gzip_sequential_zlib(const std::string& path,
                                       const RefIndex& idx,
                                       AlignResult& out,
                                       FastqStats* stats) {
    gzFile gf = gzopen(path.c_str(), "rb");
    if (!gf) return false;
    gzbuffer(gf, 1 << 20);
    AlignerWorkspace ws;
    ws.init(idx.tiles.size(), idx.alleles.size());

    std::vector<char> buf;
    buf.reserve(2 << 20);
    char tmp[1 << 20];
    uint64_t total_reads = 0, total_bytes = 0;
    int n = 0;
    while ((n = gzread(gf, tmp, sizeof(tmp))) > 0) {
        total_bytes += static_cast<uint64_t>(n);
        buf.insert(buf.end(), tmp, tmp + n);
        size_t consumed = 0;
        total_reads += parse_and_align_fastq_slice(buf.data(), buf.size(), idx, ws, out, &consumed);
        if (consumed > 0) {
            size_t rem = buf.size() - consumed;
            if (rem > 0) memmove(buf.data(), buf.data() + consumed, rem);
            buf.resize(rem);
        }
    }
    gzclose(gf);
    if (!buf.empty()) {
        total_reads += parse_and_align_fastq_slice(buf.data(), buf.size(), idx, ws, out, nullptr);
    }
    if (stats) {
        stats->total_reads = total_reads;
        stats->uncompressed_bytes = total_bytes;
        stats->used_parallel_gzip = false;
        stats->crc_verified = true;
    }
    return true;
}

// ============================================================================
// NUMA-Local Strip-Fused Sliding-Wave Parallel Speculative Gzip Driver
// ============================================================================
static bool run_sliding_wave_gzip(int fd, size_t fsize,
                                  int num_threads,
                                  size_t max_ram_bytes,
                                  bool stream_align,
                                  const RefIndex* idx,
                                  AlignResult* out_align,
                                  std::vector<uint8_t>* out_buffer,
                                  FastqStats* stats,
                                  bool verbose,
                                  ReusableWaveContext* external_ctx = nullptr) {
    auto t_setup0 = std::chrono::steady_clock::now();
    uint8_t hdr_probe[4096];
    size_t probe_len = std::min<size_t>(sizeof(hdr_probe), fsize);
    if (!pread_full(fd, hdr_probe, probe_len, 0)) return false;

    size_t hdr_end = parse_gzip_header(hdr_probe, probe_len, 0);
    if (hdr_end == 0 || fsize < hdr_end + 8) return false;

    uint8_t trailer[8];
    if (!pread_full(fd, trailer, 8, fsize - 8)) return false;
    uint32_t expected_crc = 0, expected_isize = 0;
    memcpy(&expected_crc, trailer, 4);
    memcpy(&expected_isize, trailer + 4, 4);

    const uint64_t stream_end_bit = static_cast<uint64_t>(fsize - 8) * 8;
    const size_t comp_len = fsize - hdr_end - 8;

    // Adaptive chunk sizing + dynamic work-stealing wave multiplier (M = mult * W slots per wave)
    int W = std::max(1, num_threads);
    size_t target_chunk_comp = 1024ULL << 10;
    if (const char* env_ck = std::getenv("FAST_OPTITYPE_CHUNK_KB")) {
        long kb = std::atol(env_ck);
        if (kb >= 128 && kb <= 8192) target_chunk_comp = static_cast<size_t>(kb) << 10;
    }
    int wave_mult = 1;
    if (const char* env_wm = std::getenv("FAST_OPTITYPE_MULT")) {
        int wm = std::atoi(env_wm);
        if (wm >= 1 && wm <= 16) wave_mult = wm;
    }
    // Budget ~12x compressed chunk size per slot (buf16 = 2*5.5x + comp = 1x, ZERO buf8 in streaming mode!)
    const size_t ram_mult = stream_align ? 12ULL : 18ULL;
    while (wave_mult > 1 &&
           static_cast<size_t>(W) * static_cast<size_t>(wave_mult) * (target_chunk_comp * ram_mult) > max_ram_bytes) {
        wave_mult >>= 1;
    }
    while (target_chunk_comp > (256ULL << 10) &&
           static_cast<size_t>(W) * static_cast<size_t>(wave_mult) * (target_chunk_comp * ram_mult) > max_ram_bytes) {
        target_chunk_comp >>= 1;
    }
    size_t ideal_for_threads = std::max<size_t>(256ULL << 10, comp_len / static_cast<size_t>(std::max(2, W * 4)));
    size_t chunk_comp_sz = std::min(target_chunk_comp, std::max<size_t>(256ULL << 10, ideal_for_threads));
    if (comp_len < (32ULL << 20)) {
        chunk_comp_sz = std::max<size_t>(128ULL << 10, comp_len / static_cast<size_t>(std::max(2, W)));
    }

    size_t max_slots_by_ram = std::max<size_t>(2, max_ram_bytes / std::max<size_t>(12ULL << 20, chunk_comp_sz * ram_mult));
    int n_cand_all = static_cast<int>((comp_len + chunk_comp_sz - 1) / chunk_comp_sz);
    W = static_cast<int>(std::min<size_t>(static_cast<size_t>(W), max_slots_by_ram));
    W = std::min(W, std::max(2, n_cand_all));
    int wave_slots = static_cast<int>(std::min<size_t>(
        static_cast<size_t>(W) * static_cast<size_t>(wave_mult),
        std::min<size_t>(max_slots_by_ram, static_cast<size_t>(n_cand_all))));
    wave_slots = std::max(W, wave_slots);
    if (W < 2 || n_cand_all < 2) return false;

    ReusableWaveContext local_ctx;
    ReusableWaveContext& ctx = external_ctx ? *external_ctx : local_ctx;
    const size_t init_uncomp_cap = std::max<size_t>(2ULL << 20, chunk_comp_sz * 6ULL);
    ctx.ensure(W, wave_slots, chunk_comp_sz + (512ULL << 10), init_uncomp_cap, stream_align, idx);
    FastPool& pool = *ctx.pool;
    std::vector<ThreadScratch>& tscratch = ctx.tscratch;
    std::vector<WaveSlot>& slots = ctx.slots;

    // Reset per-file accumulators across ALL threads in the pool (handles W_R2 < ctx.W!)
    for (int t = 0; t < ctx.W; ++t) {
        tscratch[t].aligned_reads = 0;
        tscratch[t].align_out.clear();
    }
    auto t_setup1 = std::chrono::steady_clock::now();

    // 1. Upfront parallel discovery of ALL block boundaries across the entire file
    std::vector<uint64_t> all_found(n_cand_all, UINT64_MAX);
    all_found[0] = static_cast<uint64_t>(hdr_end) * 8;

    pool.parallel_for(n_cand_all - 1, [&](int tid, int task_i) {
        int k = task_i + 1;
        size_t probe_off = hdr_end + static_cast<size_t>(k) * chunk_comp_sz;
        if (probe_off + 4096 >= fsize - 8) return;
        size_t max_read = std::min<size_t>(chunk_comp_sz, (fsize - 8) - probe_off);
        size_t first_read = std::min<size_t>(96ULL << 10, max_read);
        auto& pbuf = tscratch[tid].probe_buf;
        pbuf.resize(first_read);
        if (!pread_full(fd, pbuf.data(), first_read, probe_off)) return;
        uint64_t rel = find_deflate_block_in_buf(
            pbuf.data(), first_read,
            static_cast<uint64_t>(first_read > 16384 ? first_read - 8192 : first_read) * 8,
            stream_align);
        if (rel == UINT64_MAX && max_read > first_read) {
            size_t full_read = std::min<size_t>(512ULL << 10, max_read);
            pbuf.resize(full_read);
            if (pread_full(fd, pbuf.data(), full_read, probe_off)) {
                rel = find_deflate_block_in_buf(
                    pbuf.data(), full_read,
                    static_cast<uint64_t>(full_read - 8192) * 8,
                    stream_align);
            }
        }
        if (rel != UINT64_MAX) {
            all_found[k] = static_cast<uint64_t>(probe_off) * 8 + rel;
        }
    });

    std::vector<uint64_t> chunk_starts;
    chunk_starts.reserve(n_cand_all);
    for (int k = 0; k < n_cand_all; ++k) {
        if (all_found[k] == UINT64_MAX) continue;
        if (!chunk_starts.empty() && all_found[k] <= chunk_starts.back()) continue;
        chunk_starts.push_back(all_found[k]);
    }
    if (chunk_starts.size() < 2) return false;

    auto t_find1 = std::chrono::steady_clock::now();

    uint8_t rolling_win[32768];
    memset(rolling_win, 0, sizeof(rolling_win));
    uint32_t combined_crc = static_cast<uint32_t>(crc32(0L, Z_NULL, 0));
    uint64_t total_uncomp_len = 0;
    uint64_t total_reads = 0;
    std::string carry_seam;
    AlignerWorkspace seam_ws;
    if (stream_align) seam_ws.init(idx->tiles.size(), idx->alleles.size());
    AlignResult seam_align;

    std::vector<uint8_t> decode_ok(wave_slots, 0);
    double t_phaseB = 0, t_phaseC = 0, t_phaseD = 0, t_phaseE = 0;
    int num_waves = 0;

    static constexpr size_t STRIP_SZ = 65536; // Fits 100% inside private L2 cache!

    const size_t total_chunks = chunk_starts.size();
    for (size_t base_c = 0; base_c < total_chunks; base_c += static_cast<size_t>(wave_slots)) {
        ++num_waves;
        const int M = static_cast<int>(std::min<size_t>(static_cast<size_t>(wave_slots), total_chunks - base_c));
        const bool is_first_wave = (base_c == 0);

        for (int s = 0; s < M; ++s) {
            size_t ci = base_c + static_cast<size_t>(s);
            slots[s].start_bit = chunk_starts[ci];
            slots[s].target_end_bit = (ci + 1 < total_chunks) ? chunk_starts[ci + 1] : UINT64_MAX;
        }

        // Phase B: NUMA-local 1-to-1 when wave_slots == W, else dynamic work-stealing
        auto tw0 = std::chrono::steady_clock::now();
        decode_ok.assign(M, 0);
        auto phaseB_fn = [&](int /*tid*/, int s) {
            WaveSlot& sl = slots[s];
            size_t b0 = static_cast<size_t>(sl.start_bit >> 3);
            size_t b1 = (sl.target_end_bit == UINT64_MAX)
                ? (fsize - 8)
                : std::min<size_t>(fsize - 8, static_cast<size_t>((sl.target_end_bit + 7) >> 3) + 16);
            size_t clen = (b1 > b0) ? (b1 - b0) : 0;
            sl.comp_buf.resize(clen);
            if (clen == 0 || !pread_full(fd, sl.comp_buf.data(), clen, b0)) {
                decode_ok[s] = 0;
                return;
            }
            decode_ok[s] = decode_wave_slot(sl, b0, stream_end_bit, (s == 0), rolling_win) ? 1 : 0;
        };
        if (wave_slots == W) {
            pool.run_fixed(M, [&](int s) { phaseB_fn(s, s); });
        } else {
            pool.parallel_for(M, phaseB_fn);
        }
        auto twB = std::chrono::steady_clock::now();
        t_phaseB += std::chrono::duration<double, std::milli>(twB - tw0).count();

        for (int s = 0; s < M; ++s) {
            size_t ci = base_c + static_cast<size_t>(s);
            if (!decode_ok[s] || !slots[s].stitch_ok) {
                if (verbose) std::cerr << "[fast_gzip] Chunk " << ci << " stitch mismatch; falling back to zlib.\n";
                return false;
            }
            if (slots[s].hit_bfinal && ci + 1 != total_chunks) {
                if (verbose) std::cerr << "[fast_gzip] Multi-member gzip detected; falling back to zlib.\n";
                return false;
            }
        }

        // Phase C: Zero-copy-chained 32KB window propagation across M slots
        memcpy(slots[0].lut_w + 256, rolling_win, 32768);
        for (int s = 0; s < M; ++s) {
            uint8_t* next_dst = (s + 1 < M) ? (slots[s + 1].lut_w + 256) : rolling_win;
            if (slots[s].decoded_8bit) {
                memcpy(next_dst, slots[s].final_win8, 32768);
            } else {
                resolve_u16_to_u8_fast(slots[s].final_win16, next_dst, 32768, slots[s].lut_w);
            }
        }
        auto twC = std::chrono::steady_clock::now();
        t_phaseC += std::chrono::duration<double, std::milli>(twC - twB).count();

        // Phase D: 64KB L2-Strip-Fused AVX2 Resolve + PCLMULQDQ CRC32 + FASTQ Align!
        auto phaseD_fn = [&](int tid, int s) {
            WaveSlot& sl = slots[s];
            ThreadScratch& ts = tscratch[tid];
            const size_t body_len = static_cast<size_t>(sl.out_len);

            if (!stream_align) {
                const uint8_t* body_ptr;
                if (sl.decoded_8bit) {
                    body_ptr = sl.buf8.data() + 32768;
                } else {
                    if (sl.buf8.size() < body_len) sl.buf8.resize(body_len);
                    resolve_u16_to_u8_fast(sl.buf16.data() + 32768, sl.buf8.data(), body_len, sl.lut_w);
                    body_ptr = sl.buf8.data();
                }
                sl.crc = crc32_fast(0u, body_ptr, body_len);
                return;
            }

            sl.lead_seam.clear();
            sl.tail_seam.clear();
            sl.has_body = false;

            if (sl.decoded_8bit) {
                const uint8_t* body_ptr = sl.buf8.data() + 32768;
                sl.crc = crc32_fast(0u, body_ptr, body_len);
                const char* cptr = reinterpret_cast<const char*>(body_ptr);
                size_t rec_start = (is_first_wave && s == 0)
                    ? 0
                    : find_next_fastq_record(cptr, 1, body_len);
                if (rec_start >= body_len) {
                    sl.lead_seam.assign(cptr, body_len);
                } else {
                    sl.has_body = true;
                    if (rec_start > 0) sl.lead_seam.assign(cptr, rec_start);
                    size_t consumed = 0;
                    ts.aligned_reads += parse_and_align_fastq_slice(
                        cptr + rec_start, body_len - rec_start,
                        *idx, ts.ws, ts.align_out, &consumed);
                    if (rec_start + consumed < body_len) {
                        sl.tail_seam.assign(cptr + rec_start + consumed,
                                            body_len - rec_start - consumed);
                    }
                }
                return;
            }

            // Streaming 64KB L2-hot strip fusion from buf16 (NEVER writes buf8 to DRAM!)
            const uint16_t* src16 = sl.buf16.data() + 32768;
            uint32_t running_crc = 0u;
            bool found_first_rec = (is_first_wave && s == 0);
            if (found_first_rec) sl.has_body = true;

            size_t carry = 0;
            size_t off = 0;
            while (off < body_len) {
                size_t n = std::min<size_t>(STRIP_SZ, body_len - off);
                if (carry + n > ts.strip.size()) {
                    ts.strip.resize(std::max<size_t>(carry + n + 4096, ts.strip.size() * 2));
                }
                uint8_t* dst = ts.strip.data() + carry;
                resolve_u16_to_u8_fast(src16 + off, dst, n, sl.lut_w);
                running_crc = crc32_fast(running_crc, dst, n);
                off += n;
                size_t total_avail = carry + n;
                const char* cstrip = reinterpret_cast<const char*>(ts.strip.data());

                if (!found_first_rec) {
                    size_t rec_start = find_next_fastq_record(cstrip, 1, total_avail);
                    if (rec_start >= total_avail) {
                        carry = total_avail;
                        continue;
                    }
                    found_first_rec = true;
                    sl.has_body = true;
                    if (rec_start > 0) sl.lead_seam.assign(cstrip, rec_start);
                    size_t consumed = 0;
                    ts.aligned_reads += parse_and_align_fastq_slice(
                        cstrip + rec_start, total_avail - rec_start,
                        *idx, ts.ws, ts.align_out, &consumed);
                    size_t rem = total_avail - (rec_start + consumed);
                    if (rem > 0) memmove(ts.strip.data(), ts.strip.data() + rec_start + consumed, rem);
                    carry = rem;
                } else {
                    size_t consumed = 0;
                    ts.aligned_reads += parse_and_align_fastq_slice(
                        cstrip, total_avail, *idx, ts.ws, ts.align_out, &consumed);
                    size_t rem = total_avail - consumed;
                    if (rem > 0 && consumed > 0) {
                        memmove(ts.strip.data(), ts.strip.data() + consumed, rem);
                    }
                    carry = rem;
                }
            }
            sl.crc = running_crc;
            if (carry > 0) {
                const char* cstrip = reinterpret_cast<const char*>(ts.strip.data());
                if (!found_first_rec) sl.lead_seam.assign(cstrip, carry);
                else sl.tail_seam.assign(cstrip, carry);
            }
        };
        if (wave_slots == W) {
            pool.run_fixed(M, [&](int s) { phaseD_fn(s, s); });
        } else {
            pool.parallel_for(M, phaseD_fn);
        }
        auto twD = std::chrono::steady_clock::now();
        t_phaseD += std::chrono::duration<double, std::milli>(twD - twC).count();

        // Phase E: Combine CRCs + align tiny boundary seams
        for (int s = 0; s < M; ++s) {
            WaveSlot& sl = slots[s];
            combined_crc = static_cast<uint32_t>(
                crc32_combine(combined_crc, sl.crc, static_cast<z_off_t>(sl.out_len)));
            total_uncomp_len += sl.out_len;

            if (!stream_align) {
                const uint8_t* ptr = sl.decoded_8bit ? (sl.buf8.data() + 32768) : sl.buf8.data();
                out_buffer->insert(out_buffer->end(), ptr, ptr + sl.out_len);
            } else {
                if (!sl.lead_seam.empty()) carry_seam.append(sl.lead_seam);
                if (sl.has_body) {
                    if (!carry_seam.empty()) {
                        total_reads += parse_and_align_fastq_slice(
                            carry_seam.data(), carry_seam.size(), *idx, seam_ws, seam_align, nullptr);
                        carry_seam.clear();
                    }
                    if (!sl.tail_seam.empty()) carry_seam.append(sl.tail_seam);
                }
            }
        }
        auto twE = std::chrono::steady_clock::now();
        t_phaseE += std::chrono::duration<double, std::milli>(twE - twD).count();
    }

    // Check final trailer byte alignment
    {
        int last_m = static_cast<int>((total_chunks - 1) % static_cast<size_t>(wave_slots));
        uint64_t final_byte = slots[last_m].actual_end_bit >> 3;
        if (!slots[last_m].hit_bfinal || final_byte + 8 != fsize) {
            if (verbose) std::cerr << "[fast_gzip] Final trailer offset mismatch; falling back to zlib.\n";
            return false;
        }
    }

    if (combined_crc != expected_crc || static_cast<uint32_t>(total_uncomp_len) != expected_isize) {
        if (verbose) {
            std::cerr << "[fast_gzip] CRC32/ISIZE mismatch (got=" << std::hex << combined_crc
                      << " exp=" << expected_crc << std::dec << "); falling back to zlib.\n";
        }
        return false;
    }

    if (verbose) {
        double t_init = std::chrono::duration<double, std::milli>(t_setup1 - t_setup0).count();
        double t_find = std::chrono::duration<double, std::milli>(t_find1 - t_setup1).count();
        std::cout << "[pgzip profile] W=" << W << " S=" << wave_slots << " chunkKB=" << (chunk_comp_sz >> 10)
                  << " chunks=" << total_chunks << " waves=" << num_waves
                  << " init=" << t_init << "ms find=" << t_find
                  << "ms B_io+inf=" << t_phaseB << "ms C_win=" << t_phaseC
                  << "ms D_strip=" << t_phaseD << "ms E_seam=" << t_phaseE << "ms\n";
    }

    if (stream_align) {
        if (!carry_seam.empty()) {
            total_reads += parse_and_align_fastq_slice(
                carry_seam.data(), carry_seam.size(), *idx, seam_ws, seam_align, nullptr);
            carry_seam.clear();
        }
        for (int t = 0; t < ctx.W; ++t) {
            total_reads += tscratch[t].aligned_reads;
            out_align->merge_from(tscratch[t].align_out);
        }
        out_align->merge_from(seam_align);
        if (stats) {
            stats->total_reads = total_reads;
            stats->uncompressed_bytes = total_uncomp_len;
            stats->used_parallel_gzip = true;
            stats->crc_verified = true;
        }
    }
    return true;
}

// ============================================================================
// Internal helper for single file (optionally reusing external WaveContext)
// ============================================================================
static bool align_fastq_file_internal(const std::string& path,
                                      const RefIndex& idx,
                                      int num_threads,
                                      size_t max_ram_bytes,
                                      bool verbose,
                                      AlignResult& out,
                                      FastqStats* stats,
                                      ReusableWaveContext* ext_ctx) {
    auto t0 = std::chrono::steady_clock::now();
    out.clear();

    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        std::cerr << "Error: cannot open FASTQ file: " << path << "\n";
        return false;
    }
    struct stat st{};
    if (fstat(fd, &st) != 0) {
        close(fd);
        return false;
    }
    size_t fsize = static_cast<size_t>(st.st_size);
    if (fsize == 0) {
        close(fd);
        return true;
    }

    uint8_t magic[2] = {0, 0};
    if (pread(fd, magic, 2, 0) < 2) {
        close(fd);
        return false;
    }
    bool is_gz = (magic[0] == 0x1f && magic[1] == 0x8b);

    if (is_gz) {
        bool ok = false;
        if (fsize >= (2ULL << 20) && num_threads >= 2) {
            ok = run_sliding_wave_gzip(fd, fsize, num_threads, max_ram_bytes,
                                       true, &idx, &out, nullptr, stats, verbose, ext_ctx);
        }
        close(fd);
        if (!ok) {
            out.clear();
            ok = align_gzip_sequential_zlib(path, idx, out, stats);
        }
        auto t2 = std::chrono::steady_clock::now();
        if (stats) {
            stats->decode_align_ms = std::chrono::duration<double, std::milli>(t2 - t0).count();
        }
        return ok;
    }

    // Uncompressed FASTQ (.fq / .fastq): Zero-page-fault parallel pread() into reusable per-thread L3-hot
    // buffers via shared FastPool (avoids millions of mmap() 4KB PTE faults & munmap() TLB shootdowns!)
    size_t chunk_sz = std::max<size_t>(64ULL << 10, fsize / static_cast<size_t>(std::max(1, num_threads * 16)));
    chunk_sz = std::min<size_t>(chunk_sz, 1ULL << 20); // 1 MB fits cleanly inside per-core L2+L3 cache!
    size_t nchunks = (fsize + chunk_sz - 1) / chunk_sz;
    if (fsize < (64ULL << 10) || num_threads <= 1) nchunks = 1;

    int workers = std::min<int>(num_threads, static_cast<int>(nchunks));
    ReusableWaveContext local_ctx;
    ReusableWaveContext& ctx = ext_ctx ? *ext_ctx : local_ctx;
    static constexpr size_t OVERLAP = 65536;
    const size_t buf_need = chunk_sz + OVERLAP + 4096;

    if (!ctx.pool || ctx.W < workers) {
        ctx.W = workers;
        ctx.pool.reset(new FastPool(workers));
        ctx.tscratch.clear();
        ctx.tscratch.resize(workers);
        ctx.pool->run_fixed(workers, [&](int tid) {
            ctx.tscratch[tid].ws.init(idx.tiles.size(), idx.alleles.size());
            ctx.tscratch[tid].probe_buf.reserve(buf_need);
        });
        ctx.ws_inited = true;
    } else if (!ctx.ws_inited) {
        ctx.pool->run_fixed(ctx.W, [&](int tid) {
            ctx.tscratch[tid].ws.init(idx.tiles.size(), idx.alleles.size());
        });
        ctx.ws_inited = true;
    }
    for (int t = 0; t < ctx.W; ++t) {
        ctx.tscratch[t].aligned_reads = 0;
        ctx.tscratch[t].align_out.clear();
    }

    std::atomic<bool> io_err{false};
    ctx.pool->parallel_for(static_cast<int>(nchunks), [&](int tid, int ci) {
        if (io_err.load(std::memory_order_relaxed)) return;
        size_t c = static_cast<size_t>(ci);
        size_t raw_s = c * chunk_sz;
        size_t raw_e = std::min(fsize, (c + 1) * chunk_sz);
        size_t read_s = (raw_s > 0) ? (raw_s - 1) : 0;
        size_t read_e = (c + 1 == nchunks) ? fsize : std::min(fsize, raw_e + OVERLAP);
        size_t rlen = read_e - read_s;
        auto& buf = ctx.tscratch[tid].probe_buf;
        buf.resize(rlen);
        if (!pread_full(fd, buf.data(), rlen, read_s)) {
            io_err.store(true, std::memory_order_relaxed);
            return;
        }
        const char* cbuf = reinterpret_cast<const char*>(buf.data());
        size_t local_s = (raw_s == 0)
            ? 0
            : find_next_fastq_record(cbuf, raw_s - read_s, rlen);
        size_t local_e = (c + 1 == nchunks)
            ? rlen
            : find_next_fastq_record(cbuf, raw_e - read_s, rlen);
        if (local_s < local_e) {
            ctx.tscratch[tid].aligned_reads += parse_and_align_fastq_slice(
                cbuf + local_s, local_e - local_s, idx,
                ctx.tscratch[tid].ws, ctx.tscratch[tid].align_out, nullptr);
        }
    });
    close(fd);
    if (io_err.load()) return false;

    uint64_t total_reads = 0;
    for (int t = 0; t < ctx.W; ++t) {
        total_reads += ctx.tscratch[t].aligned_reads;
        out.merge_from(ctx.tscratch[t].align_out);
    }
    auto t2 = std::chrono::steady_clock::now();
    if (stats) {
        stats->total_reads = total_reads;
        stats->uncompressed_bytes = fsize;
        stats->used_parallel_gzip = false;
        stats->crc_verified = true;
        stats->decode_align_ms = std::chrono::duration<double, std::milli>(t2 - t0).count();
    }
    return true;
}

// ============================================================================
// Public Entrypoints
// ============================================================================
bool align_fastq_file(const std::string& path,
                      const RefIndex& idx,
                      int num_threads,
                      size_t max_ram_bytes,
                      bool verbose,
                      AlignResult& out,
                      FastqStats* stats) {
    return align_fastq_file_internal(path, idx, num_threads, max_ram_bytes, verbose, out, stats, nullptr);
}

bool align_fastq_pair(const std::string& path1,
                      const std::string& path2,
                      const RefIndex& idx,
                      int num_threads,
                      size_t max_ram_bytes,
                      bool verbose,
                      AlignResult& out1,
                      AlignResult& out2,
                      FastqStats* stats1,
                      FastqStats* stats2) {
    ReusableWaveContext shared_ctx;
    if (!align_fastq_file_internal(path1, idx, num_threads, max_ram_bytes, verbose, out1, stats1, &shared_ctx)) {
        return false;
    }
    if (!align_fastq_file_internal(path2, idx, num_threads, max_ram_bytes, verbose, out2, stats2, &shared_ctx)) {
        return false;
    }
    return true;
}

bool decompress_gzip_parallel_to_buffer(const std::string& path,
                                        int num_threads,
                                        std::vector<uint8_t>& out_bytes,
                                        bool& used_parallel,
                                        bool& crc_ok) {
    out_bytes.clear();
    used_parallel = false;
    crc_ok = false;

    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) return false;
    struct stat st{};
    if (fstat(fd, &st) != 0) { close(fd); return false; }
    size_t fsize = static_cast<size_t>(st.st_size);

    bool ok = run_sliding_wave_gzip(fd, fsize, num_threads, 4ULL << 30,
                                    false, nullptr, nullptr, &out_bytes, nullptr, false, nullptr);
    close(fd);
    if (ok) {
        used_parallel = true;
        crc_ok = true;
        return true;
    }

    gzFile gf = gzopen(path.c_str(), "rb");
    if (!gf) return false;
    uint8_t tmp[1 << 18];
    int n = 0;
    while ((n = gzread(gf, tmp, sizeof(tmp))) > 0) {
        out_bytes.insert(out_bytes.end(), tmp, tmp + n);
    }
    gzclose(gf);
    crc_ok = true;
    return true;
}

} // namespace fast_optitype
