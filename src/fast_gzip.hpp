#pragma once
#include "aligner.hpp"
#include "ref_index.hpp"
#include <cstdint>
#include <string>

namespace fast_optitype {

struct FastqStats {
    uint64_t total_reads = 0;
    uint64_t uncompressed_bytes = 0;
    bool used_parallel_gzip = false;
    bool crc_verified = false;
    double io_ms = 0.0;
    double decode_align_ms = 0.0;
};

// Stream and align a single FASTQ file (.fq, .fastq, .fq.gz, .fastq.gz) in parallel across num_threads.
bool align_fastq_file(const std::string& path,
                      const RefIndex& idx,
                      int num_threads,
                      size_t max_ram_bytes,
                      bool verbose,
                      AlignResult& out,
                      FastqStats* stats = nullptr);

// Stream and align a paired-end FASTQ pair (R1 & R2) reusing ONE hybrid thread pool and
// ONE NUMA-local slot workspace (zero duplicate thread/buffer initialization, zero pool contention).
bool align_fastq_pair(const std::string& path1,
                      const std::string& path2,
                      const RefIndex& idx,
                      int num_threads,
                      size_t max_ram_bytes,
                      bool verbose,
                      AlignResult& out1,
                      AlignResult& out2,
                      FastqStats* stats1 = nullptr,
                      FastqStats* stats2 = nullptr);

// Exposed for unit/property testing: parallel speculative gzip decompression to exact byte vector.
bool decompress_gzip_parallel_to_buffer(const std::string& path,
                                        int num_threads,
                                        std::vector<uint8_t>& out_bytes,
                                        bool& used_parallel,
                                        bool& crc_ok);

} // namespace fast_optitype
