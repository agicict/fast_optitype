#pragma once
#include "aligner.hpp"
#include "ref_index.hpp"
#include <string>

namespace fast_optitype {

// Native zero-dependency SAM and BAM (BGZF) parser matching hlatyper.py pysam_to_hdf() / sam_to_hdf().
// Supports both RazerS3 and Yara XA-tag BAM/SAM files.
bool load_sam_or_bam(const std::string& path,
                     const RefIndex& idx,
                     AlignResult& out);

} // namespace fast_optitype
