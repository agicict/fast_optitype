# fast_optitype

[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD%203--Clause-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C.svg)]()
[![Based on OptiType](https://img.shields.io/badge/Based%20on-OptiType%201.3.1-green.svg)](https://github.com/FRED-2/OptiType)
[![Built with Gemini4 Neon-xhigh](https://img.shields.io/badge/AI%20Model-Gemini4%20Neon--xhigh-8A2BE2.svg)]()

> **[English](README.md) | [한국어](README_ko.md)**

**`fast_optitype`** is a high-performance, clean-room C++17 reimplementation of **OptiType 1.3.1** for 4-digit HLA Class I genotyping from NGS (WES/WGS DNA and RNA-seq) data. It delivers **150×–500× wall-clock speedup** (up to **~1,700× pure compute speedup**) with **100% CLI option compatibility**, **zero intermediate disk files (no BAMs)**, and native vector PDF coverage plots.

> [!WARNING]
> **Important Validation Notice**
> `fast_optitype` is an independent clean-room reimplementation of **OptiType 1.3.1** (git commit `e6c03bb`, Docker `fred2/optitype:latest`, RazerS `3.5.8` / SeqAn `2.4.0`, CBC ILP).
> **It does NOT guarantee 100% identical results to original OptiType on every possible dataset.** Because of floating-point summation ordering, deterministic tie-breaking on exact MILP optima, elimination of upstream random hashing, and potential alignment edge cases, **users MUST independently validate `fast_optitype` against original OptiType on their own data before using it in research, production, or clinical workflows.**
> This project is **not affiliated with or endorsed by** the original OptiType authors or Eberhard Karls University Tübingen.

---

## Key Features

- **100% OptiType 1.3.1 CLI Compatibility**: Drop-in replacement supporting `-i/--input`, `-d/--dna`, `-r/--rna`, `-b/--beta`, `-e/--enumerate`, `-o/--outdir`, `-p/--prefix`, `-v/--verbose`, and `-c/--config` (plus optional `--threads`, `--max-cpu-pct`, `--max-ram-pct`, `--data-dir`).
- **Broad Input Support**: `.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`, `.sam`, and `.bam` (single-end and paired-end).
- **Zero Intermediate Files**: Entire pipeline streams in memory — only `*_result.tsv` and `*_coverage_plot.pdf` are written to `--outdir`.
- **Portable Cross-Server Execution**: Compiled with generic `-march=x86-64 -mpopcnt` plus runtime CPUID dispatch for AVX2 and PCLMULQDQ. Automatically respects `sched_getaffinity()` and Docker/Kubernetes cgroup v1/v2 CPU and RAM limits.
- **Zero Third-Party Build Dependencies**: Requires only standard C++17 (`g++`) and system `zlib` (plus Python 3 stdlib for `OptiTypePipeline.py` and test scripts).
- **Lightweight Docker Image**: Multi-stage `Dockerfile` produces a ~350 MB runtime image (vs. 1.78 GB for `fred2/optitype:latest`).
- **Development Attribution**: Designed, implemented, optimized, and formally invariant-tested using **`Gemini4 Neon-xhigh`**.

---

## How `fast_optitype` Achieves Its Speedup

Original **OptiType 1.3.1** spends >95% of its runtime in single-threaded `RazerS3` alignment against all 11,179 DNA (or 7,339 RNA) HLA alleles, intermediate BAM disk I/O, Python/pandas deduplication, CBC ILP solving, and `matplotlib` PDF rendering (~1.4 s alone). `fast_optitype` eliminates every bottleneck end-to-end:

```text
[Input: .fq / .fastq / .fq.gz / .fastq.gz / .sam / .bam]
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 1. Parallel Streaming I/O & Decompression (fast_gzip.cpp)         │
│  • .fastq.gz: Parallel speculative DEFLATE (pugz/rapidgzip style) │
│    - Upfront parallel DEFLATE block boundary discovery            │
│    - NUMA-local sliding-wave 16-bit speculative inflate           │
│    - 64 KB L2-strip fused: AVX2 branchless LUT resolve +          │
│      hardware PCLMULQDQ CRC32 + FASTQ parsing + Stage 1 filter    │
│    - 100% crc32_combine trailer check (auto zlib fallback)        │
│  • .fastq: Zero-page-fault reusable 1 MB buffer parallel pread()  │
│  • .sam/.bam: Dependency-free native SAM & BGZF BAM parser        │
└───────────────────────────────────────────────────────────────────┘
                          │  (In-memory stream; zero BAM disk I/O)
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 2. 3-Stage Exact RazerS3 (-i 97 -m 99999 -dr 0 -pa) Aligner       │
│  • Stage 1: L2 Bloom (512 KB) + L3 14-mer bitset (32 MB)          │
│    - Pigeonhole-exact non-overlapping seeds -> rejects 99.83%     │
│  • Stage 2: 16-mer strand hash (56,164 unique 16-mers) -> 99.987% │
│  • Stage 3: Unique-Tile compression (W=384, S=128) + adaptive     │
│    best_err pruning + L1d Window Dedup Cache + 64-bit Myers DP    │
│    + exact SeqAn 2.4.0 fwd/rev contig-end overhang symmetry       │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 3. Deterministic Pairing & Bitset Pruning (pairing_prune.cpp)     │
│  • Exact paired-end ID trimming, paired/unpaired/discordant split │
│  • Post-alignment is_frequent filtering (preserves global best)   │
│  • Deterministic exact deduplication (zero random hash collision) │
│  • 64-bit bitset overshadow allele pruning (< 15 ms)              │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 4. k-Decomposed Exact MILP Solver (ilp_solver.cpp)                │
│  • Fixing hetero = k ∈ {0..|G|} substitutes re_r = k·y_r exactly, │
│    eliminating 3|R| Big-M constraints & tightening LP relaxation  │
│  • Bounded-Variable 2-Phase Simplex + Branch-and-Bound (< 5 ms)   │
│  • Exact --beta and --enumerate N (H/J/G-excluding cuts)          │
└───────────────────────────────────────────────────────────────────┘
                          │
                          ▼
┌───────────────────────────────────────────────────────────────────┐
│ 5. Output Generation (main.cpp, pdf_plot.cpp)                     │
│  • *_result.tsv (exact OptiType 1.3.1 TSV schema)                 │
│  • *_coverage_plot.pdf (exact 4D coverage_mat + pure C++ Vector   │
│    PDF 1.4 renderer with FlateDecode compression, ~17 ms)         │
└───────────────────────────────────────────────────────────────────┘
```

### Core Algorithmic & Systems Optimizations

| Bottleneck in OptiType 1.3.1 | Optimization in `fast_optitype` | Impact |
|---|---|---|
| Single-stream `gzip` (~90 s for 42 GB) | Parallel speculative DEFLATE + AVX2 unified LUT (`256+i`) + PCLMULQDQ CRC32 + 64 KB L2-strip fusion | **~12.3 GB/s** decode+CRC+align (26× faster than `gzip -dc`) |
| `mmap` PTE faults on 42 GB `.fastq` | Zero-page-fault reusable 1 MB per-thread `pread()` + shared hybrid spin-futex thread pool | **~29.4 GB/s** end-to-end uncompressed FASTQ scan |
| `RazerS3` aligning 124M reads to 11,179 alleles | Exploits massive HLA homology (only 47,805 unique 14-mers / 56,164 unique 16-mers): L2 Bloom + L3 bitset + Unique-Tile index + L1d Window Dedup Cache + 64-bit Myers | **>99.987%** non-HLA reads rejected in ~15 ns; 100% Pigeonhole-exact |
| Intermediate BAM write/read | Fully in-memory sparse hit transfer | **0 bytes** temporary disk I/O |
| Python/pandas random-hash pruning | Deterministic 64-bit bitset deduplication & overshadow pruning | **10–60 ms** (0% randomness) |
| External `CBC` MILP with Big-M | Exact $k$-decomposed internal Simplex + Branch-and-Bound | **4–55 ms** |
| Python `matplotlib` PDF (~1.4 s) | Pure C++ Vector PDF 1.4 renderer with fast fixed-point formatting | **~17–30 ms** (~80× faster) |

---

## Observed Accuracy & Theoretical Error Bounds

### Observed Differences vs. Original OptiType 1.3.1

Validated on 5 datasets (anonymized internal human WES/RNA-seq cohorts + bundled OptiType 1.3.1 test sets) against `fred2/optitype:latest` (OptiType 1.3.1):

| Dataset | Mode | Read Pairs | Allele Set Match (`{A}`, `{B}`, `{C}`) | Observed `Reads` Diff | Observed `Objective` Diff |
|---|---|---:|---|---:|---:|
| Human WES Sample 1 (7.66 GB `.gz` / 42 GB `.fq`) | DNA | 61,814,805 | **100% Exact** | `0.0` | `4.5 × 10⁻¹³` |
| Human WES Sample 2 (7.79 GB `.gz`) | DNA | 63,409,403 | **100% Exact** | `0.0` | `6.8 × 10⁻¹³` |
| Human RNA-seq Sample 1 (5.08 GB `.gz` / 32 GB `.fq`) | RNA | 45,025,005 | **100% Exact** | `0.0` | `4.2 × 10⁻¹¹` |
| OptiType `test/exome` (FASTQ & BAM) | DNA | 45,238 / 43,392 | **100% Exact** | `0.0` | `0.0` |
| OptiType `test/rna` (FASTQ & BAM) | RNA | 1,569 / 1,515 | **100% Exact** | `0.0` | `2.8 × 10⁻¹⁴` |

- `--enumerate 3` on `test/exome`: Ranks 0, 1, and 2 matched original `Reads` (`diff = 0.0`) and `Objective` (`diff <= 2.3 × 10⁻¹³`). On Rank 2, an exact objective tie (`Reads = 1158.0, Obj = 1126.724`) selected an equally optimal allele (`A*02:13` vs. `A*01:03`).
- Coverage PDF plots were verified visually and numerically against original `matplotlib` outputs across WES, RNA-seq, and bundled test sets.

### Expected Theoretical Error Bounds & Potential Divergence Sources

1. **Floating-Point Objective Accumulation Bound**:
   - In IEEE-754 double precision ($\epsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$), reordering weighted read summations in the MILP objective produces a bounded rounding difference:
     $$|\Delta \text{Objective}| \le c \cdot N_{\text{HLA}} \cdot \epsilon_{\text{mach}}$$
   - For typical HLA-mapped read counts ($N_{\text{HLA}} \le 10^6$), this bound is $\sim 10^{-11}$ to $10^{-9}$ (strictly $< 10^{-5}$).
2. **Exact MILP Tie-Breaking ($\Delta \text{Objective} = 0$)**:
   - When two genotypes yield the **exact same** optimal objective value (common in `--enumerate N` for $N \ge 2$, or within a locus `A1`/`A2`, `B1`/`B2`, `C1`/`C2` display order), `fast_optitype`'s internal Simplex/B&B solver may select a different equally optimal genotype or swap intra-locus allele order compared to CBC.
3. **Elimination of Upstream Random Hashing**:
   - Original OptiType 1.3.1 uses `np.random.rand()` dot-product hashing in `prune_identical_alleles` and `prune_identical_reads`. `fast_optitype` replaces this with 100% deterministic exact comparison, eliminating non-deterministic hash collisions.
4. **Alignment Edge Cases**:
   - `fast_optitype` reproduces SeqAn 2.4.0 RazerS 3.5.8 (`-i 97 -m 99999 -dr 0 -pa`), including its asymmetric fwd/rev contig-boundary overhang rule.
   - Non-ACGT IUPAC ambiguity symbols (e.g., `R`, `Y`, `K`, `M`) are treated as mismatches (same as `N`).
   - Reads shorter than 14 bp or longer than 248 bp bypass tiling and run direct full-allele Myers edit distance. Rare undocumented SeqAn 2.4.0 tie-breaking near the `-m 99999 -pa` purge limit could theoretically cause minor differences on unusual datasets.
5. **PDF Output**:
   - The 4D coverage matrix (`coverage_mat`) is mathematically identical, while PDF files are rendered by a native C++ vector PDF 1.4 engine rather than `matplotlib` (visually equivalent, not binary-identical).

---

## Benchmark Summary

Measured on a 4-socket Intel Xeon Platinum 8268 server (96 physical cores / 192 logical threads, 1 TiB RAM, Ubuntu 20.04, shared load ~26–30) against original `fred2/optitype:latest`:

| Dataset & Storage Condition | Original `fred2/optitype` | `fast_optitype` | Speedup | Notes |
|---|---:|---:|---:|---|
| **Human WES Sample 1** — uncompressed `.fastq` (42 GB, `/dev/shm`) | 723.7 s | **1.58 s** (64T) / **1.81 s** (128T) | **457×** (~**1,700×** compute) | 29.4 GB/s (`pread` ~1.16 s + compute ~0.42 s) |
| **Human RNA-seq Sample 1** — uncompressed `.fastq` (32 GB, `/dev/shm`) | 700.0 s | **1.38 s** (96T) / **1.40 s** (128T) | **506×** | 28.0 GB/s end-to-end |
| **Human WES Sample 1** — `.fastq.gz` (7.66 GB, `/dev/shm`) | 723.7 s | **3.41 s** (128T) | **212×** | Parallel speculative DEFLATE + CRC32 verified |
| **Human WES Sample 1** — `.fastq.gz` (Warm GlusterFS / Docker) | 723.7 s | **4.22 s** / **4.94 s** (Docker) | **172×** / **146×** | Native & `fast-optitype` Docker |
| **Human WES Sample 2** — `.fastq.gz` (Warm / Cold GlusterFS) | 723.5 s | **4.42 s** / **~14.9 s** (Cold) | **164×** / **49×** | Cold GlusterFS network I/O floor (~1.15 GB/s) |
| **Human RNA-seq Sample 1** — `.fastq.gz` (`/dev/shm` / Docker) | 700.0 s | **4.47 s** / **5.23 s** (Docker) | **157×** / **134×** | L1d Window Dedup Cache |
| **OptiType `test/exome`** (FASTQ / BAM) | 33.2 s | **0.23 s** / **0.50 s** | **144×** / **66×** | Exact match (`diff = 0.0`) |
| **OptiType `test/rna`** (FASTQ / BAM) | 7.56 s | **0.19 s** / **0.11 s** | **39×** / **68×** | Exact match (`diff = 2.8e-14`) |

### Thread Scaling Curve (Human WES Sample 1, `/dev/shm`)

| Threads | % of 192 Logical CPUs | `.fastq.gz` (7.66 GB) | Uncompressed `.fastq` (42 GB) |
|---:|---:|---:|---:|
| 8 | 4.2% | 18.43 s | — |
| 16 | 8.3% | 10.72 s | — |
| 32 | 16.7% | 7.65 s | 2.45 s |
| 48 | 25.0% | 5.79 s | — |
| 64 | 33.3% | 4.80 s | **1.58 s** |
| 96 | 50.0% | 3.66 s | 1.81 s |
| **128 (Auto Default)** | **66.7%** | **3.41 s (Optimal)** | **1.81 s** |
| 160 | 83.3% | 3.73 s | 1.79 s |
| 192 | 100.0% | 4.78 s | 1.94 s |

---

## Requirements

- **OS**: Linux (x86-64)
- **Compiler**: `g++ >= 9` (C++17), `make`
- **Libraries**: `zlib` (`zlib1g-dev` for build, `zlib1g` at runtime), `pthread`
- **Optional**:
  - `Python >= 3.8` (stdlib only for `OptiTypePipeline.py` and `tests/`; `h5py` or `pandas+tables` — or `fred2/optitype` Docker image — only once for initial `alleles.h5` export)
  - `Docker` (for containerized build/execution)

---

## Installation

### Option 1: Docker (Recommended — Automatic Reference Setup)

```bash
git clone https://github.com/agicict/fast_optitype.git
cd fast_optitype

# Automatically compiles C++17 engine, downloads official OptiType 1.3.1 reference data,
# and builds dna_index.bin / rna_index.bin inside a multi-stage container:
docker build -t fast-optitype .
```

> **Offline Docker Build**: Place `hla_reference_dna.fasta`, `hla_reference_rna.fasta`, `alleles_table.tsv`, and `alleles_features.tsv` (or pre-built `dna_index.bin` and `rna_index.bin`) inside `data/` before running `docker build --build-arg BASE_IMAGE=<local-ubuntu-22.04> -t fast-optitype .`.

### Option 2: Native Linux Build from Source

```bash
git clone https://github.com/agicict/fast_optitype.git
cd fast_optitype

# 1. Compile fast_optitype and build_index
make -j"$(nproc)" all

# 2. Fetch official OptiType 1.3.1 reference data and build binary indices (~5 sec)
#    (Requires python3-h5py or pandas+tables; see offline alternatives below)
make setup-data

# Offline alternatives (if you already have fred2/optitype Docker image or OptiType data/):
#   python3 scripts/setup_reference.py --from-docker fred2/optitype --data-dir data
#   python3 scripts/setup_reference.py --from-dir /path/to/OptiType/data --data-dir data

# 3. Run the 6-suite property & invariant test suite
make test
```

---

## Usage

### Command-Line Options

All original OptiType 1.3.1 options keep their exact names and semantics:

| Option | Required | Default | Description |
|---|---|---|---|
| `-i, --input FQ [FQ ...]` | Yes | — | 1 file (single-end) or 2 files (paired-end): `.fq`, `.fastq`, `.fq.gz`, `.fastq.gz`, `.sam`, `.bam`. |
| `-d, --dna` | One of `-d`/`-r` | — | DNA / WES / WGS mode. |
| `-r, --rna` | One of `-d`/`-r` | — | RNA-seq mode. |
| `-o, --outdir DIR` | Yes | — | Output directory for `*_result.tsv` and `*_coverage_plot.pdf`. |
| `-b, --beta B` | No | `0.009` | Homozygosity detection penalty (`0.0 <= B < 0.1`). |
| `-e, --enumerate N` | No | `1` | Number of top optimal/sub-optimal solutions to output (`N >= 1`). |
| `-p, --prefix STR` | No | Timestamp | Output filename prefix. If omitted, creates `<outdir>/<YYYY_MM_DD_HH_MM_SS>/`. |
| `-v, --verbose` | No | Off | Print stage timings, read/mapping counts, CRC32 verification, and ILP summary. |
| `-c, --config FILE` | No | `./config.ini` | OptiType-compatible `config.ini` (`unpaired_weight`, `use_discordant`, etc.). |
| `--threads N` | No (ext) | Auto-optimal | Explicit worker thread count (overrides `--max-cpu-pct` and `config.ini`). |
| `--max-cpu-pct PCT` | No (ext) | Auto-optimal | Max CPU % (`1..100`). Auto-optimal uses 100% for `<=96` CPUs and ~67% (e.g., 128/192) on `>96`-CPU HT servers. |
| `--max-ram-pct PCT` | No (ext) | `80.0` | Max RAM % (`1..100`). Automatically adapts sliding-wave chunk size to fit RAM budget. |
| `--data-dir DIR` | No (ext) | Auto-detected | Directory containing `dna_index.bin` / `rna_index.bin`. |

### Examples

#### 1. Native C++ Binary — Paired-End WES (DNA)
```bash
./fast_optitype \
    --input /path/to/sample_R1.fastq.gz /path/to/sample_R2.fastq.gz \
    --dna \
    --beta 0.009 \
    --enumerate 1 \
    --outdir /path/to/outdir \
    --prefix sample_wes \
    --config ./config.ini \
    --data-dir ./data \
    --max-ram-pct 80 \
    --verbose
```

#### 2. Python 3 Wrapper (`OptiTypePipeline.py`) — Paired-End RNA-seq
```bash
python3 OptiTypePipeline.py \
    --input /path/to/rna_R1.fastq.gz /path/to/rna_R2.fastq.gz \
    --rna \
    --beta 0.009 \
    --enumerate 1 \
    --outdir /path/to/outdir \
    --prefix sample_rna \
    --threads 32 \
    --max-ram-pct 80 \
    --verbose
```

#### 3. Docker — Drop-In Replacement for `fred2/optitype`
```bash
docker run --rm --user "$(id -u):$(id -g)" \
    -v /path/to/fastq_dir:/data:ro \
    -v /path/to/outdir:/outdir \
    fast-optitype \
    -i /data/sample_R1.fastq.gz /data/sample_R2.fastq.gz \
    -d -o /outdir -p sample_wes -v
```

#### 4. Container Resource Limits (Auto-Detected via cgroup v1/v2)
```bash
# Automatically detects avail_cpus=16, threads=16, max_ram_gb=6.4
docker run --rm --user "$(id -u):$(id -g)" --cpus=16 --memory=8g \
    -v /path/to/fastq_dir:/data:ro \
    -v /path/to/outdir:/outdir \
    fast-optitype \
    -i /data/rna_R1.fastq.gz /data/rna_R2.fastq.gz -r -o /outdir -p sample_rna -v
```

### Comparing Outputs Against Original OptiType
```bash
python3 tests/compare_outputs.py \
    --orig /path/to/orig_result.tsv \
    --fast /path/to/fast_result.tsv \
    --tol 1e-5
```

---

## Project Structure

```text
fast_optitype/
├── Dockerfile                  # Portable multi-stage container build
├── LICENSE                     # BSD 3-Clause License
├── Makefile                    # C++17 build, data setup, index, and test targets
├── OptiTypePipeline.py         # OptiType 1.3.1 CLI-compatible Python 3 stdlib wrapper
├── README.md                   # English documentation
├── README_ko.md                # Korean documentation
├── THIRD_PARTY_LICENSES.md     # OptiType (BSD-3-Clause), IPD-IMGT/HLA (CC BY-ND), zlib notices
├── config.ini                  # Default OptiType-compatible settings
├── data/
│   └── README.md               # Instructions for local reference setup (not committed to Git)
├── scripts/
│   └── setup_reference.py      # Fetches official OptiType 1.3.1 data & builds .bin indices
├── src/
│   ├── aligner.cpp / .hpp      # 3-stage filter + Unique-Tile + Window Cache + 64-bit Myers
│   ├── build_index.cpp         # Reference FASTA/TSV -> binary index builder
│   ├── fast_gzip.cpp / .hpp    # Speculative parallel DEFLATE (AVX2+PCLMULQDQ) + pread FASTQ
│   ├── ilp_solver.cpp / .hpp   # k-decomposed Simplex + Branch-and-Bound exact MILP solver
│   ├── main.cpp                # CLI parser & cgroup/affinity resource auto-detection
│   ├── pairing_prune.cpp / .hpp# Paired-end classification + deterministic bitset pruning
│   ├── pdf_plot.cpp / .hpp     # 4D coverage matrix + pure C++ Vector PDF 1.4 renderer
│   ├── ref_index.cpp / .hpp    # L2 Bloom + L3 14-mer bitset + 16-mer hash + tile index
│   └── sam_bam.cpp / .hpp      # Native SAM & BGZF BAM parser (supports XA tags)
└── tests/
    ├── compare_outputs.py      # Numerical & allele-set equivalence validator
    └── run_property_tests.py   # 6 property & regression test suites
```

---

## Known Limitations & Troubleshooting

- **Reference Version**: Uses the official **OptiType 1.3.1** HLA Class I reference (IMGT/HLA 3.14.0) to preserve compatibility with OptiType 1.3.1 benchmarks.
- **Multi-Member GZIP (e.g., `bgzip` or concatenated `.gz`)**: Speculative parallel DEFLATE automatically detects multi-member gzip streams (or any CRC32/stitch mismatch) and transparently falls back to standard sequential `zlib` with 100% accuracy.
- **ARM64 / Non-x86-64 CPUs**: Current Makefile targets Linux `x86-64` (`-march=x86-64 -mpopcnt` with x86 CPUID dispatch for AVX2/PCLMULQDQ).
- **Network Filesystems (NFS / GlusterFS)**: Cold-cache wall-clock time is bounded by storage read bandwidth (e.g., ~1.15 GB/s for 7.8 GB ≈ ~7 s I/O floor). Copy FASTQs to local NVMe or `/dev/shm` for peak wall-clock throughput.

---

## License & Third-Party Notices

- `fast_optitype` source code is licensed under the **BSD 3-Clause License** — see [LICENSE](LICENSE).
- Upstream **OptiType 1.3.1** is licensed under the **BSD 3-Clause License**, and HLA reference sequences originate from the **IPD-IMGT/HLA Database** (**CC BY-ND 4.0**). No modified HLA sequence data or binary indices are distributed in this repository; users fetch official upstream data directly via `scripts/setup_reference.py`. See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) for full notices.

---

## Citation

If you use `fast_optitype` in published work, please cite the original **OptiType** paper and the **IPD-IMGT/HLA Database**, and reference this implementation:

1. **OptiType**: Szolek A, Schubert B, Mohr C, Sturm M, Feldhahn M, Kohlbacher O (2014). *OptiType: precision HLA typing from next-generation sequencing data.* Bioinformatics, 30(23):3310–3316. https://doi.org/10.1093/bioinformatics/btu548
2. **IPD-IMGT/HLA**: Barker DJ, Maccari G, Georgiou X, Cooper MA, Flicek P, Robinson J, Marsh SGE (2023). *The IPD-IMGT/HLA database.* Nucleic Acids Research, 51(D1):D1053–D1060. https://doi.org/10.1093/nar/gkac1011
3. **fast_optitype**: Clean-room C++17 accelerated reimplementation of OptiType 1.3.1 (developed with `Gemini4 Neon-xhigh`).

---

## Contributing

Bug reports, independent benchmark/validation reports across diverse datasets, and pull requests are welcome! When reporting a discrepancy against original OptiType 1.3.1, please include your CLI command, `-v` verbose output, `tests/compare_outputs.py` output, and hardware/OS details.
