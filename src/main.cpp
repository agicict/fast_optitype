#include "aligner.hpp"
#include "fast_gzip.hpp"
#include "ilp_solver.hpp"
#include "pairing_prune.hpp"
#include "pdf_plot.hpp"
#include "ref_index.hpp"
#include "sam_bam.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <libgen.h>
#include <limits.h>
#include <sched.h>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>

using namespace fast_optitype;

namespace {

static void print_usage() {
    std::cout <<
        "usage: OptiType [-h] --input FQ [FQ ...] (--rna | --dna) [--beta B]\n"
        "                [--enumerate N] --outdir OUTDIR [--prefix PREFIX]\n"
        "                [--verbose] [--config CONFIG]\n"
        "                [--threads THREADS] [--max-cpu-pct PCT] [--max-ram-pct PCT]\n\n"
        "fast_optitype: 4-digit HLA typer (OptiType 1.3.1 compatible, high-speed C++17 engine)\n\n"
        "required arguments:\n"
        "  --input FQ [FQ ...], -i FQ [FQ ...]\n"
        "                        Fastq (.fq/.fastq/.fq.gz/.fastq.gz) or .sam/.bam file(s).\n"
        "                        One file: single-end mode, two files: paired-end mode.\n"
        "  --rna, -r             Use with RNA sequencing data.\n"
        "  --dna, -d             Use with DNA sequencing data.\n"
        "  --outdir OUTDIR, -o OUTDIR\n"
        "                        Specifies the out directory to which all files should be written.\n\n"
        "optional arguments:\n"
        "  -h, --help            Show this help message and exit.\n"
        "  --beta B, -b B        Beta value for homozygosity detection. Default: 0.009.\n"
        "  --enumerate N, -e N   Number of enumerations. Default: 1.\n"
        "  --prefix PREFIX, -p PREFIX\n"
        "                        Specifies prefix of output files.\n"
        "  --verbose, -v         Set verbose mode on.\n"
        "  --config CONFIG, -c CONFIG\n"
        "                        Path to config file. Default: config.ini alongside executable.\n"
        "  --threads N           Explicit thread count override (overrides --max-cpu-pct / config.ini).\n"
        "  --max-cpu-pct PCT     Maximum CPU utilization percent (1..100). Default: auto-optimal\n"
        "                        (100% for <=96 CPUs; ~67% e.g. 128/192 on >96-CPU HT servers).\n"
        "  --max-ram-pct PCT     Maximum RAM utilization percent (1..100). Default: 80.\n"
        "  --data-dir DIR        Directory containing pre-built dna_index.bin / rna_index.bin.\n";
}

// Detect actual available CPU count respecting sched_getaffinity and cgroup v1/v2 limits
static int detect_available_cpus() {
    int hw = static_cast<int>(std::thread::hardware_concurrency());
    if (hw < 1) hw = 1;

    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof(set), &set) == 0) {
        int aff = CPU_COUNT(&set);
        if (aff >= 1 && aff < hw) hw = aff;
    }

    // Check cgroup v2 cpu.max
    {
        std::ifstream f("/sys/fs/cgroup/cpu.max");
        std::string quota_s;
        long long period = 0;
        if (f >> quota_s >> period && quota_s != "max" && period > 0) {
            long long quota = std::stoll(quota_s);
            int cg = static_cast<int>(std::max(1LL, (quota + period - 1) / period));
            if (cg < hw) hw = cg;
        }
    }
    // Check cgroup v1 cpu.cfs_quota_us / cpu.cfs_period_us
    {
        std::ifstream fq("/sys/fs/cgroup/cpu/cpu.cfs_quota_us");
        std::ifstream fp("/sys/fs/cgroup/cpu/cpu.cfs_period_us");
        long long quota = -1, period = 0;
        if ((fq >> quota) && (fp >> period) && quota > 0 && period > 0) {
            int cg = static_cast<int>(std::max(1LL, (quota + period - 1) / period));
            if (cg < hw) hw = cg;
        }
    }
    return hw;
}

// Detect available RAM bytes respecting /proc/meminfo and cgroup v1/v2 memory limits
static size_t detect_available_ram_bytes() {
    size_t mem_bytes = 8ULL << 30;
    {
        std::ifstream f("/proc/meminfo");
        std::string key;
        size_t val = 0;
        std::string unit;
        while (f >> key >> val >> unit) {
            if (key == "MemTotal:") {
                mem_bytes = val * 1024ULL;
                break;
            }
        }
    }
    // Check cgroup v2 memory.max
    {
        std::ifstream f("/sys/fs/cgroup/memory.max");
        std::string s;
        if (f >> s && s != "max") {
            size_t lim = static_cast<size_t>(std::stoull(s));
            if (lim > 0 && lim < mem_bytes) mem_bytes = lim;
        }
    }
    // Check cgroup v1 memory.limit_in_bytes
    {
        std::ifstream f("/sys/fs/cgroup/memory/memory.limit_in_bytes");
        size_t lim = 0;
        if ((f >> lim) && lim > 0 && lim < mem_bytes) mem_bytes = lim;
    }
    return mem_bytes;
}

static bool mkdir_p(const std::string& path) {
    if (path.empty()) return false;
    struct stat st{};
    if (stat(path.c_str(), &st) == 0) return S_ISDIR(st.st_mode);
    std::string cur;
    size_t pos = 0;
    if (path[0] == '/') { cur = "/"; pos = 1; }
    while (pos <= path.size()) {
        size_t sl = path.find('/', pos);
        std::string part = (sl == std::string::npos) ? path.substr(pos) : path.substr(pos, sl - pos);
        if (!part.empty()) {
            if (!cur.empty() && cur.back() != '/') cur.push_back('/');
            cur += part;
            if (stat(cur.c_str(), &st) != 0) {
                if (mkdir(cur.c_str(), 0775) != 0 && errno != EEXIST) return false;
            }
        }
        if (sl == std::string::npos) break;
        pos = sl + 1;
    }
    return true;
}

static bool file_exists(const std::string& p) {
    struct stat st{};
    return stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

static std::string get_exe_dir() {
    char buf[PATH_MAX];
    ssize_t len = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (len <= 0) return ".";
    buf[len] = '\0';
    return std::string(dirname(buf));
}

static std::string trim_str(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

static std::string to_lower_str(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

struct ConfigValues {
    int mapping_threads = 0; // 0 = auto
    int ilp_threads = 0;
    double unpaired_weight = 0.0;
    bool use_discordant = false;
    bool deletebam = true;
};

static bool parse_config_ini(const std::string& path, ConfigValues& cfg) {
    std::ifstream fin(path);
    if (!fin) return false;
    std::string line, section;
    while (std::getline(fin, line)) {
        size_t hash = line.find_first_of("#;");
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim_str(line);
        if (line.empty()) continue;
        if (line.front() == '[' && line.back() == ']') {
            section = to_lower_str(trim_str(line.substr(1, line.size() - 2)));
            continue;
        }
        size_t eq = line.find('=');
        if (eq == std::string::npos) continue;
        std::string key = to_lower_str(trim_str(line.substr(0, eq)));
        std::string val = trim_str(line.substr(eq + 1));
        std::string val_low = to_lower_str(val);
        if (section == "mapping" && key == "threads") {
            if (val_low != "auto") cfg.mapping_threads = std::atoi(val.c_str());
        } else if (section == "ilp" && key == "threads") {
            if (val_low != "auto") cfg.ilp_threads = std::atoi(val.c_str());
        } else if (section == "behavior" && key == "unpaired_weight") {
            cfg.unpaired_weight = std::atof(val.c_str());
        } else if (section == "behavior" && key == "use_discordant") {
            cfg.use_discordant = (val_low == "true" || val_low == "1" || val_low == "yes");
        } else if (section == "behavior" && key == "deletebam") {
            cfg.deletebam = (val_low == "true" || val_low == "1" || val_low == "yes");
        }
    }
    return true;
}

static std::string get_extension(const std::string& path) {
    size_t dot = path.rfind('.');
    if (dot == std::string::npos) return "";
    return path.substr(dot + 1);
}

static std::string format_optitype_float(double v) {
    // Match Python pandas float formatting: integer values get ".0" (e.g. 1571.0),
    // non-integers print full IEEE double precision without trailing zeros.
    if (std::fabs(v - std::round(v)) < 1e-12) {
        char buf[64];
        snprintf(buf, sizeof(buf), "%.1f", v);
        return buf;
    }
    char buf[64];
    snprintf(buf, sizeof(buf), "%.15g", v);
    return buf;
}

} // anonymous namespace

int main(int argc, char** argv) {
    auto t_start = std::chrono::steady_clock::now();

    std::vector<std::string> inputs;
    bool is_rna = false;
    bool is_dna = false;
    double beta = 0.009;
    int enumerate_n = 1;
    std::string outdir;
    std::string prefix;
    bool has_prefix = false;
    bool verbose = false;
    std::string config_path;
    bool has_config = false;
    int explicit_threads = -1;
    double max_cpu_pct = 100.0;
    bool has_max_cpu_pct = false;
    double max_ram_pct = 80.0;
    std::string data_dir;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            print_usage();
            return 0;
        } else if (arg == "-i" || arg == "--input") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                inputs.push_back(argv[++i]);
            }
        } else if (arg == "-r" || arg == "--rna") {
            is_rna = true;
        } else if (arg == "-d" || arg == "--dna") {
            is_dna = true;
        } else if ((arg == "-b" || arg == "--beta") && i + 1 < argc) {
            beta = std::atof(argv[++i]);
        } else if ((arg == "-e" || arg == "--enumerate") && i + 1 < argc) {
            enumerate_n = std::atoi(argv[++i]);
        } else if ((arg == "-o" || arg == "--outdir") && i + 1 < argc) {
            outdir = argv[++i];
        } else if ((arg == "-p" || arg == "--prefix") && i + 1 < argc) {
            prefix = argv[++i];
            has_prefix = true;
        } else if (arg == "-v" || arg == "--verbose") {
            verbose = true;
        } else if ((arg == "-c" || arg == "--config") && i + 1 < argc) {
            config_path = argv[++i];
            has_config = true;
        } else if (arg == "--threads" && i + 1 < argc) {
            explicit_threads = std::atoi(argv[++i]);
        } else if (arg == "--max-cpu-pct" && i + 1 < argc) {
            max_cpu_pct = std::atof(argv[++i]);
            has_max_cpu_pct = true;
        } else if (arg == "--max-ram-pct" && i + 1 < argc) {
            max_ram_pct = std::atof(argv[++i]);
        } else if (arg == "--data-dir" && i + 1 < argc) {
            data_dir = argv[++i];
        } else {
            std::cerr << "Error: unknown or incomplete argument: " << arg << "\n";
            print_usage();
            return 2;
        }
    }

    // Validate required options (exact OptiType 1.3.1 checks)
    if (inputs.empty() || outdir.empty() || (is_rna == is_dna)) {
        std::cerr << "Error: --input, --outdir, and exactly one of --rna or --dna are required.\n";
        print_usage();
        return 2;
    }
    if (inputs.size() != 1 && inputs.size() != 2) {
        std::cerr << "Number of input files can only be 1 (single-end) or 2 (paired-end)\n";
        return -1;
    }
    if (beta < 0.0 || beta >= 0.1) {
        std::cerr << "Beta value is not correctly chosen. Please choose another beta value between [0,0.1]\n";
        return -1;
    }
    if (enumerate_n <= 0) {
        std::cerr << "The specified number of enumerations must be bigger than 0\n";
        return -1;
    }
    if (max_cpu_pct <= 0.0 || max_cpu_pct > 100.0) {
        std::cerr << "Error: --max-cpu-pct must be in (0, 100]\n";
        return 2;
    }
    if (max_ram_pct <= 0.0 || max_ram_pct > 100.0) {
        std::cerr << "Error: --max-ram-pct must be in (0, 100]\n";
        return 2;
    }

    std::string ext0 = get_extension(inputs[0]);
    for (const auto& inp : inputs) {
        if (get_extension(inp) != ext0) {
            std::cerr << "Error: Mixed input file extensions\n";
            return 2;
        }
        if (!file_exists(inp)) {
            std::cerr << "Error: Input file not found: " << inp << "\n";
            return 2;
        }
    }

    std::string ext_low = to_lower_str(ext0);
    bool bam_input = (ext_low == "sam" || ext_low == "bam");

    // Locate config.ini & data directory
    std::string exe_dir = get_exe_dir();
    if (!has_config) {
        std::string def_cfg = exe_dir + "/config.ini";
        if (file_exists(def_cfg)) config_path = def_cfg;
        else if (file_exists("/usr/local/share/fast_optitype/config.ini")) {
            config_path = "/usr/local/share/fast_optitype/config.ini";
        }
    } else if (!file_exists(config_path)) {
        std::cerr << "Config file not found: " << config_path << "\n";
        return -1;
    }

    ConfigValues cfg;
    if (!config_path.empty()) {
        parse_config_ini(config_path, cfg);
    }

    if (data_dir.empty()) {
        if (file_exists(exe_dir + "/data/dna_index.bin")) data_dir = exe_dir + "/data";
        else if (file_exists(exe_dir + "/../data/dna_index.bin")) data_dir = exe_dir + "/../data";
        else if (file_exists("/usr/local/share/fast_optitype/data/dna_index.bin")) {
            data_dir = "/usr/local/share/fast_optitype/data";
        } else {
            data_dir = "data";
        }
    }

    // Dynamic CPU & RAM resource calculation
    int avail_cpus = detect_available_cpus();
    size_t avail_ram = detect_available_ram_bytes();
    int max_allowed_threads = std::max(1, static_cast<int>(std::floor(avail_cpus * (max_cpu_pct / 100.0) + 1e-9)));
    // Empirical optimal default: 100% up to 96 logical CPUs; ~67% (128 on 192-CPU) on >96-CPU HT servers
    int optimal_default_threads = (avail_cpus <= 96)
        ? avail_cpus
        : std::min(avail_cpus, std::max(96, static_cast<int>(std::floor(avail_cpus * (2.0 / 3.0) + 1e-9))));
    int num_threads = optimal_default_threads;
    if (explicit_threads > 0) {
        num_threads = std::min(explicit_threads, avail_cpus);
    } else if (has_max_cpu_pct) {
        num_threads = max_allowed_threads;
    } else if (has_config && cfg.mapping_threads > 0) {
        num_threads = std::min(cfg.mapping_threads, max_allowed_threads);
    }
    size_t max_ram_bytes = static_cast<size_t>(static_cast<double>(avail_ram) * (max_ram_pct / 100.0));

    // Output paths (exact OptiType 1.3.1 convention)
    std::time_t now_t = std::time(nullptr);
    std::tm tm_now{};
    localtime_r(&now_t, &tm_now);
    char date_buf[32];
    std::strftime(date_buf, sizeof(date_buf), "%Y_%m_%d_%H_%M_%S", &tm_now);
    std::string date_str(date_buf);

    std::string final_outdir = outdir;
    std::string final_prefix = prefix;
    if (!has_prefix) {
        final_prefix = date_str;
        final_outdir = outdir + "/" + date_str;
    }
    if (!mkdir_p(final_outdir)) {
        std::cerr << "Error: cannot create output directory: " << final_outdir << "\n";
        return 1;
    }

    std::string out_tsv = final_outdir + "/" + final_prefix + "_result.tsv";
    std::string out_pdf = final_outdir + "/" + final_prefix + "_coverage_plot.pdf";

    // 1. Load pre-built binary HLA reference index
    auto t_idx0 = std::chrono::steady_clock::now();
    RefIndex idx;
    std::string idx_bin = data_dir + "/" + (is_rna ? "rna_index.bin" : "dna_index.bin");
    if (!idx.load_binary(idx_bin)) {
        // Fallback: build directly from FASTA/TSV in data_dir
        std::string fa = data_dir + "/" + (is_rna ? "hla_reference_rna.fasta" : "hla_reference_dna.fasta");
        if (!idx.build_from_files(fa, data_dir + "/alleles_table.tsv", data_dir + "/alleles_features.tsv", is_rna)) {
            std::cerr << "Error: failed to load reference index from " << data_dir << "\n";
            return 1;
        }
    }
    auto t_idx1 = std::chrono::steady_clock::now();

    if (verbose) {
        double idx_ms = std::chrono::duration<double, std::milli>(t_idx1 - t_idx0).count();
        std::cout << "[fast_optitype] mode=" << (is_rna ? "RNA" : "DNA")
                  << " avail_cpus=" << avail_cpus << " threads=" << num_threads
                  << " max_ram_gb=" << std::fixed << std::setprecision(1) << (max_ram_bytes / (1024.0 * 1024.0 * 1024.0))
                  << " idx_load_ms=" << idx_ms << "\n";
    }

    // 2. Align or load BAM/SAM (concurrent R1 & R2 for paired-end!)
    auto t_aln0 = std::chrono::steady_clock::now();
    bool is_paired = (inputs.size() == 2);
    AlignResult res1, res2;
    FastqStats st1, st2;
    bool ok1 = false, ok2 = true;

    if (bam_input) {
        if (is_paired && num_threads >= 2) {
            std::thread t2([&]() { ok2 = load_sam_or_bam(inputs[1], idx, res2); });
            ok1 = load_sam_or_bam(inputs[0], idx, res1);
            t2.join();
        } else {
            ok1 = load_sam_or_bam(inputs[0], idx, res1);
            if (is_paired) ok2 = load_sam_or_bam(inputs[1], idx, res2);
        }
    } else {
        if (is_paired) {
            ok1 = align_fastq_pair(inputs[0], inputs[1], idx, num_threads, max_ram_bytes, verbose, res1, res2, &st1, &st2);
            ok2 = ok1;
        } else {
            ok1 = align_fastq_file(inputs[0], idx, num_threads, max_ram_bytes, verbose, res1, &st1);
        }
    }
    auto t_aln1 = std::chrono::steady_clock::now();

    if (!ok1 || !ok2) {
        std::cerr << "Error: failed processing input alignment/FASTQ file(s).\n";
        return 1;
    }

    if (verbose) {
        double aln_ms = std::chrono::duration<double, std::milli>(t_aln1 - t_aln0).count();
        std::cout << "[fast_optitype] align_ms=" << aln_ms
                  << " R1_reads=" << st1.total_reads << " R1_mapped=" << res1.reads.size()
                  << " (pgzip=" << st1.used_parallel_gzip << " crc=" << st1.crc_verified << ")";
        if (is_paired) {
            std::cout << " R2_reads=" << st2.total_reads << " R2_mapped=" << res2.reads.size()
                      << " (pgzip=" << st2.used_parallel_gzip << " crc=" << st2.crc_verified << ")";
        }
        std::cout << "\n";
    }

    // 3. Pairing & Deterministic Dimensionality Reduction
    auto t_pr0 = std::chrono::steady_clock::now();
    CompactModel model;
    PairingState pairing;
    if (!build_compact_model(idx, std::move(res1), std::move(res2), is_paired,
                             cfg.unpaired_weight, cfg.use_discordant, verbose, model, pairing)) {
        std::cerr << "Error: failed to build compact HLA typing model.\n";
        return 1;
    }
    auto t_pr1 = std::chrono::steady_clock::now();

    // 4. Exact k-Decomposed MILP Solver
    auto t_ilp0 = std::chrono::steady_clock::now();
    std::vector<TypingSolution> solutions;
    if (!solve_optitype_ilp(model, idx, beta, 2, enumerate_n, verbose, solutions)) {
        std::cerr << "Error: ILP solver failed to find an optimal HLA typing.\n";
        return 1;
    }
    auto t_ilp1 = std::chrono::steady_clock::now();

    // 5. Write TSV output (exact OptiType 1.3.1 format)
    {
        std::ofstream fout(out_tsv);
        if (!fout) {
            std::cerr << "Error: cannot write TSV output: " << out_tsv << "\n";
            return 1;
        }
        fout << "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n";
        auto allele_4d = [&](int32_t gid) -> std::string {
            return (gid >= 0) ? idx.alleles[gid].four_digit : "";
        };
        for (size_t i = 0; i < solutions.size(); ++i) {
            const auto& s = solutions[i];
            fout << i << "\t"
                 << allele_4d(s.A1) << "\t" << allele_4d(s.A2) << "\t"
                 << allele_4d(s.B1) << "\t" << allele_4d(s.B2) << "\t"
                 << allele_4d(s.C1) << "\t" << allele_4d(s.C2) << "\t"
                 << format_optitype_float(s.nof_reads) << "\t"
                 << format_optitype_float(s.objective) << "\n";
        }
    }

    // 6. Calculate coverage & render native vector PDF (~2 ms)
    auto t_pdf0 = std::chrono::steady_clock::now();
    auto cov_mats = calculate_coverage_matrices(pairing, idx, solutions[0]);
    if (!write_coverage_pdf(out_pdf, cov_mats, idx)) {
        std::cerr << "Error: failed to write coverage PDF: " << out_pdf << "\n";
        return 1;
    }
    auto t_pdf1 = std::chrono::steady_clock::now();

    if (verbose) {
        double pr_ms = std::chrono::duration<double, std::milli>(t_pr1 - t_pr0).count();
        double ilp_ms = std::chrono::duration<double, std::milli>(t_ilp1 - t_ilp0).count();
        double pdf_ms = std::chrono::duration<double, std::milli>(t_pdf1 - t_pdf0).count();
        double tot_ms = std::chrono::duration<double, std::milli>(t_pdf1 - t_start).count();
        std::cout << "[fast_optitype] prune_ms=" << pr_ms
                  << " ilp_ms=" << ilp_ms
                  << " pdf_ms=" << pdf_ms
                  << " total_ms=" << tot_ms << "\n";
    }

    return 0;
}
