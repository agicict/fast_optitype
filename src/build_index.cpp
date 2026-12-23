#include "ref_index.hpp"
#include <chrono>
#include <iostream>

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: build_index <data_dir>\n";
        return 1;
    }
    std::string dir = argv[1];
    auto build_one = [&](const std::string& fasta, const std::string& out_bin, bool is_rna) {
        auto t0 = std::chrono::steady_clock::now();
        fast_optitype::RefIndex idx;
        if (!idx.build_from_files(dir + "/" + fasta,
                                  dir + "/alleles_table.tsv",
                                  dir + "/alleles_features.tsv",
                                  is_rna)) {
            std::cerr << "Failed to build " << out_bin << "\n";
            return false;
        }
        if (!idx.save_binary(dir + "/" + out_bin)) {
            std::cerr << "Failed to save " << out_bin << "\n";
            return false;
        }
        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        std::cout << out_bin << ": alleles=" << idx.alleles.size()
                  << " tiles=" << idx.tiles.size()
                  << " kmer14_uniq=" << idx.kmer14_list.size()
                  << " inv16_postings=" << idx.inv16_postings.size()
                  << " built in " << ms << " ms\n";
        return true;
    };

    if (!build_one("hla_reference_dna.fasta", "dna_index.bin", false)) return 1;
    if (!build_one("hla_reference_rna.fasta", "rna_index.bin", true)) return 1;
    return 0;
}
