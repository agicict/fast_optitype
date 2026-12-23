#include "ref_index.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace fast_optitype {

const uint8_t BASE_TO_2BIT[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
};

const char COMP_BASE[256] = {
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','T','N','G','N','N','N','C','N','N','N','N','N','N','N','N',
    'N','N','N','N','A','N','N','N','N','N','N','N','N','N','N','N',
    'N','T','N','G','N','N','N','C','N','N','N','N','N','N','N','N',
    'N','N','N','N','A','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
    'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N'
};

// Exact freq_alleles list from OptiType 1.3.1 OptiTypePipeline.py
static const char* FREQ_ALLELES_STR =
    "A*01:01 A*01:02 A*01:03 A*01:06 A*01:09 A*01:23 A*01:38 A*01:44 A*02:01 A*02:02 A*02:03 A*02:04 A*02:05 A*02:06 A*02:07 A*02:08 A*02:09 A*02:10 A*02:11 A*02:12 A*02:13 A*02:133 A*02:14 A*02:141 A*02:146 A*02:15N A*02:16 A*02:17 A*02:18 A*02:19 A*02:20 A*02:21 A*02:22 A*02:226N A*02:24 A*02:25 A*02:26 A*02:27 A*02:28 A*02:29 A*02:30 A*02:33 A*02:34 A*02:35 A*02:36 A*02:37 A*02:38 A*02:40 A*02:42 A*02:44 A*02:45 A*02:46 A*02:48 A*02:49 A*02:51 A*02:53N A*02:54 A*02:55 A*02:57 A*02:58 A*02:60 A*02:64 A*02:67 A*02:74 A*02:85 A*02:90 A*02:93 A*03:01 A*03:02 A*03:05 A*03:07 A*03:08 A*03:10 A*03:12 A*03:22 A*03:25 A*03:65 A*03:69N A*03:97 A*11:01 A*11:02 A*11:03 A*11:04 A*11:05 A*11:06 A*11:08 A*11:10 A*11:12 A*11:13 A*11:18 A*11:19 A*11:20 A*11:29 A*11:40 A*23:01 A*23:02 A*23:03 A*23:04 A*23:05 A*23:09 A*24:02 A*24:03 A*24:04 A*24:05 A*24:06 A*24:07 A*24:08 A*24:09N A*24:10 A*24:13 A*24:14 A*24:15 A*24:17 A*24:18 A*24:20 A*24:21 A*24:22 A*24:23 A*24:24 A*24:25 A*24:26 A*24:27 A*24:28 A*24:29 A*24:31 A*24:35 A*24:46 A*24:51 A*24:56 A*24:63 A*24:93 A*25:01 A*25:02 A*25:04 A*26:01 A*26:02 A*26:03 A*26:04 A*26:05 A*26:06 A*26:07 A*26:08 A*26:09 A*26:10 A*26:11N A*26:12 A*26:14 A*26:15 A*26:16 A*26:17 A*26:18 A*26:20 A*26:49 A*29:01 A*29:02 A*29:03 A*29:04 A*29:10 A*29:12 A*30:01 A*30:02 A*30:03 A*30:04 A*30:06 A*30:08 A*30:09 A*30:10 A*30:11 A*30:12 A*30:16 A*31:01 A*31:02 A*31:03 A*31:04 A*31:05 A*31:06 A*31:08 A*31:09 A*31:12 A*32:01 A*32:02 A*32:03 A*32:04 A*32:05 A*32:06 A*32:08 A*32:13 A*32:20 A*32:22 A*33:01 A*33:03 A*33:04 A*33:05 A*33:10 A*33:26 A*34:01 A*34:02 A*34:03 A*34:05 A*36:01 A*36:03 A*43:01 A*66:01 A*66:02 A*66:03 A*68:01 A*68:02 A*68:03 A*68:04 A*68:05 A*68:06 A*68:07 A*68:08 A*68:12 A*68:13 A*68:15 A*68:16 A*68:17 A*68:18N A*68:23 A*68:24 A*68:38 A*69:01 A*74:01 A*74:02 A*74:03 A*74:04 A*74:06 A*74:09 A*74:11 A*80:01 A*80:02 B*07:02 B*07:03 B*07:04 B*07:05 B*07:06 B*07:07 B*07:08 B*07:09 B*07:10 B*07:12 B*07:13 B*07:14 B*07:15 B*07:17 B*07:20 B*07:22 B*07:26 B*07:33 B*07:36 B*07:47 B*07:53 B*07:85 B*08:01 B*08:02 B*08:03 B*08:04 B*08:05 B*08:09 B*08:12 B*08:18 B*08:23 B*13:01 B*13:02 B*13:03 B*13:04 B*13:07N B*13:09 B*13:11 B*13:13 B*14:01 B*14:02 B*14:03 B*14:04 B*14:05 B*14:06 B*15:01 B*15:02 B*15:03 B*15:04 B*15:05 B*15:06 B*15:07 B*15:08 B*15:09 B*15:10 B*15:108 B*15:11 B*15:12 B*15:123 B*15:125 B*15:13 B*15:135 B*15:15 B*15:153 B*15:16 B*15:17 B*15:18 B*15:20 B*15:21 B*15:23 B*15:24 B*15:25 B*15:27 B*15:28 B*15:29 B*15:30 B*15:31 B*15:32 B*15:33 B*15:34 B*15:35 B*15:36 B*15:37 B*15:38 B*15:39 B*15:40 B*15:42 B*15:45 B*15:46 B*15:47 B*15:48 B*15:50 B*15:52 B*15:53 B*15:54 B*15:55 B*15:56 B*15:58 B*15:61 B*15:63 B*15:67 B*15:68 B*15:70 B*15:71 B*15:73 B*15:82 B*15:86 B*18:01 B*18:02 B*18:03 B*18:04 B*18:05 B*18:06 B*18:07 B*18:08 B*18:09 B*18:11 B*18:13 B*18:14 B*18:18 B*18:19 B*18:20 B*18:28 B*18:33 B*27:01 B*27:02 B*27:03 B*27:04 B*27:05 B*27:06 B*27:07 B*27:08 B*27:09 B*27:10 B*27:11 B*27:12 B*27:13 B*27:14 B*27:19 B*27:20 B*27:21 B*27:30 B*27:39 B*35:01 B*35:02 B*35:03 B*35:04 B*35:05 B*35:06 B*35:08 B*35:09 B*35:10 B*35:11 B*35:12 B*35:13 B*35:14 B*35:15 B*35:16 B*35:17 B*35:18 B*35:19 B*35:20 B*35:21 B*35:22 B*35:23 B*35:24 B*35:25 B*35:27 B*35:28 B*35:29 B*35:30 B*35:31 B*35:32 B*35:33 B*35:34 B*35:36 B*35:43 B*35:46 B*35:51 B*35:77 B*35:89 B*37:01 B*37:02 B*37:04 B*37:05 B*38:01 B*38:02 B*38:04 B*38:05 B*38:06 B*38:15 B*39:01 B*39:02 B*39:03 B*39:04 B*39:05 B*39:06 B*39:07 B*39:08 B*39:09 B*39:10 B*39:11 B*39:12 B*39:13 B*39:14 B*39:15 B*39:23 B*39:24 B*39:31 B*39:34 B*40:01 B*40:02 B*40:03 B*40:04 B*40:05 B*40:06 B*40:07 B*40:08 B*40:09 B*40:10 B*40:11 B*40:12 B*40:14 B*40:15 B*40:16 B*40:18 B*40:19 B*40:20 B*40:21 B*40:23 B*40:27 B*40:31 B*40:35 B*40:36 B*40:37 B*40:38 B*40:39 B*40:40 B*40:42 B*40:44 B*40:49 B*40:50 B*40:52 B*40:64 B*40:80 B*41:01 B*41:02 B*41:03 B*42:01 B*42:02 B*44:02 B*44:03 B*44:04 B*44:05 B*44:06 B*44:07 B*44:08 B*44:09 B*44:10 B*44:12 B*44:13 B*44:15 B*44:18 B*44:20 B*44:21 B*44:22 B*44:26 B*44:27 B*44:29 B*44:31 B*44:59 B*45:01 B*45:02 B*45:04 B*45:06 B*46:01 B*46:02 B*46:13 B*47:01 B*47:02 B*47:03 B*48:01 B*48:02 B*48:03 B*48:04 B*48:05 B*48:06 B*48:07 B*48:08 B*49:01 B*49:02 B*49:03 B*50:01 B*50:02 B*50:04 B*50:05 B*51:01 B*51:02 B*51:03 B*51:04 B*51:05 B*51:06 B*51:07 B*51:08 B*51:09 B*51:10 B*51:12 B*51:13 B*51:14 B*51:15 B*51:18 B*51:21 B*51:22 B*51:27N B*51:29 B*51:31 B*51:32 B*51:33 B*51:34 B*51:36 B*51:37 B*51:63 B*51:65 B*52:01 B*52:02 B*52:06 B*53:01 B*53:02 B*53:03 B*53:04 B*53:05 B*53:07 B*53:08 B*54:01 B*54:02 B*55:01 B*55:02 B*55:03 B*55:04 B*55:07 B*55:08 B*55:10 B*55:12 B*55:16 B*55:46 B*56:01 B*56:02 B*56:03 B*56:04 B*56:05 B*56:06 B*56:07 B*56:09 B*56:11 B*57:01 B*57:02 B*57:03 B*57:04 B*57:05 B*57:06 B*57:10 B*58:01 B*58:02 B*58:06 B*59:01 B*67:01 B*67:02 B*73:01 B*78:01 B*78:02 B*78:03 B*78:05 B*81:01 B*81:02 B*82:01 B*82:02 B*83:01 C*01:02 C*01:03 C*01:04 C*01:05 C*01:06 C*01:08 C*01:14 C*01:17 C*01:30 C*01:32 C*02:02 C*02:03 C*02:04 C*02:06 C*02:08 C*02:09 C*02:10 C*02:19 C*02:20 C*02:27 C*03:02 C*03:03 C*03:04 C*03:05 C*03:06 C*03:07 C*03:08 C*03:09 C*03:10 C*03:13 C*03:14 C*03:15 C*03:16 C*03:17 C*03:19 C*03:21 C*03:32 C*03:42 C*03:43 C*03:56 C*03:67 C*03:81 C*04:01 C*04:03 C*04:04 C*04:05 C*04:06 C*04:07 C*04:10 C*04:11 C*04:14 C*04:15 C*04:24 C*04:29 C*04:33 C*04:37 C*05:01 C*05:03 C*05:04 C*05:07N C*05:09 C*06:02 C*06:03 C*06:04 C*06:06 C*06:08 C*06:09 C*06:17 C*06:24 C*06:53 C*07:01 C*07:02 C*07:03 C*07:04 C*07:05 C*07:06 C*07:07 C*07:08 C*07:09 C*07:10 C*07:109 C*07:123 C*07:13 C*07:14 C*07:17 C*07:18 C*07:19 C*07:21 C*07:22 C*07:27 C*07:29 C*07:32N C*07:37 C*07:43 C*07:46 C*07:49 C*07:56 C*07:66 C*07:67 C*07:68 C*07:80 C*07:95 C*08:01 C*08:02 C*08:03 C*08:04 C*08:05 C*08:06 C*08:13 C*08:15 C*08:20 C*08:21 C*08:27 C*12:02 C*12:03 C*12:04 C*12:05 C*12:07 C*12:12 C*12:15 C*12:16 C*14:02 C*14:03 C*14:04 C*15:02 C*15:03 C*15:04 C*15:05 C*15:06 C*15:07 C*15:08 C*15:09 C*15:11 C*15:12 C*15:13 C*15:17 C*16:01 C*16:02 C*16:04 C*16:08 C*16:09 C*17:01 C*17:02 C*17:03 C*17:04 C*18:01 C*18:02 A*30:07 B*15:64 B*18:12";

struct TableRow {
    std::string id;
    std::string type_str;
    std::string four_digit;
    std::string locus;
    uint8_t flags;
};

struct FeatRow {
    std::string feature;
    int number;
    uint16_t length;
};

static uint32_t next_pow2(uint32_t v) {
    uint32_t p = 1;
    while (p < v) p <<= 1;
    return p;
}

bool RefIndex::build_from_files(const std::string& fasta_path,
                                const std::string& table_tsv_path,
                                const std::string& features_tsv_path,
                                bool rna_mode) {
    is_rna = rna_mode;

    // 1. Load freq_alleles set
    std::unordered_set<std::string> freq_set;
    {
        std::istringstream iss(FREQ_ALLELES_STR);
        std::string tok;
        while (iss >> tok) freq_set.insert(tok);
    }

    // 2. Load alleles_table.tsv
    std::unordered_map<std::string, TableRow> table_map;
    {
        std::ifstream fin(table_tsv_path);
        if (!fin) {
            std::cerr << "Error: cannot open " << table_tsv_path << "\n";
            return false;
        }
        std::string line;
        std::getline(fin, line); // header
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            std::istringstream ss(line);
            TableRow r;
            std::string flags_s;
            std::getline(ss, r.id, '\t');
            std::getline(ss, r.type_str, '\t');
            std::getline(ss, r.four_digit, '\t');
            std::getline(ss, r.locus, '\t');
            std::getline(ss, flags_s, '\t');
            r.flags = static_cast<uint8_t>(std::stoi(flags_s));
            table_map[r.id] = std::move(r);
        }
    }

    // 3. Load alleles_features.tsv
    // key: allele_id -> map of (feature_type, number) -> length
    std::unordered_map<std::string, std::vector<FeatRow>> feat_map;
    {
        std::ifstream fin(features_tsv_path);
        if (!fin) {
            std::cerr << "Error: cannot open " << features_tsv_path << "\n";
            return false;
        }
        std::string line;
        std::getline(fin, line); // header
        while (std::getline(fin, line)) {
            if (line.empty()) continue;
            std::istringstream ss(line);
            std::string aid, ftype, fnum, fstart, fend, flen;
            std::getline(ss, aid, '\t');
            std::getline(ss, ftype, '\t');
            std::getline(ss, fnum, '\t');
            std::getline(ss, fstart, '\t');
            std::getline(ss, fend, '\t');
            std::getline(ss, flen, '\t');
            feat_map[aid].push_back({ftype, std::stoi(fnum), static_cast<uint16_t>(std::stoi(flen))});
        }
    }

    // features_used in sorted feature_order:
    // DNA: ('intron',1), ('exon',2), ('intron',2), ('exon',3), ('intron',3)
    // RNA: ('exon',2), ('exon',3)
    std::vector<std::pair<std::string, int>> features_used;
    if (is_rna) {
        features_used = {{"exon", 2}, {"exon", 3}};
    } else {
        features_used = {{"intron", 1}, {"exon", 2}, {"intron", 2}, {"exon", 3}, {"intron", 3}};
    }

    // 4. Parse FASTA
    alleles.clear();
    allele_seqs.clear();
    exon_spans.clear();
    {
        std::ifstream fin(fasta_path);
        if (!fin) {
            std::cerr << "Error: cannot open " << fasta_path << "\n";
            return false;
        }
        std::string line, cur_id, cur_seq;
        auto flush_record = [&]() {
            if (cur_id.empty()) return;
            AlleleMeta m{};
            m.id = cur_id;
            size_t us = cur_id.find('_');
            std::string base_id = (us == std::string::npos) ? cur_id : cur_id.substr(0, us);
            std::string comp_id = (us == std::string::npos) ? cur_id : cur_id.substr(us + 1);
            m.is_reconstructed = (us != std::string::npos) ? 1 : 0;

            auto it_base = table_map.find(base_id);
            if (it_base == table_map.end()) {
                std::cerr << "Error: allele not in table: " << base_id << "\n";
                return;
            }
            const TableRow& tr = it_base->second;
            m.type_str = tr.type_str;
            m.four_digit = tr.four_digit;
            m.locus = tr.locus.empty() ? '?' : tr.locus[0];
            m.flags = tr.flags;
            bool in_hgj = (tr.locus == "H" || tr.locus == "G" || tr.locus == "J");
            m.is_frequent = ((freq_set.count(tr.four_digit) && tr.flags == 0) || in_hgj) ? 1 : 0;

            if (m.is_reconstructed) {
                auto it_comp = table_map.find(comp_id);
                std::string comp_type = (it_comp != table_map.end()) ? it_comp->second.type_str : comp_id;
                m.plot_title = tr.type_str + " (introns from " + comp_type + ")";
            } else {
                m.plot_title = tr.type_str;
            }

            // Compute feature_len and exon_spans exactly as hlatyper.py get_features() + plot_coverage()
            auto find_feat_len = [&](const std::string& aid, const std::string& ft, int num) -> int {
                auto fit = feat_map.find(aid);
                if (fit == feat_map.end()) return -1;
                for (const auto& r : fit->second) {
                    if (r.feature == ft && r.number == num) return r.length;
                }
                return -1;
            };

            m.exon_offset = static_cast<uint32_t>(exon_spans.size());
            uint16_t i_start = 1; // 1-based padded start matching plot_coverage
            uint16_t total_flen = 0;
            for (const auto& fu : features_used) {
                int fl = find_feat_len(base_id, fu.first, fu.second);
                if (fl < 0 && m.is_reconstructed) {
                    fl = find_feat_len(comp_id, fu.first, fu.second);
                }
                if (fl >= 0) {
                    if (fu.first == "exon") {
                        exon_spans.push_back({i_start, static_cast<uint16_t>(fl)});
                    }
                    i_start = static_cast<uint16_t>(i_start + fl);
                    total_flen = static_cast<uint16_t>(total_flen + fl);
                }
            }
            m.exon_count = static_cast<uint16_t>(exon_spans.size() - m.exon_offset);
            m.feature_len = total_flen;

            for (char& c : cur_seq) {
                if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
            }
            m.seq_offset = static_cast<uint32_t>(allele_seqs.size());
            m.seq_len = static_cast<uint16_t>(cur_seq.size());
            allele_seqs.append(cur_seq);
            alleles.push_back(std::move(m));
        };

        while (std::getline(fin, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                flush_record();
                size_t sp = line.find_first_of(" \t", 1);
                cur_id = (sp == std::string::npos) ? line.substr(1) : line.substr(1, sp - 1);
                cur_seq.clear();
            } else {
                cur_seq.append(line);
            }
        }
        flush_record();
    }

    // 5. Build Stage 1 (14-mer bitset, both strands) & Stage 2 (16-mer strand hash, both strands)
    kmer14_bitset.assign(KMER14_WORDS, 0ULL);
    std::unordered_map<uint32_t, uint8_t> k16_strands;
    k16_strands.reserve(131072);

    for (const auto& m : alleles) {
        const char* s = allele_seqs.data() + m.seq_offset;
        uint32_t len = m.seq_len;
        uint32_t k14 = 0, k16 = 0;
        int valid = 0;
        for (uint32_t i = 0; i < len; ++i) {
            uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(s[i])];
            if (b > 3) { valid = 0; k14 = 0; k16 = 0; continue; }
            k14 = ((k14 << 2) | b) & ((1u << 28) - 1u);
            k16 = (k16 << 2) | b;
            ++valid;
            if (valid >= 14) {
                kmer14_bitset[k14 >> 6] |= (1ULL << (k14 & 63));
                uint32_t rc14 = revcomp_kmer(k14, 14);
                kmer14_bitset[rc14 >> 6] |= (1ULL << (rc14 & 63));
            }
            if (valid >= 16) {
                k16_strands[k16] |= 1u;
                uint32_t rc16 = revcomp_kmer(k16, 16);
                k16_strands[rc16] |= 2u;
            }
        }
    }

    kmer14_list.clear();
    kmer14_list.reserve(131072);
    bloom14.assign(BLOOM14_WORDS, 0ULL);
    for (uint32_t w = 0; w < KMER14_WORDS; ++w) {
        uint64_t bits = kmer14_bitset[w];
        while (bits) {
            int b = __builtin_ctzll(bits);
            uint32_t k14 = (w << 6) | static_cast<uint32_t>(b);
            kmer14_list.push_back(k14);
            uint32_t bh = (k14 * 0x9E3779B1u) >> 10;
            bloom14[bh >> 6] |= (1ULL << (bh & 63));
            bits &= (bits - 1);
        }
    }

    uint32_t fsize = next_pow2(static_cast<uint32_t>(k16_strands.size() * 2 + 16));
    if (fsize < 1024) fsize = 1024;
    kmer16_filter_mask = fsize - 1;
    kmer16_filter_table.assign(fsize, 0ULL);
    for (const auto& kv : k16_strands) {
        uint32_t k16 = kv.first;
        uint64_t val = (static_cast<uint64_t>(k16) << 2) | static_cast<uint64_t>(kv.second);
        uint32_t h = (k16 * 0x9E3779B1u) & kmer16_filter_mask;
        while (kmer16_filter_table[h] != 0) h = (h + 1) & kmer16_filter_mask;
        kmer16_filter_table[h] = val;
    }

    // 6. Build Unique Tiles (W=384, S=128)
    tiles.clear();
    tile_seqs.clear();
    tile_occs.clear();
    std::unordered_map<std::string, uint32_t> tile_map;
    tile_map.reserve(32768);
    std::vector<std::vector<TileOcc>> occ_lists;

    for (uint32_t ai = 0; ai < alleles.size(); ++ai) {
        const auto& m = alleles[ai];
        const char* s = allele_seqs.data() + m.seq_offset;
        uint32_t len = m.seq_len;
        uint32_t pos = 0;
        while (pos < len) {
            uint32_t tlen = std::min<uint32_t>(TILE_W, len - pos);
            uint8_t is_last = (pos + TILE_W >= len) ? 1 : 0;
            std::string sub(s + pos, tlen);
            auto it = tile_map.find(sub);
            uint32_t tid;
            if (it == tile_map.end()) {
                tid = static_cast<uint32_t>(tiles.size());
                tile_map.emplace(sub, tid);
                TileInfo ti{};
                ti.seq_offset = static_cast<uint32_t>(tile_seqs.size());
                ti.len = static_cast<uint16_t>(tlen);
                tile_seqs.append(sub);
                tiles.push_back(ti);
                occ_lists.emplace_back();
            } else {
                tid = it->second;
            }
            occ_lists[tid].push_back({static_cast<uint16_t>(ai), static_cast<uint16_t>(pos), is_last, 0});
            if (is_last) break;
            pos += TILE_S;
        }
    }

    for (size_t tid = 0; tid < tiles.size(); ++tid) {
        tiles[tid].occ_offset = static_cast<uint32_t>(tile_occs.size());
        tiles[tid].occ_count = static_cast<uint32_t>(occ_lists[tid].size());
        tile_occs.insert(tile_occs.end(), occ_lists[tid].begin(), occ_lists[tid].end());
    }

    // 7. Build 16-mer inverted index on Unique Tiles (forward strand)
    // Posting format: (tile_id << 10) | local_offset  (tile_id < 65536, local_offset < 384 < 1024)
    {
        std::unordered_map<uint32_t, std::vector<uint32_t>> map16;
        map16.reserve(65536);
        for (uint32_t tid = 0; tid < tiles.size(); ++tid) {
            const char* s = tile_seqs.data() + tiles[tid].seq_offset;
            uint32_t len = tiles[tid].len;
            uint32_t k16 = 0;
            int valid = 0;
            for (uint32_t i = 0; i < len; ++i) {
                uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(s[i])];
                if (b > 3) { valid = 0; k16 = 0; continue; }
                k16 = (k16 << 2) | b;
                ++valid;
                if (valid >= 16) {
                    map16[k16].push_back((tid << 10) | (i - 15u));
                }
            }
        }

        // Pack inv16
        uint32_t s16 = next_pow2(static_cast<uint32_t>(map16.size() * 2 + 16));
        inv16_mask = s16 - 1;
        inv16_table.assign(s16, {0u, 0u, 0u});
        inv16_postings.clear();
        inv16_postings.reserve(tile_seqs.size());
        for (const auto& kv : map16) {
            uint32_t k16 = kv.first;
            uint32_t off = static_cast<uint32_t>(inv16_postings.size());
            uint32_t cnt = static_cast<uint32_t>(kv.second.size());
            inv16_postings.insert(inv16_postings.end(), kv.second.begin(), kv.second.end());
            uint32_t h = (k16 * 0x9E3779B1u) & inv16_mask;
            while (inv16_table[h].post_count != 0) h = (h + 1) & inv16_mask;
            inv16_table[h] = {k16, off, cnt};
        }
    }

    return true;
}

void RefIndex::ensure_inv14_built() const {
    if (!inv14_table.empty()) return;
    std::unordered_map<uint32_t, std::vector<uint32_t>> map14;
    map14.reserve(65536);
    for (uint32_t tid = 0; tid < tiles.size(); ++tid) {
        const char* s = tile_seqs.data() + tiles[tid].seq_offset;
        uint32_t len = tiles[tid].len;
        uint32_t k14 = 0;
        int valid = 0;
        for (uint32_t i = 0; i < len; ++i) {
            uint8_t b = BASE_TO_2BIT[static_cast<uint8_t>(s[i])];
            if (b > 3) { valid = 0; k14 = 0; continue; }
            k14 = ((k14 << 2) | b) & ((1u << 28) - 1u);
            ++valid;
            if (valid >= 14) {
                map14[k14].push_back((tid << 10) | (i - 13u));
            }
        }
    }
    uint32_t s14 = next_pow2(static_cast<uint32_t>(map14.size() * 2 + 16));
    inv14_mask = s14 - 1;
    inv14_table.assign(s14, {0u, 0u, 0u});
    inv14_postings.clear();
    inv14_postings.reserve(tile_seqs.size());
    for (const auto& kv : map14) {
        uint32_t k14 = kv.first;
        uint32_t off = static_cast<uint32_t>(inv14_postings.size());
        uint32_t cnt = static_cast<uint32_t>(kv.second.size());
        inv14_postings.insert(inv14_postings.end(), kv.second.begin(), kv.second.end());
        uint32_t h = (k14 * 0x9E3779B1u) & inv14_mask;
        while (inv14_table[h].post_count != 0) h = (h + 1) & inv14_mask;
        inv14_table[h] = {k14, off, cnt};
    }
}

template <typename T>
static void write_pod(FILE* f, const T& v) {
    fwrite(&v, sizeof(T), 1, f);
}

template <typename T>
static bool read_pod(FILE* f, T& v) {
    return fread(&v, sizeof(T), 1, f) == 1;
}

static void write_str(FILE* f, const std::string& s) {
    uint32_t len = static_cast<uint32_t>(s.size());
    write_pod(f, len);
    if (len) fwrite(s.data(), 1, len, f);
}

static bool read_str(FILE* f, std::string& s) {
    uint32_t len = 0;
    if (!read_pod(f, len)) return false;
    s.resize(len);
    return len == 0 || fread(&s[0], 1, len, f) == len;
}

template <typename T>
static void write_vec(FILE* f, const std::vector<T>& v) {
    uint64_t n = v.size();
    write_pod(f, n);
    if (n) fwrite(v.data(), sizeof(T), n, f);
}

template <typename T>
static bool read_vec(FILE* f, std::vector<T>& v) {
    uint64_t n = 0;
    if (!read_pod(f, n)) return false;
    v.resize(static_cast<size_t>(n));
    return n == 0 || fread(v.data(), sizeof(T), static_cast<size_t>(n), f) == n;
}

bool RefIndex::save_binary(const std::string& bin_path) const {
    FILE* f = fopen(bin_path.c_str(), "wb");
    if (!f) return false;
    write_pod(f, INDEX_MAGIC);
    write_pod(f, INDEX_VERSION);
    uint8_t rna_b = is_rna ? 1 : 0;
    write_pod(f, rna_b);

    uint32_t na = static_cast<uint32_t>(alleles.size());
    write_pod(f, na);
    for (const auto& m : alleles) {
        write_str(f, m.id);
        write_str(f, m.type_str);
        write_str(f, m.four_digit);
        write_str(f, m.plot_title);
        write_pod(f, m.locus);
        write_pod(f, m.flags);
        write_pod(f, m.is_frequent);
        write_pod(f, m.is_reconstructed);
        write_pod(f, m.seq_len);
        write_pod(f, m.feature_len);
        write_pod(f, m.seq_offset);
        write_pod(f, m.exon_offset);
        write_pod(f, m.exon_count);
    }

    write_str(f, allele_seqs);
    write_vec(f, exon_spans);
    write_vec(f, kmer14_list);
    write_pod(f, kmer16_filter_mask);
    write_vec(f, kmer16_filter_table);
    write_vec(f, tiles);
    write_str(f, tile_seqs);
    write_vec(f, tile_occs);
    write_pod(f, inv16_mask);
    write_vec(f, inv16_table);
    write_vec(f, inv16_postings);

    fclose(f);
    return true;
}

bool RefIndex::load_binary(const std::string& bin_path) {
    FILE* f = fopen(bin_path.c_str(), "rb");
    if (!f) return false;
    uint32_t magic = 0, ver = 0;
    uint8_t rna_b = 0;
    if (!read_pod(f, magic) || magic != INDEX_MAGIC ||
        !read_pod(f, ver) || ver != INDEX_VERSION ||
        !read_pod(f, rna_b)) {
        fclose(f);
        return false;
    }
    is_rna = (rna_b != 0);

    uint32_t na = 0;
    if (!read_pod(f, na)) { fclose(f); return false; }
    alleles.resize(na);
    for (uint32_t i = 0; i < na; ++i) {
        auto& m = alleles[i];
        if (!read_str(f, m.id) || !read_str(f, m.type_str) ||
            !read_str(f, m.four_digit) || !read_str(f, m.plot_title) ||
            !read_pod(f, m.locus) || !read_pod(f, m.flags) ||
            !read_pod(f, m.is_frequent) || !read_pod(f, m.is_reconstructed) ||
            !read_pod(f, m.seq_len) || !read_pod(f, m.feature_len) ||
            !read_pod(f, m.seq_offset) || !read_pod(f, m.exon_offset) ||
            !read_pod(f, m.exon_count)) {
            fclose(f);
            return false;
        }
    }

    bool ok = read_str(f, allele_seqs) &&
              read_vec(f, exon_spans) &&
              read_vec(f, kmer14_list) &&
              read_pod(f, kmer16_filter_mask) &&
              read_vec(f, kmer16_filter_table) &&
              read_vec(f, tiles) &&
              read_str(f, tile_seqs) &&
              read_vec(f, tile_occs) &&
              read_pod(f, inv16_mask) &&
              read_vec(f, inv16_table) &&
              read_vec(f, inv16_postings);
    fclose(f);
    if (!ok) return false;
    kmer14_bitset.assign(KMER14_WORDS, 0ULL);
    bloom14.assign(BLOOM14_WORDS, 0ULL);
    for (uint32_t k14 : kmer14_list) {
        kmer14_bitset[k14 >> 6] |= (1ULL << (k14 & 63));
        uint32_t bh = (k14 * 0x9E3779B1u) >> 10;
        bloom14[bh >> 6] |= (1ULL << (bh & 63));
    }
    inv14_table.clear();
    inv14_postings.clear();
    inv14_mask = 0;
    return true;
}

} // namespace fast_optitype
