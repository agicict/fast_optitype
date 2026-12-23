#include "sam_bam.hpp"
#include <algorithm>
#include <cctype>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <zlib.h>

namespace fast_optitype {

static bool ends_with_ci(const std::string& s, const std::string& suf) {
    if (s.size() < suf.size()) return false;
    for (size_t i = 0; i < suf.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(s[s.size() - suf.size() + i])) !=
            std::tolower(static_cast<unsigned char>(suf[i]))) return false;
    }
    return true;
}

static std::string strip_hla_prefix(const std::string& s) {
    if (s.rfind("HLA:", 0) == 0) return s.substr(4);
    return s;
}

// Parse SAM text file
static bool load_sam_text(const std::string& path, const RefIndex& idx, AlignResult& out) {
    std::ifstream fin(path);
    if (!fin) return false;

    std::unordered_map<std::string, uint16_t> name_to_aid;
    name_to_aid.reserve(idx.alleles.size() * 2);
    for (uint16_t i = 0; i < static_cast<uint16_t>(idx.alleles.size()); ++i) {
        name_to_aid[idx.alleles[i].id] = i;
    }

    bool is_yara_xa = false;
    struct ReadAcc {
        uint16_t read_len;
        uint16_t nm;
        std::unordered_map<uint16_t, uint16_t> allele_pos;
    };
    std::vector<std::string> read_order;
    std::unordered_map<std::string, ReadAcc> read_map;

    std::string line;
    while (std::getline(fin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '@') {
            if (line.rfind("@PG", 0) == 0) {
                if ((line.find("ID:Yara") != std::string::npos || line.find("ID:yara") != std::string::npos) &&
                    line.find(" -os ") == std::string::npos) {
                    is_yara_xa = true;
                }
            }
            continue;
        }
        // Split tab fields
        std::vector<std::string> fields;
        size_t pos = 0;
        while (true) {
            size_t tab = line.find('\t', pos);
            if (tab == std::string::npos) {
                fields.push_back(line.substr(pos));
                break;
            }
            fields.push_back(line.substr(pos, tab - pos));
            pos = tab + 1;
        }
        if (fields.size() < 11) continue;
        int flag = std::stoi(fields[1]);
        if (flag & 4) continue; // unmapped

        const std::string& qname = fields[0];
        std::string rname = strip_hla_prefix(fields[2]);
        auto ait = name_to_aid.find(rname);
        if (ait == name_to_aid.end()) continue;
        uint16_t aid = ait->second;
        uint16_t pos1 = static_cast<uint16_t>(std::stoi(fields[3]));
        const std::string& seq = fields[9];

        int nm = 0;
        std::string xa_val;
        for (size_t fi = 11; fi < fields.size(); ++fi) {
            if (fields[fi].rfind("NM:i:", 0) == 0) {
                nm = std::stoi(fields[fi].substr(5));
            } else if (is_yara_xa && fields[fi].rfind("XA:Z:", 0) == 0) {
                xa_val = fields[fi].substr(5);
            }
        }

        auto rit = read_map.find(qname);
        if (rit == read_map.end()) {
            read_order.push_back(qname);
            ReadAcc acc{};
            acc.read_len = static_cast<uint16_t>(seq == "*" ? 0 : seq.size());
            acc.nm = static_cast<uint16_t>(nm);
            rit = read_map.emplace(qname, std::move(acc)).first;
            if (is_yara_xa && !xa_val.empty()) {
                size_t p = 0;
                while (p < xa_val.size()) {
                    size_t sc = xa_val.find(';', p);
                    if (sc == std::string::npos) break;
                    std::string sub = xa_val.substr(p, sc - p);
                    p = sc + 1;
                    size_t c1 = sub.find(',');
                    size_t c2 = (c1 == std::string::npos) ? std::string::npos : sub.find(',', c1 + 1);
                    if (c1 != std::string::npos && c2 != std::string::npos) {
                        std::string xa_al = strip_hla_prefix(sub.substr(0, c1));
                        auto xit = name_to_aid.find(xa_al);
                        if (xit != name_to_aid.end()) {
                            rit->second.allele_pos[xit->second] =
                                static_cast<uint16_t>(std::stoi(sub.substr(c1 + 1, c2 - c1 - 1)));
                        }
                    }
                }
            }
        }
        rit->second.allele_pos[aid] = pos1;
    }

    out.clear();
    out.reads.reserve(read_order.size());
    for (const auto& qn : read_order) {
        const auto& acc = read_map[qn];
        MappedRead mr;
        mr.qname = qn;
        mr.read_len = acc.read_len;
        mr.mismatches = acc.nm;
        mr.hit_offset = static_cast<uint32_t>(out.hits.size());
        mr.hit_count = static_cast<uint32_t>(acc.allele_pos.size());
        for (const auto& kv : acc.allele_pos) {
            out.hits.push_back({kv.first, kv.second});
        }
        out.reads.push_back(std::move(mr));
    }
    return true;
}

// Parse binary BAM (BGZF) directly via gzFile
static bool load_bam_binary(const std::string& path, const RefIndex& idx, AlignResult& out) {
    gzFile gf = gzopen(path.c_str(), "rb");
    if (!gf) return false;
    gzbuffer(gf, 1 << 20);

    auto read_exact = [&](void* dst, size_t n) -> bool {
        uint8_t* p = static_cast<uint8_t*>(dst);
        while (n > 0) {
            int got = gzread(gf, p, static_cast<unsigned>(std::min<size_t>(n, 1u << 28)));
            if (got <= 0) return false;
            p += got;
            n -= static_cast<size_t>(got);
        }
        return true;
    };

    char magic[4];
    if (!read_exact(magic, 4) || memcmp(magic, "BAM\1", 4) != 0) {
        gzclose(gf);
        return false;
    }

    uint32_t l_text = 0;
    if (!read_exact(&l_text, 4)) { gzclose(gf); return false; }
    std::string header_text(l_text, '\0');
    if (l_text > 0 && !read_exact(&header_text[0], l_text)) { gzclose(gf); return false; }

    bool is_yara_xa = false;
    {
        std::istringstream hs(header_text);
        std::string hline;
        while (std::getline(hs, hline)) {
            if (hline.rfind("@PG", 0) == 0) {
                if ((hline.find("ID:Yara") != std::string::npos || hline.find("ID:yara") != std::string::npos) &&
                    hline.find(" -os ") == std::string::npos) {
                    is_yara_xa = true;
                }
                break;
            }
        }
    }

    std::unordered_map<std::string, uint16_t> name_to_aid;
    name_to_aid.reserve(idx.alleles.size() * 2);
    for (uint16_t i = 0; i < static_cast<uint16_t>(idx.alleles.size()); ++i) {
        name_to_aid[idx.alleles[i].id] = i;
    }

    uint32_t n_ref = 0;
    if (!read_exact(&n_ref, 4)) { gzclose(gf); return false; }
    std::vector<int32_t> bam_ref_to_aid(n_ref, -1);
    for (uint32_t r = 0; r < n_ref; ++r) {
        uint32_t l_name = 0;
        if (!read_exact(&l_name, 4)) { gzclose(gf); return false; }
        std::string rname(l_name, '\0');
        if (!read_exact(&rname[0], l_name)) { gzclose(gf); return false; }
        while (!rname.empty() && rname.back() == '\0') rname.pop_back();
        uint32_t l_ref = 0;
        if (!read_exact(&l_ref, 4)) { gzclose(gf); return false; }
        auto it = name_to_aid.find(strip_hla_prefix(rname));
        if (it != name_to_aid.end()) bam_ref_to_aid[r] = it->second;
    }

    struct ReadAcc {
        uint16_t read_len;
        uint16_t nm;
        std::unordered_map<uint16_t, uint16_t> allele_pos;
    };
    std::vector<std::string> read_order;
    std::unordered_map<std::string, ReadAcc> read_map;
    std::vector<uint8_t> rec;

    uint32_t block_size = 0;
    while (read_exact(&block_size, 4)) {
        if (block_size < 32) break;
        rec.resize(block_size);
        if (!read_exact(rec.data(), block_size)) break;

        int32_t ref_id = 0, pos0 = 0;
        uint32_t bin_mq_nl = 0, flag_nc = 0, l_seq = 0;
        memcpy(&ref_id, rec.data() + 0, 4);
        memcpy(&pos0, rec.data() + 4, 4);
        memcpy(&bin_mq_nl, rec.data() + 8, 4);
        memcpy(&flag_nc, rec.data() + 12, 4);
        memcpy(&l_seq, rec.data() + 16, 4);

        uint16_t flag = static_cast<uint16_t>(flag_nc >> 16);
        uint16_t n_cigar = static_cast<uint16_t>(flag_nc & 0xFFFFu);
        uint8_t l_read_name = static_cast<uint8_t>(bin_mq_nl & 0xFFu);

        if ((flag & 4) || ref_id < 0 || static_cast<uint32_t>(ref_id) >= n_ref) continue;
        int32_t aid = bam_ref_to_aid[ref_id];
        if (aid < 0) continue;

        size_t off = 32;
        if (off + l_read_name > block_size) continue;
        std::string qname(reinterpret_cast<const char*>(rec.data() + off), l_read_name);
        while (!qname.empty() && qname.back() == '\0') qname.pop_back();
        off += l_read_name;
        off += static_cast<size_t>(n_cigar) * 4;
        off += (static_cast<size_t>(l_seq) + 1) / 2;
        off += static_cast<size_t>(l_seq);

        // Parse auxiliary tags for NM and optional XA
        int nm = 0;
        std::string xa_val;
        while (off + 3 <= block_size) {
            char t0 = static_cast<char>(rec[off]);
            char t1 = static_cast<char>(rec[off + 1]);
            char vtype = static_cast<char>(rec[off + 2]);
            off += 3;
            bool is_nm = (t0 == 'N' && t1 == 'M');
            bool is_xa = (is_yara_xa && t0 == 'X' && t1 == 'A');
            if (vtype == 'A' || vtype == 'c' || vtype == 'C') {
                if (off + 1 > block_size) break;
                if (is_nm) nm = (vtype == 'c') ? static_cast<int8_t>(rec[off]) : static_cast<int>(rec[off]);
                off += 1;
            } else if (vtype == 's' || vtype == 'S') {
                if (off + 2 > block_size) break;
                if (is_nm) {
                    if (vtype == 's') { int16_t v; memcpy(&v, rec.data() + off, 2); nm = v; }
                    else { uint16_t v; memcpy(&v, rec.data() + off, 2); nm = v; }
                }
                off += 2;
            } else if (vtype == 'i' || vtype == 'I' || vtype == 'f') {
                if (off + 4 > block_size) break;
                if (is_nm) {
                    if (vtype == 'i') { int32_t v; memcpy(&v, rec.data() + off, 4); nm = v; }
                    else if (vtype == 'I') { uint32_t v; memcpy(&v, rec.data() + off, 4); nm = static_cast<int>(v); }
                }
                off += 4;
            } else if (vtype == 'Z' || vtype == 'H') {
                size_t start = off;
                while (off < block_size && rec[off] != 0) ++off;
                if (is_xa) xa_val.assign(reinterpret_cast<const char*>(rec.data() + start), off - start);
                if (off < block_size) ++off;
            } else if (vtype == 'B') {
                if (off + 5 > block_size) break;
                char etype = static_cast<char>(rec[off]);
                uint32_t cnt = 0;
                memcpy(&cnt, rec.data() + off + 1, 4);
                off += 5;
                size_t esz = (etype == 'c' || etype == 'C') ? 1 : (etype == 's' || etype == 'S') ? 2 : 4;
                off += static_cast<size_t>(cnt) * esz;
            } else {
                break;
            }
        }

        auto rit = read_map.find(qname);
        if (rit == read_map.end()) {
            read_order.push_back(qname);
            ReadAcc acc{};
            acc.read_len = static_cast<uint16_t>(l_seq);
            acc.nm = static_cast<uint16_t>(nm);
            rit = read_map.emplace(qname, std::move(acc)).first;
            if (is_yara_xa && !xa_val.empty()) {
                size_t p = 0;
                while (p < xa_val.size()) {
                    size_t sc = xa_val.find(';', p);
                    if (sc == std::string::npos) break;
                    std::string sub = xa_val.substr(p, sc - p);
                    p = sc + 1;
                    size_t c1 = sub.find(',');
                    size_t c2 = (c1 == std::string::npos) ? std::string::npos : sub.find(',', c1 + 1);
                    if (c1 != std::string::npos && c2 != std::string::npos) {
                        std::string xa_al = strip_hla_prefix(sub.substr(0, c1));
                        auto xit = name_to_aid.find(xa_al);
                        if (xit != name_to_aid.end()) {
                            rit->second.allele_pos[xit->second] =
                                static_cast<uint16_t>(std::stoi(sub.substr(c1 + 1, c2 - c1 - 1)));
                        }
                    }
                }
            }
        }
        rit->second.allele_pos[static_cast<uint16_t>(aid)] = static_cast<uint16_t>(pos0 + 1);
    }

    gzclose(gf);

    out.clear();
    out.reads.reserve(read_order.size());
    for (const auto& qn : read_order) {
        const auto& acc = read_map[qn];
        MappedRead mr;
        mr.qname = qn;
        mr.read_len = acc.read_len;
        mr.mismatches = acc.nm;
        mr.hit_offset = static_cast<uint32_t>(out.hits.size());
        mr.hit_count = static_cast<uint32_t>(acc.allele_pos.size());
        for (const auto& kv : acc.allele_pos) {
            out.hits.push_back({kv.first, kv.second});
        }
        out.reads.push_back(std::move(mr));
    }
    return true;
}

bool load_sam_or_bam(const std::string& path, const RefIndex& idx, AlignResult& out) {
    if (ends_with_ci(path, ".bam")) {
        return load_bam_binary(path, idx, out);
    }
    return load_sam_text(path, idx, out);
}

} // namespace fast_optitype
