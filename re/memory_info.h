#ifndef DRAMA_MEMORY_INFO_H
#define DRAMA_MEMORY_INFO_H

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fstream>
#include <limits.h>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace drama {

enum class MemoryType {
    Unknown = 0,
    DDR,
    DDR2,
    DDR3,
    DDR4,
    DDR5,
    LPDDR,
    LPDDR2,
    LPDDR3,
    LPDDR4,
    LPDDR5,
    HBM,
    HBM2,
    HBM3,
};

inline const char* memory_type_name(MemoryType type) {
    switch (type) {
    case MemoryType::DDR:    return "DDR";
    case MemoryType::DDR2:   return "DDR2";
    case MemoryType::DDR3:   return "DDR3";
    case MemoryType::DDR4:   return "DDR4";
    case MemoryType::DDR5:   return "DDR5";
    case MemoryType::LPDDR:  return "LPDDR";
    case MemoryType::LPDDR2: return "LPDDR2";
    case MemoryType::LPDDR3: return "LPDDR3";
    case MemoryType::LPDDR4: return "LPDDR4";
    case MemoryType::LPDDR5: return "LPDDR5";
    case MemoryType::HBM:    return "HBM";
    case MemoryType::HBM2:   return "HBM2";
    case MemoryType::HBM3:   return "HBM3";
    case MemoryType::Unknown:
    default:                 return "Unknown";
    }
}

inline MemoryType smbios_memory_type(uint8_t code) {
    switch (code) {
    case 0x12: return MemoryType::DDR;
    case 0x13:
    case 0x14: return MemoryType::DDR2;
    case 0x18: return MemoryType::DDR3;
    case 0x1A: return MemoryType::DDR4;
    case 0x1B: return MemoryType::LPDDR;
    case 0x1C: return MemoryType::LPDDR2;
    case 0x1D: return MemoryType::LPDDR3;
    case 0x1E: return MemoryType::LPDDR4;
    case 0x20: return MemoryType::HBM;
    case 0x21: return MemoryType::HBM2;
    case 0x22: return MemoryType::DDR5;
    case 0x23: return MemoryType::LPDDR5;
    case 0x24: return MemoryType::HBM3;
    default:   return MemoryType::Unknown;
    }
}

inline MemoryType spd_memory_type(uint8_t code) {
    switch (code) {
    case 0x07: return MemoryType::DDR;
    case 0x08: return MemoryType::DDR2;
    case 0x0B: return MemoryType::DDR3;
    case 0x0C: return MemoryType::DDR4;
    case 0x0E: return MemoryType::LPDDR2;
    case 0x0F: return MemoryType::LPDDR3;
    case 0x10:
    case 0x11: return MemoryType::LPDDR4;
    case 0x12: return MemoryType::DDR5;
    case 0x13:
    case 0x15: return MemoryType::LPDDR5;
    default:   return MemoryType::Unknown;
    }
}

inline MemoryType parse_memory_type_string(const std::string& raw) {
    std::string s;
    s.reserve(raw.size());
    for (size_t i = 0; i < raw.size(); ++i) {
        s.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(raw[i]))));
    }
    if (s.find("LPDDR5") != std::string::npos) return MemoryType::LPDDR5;
    if (s.find("LPDDR4") != std::string::npos) return MemoryType::LPDDR4;
    if (s.find("LPDDR3") != std::string::npos) return MemoryType::LPDDR3;
    if (s.find("LPDDR2") != std::string::npos) return MemoryType::LPDDR2;
    if (s.find("LPDDR")  != std::string::npos) return MemoryType::LPDDR;
    if (s.find("DDR5")   != std::string::npos) return MemoryType::DDR5;
    if (s.find("DDR4")   != std::string::npos) return MemoryType::DDR4;
    if (s.find("DDR3")   != std::string::npos) return MemoryType::DDR3;
    if (s.find("DDR2")   != std::string::npos) return MemoryType::DDR2;
    if (s.find("HBM3")   != std::string::npos) return MemoryType::HBM3;
    if (s.find("HBM2")   != std::string::npos) return MemoryType::HBM2;
    if (s.find("HBM")    != std::string::npos) return MemoryType::HBM;
    if (s.find("DDR")    != std::string::npos) return MemoryType::DDR;
    return MemoryType::Unknown;
}

struct MemoryDeviceInfo {
    std::string locator;
    std::string bank_locator;
    std::string part_number;
    MemoryType type = MemoryType::Unknown;
    uint64_t size_mib = 0;
    uint16_t data_width = 0;
    uint16_t total_width = 0;
    uint8_t form_factor = 0;
    uint8_t ranks = 0;
    uint8_t logical_ranks_per_pkg = 1;
    uint8_t device_width = 0;               // 4, 8, 16, 32 (0 = unknown)
    uint8_t subchannels = 0;                // independent channels/subchannels per device
    uint8_t banks_per_subchannel_rank = 0;  // banks per subchannel per logical rank
    size_t expected_banks = 0;
    bool bank_count_exact = false;
    std::string note;
};

struct SystemMemoryInfo {
    std::string source;
    MemoryType memory_type = MemoryType::Unknown;
    bool mixed_types = false;
    std::vector<MemoryDeviceInfo> devices;
    size_t total_banks = 0;
    bool exact = false;
    std::vector<std::string> warnings;
};

struct MemoryDetectPaths {
    std::string smbios_dmi_path = "/sys/firmware/dmi/tables/DMI";
    std::vector<std::string> spd_driver_dirs = {
        "/sys/bus/i2c/drivers/spd5118",
        "/sys/bus/i2c/drivers/ee1004",
        "/sys/bus/i2c/drivers/at24",
        "/sys/bus/i2c/drivers/eeprom",
    };
    std::string edac_mc_dir = "/sys/devices/system/edac/mc";
};

namespace detail {

inline uint16_t read_le16(const uint8_t* p) {
    return static_cast<uint16_t>(p[0]) | (static_cast<uint16_t>(p[1]) << 8);
}

inline uint32_t read_le32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

inline uint64_t read_le64(const uint8_t* p) {
    return static_cast<uint64_t>(read_le32(p)) |
           (static_cast<uint64_t>(read_le32(p + 4)) << 32);
}

inline std::string trim_string(const std::string& s) {
    size_t b = 0;
    while (b < s.size() && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    size_t e = s.size();
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

inline bool read_small_text_file(const std::string& path, std::string& out) {
    std::ifstream in(path.c_str());
    if (!in) return false;
    std::ostringstream ss;
    ss << in.rdbuf();
    out = trim_string(ss.str());
    return !out.empty();
}

inline bool read_binary_file(const std::string& path, std::vector<uint8_t>& out,
                             size_t max_bytes, int* err_out = nullptr) {
    out.clear();
    if (err_out) *err_out = 0;
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) {
        if (err_out) *err_out = errno;
        return false;
    }
    uint8_t buf[4096];
    while (out.size() < max_bytes) {
        const size_t want = std::min(sizeof(buf), max_bytes - out.size());
        const size_t got = std::fread(buf, 1, want, f);
        if (got > 0) out.insert(out.end(), buf, buf + got);
        if (got < want) break;
    }
    std::fclose(f);
    return !out.empty();
}

// Decode BIOS hex-encoded ASCII part numbers such as "0x484D5434..." -> "HMT4...".
inline std::string decode_hex_ascii(const std::string& raw) {
    if (raw.size() < 10 || raw[0] != '0' || (raw[1] != 'x' && raw[1] != 'X')) return std::string();
    const size_t hex_len = raw.size() - 2;
    if ((hex_len & 1u) != 0) return std::string();
    auto hex_val = [](char c) -> int {
        if (c >= '0' && c <= '9') return c - '0';
        if (c >= 'a' && c <= 'f') return 10 + (c - 'a');
        if (c >= 'A' && c <= 'F') return 10 + (c - 'A');
        return -1;
    };
    std::string decoded;
    decoded.reserve(hex_len / 2);
    size_t printable = 0;
    for (size_t i = 2; i < raw.size(); i += 2) {
        const int hi = hex_val(raw[i]);
        const int lo = hex_val(raw[i + 1]);
        if (hi < 0 || lo < 0) return std::string();
        const unsigned char ch = static_cast<unsigned char>((hi << 4) | lo);
        if (ch == 0) continue;
        if (ch < 0x20 || ch > 0x7E) return std::string();
        decoded.push_back(static_cast<char>(ch));
        if (!std::isspace(ch)) ++printable;
    }
    if (printable < 4) return std::string();
    return trim_string(decoded);
}

// Parse explicit JEDEC rank/width notation such as "1Rx16", "2Rx8", "2Rx4" if present.
inline void parse_part_number_hints_str(const std::string& part, uint8_t& ranks, uint8_t& dev_width) {
    for (size_t i = 0; i + 3 < part.size(); ++i) {
        const char rc = part[i];
        if (rc != '1' && rc != '2' && rc != '4' && rc != '8') continue;
        if (i > 0 && std::isalnum(static_cast<unsigned char>(part[i - 1]))) continue;
        const char r_ch = static_cast<char>(std::toupper(static_cast<unsigned char>(part[i + 1])));
        const char x_ch = static_cast<char>(std::toupper(static_cast<unsigned char>(part[i + 2])));
        if (r_ch != 'R' || x_ch != 'X') continue;

        uint8_t w = 0;
        size_t after = i + 3;
        if (i + 4 < part.size() && part[i + 3] == '1' && part[i + 4] == '6') {
            w = 16;
            after = i + 5;
        } else if (i + 4 < part.size() && part[i + 3] == '3' && part[i + 4] == '2') {
            w = 32;
            after = i + 5;
        } else if (part[i + 3] == '4') {
            w = 4;
            after = i + 4;
        } else if (part[i + 3] == '8') {
            w = 8;
            after = i + 4;
        } else {
            continue;
        }
        if (after < part.size() && std::isdigit(static_cast<unsigned char>(part[after]))) continue;

        if (ranks == 0) ranks = static_cast<uint8_t>(rc - '0');
        if (dev_width == 0) dev_width = w;
        return;
    }
}

inline void parse_part_number_hints(const std::string& part, uint8_t& ranks, uint8_t& dev_width) {
    parse_part_number_hints_str(part, ranks, dev_width);
    if (ranks == 0 || dev_width == 0) {
        const std::string decoded = decode_hex_ascii(part);
        if (!decoded.empty()) {
            parse_part_number_hints_str(decoded, ranks, dev_width);
        }
    }
}

inline void finalize_device_banks(MemoryDeviceInfo& dev, std::vector<std::string>& warnings) {
    if (dev.type == MemoryType::Unknown ||
        dev.type == MemoryType::HBM ||
        dev.type == MemoryType::HBM2 ||
        dev.type == MemoryType::HBM3) {
        dev.expected_banks = 0;
        dev.bank_count_exact = false;
        return;
    }

    // Already populated with exact hardware count (e.g. SPD).
    if (dev.expected_banks > 0 && dev.bank_count_exact) {
        return;
    }

    const std::string label = !dev.locator.empty() ? dev.locator : "memory device";
    uint8_t eff_ranks = dev.ranks;
    bool exact = true;
    const uint16_t bus_width = (dev.data_width > 0 && dev.data_width != 0xFFFF)
                                   ? dev.data_width
                                   : ((dev.total_width > 0 && dev.total_width != 0xFFFF)
                                          ? dev.total_width
                                          : 0);
    if (eff_ranks == 0) {
        exact = false;
        if (dev.type == MemoryType::DDR3 && dev.size_mib >= 8192) {
            const uint8_t ddr3_ch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
            const uint64_t per_ch_mib = dev.size_mib / ddr3_ch;
            if (per_ch_mib >= 32768) {
                eff_ranks = 4;
                warnings.push_back("Rank unknown for " + label + "; assuming 4R based on DDR3 capacity");
            } else if (per_ch_mib >= 8192) {
                eff_ranks = 2;
                warnings.push_back("Rank unknown for " + label + "; assuming 2R based on DDR3 capacity");
            } else {
                eff_ranks = 1;
                warnings.push_back("Rank unknown for " + label + "; assuming 1R");
            }
        } else {
            eff_ranks = 1;
            warnings.push_back("Rank unknown for " + label + "; assuming 1R");
        }
    }
    const uint8_t log_mult = (dev.logical_ranks_per_pkg > 0) ? dev.logical_ranks_per_pkg : 1;

    uint8_t subch = dev.subchannels;
    uint8_t bpsr = dev.banks_per_subchannel_rank;

    switch (dev.type) {
    case MemoryType::DDR:
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) bpsr = 4;
        break;

    case MemoryType::DDR2: {
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) {
            const uint64_t per_rank = (dev.size_mib > 0) ? (dev.size_mib / (uint64_t(subch) * eff_ranks)) : 0;
            bpsr = (per_rank == 0 || per_rank >= 1024) ? 8 : 4;
            if (per_rank > 0 && per_rank == 512) exact = false;
        }
        break;
    }

    case MemoryType::DDR3:
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) bpsr = 8;
        break;

    case MemoryType::DDR4: {
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) {
            const uint64_t per_rank = (dev.size_mib > 0) ? (dev.size_mib / (uint64_t(subch) * eff_ranks)) : 0;
            if (dev.device_width == 16) {
                bpsr = 8;
            } else if (dev.device_width == 4 || dev.device_width == 8) {
                bpsr = 16;
            } else {
                bpsr = 16;
                // A 64-bit DDR4 rank using monolithic x16 chips is at most 4 * 16Gb = 8 GiB.
                // Anything > 8 GiB per rank must be x8 or x4 (16 banks/rank).
                if (per_rank == 0 || per_rank <= 8192) {
                    exact = false;
                    if (dev.note.empty()) dev.note = "assumed x8/x4 (16 banks/rank)";
                }
            }
        }
        break;
    }

    case MemoryType::DDR5: {
        if (subch == 0) {
            if (bus_width >= 32) {
                subch = static_cast<uint8_t>(bus_width / 32);
            } else if (bus_width == 0) {
                // Standard DDR5 DIMM/SODIMM has two independent 32-bit sub-channels.
                subch = 2;
                exact = false;
                warnings.push_back("Data width unknown for DDR5 " + label + "; assuming 64-bit (2 sub-channels)");
            } else {
                subch = 1;
            }
        }
        if (bpsr == 0) {
            const uint64_t per_subch_rank =
                (dev.size_mib > 0) ? (dev.size_mib / (uint64_t(subch) * eff_ranks)) : 0;
            if (dev.device_width == 16) {
                bpsr = 16;
            } else if (dev.device_width == 4 || dev.device_width == 8) {
                // 8 Gb x8 DDR5 dies have 16 banks/subch/rank (4 GiB/subch/rank);
                // 16/24/32/64 Gb x4/x8 dies have 32 banks/subch/rank.
                bpsr = (per_subch_rank > 0 && per_subch_rank <= 4096) ? 16 : 32;
            } else {
                if (per_subch_rank > 0 && per_subch_rank <= 4096) {
                    // <= 4 GiB per 32-bit sub-channel per rank (e.g., 8 GiB 1R 64-bit DIMM):
                    // both 16Gb x16 and 8Gb x8 yield 16 banks/subch/rank.
                    bpsr = 16;
                    if (dev.note.empty()) dev.note = "inferred 16 banks/subch/rank from capacity";
                } else {
                    bpsr = 32;
                    if (per_subch_rank == 0 || per_subch_rank <= 8192) {
                        exact = false;
                        if (dev.note.empty()) dev.note = "assumed x8/x4 (32 banks/subch/rank)";
                    }
                }
            }
        }
        break;
    }

    case MemoryType::LPDDR:
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) bpsr = 4;
        if (bus_width == 0) exact = false;
        break;

    case MemoryType::LPDDR2:
    case MemoryType::LPDDR3:
        // LPDDR3 uses fixed BL8 (64-bit x BL8 = 64 B cache line), so a 64-bit
        // channel gangs two x32 devices in lockstep rather than exposing two
        // independent 32-bit sub-channels (independent sub-channels begin with LPDDR4).
        if (subch == 0) subch = (bus_width >= 64) ? static_cast<uint8_t>(bus_width / 64) : 1;
        if (bpsr == 0) bpsr = 8;
        if (bus_width == 0) exact = false;
        break;

    case MemoryType::LPDDR4:
        if (subch == 0) {
            if (bus_width >= 16) {
                subch = static_cast<uint8_t>(bus_width / 16);
            } else {
                subch = 1;
                exact = false;
                warnings.push_back("Data width unknown for LPDDR4 " + label + "; assuming 1x16-bit channel");
            }
        }
        if (bpsr == 0) bpsr = 8;
        break;

    case MemoryType::LPDDR5:
        if (subch == 0) {
            if (bus_width >= 16) {
                subch = static_cast<uint8_t>(bus_width / 16);
            } else {
                subch = 1;
                exact = false;
                warnings.push_back("Data width unknown for LPDDR5 " + label + "; assuming 1x16-bit channel");
            }
        }
        if (bpsr == 0) bpsr = 16;
        break;

    default:
        break;
    }

    dev.subchannels = subch;
    dev.banks_per_subchannel_rank = bpsr;
    dev.expected_banks = static_cast<size_t>(subch) *
                         static_cast<size_t>(eff_ranks) *
                         static_cast<size_t>(log_mult) *
                         static_cast<size_t>(bpsr);
    dev.bank_count_exact = exact;
}

inline void summarize_system_info(SystemMemoryInfo& info) {
    info.memory_type = MemoryType::Unknown;
    info.mixed_types = false;
    info.total_banks = 0;
    info.exact = !info.devices.empty();
    bool any_unknown_banks = false;

    for (size_t i = 0; i < info.devices.size(); ++i) {
        const MemoryDeviceInfo& dev = info.devices[i];
        if (dev.type != MemoryType::Unknown) {
            if (info.memory_type == MemoryType::Unknown) {
                info.memory_type = dev.type;
            } else if (info.memory_type != dev.type) {
                info.mixed_types = true;
            }
        }
        if (dev.expected_banks == 0) {
            any_unknown_banks = true;
            info.exact = false;
        } else {
            info.total_banks += dev.expected_banks;
            if (!dev.bank_count_exact) info.exact = false;
        }
    }
    if (any_unknown_banks) {
        info.total_banks = 0;
    }
}

inline std::vector<std::string> list_dir_entries(const std::string& dir_path) {
    std::vector<std::string> names;
    DIR* d = opendir(dir_path.c_str());
    if (!d) return names;
    while (struct dirent* ent = readdir(d)) {
        if (ent->d_name[0] == '.') continue;
        names.push_back(ent->d_name);
    }
    closedir(d);
    std::sort(names.begin(), names.end());
    return names;
}

} // namespace detail

// Parse a single JEDEC SPD EEPROM image (DDR3, DDR4, DDR5, LPDDR5).
inline bool parse_spd_eeprom(const uint8_t* data, size_t len,
                             const std::string& locator, MemoryDeviceInfo& out) {
    if (!data || len < 16) return false;
    const MemoryType mtype = spd_memory_type(data[2]);
    if (mtype == MemoryType::Unknown) return false;

    out = MemoryDeviceInfo();
    out.locator = locator;
    out.type = mtype;

    if (mtype == MemoryType::DDR5 || mtype == MemoryType::LPDDR5) {
        if (len < 236) return false;

        auto ddr5_die_density_gib_x8 = [](uint8_t code) -> uint64_t {
            // Returns density in Gb (gigabits).
            switch (code) {
            case 1: return 4;
            case 2: return 8;
            case 3: return 12;
            case 4: return 16;
            case 5: return 24;
            case 6: return 32;
            case 7: return 48;
            case 8: return 64;
            default: return 0;
            }
        };
        auto ddr5_logical_ranks = [](uint8_t die_per_pkg_code) -> uint8_t {
            // JESD400-5 Byte 4 bits 7:5:
            // 0 = monolithic (1 die), 1 = 2-die DDP, 2..5 = 2H/4H/8H/16H 3DS
            if (die_per_pkg_code >= 2 && die_per_pkg_code <= 5) {
                return static_cast<uint8_t>(1u << (die_per_pkg_code - 1));
            }
            return 1;
        };
        auto ddr5_banks_per_subch_rank = [](uint8_t byte7) -> uint8_t {
            const uint8_t bg_code = (byte7 >> 5) & 0x07u;
            const uint8_t ba_code = byte7 & 0x07u;
            if (bg_code > 3 || ba_code > 2) return 0;
            return static_cast<uint8_t>((1u << bg_code) * (1u << ba_code));
        };

        const uint8_t die_code1 = data[4] & 0x0Fu;
        const uint8_t dpp1 = (data[4] >> 5) & 0x07u;
        const uint8_t io_code1 = (data[6] >> 5) & 0x07u;
        if (io_code1 > 3) return false;
        const uint8_t io1 = static_cast<uint8_t>(4u << io_code1);
        const uint8_t bpsr1 = ddr5_banks_per_subch_rank(data[7]);
        const uint8_t lr1 = ddr5_logical_ranks(dpp1);
        if (bpsr1 == 0) return false;

        const uint8_t mod_org = data[234];
        const bool asym = ((mod_org >> 6) & 0x01u) != 0;
        const uint8_t pkg_ranks = static_cast<uint8_t>(((mod_org >> 3) & 0x07u) + 1u);

        const uint8_t bus_byte = data[235];
        const uint8_t ch_code = (bus_byte >> 5) & 0x03u;
        const uint8_t bw_code = bus_byte & 0x07u;
        if (ch_code > 2 || bw_code > 3) return false;
        const uint8_t channels = static_cast<uint8_t>(1u << ch_code);
        const uint16_t primary_bw_per_ch = static_cast<uint16_t>(8u << bw_code);
        const uint8_t ext_code = (bus_byte >> 3) & 0x03u;
        const uint16_t ext_bw_per_ch = (ext_code == 1) ? 4 : ((ext_code == 2) ? 8 : 0);

        out.ranks = pkg_ranks;
        out.logical_ranks_per_pkg = lr1;
        out.device_width = io1;
        out.subchannels = channels;
        out.data_width = static_cast<uint16_t>(channels * primary_bw_per_ch);
        out.total_width = static_cast<uint16_t>(channels * (primary_bw_per_ch + ext_bw_per_ch));
        out.banks_per_subchannel_rank = bpsr1;

        const uint64_t die1_gb = ddr5_die_density_gib_x8(die_code1);
        if (!asym || pkg_ranks < 2) {
            if (die1_gb > 0 && io1 > 0) {
                const uint64_t mib_per_rank_per_ch =
                    (die1_gb * 128ULL * primary_bw_per_ch * lr1) / io1;
                out.size_mib = mib_per_rank_per_ch * pkg_ranks * channels;
            }
            out.expected_banks = static_cast<size_t>(channels) *
                                 static_cast<size_t>(pkg_ranks) *
                                 static_cast<size_t>(lr1) *
                                 static_cast<size_t>(bpsr1);
        } else {
            // Asymmetrical rank mix: even ranks use First SDRAM (bytes 4-7),
            // odd ranks use Second SDRAM (bytes 8-11).
            const uint8_t die_code2 = data[8] & 0x0Fu;
            const uint8_t dpp2 = (data[8] >> 5) & 0x07u;
            const uint8_t io_code2 = (data[10] >> 5) & 0x07u;
            if (io_code2 > 3) return false;
            const uint8_t io2 = static_cast<uint8_t>(4u << io_code2);
            const uint8_t bpsr2 = ddr5_banks_per_subch_rank(data[11]);
            const uint8_t lr2 = ddr5_logical_ranks(dpp2);
            if (bpsr2 == 0) return false;

            const uint8_t even_ranks = static_cast<uint8_t>((pkg_ranks + 1u) / 2u);
            const uint8_t odd_ranks = static_cast<uint8_t>(pkg_ranks / 2u);
            const uint64_t die2_gb = ddr5_die_density_gib_x8(die_code2);
            if (die1_gb > 0 && die2_gb > 0) {
                const uint64_t mib1 = (die1_gb * 128ULL * primary_bw_per_ch * lr1) / io1;
                const uint64_t mib2 = (die2_gb * 128ULL * primary_bw_per_ch * lr2) / io2;
                out.size_mib = (mib1 * even_ranks + mib2 * odd_ranks) * channels;
            }
            out.expected_banks = static_cast<size_t>(channels) *
                                 (static_cast<size_t>(even_ranks) * lr1 * bpsr1 +
                                  static_cast<size_t>(odd_ranks) * lr2 * bpsr2);
            out.note = "asymmetrical rank mix";
        }

        // Part number in DDR5 SPD: bytes 521..550 (30 ASCII chars)
        if (len >= 551) {
            std::string pn(reinterpret_cast<const char*>(data + 521), 30);
            out.part_number = detail::trim_string(pn);
        }
        out.bank_count_exact = (out.expected_banks > 0);
        return out.expected_banks > 0;
    }

    if (mtype == MemoryType::DDR4) {
        if (len < 16) return false;
        const uint8_t bg_bits = (data[4] >> 6) & 0x03u;
        const uint8_t ba_bits = (data[4] >> 4) & 0x03u;
        if (bg_bits > 2 || ba_bits > 1) return false;
        const uint8_t bpsr = static_cast<uint8_t>((1u << bg_bits) * (4u << ba_bits));

        const bool non_mono = (data[6] & 0x80u) != 0;
        const uint8_t die_count = static_cast<uint8_t>(((data[6] >> 4) & 0x07u) + 1u);
        const uint8_t sig_load = data[6] & 0x03u;
        const uint8_t lr = (non_mono && sig_load == 2) ? die_count : 1;

        const uint8_t pkg_ranks = static_cast<uint8_t>(((data[12] >> 3) & 0x07u) + 1u);
        const uint8_t io_code = data[12] & 0x07u;
        const uint8_t bw_code = data[13] & 0x07u;
        const uint8_t ext_code = (data[13] >> 3) & 0x03u;
        if (io_code > 3 || bw_code > 3) return false;

        const uint8_t io = static_cast<uint8_t>(4u << io_code);
        const uint16_t primary_bw = static_cast<uint16_t>(8u << bw_code);
        const uint16_t ext_bw = (ext_code == 1) ? 8 : 0;

        static const uint64_t ddr4_die_mb[10] = {
            32, 64, 128, 256, 512, 1024, 2048, 4096, 1536, 3072
        }; // MiB per die (256Mb..32Gb, 12Gb, 24Gb)
        const uint8_t cap_code = data[4] & 0x0Fu;
        if (cap_code < 10) {
            out.size_mib = (ddr4_die_mb[cap_code] * primary_bw * pkg_ranks * lr) / io;
        }

        out.ranks = pkg_ranks;
        out.logical_ranks_per_pkg = lr;
        out.device_width = io;
        out.subchannels = 1;
        out.data_width = primary_bw;
        out.total_width = static_cast<uint16_t>(primary_bw + ext_bw);
        out.banks_per_subchannel_rank = bpsr;
        out.expected_banks = static_cast<size_t>(pkg_ranks) * lr * bpsr;
        out.bank_count_exact = true;

        // DDR4 SPD part number: bytes 329..348 (20 ASCII chars)
        if (len >= 349) {
            std::string pn(reinterpret_cast<const char*>(data + 329), 20);
            out.part_number = detail::trim_string(pn);
        }
        return true;
    }

    if (mtype == MemoryType::DDR3) {
        if (len < 16) return false;
        const uint8_t ba_code = (data[4] >> 4) & 0x07u;
        if (ba_code > 3) return false;
        const uint8_t bpsr = static_cast<uint8_t>(8u << ba_code);

        const uint8_t pkg_ranks = static_cast<uint8_t>(((data[7] >> 3) & 0x07u) + 1u);
        const uint8_t io_code = data[7] & 0x07u;
        const uint8_t bw_code = data[8] & 0x07u;
        const uint8_t ext_code = (data[8] >> 3) & 0x07u;
        if (io_code > 3 || bw_code > 3) return false;

        const uint8_t io = static_cast<uint8_t>(4u << io_code);
        const uint16_t primary_bw = static_cast<uint16_t>(8u << bw_code);
        const uint16_t ext_bw = (ext_code == 1) ? 8 : 0;

        const uint8_t cap_code = data[4] & 0x0Fu;
        if (cap_code <= 7) {
            const uint64_t die_mib = 32ULL << cap_code; // 256Mb (32 MiB) .. 32Gb (4096 MiB)
            out.size_mib = (die_mib * primary_bw * pkg_ranks) / io;
        }

        out.ranks = pkg_ranks;
        out.logical_ranks_per_pkg = 1;
        out.device_width = io;
        out.subchannels = 1;
        out.data_width = primary_bw;
        out.total_width = static_cast<uint16_t>(primary_bw + ext_bw);
        out.banks_per_subchannel_rank = bpsr;
        out.expected_banks = static_cast<size_t>(pkg_ranks) * bpsr;
        out.bank_count_exact = true;

        if (len >= 146) {
            std::string pn(reinterpret_cast<const char*>(data + 128), 18);
            out.part_number = detail::trim_string(pn);
        }
        return true;
    }

    return false;
}

// Parse a raw SMBIOS DMI table (e.g. /sys/firmware/dmi/tables/DMI).
inline SystemMemoryInfo parse_smbios_dmi_table(const uint8_t* data, size_t len) {
    SystemMemoryInfo info;
    info.source = "SMBIOS";
    if (!data || len < 4) return info;

    struct RawType17 {
        uint16_t array_handle;
        MemoryDeviceInfo dev;
        bool has_volatile_fields;
        uint8_t memory_technology;
        uint64_t volatile_size;
        uint64_t non_volatile_size;
        uint8_t raw_type_code;
        uint16_t raw_size_field;
    };

    std::map<uint16_t, uint8_t> array_uses;
    std::vector<RawType17> raw_devices;

    size_t pos = 0;
    while (pos + 4 <= len) {
        const uint8_t stype = data[pos];
        const uint8_t slen = data[pos + 1];
        if (slen < 4 || pos + slen > len) break;

        const uint16_t handle = detail::read_le16(data + pos + 2);
        const uint8_t* rec = data + pos;

        // Parse string table immediately after the formatted structure.
        std::vector<std::string> strings;
        size_t spos = pos + slen;
        if (spos + 1 < len && data[spos] == 0 && data[spos + 1] == 0) {
            spos += 2;
        } else {
            while (spos < len) {
                if (data[spos] == 0) {
                    ++spos;
                    break;
                }
                const size_t start = spos;
                while (spos < len && data[spos] != 0) ++spos;
                strings.push_back(std::string(reinterpret_cast<const char*>(data + start), spos - start));
                if (spos < len) ++spos; // consume NUL terminator of string
            }
        }

        auto get_str = [&](uint8_t idx) -> std::string {
            if (idx == 0 || idx > strings.size()) return std::string();
            return detail::trim_string(strings[idx - 1]);
        };

        if (stype == 127) {
            // End-of-Table structure.
            break;
        } else if (stype == 16 && slen >= 6) {
            // Physical Memory Array: offset 0x05 is Use (0x03 = System Memory).
            array_uses[handle] = rec[5];
        } else if (stype == 17 && slen >= 0x13) {
            RawType17 entry;
            entry.array_handle = detail::read_le16(rec + 0x04);
            entry.has_volatile_fields = false;
            entry.memory_technology = 0;
            entry.volatile_size = 0;
            entry.non_volatile_size = 0;
            entry.raw_type_code = rec[0x12];
            entry.raw_size_field = detail::read_le16(rec + 0x0C);

            MemoryDeviceInfo& dev = entry.dev;
            dev.total_width = detail::read_le16(rec + 0x08);
            if (dev.total_width == 0xFFFF) dev.total_width = 0;
            dev.data_width = detail::read_le16(rec + 0x0A);
            if (dev.data_width == 0xFFFF) dev.data_width = 0;

            if (entry.raw_size_field == 0x0000) {
                dev.size_mib = 0;
            } else if (entry.raw_size_field == 0x7FFF) {
                if (slen >= 0x20) {
                    dev.size_mib = detail::read_le32(rec + 0x1C) & 0x7FFFFFFFu;
                }
            } else if (entry.raw_size_field != 0xFFFF) {
                if (entry.raw_size_field & 0x8000u) {
                    const uint64_t kib = entry.raw_size_field & 0x7FFFu;
                    dev.size_mib = (kib + 1023ULL) / 1024ULL;
                } else {
                    dev.size_mib = entry.raw_size_field;
                }
            }

            if (slen >= 0x0F) dev.form_factor = rec[0x0E];
            if (slen >= 0x11) dev.locator = get_str(rec[0x10]);
            if (slen >= 0x12) dev.bank_locator = get_str(rec[0x11]);
            dev.type = smbios_memory_type(rec[0x12]);
            if (slen >= 0x1B) dev.part_number = get_str(rec[0x1A]);
            if (slen >= 0x1C) dev.ranks = rec[0x1B] & 0x0Fu;

            if (slen >= 0x29) {
                entry.memory_technology = rec[0x28];
            }
            if (slen >= 0x44) {
                entry.has_volatile_fields = true;
                // SMBIOS 3.2+ Type 17: 0x34 = Non-volatile Size, 0x3C = Volatile Size.
                entry.non_volatile_size = detail::read_le64(rec + 0x34);
                entry.volatile_size = detail::read_le64(rec + 0x3C);
            }

            raw_devices.push_back(entry);
        }

        if (spos <= pos) break;
        pos = spos;
    }

    for (size_t i = 0; i < raw_devices.size(); ++i) {
        RawType17& entry = raw_devices[i];
        // Skip non-system memory arrays (e.g. Video RAM, Flash, System Cache) when Type 16 specifies Use.
        const auto ait = array_uses.find(entry.array_handle);
        if (ait != array_uses.end() && ait->second != 0x03) continue;

        // Skip empty slots.
        if (entry.raw_size_field == 0x0000) continue;
        if (entry.raw_size_field == 0xFFFF && entry.dev.type == MemoryType::Unknown) continue;

        // Skip pure non-volatile devices (e.g. NVDIMM / Optane App Direct).
        if (entry.raw_type_code == 0x1F) continue;
        if (entry.has_volatile_fields &&
            entry.memory_technology != 0x03 && // Explicitly DRAM; guard against buggy BIOSes swapping 0x34/0x3C
            entry.non_volatile_size > 0 && entry.non_volatile_size != UINT64_MAX &&
            (entry.volatile_size == 0 || entry.volatile_size == UINT64_MAX)) {
            continue;
        }

        detail::parse_part_number_hints(entry.dev.part_number, entry.dev.ranks, entry.dev.device_width);
        detail::finalize_device_banks(entry.dev, info.warnings);
        info.devices.push_back(entry.dev);
    }

    detail::summarize_system_info(info);
    return info;
}

inline SystemMemoryInfo detect_memory_from_spd(const std::vector<std::string>& driver_dirs) {
    SystemMemoryInfo info;
    info.source = "SPD";
    std::set<std::string> seen_paths;

    for (size_t d = 0; d < driver_dirs.size(); ++d) {
        const std::string& drv_dir = driver_dirs[d];
        const std::vector<std::string> entries = detail::list_dir_entries(drv_dir);
        for (size_t i = 0; i < entries.size(); ++i) {
            const std::string eeprom_path = drv_dir + "/" + entries[i] + "/eeprom";
            struct stat st;
            if (stat(eeprom_path.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) continue;

            char resolved[PATH_MAX];
            std::string key = eeprom_path;
            if (realpath(eeprom_path.c_str(), resolved) != nullptr) {
                key = resolved;
            }
            if (!seen_paths.insert(key).second) continue;

            std::vector<uint8_t> bytes;
            if (!detail::read_binary_file(eeprom_path, bytes, 1024)) continue;

            MemoryDeviceInfo dev;
            if (parse_spd_eeprom(bytes.data(), bytes.size(), entries[i], dev)) {
                info.devices.push_back(dev);
            }
        }
    }

    detail::summarize_system_info(info);
    return info;
}

inline SystemMemoryInfo detect_memory_from_smbios(const std::string& dmi_path,
                                                  bool* permission_denied = nullptr) {
    if (permission_denied) *permission_denied = false;
    std::vector<uint8_t> bytes;
    int err = 0;
    if (!detail::read_binary_file(dmi_path, bytes, 1024 * 1024, &err)) {
        if (permission_denied && (err == EACCES || err == EPERM)) {
            *permission_denied = true;
        }
        SystemMemoryInfo empty;
        empty.source = "SMBIOS";
        return empty;
    }
    return parse_smbios_dmi_table(bytes.data(), bytes.size());
}

inline SystemMemoryInfo detect_memory_from_edac(const std::string& edac_mc_dir) {
    SystemMemoryInfo info;
    info.source = "EDAC";

    const std::vector<std::string> mcs = detail::list_dir_entries(edac_mc_dir);
    for (size_t m = 0; m < mcs.size(); ++m) {
        if (mcs[m].compare(0, 2, "mc") != 0 || mcs[m].size() < 3 ||
            !std::isdigit(static_cast<unsigned char>(mcs[m][2]))) {
            continue;
        }
        const std::string mc_path = edac_mc_dir + "/" + mcs[m];
        const std::vector<std::string> sub = detail::list_dir_entries(mc_path);

        // Prefer rank* / csrow* (exact per-rank granularity) over dimm* when available.
        std::vector<std::string> rank_dirs;
        std::vector<std::string> dimm_dirs;
        std::vector<std::string> csrow_dirs;
        for (size_t i = 0; i < sub.size(); ++i) {
            if (sub[i].compare(0, 4, "rank") == 0 && sub[i].size() > 4 &&
                std::isdigit(static_cast<unsigned char>(sub[i][4]))) {
                rank_dirs.push_back(sub[i]);
            } else if (sub[i].compare(0, 4, "dimm") == 0 && sub[i].size() > 4 &&
                       std::isdigit(static_cast<unsigned char>(sub[i][4]))) {
                dimm_dirs.push_back(sub[i]);
            } else if (sub[i].compare(0, 5, "csrow") == 0 && sub[i].size() > 5 &&
                       std::isdigit(static_cast<unsigned char>(sub[i][5]))) {
                csrow_dirs.push_back(sub[i]);
            }
        }

        auto parse_dev_width = [](const std::string& s) -> uint8_t {
            if (s == "x4" || s == "X4") return 4;
            if (s == "x8" || s == "X8") return 8;
            if (s == "x16" || s == "X16") return 16;
            if (s == "x32" || s == "X32") return 32;
            return 0;
        };

        const std::vector<std::string>& targets = !rank_dirs.empty() ? rank_dirs : dimm_dirs;
        const bool is_rank_granularity = !rank_dirs.empty();

        if (!targets.empty()) {
            for (size_t i = 0; i < targets.size(); ++i) {
                const std::string dp = mc_path + "/" + targets[i];
                std::string size_str, mem_type_str, dev_type_str, label_str;
                if (!detail::read_small_text_file(dp + "/size", size_str)) continue;
                const uint64_t size_mib = std::strtoull(size_str.c_str(), nullptr, 10);
                if (size_mib == 0) continue;

                detail::read_small_text_file(dp + "/dimm_mem_type", mem_type_str);
                detail::read_small_text_file(dp + "/dimm_dev_type", dev_type_str);
                detail::read_small_text_file(dp + "/dimm_label", label_str);

                MemoryDeviceInfo dev;
                dev.locator = !label_str.empty() ? label_str : (mcs[m] + "/" + targets[i]);
                dev.type = parse_memory_type_string(mem_type_str);
                dev.size_mib = size_mib;
                dev.device_width = parse_dev_width(dev_type_str);
                dev.data_width = 64; // standard EDAC channel DIMM width
                dev.ranks = is_rank_granularity ? 1 : 0;
                detail::finalize_device_banks(dev, info.warnings);
                info.devices.push_back(dev);
            }
        } else if (!csrow_dirs.empty()) {
            for (size_t i = 0; i < csrow_dirs.size(); ++i) {
                const std::string cp = mc_path + "/" + csrow_dirs[i];
                std::string size_str, mem_type_str, dev_type_str;
                if (!detail::read_small_text_file(cp + "/size_mb", size_str)) continue;
                const uint64_t size_mib = std::strtoull(size_str.c_str(), nullptr, 10);
                if (size_mib == 0) continue;

                detail::read_small_text_file(cp + "/mem_type", mem_type_str);
                detail::read_small_text_file(cp + "/dev_type", dev_type_str);

                // Count populated channels in this csrow (ch0_dimm_label, ch1_dimm_label, ...).
                const std::vector<std::string> cfiles = detail::list_dir_entries(cp);
                std::vector<std::string> ch_labels;
                for (size_t j = 0; j < cfiles.size(); ++j) {
                    if (cfiles[j].compare(0, 2, "ch") == 0 &&
                        cfiles[j].find("_dimm_label") != std::string::npos) {
                        std::string lbl;
                        detail::read_small_text_file(cp + "/" + cfiles[j], lbl);
                        ch_labels.push_back(!lbl.empty() ? lbl : (mcs[m] + "/" + csrow_dirs[i] + "/" + cfiles[j]));
                    }
                }
                if (ch_labels.empty()) ch_labels.push_back(mcs[m] + "/" + csrow_dirs[i]);
                const uint64_t per_ch_mib = size_mib / ch_labels.size();
                for (size_t j = 0; j < ch_labels.size(); ++j) {
                    MemoryDeviceInfo dev;
                    dev.locator = ch_labels[j];
                    dev.type = parse_memory_type_string(mem_type_str);
                    dev.size_mib = per_ch_mib;
                    dev.device_width = parse_dev_width(dev_type_str);
                    dev.data_width = 64;
                    dev.ranks = 1; // Each (csrow, channel) is a single rank.
                    detail::finalize_device_banks(dev, info.warnings);
                    info.devices.push_back(dev);
                }
            }
        }
    }

    detail::summarize_system_info(info);
    return info;
}

// Detect system memory type and expected bank count using SPD -> SMBIOS -> EDAC.
inline SystemMemoryInfo detect_system_memory(const MemoryDetectPaths& paths = MemoryDetectPaths()) {
    bool smbios_eperm = false;
    SystemMemoryInfo spd = detect_memory_from_spd(paths.spd_driver_dirs);
    SystemMemoryInfo smbios = detect_memory_from_smbios(paths.smbios_dmi_path, &smbios_eperm);
    SystemMemoryInfo edac = detect_memory_from_edac(paths.edac_mc_dir);

    // 1. Prefer SPD when it sees all populated modules (exact JEDEC BG/BA/rank/width).
    if (!spd.devices.empty() && spd.total_banks > 0 &&
        (smbios.devices.empty() || spd.devices.size() >= smbios.devices.size())) {
        return spd;
    }

    // 2. Otherwise prefer SMBIOS (most universal on x86_64 and UEFI ARM64),
    //    and enrich unknown device_width (e.g. x16 vs x8) from EDAC if consistent.
    if (!smbios.devices.empty()) {
        std::vector<std::string> extra_warnings;
        if (!spd.devices.empty() && spd.devices.size() < smbios.devices.size()) {
            extra_warnings.push_back(
                "SPD exposed only " + std::to_string(spd.devices.size()) + " of " +
                std::to_string(smbios.devices.size()) + " populated modules; using SMBIOS");
        }
        if (!edac.devices.empty()) {
            // If all EDAC devices report the same non-zero device_width, apply it to SMBIOS
            // devices whose width was unknown (crucial for catching x16 DDR4/DDR5 DIMMs).
            uint8_t common_width = 0;
            bool consistent_width = true;
            for (size_t i = 0; i < edac.devices.size(); ++i) {
                const uint8_t w = edac.devices[i].device_width;
                if (w == 0) {
                    consistent_width = false;
                    break;
                }
                if (common_width == 0) common_width = w;
                else if (common_width != w) consistent_width = false;
            }
            if (consistent_width && common_width != 0) {
                bool enriched = false;
                std::vector<std::string> recomputed_warnings;
                for (size_t i = 0; i < smbios.devices.size(); ++i) {
                    if (smbios.devices[i].device_width == 0) {
                        smbios.devices[i].device_width = common_width;
                        smbios.devices[i].expected_banks = 0;
                        smbios.devices[i].banks_per_subchannel_rank = 0;
                        smbios.devices[i].bank_count_exact = false;
                        smbios.devices[i].note.clear();
                        enriched = true;
                    }
                    detail::finalize_device_banks(smbios.devices[i], recomputed_warnings);
                }
                if (enriched) {
                    smbios.warnings = recomputed_warnings;
                    smbios.source = "SMBIOS+EDAC";
                    detail::summarize_system_info(smbios);
                }
            }
        }
        smbios.warnings.insert(smbios.warnings.end(), extra_warnings.begin(), extra_warnings.end());
        return smbios;
    }

    // 3. Fallback to EDAC if neither SPD nor SMBIOS was available.
    if (!edac.devices.empty()) {
        if (smbios_eperm) {
            edac.warnings.push_back("SMBIOS table exists but is not readable (run as root)");
        }
        return edac;
    }

    SystemMemoryInfo none;
    none.source = "none";
    if (smbios_eperm) {
        none.warnings.push_back("SMBIOS table (" + paths.smbios_dmi_path +
                                ") is not readable without root privileges");
    }
    return none;
}

inline std::string format_size_human(uint64_t size_mib) {
    if (size_mib == 0) return "?";
    std::ostringstream ss;
    if (size_mib >= 1024 && (size_mib % 1024) == 0) {
        ss << (size_mib / 1024) << " GiB";
    } else {
        ss << size_mib << " MiB";
    }
    return ss.str();
}

inline std::string format_memory_summary(const SystemMemoryInfo& info) {
    std::ostringstream ss;
    if (info.devices.empty()) {
        ss << "Unknown memory (source: " << info.source << ")";
        return ss.str();
    }

    if (info.mixed_types) ss << "Mixed (" << memory_type_name(info.memory_type) << "+)";
    else ss << memory_type_name(info.memory_type);

    // Group identical device geometries for a concise summary (e.g. "2x 16 GiB 1R").
    struct DevKey {
        uint64_t size_mib;
        uint8_t ranks;
        uint8_t dev_width;
        uint16_t data_width;
        size_t banks;
        bool operator<(const DevKey& o) const {
            if (size_mib != o.size_mib) return size_mib < o.size_mib;
            if (ranks != o.ranks) return ranks < o.ranks;
            if (dev_width != o.dev_width) return dev_width < o.dev_width;
            if (data_width != o.data_width) return data_width < o.data_width;
            return banks < o.banks;
        }
    };
    std::map<DevKey, size_t> grouped;
    for (size_t i = 0; i < info.devices.size(); ++i) {
        const MemoryDeviceInfo& d = info.devices[i];
        DevKey k{d.size_mib, d.ranks, d.device_width, d.data_width, d.expected_banks};
        grouped[k]++;
    }

    ss << " (";
    bool first = true;
    for (auto it = grouped.begin(); it != grouped.end(); ++it) {
        if (!first) ss << " + ";
        first = false;
        ss << it->second << "x " << format_size_human(it->first.size_mib);
        if (it->first.ranks > 0) ss << " " << static_cast<unsigned>(it->first.ranks) << "R";
        if (it->first.dev_width > 0) ss << "x" << static_cast<unsigned>(it->first.dev_width);
        if (it->first.data_width > 0) ss << " " << it->first.data_width << "-bit";
    }
    ss << ", via " << info.source << ") -> ";
    if (info.total_banks > 0) {
        ss << info.total_banks << " expected banks";
        if (!info.exact) ss << " (estimated)";
    } else {
        ss << "unknown expected banks";
    }
    return ss.str();
}

inline void print_memory_info(const SystemMemoryInfo& info, FILE* out = stdout) {
    std::fprintf(out, "Memory type: %s\n",
                 info.mixed_types ? "Mixed" : memory_type_name(info.memory_type));
    std::fprintf(out, "Detection source: %s\n", info.source.c_str());
    if (info.total_banks > 0) {
        std::fprintf(out, "Expected banks: %zu%s\n",
                     info.total_banks, info.exact ? " (exact)" : " (estimated)");
    } else {
        std::fprintf(out, "Expected banks: unknown\n");
    }
    for (size_t i = 0; i < info.devices.size(); ++i) {
        const MemoryDeviceInfo& d = info.devices[i];
        std::fprintf(out, "  [%zu] %s: %s, %s",
                     i,
                     d.locator.empty() ? "device" : d.locator.c_str(),
                     memory_type_name(d.type),
                     format_size_human(d.size_mib).c_str());
        if (d.ranks > 0) std::fprintf(out, ", %uR", static_cast<unsigned>(d.ranks));
        else std::fprintf(out, ", ?R");
        if (d.logical_ranks_per_pkg > 1) std::fprintf(out, " (%uH 3DS)", static_cast<unsigned>(d.logical_ranks_per_pkg));
        if (d.device_width > 0) std::fprintf(out, "x%u", static_cast<unsigned>(d.device_width));
        if (d.data_width > 0) std::fprintf(out, ", %u-bit", static_cast<unsigned>(d.data_width));
        if (d.subchannels > 1) std::fprintf(out, " (%u subch)", static_cast<unsigned>(d.subchannels));
        if (d.expected_banks > 0) {
            std::fprintf(out, " -> %zu banks", d.expected_banks);
        } else {
            std::fprintf(out, " -> ? banks");
        }
        if (!d.part_number.empty()) std::fprintf(out, " [%s]", d.part_number.c_str());
        if (!d.note.empty()) std::fprintf(out, " (%s)", d.note.c_str());
        std::fprintf(out, "\n");
    }
    for (size_t i = 0; i < info.warnings.size(); ++i) {
        std::fprintf(out, "Note: %s\n", info.warnings[i].c_str());
    }
}

} // namespace drama

#endif // DRAMA_MEMORY_INFO_H
