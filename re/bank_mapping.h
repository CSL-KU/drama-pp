#ifndef DRAMA_BANK_MAPPING_H
#define DRAMA_BANK_MAPPING_H

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace drama {

inline unsigned parity(uint64_t value) { return __builtin_parityll(value); }

struct Selector {
    uint64_t mask;
    unsigned value;
};

struct Interleave {
    uint64_t ways = 1;
    unsigned shift = 0;
    uint64_t offset = 0;
    bool has_channel = false;
    uint64_t channel = 0;

    Interleave() = default;
    Interleave(uint64_t w, unsigned s, uint64_t off = 0, bool hc = false, uint64_t ch = 0)
        : ways(w), shift(s), offset(off), has_channel(hc), channel(ch) {}

    bool enabled() const { return ways > 1; }

    uint64_t channel_of(uint64_t address) const {
        if (!enabled()) return 0;
        return ((address - offset) >> shift) % ways;
    }

    uint64_t transform(uint64_t address) const {
        if (!enabled()) return address;
        const uint64_t adjusted = address - offset;
        const uint64_t low_mask = shift ? ((1ULL << shift) - 1) : 0;
        return (((adjusted >> shift) / ways) << shift) | (adjusted & low_mask);
    }
};

struct Region {
    uint64_t first = 0;
    uint64_t last = UINT64_MAX; // Inclusive physical addresses, never allocation offsets.
    Interleave interleave;
    std::vector<Selector> selectors;
    std::vector<uint64_t> functions;
    // Nested bank-group representation: when > 0, the last bank_group_bits
    // entries of `functions` are the bank-group XOR functions and the first
    // (functions.size() - bank_group_bits) entries select banks within a group,
    // so bank_group_color(a) == color(a) >> (functions.size() - bank_group_bits).
    size_t bank_group_bits = 0;

    bool contains(uint64_t address) const {
        if (address < first || address > last) return false;
        if (interleave.enabled()) {
            if (address < interleave.offset) return false;
            if (interleave.has_channel && interleave.channel_of(address) != interleave.channel)
                return false;
        }
        const uint64_t target = interleave.transform(address);
        for (const auto& selector : selectors)
            if (parity(target & selector.mask) != selector.value) return false;
        return true;
    }

    uint64_t bank_count() const {
        const uint64_t local = 1ULL << functions.size();
        if (interleave.enabled() && !interleave.has_channel) {
            if (local > UINT64_MAX / interleave.ways)
                throw std::runtime_error("bank-code space exceeds 64 bits");
            return interleave.ways * local;
        }
        return local;
    }

    uint64_t color(uint64_t address) const {
        const uint64_t target = interleave.transform(address);
        uint64_t result = 0;
        for (size_t i = 0; i < functions.size(); ++i)
            result |= uint64_t(parity(target & functions[i])) << i;
        if (interleave.enabled() && !interleave.has_channel)
            result += interleave.channel_of(address) * (1ULL << functions.size());
        return result;
    }

    bool has_bank_groups() const {
        return bank_group_bits > 0 && bank_group_bits < functions.size();
    }

    uint64_t bank_group_count() const {
        if (!has_bank_groups()) return 0;
        const uint64_t local = 1ULL << bank_group_bits;
        if (interleave.enabled() && !interleave.has_channel) {
            if (local > UINT64_MAX / interleave.ways)
                throw std::runtime_error("bank-group code space exceeds 64 bits");
            return interleave.ways * local;
        }
        return local;
    }

    uint64_t bank_group_color(uint64_t address) const {
        if (!has_bank_groups())
            throw std::runtime_error("region has no bank-group functions");
        const size_t within_bits = functions.size() - bank_group_bits;
        const uint64_t target = interleave.transform(address);
        uint64_t result = 0;
        for (size_t i = 0; i < bank_group_bits; ++i)
            result |= uint64_t(parity(target & functions[within_bits + i])) << i;
        if (interleave.enabled() && !interleave.has_channel)
            result += interleave.channel_of(address) * (1ULL << bank_group_bits);
        return result;
    }
};

inline std::string trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}

inline uint64_t number(const std::string& text) {
    const std::string value = trim(text);
    if (value.empty() || value[0] == '-') throw std::runtime_error("invalid unsigned number: " + value);
    size_t used;
    const auto result = std::stoull(value, &used, 0);
    if (used != value.size()) throw std::runtime_error("invalid unsigned number: " + value);
    return result;
}

inline Region range(const std::string& text, char separator = ':') {
    const auto split = text.find(separator);
    if (split == std::string::npos) throw std::runtime_error("expected START" + std::string(1, separator) + "END");
    Region result;
    result.first = number(text.substr(0, split));
    result.last = number(text.substr(split + 1));
    if (result.first > result.last) throw std::runtime_error("range start exceeds range end");
    return result;
}

inline uint64_t read_mask(std::istringstream& tokens) {
    std::string token;
    uint64_t mask = 0;
    while (tokens >> token) {
        // Bit positions are decimal, including positions with leading zeroes.
        size_t used;
        if (token.empty() || token[0] == '-') throw std::runtime_error("invalid bit position: " + token);
        const auto bit = std::stoul(token, &used, 10);
        if (used != token.size() || bit > 63) throw std::runtime_error("invalid bit position: " + token);
        if (mask & (1ULL << bit)) throw std::runtime_error("repeated bit position: " + token);
        mask |= 1ULL << bit;
    }
    if (!mask) throw std::runtime_error("empty XOR function");
    return mask;
}

inline std::vector<Region> read_map(std::istream& input) {
    std::vector<Region> regions;
    bool sectioned = false;
    std::string line;
    size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        line = trim(line.substr(0, line.find('#')));
        if (line.empty()) continue;
        try {
            if (line[0] == '[' || line == "region") {
                if (!sectioned && !regions.empty()) throw std::runtime_error("cannot mix flat and sectioned maps");
                Region region;
                if (line != "region") {
                    if (line.back() != ']') throw std::runtime_error("unterminated range header");
                    region = range(line.substr(1, line.size() - 2), '-');
                }
                regions.push_back(region);
                sectioned = true;
            } else {
                if (regions.empty()) regions.push_back(Region());
                std::istringstream tokens(line);
                std::string keyword;
                tokens >> keyword;
                if (keyword == "interleave") {
                    if (!sectioned || !regions.back().functions.empty() || !regions.back().selectors.empty() ||
                        regions.back().interleave.enabled())
                        throw std::runtime_error("interleave must follow a region header and precede selectors/functions");
                    std::string ways_tok, shift_tok, offset_tok, extra;
                    if (!(tokens >> ways_tok >> shift_tok))
                        throw std::runtime_error("interleave requires WAYS SHIFT [OFFSET]");
                    const uint64_t ways = number(ways_tok);
                    const uint64_t shift = number(shift_tok);
                    uint64_t offset = 0;
                    if (tokens >> offset_tok) {
                        offset = number(offset_tok);
                        if (tokens >> extra)
                            throw std::runtime_error("unexpected token after interleave offset: " + extra);
                    }
                    if (ways < 2) throw std::runtime_error("interleave ways must be at least 2");
                    if (shift > 63) throw std::runtime_error("interleave shift must be <= 63");
                    if (offset > regions.back().last)
                        throw std::runtime_error("interleave offset exceeds region end");
                    regions.back().interleave.ways = ways;
                    regions.back().interleave.shift = unsigned(shift);
                    regions.back().interleave.offset = offset;
                } else if (keyword == "channel") {
                    if (!sectioned || !regions.back().interleave.enabled() ||
                        regions.back().interleave.has_channel || !regions.back().functions.empty())
                        throw std::runtime_error("channel must follow interleave and precede functions");
                    std::string ch_tok, extra;
                    if (!(tokens >> ch_tok) || (tokens >> extra))
                        throw std::runtime_error("channel requires a single channel index");
                    const uint64_t ch = number(ch_tok);
                    if (ch >= regions.back().interleave.ways)
                        throw std::runtime_error("channel index exceeds interleave ways");
                    regions.back().interleave.has_channel = true;
                    regions.back().interleave.channel = ch;
                } else if (keyword == "selector") {
                    if (!sectioned || !regions.back().functions.empty())
                        throw std::runtime_error("selectors must follow a region header and precede functions");
                    std::string value;
                    if (!(tokens >> value) || (value != "0" && value != "1"))
                        throw std::runtime_error("selector value must be 0 or 1");
                    regions.back().selectors.push_back(Selector{read_mask(tokens), unsigned(value == "1")});
                } else if (keyword == "bank_group") {
                    if (regions.back().functions.empty())
                        throw std::runtime_error("bank_group functions must follow at least one bank function");
                    regions.back().functions.push_back(read_mask(tokens));
                    ++regions.back().bank_group_bits;
                    if (regions.back().functions.size() > 63)
                        throw std::runtime_error("at most 63 output functions are supported per region");
                } else {
                    if (regions.back().bank_group_bits > 0)
                        throw std::runtime_error("bank functions must precede bank_group functions");
                    std::istringstream bits(line);
                    regions.back().functions.push_back(read_mask(bits));
                    if (regions.back().functions.size() > 63)
                        throw std::runtime_error("at most 63 output functions are supported per region");
                }
            }
        } catch (const std::exception& error) {
            throw std::runtime_error("map line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    if (input.bad()) throw std::runtime_error("cannot read map");
    if (regions.empty()) throw std::runtime_error("empty bank map");
    for (const auto& region : regions) {
        if (region.functions.empty()) throw std::runtime_error("region has no bank functions");
        if (region.bank_group_bits >= region.functions.size())
            throw std::runtime_error("region has no non-bank-group bank functions");
    }
    return regions;
}

inline void write_mask(std::ostream& output, uint64_t mask) {
    bool first = true;
    for (int bit = 0; bit < 64; ++bit) {
        if (!(mask & (1ULL << bit))) continue;
        if (!first) output << ' ';
        output << bit;
        first = false;
    }
}

inline void write_map(std::ostream& output, const std::vector<Region>& regions, bool sectioned) {
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        if (sectioned) {
            if (i) output << '\n';
            output << "[0x" << std::hex << region.first << "-0x" << region.last << "]\n" << std::dec;
            if (region.interleave.enabled()) {
                output << "interleave " << region.interleave.ways << ' '
                       << region.interleave.shift << " 0x" << std::hex
                       << region.interleave.offset << std::dec << '\n';
                if (region.interleave.has_channel)
                    output << "channel " << region.interleave.channel << '\n';
            }
            for (const auto& selector : region.selectors) {
                output << "selector " << selector.value << ' ';
                write_mask(output, selector.mask);
                output << '\n';
            }
        }
        if (region.bank_group_bits >= region.functions.size() && region.bank_group_bits > 0)
            throw std::runtime_error("invalid bank_group_bits in region");
        const size_t within_bits = region.functions.size() - region.bank_group_bits;
        for (size_t j = 0; j < region.functions.size(); ++j) {
            write_mask(output, region.functions[j]);
            if (j >= within_bits) output << " (bank_group)";
            output << '\n';
        }
    }
}

// Give each region a disjoint bank-code space. Codes are inferred labels,
// not controller bank numbers; equal local colors in different regions differ.
inline uint64_t bank_id(const std::vector<Region>& regions, uint64_t address) {
    uint64_t offset = 0, result = 0;
    bool matched = false;
    for (const auto& region : regions) {
        const uint64_t count = region.bank_count();
        if (offset > UINT64_MAX - count) throw std::runtime_error("bank-code space exceeds 64 bits");
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            result = offset + region.color(address);
        }
        offset += count;
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    return result;
}

inline bool has_bank_groups(const std::vector<Region>& regions) {
    for (const auto& region : regions)
        if (region.has_bank_groups()) return true;
    return false;
}

// Resolve a disjoint bank-group ID across regions. Returns false if the matching
// region has no bank-group functions; throws on unmatched or overlapping regions.
inline bool try_bank_group_id(const std::vector<Region>& regions, uint64_t address, uint64_t& out) {
    uint64_t offset = 0, result = 0;
    bool matched = false;
    bool has_bg = false;
    for (const auto& region : regions) {
        const uint64_t count = region.bank_group_count();
        if (offset > UINT64_MAX - count)
            throw std::runtime_error("bank-group code space exceeds 64 bits");
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            if (region.has_bank_groups()) {
                has_bg = true;
                result = offset + region.bank_group_color(address);
            }
        }
        offset += count;
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    if (!has_bg) return false;
    out = result;
    return true;
}

inline uint64_t bank_group_id(const std::vector<Region>& regions, uint64_t address) {
    uint64_t result = 0;
    if (!try_bank_group_id(regions, address, result))
        throw std::runtime_error("matching region has no bank-group functions");
    return result;
}

} // namespace drama
#endif
