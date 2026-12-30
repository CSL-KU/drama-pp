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

enum class InterleaveHash : unsigned {
    None = 0,
    AmdDf4Np2 = 1, // AMD DF4 NP2 hashed interleaving (3/5/6/10/12 channels, 1-socket)
};

struct Interleave {
    uint64_t ways = 1;
    unsigned shift = 0;
    uint64_t offset = 0;
    bool has_channel = false;
    uint64_t channel = 0;
    InterleaveHash hash_mode = InterleaveHash::None;
    unsigned hash_ctl = 0; // DF4 hash bits: bit0=64K, bit1=2M, bit2=1G
    bool raw_channel = false; // Compute channel_of() on raw PA before hole/offset subtraction (SAD-before-TAD).

    Interleave() = default;
    Interleave(uint64_t w, unsigned s, uint64_t off = 0, bool hc = false, uint64_t ch = 0,
               InterleaveHash hm = InterleaveHash::None, unsigned hctl = 0, bool rc = false)
        : ways(w), shift(s), offset(off), has_channel(hc), channel(ch),
          hash_mode(hm), hash_ctl(hctl), raw_channel(rc) {}

    bool enabled() const { return ways > 1; }
    bool is_df4_np2() const { return hash_mode == InterleaveHash::AmdDf4Np2; }

    static bool valid_df4_np2_ways(uint64_t w) {
        return w == 3 || w == 5 || w == 6 || w == 10 || w == 12;
    }

    uint64_t df4_mod_value() const { return (ways % 5 == 0) ? 5ULL : 3ULL; }

    unsigned df4_group_bits() const {
        const uint64_t g = ways / df4_mod_value();
        return (g >= 4) ? 2u : (g >= 2 ? 1u : 0u);
    }

    static uint64_t df4_pa8_mask(unsigned ctl) {
        return (1ULL << 8) | (1ULL << 14) |
               ((ctl & 1u) ? (1ULL << 16) : 0ULL) |
               ((ctl & 2u) ? (1ULL << 21) : 0ULL) |
               ((ctl & 4u) ? (1ULL << 30) : 0ULL);
    }

    static uint64_t df4_pa13_mask(unsigned ctl) {
        return (1ULL << 13) |
               ((ctl & 1u) ? (1ULL << 18) : 0ULL) |
               ((ctl & 2u) ? (1ULL << 23) : 0ULL) |
               ((ctl & 4u) ? (1ULL << 32) : 0ULL);
    }

    static uint64_t df4_pa12_mask(unsigned ctl) {
        return (1ULL << 12) |
               ((ctl & 1u) ? (1ULL << 17) : 0ULL) |
               ((ctl & 2u) ? (1ULL << 22) : 0ULL) |
               ((ctl & 4u) ? (1ULL << 31) : 0ULL);
    }

    uint64_t channel_of(uint64_t address) const {
        if (!enabled()) return 0;
        const uint64_t adjusted = address - offset;
        if (is_df4_np2()) {
            const uint64_t mod = df4_mod_value();
            const unsigned h8 = parity(adjusted & df4_pa8_mask(hash_ctl));
            const uint64_t group_offset = ((adjusted >> 14) + h8) % mod;
            const unsigned gb = df4_group_bits();
            uint64_t group = 0;
            if (gb == 1) {
                group = parity(adjusted & df4_pa13_mask(hash_ctl));
            } else if (gb == 2) {
                const uint64_t g1 = parity(adjusted & df4_pa13_mask(hash_ctl));
                const uint64_t g0 = parity(adjusted & df4_pa12_mask(hash_ctl));
                group = (g1 << 1) | g0;
            }
            return group * mod + group_offset;
        }
        return (adjusted >> shift) % ways;
    }

    uint64_t transform(uint64_t address) const {
        if (!enabled()) return address;
        const uint64_t adjusted = address - offset;
        if (is_df4_np2()) {
            const uint64_t mod = df4_mod_value();
            const unsigned h8 = parity(adjusted & df4_pa8_mask(hash_ctl));
            const unsigned gb = df4_group_bits();
            const unsigned mid_bits = 5u - gb;
            const unsigned h8_pos = 13u - gb;
            const uint64_t q = (adjusted >> 14) / mod;
            const uint64_t mid = (adjusted >> 9) & ((1ULL << mid_bits) - 1);
            return (q << (h8_pos + 1)) | (uint64_t(h8) << h8_pos) | (mid << 8) | (adjusted & 0xffULL);
        }
        const uint64_t low_mask = shift ? ((1ULL << shift) - 1) : 0;
        return (((adjusted >> shift) / ways) << shift) | (adjusted & low_mask);
    }
};

struct AddressOffset {
    uint64_t subtract = 0;  // Bytes subtracted (0 = disabled).
    uint64_t threshold = 0; // 0 = unconditional (offset); >0 = subtract when address >= threshold (hole).

    AddressOffset() = default;
    AddressOffset(uint64_t sub, uint64_t thresh = 0) : subtract(sub), threshold(thresh) {}

    bool enabled() const { return subtract > 0; }
    bool is_hole() const { return subtract > 0 && threshold > 0; }
    uint64_t hole_first() const { return threshold - subtract; }
    uint64_t hole_last() const { return threshold - 1; }

    bool valid_address(uint64_t address) const {
        if (!enabled()) return true;
        if (threshold == 0) return address >= subtract;
        return address < hole_first() || address >= threshold;
    }

    uint64_t apply(uint64_t address) const {
        if (!enabled()) return address;
        if (threshold == 0) return address - subtract;
        return address >= threshold ? (address - subtract) : address;
    }
};

struct Region {
    uint64_t first = 0;
    uint64_t last = UINT64_MAX; // Inclusive physical addresses, never allocation offsets.
    AddressOffset addr_offset;
    Interleave interleave;
    std::vector<Selector> selectors;
    std::vector<uint64_t> functions;
    // Nested DRAM hierarchy counts (each is the number of trailing functions in
    // `functions` belonging to that level and above, or 0 when undetected):
    //   0 <= channel_bits <= subchannel_bits <= rank_bits <= bank_group_bits < functions.size()
    // Ordering of `functions` (low bit to high bit):
    //   [bank-within-BG..., BG-within-rank..., rank-within-subchannel..., subchannel-within-channel..., channel...]
    size_t bank_group_bits = 0;
    size_t rank_bits = 0;
    size_t subchannel_bits = 0;
    size_t channel_bits = 0;
    // Optional physical bank-ID alias to an earlier region (e.g., Intel Flex Memory
    // where one channel spans dual-channel and single-channel regions under different
    // XOR addressing regimes). When enabled, global bank/hierarchy IDs reuse
    // `alias_region`'s base offset and local codes are XORed with `alias_xor`.
    bool has_alias = false;
    size_t alias_region = 0;
    uint64_t alias_xor = 0;

    uint64_t transform(uint64_t address) const {
        return interleave.transform(addr_offset.apply(address));
    }

    uint64_t interleave_channel(uint64_t address) const {
        return interleave.channel_of(interleave.raw_channel ? address : addr_offset.apply(address));
    }

    bool contains(uint64_t address) const {
        if (address < first || address > last) return false;
        if (!addr_offset.valid_address(address)) return false;
        const uint64_t adjusted = addr_offset.apply(address);
        if (interleave.enabled()) {
            if (adjusted < interleave.offset) return false;
            if (interleave.raw_channel && address < interleave.offset) return false;
            if (interleave.has_channel && interleave_channel(address) != interleave.channel)
                return false;
        }
        const uint64_t target = interleave.transform(adjusted);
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
        const uint64_t adjusted = addr_offset.apply(address);
        const uint64_t target = interleave.transform(adjusted);
        uint64_t result = 0;
        for (size_t i = 0; i < functions.size(); ++i)
            result |= uint64_t(parity(target & functions[i])) << i;
        if (has_alias) result ^= alias_xor;
        if (interleave.enabled() && !interleave.has_channel)
            result += interleave_channel(address) * (1ULL << functions.size());
        return result;
    }

    uint64_t suffix_count(size_t bits, const char* label) const {
        const uint64_t local = 1ULL << bits;
        if (interleave.enabled() && !interleave.has_channel) {
            if (local > UINT64_MAX / interleave.ways)
                throw std::runtime_error(std::string(label) + " code space exceeds 64 bits");
            return interleave.ways * local;
        }
        return local;
    }

    uint64_t suffix_color(uint64_t address, size_t bits) const {
        const size_t shift = functions.size() - bits;
        const uint64_t adjusted = addr_offset.apply(address);
        const uint64_t target = interleave.transform(adjusted);
        uint64_t result = 0;
        for (size_t i = 0; i < bits; ++i)
            result |= uint64_t(parity(target & functions[shift + i])) << i;
        if (has_alias) result ^= (alias_xor >> shift);
        if (interleave.enabled() && !interleave.has_channel)
            result += interleave_channel(address) * (1ULL << bits);
        return result;
    }

    bool has_bank_groups() const {
        return bank_group_bits > 0 && bank_group_bits < functions.size();
    }

    uint64_t bank_group_count() const {
        return has_bank_groups() ? suffix_count(bank_group_bits, "bank-group") : 0;
    }

    uint64_t bank_group_color(uint64_t address) const {
        if (!has_bank_groups())
            throw std::runtime_error("region has no bank-group functions");
        return suffix_color(address, bank_group_bits);
    }

    bool has_ranks() const {
        return rank_bits > 0 && rank_bits < functions.size();
    }

    uint64_t rank_count() const {
        return has_ranks() ? suffix_count(rank_bits, "rank") : 0;
    }

    uint64_t rank_color(uint64_t address) const {
        if (!has_ranks())
            throw std::runtime_error("region has no rank functions");
        return suffix_color(address, rank_bits);
    }

    bool has_subchannels() const {
        return subchannel_bits > 0 && subchannel_bits < functions.size();
    }

    uint64_t subchannel_count() const {
        return has_subchannels() ? suffix_count(subchannel_bits, "subchannel") : 0;
    }

    uint64_t subchannel_color(uint64_t address) const {
        if (!has_subchannels())
            throw std::runtime_error("region has no subchannel functions");
        return suffix_color(address, subchannel_bits);
    }

    bool has_channels() const {
        return (channel_bits > 0 && channel_bits < functions.size()) ||
               (interleave.enabled() && !interleave.has_channel);
    }

    uint64_t channel_count() const {
        if (!has_channels()) return 0;
        return suffix_count(channel_bits, "channel");
    }

    uint64_t channel_color(uint64_t address) const {
        if (!has_channels())
            throw std::runtime_error("region has no channel functions");
        return suffix_color(address, channel_bits);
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

inline bool starts_with(const std::string& text, const char* prefix) {
    const size_t len = std::char_traits<char>::length(prefix);
    return text.size() >= len && text.compare(0, len, prefix) == 0;
}

inline std::vector<Region> read_map(std::istream& input) {
    enum class Tier { None = 0, Bank = 1, BankGroup = 2, Rank = 3, Subchannel = 4, Channel = 5 };
    struct TierCounts {
        size_t bg = 0;
        size_t rk = 0;
        size_t sc = 0;
        size_t ch = 0;
    };

    std::vector<Region> regions;
    std::vector<TierCounts> counts;
    Tier tier = Tier::None;
    bool saw_keyword_bg = false;
    bool sectioned = false;
    std::string raw_line;
    size_t line_number = 0;
    while (std::getline(input, raw_line)) {
        ++line_number;
        const std::string trimmed_raw = trim(raw_line);
        if (!trimmed_raw.empty() && trimmed_raw[0] == '#') {
            const std::string comment = trim(trimmed_raw.substr(1));
            Tier next_tier = Tier::None;
            if (starts_with(comment, "Bank-within-")) next_tier = Tier::Bank;
            else if (starts_with(comment, "BG-within-") || starts_with(comment, "Bank-group"))
                next_tier = Tier::BankGroup;
            else if (starts_with(comment, "Rank")) next_tier = Tier::Rank;
            else if (starts_with(comment, "Subchannel")) next_tier = Tier::Subchannel;
            else if (starts_with(comment, "Channel")) next_tier = Tier::Channel;
            if (next_tier != Tier::None) {
                if (int(next_tier) < int(tier))
                    throw std::runtime_error("map line " + std::to_string(line_number) +
                                             ": hierarchy section out of order");
                tier = next_tier;
            }
            continue;
        }
        const std::string line = trim(raw_line.substr(0, raw_line.find('#')));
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
                counts.push_back(TierCounts{});
                tier = Tier::None;
                saw_keyword_bg = false;
                sectioned = true;
            } else {
                if (regions.empty()) {
                    regions.push_back(Region());
                    counts.push_back(TierCounts{});
                }
                std::istringstream tokens(line);
                std::string keyword;
                tokens >> keyword;
                if (keyword == "offset") {
                    if (!sectioned || !regions.back().functions.empty() || !regions.back().selectors.empty() ||
                        regions.back().interleave.enabled() || regions.back().addr_offset.enabled())
                        throw std::runtime_error("offset must follow a region header and precede interleave/selectors/functions");
                    std::string sub_tok, extra;
                    if (!(tokens >> sub_tok) || (tokens >> extra))
                        throw std::runtime_error("offset requires a single byte offset");
                    const uint64_t sub = number(sub_tok);
                    if (sub == 0) throw std::runtime_error("offset must be non-zero");
                    if (sub > regions.back().last)
                        throw std::runtime_error("offset exceeds region end");
                    regions.back().addr_offset = AddressOffset(sub, 0);
                } else if (keyword == "hole") {
                    if (!sectioned || !regions.back().functions.empty() || !regions.back().selectors.empty() ||
                        regions.back().interleave.enabled() || regions.back().addr_offset.enabled())
                        throw std::runtime_error("hole must follow a region header and precede interleave/selectors/functions");
                    std::string range_tok, extra;
                    if (!(tokens >> range_tok) || (tokens >> extra))
                        throw std::runtime_error("hole requires START-END");
                    const Region h = range(range_tok, '-');
                    if (h.last == UINT64_MAX)
                        throw std::runtime_error("hole end must be less than 0xffffffffffffffff");
                    const uint64_t threshold = h.last + 1;
                    const uint64_t sub = (h.last - h.first) + 1;
                    regions.back().addr_offset = AddressOffset(sub, threshold);
                } else if (keyword == "interleave") {
                    if (!sectioned || !regions.back().functions.empty() || !regions.back().selectors.empty() ||
                        regions.back().interleave.enabled())
                        throw std::runtime_error("interleave must follow a region header and precede selectors/functions");
                    std::string ways_tok, shift_tok, offset_tok, mode_tok, ctl_tok, extra;
                    if (!(tokens >> ways_tok >> shift_tok))
                        throw std::runtime_error("interleave requires WAYS SHIFT [OFFSET [raw_ch | df4_hash CTL]]");
                    const uint64_t ways = number(ways_tok);
                    const uint64_t shift = number(shift_tok);
                    uint64_t offset = 0;
                    InterleaveHash hash_mode = InterleaveHash::None;
                    unsigned hash_ctl = 0;
                    bool raw_channel = false;
                    if (tokens >> offset_tok) {
                        offset = number(offset_tok);
                        if (tokens >> mode_tok) {
                            if (mode_tok == "raw_ch") {
                                if (tokens >> extra)
                                    throw std::runtime_error("unexpected token after raw_ch: " + extra);
                                raw_channel = true;
                            } else if (mode_tok == "df4_hash") {
                                if (!(tokens >> ctl_tok) || (tokens >> extra))
                                    throw std::runtime_error("df4_hash requires a single control mask");
                                const uint64_t ctl = number(ctl_tok);
                                if (ctl > 7)
                                    throw std::runtime_error("df4_hash control mask must be in 0..7");
                                hash_mode = InterleaveHash::AmdDf4Np2;
                                hash_ctl = unsigned(ctl);
                            } else {
                                throw std::runtime_error("unexpected token after interleave offset: " + mode_tok);
                            }
                        }
                    }
                    if (ways < 2) throw std::runtime_error("interleave ways must be at least 2");
                    if (shift > 63) throw std::runtime_error("interleave shift must be <= 63");
                    if (hash_mode == InterleaveHash::AmdDf4Np2) {
                        if (!Interleave::valid_df4_np2_ways(ways))
                            throw std::runtime_error("df4_hash requires ways in {3, 5, 6, 10, 12}");
                        if (shift != 14)
                            throw std::runtime_error("df4_hash requires interleave shift 14");
                    }
                    if (offset > regions.back().last)
                        throw std::runtime_error("interleave offset exceeds region end");
                    regions.back().interleave.ways = ways;
                    regions.back().interleave.shift = unsigned(shift);
                    regions.back().interleave.offset = offset;
                    regions.back().interleave.hash_mode = hash_mode;
                    regions.back().interleave.hash_ctl = hash_ctl;
                    regions.back().interleave.raw_channel = raw_channel;
                } else if (keyword == "alias") {
                    if (!sectioned || regions.back().has_alias || !regions.back().functions.empty())
                        throw std::runtime_error("alias must follow a region header and precede functions");
                    std::string target_tok, xor_tok, extra;
                    if (!(tokens >> target_tok))
                        throw std::runtime_error("alias requires a target region index");
                    const uint64_t target_idx = number(target_tok);
                    uint64_t xor_bias = 0;
                    if (tokens >> xor_tok) {
                        xor_bias = number(xor_tok);
                        if (tokens >> extra)
                            throw std::runtime_error("unexpected token after alias bias: " + extra);
                    }
                    if (target_idx + 1 >= regions.size())
                        throw std::runtime_error("alias target must reference an earlier region");
                    regions.back().has_alias = true;
                    regions.back().alias_region = size_t(target_idx);
                    regions.back().alias_xor = xor_bias;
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
                    if (int(tier) > int(Tier::BankGroup))
                        throw std::runtime_error("bank_group functions must precede higher hierarchy tiers");
                    regions.back().functions.push_back(read_mask(tokens));
                    ++counts.back().bg;
                    tier = Tier::BankGroup;
                    saw_keyword_bg = true;
                    if (regions.back().functions.size() > 63)
                        throw std::runtime_error("at most 63 output functions are supported per region");
                } else {
                    if (saw_keyword_bg && tier == Tier::BankGroup)
                        throw std::runtime_error("bank functions must precede bank_group functions");
                    std::istringstream bits(line);
                    regions.back().functions.push_back(read_mask(bits));
                    if (tier == Tier::BankGroup) ++counts.back().bg;
                    else if (tier == Tier::Rank) ++counts.back().rk;
                    else if (tier == Tier::Subchannel) ++counts.back().sc;
                    else if (tier == Tier::Channel) ++counts.back().ch;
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
    for (size_t i = 0; i < regions.size(); ++i) {
        auto& region = regions[i];
        const auto& c = counts[i];
        if (region.functions.empty()) throw std::runtime_error("region has no bank functions");
        region.channel_bits = c.ch;
        region.subchannel_bits = c.sc ? (c.sc + c.ch) : 0;
        region.rank_bits = c.rk ? (c.rk + c.sc + c.ch) : 0;
        region.bank_group_bits = c.bg ? (c.bg + c.rk + c.sc + c.ch) : 0;
        if (region.bank_group_bits >= region.functions.size() ||
            region.rank_bits >= region.functions.size() ||
            region.subchannel_bits >= region.functions.size() ||
            region.channel_bits >= region.functions.size())
            throw std::runtime_error("region has no lower-level bank functions");
        if (region.has_alias) {
            if (region.alias_region >= i)
                throw std::runtime_error("alias target must reference an earlier region");
            if (regions[region.alias_region].has_alias)
                throw std::runtime_error("alias target cannot itself be an alias");
            if (regions[region.alias_region].bank_count() != region.bank_count())
                throw std::runtime_error("alias region bank count must match target region");
            if (region.alias_xor >= (1ULL << region.functions.size()))
                throw std::runtime_error("alias bias exceeds local bank-code width");
        }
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
    output << '\n';
}

inline void write_tier_header(std::ostream& output, const char* label, size_t count) {
    output << "# " << label << " (" << count << (count == 1 ? " bit)\n" : " bits)\n");
}

inline void write_map(std::ostream& output, const std::vector<Region>& regions, bool sectioned) {
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        if (sectioned) {
            if (i) output << '\n';
            output << "[0x" << std::hex << region.first << "-0x" << region.last << "]\n" << std::dec;
            if (region.addr_offset.is_hole()) {
                output << "hole 0x" << std::hex << region.addr_offset.hole_first()
                       << "-0x" << region.addr_offset.hole_last() << std::dec << '\n';
            } else if (region.addr_offset.enabled()) {
                output << "offset 0x" << std::hex << region.addr_offset.subtract << std::dec << '\n';
            }
            if (region.interleave.enabled()) {
                output << "interleave " << region.interleave.ways << ' '
                       << region.interleave.shift << " 0x" << std::hex
                       << region.interleave.offset << std::dec;
                if (region.interleave.is_df4_np2()) {
                    output << " df4_hash 0x" << std::hex << region.interleave.hash_ctl << std::dec;
                } else if (region.interleave.raw_channel) {
                    output << " raw_ch";
                }
                output << '\n';
                if (region.interleave.has_channel)
                    output << "channel " << region.interleave.channel << '\n';
            }
            if (region.has_alias) {
                output << "alias " << region.alias_region;
                if (region.alias_xor != 0)
                    output << " 0x" << std::hex << region.alias_xor << std::dec;
                output << '\n';
            }
            for (const auto& selector : region.selectors) {
                output << "selector " << selector.value << ' ';
                write_mask(output, selector.mask);
            }
        }
        const size_t m = region.functions.size();
        const size_t bg = region.bank_group_bits;
        const size_t rk = region.rank_bits;
        const size_t sc = region.subchannel_bits;
        const size_t ch = region.channel_bits;
        if (bg == 0 && rk == 0 && sc == 0 && ch == 0) {
            for (auto function : region.functions) write_mask(output, function);
            continue;
        }
        if (bg >= m || rk >= m || sc >= m || ch >= m ||
            (bg && rk && rk >= bg) || (bg && sc && sc >= bg) || (bg && ch && ch >= bg) ||
            (rk && sc && sc >= rk) || (rk && ch && ch >= rk) ||
            (sc && ch && ch >= sc))
            throw std::runtime_error("invalid nested hierarchy bit counts in region");

        struct TierInfo {
            size_t pos;
            const char* within_suffix; // used by child tier: "<Child>-within-<within_suffix>"
            const char* child_prefix;  // used when this tier has a parent: "<child_prefix>-within-<Parent>"
            const char* top_label;     // used when this tier is the coarsest tier
        };
        std::vector<TierInfo> upper;
        if (bg) upper.push_back({m - bg, "BG", "BG", "Bank-group"});
        if (rk) upper.push_back({m - rk, "rank", "Rank", "Rank"});
        if (sc) upper.push_back({m - sc, "subchannel", "Subchannel", "Subchannel"});
        if (ch) upper.push_back({m - ch, "channel", "Channel", "Channel / memory controller"});

        struct Section { std::string label; size_t start; size_t end; };
        std::vector<Section> sections;
        sections.push_back({std::string("Bank-within-") + upper[0].within_suffix, 0, upper[0].pos});
        for (size_t u = 0; u < upper.size(); ++u) {
            const size_t start = upper[u].pos;
            const size_t end = (u + 1 < upper.size()) ? upper[u + 1].pos : m;
            std::string label = (u + 1 < upper.size())
                                    ? (std::string(upper[u].child_prefix) + "-within-" + upper[u + 1].within_suffix)
                                    : std::string(upper[u].top_label);
            sections.push_back({std::move(label), start, end});
        }

        for (size_t s = 0; s < sections.size(); ++s) {
            if (s) output << '\n';
            write_tier_header(output, sections[s].label.c_str(), sections[s].end - sections[s].start);
            for (size_t j = sections[s].start; j < sections[s].end; ++j)
                write_mask(output, region.functions[j]);
        }
    }
}

inline std::vector<uint64_t> region_bank_offsets(const std::vector<Region>& regions) {
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t next = 0;
    for (size_t i = 0; i < regions.size(); ++i) {
        if (regions[i].has_alias) {
            if (regions[i].alias_region >= i)
                throw std::runtime_error("invalid alias region index");
            offsets[i] = offsets[regions[i].alias_region];
        } else {
            offsets[i] = next;
            const uint64_t count = regions[i].bank_count();
            if (next > UINT64_MAX - count)
                throw std::runtime_error("bank-code space exceeds 64 bits");
            next += count;
        }
    }
    return offsets;
}

inline uint64_t total_bank_count(const std::vector<Region>& regions) {
    uint64_t total = 0;
    for (const auto& region : regions) {
        if (region.has_alias) continue;
        const uint64_t count = region.bank_count();
        if (total > UINT64_MAX - count)
            throw std::runtime_error("bank-code space exceeds 64 bits");
        total += count;
    }
    return total;
}

// Give each non-aliased region a disjoint bank-code space; aliased regions
// reuse their target region's base offset to unify spanning physical banks.
inline uint64_t bank_id(const std::vector<Region>& regions, uint64_t address) {
    const auto offsets = region_bank_offsets(regions);
    uint64_t result = 0;
    bool matched = false;
    for (size_t i = 0; i < regions.size(); ++i) {
        if (regions[i].contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            result = offsets[i] + regions[i].color(address);
        }
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    return result;
}

inline bool has_bank_groups(const std::vector<Region>& regions) {
    for (const auto& region : regions)
        if (region.has_bank_groups()) return true;
    return false;
}

inline bool has_ranks(const std::vector<Region>& regions) {
    for (const auto& region : regions)
        if (region.has_ranks()) return true;
    return false;
}

inline bool has_subchannels(const std::vector<Region>& regions) {
    for (const auto& region : regions)
        if (region.has_subchannels()) return true;
    return false;
}

inline bool has_channels(const std::vector<Region>& regions) {
    for (const auto& region : regions)
        if (region.has_channels()) return true;
    return false;
}

// Resolve a disjoint bank-group ID across regions (unifying aliased regions
// when both share the same bank-group count). Returns false if the matching
// region has no bank-group functions; throws on unmatched or overlapping regions.
inline bool try_bank_group_id(const std::vector<Region>& regions, uint64_t address, uint64_t& out) {
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t next = 0;
    uint64_t result = 0;
    bool matched = false;
    bool has_bg = false;
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        const uint64_t count = region.bank_group_count();
        if (region.has_alias && region.alias_region < i &&
            count > 0 && regions[region.alias_region].bank_group_count() == count) {
            offsets[i] = offsets[region.alias_region];
        } else {
            offsets[i] = next;
            if (next > UINT64_MAX - count)
                throw std::runtime_error("bank-group code space exceeds 64 bits");
            next += count;
        }
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            if (region.has_bank_groups()) {
                has_bg = true;
                result = offsets[i] + region.bank_group_color(address);
            }
        }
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

inline bool try_rank_id(const std::vector<Region>& regions, uint64_t address, uint64_t& out) {
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t next = 0;
    uint64_t result = 0;
    bool matched = false;
    bool has_rk = false;
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        const uint64_t count = region.rank_count();
        if (region.has_alias && region.alias_region < i &&
            count > 0 && regions[region.alias_region].rank_count() == count) {
            offsets[i] = offsets[region.alias_region];
        } else {
            offsets[i] = next;
            if (next > UINT64_MAX - count)
                throw std::runtime_error("rank code space exceeds 64 bits");
            next += count;
        }
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            if (region.has_ranks()) {
                has_rk = true;
                result = offsets[i] + region.rank_color(address);
            }
        }
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    if (!has_rk) return false;
    out = result;
    return true;
}

inline uint64_t rank_id(const std::vector<Region>& regions, uint64_t address) {
    uint64_t result = 0;
    if (!try_rank_id(regions, address, result))
        throw std::runtime_error("matching region has no rank functions");
    return result;
}

inline bool try_subchannel_id(const std::vector<Region>& regions, uint64_t address, uint64_t& out) {
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t next = 0;
    uint64_t result = 0;
    bool matched = false;
    bool has_sc = false;
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        const uint64_t count = region.subchannel_count();
        if (region.has_alias && region.alias_region < i &&
            count > 0 && regions[region.alias_region].subchannel_count() == count) {
            offsets[i] = offsets[region.alias_region];
        } else {
            offsets[i] = next;
            if (next > UINT64_MAX - count)
                throw std::runtime_error("subchannel code space exceeds 64 bits");
            next += count;
        }
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            if (region.has_subchannels()) {
                has_sc = true;
                result = offsets[i] + region.subchannel_color(address);
            }
        }
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    if (!has_sc) return false;
    out = result;
    return true;
}

inline uint64_t subchannel_id(const std::vector<Region>& regions, uint64_t address) {
    uint64_t result = 0;
    if (!try_subchannel_id(regions, address, result))
        throw std::runtime_error("matching region has no subchannel functions");
    return result;
}

inline bool try_channel_id(const std::vector<Region>& regions, uint64_t address, uint64_t& out) {
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t next = 0;
    uint64_t result = 0;
    bool matched = false;
    bool has_ch = false;
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto& region = regions[i];
        const uint64_t count = region.channel_count();
        if (region.has_alias && region.alias_region < i &&
            count > 0 && regions[region.alias_region].channel_count() == count) {
            offsets[i] = offsets[region.alias_region];
        } else {
            offsets[i] = next;
            if (next > UINT64_MAX - count)
                throw std::runtime_error("channel code space exceeds 64 bits");
            next += count;
        }
        if (region.contains(address)) {
            if (matched) throw std::runtime_error("physical address matches overlapping regions");
            matched = true;
            if (region.has_channels()) {
                has_ch = true;
                result = offsets[i] + region.channel_color(address);
            }
        }
    }
    if (!matched) throw std::runtime_error("physical address is outside the mapped regions");
    if (!has_ch) return false;
    out = result;
    return true;
}

inline uint64_t channel_id(const std::vector<Region>& regions, uint64_t address) {
    uint64_t result = 0;
    if (!try_channel_id(regions, address, result))
        throw std::runtime_error("matching region has no channel functions");
    return result;
}

} // namespace drama
#endif
