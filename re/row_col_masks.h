#ifndef DRAMA_ROW_COL_MASKS_H
#define DRAMA_ROW_COL_MASKS_H

#include "bank_mapping.h"
#include <algorithm>
#include <cstdint>
#include <sstream>
#include <string>
#include <vector>

namespace drama {

struct RowColMasks {
    bool valid = false;
    bool bank_consistent = true;          // true iff every bank/selector mask is orthogonal to S_hit
    int top_bit = 0;                      // highest normalized address bit index considered
    size_t line_bits = 0;                 // log2(cache_line_size)
    size_t col_bits_count = 0;            // dim(S_hit) including byte-offset bits 0..line_bits-1
    size_t bank_bits_count = 0;           // dim(V_bank) including region selectors
    size_t row_bits_count = 0;            // dim(null(S_hit) / V_bank)
    uint64_t col_bit_mask = 0;            // canonical single-bit column mask (RREF low pivots of S_hit)
    uint64_t row_bit_mask = 0;            // union of single-bit row masks (high bits in null(S_hit) / V_bank)
    uint64_t bank_bit_mask = 0;           // remaining single-bit bank/selector pivots completing 0..top_bit
    std::vector<uint64_t> hit_basis;      // RREF basis of cache-line row-hit movements (above line_bits)
    std::vector<uint64_t> row_functions;  // basis of null(S_hit) / V_bank (weight-1 single bits when unhashed)
};

// Return highest set bit index (0..63), or -1 if x == 0.
inline int highest_bit_index(uint64_t x) {
    if (x == 0) return -1;
    return 63 - __builtin_clzll(x);
}

// Return ceil(log2(x)) for x > 0 (0 for x <= 1).
inline int ceil_log2_u64(uint64_t x) {
    if (x <= 1) return 0;
    return 64 - __builtin_clzll(x - 1);
}

// Compute the highest normalized address bit index for a region given installed RAM bytes.
inline int region_top_bit(const Region& reg, uint64_t phys_ram_bytes, uint64_t max_observed_norm = 0) {
    int top = highest_bit_index(max_observed_norm);
    for (uint64_t m : reg.functions) top = std::max(top, highest_bit_index(m));
    for (const auto& s : reg.selectors) top = std::max(top, highest_bit_index(s.mask));

    if (reg.last < UINT64_MAX && reg.addr_offset.valid_address(reg.last)) {
        const uint64_t adj = reg.addr_offset.apply(reg.last);
        if (!reg.interleave.enabled() || adj >= reg.interleave.offset) {
            top = std::max(top, highest_bit_index(reg.transform(reg.last)));
        }
    } else if (phys_ram_bytes > 0) {
        uint64_t norm_bytes = phys_ram_bytes;
        if (reg.interleave.enabled() && reg.interleave.ways > 1) {
            norm_bytes = (phys_ram_bytes + reg.interleave.ways - 1) / reg.interleave.ways;
        }
        if (norm_bytes > 1) {
            top = std::max(top, ceil_log2_u64(norm_bytes) - 1);
        }
    }
    return std::min(top, 62);
}

// Infer DRAM column, bank, and row bit masks from measured same-bank row-hit
// normalized differences `hit_diffs` (each = reg.transform(pa) ^ reg.transform(anchor_pa))
// and a known bank mapping `reg` (may be empty/default for standalone column-only mode).
inline RowColMasks infer_row_col_masks(const std::vector<uint64_t>& raw_hit_diffs,
                                       const Region& reg,
                                       size_t line_size,
                                       int top_bit) {
    RowColMasks out;
    if (line_size == 0 || (line_size & (line_size - 1)) != 0) return out;
    const size_t line_bits = static_cast<size_t>(__builtin_ctzll(line_size));
    out.line_bits = line_bits;

    // 1. Filter isolated timing-outlier hit differences: a genuine column bit
    //    varies across ~50% of row hits, whereas a stray false hit in another
    //    row sets a row bit in only a tiny fraction (<10%) of hits.
    std::vector<uint64_t> hit_diffs;
    hit_diffs.reserve(raw_hit_diffs.size());
    for (uint64_t d : raw_hit_diffs) {
        if (d != 0) hit_diffs.push_back(d);
    }
    if (hit_diffs.size() >= 8) {
        size_t bit_cnt[64] = {};
        for (uint64_t d : hit_diffs) {
            uint64_t x = d;
            while (x) {
                const int b = __builtin_ctzll(x);
                ++bit_cnt[b];
                x &= x - 1;
            }
        }
        uint64_t rare_mask = 0;
        for (int b = int(line_bits); b < 64; ++b) {
            if (bit_cnt[b] > 0 && bit_cnt[b] * 10 < hit_diffs.size()) {
                rare_mask |= (1ULL << b);
            }
        }
        if (rare_mask != 0) {
            std::vector<uint64_t> cleaned;
            cleaned.reserve(hit_diffs.size());
            for (uint64_t d : hit_diffs) {
                if ((d & rare_mask) == 0) cleaned.push_back(d);
            }
            if (cleaned.size() * 2 >= hit_diffs.size()) {
                hit_diffs.swap(cleaned);
            }
        }
    }

    int max_bit = std::max(top_bit, int(line_bits));
    for (uint64_t d : hit_diffs) max_bit = std::max(max_bit, highest_bit_index(d));
    for (uint64_t m : reg.functions) max_bit = std::max(max_bit, highest_bit_index(m));
    for (const auto& s : reg.selectors) max_bit = std::max(max_bit, highest_bit_index(s.mask));
    if (max_bit > 62) max_bit = 62;
    out.top_bit = max_bit;

    // 2. Build low-pivot RREF basis of S_hit = span({e_0..e_{line_bits-1}} U hit_diffs).
    //    Using lowest-set-bit pivots puts the canonical single-bit column positions
    //    at the lowest bits (e.g. bit 7 in e_7 ^ e_14, bits 8,9,12 in {8^9, 8^12, 8^13}).
    uint64_t rref[64] = {};
    for (size_t b = 0; b < line_bits; ++b) rref[b] = (1ULL << b);
    for (uint64_t v : hit_diffs) {
        // Clear sub-line bits (already spanned by e_0..e_{line_bits-1}).
        v &= ~((1ULL << line_bits) - 1);
        while (v) {
            const int p = __builtin_ctzll(v);
            if (rref[p]) {
                v ^= rref[p];
            } else {
                // Eliminate bit p from existing rows above/below and normalize v.
                for (int q = p + 1; q <= max_bit; ++q) {
                    if (rref[q] && ((v >> q) & 1ULL)) v ^= rref[q];
                }
                for (int q = 0; q < p; ++q) {
                    if (rref[q] && ((rref[q] >> p) & 1ULL)) rref[q] ^= v;
                }
                rref[p] = v;
                break;
            }
        }
    }

    uint64_t col_pivots = 0;
    for (int b = 0; b <= max_bit; ++b) {
        if (!rref[b]) continue;
        col_pivots |= (1ULL << b);
        ++out.col_bits_count;
        if (b >= int(line_bits)) out.hit_basis.push_back(rref[b]);
    }
    out.col_bit_mask = col_pivots;

    // 3. Compute exact orthogonal complement null(S_hit) over bits 0..max_bit.
    //    For every free column f (where rref[f] == 0), the nullspace vector w_f has
    //    bit f set plus bit p set for every pivot p whose RREF row contains bit f.
    std::vector<uint64_t> null_basis;
    for (int f = 0; f <= max_bit; ++f) {
        if (rref[f]) continue;
        uint64_t w = (1ULL << f);
        for (int p = 0; p < f; ++p) {
            if (rref[p] && ((rref[p] >> f) & 1ULL)) w |= (1ULL << p);
        }
        null_basis.push_back(w);
    }

    // Helper: GF(2) span insertion (high-bit pivot).
    auto add_to_basis = [](uint64_t basis[64], uint64_t v) -> bool {
        while (v) {
            const int b = highest_bit_index(v);
            if (basis[b]) {
                v ^= basis[b];
            } else {
                basis[b] = v;
                return true;
            }
        }
        return false;
    };
    auto in_null_hit = [&](uint64_t w) -> bool {
        for (int b = 0; b <= max_bit; ++b) {
            if (rref[b] && parity(w & rref[b])) return false;
        }
        return true;
    };

    // 4. Seed V_bank_row with V_bank = reg.functions U reg.selectors (if map provided).
    const uint64_t valid_bits = (max_bit == 63) ? UINT64_MAX : ((1ULL << (max_bit + 1)) - 1);
    uint64_t bank_row_basis[64] = {};
    std::vector<uint64_t> bank_masks;
    for (uint64_t m : reg.functions) bank_masks.push_back(m & valid_bits);
    for (const auto& s : reg.selectors) bank_masks.push_back(s.mask & valid_bits);

    for (uint64_t m : bank_masks) {
        if (m == 0) continue;
        if (!in_null_hit(m)) out.bank_consistent = false;
        if (add_to_basis(bank_row_basis, m)) ++out.bank_bits_count;
    }

    // 5. Complete V_bank to null(S_hit) to obtain V_row = null(S_hit) / V_bank.
    //    Pass A: prefer weight-1 single bits from highest bit down to line_bits
    //    (resolves bank-XOR pairs such as 14^19 by assigning the upper bit to row).
    if (!bank_masks.empty()) {
        for (int b = max_bit; b >= int(line_bits); --b) {
            const uint64_t bit = (1ULL << b);
            if (!in_null_hit(bit)) continue;
            if (add_to_basis(bank_row_basis, bit)) {
                out.row_functions.push_back(bit);
                out.row_bit_mask |= bit;
            }
        }
        // Pass B: fallback for any multi-bit hashed row functions not yet spanned.
        for (auto it = null_basis.rbegin(); it != null_basis.rend(); ++it) {
            if (add_to_basis(bank_row_basis, *it)) {
                out.row_functions.push_back(*it);
                if (__builtin_popcountll(*it) == 1) out.row_bit_mask |= *it;
            }
        }
        std::sort(out.row_functions.begin(), out.row_functions.end(), [](uint64_t a, uint64_t b) {
            const int ha = highest_bit_index(a), hb = highest_bit_index(b);
            return (ha != hb) ? (ha < hb) : (a < b);
        });
        out.row_bits_count = out.row_functions.size();

        // Remaining bits in 0..max_bit not in col_bit_mask or row_bit_mask are the
        // canonical bank/selector bit positions.
        out.bank_bit_mask = valid_bits & ~(out.col_bit_mask | out.row_bit_mask);
    }

    out.valid = (out.col_bits_count > line_bits);
    return out;
}

// Format a bitmask as compact ascending ranges, e.g. "0-5, 7, 14-18".
inline std::string format_bit_ranges(uint64_t mask) {
    if (mask == 0) return "none";
    std::ostringstream oss;
    bool first = true;
    int b = 0;
    while (b < 64) {
        if (!((mask >> b) & 1ULL)) { ++b; continue; }
        int end = b;
        while (end + 1 < 64 && ((mask >> (end + 1)) & 1ULL)) ++end;
        if (!first) oss << ", ";
        if (end == b) oss << b;
        else oss << b << "-" << end;
        first = false;
        b = end + 1;
    }
    return oss.str();
}

// Format a single XOR mask as "7^14" or "6".
inline std::string format_xor_mask(uint64_t mask) {
    std::ostringstream oss;
    bool first = true;
    for (int b = 0; b < 64; ++b) {
        if (!((mask >> b) & 1ULL)) continue;
        if (!first) oss << '^';
        oss << b;
        first = false;
    }
    return oss.str();
}

} // namespace drama

#endif
