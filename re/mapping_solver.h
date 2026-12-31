#ifndef DRAMA_MAPPING_SOLVER_H
#define DRAMA_MAPPING_SOLVER_H

#include "bank_mapping.h"
#include <array>
#include <cmath>
#include <iomanip>
#include <map>
#include <set>
#include <utility>

namespace drama {

using BankSets = std::vector<std::vector<uint64_t>>;

// A packed incremental GF(2) basis; rows have their highest bit as pivot.
struct LinearBasis {
    std::array<uint64_t, 64> rows{};
    bool add(uint64_t row) {
        for (int bit = 63; bit >= 0; --bit) {
            if (!(row & (1ULL << bit))) continue;
            if (rows[bit]) row ^= rows[bit];
            else { rows[bit] = row; return true; }
        }
        return false;
    }

    std::vector<uint64_t> nullspace(uint64_t active) const {
        std::vector<uint64_t> result;
        for (int free = 0; free < 64; ++free) {
            if (!(active & (1ULL << free)) || rows[free]) continue;
            uint64_t mask = 1ULL << free;
            for (int pivot = 0; pivot < 64; ++pivot)
                if (rows[pivot] && parity(rows[pivot] & mask)) mask ^= 1ULL << pivot;
            result.push_back(mask);
        }
        return result;
    }
};

inline BankSets restrict_sets(const BankSets& sets, const Region& region) {
    BankSets result;
    for (const auto& set : sets) {
        std::vector<uint64_t> local;
        for (auto address : set)
            if (region.contains(address)) local.push_back(address);
        std::sort(local.begin(), local.end());
        local.erase(std::unique(local.begin(), local.end()), local.end());
        if (!local.empty()) result.push_back(std::move(local));
    }
    return result;
}

inline BankSets transform_sets(const BankSets& sets, const Interleave& interleave) {
    if (!interleave.enabled()) return sets;
    BankSets result;
    result.reserve(sets.size());
    for (const auto& set : sets) {
        std::vector<uint64_t> local;
        local.reserve(set.size());
        for (auto address : set) local.push_back(interleave.transform(address));
        result.push_back(std::move(local));
    }
    return result;
}

inline BankSets transform_sets(const BankSets& sets, const AddressOffset& addr_offset) {
    if (!addr_offset.enabled()) return sets;
    BankSets result;
    result.reserve(sets.size());
    for (const auto& set : sets) {
        std::vector<uint64_t> local;
        local.reserve(set.size());
        for (auto address : set) local.push_back(addr_offset.apply(address));
        result.push_back(std::move(local));
    }
    return result;
}

inline BankSets transform_sets(const BankSets& sets, const Region& region) {
    if (!region.addr_offset.enabled() && !region.interleave.enabled()) return sets;
    BankSets result;
    result.reserve(sets.size());
    for (const auto& set : sets) {
        std::vector<uint64_t> local;
        local.reserve(set.size());
        for (auto address : set) local.push_back(region.transform(address));
        result.push_back(std::move(local));
    }
    return result;
}

inline uint64_t eval_masks(uint64_t address, const std::vector<uint64_t>& masks) {
    uint64_t code = 0;
    for (size_t i = 0; i < masks.size(); ++i)
        code |= uint64_t(parity(address & masks[i])) << i;
    return code;
}

struct Fit {
    size_t banks = 0;
    size_t samples = 0;
    size_t collisions = 0;
    size_t equations = 0;
    bool supported = false;
    std::vector<uint64_t> basis;
    bool valid() const { return supported && collisions == 0; }
};

inline Fit fit_grouped_exact(const BankSets& sets, const std::vector<size_t>& groups,
                             size_t num_groups, int low, int high, size_t min_samples) {
    Fit result;
    result.banks = sets.size();
    if (sets.size() < 2) return result;
    uint64_t variation = 0;
    const uint64_t reference = sets.front().front();
    for (const auto& set : sets) {
        result.samples += set.size();
        for (auto address : set) variation |= address ^ reference;
    }
    const uint64_t window = (UINT64_MAX << low) & (UINT64_MAX >> (63 - high));
    const uint64_t active = variation & window;
    LinearBasis equations;
    for (const auto& set : sets)
        for (size_t i = 1; i < set.size(); ++i)
            if ((set[i] ^ set.front()) & active) {
                equations.add((set[i] ^ set.front()) & active);
                ++result.equations;
            }
    result.basis = equations.nullspace(active);

    std::vector<std::set<uint64_t>> group_codes(num_groups);
    std::vector<size_t> group_counts(num_groups, 0);
    for (size_t i = 0; i < sets.size(); ++i) {
        const size_t g = groups[i];
        ++group_counts[g];
        group_codes[g].insert(eval_masks(sets[i].front(), result.basis));
    }
    for (size_t g = 0; g < num_groups; ++g)
        result.collisions += group_counts[g] - group_codes[g].size();

    // A physical bank may have only one address in a small range. Such a
    // fragment supplies no equations, but its representative still has to get
    // a distinct bank code. Judge evidence across the region, not per fragment.
    result.supported = result.equations >= std::max(min_samples, size_t(__builtin_popcountll(active)));
    return result;
}

inline Fit fit(const BankSets& sets, int low, int high, size_t min_samples) {
    const std::vector<size_t> groups(sets.size(), 0);
    return fit_grouped_exact(sets, groups, 1, low, high, min_samples);
}

// Prefer short XORs, discarding constants and dependent output functions by
// their behavior on bank representatives (rather than by mask containment).
inline std::vector<uint64_t> compact_grouped(const BankSets& sets, const std::vector<size_t>& groups,
                                             size_t num_groups, const Fit& fitted) {
    std::vector<uint64_t> candidates = fitted.basis;
    if (candidates.size() <= 16) {
        const size_t count = size_t(1) << candidates.size();
        std::vector<uint64_t> combinations(count, 0);
        for (size_t i = 1; i < count; ++i)
            combinations[i] = combinations[i & (i - 1)] ^ candidates[__builtin_ctzll(i)];
        candidates.assign(combinations.begin() + 1, combinations.end());
    }
    std::sort(candidates.begin(), candidates.end(), [](uint64_t a, uint64_t b) {
        const int wa = __builtin_popcountll(a), wb = __builtin_popcountll(b);
        return wa == wb ? a < b : wa < wb;
    });

    std::vector<uint64_t> codes(sets.size(), 0), selected;
    auto count_distinct = [&](const std::vector<uint64_t>& cur_codes) {
        std::vector<std::set<uint64_t>> by_group(num_groups);
        for (size_t i = 0; i < sets.size(); ++i) by_group[groups[i]].insert(cur_codes[i]);
        size_t total = 0;
        for (size_t g = 0; g < num_groups; ++g) total += by_group[g].size();
        return total;
    };

    size_t distinct = count_distinct(codes);
    if (distinct == sets.size()) return selected;
    for (auto mask : candidates) {
        std::vector<uint64_t> trial(sets.size());
        for (size_t i = 0; i < sets.size(); ++i)
            trial[i] = codes[i] | (uint64_t(parity(sets[i].front() & mask)) << selected.size());
        const size_t next_distinct = count_distinct(trial);
        if (next_distinct == distinct) continue;
        codes.swap(trial);
        selected.push_back(mask);
        distinct = next_distinct;
        if (distinct == sets.size()) break;
    }
    if (distinct != sets.size()) throw std::runtime_error("cannot distinguish all banks in region");
    return selected;
}

inline std::vector<uint64_t> compact(const BankSets& sets, const Fit& fitted) {
    const std::vector<size_t> groups(sets.size(), 0);
    return compact_grouped(sets, groups, 1, fitted);
}

struct SolverOptions {
    int low = 5;
    int high = 40;
    bool automatic = false;
    size_t min_samples = 8;
    unsigned max_depth = 8;
    size_t max_regions = 16;
    size_t max_nodes = 256;
    double max_outlier_rate = 0.0; // 0.0 = strict exact verification
};

inline uint64_t splitmix64(uint64_t& state) {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

struct RobustEval {
    bool ok = false;
    size_t mismatches = 0;
    size_t collisions = 0;
    std::vector<uint64_t> dominant;
};

inline RobustEval evaluate_grouped(const BankSets& sets, const std::vector<size_t>& groups,
                                   size_t num_groups, const std::vector<uint64_t>& masks,
                                   double max_outlier_rate) {
    RobustEval ev;
    ev.dominant.resize(sets.size(), 0);
    size_t total_samples = 0;
    for (const auto& s : sets) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * max_outlier_rate);

    std::vector<std::set<uint64_t>> group_codes(num_groups);
    std::vector<size_t> group_counts(num_groups, 0);
    for (size_t i = 0; i < sets.size(); ++i) {
        std::map<uint64_t, size_t> freq;
        for (auto a : sets[i]) ++freq[eval_masks(a, masks)];
        uint64_t best_code = 0;
        size_t best_cnt = 0;
        for (const auto& kv : freq) {
            if (kv.second > best_cnt) {
                best_cnt = kv.second;
                best_code = kv.first;
            }
        }
        if (best_cnt * 2 <= sets[i].size()) return ev; // require strict majority per bank
        ev.dominant[i] = best_code;
        ev.mismatches += sets[i].size() - best_cnt;
        if (ev.mismatches > max_allowed) return ev;
        ++group_counts[groups[i]];
        group_codes[groups[i]].insert(best_code);
    }
    for (size_t g = 0; g < num_groups; ++g)
        ev.collisions += group_counts[g] - group_codes[g].size();
    ev.ok = (ev.collisions == 0);
    return ev;
}

// Try exact GF(2) recovery; when max_outlier_rate > 0 and exact fails, use
// deterministic RANSAC over same-bank pairs followed by exact refitting on inliers.
inline bool fit_and_compact_grouped(const BankSets& sets, const std::vector<size_t>& groups,
                                    size_t num_groups, const SolverOptions& options,
                                    std::vector<uint64_t>& out_functions) {
    if (sets.size() < 2) return false;
    const Fit exact = fit_grouped_exact(sets, groups, num_groups, options.low, options.high, options.min_samples);
    if (exact.valid()) {
        out_functions = compact_grouped(sets, groups, num_groups, exact);
        return true;
    }
    if (options.max_outlier_rate <= 0.0 || !exact.supported) return false;

    uint64_t variation = 0;
    const uint64_t reference = sets.front().front();
    std::vector<size_t> multi_banks;
    for (size_t i = 0; i < sets.size(); ++i) {
        if (sets[i].size() >= 2) multi_banks.push_back(i);
        for (auto a : sets[i]) variation |= a ^ reference;
    }
    if (multi_banks.empty()) return false;
    const uint64_t window = (UINT64_MAX << options.low) & (UINT64_MAX >> (63 - options.high));
    const uint64_t active = variation & window;
    const size_t n_active = size_t(__builtin_popcountll(active));
    const size_t pair_budget = std::max(options.min_samples, n_active) + 12;

    uint64_t rng = 0x243f6a8885a308d3ULL ^ uint64_t(sets.size()) ^ (uint64_t(num_groups) << 16);
    for (int trial = 0; trial < 64; ++trial) {
        LinearBasis eq;
        for (size_t p = 0; p < pair_budget; ++p) {
            const size_t b = multi_banks[splitmix64(rng) % multi_banks.size()];
            const auto& bank = sets[b];
            const size_t i0 = splitmix64(rng) % bank.size();
            size_t i1 = splitmix64(rng) % (bank.size() - 1);
            if (i1 >= i0) ++i1;
            const uint64_t diff = (bank[i0] ^ bank[i1]) & active;
            if (diff) eq.add(diff);
        }
        const auto basis = eq.nullspace(active);
        if (basis.empty() || basis.size() > 20) continue;
        const RobustEval ev = evaluate_grouped(sets, groups, num_groups, basis, options.max_outlier_rate);
        if (!ev.ok) continue;

        // Refit strictly on inliers so every kept equation is verified.
        BankSets inliers(sets.size());
        for (size_t i = 0; i < sets.size(); ++i) {
            for (auto a : sets[i])
                if (eval_masks(a, basis) == ev.dominant[i]) inliers[i].push_back(a);
            if (inliers[i].empty()) return false;
        }
        const Fit refit = fit_grouped_exact(inliers, groups, num_groups, options.low, options.high, options.min_samples);
        if (!refit.valid()) continue;
        const auto selected = compact_grouped(inliers, groups, num_groups, refit);
        const RobustEval final_ev = evaluate_grouped(sets, groups, num_groups, selected, options.max_outlier_rate);
        if (!final_ev.ok) continue;
        out_functions = selected;
        return true;
    }
    return false;
}

struct InterleaveCandidate {
    uint64_t ways = 0;
    unsigned shift = 0;
    InterleaveHash hash_mode = InterleaveHash::None;
    unsigned hash_ctl = 0;
    AddressOffset hole; // optional PCI hole applied before interleave
    size_t channel_mismatches = 0;
    size_t distinct_channels = 0;
    std::vector<uint64_t> bank_residues; // dominant channel residue for each bank
};

// Detect PCI/MMIO hole candidates when observed addresses span an empty gap
// (e.g. below and above 4 GiB). Used by both try_address_offset() and
// detect_interleave() so N-way / DF4-hashed interleaving works across holes.
inline std::vector<AddressOffset> detect_hole_candidates(const BankSets& local) {
    std::vector<uint64_t> addresses;
    for (const auto& s : local)
        addresses.insert(addresses.end(), s.begin(), s.end());
    std::vector<AddressOffset> out;
    if (addresses.size() < 2) return out;
    std::sort(addresses.begin(), addresses.end());
    addresses.erase(std::unique(addresses.begin(), addresses.end()), addresses.end());
    if (addresses.size() < 2) return out;

    const uint64_t four_gib = uint64_t(1) << 32;
    struct Gap { uint64_t prev, next, span; };
    std::vector<Gap> gaps;
    const uint64_t min_gap = uint64_t(16) << 20;
    for (size_t i = 1; i < addresses.size(); ++i) {
        const uint64_t span = addresses[i] - addresses[i - 1];
        if (span >= min_gap) gaps.push_back(Gap{addresses[i - 1], addresses[i], span});
    }
    std::sort(gaps.begin(), gaps.end(), [&](const Gap& a, const Gap& b) {
        const bool a4 = (a.prev < four_gib && four_gib <= a.next);
        const bool b4 = (b.prev < four_gib && four_gib <= b.next);
        if (a4 != b4) return a4;
        return a.span > b.span;
    });

    std::set<std::pair<uint64_t, uint64_t>> seen;
    const size_t max_gaps = std::min(size_t(4), gaps.size());
    for (size_t gi = 0; gi < max_gaps; ++gi) {
        const uint64_t prev = gaps[gi].prev;
        const uint64_t next = gaps[gi].next;
        std::vector<uint64_t> thresholds;
        auto push_thresh = [&](uint64_t t) {
            if (t <= prev || t > next) return;
            if (std::find(thresholds.begin(), thresholds.end(), t) == thresholds.end())
                thresholds.push_back(t);
        };
        if (prev < four_gib && four_gib <= next) push_thresh(four_gib);
        const uint64_t diff = prev ^ next;
        if (diff) {
            const int bit = 63 - __builtin_clzll(diff);
            push_thresh(next & (UINT64_MAX << bit));
        }
        push_thresh(next & ~((uint64_t(1) << 28) - 1));

        for (uint64_t thresh : thresholds) {
            const uint64_t max_sub = thresh - prev - 1;
            const uint64_t step = (max_sub >= (uint64_t(64) << 20))
                                      ? (uint64_t(64) << 20)
                                      : (uint64_t(16) << 20);
            const uint64_t cap = std::min(max_sub, four_gib);
            std::vector<uint64_t> subs;
            for (uint64_t sub = step; sub <= cap; sub += step) subs.push_back(sub);
            for (unsigned b = 33; b <= 40; ++b) {
                const uint64_t sub = uint64_t(1) << b;
                if (sub > cap && sub <= max_sub) subs.push_back(sub);
            }
            std::stable_sort(subs.begin(), subs.end(), [](uint64_t a, uint64_t b) {
                const int ca = std::min(__builtin_ctzll(a), 31);
                const int cb = std::min(__builtin_ctzll(b), 31);
                return ca == cb ? a < b : ca > cb;
            });
            for (uint64_t sub : subs) {
                if (sub == 0 || sub > thresh) continue;
                if (seen.insert(std::make_pair(thresh, sub)).second)
                    out.push_back(AddressOffset(sub, thresh));
            }
        }
    }
    return out;
}

inline void detect_interleave_on_sets(const BankSets& sets, const AddressOffset& hole,
                                      const SolverOptions& options,
                                      std::vector<InterleaveCandidate>& result) {
    size_t total_samples = 0;
    for (const auto& s : sets) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * options.max_outlier_rate);

    // 1. Plain unhashed N-way modulo interleaving: ((PA >> shift) % ways).
    static const uint64_t kWays[] = {3, 6, 5, 7, 12};
    const int max_shift = std::min(options.high, 20);
    for (size_t wi = 0; wi < sizeof(kWays) / sizeof(kWays[0]); ++wi) {
        const uint64_t ways = kWays[wi];
        for (int shift = options.low; shift <= max_shift; ++shift) {
            size_t mismatches = 0;
            bool ok = true;
            std::set<uint64_t> seen_channels;
            std::vector<uint64_t> bank_residues(sets.size(), 0);
            for (size_t i = 0; i < sets.size(); ++i) {
                std::array<size_t, 16> counts{};
                for (auto a : sets[i]) ++counts[(a >> shift) % ways];
                uint64_t best_r = 0;
                size_t best_c = 0;
                for (uint64_t r = 0; r < ways; ++r) {
                    if (counts[r] > best_c) {
                        best_c = counts[r];
                        best_r = r;
                    }
                }
                const size_t bank_mism = sets[i].size() - best_c;
                if (options.max_outlier_rate == 0.0 ? (bank_mism > 0) : (best_c * 2 <= sets[i].size())) {
                    ok = false;
                    break;
                }
                mismatches += bank_mism;
                if (mismatches > max_allowed) {
                    ok = false;
                    break;
                }
                bank_residues[i] = best_r;
                seen_channels.insert(best_r);
            }
            if (!ok || seen_channels.size() < 2) continue;
            InterleaveCandidate cand;
            cand.ways = ways;
            cand.shift = unsigned(shift);
            cand.hole = hole;
            cand.channel_mismatches = mismatches;
            cand.distinct_channels = seen_channels.size();
            cand.bank_residues = std::move(bank_residues);
            result.push_back(std::move(cand));
        }
    }

    // 2. AMD DF4 NP2 hashed interleaving (3/5/6/10/12 channels, 1-socket):
    //    channel_offset = ((DA >> 14) + parity(DA & M8)) % mod, mod in {3, 5}.
    //    Testing inv in {0, 1} keeps detection invariant to unknown odd-GiB base
    //    offsets flipping bit 30 when ctl_1G is enabled.
    static const uint64_t kDf4Mods[] = {3, 5};
    for (size_t mi = 0; mi < 2; ++mi) {
        const uint64_t mod = kDf4Mods[mi];
        for (unsigned ctl = 0; ctl < 8; ++ctl) {
            const uint64_t m8 = Interleave::df4_pa8_mask(ctl);
            const unsigned max_inv = (ctl & 4u) ? 2u : 1u;
            bool matched_ctl = false;
            size_t best_mism = SIZE_MAX;
            size_t best_dist = 0;
            std::vector<uint64_t> best_res;
            for (unsigned inv = 0; inv < max_inv; ++inv) {
                size_t mismatches = 0;
                bool ok = true;
                std::set<uint64_t> seen_channels;
                std::vector<uint64_t> bank_residues(sets.size(), 0);
                for (size_t i = 0; i < sets.size(); ++i) {
                    std::array<size_t, 8> counts{};
                    for (auto a : sets[i]) {
                        const unsigned h8 = parity(a & m8) ^ inv;
                        ++counts[((a >> 14) + h8) % mod];
                    }
                    uint64_t best_r = 0;
                    size_t best_c = 0;
                    for (uint64_t r = 0; r < mod; ++r) {
                        if (counts[r] > best_c) {
                            best_c = counts[r];
                            best_r = r;
                        }
                    }
                    const size_t bank_mism = sets[i].size() - best_c;
                    if (options.max_outlier_rate == 0.0 ? (bank_mism > 0) : (best_c * 2 <= sets[i].size())) {
                        ok = false;
                        break;
                    }
                    mismatches += bank_mism;
                    if (mismatches > max_allowed) {
                        ok = false;
                        break;
                    }
                    bank_residues[i] = best_r;
                    seen_channels.insert(best_r);
                }
                if (ok && seen_channels.size() >= 2 &&
                    (!matched_ctl || mismatches < best_mism ||
                     (mismatches == best_mism && seen_channels.size() > best_dist))) {
                    matched_ctl = true;
                    best_mism = mismatches;
                    best_dist = seen_channels.size();
                    best_res = std::move(bank_residues);
                }
            }
            if (!matched_ctl) continue;
            InterleaveCandidate cand;
            cand.ways = mod; // 3 or 5; try_interleave() expands to 6/10/12 via group hashes per offset
            cand.shift = 14;
            cand.hash_mode = InterleaveHash::AmdDf4Np2;
            cand.hash_ctl = ctl;
            cand.hole = hole;
            cand.channel_mismatches = best_mism;
            cand.distinct_channels = best_dist;
            cand.bank_residues = std::move(best_res);
            result.push_back(std::move(cand));
        }
    }
}

inline std::vector<InterleaveCandidate> detect_interleave(const BankSets& sets, const SolverOptions& options) {
    std::vector<InterleaveCandidate> result;
    if (sets.size() < 2) return result;

    detect_interleave_on_sets(sets, AddressOffset(), options, result);

    // If no unholed candidate matched and samples span a PCI/MMIO hole (e.g.
    // below and above 4 GiB), also test after removing candidate holes.
    if (result.empty()) {
        const auto holes = detect_hole_candidates(sets);
        const size_t max_holes = std::min(size_t(16), holes.size());
        for (size_t hi = 0; hi < max_holes; ++hi) {
            const auto& hole = holes[hi];
            bool all_valid = true;
            for (const auto& s : sets) {
                for (auto a : s) {
                    if (!hole.valid_address(a)) { all_valid = false; break; }
                }
                if (!all_valid) break;
            }
            if (!all_valid) continue;
            const BankSets shifted = transform_sets(sets, hole);
            detect_interleave_on_sets(shifted, hole, options, result);
            if (!result.empty()) break;
        }
    }

    std::stable_sort(result.begin(), result.end(), [](const InterleaveCandidate& a, const InterleaveCandidate& b) {
        if (a.channel_mismatches != b.channel_mismatches)
            return a.channel_mismatches < b.channel_mismatches;
        if (a.distinct_channels != b.distinct_channels)
            return a.distinct_channels > b.distinct_channels;
        if (a.hash_mode != b.hash_mode)
            return unsigned(a.hash_mode) < unsigned(b.hash_mode);
        if (a.ways != b.ways) return a.ways < b.ways;
        if (a.shift != b.shift) return a.shift < b.shift;
        return __builtin_popcount(a.hash_ctl) < __builtin_popcount(b.hash_ctl);
    });
    return result;
}

inline std::vector<uint64_t> candidate_offsets(uint64_t region_first, uint64_t min_addr, unsigned shift) {
    const uint64_t gran = 1ULL << shift;
    std::vector<uint64_t> out;
    std::set<uint64_t> seen;
    auto push = [&](uint64_t off) {
        if (off > min_addr) return;
        if (off & (gran - 1)) return;
        if (seen.insert(off).second) out.push_back(off);
    };

    push(0);
    if (region_first > 0) push(region_first);

    // 64 MiB-aligned PCI hole / TAD offsets up to 4 GiB, preferring >=1 GiB alignment then smaller offset.
    std::vector<uint64_t> grid;
    const uint64_t step = uint64_t(64) << 20;
    const uint64_t cap = std::min(min_addr, uint64_t(4) << 30);
    for (uint64_t off = step; off <= cap; off += step) grid.push_back(off);
    std::stable_sort(grid.begin(), grid.end(), [](uint64_t a, uint64_t b) {
        const int ca = std::min(__builtin_ctzll(a), 30);
        const int cb = std::min(__builtin_ctzll(b), 30);
        return ca == cb ? a < b : ca > cb;
    });
    for (auto off : grid) push(off);

    // Power-of-two aligned bases below min_addr (handles >4 GiB NUMA/TAD bases
    // and multi-channel NUMA bases shifted by 1-3 GiB PCI holes, e.g. 96 GiB + 2 GiB).
    const unsigned min_b = std::max(shift, 12u);
    for (unsigned b = 42; b >= min_b; --b) {
        const uint64_t base = min_addr & ~((1ULL << b) - 1);
        push(base);
        if (b >= 32 && b <= 38 && base > 0) {
            push(base + (uint64_t(2) << 30));
            push(base + (uint64_t(1) << 30));
            push(base + (uint64_t(3) << 30));
        }
        if (b == 0) break;
    }
    return out;
}

inline bool verify_recovered_region(const BankSets& local, const Region& region,
                                    double max_outlier_rate) {
    size_t total_samples = 0;
    for (const auto& s : local) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * max_outlier_rate);

    size_t mismatches = 0;
    std::set<uint64_t> distinct_colors;
    for (const auto& set : local) {
        std::map<uint64_t, size_t> freq;
        for (auto a : set) {
            if (!region.contains(a)) return false;
            ++freq[region.color(a)];
        }
        uint64_t best_color = 0;
        size_t best_cnt = 0;
        for (const auto& kv : freq) {
            if (kv.second > best_cnt) {
                best_cnt = kv.second;
                best_color = kv.first;
            }
        }
        if (best_cnt * 2 <= set.size()) return false;
        mismatches += set.size() - best_cnt;
        if (mismatches > max_allowed) return false;
        if (!distinct_colors.insert(best_color).second) return false;
    }
    return true;
}

inline std::vector<uint64_t> range_cut_points(const std::vector<Region>& regions) {
    std::vector<uint64_t> cuts;
    cuts.reserve(regions.size() * 2);
    for (const auto& r : regions) {
        cuts.push_back(r.first);
        if (r.last < UINT64_MAX) cuts.push_back(r.last + 1);
    }
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    return cuts;
}

inline bool verify_recovered_regions(const BankSets& local, const std::vector<Region>& regions,
                                     double max_outlier_rate) {
    if (regions.empty()) return false;
    std::vector<uint64_t> offsets(regions.size(), 0);
    uint64_t code_off = 0;
    for (size_t i = 0; i < regions.size(); ++i) {
        offsets[i] = code_off;
        const uint64_t cnt = regions[i].bank_count();
        if (code_off > UINT64_MAX - cnt) return false;
        code_off += cnt;
    }

    size_t total_samples = 0;
    for (const auto& s : local) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * max_outlier_rate);

    // Partition physical space into elementary range intervals defined by all
    // region boundaries so nested selector + range trees (e.g. asymmetric 1R+2R
    // channels where only one channel splits at a rank boundary) verify cleanly.
    const auto cuts = range_cut_points(regions);
    const size_t num_intervals = cuts.size() + 1;
    std::vector<std::set<uint64_t>> interval_codes(num_intervals);

    size_t mismatches = 0;
    for (const auto& s : local) {
        std::map<uint64_t, size_t> global_freq;
        std::map<size_t, std::map<uint64_t, size_t>> by_interval;
        for (auto a : s) {
            size_t matches = 0;
            uint64_t gid = 0;
            for (size_t r = 0; r < regions.size(); ++r) {
                if (regions[r].contains(a)) {
                    ++matches;
                    gid = offsets[r] + regions[r].color(a);
                }
            }
            if (matches != 1) return false;
            const size_t iv = size_t(std::upper_bound(cuts.begin(), cuts.end(), a) - cuts.begin());
            ++global_freq[gid];
            ++by_interval[iv][gid];
        }
        uint64_t global_best_id = 0;
        size_t global_best_cnt = 0;
        for (const auto& f : global_freq) {
            if (f.second > global_best_cnt) {
                global_best_cnt = f.second;
                global_best_id = f.first;
            }
        }
        const size_t global_mism = s.size() - global_best_cnt;
        const bool has_global_dom =
            (max_outlier_rate > 0.0 && global_best_cnt * 2 > s.size() && global_mism <= max_allowed);

        for (const auto& ikv : by_interval) {
            size_t count = 0;
            uint64_t best_id = 0;
            size_t best_cnt = 0;
            for (const auto& f : ikv.second) {
                count += f.second;
                if (f.second > best_cnt) {
                    best_cnt = f.second;
                    best_id = f.first;
                }
            }
            if (has_global_dom && best_id != global_best_id && count <= global_mism &&
                count * 20 < s.size()) {
                // Tiny cross-range outlier fragment (<5% of the bank) whose majority lives
                // in another range: charge all of its addresses as outliers instead
                // of treating them as a colliding bank in this interval.
                mismatches += count;
                if (mismatches > max_allowed) return false;
                continue;
            }
            if (best_cnt * 2 <= count) return false;
            mismatches += count - best_cnt;
            if (mismatches > max_allowed || !interval_codes[ikv.first].insert(best_id).second)
                return false;
        }
    }
    return true;
}

inline bool discover(const BankSets& sets, const Region& region, const SolverOptions& options,
                     unsigned depth, std::vector<Region>& result, size_t& nodes);

inline bool mask_is_constant_per_set(const BankSets& sets, uint64_t offset, uint64_t mask,
                                       double max_outlier_rate) {
    size_t total = 0;
    for (const auto& s : sets) total += s.size();
    const size_t max_allowed = size_t(double(total) * max_outlier_rate);
    size_t mism = 0;
    bool saw0 = false, saw1 = false;
    for (const auto& s : sets) {
        size_t c0 = 0, c1 = 0;
        for (auto a : s) {
            if (parity((a - offset) & mask)) ++c1;
            else ++c0;
        }
        const size_t maj = (c1 > c0) ? c1 : c0;
        const size_t bm = s.size() - maj;
        if (max_outlier_rate == 0.0 ? (bm > 0) : (maj * 2 <= s.size())) return false;
        mism += bm;
        if (mism > max_allowed) return false;
        if (c1 > c0) saw1 = true;
        else saw0 = true;
    }
    return saw0 && saw1;
}

inline std::vector<Interleave> expand_interleave_variants(const InterleaveCandidate& cand,
                                                          const BankSets& shifted_local,
                                                          uint64_t offset,
                                                          double max_outlier_rate) {
    std::vector<Interleave> out;
    if (cand.hash_mode != InterleaveHash::AmdDf4Np2) {
        out.push_back(Interleave(cand.ways, cand.shift, offset));
        return out;
    }
    const uint64_t mod = cand.ways; // 3 or 5
    const bool g1_const = mask_is_constant_per_set(
        shifted_local, offset, Interleave::df4_pa13_mask(cand.hash_ctl), max_outlier_rate);
    const bool g0_const = (mod == 3) && mask_is_constant_per_set(
        shifted_local, offset, Interleave::df4_pa12_mask(cand.hash_ctl), max_outlier_rate);
    if (mod == 3 && g1_const && g0_const) {
        out.push_back(Interleave(12, 14, offset, false, 0, InterleaveHash::AmdDf4Np2, cand.hash_ctl));
    }
    if (g1_const) {
        out.push_back(Interleave(mod * 2, 14, offset, false, 0, InterleaveHash::AmdDf4Np2, cand.hash_ctl));
    }
    out.push_back(Interleave(mod, 14, offset, false, 0, InterleaveHash::AmdDf4Np2, cand.hash_ctl));
    return out;
}

inline bool try_interleave(const BankSets& local, const Region& region, const SolverOptions& options,
                           unsigned depth, std::vector<Region>& result, size_t& nodes) {
    if (region.interleave.enabled() || !region.selectors.empty()) return false;
    const auto detected = detect_interleave(local, options);
    if (detected.empty()) return false;

    uint64_t min_addr = UINT64_MAX;
    for (const auto& s : local)
        for (auto a : s) min_addr = std::min(min_addr, a);
    const uint64_t four_gib = uint64_t(1) << 32;

    const size_t max_cands = std::min(size_t(8), detected.size());
    for (size_t ci = 0; ci < max_cands; ++ci) {
        const auto& cand = detected[ci];
        const AddressOffset ao = cand.hole;
        if (ao.enabled() && region.addr_offset.enabled()) continue;
        const BankSets shifted_local = ao.enabled() ? transform_sets(local, ao) : local;
        uint64_t eff_min = UINT64_MAX;
        for (const auto& s : shifted_local)
            for (auto a : s) eff_min = std::min(eff_min, a);
        const std::vector<uint64_t> offsets = ao.is_hole()
            ? std::vector<uint64_t>{0}
            : candidate_offsets(region.first, eff_min, cand.shift);

        // Mode 1a: SAD-before-TAD PCI/MMIO hole + N-way modulo interleaving
        // (e.g., Intel Haswell-E/Xeon 3-channel across a 1 GiB PCI hole where
        // 0x40000000/64 != 0 mod 3, so channel selection runs on raw PA while
        // CA uses hole-adjusted DA). Tested before unholed Mode 1 when samples
        // straddle an empty physical gap so low-RAM samples are not absorbed as
        // RANSAC outliers under a high-RAM-only offset.
        if (!ao.enabled() && !region.addr_offset.enabled() && cand.hash_mode == InterleaveHash::None) {
            const auto holes = detect_hole_candidates(local);
            const size_t max_holes = std::min(size_t(16), holes.size());
            for (size_t hi = 0; hi < max_holes; ++hi) {
                const auto& hole = holes[hi];
                bool all_valid = true;
                for (const auto& s : local) {
                    for (auto a : s) {
                        if (!hole.valid_address(a)) { all_valid = false; break; }
                    }
                    if (!all_valid) break;
                }
                if (!all_valid) continue;

                const bool need_raw_ch = (((hole.subtract >> cand.shift) % cand.ways) != 0);
                Interleave ilv(cand.ways, cand.shift, 0, false, 0, InterleaveHash::None, 0, need_raw_ch);
                BankSets ca_sets(local.size());
                std::vector<size_t> groups(local.size(), 0);
                bool valid_groups = true;
                for (size_t i = 0; i < local.size(); ++i) {
                    std::array<size_t, 16> ch_cnt{};
                    for (auto a : local[i]) {
                        const uint64_t ch_addr = need_raw_ch ? a : hole.apply(a);
                        ++ch_cnt[ilv.channel_of(ch_addr)];
                    }
                    uint64_t best_ch = 0;
                    size_t best_c = 0;
                    for (uint64_t c = 0; c < ilv.ways; ++c) {
                        if (ch_cnt[c] > best_c) {
                            best_c = ch_cnt[c];
                            best_ch = c;
                        }
                    }
                    groups[i] = size_t(best_ch);
                    for (auto a : local[i]) {
                        const uint64_t ch_addr = need_raw_ch ? a : hole.apply(a);
                        if (ilv.channel_of(ch_addr) == best_ch)
                            ca_sets[i].push_back(ilv.transform(hole.apply(a)));
                    }
                    if (ca_sets[i].empty()) { valid_groups = false; break; }
                }
                if (!valid_groups) continue;

                std::vector<uint64_t> functions;
                if (!fit_and_compact_grouped(ca_sets, groups, size_t(ilv.ways), options, functions))
                    continue;

                Region recovered = region;
                recovered.addr_offset = hole;
                recovered.interleave = ilv;
                recovered.functions = std::move(functions);
                if (!verify_recovered_region(local, recovered, options.max_outlier_rate))
                    continue;

                result.push_back(std::move(recovered));
                return true;
            }
        }

        // Mode 1: Symmetric N-way interleave (all channels share identical intra-DIMM XOR functions).
        for (auto offset : offsets) {
            const auto variants = expand_interleave_variants(cand, shifted_local, offset, options.max_outlier_rate);
            for (const auto& ilv : variants) {
                // Verify DF4 channel constancy at this concrete offset (exact bit 30/31/32).
                if (ilv.is_df4_np2()) {
                    size_t tot = 0, ch_mism = 0;
                    for (const auto& s : shifted_local) tot += s.size();
                    const size_t max_all = size_t(double(tot) * options.max_outlier_rate);
                    bool ch_ok = true;
                    std::set<uint64_t> seen_ch;
                    for (const auto& s : shifted_local) {
                        std::array<size_t, 16> cnt{};
                        for (auto a : s) ++cnt[ilv.channel_of(a)];
                        uint64_t bc = 0;
                        size_t bm = 0;
                        for (uint64_t c = 0; c < ilv.ways; ++c)
                            if (cnt[c] > bm) { bm = cnt[c]; bc = c; }
                        const size_t m = s.size() - bm;
                        if (options.max_outlier_rate == 0.0 ? (m > 0) : (bm * 2 <= s.size())) {
                            ch_ok = false; break;
                        }
                        ch_mism += m;
                        if (ch_mism > max_all) { ch_ok = false; break; }
                        seen_ch.insert(bc);
                    }
                    if (!ch_ok || seen_ch.size() < 2) continue;
                }

                BankSets ca_sets(shifted_local.size());
                std::vector<size_t> groups(shifted_local.size(), 0);
                bool valid_groups = true;
                for (size_t i = 0; i < shifted_local.size(); ++i) {
                    std::array<size_t, 16> ch_cnt{};
                    for (auto a : shifted_local[i]) ++ch_cnt[ilv.channel_of(a)];
                    uint64_t best_ch = 0;
                    size_t best_c = 0;
                    for (uint64_t c = 0; c < ilv.ways; ++c) {
                        if (ch_cnt[c] > best_c) {
                            best_c = ch_cnt[c];
                            best_ch = c;
                        }
                    }
                    groups[i] = size_t(best_ch);
                    for (auto a : shifted_local[i])
                        if (ilv.channel_of(a) == best_ch) ca_sets[i].push_back(ilv.transform(a));
                    if (ca_sets[i].empty()) { valid_groups = false; break; }
                }
                if (!valid_groups) continue;

                std::vector<uint64_t> functions;
                if (!fit_and_compact_grouped(ca_sets, groups, size_t(ilv.ways), options, functions))
                    continue;

                Region recovered = region;
                if (ao.enabled()) recovered.addr_offset = ao;
                recovered.interleave = ilv;
                recovered.functions = std::move(functions);
                if (!ao.is_hole() && offset > 0) {
                    if (recovered.first < offset) recovered.first = offset;
                    if (min_addr >= four_gib && recovered.first < four_gib)
                        recovered.first = four_gib;
                }
                if (!verify_recovered_region(local, recovered, options.max_outlier_rate))
                    continue;

                result.push_back(std::move(recovered));
                return true;
            }
        }

        // Mode 2: Asymmetric N-way interleave (channels have distinct DIMM geometries/ranks).
        if (!options.automatic || depth >= options.max_depth) continue;

        struct OffsetScore {
            Interleave ilv;
            size_t fitted_channels;
            size_t total_collisions;
        };
        std::vector<OffsetScore> ranked;
        for (auto offset : offsets) {
            const auto variants = expand_interleave_variants(cand, shifted_local, offset, options.max_outlier_rate);
            for (const auto& ilv : variants) {
                std::vector<BankSets> by_ch(size_t(ilv.ways));
                for (size_t i = 0; i < shifted_local.size(); ++i) {
                    std::array<size_t, 16> ch_cnt{};
                    for (auto a : shifted_local[i]) ++ch_cnt[ilv.channel_of(a)];
                    uint64_t best_ch = 0;
                    size_t best_c = 0;
                    for (uint64_t c = 0; c < ilv.ways; ++c) {
                        if (ch_cnt[c] > best_c) {
                            best_c = ch_cnt[c];
                            best_ch = c;
                        }
                    }
                    std::vector<uint64_t> ca_bank;
                    for (auto a : shifted_local[i])
                        if (ilv.channel_of(a) == best_ch) ca_bank.push_back(ilv.transform(a));
                    if (!ca_bank.empty()) by_ch[size_t(best_ch)].push_back(std::move(ca_bank));
                }
                size_t fitted = 0, collisions = 0;
                for (size_t c = 0; c < size_t(ilv.ways); ++c) {
                    if (by_ch[c].size() < 2) continue;
                    std::vector<uint64_t> fn;
                    const std::vector<size_t> zeros(by_ch[c].size(), 0);
                    if (fit_and_compact_grouped(by_ch[c], zeros, 1, options, fn)) {
                        ++fitted;
                    } else {
                        const Fit f = fit(by_ch[c], options.low, options.high, options.min_samples);
                        collisions += f.collisions;
                    }
                }
                if (fitted > 0) ranked.push_back(OffsetScore{ilv, fitted, collisions});
            }
        }
        std::stable_sort(ranked.begin(), ranked.end(), [](const OffsetScore& a, const OffsetScore& b) {
            if (a.fitted_channels != b.fitted_channels) return a.fitted_channels > b.fitted_channels;
            return a.total_collisions < b.total_collisions;
        });

        const size_t max_off = std::min(size_t(2), ranked.size());
        for (size_t oi = 0; oi < max_off; ++oi) {
            const Interleave base_ilv = ranked[oi].ilv;

            std::vector<BankSets> pa_by_ch(size_t(base_ilv.ways));
            for (size_t i = 0; i < local.size(); ++i) {
                std::array<size_t, 16> ch_cnt{};
                for (auto a : shifted_local[i]) ++ch_cnt[base_ilv.channel_of(a)];
                uint64_t best_ch = 0;
                size_t best_c = 0;
                for (uint64_t c = 0; c < base_ilv.ways; ++c) {
                    if (ch_cnt[c] > best_c) {
                        best_c = ch_cnt[c];
                        best_ch = c;
                    }
                }
                pa_by_ch[size_t(best_ch)].push_back(local[i]);
            }

            std::vector<Region> children;
            bool all_ok = true;
            for (uint64_t c = 0; c < base_ilv.ways; ++c) {
                if (pa_by_ch[size_t(c)].empty()) continue;
                Region child = region;
                if (ao.enabled()) child.addr_offset = ao;
                child.interleave = base_ilv;
                child.interleave.has_channel = true;
                child.interleave.channel = c;
                if (!ao.is_hole() && base_ilv.offset > 0) {
                    if (child.first < base_ilv.offset) child.first = base_ilv.offset;
                    if (min_addr >= four_gib && child.first < four_gib)
                        child.first = four_gib;
                }
                if (!discover(pa_by_ch[size_t(c)], child, options, depth + 1, children, nodes)) {
                    all_ok = false;
                    break;
                }
            }
            if (all_ok && !children.empty() && children.size() <= options.max_regions &&
                verify_recovered_regions(local, children, options.max_outlier_rate)) {
                result.insert(result.end(), children.begin(), children.end());
                return true;
            }
        }
    }
    return false;
}

inline bool try_address_offset(const BankSets& local, const Region& region,
                               const SolverOptions& options, std::vector<Region>& result) {
    if (region.addr_offset.enabled() || region.interleave.enabled() || local.size() < 2)
        return false;

    std::vector<uint64_t> addresses;
    for (const auto& s : local)
        addresses.insert(addresses.end(), s.begin(), s.end());
    if (addresses.size() < 2) return false;
    std::sort(addresses.begin(), addresses.end());
    addresses.erase(std::unique(addresses.begin(), addresses.end()), addresses.end());
    if (addresses.size() < 2) return false;

    const uint64_t min_addr = addresses.front();
    const uint64_t max_addr = addresses.back();
    const uint64_t four_gib = uint64_t(1) << 32;

    std::vector<AddressOffset> candidates;
    std::set<std::pair<uint64_t, uint64_t>> seen;
    auto push_cand = [&](uint64_t sub, uint64_t thresh) {
        if (sub == 0) return;
        if (thresh > 0 && sub > thresh) return;
        if (thresh == 0 && sub > min_addr) return;
        if (seen.insert(std::make_pair(thresh, sub)).second)
            candidates.push_back(AddressOffset(sub, thresh));
    };

    // 1. PCI/MMIO hole candidates (addresses observed on both sides of an empty physical gap).
    struct Gap { uint64_t prev, next, span; };
    std::vector<Gap> gaps;
    const uint64_t min_gap = uint64_t(16) << 20;
    for (size_t i = 1; i < addresses.size(); ++i) {
        const uint64_t span = addresses[i] - addresses[i - 1];
        if (span >= min_gap) gaps.push_back(Gap{addresses[i - 1], addresses[i], span});
    }
    std::sort(gaps.begin(), gaps.end(), [&](const Gap& a, const Gap& b) {
        const bool a4 = (a.prev < four_gib && four_gib <= a.next);
        const bool b4 = (b.prev < four_gib && four_gib <= b.next);
        if (a4 != b4) return a4;
        return a.span > b.span;
    });
    const size_t max_gaps = std::min(size_t(4), gaps.size());
    for (size_t gi = 0; gi < max_gaps; ++gi) {
        const uint64_t prev = gaps[gi].prev;
        const uint64_t next = gaps[gi].next;
        std::vector<uint64_t> thresholds;
        auto push_thresh = [&](uint64_t t) {
            if (t <= prev || t > next) return;
            if (std::find(thresholds.begin(), thresholds.end(), t) == thresholds.end())
                thresholds.push_back(t);
        };
        if (prev < four_gib && four_gib <= next) push_thresh(four_gib);
        const uint64_t diff = prev ^ next;
        if (diff) {
            const int bit = 63 - __builtin_clzll(diff);
            push_thresh(next & (UINT64_MAX << bit));
        }
        push_thresh(next & ~((uint64_t(1) << 28) - 1));

        for (uint64_t thresh : thresholds) {
            const uint64_t max_sub = thresh - prev - 1;
            const uint64_t step = (max_sub >= (uint64_t(64) << 20))
                                      ? (uint64_t(64) << 20)
                                      : (uint64_t(16) << 20);
            const uint64_t cap = std::min(max_sub, four_gib);
            std::vector<uint64_t> subs;
            for (uint64_t sub = step; sub <= cap; sub += step) subs.push_back(sub);
            for (unsigned b = 33; b <= 40; ++b) {
                const uint64_t sub = uint64_t(1) << b;
                if (sub > cap && sub <= max_sub) subs.push_back(sub);
            }
            std::stable_sort(subs.begin(), subs.end(), [](uint64_t a, uint64_t b) {
                const int ca = std::min(__builtin_ctzll(a), 31);
                const int cb = std::min(__builtin_ctzll(b), 31);
                return ca == cb ? a < b : ca > cb;
            });
            for (uint64_t sub : subs) push_cand(sub, thresh);
        }
    }

    // 2. Unconditional base/TAD offset candidates (all observed addresses lie above the hole/base).
    if (min_addr >= (uint64_t(16) << 20)) {
        const uint64_t step = (min_addr >= (uint64_t(64) << 20))
                                  ? (uint64_t(64) << 20)
                                  : (uint64_t(16) << 20);
        const uint64_t cap = std::min(min_addr, four_gib);
        std::vector<uint64_t> subs;
        for (uint64_t sub = step; sub <= cap; sub += step) subs.push_back(sub);
        std::stable_sort(subs.begin(), subs.end(), [](uint64_t a, uint64_t b) {
            const int ca = std::min(__builtin_ctzll(a), 31);
            const int cb = std::min(__builtin_ctzll(b), 31);
            return ca == cb ? a < b : ca > cb;
        });
        for (uint64_t sub : subs) push_cand(sub, 0);
        for (unsigned b = 40; b >= 20; --b) {
            const uint64_t base = min_addr & ~((uint64_t(1) << b) - 1);
            if (base > 0) push_cand(base, 0);
        }
    }

    if (candidates.empty()) return false;

    const std::vector<size_t> single_group(local.size(), 0);
    auto count_region_mismatches = [&](const Region& reg) -> std::pair<size_t, size_t> {
        size_t mismatches = 0, total = 0;
        for (const auto& s : local) {
            std::map<uint64_t, size_t> freq;
            size_t best_cnt = 0;
            for (auto a : s) {
                ++total;
                if (!reg.contains(a)) continue;
                const size_t cnt = ++freq[reg.color(a)];
                if (cnt > best_cnt) best_cnt = cnt;
            }
            mismatches += s.size() - best_cnt;
        }
        return std::make_pair(mismatches, total);
    };
    auto try_pass = [&](double outlier_rate) -> bool {
        SolverOptions trial_opts = options;
        trial_opts.max_outlier_rate = outlier_rate;
        bool found = false;
        size_t best_mismatches = SIZE_MAX;
        Region best_region;
        for (const auto& ao : candidates) {
            bool all_valid = true;
            for (const auto& s : local) {
                for (auto a : s) {
                    if (!ao.valid_address(a)) { all_valid = false; break; }
                }
                if (!all_valid) break;
            }
            if (!all_valid) continue;

            const BankSets shifted = transform_sets(local, ao);
            std::vector<uint64_t> functions;
            if (!fit_and_compact_grouped(shifted, single_group, 1, trial_opts, functions))
                continue;

            Region recovered = region;
            recovered.addr_offset = ao;
            recovered.functions = std::move(functions);
            if (!ao.is_hole()) {
                if (recovered.first < ao.subtract) recovered.first = ao.subtract;
                if (min_addr >= four_gib && recovered.first < four_gib)
                    recovered.first = four_gib;
            }
            if (!verify_recovered_region(local, recovered, trial_opts.max_outlier_rate))
                continue;

            if (outlier_rate == 0.0) {
                result.push_back(std::move(recovered));
                return true;
            }
            const auto mm = count_region_mismatches(recovered);
            const bool better = !found ||
                                mm.first < best_mismatches ||
                                (mm.first == best_mismatches &&
                                 best_region.addr_offset.is_hole() &&
                                 !recovered.addr_offset.is_hole());
            if (better) {
                found = true;
                best_mismatches = mm.first;
                best_region = std::move(recovered);
                if (mm.second > 0) {
                    const double tighter = double(best_mismatches) / double(mm.second);
                    if (tighter < trial_opts.max_outlier_rate)
                        trial_opts.max_outlier_rate = tighter;
                }
                if (best_mismatches == 0) break;
            }
        }
        if (found) {
            result.push_back(std::move(best_region));
            return true;
        }
        return false;
    };

    if (try_pass(0.0)) return true;
    if (options.max_outlier_rate > 0.0 && try_pass(options.max_outlier_rate)) return true;
    return false;
}

inline bool selector_partition_signature(const BankSets& target, uint64_t mask,
                                         double max_outlier_rate, size_t max_allowed,
                                         std::vector<uint64_t>& sig, size_t& out_mismatches) {
    const size_t B = target.size();
    const size_t words = (B + 63) / 64;
    sig.assign(words, 0);
    out_mismatches = 0;
    bool first_p = false;
    bool has_diff = false;
    for (size_t i = 0; i < B; ++i) {
        bool p = false;
        if (max_outlier_rate == 0.0) {
            p = parity(target[i].front() & mask) != 0;
        } else {
            size_t ones = 0;
            for (auto a : target[i]) ones += parity(a & mask);
            const size_t zeros = target[i].size() - ones;
            const size_t maj = ones > zeros ? ones : zeros;
            if (maj * 2 <= target[i].size()) return false;
            out_mismatches += target[i].size() - maj;
            if (out_mismatches > max_allowed) return false;
            p = ones > zeros;
        }
        if (i == 0) {
            first_p = p;
        } else if (p != first_p) {
            sig[i / 64] |= uint64_t(1) << (i % 64);
            has_diff = true;
        }
    }
    return has_diff;
}

// Collect candidate multi-bit XOR selector masks from the parent GF(2) nullspace
// (or a RANSAC-recovered approximate nullspace when max_outlier_rate > 0). Any
// linear XOR channel/DIMM hash that separates asymmetric geometries is constant
// within each bank and therefore lies in the nullspace span.
inline std::vector<uint64_t> collect_xor_selectors(const BankSets& target,
                                                   const std::vector<uint64_t>& exact_basis,
                                                   const SolverOptions& options) {
    std::vector<uint64_t> basis = exact_basis;
    size_t total_samples = 0;
    for (const auto& s : target) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * options.max_outlier_rate);

    if (options.max_outlier_rate > 0.0 && target.size() >= 2) {
        uint64_t variation = 0;
        const uint64_t reference = target.front().front();
        std::vector<size_t> multi_banks;
        for (size_t i = 0; i < target.size(); ++i) {
            if (target[i].size() >= 2) multi_banks.push_back(i);
            for (auto a : target[i]) variation |= a ^ reference;
        }
        const uint64_t window = (UINT64_MAX << options.low) & (UINT64_MAX >> (63 - options.high));
        const uint64_t active = variation & window;
        const size_t n_active = size_t(__builtin_popcountll(active));
        const size_t pair_budget = std::max(options.min_samples, n_active) + 12;

        if (!multi_banks.empty() && active) {
            size_t best_count = basis.size();
            size_t best_mism = 0;
            uint64_t rng = 0x517cc1b727220a95ULL ^ uint64_t(target.size()) ^ (uint64_t(total_samples) << 16);
            for (int trial = 0; trial < 32; ++trial) {
                LinearBasis eq;
                for (size_t p = 0; p < pair_budget; ++p) {
                    const size_t b = multi_banks[splitmix64(rng) % multi_banks.size()];
                    const auto& bank = target[b];
                    const size_t i0 = splitmix64(rng) % bank.size();
                    size_t i1 = splitmix64(rng) % (bank.size() - 1);
                    if (i1 >= i0) ++i1;
                    const uint64_t diff = (bank[i0] ^ bank[i1]) & active;
                    if (diff) eq.add(diff);
                }
                const auto trial_basis = eq.nullspace(active);
                if (trial_basis.empty() || trial_basis.size() > 20) continue;
                std::vector<uint64_t> consistent;
                size_t sum_mism = 0;
                for (auto m : trial_basis) {
                    size_t mism = 0;
                    bool ok = true;
                    for (const auto& bank : target) {
                        size_t ones = 0;
                        for (auto a : bank) ones += parity(a & m);
                        const size_t zeros = bank.size() - ones;
                        const size_t maj = ones > zeros ? ones : zeros;
                        if (maj * 2 <= bank.size()) { ok = false; break; }
                        mism += bank.size() - maj;
                        if (mism > max_allowed) { ok = false; break; }
                    }
                    if (ok) {
                        consistent.push_back(m);
                        sum_mism += mism;
                    }
                }
                if (consistent.size() > best_count ||
                    (consistent.size() == best_count && consistent.size() > basis.size() && sum_mism < best_mism)) {
                    best_count = consistent.size();
                    best_mism = sum_mism;
                    basis = std::move(consistent);
                }
            }
        }
    }

    if (basis.empty()) return {};

    std::map<std::vector<uint64_t>, uint64_t> best_by_partition;
    auto record = [&](uint64_t mask) {
        if (!mask) return;
        std::vector<uint64_t> sig;
        size_t mism = 0;
        if (!selector_partition_signature(target, mask, options.max_outlier_rate, max_allowed, sig, mism))
            return;
        auto it = best_by_partition.find(sig);
        if (it == best_by_partition.end()) {
            best_by_partition.insert(std::make_pair(std::move(sig), mask));
        } else {
            const int wn = __builtin_popcountll(mask);
            const int wo = __builtin_popcountll(it->second);
            if (wn < wo || (wn == wo && mask < it->second)) it->second = mask;
        }
    };

    const size_t kEnumCap = 10;
    if (basis.size() <= kEnumCap) {
        const size_t count = size_t(1) << basis.size();
        std::vector<uint64_t> combos(count, 0);
        for (size_t i = 1; i < count; ++i) {
            combos[i] = combos[i & (i - 1)] ^ basis[__builtin_ctzll(i)];
            record(combos[i]);
        }
    } else {
        // Quotient out masks constant across all banks so high-dimensional
        // nullspaces reduce to their bank-separating directions.
        std::vector<size_t> piv_bit;
        std::vector<std::vector<uint64_t>> piv_sig;
        std::vector<uint64_t> varying_masks;
        std::vector<uint64_t> const_masks;
        for (auto m : basis) {
            std::vector<uint64_t> sig;
            size_t mism = 0;
            if (!selector_partition_signature(target, m, options.max_outlier_rate, max_allowed, sig, mism)) {
                const_masks.push_back(m);
                continue;
            }
            uint64_t cur = m;
            for (size_t j = 0; j < piv_bit.size(); ++j) {
                const size_t pb = piv_bit[j];
                if ((sig[pb / 64] >> (pb % 64)) & 1) {
                    for (size_t w = 0; w < sig.size(); ++w) sig[w] ^= piv_sig[j][w];
                    cur ^= varying_masks[j];
                }
            }
            size_t first_set = SIZE_MAX;
            for (size_t w = 0; w < sig.size(); ++w) {
                if (sig[w]) {
                    first_set = w * 64 + size_t(__builtin_ctzll(sig[w]));
                    break;
                }
            }
            if (first_set == SIZE_MAX) {
                if (cur) const_masks.push_back(cur);
            } else {
                piv_bit.push_back(first_set);
                piv_sig.push_back(std::move(sig));
                varying_masks.push_back(cur);
            }
        }
        auto simplify = [&](uint64_t mask) {
            bool improved = true;
            while (improved) {
                improved = false;
                for (auto c : const_masks) {
                    const uint64_t cand = mask ^ c;
                    if (__builtin_popcountll(cand) < __builtin_popcountll(mask)) {
                        mask = cand;
                        improved = true;
                    }
                }
            }
            return mask;
        };
        if (varying_masks.size() <= kEnumCap) {
            const size_t count = size_t(1) << varying_masks.size();
            std::vector<uint64_t> combos(count, 0);
            for (size_t i = 1; i < count; ++i) {
                combos[i] = combos[i & (i - 1)] ^ varying_masks[__builtin_ctzll(i)];
                record(simplify(combos[i]));
            }
        } else {
            for (size_t i = 0; i < varying_masks.size(); ++i)
                record(simplify(varying_masks[i]));
            for (size_t i = 0; i < varying_masks.size() && best_by_partition.size() < 256; ++i)
                for (size_t j = i + 1; j < varying_masks.size() && best_by_partition.size() < 256; ++j)
                    record(simplify(varying_masks[i] ^ varying_masks[j]));
        }
    }

    std::vector<uint64_t> result;
    for (const auto& kv : best_by_partition) {
        if (__builtin_popcountll(kv.second) >= 2) result.push_back(kv.second);
    }
    std::sort(result.begin(), result.end(), [](uint64_t a, uint64_t b) {
        const int wa = __builtin_popcountll(a), wb = __builtin_popcountll(b);
        return wa == wb ? a < b : wa < wb;
    });
    if (result.size() > 256) result.resize(256);
    return result;
}

// When max_outlier_rate > 0 and a selector cleanly partitions banks (within the
// outlier budget), assign each bank to its majority side so single outlier
// addresses do not create spurious colliding 1-element fragments on the opposite side.
inline bool majority_partition_banks(const BankSets& local, const BankSets& target,
                                     uint64_t mask, size_t max_allowed,
                                     BankSets& left_local, BankSets& right_local) {
    size_t mismatches = 0;
    left_local.clear();
    right_local.clear();
    for (size_t i = 0; i < local.size(); ++i) {
        size_t ones = 0;
        for (auto a : target[i]) ones += parity(a & mask);
        const size_t zeros = target[i].size() - ones;
        const size_t maj = ones > zeros ? ones : zeros;
        if (maj * 2 <= target[i].size()) return false;
        mismatches += target[i].size() - maj;
        if (mismatches > max_allowed) return false;
        if (ones > zeros) right_local.push_back(local[i]);
        else left_local.push_back(local[i]);
    }
    return mismatches > 0 && !left_local.empty() && !right_local.empty();
}

// Analogous to majority_partition_banks for physical range splits when
// max_outlier_rate > 0: if every bank lies overwhelmingly on one side of
// `boundary` within the outlier budget, assign each bank to its majority side
// so single cross-range outliers do not create spurious colliding 1-element
// fragments on the opposite side.
inline bool majority_partition_range(const BankSets& local, uint64_t boundary,
                                     size_t max_allowed,
                                     BankSets& left_local, BankSets& right_local) {
    size_t mismatches = 0;
    left_local.clear();
    right_local.clear();
    for (size_t i = 0; i < local.size(); ++i) {
        size_t right_cnt = 0;
        for (auto a : local[i])
            if (a >= boundary) ++right_cnt;
        const size_t left_cnt = local[i].size() - right_cnt;
        const size_t maj = right_cnt > left_cnt ? right_cnt : left_cnt;
        if (maj * 2 <= local[i].size()) return false;
        mismatches += local[i].size() - maj;
        if (mismatches > max_allowed) return false;
        if (right_cnt > left_cnt) right_local.push_back(local[i]);
        else left_local.push_back(local[i]);
    }
    return mismatches > 0 && !left_local.empty() && !right_local.empty();
}

inline size_t count_region_fragmentation(const BankSets& local, const std::vector<Region>& regions,
                                         double max_outlier_rate) {
    size_t total_fragments = 0;
    for (const auto& bank : local) {
        size_t regions_hit = 0;
        for (const auto& r : regions) {
            size_t hits = 0;
            for (auto a : bank)
                if (r.contains(a)) ++hits;
            if (hits == 0) continue;
            if (max_outlier_rate > 0.0 && hits * 10 < bank.size()) continue;
            ++regions_hit;
        }
        if (regions_hit > 1) total_fragments += regions_hit - 1;
    }
    return total_fragments;
}

struct Split {
    Region left, right;
    double loss;
    size_t repeated;
    size_t imbalance;
    int selector_weight = 0;
    bool clean_partition = false;
    bool solves_one_side = false;
};

inline bool discover(const BankSets& sets, const Region& region, const SolverOptions& options,
                     unsigned depth, std::vector<Region>& result, size_t& nodes) {
    if (nodes >= options.max_nodes) return false;
    ++nodes;
    const BankSets local = restrict_sets(sets, region);
    const BankSets target = transform_sets(local, region);
    const Fit parent = fit(target, options.low, options.high, options.min_samples);
    const std::vector<size_t> single_group(target.size(), 0);
    std::vector<uint64_t> recovered_functions;
    if (fit_and_compact_grouped(target, single_group, 1, options, recovered_functions)) {
        Region recovered = region;
        recovered.functions = std::move(recovered_functions);
        if (verify_recovered_region(local, recovered, options.max_outlier_rate)) {
            result.push_back(std::move(recovered));
            return true;
        }
    }

    // Try non-power-of-two N-way channel interleaving (e.g. 3-channel X99, 6-channel Xeon).
    if (parent.supported && try_interleave(local, region, options, depth, result, nodes))
        return true;

    // Try PCI/MMIO hole or TAD base-address subtraction for power-of-two linear regions.
    if (parent.supported && try_address_offset(local, region, options, result))
        return true;

    if (!options.automatic || depth >= options.max_depth || !parent.supported) return false;

    const bool parent_has_interleave =
        !region.interleave.enabled() && region.selectors.empty() && !detect_interleave(local, options).empty();
    size_t total_samples = 0;
    for (const auto& s : local) total_samples += s.size();
    const size_t max_allowed = size_t(double(total_samples) * options.max_outlier_rate);

    std::vector<Split> splits;
    const auto consider = [&](Region left, Region right, bool check_interleave) {
        const bool is_selector_split = left.selectors.size() > region.selectors.size();
        const bool is_range_split = left.last != right.last;
        bool clean_partition = false;
        BankSets left_sets, right_sets;
        if (options.max_outlier_rate > 0.0) {
            BankSets left_maj, right_maj;
            if (is_selector_split &&
                majority_partition_banks(local, target, left.selectors.back().mask,
                                         max_allowed, left_maj, right_maj)) {
                clean_partition = true;
                left_sets = restrict_sets(left_maj, left);
                right_sets = restrict_sets(right_maj, right);
            } else if (!is_selector_split && is_range_split &&
                       majority_partition_range(local, right.first, max_allowed, left_maj, right_maj)) {
                clean_partition = true;
                left_sets = restrict_sets(left_maj, left);
                right_sets = restrict_sets(right_maj, right);
            }
        }
        if (!clean_partition) {
            left_sets = restrict_sets(local, left);
            right_sets = restrict_sets(local, right);
        }
        const auto left_target = transform_sets(left_sets, left);
        const auto right_target = transform_sets(right_sets, right);
        const Fit a = fit(left_target, options.low, options.high, options.min_samples);
        const Fit b = fit(right_target, options.low, options.high, options.min_samples);
        if (!a.supported || !b.supported) return;
        Split split;
        split.repeated = a.banks + b.banks - parent.banks;
        split.selector_weight = is_selector_split ? __builtin_popcountll(left.selectors.back().mask) : 0;
        split.clean_partition = clean_partition;
        // Normalize by labels and weight by observations. Counting colliding
        // labels directly penalizes a correct range split whenever a bank
        // spans the boundary and is consequently present in both children.
        double loss_a = double(a.samples) * a.collisions / a.banks;
        double loss_b = double(b.samples) * b.collisions / b.banks;
        const bool try_robust_score =
            options.max_outlier_rate > 0.0 &&
            (((is_selector_split || clean_partition) && split.repeated == 0) ||
             (is_range_split && check_interleave));
        if (try_robust_score) {
            std::vector<uint64_t> dummy_fn;
            if (a.collisions > 0) {
                const std::vector<size_t> zeros_a(left_target.size(), 0);
                if (fit_and_compact_grouped(left_target, zeros_a, 1, options, dummy_fn))
                    loss_a = 0.0;
            }
            if (b.collisions > 0) {
                const std::vector<size_t> zeros_b(right_target.size(), 0);
                if (fit_and_compact_grouped(right_target, zeros_b, 1, options, dummy_fn))
                    loss_b = 0.0;
            }
        }
        if (check_interleave && !region.interleave.enabled() && region.selectors.empty()) {
            if (parent_has_interleave) {
                // Channel modulo is already constant across the parent (e.g. a PCI hole
                // shifts the TAD offset without changing (PA >> shift) % ways). Check
                // whether each child actually admits a single interleaved mapping.
                SolverOptions probe_opts = options;
                probe_opts.automatic = false;
                size_t dummy_nodes = 0;
                if (a.collisions > 0) {
                    std::vector<Region> probe;
                    if (try_interleave(left_sets, left, probe_opts, depth + 1, probe, dummy_nodes))
                        loss_a = 0.0;
                }
                if (b.collisions > 0) {
                    std::vector<Region> probe;
                    if (try_interleave(right_sets, right, probe_opts, depth + 1, probe, dummy_nodes))
                        loss_b = 0.0;
                }
            } else {
                if (a.collisions > 0) {
                    const auto ilv_a = detect_interleave(left_sets, options);
                    if (!ilv_a.empty()) loss_a = std::min(loss_a, double(ilv_a.front().channel_mismatches) + 0.5);
                }
                if (b.collisions > 0) {
                    const auto ilv_b = detect_interleave(right_sets, options);
                    if (!ilv_b.empty()) loss_b = std::min(loss_b, double(ilv_b.front().channel_mismatches) + 0.5);
                }
            }
        }
        split.solves_one_side = (loss_a == 0.0 || loss_b == 0.0);
        split.loss = loss_a + loss_b;
        // Slightly prefer strongly aligned controller boundaries when nearby
        // cuts explain almost the same observations. This avoids introducing
        // extra bank bits just to absorb one sparse fragment across a boundary.
        if (is_range_split)
            split.loss += 0.1 * (63 - __builtin_ctzll(right.first));
        split.imbalance = a.samples > b.samples ? a.samples - b.samples : b.samples - a.samples;
        split.left = std::move(left);
        split.right = std::move(right);
        splits.push_back(std::move(split));
    };

    // Both low-order interleaving and high-order rank/channel selectors.
    for (int bit = options.low; bit <= options.high; ++bit) {
        Region left = region, right = region;
        left.selectors.push_back(Selector{1ULL << bit, 0});
        right.selectors.push_back(Selector{1ULL << bit, 1});
        consider(left, right, false);
    }

    // Multi-bit XOR channel/DIMM selectors (e.g. Intel Xeon hashed channel bits).
    const auto xor_masks = collect_xor_selectors(target, parent.basis, options);
    for (auto mask : xor_masks) {
        Region left = region, right = region;
        left.selectors.push_back(Selector{mask, 0});
        right.selectors.push_back(Selector{mask, 1});
        consider(left, right, false);
    }

    // Derive boundaries from adjacent observed physical addresses. The most
    // aligned boundary in each gap includes small remapped tails without
    // scanning every possible byte or imposing a 256MiB minimum alignment.
    std::set<uint64_t> boundaries;
    std::vector<uint64_t> addresses;
    for (const auto& set : local)
        addresses.insert(addresses.end(), set.begin(), set.end());
    std::sort(addresses.begin(), addresses.end());
    for (size_t i = 1; i < addresses.size(); ++i) {
        const uint64_t different = addresses[i - 1] ^ addresses[i];
        if (!different) continue;
        const int bit = 63 - __builtin_clzll(different);
        const uint64_t boundary = addresses[i] & (UINT64_MAX << bit);
        boundaries.insert(boundary);
    }
    std::vector<uint64_t> candidates(boundaries.begin(), boundaries.end());
    std::stable_sort(candidates.begin(), candidates.end(), [](uint64_t a, uint64_t b) {
        return __builtin_ctzll(a) > __builtin_ctzll(b);
    });
    // Refinement is local to each recursive range, so finer boundaries enter
    // the search as its extent shrinks. Every candidate separates observations.
    if (candidates.size() > 512) candidates.resize(512);
    size_t interleave_checks = 0;
    for (auto boundary : candidates) {
        Region left = region, right = region;
        left.last = boundary - 1;
        right.first = boundary;
        const bool check_ilv = (__builtin_ctzll(boundary) >= 24) && (interleave_checks < 32);
        if (check_ilv) ++interleave_checks;
        consider(left, right, check_ilv);
    }
    std::stable_sort(splits.begin(), splits.end(), [](const Split& a, const Split& b) {
        if (a.loss != b.loss) return a.loss < b.loss;
        if (a.repeated != b.repeated) return a.repeated < b.repeated;
        // Favor simple physical range descriptions when the evidence ties.
        if (a.left.selectors.size() != b.left.selectors.size())
            return a.left.selectors.size() < b.left.selectors.size();
        if (a.selector_weight != b.selector_weight)
            return a.selector_weight < b.selector_weight;
        return a.imbalance < b.imbalance;
    });
    // Bounded backtracking allows a first split whose children still need
    // different mappings, without partitioning indefinitely to fit noise.
    // When the lowest-loss split fragments physical banks across a boundary
    // (repeated > 0, e.g. asymmetric 1R+2R dual-channel where only one channel
    // splits at a rank boundary), also consider lossless (repeated == 0) splits
    // so intact channels are separated before splitting the multi-rank channel.
    std::vector<size_t> trial_indices;
    auto push_unique = [&](size_t idx) {
        if (std::find(trial_indices.begin(), trial_indices.end(), idx) == trial_indices.end())
            trial_indices.push_back(idx);
    };
    if (!splits.empty() && splits[0].repeated > 0) {
        size_t added_solved = 0;
        for (size_t i = 0; i < splits.size() && added_solved < 2; ++i) {
            if (splits[i].repeated == 0 && splits[i].solves_one_side) {
                push_unique(i);
                ++added_solved;
            }
        }
    }
    const size_t base_attempts = std::min(size_t(4), splits.size());
    for (size_t i = 0; i < base_attempts; ++i) push_unique(i);

    std::vector<size_t> extra_lossless;
    if (!splits.empty() && splits[0].repeated > 0) {
        for (size_t i = 0; i < splits.size() && extra_lossless.size() < 2; ++i) {
            if (splits[i].repeated == 0 &&
                std::find(trial_indices.begin(), trial_indices.end(), i) == trial_indices.end()) {
                extra_lossless.push_back(i);
            }
        }
    }

    auto try_split = [&](size_t idx, std::vector<Region>& children) -> bool {
        const auto& sp = splits[idx];
        const BankSets* left_src = &local;
        const BankSets* right_src = &local;
        BankSets left_maj, right_maj;
        if (sp.clean_partition) {
            const bool is_sel = sp.left.selectors.size() > region.selectors.size();
            const bool ok = is_sel
                ? majority_partition_banks(local, target, sp.left.selectors.back().mask,
                                           max_allowed, left_maj, right_maj)
                : majority_partition_range(local, sp.right.first, max_allowed, left_maj, right_maj);
            if (!ok) return false;
            left_src = &left_maj;
            right_src = &right_maj;
        }
        return discover(*left_src, sp.left, options, depth + 1, children, nodes) &&
               discover(*right_src, sp.right, options, depth + 1, children, nodes) &&
               children.size() <= options.max_regions &&
               (options.max_outlier_rate == 0.0 ||
                verify_recovered_regions(local, children, options.max_outlier_rate));
    };

    bool have_best = false;
    size_t best_frag = SIZE_MAX;
    std::vector<Region> best_children;

    for (size_t idx : trial_indices) {
        if (have_best && splits[idx].repeated >= best_frag) continue;
        std::vector<Region> children;
        if (!try_split(idx, children)) continue;
        const size_t frag = count_region_fragmentation(local, children, options.max_outlier_rate);
        if (!have_best || frag < best_frag ||
            (frag == best_frag && children.size() < best_children.size())) {
            have_best = true;
            best_frag = frag;
            best_children = std::move(children);
            if (best_frag == 0 || (splits[idx].repeated == 0 && best_children.size() == 2)) break;
        }
    }
    if (have_best && best_frag > 0) {
        for (size_t idx : extra_lossless) {
            if (nodes >= options.max_nodes) break;
            std::vector<Region> children;
            if (!try_split(idx, children)) continue;
            const size_t frag = count_region_fragmentation(local, children, options.max_outlier_rate);
            if (frag < best_frag || (frag == best_frag && children.size() < best_children.size())) {
                best_frag = frag;
                best_children = std::move(children);
                if (best_frag == 0) break;
            }
        }
    }
    if (have_best) {
        result.insert(result.end(), best_children.begin(), best_children.end());
        return true;
    }
    return false;
}

// Count addresses that disagree with their bank set's dominant code within each
// elementary physical range interval (matching verify_recovered_regions).
inline std::pair<size_t, size_t> count_mismatches(const BankSets& sets, const std::vector<Region>& regions) {
    if (regions.empty()) return std::make_pair(size_t(0), size_t(0));
    const auto offsets = region_bank_offsets(regions);
    const auto cuts = range_cut_points(regions);
    size_t mismatches = 0, total = 0;
    for (const auto& set : sets) {
        std::map<uint64_t, size_t> global_freq;
        std::map<size_t, std::map<uint64_t, size_t>> by_interval;
        std::map<size_t, size_t> iv_counts;
        for (auto a : set) {
            uint64_t gid = 0;
            bool matched = false;
            for (size_t r = 0; r < regions.size(); ++r) {
                if (regions[r].contains(a)) {
                    matched = true;
                    gid = offsets[r] + regions[r].color(a);
                    break;
                }
            }
            const size_t iv = size_t(std::upper_bound(cuts.begin(), cuts.end(), a) - cuts.begin());
            ++iv_counts[iv];
            ++total;
            if (matched) {
                ++global_freq[gid];
                ++by_interval[iv][gid];
            }
        }
        uint64_t global_best_id = 0;
        size_t global_best_cnt = 0;
        for (const auto& f : global_freq) {
            if (f.second > global_best_cnt) {
                global_best_cnt = f.second;
                global_best_id = f.first;
            }
        }
        const size_t global_mism = set.size() - global_best_cnt;
        const bool has_global_dom = (global_best_cnt * 2 > set.size());
        for (const auto& ic : iv_counts) {
            const size_t count = ic.second;
            uint64_t best_id = 0;
            size_t best_cnt = 0;
            auto it = by_interval.find(ic.first);
            if (it != by_interval.end()) {
                for (const auto& f : it->second) {
                    if (f.second > best_cnt) {
                        best_cnt = f.second;
                        best_id = f.first;
                    }
                }
            }
            if (has_global_dom && best_id != global_best_id && count <= global_mism &&
                count * 20 < set.size()) {
                mismatches += count;
            } else {
                mismatches += count - best_cnt;
            }
        }
    }
    return std::make_pair(mismatches, total);
}

inline bool same_gf2_span(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b) {
    if (a.size() != b.size()) return false;
    LinearBasis ba;
    for (uint64_t m : a)
        if (!ba.add(m)) return false;
    LinearBasis bb;
    for (uint64_t m : b)
        if (!bb.add(m)) return false;
    for (uint64_t m : b)
        if (ba.add(m)) return false;
    return true;
}

// When multiple regions share the exact same GF(2) bank subspace once projected
// onto a region's observed varying bits (e.g., two ranks split at a non-power-of-two
// boundary where upper address bits are constant in the smaller region), reuse the
// richer region's projected basis so both regions display matching XOR functions.
inline void align_region_bases(const BankSets& sets, std::vector<Region>& regions) {
    const size_t n = regions.size();
    if (n < 2) return;

    std::vector<uint64_t> active(n, 0);
    std::vector<size_t> bank_counts(n, 0);
    for (size_t i = 0; i < n; ++i) {
        const BankSets local = transform_sets(restrict_sets(sets, regions[i]), regions[i]);
        bank_counts[i] = local.size();
        if (!local.empty()) {
            const uint64_t ref = local.front().front();
            uint64_t var = 0;
            for (const auto& bank : local)
                for (uint64_t addr : bank) var |= addr ^ ref;
            active[i] = var;
        }
        for (uint64_t m : regions[i].functions) active[i] |= m;
    }

    auto hier_score = [](const Region& r) -> size_t {
        return (r.channel_bits > 0 ? 8 : 0) +
               (r.subchannel_bits > 0 ? 4 : 0) +
               (r.rank_bits > 0 ? 2 : 0) +
               (r.bank_group_bits > 0 ? 1 : 0);
    };

    std::vector<size_t> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        const size_t ha = hier_score(regions[a]), hb = hier_score(regions[b]);
        if (ha != hb) return ha > hb;
        const int pa = __builtin_popcountll(active[a]), pb = __builtin_popcountll(active[b]);
        if (pa != pb) return pa > pb;
        if (bank_counts[a] != bank_counts[b]) return bank_counts[a] > bank_counts[b];
        return a < b;
    });

    auto tail_vec = [](const std::vector<uint64_t>& v, size_t k) {
        return std::vector<uint64_t>(v.end() - static_cast<std::ptrdiff_t>(k), v.end());
    };

    for (size_t ti = 1; ti < n; ++ti) {
        const size_t t = order[ti];
        Region& target = regions[t];
        const size_t m = target.functions.size();
        if (m == 0) continue;

        for (size_t ri = 0; ri < ti; ++ri) {
            const size_t r = order[ri];
            const Region& ref = regions[r];
            if (ref.functions.size() != m) continue;
            if (ref.interleave.ways != target.interleave.ways ||
                ref.interleave.shift != target.interleave.shift ||
                ref.interleave.hash_mode != target.interleave.hash_mode ||
                ref.interleave.hash_ctl != target.interleave.hash_ctl) continue;
            if ((target.bank_group_bits > 0 && ref.bank_group_bits != target.bank_group_bits) ||
                (target.rank_bits > 0 && ref.rank_bits != target.rank_bits) ||
                (target.subchannel_bits > 0 && ref.subchannel_bits != target.subchannel_bits) ||
                (target.channel_bits > 0 && ref.channel_bits != target.channel_bits)) continue;

            std::vector<uint64_t> proj(m);
            for (size_t k = 0; k < m; ++k) proj[k] = ref.functions[k] & active[t];
            if (!same_gf2_span(proj, target.functions)) continue;
            if (target.bank_group_bits > 0 &&
                !same_gf2_span(tail_vec(proj, target.bank_group_bits),
                               tail_vec(target.functions, target.bank_group_bits))) continue;
            if (target.rank_bits > 0 &&
                !same_gf2_span(tail_vec(proj, target.rank_bits),
                               tail_vec(target.functions, target.rank_bits))) continue;
            if (target.subchannel_bits > 0 &&
                !same_gf2_span(tail_vec(proj, target.subchannel_bits),
                               tail_vec(target.functions, target.subchannel_bits))) continue;
            if (target.channel_bits > 0 &&
                !same_gf2_span(tail_vec(proj, target.channel_bits),
                               tail_vec(target.functions, target.channel_bits))) continue;

            target.functions = std::move(proj);
            break;
        }
    }
}

// Detect regions that represent the exact same physical banks under a different
// addressing regime (e.g., Intel Flex Memory where Channel A spans dual-channel
// and single-channel zones). Using spanning bank sets shared across both regions,
// solve for the unique affine GF(2) isomorphism c_ref = A * c_target ^ b, align
// `target.functions` via A, and attach `alias <ref> [b]` so global bank and
// hierarchy IDs unify cleanly without double-counting spanning physical banks.
inline void unify_aliased_regions(const BankSets& sets, std::vector<Region>& regions) {
    const size_t n = regions.size();
    if (n < 2) return;
    for (auto& r : regions) {
        r.has_alias = false;
        r.alias_region = 0;
        r.alias_xor = 0;
    }

    auto tail_vec = [](const std::vector<uint64_t>& v, size_t k) {
        return std::vector<uint64_t>(v.end() - static_cast<std::ptrdiff_t>(k), v.end());
    };

    for (size_t t = 1; t < n; ++t) {
        Region& target = regions[t];
        if (target.functions.empty()) continue;
        if (target.interleave.enabled() && !target.interleave.has_channel) continue;
        const size_t m = target.functions.size();
        if (m == 0 || m > 20) continue;
        const uint64_t bank_cnt = target.bank_count();
        const size_t min_span = std::max<size_t>(size_t(2), size_t(bank_cnt / 2));

        for (size_t r = 0; r < t; ++r) {
            const Region& ref = regions[r];
            if (ref.has_alias || ref.functions.size() != m) continue;
            if (ref.interleave.enabled() && !ref.interleave.has_channel) continue;
            if (ref.bank_count() != bank_cnt) continue;

            std::vector<std::pair<uint64_t, uint64_t>> pairs;
            std::map<uint64_t, uint64_t> t_to_r, r_to_t;
            bool consistent = true;
            for (const auto& s : sets) {
                std::map<uint64_t, size_t> fr, ft;
                size_t nr = 0, nt = 0;
                for (auto a : s) {
                    if (ref.contains(a)) { ++fr[ref.color(a)]; ++nr; }
                    if (target.contains(a)) { ++ft[target.color(a)]; ++nt; }
                }
                if (nr == 0 || nt == 0) continue;
                uint64_t cr = 0, ct = 0;
                size_t br = 0, bt = 0;
                for (const auto& kv : fr) if (kv.second > br) { br = kv.second; cr = kv.first; }
                for (const auto& kv : ft) if (kv.second > bt) { bt = kv.second; ct = kv.first; }
                if (br * 2 <= nr || bt * 2 <= nt) continue;
                auto it_tr = t_to_r.find(ct);
                auto it_rt = r_to_t.find(cr);
                if (it_tr != t_to_r.end() && it_tr->second != cr) { consistent = false; break; }
                if (it_rt != r_to_t.end() && it_rt->second != ct) { consistent = false; break; }
                if (it_tr == t_to_r.end()) {
                    t_to_r[ct] = cr;
                    r_to_t[cr] = ct;
                    pairs.push_back(std::make_pair(cr, ct));
                }
            }
            if (!consistent || pairs.size() < min_span) continue;

            // Solve c_ref ^ r0 = A * (c_target ^ t0) over GF(2)^m via RREF.
            const uint64_t r0 = pairs[0].first;
            const uint64_t t0 = pairs[0].second;
            std::vector<uint64_t> row_t(m, 0), row_r(m, 0);
            size_t rank_t = 0;
            for (size_t pi = 1; pi < pairs.size(); ++pi) {
                uint64_t dt = pairs[pi].second ^ t0;
                uint64_t dr = pairs[pi].first ^ r0;
                for (int bit = int(m) - 1; bit >= 0; --bit) {
                    if (!(dt & (1ULL << bit))) continue;
                    if (row_t[size_t(bit)]) {
                        dt ^= row_t[size_t(bit)];
                        dr ^= row_r[size_t(bit)];
                    } else {
                        row_t[size_t(bit)] = dt;
                        row_r[size_t(bit)] = dr;
                        ++rank_t;
                        break;
                    }
                }
            }
            if (rank_t != m) continue;
            for (size_t j = 0; j < m; ++j) {
                for (size_t i = j + 1; i < m; ++i) {
                    if (row_t[i] & (1ULL << j)) {
                        row_t[i] ^= row_t[j];
                        row_r[i] ^= row_r[j];
                    }
                }
            }
            LinearBasis img_basis;
            size_t rank_r = 0;
            for (size_t j = 0; j < m; ++j)
                if (img_basis.add(row_r[j])) ++rank_r;
            if (rank_r != m) continue;

            auto apply_A = [&](uint64_t x) -> uint64_t {
                uint64_t y = 0;
                for (size_t j = 0; j < m; ++j)
                    if ((x >> j) & 1ULL) y ^= row_r[j];
                return y;
            };
            bool affine_ok = true;
            const uint64_t bias = r0 ^ apply_A(t0);
            for (const auto& pr : pairs) {
                if ((apply_A(pr.second) ^ bias) != pr.first) {
                    affine_ok = false;
                    break;
                }
            }
            if (!affine_ok) continue;

            std::vector<uint64_t> new_funcs(m, 0);
            for (size_t i = 0; i < m; ++i) {
                uint64_t mask = 0;
                for (size_t j = 0; j < m; ++j)
                    if ((row_r[j] >> i) & 1ULL) mask ^= target.functions[j];
                new_funcs[i] = mask;
            }
            if (!same_gf2_span(new_funcs, target.functions)) continue;

            const bool ref_has_h = (ref.bank_group_bits || ref.rank_bits ||
                                    ref.subchannel_bits || ref.channel_bits);
            const bool tgt_has_h = (target.bank_group_bits || target.rank_bits ||
                                    target.subchannel_bits || target.channel_bits);
            if (ref_has_h && tgt_has_h) {
                if (ref.bank_group_bits != target.bank_group_bits ||
                    ref.rank_bits != target.rank_bits ||
                    ref.subchannel_bits != target.subchannel_bits ||
                    ref.channel_bits != target.channel_bits) continue;
                if (target.bank_group_bits > 0 &&
                    !same_gf2_span(tail_vec(new_funcs, target.bank_group_bits),
                                   tail_vec(target.functions, target.bank_group_bits))) continue;
                if (target.rank_bits > 0 &&
                    !same_gf2_span(tail_vec(new_funcs, target.rank_bits),
                                   tail_vec(target.functions, target.rank_bits))) continue;
                if (target.subchannel_bits > 0 &&
                    !same_gf2_span(tail_vec(new_funcs, target.subchannel_bits),
                                   tail_vec(target.functions, target.subchannel_bits))) continue;
                if (target.channel_bits > 0 &&
                    !same_gf2_span(tail_vec(new_funcs, target.channel_bits),
                                   tail_vec(target.functions, target.channel_bits))) continue;
            }

            target.functions = std::move(new_funcs);
            if (ref_has_h && !tgt_has_h) {
                target.bank_group_bits = ref.bank_group_bits;
                target.rank_bits = ref.rank_bits;
                target.subchannel_bits = ref.subchannel_bits;
                target.channel_bits = ref.channel_bits;
            }
            target.has_alias = true;
            target.alias_region = r;
            target.alias_xor = bias;
            break;
        }
    }
}

inline std::vector<Region> recover(const BankSets& sets, std::vector<Region> ranges,
                                  const SolverOptions& options) {
    if (options.low < 0 || options.high > 63 || options.low > options.high)
        throw std::runtime_error("search bits must satisfy 0 <= start <= end <= 63");
    if (options.max_outlier_rate < 0.0 || options.max_outlier_rate >= 0.5)
        throw std::runtime_error("max_outlier_rate must be in [0, 0.5)");
    if (sets.empty()) throw std::runtime_error("no same-bank sets to solve");
    if (ranges.empty()) {
        ranges.push_back(Region());
    }
    std::sort(ranges.begin(), ranges.end(), [](const Region& a, const Region& b) { return a.first < b.first; });
    for (size_t i = 1; i < ranges.size(); ++i)
        if (ranges[i].first <= ranges[i - 1].last) throw std::runtime_error("overlapping input physical ranges");
    std::vector<Region> result;
    for (const auto& region : ranges) {
        size_t nodes = 0;
        if (!discover(sets, region, options, 0, result, nodes)) {
            const auto local = restrict_sets(sets, region);
            const Fit initial = fit(local, options.low, options.high, options.min_samples);
            size_t samples = 0;
            for (const auto& bank : local) samples += bank.size();
            std::ostringstream message;
            message << "cannot recover a verified mapping for [0x" << std::hex
                    << region.first << "-0x" << region.last << std::dec << "]: "
                    << local.size() << " bank fragments, " << samples << " addresses, "
                    << initial.equations << " same-bank equations; tried " << nodes << " search nodes";
            if (nodes >= options.max_nodes) message << " (node budget reached)";
            message << ". No verified partition within the search/evidence limits; "
                       "check timing sets and bit window, collect more samples, or specify physical ranges with -R";
            throw std::runtime_error(message.str());
        }
        if (result.size() > options.max_regions) throw std::runtime_error("too many mapping regions");
    }
    align_region_bases(sets, result);
    unify_aliased_regions(sets, result);
    return result;
}

struct BankGroupOptions {
    double min_absolute_delta = 1.0; // min ticks/cycles between in-group min and out-group median
    double min_sigma_gap = 2.5;      // (in_min - out_max) >= min_sigma_gap * sigma_out
    double min_relative_gap = 0.25;  // (in_min - out_max) >= min_relative_gap * (in_min - out_med)
    double min_uniformity = 0.55;    // (in_min - out_med) >= min_uniformity * (in_max - out_med)
    double min_pair_fraction = 0.75; // fraction of individual in-group pairs above midpoint
    double min_channel_delta = 1.5;  // min baseline-latency gap between distinct memory controllers
};

struct BankGroupResult {
    bool found = false;
    size_t banks_per_group = 0;
    uint64_t bank_groups = 0;
    double in_group_min = 0.0;
    double in_group_median = 0.0;
    double in_group_max = 0.0;
    double out_group_max = 0.0;
    double out_group_median = 0.0;
    double pair_separation = 0.0;
    std::vector<uint64_t> kernel;           // nonzero local bank-code XOR diffs within a bank group
    std::vector<uint64_t> functions;        // minimal-weight XOR masks spanning V_BG <= V_bank
    std::vector<uint64_t> nested_functions; // [within-BG..., BG...] nested basis spanning V_bank
    std::string diag;                       // diagnostic summary when bank-group detection fails
};

struct HierarchyResult {
    BankGroupResult bank_group;
    bool rank_found = false;
    uint64_t ranks = 0;
    size_t units_per_rank = 0;
    double rank_delta = 0.0;
    double rank_out_max = 0.0;
    bool subchannel_found = false;
    uint64_t subchannels = 0;
    size_t groups_per_subchannel = 0;
    double subchannel_delta = 0.0;
    double subchannel_out_max = 0.0;
    bool channel_found = false;
    bool channel_from_pairwise = false;
    uint64_t channels = 0;
    double channel_min_gap = 0.0;
    double channel_within_spread = 0.0;
    std::vector<uint64_t> nested_functions;
    size_t bank_group_bits = 0;
    size_t rank_bits = 0;
    size_t subchannel_bits = 0;
    size_t channel_bits = 0;
    std::string diag;
};

inline double median_double(std::vector<double> values) {
    if (values.empty()) return 0.0;
    std::sort(values.begin(), values.end());
    const size_t n = values.size();
    return (n & 1) ? values[n / 2] : 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

namespace detail {

struct PairwiseSubspace {
    bool found = false;
    size_t kernel_dim = 0;
    size_t group_size = 0;
    double in_min = 0.0;
    double in_med = 0.0;
    double in_max = 0.0;
    double out_max = 0.0;
    double out_med = 0.0;
    double pair_sep = 0.0;
    std::vector<uint64_t> kernel; // nonzero diffs in F_2^dim
    std::string fail_diag;        // diagnostic for XOR-closed candidates that fail statistical checks
};

// Detect a closed GF(2) kernel subspace K <= F_2^dim whose pairwise timing
// deltas are uniformly elevated above all out-of-kernel XOR diffs.
inline PairwiseSubspace detect_pairwise_subspace(
    const std::map<uint64_t, std::vector<double>>& diffs,
    size_t dim, size_t unit_count, const BankGroupOptions& options,
    size_t max_kernel_dim = 4, size_t min_kernel_dim = 1) {
    PairwiseSubspace best;
    if (dim < 2 || diffs.size() < 3) return best;

    std::vector<std::pair<double, uint64_t>> ranked;
    ranked.reserve(diffs.size());
    for (const auto& kv : diffs)
        ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    const size_t min_r = std::max<size_t>(1, min_kernel_dim);
    const size_t max_r = std::min<size_t>(max_kernel_dim, dim - 1);
    double best_gap = -1.0;

    for (size_t r = min_r; r <= max_r; ++r) {
        const size_t k = size_t(1) << r;
        const size_t k_nz = k - 1;
        if (ranked.size() < k_nz + 2) break;

        std::set<uint64_t> kset;
        kset.insert(0);
        for (size_t i = 0; i < k_nz; ++i) kset.insert(ranked[i].second);

        bool closed = true;
        for (auto x : kset) {
            for (auto y : kset) {
                if (!kset.count(x ^ y)) {
                    closed = false;
                    break;
                }
            }
            if (!closed) break;
        }
        if (!closed) continue;

        if (unit_count >= 8) {
            bool enough_pairs = true;
            for (size_t i = 0; i < k_nz; ++i)
                if (diffs.at(ranked[i].second).size() < 2) enough_pairs = false;
            if (!enough_pairs) continue;
        }

        std::vector<double> in_vals(k_nz), out_vals;
        for (size_t i = 0; i < k_nz; ++i) in_vals[i] = ranked[i].first;
        out_vals.reserve(ranked.size() - k_nz);
        for (size_t i = k_nz; i < ranked.size(); ++i) out_vals.push_back(ranked[i].first);

        const double in_max = in_vals.front();
        const double in_min = in_vals.back();
        const double in_med = median_double(in_vals);
        const double out_max = out_vals.front();
        const double out_med = median_double(out_vals);

        std::vector<double> abs_dev;
        abs_dev.reserve(out_vals.size());
        for (double v : out_vals) abs_dev.push_back(std::fabs(v - out_med));
        const double sigma_out = 1.4826 * median_double(abs_dev);

        const double gap = in_min - out_max;
        const double lift = in_min - out_med;
        const double peak_lift = in_max - out_med;

        const double req_sigma = (k == 2) ? std::max(4.0, options.min_sigma_gap) : options.min_sigma_gap;
        const double req_rel = (k == 2) ? std::max(0.40, options.min_relative_gap) : options.min_relative_gap;
        const double req_pair = (k == 2) ? std::max(0.85, options.min_pair_fraction) : options.min_pair_fraction;

        const double mid = 0.5 * (in_min + out_max);
        size_t in_above = 0, in_total = 0;
        size_t out_below = 0, out_total = 0;
        for (size_t i = 0; i < ranked.size(); ++i) {
            const auto& vec = diffs.at(ranked[i].second);
            if (i < k_nz) {
                for (double v : vec) {
                    if (v > mid) ++in_above;
                    ++in_total;
                }
            } else {
                for (double v : vec) {
                    if (v < mid) ++out_below;
                    ++out_total;
                }
            }
        }
        const double in_frac = in_total ? double(in_above) / double(in_total) : 0.0;
        const double out_frac = out_total ? double(out_below) / double(out_total) : 0.0;

        // A dual-rank sub-channel exhibits two elevated levels inside the same
        // XOR-closed kernel K: same-rank diff-BG (lower) and cross-rank write
        // turnaround (higher coset, not itself XOR-closed). Allow bypassing
        // uniformity only when no smaller XOR-closed candidate matched and the
        // cliff above out-of-kernel diffs is overwhelming.
        const bool dual_rank_coset_ok =
            !best.found && k >= 4 &&
            gap >= 10.0 * sigma_out && gap >= 0.80 * lift &&
            in_frac >= 0.95 && out_frac >= 0.90;

        // When an unseparated parent tier (e.g. a 64-bank DDR5 sub-channel plateau)
        // elevates out_max far above the cross-channel out_med, gap / lift is
        // compressed even though the XOR-closed k == 4 bank-group subspace stands
        // cleanly above the parent plateau with overwhelming per-pair separation.
        // Restrict to k == 4 so L2 does not prematurely pick a sub-channel (k >= 8)
        // ahead of its enclosing channel subspace. When the parent plateau is
        // overwhelming (>= 10*sigma_out) and pair separation is near-total (>= 98%),
        // allow tighter gap compression down to 8% of lift (and 0.75 * min_absolute_delta)
        // for 2DPC DDR5 where cross-rank turnaround elevates out_max near the lowest
        // same-BG diff.
        const bool nested_tier_tight_ok =
            k == 4 &&
            (out_max - out_med) >= std::max(2.0 * options.min_absolute_delta, 10.0 * sigma_out) &&
            gap >= std::max(0.75 * options.min_absolute_delta, std::max(3.0, options.min_sigma_gap) * sigma_out) &&
            gap >= 0.08 * lift &&
            in_frac >= 0.98 && out_frac >= 0.98;
        const bool nested_tier_rel_ok =
            nested_tier_tight_ok ||
            (k == 4 &&
             (out_max - out_med) >= std::max(2.0 * options.min_absolute_delta, 4.0 * sigma_out) &&
             gap >= std::max(options.min_absolute_delta, std::max(3.0, options.min_sigma_gap) * sigma_out) &&
             gap >= 0.15 * lift &&
             in_frac >= 0.95 && out_frac >= 0.95);

        // Non-contending (out) pairs often cluster tightly at the latency floor
        // while contending (in) pairs have wider quantization/queueing spread,
        // placing the symmetric midpoint disproportionately close to the in-group
        // lower tail. When the XOR-closed median cliff is overwhelming (>= 5*sigma,
        // >= 50% relative gap) and out-group purity is high (>= 90%), accept
        // strong balanced separation (at least +2.5% above the baseline average)
        // with in_frac within 10% of req_pair. Note that at out_frac == 90%,
        // balanced >= 82.5% still requires in_frac >= 75% (no relaxation).
        const bool tight_out_pair_ok =
            k >= 4 &&
            gap >= std::max(2.0 * options.min_absolute_delta, 5.0 * sigma_out) &&
            gap >= 0.50 * lift &&
            out_frac >= 0.90 &&
            in_frac >= std::max(0.65, req_pair - 0.10) &&
            0.5 * (in_frac + out_frac) >= 0.5 * (req_pair + 0.85) + 0.025;

        const char* fail_reason = nullptr;
        if (lift < options.min_absolute_delta || gap <= 0.0) fail_reason = "lift/gap";
        else if (gap < req_sigma * sigma_out) fail_reason = "sigma_gap";
        else if (gap < req_rel * lift && !nested_tier_rel_ok) fail_reason = "rel_gap";
        else if (peak_lift > 0.0 && lift < options.min_uniformity * peak_lift && !dual_rank_coset_ok)
            fail_reason = "uniformity";
        else if ((in_frac < req_pair || out_frac < 0.85) && !tight_out_pair_ok) fail_reason = "pair_sep";

        if (fail_reason) {
            std::ostringstream fd;
            fd << "  candidate k=" << k << " (XOR-closed) failed " << fail_reason
               << ": in=[" << std::fixed << std::setprecision(1) << in_min << ".." << in_max
               << "] out_max=" << out_max << " out_med=" << out_med
               << " sigma=" << sigma_out
               << " in_frac=" << (100.0 * in_frac) << "% out_frac=" << (100.0 * out_frac) << "%\n";
            best.fail_diag += fd.str();
            continue;
        }

        if (gap > best_gap) {
            best_gap = gap;
            best.found = true;
            best.kernel_dim = r;
            best.group_size = k;
            best.in_min = in_min;
            best.in_med = in_med;
            best.in_max = in_max;
            best.out_max = out_max;
            best.out_med = out_med;
            best.pair_sep = in_frac;
            best.kernel.assign(kset.begin(), kset.end());
            best.kernel.erase(best.kernel.begin()); // drop 0
        }
    }
    return best;
}

struct DualRankCoset {
    bool found = false;
    size_t rank_kernel_dim = 0;   // q: 2^q units per rank
    size_t units_per_rank = 0;    // 2^q
    size_t units_per_parent = 0;  // 2^(q+1)
    double coset_min = 0.0;
    double coset_med = 0.0;
    double coset_max = 0.0;
    double rest_max = 0.0;        // highest diff outside C (usually same-rank same-parent)
    double out_max = 0.0;         // highest diff outside K_parent (cross-channel/SC)
    double out_med = 0.0;
    std::vector<uint64_t> rank_kernel;   // nonzero diffs in K_rank (size 2^q - 1)
    std::vector<uint64_t> parent_kernel; // nonzero diffs in K_parent = K_rank U C (size 2^(q+1) - 1)
    std::string fail_diag;
};

// Detect a dual-rank cross-rank turnaround affine coset C = r ^ K_rank sitting at
// the top of `diffs` (e.g. LPDDR4/DDR3 cross-rank tRTRS inside each channel, or
// dual-rank DDR4/DDR5 cross-rank turnaround inside each sub-channel/channel).
// Because C is an affine coset (0 not in C), its translate K_rank = r ^ C is a
// q-dimensional GF(2) subspace (same-rank units), and K_parent = K_rank U C is a
// (q+1)-dimensional GF(2) subspace (same-channel/sub-channel units).
inline DualRankCoset detect_dual_rank_coset(
    const std::map<uint64_t, std::vector<double>>& diffs,
    size_t dim, size_t unit_count, const BankGroupOptions& options,
    size_t min_q = 2, size_t max_q = 4) {
    DualRankCoset best;
    if (dim < min_q + 1 || diffs.size() < (size_t(1) << min_q) + 1) return best;

    std::vector<std::pair<double, uint64_t>> ranked;
    ranked.reserve(diffs.size());
    for (const auto& kv : diffs)
        ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    const size_t hi_q = std::min<size_t>(max_q, dim - 1);
    double best_gap = -1.0;

    for (size_t q = min_q; q <= hi_q; ++q) {
        const size_t k_rk = size_t(1) << q;
        const size_t k_parent = k_rk << 1;
        if (ranked.size() < k_rk + 2) break;

        const uint64_t r = ranked[0].second;
        std::set<uint64_t> cset, rk_set;
        for (size_t i = 0; i < k_rk; ++i) {
            cset.insert(ranked[i].second);
            rk_set.insert(r ^ ranked[i].second);
        }
        if (rk_set.size() != k_rk) continue;

        bool closed = true;
        for (auto x : rk_set) {
            for (auto y : rk_set) {
                if (!rk_set.count(x ^ y)) {
                    closed = false;
                    break;
                }
            }
            if (!closed) break;
        }
        if (!closed) continue;

        if (unit_count >= 8) {
            bool enough_pairs = true;
            for (size_t i = 0; i < k_rk; ++i)
                if (diffs.at(ranked[i].second).size() < 2) enough_pairs = false;
            if (!enough_pairs) continue;
        }

        std::set<uint64_t> parent_set = rk_set;
        parent_set.insert(cset.begin(), cset.end());

        std::vector<double> coset_vals(k_rk), sr_vals, out_vals;
        for (size_t i = 0; i < k_rk; ++i) coset_vals[i] = ranked[i].first;
        for (size_t i = k_rk; i < ranked.size(); ++i) {
            const uint64_t d = ranked[i].second;
            if (rk_set.count(d)) sr_vals.push_back(ranked[i].first);
            else out_vals.push_back(ranked[i].first);
        }

        const bool single_parent = (q + 1 == dim);
        const std::vector<double>& ref_vals = single_parent ? sr_vals : out_vals;
        if (ref_vals.size() < 2) continue;

        const double coset_max = coset_vals.front();
        const double coset_min = coset_vals.back();
        const double coset_med = median_double(coset_vals);
        const double rest_max = ranked[k_rk].first;
        const double out_max = ref_vals.front();
        const double out_med = median_double(ref_vals);

        std::vector<double> abs_dev;
        abs_dev.reserve(ref_vals.size());
        for (double v : ref_vals) abs_dev.push_back(std::fabs(v - out_med));
        const double sigma_out = 1.4826 * median_double(abs_dev);

        const double lift = coset_min - out_med;
        const double peak_lift = coset_max - out_med;
        const double coset_gap = coset_min - rest_max;
        const double out_gap = coset_min - out_max;

        const double mid = 0.5 * (coset_min + out_max);
        size_t in_above = 0, in_total = 0;
        size_t out_below = 0, out_total = 0;
        for (size_t i = 0; i < ranked.size(); ++i) {
            const uint64_t d = ranked[i].second;
            const auto& vec = diffs.at(d);
            if (i < k_rk) {
                for (double v : vec) {
                    if (v > mid) ++in_above;
                    ++in_total;
                }
            } else if (single_parent ? (rk_set.count(d) != 0) : (parent_set.count(d) == 0)) {
                for (double v : vec) {
                    if (v < mid) ++out_below;
                    ++out_total;
                }
            }
        }
        const double in_frac = in_total ? double(in_above) / double(in_total) : 0.0;
        const double out_frac = out_total ? double(out_below) / double(out_total) : 0.0;

        const double req_in = (k_rk >= 8) ? 0.70 : 0.80;
        const double req_out = (k_rk >= 8) ? 0.75 : 0.85;
        const double req_sigma = std::max(3.0, options.min_sigma_gap);
        // Large affine cosets (k_rk >= 8, random closure probability < 1e-6) on
        // x86 clflush can exhibit wide L3-slice routing spread within the coset
        // while still standing far above all same-rank diffs; relax uniformity
        // from 0.55 to 0.35 when the cliff above rest_max exceeds 50% of lift.
        const double req_unif = (k_rk >= 8 && coset_gap >= 0.50 * lift)
                                    ? std::min(options.min_uniformity, 0.35)
                                    : options.min_uniformity;
        const bool strong_coset_cliff =
            k_rk >= 16 &&
            coset_gap >= 10.0 * sigma_out && coset_gap >= 0.80 * lift &&
            in_frac >= 0.95 && out_frac >= 0.90;

        const char* fail_reason = nullptr;
        if (lift < std::max(2.0, options.min_absolute_delta) || coset_gap <= 0.0 || out_gap <= 0.0)
            fail_reason = "lift/gap";
        else if (coset_gap < std::max(options.min_absolute_delta, options.min_relative_gap * lift))
            fail_reason = "rel_gap";
        else if (coset_gap < req_sigma * sigma_out)
            fail_reason = "sigma_gap";
        else if (peak_lift > 0.0 && lift < req_unif * peak_lift && !strong_coset_cliff)
            fail_reason = "uniformity";
        else if (!single_parent && !sr_vals.empty() &&
                 median_double(sr_vals) < out_med - std::max(1.0, 2.0 * sigma_out))
            fail_reason = "sr_sanity";
        else if (in_frac < req_in || out_frac < req_out)
            fail_reason = "pair_sep";

        if (fail_reason) {
            std::ostringstream fd;
            fd << "  coset k_rk=" << k_rk << " (k_parent=" << k_parent
               << ", affine-closed) failed " << fail_reason
               << ": coset=[" << std::fixed << std::setprecision(1) << coset_min << ".." << coset_max
               << "] rest_max=" << rest_max << " out_max=" << out_max << " out_med=" << out_med
               << " sigma=" << sigma_out
               << " in_frac=" << (100.0 * in_frac) << "% out_frac=" << (100.0 * out_frac) << "%\n";
            best.fail_diag += fd.str();
            continue;
        }

        if (coset_gap > best_gap) {
            best_gap = coset_gap;
            best.found = true;
            best.rank_kernel_dim = q;
            best.units_per_rank = k_rk;
            best.units_per_parent = k_parent;
            best.coset_min = coset_min;
            best.coset_med = coset_med;
            best.coset_max = coset_max;
            best.rest_max = rest_max;
            best.out_max = out_max;
            best.out_med = out_med;
            best.rank_kernel.assign(rk_set.begin(), rk_set.end());
            best.rank_kernel.erase(best.rank_kernel.begin()); // drop 0
            best.parent_kernel.assign(parent_set.begin(), parent_set.end());
            best.parent_kernel.erase(best.parent_kernel.begin()); // drop 0
        }
    }
    return best;
}

// Given an already-detected parent subspace kernel `parent_kernel` (size 2^(q+1) - 1,
// q >= 2), check whether its top 2^q diffs form an exact cross-rank affine coset
// cleanly elevated above its bottom (2^q - 1) same-rank diffs.
inline DualRankCoset detect_rank_split_in_kernel(
    const std::map<uint64_t, std::vector<double>>& diffs,
    const std::vector<uint64_t>& parent_kernel,
    const BankGroupOptions& options) {
    DualRankCoset res;
    const size_t k_parent = parent_kernel.size() + 1;
    if (k_parent < 8 || (k_parent & (k_parent - 1)) != 0) return res;
    const size_t k_rk = k_parent >> 1;
    size_t q = 0;
    for (size_t v = k_rk; v > 1; v >>= 1) ++q;

    std::vector<std::pair<double, uint64_t>> ranked;
    ranked.reserve(parent_kernel.size());
    for (uint64_t d : parent_kernel) {
        auto it = diffs.find(d);
        if (it == diffs.end() || it->second.empty()) return res;
        ranked.push_back(std::make_pair(median_double(it->second), d));
    }
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    const uint64_t r = ranked[0].second;
    std::set<uint64_t> rk_set;
    for (size_t i = 0; i < k_rk; ++i) rk_set.insert(r ^ ranked[i].second);
    if (rk_set.size() != k_rk) return res;
    for (auto x : rk_set)
        for (auto y : rk_set)
            if (!rk_set.count(x ^ y)) return res;

    std::vector<double> coset_vals(k_rk), sr_vals;
    for (size_t i = 0; i < k_rk; ++i) coset_vals[i] = ranked[i].first;
    sr_vals.reserve(k_rk - 1);
    for (size_t i = k_rk; i < ranked.size(); ++i) sr_vals.push_back(ranked[i].first);

    const double coset_max = coset_vals.front();
    const double coset_min = coset_vals.back();
    const double coset_med = median_double(coset_vals);
    const double sr_max = sr_vals.front();
    const double sr_med = median_double(sr_vals);

    std::vector<double> abs_dev;
    abs_dev.reserve(sr_vals.size());
    for (double v : sr_vals) abs_dev.push_back(std::fabs(v - sr_med));
    const double sigma_sr = 1.4826 * median_double(abs_dev);

    const double gap = coset_min - sr_max;
    const double lift = coset_min - sr_med;
    const double peak_lift = coset_max - sr_med;
    if (lift < std::max(1.5, options.min_absolute_delta) || gap <= 0.0) return res;
    if (gap < std::max(options.min_absolute_delta, options.min_relative_gap * lift)) return res;
    if (gap < std::max(3.0, options.min_sigma_gap) * sigma_sr) return res;
    if (peak_lift > 0.0 && lift < options.min_uniformity * peak_lift) return res;

    const double mid = 0.5 * (coset_min + sr_max);
    size_t in_above = 0, in_total = 0, out_below = 0, out_total = 0;
    for (size_t i = 0; i < ranked.size(); ++i) {
        const auto& vec = diffs.at(ranked[i].second);
        if (i < k_rk) {
            for (double v : vec) { if (v > mid) ++in_above; ++in_total; }
        } else {
            for (double v : vec) { if (v < mid) ++out_below; ++out_total; }
        }
    }
    const double in_frac = in_total ? double(in_above) / double(in_total) : 0.0;
    const double out_frac = out_total ? double(out_below) / double(out_total) : 0.0;
    if (in_frac < 0.75 || out_frac < 0.75) return res;

    res.found = true;
    res.rank_kernel_dim = q;
    res.units_per_rank = k_rk;
    res.units_per_parent = k_parent;
    res.coset_min = coset_min;
    res.coset_med = coset_med;
    res.coset_max = coset_max;
    res.rest_max = sr_max;
    res.out_max = sr_max;
    res.out_med = sr_med;
    res.rank_kernel.assign(rk_set.begin(), rk_set.end());
    res.rank_kernel.erase(res.rank_kernel.begin()); // drop 0
    res.parent_kernel = parent_kernel;
    return res;
}

struct FastRankBgResult {
    bool found = false;
    size_t bg_kernel_dim = 0;    // 2 (4 banks/BG)
    size_t rank_kernel_dim = 0;  // 3..5 (8, 16, or 32 banks/rank)
    size_t banks_per_group = 0;
    size_t banks_per_rank = 0;
    double fast_med = 0.0;
    double fast_max = 0.0;
    double bg_min = 0.0;
    double bg_med = 0.0;
    double bg_max = 0.0;
    double xrk_min = 0.0;
    double xrk_med = 0.0;
    double bg_pair_sep = 0.0;
    std::vector<uint64_t> bg_kernel;   // nonzero diffs in K_BG (size 3)
    std::vector<uint64_t> rank_kernel; // nonzero diffs in K_rank (size 2^r_rk - 1)
    std::string fail_diag;
};

// Detect simultaneous Bank-Group (K_BG, size 4) and Rank (K_rank, size 8/16/32)
// subspaces on multi-rank DDR4/DDR5 channels where same-BG tCCD_L and cross-rank
// tRTRS streaming-read penalties have comparable magnitude, leaving only the
// same-rank different-BG diffs F = K_rank \ K_BG in the fast lower tier.
// Algebraically, span(F) == K_rank (dimension r_rk) and K_rank \ F == K_BG
// (an exact 2D XOR-closed subspace whose 3 nonzero diffs sit in the slow tier
// alongside all cross-rank diffs outside K_rank).
//
// When a BG bit falls inside a 4 KB page (e.g. Intel DDR4 BG0 = bit 7^14 or 6^13),
// hardware L2 spatial/adjacent-line prefetchers on two streaming cores can cause
// cross-core row-buffer conflicts on the intra-page sibling bank diff (`in_page_diffs`),
// elevating that specific diff out of F. Allowing up to `min(3, in_page_diffs.size())`
// missing elements of `K_rank \ F` provided they all lie in `in_page_diffs` and the
// remaining 3 nonzero elements of `K_rank \ F` form a unique XOR-closed K_BG handles
// this cleanly without weakening algebraic self-verification.
inline FastRankBgResult detect_fast_rank_bg_pair(
    const std::map<uint64_t, std::vector<double>>& diffs,
    size_t dim, size_t unit_count, const BankGroupOptions& options,
    const std::set<uint64_t>* in_page_diffs = nullptr) {
    FastRankBgResult best;
    if (dim < 4 || diffs.size() < 12) return best;

    std::vector<std::pair<double, uint64_t>> ranked_asc;
    ranked_asc.reserve(diffs.size());
    for (const auto& kv : diffs)
        ranked_asc.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked_asc.begin(), ranked_asc.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first < b.first;
              });

    const size_t r_bg = 2;
    const size_t k_bg = 4;
    const size_t max_r_rk = std::min<size_t>(5, dim - 1);
    const size_t max_alias_avail = in_page_diffs ? std::min<size_t>(3, in_page_diffs->size()) : 0;
    double best_gap = -1.0;

    for (size_t r_rk = 3; r_rk <= max_r_rk; ++r_rk) {
        const size_t k_rk = size_t(1) << r_rk;
        const size_t n_fast = k_rk - k_bg;
        // Require at least k_rk / 2 observed cross-rank diffs outside K_rank.
        if (ranked_asc.size() < k_rk + (k_rk / 2)) continue;

        const size_t max_alias = (k_rk >= 16) ? std::min(max_alias_avail, n_fast - 8) : 0;
        bool matched_this_r = false;

        for (size_t n_alias = 0; n_alias <= max_alias && !matched_this_r; ++n_alias) {
            const size_t n_clean = n_fast - n_alias;
            std::set<uint64_t> fset;
            LinearBasis kb;
            std::vector<uint64_t> basis_vecs;
            for (size_t i = 0; i < n_clean; ++i) {
                const uint64_t d = ranked_asc[i].second;
                fset.insert(d);
                if (kb.add(d)) basis_vecs.push_back(d);
            }
            if (basis_vecs.size() != r_rk) continue;

            // Enumerate all k_rk elements of K_rank = span(F_clean).
            std::set<uint64_t> rk_set;
            for (size_t mask = 0; mask < k_rk; ++mask) {
                uint64_t v = 0;
                for (size_t b = 0; b < r_rk; ++b)
                    if (mask & (size_t(1) << b)) v ^= basis_vecs[b];
                rk_set.insert(v);
            }
            if (rk_set.size() != k_rk) continue;

            // Collect nonzero missing elements of K_rank \ F_clean (size 3 + n_alias).
            std::vector<uint64_t> missing;
            bool has_zero = false;
            for (uint64_t v : rk_set) {
                if (fset.count(v)) continue;
                if (v == 0) has_zero = true;
                else missing.push_back(v);
            }
            if (!has_zero || missing.size() != (k_bg - 1) + n_alias) continue;

            // Find the unique XOR-closed triple K_BG* = {b1, b2, b1^b2} inside `missing`,
            // and require every remaining element of `missing \ K_BG*` to be an in-page
            // prefetcher-alias diff from `in_page_diffs`.
            std::vector<uint64_t> bg_nz;
            size_t triple_cnt = 0;
            for (size_t i = 0; i < missing.size(); ++i) {
                for (size_t j = i + 1; j < missing.size(); ++j) {
                    const uint64_t x = missing[i] ^ missing[j];
                    for (size_t l = j + 1; l < missing.size(); ++l) {
                        if (missing[l] == x) {
                            ++triple_cnt;
                            bg_nz = {missing[i], missing[j], missing[l]};
                        }
                    }
                }
            }
            if (triple_cnt != 1) continue;

            std::set<uint64_t> bg_set(bg_nz.begin(), bg_nz.end());
            std::set<uint64_t> alias_set;
            bool alias_ok = true;
            for (uint64_t v : missing) {
                if (bg_set.count(v)) continue;
                if (!in_page_diffs || !in_page_diffs->count(v)) {
                    alias_ok = false;
                    break;
                }
                alias_set.insert(v);
            }
            if (!alias_ok || alias_set.size() != n_alias) continue;

            // Verify all 3 nonzero BG diffs exist in `diffs` and have adequate pair counts.
            bool bg_ok = true;
            for (uint64_t b : bg_nz) {
                auto it = diffs.find(b);
                if (it == diffs.end() || it->second.empty() ||
                    (unit_count >= 8 && it->second.size() < 2)) {
                    bg_ok = false;
                    break;
                }
            }
            if (!bg_ok) continue;
            if (unit_count >= 8) {
                bool f_ok = true;
                for (uint64_t f : fset) {
                    if (diffs.at(f).size() < 2) { f_ok = false; break; }
                }
                if (!f_ok) continue;
            }

            std::vector<double> fast_vals, bg_vals, xrk_vals;
            fast_vals.reserve(n_clean);
            bg_vals.reserve(bg_nz.size());
            for (const auto& item : ranked_asc) {
                const uint64_t d = item.second;
                if (fset.count(d)) fast_vals.push_back(item.first);
                else if (bg_set.count(d)) bg_vals.push_back(item.first);
                else if (alias_set.count(d)) continue;
                else xrk_vals.push_back(item.first);
            }
            if (xrk_vals.size() < k_rk / 2) continue;

            const double fast_max = fast_vals.back();
            const double fast_med = median_double(fast_vals);
            std::vector<double> abs_dev;
            abs_dev.reserve(fast_vals.size());
            for (double v : fast_vals) abs_dev.push_back(std::fabs(v - fast_med));
            const double sigma_fast = 1.4826 * median_double(abs_dev);

            std::sort(bg_vals.begin(), bg_vals.end());
            std::sort(xrk_vals.begin(), xrk_vals.end());
            const double bg_min = bg_vals.front();
            const double bg_med = median_double(bg_vals);
            const double bg_max = bg_vals.back();
            const double xrk_min = xrk_vals.front();
            const double xrk_med = median_double(xrk_vals);

            const double slow_min = std::min(bg_min, xrk_min);
            const double gap = slow_min - fast_max;
            const double bg_lift = bg_min - fast_med;
            const double xrk_lift = xrk_min - fast_med;
            const double min_lift = std::min(bg_lift, xrk_lift);
            const double bg_peak_lift = bg_max - fast_med;

            const double mid = 0.5 * (fast_max + slow_min);
            size_t fast_below = 0, fast_total = 0;
            size_t bg_above = 0, bg_total = 0;
            size_t xrk_above = 0, xrk_total = 0;
            for (const auto& item : ranked_asc) {
                const uint64_t d = item.second;
                if (alias_set.count(d)) continue;
                const auto& vec = diffs.at(d);
                if (fset.count(d)) {
                    for (double v : vec) { if (v < mid) ++fast_below; ++fast_total; }
                } else if (bg_set.count(d)) {
                    for (double v : vec) { if (v > mid) ++bg_above; ++bg_total; }
                } else {
                    for (double v : vec) { if (v > mid) ++xrk_above; ++xrk_total; }
                }
            }
            const double fast_frac = fast_total ? double(fast_below) / double(fast_total) : 0.0;
            const double bg_frac = bg_total ? double(bg_above) / double(bg_total) : 0.0;
            const double xrk_frac = xrk_total ? double(xrk_above) / double(xrk_total) : 0.0;

            // Require stricter thresholds for small n_fast == 4 (k_rk == 8).
            // Do not enforce uniformity on xrk_vals because 2-DIMM-per-channel
            // 4-rank channels can legitimately have two cross-rank levels
            // (within-DIMM vs cross-DIMM turnaround).
            const double req_sigma = (n_fast == 4) ? std::max(4.0, options.min_sigma_gap)
                                                   : std::max(3.0, options.min_sigma_gap);
            const double req_fast = (n_fast == 4) ? 0.85 : 0.75;

            const char* fail_reason = nullptr;
            if (min_lift < std::max(2.0, options.min_absolute_delta) || gap <= 0.0)
                fail_reason = "lift/gap";
            else if (gap < std::max(options.min_absolute_delta, options.min_relative_gap * min_lift))
                fail_reason = "rel_gap";
            else if (gap < req_sigma * sigma_fast)
                fail_reason = "sigma_gap";
            else if (bg_peak_lift > 0.0 && bg_lift < options.min_uniformity * bg_peak_lift)
                fail_reason = "bg_uniformity";
            else if (fast_frac < req_fast || bg_frac < options.min_pair_fraction || xrk_frac < 0.75)
                fail_reason = "pair_sep";

            if (fail_reason) {
                std::ostringstream fd;
                fd << "  fast-rank+bg k_rk=" << k_rk << " (k_bg=4, alias=" << n_alias << ", bg_k={0x"
                   << std::hex << bg_nz[0] << ",0x" << bg_nz[1] << ",0x" << bg_nz[2] << "}" << std::dec
                   << ") failed " << fail_reason
                   << ": fast=[" << std::fixed << std::setprecision(1) << ranked_asc.front().first
                   << ".." << fast_max << " med=" << fast_med
                   << "] bg=[" << bg_min << ".." << bg_max << "] xrk_min=" << xrk_min
                   << " sigma_f=" << sigma_fast
                   << " fast_frac=" << (100.0 * fast_frac) << "% bg_frac=" << (100.0 * bg_frac)
                   << "% xrk_frac=" << (100.0 * xrk_frac) << "%\n";
                best.fail_diag += fd.str();
                continue;
            }

            matched_this_r = true;
            if (gap > best_gap) {
                best_gap = gap;
                best.found = true;
                best.bg_kernel_dim = r_bg;
                best.rank_kernel_dim = r_rk;
                best.banks_per_group = k_bg;
                best.banks_per_rank = k_rk;
                best.fast_med = fast_med;
                best.fast_max = fast_max;
                best.bg_min = bg_min;
                best.bg_med = bg_med;
                best.bg_max = bg_max;
                best.xrk_min = xrk_min;
                best.xrk_med = xrk_med;
                best.bg_pair_sep = bg_frac;
                best.bg_kernel = bg_nz;
                best.rank_kernel.assign(rk_set.begin(), rk_set.end());
                best.rank_kernel.erase(best.rank_kernel.begin()); // drop 0
            }
        }
    }
    if (!best.found && !ranked_asc.empty()) {
        std::ostringstream ds;
        ds << "L1(fast) bottom diffs:";
        for (size_t i = 0; i < ranked_asc.size() && i < 16; ++i) {
            ds << " 0x" << std::hex << ranked_asc[i].second << std::dec
               << "=" << std::showpos << std::fixed << std::setprecision(1) << ranked_asc[i].first
               << std::noshowpos;
        }
        ds << "\n";
        best.fail_diag = ds.str() + best.fail_diag;
    }
    return best;
}

struct SlowRankBgChResult {
    bool found = false;
    size_t bg_kernel_dim = 0;     // 2 (4 banks/BG)
    size_t rank_kernel_dim = 0;   // 3..5 (8, 16, or 32 banks/rank)
    size_t parent_kernel_dim = 0; // rank_kernel_dim + 1..2 (2R or 4R per channel/sub-channel)
    size_t banks_per_group = 0;
    size_t banks_per_rank = 0;
    size_t banks_per_parent = 0;
    double fast_med = 0.0;
    double fast_max = 0.0;
    double bg_min = 0.0;
    double bg_med = 0.0;
    double bg_max = 0.0;
    double xrk_min = 0.0;
    double xrk_med = 0.0;
    double xrk_max = 0.0;
    double bg_pair_sep = 0.0;
    std::vector<uint64_t> bg_kernel;     // nonzero diffs in K_BG (size 3)
    std::vector<uint64_t> rank_kernel;   // nonzero diffs in K_rank (size 2^r_rk - 1)
    std::vector<uint64_t> parent_kernel; // nonzero diffs in K_parent (size 2^r_p - 1)
    std::string fail_diag;
};

// Detect simultaneous Bank-Group (K_BG, size 4), Rank (K_rank, size 8/16/32), and
// enclosing Channel/Sub-channel (K_parent = K_rank + 2R/4R cosets, strictly smaller
// than F_2^dim) from the TOP slow diffs on multi-channel multi-rank DDR4/DDR5
// regions when channels have not yet been separated:
//   - Same-channel same-BG diffs (K_BG*, size 3) and same-channel cross-rank diffs
//     (K_parent \ K_rank, size (R - 1) * k_rk) sit together in the slow tier S.
//   - Both same-channel same-rank diff-BG diffs (M = K_rank \ K_BG) and all
//     cross-channel diffs (F_2^dim \ K_parent) sit in the fast lower tier.
// Algebraically:
//   1. span(S) == K_parent (dim r_p = r_rk + t < dim, size k_p = R * k_rk),
//   2. M = K_parent \ (S U {0}) has span(M) == K_rank (dim r_rk, size k_rk),
//   3. K_rank \ (M U {0}) contains the unique XOR-closed 2D triple K_BG* (plus
//      any optional in-page prefetcher-alias diffs in `in_page_diffs`).
inline SlowRankBgChResult detect_slow_rank_bg_ch_triple(
    const std::map<uint64_t, std::vector<double>>& diffs,
    size_t dim, size_t unit_count, const BankGroupOptions& options,
    const std::set<uint64_t>* in_page_diffs = nullptr) {
    SlowRankBgChResult best;
    if (dim < 5 || diffs.size() < 20) return best;

    std::vector<std::pair<double, uint64_t>> ranked_desc;
    ranked_desc.reserve(diffs.size());
    for (const auto& kv : diffs)
        ranked_desc.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked_desc.begin(), ranked_desc.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    const size_t r_bg = 2;
    const size_t k_bg = 4;
    const size_t max_r_rk = std::min<size_t>(5, dim - 2);
    const size_t max_alias_avail = in_page_diffs ? std::min<size_t>(3, in_page_diffs->size()) : 0;
    double best_gap = -1.0;

    for (size_t r_rk = 3; r_rk <= max_r_rk; ++r_rk) {
        const size_t k_rk = size_t(1) << r_rk;
        const size_t n_m_base = k_rk - k_bg;
        const size_t max_alias = (k_rk >= 16) ? std::min(max_alias_avail, n_m_base - 8) : 0;

        for (size_t rk_bits = 1; rk_bits <= 2 && r_rk + rk_bits <= dim - 1; ++rk_bits) {
            const size_t r_p = r_rk + rk_bits;
            const size_t k_p = size_t(1) << r_p;
            const size_t n_xrk = k_p - k_rk;
            const size_t n_slow_base = (k_bg - 1) + n_xrk;
            if (ranked_desc.size() < n_slow_base + (k_rk / 2)) continue;

            bool matched_this = false;
            for (size_t n_alias = 0; n_alias <= max_alias && !matched_this; ++n_alias) {
                const size_t n_slow = n_slow_base + n_alias;
                if (ranked_desc.size() < n_slow + (k_rk / 2)) break;

                std::set<uint64_t> sset;
                LinearBasis pb;
                std::vector<uint64_t> p_basis_vecs;
                for (size_t i = 0; i < n_slow; ++i) {
                    const uint64_t d = ranked_desc[i].second;
                    sset.insert(d);
                    if (pb.add(d)) p_basis_vecs.push_back(d);
                }
                if (p_basis_vecs.size() != r_p) continue;

                // Enumerate all k_p elements of K_parent = span(S).
                std::set<uint64_t> p_set;
                for (size_t mask = 0; mask < k_p; ++mask) {
                    uint64_t v = 0;
                    for (size_t b = 0; b < r_p; ++b)
                        if (mask & (size_t(1) << b)) v ^= p_basis_vecs[b];
                    p_set.insert(v);
                }
                if (p_set.size() != k_p) continue;

                // Same-rank diff-BG complement M_clean = K_parent \ (S U {0}).
                std::set<uint64_t> m_clean;
                LinearBasis rkb;
                std::vector<uint64_t> rk_basis_vecs;
                for (uint64_t v : p_set) {
                    if (v == 0 || sset.count(v)) continue;
                    m_clean.insert(v);
                    if (rkb.add(v)) rk_basis_vecs.push_back(v);
                }
                if (m_clean.size() != n_m_base - n_alias || rk_basis_vecs.size() != r_rk) continue;

                // Enumerate all k_rk elements of K_rank = span(M_clean).
                std::set<uint64_t> rk_set;
                for (size_t mask = 0; mask < k_rk; ++mask) {
                    uint64_t v = 0;
                    for (size_t b = 0; b < r_rk; ++b)
                        if (mask & (size_t(1) << b)) v ^= rk_basis_vecs[b];
                    rk_set.insert(v);
                }
                if (rk_set.size() != k_rk) continue;

                // Collect missing = K_rank \ (M_clean U {0}); every element must lie in S.
                std::vector<uint64_t> missing;
                bool missing_in_s = true;
                for (uint64_t v : rk_set) {
                    if (v == 0 || m_clean.count(v)) continue;
                    if (!sset.count(v)) { missing_in_s = false; break; }
                    missing.push_back(v);
                }
                if (!missing_in_s || missing.size() != (k_bg - 1) + n_alias) continue;

                // Locate the unique XOR-closed 2D triple K_BG* inside `missing`.
                std::vector<uint64_t> bg_nz;
                size_t triple_cnt = 0;
                for (size_t i = 0; i < missing.size(); ++i) {
                    for (size_t j = i + 1; j < missing.size(); ++j) {
                        const uint64_t x = missing[i] ^ missing[j];
                        for (size_t l = j + 1; l < missing.size(); ++l) {
                            if (missing[l] == x) {
                                ++triple_cnt;
                                bg_nz = {missing[i], missing[j], missing[l]};
                            }
                        }
                    }
                }
                if (triple_cnt != 1) continue;

                std::set<uint64_t> bg_set(bg_nz.begin(), bg_nz.end());
                std::set<uint64_t> alias_set;
                bool alias_ok = true;
                for (uint64_t v : missing) {
                    if (bg_set.count(v)) continue;
                    if (!in_page_diffs || !in_page_diffs->count(v)) {
                        alias_ok = false;
                        break;
                    }
                    alias_set.insert(v);
                }
                if (!alias_ok || alias_set.size() != n_alias) continue;

                // Remaining elements of S must exactly equal K_parent \ K_rank.
                std::set<uint64_t> xrk_set;
                bool xrk_ok = true;
                for (uint64_t v : p_set) {
                    if (rk_set.count(v)) continue;
                    if (!sset.count(v)) { xrk_ok = false; break; }
                    xrk_set.insert(v);
                }
                if (!xrk_ok || xrk_set.size() != n_xrk) continue;

                if (unit_count >= 8) {
                    bool cnt_ok = true;
                    for (uint64_t d : bg_nz)
                        if (diffs.at(d).size() < 2) { cnt_ok = false; break; }
                    for (uint64_t d : xrk_set)
                        if (cnt_ok && diffs.at(d).size() < 2) { cnt_ok = false; break; }
                    if (!cnt_ok) continue;
                }

                std::vector<double> bg_vals, xrk_vals, fast_vals;
                bg_vals.reserve(bg_nz.size());
                xrk_vals.reserve(xrk_set.size());
                for (const auto& item : ranked_desc) {
                    const uint64_t d = item.second;
                    if (bg_set.count(d)) bg_vals.push_back(item.first);
                    else if (xrk_set.count(d)) xrk_vals.push_back(item.first);
                    else if (alias_set.count(d)) continue;
                    else fast_vals.push_back(item.first);
                }
                if (fast_vals.size() < k_rk / 2) continue;

                std::sort(bg_vals.begin(), bg_vals.end());
                std::sort(xrk_vals.begin(), xrk_vals.end());
                std::sort(fast_vals.begin(), fast_vals.end());
                const double bg_min = bg_vals.front();
                const double bg_med = median_double(bg_vals);
                const double bg_max = bg_vals.back();
                const double xrk_min = xrk_vals.front();
                const double xrk_med = median_double(xrk_vals);
                const double xrk_max = xrk_vals.back();
                const double fast_max = fast_vals.back();
                const double fast_med = median_double(fast_vals);

                std::vector<double> abs_dev;
                abs_dev.reserve(fast_vals.size());
                for (double v : fast_vals) abs_dev.push_back(std::fabs(v - fast_med));
                const double sigma_fast = 1.4826 * median_double(abs_dev);

                const double slow_min = std::min(bg_min, xrk_min);
                const double gap = slow_min - fast_max;
                const double bg_lift = bg_min - fast_med;
                const double xrk_lift = xrk_min - fast_med;
                const double min_lift = std::min(bg_lift, xrk_lift);
                const double bg_peak_lift = bg_max - fast_med;
                const double xrk_peak_lift = xrk_max - fast_med;

                const double mid = 0.5 * (fast_max + slow_min);
                size_t fast_below = 0, fast_total = 0;
                size_t bg_above = 0, bg_total = 0;
                size_t xrk_above = 0, xrk_total = 0;
                for (const auto& item : ranked_desc) {
                    const uint64_t d = item.second;
                    if (alias_set.count(d)) continue;
                    const auto& vec = diffs.at(d);
                    if (bg_set.count(d)) {
                        for (double v : vec) { if (v > mid) ++bg_above; ++bg_total; }
                    } else if (xrk_set.count(d)) {
                        for (double v : vec) { if (v > mid) ++xrk_above; ++xrk_total; }
                    } else {
                        for (double v : vec) { if (v < mid) ++fast_below; ++fast_total; }
                    }
                }
                const double fast_frac = fast_total ? double(fast_below) / double(fast_total) : 0.0;
                const double bg_frac = bg_total ? double(bg_above) / double(bg_total) : 0.0;
                const double xrk_frac = xrk_total ? double(xrk_above) / double(xrk_total) : 0.0;

                const double req_sigma = (k_rk == 8) ? std::max(4.0, options.min_sigma_gap)
                                                     : std::max(3.0, options.min_sigma_gap);
                const double req_xrk_unif =
                    (k_rk >= 8 && gap >= 0.50 * xrk_lift) ? std::min(options.min_uniformity, 0.35)
                                                          : options.min_uniformity;

                const char* fail_reason = nullptr;
                if (min_lift < std::max(2.0, options.min_absolute_delta) || gap <= 0.0)
                    fail_reason = "lift/gap";
                else if (gap < std::max(options.min_absolute_delta, options.min_relative_gap * min_lift))
                    fail_reason = "rel_gap";
                else if (gap < req_sigma * sigma_fast)
                    fail_reason = "sigma_gap";
                else if (bg_peak_lift > 0.0 && bg_lift < options.min_uniformity * bg_peak_lift)
                    fail_reason = "bg_uniformity";
                else if (rk_bits == 1 && xrk_peak_lift > 0.0 && xrk_lift < req_xrk_unif * xrk_peak_lift)
                    fail_reason = "xrk_uniformity";
                else if (fast_frac < 0.85 || bg_frac < options.min_pair_fraction || xrk_frac < 0.75)
                    fail_reason = "pair_sep";

                if (fail_reason) {
                    std::ostringstream fd;
                    fd << "  slow-ch+rank+bg k_p=" << k_p << " k_rk=" << k_rk
                       << " (k_bg=4, alias=" << n_alias << ", bg_k={0x"
                       << std::hex << bg_nz[0] << ",0x" << bg_nz[1] << ",0x" << bg_nz[2] << "}" << std::dec
                       << ") failed " << fail_reason
                       << ": fast_max=" << std::fixed << std::setprecision(1) << fast_max
                       << " fast_med=" << fast_med
                       << " bg=[" << bg_min << ".." << bg_max << "]"
                       << " xrk=[" << xrk_min << ".." << xrk_max << "]"
                       << " sigma_f=" << sigma_fast
                       << " fast_frac=" << (100.0 * fast_frac) << "% bg_frac=" << (100.0 * bg_frac)
                       << "% xrk_frac=" << (100.0 * xrk_frac) << "%\n";
                    best.fail_diag += fd.str();
                    continue;
                }

                matched_this = true;
                if (gap > best_gap) {
                    best_gap = gap;
                    best.found = true;
                    best.bg_kernel_dim = r_bg;
                    best.rank_kernel_dim = r_rk;
                    best.parent_kernel_dim = r_p;
                    best.banks_per_group = k_bg;
                    best.banks_per_rank = k_rk;
                    best.banks_per_parent = k_p;
                    best.fast_med = fast_med;
                    best.fast_max = fast_max;
                    best.bg_min = bg_min;
                    best.bg_med = bg_med;
                    best.bg_max = bg_max;
                    best.xrk_min = xrk_min;
                    best.xrk_med = xrk_med;
                    best.xrk_max = xrk_max;
                    best.bg_pair_sep = bg_frac;
                    best.bg_kernel = bg_nz;
                    best.rank_kernel.assign(rk_set.begin(), rk_set.end());
                    best.rank_kernel.erase(best.rank_kernel.begin()); // drop 0
                    best.parent_kernel.assign(p_set.begin(), p_set.end());
                    best.parent_kernel.erase(best.parent_kernel.begin()); // drop 0
                }
            }
        }
    }
    return best;
}

// Detect a multi-rank (R >= 4) fast same-rank kernel subspace K_rank <= F_2^dim
// at the BG level (after K_BG has already been factored out), where all (R - 1)
// cross-rank cosets sit cleanly slower than K_rank \ {0}.
inline DualRankCoset detect_fast_subspace_rank(
    const std::map<uint64_t, std::vector<double>>& diffs,
    size_t dim, size_t unit_count, const BankGroupOptions& options) {
    DualRankCoset best;
    if (dim < 4 || diffs.size() < 15) return best;

    std::vector<std::pair<double, uint64_t>> ranked_asc;
    ranked_asc.reserve(diffs.size());
    for (const auto& kv : diffs)
        ranked_asc.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked_asc.begin(), ranked_asc.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first < b.first;
              });

    const size_t max_q = std::min<size_t>(3, dim - 2);
    double best_gap = -1.0;

    for (size_t q = 2; q <= max_q; ++q) {
        const size_t k_rk = size_t(1) << q;
        const size_t k_nz = k_rk - 1;
        // Require >= 2 * k_rk slower cross-rank diffs (i.e. >= 4 ranks; 2 ranks
        // is already handled by detect_dual_rank_coset).
        if (ranked_asc.size() < k_nz + 2 * k_rk) continue;

        std::set<uint64_t> rk_set;
        rk_set.insert(0);
        for (size_t i = 0; i < k_nz; ++i) rk_set.insert(ranked_asc[i].second);

        bool closed = true;
        for (auto x : rk_set) {
            for (auto y : rk_set) {
                if (!rk_set.count(x ^ y)) { closed = false; break; }
            }
            if (!closed) break;
        }
        if (!closed) continue;

        if (unit_count >= 8) {
            bool enough = true;
            for (size_t i = 0; i < k_nz; ++i)
                if (diffs.at(ranked_asc[i].second).size() < 2) enough = false;
            if (!enough) continue;
        }

        std::vector<double> fast_vals(k_nz), slow_vals;
        for (size_t i = 0; i < k_nz; ++i) fast_vals[i] = ranked_asc[i].first;
        slow_vals.reserve(ranked_asc.size() - k_nz);
        for (size_t i = k_nz; i < ranked_asc.size(); ++i) slow_vals.push_back(ranked_asc[i].first);

        const double fast_max = fast_vals.back();
        const double fast_med = median_double(fast_vals);
        const double slow_min = slow_vals.front();
        const double slow_med = median_double(slow_vals);
        const double slow_max = slow_vals.back();

        std::vector<double> abs_dev;
        abs_dev.reserve(fast_vals.size());
        for (double v : fast_vals) abs_dev.push_back(std::fabs(v - fast_med));
        const double sigma_fast = 1.4826 * median_double(abs_dev);

        const double gap = slow_min - fast_max;
        const double lift = slow_min - fast_med;
        if (lift < std::max(2.0, options.min_absolute_delta) || gap <= 0.0) continue;
        if (gap < std::max(options.min_absolute_delta, options.min_relative_gap * lift)) continue;
        if (gap < std::max(3.0, options.min_sigma_gap) * sigma_fast) continue;

        const double mid = 0.5 * (fast_max + slow_min);
        size_t fast_below = 0, fast_total = 0, slow_above = 0, slow_total = 0;
        for (size_t i = 0; i < ranked_asc.size(); ++i) {
            const auto& vec = diffs.at(ranked_asc[i].second);
            if (i < k_nz) {
                for (double v : vec) { if (v < mid) ++fast_below; ++fast_total; }
            } else {
                for (double v : vec) { if (v > mid) ++slow_above; ++slow_total; }
            }
        }
        const double fast_frac = fast_total ? double(fast_below) / double(fast_total) : 0.0;
        const double slow_frac = slow_total ? double(slow_above) / double(slow_total) : 0.0;
        if (fast_frac < 0.75 || slow_frac < 0.75) continue;

        if (gap > best_gap) {
            best_gap = gap;
            best.found = true;
            best.rank_kernel_dim = q;
            best.units_per_rank = k_rk;
            best.units_per_parent = size_t(1) << dim;
            best.coset_min = slow_min;
            best.coset_med = slow_med;
            best.coset_max = slow_max;
            best.rest_max = fast_max;
            best.out_max = fast_max;
            best.out_med = fast_med;
            best.rank_kernel.assign(rk_set.begin(), rk_set.end());
            best.rank_kernel.erase(best.rank_kernel.begin()); // drop 0
        }
    }
    return best;
}

// Convert a kernel subspace K <= F_2^dim into physical XOR masks spanning K^perp
// inside `basis_masks` (size `dim`), returning a basis of size (dim - kernel_dim).
inline std::vector<uint64_t> orthogonal_masks(
    const std::vector<uint64_t>& basis_masks, const std::vector<uint64_t>& kernel) {
    const size_t dim = basis_masks.size();
    LinearBasis k_basis;
    for (uint64_t d : kernel) k_basis.add(d);
    const uint64_t active = (dim == 64) ? UINT64_MAX : ((1ULL << dim) - 1);
    const auto orth_codes = k_basis.nullspace(active);
    std::vector<uint64_t> result;
    result.reserve(orth_codes.size());
    for (uint64_t c : orth_codes) {
        uint64_t mask = 0;
        for (size_t i = 0; i < dim; ++i)
            if (c & (1ULL << i)) mask ^= basis_masks[i];
        result.push_back(mask);
    }
    return result;
}

// Extend `span` by `needed` shortest-weight linearly independent masks from the
// span of `subspace_basis`.
inline std::vector<uint64_t> extend_minimal_basis(
    LinearBasis& span, const std::vector<uint64_t>& subspace_basis, size_t needed) {
    std::vector<uint64_t> selected;
    if (needed == 0) return selected;
    std::vector<uint64_t> candidates = subspace_basis;
    if (subspace_basis.size() <= 16) {
        const size_t count = size_t(1) << subspace_basis.size();
        std::vector<uint64_t> combos(count, 0);
        for (size_t i = 1; i < count; ++i)
            combos[i] = combos[i & (i - 1)] ^ subspace_basis[__builtin_ctzll(i)];
        candidates.assign(combos.begin() + 1, combos.end());
    }
    std::sort(candidates.begin(), candidates.end(), [](uint64_t a, uint64_t b) {
        const int wa = __builtin_popcountll(a), wb = __builtin_popcountll(b);
        return wa == wb ? a < b : wa < wb;
    });
    selected.reserve(needed);
    for (uint64_t mask : candidates) {
        if (span.add(mask)) {
            selected.push_back(mask);
            if (selected.size() == needed) break;
        }
    }
    return selected;
}

struct BaselineChannelSubspace {
    bool found = false;
    size_t channel_dim = 0; // p - kernel_dim
    double min_gap = 0.0;
    double max_within_spread = 0.0;
    std::vector<uint64_t> kernel; // nonzero diffs in F_2^p sharing the same controller
    std::string fail_diag;        // diagnostic when a strong D(d) cliff fails coset check
};

// Detect memory-controller / channel selection bits from per-unit baseline
// Detect channel / memory-controller subspace from per-unit baseline latency
// vectors L[u] in R^D (u in F_2^p, D >= 1 vantage-point CPU clusters):
// same-channel pairs have ||L[u] - L[u^d]||_inf ~ 0, while every pair of
// distinct channel cosets is strictly disjoint along at least one cluster axis.
// When D == 1 this reduces identically to the 1D scalar interval check.
inline BaselineChannelSubspace detect_baseline_channel_subspace_vec(
    const std::map<uint64_t, std::vector<double>>& unit_lat, size_t p,
    const BankGroupOptions& options, bool allow_zero_kernel = true,
    const std::vector<double>* min_axis_spread = nullptr) {
    BaselineChannelSubspace res;
    if (p < 1 || p > 16 || unit_lat.size() < 2) return res;
    const size_t expected_units = size_t(1) << p;
    if (unit_lat.size() * 2 < expected_units) return res;

    const size_t dims = unit_lat.begin()->second.size();
    if (dims == 0) return res;
    for (const auto& kv : unit_lat)
        if (kv.second.size() != dims) return res;

    double max_axis_span = 0.0;
    for (size_t c = 0; c < dims; ++c) {
        double lo_c = unit_lat.begin()->second[c], hi_c = lo_c;
        for (const auto& kv : unit_lat) {
            lo_c = std::min(lo_c, kv.second[c]);
            hi_c = std::max(hi_c, kv.second[c]);
        }
        max_axis_span = std::max(max_axis_span, hi_c - lo_c);
    }
    if (max_axis_span < options.min_channel_delta) return res;

    // Compute D(d) = median ||L[u] - L[u^d]||_inf for every observed nonzero diff d.
    std::map<uint64_t, std::vector<double>> abs_diffs;
    for (auto it1 = unit_lat.begin(); it1 != unit_lat.end(); ++it1) {
        auto it2 = it1;
        for (++it2; it2 != unit_lat.end(); ++it2) {
            const uint64_t d = it1->first ^ it2->first;
            double dist = 0.0;
            for (size_t c = 0; c < dims; ++c)
                dist = std::max(dist, std::fabs(it1->second[c] - it2->second[c]));
            abs_diffs[d].push_back(dist);
        }
    }
    std::vector<std::pair<double, uint64_t>> ranked;
    ranked.reserve(abs_diffs.size());
    for (const auto& kv : abs_diffs)
        ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
    std::sort(ranked.begin(), ranked.end(),
              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first < b.first;
              });

    // Try smallest kernel dimension s first (maximizing resolved channel bits p - s).
    const size_t min_s = allow_zero_kernel ? 0 : 1;
    for (size_t s = min_s; s < p; ++s) {
        const size_t ch_dim = p - s;
        if (ch_dim > 4) continue; // at most 16 distinct latency-separated controllers
        const size_t k = size_t(1) << s;
        const size_t k_nz = k - 1;
        if (ranked.size() <= k_nz) continue;

        std::set<uint64_t> kset;
        kset.insert(0);
        for (size_t i = 0; i < k_nz; ++i) kset.insert(ranked[i].second);

        bool closed = true;
        for (auto x : kset) {
            for (auto y : kset) {
                if (!kset.count(x ^ y)) {
                    closed = false;
                    break;
                }
            }
            if (!closed) break;
        }
        if (!closed) continue;

        double unit_noise_floor = 0.0;
        if (min_axis_spread && min_axis_spread->size() == dims) {
            for (size_t c = 0; c < dims; ++c)
                unit_noise_floor = std::max(unit_noise_floor, (*min_axis_spread)[c]);
        }
        const double in_max = (k_nz > 0) ? ranked[k_nz - 1].first : 0.0;
        const double out_min = ranked[k_nz].first;
        if (out_min < options.min_channel_delta) continue;
        if (k_nz == 0 && unit_noise_floor > 0.0 && out_min < 1.5 * unit_noise_floor) continue;
        if (k_nz > 0 && (out_min <= in_max || (out_min - in_max) < std::max(options.min_channel_delta, 1.5 * in_max)))
            continue;

        // Verify every pair of cosets is strictly non-overlapping along at least one axis.
        LinearBasis kb;
        for (auto d : kset) if (d) kb.add(d);
        const uint64_t active = (1ULL << p) - 1;
        const auto orth = kb.nullspace(active);
        if (orth.size() != ch_dim) continue;

        std::map<uint64_t, std::vector<std::vector<double>>> cosets;
        for (const auto& kv : unit_lat)
            cosets[eval_masks(kv.first, orth)].push_back(kv.second);
        if (cosets.size() != (size_t(1) << ch_dim)) continue;

        struct CosetBox {
            std::vector<double> lo, med, hi;
        };
        std::vector<CosetBox> boxes;
        boxes.reserve(cosets.size());
        std::vector<double> axis_spread(dims, 0.0);
        double max_spread = 0.0;
        if (min_axis_spread && min_axis_spread->size() == dims) {
            for (size_t c = 0; c < dims; ++c) {
                axis_spread[c] = std::max(axis_spread[c], (*min_axis_spread)[c]);
                max_spread = std::max(max_spread, axis_spread[c]);
            }
        }
        for (const auto& kv : cosets) {
            CosetBox box;
            box.lo.resize(dims, 0.0);
            box.med.resize(dims, 0.0);
            box.hi.resize(dims, 0.0);
            for (size_t c = 0; c < dims; ++c) {
                std::vector<double> vals;
                vals.reserve(kv.second.size());
                for (const auto& vec : kv.second) vals.push_back(vec[c]);
                std::sort(vals.begin(), vals.end());
                const size_t trim = (vals.size() >= 6) ? std::max<size_t>(1, vals.size() / 10) : 0;
                box.lo[c] = vals[trim];
                box.hi[c] = vals[vals.size() - 1 - trim];
                box.med[c] = median_double(vals);
                axis_spread[c] = std::max(axis_spread[c], box.hi[c] - box.lo[c]);
                max_spread = std::max(max_spread, box.hi[c] - box.lo[c]);
            }
            boxes.push_back(std::move(box));
        }

        const size_t num_cosets = boxes.size();
        const size_t total_pairs = (num_cosets * (num_cosets - 1)) / 2;
        size_t disjoint_pairs = 0;
        std::vector<size_t> coset_disjoint_cnt(num_cosets, 0);
        double min_gap = 1e18;
        for (size_t i = 0; i < num_cosets; ++i) {
            for (size_t j = i + 1; j < num_cosets; ++j) {
                double best_med_gap = -1.0;
                for (size_t c = 0; c < dims; ++c) {
                    const double edge_gap = std::max(boxes[i].lo[c] - boxes[j].hi[c],
                                                     boxes[j].lo[c] - boxes[i].hi[c]);
                    const double med_gap = std::fabs(boxes[i].med[c] - boxes[j].med[c]);
                    if (edge_gap > 0.0 &&
                        med_gap >= std::max(options.min_channel_delta, 1.5 * axis_spread[c])) {
                        best_med_gap = std::max(best_med_gap, med_gap);
                    }
                }
                if (best_med_gap >= 0.0) {
                    ++disjoint_pairs;
                    ++coset_disjoint_cnt[i];
                    ++coset_disjoint_cnt[j];
                    min_gap = std::min(min_gap, best_med_gap);
                }
            }
        }
        bool disjoint = (disjoint_pairs == total_pairs);
        // For >= 8 controllers (ch_dim >= 3), a symmetric die layout with a subset
        // of online CPU clusters can leave a small equidistant cluster of controllers
        // overlapping on all observed clusters even when every out-of-kernel XOR diff
        // has a large median gap (uniquely determining the GF(2) subspace via the
        // non-equidistant translates). Accept when >= 80% of coset pairs are strictly
        // disjoint, every coset is disjoint from >= half of all cosets, and the
        // out_min/in_max diff cliff is >= 3x.
        if (!disjoint && ch_dim >= 3 && total_pairs > 0 &&
            disjoint_pairs * 100 >= total_pairs * 80 &&
            (k_nz == 0 || out_min >= std::max(options.min_channel_delta, 3.0 * in_max))) {
            bool all_well_separated = true;
            for (size_t i = 0; i < num_cosets; ++i)
                if (coset_disjoint_cnt[i] * 2 < num_cosets) all_well_separated = false;
            if (all_well_separated) disjoint = true;
        }
        if (!disjoint) {
            if (res.fail_diag.empty()) {
                std::ostringstream fd;
                fd << "  candidate ch_dim=" << ch_dim << " (C=" << num_cosets
                   << ") failed coset check: in_max=" << std::fixed << std::setprecision(1) << in_max
                   << " out_min=" << out_min
                   << " disjoint=" << disjoint_pairs << "/" << total_pairs
                   << " axis_spread=[";
                for (size_t c = 0; c < dims; ++c) {
                    if (c) fd << ",";
                    fd << axis_spread[c];
                }
                fd << "] cosets:";
                for (size_t i = 0; i < num_cosets; ++i) {
                    fd << " (";
                    for (size_t c = 0; c < dims; ++c) {
                        if (c) fd << ",";
                        fd << boxes[i].med[c] << "[" << (boxes[i].hi[c] - boxes[i].lo[c]) << "]";
                    }
                    fd << ")";
                }
                res.fail_diag = fd.str();
            }
            continue;
        }

        res.found = true;
        res.channel_dim = ch_dim;
        res.min_gap = min_gap;
        res.max_within_spread = max_spread;
        res.kernel.assign(kset.begin(), kset.end());
        res.kernel.erase(res.kernel.begin()); // drop 0
        return res;
    }
    return res;
}

inline BaselineChannelSubspace detect_baseline_channel_subspace(
    const std::map<uint64_t, double>& unit_lat, size_t p, const BankGroupOptions& options,
    bool allow_zero_kernel = true) {
    std::map<uint64_t, std::vector<double>> vec_lat;
    for (const auto& kv : unit_lat) vec_lat[kv.first] = std::vector<double>(1, kv.second);
    return detect_baseline_channel_subspace_vec(vec_lat, p, options, allow_zero_kernel);
}

} // namespace detail

// Recover bank-group XOR functions for a single already-recovered Region from an
// inter-bank pairwise timing matrix. Because same-bank implies same-bank-group,
// V_BG must be a GF(2) subspace of region.functions (equivalently, its kernel K
// in local bank-code space is a linear subspace of F_2^m). Pooling normalized
// timings by XOR difference d = code_a ^ code_b boosts SNR and rejects noise.
inline BankGroupResult recover_region_bank_groups(
    const BankSets& banks, const Region& region,
    const std::vector<std::vector<double>>& timings,
    const BankGroupOptions& options = BankGroupOptions()) {
    BankGroupResult best;
    const size_t m = region.functions.size();
    if (m < 2 || banks.size() < 4 || timings.size() != banks.size()) return best;
    for (const auto& row : timings)
        if (row.size() != banks.size()) return best;

    struct RegionBank {
        size_t index;
        uint64_t channel;
        uint64_t code;
    };
    std::vector<RegionBank> r_banks;
    for (size_t i = 0; i < banks.size(); ++i) {
        std::map<std::pair<uint64_t, uint64_t>, size_t> freq;
        size_t in_region = 0;
        for (auto a : banks[i]) {
            if (!region.contains(a)) continue;
            ++in_region;
            const uint64_t adj = region.addr_offset.apply(a);
            const uint64_t ch = (region.interleave.enabled() && !region.interleave.has_channel)
                                    ? region.interleave_channel(a)
                                    : 0;
            const uint64_t code = eval_masks(region.interleave.transform(adj), region.functions);
            ++freq[std::make_pair(ch, code)];
        }
        if (in_region == 0) continue;
        std::pair<uint64_t, uint64_t> dom(0, 0);
        size_t dom_cnt = 0;
        for (const auto& kv : freq) {
            if (kv.second > dom_cnt) {
                dom_cnt = kv.second;
                dom = kv.first;
            }
        }
        if (dom_cnt * 2 <= in_region) continue;
        r_banks.push_back(RegionBank{i, dom.first, dom.second});
    }
    if (r_banks.size() < 4) return best;

    auto timing_of = [&](size_t a, size_t b) -> double {
        const double t = timings[a][b];
        return (t > 0.0) ? t : timings[b][a];
    };

    // Per-bank baseline (25th percentile) removes controller / NUMA channel distance
    // skew while staying strictly inside the lower diff-channel half even on C=2
    // dual-channel systems where 50% of cross-bank pairs share a channel tier.
    std::vector<double> bank_med(r_banks.size(), 0.0);
    std::vector<bool> bank_has_med(r_banks.size(), false);
    std::vector<double> valid_meds;
    for (size_t p = 0; p < r_banks.size(); ++p) {
        std::vector<double> vals;
        for (size_t q = 0; q < r_banks.size(); ++q) {
            if (p == q) continue;
            const double t = timing_of(r_banks[p].index, r_banks[q].index);
            if (t > 0.0) vals.push_back(t);
        }
        if (!vals.empty()) {
            std::sort(vals.begin(), vals.end());
            bank_med[p] = vals[vals.size() / 4];
            bank_has_med[p] = true;
            valid_meds.push_back(bank_med[p]);
        }
    }
    if (valid_meds.size() < 4) return best;
    const double gmed = median_double(valid_meds);

    // Pool additively normalized latencies by intra-channel local bank-code XOR diff.
    std::map<uint64_t, std::vector<double>> diffs;
    for (size_t p = 0; p < r_banks.size(); ++p) {
        if (!bank_has_med[p]) continue;
        for (size_t q = p + 1; q < r_banks.size(); ++q) {
            if (!bank_has_med[q]) continue;
            if (r_banks[p].channel != r_banks[q].channel) continue;
            const uint64_t d = r_banks[p].code ^ r_banks[q].code;
            if (d == 0) continue;
            const double t = timing_of(r_banks[p].index, r_banks[q].index);
            if (t <= 0.0) continue;
            const double delta = t - (bank_med[p] + bank_med[q] - gmed);
            diffs[d].push_back(delta);
        }
    }

    // Require kernel_dim >= 2 (k >= 4 banks per group): no JEDEC DRAM has 2 banks
    // per bank group (all BG-based DRAMs use 4 banks/BG, channels use >= 8 banks),
    // and k = 2 is trivially XOR-closed with zero algebraic protection against
    // single-bit measurement artifacts (e.g. shared-page prefetcher aliasing).
    const auto sub = detail::detect_pairwise_subspace(diffs, m, r_banks.size(), options, 4, 2);
    if (!sub.found) {
        std::vector<std::pair<double, uint64_t>> ranked;
        ranked.reserve(diffs.size());
        for (const auto& kv : diffs)
            ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
        std::sort(ranked.begin(), ranked.end(),
                  [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                      return a.first == b.first ? a.second < b.second : a.first > b.first;
                  });
        double bm_lo = valid_meds.front(), bm_hi = valid_meds.front();
        for (double v : valid_meds) {
            bm_lo = std::min(bm_lo, v);
            bm_hi = std::max(bm_hi, v);
        }
        std::ostringstream ds;
        ds << "L1(bg) banks=" << r_banks.size() << " diffs=" << diffs.size()
           << " gmed=" << std::fixed << std::setprecision(1) << gmed
           << " bank_med=[" << bm_lo << ".." << bm_hi << "] top diffs:";
        for (size_t i = 0; i < ranked.size() && i < 10; ++i) {
            ds << " 0x" << std::hex << ranked[i].second << std::dec
               << "=" << std::showpos << std::fixed << std::setprecision(1) << ranked[i].first
               << std::noshowpos << "(n=" << diffs[ranked[i].second].size() << ")";
        }
        ds << "\n";
        if (!sub.fail_diag.empty()) ds << sub.fail_diag;
        best.diag = ds.str();
        return best;
    }

    const size_t bg_dim = m - sub.kernel_dim;
    const auto bg_basis = detail::orthogonal_masks(region.functions, sub.kernel);
    if (bg_basis.size() != bg_dim) return best;

    LinearBasis span;
    auto selected = detail::extend_minimal_basis(span, bg_basis, bg_dim);
    if (selected.size() != bg_dim) return best;

    auto within = detail::extend_minimal_basis(span, region.functions, sub.kernel_dim);
    if (within.size() != sub.kernel_dim) return best;

    std::vector<uint64_t> nested;
    nested.reserve(m);
    nested.insert(nested.end(), within.begin(), within.end());
    nested.insert(nested.end(), selected.begin(), selected.end());

    best.found = true;
    best.banks_per_group = sub.group_size;
    best.bank_groups = region.bank_count() / sub.group_size;
    best.in_group_min = sub.in_min;
    best.in_group_median = sub.in_med;
    best.in_group_max = sub.in_max;
    best.out_group_max = sub.out_max;
    best.out_group_median = sub.out_med;
    best.pair_separation = sub.pair_sep;
    best.kernel = sub.kernel;
    best.functions = std::move(selected);
    best.nested_functions = std::move(nested);
    return best;
}

inline std::vector<BankGroupResult> recover_bank_groups(
    const BankSets& banks, std::vector<Region>& regions,
    const std::vector<std::vector<double>>& timings,
    const BankGroupOptions& options = BankGroupOptions()) {
    std::vector<BankGroupResult> results;
    results.reserve(regions.size());
    for (auto& region : regions) {
        BankGroupResult res = recover_region_bank_groups(banks, region, timings, options);
        if (res.found) {
            region.functions = res.nested_functions;
            region.bank_group_bits = res.functions.size();
            region.rank_bits = 0;
            region.subchannel_bits = 0;
            region.channel_bits = 0;
        }
        results.push_back(std::move(res));
    }
    align_region_bases(banks, regions);
    unify_aliased_regions(banks, regions);
    for (size_t i = 0; i < regions.size(); ++i) {
        if (results[i].found && !results[i].nested_functions.empty()) {
            results[i].nested_functions = regions[i].functions;
            const size_t bg_bits = regions[i].bank_group_bits;
            results[i].functions.assign(
                regions[i].functions.end() - static_cast<std::ptrdiff_t>(bg_bits),
                regions[i].functions.end());
        }
    }
    return results;
}

// Recover the full nested DRAM hierarchy (bank groups, sub-channels, and
// channels / memory controllers) for a single Region from an inter-bank timing
// matrix (and optional serialized single-address per-bank latencies, which
// avoid pairwise overlap masking when separating memory controllers), producing
// a minimal-weight nested basis ordered lowest-to-highest:
//   [bank-within-BG..., BG-within-subchannel..., subchannel-within-channel..., channel...]
inline HierarchyResult recover_region_hierarchy(
    const BankSets& banks, const Region& region,
    const std::vector<std::vector<double>>& timings,
    const BankGroupOptions& options = BankGroupOptions(),
    const std::vector<double>* bank_latencies = nullptr,
    const std::vector<std::vector<double>>* bank_latency_vecs = nullptr,
    const std::vector<std::vector<double>>* channel_timings = nullptr) {
    HierarchyResult out;
    const size_t m = region.functions.size();
    if (m < 2 || banks.size() < 4 || timings.size() != banks.size()) return out;
    for (const auto& row : timings)
        if (row.size() != banks.size()) return out;

    // Level 1: Bank groups (pairwise contention across banks).
    out.bank_group = recover_region_bank_groups(banks, region, timings, options);
    if (!out.bank_group.found && !out.bank_group.diag.empty())
        out.diag += out.bank_group.diag;

    Region work = region;
    std::vector<uint64_t> bg_basis;
    if (out.bank_group.found) {
        work.functions = out.bank_group.nested_functions;
        work.bank_group_bits = out.bank_group.functions.size();
        bg_basis = out.bank_group.functions;
    }

    // Collect banks belonging to `work` with their dominant channel and local code.
    struct RegionBank {
        size_t index;
        uint64_t channel;
        uint64_t code;
        uint64_t sample_pa;
    };
    std::vector<RegionBank> r_banks;
    for (size_t i = 0; i < banks.size(); ++i) {
        std::map<std::pair<uint64_t, uint64_t>, size_t> freq;
        std::map<std::pair<uint64_t, uint64_t>, uint64_t> rep_pa;
        size_t in_region = 0;
        for (auto a : banks[i]) {
            if (!work.contains(a)) continue;
            ++in_region;
            const uint64_t adj = work.addr_offset.apply(a);
            const uint64_t ch = (work.interleave.enabled() && !work.interleave.has_channel)
                                    ? work.interleave_channel(a)
                                    : 0;
            const uint64_t code = eval_masks(work.interleave.transform(adj), work.functions);
            const auto key = std::make_pair(ch, code);
            if (++freq[key] == 1) rep_pa[key] = a;
        }
        if (in_region == 0) continue;
        std::pair<uint64_t, uint64_t> dom(0, 0);
        size_t dom_cnt = 0;
        for (const auto& kv : freq) {
            if (kv.second > dom_cnt) {
                dom_cnt = kv.second;
                dom = kv.first;
            }
        }
        if (dom_cnt * 2 <= in_region) continue;
        r_banks.push_back(RegionBank{i, dom.first, dom.second, rep_pa[dom]});
    }
    if (r_banks.size() < 4) return out;

    auto timing_of = [&](size_t a, size_t b) -> double {
        const double t = timings[a][b];
        return (t > 0.0) ? t : timings[b][a];
    };

    const size_t within_bg_bits = out.bank_group.found ? (m - work.bank_group_bits) : 0;
    auto bg_code_of = [&](const RegionBank& rb) -> uint64_t {
        return out.bank_group.found ? (rb.code >> within_bg_bits) : rb.code;
    };

    // Per-bank baseline median excluding same-BG pairs so BG penalties don't skew baselines.
    std::vector<double> bank_med(r_banks.size(), 0.0);
    std::vector<bool> bank_has_med(r_banks.size(), false);
    std::vector<size_t> bank_deg(r_banks.size(), 0);
    std::vector<double> valid_meds;
    for (size_t p = 0; p < r_banks.size(); ++p) {
        std::vector<double> vals;
        for (size_t q = 0; q < r_banks.size(); ++q) {
            if (p == q) continue;
            if (out.bank_group.found && r_banks[p].channel == r_banks[q].channel &&
                bg_code_of(r_banks[p]) == bg_code_of(r_banks[q]))
                continue;
            const double t = timing_of(r_banks[p].index, r_banks[q].index);
            if (t > 0.0) vals.push_back(t);
        }
        if (!vals.empty()) {
            bank_med[p] = median_double(vals);
            bank_has_med[p] = true;
            bank_deg[p] = vals.size();
            valid_meds.push_back(bank_med[p]);
        }
    }
    // Note: if only pairwise channel_timings is supplied (timings is empty / all zero),
    // skip the valid_meds >= 4 bailout so pairwise channel detection still runs.
    const bool have_channel_timings =
        channel_timings && channel_timings->size() == banks.size();
    if (valid_meds.size() < 4 && !have_channel_timings) return out;
    const double bank_gmed = valid_meds.empty() ? 0.0 : median_double(valid_meds);

    const bool has_ilv_channels = work.interleave.enabled() && !work.interleave.has_channel;
    const uint64_t ilv_ch_mult = has_ilv_channels ? work.interleave.ways : 1ULL;

    // Helper: run Level-3 channel / memory-controller detection on a given unit basis
    // using serialized single-address latency vectors (or pairwise bank medians).
    auto try_detect_channels = [&](const std::vector<uint64_t>& unit_basis,
                                   bool allow_zero_kernel,
                                   std::vector<uint64_t>& out_ch_basis,
                                   bool record_diag) -> bool {
        if (unit_basis.size() < 1 || unit_basis.size() > 16) return false;
        const bool use_vecs = bank_latency_vecs && bank_latency_vecs->size() == banks.size() &&
                              !bank_latency_vecs->empty() && !(*bank_latency_vecs)[0].empty();
        const bool use_single = !use_vecs && bank_latencies && bank_latencies->size() == banks.size();
        const size_t dims = use_vecs ? (*bank_latency_vecs)[0].size() : 1;

        std::map<uint64_t, std::vector<std::vector<double>>> unit_samples;
        for (size_t p = 0; p < r_banks.size(); ++p) {
            std::vector<double> lat_vec;
            if (use_vecs) {
                const auto& v = (*bank_latency_vecs)[r_banks[p].index];
                if (v.size() != dims) continue;
                bool ok = true;
                for (double x : v) if (x <= 0.0) { ok = false; break; }
                if (!ok) continue;
                lat_vec = v;
            } else if (use_single) {
                const double lat = (*bank_latencies)[r_banks[p].index];
                if (lat <= 0.0) continue;
                lat_vec.push_back(lat);
            } else {
                if (!bank_has_med[p]) continue;
                lat_vec.push_back(bank_med[p]);
            }
            const uint64_t u = eval_masks(work.transform(r_banks[p].sample_pa), unit_basis);
            unit_samples[u].push_back(std::move(lat_vec));
        }
        std::map<uint64_t, std::vector<double>> unit_lat;
        std::vector<std::vector<double>> per_axis_unit_spreads(dims);
        for (const auto& kv : unit_samples) {
            std::vector<double> med_vec(dims, 0.0);
            for (size_t c = 0; c < dims; ++c) {
                std::vector<double> col;
                col.reserve(kv.second.size());
                for (const auto& v : kv.second) col.push_back(v[c]);
                std::sort(col.begin(), col.end());
                med_vec[c] = median_double(col);
                if (col.size() >= 2) {
                    const size_t trim = (col.size() >= 6) ? std::max<size_t>(1, col.size() / 10) : 0;
                    per_axis_unit_spreads[c].push_back(col[col.size() - 1 - trim] - col[trim]);
                }
            }
            unit_lat[kv.first] = std::move(med_vec);
        }
        std::vector<double> within_unit_spread(dims, 0.0);
        for (size_t c = 0; c < dims; ++c) {
            if (!per_axis_unit_spreads[c].empty())
                within_unit_spread[c] = median_double(per_axis_unit_spreads[c]);
        }

        const auto ch = detail::detect_baseline_channel_subspace_vec(
            unit_lat, unit_basis.size(), options, allow_zero_kernel, &within_unit_spread);
        if (!ch.found) {
            if (record_diag && !unit_lat.empty()) {
                std::ostringstream ds;
                ds << "L3(ch) units=" << unit_lat.size() << " dims=" << dims << " spans=[";
                for (size_t c = 0; c < dims; ++c) {
                    double lo = unit_lat.begin()->second[c], hi = lo;
                    for (const auto& kv : unit_lat) {
                        lo = std::min(lo, kv.second[c]);
                        hi = std::max(hi, kv.second[c]);
                    }
                    if (c) ds << ", ";
                    ds << std::fixed << std::setprecision(1) << lo << ".." << hi;
                }
                ds << "] smallest D(d):";
                std::map<uint64_t, std::vector<double>> ad;
                for (auto it1 = unit_lat.begin(); it1 != unit_lat.end(); ++it1) {
                    auto it2 = it1;
                    for (++it2; it2 != unit_lat.end(); ++it2) {
                        double dist = 0.0;
                        for (size_t c = 0; c < dims; ++c)
                            dist = std::max(dist, std::fabs(it1->second[c] - it2->second[c]));
                        ad[it1->first ^ it2->first].push_back(dist);
                    }
                }
                std::vector<std::pair<double, uint64_t>> rk;
                for (const auto& kv : ad) rk.push_back(std::make_pair(median_double(kv.second), kv.first));
                std::sort(rk.begin(), rk.end());
                for (size_t i = 0; i < rk.size() && i < 10; ++i) {
                    ds << " 0x" << std::hex << rk[i].second << std::dec
                       << "=" << std::fixed << std::setprecision(1) << rk[i].first;
                }
                out.diag += ds.str() + "\n";
                if (!ch.fail_diag.empty()) out.diag += ch.fail_diag + "\n";
            }
            return false;
        }
        const auto orth = detail::orthogonal_masks(unit_basis, ch.kernel);
        if (orth.size() != ch.channel_dim) return false;
        out.channel_found = true;
        out.channels = ilv_ch_mult * (uint64_t(1) << ch.channel_dim);
        out.channel_min_gap = ch.min_gap;
        out.channel_within_spread = ch.max_within_spread;
        out_ch_basis = orth;
        return true;
    };

    const bool can_detect_bw_channels = !has_ilv_channels;
    const bool has_serialized_lats =
        (bank_latency_vecs && bank_latency_vecs->size() == banks.size() &&
         !bank_latency_vecs->empty() && !(*bank_latency_vecs)[0].empty()) ||
        (bank_latencies && bank_latencies->size() == banks.size());

    // Helper: check whether every mask in `sub` lies in the GF(2) span of `sup`.
    auto is_gf2_subspace = [](const std::vector<uint64_t>& sub, const std::vector<uint64_t>& sup) -> bool {
        LinearBasis b;
        for (uint64_t m : sup) b.add(m);
        for (uint64_t m : sub)
            if (b.add(m)) return false;
        return true;
    };

    // Helper: detect channels from a pairwise inter-bank bandwidth/contention matrix
    // (e.g. 2-thread non-temporal streaming stores on symmetric x86 DDR4/DDR5, where
    // same-channel pairs saturate the shared channel bus while cross-channel pairs do not).
    auto try_detect_pairwise_channels = [&](std::vector<uint64_t>& out_ch_basis) -> bool {
        if (!channel_timings || channel_timings->size() != banks.size()) return false;
        for (const auto& row : *channel_timings)
            if (row.size() != banks.size()) return false;
        auto ch_timing_of = [&](size_t a, size_t b) -> double {
            const double t = (*channel_timings)[a][b];
            return (t > 0.0) ? t : (*channel_timings)[b][a];
        };
        // Use the 25th percentile per bank as baseline so even C=2 channels (50% same-ch,
        // 50% diff-ch) keep every bank's baseline strictly in the diff-channel lower half.
        std::vector<double> ch_base(r_banks.size(), 0.0);
        std::vector<bool> ch_has_base(r_banks.size(), false);
        std::vector<double> valid_bases;
        for (size_t p = 0; p < r_banks.size(); ++p) {
            std::vector<double> vals;
            for (size_t q = 0; q < r_banks.size(); ++q) {
                if (p == q) continue;
                if (r_banks[p].channel != r_banks[q].channel) continue;
                const double t = ch_timing_of(r_banks[p].index, r_banks[q].index);
                if (t > 0.0) vals.push_back(t);
            }
            if (!vals.empty()) {
                std::sort(vals.begin(), vals.end());
                ch_base[p] = vals[vals.size() / 4];
                ch_has_base[p] = true;
                valid_bases.push_back(ch_base[p]);
            }
        }
        if (valid_bases.size() < 4) return false;
        const double gbase = median_double(valid_bases);

        std::map<uint64_t, std::vector<double>> ch_diffs;
        for (size_t p = 0; p < r_banks.size(); ++p) {
            if (!ch_has_base[p]) continue;
            for (size_t q = p + 1; q < r_banks.size(); ++q) {
                if (!ch_has_base[q]) continue;
                if (r_banks[p].channel != r_banks[q].channel) continue;
                const uint64_t d = r_banks[p].code ^ r_banks[q].code;
                if (d == 0) continue;
                const double t = ch_timing_of(r_banks[p].index, r_banks[q].index);
                if (t <= 0.0) continue;
                const double delta = t - (ch_base[p] + ch_base[q] - gbase);
                ch_diffs[d].push_back(delta);
            }
        }
        const size_t min_ch_kdim =
            (out.bank_group.found && bg_basis.size() >= 2 && m > bg_basis.size())
                ? std::max<size_t>(2, (m - bg_basis.size()) + 1)
                : 2;
        const size_t max_ch_kdim = std::min<size_t>(8, m - 1);
        detail::PairwiseSubspace sub;
        if (min_ch_kdim <= max_ch_kdim) {
            sub = detail::detect_pairwise_subspace(
                ch_diffs, m, r_banks.size(), options, max_ch_kdim, min_ch_kdim);
        }
        if (sub.found) {
            const auto orth = detail::orthogonal_masks(work.functions, sub.kernel);
            if (orth.size() == m - sub.kernel_dim) {
                if (!out.bank_group.found || is_gf2_subspace(orth, bg_basis)) {
                    out.channel_found = true;
                    out.channel_from_pairwise = true;
                    out.channels = ilv_ch_mult * (uint64_t(1) << orth.size());
                    out.channel_min_gap = sub.in_min - sub.out_max;
                    out.channel_within_spread = sub.in_max - sub.in_min;
                    out_ch_basis = orth;
                    return true;
                }
                // If bank-level orth is not a subspace of V_BG (e.g. BG-representative
                // probing where within-BG bits are constant across reps), fall through
                // to the BG-level cross-BG pass below.
            }
        } else if (m >= 4) {
            // Affine-coset channel fallback: on dual-subchannel DDR5 / dual-rank
            // controllers where half-duplex R/W contention peaks on the sibling
            // sub-channel/rank coset C = r ^ K_subch inside each channel, the
            // enclosing subspace K_ch = K_subch U C directly gives V_ch.
            const size_t max_ch_q = std::min<size_t>(7, m - 2);
            const size_t min_ch_q = std::max<size_t>(2, min_ch_kdim > 1 ? min_ch_kdim - 1 : 2);
            if (min_ch_q <= max_ch_q) {
                const auto ch_coset = detail::detect_dual_rank_coset(
                    ch_diffs, m, r_banks.size(), options, min_ch_q, max_ch_q);
                if (ch_coset.found && ch_coset.units_per_parent < (size_t(1) << m)) {
                    const auto orth = detail::orthogonal_masks(work.functions, ch_coset.parent_kernel);
                    if (orth.size() == m - (ch_coset.rank_kernel_dim + 1)) {
                        if (!out.bank_group.found || is_gf2_subspace(orth, bg_basis)) {
                            out.channel_found = true;
                            out.channel_from_pairwise = true;
                            out.channels = ilv_ch_mult * (uint64_t(1) << orth.size());
                            out.channel_min_gap = ch_coset.coset_min - ch_coset.out_max;
                            out.channel_within_spread = ch_coset.coset_max - ch_coset.coset_min;
                            out_ch_basis = orth;
                            return true;
                        }
                    }
                }
            }
        }

        // BG-level cross-BG fallback when bank groups are already known: excludes
        // same-BG pairs so same-BG tCCD_L/tWTR_L spikes (or BG-representative sparse
        // probing such as half-duplex R/W channel probes) do not obscure the coarser
        // channel subspace inside V_BG. Require bg_basis.size() >= 3 and min_kernel_dim = 2
        // (>= 4 BGs/channel, genuine GF(2) closure) so a noisy single-channel 4-BG
        // region cannot trigger a spurious k=2 (n=2 pairs) channel split; any 1Rx16
        // 2-BG/ch dual-channel region is still handled by bank-level L3(ch-bw) (k=8).
        if (out.bank_group.found && within_bg_bits > 0 && bg_basis.size() >= 3) {
            std::vector<double> bg_ch_base(r_banks.size(), 0.0);
            std::vector<bool> bg_ch_has_base(r_banks.size(), false);
            std::vector<double> bg_valid_bases;
            for (size_t p = 0; p < r_banks.size(); ++p) {
                std::vector<double> vals;
                for (size_t q = 0; q < r_banks.size(); ++q) {
                    if (p == q || r_banks[p].channel != r_banks[q].channel) continue;
                    if (bg_code_of(r_banks[p]) == bg_code_of(r_banks[q])) continue;
                    const double t = ch_timing_of(r_banks[p].index, r_banks[q].index);
                    if (t > 0.0) vals.push_back(t);
                }
                if (!vals.empty()) {
                    std::sort(vals.begin(), vals.end());
                    bg_ch_base[p] = vals[vals.size() / 4];
                    bg_ch_has_base[p] = true;
                    bg_valid_bases.push_back(bg_ch_base[p]);
                }
            }
            if (bg_valid_bases.size() >= 4) {
                const double bg_gbase = median_double(bg_valid_bases);
                using BgPairKey = std::pair<uint64_t, std::pair<uint64_t, uint64_t>>;
                std::map<BgPairKey, std::vector<double>> bg_pair_deltas;
                for (size_t p = 0; p < r_banks.size(); ++p) {
                    if (!bg_ch_has_base[p]) continue;
                    for (size_t q = p + 1; q < r_banks.size(); ++q) {
                        if (!bg_ch_has_base[q] || r_banks[p].channel != r_banks[q].channel) continue;
                        uint64_t g1 = bg_code_of(r_banks[p]);
                        uint64_t g2 = bg_code_of(r_banks[q]);
                        if (g1 == g2) continue;
                        if (g1 > g2) std::swap(g1, g2);
                        const double t = ch_timing_of(r_banks[p].index, r_banks[q].index);
                        if (t <= 0.0) continue;
                        const double delta = t - (bg_ch_base[p] + bg_ch_base[q] - bg_gbase);
                        bg_pair_deltas[std::make_pair(r_banks[p].channel, std::make_pair(g1, g2))]
                            .push_back(delta);
                    }
                }
                std::map<uint64_t, std::vector<double>> bg_ch_diffs;
                std::set<std::pair<uint64_t, uint64_t>> seen_bgs;
                for (const auto& kv : bg_pair_deltas) {
                    seen_bgs.insert(std::make_pair(kv.first.first, kv.first.second.first));
                    seen_bgs.insert(std::make_pair(kv.first.first, kv.first.second.second));
                    bg_ch_diffs[kv.first.second.first ^ kv.first.second.second].push_back(
                        median_double(kv.second));
                }
                const size_t max_bg_kdim = std::min<size_t>(6, bg_basis.size() - 1);
                const auto bg_sub = detail::detect_pairwise_subspace(
                    bg_ch_diffs, bg_basis.size(), seen_bgs.size(), options, max_bg_kdim, 2);
                if (bg_sub.found) {
                    const auto orth = detail::orthogonal_masks(bg_basis, bg_sub.kernel);
                    if (orth.size() == bg_basis.size() - bg_sub.kernel_dim) {
                        out.channel_found = true;
                        out.channel_from_pairwise = true;
                        out.channels = ilv_ch_mult * (uint64_t(1) << orth.size());
                        out.channel_min_gap = bg_sub.in_min - bg_sub.out_max;
                        out.channel_within_spread = bg_sub.in_max - bg_sub.in_min;
                        out_ch_basis = orth;
                        return true;
                    }
                } else if (bg_basis.size() >= 4) {
                    const size_t max_bg_q = std::min<size_t>(5, bg_basis.size() - 2);
                    const auto bg_coset = detail::detect_dual_rank_coset(
                        bg_ch_diffs, bg_basis.size(), seen_bgs.size(), options, 2, max_bg_q);
                    if (bg_coset.found && bg_coset.units_per_parent < (size_t(1) << bg_basis.size())) {
                        const auto orth = detail::orthogonal_masks(bg_basis, bg_coset.parent_kernel);
                        if (orth.size() == bg_basis.size() - (bg_coset.rank_kernel_dim + 1)) {
                            out.channel_found = true;
                            out.channel_from_pairwise = true;
                            out.channels = ilv_ch_mult * (uint64_t(1) << orth.size());
                            out.channel_min_gap = bg_coset.coset_min - bg_coset.out_max;
                            out.channel_within_spread = bg_coset.coset_max - bg_coset.coset_min;
                            out_ch_basis = orth;
                            return true;
                        }
                    }
                }
                if (!bg_ch_diffs.empty()) {
                    std::vector<std::pair<double, uint64_t>> ranked;
                    for (const auto& kv : bg_ch_diffs)
                        ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
                    std::sort(ranked.begin(), ranked.end(),
                              [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                                  return a.first == b.first ? a.second < b.second : a.first > b.first;
                              });
                    std::ostringstream ds;
                    ds << "L3(ch-bg) bgs=" << seen_bgs.size() << " gbase="
                       << std::fixed << std::setprecision(1) << bg_gbase << " top diffs:";
                    for (size_t i = 0; i < ranked.size() && i < 10; ++i) {
                        ds << " 0x" << std::hex << ranked[i].second << std::dec
                           << "=" << std::showpos << std::fixed << std::setprecision(1) << ranked[i].first
                           << std::noshowpos << "(n=" << bg_ch_diffs[ranked[i].second].size() << ")";
                    }
                    out.diag += ds.str() + "\n";
                    if (!bg_sub.fail_diag.empty()) out.diag += bg_sub.fail_diag;
                }
            }
        }

        if (!ch_diffs.empty()) {
            std::vector<std::pair<double, uint64_t>> ranked;
            ranked.reserve(ch_diffs.size());
            for (const auto& kv : ch_diffs)
                ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
            std::sort(ranked.begin(), ranked.end(),
                      [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                          return a.first == b.first ? a.second < b.second : a.first > b.first;
                      });
            std::ostringstream ds;
            ds << "L3(ch-bw) banks=" << r_banks.size() << " diffs=" << ch_diffs.size()
               << " gbase=" << std::fixed << std::setprecision(1) << gbase << " top diffs:";
            for (size_t i = 0; i < ranked.size() && i < 10; ++i) {
                ds << " 0x" << std::hex << ranked[i].second << std::dec
                   << "=" << std::showpos << std::fixed << std::setprecision(1) << ranked[i].first
                   << std::noshowpos << "(n=" << ch_diffs[ranked[i].second].size() << ")";
            }
            out.diag += ds.str() + "\n";
            if (!sub.fail_diag.empty()) out.diag += sub.fail_diag;
        }
        return false;
    };

    // Early Level-3 pass: prefer explicit pairwise channel contention timings when
    // supplied (e.g. symmetric x86 DDR4/5 movntdq probe); otherwise run serialized
    // single-address latencies on bg_basis so Level-2 sub-channel probing can scope
    // to same-controller BG pairs.
    std::vector<uint64_t> ch_basis;
    if (can_detect_bw_channels && channel_timings) {
        try_detect_pairwise_channels(ch_basis);
    }
    if (!out.channel_found && has_serialized_lats &&
        out.bank_group.found && bg_basis.size() >= 2) {
        try_detect_channels(bg_basis, true, ch_basis, false);
    }

    // Level 2: Sub-channel (and optional dual-rank) detection via cross-BG pairwise
    // contention aggregated per BG pair (boosts SNR by pooling across all bank pairs
    // between two BGs). Wrapped in a lambda so it can also re-run MC-scoped after
    // Late L3 promotes a coarser channel-level L2 partition (e.g. DDR5 +16 cyc channel
    // tier above a +5/+16 cyc dual-rank sub-channel tier).
    struct L2RankOut {
        bool found = false;
        uint64_t ranks = 0;
        size_t units_per_rank = 0;
        double delta = 0.0;
        double out_max = 0.0;
        std::vector<uint64_t> basis;
    };
    std::vector<uint64_t> rk_basis;
    std::vector<uint64_t> sc_basis;
    auto apply_l2_rank = [&](const L2RankOut& rk) {
        if (!rk.found || rk.basis.empty()) return;
        out.rank_found = true;
        out.ranks = rk.ranks;
        out.units_per_rank = rk.units_per_rank;
        out.rank_delta = rk.delta;
        out.rank_out_max = rk.out_max;
        rk_basis = rk.basis;
    };
    auto clear_rank = [&]() {
        out.rank_found = false;
        out.ranks = 0;
        out.units_per_rank = 0;
        out.rank_delta = 0.0;
        out.rank_out_max = 0.0;
        rk_basis.clear();
    };

    auto run_l2_subchannel = [&](const std::vector<uint64_t>* scope_ch_basis,
                                 bool record_diag,
                                 std::vector<uint64_t>& out_sc_basis,
                                 size_t& out_groups_per_sc,
                                 uint64_t& out_num_sc,
                                 double& out_delta,
                                 double& out_max_val,
                                 L2RankOut* out_rk = nullptr) -> bool {
        if (!out.bank_group.found || bg_basis.size() < 2) return false;
        const bool scoped = (scope_ch_basis != nullptr && !scope_ch_basis->empty());
        if (scoped && scope_ch_basis->size() >= bg_basis.size()) return false;

        std::set<std::pair<uint64_t, uint64_t>> all_bgs;
        for (size_t p = 0; p < r_banks.size(); ++p)
            all_bgs.insert(std::make_pair(r_banks[p].channel, bg_code_of(r_banks[p])));
        const size_t expected_bgs = all_bgs.size();
        const size_t dense_threshold = (expected_bgs > 1) ? (expected_bgs - 1) : 1;
        std::set<std::pair<uint64_t, uint64_t>> dense_bgs;
        for (size_t p = 0; p < r_banks.size(); ++p) {
            if (bank_has_med[p] && bank_deg[p] >= dense_threshold)
                dense_bgs.insert(std::make_pair(r_banks[p].channel, bg_code_of(r_banks[p])));
        }
        const bool use_dense_only = (expected_bgs >= 4 && dense_bgs.size() * 4 >= expected_bgs * 3);

        std::vector<uint64_t> bank_mc(r_banks.size(), 0);
        if (scoped) {
            for (size_t p = 0; p < r_banks.size(); ++p) {
                bank_mc[p] = eval_masks(work.transform(r_banks[p].sample_pa), *scope_ch_basis);
            }
        }

        std::vector<size_t> active_p;
        for (size_t p = 0; p < r_banks.size(); ++p) {
            if (!bank_has_med[p]) continue;
            if (use_dense_only && bank_deg[p] < dense_threshold) continue;
            active_p.push_back(p);
        }

        using BgPairKey = std::pair<uint64_t, std::pair<uint64_t, uint64_t>>; // (ch, (g1, g2))
        std::map<BgPairKey, std::vector<double>> pair_deltas;

        if (scoped && bg_basis.size() > scope_ch_basis->size() + 1) {
            // Restrict to same-MC cross-BG pairs so L1 == L2 (zero max(L1, L2) overlap skew),
            // subtracting each MC's 25th-percentile cross-BG pairwise latency.
            std::map<std::pair<uint64_t, uint64_t>, std::vector<double>> mc_pair_vals;
            for (size_t p : active_p) {
                for (size_t q : active_p) {
                    if (p >= q) continue;
                    if (r_banks[p].channel != r_banks[q].channel) continue;
                    if (bank_mc[p] != bank_mc[q]) continue;
                    if (bg_code_of(r_banks[p]) == bg_code_of(r_banks[q])) continue;
                    const double t = timing_of(r_banks[p].index, r_banks[q].index);
                    if (t > 0.0) mc_pair_vals[std::make_pair(r_banks[p].channel, bank_mc[p])].push_back(t);
                }
            }
            std::map<std::pair<uint64_t, uint64_t>, double> mc_base;
            for (auto& kv : mc_pair_vals) {
                auto& vals = kv.second;
                std::sort(vals.begin(), vals.end());
                mc_base[kv.first] = vals[vals.size() / 4];
            }

            for (size_t p : active_p) {
                for (size_t q : active_p) {
                    if (p >= q) continue;
                    if (r_banks[p].channel != r_banks[q].channel) continue;
                    if (bank_mc[p] != bank_mc[q]) continue;
                    uint64_t g1 = bg_code_of(r_banks[p]);
                    uint64_t g2 = bg_code_of(r_banks[q]);
                    if (g1 == g2) continue;
                    if (g1 > g2) std::swap(g1, g2);
                    const double t = timing_of(r_banks[p].index, r_banks[q].index);
                    if (t <= 0.0) continue;
                    const double delta = t - mc_base[std::make_pair(r_banks[p].channel, bank_mc[p])];
                    pair_deltas[std::make_pair(r_banks[p].channel, std::make_pair(g1, g2))].push_back(delta);
                }
            }
        } else {
            // No MC partition yet: estimate per-bank additive baselines via damped
            // 15%-trimmed-mean polish across all cross-BG pairs.
            std::vector<double> l2_b(r_banks.size(), 0.5 * bank_gmed);
            if (active_p.size() >= 4) {
                std::vector<double> next_b = l2_b;
                for (int iter = 0; iter < 8; ++iter) {
                    for (size_t p : active_p) {
                        std::vector<double> res_vals;
                        res_vals.reserve(active_p.size());
                        for (size_t q : active_p) {
                            if (p == q) continue;
                            if (r_banks[p].channel == r_banks[q].channel &&
                                bg_code_of(r_banks[p]) == bg_code_of(r_banks[q])) continue;
                            const double t = timing_of(r_banks[p].index, r_banks[q].index);
                            if (t > 0.0) res_vals.push_back(t - l2_b[q]);
                        }
                        if (!res_vals.empty()) {
                            std::sort(res_vals.begin(), res_vals.end());
                            const size_t trim = (res_vals.size() >= 7) ? ((res_vals.size() * 3) / 20) : 0;
                            double sum = 0.0;
                            const size_t cnt = res_vals.size() - 2 * trim;
                            for (size_t k = trim; k < res_vals.size() - trim; ++k) sum += res_vals[k];
                            next_b[p] = 0.5 * (l2_b[p] + sum / double(cnt));
                        }
                    }
                    l2_b.swap(next_b);
                }
            }
            for (size_t p : active_p) {
                for (size_t q : active_p) {
                    if (p >= q) continue;
                    if (r_banks[p].channel != r_banks[q].channel) continue;
                    uint64_t g1 = bg_code_of(r_banks[p]);
                    uint64_t g2 = bg_code_of(r_banks[q]);
                    if (g1 == g2) continue;
                    if (g1 > g2) std::swap(g1, g2);
                    const double t = timing_of(r_banks[p].index, r_banks[q].index);
                    if (t <= 0.0) continue;
                    const double delta = t - (l2_b[p] + l2_b[q]);
                    pair_deltas[std::make_pair(r_banks[p].channel, std::make_pair(g1, g2))].push_back(delta);
                }
            }
        }

        std::map<uint64_t, std::vector<double>> bg_diffs;
        std::set<std::pair<uint64_t, uint64_t>> seen_bgs;
        for (const auto& kv : pair_deltas) {
            const uint64_t ch = kv.first.first;
            const uint64_t g1 = kv.first.second.first;
            const uint64_t g2 = kv.first.second.second;
            seen_bgs.insert(std::make_pair(ch, g1));
            seen_bgs.insert(std::make_pair(ch, g2));
            bg_diffs[g1 ^ g2].push_back(median_double(kv.second));
        }
        const size_t max_l2_kdim = std::min<size_t>(5, bg_basis.size() - 1);
        const auto sc = detail::detect_pairwise_subspace(
            bg_diffs, bg_basis.size(), seen_bgs.size(), options, max_l2_kdim);
        if (sc.found) {
            const auto orth = detail::orthogonal_masks(bg_basis, sc.kernel);
            if (orth.size() == bg_basis.size() - sc.kernel_dim) {
                if (out_rk && sc.group_size >= 8) {
                    const auto rk_split = detail::detect_rank_split_in_kernel(
                        bg_diffs, sc.kernel, options);
                    if (rk_split.found) {
                        const auto rk_orth = detail::orthogonal_masks(bg_basis, rk_split.rank_kernel);
                        if (rk_orth.size() == bg_basis.size() - rk_split.rank_kernel_dim &&
                            rk_orth.size() > orth.size()) {
                            out_rk->found = true;
                            out_rk->ranks = out.bank_group.bank_groups / rk_split.units_per_rank;
                            out_rk->units_per_rank = rk_split.units_per_rank;
                            out_rk->delta = rk_split.coset_med;
                            out_rk->out_max = rk_split.rest_max;
                            out_rk->basis = rk_orth;
                        }
                    }
                }
                out_groups_per_sc = sc.group_size;
                out_num_sc = out.bank_group.bank_groups / sc.group_size;
                out_delta = sc.in_med;
                out_max_val = sc.out_max;
                out_sc_basis = orth;
                return true;
            }
        } else {
            const auto l2_coset = detail::detect_dual_rank_coset(
                bg_diffs, bg_basis.size(), seen_bgs.size(), options, 2, 4);
            if (l2_coset.found) {
                const auto rk_orth = detail::orthogonal_masks(bg_basis, l2_coset.rank_kernel);
                if (out_rk && rk_orth.size() == bg_basis.size() - l2_coset.rank_kernel_dim) {
                    out_rk->found = true;
                    out_rk->ranks = out.bank_group.bank_groups / l2_coset.units_per_rank;
                    out_rk->units_per_rank = l2_coset.units_per_rank;
                    out_rk->delta = l2_coset.coset_med;
                    out_rk->out_max = l2_coset.rest_max;
                    out_rk->basis = rk_orth;
                }
                if (l2_coset.units_per_parent < (size_t(1) << bg_basis.size())) {
                    const auto p_orth = detail::orthogonal_masks(bg_basis, l2_coset.parent_kernel);
                    if (p_orth.size() == bg_basis.size() - (l2_coset.rank_kernel_dim + 1)) {
                        out_groups_per_sc = l2_coset.units_per_parent;
                        out_num_sc = out.bank_group.bank_groups / l2_coset.units_per_parent;
                        out_delta = l2_coset.coset_med;
                        out_max_val = l2_coset.out_max;
                        out_sc_basis = p_orth;
                        return true;
                    }
                }
            } else if (out_rk && bg_basis.size() >= 4) {
                const auto l2_fast_rk = detail::detect_fast_subspace_rank(
                    bg_diffs, bg_basis.size(), seen_bgs.size(), options);
                if (l2_fast_rk.found) {
                    const auto rk_orth = detail::orthogonal_masks(bg_basis, l2_fast_rk.rank_kernel);
                    if (rk_orth.size() == bg_basis.size() - l2_fast_rk.rank_kernel_dim) {
                        out_rk->found = true;
                        out_rk->ranks = out.bank_group.bank_groups / l2_fast_rk.units_per_rank;
                        out_rk->units_per_rank = l2_fast_rk.units_per_rank;
                        out_rk->delta = l2_fast_rk.coset_med - l2_fast_rk.out_med;
                        out_rk->out_max = l2_fast_rk.rest_max - l2_fast_rk.out_med;
                        out_rk->basis = rk_orth;
                    }
                }
            }
            if (record_diag) {
                std::vector<std::pair<double, uint64_t>> ranked;
                for (const auto& kv : bg_diffs)
                    ranked.push_back(std::make_pair(median_double(kv.second), kv.first));
                std::sort(ranked.begin(), ranked.end(),
                          [](const std::pair<double, uint64_t>& a, const std::pair<double, uint64_t>& b) {
                              return a.first > b.first;
                          });
                std::ostringstream ds;
                ds << "L2(sc) top bg_diffs (bgs=" << seen_bgs.size()
                   << ", dense=" << (use_dense_only ? "yes" : "no")
                   << ", mc_scoped=" << (scoped ? "yes" : "no") << "):";
                for (size_t i = 0; i < ranked.size() && i < 10; ++i) {
                    ds << " 0x" << std::hex << ranked[i].second << std::dec
                       << "=" << std::fixed << std::setprecision(1) << ranked[i].first
                       << "(n=" << bg_diffs[ranked[i].second].size() << ")";
                }
                out.diag += ds.str() + "\n";
                if (!sc.fail_diag.empty()) out.diag += sc.fail_diag;
                if (!l2_coset.fail_diag.empty()) out.diag += l2_coset.fail_diag;
            }
        }
        return false;
    };

    if (out.bank_group.found && bg_basis.size() >= 2 &&
        !(out.channel_found && ch_basis.size() == bg_basis.size())) {
        L2RankOut l2_rk;
        if (run_l2_subchannel(out.channel_found ? &ch_basis : nullptr, true,
                              sc_basis, out.groups_per_subchannel, out.subchannels,
                              out.subchannel_delta, out.subchannel_out_max, &l2_rk)) {
            out.subchannel_found = true;
        }
        apply_l2_rank(l2_rk);
    } else if (!out.bank_group.found && !out.subchannel_found && m >= 3) {
        // Simultaneous Rank + Bank-Group fallback for multi-rank DDR4/DDR5 channels
        // where same-BG tCCD_L and cross-rank tRTRS streaming-read penalties have
        // similar magnitude, leaving only same-rank diff-BG pairs F = K_rank \ K_BG
        // in the fast lower tier. Use a 10th-percentile baseline so 4-rank channels
        // (only 12/63 = 19% fast pairs) anchor inside the fast tier rather than the
        // cross-rank plateau, and scope to same-channel pairs when channels are known.
        if (m >= 4) {
            std::vector<uint64_t> fast_mc(r_banks.size(), 0);
            if (out.channel_found && !ch_basis.empty()) {
                for (size_t p = 0; p < r_banks.size(); ++p) {
                    fast_mc[p] = eval_masks(work.transform(r_banks[p].sample_pa), ch_basis);
                }
            }
            std::vector<double> f_base(r_banks.size(), 0.0);
            std::vector<bool> f_has(r_banks.size(), false);
            std::vector<double> f_valid;
            for (size_t p = 0; p < r_banks.size(); ++p) {
                std::vector<double> vals;
                for (size_t q = 0; q < r_banks.size(); ++q) {
                    if (p == q || r_banks[p].channel != r_banks[q].channel) continue;
                    if (out.channel_found && fast_mc[p] != fast_mc[q]) continue;
                    const double t = timing_of(r_banks[p].index, r_banks[q].index);
                    if (t > 0.0) vals.push_back(t);
                }
                if (!vals.empty()) {
                    std::sort(vals.begin(), vals.end());
                    size_t idx = vals.size() / 10;
                    if (vals.size() >= 8 && idx == 0) idx = 1;
                    f_base[p] = vals[idx];
                    f_has[p] = true;
                    f_valid.push_back(f_base[p]);
                }
            }
            if (f_valid.size() >= 4) {
                const double f_gmed = median_double(f_valid);
                std::map<uint64_t, std::vector<double>> fast_diffs;
                for (size_t p = 0; p < r_banks.size(); ++p) {
                    if (!f_has[p]) continue;
                    for (size_t q = p + 1; q < r_banks.size(); ++q) {
                        if (!f_has[q] || r_banks[p].channel != r_banks[q].channel) continue;
                        if (out.channel_found && fast_mc[p] != fast_mc[q]) continue;
                        const uint64_t d = r_banks[p].code ^ r_banks[q].code;
                        if (d == 0) continue;
                        const double t = timing_of(r_banks[p].index, r_banks[q].index);
                        if (t <= 0.0) continue;
                        fast_diffs[d].push_back(t - (f_base[p] + f_base[q] - f_gmed));
                    }
                }
                // Compute intra-channel bank-code XOR diffs reachable within a single
                // 4 KB physical page (bits 6..11), which hardware L2 spatial/adjacent-line
                // prefetchers can alias across two streaming cores.
                std::set<uint64_t> in_page_diffs;
                uint64_t sample_pa = 0;
                bool have_sample_pa = false;
                for (size_t p = 0; p < r_banks.size() && !have_sample_pa; ++p) {
                    for (auto a : banks[r_banks[p].index]) {
                        if (work.contains(a)) {
                            sample_pa = a;
                            have_sample_pa = true;
                            break;
                        }
                    }
                }
                if (have_sample_pa) {
                    const uint64_t pg_base = sample_pa & ~uint64_t(4095);
                    std::map<std::pair<uint64_t, uint64_t>, std::set<uint64_t>> pg_codes;
                    for (uint64_t cl = 0; cl < 4096; cl += 64) {
                        const uint64_t a = pg_base + cl;
                        if (!work.contains(a)) continue;
                        const uint64_t adj = work.addr_offset.apply(a);
                        const uint64_t il_ch =
                            (work.interleave.enabled() && !work.interleave.has_channel)
                                ? work.interleave_channel(a)
                                : 0;
                        const uint64_t tf = work.interleave.transform(adj);
                        const uint64_t mc = (out.channel_found && !ch_basis.empty())
                                                ? eval_masks(tf, ch_basis)
                                                : 0;
                        pg_codes[std::make_pair(il_ch, mc)].insert(eval_masks(tf, work.functions));
                    }
                    for (const auto& kv : pg_codes) {
                        for (uint64_t c1 : kv.second)
                            for (uint64_t c2 : kv.second)
                                if (c1 != c2) in_page_diffs.insert(c1 ^ c2);
                    }
                    // 1-2 intra-page bank bits produce at most 3 nonzero XOR diffs;
                    // ignore wide sets (e.g. non-power-of-two interleave division).
                    if (in_page_diffs.size() > 3) in_page_diffs.clear();
                }

                const auto frb = detail::detect_fast_rank_bg_pair(
                    fast_diffs, m, r_banks.size(), options,
                    in_page_diffs.empty() ? nullptr : &in_page_diffs);
                if (frb.found) {
                    const auto bg_orth = detail::orthogonal_masks(work.functions, frb.bg_kernel);
                    const auto rk_orth = detail::orthogonal_masks(work.functions, frb.rank_kernel);
                    const bool ch_ok = !out.channel_found ||
                                       (rk_orth.size() > ch_basis.size() &&
                                        is_gf2_subspace(ch_basis, rk_orth));
                    if (ch_ok &&
                        bg_orth.size() == m - frb.bg_kernel_dim &&
                        rk_orth.size() == m - frb.rank_kernel_dim &&
                        is_gf2_subspace(rk_orth, bg_orth)) {
                        out.bank_group.found = true;
                        out.bank_group.banks_per_group = frb.banks_per_group;
                        out.bank_group.bank_groups = work.bank_count() / frb.banks_per_group;
                        out.bank_group.in_group_min = frb.bg_min - frb.fast_med;
                        out.bank_group.in_group_median = frb.bg_med - frb.fast_med;
                        out.bank_group.in_group_max = frb.bg_max - frb.fast_med;
                        out.bank_group.out_group_max = frb.fast_max - frb.fast_med;
                        out.bank_group.out_group_median = 0.0;
                        out.bank_group.pair_separation = frb.bg_pair_sep;
                        out.bank_group.kernel = frb.bg_kernel;
                        bg_basis = bg_orth;

                        out.rank_found = true;
                        out.ranks = work.bank_count() / frb.banks_per_rank;
                        out.units_per_rank = frb.banks_per_rank / frb.banks_per_group;
                        out.rank_delta = frb.xrk_med - frb.fast_med;
                        out.rank_out_max = frb.fast_max - frb.fast_med;
                        rk_basis = rk_orth;
                    }
                } else if (!frb.fail_diag.empty()) {
                    out.diag += frb.fail_diag;
                }

                // Multi-channel multi-rank slow-set fallback: when channels are not
                // yet separated, both diff-channel diffs and same-channel same-rank
                // diff-BG diffs sit in the fast lower tier, while same-channel
                // same-BG (K_BG*) and cross-rank (K_parent \ K_rank) diffs sit
                // together in the top slow set S with span(S) == K_parent.
                if (!out.bank_group.found && !out.channel_found && m >= 5) {
                    const auto srbc = detail::detect_slow_rank_bg_ch_triple(
                        fast_diffs, m, r_banks.size(), options,
                        in_page_diffs.empty() ? nullptr : &in_page_diffs);
                    if (srbc.found) {
                        const auto bg_orth = detail::orthogonal_masks(work.functions, srbc.bg_kernel);
                        const auto rk_orth = detail::orthogonal_masks(work.functions, srbc.rank_kernel);
                        const auto p_orth = detail::orthogonal_masks(work.functions, srbc.parent_kernel);
                        if (bg_orth.size() == m - srbc.bg_kernel_dim &&
                            rk_orth.size() == m - srbc.rank_kernel_dim &&
                            p_orth.size() == m - srbc.parent_kernel_dim &&
                            is_gf2_subspace(rk_orth, bg_orth) &&
                            is_gf2_subspace(p_orth, rk_orth)) {
                            out.bank_group.found = true;
                            out.bank_group.banks_per_group = srbc.banks_per_group;
                            out.bank_group.bank_groups = work.bank_count() / srbc.banks_per_group;
                            out.bank_group.in_group_min = srbc.bg_min - srbc.fast_med;
                            out.bank_group.in_group_median = srbc.bg_med - srbc.fast_med;
                            out.bank_group.in_group_max = srbc.bg_max - srbc.fast_med;
                            out.bank_group.out_group_max = srbc.fast_max - srbc.fast_med;
                            out.bank_group.out_group_median = 0.0;
                            out.bank_group.pair_separation = srbc.bg_pair_sep;
                            out.bank_group.kernel = srbc.bg_kernel;
                            bg_basis = bg_orth;

                            out.rank_found = true;
                            out.ranks = work.bank_count() / srbc.banks_per_rank;
                            out.units_per_rank = srbc.banks_per_rank / srbc.banks_per_group;
                            out.rank_delta = srbc.xrk_med - srbc.fast_med;
                            out.rank_out_max = srbc.fast_max - srbc.fast_med;
                            rk_basis = rk_orth;

                            out.subchannel_found = true;
                            out.subchannels = work.bank_count() / srbc.banks_per_parent;
                            out.groups_per_subchannel = srbc.banks_per_parent / srbc.banks_per_group;
                            out.subchannel_delta = srbc.xrk_med - srbc.fast_med;
                            out.subchannel_out_max = srbc.fast_max - srbc.fast_med;
                            sc_basis = p_orth;
                        }
                    } else if (!srbc.fail_diag.empty()) {
                        out.diag += srbc.fail_diag;
                    }
                }
            }
        }

        // L1 dual-rank cross-rank coset fallback (e.g. dual-rank LPDDR4/DDR3 without
        // bank groups, where same-channel cross-rank tRTRS dominates same-rank diffs).
        if (!out.bank_group.found) {
            std::vector<double> l1_base(r_banks.size(), 0.0);
            std::vector<bool> l1_has(r_banks.size(), false);
            std::vector<double> l1_valid;
            for (size_t p = 0; p < r_banks.size(); ++p) {
                std::vector<double> vals;
                for (size_t q = 0; q < r_banks.size(); ++q) {
                    if (p == q) continue;
                    const double t = timing_of(r_banks[p].index, r_banks[q].index);
                    if (t > 0.0) vals.push_back(t);
                }
                if (!vals.empty()) {
                    std::sort(vals.begin(), vals.end());
                    l1_base[p] = vals[vals.size() / 4];
                    l1_has[p] = true;
                    l1_valid.push_back(l1_base[p]);
                }
            }
            if (l1_valid.size() >= 4) {
                const double l1_gmed = median_double(l1_valid);
                std::map<uint64_t, std::vector<double>> l1_diffs;
                for (size_t p = 0; p < r_banks.size(); ++p) {
                    if (!l1_has[p]) continue;
                    for (size_t q = p + 1; q < r_banks.size(); ++q) {
                        if (!l1_has[q] || r_banks[p].channel != r_banks[q].channel) continue;
                        const uint64_t d = r_banks[p].code ^ r_banks[q].code;
                        if (d == 0) continue;
                        const double t = timing_of(r_banks[p].index, r_banks[q].index);
                        if (t <= 0.0) continue;
                        l1_diffs[d].push_back(t - (l1_base[p] + l1_base[q] - l1_gmed));
                    }
                }
                const auto l1_coset = detail::detect_dual_rank_coset(
                    l1_diffs, m, r_banks.size(), options, 2, 5);
                if (l1_coset.found) {
                    const auto rk_orth = detail::orthogonal_masks(work.functions, l1_coset.rank_kernel);
                    if (rk_orth.size() == m - l1_coset.rank_kernel_dim) {
                        if (!out.channel_found || is_gf2_subspace(ch_basis, rk_orth)) {
                            out.rank_found = true;
                            out.ranks = work.bank_count() / l1_coset.units_per_rank;
                            out.units_per_rank = l1_coset.units_per_rank;
                            out.rank_delta = l1_coset.coset_med;
                            out.rank_out_max = l1_coset.rest_max;
                            rk_basis = rk_orth;
                        }
                        if (!out.channel_found && l1_coset.units_per_parent < (size_t(1) << m)) {
                            const auto p_orth = detail::orthogonal_masks(work.functions, l1_coset.parent_kernel);
                            if (p_orth.size() == m - (l1_coset.rank_kernel_dim + 1)) {
                                out.subchannel_found = true;
                                out.subchannels = work.bank_count() / l1_coset.units_per_parent;
                                out.groups_per_subchannel = l1_coset.units_per_parent;
                                out.subchannel_delta = l1_coset.coset_med;
                                out.subchannel_out_max = l1_coset.out_max;
                                sc_basis = p_orth;
                            }
                        }
                    }
                } else if (!l1_coset.fail_diag.empty()) {
                    out.diag += l1_coset.fail_diag;
                }
            }
        }
    }

    // Level 3 (fallback / refinement): if channels weren't already found on bg_basis,
    // try on the coarsest available unit space (sub-channels, ranks, bank groups, or banks).
    if (!out.channel_found) {
        const std::vector<uint64_t>* unit_basis = nullptr;
        if (out.subchannel_found) unit_basis = &sc_basis;
        else if (out.rank_found) unit_basis = &rk_basis;
        else if (out.bank_group.found) unit_basis = &bg_basis;
        else unit_basis = &work.functions;
        const bool allow_zero_kernel = out.subchannel_found || (out.bank_group.found && !out.rank_found);
        try_detect_channels(*unit_basis, allow_zero_kernel, ch_basis, true);
    }

    // Tier promotion: if every unit of the coarsest pairwise tier has its own
    // distinct memory controller, promote that tier directly to channels instead
    // of duplicating it (e.g., LPDDR4 channels without bank groups, or DDR5 where
    // unscoped L2 first latched onto the channel tier before Late L3 confirmed it).
    // When a channel-level L2 partition is promoted and finer BG bits remain,
    // re-run L2 MC-scoped inside each channel to recover sub-channels!
    if (out.channel_found) {
        if (out.subchannel_found && ch_basis.size() == sc_basis.size()) {
            out.subchannel_found = false;
            out.subchannels = 0;
            out.groups_per_subchannel = 0;
            sc_basis.clear();
            if (out.bank_group.found && bg_basis.size() > ch_basis.size() + 1) {
                L2RankOut inner_rk;
                if (run_l2_subchannel(&ch_basis, true, sc_basis,
                                      out.groups_per_subchannel, out.subchannels,
                                      out.subchannel_delta, out.subchannel_out_max, &inner_rk)) {
                    out.subchannel_found = true;
                }
                if (inner_rk.found) apply_l2_rank(inner_rk);
            }
        } else if (!out.subchannel_found && out.bank_group.found &&
                   ch_basis.size() == bg_basis.size()) {
            out.bank_group = BankGroupResult();
            bg_basis.clear();
        }
    } else if (out.subchannel_found && (out.bank_group.found || out.rank_found)) {
        // Pure pairwise L2 (or L1 dual-rank coset) promotion when no latency skew exists:
        //   - If a strictly finer sub-tier exists inside each L2 coset (e.g.
        //     single-CCD symmetric DDR5, or multi-node NPS4 interleaved DDR5 where
        //     NUMA/channel bits sit above sub-channels), promote the coarse L2 tier
        //     to Channel and keep the finer tier as Sub-channel (and any inner Rank).
        //   - Otherwise, when channels are not already separated by interleave,
        //     promote the lone parent tier directly to Channel / memory controller
        //     rather than reporting a sub-channel without a parent channel.
        std::vector<uint64_t> inner_sc;
        size_t inner_gps = 0;
        uint64_t inner_cnt = 0;
        double inner_delta = 0.0, inner_out_max = 0.0;
        L2RankOut inner_rk;
        const bool has_inner =
            out.bank_group.found &&
            within_bg_bits > 0 &&
            (!out.rank_found || rk_basis.size() > sc_basis.size() + 1) &&
            (bg_basis.size() > sc_basis.size() + 1) &&
            run_l2_subchannel(&sc_basis, false, inner_sc,
                              inner_gps, inner_cnt, inner_delta, inner_out_max, &inner_rk) &&
            inner_sc.size() > sc_basis.size();

        if (!has_ilv_channels || has_inner) {
            out.channel_found = true;
            out.channel_from_pairwise = true;
            out.channels = out.subchannels;
            out.channel_min_gap = out.subchannel_delta - out.subchannel_out_max;
            out.channel_within_spread = 0.0;
            ch_basis = std::move(sc_basis);
            if (has_inner) {
                sc_basis = std::move(inner_sc);
                out.groups_per_subchannel = inner_gps;
                out.subchannels = inner_cnt;
                out.subchannel_delta = inner_delta;
                out.subchannel_out_max = inner_out_max;
                if (inner_rk.found) apply_l2_rank(inner_rk);
            } else {
                out.subchannel_found = false;
                out.subchannels = 0;
                out.groups_per_subchannel = 0;
                out.subchannel_delta = 0.0;
                out.subchannel_out_max = 0.0;
                sc_basis.clear();
                if (inner_rk.found) apply_l2_rank(inner_rk);
            }
        }
    } else if (can_detect_bw_channels && !out.subchannel_found && !out.rank_found &&
               out.bank_group.found && out.bank_group.banks_per_group >= 8) {
        // No JEDEC DRAM architecture has >= 8 banks inside a single bank group
        // (DDR4/DDR5/LPDDR5/HBM/GDDR6 all use 4 banks/BG). A >= 8-bank pairwise
        // contention subspace without a coarser channel/rank tier reflects
        // same-channel contention (e.g., single-rank LPDDR4/DDR3 with 8 banks/ch,
        // or dual-rank DDR3 / paired-BL16 LPDDR4 with 16 banks/ch), so promote
        // it directly to Channel.
        out.channel_found = true;
        out.channel_from_pairwise = true;
        out.channels = out.bank_group.bank_groups;
        out.channel_min_gap = out.bank_group.in_group_min - out.bank_group.out_group_max;
        out.channel_within_spread = out.bank_group.in_group_max - out.bank_group.in_group_min;
        ch_basis = std::move(bg_basis);
        out.bank_group = BankGroupResult();
        bg_basis.clear();
    }

    // Validate strict nesting of rank tier between (sc/ch) and (bg/bank).
    if (out.rank_found) {
        const size_t parent_bits = out.subchannel_found ? sc_basis.size()
                                                        : (out.channel_found ? ch_basis.size() : 0);
        const bool bad_dim = (rk_basis.size() <= parent_bits) ||
                             (rk_basis.size() >= m) ||
                             (out.bank_group.found && rk_basis.size() >= bg_basis.size());
        const bool bad_sub = (out.channel_found && !is_gf2_subspace(ch_basis, rk_basis)) ||
                             (out.subchannel_found && !is_gf2_subspace(sc_basis, rk_basis)) ||
                             (out.bank_group.found && !is_gf2_subspace(rk_basis, bg_basis));
        if (bad_dim || bad_sub) clear_rank();
    }

    if (!out.bank_group.found && !out.rank_found && !out.subchannel_found && !out.channel_found)
        return out;

    // Build top-down minimal-weight nested basis ordered lowest-to-highest:
    //   [bank_part..., bg_part..., rk_part..., sc_part..., ch_part...]
    LinearBasis span;
    std::vector<uint64_t> ch_part, sc_part, rk_part, bg_part, bank_part;

    const size_t d_ch = out.channel_found ? ch_basis.size() : 0;
    const size_t d_sc = out.subchannel_found ? sc_basis.size() : 0;
    const size_t d_rk = out.rank_found ? rk_basis.size() : 0;
    const size_t d_bg = out.bank_group.found ? bg_basis.size() : 0;

    if (d_ch > 0) {
        ch_part = detail::extend_minimal_basis(span, ch_basis, d_ch);
        if (ch_part.size() != d_ch) return HierarchyResult();
    }
    if (d_sc > 0) {
        const size_t need_sc = d_sc - d_ch;
        sc_part = detail::extend_minimal_basis(span, sc_basis, need_sc);
        if (sc_part.size() != need_sc) return HierarchyResult();
    }
    if (d_rk > 0) {
        const size_t above_rk = d_sc ? d_sc : d_ch;
        const size_t need_rk = d_rk - above_rk;
        rk_part = detail::extend_minimal_basis(span, rk_basis, need_rk);
        if (rk_part.size() != need_rk) return HierarchyResult();
    }
    if (d_bg > 0) {
        const size_t above_bg = d_rk ? d_rk : (d_sc ? d_sc : d_ch);
        const size_t need_bg = d_bg - above_bg;
        bg_part = detail::extend_minimal_basis(span, bg_basis, need_bg);
        if (bg_part.size() != need_bg) return HierarchyResult();
    }
    const size_t above_bank = d_bg ? d_bg : (d_rk ? d_rk : (d_sc ? d_sc : d_ch));
    const size_t need_bank = m - above_bank;
    bank_part = detail::extend_minimal_basis(span, work.functions, need_bank);
    if (bank_part.size() != need_bank) return HierarchyResult();

    out.nested_functions.reserve(m);
    out.nested_functions.insert(out.nested_functions.end(), bank_part.begin(), bank_part.end());
    out.nested_functions.insert(out.nested_functions.end(), bg_part.begin(), bg_part.end());
    out.nested_functions.insert(out.nested_functions.end(), rk_part.begin(), rk_part.end());
    out.nested_functions.insert(out.nested_functions.end(), sc_part.begin(), sc_part.end());
    out.nested_functions.insert(out.nested_functions.end(), ch_part.begin(), ch_part.end());
    out.bank_group_bits = d_bg;
    out.rank_bits = d_rk;
    out.subchannel_bits = d_sc;
    out.channel_bits = d_ch;
    return out;
}

inline std::vector<HierarchyResult> recover_hierarchy(
    const BankSets& banks, std::vector<Region>& regions,
    const std::vector<std::vector<double>>& timings,
    const BankGroupOptions& options = BankGroupOptions(),
    const std::vector<double>* bank_latencies = nullptr,
    const std::vector<std::vector<double>>* bank_latency_vecs = nullptr,
    const std::vector<std::vector<double>>* channel_timings = nullptr) {
    std::vector<HierarchyResult> results;
    results.reserve(regions.size());
    for (auto& region : regions) {
        HierarchyResult res = recover_region_hierarchy(
            banks, region, timings, options, bank_latencies, bank_latency_vecs, channel_timings);
        if (!res.nested_functions.empty()) {
            region.functions = res.nested_functions;
            region.bank_group_bits = res.bank_group_bits;
            region.rank_bits = res.rank_bits;
            region.subchannel_bits = res.subchannel_bits;
            region.channel_bits = res.channel_bits;
        }
        results.push_back(std::move(res));
    }
    align_region_bases(banks, regions);
    unify_aliased_regions(banks, regions);
    for (size_t i = 0; i < regions.size(); ++i) {
        if (!results[i].nested_functions.empty()) {
            results[i].nested_functions = regions[i].functions;
        }
    }
    return results;
}

} // namespace drama
#endif
