#include "../mapping_solver.h"
#include "../measure.h"
#include "../memory_info.h"
#include "../row_col_masks.h"
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <sys/stat.h>
#include <unistd.h>

using namespace drama;

template<class F> static void must_fail(F function) {
    bool failed = false;
    try { function(); } catch (const std::exception&) { failed = true; }
    assert(failed);
}

// Generate labeled physical addresses from known controller functions. Tests
// compare partitions, since valid XOR bases can assign different bank numbers.
static BankSets samples(const std::vector<Region>& truth, size_t count = 100, uint64_t seed = 90210) {
    std::mt19937_64 random(seed);
    BankSets result;
    for (const auto& region : truth) {
        BankSets banks(size_t(region.bank_count()));
        size_t filled = 0;
        while (filled < banks.size() * count) {
            uint64_t address = region.first + random() % (region.last - region.first + 1);
            address &= ~uint64_t(31);
            if (!region.contains(address)) continue;
            auto& bank = banks[region.color(address)];
            if (bank.size() == count) continue;
            bank.push_back(address);
            ++filled;
        }
        result.insert(result.end(), banks.begin(), banks.end());
    }
    return result;
}

static void verify(const BankSets& banks, const std::vector<Region>& map) {
    for (const auto& region : map) {
        std::set<uint64_t> colors;
        for (const auto& bank : banks) {
            bool present = false;
            uint64_t color = 0;
            for (auto address : bank) {
                if (!region.contains(address)) continue;
                if (present) assert(region.color(address) == color);
                present = true;
                color = region.color(address);
            }
            if (present) assert(colors.insert(color).second);
        }
    }
    for (const auto& bank : banks)
        for (auto address : bank) {
            size_t matches = 0;
            for (const auto& region : map) matches += region.contains(address);
            assert(matches == 1);
        }
}

// Test unseen addresses against the generating controller, not just the
// equations used for fitting. Maps with offset/interleave lower clamps may not
// cover addresses below their valid base.
static void verify_predictions(const std::vector<Region>& truth, const BankSets& training,
                               const std::vector<Region>& recovered) {
    const auto unseen = samples(truth, 20, 1234567);
    size_t tested = 0;
    for (size_t i = 0; i < unseen.size(); ++i) {
        const auto expected = bank_id(recovered, training[i].front());
        for (auto address : unseen[i]) {
            bool covered = false;
            for (const auto& region : recovered) covered |= region.contains(address);
            if (!covered) continue;
            assert(bank_id(recovered, address) == expected);
            ++tested;
        }
    }
    assert(tested >= unseen.size() * 18);
}

static uint64_t bits(std::initializer_list<int> positions) {
    uint64_t mask = 0;
    for (int position : positions) mask |= 1ULL << position;
    return mask;
}

int main() {
    SolverOptions uniform, automatic;
    automatic.automatic = true;
    Region normal;
    normal.last = (1ULL << 34) - 1;
    normal.functions = {bits({6, 14}), bits({15, 19}), bits({16, 20})};
    const auto regular = samples({normal});
    const auto map = recover(regular, {}, uniform);
    assert(map.size() == 1 && map.front().functions.size() == 3);
    verify(regular, map);
    verify_predictions({normal}, regular, map);

    // Affine constants, high PA bits, and varying bits outside the search window.
    Region high = normal;
    high.first = 1ULL << 62;
    high.last = UINT64_MAX;
    high.functions = {bits({63, 14}), bits({15, 60})};
    SolverOptions all_bits;
    all_bits.low = 14;
    all_bits.high = 63;
    const auto high_sets = samples({high});
    const auto high_map = recover(high_sets, {}, all_bits);
    verify(high_sets, high_map);
    for (auto function : high_map.front().functions) assert(!(function & ((1ULL << 14) - 1)));

    // Three DIMMs/four ranks: 16+8+8 bank codes, interleaved by PA6/PA16.
    Region a = normal, b = normal, c = normal;
    a.selectors = {Selector{bits({6}), 0}, Selector{bits({16}), 0}};
    a.functions = {bits({14, 19}), bits({15, 20}), bits({17, 21}), bits({18, 22})};
    b.selectors = {Selector{bits({6}), 0}, Selector{bits({16}), 1}};
    b.functions = {bits({14, 18}), bits({15, 19}), bits({17, 20})};
    c.selectors = {Selector{bits({6}), 1}};
    c.functions = {bits({14, 17}), bits({15, 18}), bits({16, 19})};
    const auto asymmetric = samples({a, b, c});
    must_fail([&] { recover(asymmetric, {}, uniform); });
    const auto split = recover(asymmetric, {}, automatic);
    assert(split.size() == 3);
    for (const auto& region : split) assert(region.first == 0 && region.last == UINT64_MAX);
    verify(asymmetric, split);
    verify_predictions({a, b, c}, asymmetric, split);
    std::set<uint64_t> global_colors;
    for (const auto& bank : asymmetric) {
        const auto color = bank_id(split, bank.front());
        assert(global_colors.insert(color).second);
        for (auto address : bank) assert(bank_id(split, address) == color);
    }

    // Non-power-of-two physical boundary, with different bank counts.
    Region lower = normal, upper = normal;
    const uint64_t boundary = 3ULL << 30;
    lower.last = boundary - 1;
    upper.first = boundary;
    upper.last = (8ULL << 30) - 1;
    upper.functions = {bits({6, 15}), bits({16, 20}), bits({17, 21}), bits({18, 22})};
    const auto ranged_sets = samples({lower, upper});
    const auto ranged = recover(ranged_sets, {}, automatic);
    assert(ranged.size() == 2);
    assert(ranged[0].first == 0 && ranged[0].last == boundary - 1 &&
           ranged[1].first == boundary && ranged[1].last == UINT64_MAX);
    assert(ranged[0].selectors.empty() && ranged[1].selectors.empty());
    verify(ranged_sets, ranged);
    verify_predictions({lower, upper}, ranged_sets, ranged);

    // Range and bit selectors can occur together in the same recovery tree.
    Region mixed_a = a, mixed_b = b, mixed_c = c;
    mixed_a.last = mixed_b.last = mixed_c.last = boundary - 1;
    const auto mixed_sets = samples({mixed_a, mixed_b, mixed_c, upper});
    const auto mixed_map = recover(mixed_sets, {}, automatic);
    assert(mixed_map.size() == 4);
    verify(mixed_sets, mixed_map);
    verify_predictions({mixed_a, mixed_b, mixed_c, upper}, mixed_sets, mixed_map);

    // Unequal populations must not be treated as false positive functions.
    auto unbalanced = samples({a}, 24);
    const auto medium = samples({b}, 80), large = samples({c}, 200);
    unbalanced.insert(unbalanced.end(), medium.begin(), medium.end());
    unbalanced.insert(unbalanced.end(), large.begin(), large.end());
    const auto unbalanced_map = recover(unbalanced, {}, automatic);
    assert(unbalanced_map.size() == 3);
    verify_predictions({a, b, c}, unbalanced, unbalanced_map);

    // Regression: the same physical banks span several address modes. The
    // remapped tail begins 32MiB below 16GiB, and has only 3-8 PAs per bank.
    // Neither a 256MiB boundary grid nor a per-fragment minimum can handle it.
    const uint64_t remap_start = (16ULL << 30) - (32ULL << 20);
    Region first_a = a, first_b = b, first_c = c;
    first_a.last = first_b.last = first_c.last = (8ULL << 30) - 1;
    Region middle_a = a, middle_b = b;
    middle_a.first = middle_b.first = 8ULL << 30;
    middle_a.last = middle_b.last = (12ULL << 30) - 1;
    middle_a.selectors = {Selector{bits({15}), 0}};
    middle_b.selectors = {Selector{bits({15}), 1}};
    middle_a.functions = {bits({13, 18}), bits({14, 19}), bits({16, 20}), bits({17, 21})};
    middle_b.functions = {bits({13, 17}), bits({14, 18}), bits({16, 19})};
    Region last = a;
    last.first = 12ULL << 30;
    last.last = remap_start - 1;
    last.selectors.clear();
    last.functions = {bits({13, 17}), bits({14, 18}), bits({15, 19}), bits({16, 20})};
    Region tail_a = a, tail_b = b, tail_c = c;
    tail_a.first = tail_b.first = tail_c.first = remap_start;
    tail_a.last = tail_b.last = tail_c.last = (17ULL << 30) - 1;
    const std::vector<Region> modes = {first_a, first_b, first_c, middle_a, middle_b,
                                       last, tail_a, tail_b, tail_c};
    const size_t counts[] = {60, 60, 60, 30, 30, 35, 3, 5, 8};
    const size_t offsets[] = {0, 16, 24, 0, 16, 0, 0, 16, 24};
    BankSets fragmented(32), separate;
    for (size_t mode = 0; mode < modes.size(); ++mode) {
        const auto part = samples({modes[mode]}, counts[mode]);
        separate.insert(separate.end(), part.begin(), part.end());
        for (size_t bank = 0; bank < part.size(); ++bank) {
            auto& output = fragmented[offsets[mode] + bank];
            output.insert(output.end(), part[bank].begin(), part[bank].end());
        }
    }
    const auto fragmented_map = recover(fragmented, {}, automatic);
    assert(fragmented_map.size() == 9);
    verify(fragmented, fragmented_map);
    verify_predictions(modes, separate, fragmented_map);
    bool found_tail = false;
    for (const auto& region : fragmented_map) found_tail |= region.first == remap_start;
    assert(found_tail);

    lower.functions.clear();
    upper.functions.clear();
    const auto explicit_map = recover(ranged_sets, {lower, upper}, uniform);
    verify(ranged_sets, explicit_map);
    assert(explicit_map[0].first == 0 && explicit_map[1].last == (8ULL << 30) - 1);

    // The same timing set may cross a range boundary: constrain each part locally.
    BankSets crossing(16);
    for (size_t i = 0; i < ranged_sets.size(); ++i) {
        auto& bank = crossing[i % crossing.size()];
        bank.insert(bank.end(), ranged_sets[i].begin(), ranged_sets[i].end());
    }
    const auto crossed = recover(crossing, {lower, upper}, uniform);
    verify(crossing, crossed);

    // Missing banks need not be a power of two; constant functions are removed.
    BankSets partial(regular.begin(), regular.begin() + 5);
    verify(partial, recover(partial, {}, uniform));

    // Inconsistent/noisy labels and too-small leaves must not produce a map.
    auto noisy = asymmetric;
    noisy[0].push_back(asymmetric[1].front());
    must_fail([&] { recover(noisy, {}, automatic); });
    auto sparse = regular;
    sparse[0].resize(7);
    verify_predictions({normal}, sparse, recover(sparse, {}, automatic));
    for (auto& bank : sparse) bank.resize(2);
    must_fail([&] { recover(sparse, {}, automatic); });
    auto duplicates = regular;
    duplicates.push_back(regular.front());
    must_fail([&] { recover(duplicates, {}, uniform); });
    SolverOptions limited = automatic;
    limited.max_nodes = 1;
    must_fail([&] { recover(asymmetric, {}, limited); });
    must_fail([&] { recover(regular, {range("0:100"), range("100:200")}, uniform); });
    must_fail([&] { recover({}, {}, uniform); });
    SolverOptions invalid;
    invalid.high = 64;
    must_fail([&] { recover(regular, {}, invalid); });

    // Round-trip range/selector maps and legacy flat maps.
    std::ostringstream serialized;
    write_map(serialized, split, true);
    std::istringstream input(serialized.str());
    verify(asymmetric, read_map(input));
    std::istringstream flat(" # comment\n6 14\n15 19 # inline\n16 20\n");
    const auto flat_map = read_map(flat);
    assert(flat_map.size() == 1 && flat_map[0].functions == normal.functions);
    std::istringstream legacy("region\nselector 0 6\n14 19\n\nregion\nselector 1 6\n14 17\n");
    const auto legacy_map = read_map(legacy);
    assert(bank_id(legacy_map, 0) == 0 && bank_id(legacy_map, 64) == 2);
    std::istringstream hashed("[0x0-0xffff]\nselector 1 6 7\n14 15\n");
    const auto hashed_map = read_map(hashed);
    assert(hashed_map.front().contains(64) && !hashed_map.front().contains(192));

    // Inclusive range endpoints, unmatched addresses, and ambiguous sections.
    std::istringstream endpoints("[0x100-0x1ff]\n6\n[0x200-0x2ff]\n7\n");
    const auto endpoints_map = read_map(endpoints);
    assert(bank_id(endpoints_map, 0x100) == 0);
    assert(bank_id(endpoints_map, 0x1ff) == 1);
    assert(bank_id(endpoints_map, 0x200) == 2);
    assert(bank_id(endpoints_map, 0x2ff) == 3);
    must_fail([&] { bank_id(endpoints_map, 0xff); });
    must_fail([&] { bank_id(endpoints_map, 0x300); });
    std::istringstream overlapping("[0x0-0xff]\n6\n[0x0-0xff]\n7\n");
    const auto overlapping_map = read_map(overlapping);
    must_fail([&] { bank_id(overlapping_map, 0); });
    for (const auto& text : {"", "[0x100-0x0]\n6\n", "[0-100]\n", "64\n", "6 6\n",
                              "selector 0 6\n14\n", "6\n[0-100]\n7\n", "nonsense\n",
                              "region\nselector 2 6\n14\n", "[0-100\n6\n",
                              "interleave 3 6 0\n14\n",
                              "[0x0-0xfff]\ninterleave 1 6 0\n14\n",
                              "[0x0-0xfff]\ninterleave 3 64 0\n14\n",
                              "[0x0-0xfff]\ninterleave 3 6 0x2000\n14\n",
                              "[0x0-0xfff]\nchannel 0\n14\n",
                              "[0x0-0xfff]\ninterleave 3 6 0\nchannel 3\n14\n",
                              "[0x0-0xfff]\ninterleave 3 6 0 extra\n14\n",
                              "[0x0-0xfff]\n14\ninterleave 3 6 0\n"}) {
        must_fail([&] { std::istringstream bad(text); read_map(bad); });
    }

    // Symmetric 3-channel interleaving with 1GiB PCI MMIO hole (Haswell-E / X99 layout).
    Region x99_3ch;
    x99_3ch.first = 0x100000000ULL;
    x99_3ch.last = 0x33fffffffULL;
    x99_3ch.interleave = Interleave{3, 6, 0x40000000ULL, false, 0};
    x99_3ch.functions = {bits({6, 20}), bits({17, 21}), bits({18, 22}), bits({19, 23})};
    const auto x99_sets = samples({x99_3ch}, 60, 5930);
    assert(x99_sets.size() == 48);
    const auto x99_uniform = recover(x99_sets, {}, uniform);
    assert(x99_uniform.size() == 1 && x99_uniform[0].interleave.ways == 3 &&
           x99_uniform[0].interleave.shift == 6 && x99_uniform[0].functions.size() == 4);
    verify(x99_sets, x99_uniform);
    verify_predictions({x99_3ch}, x99_sets, x99_uniform);
    const auto x99_auto = recover(x99_sets, {}, automatic);
    assert(x99_auto.size() == 1 && x99_auto[0].interleave.ways == 3);
    verify(x99_sets, x99_auto);
    verify_predictions({x99_3ch}, x99_sets, x99_auto);
    {
        std::ostringstream out;
        write_map(out, x99_auto, true);
        std::istringstream in(out.str());
        const auto rt = read_map(in);
        verify(x99_sets, rt);
        verify_predictions({x99_3ch}, x99_sets, rt);
    }

    // Outlier tolerance on 3-channel sets: strict rejects, tolerant recovers exact mapping.
    auto x99_noisy = x99_sets;
    x99_noisy[0].push_back(x99_sets[17].front()); // wrong channel + bank
    x99_noisy[5].push_back(x99_sets[6].front());  // same channel, wrong bank
    must_fail([&] { recover(x99_noisy, {}, automatic); });
    SolverOptions tolerant = automatic;
    tolerant.max_outlier_rate = 0.01;
    const auto x99_recovered_noisy = recover(x99_noisy, {}, tolerant);
    assert(x99_recovered_noisy.size() == 1 && x99_recovered_noisy[0].interleave.ways == 3);
    const auto mism = count_mismatches(x99_noisy, x99_recovered_noisy);
    assert(mism.first == 2);
    verify_predictions({x99_3ch}, x99_sets, x99_recovered_noisy);

    // Symmetric 6-channel interleaving at 256B granularity (bit 8).
    Region ch6;
    ch6.first = 0;
    ch6.last = (6ULL << 30) - 1;
    ch6.interleave = Interleave{6, 8, 0, false, 0};
    ch6.functions = {bits({14, 18}), bits({15, 19}), bits({16, 20})};
    const auto ch6_sets = samples({ch6}, 50, 6666);
    assert(ch6_sets.size() == 48);
    const auto ch6_map = recover(ch6_sets, {}, uniform);
    assert(ch6_map.size() == 1 && ch6_map[0].interleave.ways == 6 && ch6_map[0].interleave.shift == 8);
    verify(ch6_sets, ch6_map);
    verify_predictions({ch6}, ch6_sets, ch6_map);

    // Asymmetric 3-channel: Ch0 has 16 banks (4 functions), Ch1 & Ch2 have 8 banks (3 functions).
    Region ac0, ac1, ac2;
    ac0.last = ac1.last = ac2.last = (6ULL << 30) - 1;
    ac0.interleave = Interleave{3, 6, 0, true, 0};
    ac1.interleave = Interleave{3, 6, 0, true, 1};
    ac2.interleave = Interleave{3, 6, 0, true, 2};
    ac0.functions = {bits({14, 19}), bits({15, 20}), bits({17, 21}), bits({18, 22})};
    ac1.functions = {bits({14, 18}), bits({15, 19}), bits({17, 20})};
    ac2.functions = {bits({14, 17}), bits({15, 18}), bits({16, 19})};
    const auto asym_3ch = samples({ac0, ac1, ac2}, 60, 31337);
    assert(asym_3ch.size() == 32);
    must_fail([&] { recover(asym_3ch, {}, uniform); });
    const auto asym_3ch_map = recover(asym_3ch, {}, automatic);
    assert(asym_3ch_map.size() == 3);
    verify(asym_3ch, asym_3ch_map);
    verify_predictions({ac0, ac1, ac2}, asym_3ch, asym_3ch_map);

    // Multi-range 3-channel spanning low RAM (offset 0) and high RAM (offset 0x40000000):
    // unified into a single region with hole 0xc0000000-0xffffffff + interleave 3 6 0x0.
    Region low_3ch = x99_3ch;
    low_3ch.first = 0;
    low_3ch.last = 0xbfffffffULL;
    low_3ch.interleave = Interleave{3, 6, 0, false, 0};
    const auto low_sets = samples({low_3ch}, 40, 1111);
    const auto high_sets_3ch = samples({x99_3ch}, 40, 2222);
    BankSets spanning_3ch(48);
    for (size_t i = 0; i < 48; ++i) {
        spanning_3ch[i].insert(spanning_3ch[i].end(), low_sets[i].begin(), low_sets[i].end());
        spanning_3ch[i].insert(spanning_3ch[i].end(), high_sets_3ch[i].begin(), high_sets_3ch[i].end());
    }
    const auto spanning_map = recover(spanning_3ch, {}, uniform);
    assert(spanning_map.size() == 1 && spanning_map[0].addr_offset.is_hole() &&
           spanning_map[0].addr_offset.hole_first() == 0xc0000000ULL &&
           spanning_map[0].addr_offset.hole_last() == 0xffffffffULL &&
           spanning_map[0].interleave.ways == 3 && spanning_map[0].interleave.shift == 6);
    verify(spanning_3ch, spanning_map);
    verify_predictions({low_3ch, x99_3ch}, [&]() {
        BankSets sep = low_sets;
        sep.insert(sep.end(), high_sets_3ch.begin(), high_sets_3ch.end());
        return sep;
    }(), spanning_map);

    // Asymmetric 4-channel with multi-bit XOR channel hashes (Haswell-EP / Xeon E5 v3 style):
    // Ch0 (2x2R, 64 banks) vs Ch1/Ch2/Ch3 (2x1R, 32 banks each), selected by 7^17 and 8^12^14^16^18^20^22^24^26.
    const uint64_t ch1_hash = bits({7, 17});
    const uint64_t ch0_hash = bits({8, 12, 14, 16, 18, 20, 22, 24, 26});
    Region xeon_a, xeon_b, xeon_cd;
    xeon_a.first = xeon_b.first = xeon_cd.first = 0xf00000000ULL;
    xeon_a.last = xeon_b.last = xeon_cd.last = 0xf3fffffffULL;
    xeon_a.selectors = {Selector{ch1_hash, 0}, Selector{ch0_hash, 0}};
    xeon_a.functions = {bits({15}), bits({16}), bits({6, 24}), bits({21, 25}), bits({22, 26}), bits({23, 27})};
    xeon_b.selectors = {Selector{ch1_hash, 0}, Selector{ch0_hash, 1}};
    xeon_b.functions = {bits({15}), bits({6, 23}), bits({20, 24}), bits({21, 25}), bits({22, 26})};
    xeon_cd.selectors = {Selector{ch1_hash, 1}};
    xeon_cd.functions = {bits({15}), bits({8, 12, 14, 16, 18}), bits({6, 23}), bits({20, 24}), bits({21, 25}), bits({22, 26})};
    const auto xeon_sets = samples({xeon_a, xeon_b, xeon_cd}, 40, 2658);
    assert(xeon_sets.size() == 160);
    must_fail([&] { recover(xeon_sets, {}, uniform); });
    const auto xeon_map = recover(xeon_sets, {}, automatic);
    assert(xeon_map.size() == 3);
    verify(xeon_sets, xeon_map);
    verify_predictions({xeon_a, xeon_b, xeon_cd}, xeon_sets, xeon_map);
    {
        std::ostringstream out;
        write_map(out, xeon_map, true);
        std::istringstream in(out.str());
        const auto rt = read_map(in);
        verify(xeon_sets, rt);
        verify_predictions({xeon_a, xeon_b, xeon_cd}, xeon_sets, rt);
    }

    // Partial sampling (128 of 160 banks) and outlier tolerance on multi-bit XOR asymmetric channels.
    BankSets xeon_partial(xeon_sets.begin(), xeon_sets.begin() + 128);
    const auto xeon_partial_map = recover(xeon_partial, {}, automatic);
    assert(xeon_partial_map.size() == 3);
    verify(xeon_partial, xeon_partial_map);

    auto xeon_noisy = xeon_sets;
    xeon_noisy[0].push_back(xeon_sets[100].front());  // inter-channel outlier (Ch2/3 into Ch0)
    xeon_noisy[70].push_back(xeon_sets[10].front());  // inter-channel outlier (Ch0 into Ch1)
    xeon_noisy[110].push_back(xeon_sets[111].front()); // intra-channel outlier (same channel, wrong bank)
    must_fail([&] { recover(xeon_noisy, {}, automatic); });
    const auto xeon_noisy_map = recover(xeon_noisy, {}, tolerant);
    assert(xeon_noisy_map.size() == 3);
    const auto xeon_mism = count_mismatches(xeon_noisy, xeon_noisy_map);
    assert(xeon_mism.first == 3);
    verify_predictions({xeon_a, xeon_b, xeon_cd}, xeon_sets, xeon_noisy_map);

    // Histogram k-means + valley thresholding tests (Rocket Lake multi-modal, outliers, edge cases).
    {
        std::mt19937 rng(4242);
        auto add_gauss = [&](std::vector<size_t>& h, size_t n, double mu, double sd) {
            std::normal_distribution<double> dist(mu, sd);
            for (size_t i = 0; i < n; ++i) {
                int b = (int)std::floor(dist(rng) + 0.5);
                b = std::max(1, std::min(1999, b));
                h[b]++;
            }
        };
        auto run_th = [](const std::vector<size_t>& h) {
            int mn = 2000, mx = 0;
            for (int b = 0; b < (int)h.size(); ++b) {
                if (h[b]) { mn = std::min(mn, b); mx = std::max(mx, b); }
            }
            return find_kmeans_threshold(h.data(), mn, mx);
        };

        // 1. Multi-modal Rocket Lake same-bank peak (378 / 398 / 428) vs diff-bank (295).
        std::vector<size_t> rkl(2000, 0);
        rkl[240] = 1;
        add_gauss(rkl, 11880, 295.0, 9.0);
        add_gauss(rkl, 30, 378.0, 5.0);
        add_gauss(rkl, 60, 398.0, 6.0);
        add_gauss(rkl, 30, 428.0, 7.0);
        auto km = run_th(rkl);
        assert(km.threshold >= 330 && km.threshold <= 368);

        // 2. Same histogram + 6 extreme tail outliers (interrupt/refresh spikes).
        std::vector<size_t> rkl_out = rkl;
        rkl_out[780] = 1; rkl_out[850] = 1; rkl_out[920] = 1;
        rkl_out[1100] = 1; rkl_out[1300] = 1; rkl_out[1450] = 1;
        km = run_th(rkl_out);
        assert(km.threshold >= 330 && km.threshold <= 368);

        // 3. Wide 2-lobe diff-bank (275 + 305) + low row-hit (180) + 60 dual-rank same-bank.
        std::vector<size_t> wide_dr(2000, 0);
        wide_dr[180] = 1;
        add_gauss(wide_dr, 6000, 275.0, 8.0);
        add_gauss(wide_dr, 5940, 305.0, 9.0);
        add_gauss(wide_dr, 15, 378.0, 5.0);
        add_gauss(wide_dr, 30, 398.0, 6.0);
        add_gauss(wide_dr, 15, 430.0, 7.0);
        km = run_th(wide_dr);
        assert(km.threshold >= 335 && km.threshold <= 368);

        // 4. Overlapping tails (no completely empty valley).
        std::vector<size_t> overlap(2000, 0);
        overlap[220] = 1;
        add_gauss(overlap, 7875, 285.0, 16.0);
        add_gauss(overlap, 125, 400.0, 12.0);
        km = run_th(overlap);
        assert(km.threshold >= 335 && km.threshold <= 372);

        // 5. Last bank in pool (1 row-hit at 240 + 60 same-bank at 378..428).
        std::vector<size_t> last_bank(2000, 0);
        last_bank[240] = 1;
        add_gauss(last_bank, 15, 378.0, 5.0);
        add_gauss(last_bank, 30, 398.0, 6.0);
        add_gauss(last_bank, 15, 428.0, 7.0);
        km = run_th(last_bank);
        assert(km.threshold >= 245 && km.threshold <= 365);

        // 6. Unimodal diff-bank + 3 stray spikes (no real bank cluster -> reject with 0).
        std::vector<size_t> unimodal(2000, 0);
        unimodal[240] = 1;
        add_gauss(unimodal, 4000, 290.0, 9.0);
        unimodal[600] = 1; unimodal[700] = 1; unimodal[800] = 1;
        km = run_th(unimodal);
        assert(km.threshold == 0);

        // 7. Extreme sub-peak split (370 / 395 / 550) must still pick the diff/same valley.
        std::vector<size_t> extreme(2000, 0);
        extreme[240] = 1;
        add_gauss(extreme, 11880, 295.0, 9.0);
        add_gauss(extreme, 30, 370.0, 5.0);
        add_gauss(extreme, 60, 395.0, 5.0);
        add_gauss(extreme, 30, 550.0, 7.0);
        km = run_th(extreme);
        assert(km.threshold >= 330 && km.threshold <= 365);

        // 8. median_threshold stays unaffected by high-threshold outliers.
        assert(median_threshold({355, 360, 358, 410, 356}) == 358);
        assert(median_threshold({}) == 0);

        // 8b. AArch64 cntfrq_el0-based timing loop auto-tuning across timer tiers.
        {
            const TimingLoopConfig c0 = arm64_auto_timing_loops(0);
            assert(c0.outer == 3 && c0.inner == 20);
            const TimingLoopConfig c19 = arm64_auto_timing_loops(19200000ULL);
            assert(c19.outer == 3 && c19.inner == 20);
            const TimingLoopConfig c24 = arm64_auto_timing_loops(24000000ULL);
            assert(c24.outer == 3 && c24.inner == 20);
            const TimingLoopConfig c31 = arm64_auto_timing_loops(31250000ULL);
            assert(c31.outer == 3 && c31.inner == 20);
            const TimingLoopConfig c54 = arm64_auto_timing_loops(54000000ULL);
            assert(c54.outer == 4 && c54.inner == 12);
            const TimingLoopConfig c100 = arm64_auto_timing_loops(100000000ULL);
            assert(c100.outer == 6 && c100.inner == 5);
            const TimingLoopConfig c300 = arm64_auto_timing_loops(300000000ULL);
            assert(c300.outer == 7 && c300.inner == 3);
            const TimingLoopConfig c1g = arm64_auto_timing_loops(1000000000ULL);
            assert(c1g.outer == 8 && c1g.inner == 2);

            // Pairwise hierarchy probing inner-loop floor scales up on low-frequency
            // AArch64 timers (19.2-31.25 MHz) so ~3-4 ns sub-channel deltas don't
            // quantize near the noise floor, while staying at 50 on >= 54 MHz / 1 GHz.
            assert(arm64_hierarchy_min_inner(0) == 50);
            assert(arm64_hierarchy_min_inner(19200000ULL) == 110);
            assert(arm64_hierarchy_min_inner(24000000ULL) == 110);
            assert(arm64_hierarchy_min_inner(31250000ULL) == 100);
            assert(arm64_hierarchy_min_inner(54000000ULL) == 50);
            assert(arm64_hierarchy_min_inner(100000000ULL) == 50);
            assert(arm64_hierarchy_min_inner(1000000000ULL) == 50);
        }

        // 8c. Auto mapping size calculation and /proc/meminfo parser.
        {
            const uint64_t kMiB = 1024ULL * 1024ULL;
            const uint64_t kGiB = 1024ULL * kMiB;

            // Parser prefers MemAvailable, falls back to MemFree + Buffers + Cached.
            assert(parse_meminfo_available_bytes(
                       "MemTotal:       16000000 kB\n"
                       "MemFree:         2000000 kB\n"
                       "MemAvailable:   14000000 kB\n"
                       "Buffers:          100000 kB\n"
                       "Cached:          5000000 kB\n") == 14000000ULL * 1024ULL);
            assert(parse_meminfo_available_bytes(
                       "MemTotal:        8000000 kB\n"
                       "MemFree:         1000000 kB\n"
                       "Buffers:          500000 kB\n"
                       "Cached:          2500000 kB\n") == 4000000ULL * 1024ULL);
            assert(parse_meminfo_available_bytes("") == 0);

            // Auto-sizing across small boards, 8-64 GiB systems, huge servers, and HugeTLB pools.
            assert(compute_auto_mapping_size(0) == 1ULL * kGiB);
            assert(compute_auto_mapping_size(350ULL * kMiB) == 256ULL * kMiB);       // RPi Zero 2 (~512M)
            assert(compute_auto_mapping_size(6553ULL * kMiB) == 4864ULL * kMiB);     // 6.4 GiB avail (Orin Nano)
            assert(compute_auto_mapping_size(7577ULL * kMiB) == 5632ULL * kMiB);     // 7.4 GiB avail (RPi 5)
            assert(compute_auto_mapping_size(14ULL * kGiB) == 10ULL * kGiB);         // 14 GiB avail (16 GiB Ryzen 5 5500)
            assert(compute_auto_mapping_size(27ULL * kGiB) == 20ULL * kGiB);         // 27 GiB avail (32 GiB Orin AGX)
            assert(compute_auto_mapping_size(45ULL * kGiB) == 33ULL * kGiB);         // 45 GiB avail (48 GiB Core i5-6500)
            assert(compute_auto_mapping_size(57ULL * kGiB) == 42ULL * kGiB);         // 57 GiB avail (64 GiB Orin AGX)
            assert(compute_auto_mapping_size(60ULL * kGiB) == 45ULL * kGiB);         // 60 GiB avail (64 GiB Core i7-11700KF)
            assert(compute_auto_mapping_size(512ULL * kGiB) == 128ULL * kGiB);       // cap at 128 GiB
            // Pre-allocated HugeTLB pool overrides smaller RAM target when larger.
            assert(compute_auto_mapping_size(4ULL * kGiB, 10ULL * kGiB) == 10ULL * kGiB);
            assert(compute_auto_mapping_size(40ULL * kGiB, 2ULL * kGiB) == 30ULL * kGiB);
        }

        // 9. Quantized timer histograms (e.g. AMD Zen 3 36-cycle RDTSC ticks):
        //    adjacent ticks 324 and 360 have 35 empty bins between them (0 missing ticks),
        //    which must NOT be mistaken for a valley before the true 360..468 gap.
        {
            std::vector<size_t> zen_bad1(2000, 0);
            zen_bad1[324] = 5216; zen_bad1[360] = 463; zen_bad1[468] = 103; zen_bad1[504] = 13;
            km = run_th(zen_bad1);
            assert(km.threshold >= 370 && km.threshold <= 460);

            std::vector<size_t> zen_bad2(2000, 0);
            zen_bad2[324] = 2515; zen_bad2[360] = 110; zen_bad2[468] = 206; zen_bad2[504] = 31;
            km = run_th(zen_bad2);
            assert(km.threshold >= 370 && km.threshold <= 460);

            std::vector<size_t> zen_396(2000, 0);
            zen_396[324] = 4095; zen_396[360] = 901; zen_396[396] = 1; zen_396[468] = 93; zen_396[504] = 94;
            km = run_th(zen_396);
            assert(km.threshold >= 400 && km.threshold <= 460);

            std::vector<size_t> zen_last(2000, 0);
            zen_last[324] = 1; zen_last[468] = 60; zen_last[504] = 30;
            km = run_th(zen_last);
            assert(km.threshold >= 360 && km.threshold <= 460);
        }
    }

    // Bank-group format, lookup, and GF(2) subspace recovery tests (nested representation).
    {
        // Format round-trip (flat and sectioned) and invalid syntax rejection.
        // 2 bank-within-BG functions + 2 bank_group functions = 4 total bank functions (16 banks, 4 BGs).
        std::istringstream flat_bg(
            "16 20\n17 21\n"
            "bank_group 6 14\nbank_group 15 19\n");
        const auto parsed_bg = read_map(flat_bg);
        assert(parsed_bg.size() == 1 && parsed_bg[0].functions.size() == 4 &&
               parsed_bg[0].bank_group_bits == 2);
        assert(has_bank_groups(parsed_bg));
        assert(parsed_bg[0].bank_count() == 16 && parsed_bg[0].bank_group_count() == 4);
        assert(bank_id(parsed_bg, 0) == 0 && bank_group_id(parsed_bg, 0) == 0);
        // Flipping bank-in-BG bit 16 changes bank_id (0 -> 1) while keeping bank_group_id == bank_id >> 2.
        assert(bank_id(parsed_bg, 1ULL << 16) == 1 && bank_group_id(parsed_bg, 1ULL << 16) == 0);
        // Flipping BG bit 14 advances bank_id by 4 (0 -> 4) and bank_group_id by 1 (0 -> 1).
        assert(bank_id(parsed_bg, 1ULL << 14) == 4 && bank_group_id(parsed_bg, 1ULL << 14) == 1);
        {
            std::ostringstream out;
            write_map(out, parsed_bg, false);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].functions == parsed_bg[0].functions &&
                   rt[0].bank_group_bits == parsed_bg[0].bank_group_bits);
        }

        // Mixed multi-region map (one region with BG, one without).
        std::istringstream mixed_bg(
            "[0x0-0xfff]\n7\n8\nbank_group 6\n"
            "\n[0x1000-0x1fff]\n6\n7\n");
        const auto mixed_bg_map = read_map(mixed_bg);
        uint64_t bg_val = 99;
        assert(mixed_bg_map[0].functions.size() == 3 && mixed_bg_map[0].bank_group_bits == 1);
        assert(try_bank_group_id(mixed_bg_map, 0x40, bg_val) && bg_val == 1);
        assert(bank_id(mixed_bg_map, 0x40) == 4); // BG 1 -> banks [4, 5, 6, 7]
        assert(!try_bank_group_id(mixed_bg_map, 0x1040, bg_val));
        must_fail([&] { bank_group_id(mixed_bg_map, 0x1040); });

        for (const auto& bad_text : {
                 "bank_group 6\n7\n8\n",
                 "6\nbank_group 7\n8\n",
                 "bank_group 6\nbank_group 7\n",
                 "6\n7\nbank_group\n",
                 "[0x0-0xfff]\n6\nbank_group 7\nselector 0 8\n"}) {
            must_fail([&] { std::istringstream bad(bad_text); read_map(bad); });
        }

        // Helper: verify recovered nested BG partition matches ground-truth BG functions
        // AND bank_id / banks_per_group == bank_group_id for every bank.
        auto verify_bg_partition = [](const BankSets& sets, const std::vector<Region>& truth,
                                      const std::vector<Region>& recovered, size_t banks_per_group) {
            verify(sets, recovered);
            std::map<uint64_t, uint64_t> truth_to_rec, rec_to_truth;
            for (const auto& bank : sets) {
                const uint64_t a = bank.front();
                const uint64_t tb = bank_group_id(truth, a);
                const uint64_t rb = bank_group_id(recovered, a);
                const uint64_t bid = bank_id(recovered, a);
                assert(bid / banks_per_group == rb);
                if (truth_to_rec.count(tb)) assert(truth_to_rec[tb] == rb);
                else truth_to_rec[tb] = rb;
                if (rec_to_truth.count(rb)) assert(rec_to_truth[rb] == tb);
                else rec_to_truth[rb] = tb;
                for (auto pa : bank) {
                    assert(bank_group_id(recovered, pa) == rb);
                    assert(bank_id(recovered, pa) == bid);
                }
            }
        };

        // 1. Orin-like 128-bank system (4 channels x 2 sub-ch x 4 BGs x 4 banks) with
        //    per-controller baseline skew (+0/+3/+9/+15), sub-channel (+5), BG (+32),
        //    noise, and 3% cache-conflict outliers.
        Region orin;
        orin.last = (1ULL << 34) - 1;
        // Nested ground truth: 2 bank-within-BG functions followed by 5 BG functions.
        orin.functions = {
            bits({11, 17, 19, 25, 27, 28, 31}),
            bits({9, 12, 22, 23, 24, 31, 33}),
            bits({9, 12, 15, 19, 20, 23, 25, 28, 32}),
            bits({11, 15, 16, 21, 23, 24, 26, 31, 32}),
            bits({9, 12, 13, 14, 17, 21, 26, 30, 33}),
            bits({9, 10, 12, 16, 20, 24, 26, 29, 32, 33}),
            bits({11, 14, 17, 18, 20, 21, 22, 25, 26, 27, 29}),
        };
        orin.bank_group_bits = 5;
        const auto orin_sets = samples({orin}, 24, 7777);
        auto orin_rec = recover(orin_sets, {}, uniform);
        assert(orin_rec.size() == 1 && orin_rec[0].functions.size() == 7);

        std::mt19937 rng(98765);
        std::normal_distribution<double> noise(0.0, 2.0);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        const double ch_skew[4] = {0.0, 3.0, 9.0, 14.0};
        const uint64_t ch_m0 = bits({10, 13, 15, 18, 21, 22, 23, 25, 27, 30, 31});
        const uint64_t ch_m1 = bits({9, 10, 12, 13, 14, 15, 16, 17, 19, 21, 23, 24, 25, 28, 29, 30});
        const uint64_t sub_m = bits({11, 14, 17, 18, 20, 21, 22, 25, 26, 27, 29});

        const size_t B = orin_sets.size();
        std::vector<std::vector<double>> orin_timings(B, std::vector<double>(B, 0.0));
        for (size_t i = 0; i < B; ++i) {
            const uint64_t ai = orin_sets[i].front();
            const uint64_t chi = parity(ai & ch_m0) | (parity(ai & ch_m1) << 1);
            const uint64_t subi = (chi << 1) | parity(ai & sub_m);
            const uint64_t bgi = orin.bank_group_color(ai);
            for (size_t j = i + 1; j < B; ++j) {
                const uint64_t aj = orin_sets[j].front();
                const uint64_t chj = parity(aj & ch_m0) | (parity(aj & ch_m1) << 1);
                const uint64_t subj = (chj << 1) | parity(aj & sub_m);
                const uint64_t bgj = orin.bank_group_color(aj);
                double t = 620.0 + ch_skew[chi] + ch_skew[chj] + noise(rng);
                if (bgi == bgj) t += 32.0;
                else if (subi == subj) t += 5.0;
                if (uni(rng) < 0.03) t += 20.0; // occasional L2/L3 collision spike
                orin_timings[i][j] = orin_timings[j][i] = t;
            }
        }
        const auto orin_bg_res = recover_bank_groups(orin_sets, orin_rec, orin_timings);
        assert(orin_bg_res.size() == 1 && orin_bg_res[0].found);
        assert(orin_bg_res[0].banks_per_group == 4 && orin_bg_res[0].bank_groups == 32);
        assert(orin_rec[0].functions.size() == 7 && orin_rec[0].bank_group_bits == 5);
        verify_bg_partition(orin_sets, {orin}, orin_rec, 4);

        // 2. Sparse anchor-only matrix (24 anchors out of 128 banks) still recovers exact BGs.
        auto orin_rec_sparse = recover(orin_sets, {}, uniform);
        std::vector<std::vector<double>> sparse_timings(B, std::vector<double>(B, 0.0));
        for (size_t k = 0; k < 24; ++k) {
            const size_t a = (k * B) / 24;
            for (size_t b = 0; b < B; ++b) {
                if (a == b) continue;
                sparse_timings[a][b] = sparse_timings[b][a] = orin_timings[a][b];
            }
        }
        const auto sparse_res = recover_bank_groups(orin_sets, orin_rec_sparse, sparse_timings);
        assert(sparse_res.size() == 1 && sparse_res[0].found && sparse_res[0].bank_groups == 32);
        verify_bg_partition(orin_sets, {orin}, orin_rec_sparse, 4);

        // 3. 3-channel interleaved DDR4/5 region with 4 BGs/channel (12 bank groups total).
        Region x99_bg = x99_3ch;
        x99_bg.functions = {bits({18, 22}), bits({19, 23}), bits({6, 20}), bits({17, 21})};
        x99_bg.bank_group_bits = 2;
        auto x99_rec_bg = recover(x99_sets, {}, uniform);
        const size_t NB3 = x99_sets.size();
        std::vector<std::vector<double>> t3(NB3, std::vector<double>(NB3, 0.0));
        for (size_t i = 0; i < NB3; ++i) {
            const uint64_t bgi = x99_bg.bank_group_color(x99_sets[i].front());
            for (size_t j = i + 1; j < NB3; ++j) {
                const uint64_t bgj = x99_bg.bank_group_color(x99_sets[j].front());
                double t = 400.0 + noise(rng) + (bgi == bgj ? 18.0 : 0.0);
                t3[i][j] = t3[j][i] = t;
            }
        }
        const auto bg3_res = recover_bank_groups(x99_sets, x99_rec_bg, t3);
        assert(bg3_res.size() == 1 && bg3_res[0].found);
        assert(bg3_res[0].banks_per_group == 4 && bg3_res[0].bank_groups == 12);
        assert(x99_rec_bg[0].functions.size() == 4 && x99_rec_bg[0].bank_group_bits == 2);
        assert(x99_rec_bg[0].bank_group_count() == 12);
        verify_bg_partition(x99_sets, {x99_bg}, x99_rec_bg, 4);
        {
            std::ostringstream out;
            write_map(out, x99_rec_bg, true);
            std::istringstream in(out.str());
            verify_bg_partition(x99_sets, {x99_bg}, read_map(in), 4);
        }

        // 4. Full 4-level hierarchy recovery (128 banks -> 32 BGs -> 8 sub-channels -> 4 channels)
        //    and round-trip of the comment-grouped nested map format.
        auto orin_hier = recover(orin_sets, {}, uniform);
        const auto hier_res = recover_hierarchy(orin_sets, orin_hier, orin_timings);
        assert(hier_res.size() == 1);
        assert(hier_res[0].bank_group.found && hier_res[0].bank_group.bank_groups == 32);
        assert(hier_res[0].subchannel_found && hier_res[0].subchannels == 8);
        assert(hier_res[0].channel_found && hier_res[0].channels == 4);
        assert(orin_hier[0].functions.size() == 7 &&
               orin_hier[0].bank_group_bits == 5 &&
               orin_hier[0].subchannel_bits == 3 &&
               orin_hier[0].channel_bits == 2);
        verify_bg_partition(orin_sets, {orin}, orin_hier, 4);
        for (const auto& bank : orin_sets) {
            const uint64_t a = bank.front();
            const uint64_t bid = bank_id(orin_hier, a);
            assert(bank_group_id(orin_hier, a) == bid / 4);
            assert(subchannel_id(orin_hier, a) == bid / 16);
            assert(channel_id(orin_hier, a) == bid / 32);
        }
        {
            std::ostringstream out;
            write_map(out, orin_hier, false);
            const std::string text = out.str();
            assert(text.find("# Bank-within-BG (2 bits)") != std::string::npos);
            assert(text.find("# BG-within-subchannel (2 bits)") != std::string::npos);
            assert(text.find("# Subchannel-within-channel (1 bit)") != std::string::npos);
            assert(text.find("# Channel / memory controller (2 bits)") != std::string::npos);
            std::istringstream in(text);
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].functions == orin_hier[0].functions &&
                   rt[0].bank_group_bits == 5 && rt[0].subchannel_bits == 3 &&
                   rt[0].channel_bits == 2);
            verify_bg_partition(orin_sets, {orin}, rt, 4);
        }

        // 5. Negative tests: controller-only skew detects channels (NOT bank groups/subchannels),
        //    and pure uniform noise detects no hierarchy levels at all.
        auto orin_no_bg = recover(orin_sets, {}, uniform);
        std::vector<std::vector<double>> null_timings(B, std::vector<double>(B, 0.0));
        std::vector<std::vector<double>> pure_noise(B, std::vector<double>(B, 0.0));
        for (size_t i = 0; i < B; ++i) {
            const uint64_t ai = orin_sets[i].front();
            const uint64_t chi = parity(ai & ch_m0) | (parity(ai & ch_m1) << 1);
            for (size_t j = i + 1; j < B; ++j) {
                const uint64_t aj = orin_sets[j].front();
                const uint64_t chj = parity(aj & ch_m0) | (parity(aj & ch_m1) << 1);
                double t = 620.0 + ch_skew[chi] + ch_skew[chj] + noise(rng);
                if (uni(rng) < 0.03) t += 20.0;
                null_timings[i][j] = null_timings[j][i] = t;
                double pn = 624.0 + noise(rng) + (uni(rng) < 0.03 ? 20.0 : 0.0);
                pure_noise[i][j] = pure_noise[j][i] = pn;
            }
        }
        const auto null_res = recover_bank_groups(orin_sets, orin_no_bg, null_timings);
        assert(null_res.size() == 1 && !null_res[0].found);
        assert(!has_bank_groups(orin_no_bg));

        // Controller-only skew: recover_hierarchy detects 4 channels, no BG/subchannel.
        auto orin_ch_only = recover(orin_sets, {}, uniform);
        const auto ch_only_res = recover_hierarchy(orin_sets, orin_ch_only, null_timings);
        assert(ch_only_res.size() == 1 && !ch_only_res[0].bank_group.found &&
               !ch_only_res[0].subchannel_found && ch_only_res[0].channel_found &&
               ch_only_res[0].channels == 4);
        assert(orin_ch_only[0].channel_bits == 2 && !orin_ch_only[0].has_bank_groups());

        // Pure uniform noise: recover_hierarchy detects nothing.
        auto orin_flat = recover(orin_sets, {}, uniform);
        const auto flat_res = recover_hierarchy(orin_sets, orin_flat, pure_noise);
        assert(flat_res.size() == 1 && !flat_res[0].bank_group.found &&
               !flat_res[0].subchannel_found && !flat_res[0].channel_found);
        assert(!has_bank_groups(orin_flat) && !has_subchannels(orin_flat) && !has_channels(orin_flat));

        // Explicit serialized single-address per-bank latencies resolve 4 channels even
        // when pairwise timings have zero controller skew.
        const double single_ch_lat[4] = {2430.0, 2447.0, 2490.0, 2526.0};
        std::vector<double> single_lats(B, 0.0);
        for (size_t i = 0; i < B; ++i) {
            const uint64_t ai = orin_sets[i].front();
            const uint64_t chi = parity(ai & ch_m0) | (parity(ai & ch_m1) << 1);
            single_lats[i] = single_ch_lat[chi] + noise(rng);
        }
        auto orin_single_ch = recover(orin_sets, {}, uniform);
        const auto single_res = recover_hierarchy(
            orin_sets, orin_single_ch, pure_noise, BankGroupOptions(), &single_lats);
        assert(single_res.size() == 1 && !single_res[0].bank_group.found &&
               !single_res[0].subchannel_found && single_res[0].channel_found &&
               single_res[0].channels == 4);
        assert(orin_single_ch[0].channel_bits == 2);

        // Paired-BL16 LPDDR4-style system (e.g. TX2: 64 banks = 4 channels x 16 banks,
        // no bank groups, pairwise same-channel contention + 4 distinct controller
        // latencies): pairwise tier must promote cleanly to channels (not crash with bg==ch).
        Region tx2;
        tx2.last = (1ULL << 33) - 1;
        tx2.functions = {bits({10, 14}), bits({11, 15}), bits({12, 16}), bits({13, 17}),
                         bits({18, 22}), bits({19, 23})};
        const auto tx2_sets = samples({tx2}, 24, 424242);
        auto tx2_rec = recover(tx2_sets, {}, uniform);
        const size_t NB64 = tx2_sets.size();
        std::vector<std::vector<double>> tx2_timings(NB64, std::vector<double>(NB64, 0.0));
        std::vector<double> tx2_lats(NB64, 0.0);
        for (size_t i = 0; i < NB64; ++i) {
            const uint64_t ai = tx2_sets[i].front();
            const uint64_t chi = parity(ai & bits({18, 22})) | (parity(ai & bits({19, 23})) << 1);
            tx2_lats[i] = single_ch_lat[chi] + noise(rng);
            for (size_t j = i + 1; j < NB64; ++j) {
                const uint64_t aj = tx2_sets[j].front();
                const uint64_t chj = parity(aj & bits({18, 22})) | (parity(aj & bits({19, 23})) << 1);
                double t = 500.0 + noise(rng) + (chi == chj ? 12.0 : 0.0);
                tx2_timings[i][j] = tx2_timings[j][i] = t;
            }
        }
        const auto tx2_res = recover_hierarchy(
            tx2_sets, tx2_rec, tx2_timings, BankGroupOptions(), &tx2_lats);
        assert(tx2_res.size() == 1 && !tx2_res[0].bank_group.found &&
               !tx2_res[0].subchannel_found && tx2_res[0].channel_found &&
               tx2_res[0].channels == 4);
        assert(tx2_rec[0].functions.size() == 6 && tx2_rec[0].channel_bits == 2 &&
               !tx2_rec[0].has_bank_groups() && !tx2_rec[0].has_subchannels());
        {
            std::ostringstream out;
            write_map(out, tx2_rec, false);
            assert(out.str().find("# Bank-within-channel (4 bits)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (2 bits)") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].channel_bits == 2 && !rt[0].has_bank_groups());
        }
    }

    // Cross-region basis alignment: two ranks split at a non-power-of-two boundary
    // (0x4_8000_0000 = 2 GiB + 16 GiB) sharing the same GF(2) bank subspace where
    // bits 33 and 34 vary in Region 0 but are constant in Region 1. Dropping bits
    // 33 and 34 flips the minimum-weight basis winner in Region 1 unless aligned.
    {
        // f0 = {10, 14, 18, 22, 33, 34} (weight 6 in R0, 4 in R1)
        // f1 = {11, 15, 19, 23, 33}     (weight 5 in R0, 4 in R1)
        // f2 = {10, 12, 14, 16, 18, 20, 22} (weight 7 in R0, 7 in R1)
        // Notice f0 ^ f2 = {12, 16, 20, 33, 34}: weight 5 in R0, 3 in R1!
        // And f0 ^ f1 ^ f2 = {11, 12, 15, 16, 19, 20, 23, 34}: weight 8 in R0, 7 in R1.
        // Engineer a pair A (weight 6 in R0 & R1) vs B = A ^ g (weight 7 in R0, 5 in R1):
        const uint64_t g0 = bits({10, 14, 33, 34});
        const uint64_t g1 = bits({11, 15, 33});
        const uint64_t g2 = bits({10, 12, 14, 16, 20, 24}); // weight 6; g0^g2 = {12,16,20,24,33,34} wt 6 in R0, wt 4 in R1
        const uint64_t b0 = bits({13, 17, 21, 33});         // bank-within-BG

        Region r0;
        r0.first = 0x100000000ULL;
        r0.last  = 0x47fffffffULL; // bits 33 & 34 both vary
        r0.functions = {b0, g0, g1, g2};

        Region r1;
        r1.first = 0x480000000ULL;
        r1.last  = 0x5ffffffffULL; // bit 33 == 0, bit 34 == 1 (constant); bits 31,32 cover {01,10,11}
        r1.functions = {b0, g0, g1, g2};

        const auto rank_sets = samples({r0, r1}, 32, 918273);
        SolverOptions auto_opt;
        auto_opt.automatic = true;
        auto_opt.low = 6;
        auto_opt.high = 35;
        auto aligned = recover(rank_sets, {}, auto_opt);
        assert(aligned.size() == 2);
        assert(aligned[0].functions.size() == 4 && aligned[1].functions.size() == 4);
        const uint64_t low33 = (1ULL << 33) - 1;
        for (size_t k = 0; k < 4; ++k) {
            assert(aligned[1].functions[k] == (aligned[0].functions[k] & low33));
        }

        // Also test hierarchy alignment: Region 0 detects BG (2 bits = 4 BGs, 4 banks/BG,
        // spanning {g0, g2} which includes the weight-6/weight-4 projected tie pair),
        // Region 1 has uniform noise (0 BG bits) -> Region 1 still aligns its basis order
        // to Region 0's projected nested basis without fabricating BG metadata on Region 1.
        const size_t N = rank_sets.size();
        std::vector<std::vector<double>> timings(N, std::vector<double>(N, 0.0));
        std::mt19937_64 rng(314159);
        std::normal_distribution<double> noise(0.0, 0.4);
        for (size_t i = 0; i < N; ++i) {
            const uint64_t ai = rank_sets[i].front();
            const bool in_r0_i = aligned[0].contains(ai);
            const uint64_t bgi = parity(ai & g0) | (parity(ai & g2) << 1);
            for (size_t j = i + 1; j < N; ++j) {
                const uint64_t aj = rank_sets[j].front();
                const bool in_r0_j = aligned[0].contains(aj);
                const uint64_t bgj = parity(aj & g0) | (parity(aj & g2) << 1);
                double t = 500.0 + noise(rng);
                if (in_r0_i && in_r0_j && bgi == bgj) t += 25.0;
                timings[i][j] = timings[j][i] = t;
            }
        }
        auto aligned_h = aligned;
        const auto hres = recover_hierarchy(rank_sets, aligned_h, timings);
        assert(hres.size() == 2 && aligned_h[0].bank_group_bits == 2 && aligned_h[1].bank_group_bits == 0);
        for (size_t k = 0; k < 4; ++k) {
            assert(aligned_h[1].functions[k] == (aligned_h[0].functions[k] & low33));
        }

        // When BOTH regions detect the same BG hierarchy, both keep bank_group_bits == 2
        // and display identical projected masks line-for-line.
        for (size_t i = 0; i < N; ++i) {
            const uint64_t ai = rank_sets[i].front();
            const bool in_r1_i = aligned[1].contains(ai);
            const uint64_t bgi = parity(ai & g0) | (parity(ai & g2) << 1);
            for (size_t j = i + 1; j < N; ++j) {
                const uint64_t aj = rank_sets[j].front();
                const bool in_r1_j = aligned[1].contains(aj);
                const uint64_t bgj = parity(aj & g0) | (parity(aj & g2) << 1);
                if (in_r1_i && in_r1_j && bgi == bgj) {
                    timings[i][j] += 25.0;
                    timings[j][i] += 25.0;
                }
            }
        }
        auto aligned_both = aligned;
        const auto hres_both = recover_hierarchy(rank_sets, aligned_both, timings);
        assert(hres_both.size() == 2 && aligned_both[0].bank_group_bits == 2 &&
               aligned_both[1].bank_group_bits == 2);
        for (size_t k = 0; k < 4; ++k) {
            assert(aligned_both[1].functions[k] == (aligned_both[0].functions[k] & low33));
            assert(hres_both[1].nested_functions[k] == aligned_both[1].functions[k]);
        }
    }

    // AGX-Orin-scale 256-bank 4-level hierarchy test:
    //   256 banks -> 64 BGs (4/BG) -> 16 subchannels (4 BG/SC) -> 8 MCs (2 SC/MC)
    // Uses sparse Stage-A anchors + Stage-B dense 2-rep-per-BG pairs AND 2-cluster
    // latency vectors where pairs of MCs are symmetric (indistinguishable) on Cluster 0
    // alone, but cleanly separated on Cluster 1.
    {
        const uint64_t m_b0  = bits({11, 14, 20});
        const uint64_t m_b1  = bits({12, 16, 24});
        const uint64_t m_bg0 = bits({9, 13, 21});
        const uint64_t m_bg1 = bits({10, 17, 25});
        const uint64_t m_sc  = bits({15, 22, 26});
        const uint64_t m_ch0 = bits({18, 27});
        const uint64_t m_ch1 = bits({19, 28});
        const uint64_t m_ch2 = bits({23, 29});

        Region agx;
        agx.first = 0x100000000ULL;
        agx.last  = 0x47fffffffULL;
        agx.functions = {m_b0, m_b1, m_bg0, m_bg1, m_sc, m_ch0, m_ch1, m_ch2};

        const auto agx_sets = samples({agx}, 16, 777888);
        SolverOptions agx_opt;
        agx_opt.low = 6;
        agx_opt.high = 35;
        auto agx_rec = recover(agx_sets, {}, agx_opt);
        assert(agx_rec.size() == 1 && agx_rec[0].functions.size() == 8);

        const size_t NB = agx_sets.size();
        assert(NB == 256);

        // Model real AGX Orin 8-MC latency geometry: 3 MCs (MC1, MC4, MC7) sit in a
        // tight equidistant cluster (~2371, ~2368) giving 25/28 disjoint coset pairs,
        // while every out-of-kernel XOR diff has median D(d) >= 34 ticks.
        const double mc_c0[8] = {2469.0, 2373.0, 2402.8, 2316.0, 2371.0, 2432.2, 2365.8, 2370.2};
        const double mc_c1[8] = {2458.0, 2370.8, 2376.0, 2301.2, 2368.2, 2423.0, 2330.5, 2366.8};

        std::mt19937_64 rng(888777);
        std::normal_distribution<double> noise(0.0, 0.35);

        std::vector<uint64_t> bg_id(NB), sc_id(NB), ch_id(NB);
        std::vector<double> lats_1d(NB, 0.0);
        std::vector<std::vector<double>> lats_2d(NB, std::vector<double>(2, 0.0));
        std::map<uint64_t, std::vector<size_t>> by_bg;
        for (size_t i = 0; i < NB; ++i) {
            const uint64_t a = agx_sets[i].front();
            ch_id[i] = parity(a & m_ch0) | (parity(a & m_ch1) << 1) | (parity(a & m_ch2) << 2);
            sc_id[i] = (ch_id[i] << 1) | parity(a & m_sc);
            bg_id[i] = (sc_id[i] << 2) | parity(a & m_bg0) | (parity(a & m_bg1) << 1);
            by_bg[bg_id[i]].push_back(i);
            lats_1d[i] = mc_c0[ch_id[i]] + noise(rng);
            lats_2d[i][0] = lats_1d[i];
            lats_2d[i][1] = mc_c1[ch_id[i]] + noise(rng);
        }

        // Model realistic non-additive pairwise overlap masking: max(L_i, L_j) dominates
        // cross-controller timings, producing positive cross-MC residuals under any
        // global additive fit — requiring MC-scoped Level-2 sub-channel detection.
        auto sim_pair = [&](size_t i, size_t j) -> double {
            const double li = 0.25 * (mc_c0[ch_id[i]] - 2314.0);
            const double lj = 0.25 * (mc_c0[ch_id[j]] - 2314.0);
            double t = 600.0 + std::max(li, lj) + 0.15 * std::min(li, lj) + noise(rng);
            if (bg_id[i] == bg_id[j]) t += 34.0;
            else if (sc_id[i] == sc_id[j]) t += 4.5;
            return t;
        };

        // Stage A (32 anchors) + Stage B (2 reps/BG dense cross-BG matrix)
        std::vector<std::vector<double>> timings(NB, std::vector<double>(NB, 0.0));
        for (size_t k = 0; k < 32; ++k) {
            const size_t a = (k * NB) / 32;
            for (size_t b = 0; b < NB; ++b) {
                if (a == b || timings[a][b] > 0.0) continue;
                timings[a][b] = timings[b][a] = sim_pair(a, b);
            }
        }
        std::vector<size_t> reps;
        for (const auto& kv : by_bg) {
            for (size_t r = 0; r < 2 && r < kv.second.size(); ++r) reps.push_back(kv.second[r]);
        }
        for (size_t i = 0; i < reps.size(); ++i) {
            for (size_t j = i + 1; j < reps.size(); ++j) {
                const size_t a = reps[i], b = reps[j];
                if (bg_id[a] == bg_id[b] || timings[a][b] > 0.0) continue;
                timings[a][b] = timings[b][a] = sim_pair(a, b);
            }
        }

        // 1D latency (Cluster 0 alone) still sees MC1/MC4/MC6/MC7 clustered near 2370
        // (<= 22/28 pairs disjoint) and cannot cleanly resolve all 8 MCs, whereas 2D
        // (Cluster 0 + Cluster 1) separates MC6 (2330.5) to reach 25/28 disjoint pairs.
        auto rec_1d = agx_rec;
        const auto h1 = recover_hierarchy(agx_sets, rec_1d, timings, BankGroupOptions(), &lats_1d);
        assert(h1.size() == 1 && h1[0].bank_group.found && h1[0].bank_group.bank_groups == 64);

        // 2D multi-cluster latency vectors recover all 4 levels: 64 BG -> 16 SC -> 8 MC!
        auto rec_2d = agx_rec;
        const auto h2 = recover_hierarchy(agx_sets, rec_2d, timings, BankGroupOptions(), nullptr, &lats_2d);
        assert(h2.size() == 1);
        assert(h2[0].bank_group.found && h2[0].bank_group.bank_groups == 64 &&
               h2[0].bank_group.banks_per_group == 4);
        assert(h2[0].subchannel_found && h2[0].subchannels == 16 &&
               h2[0].groups_per_subchannel == 4);
        assert(h2[0].channel_found && h2[0].channels == 8);
        assert(rec_2d[0].bank_group_bits == 6 && rec_2d[0].subchannel_bits == 4 &&
               rec_2d[0].channel_bits == 3);

        // AGX Orin L2(sc) tight-floor pair_sep regression: when cross-SC pairs sit
        // tightly at the latency floor (out_frac=98.4%, sigma=0.4) while quantized
        // same-SC pairs (in=[5.5..7.0], 11-sigma cliff) land 1 pair shy of 75% at the
        // symmetric midpoint (71/96 = 74.0%), balanced separation must accept k=4,
        // while noisy out-of-kernel pairs (out_frac < 95%) or weak k=2 must reject.
        {
            std::map<uint64_t, std::vector<double>> diffs;
            auto make_in = [](double med, size_t n_low) {
                std::vector<double> v(32, med);
                for (size_t i = 0; i < n_low; ++i) v[i] = 2.5;
                return v;
            };
            auto make_out = [](double med, size_t n_high) {
                std::vector<double> v(32, med);
                for (size_t i = 0; i < n_high; ++i) v[i] = 4.0;
                return v;
            };
            // Exact XOR-closed k=4 subspace {0x04, 0x18, 0x1c}: 71/96 = 73.96% > 3.25
            diffs[0x18] = make_in(7.0, 8);
            diffs[0x04] = make_in(5.5, 8);
            diffs[0x1c] = make_in(5.5, 9);
            // Cross-SC (same-MC) diffs: 126/128 = 98.44% < 3.25, out_max=1.0, out_med=0.5, sigma~0.37
            diffs[0x25] = make_out(1.0, 2);
            diffs[0x21] = make_out(0.5, 0);
            diffs[0x39] = make_out(0.5, 0);
            diffs[0x3d] = make_out(0.0, 0);

            const auto sc_ok = drama::detail::detect_pairwise_subspace(
                diffs, 6, 64, BankGroupOptions(), 5);
            assert(sc_ok.found && sc_ok.group_size == 4 && sc_ok.kernel_dim == 2);

            // Also verify inner=100 AGX Orin Region 1 trace (in=[11.0..19.5], out=[-0.5..0.5],
            // 26-sigma cliff, in_frac=72.9%, out_frac=94.5%, balanced=83.7%).
            std::map<uint64_t, std::vector<double>> diffs_100;
            diffs_100[0x1c] = make_in(19.5, 8);
            diffs_100[0x0c] = make_in(11.0, 9);
            diffs_100[0x10] = make_in(11.0, 9);
            diffs_100[0x31] = make_out(0.5, 7);
            diffs_100[0x21] = make_out(0.0, 0);
            diffs_100[0x3d] = make_out(0.0, 0);
            diffs_100[0x2d] = make_out(-0.5, 0);
            for (size_t i = 0; i < 7; ++i) diffs_100[0x31][i] = 7.0;
            const auto sc_100 = drama::detail::detect_pairwise_subspace(
                diffs_100, 6, 64, BankGroupOptions(), 5);
            assert(sc_100.found && sc_100.group_size == 4 && sc_100.kernel_dim == 2);

            // Negative check 1: noisy out-group (out_frac = 116/128 = 90.6%, balanced = 82.3% < 82.5%)
            // and out_frac < 90% must reject.
            auto diffs_noisy_out = diffs;
            diffs_noisy_out[0x25] = make_out(1.0, 12);
            const auto sc_noisy = drama::detail::detect_pairwise_subspace(
                diffs_noisy_out, 6, 64, BankGroupOptions(), 5);
            assert(!sc_noisy.found);

            // Negative check 2: in_frac below 65% (60/96 = 62.5%) must still reject.
            auto diffs_low_in = diffs;
            diffs_low_in[0x18] = make_in(7.0, 12);
            diffs_low_in[0x04] = make_in(5.5, 12);
            diffs_low_in[0x1c] = make_in(5.5, 12);
            const auto sc_low_in = drama::detail::detect_pairwise_subspace(
                diffs_low_in, 6, 64, BankGroupOptions(), 5);
            assert(!sc_low_in.found);

            // Negative check 3: k=2 (trivially XOR-closed) must never trigger tight_out_pair_ok.
            std::map<uint64_t, std::vector<double>> diffs_k2;
            diffs_k2[0x04] = make_in(6.0, 8); // 24/32 = 75% < 85% req for k=2
            diffs_k2[0x18] = make_out(1.0, 0);
            diffs_k2[0x1c] = make_out(0.5, 0);
            diffs_k2[0x25] = make_out(0.5, 0);
            diffs_k2[0x21] = make_out(0.0, 0);
            const auto sc_k2 = drama::detail::detect_pairwise_subspace(
                diffs_k2, 6, 64, BankGroupOptions(), 5);
            assert(!sc_k2.found);
        }
    }

    // Asymmetric 1R + 2R dual-channel (48 banks): Ch0 (bit 8 == 0) has 2 ranks split
    // at non-power-of-two 0x240000000 (1GiB PCI hole + 8GiB), while Ch1 (bit 8 == 1)
    // has 1 rank (16 banks) spanning the entire physical range. Solver must split by
    // selector bit 8 first (3 regions = 48 banks, zero bank fragmentation), rather than
    // tearing Ch1's 16 banks in half across 0x240000000 (2 regions = 64 banks).
    {
        const uint64_t split_boundary = 0x240000000ULL;
        const std::vector<uint64_t> bank_fns = {bits({14}), bits({15}), bits({16}), bits({17})};
        Region ch0_r0, ch0_r1, ch1_r0;
        ch0_r0.first = 0x1000000ULL;
        ch0_r0.last = split_boundary - 1;
        ch0_r0.selectors = {Selector{bits({8}), 0}};
        ch0_r0.functions = bank_fns;

        ch0_r1.first = split_boundary;
        ch0_r1.last = 0x42fffffffULL;
        ch0_r1.selectors = {Selector{bits({8}), 0}};
        ch0_r1.functions = bank_fns;

        ch1_r0.first = 0x1000000ULL;
        ch1_r0.last = 0x42fffffffULL;
        ch1_r0.selectors = {Selector{bits({8}), 1}};
        ch1_r0.functions = bank_fns;

        const std::vector<Region> truth_48 = {ch0_r0, ch0_r1, ch1_r0};
        const auto sets_48 = samples(truth_48, 60, 4848);
        assert(sets_48.size() == 48);

        const auto map_48 = recover(sets_48, {}, automatic);
        assert(map_48.size() == 3);
        uint64_t total_banks = 0;
        for (const auto& r : map_48) total_banks += r.bank_count();
        assert(total_banks == 48);
        verify(sets_48, map_48);
        verify_predictions(truth_48, sets_48, map_48);
        // Every physical bank (including all 16 Ch1 banks spanning 0x240000000) must
        // receive a single consistent global bank_id across all of its addresses.
        std::set<uint64_t> ids_48;
        for (const auto& bank : sets_48) {
            const uint64_t bid = bank_id(map_48, bank.front());
            assert(ids_48.insert(bid).second);
            for (auto a : bank) assert(bank_id(map_48, a) == bid);
        }

        // Cross-range and inter-channel outliers under tolerant recovery (-n 1.0).
        auto noisy_48 = sets_48;
        noisy_48[0].push_back(sets_48[20].front());  // Ch0 R0 bank gets 1 Ch0 R1 outlier
        noisy_48[35].push_back(sets_48[5].front());  // Ch1 bank gets 1 Ch0 R0 outlier
        must_fail([&] { recover(noisy_48, {}, automatic); });
        const auto noisy_map_48 = recover(noisy_48, {}, tolerant);
        assert(noisy_map_48.size() == 3);
        const auto m48 = count_mismatches(noisy_48, noisy_map_48);
        assert(m48.first == 2);
        verify_predictions(truth_48, sets_48, noisy_map_48);
    }

    // Power-of-two linear region with 2 GiB PCI/MMIO hole (0x80000000-0xffffffff),
    // modeling Ryzen Zen 5 DDR5 (256 banks, XOR functions using bits 30..35).
    {
        Region truth;
        truth.first = 0;
        truth.last = 0x107fffffffULL;
        truth.addr_offset = AddressOffset(0x80000000ULL, 0x100000000ULL);
        truth.functions = {
            bits({8}),
            bits({19}),
            bits({11, 20, 25, 30, 35}),
            bits({12, 21, 26, 31}),
            bits({9, 22, 27, 32}),
            bits({10, 23, 28, 33}),
            bits({13, 24, 29, 34}),
            bits({6, 9, 10, 11, 12, 13}),
        };

        // 1. Mixed low (< 2 GiB) and high (>= 4 GiB) addresses straddling the 2 GiB hole.
        std::mt19937_64 rng(99005ULL);
        std::map<uint64_t, std::vector<uint64_t>> by_bank;
        for (size_t i = 0; i < 40000; ++i) {
            uint64_t pa = 0;
            if (i % 15 == 0) {
                pa = (rng() % 0x78000000ULL) & ~63ULL; // < 2 GiB
            } else {
                pa = (0x100000000ULL + (rng() % 0xf00000000ULL)) & ~63ULL; // 4..64 GiB
            }
            assert(truth.contains(pa));
            auto& bucket = by_bank[truth.color(pa)];
            if (bucket.size() < 40) bucket.push_back(pa);
        }
        BankSets zen5_sets;
        for (const auto& kv : by_bank) zen5_sets.push_back(kv.second);
        assert(zen5_sets.size() == 256);

        // Must recover a single unified 256-bank region WITHOUT -A.
        SolverOptions flat_opts;
        flat_opts.automatic = false;
        const auto rec = recover(zen5_sets, {}, flat_opts);
        assert(rec.size() == 1);
        assert(rec[0].bank_count() == 256);
        assert(rec[0].addr_offset.is_hole());
        assert(rec[0].addr_offset.hole_first() == 0x80000000ULL);
        assert(rec[0].addr_offset.hole_last() == 0xffffffffULL);
        verify(zen5_sets, rec);
        verify_predictions({truth}, zen5_sets, rec);

        // Verify map serialization round-trip and hole rejection.
        std::ostringstream out;
        write_map(out, rec, true);
        const std::string text = out.str();
        assert(text.find("hole 0x80000000-0xffffffff") != std::string::npos);
        std::istringstream in(text);
        const auto rt = read_map(in);
        assert(rt.size() == 1 && rt[0].addr_offset.is_hole());
        assert(rt[0].addr_offset.hole_first() == 0x80000000ULL);
        assert(rt[0].addr_offset.hole_last() == 0xffffffffULL);
        must_fail([&] { bank_id(rt, 0x80000000ULL); });
        must_fail([&] { bank_id(rt, 0xffffffffULL); });
        // Low and high addresses in the same DRAM bank must map to the exact same bank_id.
        for (const auto& bank : zen5_sets) {
            const uint64_t bid = bank_id(rt, bank.front());
            for (auto a : bank) assert(bank_id(rt, a) == bid);
        }

        // Tolerant recovery with timing outliers on the hole-straddling dataset.
        auto noisy_zen5 = zen5_sets;
        noisy_zen5[0].push_back(zen5_sets[17].front());
        noisy_zen5[42].push_back(zen5_sets[99].front());
        SolverOptions flat_tol = flat_opts;
        flat_tol.max_outlier_rate = 0.01;
        must_fail([&] { recover(noisy_zen5, {}, flat_opts); });
        const auto rec_tol = recover(noisy_zen5, {}, flat_tol);
        assert(rec_tol.size() == 1 && rec_tol[0].addr_offset.is_hole());
        assert(rec_tol[0].addr_offset.hole_first() == 0x80000000ULL);
        assert(rec_tol[0].addr_offset.hole_last() == 0xffffffffULL);
        assert(count_mismatches(noisy_zen5, rec_tol).first == 2);

        // 2. All sampled addresses >= 4 GiB -> recovers unconditional `offset 0x80000000`.
        BankSets high_only;
        for (const auto& bank : zen5_sets) {
            std::vector<uint64_t> hi;
            for (auto a : bank) if (a >= 0x100000000ULL) hi.push_back(a);
            high_only.push_back(std::move(hi));
        }
        const auto rec_off = recover(high_only, {}, flat_opts);
        assert(rec_off.size() == 1);
        assert(rec_off[0].bank_count() == 256);
        assert(rec_off[0].addr_offset.enabled() && !rec_off[0].addr_offset.is_hole());
        assert(rec_off[0].addr_offset.subtract == 0x80000000ULL);
        assert(rec_off[0].first == 0x100000000ULL);
        verify(high_only, rec_off);
        std::ostringstream out_off;
        write_map(out_off, rec_off, true);
        assert(out_off.str().find("offset 0x80000000") != std::string::npos);
        std::istringstream in_off(out_off.str());
        const auto rt_off = read_map(in_off);
        assert(rt_off.size() == 1 && rt_off[0].addr_offset.subtract == 0x80000000ULL);
        must_fail([&] { bank_id(rt_off, 0x1000000ULL); });

        // 3. Hierarchy recovery (bank groups) works cleanly on a hole-adjusted region.
        std::mt19937_64 hrng(9900501ULL);
        std::normal_distribution<double> hnoise(0.0, 0.4);
        std::vector<uint64_t> bg_code(256, 0);
        for (size_t i = 0; i < 256; ++i) {
            const uint64_t da = truth.addr_offset.apply(zen5_sets[i].front());
            // Upper 6 functions are BG+SC+CH (4 banks per BG = 64 BGs).
            uint64_t g = 0;
            for (size_t k = 2; k < 8; ++k) g |= uint64_t(parity(da & truth.functions[k])) << (k - 2);
            bg_code[i] = g;
        }
        std::vector<std::vector<double>> timings(256, std::vector<double>(256, 0.0));
        for (size_t k = 0; k < 32; ++k) {
            const size_t a = (k * 256) / 32;
            for (size_t b = 0; b < 256; ++b) {
                if (a == b || timings[a][b] > 0.0) continue;
                const double t = 400.0 + (bg_code[a] == bg_code[b] ? 30.0 : 0.0) + hnoise(hrng);
                timings[a][b] = timings[b][a] = t;
            }
        }
        auto rec_h = rec;
        const auto hres = recover_hierarchy(zen5_sets, rec_h, timings, BankGroupOptions());
        assert(hres.size() == 1 && hres[0].bank_group.found);
        assert(hres[0].bank_group.bank_groups == 64 && hres[0].bank_group.banks_per_group == 4);
        assert(rec_h[0].bank_group_bits == 6);
    }

    // Non-power-of-two 1.5 GiB PCI hole (0xa0000000-0xffffffff, TOLUD = 2.5 GiB).
    {
        Region truth;
        truth.first = 0;
        truth.last = 0x8ffffffffULL;
        truth.addr_offset = AddressOffset(0x60000000ULL, 0x100000000ULL);
        truth.functions = {
            bits({8}),
            bits({14, 22, 31}),
            bits({15, 23, 32}),
            bits({16, 24, 33}),
        };
        std::mt19937_64 rng(151515ULL);
        std::map<uint64_t, std::vector<uint64_t>> by_bank;
        for (size_t i = 0; i < 6000; ++i) {
            const uint64_t pa = (i % 5 == 0)
                                    ? ((rng() % 0x98000000ULL) & ~63ULL)
                                    : ((0x100000000ULL + (rng() % 0x700000000ULL)) & ~63ULL);
            auto& bucket = by_bank[truth.color(pa)];
            if (bucket.size() < 40) bucket.push_back(pa);
        }
        BankSets s15;
        for (const auto& kv : by_bank) s15.push_back(kv.second);
        assert(s15.size() == 16);
        SolverOptions flat_opts;
        flat_opts.automatic = false;
        const auto rec15 = recover(s15, {}, flat_opts);
        assert(rec15.size() == 1 && rec15[0].addr_offset.is_hole());
        assert(rec15[0].addr_offset.hole_first() == 0xa0000000ULL);
        assert(rec15[0].addr_offset.hole_last() == 0xffffffffULL);
        verify(s15, rec15);
        verify_predictions({truth}, s15, rec15);
    }

    // Malformed offset / hole directives must fail cleanly.
    {
        auto bad_parse = [](const std::string& text) {
            must_fail([&] {
                std::istringstream in(text);
                read_map(in);
            });
        };
        bad_parse("offset 0x80000000\n6\n");                                      // missing region header
        bad_parse("[0x0-0xffffffff]\noffset 0\n6\n");                              // zero offset
        bad_parse("[0x0-0x1000]\noffset 0x2000\n6\n");                             // offset > region.last
        bad_parse("[0x0-0xffffffff]\noffset 0x100\noffset 0x200\n6\n");            // duplicate offset
        bad_parse("[0x0-0xffffffff]\n6\noffset 0x100\n");                          // offset after function
        bad_parse("hole 0x80000000-0xffffffff\n6\n");                              // missing region header
        bad_parse("[0x0-0xffffffffffffffff]\nhole 0x1000-0x500\n6\n");             // start > end
        bad_parse("[0x0-0xffffffffffffffff]\nhole 0x80000000-0xffffffffffffffff\n6\n"); // end == UINT64_MAX
        bad_parse("[0x0-0xffffffffffffffff]\nhole 0x100-0x1ff\noffset 0x100\n6\n");     // hole + offset
    }

    // Regression: asymmetric 2-channel Flex Memory (8GiB 2R ChA + 4GiB 1R ChB)
    // with a multi-bit XOR channel hash, a 9GiB range boundary spanned by ChA banks,
    // and timing outliers in both ranges. Automatic recovery with outlier tolerance
    // must locate the 9GiB boundary and not misclassify spanning ChA halves as outliers.
    {
        const uint64_t ch_hash = bits({7, 12, 14, 16, 18, 20, 22, 24, 26});
        Region cha_lo, chb_lo, cha_hi;
        cha_lo.first = 0x1000000ULL;
        cha_lo.last = 0x23fffffffULL;
        cha_lo.selectors = {Selector{ch_hash, 0}};
        cha_lo.functions = {bits({14}), bits({6, 22}), bits({19, 23}), bits({20, 24}), bits({21, 25})};

        chb_lo.first = 0x1000000ULL;
        chb_lo.last = 0x23fffffffULL;
        chb_lo.selectors = {Selector{ch_hash, 1}};
        chb_lo.functions = {bits({6, 21}), bits({18, 22}), bits({19, 23}), bits({20, 24})};

        cha_hi.first = 0x240000000ULL;
        cha_hi.last = 0x33fffffffULL;
        cha_hi.functions = {bits({13}), bits({6, 21}), bits({18, 22}), bits({19, 23}), bits({20, 24})};

        const auto s_cha_lo = samples({cha_lo}, 35, 9901);
        const auto s_chb_lo = samples({chb_lo}, 75, 9902);
        const auto s_cha_hi = samples({cha_hi}, 95, 9903);
        BankSets flex_clean(48);
        for (size_t i = 0; i < 32; ++i) {
            flex_clean[i] = s_cha_lo[i];
            flex_clean[i].insert(flex_clean[i].end(), s_cha_hi[i].begin(), s_cha_hi[i].end());
        }
        for (size_t i = 0; i < 16; ++i) flex_clean[32 + i] = s_chb_lo[i];

        BankSets flex_noisy = flex_clean;
        // Inject 1 outlier in >=9GiB and 4 outliers in <9GiB into bank 0 (ChA).
        flex_noisy[0].push_back(s_cha_hi[7].front());
        flex_noisy[0].push_back(s_cha_lo[3].front());
        flex_noisy[0].push_back(s_cha_lo[11].front());
        flex_noisy[0].push_back(s_chb_lo[2].front());
        flex_noisy[0].push_back(s_chb_lo[5].front());

        SolverOptions tol_auto = automatic;
        tol_auto.max_outlier_rate = 0.01;
        const auto flex_map = recover(flex_noisy, {}, tol_auto);
        assert(flex_map.size() == 3);
        const auto mism = count_mismatches(flex_noisy, flex_map);
        assert(mism.first == 5);
        verify(flex_clean, flex_map);
        BankSets sep = s_cha_lo;
        sep.insert(sep.end(), s_chb_lo.begin(), s_chb_lo.end());
        sep.insert(sep.end(), s_cha_hi.begin(), s_cha_hi.end());
        verify_predictions({cha_lo, chb_lo, cha_hi}, sep, flex_map);
    }

    // Symmetric x86 DDR4 pairwise bandwidth hierarchy recovery:
    //   1. Quad-channel (64 banks: 4 CH x 4 BG/CH x 4 banks/BG) with zero controller
    //      latency skew, movntdq pairwise channel timings, and intra-channel-only
    //      streaming-read BG timings (exact Haswell-E X99 model).
    //   2. Dual-channel (32 banks: 2 CH x 4 BG/CH x 4 banks/BG) verifying 25th-pct
    //      baseline handling when 50% of pairs share a channel.
    //   3. Single-channel (16 banks: 1 CH x 4 BG x 4 banks/BG) verifying zero false
    //      channel detections when all pairs saturate the same channel.
    {
        const uint64_t ba0 = bits({20, 24});
        const uint64_t ba1 = bits({21, 25});
        const uint64_t bg0 = bits({6, 22});
        const uint64_t bg1 = bits({19, 23});
        const uint64_t ch0 = bits({7, 12, 14, 16, 18, 20, 22, 24, 26});
        const uint64_t ch1 = bits({8, 13, 15, 17, 19, 21, 23, 25, 27});

        // 1. Quad-channel DDR4 (64 banks)
        {
            Region x99;
            x99.first = 0x100000000ULL;
            x99.last  = 0x4ffffffffULL;
            x99.functions = {ba0, ba1, bg0, bg1, ch0, ch1};
            const auto sets64 = samples({x99}, 24, 59301);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec64 = recover(sets64, {}, opt);
            assert(rec64.size() == 1 && rec64[0].functions.size() == 6);

            const size_t N = sets64.size();
            std::vector<std::vector<double>> ch_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> bg_t(N, std::vector<double>(N, 0.0));
            // Simulate realistic Haswell-E L3-slice half-ring noise (~10k spread across
            // banks within the same BG) to ensure s=0 singleton cosets never fire falsely.
            std::vector<std::vector<double>> noisy_lats(N, std::vector<double>(4, 65000.0));
            std::mt19937_64 rng(59302);
            std::normal_distribution<double> nt_noise(0.0, 0.25);
            std::normal_distribution<double> rd_noise(0.0, 0.45);
            std::uniform_real_distribution<double> l3_noise(64000.0, 76000.0);

            for (size_t i = 0; i < N; ++i) {
                for (size_t c = 0; c < 4; ++c) noisy_lats[i][c] = l3_noise(rng);
                const uint64_t ai = sets64[i].front();
                const uint64_t chi = parity(ai & ch0) | (parity(ai & ch1) << 1);
                const uint64_t bgi = parity(ai & bg0) | (parity(ai & bg1) << 1);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets64[j].front();
                    const uint64_t chj = parity(aj & ch0) | (parity(aj & ch1) << 1);
                    const uint64_t bgj = parity(aj & bg0) | (parity(aj & bg1) << 1);
                    ch_t[i][j] = ch_t[j][i] = (chi == chj ? 37.2 : 24.0) + nt_noise(rng);
                    if (chi == chj) {
                        bg_t[i][j] = bg_t[j][i] = (bgi == bgj ? 40.6 : 29.7) + rd_noise(rng);
                    }
                }
            }

            // First verify noisy L3-slice latencies alone (without ch_t) do NOT falsely
            // promote the 16 BGs into 16 singleton channels!
            {
                auto rec_no_ch = rec64;
                const auto h_no_ch = recover_hierarchy(
                    sets64, rec_no_ch, bg_t, BankGroupOptions(), nullptr, &noisy_lats, nullptr);
                assert(h_no_ch.size() == 1 && h_no_ch[0].bank_group.found &&
                       h_no_ch[0].bank_group.bank_groups == 16 && !h_no_ch[0].channel_found);
            }

            const auto hres = recover_hierarchy(
                sets64, rec64, bg_t, BankGroupOptions(), nullptr, &noisy_lats, &ch_t);
            assert(hres.size() == 1);
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 16 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(!hres[0].subchannel_found);
            assert(hres[0].channel_found && hres[0].channels == 4);
            assert(rec64[0].bank_group_bits == 4 && rec64[0].subchannel_bits == 0 &&
                   rec64[0].channel_bits == 2);

            std::vector<uint64_t> rec_ch(rec64[0].functions.end() - 2, rec64[0].functions.end());
            std::vector<uint64_t> rec_bg(rec64[0].functions.end() - 4, rec64[0].functions.end());
            assert(same_gf2_span(rec_ch, {ch0, ch1}));
            assert(same_gf2_span(rec_bg, {bg0, bg1, ch0, ch1}));

            std::ostringstream out;
            write_map(out, rec64, false);
            assert(out.str().find("# Bank-within-BG (2 bits)") != std::string::npos);
            assert(out.str().find("# BG-within-channel (2 bits)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (2 bits)") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].bank_group_bits == 4 && rt[0].channel_bits == 2);
        }

        // 2. Dual-channel DDR4 (32 banks)
        {
            Region dual;
            dual.first = 0x100000000ULL;
            dual.last  = 0x2ffffffffULL;
            dual.functions = {ba0, ba1, bg0, bg1, ch0};
            const auto sets32 = samples({dual}, 24, 59303);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec32 = recover(sets32, {}, opt);
            const size_t N = sets32.size();
            std::vector<std::vector<double>> ch_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> bg_t(N, std::vector<double>(N, 0.0));
            std::mt19937_64 rng(59304);
            std::normal_distribution<double> noise(0.0, 0.3);
            for (size_t i = 0; i < N; ++i) {
                const uint64_t ai = sets32[i].front();
                const uint64_t chi = parity(ai & ch0);
                const uint64_t bgi = parity(ai & bg0) | (parity(ai & bg1) << 1);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets32[j].front();
                    const uint64_t chj = parity(aj & ch0);
                    const uint64_t bgj = parity(aj & bg0) | (parity(aj & bg1) << 1);
                    ch_t[i][j] = ch_t[j][i] = (chi == chj ? 37.2 : 24.0) + noise(rng);
                    if (chi == chj)
                        bg_t[i][j] = bg_t[j][i] = (bgi == bgj ? 40.6 : 29.7) + noise(rng);
                }
            }
            const auto hres = recover_hierarchy(
                sets32, rec32, bg_t, BankGroupOptions(), nullptr, nullptr, &ch_t);
            assert(hres.size() == 1 && hres[0].bank_group.found && hres[0].bank_group.bank_groups == 8 &&
                   hres[0].channel_found && hres[0].channels == 2 && !hres[0].subchannel_found);
            assert(rec32[0].functions.back() == ch0);
        }

        // 3. Single-channel DDR4 (16 banks): uniform ch_t -> no false channel split, BG still recovered.
        {
            Region single;
            single.first = 0x100000000ULL;
            single.last  = 0x1ffffffffULL;
            single.functions = {ba0, ba1, bg0, bg1};
            const auto sets16 = samples({single}, 24, 59305);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec16 = recover(sets16, {}, opt);
            const size_t N = sets16.size();
            std::vector<std::vector<double>> ch_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> bg_t(N, std::vector<double>(N, 0.0));
            std::mt19937_64 rng(59306);
            std::normal_distribution<double> noise(0.0, 0.3);
            for (size_t i = 0; i < N; ++i) {
                const uint64_t ai = sets16[i].front();
                const uint64_t bgi = parity(ai & bg0) | (parity(ai & bg1) << 1);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets16[j].front();
                    const uint64_t bgj = parity(aj & bg0) | (parity(aj & bg1) << 1);
                    ch_t[i][j] = ch_t[j][i] = 37.2 + noise(rng);
                    bg_t[i][j] = bg_t[j][i] = (bgi == bgj ? 40.6 : 29.7) + noise(rng);
                }
            }
            const auto hres = recover_hierarchy(
                sets16, rec16, bg_t, BankGroupOptions(), nullptr, nullptr, &ch_t);
            assert(hres.size() == 1 && hres[0].bank_group.found && hres[0].bank_group.bank_groups == 4 &&
                   !hres[0].channel_found && !hres[0].subchannel_found);
        }

        // 4. AMD Ryzen 9 9900 256-bank 2R DDR5 4-level model:
        //    64 BGs (4 banks/BG) -> 4 sub-channels (16 BGs/SC, with dual-rank turnaround
        //    coset +15.9 on diff-rank and +5.4 on same-rank) -> 2 channels (bit 8 via 2-CCD lats).
        {
            const uint64_t r_ba0 = bits({11, 20, 25, 30, 35});
            const uint64_t r_ba1 = bits({12, 21, 26, 31});
            const uint64_t r_bg0 = bits({9, 22, 27, 32});
            const uint64_t r_bg1 = bits({10, 23, 28, 33});
            const uint64_t r_bg2 = bits({13, 24, 29, 34});
            const uint64_t r_rk  = bits({19});
            const uint64_t r_sc  = bits({6, 9, 10, 13, 20, 21, 25, 26, 30, 31, 35});
            const uint64_t r_ch  = bits({8});

            Region zen5;
            zen5.first = 0x100000000ULL;
            zen5.last  = 0xaffffffffULL;
            zen5.functions = {r_ba0, r_ba1, r_bg0, r_bg1, r_bg2, r_rk, r_sc, r_ch};
            const auto sets256 = samples({zen5}, 20, 99001);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 36;
            auto rec256 = recover(sets256, {}, opt);
            assert(rec256.size() == 1 && rec256[0].functions.size() == 8);

            const size_t N = sets256.size();
            std::vector<std::vector<double>> nt_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> ccd_lats(N, std::vector<double>(2, 0.0));
            std::mt19937_64 rng(99002);
            std::normal_distribution<double> noise(0.0, 0.25);
            std::normal_distribution<double> lat_noise(0.0, 200.0);

            auto bg_id_of = [&](size_t idx) -> uint64_t {
                const uint64_t a = sets256[idx].front();
                return parity(a & r_bg0) | (parity(a & r_bg1) << 1) | (parity(a & r_bg2) << 2) |
                       (parity(a & r_rk) << 3) | (parity(a & r_sc) << 4) | (parity(a & r_ch) << 5);
            };
            auto sc_id_of = [&](size_t idx) -> uint64_t {
                const uint64_t a = sets256[idx].front();
                return parity(a & r_sc) | (parity(a & r_ch) << 1);
            };
            auto rk_of = [&](size_t idx) -> uint64_t {
                return parity(sets256[idx].front() & r_rk);
            };
            auto ch_id_of = [&](size_t idx) -> uint64_t {
                return parity(sets256[idx].front() & r_ch);
            };
            for (size_t i = 0; i < N; ++i) {
                const uint64_t ch = ch_id_of(i);
                ccd_lats[i][0] = (ch == 0 ? 60000.0 : 68000.0) + lat_noise(rng);
                ccd_lats[i][1] = (ch == 0 ? 68000.0 : 60000.0) + lat_noise(rng);
            }
            auto eval_nt = [&](size_t i, size_t j) -> double {
                double t = 25.0 + noise(rng);
                if (bg_id_of(i) == bg_id_of(j)) t += 45.2;
                else if (sc_id_of(i) == sc_id_of(j)) t += (rk_of(i) != rk_of(j) ? 32.4 : 21.9);
                else if (ch_id_of(i) == ch_id_of(j)) t += 16.4;
                return t;
            };

            // Stage 1: 32 anchors x 256 banks
            for (size_t k = 0; k < 32; ++k) {
                const size_t ia = (k * N) / 32;
                for (size_t ib = 0; ib < N; ++ib) {
                    if (ia == ib || nt_t[ia][ib] > 0.0) continue;
                    nt_t[ia][ib] = nt_t[ib][ia] = eval_nt(ia, ib);
                }
            }
            // Stage 1b: dense 1 rep per BG across all 64 BGs
            std::map<uint64_t, size_t> bg_rep;
            for (size_t i = 0; i < N; ++i) {
                const uint64_t g = bg_id_of(i);
                if (!bg_rep.count(g)) bg_rep[g] = i;
            }
            std::vector<size_t> reps;
            for (const auto& kv : bg_rep) reps.push_back(kv.second);
            for (size_t a = 0; a < reps.size(); ++a) {
                for (size_t b = a + 1; b < reps.size(); ++b) {
                    const size_t ia = reps[a], ib = reps[b];
                    if (nt_t[ia][ib] > 0.0) continue;
                    nt_t[ia][ib] = nt_t[ib][ia] = eval_nt(ia, ib);
                }
            }

            // 4A: With 2-CCD serialized latencies (Early/Late L3 + L2 re-scoping).
            {
                auto rec_a = rec256;
                const auto hres = recover_hierarchy(sets256, rec_a, nt_t, BankGroupOptions(), nullptr, &ccd_lats);
                assert(hres.size() == 1);
                assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 64 &&
                       hres[0].bank_group.banks_per_group == 4);
                assert(hres[0].rank_found && hres[0].ranks == 8 && hres[0].units_per_rank == 8);
                assert(hres[0].subchannel_found && hres[0].subchannels == 4 &&
                       hres[0].groups_per_subchannel == 16);
                assert(hres[0].channel_found && hres[0].channels == 2);
                assert(rec_a[0].bank_group_bits == 6 && rec_a[0].rank_bits == 3 &&
                       rec_a[0].subchannel_bits == 2 && rec_a[0].channel_bits == 1);
                assert(rec_a[0].functions.back() == r_ch);
                std::vector<uint64_t> rec_sc(rec_a[0].functions.end() - 2, rec_a[0].functions.end());
                assert(same_gf2_span(rec_sc, {r_sc, r_ch}));
                std::vector<uint64_t> rec_rk(rec_a[0].functions.end() - 3, rec_a[0].functions.end());
                assert(same_gf2_span(rec_rk, {r_rk, r_sc, r_ch}));
                assert(rec_a[0].functions[rec_a[0].functions.size() - 3] == r_rk);

                std::ostringstream out;
                write_map(out, rec_a, false);
                assert(out.str().find("# BG-within-rank (3 bits)") != std::string::npos);
                assert(out.str().find("# Rank-within-subchannel (1 bit)") != std::string::npos);
                assert(out.str().find("# Subchannel-within-channel (1 bit)") != std::string::npos);
                std::istringstream in(out.str());
                const auto rt = read_map(in);
                assert(rt.size() == 1 && rt[0].bank_group_bits == 6 && rt[0].rank_bits == 3 &&
                       rt[0].subchannel_bits == 2 && rt[0].channel_bits == 1);
            }

            // 4B: With ZERO serialized latency skew (single-CCD symmetric DDR5):
            //     pure nested L2 recovers 2 Channels + 4 Sub-channels + 8 Ranks + 64 Bank Groups!
            {
                auto rec_b = rec256;
                const auto hres = recover_hierarchy(sets256, rec_b, nt_t);
                assert(hres.size() == 1);
                assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 64 &&
                       hres[0].bank_group.banks_per_group == 4);
                assert(hres[0].rank_found && hres[0].ranks == 8 && hres[0].units_per_rank == 8);
                assert(hres[0].subchannel_found && hres[0].subchannels == 4 &&
                       hres[0].groups_per_subchannel == 16);
                assert(hres[0].channel_found && hres[0].channels == 2);
                assert(rec_b[0].bank_group_bits == 6 && rec_b[0].rank_bits == 3 &&
                       rec_b[0].subchannel_bits == 2 && rec_b[0].channel_bits == 1);
                assert(rec_b[0].functions.back() == r_ch);
                std::vector<uint64_t> rec_sc(rec_b[0].functions.end() - 2, rec_b[0].functions.end());
                assert(same_gf2_span(rec_sc, {r_sc, r_ch}));
                std::vector<uint64_t> rec_rk(rec_b[0].functions.end() - 3, rec_b[0].functions.end());
                assert(same_gf2_span(rec_rk, {r_rk, r_sc, r_ch}));
            }
        }

        // 5. Dual-channel DDR3 (no bank groups, symmetric IMC with zero latency skew):
        //    5A: 2R DDR3 (32 banks = 2 CH x 16 banks/CH): pairwise same-channel contention
        //        alone must promote directly to 2 Channels (never mislabel as Bank-group).
        //    5B: 1R DDR3 (16 banks = 2 CH x 8 banks/CH): pairwise + movntdq channel timings
        //        must promote cleanly to 2 Channels with zero Bank-groups.
        //    5C: 1R DDR4 (32 banks = 2 CH x 4 BG x 4 banks) where Pass 1 latched onto
        //        16-bank channels: Pass 1 promotes to Channel (channel_from_pairwise=true),
        //        and re-running with Stage-2 intra-channel reads + Pass-1 timings as
        //        channel_timings recovers both Bank-groups and Channels.
        {
            const uint64_t d3_b0 = bits({14, 18});
            const uint64_t d3_b1 = bits({15, 19});
            const uint64_t d3_b2 = bits({16, 20});
            const uint64_t d3_rk = bits({17, 21, 34});
            const uint64_t d3_ch = bits({7, 8, 9, 12, 13, 18, 19});

            // 5A: 2R dual-channel DDR3 (32 banks, 16 banks/channel)
            {
                Region ddr3_2r;
                ddr3_2r.first = 0x100000000ULL;
                ddr3_2r.last  = 0x4ffffffffULL;
                ddr3_2r.functions = {d3_b0, d3_b1, d3_b2, d3_rk, d3_ch};
                const auto sets32 = samples({ddr3_2r}, 24, 30301);
                SolverOptions opt;
                opt.low = 6;
                opt.high = 35;
                auto rec32 = recover(sets32, {}, opt);
                assert(rec32.size() == 1 && rec32[0].functions.size() == 5);

                const size_t N = sets32.size();
                std::vector<std::vector<double>> pw_t(N, std::vector<double>(N, 0.0));
                std::mt19937_64 rng(30302);
                std::normal_distribution<double> noise(0.0, 0.3);
                for (size_t i = 0; i < N; ++i) {
                    const uint64_t chi = parity(sets32[i].front() & d3_ch);
                    for (size_t j = i + 1; j < N; ++j) {
                        const uint64_t chj = parity(sets32[j].front() & d3_ch);
                        pw_t[i][j] = pw_t[j][i] = 240.0 + (chi == chj ? 9.8 : 0.0) + noise(rng);
                    }
                }
                const auto hres = recover_hierarchy(sets32, rec32, pw_t);
                assert(hres.size() == 1);
                assert(!hres[0].bank_group.found && !hres[0].subchannel_found);
                assert(hres[0].channel_found && hres[0].channel_from_pairwise && hres[0].channels == 2);
                assert(rec32[0].bank_group_bits == 0 && rec32[0].subchannel_bits == 0 &&
                       rec32[0].channel_bits == 1);
                assert(rec32[0].functions.back() == d3_ch);
                std::ostringstream out;
                write_map(out, rec32, false);
                assert(out.str().find("# Bank-within-channel (4 bits)") != std::string::npos);
                assert(out.str().find("# Channel / memory controller (1 bit)") != std::string::npos);
                assert(out.str().find("Bank-group") == std::string::npos);
            }

            // 5B: 1R dual-channel DDR3 (16 banks, 8 banks/channel)
            {
                Region ddr3_1r;
                ddr3_1r.first = 0x100000000ULL;
                ddr3_1r.last  = 0x2ffffffffULL;
                ddr3_1r.functions = {d3_b0, d3_b1, d3_b2, d3_ch};
                const auto sets16 = samples({ddr3_1r}, 24, 30303);
                SolverOptions opt;
                opt.low = 6;
                opt.high = 32;
                auto rec16 = recover(sets16, {}, opt);
                assert(rec16.size() == 1 && rec16[0].functions.size() == 4);

                const size_t N = sets16.size();
                std::vector<std::vector<double>> pw_t(N, std::vector<double>(N, 0.0));
                std::vector<std::vector<double>> nt_t(N, std::vector<double>(N, 0.0));
                std::mt19937_64 rng(30304);
                std::normal_distribution<double> noise(0.0, 0.3);
                for (size_t i = 0; i < N; ++i) {
                    const uint64_t chi = parity(sets16[i].front() & d3_ch);
                    for (size_t j = i + 1; j < N; ++j) {
                        const uint64_t chj = parity(sets16[j].front() & d3_ch);
                        pw_t[i][j] = pw_t[j][i] = 240.0 + (chi == chj ? 9.8 : 0.0) + noise(rng);
                        nt_t[i][j] = nt_t[j][i] = (chi == chj ? 38.0 : 24.0) + noise(rng);
                    }
                }
                const auto hres = recover_hierarchy(
                    sets16, rec16, pw_t, BankGroupOptions(), nullptr, nullptr, &nt_t);
                assert(hres.size() == 1);
                assert(!hres[0].bank_group.found && !hres[0].subchannel_found);
                assert(hres[0].channel_found && hres[0].channels == 2);
                assert(rec16[0].bank_group_bits == 0 && rec16[0].channel_bits == 1);
                assert(rec16[0].functions.back() == d3_ch);
            }

            // 5C: Dual-channel DDR4 where Pass 1 latched onto 16-bank channels
            {
                Region dual;
                dual.first = 0x100000000ULL;
                dual.last  = 0x2ffffffffULL;
                dual.functions = {ba0, ba1, bg0, bg1, ch0};
                const auto sets32 = samples({dual}, 24, 30305);
                SolverOptions opt;
                opt.low = 6;
                opt.high = 32;
                auto rec32 = recover(sets32, {}, opt);

                const size_t N = sets32.size();
                std::vector<std::vector<double>> pass1_ch(N, std::vector<double>(N, 0.0));
                std::vector<std::vector<double>> stage2_bg(N, std::vector<double>(N, 0.0));
                std::mt19937_64 rng(30306);
                std::normal_distribution<double> noise(0.0, 0.3);
                for (size_t i = 0; i < N; ++i) {
                    const uint64_t ai = sets32[i].front();
                    const uint64_t chi = parity(ai & ch0);
                    const uint64_t bgi = parity(ai & bg0) | (parity(ai & bg1) << 1);
                    for (size_t j = i + 1; j < N; ++j) {
                        const uint64_t aj = sets32[j].front();
                        const uint64_t chj = parity(aj & ch0);
                        const uint64_t bgj = parity(aj & bg0) | (parity(aj & bg1) << 1);
                        pass1_ch[i][j] = pass1_ch[j][i] = 240.0 + (chi == chj ? 10.0 : 0.0) + noise(rng);
                        if (chi == chj)
                            stage2_bg[i][j] = stage2_bg[j][i] = (bgi == bgj ? 40.6 : 29.7) + noise(rng);
                    }
                }
                auto rec_p1 = rec32;
                const auto h_p1 = recover_hierarchy(sets32, rec_p1, pass1_ch);
                assert(h_p1.size() == 1 && !h_p1[0].bank_group.found &&
                       h_p1[0].channel_found && h_p1[0].channel_from_pairwise && h_p1[0].channels == 2);

                auto rec_p2 = rec32;
                const auto h_p2 = recover_hierarchy(
                    sets32, rec_p2, stage2_bg, BankGroupOptions(), nullptr, nullptr, &pass1_ch);
                assert(h_p2.size() == 1 && h_p2[0].bank_group.found &&
                       h_p2[0].bank_group.bank_groups == 8 && h_p2[0].bank_group.banks_per_group == 4 &&
                       h_p2[0].channel_found && h_p2[0].channels == 2 && !h_p2[0].subchannel_found);
                assert(rec_p2[0].functions.back() == ch0);
            }
        }

        // 6. Symmetric dual-channel DDR4 (Coffee Lake i7-8700K 32-bank layout) where
        //    a single pairwise matrix exposes L1 (BG) + L2 (Channel) with zero latency
        //    skew: lone L2 tier must promote to Channel / memory controller, not Subchannel.
        {
            const uint64_t cfl_ba0 = bits({16, 19});
            const uint64_t cfl_ba1 = bits({17, 20});
            const uint64_t cfl_bg0 = bits({7, 14});
            const uint64_t cfl_bg1 = bits({15, 18});
            const uint64_t cfl_ch0 = bits({8, 9, 12, 13, 18, 19});
            Region cfl;
            cfl.first = 0x100000000ULL;
            cfl.last  = 0x8ffffffffULL;
            cfl.functions = {cfl_ba0, cfl_ba1, cfl_bg0, cfl_bg1, cfl_ch0};
            const auto sets32 = samples({cfl}, 24, 87001);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec32 = recover(sets32, {}, opt);
            assert(rec32.size() == 1 && rec32[0].functions.size() == 5);

            const size_t N = sets32.size();
            std::vector<std::vector<double>> nt_t(N, std::vector<double>(N, 0.0));
            std::mt19937_64 rng(87002);
            std::normal_distribution<double> noise(0.0, 0.25);
            for (size_t i = 0; i < N; ++i) {
                const uint64_t ai = sets32[i].front();
                const uint64_t chi = parity(ai & cfl_ch0);
                const uint64_t bgi = parity(ai & cfl_bg0) | (parity(ai & cfl_bg1) << 1);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets32[j].front();
                    const uint64_t chj = parity(aj & cfl_ch0);
                    const uint64_t bgj = parity(aj & cfl_bg0) | (parity(aj & cfl_bg1) << 1);
                    double t = 24.0 + noise(rng);
                    if (chi == chj) t += (bgi == bgj ? 22.0 : 7.0);
                    nt_t[i][j] = nt_t[j][i] = t;
                }
            }
            const auto hres = recover_hierarchy(sets32, rec32, nt_t);
            assert(hres.size() == 1);
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 8 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(hres[0].channel_found && hres[0].channel_from_pairwise && hres[0].channels == 2);
            assert(!hres[0].subchannel_found);
            assert(rec32[0].bank_group_bits == 3 && rec32[0].subchannel_bits == 0 &&
                   rec32[0].channel_bits == 1);
            assert(rec32[0].functions.back() == cfl_ch0);

            std::ostringstream out;
            write_map(out, rec32, false);
            assert(out.str().find("# BG-within-channel (2 bits)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (1 bit)") != std::string::npos);
            assert(out.str().find("Subchannel") == std::string::npos);
        }

        // 7. 3-channel interleaved DDR5 (96 banks = 3 interleaved channels x 2 subchannels
        //    x 4 BGs x 4 banks): because interleave already encodes the 3 channels, L2
        //    must stay Subchannel and must NOT be promoted to Channel.
        {
            const uint64_t i_ba0 = bits({18, 22});
            const uint64_t i_ba1 = bits({19, 23});
            const uint64_t i_bg0 = bits({6, 20});
            const uint64_t i_bg1 = bits({17, 21});
            const uint64_t i_sc0 = bits({15, 24});
            Region ddr5_3ch;
            ddr5_3ch.first = 0x100000000ULL;
            ddr5_3ch.last  = 0x4ffffffffULL;
            ddr5_3ch.interleave = Interleave(3, 6, 0);
            ddr5_3ch.functions = {i_ba0, i_ba1, i_bg0, i_bg1, i_sc0};
            const auto sets96 = samples({ddr5_3ch}, 24, 35001);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec96 = recover(sets96, {}, opt);
            assert(rec96.size() == 1 && rec96[0].interleave.ways == 3 &&
                   rec96[0].functions.size() == 5);

            const size_t N = sets96.size();
            std::vector<std::vector<double>> t96(N, std::vector<double>(N, 0.0));
            std::mt19937_64 rng(35002);
            std::normal_distribution<double> noise(0.0, 0.25);
            for (size_t i = 0; i < N; ++i) {
                const uint64_t ai = sets96[i].front();
                const uint64_t chi = ddr5_3ch.interleave.channel_of(ai);
                const uint64_t ti = ddr5_3ch.interleave.transform(ai);
                const uint64_t sci = parity(ti & i_sc0);
                const uint64_t bgi = parity(ti & i_bg0) | (parity(ti & i_bg1) << 1);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets96[j].front();
                    const uint64_t chj = ddr5_3ch.interleave.channel_of(aj);
                    const uint64_t tj = ddr5_3ch.interleave.transform(aj);
                    const uint64_t scj = parity(tj & i_sc0);
                    const uint64_t bgj = parity(tj & i_bg0) | (parity(tj & i_bg1) << 1);
                    double t = 24.0 + noise(rng);
                    if (chi == chj) {
                        if (sci == scj && bgi == bgj) t += 22.0;
                        else if (sci == scj) t += 7.0;
                    }
                    t96[i][j] = t96[j][i] = t;
                }
            }
            const auto hres = recover_hierarchy(sets96, rec96, t96);
            assert(hres.size() == 1);
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 24 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(hres[0].subchannel_found && hres[0].subchannels == 6 &&
                   hres[0].groups_per_subchannel == 4);
            assert(!hres[0].channel_found);
            assert(rec96[0].bank_group_bits == 3 && rec96[0].subchannel_bits == 1 &&
                   rec96[0].channel_bits == 0);
            assert(rec96[0].has_channels() && rec96[0].channel_count() == 3);
            assert(rec96[0].has_subchannels() && rec96[0].subchannel_count() == 6);

            std::ostringstream out;
            write_map(out, rec96, true);
            assert(out.str().find("# BG-within-subchannel (2 bits)") != std::string::npos);
            assert(out.str().find("# Subchannel (1 bit)") != std::string::npos);
        }

        // 8. Dual-rank LPDDR4 without bank groups (Jetson TX2 64-bank model:
        //    4 symmetric 32-bit channels x 2 ranks/ch x 8 banks/rank).
        //    Cross-rank same-channel turnaround forms an 8-element affine coset (+21 ticks)
        //    above same-rank same-channel (+7 ticks) and cross-channel (~0 ticks), recovering
        //    all 3 levels: Channel (2 bits), Rank-within-channel (1 bit), Bank-within-rank (3 bits).
        {
            const uint64_t tx_rk  = bits({31, 32});
            const uint64_t tx_f1  = bits({10, 11, 17, 19, 21, 23, 27, 28});
            const uint64_t tx_f2  = bits({10, 16, 17, 18, 19, 25, 26, 29});
            const uint64_t tx_f3  = bits({11, 12, 13, 14, 15, 22, 26, 27, 30});
            const uint64_t tx_f4  = bits({11, 14, 16, 18, 20, 22, 23, 28, 31});
            const uint64_t tx_f5  = bits({12, 15, 18, 19, 20, 22, 24, 27, 28, 29});
            const uint64_t tx_ch0 = tx_f2 ^ tx_f4;
            const uint64_t tx_ch1 = tx_f1 ^ tx_f3 ^ tx_f5;

            Region tx2;
            tx2.first = 0x80000000ULL;
            tx2.last  = 0x27fffffffULL;
            tx2.functions = {tx_rk, tx_f1, tx_f2, tx_f3, tx_f4, tx_f5};
            const auto sets64 = samples({tx2}, 24, 18601);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 35;
            auto rec64 = recover(sets64, {}, opt);
            assert(rec64.size() == 1 && rec64[0].functions.size() == 6);

            const size_t N = sets64.size();
            std::vector<std::vector<double>> pw_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> flat_lats(N, std::vector<double>(1, 1510.0));
            std::mt19937_64 rng(18602);
            std::normal_distribution<double> noise(0.0, 1.2);
            std::uniform_real_distribution<double> uni(0.0, 1.0);
            for (size_t i = 0; i < N; ++i) {
                flat_lats[i][0] = 1510.0 + noise(rng);
                const uint64_t ai = sets64[i].front();
                const uint64_t chi = parity(ai & tx_ch0) | (parity(ai & tx_ch1) << 1);
                const uint64_t rki = parity(ai & tx_rk);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets64[j].front();
                    const uint64_t chj = parity(aj & tx_ch0) | (parity(aj & tx_ch1) << 1);
                    const uint64_t rkj = parity(aj & tx_rk);
                    double t = 376.0 + noise(rng);
                    if (chi == chj) {
                        if (rki != rkj) t += 21.0;
                        else t += ((chi == 1 || chi == 2) ? 10.0 : 2.5);
                    } else if (uni(rng) < 0.12) {
                        t += 22.0; // model TX2 bimodal DC CIVAC phase-flip noise
                    }
                    pw_t[i][j] = pw_t[j][i] = t;
                }
            }

            const auto hres = recover_hierarchy(sets64, rec64, pw_t, BankGroupOptions(), nullptr, &flat_lats);
            assert(hres.size() == 1);
            assert(!hres[0].bank_group.found && !hres[0].subchannel_found);
            assert(hres[0].channel_found && hres[0].channels == 4);
            assert(hres[0].rank_found && hres[0].ranks == 8 && hres[0].units_per_rank == 8);
            assert(rec64[0].bank_group_bits == 0 && rec64[0].rank_bits == 3 &&
                   rec64[0].subchannel_bits == 0 && rec64[0].channel_bits == 2);
            std::vector<uint64_t> rec_ch(rec64[0].functions.end() - 2, rec64[0].functions.end());
            assert(same_gf2_span(rec_ch, {tx_ch0, tx_ch1}));
            assert(rec64[0].functions[3] == tx_rk);

            std::ostringstream out;
            write_map(out, rec64, false);
            assert(out.str().find("# Bank-within-rank (3 bits)") != std::string::npos);
            assert(out.str().find("# Rank-within-channel (1 bit)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (2 bits)") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].bank_group_bits == 0 && rt[0].rank_bits == 3 &&
                   rt[0].subchannel_bits == 0 && rt[0].channel_bits == 2);
            assert(has_ranks(rt) && rt[0].rank_count() == 8 && rt[0].channel_count() == 4);
            for (const auto& bank : sets64) {
                const uint64_t a = bank.front();
                assert(rank_id(rt, a) == bank_id(rt, a) / 8);
                assert(channel_id(rt, a) == bank_id(rt, a) / 16);
            }
        }

        // 9. Single-channel dual-rank LPDDR4/DDR3 (16 banks = 1 ch x 2 rk x 8 bk):
        //    recovers Rank (1 bit) + Bank-within-rank (3 bits) with no false channel split.
        {
            const uint64_t s_b0 = bits({13, 17});
            const uint64_t s_b1 = bits({14, 18});
            const uint64_t s_b2 = bits({15, 19});
            const uint64_t s_rk = bits({31});
            Region single_2r;
            single_2r.first = 0x10000000ULL;
            single_2r.last  = 0xffffffffULL;
            single_2r.functions = {s_b0, s_b1, s_b2, s_rk};
            const auto sets16 = samples({single_2r}, 24, 18603);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec16 = recover(sets16, {}, opt);
            const size_t N = sets16.size();
            std::vector<std::vector<double>> pw_t(N, std::vector<double>(N, 0.0));
            std::mt19937_64 rng(18604);
            std::normal_distribution<double> noise(0.0, 0.5);
            for (size_t i = 0; i < N; ++i) {
                const uint64_t rki = parity(sets16[i].front() & s_rk);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t rkj = parity(sets16[j].front() & s_rk);
                    pw_t[i][j] = pw_t[j][i] = 300.0 + (rki != rkj ? 18.0 : 0.0) + noise(rng);
                }
            }
            const auto hres = recover_hierarchy(sets16, rec16, pw_t);
            assert(hres.size() == 1);
            assert(!hres[0].bank_group.found && !hres[0].subchannel_found && !hres[0].channel_found);
            assert(hres[0].rank_found && hres[0].ranks == 2 && hres[0].units_per_rank == 8);
            assert(rec16[0].rank_bits == 1 && rec16[0].functions.back() == s_rk);
            std::ostringstream out;
            write_map(out, rec16, false);
            assert(out.str().find("# Bank-within-rank (3 bits)") != std::string::npos);
            assert(out.str().find("# Rank (1 bit)") != std::string::npos);
        }

        // 10. Single-rank 8-channel LPDDR4X without bank groups (Apple M1 64-bank model:
        //     8 independent 16-bit channels x 8 banks/channel, flat single-core DC CIVAC
        //     and symmetric 2-cluster latencies; AArch64 2-core streaming-read bandwidth
        //     probe exposes the 3-bit channel subspace cleanly above weight-6..9 mixed masks).
        {
            const uint64_t m1_b0 = bits({11, 13, 14, 15, 16, 32});
            const uint64_t m1_b1 = bits({7, 12, 14, 16, 18, 24, 27, 29});
            const uint64_t m1_b2 = bits({9, 10, 18, 19, 22, 25, 27, 28, 30});
            const uint64_t m1_c0 = bits({10, 11, 14, 16, 17, 19, 22, 24, 26, 27, 29, 31});
            const uint64_t m1_c1 = bits({7, 9, 10, 11, 17, 18, 21, 24, 26, 27, 30, 32});
            const uint64_t m1_c2 = bits({9, 12, 13, 15, 18, 20, 21, 23, 25, 28, 30, 32});
            Region m1;
            m1.first = 0x800000000ULL;
            m1.last  = 0x9ffffffffULL;
            m1.functions = {m1_b0, m1_b1, m1_b2, m1_c0, m1_c1, m1_c2};
            const auto sets64 = samples({m1}, 24, 18605);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 33;
            auto rec64 = recover(sets64, {}, opt);
            assert(rec64.size() == 1 && rec64[0].functions.size() == 6);
            const size_t N = sets64.size();
            assert(N == 64);

            std::mt19937_64 rng(18606);
            std::normal_distribution<double> flat_noise(0.0, 0.8);
            std::normal_distribution<double> lat_noise(0.0, 4.0);
            std::normal_distribution<double> bw_noise(0.0, 0.45);
            std::vector<std::vector<double>> flat_pw(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> bw_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> sym_lats(N, std::vector<double>(2, 0.0));
            for (size_t i = 0; i < N; ++i) {
                sym_lats[i][0] = 1218.0 + lat_noise(rng);
                sym_lats[i][1] = 1160.0 + lat_noise(rng);
                const uint64_t ai = sets64[i].front();
                const uint64_t chi = parity(ai & m1_c0) | (parity(ai & m1_c1) << 1) |
                                     (parity(ai & m1_c2) << 2);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets64[j].front();
                    const uint64_t chj = parity(aj & m1_c0) | (parity(aj & m1_c1) << 1) |
                                         (parity(aj & m1_c2) << 2);
                    flat_pw[i][j] = flat_pw[j][i] = 324.0 + flat_noise(rng);
                    bw_t[i][j] = bw_t[j][i] = 24.0 + (chi == chj ? 6.0 : 0.0) + bw_noise(rng);
                }
            }

            // Pass 1 (flat single-core DC CIVAC + symmetric 2-cluster latency): no false tiers.
            auto rec_p1 = rec64;
            const auto p1 = recover_hierarchy(sets64, rec_p1, flat_pw, BankGroupOptions(),
                                              nullptr, &sym_lats, nullptr);
            assert(p1.size() == 1 && !p1[0].bank_group.found && !p1[0].rank_found &&
                   !p1[0].subchannel_found && !p1[0].channel_found);

            // Pass 2 (AArch64 2-core streaming-read bandwidth matrix): exact 8 channels.
            const auto p2 = recover_hierarchy(sets64, rec64, flat_pw, BankGroupOptions(),
                                              nullptr, nullptr, &bw_t);
            assert(p2.size() == 1);
            assert(!p2[0].bank_group.found && !p2[0].rank_found && !p2[0].subchannel_found);
            assert(p2[0].channel_found && p2[0].channels == 8);
            assert(rec64[0].channel_bits == 3 && rec64[0].bank_group_bits == 0 &&
                   rec64[0].rank_bits == 0 && rec64[0].subchannel_bits == 0);
            const std::vector<uint64_t> got_ch(rec64[0].functions.end() - 3, rec64[0].functions.end());
            const std::vector<uint64_t> exp_ch = {m1_c0, m1_c1, m1_c2};
            assert(same_gf2_span(got_ch, exp_ch));
            assert(same_gf2_span(rec64[0].functions, m1.functions));

            std::ostringstream out;
            write_map(out, rec64, false);
            assert(out.str().find("# Bank-within-channel (3 bits)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (3 bits)") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].channel_bits == 3 && rt[0].channel_count() == 8);
            for (const auto& bank : sets64) {
                const uint64_t a = bank.front();
                assert(channel_id(rt, a) == bank_id(rt, a) / 8);
            }
        }

        // 11. Single-rank 2-channel 64-bit LPDDR4 without bank groups (Jetson Nano 16-bank
        //     model: 2 symmetric 32-bit channels x 8 banks/channel, flat serialized latency).
        //     Pairwise same-channel contention (k=8) must promote directly to 2 Channels
        //     without mislabeling as 8-bank Bank-groups.
        {
            const uint64_t n_f0 = bits({10, 12, 14, 16, 17, 21, 25, 27, 28});
            const uint64_t n_f1 = bits({10, 16, 17, 18, 22, 23, 27, 29, 30});
            const uint64_t n_f2 = bits({13, 19, 20, 21, 24, 25, 26, 28, 31});
            const uint64_t n_f3 = bits({10, 11, 13, 15, 16, 20, 22, 24, 25, 29});
            const uint64_t n_ch = n_f1 ^ n_f2; // 10 13 16..31 (Tegra X1 channel hash)
            Region nano;
            nano.first = 0x80000000ULL;
            nano.last  = 0x17fffffffULL;
            nano.functions = {n_f0, n_f1, n_f2, n_f3};
            const auto sets16 = samples({nano}, 24, 18607);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 32;
            auto rec16 = recover(sets16, {}, opt);
            assert(rec16.size() == 1 && rec16[0].functions.size() == 4);
            const size_t N = sets16.size();
            assert(N == 16);

            std::mt19937_64 rng(18608);
            std::normal_distribution<double> pw_noise(0.0, 0.35);
            std::normal_distribution<double> lat_noise(0.0, 0.6);
            std::vector<std::vector<double>> pw_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> sym_lats(N, std::vector<double>(1, 0.0));
            for (size_t i = 0; i < N; ++i) {
                sym_lats[i][0] = 778.0 + lat_noise(rng);
                const uint64_t chi = parity(sets16[i].front() & n_ch);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t chj = parity(sets16[j].front() & n_ch);
                    pw_t[i][j] = pw_t[j][i] = 400.0 + (chi == chj ? 4.0 : 0.0) + pw_noise(rng);
                }
            }

            const auto hres = recover_hierarchy(
                sets16, rec16, pw_t, BankGroupOptions(), nullptr, &sym_lats, nullptr);
            assert(hres.size() == 1);
            assert(!hres[0].bank_group.found && !hres[0].rank_found && !hres[0].subchannel_found);
            assert(hres[0].channel_found && hres[0].channel_from_pairwise && hres[0].channels == 2);
            assert(rec16[0].bank_group_bits == 0 && rec16[0].rank_bits == 0 &&
                   rec16[0].subchannel_bits == 0 && rec16[0].channel_bits == 1);
            assert(rec16[0].functions.back() == n_ch);
            assert(same_gf2_span(rec16[0].functions, nano.functions));

            std::ostringstream out;
            write_map(out, rec16, false);
            assert(out.str().find("# Bank-within-channel (3 bits)") != std::string::npos);
            assert(out.str().find("# Channel / memory controller (1 bit)") != std::string::npos);
            assert(out.str().find("Bank-group") == std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 1 && rt[0].channel_bits == 1 && rt[0].channel_count() == 2);
            for (const auto& bank : sets16) {
                const uint64_t a = bank.front();
                assert(channel_id(rt, a) == bank_id(rt, a) / 8);
            }
        }

        // 12. Spurious k=2 artifact guard at bank level (Raspberry Pi 5 8 GiB LPDDR4X
        //     model: bits {12, 30, 31, 32}, where a single-bit shared-16KB-page prefetcher
        //     artifact elevates d = bit12 by +5.8 cycles/line with 100% pair separation).
        //     Neither L1(bg) nor L3(ch-bw) may accept a k=2 (2 banks/group) partition.
        {
            Region rpi5;
            rpi5.first = 0x0ULL;
            rpi5.last  = 0x1ffffffffULL;
            rpi5.functions = {bits({12}), bits({30}), bits({31}), bits({32})};
            const auto sets16 = samples({rpi5}, 24, 18609);
            SolverOptions opt;
            opt.low = 6;
            opt.high = 33;
            auto rec16 = recover(sets16, {}, opt);
            assert(rec16.size() == 1 && rec16[0].functions.size() == 4);
            const size_t N = sets16.size();
            assert(N == 16);

            std::mt19937_64 rng(18610);
            std::normal_distribution<double> noise(0.0, 0.35);
            std::vector<std::vector<double>> flat_pw(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> bw_k2(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> sym_lats(N, std::vector<double>(1, 0.0));
            const uint64_t hi_mask = bits({30, 31, 32});
            for (size_t i = 0; i < N; ++i) {
                sym_lats[i][0] = 1476.0 + noise(rng);
                const uint64_t hi_i = sets16[i].front() & hi_mask;
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t hi_j = sets16[j].front() & hi_mask;
                    flat_pw[i][j] = flat_pw[j][i] = 350.0 + noise(rng);
                    bw_k2[i][j] = bw_k2[j][i] = 30.0 + (hi_i == hi_j ? 5.8 : 0.0) + noise(rng);
                }
            }

            // Must reject k=2 in both L1(bg) and L3(ch-bw).
            auto rec_bg = rec16;
            const auto bg_chk = recover_region_bank_groups(sets16, rec_bg[0], bw_k2);
            assert(!bg_chk.found);
            const auto hres = recover_hierarchy(
                sets16, rec16, flat_pw, BankGroupOptions(), nullptr, &sym_lats, &bw_k2);
            assert(hres.size() == 1 && !hres[0].bank_group.found && !hres[0].rank_found &&
                   !hres[0].subchannel_found && !hres[0].channel_found);
            assert(rec16[0].bank_group_bits == 0 && rec16[0].channel_bits == 0);
        }

        // 13. Asymmetric Flex-Mode 3x16 GiB 2Rx8 DDR4 (Channel A = 2 DIMMs / 4R / 64 banks
        //     in Regions 0 & 2; Channel B = 1 DIMM / 2R / 32 banks in Region 1; channel
        //     selection already externalized into region selectors).
        //     In streaming reads, same-BG tCCD_L (~+8.5) and cross-rank tRTRS (~+6.5..+8.4)
        //     have nearly identical penalties, leaving only the 12 same-rank diff-BG diffs
        //     fast (~33.7). Must simultaneously recover Bank-within-BG, BG-within-rank, and
        //     Rank (2R in Region 1; 4R in Regions 0 & 2) with zero false channels.
        {
            const uint64_t ch_sel = bits({8, 9, 12, 13, 18, 19});
            const uint64_t flex_sel = bits({35});

            Region r0;
            r0.first = 0x100000000ULL;
            r0.last  = 0x9ffffffffULL;
            r0.selectors = {Selector{flex_sel, 0}, Selector{ch_sel, 0}};
            r0.functions = {bits({7, 14}), bits({15, 20}), bits({16, 21}),
                            bits({17, 22}), bits({18, 23}), bits({19, 24})};

            Region r1;
            r1.first = 0x100000000ULL;
            r1.last  = 0x9ffffffffULL;
            r1.selectors = {Selector{flex_sel, 0}, Selector{ch_sel, 1}};
            r1.functions = {bits({7, 14}), bits({15, 19}), bits({16, 20}),
                            bits({17, 21}), bits({18, 22})};

            Region r2;
            r2.first = 0x100000000ULL;
            r2.last  = 0x9ffffffffULL;
            r2.selectors = {Selector{flex_sel, 1}};
            r2.functions = {bits({6, 13}), bits({14, 19}), bits({15, 20}),
                            bits({16, 21}), bits({17, 22}), bits({18, 23})};

            std::vector<Region> flex_regions = {r0, r1, r2};
            const auto sets160 = samples(flex_regions, 16, 18611);
            const size_t N = sets160.size();
            assert(N == 160); // 64 + 32 + 64

            std::mt19937_64 rng(18612);
            std::normal_distribution<double> rd_noise(0.0, 0.35);
            std::normal_distribution<double> nt_noise(0.0, 0.12);
            std::vector<std::vector<double>> rd_t(N, std::vector<double>(N, 0.0));
            std::vector<std::vector<double>> nt_t(N, std::vector<double>(N, 0.0));

            auto reg_of = [&](uint64_t a) -> size_t {
                for (size_t r = 0; r < flex_regions.size(); ++r)
                    if (flex_regions[r].contains(a)) return r;
                return flex_regions.size();
            };
            auto bg_of = [&](size_t r, uint64_t a) -> uint64_t {
                return eval_masks(a, {flex_regions[r].functions[0], flex_regions[r].functions[1]});
            };
            auto rk_of = [&](size_t r, uint64_t a) -> uint64_t {
                if (r == 1) return parity(a & flex_regions[r].functions[2]);
                return eval_masks(a, {flex_regions[r].functions[2], flex_regions[r].functions[4]});
            };

            for (size_t i = 0; i < N; ++i) {
                const uint64_t ai = sets160[i].front();
                const size_t ri = reg_of(ai);
                for (size_t j = i + 1; j < N; ++j) {
                    const uint64_t aj = sets160[j].front();
                    if (reg_of(aj) != ri) continue;
                    nt_t[i][j] = nt_t[j][i] = 12.6 + nt_noise(rng);
                    const uint64_t rki = rk_of(ri, ai), rkj = rk_of(ri, aj);
                    const uint64_t bgi = bg_of(ri, ai), bgj = bg_of(ri, aj);
                    const uint64_t ci = eval_masks(ai, flex_regions[ri].functions);
                    const uint64_t cj = eval_masks(aj, flex_regions[ri].functions);
                    const uint64_t d = ci ^ cj;
                    double t = 33.7 + rd_noise(rng);
                    if (rki != rkj) {
                        // Two cross-rank levels on 4R (within-DIMM +7.8, cross-DIMM +8.5);
                        // single cross-rank level on 2R (+8.2).
                        if (ri == 1) t += 8.2;
                        else t += ((rki ^ rkj) & 2ULL) ? 8.5 : 7.8;
                    } else if (bgi == bgj) {
                        t += 9.0; // same-BG tCCD_L nearly matches cross-rank tRTRS
                    } else if (d == 0x01ULL) {
                        // Model Intel L2 spatial/adjacent-line prefetcher row-conflict
                        // artifact on the in-page sibling bank bit (7^14 or 6^13).
                        t += (ri == 2) ? 6.9 : 8.5;
                    } else if (d == 0x02ULL || d == 0x03ULL) {
                        t += 1.4;
                    }
                    rd_t[i][j] = rd_t[j][i] = t;
                }
            }

            auto rec_flex = flex_regions;
            const auto hres = recover_hierarchy(
                sets160, rec_flex, rd_t, BankGroupOptions(), nullptr, nullptr, &nt_t);
            assert(hres.size() == 3);

            // Region 0: 64 banks -> 16 BGs (4 bk/BG), 4 Ranks (4 BGs/rk), 0 channels.
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 16 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(hres[0].rank_found && hres[0].ranks == 4 && hres[0].units_per_rank == 4);
            assert(!hres[0].subchannel_found && !hres[0].channel_found);
            assert(rec_flex[0].bank_group_bits == 4 && rec_flex[0].rank_bits == 2 &&
                   rec_flex[0].subchannel_bits == 0 && rec_flex[0].channel_bits == 0);
            assert(same_gf2_span(
                std::vector<uint64_t>(rec_flex[0].functions.end() - 2, rec_flex[0].functions.end()),
                {bits({16, 21}), bits({18, 23})}));
            assert(same_gf2_span(
                std::vector<uint64_t>(rec_flex[0].functions.end() - 4, rec_flex[0].functions.end()),
                {bits({7, 14}), bits({15, 20}), bits({16, 21}), bits({18, 23})}));

            // Region 1: 32 banks -> 8 BGs (4 bk/BG), 2 Ranks (4 BGs/rk), 0 channels.
            assert(hres[1].bank_group.found && hres[1].bank_group.bank_groups == 8 &&
                   hres[1].bank_group.banks_per_group == 4);
            assert(hres[1].rank_found && hres[1].ranks == 2 && hres[1].units_per_rank == 4);
            assert(!hres[1].subchannel_found && !hres[1].channel_found);
            assert(rec_flex[1].bank_group_bits == 3 && rec_flex[1].rank_bits == 1 &&
                   rec_flex[1].subchannel_bits == 0 && rec_flex[1].channel_bits == 0);
            assert(rec_flex[1].functions.back() == bits({16, 20}));

            // Region 2: 64 banks -> 16 BGs (4 bk/BG), 4 Ranks (4 BGs/rk), 0 channels.
            assert(hres[2].bank_group.found && hres[2].bank_group.bank_groups == 16 &&
                   hres[2].bank_group.banks_per_group == 4);
            assert(hres[2].rank_found && hres[2].ranks == 4 && hres[2].units_per_rank == 4);
            assert(!hres[2].subchannel_found && !hres[2].channel_found);
            assert(rec_flex[2].bank_group_bits == 4 && rec_flex[2].rank_bits == 2 &&
                   rec_flex[2].subchannel_bits == 0 && rec_flex[2].channel_bits == 0);
            assert(same_gf2_span(
                std::vector<uint64_t>(rec_flex[2].functions.end() - 2, rec_flex[2].functions.end()),
                {bits({15, 20}), bits({17, 22})}));

            // Map serialization round-trip preserves all 3 regions' BG + Rank tiers.
            std::ostringstream out;
            write_map(out, rec_flex, true);
            assert(out.str().find("# Bank-within-BG (2 bits)") != std::string::npos);
            assert(out.str().find("# BG-within-rank (2 bits)") != std::string::npos);
            assert(out.str().find("# Rank (2 bits)") != std::string::npos);
            assert(out.str().find("# Rank (1 bit)") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            assert(rt.size() == 3);
            assert(rt[0].bank_group_bits == 4 && rt[0].rank_bits == 2);
            assert(rt[1].bank_group_bits == 3 && rt[1].rank_bits == 1);
            assert(rt[2].bank_group_bits == 4 && rt[2].rank_bits == 2);

            // Also verify Region 1 Pass-1 clflush wide L3-slice cross-rank coset
            // (coset=[288..663] vs same-rank <= 125) passes relaxed uniformity.
            {
                const auto sets32 = samples({r1}, 16, 18613);
                std::vector<std::vector<double>> cl_t(32, std::vector<double>(32, 0.0));
                std::mt19937_64 rng_cl(18614);
                std::normal_distribution<double> cl_noise(0.0, 25.0);
                for (size_t i = 0; i < 32; ++i) {
                    const uint64_t ci = eval_masks(sets32[i].front(), r1.functions);
                    for (size_t j = i + 1; j < 32; ++j) {
                        const uint64_t cj = eval_masks(sets32[j].front(), r1.functions);
                        const uint64_t d = ci ^ cj;
                        double t = 5928.0 + cl_noise(rng_cl);
                        if (d & 0x04ULL) {
                            // Wide L3-slice-like spread across the 16 cross-rank diffs: +310..+640.
                            t += 310.0 + double((d & 0x1BULL) * 12);
                        } else {
                            t += double((d & 0x03ULL) * 20);
                        }
                        cl_t[i][j] = cl_t[j][i] = t;
                    }
                }
                std::vector<Region> rec_cl = {r1};
                const auto h_cl = recover_hierarchy(sets32, rec_cl, cl_t);
                assert(h_cl.size() == 1 && !h_cl[0].bank_group.found && !h_cl[0].channel_found);
                assert(h_cl[0].rank_found && h_cl[0].ranks == 2 && h_cl[0].units_per_rank == 16);
                assert(rec_cl[0].rank_bits == 1 && rec_cl[0].functions.back() == bits({16, 20}));
            }

            // Also verify 4-rank single-channel DDR4 where L1 BG already succeeds
            // (tCCD_L = +13.0 > cross-rank = +5.0 > fast = 0.0) recovers 4 Ranks via L2.
            {
                const auto sets64 = samples({r0}, 16, 18615);
                std::vector<std::vector<double>> sep_t(64, std::vector<double>(64, 0.0));
                std::mt19937_64 rng_sep(18616);
                std::normal_distribution<double> snoise(0.0, 0.35);
                for (size_t i = 0; i < 64; ++i) {
                    const uint64_t ai = sets64[i].front();
                    const uint64_t rki = rk_of(0, ai), bgi = bg_of(0, ai);
                    for (size_t j = i + 1; j < 64; ++j) {
                        const uint64_t aj = sets64[j].front();
                        const uint64_t rkj = rk_of(0, aj), bgj = bg_of(0, aj);
                        double t = 34.0 + snoise(rng_sep);
                        if (rki != rkj) t += 5.0;
                        else if (bgi == bgj) t += 13.0;
                        sep_t[i][j] = sep_t[j][i] = t;
                    }
                }
                std::vector<Region> rec_sep = {r0};
                const auto h_sep = recover_hierarchy(sets64, rec_sep, sep_t);
                assert(h_sep.size() == 1);
                assert(h_sep[0].bank_group.found && h_sep[0].bank_group.bank_groups == 16);
                assert(h_sep[0].rank_found && h_sep[0].ranks == 4 && h_sep[0].units_per_rank == 4);
                assert(!h_sep[0].subchannel_found && !h_sep[0].channel_found);
                assert(rec_sep[0].bank_group_bits == 4 && rec_sep[0].rank_bits == 2);
            }
        }

        // 14. Symmetric 2-channel 2R DDR4 (64 banks in 1 Region = 2 ch x 2 rk x 4 BG x 4 bk):
        //     Stage-1 movntdq separates the 2 channels; Stage-2 intra-channel streaming reads
        //     have equal same-BG (+8.6) and cross-rank (+8.3) penalties above fast same-rank
        //     diff-BG (33.7). Must recover all 4 nested levels cleanly.
        {
            const uint64_t d_ba0 = bits({17, 21});
            const uint64_t d_ba1 = bits({18, 22});
            const uint64_t d_bg0 = bits({7, 14});
            const uint64_t d_bg1 = bits({15, 19});
            const uint64_t d_rk0 = bits({16, 20});
            const uint64_t d_ch0 = bits({8, 9, 12, 13, 18, 19});
            Region dual2r;
            dual2r.first = 0x100000000ULL;
            dual2r.last  = 0x9ffffffffULL;
            dual2r.functions = {d_ba0, d_ba1, d_bg0, d_bg1, d_rk0, d_ch0};
            const auto sets64 = samples({dual2r}, 16, 18617);
            assert(sets64.size() == 64);

            std::mt19937_64 rng(18618);
            std::normal_distribution<double> rd_noise(0.0, 0.35);
            std::normal_distribution<double> nt_noise(0.0, 0.20);
            std::vector<std::vector<double>> nt_t(64, std::vector<double>(64, 0.0));
            std::vector<std::vector<double>> rd_t(64, std::vector<double>(64, 0.0));
            for (size_t i = 0; i < 64; ++i) {
                const uint64_t ai = sets64[i].front();
                const uint64_t chi = parity(ai & d_ch0);
                const uint64_t rki = parity(ai & d_rk0);
                const uint64_t bgi = eval_masks(ai, {d_bg0, d_bg1});
                for (size_t j = i + 1; j < 64; ++j) {
                    const uint64_t aj = sets64[j].front();
                    const uint64_t chj = parity(aj & d_ch0);
                    const uint64_t rkj = parity(aj & d_rk0);
                    const uint64_t bgj = eval_masks(aj, {d_bg0, d_bg1});
                    nt_t[i][j] = nt_t[j][i] = 12.5 + (chi == chj ? 9.5 : 0.0) + nt_noise(rng);
                    if (chi == chj) {
                        double t = 33.7 + rd_noise(rng);
                        if (rki != rkj) t += 8.3;
                        else if (bgi == bgj) t += 8.6;
                        rd_t[i][j] = rd_t[j][i] = t;
                    }
                }
            }

            std::vector<Region> rec64 = {dual2r};
            const auto hres = recover_hierarchy(
                sets64, rec64, rd_t, BankGroupOptions(), nullptr, nullptr, &nt_t);
            assert(hres.size() == 1);
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 16 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(hres[0].rank_found && hres[0].ranks == 4 && hres[0].units_per_rank == 4);
            assert(!hres[0].subchannel_found);
            assert(hres[0].channel_found && hres[0].channels == 2);
            assert(rec64[0].bank_group_bits == 4 && rec64[0].rank_bits == 2 &&
                   rec64[0].subchannel_bits == 0 && rec64[0].channel_bits == 1);
            assert(rec64[0].functions.back() == d_ch0);
            assert(same_gf2_span(
                std::vector<uint64_t>(rec64[0].functions.end() - 2, rec64[0].functions.end()),
                {d_rk0, d_ch0}));
        }

        // Rocket Lake dual-channel 2Rx8 DDR4-2600 (64 banks: 2 Ch x 2 Rk x 4 BG x 4 Banks)
        // when Stage-1 movntdq is flat (WPQ coalescing) so Stage-2 streaming reads probe
        // all 64 banks together: top 19 diffs = K_BG* (3) U cross-rank coset (16) at
        // +19.1..+19.8 vs bottom 44 diffs = diff-ch (32) U same-rank diff-BG (12) at 0..+0.6.
        // Verifies detect_slow_rank_bg_ch_triple() recovers all 4 tiers simultaneously
        // (both clean and with an in-page BG0 L2-prefetcher alias diff).
        {
            const uint64_t r_bg0 = (1ULL << 6) | (1ULL << 14);
            const uint64_t r_rk0 = (1ULL << 16) | (1ULL << 21);
            const uint64_t r_bg1 = (1ULL << 15) | (1ULL << 20) | (1ULL << 27) | (1ULL << 30) | (1ULL << 33);
            const uint64_t r_ch0 = (1ULL << 8) | (1ULL << 9) | (1ULL << 12) | (1ULL << 13) | (1ULL << 18) | (1ULL << 19);
            const uint64_t r_ba0 = (1ULL << 17) | (1ULL << 22) | (1ULL << 25) | (1ULL << 28) | (1ULL << 31) | (1ULL << 34);
            const uint64_t r_ba1 = (1ULL << 19) | (1ULL << 24) | (1ULL << 26) | (1ULL << 29) | (1ULL << 32) | (1ULL << 35);
            const uint64_t r_sel = (1ULL << 18) | (1ULL << 23);

            Region rkl0;
            rkl0.selectors = {Selector{r_sel, 0}};
            rkl0.functions = {r_bg0, r_rk0, r_bg1, r_ch0, r_ba0, r_ba1};
            std::map<uint64_t, std::vector<uint64_t>> by_code;
            std::mt19937_64 rng(0x11700CFULL);
            for (size_t iter = 0; iter < 50000 && by_code.size() < 64; ++iter) {
                uint64_t pa = (0x100000000ULL + ((rng() & 0x3FFFFFFFULL) & ~63ULL));
                if (parity(pa & r_sel) != 0) pa ^= (1ULL << 23);
                const uint64_t c = rkl0.color(pa);
                if (by_code[c].size() < 8) by_code[c].push_back(pa);
            }
            assert(by_code.size() == 64);
            BankSets sets64;
            for (auto& kv : by_code) sets64.push_back(kv.second);

            for (int with_alias = 0; with_alias <= 1; ++with_alias) {
                std::vector<std::vector<double>> rd_t(64, std::vector<double>(64, 0.0));
                std::vector<std::vector<double>> flat_nt(64, std::vector<double>(64, 0.0));
                std::uniform_real_distribution<double> rd_noise(-0.2, 0.2);
                std::uniform_real_distribution<double> nt_noise(-0.05, 0.05);
                for (size_t i = 0; i < 64; ++i) {
                    const uint64_t ai = sets64[i].front();
                    const uint64_t chi = parity(ai & r_ch0);
                    const uint64_t rki = parity(ai & r_rk0);
                    const uint64_t bgi = eval_masks(ai, {r_bg0, r_bg1});
                    const uint64_t ci = eval_masks(ai, rkl0.functions);
                    for (size_t j = i + 1; j < 64; ++j) {
                        const uint64_t aj = sets64[j].front();
                        const uint64_t chj = parity(aj & r_ch0);
                        const uint64_t rkj = parity(aj & r_rk0);
                        const uint64_t bgj = eval_masks(aj, {r_bg0, r_bg1});
                        const uint64_t cj = eval_masks(aj, rkl0.functions);
                        flat_nt[i][j] = flat_nt[j][i] = 11.1 + nt_noise(rng);
                        double t = 26.4 + rd_noise(rng);
                        if (chi == chj) {
                            if (rki != rkj) t += 19.2;
                            else if (bgi == bgj) t += 19.7;
                            else if (with_alias && ((ci ^ cj) == 0x01ULL)) t += 18.8;
                            else t += 0.3;
                        }
                        rd_t[i][j] = rd_t[j][i] = t;
                    }
                }
                std::vector<Region> rec = {rkl0};
                const auto hres = recover_hierarchy(
                    sets64, rec, rd_t, BankGroupOptions(), nullptr, nullptr, &flat_nt);
                assert(hres.size() == 1);
                assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 16 &&
                       hres[0].bank_group.banks_per_group == 4);
                assert(hres[0].rank_found && hres[0].ranks == 4 && hres[0].units_per_rank == 4);
                assert(!hres[0].subchannel_found);
                assert(hres[0].channel_found && hres[0].channels == 2);
                assert(rec[0].bank_group_bits == 4 && rec[0].rank_bits == 2 &&
                       rec[0].subchannel_bits == 0 && rec[0].channel_bits == 1);
                assert(rec[0].functions.back() == r_ch0);
                assert(same_gf2_span(
                    std::vector<uint64_t>(rec[0].functions.end() - 2, rec[0].functions.end()),
                    {r_rk0, r_ch0}));
                assert(same_gf2_span(
                    std::vector<uint64_t>(rec[0].functions.end() - 4, rec[0].functions.end()),
                    {r_bg0, r_bg1, r_rk0, r_ch0}));
            }

            // Negative check: pure noise across 64 banks triggers no false slow-set tiers.
            {
                std::vector<std::vector<double>> noise_t(64, std::vector<double>(64, 0.0));
                std::uniform_real_distribution<double> n_dist(-0.5, 0.5);
                for (size_t i = 0; i < 64; ++i)
                    for (size_t j = i + 1; j < 64; ++j)
                        noise_t[i][j] = noise_t[j][i] = 26.4 + n_dist(rng);
                std::vector<Region> rec = {rkl0};
                const auto hres = recover_hierarchy(sets64, rec, noise_t);
                assert(!hres[0].bank_group.found && !hres[0].rank_found &&
                       !hres[0].subchannel_found && !hres[0].channel_found);
            }
        }

        // Dual-channel 4-rank DDR4 (128 banks: 2 Ch x 4 Rk x 4 BG x 4 Banks) without
        // prior channel separation, with two distinct cross-rank levels (within-DIMM vs
        // cross-DIMM turnaround): detect_slow_rank_bg_ch_triple() recovers all 4 tiers.
        {
            const uint64_t f_bg0 = (1ULL << 7) | (1ULL << 14);
            const uint64_t f_bg1 = (1ULL << 15) | (1ULL << 20);
            const uint64_t f_ba0 = (1ULL << 17) | (1ULL << 22);
            const uint64_t f_ba1 = (1ULL << 19) | (1ULL << 24);
            const uint64_t f_rk0 = (1ULL << 16) | (1ULL << 21);
            const uint64_t f_rk1 = (1ULL << 18) | (1ULL << 23);
            const uint64_t f_ch0 = (1ULL << 8) | (1ULL << 9) | (1ULL << 12);

            Region reg128;
            reg128.functions = {f_ba0, f_bg0, f_rk0, f_ch0, f_ba1, f_bg1, f_rk1};
            std::map<uint64_t, std::vector<uint64_t>> by_code;
            std::mt19937_64 rng(0x2C4D128ULL);
            for (size_t iter = 0; iter < 120000 && by_code.size() < 128; ++iter) {
                const uint64_t pa = 0x100000000ULL + ((rng() & 0x3FFFFFFFULL) & ~63ULL);
                const uint64_t c = reg128.color(pa);
                if (by_code[c].size() < 6) by_code[c].push_back(pa);
            }
            assert(by_code.size() == 128);
            BankSets sets128;
            for (auto& kv : by_code) sets128.push_back(kv.second);

            std::vector<std::vector<double>> rd_t(128, std::vector<double>(128, 0.0));
            std::uniform_real_distribution<double> noise(-0.25, 0.25);
            for (size_t i = 0; i < 128; ++i) {
                const uint64_t ai = sets128[i].front();
                const uint64_t chi = parity(ai & f_ch0);
                const uint64_t rki = eval_masks(ai, {f_rk0, f_rk1});
                const uint64_t bgi = eval_masks(ai, {f_bg0, f_bg1});
                for (size_t j = i + 1; j < 128; ++j) {
                    const uint64_t aj = sets128[j].front();
                    const uint64_t chj = parity(aj & f_ch0);
                    const uint64_t rkj = eval_masks(aj, {f_rk0, f_rk1});
                    const uint64_t bgj = eval_masks(aj, {f_bg0, f_bg1});
                    double t = 28.0 + noise(rng);
                    if (chi == chj) {
                        if (rki != rkj) t += ((rki ^ rkj) == 1ULL) ? 14.5 : 18.5;
                        else if (bgi == bgj) t += 19.2;
                        else t += 0.4;
                    }
                    rd_t[i][j] = rd_t[j][i] = t;
                }
            }
            std::vector<Region> rec = {reg128};
            const auto hres = recover_hierarchy(sets128, rec, rd_t);
            assert(hres.size() == 1);
            assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 32 &&
                   hres[0].bank_group.banks_per_group == 4);
            assert(hres[0].rank_found && hres[0].ranks == 8 && hres[0].units_per_rank == 4);
            assert(!hres[0].subchannel_found);
            assert(hres[0].channel_found && hres[0].channels == 2);
            assert(rec[0].functions.back() == f_ch0);
            assert(same_gf2_span(
                std::vector<uint64_t>(rec[0].functions.end() - 3, rec[0].functions.end()),
                {f_rk0, f_rk1, f_ch0}));
        }

        // Rocket Lake dual-channel 1Rx8 Region 1 (32 banks: 2 Ch x 4 BG x 4 Banks) with
        // streaming reads recovering 8 BGs (+19.5 vs +0.3) + BG-level cross-BG channel
        // recovery from: (a) sparse BG-representative R/W channel probe, and (b) dense
        // channel timings with a stronger same-BG tWTR_L/tCCD_L spike (must NOT clobber BG).
        {
            const uint64_t r_bg0 = (1ULL << 6) | (1ULL << 14);
            const uint64_t r_bg1 = (1ULL << 15) | (1ULL << 20) | (1ULL << 27) | (1ULL << 30) | (1ULL << 33);
            const uint64_t r_ch0 = (1ULL << 8) | (1ULL << 9) | (1ULL << 12) | (1ULL << 13) | (1ULL << 18) | (1ULL << 19);
            const uint64_t r_ba0 = (1ULL << 16) | (1ULL << 21) | (1ULL << 25) | (1ULL << 28) | (1ULL << 31) | (1ULL << 34);
            const uint64_t r_ba1 = (1ULL << 17) | (1ULL << 22) | (1ULL << 26) | (1ULL << 29) | (1ULL << 32) | (1ULL << 35);
            const uint64_t r_sel = (1ULL << 18) | (1ULL << 23);

            Region rkl1;
            rkl1.selectors = {Selector{r_sel, 1}};
            rkl1.functions = {r_ba0, r_ba1, r_bg0, r_bg1, r_ch0};
            std::map<uint64_t, std::vector<uint64_t>> by_code;
            std::mt19937_64 rng(0x11701CFULL);
            for (size_t iter = 0; iter < 50000 && by_code.size() < 32; ++iter) {
                uint64_t pa = (0x100000000ULL + ((rng() & 0x3FFFFFFFULL) & ~63ULL));
                if (parity(pa & r_sel) != 1) pa ^= (1ULL << 23);
                const uint64_t c = rkl1.color(pa);
                if (by_code[c].size() < 8) by_code[c].push_back(pa);
            }
            assert(by_code.size() == 32);
            BankSets sets32;
            for (auto& kv : by_code) sets32.push_back(kv.second);

            std::vector<std::vector<double>> rd_t(32, std::vector<double>(32, 0.0));
            std::vector<std::vector<double>> rw_sparse(32, std::vector<double>(32, 0.0));
            std::vector<std::vector<double>> rw_spiked(32, std::vector<double>(32, 0.0));
            std::uniform_real_distribution<double> noise(-0.2, 0.2);

            // Pick 2 representative banks per (ch, bg) for sparse cross-BG R/W probing.
            std::map<uint64_t, std::vector<size_t>> bg_reps;
            for (size_t i = 0; i < 32; ++i) {
                const uint64_t ai = sets32[i].front();
                const uint64_t g = eval_masks(ai, {r_bg0, r_bg1, r_ch0});
                if (bg_reps[g].size() < 2) bg_reps[g].push_back(i);
            }
            std::set<size_t> rep_set;
            for (const auto& kv : bg_reps)
                for (size_t idx : kv.second) rep_set.insert(idx);

            for (size_t i = 0; i < 32; ++i) {
                const uint64_t ai = sets32[i].front();
                const uint64_t chi = parity(ai & r_ch0);
                const uint64_t bgi = eval_masks(ai, {r_bg0, r_bg1});
                for (size_t j = i + 1; j < 32; ++j) {
                    const uint64_t aj = sets32[j].front();
                    const uint64_t chj = parity(aj & r_ch0);
                    const uint64_t bgj = eval_masks(aj, {r_bg0, r_bg1});
                    const bool same_bg = (chi == chj && bgi == bgj);
                    rd_t[i][j] = rd_t[j][i] = 26.4 + (same_bg ? 19.5 : (chi == chj ? 0.3 : 0.0)) + noise(rng);
                    if (!same_bg && rep_set.count(i) && rep_set.count(j)) {
                        rw_sparse[i][j] = rw_sparse[j][i] = 27.0 + (chi == chj ? 12.0 : 0.0) + noise(rng);
                    }
                    rw_spiked[i][j] = rw_spiked[j][i] =
                        27.0 + (same_bg ? 26.0 : (chi == chj ? 9.0 : 0.0)) + noise(rng);
                }
            }

            for (const auto* ch_mat : {&rw_sparse, &rw_spiked}) {
                std::vector<Region> rec = {rkl1};
                const auto hres = recover_hierarchy(
                    sets32, rec, rd_t, BankGroupOptions(), nullptr, nullptr, ch_mat);
                assert(hres.size() == 1);
                assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 8 &&
                       hres[0].bank_group.banks_per_group == 4);
                assert(!hres[0].rank_found && !hres[0].subchannel_found);
                assert(hres[0].channel_found && hres[0].channels == 2);
                assert(rec[0].bank_group_bits == 3 && rec[0].channel_bits == 1);
                assert(rec[0].functions.back() == r_ch0);
                assert(same_gf2_span(
                    std::vector<uint64_t>(rec[0].functions.end() - 3, rec[0].functions.end()),
                    {r_bg0, r_bg1, r_ch0}));
            }

            // Single-channel 1R 4-BG negative check: flat R/W channel matrix must not
            // invent a false channel split via the BG-level fallback.
            {
                Region sc1r;
                sc1r.functions = {r_ba0, r_ba1, r_bg0, r_bg1};
                std::map<uint64_t, std::vector<uint64_t>> by_c16;
                for (size_t iter = 0; iter < 20000 && by_c16.size() < 16; ++iter) {
                    const uint64_t pa = 0x100000000ULL + ((rng() & 0x3FFFFFFFULL) & ~63ULL);
                    const uint64_t c = sc1r.color(pa);
                    if (by_c16[c].size() < 8) by_c16[c].push_back(pa);
                }
                assert(by_c16.size() == 16);
                BankSets sets16;
                for (auto& kv : by_c16) sets16.push_back(kv.second);
                std::vector<std::vector<double>> rd16(16, std::vector<double>(16, 0.0));
                std::vector<std::vector<double>> rw16(16, std::vector<double>(16, 0.0));
                for (size_t i = 0; i < 16; ++i) {
                    const uint64_t bgi = eval_masks(sets16[i].front(), {r_bg0, r_bg1});
                    for (size_t j = i + 1; j < 16; ++j) {
                        const uint64_t bgj = eval_masks(sets16[j].front(), {r_bg0, r_bg1});
                        rd16[i][j] = rd16[j][i] = 26.4 + (bgi == bgj ? 18.0 : 0.0) + noise(rng);
                        if (bgi != bgj) rw16[i][j] = rw16[j][i] = 320.0 + noise(rng);
                    }
                }
                std::vector<Region> rec = {sc1r};
                const auto hres = recover_hierarchy(
                    sets16, rec, rd16, BankGroupOptions(), nullptr, nullptr, &rw16);
                assert(hres.size() == 1);
                assert(hres[0].bank_group.found && hres[0].bank_group.bank_groups == 4 &&
                       hres[0].bank_group.banks_per_group == 4);
                assert(!hres[0].channel_found && !hres[0].rank_found && !hres[0].subchannel_found);

                // Even if one BG XOR diff (n=2 BG pairs) has an elevated BG-pair median
                // from non-uniform per-bank R/W contention jitter (so bank-level L3(ch-bw)
                // sees no closed coset, as on single-channel 1R 16-bank DDR4), L3(ch-bg)
                // must NOT accept a trivially closed k=2 channel split.
                auto rw16_spiked = rw16;
                const double bank_grad[4] = {16.0, 10.0, 10.0, 1.0};
                for (size_t i = 0; i < 16; ++i) {
                    const uint64_t bgi = eval_masks(sets16[i].front(), {r_bg0, r_bg1});
                    const uint64_t bai = eval_masks(sets16[i].front(), {r_ba0, r_ba1});
                    for (size_t j = i + 1; j < 16; ++j) {
                        const uint64_t bgj = eval_masks(sets16[j].front(), {r_bg0, r_bg1});
                        const uint64_t baj = eval_masks(sets16[j].front(), {r_ba0, r_ba1});
                        if ((bgi ^ bgj) == 1) {
                            rw16_spiked[i][j] = rw16_spiked[j][i] += bank_grad[bai ^ baj];
                        }
                    }
                }
                std::vector<Region> rec_sp = {sc1r};
                const auto hres_sp = recover_hierarchy(
                    sets16, rec_sp, rd16, BankGroupOptions(), nullptr, nullptr, &rw16_spiked);
                assert(hres_sp.size() == 1 && hres_sp[0].bank_group.found &&
                       hres_sp[0].bank_group.bank_groups == 4);
                assert(!hres_sp[0].channel_found && !hres_sp[0].rank_found &&
                       !hres_sp[0].subchannel_found);
            }
        }
    }

    // Memory type & expected bank count auto-detection tests.
    {
        auto push_le16 = [](std::vector<uint8_t>& b, uint16_t v) {
            b.push_back(static_cast<uint8_t>(v & 0xFFu));
            b.push_back(static_cast<uint8_t>((v >> 8) & 0xFFu));
        };
        auto push_le32 = [](std::vector<uint8_t>& b, uint32_t v) {
            for (int i = 0; i < 4; ++i) b.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFFu));
        };
        auto push_le64 = [](std::vector<uint8_t>& b, uint64_t v) {
            for (int i = 0; i < 8; ++i) b.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFFu));
        };
        auto append_type16 = [&](std::vector<uint8_t>& tbl, uint16_t handle, uint8_t use) {
            tbl.push_back(16);
            tbl.push_back(23);
            push_le16(tbl, handle);
            tbl.push_back(0x03); // Location: System Board
            tbl.push_back(use);  // Use: 0x03 = System Memory
            for (int i = 6; i < 23; ++i) tbl.push_back(0);
            tbl.push_back(0);
            tbl.push_back(0);
        };
        auto append_type17 = [&](std::vector<uint8_t>& tbl, uint16_t handle, uint16_t array_handle,
                                 uint16_t total_w, uint16_t data_w, uint64_t size_mib,
                                 uint8_t mem_type, uint8_t ranks,
                                 const std::string& locator, const std::string& part,
                                 uint64_t vol_size = UINT64_MAX, uint64_t nv_size = UINT64_MAX,
                                 uint8_t mem_tech = 0) {
            const bool extended_hdr = (vol_size != UINT64_MAX || nv_size != UINT64_MAX || mem_tech != 0);
            const uint8_t slen = extended_hdr ? 0x44 : 0x28;
            const size_t start = tbl.size();
            tbl.resize(start + slen, 0);
            tbl[start + 0] = 17;
            tbl[start + 1] = slen;
            tbl[start + 2] = static_cast<uint8_t>(handle & 0xFFu);
            tbl[start + 3] = static_cast<uint8_t>(handle >> 8);
            tbl[start + 4] = static_cast<uint8_t>(array_handle & 0xFFu);
            tbl[start + 5] = static_cast<uint8_t>(array_handle >> 8);
            tbl[start + 8] = static_cast<uint8_t>(total_w & 0xFFu);
            tbl[start + 9] = static_cast<uint8_t>(total_w >> 8);
            tbl[start + 10] = static_cast<uint8_t>(data_w & 0xFFu);
            tbl[start + 11] = static_cast<uint8_t>(data_w >> 8);
            if (size_mib >= 0x7FFFULL) {
                tbl[start + 12] = 0xFF;
                tbl[start + 13] = 0x7F;
                tbl[start + 0x1C] = static_cast<uint8_t>(size_mib & 0xFFu);
                tbl[start + 0x1D] = static_cast<uint8_t>((size_mib >> 8) & 0xFFu);
                tbl[start + 0x1E] = static_cast<uint8_t>((size_mib >> 16) & 0xFFu);
                tbl[start + 0x1F] = static_cast<uint8_t>((size_mib >> 24) & 0xFFu);
            } else {
                tbl[start + 12] = static_cast<uint8_t>(size_mib & 0xFFu);
                tbl[start + 13] = static_cast<uint8_t>(size_mib >> 8);
            }
            tbl[start + 0x0E] = 0x09; // DIMM
            tbl[start + 0x12] = mem_type;
            tbl[start + 0x1B] = ranks & 0x0Fu;
            if (extended_hdr) {
                tbl[start + 0x28] = mem_tech;
                // SMBIOS 3.2+ Type 17: 0x34 = Non-volatile Size, 0x3C = Volatile Size.
                for (int i = 0; i < 8; ++i) {
                    tbl[start + 0x34 + i] = static_cast<uint8_t>((nv_size >> (8 * i)) & 0xFFu);
                    tbl[start + 0x3C + i] = static_cast<uint8_t>((vol_size >> (8 * i)) & 0xFFu);
                }
            }
            uint8_t next_str = 1;
            std::vector<std::string> strs;
            if (!locator.empty()) { tbl[start + 0x10] = next_str++; strs.push_back(locator); }
            if (!part.empty()) { tbl[start + 0x1A] = next_str++; strs.push_back(part); }
            if (strs.empty()) {
                tbl.push_back(0);
                tbl.push_back(0);
            } else {
                for (size_t i = 0; i < strs.size(); ++i) {
                    tbl.insert(tbl.end(), strs[i].begin(), strs[i].end());
                    tbl.push_back(0);
                }
                tbl.push_back(0);
            }
        };
        auto append_type127 = [&](std::vector<uint8_t>& tbl) {
            tbl.push_back(127);
            tbl.push_back(4);
            push_le16(tbl, 0xFEFF);
            tbl.push_back(0);
            tbl.push_back(0);
        };
        (void)push_le32;
        (void)push_le64;

        // 1. 2x 16 GiB 1R DDR4 + 2 empty slots (matches log.txt -> 32 exact banks).
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x003A, 0x03);
            append_type17(dmi, 0x003B, 0x003A, 64, 64, 16384, 0x1A, 1, "ChannelA-DIMM0", "CP16G4DFRA32A.C8FF");
            append_type17(dmi, 0x003C, 0x003A, 0xFFFF, 0xFFFF, 0, 0x02, 0, "ChannelA-DIMM1", "");
            append_type17(dmi, 0x003D, 0x003A, 64, 64, 16384, 0x1A, 1, "ChannelB-DIMM0", "CP16G4DFRA32A.C8FF");
            append_type17(dmi, 0x003E, 0x003A, 0xFFFF, 0xFFFF, 0, 0x02, 0, "ChannelB-DIMM1", "");
            append_type127(dmi);

            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR4);
            assert(info.devices.size() == 2);
            assert(info.total_banks == 32);
            assert(info.exact);
            assert(format_memory_summary(info).find("DDR4") != std::string::npos);
            assert(format_memory_summary(info).find("32 expected banks") != std::string::npos);
        }

        // 2. Asymmetric DDR4 (16 GiB 1R + 32 GiB 2R via Extended Size 0x7FFF) + ignored Video RAM & Optane.
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03); // System Memory
            append_type16(dmi, 0x0020, 0x05); // Video Memory (must ignore)
            append_type17(dmi, 0x0011, 0x0010, 72, 64, 16384, 0x1A, 1, "DIMM_A1", "");
            append_type17(dmi, 0x0012, 0x0010, 72, 64, 32768, 0x1A, 2, "DIMM_B1", "");
            append_type17(dmi, 0x0013, 0x0010, 72, 64, 131072, 0x1A, 2, "PMEM_0", "", 0, 131072ULL << 20);
            append_type17(dmi, 0x0021, 0x0020, 64, 64, 8192, 0x1A, 1, "VRAM_0", "");
            append_type127(dmi);

            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR4);
            assert(info.devices.size() == 2);
            assert(info.devices[1].size_mib == 32768);
            assert(info.total_banks == 48); // 16 + 32
        }

        // 3. DDR4 8 GiB 1Rx16 SODIMM recognized via part number hint -> 8 banks/DIMM.
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 8192, 0x1A, 0, "SODIMM0", "OEM-8GB-1Rx16-3200");
            append_type127(dmi);

            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR4);
            assert(info.devices.size() == 1);
            assert(info.devices[0].ranks == 1);
            assert(info.devices[0].device_width == 16);
            assert(info.total_banks == 8);
            assert(info.exact);
        }

        // 4. DDR5 configurations: 2x16GB 1R (128), 2x32GB 2R (256), 2x8GB 1R (64), split 32-bit entries (128).
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 16384, 0x22, 1, "DIMM_A1", "");
            append_type17(dmi, 0x0012, 0x0010, 64, 64, 16384, 0x22, 1, "DIMM_B1", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR5 && info.total_banks == 128);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 80, 64, 32768, 0x22, 2, "DIMM_A1", "",
                          32768ULL << 20, 0);
            append_type17(dmi, 0x0012, 0x0010, 80, 64, 32768, 0x22, 2, "DIMM_B1", "",
                          32768ULL << 20, 0);
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR5 && info.devices.size() == 2 &&
                   info.total_banks == 256);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 8192, 0x22, 1, "SODIMM_A", "");
            append_type17(dmi, 0x0012, 0x0010, 64, 64, 8192, 0x22, 1, "SODIMM_B", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR5 && info.total_banks == 64 && info.exact);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            for (int i = 0; i < 4; ++i) {
                append_type17(dmi, static_cast<uint16_t>(0x11 + i), 0x0010, 32, 32, 8192, 0x22, 1,
                              "SUBCH_" + std::to_string(i), "");
            }
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR5 && info.total_banks == 128);
        }

        // 5. LPDDR5 (Jetson Orin Nano 128-bit -> 128 banks), LPDDR4 (64-bit -> 32 banks),
        //    and LPDDR3 (2x 4 GiB 2R 64-bit lockstep BL8 -> 32 banks; 128-bit 2R -> 32; 32-bit 1R -> 8).
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 128, 128, 8192, 0x23, 1, "LPDDR5-0", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::LPDDR5 && info.total_banks == 128 && info.exact);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 4096, 0x1E, 1, "LPDDR4-0", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::LPDDR4 && info.total_banks == 32 && info.exact);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 4096, 0x1D, 2, "ChannelA-DIMM0", "");
            append_type17(dmi, 0x0012, 0x0010, 64, 64, 4096, 0x1D, 2, "ChannelB-DIMM0", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::LPDDR3 && info.total_banks == 32 && info.exact);
            assert(info.devices.size() == 2 && info.devices[0].subchannels == 1 && info.devices[1].subchannels == 1);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 128, 128, 8192, 0x1D, 2, "LPDDR3-ALL", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::LPDDR3 && info.total_banks == 32 && info.exact);
            assert(info.devices.size() == 1 && info.devices[0].subchannels == 2);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 32, 32, 2048, 0x1D, 1, "LPDDR3-32B", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::LPDDR3 && info.total_banks == 8 && info.exact);
            assert(info.devices.size() == 1 && info.devices[0].subchannels == 1);
        }
        // 5b. HBM3 (SMBIOS Type 17 code 0x24) is recognized rather than skipped as non-volatile,
        //     and explicit Memory Technology = DRAM (0x03) guards against buggy BIOSes swapping 0x34/0x3C.
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 1024, 1024, 65536, 0x24, 1, "HBM3-0", "");
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::HBM3 && info.devices.size() == 1 && info.total_banks == 0);
        }
        {
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 32768, 0x22, 2, "DIMM_BUGGY_BIOS", "",
                          0, 32768ULL << 20, 0x03); // DRAM tech with swapped 0x34/0x3C -> kept
            append_type17(dmi, 0x0012, 0x0010, 72, 64, 131072, 0x1A, 2, "OPTANE_0", "",
                          0, 131072ULL << 20, 0x07); // Intel Optane PMEM -> skipped
            append_type127(dmi);
            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR5 && info.devices.size() == 1 &&
                   info.total_banks == 128);
        }

        // 6. SPD EEPROM parsing (DDR5 1Rx8, DDR5 1Rx16, DDR5 asym, DDR5 3DS, DDR4 1Rx16, DDR3 2Rx8).
        {
            std::vector<uint8_t> spd5(560, 0);
            spd5[2] = 0x12; // DDR5
            spd5[4] = 0x04; // 16Gb monolithic
            spd5[6] = 1 << 5; // x8
            spd5[7] = (3 << 5) | 2; // 8 BGs x 4 banks = 32
            spd5[234] = 0 << 3; // 1R symmetrical
            spd5[235] = (1 << 5) | 2; // 2 subchannels x 32-bit
            MemoryDeviceInfo dev;
            assert(parse_spd_eeprom(spd5.data(), spd5.size(), "0-0050", dev));
            assert(dev.type == MemoryType::DDR5 && dev.size_mib == 16384 &&
                   dev.expected_banks == 64 && dev.bank_count_exact);

            // Switch to 1Rx16 (4 BGs x 4 banks = 16 -> 32 banks total, 8 GiB).
            spd5[6] = 2 << 5; // x16
            spd5[7] = (2 << 5) | 2; // 4 BGs x 4 banks = 16
            assert(parse_spd_eeprom(spd5.data(), spd5.size(), "0-0050", dev));
            assert(dev.size_mib == 8192 && dev.expected_banks == 32 && dev.device_width == 16);

            // Asymmetrical 2R DDR5: rank0=32 banks/subch, rank1=16 banks/subch -> 2*(32+16)=96.
            spd5[6] = 1 << 5;
            spd5[7] = (3 << 5) | 2;
            spd5[8] = 0x04;
            spd5[10] = 2 << 5;
            spd5[11] = (2 << 5) | 2;
            spd5[234] = (1 << 6) | (1 << 3); // asym, 2R
            assert(parse_spd_eeprom(spd5.data(), spd5.size(), "0-0050", dev));
            assert(dev.expected_banks == 96);

            // 2H 3DS 2R DDR5: 2 subch * 2R * 2H * 32 = 256 banks.
            spd5[4] = (2 << 5) | 0x04; // 2H 3DS, 16Gb
            spd5[234] = (1 << 3); // symmetrical, 2R
            assert(parse_spd_eeprom(spd5.data(), spd5.size(), "0-0050", dev));
            assert(dev.logical_ranks_per_pkg == 2 && dev.expected_banks == 256);

            // DDR4 8 GiB 1Rx16 (2 BGs x 4 banks = 8 banks).
            std::vector<uint8_t> spd4(360, 0);
            spd4[2] = 0x0C; // DDR4
            spd4[4] = (1 << 6) | (0 << 4) | 6; // 2 BGs, 4 banks/BG, 16Gb die
            spd4[12] = (0 << 3) | 2; // 1R, x16
            spd4[13] = 3; // 64-bit
            assert(parse_spd_eeprom(spd4.data(), spd4.size(), "0-0050", dev));
            assert(dev.type == MemoryType::DDR4 && dev.size_mib == 8192 &&
                   dev.expected_banks == 8 && dev.bank_count_exact);

            // DDR3 8 GiB 2Rx8 (8 banks/rank -> 16 banks).
            std::vector<uint8_t> spd3(256, 0);
            spd3[2] = 0x0B; // DDR3
            spd3[4] = (0 << 4) | 4; // 8 banks, 4Gb die
            spd3[7] = (1 << 3) | 1; // 2R, x8
            spd3[8] = 3; // 64-bit
            assert(parse_spd_eeprom(spd3.data(), spd3.size(), "0-0050", dev));
            assert(dev.type == MemoryType::DDR3 && dev.size_mib == 8192 &&
                   dev.expected_banks == 16 && dev.bank_count_exact);
        }

        // 7. End-to-end filesystem source arbitration: SMBIOS+EDAC x16 enrichment & SPD precedence.
        {
            char tmpl[] = "/tmp/drama_memtest_XXXXXX";
            char* tmpdir = mkdtemp(tmpl);
            assert(tmpdir != nullptr);
            const std::string root(tmpdir);
            auto mkd = [](const std::string& p) { assert(mkdir(p.c_str(), 0700) == 0); };
            auto write_bin = [](const std::string& p, const std::vector<uint8_t>& b) {
                std::ofstream f(p.c_str(), std::ios::binary);
                assert(f.good());
                f.write(reinterpret_cast<const char*>(b.data()), static_cast<std::streamsize>(b.size()));
            };
            auto write_txt = [](const std::string& p, const std::string& s) {
                std::ofstream f(p.c_str());
                assert(f.good());
                f << s;
            };

            // SMBIOS reports 2x 8 GiB 1R DDR4 (unknown width -> assumed 32 banks).
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0010, 0x03);
            append_type17(dmi, 0x0011, 0x0010, 64, 64, 8192, 0x1A, 1, "DIMM0", "");
            append_type17(dmi, 0x0012, 0x0010, 64, 64, 8192, 0x1A, 1, "DIMM1", "");
            append_type127(dmi);
            write_bin(root + "/DMI", dmi);

            // EDAC reveals both DIMMs are x16 -> SMBIOS+EDAC should refine to 16 exact banks!
            mkd(root + "/edac");
            mkd(root + "/edac/mc0");
            mkd(root + "/edac/mc0/dimm0");
            mkd(root + "/edac/mc0/dimm1");
            write_txt(root + "/edac/mc0/dimm0/size", "8192\n");
            write_txt(root + "/edac/mc0/dimm0/dimm_mem_type", "Unbuffered-DDR4\n");
            write_txt(root + "/edac/mc0/dimm0/dimm_dev_type", "x16\n");
            write_txt(root + "/edac/mc0/dimm1/size", "8192\n");
            write_txt(root + "/edac/mc0/dimm1/dimm_mem_type", "Unbuffered-DDR4\n");
            write_txt(root + "/edac/mc0/dimm1/dimm_dev_type", "x16\n");

            MemoryDetectPaths paths;
            paths.smbios_dmi_path = root + "/DMI";
            paths.spd_driver_dirs = {root + "/spd"};
            paths.edac_mc_dir = root + "/edac";

            const auto enriched = detect_system_memory(paths);
            assert(enriched.source == "SMBIOS+EDAC");
            assert(enriched.memory_type == MemoryType::DDR4);
            assert(enriched.total_banks == 16);
            assert(enriched.exact);

            // Partial SPD (only 1 of 2 DIMMs) must NOT drop the 2nd DIMM.
            mkd(root + "/spd");
            mkd(root + "/spd/0-0050");
            std::vector<uint8_t> spd4(360, 0);
            spd4[2] = 0x0C;
            spd4[4] = (1 << 6) | 6; // x16, 8 banks
            spd4[12] = 2; // 1Rx16
            spd4[13] = 3; // 64-bit
            write_bin(root + "/spd/0-0050/eeprom", spd4);

            const auto partial = detect_system_memory(paths);
            assert(partial.source == "SMBIOS+EDAC");
            assert(partial.total_banks == 16);
            assert(!partial.warnings.empty());

            // Full SPD (2 of 2 DIMMs) takes precedence with source == "SPD".
            mkd(root + "/spd/0-0052");
            write_bin(root + "/spd/0-0052/eeprom", spd4);
            const auto full_spd = detect_system_memory(paths);
            assert(full_spd.source == "SPD");
            assert(full_spd.total_banks == 16);
            assert(full_spd.exact);

            // EDAC-only fallback when DMI & SPD are absent.
            paths.smbios_dmi_path = root + "/missing_DMI";
            paths.spd_driver_dirs = {root + "/missing_spd"};
            const auto edac_only = detect_system_memory(paths);
            assert(edac_only.source == "EDAC");
            assert(edac_only.memory_type == MemoryType::DDR4);
            assert(edac_only.total_banks == 16);

            // Clean up temp tree.
            std::remove((root + "/spd/0-0050/eeprom").c_str());
            std::remove((root + "/spd/0-0052/eeprom").c_str());
            rmdir((root + "/spd/0-0050").c_str());
            rmdir((root + "/spd/0-0052").c_str());
            rmdir((root + "/spd").c_str());
            std::remove((root + "/edac/mc0/dimm0/size").c_str());
            std::remove((root + "/edac/mc0/dimm0/dimm_mem_type").c_str());
            std::remove((root + "/edac/mc0/dimm0/dimm_dev_type").c_str());
            std::remove((root + "/edac/mc0/dimm1/size").c_str());
            std::remove((root + "/edac/mc0/dimm1/dimm_mem_type").c_str());
            std::remove((root + "/edac/mc0/dimm1/dimm_dev_type").c_str());
            rmdir((root + "/edac/mc0/dimm0").c_str());
            rmdir((root + "/edac/mc0/dimm1").c_str());
            rmdir((root + "/edac/mc0").c_str());
            rmdir((root + "/edac").c_str());
            std::remove((root + "/DMI").c_str());
            rmdir(root.c_str());
        }

        // 8. DDR3 SMBIOS 2.4 unknown-rank capacity heuristic, hex-encoded ASCII part
        //    number decoding, and legacy `eeprom` SPD driver default path.
        {
            // Default SPD paths include legacy DDR3 `eeprom` driver.
            const MemoryDetectPaths default_paths;
            assert(std::find(default_paths.spd_driver_dirs.begin(),
                             default_paths.spd_driver_dirs.end(),
                             "/sys/bus/i2c/drivers/eeprom") !=
                   default_paths.spd_driver_dirs.end());

            // 8A: 2x 8 GiB DDR3 with SMBIOS 2.4 (27-byte Type 17, no rank byte,
            //     unknown widths, hex-encoded Hynix part number) -> 32 banks (estimated 2R).
            std::vector<uint8_t> dmi;
            append_type16(dmi, 0x0028, 0x03);
            auto append_smbios24_ddr3 = [&](uint16_t handle, uint16_t size_mib,
                                            const std::string& locator, const std::string& part) {
                const uint8_t slen = 0x1B; // 27 bytes (SMBIOS 2.4: stops before Attributes@0x1B)
                const size_t start = dmi.size();
                dmi.resize(start + slen, 0);
                dmi[start + 0] = 17;
                dmi[start + 1] = slen;
                dmi[start + 2] = static_cast<uint8_t>(handle & 0xFFu);
                dmi[start + 3] = static_cast<uint8_t>(handle >> 8);
                dmi[start + 4] = 0x28;
                dmi[start + 5] = 0x00;
                dmi[start + 8] = 0xFF; dmi[start + 9] = 0xFF;   // Total Width: Unknown
                dmi[start + 10] = 0xFF; dmi[start + 11] = 0xFF; // Data Width: Unknown
                dmi[start + 12] = static_cast<uint8_t>(size_mib & 0xFFu);
                dmi[start + 13] = static_cast<uint8_t>(size_mib >> 8);
                dmi[start + 0x0E] = 0x0D; // SODIMM
                dmi[start + 0x12] = 0x18; // DDR3
                dmi[start + 0x10] = 1;
                dmi[start + 0x1A] = 2;
                dmi.insert(dmi.end(), locator.begin(), locator.end());
                dmi.push_back(0);
                dmi.insert(dmi.end(), part.begin(), part.end());
                dmi.push_back(0);
                dmi.push_back(0);
            };
            append_smbios24_ddr3(0x002A, 8192, "DIMM0", "0x484D5434314753364D465238432D50422020");
            append_smbios24_ddr3(0x002C, 8192, "DIMM0", "0x484D5434314753364D465238432D50422020");
            append_type127(dmi);

            const auto info = parse_smbios_dmi_table(dmi.data(), dmi.size());
            assert(info.memory_type == MemoryType::DDR3);
            assert(info.devices.size() == 2);
            assert(info.total_banks == 32);
            assert(!info.exact);
            assert(info.warnings.size() == 2);
            assert(info.warnings[0].find("2R") != std::string::npos);

            // 8B: 2x 4 GiB DDR3 with unknown rank still assumes 1R (16 banks, estimated).
            std::vector<uint8_t> dmi4;
            append_type16(dmi4, 0x0028, 0x03);
            append_type17(dmi4, 0x002A, 0x0028, 64, 64, 4096, 0x18, 0, "DIMM0", "");
            append_type17(dmi4, 0x002C, 0x0028, 64, 64, 4096, 0x18, 0, "DIMM1", "");
            append_type127(dmi4);
            const auto info4 = parse_smbios_dmi_table(dmi4.data(), dmi4.size());
            assert(info4.memory_type == MemoryType::DDR3 && info4.total_banks == 16 && !info4.exact);

            // 8C: 1x 32 GiB DDR3 with unknown rank assumes 4R (32 banks, estimated).
            std::vector<uint8_t> dmi32;
            append_type16(dmi32, 0x0028, 0x03);
            append_type17(dmi32, 0x002A, 0x0028, 72, 64, 32768, 0x18, 0, "DIMM0", "");
            append_type127(dmi32);
            const auto info32 = parse_smbios_dmi_table(dmi32.data(), dmi32.size());
            assert(info32.memory_type == MemoryType::DDR3 && info32.total_banks == 32 && !info32.exact);

            // 8D: Hex-encoded ASCII part number containing "2Rx8" ("OEM-2Rx8") yields exact 2R.
            std::vector<uint8_t> dmi_hex;
            append_type16(dmi_hex, 0x0028, 0x03);
            append_type17(dmi_hex, 0x002A, 0x0028, 64, 64, 4096, 0x18, 0, "DIMM0", "0x4F454D2D32527838");
            append_type127(dmi_hex);
            const auto info_hex = parse_smbios_dmi_table(dmi_hex.data(), dmi_hex.size());
            assert(info_hex.memory_type == MemoryType::DDR3 && info_hex.devices.size() == 1);
            assert(info_hex.devices[0].ranks == 2 && info_hex.devices[0].device_width == 8);
            assert(info_hex.total_banks == 16 && info_hex.exact);
        }
    }

    // Timing-based pilot bank-count estimation tests (find_gap_threshold,
    // snap_bank_count, estimate_banks_from_probes).
    {
        // 1. Valley-centered gap threshold on Orin-Nano and TX2-like histograms:
        //    must place th at the midpoint of the empty valley (not flush on the
        //    peak's left edge), trim stray right-tail interrupt spikes, and keep
        //    sparse minority-rank peaks unclipped.
        {
            std::vector<size_t> hist(600, 0);
            for (int b = 250; b <= 263; ++b) hist[b] = 400;
            hist[267] = 4; hist[268] = 32; hist[269] = 48; hist[270] = 42; hist[271] = 19;
            hist[289] = 7; hist[290] = 27; hist[291] = 12; hist[292] = 5;
            assert(find_gap_threshold(hist.data(), 250, 292) == 280);

            // Single stray interrupt spike far to the right must be trimmed, not mask the bank peak.
            hist[512] = 1;
            assert(find_gap_threshold(hist.data(), 250, 512) == 280);

            // TX2 sparse minority-rank peak (10 hits at 183..187, bulk 153..160):
            // valley [161..182] -> midpoint 172 (captures all 10 hits without clipping 183..185).
            std::vector<size_t> tx2_sparse(300, 0);
            for (int b = 153; b <= 160; ++b) tx2_sparse[b] = 280;
            tx2_sparse[183] = 1; tx2_sparse[184] = 2; tx2_sparse[185] = 4;
            tx2_sparse[186] = 2; tx2_sparse[187] = 1;
            assert(find_gap_threshold(tx2_sparse.data(), 153, 187) == 172);

            // Too-sparse Orin peak ([1,1,1,1] at 289..292) still centers in [272..288],
            // never dropping down into the same-BG lobe (267..271).
            std::vector<size_t> sparse(400, 0);
            for (int b = 250; b <= 260; ++b) sparse[b] = 40;
            sparse[268] = 5; sparse[269] = 6; sparse[270] = 4;
            sparse[289] = 1; sparse[290] = 1; sparse[291] = 1; sparse[292] = 1;
            const int sth = find_gap_threshold(sparse.data(), 250, 292);
            assert(sth > 271 && sth <= 289);
        }

        // 2. Canonical snapping tiers (2^k, 3*2^k; 5*2^k only when allow_five is true)
        //    and ambiguous midpoint detection.
        {
            bool snapped = false;
            assert(snap_bank_count(122.0, &snapped) == 128 && snapped);
            assert(snap_bank_count(135.0, &snapped) == 128 && snapped);
            assert(snap_bank_count(248.0, &snapped) == 256 && snapped);
            assert(snap_bank_count(62.5, &snapped) == 64 && snapped);
            assert(snap_bank_count(93.0, &snapped) == 96 && snapped);
            assert(snap_bank_count(47.0, &snapped) == 48 && snapped);
            assert(snap_bank_count(24.8, &snapped) == 24 && snapped);
            assert(snap_bank_count(161.0, &snapped, true) == 160 && snapped);
            // Midpoint between 96 and 128 (~109) stays unsnapped so Stage 3 refines it.
            assert(snap_bank_count(109.0, &snapped) == 108 && !snapped);
            // Symmetric mode must NOT snap 79.7->80 or 625->640 (5*2^k).
            assert(snap_bank_count(79.7, &snapped, false) == 80 && !snapped);
            assert(snap_bank_count(600.0, &snapped, false) == 600 && !snapped);
            assert(snap_bank_count(625.0, &snapped, false) == 624 && !snapped);
        }

        // 3. Uniform systems (Orin Nano 128, AGX Orin 256, 3-ch 48, 16-bank).
        {
            const std::vector<BankProbeSample> orin = {
                {8192, 62}, {8192, 66}, {8192, 60}, {8192, 68}, {8192, 63}, {8192, 65}
            };
            const auto est = estimate_banks_from_probes(orin);
            assert(est.estimated_banks == 128 && est.snapped && !est.asymmetric &&
                   !est.dropped_outlier && est.used_samples == 6);

            const std::vector<BankProbeSample> agx = {
                {16384, 65}, {16384, 61}, {16384, 67}, {16384, 63}, {16384, 64}, {16384, 62}
            };
            const auto est_agx = estimate_banks_from_probes(agx);
            assert(est_agx.estimated_banks == 256 && est_agx.snapped && !est_agx.asymmetric);

            const std::vector<BankProbeSample> three_ch = {
                {4096, 86}, {4096, 83}, {4096, 88}, {4096, 84}, {4096, 85}, {4096, 87}
            };
            const auto est_48 = estimate_banks_from_probes(three_ch);
            assert(est_48.estimated_banks == 48 && est_48.snapped && !est_48.asymmetric);
        }

        // 4. Single outlier probe (e.g. merged same-BG on 1 of 6 bases) is dropped via LOO chi2
        //    and flags dropped_outlier so live Stage 3 can confirm glitch vs minority region.
        {
            const std::vector<BankProbeSample> with_glitch = {
                {8192, 63}, {8192, 65}, {8192, 62}, {8192, 256}, {8192, 66}, {8192, 64}
            };
            const auto est = estimate_banks_from_probes(with_glitch);
            assert(est.estimated_banks == 128 && est.snapped && !est.asymmetric &&
                   est.dropped_outlier && est.used_samples == 5);
        }

        // 5. Asymmetric 24-bank (16 banks @ 1/32 + 8 banks @ 1/16), 160-bank
        //    (128 banks @ 1/256 + 32 banks @ 1/64), and unequal 2-region 512-bank
        //    (37/63 split across 12 PA strata -> 4 @ ~696 + 8 @ ~405, and 25/75 -> 3 @ ~1024 + 9 @ ~341).
        {
            const std::vector<BankProbeSample> asym24 = {
                {2048, 64}, {2048, 128}, {2048, 63}, {2048, 127},
                {2048, 65}, {2048, 129}, {2048, 64}, {2048, 128}
            };
            const auto est24 = estimate_banks_from_probes(asym24);
            assert(est24.asymmetric && est24.estimated_banks == 24 && est24.snapped);

            const std::vector<BankProbeSample> asym160 = {
                {8192, 32}, {8192, 128}, {8192, 31}, {8192, 127},
                {8192, 33}, {8192, 129}, {8192, 32}, {8192, 128}
            };
            const auto est160 = estimate_banks_from_probes(asym160);
            assert(est160.asymmetric && est160.estimated_banks == 160 && est160.snapped);

            // Unequal 2-region 512-bank (37/63 split across 12 PA strata: 4 in R0, 8 in R1).
            const std::vector<BankProbeSample> agx_37_63 = {
                {32768, 47}, {32768, 46}, {32768, 48}, {32768, 47},
                {32768, 81}, {32768, 80}, {32768, 82}, {32768, 79},
                {32768, 81}, {32768, 80}, {32768, 82}, {32768, 81}
            };
            const auto est512_a = estimate_banks_from_probes(agx_37_63);
            assert(est512_a.asymmetric && est512_a.estimated_banks == 512 && est512_a.snapped);

            // Unequal 2-region 512-bank (25/75 split across 12 PA strata: 3 in R0, 9 in R1).
            const std::vector<BankProbeSample> agx_25_75 = {
                {32768, 32}, {32768, 31}, {32768, 33},
                {32768, 96}, {32768, 95}, {32768, 97}, {32768, 94}, {32768, 96},
                {32768, 95}, {32768, 97}, {32768, 96}, {32768, 95}
            };
            const auto est512_b = estimate_banks_from_probes(agx_25_75);
            assert(est512_b.asymmetric && est512_b.estimated_banks == 512 && est512_b.snapped);

            // Single low-hit-rate minority-rank probe (e.g. 92/8 split on 64-bank TX2
            // across 12 PA strata: 11 in R0 @ ~66/2300, 1 in R1 @ ~6/2300) must NOT be
            // dropped by LOO; keeping it yields ~64 instead of collapsing to ~35.
            const std::vector<BankProbeSample> tx2_92_8 = {
                {2300, 66}, {2300, 65}, {2300, 67}, {2300, 66}, {2300, 64}, {2300, 68},
                {2300, 65}, {2300, 67}, {2300, 66}, {2300, 65}, {2300, 67}, {2300, 6}
            };
            const auto est_tx2_92_8 = estimate_banks_from_probes(tx2_92_8);
            assert(est_tx2_92_8.asymmetric && !est_tx2_92_8.dropped_outlier &&
                   est_tx2_92_8.estimated_banks == 64 && est_tx2_92_8.snapped);
        }

        // 6. Empty / invalid probe samples fail cleanly with 0.
        {
            assert(estimate_banks_from_probes({}).estimated_banks == 0);
            assert(estimate_banks_from_probes({{1000, 0}, {1000, 600}}).estimated_banks == 0);
        }
    }

    // AMD DF4 NP2 hashed interleaving (drivers/ras/amd/atl/denormalize.c: denorm_addr_df4_np2):
    // 3/5/6/10/12-channel hashed modes (e.g. EPYC 9354P Genoa NPS4 3-channel, NPS2 6-channel,
    // NPS1 12-channel), including PCI hole composition, odd-GiB offset, and multi-NUMA NPS4 split.
    {
        auto remove_bit = [](uint64_t val, unsigned pos) -> uint64_t {
            const uint64_t low = val & ((1ULL << pos) - 1);
            const uint64_t high = (val >> (pos + 1)) << pos;
            return high | low;
        };
        auto expand_bits = [](uint64_t val, unsigned pos, unsigned nbits) -> uint64_t {
            const uint64_t low = val & ((1ULL << pos) - 1);
            const uint64_t high = (val >> pos) << (pos + nbits);
            return high | low;
        };
        // Exact port of Linux drivers/ras/amd/atl/denormalize.c: denorm_addr_df4_np2() (1-socket).
        auto df4_denorm = [&](uint64_t norm, uint64_t ch, uint64_t ways, unsigned ctl) -> uint64_t {
            const uint64_t mod = (ways % 5 == 0) ? 5ULL : 3ULL;
            const unsigned shift_val = (ways == 12) ? 11u : ((ways == 6 || ways == 10) ? 12u : 13u);
            const uint64_t hash_pa8 = (norm >> shift_val) & 1ULL;
            uint64_t temp_a = remove_bit(norm, shift_val);
            temp_a = expand_bits(temp_a, 8, 1);
            if (ways == 6 || ways == 10) temp_a = expand_bits(temp_a, 13, 1);
            else if (ways == 12) temp_a = expand_bits(temp_a, 12, 2);
            temp_a &= (1ULL << 14) - 1;

            uint64_t temp_b = norm >> (shift_val + 1);
            temp_b *= mod;
            const uint64_t group = ch / mod;
            uint64_t group_offset = ch % mod;
            if (hash_pa8) group_offset = (group_offset == 0) ? (mod - 1) : (group_offset - 1);
            temp_b = (temp_b + group_offset) << 14;
            uint64_t da = temp_a | temp_b;

            const uint64_t c64k = (ctl & 1u) ? 1ULL : 0ULL;
            const uint64_t c2M  = (ctl & 2u) ? 1ULL : 0ULL;
            const uint64_t c1G  = (ctl & 4u) ? 1ULL : 0ULL;
            uint64_t hb = hash_pa8;
            hb ^= (da >> 14) & 1ULL;
            hb ^= ((da >> 16) & 1ULL) & c64k;
            hb ^= ((da >> 21) & 1ULL) & c2M;
            hb ^= ((da >> 30) & 1ULL) & c1G;
            da |= hb << 8;

            if (ways == 3 || ways == 5) return da;

            uint64_t hb13 = (ways == 12) ? ((group >> 1) & 1ULL) : (group & 1ULL);
            hb13 ^= ((da >> 18) & 1ULL) & c64k;
            hb13 ^= ((da >> 23) & 1ULL) & c2M;
            hb13 ^= ((da >> 32) & 1ULL) & c1G;
            da |= hb13 << 13;

            if (ways != 12) return da;

            uint64_t hb12 = group & 1ULL;
            hb12 ^= ((da >> 17) & 1ULL) & c64k;
            hb12 ^= ((da >> 22) & 1ULL) & c2M;
            hb12 ^= ((da >> 31) & 1ULL) & c1G;
            da |= hb12 << 12;
            return da;
        };

        // 1. Bit-exact invertibility check against denorm_addr_df4_np2 across all 5 modes and all 8 hash_ctls.
        {
            std::mt19937_64 rng(0xDF4001ULL);
            const uint64_t all_ways[] = {3, 5, 6, 10, 12};
            for (uint64_t w : all_ways) {
                for (unsigned ctl = 0; ctl < 8; ++ctl) {
                    const Interleave ilv(w, 14, 0, false, 0, InterleaveHash::AmdDf4Np2, ctl);
                    for (int t = 0; t < 200; ++t) {
                        const uint64_t norm = (rng() & ((1ULL << 36) - 1)) & ~63ULL;
                        const uint64_t ch = rng() % w;
                        const uint64_t da = df4_denorm(norm, ch, w, ctl);
                        assert(ilv.channel_of(da) == ch);
                        assert(ilv.transform(da) == norm);
                    }
                }
            }
        }

        // Zen 4/5-style UMC DDR5 bank/BG/rank functions on normalized address (including bit 13 = hash_pa8!).
        const std::vector<uint64_t> umc_fns = {
            (1ULL << 11) | (1ULL << 20) | (1ULL << 25) | (1ULL << 30),
            (1ULL << 12) | (1ULL << 21) | (1ULL << 26) | (1ULL << 31),
            (1ULL << 9)  | (1ULL << 22) | (1ULL << 27) | (1ULL << 32),
            (1ULL << 10) | (1ULL << 23) | (1ULL << 28) | (1ULL << 33),
            (1ULL << 13) | (1ULL << 24) | (1ULL << 29) | (1ULL << 34),
        };
        auto eval_umc = [&](uint64_t norm) -> uint64_t {
            uint64_t c = 0;
            for (size_t i = 0; i < umc_fns.size(); ++i)
                c |= uint64_t(parity(norm & umc_fns[i])) << i;
            return c;
        };

        // 2. DF4_NPS4_3CHAN_HASH (ctl=0x7) spanning a 2 GiB PCI MMIO hole (0x80000000-0xffffffff).
        {
            std::mt19937_64 rng(0x935401ULL);
            const uint64_t hole_base = 0x80000000ULL;
            const uint64_t hole_size = 0x80000000ULL;
            const size_t nbanks = 3 * (1u << umc_fns.size());
            BankSets sets(nbanks);
            while (std::any_of(sets.begin(), sets.end(), [](const std::vector<uint64_t>& s) { return s.size() < 40; })) {
                const uint64_t ch = rng() % 3;
                uint64_t norm;
                if (rng() % 8 == 0) {
                    norm = (rng() % (hole_base / 3)) & ~63ULL;
                } else {
                    norm = ((hole_base / 3) + (rng() % (16ULL << 30))) & ~63ULL;
                }
                const uint64_t da = df4_denorm(norm, ch, 3, 7);
                const uint64_t pa = (da >= hole_base) ? (da + hole_size) : da;
                const uint64_t bid = ch * (1u << umc_fns.size()) + eval_umc(norm);
                if (sets[bid].size() < 40) sets[bid].push_back(pa);
            }
            const auto rec = recover(sets, {}, uniform);
            assert(rec.size() == 1);
            assert(rec[0].addr_offset.is_hole() && rec[0].addr_offset.hole_first() == 0x80000000ULL &&
                   rec[0].addr_offset.hole_last() == 0xffffffffULL);
            assert(rec[0].interleave.is_df4_np2() && rec[0].interleave.ways == 3 &&
                   rec[0].interleave.shift == 14 && rec[0].interleave.hash_ctl == 7);
            assert(rec[0].bank_count() == nbanks);
            verify(sets, rec);
            // Round-trip through write_map / read_map.
            std::ostringstream out;
            write_map(out, rec, true);
            assert(out.str().find("hole 0x80000000-0xffffffff") != std::string::npos);
            assert(out.str().find("interleave 3 14 0x0 df4_hash 0x7") != std::string::npos);
            std::istringstream in(out.str());
            const auto rt = read_map(in);
            verify(sets, rt);
        }

        // 3. DF4_NPS4_3CHAN_HASH on NUMA Node 1 (base = 98 GiB = 0x1880000000, odd-GiB test + >4 GiB base)
        //    and multi-NUMA NPS4 (Node 0 + Node 1) automatic range split recovery.
        {
            std::mt19937_64 rng(0x935402ULL);
            const uint64_t n0_off = 0x40000000ULL;      // 1 GiB odd-GiB offset (flips bit 30!)
            const uint64_t n1_off = 0x1880000000ULL;    // 98 GiB = 96 GiB + 2 GiB hole
            const size_t per_node = 3 * 16;             // 4 UMC bits = 16 banks/ch -> 48 banks/node
            const std::vector<uint64_t> f4(umc_fns.begin(), umc_fns.begin() + 4);
            auto eval4 = [&](uint64_t norm) -> uint64_t {
                uint64_t c = 0;
                for (size_t i = 0; i < 4; ++i) c |= uint64_t(parity(norm & f4[i])) << i;
                return c;
            };
            BankSets n0(per_node), n1(per_node);
            while (std::any_of(n0.begin(), n0.end(), [](const std::vector<uint64_t>& s) { return s.size() < 40; })) {
                const uint64_t ch = rng() % 3;
                const uint64_t norm = ((2ULL << 30) + (rng() % (8ULL << 30))) & ~63ULL;
                const uint64_t pa = df4_denorm(norm, ch, 3, 7) + n0_off;
                const uint64_t bid = ch * 16 + eval4(norm);
                if (n0[bid].size() < 40) n0[bid].push_back(pa);
            }
            while (std::any_of(n1.begin(), n1.end(), [](const std::vector<uint64_t>& s) { return s.size() < 40; })) {
                const uint64_t ch = rng() % 3;
                const uint64_t norm = ((1ULL << 30) + (rng() % (8ULL << 30))) & ~63ULL;
                const uint64_t pa = df4_denorm(norm, ch, 3, 7) + n1_off;
                const uint64_t bid = ch * 16 + eval4(norm);
                if (n1[bid].size() < 40) n1[bid].push_back(pa);
            }
            // Single node with odd-GiB offset (tests bit-30 inversion in detect_interleave).
            const auto rec0 = recover(n0, {}, uniform);
            assert(rec0.size() == 1 && rec0[0].interleave.is_df4_np2() &&
                   rec0[0].interleave.ways == 3 && rec0[0].interleave.offset == n0_off);
            verify(n0, rec0);

            // Single node at 98 GiB >4 GiB NUMA base (even when first 3 GiB of Node 1 aren't sampled).
            // Note: 98 GiB - 2 GiB = 96 GiB = 3 * 2^35, so offset 2 GiB and 98 GiB are bit-identical
            // on norm bits [34:0] across the entire 96 GiB node; verify both training and unseen PAs
            // including addresses below min_addr and above max_addr (no over-tight sample clamping).
            const auto rec1 = recover(n1, {}, uniform);
            assert(rec1.size() == 1 && rec1[0].interleave.is_df4_np2() &&
                   rec1[0].interleave.ways == 3 && rec1[0].interleave.hash_ctl == 7);
            assert(rec1[0].first == std::max<uint64_t>(rec1[0].interleave.offset, uint64_t(1) << 32) &&
                   rec1[0].last == UINT64_MAX);
            verify(n1, rec1);
            for (int u = 0; u < 200; ++u) {
                const uint64_t ch = rng() % 3;
                const uint64_t norm = ((u < 50 ? 0ULL : (10ULL << 30)) + (rng() % (1ULL << 30))) & ~63ULL;
                const uint64_t pa = df4_denorm(norm, ch, 3, 7) + n1_off;
                const uint64_t bid = ch * 16 + eval4(norm);
                assert(bank_id(rec1, pa) == bank_id(rec1, n1[bid].front()));
            }

            // Combined 2-node NPS4 dataset automatically splits into 2 DF4 3-channel regions.
            BankSets both = n0;
            both.insert(both.end(), n1.begin(), n1.end());
            const auto rec_both = recover(both, {}, automatic);
            assert(rec_both.size() == 2);
            assert(rec_both[0].interleave.is_df4_np2() && rec_both[1].interleave.is_df4_np2());
            verify(both, rec_both);
        }

        // 4. DF4_NPS2_6CHAN_HASH (ctl=0x7, 2 GiB offset), DF4_NPS1_12CHAN_HASH (ctl=0x7, 2 GiB offset),
        //    and DF4_NPS2_5CHAN_HASH (ctl=0x5, offset=0).
        {
            std::mt19937_64 rng(0x935406ULL);
            const std::vector<uint64_t> f3 = {
                (1ULL << 10) | (1ULL << 20) | (1ULL << 25),
                (1ULL << 11) | (1ULL << 21) | (1ULL << 26),
                (1ULL << 9)  | (1ULL << 22) | (1ULL << 27),
            };
            auto eval3 = [&](uint64_t norm) -> uint64_t {
                uint64_t c = 0;
                for (size_t i = 0; i < 3; ++i) c |= uint64_t(parity(norm & f3[i])) << i;
                return c;
            };
            struct Case { uint64_t ways; unsigned ctl; uint64_t off; };
            const Case cases[] = {
                {6, 7, 0x80000000ULL},
                {12, 7, 0x80000000ULL},
                {5, 5, 0ULL},
            };
            for (const auto& tc : cases) {
                BankSets sets(size_t(tc.ways) * 8);
                while (std::any_of(sets.begin(), sets.end(), [](const std::vector<uint64_t>& s) { return s.size() < 36; })) {
                    const uint64_t ch = rng() % tc.ways;
                    const uint64_t norm = ((1ULL << 30) + (rng() % (4ULL << 30))) & ~63ULL;
                    const uint64_t pa = df4_denorm(norm, ch, tc.ways, tc.ctl) + tc.off;
                    const uint64_t bid = ch * 8 + eval3(norm);
                    if (sets[bid].size() < 36) sets[bid].push_back(pa);
                }
                const auto rec = recover(sets, {}, uniform);
                assert(rec.size() == 1);
                assert(rec[0].interleave.is_df4_np2() && rec[0].interleave.ways == tc.ways &&
                       rec[0].interleave.hash_ctl == tc.ctl && rec[0].interleave.offset == tc.off);
                verify(sets, rec);
                std::ostringstream out;
                write_map(out, rec, true);
                std::istringstream in(out.str());
                verify(sets, read_map(in));
            }
        }

        // 5. EPYC 9354P-style 4-node NPS4 single-region recovery (interleave 3 df4_hash 0x7 +
        //    NUMA node bits 34,35 + subchannel + BG + bank) and hierarchy detection:
        //    (a) range covers [0x100000000, UINT64_MAX] (not clamped to observed samples),
        //    (b) multi-CPU NUMA latency vectors recover 12 channels (3 * 4) + 24 subchannels,
        //    (c) pairwise-only timings promote {34,35} to 12 channels when inner subchannels exist,
        //    (d) single-node 3-channel DDR5 keeps subchannels as Subchannel (3 channels, 6 subchannels).
        {
            std::mt19937_64 rng(0x935404ULL);
            const uint64_t hole_off = 0x80000000ULL;
            // Compact EPYC-like DDR5 geometry: 2 bank-in-BG + 1 BG + 1 subch + 2 NUMA = 6 local bits
            // -> 64 banks/ch * 3 interleave ch = 192 banks across 4 NUMA nodes (12 physical channels).
            const std::vector<uint64_t> epyc_fns = {
                bits({10, 18, 23, 28, 33}), // bank-within-BG 0
                bits({11, 19, 24, 29}),     // bank-within-BG 1
                bits({8, 20, 25, 30}),      // BG-within-subchannel 0
                bits({6, 8, 10, 11}),       // subchannel-within-channel
                bits({34}),                 // NUMA node bit 0 (channel)
                bits({35}),                 // NUMA node bit 1 (channel)
            };
            auto eval_epyc = [&](uint64_t norm) -> uint64_t {
                uint64_t c = 0;
                for (size_t i = 0; i < epyc_fns.size(); ++i)
                    c |= uint64_t(parity(norm & epyc_fns[i])) << i;
                return c;
            };
            const size_t n_banks = 3 * 64;
            BankSets epyc_sets(n_banks);
            while (std::any_of(epyc_sets.begin(), epyc_sets.end(),
                               [](const std::vector<uint64_t>& s) { return s.size() < 32; })) {
                const uint64_t ch = rng() % 3;
                const uint64_t node = rng() % 4;
                // Sample strictly inside [4 GiB, 14 GiB) of each 16 GiB channel (matching real EPYC partial hugepages,
                // covering (bit33,bit32) in {01,10,11} while leaving [0,4 GiB) and [14,16 GiB) unsampled).
                const uint64_t local_norm = ((4ULL << 30) + (rng() % (10ULL << 30))) & ~63ULL;
                const uint64_t norm = (node << 34) | local_norm;
                const uint64_t pa = df4_denorm(norm, ch, 3, 7) + hole_off;
                const uint64_t bid = ch * 64 + eval_epyc(norm);
                if (epyc_sets[bid].size() < 32) epyc_sets[bid].push_back(pa);
            }

            // (a) Recover single region covering all high memory >= 4 GiB.
            const auto rec = recover(epyc_sets, {}, uniform);
            assert(rec.size() == 1);
            assert(rec[0].first == (1ULL << 32) && rec[0].last == UINT64_MAX);
            assert(rec[0].interleave.is_df4_np2() && rec[0].interleave.ways == 3 &&
                   rec[0].interleave.offset == hole_off && rec[0].interleave.hash_ctl == 7);
            assert(rec[0].bank_count() == n_banks);
            verify(epyc_sets, rec);
            // Verify valid high-memory PAs outside the sampled hugepage window (e.g. 4 GiB and 190 GiB).
            for (uint64_t test_pa : {0x100000000ULL, 0x2f80000000ULL}) {
                const uint64_t expected_ch = rec[0].interleave.channel_of(test_pa);
                const uint64_t expected_norm = rec[0].interleave.transform(test_pa);
                const uint64_t expected_bid = expected_ch * 64 + eval_epyc(expected_norm);
                assert(bank_id(rec, test_pa) == bank_id(rec, epyc_sets[expected_bid].front()));
            }

            // Build synthetic timing matrices:
            //   same-BG: +30, same-subch diff-BG: +8, same-channel diff-subch: +0, cross-NUMA: +0
            //   plus 4D NUMA latency vectors (local node=29, remote nodes=41).
            std::mt19937 hrng(0x935405u);
            std::normal_distribution<double> hnoise(0.0, 0.5);
            std::vector<std::vector<double>> timings(n_banks, std::vector<double>(n_banks, 0.0));
            std::vector<std::vector<double>> pw_timings(n_banks, std::vector<double>(n_banks, 0.0));
            std::vector<std::vector<double>> lat_vecs(n_banks, std::vector<double>(4, 0.0));
            for (size_t i = 0; i < n_banks; ++i) {
                const uint64_t ch_i = i / 64;
                const uint64_t code_i = i % 64;
                const uint64_t node_i = (code_i >> 4) & 3;
                const uint64_t sc_i = (code_i >> 3) & 7;
                const uint64_t bg_i = (code_i >> 2) & 15;
                for (size_t c = 0; c < 4; ++c)
                    lat_vecs[i][c] = (c == node_i ? 29.0 : 41.0) + hnoise(hrng);
                for (size_t j = i + 1; j < n_banks; ++j) {
                    const uint64_t ch_j = j / 64;
                    const uint64_t code_j = j % 64;
                    const uint64_t node_j = (code_j >> 4) & 3;
                    const uint64_t sc_j = (code_j >> 3) & 7;
                    const uint64_t bg_j = (code_j >> 2) & 15;
                    const double n = hnoise(hrng);
                    double t = 400.0 + n;
                    if (ch_i == ch_j && node_i == node_j) {
                        if (bg_i == bg_j) t += 30.0;
                        else if (sc_i == sc_j) t += 8.0;
                    }
                    timings[i][j] = timings[j][i] = t;

                    // Pairwise-only version matching real DDR5 contention: larger channel
                    // cliff (+16) with a finer inner subchannel delta (+5 -> +21).
                    double tp = 400.0 + n;
                    if (ch_i == ch_j && node_i == node_j) {
                        if (bg_i == bg_j) tp += 45.0;
                        else if (sc_i == sc_j) tp += 21.0;
                        else tp += 16.0;
                    }
                    pw_timings[i][j] = pw_timings[j][i] = tp;
                }
            }

            // (b) Multi-CPU latency vectors + BG/subch pairwise timings -> 12 channels, 24 subchannels, 48 BGs.
            {
                auto h_rec = rec;
                const auto h_res = recover_hierarchy(epyc_sets, h_rec, timings,
                                                     BankGroupOptions(), nullptr, &lat_vecs);
                assert(h_res.size() == 1);
                assert(h_res[0].channel_found && h_res[0].channels == 12 && h_rec[0].channel_bits == 2);
                assert(h_res[0].subchannel_found && h_res[0].subchannels == 24 && h_rec[0].subchannel_bits == 3);
                assert(h_res[0].bank_group.found && h_res[0].bank_group.bank_groups == 48 &&
                       h_rec[0].bank_group_bits == 4);
                assert(h_rec[0].channel_count() == 12);
                assert(h_rec[0].subchannel_count() == 24);
                assert(h_rec[0].bank_group_count() == 48);
                // Verify all 12 physical channels get distinct channel_id values and round-trip cleanly.
                std::set<uint64_t> ch_ids, sc_ids;
                for (const auto& s : epyc_sets) {
                    const uint64_t a = s.front();
                    ch_ids.insert(channel_id(h_rec, a));
                    sc_ids.insert(subchannel_id(h_rec, a));
                    assert(bank_id(h_rec, a) / 16 == channel_id(h_rec, a));
                    assert(bank_id(h_rec, a) / 8 == subchannel_id(h_rec, a));
                    assert(bank_id(h_rec, a) / 4 == bank_group_id(h_rec, a));
                }
                assert(ch_ids.size() == 12 && sc_ids.size() == 24);
                std::ostringstream out;
                write_map(out, h_rec, true);
                std::istringstream in(out.str());
                const auto rt = read_map(in);
                assert(rt[0].channel_count() == 12 && rt[0].subchannel_count() == 24 &&
                       rt[0].bank_group_count() == 48);
                verify(epyc_sets, rt);
            }

            // (c) Pairwise-only timings (no latency vectors) -> tier promotion lifts {34,35} to 12 channels.
            {
                auto h_rec = rec;
                const auto h_res = recover_hierarchy(epyc_sets, h_rec, pw_timings);
                assert(h_res.size() == 1);
                assert(h_res[0].channel_found && h_res[0].channels == 12 && h_rec[0].channel_bits == 2);
                assert(h_res[0].subchannel_found && h_res[0].subchannels == 24 && h_rec[0].subchannel_bits == 3);
                assert(h_res[0].bank_group.found && h_res[0].bank_group.bank_groups == 48);
                assert(h_rec[0].channel_count() == 12);
            }

            // (d) Single-node 3-channel DDR5 (node 0 only, 48 banks): must NOT falsely promote
            //     the lone subchannel bit to channel (stays 3 channels, 6 subchannels, 12 BGs).
            {
                BankSets node0_sets;
                std::vector<size_t> node0_idx;
                for (size_t i = 0; i < n_banks; ++i) {
                    if (((i % 64) >> 4) == 0) {
                        node0_sets.push_back(epyc_sets[i]);
                        node0_idx.push_back(i);
                    }
                }
                const size_t n0 = node0_sets.size();
                assert(n0 == 48);
                std::vector<std::vector<double>> t0(n0, std::vector<double>(n0, 0.0));
                std::vector<std::vector<double>> l0(n0, std::vector<double>(4, 0.0));
                for (size_t a = 0; a < n0; ++a) {
                    l0[a] = lat_vecs[node0_idx[a]];
                    for (size_t b = a + 1; b < n0; ++b)
                        t0[a][b] = t0[b][a] = timings[node0_idx[a]][node0_idx[b]];
                }
                auto rec0 = recover(node0_sets, {}, uniform);
                assert(rec0.size() == 1 && rec0[0].first == (1ULL << 32) && rec0[0].last == UINT64_MAX);
                const auto h0 = recover_hierarchy(node0_sets, rec0, t0, BankGroupOptions(), nullptr, &l0);
                assert(h0.size() == 1);
                assert(!h0[0].channel_found && rec0[0].channel_bits == 0);
                assert(h0[0].subchannel_found && h0[0].subchannels == 6 && rec0[0].subchannel_bits == 1);
                assert(h0[0].bank_group.found && h0[0].bank_group.bank_groups == 12);
                assert(rec0[0].channel_count() == 3 && rec0[0].subchannel_count() == 6);
            }
        }
    }

    // Row and column bitmask inference (re/row_col_masks.h) via GF(2) duality.
    {
        auto gen_row_hits = [](const std::vector<uint64_t>& basis_vecs) {
            std::vector<uint64_t> diffs;
            const size_t k = basis_vecs.size();
            for (size_t mask = 1; mask < (1ULL << k); ++mask) {
                uint64_t v = 0;
                for (size_t i = 0; i < k; ++i)
                    if ((mask >> i) & 1ULL) v ^= basis_vecs[i];
                diffs.push_back(v);
            }
            return diffs;
        };

        // 1. Raspberry Pi 5 (8 GiB, 16 banks = {12, 30, 31, 32}, 4 KiB row -> col 0..11, row 13..29).
        {
            Region r;
            r.functions = {bits({12}), bits({30}), bits({31}), bits({32})};
            const auto diffs = gen_row_hits({bits({6}), bits({7}), bits({8}), bits({9}), bits({10}), bits({11})});
            const int top = region_top_bit(r, 8ULL << 30);
            assert(top == 32);
            const auto m = infer_row_col_masks(diffs, r, 64, top);
            assert(m.valid && m.bank_consistent);
            assert(m.col_bits_count == 12 && m.col_bit_mask == 0xfffULL);
            assert(m.bank_bits_count == 4 && m.bank_bit_mask == (bits({12, 30, 31, 32})));
            assert(m.row_bits_count == 17 && m.row_bit_mask == (((1ULL << 17) - 1) << 13));
            assert((m.col_bit_mask & m.bank_bit_mask) == 0 &&
                   (m.col_bit_mask & m.row_bit_mask) == 0 &&
                   (m.bank_bit_mask & m.row_bit_mask) == 0);
            assert((m.col_bit_mask | m.bank_bit_mask | m.row_bit_mask) == ((1ULL << 33) - 1));
            assert(format_bit_ranges(m.col_bit_mask) == "0-11");
            assert(format_bit_ranges(m.row_bit_mask) == "13-29");
        }

        // 2. AMD Ryzen 9 9900X (64 GiB DDR5, 4 KiB row, non-contiguous col bits 0-5, 7, 14-18, row 20-35).
        {
            Region r;
            r.addr_offset = AddressOffset(0x80000000ULL, 0);
            r.functions = {
                bits({12, 21, 26, 31}),
                bits({11, 20, 25, 30, 35}),
                bits({9, 22, 27, 32}),
                bits({10, 23, 28, 33}),
                bits({13, 24, 29, 34}),
                bits({19}),
                bits({6, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35}),
                bits({8}),
            };
            auto diffs = gen_row_hits({bits({7}), bits({14}), bits({15}), bits({16}), bits({17}), bits({18})});
            // Inject 1 stray timing outlier flipping row bit 25: outlier filter must reject it.
            diffs.push_back(bits({7, 25}));
            const int top = region_top_bit(r, 64ULL << 30);
            assert(top == 35);
            const auto m = infer_row_col_masks(diffs, r, 64, top);
            assert(m.valid && m.bank_consistent);
            assert(m.col_bits_count == 12 && format_bit_ranges(m.col_bit_mask) == "0-5, 7, 14-18");
            assert(m.bank_bits_count == 8 && format_bit_ranges(m.bank_bit_mask) == "6, 8-13, 19");
            assert(m.row_bits_count == 16 && format_bit_ranges(m.row_bit_mask) == "20-35");
        }

        // 3. Intel Skylake/Coffee Lake DDR4 (48 GiB Flex Region 0, 8 KiB row, bank-XOR coupling
        //    column bit 7 with BG0 bit 14 and channel selector 8^9^12^13^18^19 + region selector 35).
        {
            Region r;
            r.selectors = {Selector{bits({35}), 0}, Selector{bits({8, 9, 12, 13, 18, 19}), 0}};
            r.functions = {
                bits({7, 14}), bits({15, 20}), bits({16, 21}),
                bits({17, 22}), bits({18, 23}), bits({19, 24}),
            };
            const auto diffs = gen_row_hits({
                bits({6}), bits({7, 14}), bits({8, 9}), bits({8, 12}), bits({8, 13}),
                bits({10}), bits({11}),
            });
            const int top = region_top_bit(r, 48ULL << 30);
            assert(top == 35);
            const auto m = infer_row_col_masks(diffs, r, 64, top);
            assert(m.valid && m.bank_consistent);
            assert(m.col_bits_count == 13 && format_bit_ranges(m.col_bit_mask) == "0-12");
            assert(m.bank_bits_count == 8 && format_bit_ranges(m.bank_bit_mask) == "13-19, 35");
            assert(m.row_bits_count == 15 && format_bit_ranges(m.row_bit_mask) == "20-34");
        }

        // 4. Standalone mode (empty Region): recovers column bits only without crashing.
        {
            const auto diffs = gen_row_hits({bits({6}), bits({7}), bits({8}), bits({9}), bits({10})});
            const auto m = infer_row_col_masks(diffs, Region(), 64, 0);
            assert(m.valid && m.col_bits_count == 11 && format_bit_ranges(m.col_bit_mask) == "0-10");
            assert(m.bank_bits_count == 0 && m.row_bits_count == 0);
        }
    }

    // Intel Sapphire Rapids (Xeon Max 9462) DDR5 256-bank NUMA-node model:
    //   2 channels (8^14^22) x 2 sub-channels (6) x 16 BGs/sub-ch x 4 banks/BG ({15, 22^32}).
    // Covers all failure modes observed on SPR:
    //   1. Global PCI-hole offset (0x80000000) vs spurious mid-region hole with sparse timing outliers.
    //   2. Stage-2 streaming reads where same-subchannel plateau (+7.0) compresses k=4 rel_gap to 20%.
    //   3. Stage-3 half-duplex R/W channel separation for 128-bank channels (kernel_dim=7), both
    //      when all 127 same-channel diffs are elevated and when only the 64-diff sibling-subchannel
    //      affine coset (b7=0, b0=1) spikes to +4000..+5200.
    //   4. Dominant-PA lookup in try_detect_channels when banks[i][0] is an outlier.
    {
        const uint64_t pci_off = 0x80000000ULL;
        const std::vector<uint64_t> spr_masks = {
            bits({6}),           // b0: sub-channel
            bits({15}),          // b1: bank-within-BG
            bits({16}),          // b2: BG/rank
            bits({9, 30}),       // b3: BG/rank
            bits({20, 31}),      // b4: BG/rank
            bits({22, 32}),      // b5: bank-within-BG
            bits({21, 34}),      // b6: BG/rank
            bits({8, 14, 22}),   // b7: channel
        };
        BankSets spr_sets(256);
        uint64_t rng = 0x51a9f00d12345678ULL;
        auto next_u64 = [&]() {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            return rng;
        };
        // Generate PAs mimicking SPR NUMA node 2: ~1% below 0x8980000000 (546..550 GiB),
        // empty gap 0x8980000000..0x8affffffff, ~99% in 0x8b00000000..0xc700000000.
        for (int s = 0; s < 16000; ++s) {
            uint64_t pa = 0;
            if ((s % 100) == 0) {
                pa = 0x88c0000000ULL + ((next_u64() % (0x00b0000000ULL >> 6)) << 6);
            } else {
                pa = 0x8b00000000ULL + ((next_u64() % (0x3c00000000ULL >> 6)) << 6);
            }
            const uint64_t adj = pa - pci_off;
            const uint64_t c = eval_masks(adj, spr_masks);
            if (spr_sets[c].size() < 48) spr_sets[c].push_back(pa);
        }
        for (size_t i = 0; i < 256; ++i) assert(spr_sets[i].size() >= 20);

        // Inject 5 timing outliers (including index 0 of banks 39 and 73 to test dominant PA lookup).
        spr_sets[39][0] ^= bits({15, 20});
        spr_sets[73][0] ^= bits({6, 16});
        spr_sets[100][5] ^= bits({8});
        spr_sets[150][7] ^= bits({22});
        spr_sets[200][9] ^= bits({30});

        SolverOptions spr_opts;
        spr_opts.max_outlier_rate = 0.02;
        const auto spr_rec = recover(spr_sets, {}, spr_opts);
        assert(spr_rec.size() == 1);
        assert(!spr_rec[0].addr_offset.is_hole());
        assert(spr_rec[0].addr_offset.enabled() && spr_rec[0].addr_offset.subtract == pci_off);
        assert(spr_rec[0].functions.size() == 8);
        assert(count_mismatches(spr_sets, spr_rec).first == 5);

        // Build Stage-2 streaming-read timing matrix (32 coprime-stride anchors x 256 banks):
        //   - diff-channel (b7=1): 29.0 +/- 0.3
        //   - same-channel diff-subch (b7=0, b0=1): 29.3 +/- 0.3
        //   - same-subch diff-BG (b7=0, b0=0): 36.0 +/- 0.3 (+6.9..+7.1 plateau!)
        //   - same-BG (b7=0, b0=0, only b1/b5 differ):
        //       0x02 (+14.7), 0x22 (+10.2), 0x20 (+8.8) -> rel_gap = 1.7 / 8.5 = 20.0%!
        const size_t n = 256;
        std::vector<std::vector<double>> rd_timings(n, std::vector<double>(n, 0.0));
        auto noise = [&]() { return (double(int(next_u64() % 61) - 30)) * 0.01; };
        const size_t step = 161; // gcd(161, 256) == 1
        for (size_t k = 0; k < 32; ++k) {
            const size_t a = (k * step) % n;
            for (size_t b = 0; b < n; ++b) {
                if (a == b || rd_timings[a][b] > 0.0) continue;
                const uint64_t d = a ^ b;
                double t = 29.0;
                if ((d & 0x80) == 0) {
                    if ((d & 0x01) == 0) {
                        if (d == 0x02) t = 29.0 + 14.7;
                        else if (d == 0x22) t = 29.0 + 10.2;
                        else if (d == 0x20) t = 29.0 + 8.8;
                        else t = 29.0 + 6.9;
                    } else {
                        t = 29.0 + 0.3;
                    }
                }
                t += noise();
                rd_timings[a][b] = rd_timings[b][a] = t;
            }
        }

        // (a) Stage 2 alone (flat movntdq): must recover 64 BGs ({15, 22^32} within-BG) and
        //     promote the 4 sub-channels ({6, 8^14^22}) via L2.
        {
            std::vector<std::vector<double>> flat_nt(n, std::vector<double>(n, 0.0));
            for (size_t k = 0; k < 32; ++k) {
                const size_t a = (k * 8) % n;
                for (size_t b = 0; b < n; ++b) {
                    if (a == b || flat_nt[a][b] > 0.0) continue;
                    flat_nt[a][b] = flat_nt[b][a] = 23.2 + noise();
                }
            }
            const auto h = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_timings, BankGroupOptions(), nullptr, nullptr, &flat_nt);
            assert(h.bank_group.found && h.bank_group.bank_groups == 64 && h.bank_group.banks_per_group == 4);
            assert(h.channel_found && h.channel_from_pairwise && h.channels == 4 && !h.subchannel_found);
            assert(h.channel_bits == 2 && h.bank_group_bits == 6);
            std::vector<uint64_t> ch_part(h.nested_functions.end() - 2, h.nested_functions.end());
            assert(same_gf2_span(ch_part, {bits({6}), bits({8, 14, 22})}));
        }

        // (b) Stage 2 + Stage 3 R/W (Case I: all 127 same-channel diffs elevated, sibling SC higher):
        //     must recover full 4-level hierarchy: 2 channels (8^14^22), 4 sub-channels (6),
        //     64 BGs, 256 banks.
        {
            std::vector<std::vector<double>> rw_all(n, std::vector<double>(n, 0.0));
            for (size_t k = 0; k < 16; ++k) {
                const size_t a = (k * 16) % n;
                for (size_t b = 0; b < n; ++b) {
                    if (a == b || rw_all[a][b] > 0.0) continue;
                    const uint64_t d = a ^ b;
                    double t = 50.6 + noise() * 5.0;
                    if ((d & 0x80) == 0) {
                        t += ((d & 0x01) ? 4500.0 : 2200.0) + noise() * 400.0;
                    }
                    rw_all[a][b] = rw_all[b][a] = t;
                }
            }
            const auto h = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_timings, BankGroupOptions(), nullptr, nullptr, &rw_all);
            assert(h.channel_found && h.channels == 2 && h.channel_bits == 1);
            assert(h.subchannel_found && h.subchannels == 4 && h.subchannel_bits == 2);
            assert(h.bank_group.found && h.bank_group.bank_groups == 64 && h.bank_group_bits == 6);
            assert(h.nested_functions.back() == bits({8, 14, 22}));
            assert(h.nested_functions[6] == bits({6}));

            // Also verify standalone bank-level k=128 channel recovery (empty BG timings).
            const std::vector<std::vector<double>> empty_t(n, std::vector<double>(n, 0.0));
            const auto h_ch = recover_region_hierarchy(
                spr_sets, spr_rec[0], empty_t, BankGroupOptions(), nullptr, nullptr, &rw_all);
            assert(h_ch.channel_found && h_ch.channels == 2 && h_ch.channel_bits == 1);
            assert(h_ch.nested_functions.back() == bits({8, 14, 22}));
        }

        // (c) Stage 2 + Stage 3 R/W (Case II: ONLY sibling-subchannel affine coset b7=0,b0=1 spikes
        //     to +3500..+5200 while b7=0,b0=0 sits near baseline): test both 16-anchor bank mode and
        //     64-BG-representative mode.
        {
            std::vector<std::vector<double>> rw_coset(n, std::vector<double>(n, 0.0));
            for (size_t k = 0; k < 16; ++k) {
                const size_t a = (k * 16) % n;
                for (size_t b = 0; b < n; ++b) {
                    if (a == b || rw_coset[a][b] > 0.0) continue;
                    const uint64_t d = a ^ b;
                    double t = 50.6 + noise() * 5.0;
                    if ((d & 0x80) == 0 && (d & 0x01) == 1) {
                        t += 4200.0 + double((d * 37) % 1000) + noise() * 100.0;
                    } else if ((d & 0x80) == 0) {
                        t += 20.0 + noise() * 10.0;
                    }
                    rw_coset[a][b] = rw_coset[b][a] = t;
                }
            }
            const auto h = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_timings, BankGroupOptions(), nullptr, nullptr, &rw_coset);
            assert(h.channel_found && h.channels == 2 && h.channel_bits == 1);
            assert(h.subchannel_found && h.subchannels == 4 && h.subchannel_bits == 2);
            assert(h.bank_group.found && h.bank_group.bank_groups == 64 && h.bank_group_bits == 6);
            assert(h.nested_functions.back() == bits({8, 14, 22}));
            assert(h.nested_functions[6] == bits({6}));

            // BG-representative dense mode (1 rep per BG = 64 reps, cross-BG pairs only).
            std::vector<std::vector<double>> rw_bg_rep(n, std::vector<double>(n, 0.0));
            std::vector<size_t> bg_reps;
            for (size_t code = 0; code < n; ++code) {
                if ((code & 0x22) == 0) bg_reps.push_back(code); // 1 rep per BG (b1=0, b5=0)
            }
            assert(bg_reps.size() == 64);
            for (size_t i = 0; i < bg_reps.size(); ++i) {
                for (size_t j = i + 1; j < bg_reps.size(); ++j) {
                    const size_t a = bg_reps[i], b = bg_reps[j];
                    const uint64_t d = a ^ b;
                    double t = 50.6 + noise() * 5.0;
                    if ((d & 0x80) == 0 && (d & 0x01) == 1) {
                        t += 4200.0 + double((d * 37) % 1000) + noise() * 100.0;
                    } else if ((d & 0x80) == 0) {
                        t += 20.0 + noise() * 10.0;
                    }
                    rw_bg_rep[a][b] = rw_bg_rep[b][a] = t;
                }
            }
            const auto h_rep = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_timings, BankGroupOptions(), nullptr, nullptr, &rw_bg_rep);
            assert(h_rep.channel_found && h_rep.channels == 2 && h_rep.channel_bits == 1);
            assert(h_rep.subchannel_found && h_rep.subchannels == 4 && h_rep.subchannel_bits == 2);
            assert(h_rep.bank_group.found && h_rep.bank_group.bank_groups == 64 && h_rep.bank_group_bits == 6);
            assert(h_rep.nested_functions.back() == bits({8, 14, 22}));
            assert(h_rep.nested_functions[6] == bits({6}));
        }

        // (d) Dominant-PA check in try_detect_channels: serialized latencies with 2 channels
        //     must still see all 256 unique units even though banks[39][0] and banks[73][0] are outliers.
        {
            std::vector<std::vector<double>> lats(n, std::vector<double>(1, 0.0));
            for (size_t i = 0; i < n; ++i) {
                lats[i][0] = ((i & 0x80) ? 200.0 : 180.0) + noise();
            }
            const auto h = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_timings, BankGroupOptions(), nullptr, &lats, nullptr);
            assert(h.channel_found && h.channels == 2 && h.channel_bits == 1);
            assert(h.subchannel_found && h.subchannels == 4 && h.subchannel_bits == 2);
            assert(h.bank_group.found && h.bank_group.bank_groups == 64 && h.bank_group_bits == 6);
            assert(h.nested_functions.back() == bits({8, 14, 22}));
            assert(h.nested_functions[6] == bits({6}));
        }

        // (e) Tighter compressed-gap SPR 2DPC profile (log-devel-20261228.txt):
        //     cross-rank (b2=1) same-subchannel plateau sits at +7.6 while lowest same-BG
        //     diff 0x20 sits at +8.6 (gap=1.0, lift=8.5, rel_gap=11.8%, sigma~0.2, pair_sep>=98%).
        {
            std::vector<std::vector<double>> rd_tight(n, std::vector<double>(n, 0.0));
            for (size_t k = 0; k < 32; ++k) {
                const size_t a = (k * step) % n;
                for (size_t b = 0; b < n; ++b) {
                    if (a == b || rd_tight[a][b] > 0.0) continue;
                    const uint64_t d = a ^ b;
                    double t = 25.2;
                    if ((d & 0x80) == 0) {
                        if ((d & 0x01) == 0) {
                            if (d == 0x02) t = 25.2 + 15.0;
                            else if (d == 0x22) t = 25.2 + 11.0;
                            else if (d == 0x20) t = 25.2 + 8.6;
                            else if (d & 0x04) t = 25.2 + 7.6;
                            else t = 25.2 + 7.1;
                        } else {
                            t = 25.2 + 0.1;
                        }
                    }
                    t += noise() * 0.5; // +/- 0.15
                    rd_tight[a][b] = rd_tight[b][a] = t;
                }
            }
            std::vector<std::vector<double>> rw_coset(n, std::vector<double>(n, 0.0));
            for (size_t k = 0; k < 16; ++k) {
                const size_t a = (k * 16) % n;
                for (size_t b = 0; b < n; ++b) {
                    if (a == b || rw_coset[a][b] > 0.0) continue;
                    const uint64_t d = a ^ b;
                    double t = 50.6 + noise() * 5.0;
                    if ((d & 0x80) == 0 && (d & 0x01) == 1) {
                        t += 4200.0 + double((d * 37) % 1000) + noise() * 100.0;
                    } else if ((d & 0x80) == 0) {
                        t += 20.0 + noise() * 10.0;
                    }
                    rw_coset[a][b] = rw_coset[b][a] = t;
                }
            }
            const auto h = recover_region_hierarchy(
                spr_sets, spr_rec[0], rd_tight, BankGroupOptions(), nullptr, nullptr, &rw_coset);
            assert(h.channel_found && h.channels == 2 && h.channel_bits == 1);
            assert(h.subchannel_found && h.subchannels == 4 && h.subchannel_bits == 2);
            assert(h.bank_group.found && h.bank_group.bank_groups == 64 && h.bank_group_bits == 6);
            assert(h.nested_functions.back() == bits({8, 14, 22}));
            assert(h.nested_functions[6] == bits({6}));
        }
    }

    // =========================================================================
    // Test: SAD-before-TAD 3-way modulo interleaving across a 1 GiB PCI hole
    // (Intel Haswell-E / X99: channel = (PA >> 6) % 3 on raw PA; CA from
    // hole-subtracted DRAM address).
    // =========================================================================
    {
        const uint64_t hole_first = 0xc0000000ULL;
        const uint64_t hole_last  = 0xffffffffULL;
        const uint64_t hole_size  = hole_last - hole_first + 1ULL;
        const std::vector<uint64_t> ca_funcs = {
            bits({6, 20}), bits({17, 21}), bits({18, 22}), bits({19, 23})
        };
        auto x99_bank_of = [&](uint64_t pa) -> int {
            if (pa >= hole_first && pa <= hole_last) return -1;
            const uint64_t ch = (pa >> 6) % 3ULL;
            const uint64_t da = (pa > hole_last) ? (pa - hole_size) : pa;
            const uint64_t ca = (((da >> 6) / 3ULL) << 6) | (da & 0x3fULL);
            uint64_t local = 0;
            for (size_t i = 0; i < ca_funcs.size(); ++i) {
                if (parity(ca & ca_funcs[i])) local |= (1ULL << i);
            }
            return int(ch * 16ULL + local);
        };

        std::mt19937_64 rng(0x59301230ULL);
        std::vector<std::vector<uint64_t>> x99_sets(48);
        auto sample_pa = [&](bool high_ram) -> uint64_t {
            if (!high_ram) {
                // Low RAM: [0x100000, 0xbfffffc0]
                return 0x100000ULL + ((rng() % ((hole_first - 0x100000ULL) >> 6)) << 6);
            }
            // High RAM: [0x100000000, 0x33fffffc0] (9 GiB above 4 GiB)
            return (hole_last + 1ULL) + ((rng() % ((9ULL << 30) >> 6)) << 6);
        };
        while (true) {
            bool done = true;
            for (const auto& s : x99_sets) {
                if (s.size() < 48) { done = false; break; }
            }
            if (done) break;
            const uint64_t pa = sample_pa((rng() & 3ULL) != 0ULL);
            const int b = x99_bank_of(pa);
            if (b >= 0 && x99_sets[size_t(b)].size() < 48) {
                x99_sets[size_t(b)].push_back(pa);
            }
        }

        SolverOptions opts = automatic;
        opts.low = 6;
        opts.high = 33;
        auto rec = recover(x99_sets, {}, opts);
        assert(rec.size() == 1);
        assert(rec[0].addr_offset.is_hole());
        assert(rec[0].addr_offset.hole_first() == hole_first &&
               rec[0].addr_offset.hole_last() == hole_last);
        assert(rec[0].interleave.enabled());
        assert(rec[0].interleave.ways == 3 && rec[0].interleave.shift == 6 &&
               rec[0].interleave.offset == 0 && rec[0].interleave.raw_channel);
        assert(total_bank_count(rec) == 48);
        assert(count_mismatches(x99_sets, rec).first == 0);

        // In-hole MMIO addresses must be rejected.
        must_fail([&] { bank_id(rec, 0xc0000000ULL); });
        must_fail([&] { bank_id(rec, 0xd8001040ULL); });
        must_fail([&] { bank_id(rec, 0xffffffc0ULL); });

        // All 48 sets must map to 48 distinct global bank IDs across low and high RAM.
        std::set<uint64_t> seen_ids;
        for (const auto& s : x99_sets) {
            const uint64_t bid = bank_id(rec, s[0]);
            assert(bid < 48);
            for (uint64_t a : s) assert(bank_id(rec, a) == bid);
            seen_ids.insert(bid);
        }
        assert(seen_ids.size() == 48);

        // Round-trip write_map / read_map preserves raw_ch and exact bank IDs.
        std::ostringstream oss;
        write_map(oss, rec, true);
        const std::string text = oss.str();
        assert(text.find("raw_ch") != std::string::npos);
        assert(text.find("hole 0xc0000000-0xffffffff") != std::string::npos);
        std::istringstream iss(text);
        const auto rt = read_map(iss);
        assert(rt.size() == 1 && rt[0].interleave.enabled() && rt[0].interleave.raw_channel);
        assert(rt[0].addr_offset.is_hole() &&
               rt[0].addr_offset.hole_first() == hole_first &&
               rt[0].addr_offset.hole_last() == hole_last);
        for (const auto& s : x99_sets) {
            for (uint64_t a : s) assert(bank_id(rt, a) == bank_id(rec, a));
        }

        // Verify hierarchy recovery (12 BGs = 3 channels x 4 BG/ch) on raw_ch region.
        std::vector<std::vector<double>> timings(48, std::vector<double>(48, 0.0));
        for (size_t i = 0; i < 48; ++i) {
            for (size_t j = i + 1; j < 48; ++j) {
                const bool same_ch = (i / 16) == (j / 16);
                const bool same_bg = same_ch && (((i & 0xc) == (j & 0xc)));
                timings[i][j] = timings[j][i] = same_bg ? 48.0 : (same_ch ? 32.0 : 30.0);
            }
        }
        auto rec_h = rec;
        const auto h_res = recover_hierarchy(x99_sets, rec_h, timings, BankGroupOptions());
        assert(h_res.size() == 1 && h_res[0].bank_group.found);
        assert(h_res[0].bank_group.bank_groups == 12); // 3 channels x 4 BGs per channel
        std::set<uint64_t> seen_bgs;
        for (const auto& s : x99_sets) {
            uint64_t bg0 = 0;
            assert(try_bank_group_id(rec_h, s[0], bg0));
            assert(bg0 < 12);
            for (uint64_t a : s) {
                uint64_t bg = 0;
                assert(try_bank_group_id(rec_h, a, bg) && bg == bg0);
            }
            seen_bgs.insert(bg0);
        }
        assert(seen_bgs.size() == 12);
    }

    // =========================================================================
    // Test: Cross-region physical bank aliasing (`alias <ref> [bias]`) for
    // asymmetric Flex Memory (Skylake-style 3-region topology with Ch A
    // spanning Region 0 and Region 2, including nontrivial affine basis + bias).
    // =========================================================================
    {
        // Symmetric zone: [0x0, 0x7fffffff] (2 GiB = 1 GiB Ch A + 1 GiB Ch B)
        //   Ch selector = parity(PA & {6, 12}) (0 -> Ch A, 1 -> Ch B)
        // Asymmetric zone: [0x80000000, 0xbfffffff] (1 GiB, Ch A only)
        //   Channel A has 64 banks (16 BGs, 4 Ranks) spanning both zones.
        //   Channel B has 32 banks (8 BGs, 2 Ranks) in symmetric zone only.
        const uint64_t split_addr = 0x80000000ULL;
        const uint64_t ch_sel = bits({6, 12});

        // Ch A in Region 0 (6 bits: b0..b1 within BG, b2..b3 BG within Rank, b4..b5 Rank).
        const std::vector<uint64_t> f_a0 = {
            bits({14, 18}), bits({15, 19}), // bank-within-BG
            bits({16, 20}), bits({17, 21}), // BG-within-Rank
            bits({7, 13}),  bits({22})      // Rank (4 ranks)
        };
        // Ch B in Region 1 (5 bits: 32 banks, 8 BGs, 2 Ranks).
        const std::vector<uint64_t> f_b1 = {
            bits({14, 18}), bits({15, 19}),
            bits({16, 20}), bits({17, 21}),
            bits({7, 13})
        };
        // Ch A in Region 2 (shifted/permuted hardware wiring + nonzero XOR bias 0x15
        // so Region 2's raw basis requires both linear transform and alias_xor).
        const std::vector<uint64_t> f_a2 = {
            bits({13, 17}), bits({14, 18}),
            bits({15, 19}), bits({16, 20}),
            bits({6, 12}),  bits({21})
        };
        const uint64_t true_bias = 0x15ULL;

        auto eval_bits = [](uint64_t x, const std::vector<uint64_t>& fns) -> uint64_t {
            uint64_t c = 0;
            for (size_t i = 0; i < fns.size(); ++i) {
                if (parity(x & fns[i])) c |= (1ULL << i);
            }
            return c;
        };
        // Invertible linear map on 6-bit local bank color (mixes bits across tiers
        // only within-tier or overall; here keep tier-preserving invertible map:
        // swap b0<->b1, b2'=b2^b3, b4'=b4^b5).
        auto apply_perm = [](uint64_t c) -> uint64_t {
            uint64_t b0 = (c >> 0) & 1, b1 = (c >> 1) & 1;
            uint64_t b2 = (c >> 2) & 1, b3 = (c >> 3) & 1;
            uint64_t b4 = (c >> 4) & 1, b5 = (c >> 5) & 1;
            return (b1 << 0) | (b0 << 1) | ((b2 ^ b3) << 2) | (b3 << 3) |
                   ((b4 ^ b5) << 4) | (b5 << 5);
        };

        std::mt19937_64 rng(0x6700CAFEULL);
        std::vector<std::vector<uint64_t>> flex_sets(96);
        while (true) {
            bool done = true;
            for (const auto& s : flex_sets) {
                if (s.size() < 60) { done = false; break; }
            }
            if (done) break;
            const bool upper = (rng() % 3ULL) == 0ULL;
            if (!upper) {
                const uint64_t pa = (rng() % (split_addr >> 6)) << 6;
                if (parity(pa & ch_sel) == 0) {
                    const uint64_t c = eval_bits(pa, f_a0);
                    if (flex_sets[c].size() < 60) flex_sets[c].push_back(pa);
                } else {
                    const uint64_t c = eval_bits(pa, f_b1);
                    if (flex_sets[64 + c].size() < 60) flex_sets[64 + c].push_back(pa);
                }
            } else {
                const uint64_t pa = split_addr + ((rng() % ((1ULL << 30) >> 6)) << 6);
                const uint64_t c_raw = eval_bits(pa - split_addr, f_a2);
                const uint64_t c = apply_perm(c_raw) ^ true_bias;
                if (flex_sets[c].size() < 60) flex_sets[c].push_back(pa);
            }
        }

        SolverOptions opts = automatic;
        opts.low = 6;
        opts.high = 30;
        auto rec = recover(flex_sets, {}, opts);
        assert(rec.size() == 3);
        size_t alias_count = 0;
        for (const auto& r : rec) {
            if (r.has_alias) ++alias_count;
        }
        assert(alias_count == 1);
        assert(total_bank_count(rec) == 96);
        assert(count_mismatches(flex_sets, rec).first == 0);

        // Every spanning set (0..63) and Ch B set (64..95) must map to a single
        // unique global bank ID in 0..95 across all regions!
        std::set<uint64_t> seen_ids;
        for (size_t si = 0; si < 96; ++si) {
            const uint64_t bid = bank_id(rec, flex_sets[si][0]);
            assert(bid < 96);
            bool saw_low = false, saw_high = false;
            for (uint64_t a : flex_sets[si]) {
                assert(bank_id(rec, a) == bid);
                if (a < split_addr) saw_low = true;
                else saw_high = true;
            }
            if (si < 64) assert(saw_low && saw_high);
            seen_ids.insert(bid);
        }
        assert(seen_ids.size() == 96);

        // Round-trip write_map / read_map preserves alias + xor bias and exact IDs.
        std::ostringstream oss;
        write_map(oss, rec, true);
        const std::string text = oss.str();
        assert(text.find("alias ") != std::string::npos);
        std::istringstream iss(text);
        const auto rt = read_map(iss);
        assert(rt.size() == 3 && total_bank_count(rt) == 96);
        for (const auto& s : flex_sets) {
            for (uint64_t a : s) assert(bank_id(rt, a) == bank_id(rec, a));
        }

        // Verify hierarchy recovery unifies BG (0..23) and Rank (0..5) across the alias!
        // DDR4 streaming-read profile: same-BG (tCCD_L) = 48, cross-rank (tRTRS) = 40,
        // same-rank diff-BG (tCCD_S) = 32, different channel = 30.
        std::vector<std::vector<double>> rd(96, std::vector<double>(96, 0.0));
        for (size_t i = 0; i < 96; ++i) {
            for (size_t j = i + 1; j < 96; ++j) {
                const bool same_ch = (i < 64) == (j < 64);
                const size_t li = (i < 64) ? i : (i - 64);
                const size_t lj = (j < 64) ? j : (j - 64);
                const bool same_rank = same_ch && ((li >> 4) == (lj >> 4));
                const bool same_bg   = same_rank && (((li >> 2) & 3) == ((lj >> 2) & 3));
                rd[i][j] = rd[j][i] = same_bg ? 48.0 : (same_rank ? 32.0 : (same_ch ? 40.0 : 30.0));
            }
        }
        auto rec_h = rec;
        const auto h_res = recover_hierarchy(flex_sets, rec_h, rd, BankGroupOptions());
        assert(h_res.size() == 3);
        std::set<uint64_t> seen_bgs, seen_ranks;
        for (size_t si = 0; si < 96; ++si) {
            uint64_t bg0 = 0, rk0 = 0;
            assert(try_bank_group_id(rec_h, flex_sets[si][0], bg0));
            assert(try_rank_id(rec_h, flex_sets[si][0], rk0));
            assert(bg0 < 24);
            assert(rk0 < 6);
            for (uint64_t a : flex_sets[si]) {
                uint64_t bg = 0, rk = 0;
                assert(try_bank_group_id(rec_h, a, bg) && bg == bg0);
                assert(try_rank_id(rec_h, a, rk) && rk == rk0);
            }
            seen_bgs.insert(bg0);
            seen_ranks.insert(rk0);
        }
        assert(seen_bgs.size() == 24);
        assert(seen_ranks.size() == 6);

        // Verify hierarchy map round-trips with alias preserved.
        std::ostringstream hoss;
        write_map(hoss, rec_h, true);
        std::istringstream hiss(hoss.str());
        const auto hrt = read_map(hiss);
        for (const auto& s : flex_sets) {
            for (uint64_t a : s) {
                uint64_t bg1 = 0, bg2 = 0, rk1 = 0, rk2 = 0;
                assert(bank_id(hrt, a) == bank_id(rec_h, a));
                assert(try_bank_group_id(rec_h, a, bg1) && try_bank_group_id(hrt, a, bg2) && bg1 == bg2);
                assert(try_rank_id(rec_h, a, rk1) && try_rank_id(hrt, a, rk2) && rk1 == rk2);
            }
        }
    }

    std::cout << "Mapping solver and format tests passed\n";
}
