#include <iostream>
#include <stdio.h>
#include <assert.h>
#include <fcntl.h>
#include <stdint.h>
#include <sys/sysinfo.h>
#include <sys/mman.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include <stdlib.h>
#include <map>
#include <list>
#include <utility>
#include <set>
#include <algorithm>
#include <sys/time.h>
#include <sys/resource.h>
#include <iterator>
#include <math.h>
#include <dirent.h>
#include <sys/stat.h>
#include <fstream>
#include <sched.h>
#include <string>
#include "measure.h"
#include "mapping_solver.h"


// ------------ global settings ----------------
int verbosity = 1;
size_t g_page_size;

int g_scale_factor = 1;

// default values
#if defined(__aarch64__)
size_t num_reads_outer = 5;
size_t num_reads_inner = 10; // need amplication due to low timer resolution in ARM64
#else
size_t num_reads_outer = 10;
size_t num_reads_inner = 1;
#endif
size_t mapping_size = (1ULL<<30); // 1GB default
size_t expected_sets = 16;
int g_start_bit = 5; // search start bit
int g_end_bit = 40; // search end bit
char* g_output_file = nullptr;
double g_max_outlier_pct = 1.0; // max % of timing outliers tolerated on fallback (0 = strict)

// ----------------------------------------------

#define MAX_HIST_SIZE 2000

std::vector <std::vector<addrpair>> sets;

int g_pagemap_fd = -1;
void *mapping;
cpu_set_t g_initial_affinity;
bool g_have_initial_affinity = false;
bool g_user_pinned_cpu = false;

// ----------------------------------------------
const char *getCPUModel() {
    static char model[64];
    char *buffer = NULL;
    size_t n, idx;
    FILE *f = fopen("/proc/cpuinfo", "r");
    while (getline(&buffer, &n, f) > 0) {
        idx = 0;
        if (strncmp(buffer, "Model", 5) == 0 || 
            strncmp(buffer, "model name", 10) == 0) 
	    {
            while (buffer[idx] != ':')
                idx++;
            idx += 2;
            strcpy(model, &buffer[idx]);
            idx = 0;
            while (model[idx] != '\n')
                idx++;
            model[idx] = 0;
            break;
        }
    }
    fclose(f);
    return model;
}

// ----------------------------------------------
void setupMapping() {

    // try 1GB huge page
    mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                    MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE |
                    (30 << MAP_HUGE_SHIFT), -1, 0);
    if ((void *)mapping == MAP_FAILED) {
        // try 2MB huge page
        mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                        MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE,
                        -1, 0);
        if ((void *)mapping == MAP_FAILED) {
            // nomal page allocation
            mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS | MAP_POPULATE, -1, 0);
            if ((void *)mapping == MAP_FAILED) {
                perror("alloc failed");
                exit(1);
            } else
                logInfo("small page mapping (%zu KB)\n", g_page_size / 1024);
        } else
            logInfo("%s huge page mapping\n", "2MB");
    } else
        logInfo("%s huge page mapping\n", "1GB");

    assert(mapping != (void *) -1);

    logDebug("%s", "Initialize large memory block...\n");
    for (size_t index = 0; index < mapping_size; index += g_page_size) {
        pointer *temporary =
            reinterpret_cast<pointer *>(static_cast<uint8_t *>(mapping)
                                        + index);
        temporary[0] = index;
    }
    logDebug("%s", " done!\n");
}

// ----------------------------------------------
size_t frameNumberFromPagemap(size_t value) {
    return value & ((1ULL << 55) - 1);
}

pointer getPhysicalAddr(pointer virtual_addr) {
    pointer value;
    off_t offset = (virtual_addr / g_page_size) * sizeof(value);
    int got = pread(g_pagemap_fd, &value, sizeof(value), offset);
    assert(got == 8);

    // Check the "page present" flag.
    assert(value & (1ULL << 63));

    pointer frame_num = frameNumberFromPagemap(value);
    if (frame_num == 0) {
        fprintf(stderr, "Physical page numbers are unavailable in /proc/self/pagemap; "
                        "run with CAP_SYS_ADMIN (usually sudo)\n");
        exit(1);
    }
    return (frame_num * g_page_size) | (virtual_addr & (g_page_size - 1));
}

// ----------------------------------------------
void initPagemap() {
    g_pagemap_fd = open("/proc/self/pagemap", O_RDONLY);
    assert(g_pagemap_fd >= 0);
}

// ----------------------------------------------
uint64_t rdtsc() {
#if defined(__aarch64__)
    uint64_t virtual_timer_value;
    asm volatile("isb");
    asm volatile("mrs %0, cntvct_el0" : "=r" (virtual_timer_value));
    return virtual_timer_value;
#else
    uint64_t a, d;
    asm volatile ("xor %%rax, %%rax\n" "cpuid"::: "rax", "rbx", "rcx", "rdx");
    asm volatile ("rdtscp" : "=a" (a), "=d" (d) : : "rcx");
    a = (d << 32) | a;
    return a;
#endif
}

// ----------------------------------------------
uint64_t rdtsc2() {
#if defined(__aarch64__)
    return rdtsc();
#else
    uint64_t a, d;
    asm volatile ("rdtscp" : "=a" (a), "=d" (d) : : "rcx");
    asm volatile ("cpuid"::: "rax", "rbx", "rcx", "rdx");
    a = (d << 32) | a;
    return a;
#endif
}


static inline void clflush(volatile void *p) {
#if defined(__aarch64__)
    asm volatile("DC CIVAC, %[ad]" : : [ad] "r" (p) : "memory");
#else
    asm volatile("clflush (%0)" : : "r" (p) : "memory");
#endif
}

// ----------------------------------------------
uint64_t getTimingUnscaled(pointer first, pointer second, size_t outer, size_t inner) {
    uint64_t min_res = UINT64_MAX;

    for (size_t i = 0; i < outer; i++) {
        volatile size_t *f = (volatile size_t *) first;
        volatile size_t *s = (volatile size_t *) second;

        *f;
        *s;
        clflush(f);
        clflush(s);

        uint64_t t0 = rdtsc();

        for (size_t j = 0; j < inner; j++) {
            *f;
            *s;
            clflush(f);
            clflush(s);
        }

        uint64_t res = (rdtsc2() - t0);
        if (res < min_res)
            min_res = res;
    }
    return min_res;
}

uint64_t getTiming(pointer first, pointer second) {
    return getTimingUnscaled(first, second, num_reads_outer, num_reads_inner) / g_scale_factor;
}

// Serialized single-address uncached read latency (measures pure memory-controller
// round-trip without second-address overlap masking).
uint64_t getSingleTimingUnscaled(pointer addr, size_t outer, size_t inner) {
    uint64_t min_res = UINT64_MAX;
    volatile size_t *p = (volatile size_t *) addr;

    for (size_t i = 0; i < outer; i++) {
        (void)*p;
        clflush(p);
#if defined(__aarch64__)
        asm volatile("dsb sy" ::: "memory");
#else
        asm volatile("mfence" ::: "memory");
#endif
        uint64_t t0 = rdtsc();
        size_t sink = 0;
        for (size_t j = 0; j < inner; j++) {
            sink += *p;
            clflush(p);
#if defined(__aarch64__)
            asm volatile("dsb sy" ::: "memory");
#else
            asm volatile("mfence" ::: "memory");
#endif
        }
        uint64_t res = (rdtsc2() - t0);
        asm volatile("" : "+r"(sink));
        if (res < min_res)
            min_res = res;
    }
    return min_res;
}

// ----------------------------------------------
void getRandomAddress(pointer *virt, pointer *phys) {
    size_t unit_size = (1ULL << g_start_bit);
    size_t offset = (size_t)(rand() % (mapping_size / unit_size)) * unit_size;
    *virt = (pointer) mapping + offset;
    *phys = getPhysicalAddr(*virt);
}

static bool same_l1d_set(uint64_t pa1, uint64_t pa2);

static std::string read_trimmed_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) return "";
    std::string line;
    std::getline(in, line);
    while (!line.empty() && (line.back() == '\n' || line.back() == '\r' || line.back() == ' '))
        line.pop_back();
    return line;
}

// Discover one online, affinity-allowed CPU per distinct physical cluster / LLC
// topology domain (up to max_domains) using standard Linux sysfs topology files.
// On single-cluster CPUs this returns 1 core (identical to 1D probing); on
// multi-cluster / multi-CCD / multi-socket platforms it returns one vantage core
// per cluster so symmetric memory controllers at equal distance from one cluster
// are separated by another cluster.
static std::vector<int> discover_cluster_cpus(size_t max_domains = 4) {
    std::vector<int> cpus;
    if (g_user_pinned_cpu) return cpus;
    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    if (g_have_initial_affinity) {
        allowed = g_initial_affinity;
    } else if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) {
        return cpus;
    }

    std::set<std::string> seen_domains;
    for (int cpu = 0; cpu < CPU_SETSIZE && cpus.size() < max_domains; ++cpu) {
        if (!CPU_ISSET(cpu, &allowed)) continue;
        const std::string base = "/sys/devices/system/cpu/cpu" + std::to_string(cpu);
        const std::string online = read_trimmed_file(base + "/online");
        if (online == "0") continue;

        const std::string pkg = read_trimmed_file(base + "/topology/physical_package_id");
        const std::string die = read_trimmed_file(base + "/topology/die_id");
        const std::string cluster = read_trimmed_file(base + "/topology/cluster_id");

        // Find the highest-level Data/Unified cache's shared_cpu_list (LLC domain).
        int best_level = -1;
        std::string llc_shared;
        DIR* cdir = opendir((base + "/cache").c_str());
        if (cdir) {
            struct dirent* ent;
            while ((ent = readdir(cdir)) != nullptr) {
                if (strncmp(ent->d_name, "index", 5) != 0) continue;
                const std::string cpath = base + "/cache/" + ent->d_name;
                const std::string type = read_trimmed_file(cpath + "/type");
                if (type != "Data" && type != "Unified") continue;
                const std::string lvl_s = read_trimmed_file(cpath + "/level");
                const int lvl = lvl_s.empty() ? -1 : atoi(lvl_s.c_str());
                if (lvl > best_level) {
                    const std::string sh = read_trimmed_file(cpath + "/shared_cpu_list");
                    if (!sh.empty()) {
                        best_level = lvl;
                        llc_shared = sh;
                    }
                }
            }
            closedir(cdir);
        }

        const std::string key = pkg + "|" + die + "|" + cluster + "|" + llc_shared;
        if (seen_domains.insert(key).second) {
            cpus.push_back(cpu);
        }
    }
    return cpus;
}

static void warmup_clocks(const std::vector<std::vector<addrpair>>& live_sets, double seconds) {
    if (live_sets.size() < 2 || live_sets[0].empty() || live_sets[1].empty()) return;
    struct timespec t_start, t_now;
    clock_gettime(CLOCK_MONOTONIC, &t_start);
    const pointer w0 = live_sets[0][0].first;
    const pointer w1 = live_sets[1][0].first;
    for (size_t iter = 0; iter < 5000; ++iter) {
        getTimingUnscaled(w0, w1, 1, 100);
        if ((iter & 31) == 31) {
            clock_gettime(CLOCK_MONOTONIC, &t_now);
            const double elapsed = double(t_now.tv_sec - t_start.tv_sec) +
                                   1e-9 * double(t_now.tv_nsec - t_start.tv_nsec);
            if (elapsed >= seconds) break;
        }
    }
}

// Probe inter-bank pairwise latencies on live bank sets to detect bank groups
// and sub-channels. Probing is performed per region (avoiding wasted cross-region
// pairs): dense all-pairs for regions with <= 128 banks, or 32 anchors per region
// for larger regions followed by a dense Stage-B BG-representative pass when bank
// groups are detected so Level-2 sub-channel probing has full BG-pair SNR.
static std::vector<std::vector<double>> probe_bank_groups(
    const std::vector<std::vector<addrpair>>& live_sets,
    const drama::BankSets& banks,
    const std::vector<drama::Region>& regions) {
    const size_t n = live_sets.size();
    std::vector<std::vector<double>> timings(n, std::vector<double>(n, 0.0));
    if (n < 4) return timings;

    const size_t bg_inner = std::max<size_t>(num_reads_inner, 50);
    const size_t bg_outer = 2;
    const size_t pairs_per_bank = 3;

    // Warm up CPU/memory clocks for ~250ms so DVFS settles before probing.
    warmup_clocks(live_sets, 0.25);

    auto measure_banks = [&](size_t a, size_t b) -> double {
        const auto& sa = live_sets[a];
        const auto& sb = live_sets[b];
        if (sa.empty() || sb.empty()) return 0.0;
        const size_t attempts = std::min(pairs_per_bank, std::min(sa.size(), sb.size()));
        uint64_t best = UINT64_MAX;
        for (size_t k = 0; k < attempts; ++k) {
            const size_t ia = (k * sa.size()) / attempts;
            size_t ib = (k * sb.size()) / attempts;
            bool found_pair = false;
            for (size_t step = 0; step < sb.size(); ++step) {
                const size_t cand_b = (ib + step) % sb.size();
                if (!same_l1d_set(sa[ia].second, sb[cand_b].second)) {
                    ib = cand_b;
                    found_pair = true;
                    break;
                }
            }
            if (!found_pair && k > 0) continue;
            const uint64_t t = getTimingUnscaled(sa[ia].first, sb[ib].first, bg_outer, bg_inner);
            if (t < best) best = t;
        }
        return (best == UINT64_MAX) ? 0.0 : double(best);
    };

    // Group bank indices by recovered region so we never waste probes across regions.
    std::vector<std::vector<size_t>> region_banks(regions.size());
    for (size_t r = 0; r < regions.size(); ++r) {
        for (size_t i = 0; i < banks.size(); ++i) {
            size_t hits = 0;
            for (auto a : banks[i]) if (regions[r].contains(a)) ++hits;
            if (hits * 2 > banks[i].size()) region_banks[r].push_back(i);
        }
    }

    // Stage A: Per-region pairwise probe (dense for <= 128 banks, 32 anchors/region for > 128).
    std::vector<bool> sparse_region(regions.size(), false);
    for (size_t r = 0; r < regions.size(); ++r) {
        const auto& rb = region_banks[r];
        const size_t nr = rb.size();
        if (nr < 4) continue;
        if (nr <= 128) {
            logInfo("Region %zu: probing %zu x %zu inter-bank timings (inner=%zu)...\n",
                    r, nr, nr, bg_inner);
            for (size_t a = 0; a < nr; ++a) {
                for (size_t b = a + 1; b < nr; ++b) {
                    const size_t ia = rb[a], ib = rb[b];
                    if (timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib);
                    timings[ia][ib] = timings[ib][ia] = t;
                }
            }
        } else {
            sparse_region[r] = true;
            const size_t anchors = 32;
            logInfo("Region %zu: probing %zu anchor banks against %zu banks (inner=%zu)...\n",
                    r, anchors, nr, bg_inner);
            for (size_t k = 0; k < anchors; ++k) {
                const size_t ia = rb[(k * nr) / anchors];
                for (size_t b = 0; b < nr; ++b) {
                    const size_t ib = rb[b];
                    if (ia == ib || timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib);
                    timings[ia][ib] = timings[ib][ia] = t;
                }
            }
        }
    }

    // Stage B: For large (> 128 bank) sparse regions where Stage A recovered bank
    // groups, run a fast dense BG-representative pass (2 banks per BG across all
    // cross-BG pairs) so Level-2 sub-channel detection has full SNR and unbiased
    // per-bank baselines.
    bool any_sparse = false;
    for (bool s : sparse_region) if (s) any_sparse = true;
    if (any_sparse) {
        auto stage1_regions = regions;
        const auto bg_res = drama::recover_bank_groups(banks, stage1_regions, timings);
        for (size_t r = 0; r < regions.size(); ++r) {
            if (!sparse_region[r] || !bg_res[r].found) continue;
            const auto& reg = stage1_regions[r];
            const size_t m = reg.functions.size();
            const size_t within_bits = m - reg.bank_group_bits;
            const size_t reps_per_bg = (bg_res[r].bank_groups <= 64) ? 2 : 1;

            // Collect up to reps_per_bg representative banks per (channel, bg_code).
            std::map<std::pair<uint64_t, uint64_t>, std::vector<size_t>> by_bg;
            for (size_t idx : region_banks[r]) {
                uint64_t pa = 0;
                for (auto a : banks[idx]) if (reg.contains(a)) { pa = a; break; }
                const uint64_t adj = reg.addr_offset.apply(pa);
                const uint64_t ch = (reg.interleave.enabled() && !reg.interleave.has_channel)
                                        ? reg.interleave.channel_of(adj) : 0;
                const uint64_t target = reg.interleave.transform(adj);
                const uint64_t local_code = drama::eval_masks(target, reg.functions);
                const uint64_t bg_code = local_code >> within_bits;
                auto& vec = by_bg[std::make_pair(ch, bg_code)];
                if (vec.size() < reps_per_bg) vec.push_back(idx);
            }

            if (by_bg.size() < 4 || by_bg.size() > 128) continue;
            std::vector<std::pair<std::pair<uint64_t, uint64_t>, size_t>> reps;
            for (const auto& kv : by_bg)
                for (size_t idx : kv.second) reps.push_back(std::make_pair(kv.first, idx));

            logInfo("Region %zu: dense sub-channel probe (%zu reps across %zu bank groups, inner=%zu)...\n",
                    r, reps.size(), by_bg.size(), bg_inner);
            for (size_t a = 0; a < reps.size(); ++a) {
                for (size_t b = a + 1; b < reps.size(); ++b) {
                    if (reps[a].first.first != reps[b].first.first) continue; // same interleave ch
                    if (reps[a].first.second == reps[b].first.second) continue; // skip same BG
                    const size_t ia = reps[a].second, ib = reps[b].second;
                    if (timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib);
                    timings[ia][ib] = timings[ib][ia] = t;
                }
            }
        }
    }
    return timings;
}

// Probe per-bank serialized single-address latencies across one representative
// CPU per distinct topology cluster/LLC domain (automatically falls back to a
// single-core 1D vector on single-cluster systems, and restores original affinity).
static std::vector<std::vector<double>> probe_bank_latencies_multi(
    const std::vector<std::vector<addrpair>>& live_sets) {
    const size_t n = live_sets.size();
    const size_t lat_inner = std::max<size_t>(num_reads_inner, 200);
    const size_t lat_outer = 2;
    const size_t samples_per_bank = 3;

    auto measure_current_cpu = [&]() -> std::vector<double> {
        std::vector<double> latencies(n, 0.0);
        for (size_t a = 0; a < n; ++a) {
            const auto& sa = live_sets[a];
            if (sa.empty()) continue;
            const size_t cnt = std::min(samples_per_bank, sa.size());
            std::vector<double> vals;
            vals.reserve(cnt);
            for (size_t k = 0; k < cnt; ++k) {
                const size_t idx = (k * sa.size()) / cnt;
                vals.push_back(double(getSingleTimingUnscaled(sa[idx].first, lat_outer, lat_inner)));
            }
            latencies[a] = drama::median_double(vals);
        }
        return latencies;
    };

    const auto cpus = discover_cluster_cpus(4);
    std::vector<std::vector<double>> per_cluster;

    if (cpus.size() <= 1) {
        per_cluster.push_back(measure_current_cpu());
    } else {
        cpu_set_t orig_mask;
        CPU_ZERO(&orig_mask);
        const bool have_orig = (sched_getaffinity(0, sizeof(orig_mask), &orig_mask) == 0);
        logInfo("Probing per-bank latencies across %zu CPU clusters/LLC domains...\n", cpus.size());
        for (size_t ci = 0; ci < cpus.size(); ++ci) {
            cpu_set_t pin;
            CPU_ZERO(&pin);
            CPU_SET(cpus[ci], &pin);
            if (sched_setaffinity(0, sizeof(pin), &pin) != 0) continue;
            if (ci > 0) warmup_clocks(live_sets, 0.05);
            per_cluster.push_back(measure_current_cpu());
        }
        if (have_orig) sched_setaffinity(0, sizeof(orig_mask), &orig_mask);
        if (per_cluster.empty()) per_cluster.push_back(measure_current_cpu());
    }

    const size_t dims = per_cluster.size();
    std::vector<std::vector<double>> bank_vecs(n, std::vector<double>(dims, 0.0));
    for (size_t a = 0; a < n; ++a)
        for (size_t c = 0; c < dims; ++c)
            bank_vecs[a][c] = per_cluster[c][a];
    return bank_vecs;
}

// Solve both live timing sets and explicitly supplied offline sets through the
// same verified solver. Do not open the output until recovery has succeeded.
static int solve_mapping(const drama::BankSets& banks,
                         const std::vector<drama::Region>& ranges, bool automatic,
                         const std::vector<std::vector<addrpair>>* live_sets = nullptr,
                         bool detect_bank_groups = false) {
    try {
        drama::SolverOptions options;
        options.low = g_start_bit;
        options.high = g_end_bit;
        options.automatic = automatic;
        options.max_outlier_rate = 0.0;
        logInfo("Recovering mappings from %zu same-bank sets\n", banks.size());
        fflush(stdout);
        std::vector<drama::Region> recovered;
        bool used_outlier_tolerance = false;
        try {
            recovered = drama::recover(banks, ranges, options);
        } catch (const std::exception&) {
            if (g_max_outlier_pct <= 0.0) throw;
            options.max_outlier_rate = g_max_outlier_pct / 100.0;
            recovered = drama::recover(banks, ranges, options);
            used_outlier_tolerance = true;
        }
        bool sectioned = automatic || !ranges.empty();
        for (const auto& region : recovered) {
            if (region.addr_offset.enabled() || region.interleave.enabled() ||
                !region.selectors.empty() || region.first != 0 || region.last != UINT64_MAX) {
                sectioned = true;
                break;
            }
        }
        if (used_outlier_tolerance) {
            const auto stats = drama::count_mismatches(banks, recovered);
            const double pct = stats.second ? (100.0 * double(stats.first) / double(stats.second)) : 0.0;
            fprintf(stderr, "Note: strict recovery failed; recovered mapping with %zu/%zu (%.2f%%) "
                            "timing outliers excluded.\n", stats.first, stats.second, pct);
        }
        if (detect_bank_groups && live_sets && live_sets->size() == banks.size() && banks.size() >= 4) {
            const auto bg_timings = probe_bank_groups(*live_sets, banks, recovered);
            const auto bank_lat_vecs = probe_bank_latencies_multi(*live_sets);
            const auto hier_results = drama::recover_hierarchy(
                banks, recovered, bg_timings, drama::BankGroupOptions(), nullptr, &bank_lat_vecs);
            size_t hier_regions = 0;
            for (size_t r = 0; r < hier_results.size(); ++r) {
                const auto& h = hier_results[r];
                if (!h.diag.empty()) {
                    logInfo("Region %zu hierarchy diag:\n%s", r, h.diag.c_str());
                }
                if (!h.bank_group.found && !h.subchannel_found && !h.channel_found) continue;
                ++hier_regions;
                if (h.bank_group.found) {
                    printf("Region %zu: detected %llu bank groups (%zu banks/group; "
                           "same-BG delta %+.1f vs diff-BG max %+.1f, pair sep %.1f%%)\n",
                           r, (unsigned long long)h.bank_group.bank_groups,
                           h.bank_group.banks_per_group, h.bank_group.in_group_median,
                           h.bank_group.out_group_max, 100.0 * h.bank_group.pair_separation);
                }
                if (h.subchannel_found) {
                    printf("Region %zu: detected %llu subchannels (%zu groups/subchannel; "
                           "delta %+.1f vs diff max %+.1f)\n",
                           r, (unsigned long long)h.subchannels,
                           h.groups_per_subchannel, h.subchannel_delta, h.subchannel_out_max);
                }
                if (h.channel_found) {
                    printf("Region %zu: detected %llu channels / memory controllers "
                           "(min controller gap %.1f, within-controller spread %.1f)\n",
                           r, (unsigned long long)h.channels,
                           h.channel_min_gap, h.channel_within_spread);
                }
            }
            if (hier_regions == 0) {
                printf("DRAM hierarchy timing separation not detected; writing bank mapping only.\n");
            }
        }
        drama::write_map(std::cout, recovered, sectioned);
        const char* filename = g_output_file ? g_output_file : "map.txt";
        std::ofstream output(filename);
        if (!output) throw std::runtime_error(std::string("cannot open output file: ") + filename);
        drama::write_map(output, recovered, sectioned);
        output.close();
        if (!output) throw std::runtime_error(std::string("cannot write output file: ") + filename);
        printf("Verified bank mapping saved to %s (%zu region%s)\n",
               filename, recovered.size(), recovered.size() == 1 ? "" : "s");
        return 0;
    } catch (const std::exception& error) {
        fprintf(stderr, "Mapping recovery failed: %s\n", error.what());
        return 1;
    }
}

static bool parse_set_filename_num(const std::string& name, uint64_t& num_out) {
    if (name.size() < 8 || name.compare(0, 3, "set") != 0 ||
        name.compare(name.size() - 4, 4, ".txt") != 0)
        return false;
    const std::string digits = name.substr(3, name.size() - 7);
    if (digits.empty()) return false;
    for (char ch : digits)
        if (ch < '0' || ch > '9') return false;
    try {
        size_t used = 0;
        num_out = std::stoull(digits, &used, 10);
        return used == digits.size();
    } catch (const std::exception&) {
        return false;
    }
}

static std::vector<std::string> expand_set_inputs(const std::vector<std::string>& inputs) {
    std::vector<std::string> files;
    for (const auto& path : inputs) {
        struct stat st;
        if (stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode)) {
            DIR* dir = opendir(path.c_str());
            if (!dir) throw std::runtime_error("cannot open directory: " + path);
            std::vector<std::pair<uint64_t, std::string>> entries;
            struct dirent* ent;
            while ((ent = readdir(dir)) != nullptr) {
                uint64_t num = 0;
                const std::string name(ent->d_name);
                if (!parse_set_filename_num(name, num)) continue;
                std::string full = path;
                if (!full.empty() && full.back() != '/') full += '/';
                full += name;
                entries.push_back(std::make_pair(num, std::move(full)));
            }
            closedir(dir);
            if (entries.empty())
                throw std::runtime_error("no set*.txt files found in directory: " + path);
            std::sort(entries.begin(), entries.end());
            for (auto& kv : entries) files.push_back(std::move(kv.second));
        } else {
            files.push_back(path);
        }
    }
    return files;
}

static drama::BankSets read_sets(const std::vector<std::string>& inputs) {
    const std::vector<std::string> filenames = expand_set_inputs(inputs);
    drama::BankSets banks;
    for (const auto& filename : filenames) {
        std::ifstream input(filename);
        if (!input) throw std::runtime_error("cannot open set file: " + filename);
        std::vector<uint64_t> bank;
        std::string line;
        size_t line_number = 0;
        while (std::getline(input, line)) {
            ++line_number;
            line = drama::trim(line.substr(0, line.find('#')));
            if (line.empty()) continue;
            try { bank.push_back(drama::number(line)); }
            catch (const std::exception& error) {
                throw std::runtime_error(filename + ":" + std::to_string(line_number) + ": " + error.what());
            }
        }
        if (input.bad()) throw std::runtime_error("cannot read set file: " + filename);
        if (bank.empty()) throw std::runtime_error("empty set file: " + filename);
        banks.push_back(std::move(bank));
    }
    return banks;
}

static uint64_t l1d_set_mask = 0;
static bool l1d_filter_enabled = false;
static bool enable_l1d_filter = true;

static void init_l1d_set_mask(int cpu)
{
    l1d_set_mask = 0;
    l1d_filter_enabled = false;
    const std::string cache_path = "/sys/devices/system/cpu/cpu" +
                                   std::to_string(cpu) + "/cache";
    DIR *cache_dir = opendir(cache_path.c_str());
    if (cache_dir) {
        struct dirent *entry;
        while ((entry = readdir(cache_dir)) != nullptr) {
            if (strncmp(entry->d_name, "index", 5) != 0) continue;
            const std::string path = cache_path + "/" + entry->d_name + "/";
            unsigned int level;
            std::string type;
            uint64_t line_size, num_sets;
            if (!(std::ifstream(path + "level") >> level) || level != 1 ||
                !(std::ifstream(path + "type") >> type) ||
                (type != "Data" && type != "Unified")) continue;
            if (!(std::ifstream(path + "coherency_line_size") >> line_size) ||
                !(std::ifstream(path + "number_of_sets") >> num_sets)) continue;

            // A contiguous index requires power-of-two geometry. Guard the
            // product as well, since it defines the end of the index field.
            if (line_size == 0 || (line_size & (line_size - 1)) != 0 ||
                num_sets == 0 || (num_sets & (num_sets - 1)) != 0 ||
                num_sets > UINT64_MAX / line_size) continue;

            // Assumes conventional contiguous set indexing, not a hashed index.
            l1d_set_mask = (num_sets - 1) * line_size;
            l1d_filter_enabled = true;
            logInfo("CPU %d L1D: line size %llu bytes, %llu sets, set mask 0x%llx\n",
                    cpu, (unsigned long long)line_size,
                    (unsigned long long)num_sets, (unsigned long long)l1d_set_mask);
            break;
        }
        closedir(cache_dir);
    }
    if (!l1d_filter_enabled) {
        logWarning("Cannot determine L1D set bits for CPU %d from sysfs; "
                   "same-L1D-set filtering disabled\n", cpu);
    }
}

static inline bool same_l1d_set(uint64_t pa1, uint64_t pa2)
{
    return l1d_filter_enabled && ((pa1 ^ pa2) & l1d_set_mask) == 0;
}

void usage()
{
    printf("Usage: measure [options]\n");
    printf("Options:\n");
    printf("  -b <start_bit>      Starting bit for function search (default: 5)\n");
    printf("  -e <end_bit>        Ending bit for function search (default: 40)\n");
    printf("  -c <cpu_affinity>   CPU core to bind to (default: 0)\n");
    printf("  -g <mapping_size>   Size of memory mapping in GB (default: 1GB)\n");
    printf("  -m <mapping_size>   Size of memory mapping in MB (default: 1024)\n");
    printf("  -r <scale_factor>   Scale factor for timing results (default: 1)\n");
    printf("  -i <num_reads_outer> Number of outer loop reads for timing (default: 10)\n");
    printf("  -j <num_reads_inner> Number of inner loop reads for timing (default: 1, use higher for ARM64)\n");
    printf("  -s <expected_sets>  Expected number of sets to find (default: 16)\n");
    printf("  -q <quit_sets>      Quit early after finding this many sets (default: -1, meaning find all expected sets)\n");
    printf("  -t <samebank_threshold> Threshold in cycles to separate same-bank from different-bank timings (default: auto-detect)\n");
    printf("  -T <val_tolerance>  Validation tolerance in cycles below threshold (0=strict, default: auto 2%%, min 1)\n");
    printf("  -v <verbosity>      Verbosity level (0=silent, higher=more verbose, default: 1)\n");
    printf("  -f <output_file>    Output file to save discovered bank functions (default `map.txt`)\n");
    printf("  -n <max_noise_pct>  Max %% of timing outlier addresses to tolerate on fallback (0=strict, default: 1.0)\n");
    printf("  -A                  Automatically discover range/bit-selected mapping regions\n");
    printf("  -R <start:end>      Restrict to an inclusive physical range (repeatable, hex or decimal)\n");
    printf("  -I <file|dir>       Solve saved same-bank set files or a directory of set*.txt without measuring (repeatable; accepts trailing files/globs)\n");
    printf("  -L                  Disable same-L1D-set filtering\n");
    printf("  -V                  Disable set validation\n");
    printf("  -G                  Disable bank-group / channel hierarchy detection\n");
    printf("  -P <map_file>       Probe DRAM hierarchy directly using an existing map file\n");
}

// ----------------------------------------------
int main(int argc, char *argv[]) {
    size_t tries, t;
    std::set <addrpair> addr_pool;
    std::map<int, std::list<addrpair> > timing;
    size_t hist[MAX_HIST_SIZE];
    int c;
#if defined(__aarch64__)
    int samebank_threshold = 0; // 0: use gap search (default), >0: use this value as threshold, -2: use k-means clustering
#else
    int samebank_threshold = -2; // k-means clustering works better on x86
#endif
    int cpu_affinity = -1;
    int target_n = 125; // target number of addresses per set
    int quit_sets = -1; // number of sets to quit early
    int validation_tolerance = -1; // -1: auto (2% of threshold, min 1), >=0: cycles below threshold
    bool validate_sets = true;
    bool duplicate_check = true;
    bool detect_bank_groups = true;
    bool automatic_regions = false;
    std::vector<drama::Region> physical_ranges;
    std::vector<std::string> input_sets;
    std::string probe_map_file;

    // print the commandline used
    printf("Command:");
    for (int i = 0; i < argc; i++) {
        printf(" %s", argv[i]);
    }
    printf("\n");

    while ((c = getopt(argc, argv, "b:c:e:r:g:m:i:j:k:s:q:t:T:v:f:n:R:I:P:ALVDGh")) != -1) {
        switch (c) {
        case 'b':
            g_start_bit = atoi(optarg);
            break;
        case 'e':
            g_end_bit = atoi(optarg);
            break;
        case 'c':
            cpu_affinity = atoi(optarg);
            break;
        case 'g':
            mapping_size = atol(optarg) * 1024 * 1024 * 1024;
            break;
        case 'm':
            mapping_size = atol(optarg) * 1024 * 1024;
            break;
        case 'r':
            g_scale_factor = atoi(optarg);
            break;
        case 'i':
            num_reads_outer = atol(optarg);
            break;
        case 'j':
            num_reads_inner = atol(optarg);
            break;
        case 'k':
            target_n = atoi(optarg);
            break;
        case 's':
            expected_sets = atoi(optarg);
            break;
        case 'q':
            quit_sets = atoi(optarg);
            break;
        case 't':
            samebank_threshold = atoi(optarg);
            break;
        case 'T': {
            char *end = nullptr;
            long val = strtol(optarg, &end, 10);
            if (!optarg[0] || (end && *end != '\0') || val < 0 || val > MAX_HIST_SIZE) {
                fprintf(stderr, "Invalid -T validation tolerance: %s (expected 0..%d)\n",
                        optarg, MAX_HIST_SIZE);
                return 1;
            }
            validation_tolerance = (int)val;
            break;
        }
        case 'v':
            verbosity = atoi(optarg);
            break;
        case 'f':
            g_output_file = optarg;
            break;
        case 'n': {
            char *end = nullptr;
            g_max_outlier_pct = strtod(optarg, &end);
            if (!optarg[0] || (end && *end != '\0') || g_max_outlier_pct < 0.0 || g_max_outlier_pct >= 50.0) {
                fprintf(stderr, "Invalid -n noise percentage: %s (expected 0..50)\n", optarg);
                return 1;
            }
            break;
        }
        case 'A':
            automatic_regions = true;
            break;
        case 'R':
            try { physical_ranges.push_back(drama::range(optarg)); }
            catch (const std::exception& error) {
                fprintf(stderr, "Invalid -R range: %s\n", error.what());
                return 1;
            }
            break;
        case 'I':
            input_sets.push_back(optarg);
            break;
        case 'P':
            probe_map_file = optarg;
            break;
        case 'L':
            enable_l1d_filter = false;
            break;
        case 'V':
            validate_sets = false;
            break;
        case 'D':
            duplicate_check = false;
            break;
        case 'G':
            detect_bank_groups = false;
            break;
        case 'h':
            usage();
            exit(0);
            break;
        default:
            usage();
            exit(1);
            break;
        }
    }

    if (!input_sets.empty()) {
        while (optind < argc) {
            input_sets.push_back(argv[optind++]);
        }
    }

    if (optind != argc || g_start_bit < 0 || g_end_bit > 63 || g_start_bit > g_end_bit ||
        expected_sets < 2 || expected_sets > 1048576 || target_n < 8 || g_scale_factor <= 0 ||
        num_reads_outer == 0 || num_reads_inner == 0 ||
        (input_sets.empty() && (g_start_bit > 30 || mapping_size < 4096 ||
                               mapping_size < (1ULL << g_start_bit)))) {
        fprintf(stderr, "Invalid arguments: check search bits, sample counts, timing loops, and mapping size\n");
        return 1;
    }
    std::sort(physical_ranges.begin(), physical_ranges.end(),
              [](const drama::Region& a, const drama::Region& b) { return a.first < b.first; });
    for (size_t i = 1; i < physical_ranges.size(); ++i) {
        if (physical_ranges[i].first <= physical_ranges[i - 1].last) {
            fprintf(stderr, "Input physical ranges overlap\n");
            return 1;
        }
    }
    if (!input_sets.empty()) {
        try { return solve_mapping(read_sets(input_sets), physical_ranges, automatic_regions); }
        catch (const std::exception& error) {
            fprintf(stderr, "Cannot load saved sets: %s\n", error.what());
            return 1;
        }
    }

    srand(time(NULL));
    g_page_size = sysconf(_SC_PAGESIZE);
    initPagemap();
    setupMapping();

    logInfo("Mapping has %zu MB\n", mapping_size / 1024 / 1024);

    logDebug("CPU: %s\n", getCPUModel());
    logDebug("Number of reads: %lu x %lu\n", num_reads_outer, num_reads_inner);
    logDebug("Expected sets: %lu\n", expected_sets);

    // Save initial CPU affinity mask before pinning to a single core so
    // multi-cluster hierarchy probing can still discover sibling CPU clusters.
    CPU_ZERO(&g_initial_affinity);
    g_have_initial_affinity = (sched_getaffinity(0, sizeof(g_initial_affinity), &g_initial_affinity) == 0);
    g_user_pinned_cpu = (cpu_affinity >= 0);

    // affinity to core cpu_affinity
    if (cpu_affinity < 0) {
        cpu_affinity = 0;
    }
    logInfo("Setting CPU affinity to core %d\n", cpu_affinity);
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(cpu_affinity, &set);
    if (sched_setaffinity(0, sizeof(cpu_set_t), &set) != 0) {
        perror("sched_setaffinity");
        exit(1);
    }
    if (enable_l1d_filter) {
        init_l1d_set_mask(cpu_affinity);
    }
    // set high priority
    int prio = -20;
    logInfo("Setting priority to %d\n", prio);
    if (setpriority(PRIO_PROCESS, 0, prio) != 0) {
        perror("setpriority");
        exit(1);
    }

    // Fast hierarchy-only probe mode (-P <map_file>): bin live addresses from the
    // allocated mapping by their known bank_id in <map_file> and run hierarchy
    // recovery directly without re-discovering same-bank sets.
    if (!probe_map_file.empty()) {
        std::vector<drama::Region> loaded;
        try {
            std::ifstream in(probe_map_file);
            if (!in) throw std::runtime_error("cannot open map file: " + probe_map_file);
            loaded = drama::read_map(in);
        } catch (const std::exception& error) {
            fprintf(stderr, "Cannot load map file: %s\n", error.what());
            munmap(mapping, mapping_size);
            return 1;
        }
        std::map<uint64_t, std::vector<addrpair>> by_bank;
        const size_t step = 64;
        const size_t max_per_bank = 16;
        for (size_t off = 0; off < mapping_size; off += step) {
            const pointer va = reinterpret_cast<pointer>(mapping) + off;
            const pointer pa = getPhysicalAddr(va);
            uint64_t bid = 0;
            try { bid = drama::bank_id(loaded, pa); }
            catch (const std::exception&) { continue; }
            auto& vec = by_bank[bid];
            if (vec.size() < max_per_bank) vec.push_back(addrpair(va, pa));
        }
        drama::BankSets pbanks;
        std::vector<std::vector<addrpair>> plive;
        for (auto& kv : by_bank) {
            if (kv.second.empty()) continue;
            std::vector<uint64_t> phys;
            phys.reserve(kv.second.size());
            for (const auto& ap : kv.second) phys.push_back(ap.second);
            pbanks.push_back(std::move(phys));
            plive.push_back(std::move(kv.second));
        }
        logInfo("Loaded %zu banks from %s across %zu MB mapping\n",
                pbanks.size(), probe_map_file.c_str(), mapping_size / 1024 / 1024);
        const auto bg_timings = probe_bank_groups(plive, pbanks, loaded);
        const auto bank_lat_vecs = probe_bank_latencies_multi(plive);
        const auto hier_results = drama::recover_hierarchy(
            pbanks, loaded, bg_timings, drama::BankGroupOptions(), nullptr, &bank_lat_vecs);
        for (size_t r = 0; r < hier_results.size(); ++r) {
            const auto& h = hier_results[r];
            if (!h.diag.empty()) logInfo("Region %zu hierarchy diag:\n%s", r, h.diag.c_str());
            if (h.bank_group.found) {
                printf("Region %zu: detected %llu bank groups (%zu banks/group; "
                       "same-BG delta %+.1f vs diff-BG max %+.1f, pair sep %.1f%%)\n",
                       r, (unsigned long long)h.bank_group.bank_groups,
                       h.bank_group.banks_per_group, h.bank_group.in_group_median,
                       h.bank_group.out_group_max, 100.0 * h.bank_group.pair_separation);
            }
            if (h.subchannel_found) {
                printf("Region %zu: detected %llu subchannels (%zu groups/subchannel; "
                       "delta %+.1f vs diff max %+.1f)\n",
                       r, (unsigned long long)h.subchannels,
                       h.groups_per_subchannel, h.subchannel_delta, h.subchannel_out_max);
            }
            if (h.channel_found) {
                printf("Region %zu: detected %llu channels / memory controllers "
                       "(min controller gap %.1f, within-controller spread %.1f)\n",
                       r, (unsigned long long)h.channels,
                       h.channel_min_gap, h.channel_within_spread);
            }
        }
        bool sectioned = loaded.size() > 1;
        for (const auto& reg : loaded)
            if (reg.first != 0 || reg.last != UINT64_MAX || reg.addr_offset.enabled() ||
                reg.interleave.enabled() || !reg.selectors.empty())
                sectioned = true;
        drama::write_map(std::cout, loaded, sectioned);
        munmap(mapping, mapping_size);
        return 0;
    }

    pointer first, second;
    pointer first_phys, second_phys;
    pointer base, base_phys;

    int found_sets = 0;
    int found_siblings = 0;

    tries = expected_sets * target_n; // #of address samples to try.

    // build address pool
    if (mapping_size / (1ULL << g_start_bit) < tries) {
        fprintf(stderr, "Memory mapping is too small for the requested address pool\n");
        return 1;
    }
    size_t attempts = 0;
    while (addr_pool.size() < tries) {
        if (++attempts > tries * 1000) {
            fprintf(stderr, "Cannot sample enough addresses in the requested physical ranges; "
                            "increase -g/-m or change -R\n");
            return 1;
        }
        getRandomAddress(&second, &second_phys);
        bool include = physical_ranges.empty();
        for (const auto& region : physical_ranges) include |= region.contains(second_phys);
        if (include) addr_pool.insert(std::make_pair(second, second_phys));
    }

    auto ait = addr_pool.begin();
    base = ait->first;
    base_phys = ait->second;

    logDebug("Address pool size: %lu\n", addr_pool.size());

    // row hit timing
    t = getTiming(base, base ^ 64);
    logInfo("Average ROW hit cycles: %ld \n", t);

    int failed;
    uint64_t measure_count = 0;

    std::vector<int> set_thresholds;

    while (found_sets < expected_sets) {
        failed = 0;
        int dup_skips = 0;
    search_set:
        for (size_t i = 0; i < MAX_HIST_SIZE; ++i) hist[i] = 0;
        if (addr_pool.empty()) break;
        if (failed >= 10) {
            logWarning("%s\n", "Couldn't find set after 10 tries, giving up, sorry!");
            break;
        }

        // choose base address from remaining addresses
        auto ait = addr_pool.begin();
        std::advance(ait, rand() % addr_pool.size());
        base = ait->first;
        base_phys = ait->second;

        // verify that base address is not already in any of the found sets
        // using a stable threshold across sets and multiple non-L1D-colliding
        // probes per set (avoids single-set threshold spikes and sub-bank
        // latency variation hiding a duplicate bank).
        if (duplicate_check && found_sets > 0) {
            const int ref_threshold = (samebank_threshold > 0)
                                          ? samebank_threshold
                                          : median_threshold(set_thresholds);
            logDebug("Verifying base address 0x%lx against %d found sets (ref_threshold=%d)...\n",
                     base, found_sets, ref_threshold);

            for (size_t s = 0; s < (size_t)found_sets; s++) {
                if (sets[s].empty()) continue;
                const int set_th = (samebank_threshold > 0)
                                       ? samebank_threshold
                                       : std::min(set_thresholds[s], ref_threshold);
                const int dup_tol = (validation_tolerance >= 0)
                                        ? validation_tolerance
                                        : std::max(1, set_th / 50);
                const int dup_th = (set_th > dup_tol) ? (set_th - dup_tol) : 0;

                size_t probe_indices[3] = {0, sets[s].size() / 2, sets[s].size() - 1};
                size_t num_candidates = (sets[s].size() >= 3) ? 3 : sets[s].size();
                if (num_candidates == 2) probe_indices[1] = 1;

                int probed = 0;
                int hits = 0;
                pointer hit_virt = 0;
                uint64_t hit_timing = 0;
                for (size_t pi = 0; pi < num_candidates; ++pi) {
                    const addrpair &cand = sets[s][probe_indices[pi]];
                    if (same_l1d_set(base_phys, cand.second)) continue;
                    uint64_t probe_t = getTiming(base, cand.first);
                    probed++;
                    if (probe_t >= (uint64_t)dup_th) {
                        hits++;
                        if (hits == 1) {
                            hit_virt = cand.first;
                            hit_timing = probe_t;
                        }
                    }
                }
                if (probed == 0) {
                    uint64_t probe_t = getTiming(base, sets[s][0].first);
                    probed = 1;
                    if (probe_t >= (uint64_t)dup_th) {
                        hits = 1;
                        hit_virt = sets[s][0].first;
                        hit_timing = probe_t;
                    }
                }

                bool is_dup = (hits >= 2) || (probed == 1 && hits == 1);
                if (!is_dup && hits == 1 && probed >= 2) {
                    // Confirm single-probe hit once to distinguish a genuine
                    // sub-bank hit from a one-off timing glitch.
                    uint64_t confirm_t = getTiming(base, hit_virt);
                    if (confirm_t >= (uint64_t)dup_th) {
                        is_dup = true;
                        hit_timing = confirm_t;
                    }
                }
                if (is_dup) {
                    logError("Base address 0x%lx is in the same bank as set %zu (timing: %lu >= %d, hits=%d/%d), skipping...\n",
                             base, s, hit_timing, dup_th, hits, probed);
                    addr_pool.erase(ait);
                    if (++dup_skips >= 200) {
                        logWarning("%s\n", "Too many duplicate base addresses skipped, giving up!");
                        break;
                    }
                    goto search_set;
                }
            }
            if (dup_skips >= 200) break;
        }

        failed++;

        // remove base address from pool to avoid reusing it
        addr_pool.erase(ait);

        printf("Searching for set %d (try %d): base_phy=0x%lx\n",
                found_sets + 1, failed, base_phys);
        timing.clear();

        auto pool_it = addr_pool.begin();
        // iterate over the addr_pool and measure access times
        measure_count = 0;

        while (pool_it != addr_pool.end()) {

            first = pool_it->first;
            first_phys = pool_it->second;

            // avoid measuring addresses that are in the same L1D cache set as the base address
            if (same_l1d_set(base_phys, first_phys)) {
                ++pool_it;
                continue;  // Leave candidate in the pool.
            }

            // measure timing
            t = getTiming(base, first);
            measure_count++;

            // sched_yield();
            // store virtual+physical pair: (virtual, physical)
            timing[t].push_back(std::make_pair(first, first_phys));

            // advance iterator
            pool_it++;
        }
        printf("Measured %lu addresses\n", measure_count);

        // add rowhit timing sample to ensure at least one rowhit timing is present in the histogram
        t = getTiming(base, base ^ 64);
        timing[t].push_back(std::make_pair(base, base_phys));

        // identify sets -> must be on the right, separated in the histogram
        std::vector <addrpair> new_set; // virtual and physical address pairs of the identified set
        std::map < int, std::list < addrpair > > ::iterator hit;
        int min = MAX_HIST_SIZE;
        int max = 0;
        int max_v = 0;
        for (hit = timing.begin(); hit != timing.end(); hit++) {
	        assert(hit->first < MAX_HIST_SIZE);
            hist[hit->first] = hit->second.size();
            if (hit->first > max)
                max = hit->first;
            if (hit->first < min)
                min = hit->first;
            if (hit->second.size() > max_v)
                max_v = hit->second.size();
        }
        logDebug("Timing histogram: min: %d max: %d max_v: %d\n", min, max, max_v);

        // scale histogram
        double scale_v = (double) (100.0)
                         / (max_v > 0 ? (double) max_v : 100.0);
        assert(scale_v >= 0);

        // print histogram
        for (size_t i = min; i <= max; i++) {
            printf("%03zu: %4zu ", i, hist[i]);
            assert(hist[i] >= 0);
            for (size_t j = 0; j < hist[i] * scale_v && j < 80; j++) {
                printf("#");
            }

            printf("\n");
        }

        // find separation
        int empty = 0, found = 0; // found is the threshold to separate same-bank from different-bank timings

        if (samebank_threshold > 0) {
            found = samebank_threshold;
        } else if (samebank_threshold == -2) {
            const KMeansThreshold km = find_kmeans_threshold(hist, min, max);
            found = km.threshold;
            logDebug("K-means clustering found threshold at %d (cluster1: %.2f, cluster2: %.2f, iterations: %d)\n",
                        found, km.cluster1, km.cluster2, km.iterations);
        } else {
            // find a gap of at least 5 empty bins, starting from the right (high cycle counts)
            for (int i = max; i >= min; i--) {
                if (hist[i] <= 1)
                    empty++;
                else
                    empty = 0;
                if (empty >= 5) {
                    found = i + empty;
                    break;
                }
            }
        }

        if (!found) {
            logWarning("%s\n", "No set found, trying again...");
            goto search_set;
        }

        new_set.push_back(std::make_pair(base, base_phys)); // this is needed. another bug in the original code

        // remove found addresses from pool
        for (hit = timing.begin(); hit != timing.end(); hit++) {
            if (hit->first >= found && hit->first <= max) {
                for (std::list<addrpair>::iterator it = hit->second.begin();
                     it != hit->second.end(); it++) {
                    new_set.push_back(*it);
                }
            }
        }

	printf("found(cycles): %d newset_sz: %lu (expected_sz: %lu) pool_sz: %lu\n",
            found, new_set.size(), tries/expected_sets, addr_pool.size());

        if (new_set.size() < 8 ||
            (!automatic_regions && physical_ranges.empty() &&
             new_set.size() <= tries / expected_sets * 0.1)) {
            logWarning("Set must be wrong, contains too few addresses (%lu). Try again...\n", new_set.size());
            goto search_set;
        }
        if (!automatic_regions && physical_ranges.empty() && new_set.size() > tries / expected_sets * 2) {
	        logWarning("Set must be wrong, contains too many addresses (expected: %lu/found: %ld). Try again...\n", tries / expected_sets, new_set.size());
            goto search_set;
        }

        if (validate_sets) {
            // validate if all addresses in the new set are indeed same-bank
            int tol = (validation_tolerance >= 0) ? validation_tolerance : std::max(1, found / 50);
            int val_threshold = (found > tol) ? (found - tol) : 0;
            logDebug("Validating set with %lu addresses (threshold: %d, tolerance: %d)...\n",
                     new_set.size(), val_threshold, tol);
            for (size_t i = 1; i < new_set.size(); i++) {
                // re-measure timing (exclude base address at index 0)
                t = getTiming(base, new_set[i].first);
                if (t < (size_t)val_threshold) {
                    logWarning("Validation failed: address 0x%lx has timing %lu < %d (found=%d, tol=%d). removing it from the set\n",
                               new_set[i].first, t, val_threshold, found, tol);
                    // remove it from the new set
                    new_set.erase(new_set.begin() + i);
                    i--;
                }
            }
            logDebug("Validation done. New set size: %lu\n", new_set.size());
        }
        if (new_set.size() < 8) {
            logWarning("Validated set has too few addresses (%zu), trying again\n", new_set.size());
            goto search_set;
        }
        // remove found addresses from pool
        logDebug("Removing found addresses from pool (%lu) -->", addr_pool.size());
        for (auto it = addr_pool.begin(); it != addr_pool.end();) {
            int erased = 0;
            for (auto nit = new_set.begin(); nit != new_set.end(); nit++) {
                if (*nit == *it) {
                    it = addr_pool.erase(it);
                    erased = 1;
                    break;
                }
            }
            if (!erased) {
                it++;
            }
        }
        logDebug(" %lu\n", addr_pool.size());

        set_thresholds.push_back(found);

        // save identified set if one was found
        sets.push_back(new_set);
        found_siblings += new_set.size();

        found_sets++;
        if (quit_sets > 0 && found_sets >= quit_sets) {
            logInfo("Quitting early after finding %d sets as requested.\n", quit_sets);
            break;
        }
    }
    printf("Done measuring. found_sets: %d found_siblings: %d\n",
             found_sets, found_siblings);

    for (int set = 0; set < sets.size(); set++) {
        logInfo("Set %d: count: %ld\n",
                set + 1, sets[set].size());
        char filename[100];
        sprintf(filename, "set%d.txt", set + 1);
        FILE *f = fopen(filename, "w"); // overwrite if file exists
        if (!f) {
            logWarning("Cannot open file %s for writing\n", filename);
            continue;
        }
        for (int j = 0; j < sets[set].size(); j++) {
            fprintf(f, "  0x%lx\n", sets[set][j].second);
        }
        fclose(f);
    }

    if (quit_sets <= 0 && size_t(found_sets) != expected_sets) {
        fprintf(stderr, "Did not find all expected banks; increase sampling coverage or check "
                        "-s and the timing threshold. The map will not be replaced.\n");
        munmap(mapping, mapping_size);
        close(g_pagemap_fd);
        return 1;
    }

    drama::BankSets banks;
    for (const auto& set : sets) {
        std::vector<uint64_t> bank;
        for (const auto& address : set) bank.push_back(address.second);
        banks.push_back(std::move(bank));
    }
    const int result = solve_mapping(banks, physical_ranges, automatic_regions,
                                     &sets, detect_bank_groups);
    munmap(mapping, mapping_size);
    close(g_pagemap_fd);
    return result;
}
