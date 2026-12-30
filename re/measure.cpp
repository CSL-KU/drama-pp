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
#include <atomic>
#include <pthread.h>
#if defined(__x86_64__)
#include <emmintrin.h>
#endif
#include "measure.h"
#include "mapping_solver.h"
#include "memory_info.h"


// ------------ global settings ----------------
int verbosity = 1;
size_t g_page_size;

int g_scale_factor = 1;

// default values (on AArch64, auto-tuned from cntfrq_el0 in main() unless -i/-j is passed)
#if defined(__aarch64__)
size_t num_reads_outer = 3;
size_t num_reads_inner = 20;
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

#define MAX_HIST_SIZE 20000

std::vector <std::vector<addrpair>> sets;

int g_pagemap_fd = -1;
void *mapping;
cpu_set_t g_initial_affinity;
bool g_have_initial_affinity = false;
bool g_user_pinned_cpu = false;

// ----------------------------------------------
const char *getCPUModel() {
    static char model[256] = "unknown";
    char *buffer = NULL;
    size_t n = 0;
    std::string hardware;
    FILE *f = fopen("/proc/cpuinfo", "r");
    if (f) {
        while (getline(&buffer, &n, f) > 0) {
            const bool is_model = (strncmp(buffer, "Model", 5) == 0 ||
                                   strncmp(buffer, "model name", 10) == 0);
            const bool is_hw = (strncmp(buffer, "Hardware", 8) == 0);
            if (!is_model && !is_hw) continue;
            const char *colon = strchr(buffer, ':');
            if (!colon) continue;
            const char *val = colon + 1;
            while (*val == ' ' || *val == '\t') ++val;
            size_t len = strlen(val);
            while (len > 0 && (val[len - 1] == '\n' || val[len - 1] == '\r' ||
                               val[len - 1] == ' ' || val[len - 1] == '\t')) {
                --len;
            }
            if (len == 0) continue;
            if (is_model) {
                snprintf(model, sizeof(model), "%.*s", (int)len, val);
                free(buffer);
                fclose(f);
                return model;
            }
            if (hardware.empty()) hardware.assign(val, len);
        }
        free(buffer);
        fclose(f);
    }
    // Fallback for ARM64 boards (e.g. Jetson) whose /proc/cpuinfo omits Model/model name.
    FILE *dt = fopen("/proc/device-tree/model", "r");
    if (dt) {
        size_t got = fread(model, 1, sizeof(model) - 1, dt);
        fclose(dt);
        while (got > 0 && (model[got - 1] == '\0' || model[got - 1] == '\n' ||
                           model[got - 1] == '\r' || model[got - 1] == ' ')) {
            --got;
        }
        if (got > 0) {
            model[got] = '\0';
            return model;
        }
    }
    if (!hardware.empty()) {
        snprintf(model, sizeof(model), "%s", hardware.c_str());
    }
    return model;
}

// ----------------------------------------------
void setupMapping(bool allow_shrink = false) {
    const size_t k1G = (1ULL << 30);
    const size_t k2M = (2ULL << 20);
    const size_t kMinShrink = (16ULL << 20);

    while (true) {
        mapping = MAP_FAILED;
        // try 1GB huge page (requires 1GB alignment)
        if (mapping_size >= k1G && (mapping_size % k1G) == 0) {
            mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE |
                            (30 << MAP_HUGE_SHIFT), -1, 0);
        }
        if (mapping != MAP_FAILED) {
            logInfo("%s huge page mapping\n", "1GB");
            break;
        }
        // try 2MB huge page (requires 2MB alignment)
        if (mapping_size >= k2M && (mapping_size % k2M) == 0) {
            mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE,
                            -1, 0);
        }
        if (mapping != MAP_FAILED) {
            logInfo("%s huge page mapping\n", "2MB");
            break;
        }
        // normal page allocation
        mapping = mmap(NULL, mapping_size, PROT_READ | PROT_WRITE,
                        MAP_PRIVATE | MAP_ANONYMOUS | MAP_POPULATE, -1, 0);
        if (mapping != MAP_FAILED) {
            logInfo("small page mapping (%zu KB)\n", g_page_size / 1024);
            break;
        }
        if (allow_shrink && mapping_size > kMinShrink) {
            size_t next_size = ((mapping_size / 5) * 4) & ~(k2M - 1);
            if (next_size < kMinShrink) next_size = kMinShrink;
            if (next_size < mapping_size) {
                logWarning("Allocation of %zu MB failed; retrying with %zu MB...\n",
                           mapping_size / (size_t(1024) * 1024),
                           next_size / (size_t(1024) * 1024));
                mapping_size = next_size;
                continue;
            }
        }
        perror("alloc failed");
        exit(1);
    }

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


static inline void clflush(const volatile void *p) {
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
    #if defined(__x86_64__)
            if (j + 1 < inner) {
                asm volatile ("mfence; lfence" ::: "memory");
            }
    #endif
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

// Return a physical address from `set` that lies in `reg` and matches the set's
// dominant bank color under `reg` (avoiding single-address timing outliers at index 0).
static uint64_t dominant_bank_pa(const std::vector<uint64_t>& set, const drama::Region& reg) {
    std::map<uint64_t, size_t> freq;
    std::map<uint64_t, uint64_t> rep_pa;
    uint64_t best_color = 0;
    size_t best_cnt = 0;
    uint64_t fallback_pa = 0;
    for (uint64_t a : set) {
        if (!reg.contains(a)) continue;
        if (fallback_pa == 0) fallback_pa = a;
        const uint64_t c = reg.color(a);
        const size_t cnt = ++freq[c];
        if (cnt == 1) rep_pa[c] = a;
        if (cnt > best_cnt) {
            best_cnt = cnt;
            best_color = c;
        }
    }
    return best_cnt ? rep_pa[best_color] : fallback_pa;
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

    const size_t base_inner = std::max<size_t>(num_reads_inner, 50);
    size_t small_min_inner = 50;
#if defined(__aarch64__)
    {
        uint64_t freq = 0;
        asm volatile("mrs %0, cntfrq_el0" : "=r"(freq));
        // On low-frequency AArch64 timers (e.g., Tegra X1 19.2 MHz), amplify
        // inner reads for small bank counts (<= 32 banks) so small same-channel
        // deltas don't quantize in 0.5-tick steps, while staying away from
        // integer LPDDR4 tREFI multiples (~110 iters ~= 5.3 * tREFI).
        if (freq > 0 && freq <= 25000000ULL) small_min_inner = 110;
    }
#endif

    // Warm up CPU/memory clocks for ~250ms so DVFS settles before probing.
    warmup_clocks(live_sets, 0.25);

    auto measure_banks = [&](size_t a, size_t b,
                             size_t inner, size_t outer, size_t pairs_per_bank) -> double {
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
            const uint64_t t = getTimingUnscaled(sa[ia].first, sb[ib].first, outer, inner);
            if (t < best) best = t;
        }
        return (best == UINT64_MAX) ? 0.0 : double(best);
    };

    // Group bank indices by recovered region so we never waste probes across regions.
    // For regions participating in a physical bank alias (e.g., Skylake Flex Channel A
    // spanning dual-channel and single-channel zones), include all banks touching the
    // target region and skip redundant probing of the aliased region.
    std::vector<bool> is_alias_target(regions.size(), false);
    for (const auto& reg : regions)
        if (reg.has_alias && reg.alias_region < regions.size())
            is_alias_target[reg.alias_region] = true;

    std::vector<std::vector<size_t>> region_banks(regions.size());
    for (size_t r = 0; r < regions.size(); ++r) {
        if (regions[r].has_alias) continue;
        for (size_t i = 0; i < banks.size(); ++i) {
            size_t hits = 0;
            for (auto a : banks[i]) if (regions[r].contains(a)) ++hits;
            if (is_alias_target[r] ? (hits > 0) : (hits * 2 > banks[i].size()))
                region_banks[r].push_back(i);
        }
    }

    // Stage A: Per-region pairwise probe (dense for <= 128 banks, 32 anchors/region for > 128).
    // For small regions (<= 32 banks, <= 496 pairs), take the min over more outer
    // reps and address pairs to suppress tREFI refresh-boundary steps and bimodal
    // Cortex-A57 DC CIVAC phase flips, which otherwise distort small-n XOR-diff medians.
    std::vector<bool> sparse_region(regions.size(), false);
    for (size_t r = 0; r < regions.size(); ++r) {
        const auto& rb = region_banks[r];
        const size_t nr = rb.size();
        if (nr < 4) continue;
        const bool small_region = (nr <= 32);
        const size_t r_inner = std::max<size_t>(
            num_reads_inner, small_region ? small_min_inner : 50);
        const size_t r_outer = 2;
        const size_t r_pairs = small_region ? 20 : 3;
        if (nr <= 128) {
            logInfo("Region %zu: probing %zu x %zu inter-bank timings (inner=%zu)...\n",
                    r, nr, nr, r_inner);
            for (size_t a = 0; a < nr; ++a) {
                for (size_t b = a + 1; b < nr; ++b) {
                    const size_t ia = rb[a], ib = rb[b];
                    if (timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib, r_inner, r_outer, r_pairs);
                    timings[ia][ib] = timings[ib][ia] = t;
                }
            }
            if (verbosity >= 3 && nr <= 32) {
                logDebug("Region %zu raw pairwise matrix (%zu x %zu):\n", r, nr, nr);
                for (size_t a = 0; a < nr; ++a) {
                    fprintf(stderr, "  b%02zu:", a);
                    for (size_t b = 0; b < nr; ++b) {
                        fprintf(stderr, " %4.0f", timings[rb[a]][rb[b]]);
                    }
                    fprintf(stderr, "\n");
                }
            }
        } else {
            sparse_region[r] = true;
            const size_t anchors = 32;
            logInfo("Region %zu: probing %zu anchor banks against %zu banks (inner=%zu)...\n",
                    r, anchors, nr, base_inner);
            for (size_t k = 0; k < anchors; ++k) {
                const size_t ia = rb[(k * nr) / anchors];
                for (size_t b = 0; b < nr; ++b) {
                    const size_t ib = rb[b];
                    if (ia == ib || timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib, base_inner, 2, 3);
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
                const uint64_t pa = dominant_bank_pa(banks[idx], reg);
                const uint64_t adj = reg.addr_offset.apply(pa);
                const uint64_t ch = (reg.interleave.enabled() && !reg.interleave.has_channel)
                                        ? reg.interleave_channel(pa) : 0;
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
                    r, reps.size(), by_bg.size(), base_inner);
            for (size_t a = 0; a < reps.size(); ++a) {
                for (size_t b = a + 1; b < reps.size(); ++b) {
                    if (reps[a].first.first != reps[b].first.first) continue; // same interleave ch
                    if (reps[a].first.second == reps[b].first.second) continue; // skip same BG
                    const size_t ia = reps[a].second, ib = reps[b].second;
                    if (timings[ia][ib] > 0.0) continue;
                    const double t = measure_banks(ia, ib, base_inner, 2, 3);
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

static inline bool fast_bank_id(const std::vector<drama::Region>& regions,
                                uint64_t pa, uint64_t& bid_out) {
    uint64_t next = 0;
    std::vector<uint64_t> offsets(regions.size(), 0);
    for (size_t i = 0; i < regions.size(); ++i) {
        if (regions[i].has_alias && regions[i].alias_region < i) {
            offsets[i] = offsets[regions[i].alias_region];
        } else {
            offsets[i] = next;
            next += regions[i].bank_count();
        }
        if (regions[i].contains(pa)) {
            bid_out = offsets[i] + regions[i].color(pa);
            return true;
        }
    }
    return false;
}

#if defined(__x86_64__) || defined(__aarch64__)

// Discover up to `max_cores` distinct physical CPU cores (avoiding SMT/HT siblings)
// from the process's initial affinity mask, preferring the highest-capacity /
// highest-frequency cores on the same socket (important on big.LITTLE ARM64 SoCs
// such as Apple M1 where cpu0..3 are E-cores and cpu4..7 are P-cores).
static std::vector<int> discover_physical_cpus(size_t max_cores = 2) {
    std::vector<int> cpus;
    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    if (g_have_initial_affinity) {
        allowed = g_initial_affinity;
    } else if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) {
        return cpus;
    }

    struct CoreCand {
        int cpu;
        std::string pkg;
        uint64_t capacity;
        uint64_t max_freq;
    };
    std::vector<CoreCand> cands;
    std::set<std::string> seen_cores;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
        if (!CPU_ISSET(cpu, &allowed)) continue;
        const std::string base = "/sys/devices/system/cpu/cpu" + std::to_string(cpu);
        if (read_trimmed_file(base + "/online") == "0") continue;

        const std::string pkg = read_trimmed_file(base + "/topology/physical_package_id");
        std::string core_key = read_trimmed_file(base + "/topology/core_cpus_list");
        if (core_key.empty()) core_key = read_trimmed_file(base + "/topology/thread_siblings_list");
        if (core_key.empty()) core_key = read_trimmed_file(base + "/topology/core_id");
        if (core_key.empty()) core_key = std::to_string(cpu);

        const std::string full_key = pkg + "|" + core_key;
        if (!seen_cores.insert(full_key).second) continue;

        const std::string cap_s = read_trimmed_file(base + "/cpu_capacity");
        const std::string freq_s = read_trimmed_file(base + "/cpufreq/cpuinfo_max_freq");
        const uint64_t cap = cap_s.empty() ? 0 : strtoull(cap_s.c_str(), nullptr, 10);
        const uint64_t freq = freq_s.empty() ? 0 : strtoull(freq_s.c_str(), nullptr, 10);
        cands.push_back(CoreCand{cpu, pkg, cap, freq});
    }
    if (cands.empty()) return cpus;

    auto better = [](const CoreCand& a, const CoreCand& b) {
        if (a.capacity != b.capacity) return a.capacity > b.capacity;
        if (a.max_freq != b.max_freq) return a.max_freq > b.max_freq;
        return a.cpu < b.cpu;
    };
    std::sort(cands.begin(), cands.end(), better);

    const std::string best_pkg = cands.front().pkg;
    for (const auto& c : cands) {
        if (cpus.size() >= max_cores) break;
        if (c.pkg == best_pkg) cpus.push_back(c.cpu);
    }
    for (const auto& c : cands) {
        if (cpus.size() >= max_cores) break;
        if (c.pkg != best_pkg) cpus.push_back(c.cpu);
    }
    return cpus;
}

// Collect PA-sorted cache-line pointers (up to `target_lines` per bank, ~512 KB)
// via bulk /proc/self/pagemap reads so consecutive pages in the same DRAM row
// stay coalesced for high-bandwidth streaming-read probing.
static std::vector<std::vector<const uint8_t*>> collect_bank_read_lines(
    const drama::BankSets& banks,
    const std::vector<drama::Region>& regions,
    const std::vector<bool>& need_bank,
    size_t target_lines = 8192) {
    const size_t n = banks.size();
    std::vector<std::vector<const uint8_t*>> result(n);
    if (!mapping || mapping_size < g_page_size || g_pagemap_fd < 0) return result;

    // Map global bank_id -> index in `banks`.
    std::map<uint64_t, size_t> bid_to_idx;
    size_t remaining_banks = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!need_bank[i] || banks[i].empty()) continue;
        std::map<uint64_t, size_t> freq;
        for (uint64_t pa : banks[i]) {
            uint64_t bid = 0;
            if (fast_bank_id(regions, pa, bid)) ++freq[bid];
        }
        uint64_t best_bid = 0;
        size_t best_cnt = 0;
        for (const auto& kv : freq) {
            if (kv.second > best_cnt) { best_cnt = kv.second; best_bid = kv.first; }
        }
        if (best_cnt > 0 && !bid_to_idx.count(best_bid)) {
            bid_to_idx[best_bid] = i;
            ++remaining_banks;
        }
    }
    if (remaining_banks == 0) return result;

    std::vector<std::vector<std::pair<uint64_t, const uint8_t*>>> collected(n);
    for (size_t i = 0; i < n; ++i)
        if (need_bank[i]) collected[i].reserve(target_lines);

    const size_t initial_banks = remaining_banks;
    const size_t total_pages = mapping_size / g_page_size;
    const size_t lines_per_page = g_page_size / 64;
    const uintptr_t base_va = reinterpret_cast<uintptr_t>(mapping);
    const size_t chunk_pages = 4096;
    std::vector<uint64_t> pbuf(chunk_pages);

    for (size_t p_start = 0; p_start < total_pages && remaining_banks > 0; p_start += chunk_pages) {
        const size_t cnt = std::min(chunk_pages, total_pages - p_start);
        const uintptr_t va_start = base_va + p_start * g_page_size;
        const off_t pm_off = off_t((va_start / g_page_size) * sizeof(uint64_t));
        const ssize_t got = pread(g_pagemap_fd, pbuf.data(), cnt * sizeof(uint64_t), pm_off);
        if (got <= 0) break;
        const size_t got_pages = size_t(got) / sizeof(uint64_t);

        for (size_t pi = 0; pi < got_pages && remaining_banks > 0; ++pi) {
            const uint64_t entry = pbuf[pi];
            if (!(entry & (1ULL << 63))) continue;
            const uint64_t pfn = frameNumberFromPagemap(entry);
            if (pfn == 0) continue;
            const uint64_t pg_pa = pfn * g_page_size;
            const uintptr_t pg_va = va_start + pi * g_page_size;

            // Quick reject if page falls outside all regions' [first, last].
            bool any_range = false;
            for (const auto& reg : regions) {
                if (pg_pa <= reg.last && (pg_pa + g_page_size - 1) >= reg.first) {
                    any_range = true;
                    break;
                }
            }
            if (!any_range) continue;

            // On large-page kernels (> 4 KB, e.g. RPi 5 16 KB pages with bit 12
            // toggling between 2 banks at 4 KB boundaries), assign each OS page
            // to at most ONE bank when <= 4 banks share the page and no two banks
            // interleave inside the same 4 KB sub-page. Do NOT split banks that
            // interleave within a 4 KB page (bits 6..11, e.g. Intel x86 channel
            // or BG0 bits): an intra-4 KB L2 streamer/adjacent-line prefetcher
            // still fetches the sibling bank's lines from Core 0's page, so
            // putting the sibling bank on disjoint pages causes cross-row
            // same-bank row-buffer conflicts instead of lockstep row hits.
            bool single_bank_page = false;
            size_t chosen_bidx = n;
            if (g_page_size > 4096) {
                size_t page_banks[5];
                size_t n_page_banks = 0;
                bool many_banks = false;
                bool subpage_interleaved = false;
                for (size_t sub = 0; sub < g_page_size && !many_banks && !subpage_interleaved; sub += 4096) {
                    const size_t sub_end = std::min(sub + 4096, g_page_size);
                    size_t sub_bidx = n;
                    for (size_t cl = sub; cl < sub_end; cl += 64) {
                        uint64_t bid = 0;
                        if (!fast_bank_id(regions, pg_pa + cl, bid)) continue;
                        auto it = bid_to_idx.find(bid);
                        if (it == bid_to_idx.end()) continue;
                        const size_t bidx = it->second;
                        if (sub_bidx == n) {
                            sub_bidx = bidx;
                        } else if (bidx != sub_bidx) {
                            subpage_interleaved = true;
                            break;
                        }
                        bool dup = false;
                        for (size_t k = 0; k < n_page_banks; ++k) {
                            if (page_banks[k] == bidx) { dup = true; break; }
                        }
                        if (!dup) {
                            if (n_page_banks >= 4) { many_banks = true; break; }
                            page_banks[n_page_banks++] = bidx;
                        }
                    }
                }
                if (n_page_banks == 0 && !many_banks && !subpage_interleaved) continue;

                if (!many_banks && !subpage_interleaved && n_page_banks > 1) {
                    const size_t lines_per_bank = std::max<size_t>(1, lines_per_page / n_page_banks);
                    const size_t pages_per_bank = (target_lines + lines_per_bank - 1) / lines_per_bank;
                    if (total_pages >= initial_banks * pages_per_bank * 4) {
                        single_bank_page = true;
                        size_t best_sz = target_lines;
                        for (size_t k = 0; k < n_page_banks; ++k) {
                            const size_t bidx = page_banks[k];
                            if (collected[bidx].size() < best_sz) {
                                best_sz = collected[bidx].size();
                                chosen_bidx = bidx;
                            }
                        }
                        if (chosen_bidx == n) continue;
                    }
                }
            }

            for (size_t cl = 0; cl < g_page_size; cl += 64) {
                uint64_t bid = 0;
                if (!fast_bank_id(regions, pg_pa + cl, bid)) continue;
                auto it = bid_to_idx.find(bid);
                if (it == bid_to_idx.end()) continue;
                const size_t bidx = it->second;
                if (single_bank_page && bidx != chosen_bidx) continue;
                auto& vec = collected[bidx];
                if (vec.size() >= target_lines) continue;
                vec.push_back(std::make_pair(pg_pa + cl, reinterpret_cast<const uint8_t*>(pg_va + cl)));
                if (vec.size() == target_lines) --remaining_banks;
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        auto& vec = collected[i];
        if (vec.size() < 256) continue;
        std::sort(vec.begin(), vec.end(),
                  [](const std::pair<uint64_t, const uint8_t*>& a,
                     const std::pair<uint64_t, const uint8_t*>& b) {
                      return a.first < b.first;
                  });
        const size_t keep = vec.size() & ~size_t(3);
        result[i].reserve(keep);
        for (size_t j = 0; j < keep; ++j) result[i].push_back(vec[j].second);
    }
    return result;
}

#endif // __x86_64__ || __aarch64__

#if defined(__x86_64__)

static inline uint64_t rdtscp_fast() {
    uint32_t lo, hi, aux;
    asm volatile("rdtscp" : "=a"(lo), "=d"(hi), "=c"(aux) :: "memory");
    return (uint64_t(hi) << 32) | lo;
}

// Persistent 2-core helper where the calling thread runs Worker 0 on `cpu0` and
// one spawned pthread runs Worker 1 on `cpu1` (no scheduler contention, works on
// any 2-core CPU). Supports both Stage-1 movntdq channel writes and Stage-2
// pre-flushed streaming DRAM reads.
struct X86DualCorePool {
    pthread_t helper;
    bool started = false;
    int cpu0 = 0;
    int cpu1 = 1;
    cpu_set_t saved_mask;
    bool have_saved_mask = false;

    std::atomic<uint64_t> epoch{0};
    std::atomic<bool> stop{false};
    std::atomic<int> bar_cnt{0};
    std::atomic<int> bar_sense{0};
    std::atomic<int> done{0};

    // Task descriptor (written by main before bumping epoch, read by worker1).
    int mode = 0; // 0 = movntdq (8 lines), 1 = pre-flushed streaming read,
                  // 2 = half-duplex read vs movntdq write
    uint8_t* nt_lines[2][8];
    size_t nt_iters = 0;
    const uint8_t* const* rd_lines[2] = {nullptr, nullptr};
    size_t rd_count = 0;
    size_t wr_count = 0;
    std::atomic<int> wr_ready{0};
    std::atomic<int> rw_stop{0};
    double cyc_per_line[2] = {0.0, 0.0};

    inline void barrier_wait(int& local_sense) {
        local_sense ^= 1;
        if (bar_cnt.fetch_add(1, std::memory_order_acq_rel) == 1) {
            bar_cnt.store(0, std::memory_order_relaxed);
            bar_sense.store(local_sense, std::memory_order_release);
        } else {
            while (bar_sense.load(std::memory_order_acquire) != local_sense) {
                asm volatile("pause");
            }
        }
    }

    void exec_body(int id) {
        int ls = 0;
        if (mode == 0) {
            const __m128i v = _mm_set1_epi32(0x12345678);
            uint8_t* p0 = nt_lines[id][0];
            uint8_t* p1 = nt_lines[id][1];
            uint8_t* p2 = nt_lines[id][2];
            uint8_t* p3 = nt_lines[id][3];
            uint8_t* p4 = nt_lines[id][4];
            uint8_t* p5 = nt_lines[id][5];
            uint8_t* p6 = nt_lines[id][6];
            uint8_t* p7 = nt_lines[id][7];
            const size_t iters = nt_iters;
            barrier_wait(ls);
            _mm_sfence();
            const uint64_t t0 = rdtscp_fast();
            for (size_t it = 0; it < iters; ++it) {
                uint8_t* arr[8] = {p0, p1, p2, p3, p4, p5, p6, p7};
                for (int k = 0; k < 8; ++k) {
                    __m128i* d = reinterpret_cast<__m128i*>(arr[k]);
                    _mm_stream_si128(d + 0, v);
                    _mm_stream_si128(d + 1, v);
                    _mm_stream_si128(d + 2, v);
                    _mm_stream_si128(d + 3, v);
                }
            }
            _mm_sfence();
            const uint64_t t1 = rdtscp_fast();
            cyc_per_line[id] = double(t1 - t0) / double(iters * 8);
        } else if (mode == 1) {
            const uint8_t* const* ptrs = rd_lines[id];
            const size_t n = rd_count;
            // Pre-flush all target lines OUTSIDE the timed region so reads miss L3
            // cleanly without clflush/mfence serialization inside the burst.
            for (size_t j = 0; j < n; ++j) {
                _mm_clflush(ptrs[j]);
            }
            asm volatile("mfence" ::: "memory");
            barrier_wait(ls);
            uint64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0;
            const uint64_t t0 = rdtscp_fast();
            for (size_t j = 0; j + 3 < n; j += 4) {
                s0 += *reinterpret_cast<const uint64_t*>(ptrs[j + 0]);
                s1 += *reinterpret_cast<const uint64_t*>(ptrs[j + 1]);
                s2 += *reinterpret_cast<const uint64_t*>(ptrs[j + 2]);
                s3 += *reinterpret_cast<const uint64_t*>(ptrs[j + 3]);
            }
            const uint64_t t1 = rdtscp_fast();
            uint64_t sink = s0 + s1 + s2 + s3;
            asm volatile("" : "+r"(sink));
            cyc_per_line[id] = n ? (double(t1 - t0) / double(n)) : 0.0;
        } else {
            // Mode 2: Half-duplex channel contention probe.
            // Worker 0 pre-flushes and times streaming reads on Bank A while
            // Worker 1 continuously drives distinct-line movntdq writes into
            // Bank B's IMC WPQ, triggering R<->W turnaround and WPQ drain stalls
            // iff Bank A and Bank B share a half-duplex DRAM channel.
            if (id == 0) {
                const uint8_t* const* ptrs = rd_lines[0];
                const size_t n = rd_count;
                for (size_t j = 0; j < n; ++j) {
                    _mm_clflush(ptrs[j]);
                }
                asm volatile("mfence" ::: "memory");
                barrier_wait(ls);
                while (wr_ready.load(std::memory_order_acquire) == 0) {
                    asm volatile("pause");
                }
                uint64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0;
                const uint64_t t0 = rdtscp_fast();
                for (size_t j = 0; j + 3 < n; j += 4) {
                    s0 += *reinterpret_cast<const uint64_t*>(ptrs[j + 0]);
                    s1 += *reinterpret_cast<const uint64_t*>(ptrs[j + 1]);
                    s2 += *reinterpret_cast<const uint64_t*>(ptrs[j + 2]);
                    s3 += *reinterpret_cast<const uint64_t*>(ptrs[j + 3]);
                }
                const uint64_t t1 = rdtscp_fast();
                rw_stop.store(1, std::memory_order_release);
                uint64_t sink = s0 + s1 + s2 + s3;
                asm volatile("" : "+r"(sink));
                cyc_per_line[0] = n ? (double(t1 - t0) / double(n)) : 0.0;
            } else {
                const __m128i v = _mm_set1_epi32(0x12345678);
                const uint8_t* const* ptrs = rd_lines[1];
                const size_t n = wr_count;
                // Pre-flush write targets in parallel with Worker 0's read flush so
                // movntdq does not snoop lines pulled into L1/L2/L3 by the previous
                // opposite-direction run.
                for (size_t j = 0; j < n; ++j) {
                    _mm_clflush(ptrs[j]);
                }
                asm volatile("mfence" ::: "memory");
                barrier_wait(ls);
                // Prime the channel WPQ before releasing the reader.
                const size_t prime = std::min<size_t>(n, 64);
                for (size_t j = 0; j < prime; ++j) {
                    __m128i* d = reinterpret_cast<__m128i*>(const_cast<uint8_t*>(ptrs[j]));
                    _mm_stream_si128(d + 0, v);
                    _mm_stream_si128(d + 1, v);
                    _mm_stream_si128(d + 2, v);
                    _mm_stream_si128(d + 3, v);
                }
                wr_ready.store(1, std::memory_order_release);
                size_t j = prime % n;
                while (rw_stop.load(std::memory_order_acquire) == 0) {
                    for (int chunk = 0; chunk < 16; ++chunk) {
                        __m128i* d = reinterpret_cast<__m128i*>(const_cast<uint8_t*>(ptrs[j]));
                        _mm_stream_si128(d + 0, v);
                        _mm_stream_si128(d + 1, v);
                        _mm_stream_si128(d + 2, v);
                        _mm_stream_si128(d + 3, v);
                        if (++j == n) j = 0;
                    }
                }
                _mm_sfence();
                cyc_per_line[1] = 0.0;
            }
        }
    }

    static void* helper_main(void* arg) {
        X86DualCorePool* p = static_cast<X86DualCorePool*>(arg);
        cpu_set_t pin;
        CPU_ZERO(&pin);
        CPU_SET(p->cpu1, &pin);
        sched_setaffinity(0, sizeof(pin), &pin);
        uint64_t my_ep = 0;
        while (true) {
            while (p->epoch.load(std::memory_order_acquire) == my_ep) {
                if (p->stop.load(std::memory_order_relaxed)) return nullptr;
                asm volatile("pause");
            }
            my_ep = p->epoch.load(std::memory_order_acquire);
            if (p->stop.load(std::memory_order_relaxed)) return nullptr;
            p->exec_body(1);
            p->done.store(1, std::memory_order_release);
        }
    }

    bool start(int c0, int c1) {
        cpu0 = c0;
        cpu1 = c1;
        CPU_ZERO(&saved_mask);
        have_saved_mask = (sched_getaffinity(0, sizeof(saved_mask), &saved_mask) == 0);
        cpu_set_t pin;
        CPU_ZERO(&pin);
        CPU_SET(cpu0, &pin);
        if (sched_setaffinity(0, sizeof(pin), &pin) != 0) return false;
        if (pthread_create(&helper, nullptr, helper_main, this) != 0) {
            if (have_saved_mask) sched_setaffinity(0, sizeof(saved_mask), &saved_mask);
            return false;
        }
        started = true;
        return true;
    }

    double run_nt(uint8_t* const a[8], uint8_t* const b[8], size_t iters) {
        mode = 0;
        nt_iters = iters;
        for (int k = 0; k < 8; ++k) {
            nt_lines[0][k] = a[k];
            nt_lines[1][k] = b[k];
        }
        bar_cnt.store(0, std::memory_order_relaxed);
        bar_sense.store(0, std::memory_order_relaxed);
        done.store(0, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        exec_body(0);
        while (done.load(std::memory_order_acquire) == 0) asm volatile("pause");
        return 0.5 * (cyc_per_line[0] + cyc_per_line[1]);
    }

    double run_read(const uint8_t* const* a, const uint8_t* const* b, size_t n) {
        n &= ~size_t(3);
        if (n < 64) return 0.0;
        mode = 1;
        rd_lines[0] = a;
        rd_lines[1] = b;
        rd_count = n;
        bar_cnt.store(0, std::memory_order_relaxed);
        bar_sense.store(0, std::memory_order_relaxed);
        done.store(0, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        exec_body(0);
        while (done.load(std::memory_order_acquire) == 0) asm volatile("pause");
        return 0.5 * (cyc_per_line[0] + cyc_per_line[1]);
    }

    double run_rw(const uint8_t* const* rd_a, size_t n_rd,
                  const uint8_t* const* wr_b, size_t n_wr) {
        n_rd &= ~size_t(3);
        if (n_rd < 64 || n_wr < 64) return 0.0;
        mode = 2;
        rd_lines[0] = rd_a;
        rd_lines[1] = wr_b;
        rd_count = n_rd;
        wr_count = n_wr;
        wr_ready.store(0, std::memory_order_relaxed);
        rw_stop.store(0, std::memory_order_relaxed);
        bar_cnt.store(0, std::memory_order_relaxed);
        bar_sense.store(0, std::memory_order_relaxed);
        done.store(0, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        exec_body(0);
        while (done.load(std::memory_order_acquire) == 0) asm volatile("pause");
        return cyc_per_line[0];
    }

    void shutdown() {
        if (!started) return;
        stop.store(true, std::memory_order_release);
        epoch.fetch_add(1, std::memory_order_release);
        pthread_join(helper, nullptr);
        started = false;
        if (have_saved_mask) sched_setaffinity(0, sizeof(saved_mask), &saved_mask);
    }

    ~X86DualCorePool() { shutdown(); }
};

struct BankNtBundle {
    bool valid[2] = {false, false};
    uint64_t page_pa[2] = {0, 0};
    uint8_t* lines[2][8] = {{nullptr}};
};

static bool build_nt_slot_from_addr(const addrpair& ap, uint64_t target_bid,
                                    const std::vector<drama::Region>& regions,
                                    const std::vector<addrpair>& fallback_set,
                                    uint8_t* out_lines[8], uint64_t& out_page_pa) {
    const uint64_t page_mask = ~(uint64_t(g_page_size) - 1);
    const uint64_t pg_pa = ap.second & page_mask;
    const uintptr_t pg_va = ap.first & page_mask;
    out_page_pa = pg_pa;
    size_t cnt = 0;
    for (size_t cl = 0; cl < g_page_size && cnt < 8; cl += 64) {
        uint64_t bid = 0;
        if (fast_bank_id(regions, pg_pa + cl, bid) && bid == target_bid) {
            out_lines[cnt++] = reinterpret_cast<uint8_t*>(pg_va + cl);
        }
    }
    for (size_t i = 0; i < fallback_set.size() && cnt < 8; ++i) {
        uint8_t* cand = reinterpret_cast<uint8_t*>(fallback_set[i].first & ~uintptr_t(63));
        bool dup = false;
        for (size_t j = 0; j < cnt; ++j) if (out_lines[j] == cand) { dup = true; break; }
        if (!dup) out_lines[cnt++] = cand;
    }
    if (cnt == 0) return false;
    for (size_t i = cnt; i < 8; ++i) out_lines[i] = out_lines[i % cnt];
    return true;
}

static std::vector<BankNtBundle> build_nt_bundles(
    const std::vector<std::vector<addrpair>>& live_sets,
    const std::vector<drama::Region>& regions) {
    const size_t n = live_sets.size();
    std::vector<BankNtBundle> bundles(n);
    const uint64_t page_mask = ~(uint64_t(g_page_size) - 1);
    for (size_t b = 0; b < n; ++b) {
        if (live_sets[b].empty()) continue;
        uint64_t target_bid = 0;
        size_t first_idx = SIZE_MAX;
        for (size_t i = 0; i < live_sets[b].size(); ++i) {
            if (fast_bank_id(regions, live_sets[b][i].second, target_bid)) {
                first_idx = i;
                break;
            }
        }
        if (first_idx == SIZE_MAX) continue;
        bundles[b].valid[0] = build_nt_slot_from_addr(
            live_sets[b][first_idx], target_bid, regions, live_sets[b],
            bundles[b].lines[0], bundles[b].page_pa[0]);
        for (size_t i = live_sets[b].size(); i > 0; --i) {
            const addrpair& ap = live_sets[b][i - 1];
            uint64_t bid = 0;
            if ((ap.second & page_mask) == bundles[b].page_pa[0]) continue;
            if (!fast_bank_id(regions, ap.second, bid) || bid != target_bid) continue;
            bundles[b].valid[1] = build_nt_slot_from_addr(
                ap, target_bid, regions, live_sets[b],
                bundles[b].lines[1], bundles[b].page_pa[1]);
            if (bundles[b].valid[1]) break;
        }
    }
    return bundles;
}

static double measure_nt_pair(X86DualCorePool& pool,
                              const std::vector<BankNtBundle>& bundles,
                              size_t ia, size_t ib) {
    if (!bundles[ia].valid[0] || !bundles[ib].valid[0]) return 0.0;
    const int sb = (bundles[ia].page_pa[0] == bundles[ib].page_pa[0] && bundles[ib].valid[1]) ? 1 : 0;
    std::vector<double> vals;
    vals.reserve(3);
    for (int r = 0; r < 3; ++r) {
        vals.push_back(pool.run_nt(bundles[ia].lines[0], bundles[ib].lines[sb], 600));
    }
    return drama::median_double(vals);
}

// Stage 1 (x86 DDR4/5): 2-thread movntdq pairwise contention probe.
// On DDR4 (where per-channel write-drain caps below tCCD_L), same-channel pairs
// saturate the shared channel; on fast DDR5 (where sub-channel bandwidth exceeds
// single-BG tCCD_L), same-BG pairs saturate first (k=4) and cross-BG pairs can
// expose upper sub-channel/channel tiers via a dense BG-representative pass.
static std::vector<std::vector<double>> probe_x86_channels_nt(
    X86DualCorePool& pool,
    const std::vector<BankNtBundle>& bundles,
    const std::vector<drama::Region>& regions,
    const std::vector<std::vector<size_t>>& region_banks,
    const std::vector<bool>& probe_region) {
    const size_t n = bundles.size();
    std::vector<std::vector<double>> nt_timings(n, std::vector<double>(n, 0.0));

    // Brief warmup on the dual-core pool so Turbo / uncore clocks settle.
    for (size_t a = 0; a < n; ++a) {
        if (!bundles[a].valid[0]) continue;
        for (size_t b = a + 1; b < n; ++b) {
            if (!bundles[b].valid[0]) continue;
            for (int w = 0; w < 20; ++w)
                pool.run_nt(bundles[a].lines[0], bundles[b].lines[0], 600);
            a = n;
            break;
        }
    }

    for (size_t r = 0; r < regions.size(); ++r) {
        if (!probe_region[r]) continue;
        const auto& rb = region_banks[r];
        const size_t nr = rb.size();
        if (nr < 4) continue;
        if (nr <= 128) {
            logInfo("Region %zu: x86 movntdq pairwise probe (%zu x %zu banks, CPUs %d,%d)...\n",
                    r, nr, nr, pool.cpu0, pool.cpu1);
            for (size_t a = 0; a < nr; ++a) {
                for (size_t b = a + 1; b < nr; ++b) {
                    const size_t ia = rb[a], ib = rb[b];
                    if (nt_timings[ia][ib] > 0.0) continue;
                    const double t = measure_nt_pair(pool, bundles, ia, ib);
                    nt_timings[ia][ib] = nt_timings[ib][ia] = t;
                }
            }
        } else {
            const size_t anchors = 32;
            logInfo("Region %zu: x86 movntdq pairwise probe (%zu anchors x %zu banks, CPUs %d,%d)...\n",
                    r, anchors, nr, pool.cpu0, pool.cpu1);
            for (size_t k = 0; k < anchors; ++k) {
                const size_t ia = rb[(k * nr) / anchors];
                for (size_t b = 0; b < nr; ++b) {
                    const size_t ib = rb[b];
                    if (ia == ib || nt_timings[ia][ib] > 0.0) continue;
                    const double t = measure_nt_pair(pool, bundles, ia, ib);
                    nt_timings[ia][ib] = nt_timings[ib][ia] = t;
                }
            }
        }
    }
    return nt_timings;
}

// Dense BG-representative movntdq pass for large (>128 bank) regions where Stage 1
// recovered Bank Groups (k<=4, e.g. DDR5 256 banks -> 64 BGs), giving Level-2
// sub-channel/channel detection full cross-BG coverage and unbiased baselines.
static void probe_x86_nt_bg_dense(
    X86DualCorePool& pool,
    const std::vector<BankNtBundle>& bundles,
    const drama::BankSets& banks,
    const drama::Region& orig_reg,
    const std::vector<size_t>& rb,
    const drama::BankGroupResult& bg_res,
    size_t region_idx,
    std::vector<std::vector<double>>& nt_timings) {
    if (!bg_res.found || bg_res.nested_functions.empty()) return;
    const size_t m = bg_res.nested_functions.size();
    const size_t bg_bits = bg_res.functions.size();
    if (bg_bits < 2 || bg_bits >= m) return;
    const size_t within_bits = m - bg_bits;
    const size_t reps_per_bg = (bg_res.bank_groups <= 32) ? 2 : 1;

    // Order region banks so Stage-1 anchor banks (already high degree) are picked first.
    std::vector<std::pair<size_t, size_t>> by_deg;
    by_deg.reserve(rb.size());
    for (size_t idx : rb) {
        size_t deg = 0;
        for (size_t j : rb) if (j != idx && nt_timings[idx][j] > 0.0) ++deg;
        by_deg.push_back(std::make_pair(deg, idx));
    }
    std::sort(by_deg.begin(), by_deg.end(),
              [](const std::pair<size_t, size_t>& a, const std::pair<size_t, size_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    std::map<std::pair<uint64_t, uint64_t>, std::vector<size_t>> by_bg;
    for (const auto& kv : by_deg) {
        const size_t idx = kv.second;
        const uint64_t pa = dominant_bank_pa(banks[idx], orig_reg);
        const uint64_t adj = orig_reg.addr_offset.apply(pa);
        const uint64_t ch = (orig_reg.interleave.enabled() && !orig_reg.interleave.has_channel)
                                ? orig_reg.interleave_channel(pa) : 0;
        const uint64_t local_code = drama::eval_masks(orig_reg.interleave.transform(adj),
                                                      bg_res.nested_functions);
        const uint64_t bg_code = local_code >> within_bits;
        auto& vec = by_bg[std::make_pair(ch, bg_code)];
        if (vec.size() < reps_per_bg) vec.push_back(idx);
    }

    if (by_bg.size() < 4 || by_bg.size() > 128) return;
    std::vector<std::pair<std::pair<uint64_t, uint64_t>, size_t>> reps;
    for (const auto& kv : by_bg)
        for (size_t idx : kv.second) reps.push_back(std::make_pair(kv.first, idx));

    logInfo("Region %zu: dense x86 movntdq L2 probe (%zu reps across %zu bank groups, CPUs %d,%d)...\n",
            region_idx, reps.size(), by_bg.size(), pool.cpu0, pool.cpu1);
    for (size_t a = 0; a < reps.size(); ++a) {
        for (size_t b = a + 1; b < reps.size(); ++b) {
            if (reps[a].first.first != reps[b].first.first) continue;
            if (reps[a].first.second == reps[b].first.second) continue;
            const size_t ia = reps[a].second, ib = reps[b].second;
            if (nt_timings[ia][ib] > 0.0) continue;
            const double t = measure_nt_pair(pool, bundles, ia, ib);
            nt_timings[ia][ib] = nt_timings[ib][ia] = t;
        }
    }
}

// Stage 2 (x86 DDR4/5): Pre-flushed 2-thread streaming-read bank-group probe.
// Pre-flushing ~512 KB/bank outside the timed loop lets pure row-hit streaming
// reads bypass the IMC write-drain ceiling and expose JEDEC tCCD_L vs tCCD_S
// (+35% cliff) independent of L3 cache capacity.
static std::vector<std::vector<double>> probe_x86_bank_groups_read(
    X86DualCorePool& pool,
    const std::vector<std::vector<const uint8_t*>>& bank_lines,
    const drama::BankSets& banks,
    const std::vector<drama::Region>& regions,
    const std::vector<std::vector<size_t>>& region_banks,
    const std::vector<bool>& probe_region,
    const std::vector<std::vector<uint64_t>>& known_ch_masks) {
    const size_t n = banks.size();
    std::vector<std::vector<double>> bg_timings(n, std::vector<double>(n, 0.0));

    auto measure_pair = [&](size_t ia, size_t ib) -> double {
        const size_t len = std::min(bank_lines[ia].size(), bank_lines[ib].size()) & ~size_t(3);
        if (len < 256) return 0.0;
        std::vector<double> vals;
        vals.reserve(3);
        for (int r = 0; r < 3; ++r) {
            vals.push_back(pool.run_read(bank_lines[ia].data(), bank_lines[ib].data(), len));
        }
        return drama::median_double(vals);
    };

    for (size_t r = 0; r < regions.size(); ++r) {
        if (!probe_region[r]) continue;
        const auto& rb = region_banks[r];
        if (rb.size() < 4) continue;
        const auto& reg = regions[r];
        const auto& ch_masks = known_ch_masks[r];

        // Group banks by known channel (from Stage 1 movntdq or region.interleave)
        // so we only probe intra-channel pairs.
        std::map<uint64_t, std::vector<size_t>> by_ch;
        for (size_t idx : rb) {
            if (bank_lines[idx].size() < 256) continue;
            const uint64_t pa = dominant_bank_pa(banks[idx], reg);
            uint64_t ch_key = 0;
            if (!ch_masks.empty()) {
                ch_key = drama::eval_masks(reg.transform(pa), ch_masks);
            }
            if (reg.interleave.enabled() && !reg.interleave.has_channel) {
                ch_key += reg.interleave_channel(pa) *
                          (uint64_t(1) << ch_masks.size());
            }
            by_ch[ch_key].push_back(idx);
        }

        auto gcd_sz = [](size_t a, size_t b) {
            while (b != 0) {
                const size_t t = a % b;
                a = b;
                b = t;
            }
            return a;
        };

        size_t total_pairs = 0;
        for (const auto& kv : by_ch) {
            const size_t sz = kv.second.size();
            if (sz < 4) continue;
            if (sz <= 64) {
                total_pairs += (sz * (sz - 1)) / 2;
            } else {
                const size_t anchors = std::min<size_t>(32, sz);
                total_pairs += anchors * (sz - 1) - (anchors * (anchors - 1)) / 2;
            }
        }
        if (total_pairs == 0) continue;
        logInfo("Region %zu: x86 streaming-read bank-group probe (%zu intra-channel pairs across %zu channel%s, CPUs %d,%d)...\n",
                r, total_pairs, by_ch.size(), by_ch.size() == 1 ? "" : "s", pool.cpu0, pool.cpu1);

        for (const auto& kv : by_ch) {
            const auto& cb = kv.second;
            const size_t sz = cb.size();
            if (sz < 4) continue;
            if (sz <= 64) {
                for (size_t a = 0; a < sz; ++a) {
                    for (size_t b = a + 1; b < sz; ++b) {
                        const size_t ia = cb[a], ib = cb[b];
                        if (bg_timings[ia][ib] > 0.0) continue;
                        const double t = measure_pair(ia, ib);
                        bg_timings[ia][ib] = bg_timings[ib][ia] = t;
                    }
                }
            } else {
                // Pick anchors with a coprime stride so low GF(2) bank-code bits
                // cycle evenly instead of locking to 0 (which power-of-two strides do).
                const size_t anchors = std::min<size_t>(32, sz);
                size_t step = (sz * 5) / 8;
                if ((step & 1) == 0) ++step;
                while (step < sz && gcd_sz(step, sz) != 1) step += 2;
                if (step >= sz || gcd_sz(step, sz) != 1) step = 1;
                for (size_t k = 0; k < anchors; ++k) {
                    const size_t ia = cb[(k * step) % sz];
                    for (size_t b = 0; b < sz; ++b) {
                        const size_t ib = cb[b];
                        if (ia == ib || bg_timings[ia][ib] > 0.0) continue;
                        const double t = measure_pair(ia, ib);
                        bg_timings[ia][ib] = bg_timings[ib][ia] = t;
                    }
                }
            }
        }
    }
    return bg_timings;
}

// Stage 3 (x86 DDR4/5 fallback): Half-duplex Read-vs-Write channel probe.
// When single-bank movntdq writes and streaming reads both stay below a fast
// channel's peak bandwidth (e.g. single-rank DDR4-2600+ where 2 * tCCD_L < 1 ch),
// running streaming reads on Core 0 against continuous distinct-line movntdq
// writes on Core 1 triggers half-duplex R<->W turnaround and IMC WPQ drain stalls
// iff both banks share a memory channel. When Bank Groups are already known,
// probing cross-BG pairs across 1-2 representative banks per BG resolves channels
// in milliseconds.
static std::vector<std::vector<double>> probe_x86_channels_rw(
    X86DualCorePool& pool,
    const std::vector<std::vector<const uint8_t*>>& bank_lines,
    const drama::BankSets& banks,
    const std::vector<drama::Region>& orig_regions,
    const std::vector<drama::Region>& cur_regions,
    const std::vector<std::vector<size_t>>& region_banks,
    const std::vector<drama::HierarchyResult>& hier_results,
    const std::vector<bool>& probe_region) {
    const size_t n = banks.size();
    std::vector<std::vector<double>> rw_timings(n, std::vector<double>(n, 0.0));

    auto measure_pair = [&](size_t ia, size_t ib) -> double {
        const size_t rd_a = std::min<size_t>(1024, bank_lines[ia].size()) & ~size_t(3);
        const size_t rd_b = std::min<size_t>(1024, bank_lines[ib].size()) & ~size_t(3);
        const size_t wr_a = std::min<size_t>(256, bank_lines[ia].size());
        const size_t wr_b = std::min<size_t>(256, bank_lines[ib].size());
        if (rd_a < 256 || rd_b < 256 || wr_a < 128 || wr_b < 128) return 0.0;
        double best = 1e18;
        for (int r = 0; r < 4; ++r) {
            const double t_ab = pool.run_rw(bank_lines[ia].data(), rd_a, bank_lines[ib].data(), wr_b);
            const double t_ba = pool.run_rw(bank_lines[ib].data(), rd_b, bank_lines[ia].data(), wr_a);
            if (t_ab > 0.0 && t_ba > 0.0) {
                best = std::min(best, 0.5 * (t_ab + t_ba));
            }
        }
        return (best < 1e17) ? best : 0.0;
    };

    // Warm up the R/W probe path before timing region pairs.
    for (size_t a = 0; a < n; ++a) {
        if (bank_lines[a].size() < 256) continue;
        for (size_t b = a + 1; b < n; ++b) {
            if (bank_lines[b].size() < 256) continue;
            for (int w = 0; w < 6; ++w) measure_pair(a, b);
            a = n;
            break;
        }
    }

    for (size_t r = 0; r < orig_regions.size(); ++r) {
        if (!probe_region[r]) continue;
        const auto& rb = region_banks[r];
        if (rb.size() < 4) continue;
        const auto& hr = hier_results[r];
        const auto& reg = cur_regions[r];

        if (hr.bank_group.found && reg.bank_group_bits >= 2 &&
            reg.functions.size() > reg.bank_group_bits &&
            hr.bank_group.bank_groups <= 64) {
            const size_t within_bits = reg.functions.size() - reg.bank_group_bits;
            const size_t reps_per_bg =
                (hr.bank_group.bank_groups <= 16) ? 4 :
                ((hr.bank_group.bank_groups <= 32) ? 2 : 1);
            std::map<std::pair<uint64_t, uint64_t>, std::vector<size_t>> by_bg;
            for (size_t idx : rb) {
                if (bank_lines[idx].size() < 256) continue;
                const uint64_t pa = dominant_bank_pa(banks[idx], reg);
                const uint64_t adj = reg.addr_offset.apply(pa);
                const uint64_t ch = (reg.interleave.enabled() && !reg.interleave.has_channel)
                                        ? reg.interleave_channel(pa) : 0;
                const uint64_t local_code = drama::eval_masks(reg.interleave.transform(adj),
                                                              reg.functions);
                const uint64_t bg_code = local_code >> within_bits;
                auto& vec = by_bg[std::make_pair(ch, bg_code)];
                if (vec.size() < reps_per_bg) vec.push_back(idx);
            }
            if (by_bg.size() < 4) continue;
            std::vector<std::pair<std::pair<uint64_t, uint64_t>, size_t>> reps;
            for (const auto& kv : by_bg)
                for (size_t idx : kv.second) reps.push_back(std::make_pair(kv.first, idx));
            logInfo("Region %zu: x86 read-vs-write channel probe (%zu reps across %zu bank groups, CPUs %d,%d)...\n",
                    r, reps.size(), by_bg.size(), pool.cpu0, pool.cpu1);
            for (size_t a = 0; a < reps.size(); ++a) {
                for (size_t b = a + 1; b < reps.size(); ++b) {
                    if (reps[a].first.first != reps[b].first.first) continue;
                    if (reps[a].first.second == reps[b].first.second) continue;
                    const size_t ia = reps[a].second, ib = reps[b].second;
                    if (rw_timings[ia][ib] > 0.0) continue;
                    const double t = measure_pair(ia, ib);
                    rw_timings[ia][ib] = rw_timings[ib][ia] = t;
                }
            }
        } else {
            std::vector<size_t> valid_rb;
            for (size_t idx : rb)
                if (bank_lines[idx].size() >= 256) valid_rb.push_back(idx);
            const size_t nr = valid_rb.size();
            if (nr < 4) continue;
            if (nr <= 64) {
                logInfo("Region %zu: x86 read-vs-write channel probe (%zu x %zu banks, CPUs %d,%d)...\n",
                        r, nr, nr, pool.cpu0, pool.cpu1);
                for (size_t a = 0; a < nr; ++a) {
                    for (size_t b = a + 1; b < nr; ++b) {
                        const size_t ia = valid_rb[a], ib = valid_rb[b];
                        if (rw_timings[ia][ib] > 0.0) continue;
                        const double t = measure_pair(ia, ib);
                        rw_timings[ia][ib] = rw_timings[ib][ia] = t;
                    }
                }
            } else {
                const size_t anchors = 16;
                logInfo("Region %zu: x86 read-vs-write channel probe (%zu anchors x %zu banks, CPUs %d,%d)...\n",
                        r, anchors, nr, pool.cpu0, pool.cpu1);
                for (size_t k = 0; k < anchors; ++k) {
                    const size_t ia = valid_rb[(k * nr) / anchors];
                    for (size_t b = 0; b < nr; ++b) {
                        const size_t ib = valid_rb[b];
                        if (ia == ib || rw_timings[ia][ib] > 0.0) continue;
                        const double t = measure_pair(ia, ib);
                        rw_timings[ia][ib] = rw_timings[ib][ia] = t;
                    }
                }
            }
        }
    }
    return rw_timings;
}

#elif defined(__aarch64__)

// Persistent 2-core helper for AArch64 bandwidth-contention probing (e.g. symmetric
// single-rank LPDDR4X/DDR4/DDR5 SoCs such as Apple M1 where single-core DC CIVAC
// and serialized latency cannot separate equidistant memory channels). Pre-flushes
// PA-sorted same-bank lines with DC CIVAC + DSB SY outside the timed window, then
// launches synchronized 4-way unrolled streaming reads on two performance cores.
struct Arm64DualCorePool {
    pthread_t helper;
    bool started = false;
    int cpu0 = 0;
    int cpu1 = 1;
    uint64_t cntfrq = 24000000ULL;
    cpu_set_t saved_mask;
    bool have_saved_mask = false;

    std::atomic<uint64_t> epoch{0};
    std::atomic<bool> stop{false};
    std::atomic<int> bar_cnt{0};
    std::atomic<int> bar_sense{0};
    std::atomic<int> done{0};

    const uint8_t* const* rd_lines[2] = {nullptr, nullptr};
    size_t rd_count = 0;
    double cyc_per_line[2] = {0.0, 0.0};

    inline void barrier_wait(int& local_sense) {
        local_sense ^= 1;
        if (bar_cnt.fetch_add(1, std::memory_order_acq_rel) == 1) {
            bar_cnt.store(0, std::memory_order_relaxed);
            bar_sense.store(local_sense, std::memory_order_release);
        } else {
            while (bar_sense.load(std::memory_order_acquire) != local_sense) {
                asm volatile("yield");
            }
        }
    }

    void exec_body(int id) {
        int ls = 0;
        const uint8_t* const* ptrs = rd_lines[id];
        const size_t n = rd_count;
        for (size_t j = 0; j < n; ++j) {
            clflush(ptrs[j]);
        }
        asm volatile("dsb sy" ::: "memory");
        barrier_wait(ls);
        uint64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0;
        const uint64_t t0 = rdtsc();
        for (size_t j = 0; j + 3 < n; j += 4) {
            s0 += *reinterpret_cast<const uint64_t*>(ptrs[j + 0]);
            s1 += *reinterpret_cast<const uint64_t*>(ptrs[j + 1]);
            s2 += *reinterpret_cast<const uint64_t*>(ptrs[j + 2]);
            s3 += *reinterpret_cast<const uint64_t*>(ptrs[j + 3]);
        }
        asm volatile("dsb sy" ::: "memory");
        const uint64_t t1 = rdtsc();
        uint64_t sink = s0 + s1 + s2 + s3;
        asm volatile("" : "+r"(sink));
        // Normalize to 3 GHz-equivalent cycles/line so thresholds are invariant
        // across AArch64 counter frequencies (19.2 MHz - 1 GHz).
        cyc_per_line[id] = n ? ((double(t1 - t0) * 3.0e9) / (double(cntfrq) * double(n))) : 0.0;
    }

    static void* helper_main(void* arg) {
        Arm64DualCorePool* p = static_cast<Arm64DualCorePool*>(arg);
        cpu_set_t pin;
        CPU_ZERO(&pin);
        CPU_SET(p->cpu1, &pin);
        sched_setaffinity(0, sizeof(pin), &pin);
        uint64_t my_ep = 0;
        while (true) {
            while (p->epoch.load(std::memory_order_acquire) == my_ep) {
                if (p->stop.load(std::memory_order_relaxed)) return nullptr;
                asm volatile("yield");
            }
            my_ep = p->epoch.load(std::memory_order_acquire);
            if (p->stop.load(std::memory_order_relaxed)) return nullptr;
            p->exec_body(1);
            p->done.store(1, std::memory_order_release);
        }
    }

    bool start(int c0, int c1) {
        cpu0 = c0;
        cpu1 = c1;
        uint64_t freq = 0;
        asm volatile("mrs %0, cntfrq_el0" : "=r"(freq));
        cntfrq = freq ? freq : 24000000ULL;
        CPU_ZERO(&saved_mask);
        have_saved_mask = (sched_getaffinity(0, sizeof(saved_mask), &saved_mask) == 0);
        cpu_set_t pin;
        CPU_ZERO(&pin);
        CPU_SET(cpu0, &pin);
        if (sched_setaffinity(0, sizeof(pin), &pin) != 0) return false;
        if (pthread_create(&helper, nullptr, helper_main, this) != 0) {
            if (have_saved_mask) sched_setaffinity(0, sizeof(saved_mask), &saved_mask);
            return false;
        }
        started = true;
        return true;
    }

    double run_read(const uint8_t* const* a, const uint8_t* const* b, size_t n) {
        n &= ~size_t(3);
        if (n < 64) return 0.0;
        rd_lines[0] = a;
        rd_lines[1] = b;
        rd_count = n;
        bar_cnt.store(0, std::memory_order_relaxed);
        bar_sense.store(0, std::memory_order_relaxed);
        done.store(0, std::memory_order_relaxed);
        epoch.fetch_add(1, std::memory_order_release);
        exec_body(0);
        while (done.load(std::memory_order_acquire) == 0) asm volatile("yield");
        return 0.5 * (cyc_per_line[0] + cyc_per_line[1]);
    }

    void shutdown() {
        if (!started) return;
        stop.store(true, std::memory_order_release);
        epoch.fetch_add(1, std::memory_order_release);
        pthread_join(helper, nullptr);
        started = false;
        if (have_saved_mask) sched_setaffinity(0, sizeof(saved_mask), &saved_mask);
    }

    ~Arm64DualCorePool() { shutdown(); }
};

static double measure_arm64_read_pair(
    Arm64DualCorePool& pool,
    const std::vector<std::vector<const uint8_t*>>& bank_lines,
    size_t ia, size_t ib) {
    const size_t len = std::min(bank_lines[ia].size(), bank_lines[ib].size()) & ~size_t(3);
    if (len < 256) return 0.0;
    std::vector<double> vals;
    vals.reserve(3);
    for (int r = 0; r < 3; ++r) {
        vals.push_back(pool.run_read(bank_lines[ia].data(), bank_lines[ib].data(), len));
    }
    return drama::median_double(vals);
}

// 2-thread pre-flushed streaming-read pairwise bandwidth probe for AArch64.
// Saturates per-channel (e.g. 16-bit LPDDR4X on Apple M1) or per-BG bandwidth
// when both cores target the same channel/BG, cleanly separating symmetric channels.
static std::vector<std::vector<double>> probe_arm64_bw_read(
    Arm64DualCorePool& pool,
    const std::vector<std::vector<const uint8_t*>>& bank_lines,
    const std::vector<drama::Region>& regions,
    const std::vector<std::vector<size_t>>& region_banks,
    const std::vector<bool>& probe_region) {
    const size_t n = bank_lines.size();
    std::vector<std::vector<double>> bw_timings(n, std::vector<double>(n, 0.0));

    // Warm up performance cores and memory fabric clocks before probing.
    for (size_t a = 0; a < n; ++a) {
        if (bank_lines[a].size() < 256) continue;
        for (size_t b = a + 1; b < n; ++b) {
            if (bank_lines[b].size() < 256) continue;
            const size_t len = std::min(bank_lines[a].size(), bank_lines[b].size()) & ~size_t(3);
            for (int w = 0; w < 10; ++w)
                pool.run_read(bank_lines[a].data(), bank_lines[b].data(), len);
            a = n;
            break;
        }
    }

    for (size_t r = 0; r < regions.size(); ++r) {
        if (!probe_region[r]) continue;
        const auto& rb = region_banks[r];
        const size_t nr = rb.size();
        if (nr < 4) continue;
        if (nr <= 128) {
            logInfo("Region %zu: AArch64 streaming-read bandwidth probe (%zu x %zu banks, CPUs %d,%d)...\n",
                    r, nr, nr, pool.cpu0, pool.cpu1);
            for (size_t a = 0; a < nr; ++a) {
                for (size_t b = a + 1; b < nr; ++b) {
                    const size_t ia = rb[a], ib = rb[b];
                    if (bw_timings[ia][ib] > 0.0) continue;
                    const double t = measure_arm64_read_pair(pool, bank_lines, ia, ib);
                    bw_timings[ia][ib] = bw_timings[ib][ia] = t;
                }
            }
        } else {
            const size_t anchors = 32;
            logInfo("Region %zu: AArch64 streaming-read bandwidth probe (%zu anchors x %zu banks, CPUs %d,%d)...\n",
                    r, anchors, nr, pool.cpu0, pool.cpu1);
            for (size_t k = 0; k < anchors; ++k) {
                const size_t ia = rb[(k * nr) / anchors];
                for (size_t b = 0; b < nr; ++b) {
                    const size_t ib = rb[b];
                    if (ia == ib || bw_timings[ia][ib] > 0.0) continue;
                    const double t = measure_arm64_read_pair(pool, bank_lines, ia, ib);
                    bw_timings[ia][ib] = bw_timings[ib][ia] = t;
                }
            }
        }
    }
    return bw_timings;
}

static void probe_arm64_bw_bg_dense(
    Arm64DualCorePool& pool,
    const std::vector<std::vector<const uint8_t*>>& bank_lines,
    const drama::BankSets& banks,
    const drama::Region& orig_reg,
    const std::vector<size_t>& rb,
    const drama::BankGroupResult& bg_res,
    size_t region_idx,
    std::vector<std::vector<double>>& bw_timings) {
    if (!bg_res.found || bg_res.nested_functions.empty()) return;
    const size_t m = bg_res.nested_functions.size();
    const size_t bg_bits = bg_res.functions.size();
    if (bg_bits < 2 || bg_bits >= m) return;
    const size_t within_bits = m - bg_bits;
    const size_t reps_per_bg = (bg_res.bank_groups <= 32) ? 2 : 1;

    std::vector<std::pair<size_t, size_t>> by_deg;
    by_deg.reserve(rb.size());
    for (size_t idx : rb) {
        size_t deg = 0;
        for (size_t j : rb) if (j != idx && bw_timings[idx][j] > 0.0) ++deg;
        by_deg.push_back(std::make_pair(deg, idx));
    }
    std::sort(by_deg.begin(), by_deg.end(),
              [](const std::pair<size_t, size_t>& a, const std::pair<size_t, size_t>& b) {
                  return a.first == b.first ? a.second < b.second : a.first > b.first;
              });

    std::map<std::pair<uint64_t, uint64_t>, std::vector<size_t>> by_bg;
    for (const auto& kv : by_deg) {
        const size_t idx = kv.second;
        const uint64_t pa = dominant_bank_pa(banks[idx], orig_reg);
        const uint64_t adj = orig_reg.addr_offset.apply(pa);
        const uint64_t ch = (orig_reg.interleave.enabled() && !orig_reg.interleave.has_channel)
                                ? orig_reg.interleave_channel(pa) : 0;
        const uint64_t local_code = drama::eval_masks(orig_reg.interleave.transform(adj),
                                                      bg_res.nested_functions);
        const uint64_t bg_code = local_code >> within_bits;
        auto& vec = by_bg[std::make_pair(ch, bg_code)];
        if (vec.size() < reps_per_bg) vec.push_back(idx);
    }

    if (by_bg.size() < 4 || by_bg.size() > 128) return;
    std::vector<std::pair<std::pair<uint64_t, uint64_t>, size_t>> reps;
    for (const auto& kv : by_bg)
        for (size_t idx : kv.second) reps.push_back(std::make_pair(kv.first, idx));

    logInfo("Region %zu: dense AArch64 streaming-read L2 probe (%zu reps across %zu bank groups, CPUs %d,%d)...\n",
            region_idx, reps.size(), by_bg.size(), pool.cpu0, pool.cpu1);
    for (size_t a = 0; a < reps.size(); ++a) {
        for (size_t b = a + 1; b < reps.size(); ++b) {
            if (reps[a].first.first != reps[b].first.first) continue;
            if (reps[a].first.second == reps[b].first.second) continue;
            const size_t ia = reps[a].second, ib = reps[b].second;
            if (bw_timings[ia][ib] > 0.0) continue;
            const double t = measure_arm64_read_pair(pool, bank_lines, ia, ib);
            bw_timings[ia][ib] = bw_timings[ib][ia] = t;
        }
    }
}

#endif // __x86_64__ / __aarch64__

static size_t hierarchy_tier_count(const drama::HierarchyResult& h) {
    return (h.bank_group.found ? 1 : 0) + (h.rank_found ? 1 : 0) +
           (h.subchannel_found ? 1 : 0) + (h.channel_found ? 1 : 0);
}

// Shared hierarchy probe + recovery pipeline used by both live `measure` and `-P <map_file>`.
static std::vector<drama::HierarchyResult> run_hierarchy_recovery(
    const drama::BankSets& banks,
    const std::vector<std::vector<addrpair>>& live_sets,
    std::vector<drama::Region>& regions) {
    const std::vector<drama::Region> orig_regions = regions;
    const auto bg_timings = probe_bank_groups(live_sets, banks, regions);
    const auto bank_lat_vecs = probe_bank_latencies_multi(live_sets);
    auto hier_results = drama::recover_hierarchy(
        banks, regions, bg_timings, drama::BankGroupOptions(), nullptr, &bank_lat_vecs);

#if defined(__x86_64__)
    // Group bank indices per region so we can check which regions still lack
    // bank-group or channel separation after the standard clflush/latency pass.
    std::vector<bool> is_alias_target(regions.size(), false);
    for (const auto& reg : orig_regions)
        if (reg.has_alias && reg.alias_region < regions.size())
            is_alias_target[reg.alias_region] = true;
    std::vector<std::vector<size_t>> region_banks(regions.size());
    for (size_t r = 0; r < regions.size(); ++r) {
        if (orig_regions[r].has_alias) continue;
        for (size_t i = 0; i < banks.size(); ++i) {
            size_t hits = 0;
            for (auto a : banks[i]) if (orig_regions[r].contains(a)) ++hits;
            if (is_alias_target[r] ? (hits > 0) : (hits * 2 > banks[i].size()))
                region_banks[r].push_back(i);
        }
    }

    std::vector<bool> needs_ch(regions.size(), false);
    std::vector<bool> needs_bg(regions.size(), false);
    bool any_ch = false, any_bg = false;
    for (size_t r = 0; r < regions.size(); ++r) {
        if (region_banks[r].size() < 4 || orig_regions[r].functions.size() < 2) continue;
        const bool can_ch = !orig_regions[r].interleave.enabled() ||
                            orig_regions[r].interleave.has_channel;
        if (can_ch && !hier_results[r].channel_found) { needs_ch[r] = true; any_ch = true; }
        if (!hier_results[r].bank_group.found) { needs_bg[r] = true; any_bg = true; }
    }

    if (any_ch || any_bg) {
        const auto phys_cpus = discover_physical_cpus(2);
        if (phys_cpus.size() >= 2 && mapping != nullptr && mapping_size >= g_page_size) {
            X86DualCorePool pool;
            if (pool.start(phys_cpus[0], phys_cpus[1])) {
                std::vector<std::vector<double>> nt_timings;
                std::vector<bool> nt_is_bg(regions.size(), false);
                std::vector<std::vector<uint64_t>> known_ch_masks(regions.size());
                if (any_ch) {
                    const auto nt_bundles = build_nt_bundles(live_sets, orig_regions);
                    nt_timings = probe_x86_channels_nt(
                        pool, nt_bundles, orig_regions, region_banks, needs_ch);
                    const std::vector<std::vector<double>> empty_t(
                        banks.size(), std::vector<double>(banks.size(), 0.0));
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!needs_ch[r]) continue;
                        // Classify what movntdq saturated:
                        //   - k <= 4 (e.g. DDR5 4 banks/BG): movntdq saturated tCCD_L (Bank Groups),
                        //     NOT channels! Run a dense BG-rep pass when sparse so L2 can inspect
                        //     cross-BG pairs for sub-channels/channels, and skip Stage-2 BG reads.
                        //   - k >= 8 (e.g. DDR4 16 banks/ch): movntdq saturated the shared Channel;
                        //     extract known_ch_masks so Stage-2 streaming reads run intra-channel.
                        const auto bg_chk = drama::recover_region_bank_groups(
                            banks, orig_regions[r], nt_timings);
                        if (bg_chk.found && bg_chk.banks_per_group <= 4) {
                            nt_is_bg[r] = true;
                            needs_bg[r] = false;
                            if (region_banks[r].size() > 128) {
                                probe_x86_nt_bg_dense(
                                    pool, nt_bundles, banks, orig_regions[r],
                                    region_banks[r], bg_chk, r, nt_timings);
                            }
                            continue;
                        }
                        const auto ch_only = drama::recover_region_hierarchy(
                            banks, orig_regions[r], empty_t, drama::BankGroupOptions(),
                            nullptr, nullptr, &nt_timings);
                        if (ch_only.channel_found && ch_only.channel_bits > 0 &&
                            ch_only.nested_functions.size() >= ch_only.channel_bits) {
                            known_ch_masks[r].assign(
                                ch_only.nested_functions.end() - static_cast<std::ptrdiff_t>(ch_only.channel_bits),
                                ch_only.nested_functions.end());
                            // If Pass 1's pairwise probe latched onto this same channel
                            // subspace as bank_group (e.g., 1R dual-channel DDR3 with
                            // 8 banks/ch), tier promotion will clear bank_group; run
                            // Stage-2 intra-channel reads to check for real bank groups.
                            if (hier_results[r].bank_group.found && !hier_results[r].subchannel_found &&
                                !needs_bg[r] && regions[r].bank_group_bits == known_ch_masks[r].size() &&
                                regions[r].functions.size() >= regions[r].bank_group_bits) {
                                std::vector<uint64_t> pass1_bg(
                                    regions[r].functions.end() -
                                        static_cast<std::ptrdiff_t>(regions[r].bank_group_bits),
                                    regions[r].functions.end());
                                if (drama::same_gf2_span(pass1_bg, known_ch_masks[r])) {
                                    needs_bg[r] = true;
                                }
                            }
                        }
                    }
                }

                // Also carry forward channels already recovered by serialized latencies.
                for (size_t r = 0; r < regions.size(); ++r) {
                    if (known_ch_masks[r].empty() && hier_results[r].channel_found &&
                        hier_results[r].channel_bits > 0 &&
                        regions[r].functions.size() >= hier_results[r].channel_bits) {
                        known_ch_masks[r].assign(
                            regions[r].functions.end() - static_cast<std::ptrdiff_t>(hier_results[r].channel_bits),
                            regions[r].functions.end());
                    }
                }

                // Collect PA-sorted cache lines lazily only for regions that need
                // Stage-2 streaming reads (or Stage-3 half-duplex R/W fallback).
                any_bg = false;
                for (bool b : needs_bg) if (b) any_bg = true;
                std::vector<std::vector<const uint8_t*>> bank_lines(banks.size());
                std::vector<std::vector<double>> x86_bg_timings;
                if (any_bg) {
                    std::vector<bool> need_bank(banks.size(), false);
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!needs_bg[r]) continue;
                        for (size_t idx : region_banks[r]) need_bank[idx] = true;
                    }
                    bank_lines = collect_bank_read_lines(banks, orig_regions, need_bank, 8192);
                    x86_bg_timings = probe_x86_bank_groups_read(
                        pool, bank_lines, banks, orig_regions, region_banks, needs_bg, known_ch_masks);
                }

                bool updated = false;
                for (size_t r = 0; r < regions.size(); ++r) {
                    if (!needs_ch[r] && !needs_bg[r]) continue;
                    const auto& eff_bg = nt_is_bg[r] ? nt_timings : (needs_bg[r] ? x86_bg_timings : bg_timings);
                    const auto* eff_ch = (needs_ch[r] && !nt_is_bg[r])
                                             ? &nt_timings
                                             : (hier_results[r].channel_from_pairwise ? &bg_timings : nullptr);
                    const auto* eff_lats = (needs_ch[r] && !nt_is_bg[r]) ? nullptr : &bank_lat_vecs;
                    auto res = drama::recover_region_hierarchy(
                        banks, orig_regions[r], eff_bg, drama::BankGroupOptions(),
                        nullptr, eff_lats, eff_ch);
                    const size_t new_tiers = hierarchy_tier_count(res);
                    const size_t old_tiers = hierarchy_tier_count(hier_results[r]);
                    const bool promoted_to_channel =
                        (new_tiers == old_tiers) && res.channel_found && !hier_results[r].channel_found;
                    if ((new_tiers > old_tiers || promoted_to_channel) &&
                        !res.nested_functions.empty()) {
                        regions[r] = orig_regions[r];
                        regions[r].functions = res.nested_functions;
                        regions[r].bank_group_bits = res.bank_group_bits;
                        regions[r].rank_bits = res.rank_bits;
                        regions[r].subchannel_bits = res.subchannel_bits;
                        regions[r].channel_bits = res.channel_bits;
                        hier_results[r] = std::move(res);
                        updated = true;
                    } else if (!res.diag.empty()) {
                        hier_results[r].diag += res.diag;
                    }
                }

                // Stage 3 fallback: for any region that still lacks channel separation
                // (e.g. fast 1Rx8 DDR4-2600+ where single-bank movntdq/reads stay below
                // channel peak or hit IMC WPQ coalescing), or where Stage 1 movntdq was
                // flat and Stage 2 streaming reads promoted >= 4 DDR5 sub-channels to
                // channels without a parent channel tier, run a half-duplex Read-vs-Write
                // channel probe. Skip regions where ranks were already recovered without
                // channels (all cross-rank diffs were slow, proving single-channel 2R/4R).
                std::vector<bool> needs_rw(regions.size(), false);
                bool any_rw = false;
                for (size_t r = 0; r < regions.size(); ++r) {
                    if (!needs_ch[r]) continue;
                    const bool check_ddr5_parent =
                        known_ch_masks[r].empty() &&
                        hier_results[r].bank_group.found &&
                        hier_results[r].channel_found &&
                        hier_results[r].channel_from_pairwise &&
                        !hier_results[r].subchannel_found &&
                        hier_results[r].channels >= 4 &&
                        hier_results[r].bank_group.bank_groups >= 16;
                    if (hier_results[r].channel_found && !check_ddr5_parent) continue;
                    if (!check_ddr5_parent && hier_results[r].rank_found) continue;
                    needs_rw[r] = true;
                    any_rw = true;
                }
                if (any_rw) {
                    std::vector<bool> need_extra(banks.size(), false);
                    bool any_extra = false;
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!needs_rw[r]) continue;
                        for (size_t idx : region_banks[r]) {
                            if (bank_lines[idx].size() < 256) {
                                need_extra[idx] = true;
                                any_extra = true;
                            }
                        }
                    }
                    if (any_extra) {
                        auto extra_lines = collect_bank_read_lines(banks, orig_regions, need_extra, 2048);
                        for (size_t i = 0; i < banks.size(); ++i) {
                            if (need_extra[i] && extra_lines[i].size() > bank_lines[i].size()) {
                                bank_lines[i] = std::move(extra_lines[i]);
                            }
                        }
                    }
                    const auto rw_timings = probe_x86_channels_rw(
                        pool, bank_lines, banks, orig_regions, regions, region_banks,
                        hier_results, needs_rw);
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!needs_rw[r]) continue;
                        const auto& eff_bg = nt_is_bg[r] ? nt_timings : (needs_bg[r] ? x86_bg_timings : bg_timings);
                        auto res = drama::recover_region_hierarchy(
                            banks, orig_regions[r], eff_bg, drama::BankGroupOptions(),
                            nullptr, nullptr, &rw_timings);
                        const size_t new_tiers = hierarchy_tier_count(res);
                        const size_t old_tiers = hierarchy_tier_count(hier_results[r]);
                        const bool promoted_to_channel =
                            (new_tiers == old_tiers) && res.channel_found &&
                            !hier_results[r].channel_found;
                        if (res.channel_found &&
                            (new_tiers > old_tiers || promoted_to_channel) &&
                            !res.nested_functions.empty()) {
                            regions[r] = orig_regions[r];
                            regions[r].functions = res.nested_functions;
                            regions[r].bank_group_bits = res.bank_group_bits;
                            regions[r].rank_bits = res.rank_bits;
                            regions[r].subchannel_bits = res.subchannel_bits;
                            regions[r].channel_bits = res.channel_bits;
                            hier_results[r] = std::move(res);
                            updated = true;
                        } else if (!res.diag.empty()) {
                            hier_results[r].diag += res.diag;
                        }
                    }
                }
                pool.shutdown();

                if (updated) {
                    drama::align_region_bases(banks, regions);
                    drama::unify_aliased_regions(banks, regions);
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!hier_results[r].nested_functions.empty()) {
                            hier_results[r].nested_functions = regions[r].functions;
                        }
                    }
                }
            }
        }
    }
#elif defined(__aarch64__)
    // Fallback for symmetric AArch64 SoCs/servers (e.g., single-rank LPDDR4X on
    // Apple M1) where single-core DC CIVAC and serialized latency cannot separate
    // equidistant memory channels: run 2-core pre-flushed streaming reads on the
    // fastest physical cores to saturate per-channel (or per-BG) bandwidth.
    std::vector<bool> is_alias_target(regions.size(), false);
    for (const auto& reg : orig_regions)
        if (reg.has_alias && reg.alias_region < regions.size())
            is_alias_target[reg.alias_region] = true;
    std::vector<std::vector<size_t>> region_banks(regions.size());
    for (size_t r = 0; r < regions.size(); ++r) {
        if (orig_regions[r].has_alias) continue;
        for (size_t i = 0; i < banks.size(); ++i) {
            size_t hits = 0;
            for (auto a : banks[i]) if (orig_regions[r].contains(a)) ++hits;
            if (is_alias_target[r] ? (hits > 0) : (hits * 2 > banks[i].size()))
                region_banks[r].push_back(i);
        }
    }

    std::vector<bool> needs_ch(regions.size(), false);
    bool any_ch = false;
    for (size_t r = 0; r < regions.size(); ++r) {
        if (region_banks[r].size() < 4 || orig_regions[r].functions.size() < 2) continue;
        const bool can_ch = !orig_regions[r].interleave.enabled() ||
                            orig_regions[r].interleave.has_channel;
        if (can_ch && !hier_results[r].channel_found) {
            needs_ch[r] = true;
            any_ch = true;
        }
    }

    if (any_ch) {
        const auto phys_cpus = discover_physical_cpus(2);
        if (phys_cpus.size() >= 2 && mapping != nullptr && mapping_size >= g_page_size) {
            std::vector<bool> need_bank(banks.size(), false);
            for (size_t r = 0; r < regions.size(); ++r) {
                if (!needs_ch[r]) continue;
                for (size_t idx : region_banks[r]) need_bank[idx] = true;
            }
            const auto bank_lines = collect_bank_read_lines(banks, orig_regions, need_bank, 8192);
            Arm64DualCorePool pool;
            if (pool.start(phys_cpus[0], phys_cpus[1])) {
                auto bw_timings = probe_arm64_bw_read(
                    pool, bank_lines, orig_regions, region_banks, needs_ch);
                std::vector<bool> bw_is_bg(regions.size(), false);
                for (size_t r = 0; r < regions.size(); ++r) {
                    if (!needs_ch[r]) continue;
                    const auto bg_chk = drama::recover_region_bank_groups(
                        banks, orig_regions[r], bw_timings);
                    if (bg_chk.found && bg_chk.banks_per_group <= 4) {
                        bw_is_bg[r] = true;
                        if (region_banks[r].size() > 128) {
                            probe_arm64_bw_bg_dense(
                                pool, bank_lines, banks, orig_regions[r],
                                region_banks[r], bg_chk, r, bw_timings);
                        }
                    }
                }
                pool.shutdown();

                bool updated = false;
                for (size_t r = 0; r < regions.size(); ++r) {
                    if (!needs_ch[r]) continue;
                    const auto& eff_bg = bw_is_bg[r] ? bw_timings : bg_timings;
                    const auto* eff_ch = bw_is_bg[r] ? nullptr : &bw_timings;
                    const auto* eff_lats = bw_is_bg[r] ? &bank_lat_vecs : nullptr;
                    auto res = drama::recover_region_hierarchy(
                        banks, orig_regions[r], eff_bg, drama::BankGroupOptions(),
                        nullptr, eff_lats, eff_ch);
                    const size_t new_tiers = hierarchy_tier_count(res);
                    const size_t old_tiers = hierarchy_tier_count(hier_results[r]);
                    const bool promoted_to_channel =
                        (new_tiers == old_tiers) && res.channel_found && !hier_results[r].channel_found;
                    if ((new_tiers > old_tiers || promoted_to_channel) &&
                        !res.nested_functions.empty()) {
                        regions[r] = orig_regions[r];
                        regions[r].functions = res.nested_functions;
                        regions[r].bank_group_bits = res.bank_group_bits;
                        regions[r].rank_bits = res.rank_bits;
                        regions[r].subchannel_bits = res.subchannel_bits;
                        regions[r].channel_bits = res.channel_bits;
                        hier_results[r] = std::move(res);
                        updated = true;
                    } else if (!res.diag.empty()) {
                        hier_results[r].diag += res.diag;
                    }
                }
                if (updated) {
                    drama::align_region_bases(banks, regions);
                    drama::unify_aliased_regions(banks, regions);
                    for (size_t r = 0; r < regions.size(); ++r) {
                        if (!hier_results[r].nested_functions.empty()) {
                            hier_results[r].nested_functions = regions[r].functions;
                        }
                    }
                }
            }
        }
    }
#endif
    return hier_results;
}

static size_t report_hierarchy_results(const std::vector<drama::HierarchyResult>& hier_results) {
    size_t hier_regions = 0;
    for (size_t r = 0; r < hier_results.size(); ++r) {
        const auto& h = hier_results[r];
        if (!h.diag.empty()) {
            logInfo("Region %zu hierarchy diag:\n%s", r, h.diag.c_str());
        }
        if (!h.bank_group.found && !h.rank_found && !h.subchannel_found && !h.channel_found) continue;
        ++hier_regions;
        if (h.bank_group.found) {
            printf("Region %zu: detected %llu bank groups (%zu banks/group; "
                   "same-BG delta %+.1f vs diff-BG max %+.1f, pair sep %.1f%%)\n",
                   r, (unsigned long long)h.bank_group.bank_groups,
                   h.bank_group.banks_per_group, h.bank_group.in_group_median,
                   h.bank_group.out_group_max, 100.0 * h.bank_group.pair_separation);
        }
        if (h.rank_found) {
            printf("Region %zu: detected %llu ranks (%zu %s/rank; "
                   "cross-rank delta %+.1f vs rest max %+.1f)\n",
                   r, (unsigned long long)h.ranks,
                   h.units_per_rank, h.bank_group.found ? "BGs" : "banks",
                   h.rank_delta, h.rank_out_max);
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
    return hier_regions;
}

// Bin live (va, pa) samples from the resident `mapping` across all expected banks
// of `regions` (used by `-P <map_file>` and to backfill partial live `measure`
// runs when fewer than `total_expected` sets were measured before solving).
static void collect_live_banks_from_mapping(
    const std::vector<drama::Region>& regions,
    drama::BankSets& pbanks,
    std::vector<std::vector<addrpair>>& plive,
    size_t max_per_bank = 16) {
    pbanks.clear();
    plive.clear();
    if (!mapping || mapping_size < g_page_size || g_pagemap_fd < 0) return;

    std::map<uint64_t, std::vector<addrpair>> by_bank;
    const uint64_t total_expected = drama::total_bank_count(regions);
    if (total_expected == 0) return;
    if (total_expected <= 32 && max_per_bank < 24) max_per_bank = 24;

    size_t full_banks = 0;
    // Sample randomly across the mapping to avoid sequential L3/SLC-slice correlation
    // (and avoid translating every 64B line of a multi-GB buffer).
    const size_t max_random_probes = std::max<size_t>(size_t(total_expected) * 512, 65536);
    const size_t num_lines = mapping_size / 64;
    for (size_t attempt = 0; attempt < max_random_probes && full_banks < total_expected; ++attempt) {
        const uint64_t r64 = (uint64_t(rand()) << 31) ^ uint64_t(rand());
        const size_t off = size_t(r64 % num_lines) * 64;
        const pointer va = reinterpret_cast<pointer>(mapping) + off;
        const pointer pa = getPhysicalAddr(va);
        uint64_t bid = 0;
        if (!fast_bank_id(regions, pa, bid)) continue;
        auto& vec = by_bank[bid];
        if (vec.size() < max_per_bank) {
            vec.push_back(addrpair(va, pa));
            if (vec.size() == max_per_bank) ++full_banks;
        }
    }
    // Fallback linear page sweep if any narrow region wasn't fully covered by random probes.
    if (full_banks < total_expected) {
        const size_t total_pages = mapping_size / g_page_size;
        const uintptr_t base_va = reinterpret_cast<uintptr_t>(mapping);
        const size_t chunk_pages = 4096;
        std::vector<uint64_t> pbuf(chunk_pages);
        for (size_t p_start = 0; p_start < total_pages && full_banks < total_expected; p_start += chunk_pages) {
            const size_t cnt = std::min(chunk_pages, total_pages - p_start);
            const uintptr_t va_start = base_va + p_start * g_page_size;
            const off_t pm_off = off_t((va_start / g_page_size) * sizeof(uint64_t));
            const ssize_t got = pread(g_pagemap_fd, pbuf.data(), cnt * sizeof(uint64_t), pm_off);
            if (got <= 0) break;
            const size_t got_pages = size_t(got) / sizeof(uint64_t);
            for (size_t pi = 0; pi < got_pages && full_banks < total_expected; ++pi) {
                const uint64_t entry = pbuf[pi];
                if (!(entry & (1ULL << 63))) continue;
                const uint64_t pfn = frameNumberFromPagemap(entry);
                if (pfn == 0) continue;
                const uint64_t pg_pa = pfn * g_page_size;
                const uintptr_t pg_va = va_start + pi * g_page_size;
                for (size_t cl = 0; cl < g_page_size && full_banks < total_expected; cl += 64) {
                    uint64_t bid = 0;
                    if (!fast_bank_id(regions, pg_pa + cl, bid)) continue;
                    auto& vec = by_bank[bid];
                    if (vec.size() < max_per_bank) {
                        vec.push_back(addrpair(pg_va + cl, pg_pa + cl));
                        if (vec.size() == max_per_bank) ++full_banks;
                    }
                }
            }
        }
    }
    for (auto& kv : by_bank) {
        if (kv.second.empty()) continue;
        std::vector<uint64_t> phys;
        phys.reserve(kv.second.size());
        for (const auto& ap : kv.second) phys.push_back(ap.second);
        pbanks.push_back(std::move(phys));
        plive.push_back(std::move(kv.second));
    }
}

struct RunTimings {
    double setup_s = -1.0;
    double pilot_s = -1.0;
    double probe_s = -1.0;
    double solve_s = -1.0;
    double hier_s = -1.0;
    double total_s = -1.0;
};

static double monotonic_seconds() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return double(ts.tv_sec) + 1e-9 * double(ts.tv_nsec);
}

static void print_timing_breakdown(const RunTimings& tm) {
    printf("Timing breakdown:");
    bool first = true;
    auto emit = [&](const char* label, double secs) {
        if (secs < 0.0) return;
        printf("%s %s=%.3fs", first ? "" : ",", label, secs);
        first = false;
    };
    emit("setup", tm.setup_s);
    emit("pilot", tm.pilot_s);
    emit("probing", tm.probe_s);
    emit("gf2_solve", tm.solve_s);
    emit("hierarchy", tm.hier_s);
    emit("end_to_end", tm.total_s);
    printf("\n");
}

// Solve both live timing sets and explicitly supplied offline sets through the
// same verified solver. Do not open the output until recovery has succeeded.
static int solve_mapping(const drama::BankSets& banks,
                         const std::vector<drama::Region>& ranges, bool automatic,
                         const std::vector<std::vector<addrpair>>* live_sets = nullptr,
                         bool detect_hierarchy = false,
                         RunTimings* timings = nullptr) {
    const double t_solve_start = monotonic_seconds();
    bool solve_recorded = false;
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
        bool used_asymmetric_fallback = false;
        auto recover_with_noise_fallback = [&](bool allow_auto) {
            options.automatic = allow_auto;
            options.max_outlier_rate = 0.0;
            used_outlier_tolerance = false;
            try {
                return drama::recover(banks, ranges, options);
            } catch (const std::exception&) {
                if (g_max_outlier_pct <= 0.0) throw;
                options.max_outlier_rate = g_max_outlier_pct / 100.0;
                auto res = drama::recover(banks, ranges, options);
                used_outlier_tolerance = true;
                return res;
            }
        };
        if (automatic) {
            recovered = recover_with_noise_fallback(true);
        } else {
            try {
                recovered = recover_with_noise_fallback(false);
            } catch (const std::exception&) {
                logInfo("%s\n", "Global single-region recovery failed; retrying with automatic asymmetric region discovery...");
                fflush(stdout);
                recovered = recover_with_noise_fallback(true);
                used_asymmetric_fallback = true;
            }
        }
        if (timings) timings->solve_s = monotonic_seconds() - t_solve_start;
        solve_recorded = true;
        bool sectioned = automatic || !ranges.empty() || recovered.size() > 1;
        for (const auto& region : recovered) {
            if (region.addr_offset.enabled() || region.interleave.enabled() ||
                !region.selectors.empty() || region.first != 0 || region.last != UINT64_MAX) {
                sectioned = true;
                break;
            }
        }
        if (used_asymmetric_fallback) {
            fprintf(stderr, "Note: global single-region recovery failed; recovered asymmetric mapping (%zu region%s).\n",
                    recovered.size(), recovered.size() == 1 ? "" : "s");
        }
        if (used_outlier_tolerance) {
            const auto stats = drama::count_mismatches(banks, recovered);
            const double pct = stats.second ? (100.0 * double(stats.first) / double(stats.second)) : 0.0;
            fprintf(stderr, "Note: strict recovery failed; recovered mapping with %zu/%zu (%.2f%%) "
                            "timing outliers excluded.\n", stats.first, stats.second, pct);
        }
        if (detect_hierarchy && live_sets && live_sets->size() == banks.size() && banks.size() >= 4) {
            const double t_hier_start = monotonic_seconds();
            const uint64_t total_expected = drama::total_bank_count(recovered);
            const drama::BankSets* hier_banks = &banks;
            const std::vector<std::vector<addrpair>>* hier_live = live_sets;
            drama::BankSets full_banks;
            std::vector<std::vector<addrpair>> full_live;
            if (total_expected > banks.size() && total_expected <= 4096 &&
                mapping != nullptr && mapping_size >= g_page_size && g_pagemap_fd >= 0) {
                logInfo("Recovered %llu banks from %zu measured sets; sampling all banks from mapping for hierarchy probing...\n",
                        (unsigned long long)total_expected, banks.size());
                collect_live_banks_from_mapping(recovered, full_banks, full_live);
                if (full_banks.size() > banks.size()) {
                    hier_banks = &full_banks;
                    hier_live = &full_live;
                }
            }
            const auto hier_results = run_hierarchy_recovery(*hier_banks, *hier_live, recovered);
            if (timings) timings->hier_s = monotonic_seconds() - t_hier_start;
            if (report_hierarchy_results(hier_results) == 0) {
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
        if (timings && !solve_recorded) timings->solve_s = monotonic_seconds() - t_solve_start;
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

static bool sample_random_in_ranges(const std::vector<drama::Region>& physical_ranges,
                                    pointer& virt_out, pointer& phys_out,
                                    size_t max_attempts = 100000) {
    for (size_t attempt = 0; attempt < max_attempts; ++attempt) {
        pointer v = 0, p = 0;
        getRandomAddress(&v, &p);
        if (physical_ranges.empty()) {
            virt_out = v;
            phys_out = p;
            return true;
        }
        for (size_t i = 0; i < physical_ranges.size(); ++i) {
            if (physical_ranges[i].contains(p)) {
                virt_out = v;
                phys_out = p;
                return true;
            }
        }
    }
    return false;
}

static int find_pilot_threshold(const std::vector<size_t>& hist, int min_b, int max_b,
                                int samebank_threshold, size_t measured) {
    if (samebank_threshold > 0) return samebank_threshold;
    if (samebank_threshold == -2) {
        return find_kmeans_threshold(hist.data(), min_b, max_b).threshold;
    }
    const size_t tail_trim = (measured >= 8192) ? 5 : 3;
    return find_gap_threshold(hist.data(), min_b, max_b, 5, tail_trim);
}

// Probe a single base address against unique random candidates, growing the
// probe set up to max_n_addrs until at least min_hits validated same-bank
// conflicts are observed (or max_n_addrs is reached). If forced_base is 0, a
// random base in physical_ranges is sampled.
static bool probe_single_base_for_bank_count(const std::vector<drama::Region>& physical_ranges,
                                             int samebank_threshold, bool validate_sets,
                                             int validation_tolerance,
                                             size_t target_n_addrs, size_t min_hits,
                                             size_t max_n_addrs, BankProbeSample& sample_out,
                                             pointer forced_base = 0,
                                             pointer forced_base_phys = 0) {
    pointer base = forced_base, base_phys = forced_base_phys;
    if (base == 0 && !sample_random_in_ranges(physical_ranges, base, base_phys)) return false;

    std::set<addrpair> seen;
    seen.insert(std::make_pair(base, base_phys));
    std::map<int, std::vector<addrpair>> timing;
    std::vector<size_t> hist(MAX_HIST_SIZE, 0);

    size_t measured = 0;
    size_t cur_target = std::min(target_n_addrs, max_n_addrs);
    const size_t row_hit_t = getTiming(base, base ^ 64);

    while (true) {
        size_t attempts = 0;
        const size_t attempt_limit = std::max<size_t>(cur_target * 200, 10000);
        while (measured < cur_target && attempts < attempt_limit) {
            ++attempts;
            pointer cand = 0, cand_phys = 0;
            getRandomAddress(&cand, &cand_phys);
            if (!physical_ranges.empty()) {
                bool in_range = false;
                for (size_t i = 0; i < physical_ranges.size(); ++i) {
                    if (physical_ranges[i].contains(cand_phys)) { in_range = true; break; }
                }
                if (!in_range) continue;
            }
            if (same_l1d_set(base_phys, cand_phys)) continue;
            const addrpair pair = std::make_pair(cand, cand_phys);
            if (!seen.insert(pair).second) continue;

            const size_t t = getTiming(base, cand);
            ++measured;
            if (t < MAX_HIST_SIZE) {
                timing[(int)t].push_back(pair);
            }
        }
        if (measured < 64) return false;

        std::fill(hist.begin(), hist.end(), 0);
        int min_b = MAX_HIST_SIZE;
        int max_b = 0;
        for (auto it = timing.begin(); it != timing.end(); ++it) {
            if (it->first < 0 || it->first >= MAX_HIST_SIZE) continue;
            hist[it->first] = it->second.size();
            if (it->first < min_b) min_b = it->first;
            if (it->first > max_b) max_b = it->first;
        }
        // Include synthetic row-hit sample in hist only (not in measured/timing)
        // so k-means/gap search always sees the low-latency anchor.
        if (row_hit_t < MAX_HIST_SIZE) {
            hist[row_hit_t] += 1;
            if ((int)row_hit_t < min_b) min_b = (int)row_hit_t;
            if ((int)row_hit_t > max_b) max_b = (int)row_hit_t;
        }
        if (min_b >= max_b) {
            if (cur_target >= max_n_addrs) return false;
            cur_target = std::min(max_n_addrs, cur_target * 2);
            continue;
        }

        const int th = find_pilot_threshold(hist, min_b, max_b, samebank_threshold, measured);
        std::vector<addrpair> candidates;
        if (th > 0) {
            for (auto it = timing.lower_bound(th); it != timing.end(); ++it) {
                candidates.insert(candidates.end(), it->second.begin(), it->second.end());
            }
        }

        const bool at_limit = (cur_target >= max_n_addrs || measured < cur_target);
        if (th > 0 && (candidates.size() >= min_hits || (at_limit && candidates.size() >= 4)) &&
            candidates.size() * 2 <= measured) {
            size_t valid_hits = candidates.size();
            if (validate_sets) {
                const int tol = (validation_tolerance >= 0)
                                    ? validation_tolerance
                                    : std::max(1, th / 50);
                const int val_th = (th > tol) ? (th - tol) : 0;
                valid_hits = 0;
                for (size_t i = 0; i < candidates.size(); ++i) {
                    if (getTiming(base, candidates[i].first) >= (uint64_t)val_th) {
                        ++valid_hits;
                    }
                }
            }
            if ((valid_hits >= min_hits || (at_limit && valid_hits >= 4)) &&
                valid_hits * 2 <= measured) {
                sample_out.measured = measured;
                sample_out.hits = valid_hits;
                logDebug("Pilot probe: base_phy=0x%lx measured=%zu hits=%zu th=%d (est=%.1f)\n",
                         base_phys, measured, valid_hits, th,
                         double(measured + 1) / double(valid_hits + 1));
                return true;
            }
        }

        if (at_limit) return false;
        cur_target = std::min(max_n_addrs, cur_target * 2);
    }
}

// Estimate the effective logical bank count from timing conflict fractions when
// firmware/OS metadata (SPD, SMBIOS, EDAC) is unavailable.
// Stage 1 adaptively sizes probe_n on a single pilot base; Stage 2 collects
// independent fixed-N probes (avoiding stopping-rule bias) and aggregates them.
static BankCountEstimate estimate_bank_count_by_timing(
    const std::vector<drama::Region>& physical_ranges,
    int samebank_threshold, bool validate_sets, int validation_tolerance) {
    BankCountEstimate empty;
    const size_t max_addrs = mapping_size / (1ULL << g_start_bit);
    const size_t max_probe_n = std::min<size_t>(32768, max_addrs / 2);
    if (max_probe_n < 128) return empty;

    // Stage 1: adaptive sizing probe to find the scale of B.
    const size_t init_n = std::min<size_t>(4096, max_probe_n);
    BankProbeSample sizing;
    bool got_sizing = false;
    for (int attempt = 0; attempt < 3 && !got_sizing; ++attempt) {
        got_sizing = probe_single_base_for_bank_count(
            physical_ranges, samebank_threshold, validate_sets, validation_tolerance,
            init_n, 24, max_probe_n, sizing);
    }
    if (!got_sizing || sizing.hits == 0) return empty;

    const double b0 = double(sizing.measured + 1) / double(sizing.hits + 1);
    size_t probe_n = static_cast<size_t>(std::ceil(b0 * 64.0));
    probe_n = std::max<size_t>(std::min<size_t>(2048, max_probe_n),
                               std::min<size_t>(probe_n, max_probe_n));

    // Build a PA-sorted address pool so Stage 2/3 can stratify pilot bases across
    // physical-address quantiles. On multi-region allocations with unequal region
    // shares (e.g. two 256-bank regions split 37/63), PA stratification eliminates
    // Binomial region-draw variance while remaining equivalent to random sampling
    // on uniform or bit-interleaved systems.
    const size_t kNumStrata = 12;
    const size_t pa_pool_target = std::min<size_t>(1024, max_probe_n);
    std::vector<addrpair> pa_pool;
    pa_pool.reserve(pa_pool_target);
    {
        std::set<addrpair> pa_seen;
        const size_t limit = std::max<size_t>(pa_pool_target * 20, 4096);
        for (size_t att = 0; att < limit && pa_pool.size() < pa_pool_target; ++att) {
            pointer v = 0, p = 0;
            if (!sample_random_in_ranges(physical_ranges, v, p)) break;
            const addrpair ap = std::make_pair(v, p);
            if (pa_seen.insert(ap).second) pa_pool.push_back(ap);
        }
        std::sort(pa_pool.begin(), pa_pool.end(),
                  [](const addrpair& a, const addrpair& b) { return a.second < b.second; });
    }

    auto probe_stratum = [&](size_t stratum, size_t p_n, BankProbeSample& out) -> bool {
        if (pa_pool.size() < kNumStrata) {
            for (int r = 0; r < 2; ++r) {
                if (probe_single_base_for_bank_count(
                        physical_ranges, samebank_threshold, validate_sets, validation_tolerance,
                        p_n, 4, p_n, out)) {
                    return true;
                }
            }
            return false;
        }
        const size_t lo = (stratum * pa_pool.size()) / kNumStrata;
        const size_t hi = ((stratum + 1) * pa_pool.size()) / kNumStrata;
        const size_t mid = lo + (hi - lo) / 2;
        const int offsets[3] = {0, 1, -1};
        for (int oi = 0; oi < 3; ++oi) {
            const long idx = (long)mid + offsets[oi];
            if (idx < (long)lo || idx >= (long)hi) continue;
            if (probe_single_base_for_bank_count(
                    physical_ranges, samebank_threshold, validate_sets, validation_tolerance,
                    p_n, 4, p_n, out,
                    pa_pool[(size_t)idx].first, pa_pool[(size_t)idx].second)) {
                return true;
            }
        }
        return false;
    };

    // Stage 2: 6 symmetric PA-stratified fixed-N probes (~64 hits each).
    static const size_t stage2_strata[6] = {0, 2, 4, 7, 9, 11};
    static const size_t stage3_strata[6] = {1, 3, 5, 6, 8, 10};
    std::vector<BankProbeSample> samples;
    for (size_t i = 0; i < 6; ++i) {
        BankProbeSample s;
        if (probe_stratum(stage2_strata[i], probe_n, s)) {
            samples.push_back(s);
        }
    }

    if (samples.empty()) {
        samples.push_back(sizing);
        return estimate_banks_from_probes(samples);
    }

    BankCountEstimate est = estimate_banks_from_probes(samples);

    // Stage 3: complete all 12 PA strata if estimate fell in an ambiguous snapping
    // zone, showed heterogeneous per-base bank densities, or triggered a single-probe
    // outlier drop (which on 6 probes could actually be a minority physical region).
    if (!est.snapped || est.asymmetric || est.dropped_outlier) {
        // If a sparser region was observed, raise Stage 3 probe_n (up to max_probe_n)
        // so minority-region probes get enough hits for low variance.
        size_t s3_probe_n = probe_n;
        double max_bi = 0.0;
        for (size_t i = 0; i < samples.size(); ++i) {
            const double bi = double(samples[i].measured + 1) / double(samples[i].hits + 1);
            if (bi > max_bi) max_bi = bi;
        }
        if (max_bi > 0.0) {
            const size_t want_n = static_cast<size_t>(std::ceil(max_bi * 48.0));
            s3_probe_n = std::max(probe_n, std::min(want_n, max_probe_n));
        }
        for (size_t i = 0; i < 6; ++i) {
            BankProbeSample s;
            if (probe_stratum(stage3_strata[i], s3_probe_n, s)) {
                samples.push_back(s);
            }
        }
        est = estimate_banks_from_probes(samples);
    }

    return est;
}

void usage()
{
    printf("Usage: measure [options]\n");
    printf("Options:\n");
    printf("  -b <start_bit>      Starting bit for function search (default: 5)\n");
    printf("  -e <end_bit>        Ending bit for function search (default: 40)\n");
    printf("  -c <cpu_affinity>   CPU core to bind to (default: 0)\n");
    const size_t def_map_mb = auto_mapping_size_bytes() / (1024ULL * 1024ULL);
    printf("  -g <mapping_size>   Size of memory mapping in GB (default: auto, %.2f GB / %zu MB on this host)\n",
           double(def_map_mb) / 1024.0, def_map_mb);
    printf("  -m <mapping_size>   Size of memory mapping in MB (default: auto, %zu MB on this host)\n",
           def_map_mb);
    printf("  -r <scale_factor>   Scale factor for timing results (default: 1)\n");
#if defined(__aarch64__)
    const TimingLoopConfig def_loops = arm64_auto_timing_loops(read_arm64_cntfrq());
    printf("  -i <num_reads_outer> Number of outer loop reads for timing (default: auto, %zu on this CPU)\n",
           def_loops.outer);
    printf("  -j <num_reads_inner> Number of inner loop reads for timing (default: auto, %zu on this CPU)\n",
           def_loops.inner);
#else
    printf("  -i <num_reads_outer> Number of outer loop reads for timing (default: 10)\n");
    printf("  -j <num_reads_inner> Number of inner loop reads for timing (default: 1, use higher for ARM64)\n");
#endif
    printf("  -k <target_samples> Target number of addresses to sample per set (default: 50)\n");
    printf("  -s <expected_sets>  Expected number of sets to find (default: auto-detect, fallback 16)\n");
    printf("  -q <quit_sets>      Quit early after finding this many sets (default: -1, meaning find all expected sets)\n");
    printf("  -t <samebank_threshold> Threshold in cycles to separate same-bank from different-bank timings (default: auto-detect)\n");
    printf("  -T <val_tolerance>  Validation tolerance in cycles below threshold (0=strict, default: auto 2%%, min 1)\n");
    printf("  -v <verbosity>      Verbosity level (0=silent, higher=more verbose, default: 1)\n");
    printf("  -f <output_file>    Output file to save discovered bank functions (default `map.txt`)\n");
    printf("  -n <max_noise_pct>  Max %% of timing outlier addresses to tolerate on fallback (0=strict, default: 1.0)\n");
    printf("  -A                  Prioritize strict asymmetric region discovery before outlier fallback (auto-enabled on global solve failure)\n");
    printf("  -R <start:end>      Restrict to an inclusive physical range (repeatable, hex or decimal)\n");
    printf("  -I <file|dir>       Solve saved same-bank set files or a directory of set*.txt without measuring (repeatable; accepts trailing files/globs)\n");
    printf("  -L                  Disable same-L1D-set filtering\n");
    printf("  -V                  Disable set validation\n");
    printf("  -D                  Disable duplicate base-address checking\n");
    printf("  -H                  Disable bank-group / rank / sub-channel / channel hierarchy detection\n");
    printf("  -M                  Auto-detect memory type and expected banks, print summary, and exit\n");
    printf("  -P <map_file>       Probe DRAM hierarchy directly using an existing map file\n");
}

// ----------------------------------------------
int main(int argc, char *argv[]) {
    const double t_main_start = monotonic_seconds();
    RunTimings run_timings;
    size_t tries, t;
    std::set <addrpair> addr_pool;
    std::map<int, std::list<addrpair> > timing;
    std::vector<size_t> hist(MAX_HIST_SIZE, 0);
    int c;
#if defined(__aarch64__)
    int samebank_threshold = 0; // 0: use gap search (default), >0: use this value as threshold, -2: use k-means clustering
#else
    int samebank_threshold = -2; // k-means clustering works better on x86
#endif
    int cpu_affinity = -1;
    int target_n = 50; // target number of addresses per set
    int quit_sets = -1; // number of sets to quit early
    int validation_tolerance = -1; // -1: auto (2% of threshold, min 1), >=0: cycles below threshold
    bool validate_sets = true;
    bool duplicate_check = true;
    bool detect_hierarchy = true;
    bool detect_memory_only = false;
    bool user_specified_sets = false;
    bool user_specified_outer = false;
    bool user_specified_inner = false;
    bool user_specified_mapping_size = false;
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

    while ((c = getopt(argc, argv, "b:c:e:r:g:m:i:j:k:s:q:t:T:v:f:n:R:I:P:ALVDHMh")) != -1) {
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
        case 'g': {
            char *end = nullptr;
            long val = strtol(optarg, &end, 10);
            if (!optarg[0] || (end && *end != '\0') || val <= 0) {
                fprintf(stderr, "Invalid -g mapping size (GB): %s\n", optarg);
                return 1;
            }
            mapping_size = static_cast<size_t>(val) * 1024ULL * 1024ULL * 1024ULL;
            user_specified_mapping_size = true;
            break;
        }
        case 'm': {
            char *end = nullptr;
            long val = strtol(optarg, &end, 10);
            if (!optarg[0] || (end && *end != '\0') || val <= 0) {
                fprintf(stderr, "Invalid -m mapping size (MB): %s\n", optarg);
                return 1;
            }
            mapping_size = static_cast<size_t>(val) * 1024ULL * 1024ULL;
            user_specified_mapping_size = true;
            break;
        }
        case 'r':
            g_scale_factor = atoi(optarg);
            break;
        case 'i':
            num_reads_outer = atol(optarg);
            user_specified_outer = true;
            break;
        case 'j':
            num_reads_inner = atol(optarg);
            user_specified_inner = true;
            break;
        case 'k':
            target_n = atoi(optarg);
            break;
        case 's':
            expected_sets = atoi(optarg);
            user_specified_sets = true;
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
        case 'H':
            detect_hierarchy = false;
            break;
        case 'M':
            detect_memory_only = true;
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

#if defined(__aarch64__)
    const uint64_t cntfrq_hz = read_arm64_cntfrq();
    const TimingLoopConfig auto_loops = arm64_auto_timing_loops(cntfrq_hz);
    if (!user_specified_outer) num_reads_outer = auto_loops.outer;
    if (!user_specified_inner) num_reads_inner = auto_loops.inner;
#endif

    if (!user_specified_mapping_size && input_sets.empty() && !detect_memory_only) {
        mapping_size = auto_mapping_size_bytes();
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
    if (detect_memory_only) {
        printf("CPU: %s\n", getCPUModel());
        const drama::SystemMemoryInfo mem_info = drama::detect_system_memory();
        drama::print_memory_info(mem_info);
        return (!mem_info.devices.empty() &&
                (mem_info.memory_type != drama::MemoryType::Unknown || mem_info.total_banks > 0))
                   ? 0
                   : 1;
    }

    if (!input_sets.empty()) {
        try {
            const int res = solve_mapping(read_sets(input_sets), physical_ranges, automatic_regions,
                                          nullptr, false, &run_timings);
            run_timings.total_s = monotonic_seconds() - t_main_start;
            print_timing_breakdown(run_timings);
            return res;
        }
        catch (const std::exception& error) {
            fprintf(stderr, "Cannot load saved sets: %s\n", error.what());
            return 1;
        }
    }

    printf("Detected CPU: %s\n", getCPUModel());
    bool need_pilot_bank_count = false;
    bool used_pilot_bank_count = false;
    bool allow_unequal_set_sizes = automatic_regions || !physical_ranges.empty();
    {
        const drama::SystemMemoryInfo mem_info = drama::detect_system_memory();
        if (!mem_info.devices.empty()) {
            printf("Detected memory: %s\n", drama::format_memory_summary(mem_info).c_str());
            if (mem_info.devices.size() > 1) {
                const auto& ref = mem_info.devices.front();
                for (size_t di = 1; di < mem_info.devices.size(); ++di) {
                    const auto& dev = mem_info.devices[di];
                    if (dev.size_mib != ref.size_mib || dev.ranks != ref.ranks ||
                        dev.expected_banks != ref.expected_banks) {
                        allow_unequal_set_sizes = true;
                        break;
                    }
                }
            }
        }
        for (size_t wi = 0; wi < mem_info.warnings.size(); ++wi) {
            logWarning("%s\n", mem_info.warnings[wi].c_str());
        }
        if (probe_map_file.empty()) {
            if (!user_specified_sets) {
                if (mem_info.total_banks >= 2 && mem_info.total_banks <= 1048576) {
                    expected_sets = mem_info.total_banks;
                } else {
                    need_pilot_bank_count = true;
                }
            } else if (mem_info.total_banks > 0 && expected_sets != mem_info.total_banks) {
                logInfo("Using user-specified -s %zu (auto-detected %zu expected banks)\n",
                        expected_sets, mem_info.total_banks);
            }
        }
    }

    srand(time(NULL));
    g_page_size = sysconf(_SC_PAGESIZE);
    const double t_setup_start = monotonic_seconds();
    initPagemap();
    setupMapping(!user_specified_mapping_size);
    run_timings.setup_s = monotonic_seconds() - t_setup_start;

    printf("Mapping size: %zu MB (%.2f GB%s)\n",
           mapping_size / (size_t(1024) * 1024),
           double(mapping_size) / (1024.0 * 1024.0 * 1024.0),
           user_specified_mapping_size ? "" : ", auto");

#if defined(__aarch64__)
    logInfo("Timer frequency (cntfrq_el0): %.2f MHz -> timing loops: %zu x %zu%s\n",
            cntfrq_hz / 1e6, num_reads_outer, num_reads_inner,
            (!user_specified_outer && !user_specified_inner) ? " (auto)" : "");
#endif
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
        const double t_hier_start = monotonic_seconds();
        drama::BankSets pbanks;
        std::vector<std::vector<addrpair>> plive;
        collect_live_banks_from_mapping(loaded, pbanks, plive);
        logInfo("Loaded %zu banks from %s across %zu MB mapping\n",
                pbanks.size(), probe_map_file.c_str(), mapping_size / 1024 / 1024);
        const auto hier_results = run_hierarchy_recovery(pbanks, plive, loaded);
        run_timings.hier_s = monotonic_seconds() - t_hier_start;
        report_hierarchy_results(hier_results);
        bool sectioned = loaded.size() > 1;
        for (const auto& reg : loaded)
            if (reg.first != 0 || reg.last != UINT64_MAX || reg.addr_offset.enabled() ||
                reg.interleave.enabled() || !reg.selectors.empty())
                sectioned = true;
        drama::write_map(std::cout, loaded, sectioned);
        run_timings.total_s = monotonic_seconds() - t_main_start;
        print_timing_breakdown(run_timings);
        munmap(mapping, mapping_size);
        return 0;
    }

    if (need_pilot_bank_count) {
        logInfo("%s\n", "Hardware metadata unavailable; probing DRAM timing to estimate expected bank count...");
        const double t_pilot_start = monotonic_seconds();
        const BankCountEstimate pilot = estimate_bank_count_by_timing(
            physical_ranges, samebank_threshold, validate_sets, validation_tolerance);
        run_timings.pilot_s = monotonic_seconds() - t_pilot_start;
        if (pilot.estimated_banks >= 2 && pilot.estimated_banks <= 1048576) {
            expected_sets = pilot.estimated_banks;
            used_pilot_bank_count = true;
            if (pilot.asymmetric) allow_unequal_set_sizes = true;
            printf("Estimated memory banks (timing probe): %zu (raw %.1f across %zu probes%s)\n",
                   expected_sets, pilot.raw_estimate, pilot.used_samples,
                   pilot.asymmetric ? ", asymmetric" : "");
        } else {
            logWarning("Could not auto-detect expected bank count via metadata or timing probe; "
                       "falling back to default %zu sets (override with -s)\n",
                       expected_sets);
        }
    }

    pointer first, second;
    pointer first_phys, second_phys;
    pointer base, base_phys;

    int found_sets = 0;
    int found_siblings = 0;
    bool exhausted_banks = false;

    tries = expected_sets * target_n; // #of address samples to try.

    const double t_probe_start = monotonic_seconds();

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
        std::fill(hist.begin(), hist.end(), 0);
        if (addr_pool.empty()) {
            if (failed == 0) exhausted_banks = true;
            break;
        }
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
                        exhausted_banks = true;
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
        int mode_bin = 0;
        size_t overflow_count = 0;
        for (hit = timing.begin(); hit != timing.end(); hit++) {
            if (hit->first < 0 || hit->first >= MAX_HIST_SIZE) {
                overflow_count += hit->second.size();
                continue;
            }
            hist[hit->first] = hit->second.size();
            if (hit->first > max)
                max = hit->first;
            if (hit->first < min)
                min = hit->first;
            if (hit->second.size() > max_v) {
                max_v = hit->second.size();
                mode_bin = hit->first;
            }
        }
        if (overflow_count > 0) {
            logWarning("%zu timing sample(s) exceeded MAX_HIST_SIZE (%d) and were ignored; "
                       "consider increasing -r <scale_factor>\n",
                       overflow_count, MAX_HIST_SIZE);
        }
        if (min > max) {
            logWarning("%s\n", "All timing samples exceeded MAX_HIST_SIZE; increase -r <scale_factor>");
            goto search_set;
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
            const KMeansThreshold km = find_kmeans_threshold(hist.data(), min, max);
            found = km.threshold;
            logDebug("K-means clustering found threshold at %d (cluster1: %.2f, cluster2: %.2f, iterations: %d)\n",
                        found, km.cluster1, km.cluster2, km.iterations);
        } else {
            // find a gap of at least 5 empty bins, starting from the right (high cycle counts).
            // Stop above the histogram mode when multiple banks remain so a sparse left-tail
            // outlier below the main different-bank peak cannot produce a bogus threshold.
            const int gap_min = (expected_sets > (size_t)found_sets + 2) ? (mode_bin + 1) : min;
            for (int i = max; i >= gap_min; i--) {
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
            (!allow_unequal_set_sizes &&
             new_set.size() <= tries / expected_sets * 0.1)) {
            logWarning("Set must be wrong, contains too few addresses (%lu). Try again...\n", new_set.size());
            goto search_set;
        }
        if ((!allow_unequal_set_sizes && new_set.size() > tries / expected_sets * 2) ||
            (expected_sets > (size_t)found_sets + 2 && addr_pool.size() > 32 &&
             new_set.size() * 3 > addr_pool.size() * 2)) {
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
    run_timings.probe_s = monotonic_seconds() - t_probe_start;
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
        if (used_pilot_bank_count && exhausted_banks && found_sets >= 4) {
            logWarning("Exhausted all %d reachable banks in mapping (pilot estimate was %zu); "
                       "proceeding to mapping recovery.\n", found_sets, expected_sets);
        } else {
            fprintf(stderr, "Did not find all expected banks; increase sampling coverage or check "
                            "-s and the timing threshold. The map will not be replaced.\n");
            run_timings.total_s = monotonic_seconds() - t_main_start;
            print_timing_breakdown(run_timings);
            munmap(mapping, mapping_size);
            close(g_pagemap_fd);
            return 1;
        }
    }

    drama::BankSets banks;
    for (const auto& set : sets) {
        std::vector<uint64_t> bank;
        for (const auto& address : set) bank.push_back(address.second);
        banks.push_back(std::move(bank));
    }
    const int result = solve_mapping(banks, physical_ranges, automatic_regions,
                                     &sets, detect_hierarchy, &run_timings);
    run_timings.total_s = monotonic_seconds() - t_main_start;
    print_timing_breakdown(run_timings);
    munmap(mapping, mapping_size);
    close(g_pagemap_fd);
    return result;
}
