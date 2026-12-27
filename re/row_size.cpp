// Standalone DRAM effective row-buffer size (page size) estimator.
//
// Works in two modes:
//   1. Standalone (default, no map file, no root needed when THP/HugeTLB is available):
//      Uses a contiguous physical window (2 MiB HugeTLB/THP or pagemap contiguous run)
//      and dual external same-bank row-conflict witnesses (w1, w2) to identify all
//      same-bank cache lines in the window and separate same-row hits from conflicts.
//   2. Map-guided (-m <map.txt>, uses /proc/self/pagemap):
//      Uses a drama++ bank map to directly select all same-bank cache lines inside the
//      contiguous window and measure row hits vs. row conflicts.
//
// Effective row-buffer size = (# of same-row cache lines) * (cache line size).
// Examples:
//   - 2 KiB: LPDDR5 independent 16-bit BL32 sub-channel (or LPDDR4/4X 16-bit)
//   - 4 KiB: LPDDR5 paired 32-bit BL16 (2x16-bit lockstep), LPDDR4 paired 32-bit,
//            or DDR5 single 32-bit sub-channel (x8/x16)
//   - 8 KiB: DDR4/DDR3 64-bit channel (x4/x8/x16) or DDR5 x4 / paired 64-bit

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sched.h>
#include <sstream>
#include <string>
#include <sys/mman.h>
#include <time.h>
#include <unistd.h>
#include <vector>

#include "bank_mapping.h"
#include "row_col_masks.h"

namespace {

constexpr size_t kTwoMiB = 2ULL << 20;
constexpr size_t kOneGiB = 1ULL << 30;

struct Options {
    std::string map_file;
    int trials = 3;
    size_t window_mb = 2;
    bool window_explicit = false;
    size_t alloc_mb = 64;
    size_t inner_prec = 0; // 0 = auto
    size_t outer = 3;
    bool outer_explicit = false;
    size_t line_size = 0;  // 0 = auto
    int cpu = -1;          // -1 = pin to current CPU
    bool enable_l1d_filter = true; // -L disables same-L1D-set filtering
    bool verbose = false;
};

struct Window {
    uint8_t *va = nullptr;
    uint64_t pa = 0;       // 0 if physical address unknown (unprivileged THP/HugeTLB)
    bool has_pa = false;
    size_t size = 0;
};

struct TrialResult {
    bool valid = false;
    bool hit_window_cap = false; // true if 0 conflicts seen inside window (window too small)
    size_t window_size = 0;
    size_t same_bank_lines = 0;
    size_t row_hit_lines = 0;
    size_t row_conflict_lines = 0;
    size_t row_size_bytes = 0;
    size_t contiguous_run_bytes = 0;
    double inferred_banks = 0.0;
    uint64_t anchor_pa = 0;
    bool has_pa = false;
    uint64_t bank_id = 0;
    bool has_bank_id = false;
    size_t region_index = 0;
    bool has_region_index = false;
    uint64_t ref_diff = 0;
    uint64_t ref_conflict = 0;
    uint64_t fastest_hit = 0;
    uint64_t median_hit = 0;
    uint64_t slowest_hit = 0;
    uint64_t fastest_conflict = 0;
    uint64_t median_conflict = 0;
    uint64_t col_bit_mask = 0; // OR of (x ^ anchor) over all row hits
    std::vector<uint64_t> hit_diffs; // normalized (da ^ anchor_da) for all row hits
    std::string note;
};

// ---------------- Low-level timing & cache flush ----------------

static inline uint64_t rdtsc_begin() {
#if defined(__aarch64__)
    uint64_t v;
    asm volatile("dsb sy\n\tisb\n\tmrs %0, cntvct_el0" : "=r"(v) :: "memory");
    return v;
#else
    uint64_t a, d;
    asm volatile("xor %%rax, %%rax\n\tcpuid" ::: "rax", "rbx", "rcx", "rdx", "memory");
    asm volatile("rdtscp" : "=a"(a), "=d"(d) :: "rcx", "memory");
    return (d << 32) | a;
#endif
}

static inline uint64_t rdtsc_end() {
#if defined(__aarch64__)
    uint64_t v;
    asm volatile("dsb sy\n\tisb\n\tmrs %0, cntvct_el0" : "=r"(v) :: "memory");
    return v;
#else
    uint64_t a, d;
    asm volatile("rdtscp" : "=a"(a), "=d"(d) :: "rcx", "memory");
    asm volatile("cpuid" ::: "rax", "rbx", "rcx", "rdx", "memory");
    return (d << 32) | a;
#endif
}

static inline void clflush(volatile void *p) {
#if defined(__aarch64__)
    asm volatile("dc civac, %[ad]" : : [ad] "r"(p) : "memory");
#else
    asm volatile("clflush (%0)" : : "r"(p) : "memory");
#endif
}

static inline void full_barrier() {
#if defined(__aarch64__)
    asm volatile("dsb sy" ::: "memory");
#else
    asm volatile("mfence" ::: "memory");
#endif
}

static double get_timer_hz() {
#if defined(__aarch64__)
    uint64_t freq = 0;
    asm volatile("mrs %0, cntfrq_el0" : "=r"(freq));
    if (freq > 0) return static_cast<double>(freq);
#endif
    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);
    uint64_t t0 = rdtsc_begin();
    struct timespec req = {0, 20 * 1000 * 1000}; // 20 ms
    nanosleep(&req, nullptr);
    uint64_t t1 = rdtsc_end();
    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double dt = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);
    if (dt <= 0.0 || t1 <= t0) return 1e9;
    return static_cast<double>(t1 - t0) / dt;
}

static uint64_t measure_pair(const void *first, const void *second,
                             size_t outer, size_t inner) {
    uint64_t min_res = UINT64_MAX;
    volatile const uint64_t *f = reinterpret_cast<volatile const uint64_t *>(first);
    volatile const uint64_t *s = reinterpret_cast<volatile const uint64_t *>(second);

    for (size_t i = 0; i < outer; ++i) {
        (void)*f;
        (void)*s;
        clflush(const_cast<uint64_t *>(f));
        clflush(const_cast<uint64_t *>(s));
        full_barrier();

        uint64_t t0 = rdtsc_begin();
        uint64_t sink = 0;
        for (size_t j = 0; j < inner; ++j) {
            sink += *f;
            sink += *s;
            clflush(const_cast<uint64_t *>(f));
            clflush(const_cast<uint64_t *>(s));
        }
        uint64_t t1 = rdtsc_end();
        asm volatile("" : "+r"(sink));
        if (t1 > t0) {
            uint64_t dt = t1 - t0;
            if (dt < min_res) min_res = dt;
        }
    }
    return min_res;
}

// ---------------- System helpers ----------------

static size_t detect_cache_line_size() {
#ifdef _SC_LEVEL1_DCACHE_LINESIZE
    long sz = sysconf(_SC_LEVEL1_DCACHE_LINESIZE);
    if (sz >= 16 && (sz & (sz - 1)) == 0) return static_cast<size_t>(sz);
#endif
    std::ifstream f("/sys/devices/system/cpu/cpu0/cache/index0/coherency_line_size");
    size_t sz2 = 0;
    if ((f >> sz2) && sz2 >= 16 && (sz2 & (sz2 - 1)) == 0) return sz2;
    return 64;
}

static int pin_cpu(int requested_cpu) {
    int target = requested_cpu;
    if (target < 0) {
        target = sched_getcpu();
        if (target < 0) target = 0;
    }
    cpu_set_t mask;
    CPU_ZERO(&mask);
    CPU_SET(target, &mask);
    if (sched_setaffinity(0, sizeof(mask), &mask) != 0) {
        return -1;
    }
    return target;
}

static uint64_t read_pagemap_pa(int pagemap_fd, uint64_t va, size_t page_size) {
    if (pagemap_fd < 0) return 0;
    uint64_t entry = 0;
    off_t off = static_cast<off_t>((va / page_size) * sizeof(entry));
    if (pread(pagemap_fd, &entry, sizeof(entry), off) != sizeof(entry)) return 0;
    if (!(entry & (1ULL << 63))) return 0;
    uint64_t pfn = entry & ((1ULL << 55) - 1);
    if (pfn == 0) return 0;
    return (pfn * page_size) | (va & (page_size - 1));
}

// Check /proc/self/smaps to see how many kB of AnonHugePages or KernelPageSize>=2MB
// back the VMA(s) overlapping [va, va + len).
static size_t check_smaps_huge_kb(uintptr_t va, size_t len) {
    std::ifstream smaps("/proc/self/smaps");
    if (!smaps) return 0;
    std::string line;
    bool in_vma = false;
    size_t total_huge_kb = 0;
    size_t cur_vma_kb = 0;
    while (std::getline(smaps, line)) {
        size_t space = line.find(' ');
        size_t dash = line.find('-');
        size_t colon = line.find(':');
        // VMA header lines have "start-end perms ..." with '-' before ' ' and no ':' before ' '.
        if (dash != std::string::npos && space != std::string::npos && dash < space &&
            (colon == std::string::npos || colon > space)) {
            in_vma = false;
            cur_vma_kb = 0;
            uintptr_t vma_start = std::stoull(line.substr(0, dash), nullptr, 16);
            uintptr_t vma_end = std::stoull(line.substr(dash + 1, space - dash - 1), nullptr, 16);
            if (vma_start < va + len && vma_end > va) {
                in_vma = true;
                uintptr_t ov_lo = std::max(vma_start, va);
                uintptr_t ov_hi = std::min(vma_end, va + len);
                cur_vma_kb = (ov_hi - ov_lo) / 1024;
            }
        } else if (in_vma) {
            if (line.rfind("AnonHugePages:", 0) == 0) {
                std::istringstream iss(line.substr(14));
                size_t kb = 0;
                if (iss >> kb) total_huge_kb += std::min(kb, cur_vma_kb);
            } else if (line.rfind("KernelPageSize:", 0) == 0) {
                std::istringstream iss(line.substr(15));
                size_t kb = 0;
                if ((iss >> kb) && kb >= 2048) {
                    total_huge_kb += cur_vma_kb;
                }
            }
        }
    }
    return total_huge_kb;
}

static size_t gcd_size_t(size_t a, size_t b) {
    while (b != 0) {
        size_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static bool is_power_of_two(size_t x) {
    return x > 0 && (x & (x - 1)) == 0;
}

static uint64_t median_u64(std::vector<uint64_t> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

// Deterministic xorshift64* PRNG
static uint64_t rng_next(uint64_t &state) {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    return state * 0x2545F4914F6CDD1DULL;
}

// ---------------- Memory pool & contiguous window discovery ----------------

struct MemoryPool {
    void *raw_ptr = nullptr;
    size_t raw_size = 0;
    uint8_t *base = nullptr;      // 2 MiB-aligned start inside raw_ptr
    size_t size = 0;              // usable multiple of 2 MiB
    size_t page_size = 4096;
    bool is_hugetlb = false;
    bool is_thp = false;
    bool has_pagemap = false;
    int pagemap_fd = -1;
    std::string backing_desc;
    std::vector<uint64_t> page_pa; // PA of every 4 KiB page if has_pagemap

    bool allocate(size_t alloc_bytes, size_t desired_window) {
        page_size = static_cast<size_t>(sysconf(_SC_PAGESIZE));
        if (alloc_bytes < 2 * kTwoMiB) alloc_bytes = 2 * kTwoMiB;
        alloc_bytes = ((alloc_bytes + kTwoMiB - 1) / kTwoMiB) * kTwoMiB;

        // Tier 1a: 1 GiB HugeTLB if user asked for >= 1 GiB allocation
        if (alloc_bytes >= kOneGiB && desired_window >= kTwoMiB) {
            void *p = mmap(nullptr, alloc_bytes, PROT_READ | PROT_WRITE,
                           MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE |
                           (30 << MAP_HUGE_SHIFT), -1, 0);
            if (p != MAP_FAILED) {
                raw_ptr = p;
                raw_size = alloc_bytes;
                base = static_cast<uint8_t *>(p);
                size = alloc_bytes;
                is_hugetlb = true;
                backing_desc = "1 GiB HugeTLB";
            }
        }

        // Tier 1b: 2 MiB HugeTLB
        if (!raw_ptr) {
            void *p = mmap(nullptr, alloc_bytes, PROT_READ | PROT_WRITE,
                           MAP_PRIVATE | MAP_ANONYMOUS | MAP_HUGETLB | MAP_POPULATE, -1, 0);
            if (p != MAP_FAILED) {
                raw_ptr = p;
                raw_size = alloc_bytes;
                base = static_cast<uint8_t *>(p);
                size = alloc_bytes;
                is_hugetlb = true;
                backing_desc = "2 MiB HugeTLB";
            }
        }

        // Tier 2: Anonymous mmap aligned to 2 MiB + MADV_HUGEPAGE (THP)
        if (!raw_ptr) {
            size_t over = alloc_bytes + kTwoMiB;
            void *p = mmap(nullptr, over, PROT_READ | PROT_WRITE,
                           MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (p == MAP_FAILED) return false;
            raw_ptr = p;
            raw_size = over;
            uintptr_t up = reinterpret_cast<uintptr_t>(p);
            uintptr_t aligned = (up + kTwoMiB - 1) & ~(kTwoMiB - 1);
            base = reinterpret_cast<uint8_t *>(aligned);
            size = alloc_bytes;
#ifdef MADV_HUGEPAGE
            madvise(base, size, MADV_HUGEPAGE);
#endif
        }

        // Touch every OS page so memory is faulted in and non-zero.
        for (size_t off = 0; off < size; off += page_size) {
            uint64_t *p = reinterpret_cast<uint64_t *>(base + off);
            *p = 0xA5A5000000000000ULL ^ off;
        }

        if (!is_hugetlb) {
            size_t huge_kb = check_smaps_huge_kb(reinterpret_cast<uintptr_t>(base), size);
            if (huge_kb * 1024 >= size / 2) {
                is_thp = true;
                std::ostringstream oss;
                oss << "2 MiB Transparent Huge Pages (" << (huge_kb / 1024) << "/"
                    << (size / (1024 * 1024)) << " MiB backed)";
                backing_desc = oss.str();
            } else {
                std::ostringstream oss;
                oss << (page_size / 1024) << " KiB standard pages";
                backing_desc = oss.str();
            }
        }

        // Try pagemap for exact PAs (available when running with CAP_SYS_ADMIN / root).
        pagemap_fd = open("/proc/self/pagemap", O_RDONLY);
        if (pagemap_fd >= 0) {
            uint64_t test_pa = read_pagemap_pa(pagemap_fd, reinterpret_cast<uintptr_t>(base), page_size);
            if (test_pa != 0) {
                has_pagemap = true;
                size_t num_pages = size / page_size;
                page_pa.resize(num_pages);
                for (size_t i = 0; i < num_pages; ++i) {
                    page_pa[i] = read_pagemap_pa(pagemap_fd,
                                                 reinterpret_cast<uintptr_t>(base + i * page_size),
                                                 page_size);
                }
            } else {
                close(pagemap_fd);
                pagemap_fd = -1;
            }
        }
        return true;
    }

    uint64_t va_to_pa(const void *ptr) const {
        if (!has_pagemap) return 0;
        uintptr_t u = reinterpret_cast<uintptr_t>(ptr);
        uintptr_t b = reinterpret_cast<uintptr_t>(base);
        if (u < b || u >= b + size) return 0;
        size_t off = u - b;
        return page_pa[off / page_size] | (off & (page_size - 1));
    }

    // Find all physically contiguous aligned windows of size `win_size` inside [base, base+size).
    std::vector<Window> find_windows(size_t win_size) const {
        std::vector<Window> out;
        if (win_size < page_size || win_size > size) return out;

        if (has_pagemap) {
            size_t pages_per_win = win_size / page_size;
            size_t num_pages = page_pa.size();
            size_t i = 0;
            while (i + pages_per_win <= num_pages) {
                uint64_t p0 = page_pa[i];
                if (p0 == 0 || (p0 & (win_size - 1)) != 0) {
                    ++i;
                    continue;
                }
                bool contig = true;
                for (size_t k = 1; k < pages_per_win; ++k) {
                    if (page_pa[i + k] != p0 + k * page_size) {
                        contig = false;
                        i += k;
                        break;
                    }
                }
                if (contig) {
                    Window w;
                    w.va = base + i * page_size;
                    w.pa = p0;
                    w.has_pa = true;
                    w.size = win_size;
                    out.push_back(w);
                    i += pages_per_win;
                }
            }
            return out;
        }

        // Without pagemap: rely on HugeTLB or verified 2 MiB THP backing.
        if (is_hugetlb && backing_desc.rfind("1 GiB", 0) == 0) {
            for (size_t off = 0; off + win_size <= size; off += win_size) {
                Window w;
                w.va = base + off;
                w.size = win_size;
                out.push_back(w);
            }
        } else if ((is_hugetlb || is_thp) && win_size <= kTwoMiB) {
            // Check per-chunk smaps only when partially backed; if fully backed, all 2 MiB
            // chunks are contiguous and 2 MiB-aligned.
            for (size_t off = 0; off + kTwoMiB <= size; off += kTwoMiB) {
                Window w;
                w.va = base + off;
                w.size = win_size;
                out.push_back(w);
            }
        }
        return out;
    }

    ~MemoryPool() {
        if (pagemap_fd >= 0) close(pagemap_fd);
        if (raw_ptr) munmap(raw_ptr, raw_size);
    }
};

// ---------------- L1D cache-set conflict filter ----------------

struct L1dFilter {
    bool enabled = false;
    uint64_t set_mask = 0;
    uint64_t line_size = 0;
    uint64_t num_sets = 0;

    void init(int cpu) {
        enabled = false;
        set_mask = 0;
        line_size = 0;
        num_sets = 0;
        if (cpu < 0) cpu = 0;
        const std::string cache_path = "/sys/devices/system/cpu/cpu" +
                                       std::to_string(cpu) + "/cache";
        DIR *cache_dir = opendir(cache_path.c_str());
        if (!cache_dir) return;
        struct dirent *entry;
        while ((entry = readdir(cache_dir)) != nullptr) {
            if (std::strncmp(entry->d_name, "index", 5) != 0) continue;
            const std::string path = cache_path + "/" + entry->d_name + "/";
            unsigned int level = 0;
            std::string type;
            uint64_t lsize = 0, nsets = 0;
            if (!(std::ifstream(path + "level") >> level) || level != 1 ||
                !(std::ifstream(path + "type") >> type) ||
                (type != "Data" && type != "Unified")) continue;
            if (!(std::ifstream(path + "coherency_line_size") >> lsize) ||
                !(std::ifstream(path + "number_of_sets") >> nsets)) continue;
            if (lsize == 0 || (lsize & (lsize - 1)) != 0 ||
                nsets == 0 || (nsets & (nsets - 1)) != 0 ||
                nsets > UINT64_MAX / lsize) continue;
            line_size = lsize;
            num_sets = nsets;
            set_mask = (nsets - 1) * lsize;
            enabled = true;
            break;
        }
        closedir(cache_dir);
    }

    // Use physical address when pagemap is available (handles both PIPT and VIPT caches
    // even on 4 KiB pages). Without pagemap, 2 MiB THP/HugeTLB guarantees VA[20:0] == PA[20:0],
    // which covers all conventional L1D set index bits.
    static uint64_t addr_key(const MemoryPool &pool, const void *ptr) {
        if (pool.has_pagemap) {
            uint64_t pa = pool.va_to_pa(ptr);
            if (pa != 0) return pa;
        }
        return static_cast<uint64_t>(reinterpret_cast<uintptr_t>(ptr));
    }

    bool same_set(const MemoryPool &pool, const void *a, const void *b) const {
        if (!enabled) return false;
        return ((addr_key(pool, a) ^ addr_key(pool, b)) & set_mask) == 0;
    }
};

// ---------------- 1D clustering helpers ----------------

// Given sorted values `vals` (ascending) of confirmed same-bank timings (row hits + conflicts),
// split into hits (< thresh) and conflicts (>= thresh) using the strongest gap / 2-means cut.
// Returns true if a genuine bimodal split was found.
static bool split_hits_and_conflicts(const std::vector<uint64_t> &raw_vals,
                                     uint64_t ref_conflict,
                                     uint64_t ref_diff,
                                     uint64_t &out_threshold) {
    if (raw_vals.size() < 2) return false;
    std::vector<uint64_t> v = raw_vals;
    std::sort(v.begin(), v.end());

    // Trim extreme upper-tail OS-interrupt / refresh spikes before 1D 2-means so
    // multiple outlier spikes cannot hijack the variance-minimizing split.
    size_t n = v.size();
    size_t n_eff = n;
    const size_t min_eff = (n >= 16) ? (n - std::max<size_t>(2, n / 10)) : n;

    if (n >= 16 && ref_conflict > ref_diff && ref_diff > 0) {
        const uint64_t ref_gap = ref_conflict - ref_diff;
        const uint64_t ref_fence = ref_conflict + std::max<uint64_t>(ref_conflict / 2, 2 * ref_gap);
        while (n_eff > min_eff && v[n_eff - 1] > ref_fence) {
            --n_eff;
        }
    }
    if (n_eff >= 16) {
        const uint64_t p25 = v[n_eff / 4];
        const uint64_t p75 = v[(n_eff * 3) / 4];
        const uint64_t spread = std::max<uint64_t>(
            20, std::max<uint64_t>(p75 - p25, (p75 - v[0]) / 2));
        const uint64_t fence = p75 + 2 * spread;
        while (n_eff > min_eff && v[n_eff - 1] > fence) {
            --n_eff;
        }
        while (n_eff > min_eff &&
               v[n_eff - 1] > v[n_eff - 2] + std::max<uint64_t>(20, (v[n_eff - 2] - v[0]) / 2)) {
            --n_eff;
        }
    }

    // Check if ALL samples are low (0 conflicts inside window) using ref_conflict if known.
    if (ref_conflict > ref_diff && ref_diff > 0) {
        double expected_gap = static_cast<double>(ref_conflict - ref_diff);
        double hi_val = static_cast<double>(v[n_eff - 1]);
        if (expected_gap > 0.0 && hi_val < static_cast<double>(ref_conflict) - 0.40 * expected_gap) {
            return false; // All samples are hits; no conflict cluster present!
        }
    }

    // 1D 2-means (exact optimal variance-minimizing cut over all valid split points).
    // In any aligned window with >= 2 rows per bank, conflicts account for >= 50% of
    // same-bank lines, so require the upper cluster to hold at least 1/3 of samples
    // when n_eff >= 12 (prevents splitting off a noisy upper tail inside the conflict band).
    std::vector<double> prefix(n_eff + 1, 0.0), prefix2(n_eff + 1, 0.0);
    for (size_t i = 0; i < n_eff; ++i) {
        double x = static_cast<double>(v[i]);
        prefix[i + 1] = prefix[i] + x;
        prefix2[i + 1] = prefix2[i] + x * x;
    }

    const size_t min_upper = (n_eff >= 12) ? (n_eff / 3) : 1;
    const size_t max_k = (n_eff > min_upper) ? (n_eff - min_upper) : (n_eff - 1);

    size_t best_k = 0;
    double best_sse = 1e300;
    for (size_t k = 1; k <= max_k; ++k) {
        if (v[k] == v[k - 1]) continue;
        double sum1 = prefix[k], sum2 = prefix[n_eff] - prefix[k];
        double sse1 = prefix2[k] - (sum1 * sum1) / static_cast<double>(k);
        double sse2 = (prefix2[n_eff] - prefix2[k]) -
                      (sum2 * sum2) / static_cast<double>(n_eff - k);
        double sse = sse1 + sse2;
        if (sse < best_sse) {
            best_sse = sse;
            best_k = k;
        }
    }
    if (best_k == 0) return false;

    double m1 = prefix[best_k] / static_cast<double>(best_k);
    double m2 = (prefix[n_eff] - prefix[best_k]) / static_cast<double>(n_eff - best_k);
    double gap = static_cast<double>(v[best_k] - v[best_k - 1]);
    double total_span = static_cast<double>(v[n_eff - 1] - v[0]);
    double total_sum = prefix[n_eff];
    double total_sse = prefix2[n_eff] - (total_sum * total_sum) / static_cast<double>(n_eff);
    double eta2 = (total_sse > 0.0) ? (1.0 - best_sse / total_sse) : 0.0;

    // Require clear bimodal separation: either an explicit empty gap OR strong 2-means
    // variance reduction (eta2 >= 0.72, above a unimodal Gaussian's ~0.637, tolerating
    // a few refresh-delayed bridge samples between the hit and conflict clusters).
    if (m2 <= m1) return false;
    if (gap < 0.15 * (m2 - m1) && eta2 < 0.72) return false;
    if ((m2 - m1) < 0.03 * m1 && total_span < 10.0) return false;

    // Also verify against ref_conflict when available. Same-bank tCCD_L / single-channel
    // serialization can push same-row hits (m1) partway between cross-channel ref_diff
    // and ref_conflict (e.g. on DDR5), so allow (m2 - m1) >= 0.15 * ref_gap.
    if (ref_conflict > ref_diff && ref_diff > 0) {
        double ref_gap = static_cast<double>(ref_conflict - ref_diff);
        if ((m2 - m1) < 0.15 * ref_gap) return false;
    }

    out_threshold = (v[best_k - 1] + v[best_k] + 1) / 2;
    return true;
}

// Run DVFS warmup for ~250 ms so CPU & DRAM clocks reach steady state.
static void dvfs_warmup(const MemoryPool &pool, size_t line_size) {
    struct timespec t0, now;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    uint64_t state = 0x123456789ABCDEF0ULL;
    size_t n_lines = pool.size / line_size;
    uint64_t sink = 0;
    for (;;) {
        for (int k = 0; k < 512; ++k) {
            size_t idx = rng_next(state) % n_lines;
            volatile uint64_t *p = reinterpret_cast<volatile uint64_t *>(pool.base + idx * line_size);
            sink += *p;
            clflush(const_cast<uint64_t *>(p));
        }
        clock_gettime(CLOCK_MONOTONIC, &now);
        double ms = 1e3 * (now.tv_sec - t0.tv_sec) + 1e-6 * (now.tv_nsec - t0.tv_nsec);
        if (ms >= 250.0) break;
    }
    asm volatile("" : "+r"(sink));
}

// Compute largest contiguous power-of-two byte run around anchor (how many consecutive
// offsets [0, 1, 2, ...] * line_size from an aligned boundary are all row hits).
static size_t compute_contiguous_run(const std::vector<size_t> &hit_offsets,
                                     size_t anchor_off, size_t line_size) {
    std::vector<size_t> sorted = hit_offsets;
    std::sort(sorted.begin(), sorted.end());
    auto it = std::lower_bound(sorted.begin(), sorted.end(), anchor_off);
    if (it == sorted.end() || *it != anchor_off) return line_size;
    size_t pos = static_cast<size_t>(it - sorted.begin());
    size_t lo = pos, hi = pos;
    while (lo > 0 && sorted[lo] - sorted[lo - 1] == line_size) --lo;
    while (hi + 1 < sorted.size() && sorted[hi + 1] - sorted[hi] == line_size) ++hi;
    return (hi - lo + 1) * line_size;
}

// ---------------- Mode 1: Map-guided trial ----------------

static TrialResult run_map_trial(const MemoryPool &pool,
                                 const Window &win,
                                 size_t anchor_off,
                                 const std::vector<drama::Region> &regions,
                                 const L1dFilter &l1d,
                                 const Options &opt) {
    TrialResult res;
    res.window_size = win.size;
    res.has_pa = true;

    const uint8_t *anchor = win.va + anchor_off;
    uint64_t anchor_pa = win.pa + anchor_off;
    res.anchor_pa = anchor_pa;

    uint64_t target_bank = 0;
    size_t region_idx = 0;
    bool found_region = false;
    try {
        target_bank = drama::bank_id(regions, anchor_pa);
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            if (regions[ri].contains(anchor_pa)) {
                region_idx = ri;
                found_region = true;
                break;
            }
        }
    } catch (const std::exception &e) {
        res.note = std::string("anchor PA outside map coverage: ") + e.what();
        return res;
    }
    res.bank_id = target_bank;
    res.has_bank_id = true;
    res.region_index = region_idx;
    res.has_region_index = found_region;

    // Collect all cache lines in window belonging to target_bank.
    std::vector<size_t> bank_offs;
    for (size_t off = 0; off < win.size; off += opt.line_size) {
        uint64_t pa = win.pa + off;
        try {
            if (drama::bank_id(regions, pa) == target_bank) {
                bank_offs.push_back(off);
            }
        } catch (...) {
            continue;
        }
    }

    if (bank_offs.size() < 2) {
        res.note = "fewer than 2 same-bank lines in window";
        return res;
    }

    // Find a few external same-bank lines (reference conflict) and external different-bank lines.
    std::vector<uint64_t> ext_conflict_lats, ext_diff_lats;
    uint64_t rng = 0x9E3779B97F4A7C15ULL ^ anchor_pa;
    size_t total_lines = pool.size / opt.line_size;
    for (size_t tries = 0; tries < 20000 && (ext_conflict_lats.size() < 8 || ext_diff_lats.size() < 32); ++tries) {
        size_t idx = rng_next(rng) % total_lines;
        const uint8_t *cand = pool.base + idx * opt.line_size;
        if (cand >= win.va && cand < win.va + win.size) continue;
        if (l1d.same_set(pool, anchor, cand)) continue;
        uint64_t pa = pool.va_to_pa(cand);
        if (pa == 0) continue;
        try {
            uint64_t b = drama::bank_id(regions, pa);
            if (b == target_bank && ext_conflict_lats.size() < 8) {
                ext_conflict_lats.push_back(measure_pair(anchor, cand, opt.outer, opt.inner_prec));
            } else if (b != target_bank && ext_diff_lats.size() < 32) {
                ext_diff_lats.push_back(measure_pair(anchor, cand, opt.outer, opt.inner_prec));
            }
        } catch (...) {
            continue;
        }
    }
    res.ref_conflict = median_u64(ext_conflict_lats);
    res.ref_diff = median_u64(ext_diff_lats);

    // Measure T(anchor, x) for all x != anchor in bank_offs (permuted order to avoid prefetcher).
    // Defer lines sharing anchor's L1D set so L1D-set conflict latency cannot pollute
    // row-hit/conflict clustering; re-probe them against a confirmed non-colliding row-hit anchor.
    std::vector<size_t> order;
    std::vector<size_t> l1d_same_offs;
    order.reserve(bank_offs.size());
    for (size_t off : bank_offs) {
        if (off == anchor_off) continue;
        if (l1d.same_set(pool, anchor, win.va + off)) {
            l1d_same_offs.push_back(off);
        } else {
            order.push_back(off);
        }
    }
    if ((order.size() < 2 || l1d_same_offs.size() * 8 > bank_offs.size()) && !l1d_same_offs.empty()) {
        order.insert(order.end(), l1d_same_offs.begin(), l1d_same_offs.end());
        l1d_same_offs.clear();
    }
    for (size_t i = order.size(); i > 1; --i) {
        std::swap(order[i - 1], order[rng_next(rng) % i]);
    }

    std::vector<std::pair<size_t, uint64_t>> meas;
    meas.reserve(order.size());
    std::vector<uint64_t> lats;
    lats.reserve(order.size());
    for (size_t off : order) {
        uint64_t t = measure_pair(anchor, win.va + off, opt.outer, opt.inner_prec);
        meas.push_back({off, t});
        lats.push_back(t);
    }

    res.same_bank_lines = bank_offs.size();
    uint64_t thresh = 0;
    if (!split_hits_and_conflicts(lats, res.ref_conflict, res.ref_diff, thresh)) {
        // Check if nearly every same-bank line in the window is a row hit (window too small).
        std::vector<uint64_t> sorted_lats = lats;
        std::sort(sorted_lats.begin(), sorted_lats.end());
        uint64_t p90_lat = sorted_lats[(sorted_lats.size() * 9) / 10];
        if (res.ref_conflict > res.ref_diff &&
            p90_lat < res.ref_conflict - ((res.ref_conflict - res.ref_diff) * 35) / 100) {
            res.hit_window_cap = true;
            res.row_hit_lines = bank_offs.size();
            res.row_conflict_lines = 0;
            res.row_size_bytes = res.row_hit_lines * opt.line_size;
            res.note = "0 conflicts in window (window smaller than N_banks * row_size)";
        } else {
            res.note = "no bimodal row-hit / row-conflict separation detected";
        }
        return res;
    }

    std::vector<size_t> hit_offs;
    hit_offs.push_back(anchor_off);
    std::vector<uint64_t> hit_lats, conf_lats;
    const uint64_t anchor_da = found_region ? regions[region_idx].transform(anchor_pa) : anchor_pa;
    uint64_t col_mask = 0;
    std::vector<uint64_t> hit_diffs;
    for (const auto &kv : meas) {
        if (kv.second < thresh) {
            hit_offs.push_back(kv.first);
            hit_lats.push_back(kv.second);
            const uint64_t pa = win.pa + kv.first;
            const uint64_t da = found_region ? regions[region_idx].transform(pa) : pa;
            const uint64_t diff = da ^ anchor_da;
            col_mask |= diff;
            if (diff) hit_diffs.push_back(diff);
        } else {
            conf_lats.push_back(kv.second);
        }
    }

    // Re-probe deferred same-L1D-set lines against a confirmed row-hit anchor2 in a different
    // L1D set (guaranteed L1D-conflict-free since l1d_set(x) == l1d_set(anchor) != l1d_set(anchor2)).
    if (!l1d_same_offs.empty()) {
        const uint8_t *probe_anchor = (hit_offs.size() > 1) ? (win.va + hit_offs[1]) : anchor;
        for (size_t off : l1d_same_offs) {
            uint64_t t = measure_pair(probe_anchor, win.va + off, opt.outer, opt.inner_prec);
            if (t < thresh) {
                hit_offs.push_back(off);
                hit_lats.push_back(t);
                const uint64_t pa = win.pa + off;
                const uint64_t da = found_region ? regions[region_idx].transform(pa) : pa;
                const uint64_t diff = da ^ anchor_da;
                col_mask |= diff;
                if (diff) hit_diffs.push_back(diff);
            } else {
                conf_lats.push_back(t);
            }
        }
    }

    std::sort(hit_lats.begin(), hit_lats.end());
    std::sort(conf_lats.begin(), conf_lats.end());

    res.valid = true;
    res.row_hit_lines = hit_offs.size();
    res.row_conflict_lines = conf_lats.size();
    res.row_size_bytes = res.row_hit_lines * opt.line_size;
    res.contiguous_run_bytes = compute_contiguous_run(hit_offs, anchor_off, opt.line_size);
    res.inferred_banks = static_cast<double>(win.size) /
                         static_cast<double>(res.same_bank_lines * opt.line_size);
    res.col_bit_mask = col_mask;
    res.hit_diffs = std::move(hit_diffs);
    if (!hit_lats.empty()) {
        res.fastest_hit = hit_lats.front();
        res.median_hit = hit_lats[hit_lats.size() / 2];
        res.slowest_hit = hit_lats.back();
    }
    if (!conf_lats.empty()) {
        res.fastest_conflict = conf_lats.front();
        res.median_conflict = conf_lats[conf_lats.size() / 2];
    }
    return res;
}

// ---------------- Mode 2: Standalone witness-triangulation trial ----------------

static TrialResult run_standalone_trial(const MemoryPool &pool,
                                        const Window &win,
                                        size_t anchor_off,
                                        const L1dFilter &l1d,
                                        const Options &opt,
                                        uint64_t seed) {
    TrialResult res;
    res.window_size = win.size;
    res.has_pa = win.has_pa;
    res.anchor_pa = win.has_pa ? (win.pa + anchor_off) : 0;

    const uint8_t *anchor = win.va + anchor_off;
    uint64_t rng = seed;

    // Fast-scan parameters for Stage 0 (external witness hunt) & Stage 1 (window scan).
    const size_t inner_fast = std::max<size_t>(16, opt.inner_prec / 3);
    const size_t outer_fast = 2;

    // Stage 0: Sample external cache lines outside `win` to discover two mutually
    // conflicting same-bank witnesses (w1, w2) and calibrate exact latencies.
    const size_t kExtSamples = 8192;
    size_t total_lines = pool.size / opt.line_size;
    struct Sample {
        const uint8_t *ptr;
        uint64_t lat;
    };
    std::vector<Sample> ext;
    ext.reserve(kExtSamples);
    std::vector<uint64_t> ext_lats;
    ext_lats.reserve(kExtSamples);

    for (size_t i = 0; i < kExtSamples; ++i) {
        const uint8_t *cand = nullptr;
        for (int tries = 0; tries < 32; ++tries) {
            size_t idx = rng_next(rng) % total_lines;
            const uint8_t *p = pool.base + idx * opt.line_size;
            // Stay outside the probe window (and keep >= 2 MiB separation when possible).
            if (p >= win.va && p < win.va + win.size) continue;
            if (pool.size >= 4 * win.size &&
                ((p < win.va && static_cast<size_t>(win.va - p) < kTwoMiB) ||
                 (p >= win.va + win.size && static_cast<size_t>(p - (win.va + win.size)) < kTwoMiB))) {
                continue;
            }
            if (l1d.same_set(pool, anchor, p)) continue;
            cand = p;
            break;
        }
        if (!cand) continue;
        uint64_t t = measure_pair(anchor, cand, outer_fast, inner_fast);
        ext.push_back({cand, t});
        ext_lats.push_back(t);
    }

    if (ext.size() < 256) {
        res.note = "insufficient external memory outside probe window";
        return res;
    }

    uint64_t fast_diff_med = median_u64(ext_lats);

    // Take the top 160 slowest external candidates and re-measure at high precision to
    // eliminate all OS-interrupt outliers and cleanly isolate the true same-bank peak
    // above any bank-group / sub-channel secondary peak.
    const size_t kTopN = std::min<size_t>(160, ext.size());
    std::partial_sort(ext.begin(), ext.begin() + kTopN, ext.end(),
                      [](const Sample &a, const Sample &b) { return a.lat > b.lat; });

    // Also measure high-precision baseline on 64 random typical (median-ish) external lines.
    std::vector<uint64_t> prec_diff_samples;
    prec_diff_samples.reserve(64);
    for (size_t i = 0; i < 64; ++i) {
        size_t idx = kTopN + (rng_next(rng) % (ext.size() - kTopN));
        prec_diff_samples.push_back(measure_pair(anchor, ext[idx].ptr, opt.outer, opt.inner_prec));
    }
    res.ref_diff = median_u64(prec_diff_samples);

    std::vector<Sample> top_prec;
    top_prec.reserve(kTopN);
    for (size_t i = 0; i < kTopN; ++i) {
        uint64_t t = measure_pair(anchor, ext[i].ptr, opt.outer, opt.inner_prec);
        top_prec.push_back({ext[i].ptr, t});
    }
    std::sort(top_prec.begin(), top_prec.end(),
              [](const Sample &a, const Sample &b) { return a.lat > b.lat; });

    // Skip any isolated extreme interrupt outlier at the very top (> 1.25x of next cluster).
    size_t start_idx = 0;
    while (start_idx + 4 < top_prec.size() &&
           top_prec[start_idx].lat > (top_prec[start_idx + 2].lat * 5) / 4) {
        ++start_idx;
    }

    // Pick a mutually conflicting witness pair (w1, w2) from the highest tight plateau.
    // All three pairs (anchor, w1), (anchor, w2), (w1, w2) must sit in the top conflict
    // plateau and occupy distinct L1D sets — guaranteeing {anchor, w1, w2} are 3 distinct
    // rows of the exact same DRAM bank with zero L1D-set interference!
    const uint8_t *w1 = nullptr;
    const uint8_t *w2 = nullptr;
    const uint8_t *w3 = nullptr;
    uint64_t ref_conf = 0;
    uint64_t min_mutual_used = 0;

    size_t search_end = std::min(top_prec.size(), start_idx + 32);
    for (size_t i = start_idx; i < search_end && !w2; ++i) {
        uint64_t ti = top_prec[i].lat;
        if (ti <= res.ref_diff + std::max<uint64_t>(4, res.ref_diff / 25)) break;
        // Require mutual conflict >= 80% of the gap above ref_diff.
        uint64_t min_mutual = res.ref_diff + ((ti - res.ref_diff) * 80) / 100;
        for (size_t j = i + 1; j < search_end; ++j) {
            if (top_prec[j].lat < min_mutual) break;
            if (top_prec[j].ptr == top_prec[i].ptr) continue;
            if (l1d.same_set(pool, top_prec[i].ptr, top_prec[j].ptr)) continue;
            uint64_t t12 = measure_pair(top_prec[i].ptr, top_prec[j].ptr, opt.outer, opt.inner_prec);
            if (t12 >= min_mutual) {
                w1 = top_prec[i].ptr;
                w2 = top_prec[j].ptr;
                min_mutual_used = min_mutual;
                ref_conf = median_u64({ti, top_prec[j].lat, t12});
                break;
            }
        }
    }

    if (!w1 || !w2) {
        res.note = "failed to find mutually conflicting external same-bank witnesses "
                   "(possible closed-page policy or excessive jitter)";
        return res;
    }

    // When L1D filtering is active, try to find a 3rd L1D-disjoint witness w3 so Stage 2a
    // can perform L1D-conflict-free dual-witness verification even for window lines that
    // happen to land in w1's or w2's L1D set.
    if (l1d.enabled) {
        for (size_t k = start_idx; k < search_end; ++k) {
            if (top_prec[k].lat < min_mutual_used) break;
            const uint8_t *p = top_prec[k].ptr;
            if (p == w1 || p == w2) continue;
            if (l1d.same_set(pool, w1, p) || l1d.same_set(pool, w2, p)) continue;
            if (measure_pair(w1, p, opt.outer, opt.inner_prec) >= min_mutual_used &&
                measure_pair(w2, p, opt.outer, opt.inner_prec) >= min_mutual_used) {
                w3 = p;
                break;
            }
        }
    }
    res.ref_conflict = ref_conf;

    // Calibrate fast-scan conflict latency across w1, w2, and anchor.
    uint64_t fast_conf_a0 = measure_pair(w1, anchor, outer_fast, inner_fast);
    uint64_t fast_conf_w2 = measure_pair(w1, w2, outer_fast, inner_fast);
    uint64_t fast_conf_w2_a0 = measure_pair(w2, anchor, outer_fast, inner_fast);
    uint64_t fast_conf = std::min(fast_conf_a0, std::min(fast_conf_w2, fast_conf_w2_a0));
    if (fast_conf <= fast_diff_med) {
        res.note = "insufficient fast-scan conflict signal";
        return res;
    }

    // Stage 1 threshold: sit at 58% of the fast conflict gap above median different-bank.
    // On platforms with bank-group contention (e.g., +40% of row-conflict gap), this
    // rejects almost all different-bank AND same-BG lines while keeping 100% of same-bank lines.
    uint64_t tau_fast = fast_diff_med + ((fast_conf - fast_diff_med) * 58) / 100;

    // Stage 1: Single-pass scan of every cache line in `win` against witness w1
    // (falling back to w2 whenever a line shares w1's L1D set, since l1d_set(w1) != l1d_set(w2)).
    // Use a coprime stride permutation over [0, n_win_lines) so the HW stream prefetcher
    // cannot predict consecutive addresses.
    const size_t n_win_lines = win.size / opt.line_size;
    // Choose a stride coprime to n_win_lines (any odd number when n_win_lines is power of 2).
    size_t stride = 9973;
    while (gcd_size_t(stride, n_win_lines) != 1) stride += 2;

    std::vector<size_t> stage1_offs;
    stage1_offs.reserve(512);
    for (size_t step = 0; step < n_win_lines; ++step) {
        size_t idx = (step * stride) % n_win_lines;
        size_t off = idx * opt.line_size;
        if (off == anchor_off) continue;
        const uint8_t *line = win.va + off;
        const uint8_t *probe_w = l1d.same_set(pool, w1, line) ? w2 : w1;
        uint64_t t = measure_pair(probe_w, line, outer_fast, inner_fast);
        if (t >= tau_fast) {
            stage1_offs.push_back(off);
        }
    }

    if (stage1_offs.empty()) {
        res.note = "Stage 1 found 0 same-bank candidates in window";
        return res;
    }

    // Stage 2a: Dual-witness high-precision verification on Stage 1 survivors.
    // A line x is confirmed SAME BANK iff BOTH witness timings lie in the
    // high-precision row-conflict cluster around ref_conflict (avoiding any witness
    // whose L1D set collides with x).
    struct CandMeas {
        size_t off;
        uint64_t t_min_w;
    };
    std::vector<CandMeas> s2;
    s2.reserve(stage1_offs.size());
    for (size_t off : stage1_offs) {
        const uint8_t *line = win.va + off;
        bool hit_w1 = l1d.same_set(pool, w1, line);
        bool hit_w2 = l1d.same_set(pool, w2, line);
        uint64_t t_min_w = 0;
        if (!hit_w1 && !hit_w2) {
            uint64_t t1 = measure_pair(w1, line, opt.outer, opt.inner_prec);
            uint64_t t2 = measure_pair(w2, line, opt.outer, opt.inner_prec);
            t_min_w = std::min(t1, t2);
        } else if (hit_w1) {
            uint64_t t2 = measure_pair(w2, line, opt.outer, opt.inner_prec);
            t_min_w = w3 ? std::min(t2, measure_pair(w3, line, opt.outer, opt.inner_prec)) : t2;
        } else {
            uint64_t t1 = measure_pair(w1, line, opt.outer, opt.inner_prec);
            t_min_w = w3 ? std::min(t1, measure_pair(w3, line, opt.outer, opt.inner_prec)) : t1;
        }
        s2.push_back({off, t_min_w});
    }

    // Determine high-precision same-bank cutoff `tau_bank`.
    // Default anchor: 72% of the gap from ref_diff to ref_conflict (cleanly above
    // same-BG contention ~40-50%, well below true row conflict ~100%).
    // If s2 itself exhibits a clean bimodal split (e.g. same-BG survivors vs same-bank),
    // refine tau_bank to that exact valley!
    uint64_t tau_bank = res.ref_diff + ((res.ref_conflict - res.ref_diff) * 72) / 100;
    {
        std::vector<uint64_t> w_lats;
        w_lats.reserve(s2.size());
        for (const auto &c : s2) w_lats.push_back(c.t_min_w);
        uint64_t valley = 0;
        if (split_hits_and_conflicts(w_lats, res.ref_conflict, res.ref_diff, valley)) {
            // Only adopt the valley if it sits safely above ref_diff and below ref_conflict.
            uint64_t lo_guard = res.ref_diff + ((res.ref_conflict - res.ref_diff) * 55) / 100;
            uint64_t hi_guard = res.ref_diff + ((res.ref_conflict - res.ref_diff) * 90) / 100;
            if (valley >= lo_guard && valley <= hi_guard) {
                tau_bank = valley;
            }
        }
    }

    std::vector<size_t> confirmed_bank_offs;
    confirmed_bank_offs.reserve(s2.size());
    for (const auto &c : s2) {
        if (c.t_min_w >= tau_bank) {
            confirmed_bank_offs.push_back(c.off);
        }
    }

    if (confirmed_bank_offs.empty()) {
        res.note = "Stage 2 confirmed 0 same-bank lines in window";
        return res;
    }

    // Stage 2b: Measure high-precision T(anchor, x) on all confirmed same-bank lines!
    // Defer lines sharing anchor's L1D set so L1D-set conflict latency cannot skew
    // row-hit/conflict clustering; re-probe them against a confirmed non-colliding row hit.
    std::vector<size_t> normal_offs;
    std::vector<size_t> l1d_same_offs;
    normal_offs.reserve(confirmed_bank_offs.size());
    for (size_t off : confirmed_bank_offs) {
        if (l1d.same_set(pool, anchor, win.va + off)) {
            l1d_same_offs.push_back(off);
        } else {
            normal_offs.push_back(off);
        }
    }
    if (normal_offs.size() < 2 && !l1d_same_offs.empty()) {
        normal_offs.insert(normal_offs.end(), l1d_same_offs.begin(), l1d_same_offs.end());
        l1d_same_offs.clear();
    }

    std::vector<std::pair<size_t, uint64_t>> meas;
    meas.reserve(normal_offs.size());
    std::vector<uint64_t> a0_lats;
    a0_lats.reserve(normal_offs.size());
    for (size_t off : normal_offs) {
        uint64_t t = measure_pair(anchor, win.va + off, opt.outer, opt.inner_prec);
        meas.push_back({off, t});
        a0_lats.push_back(t);
    }

    res.same_bank_lines = confirmed_bank_offs.size() + 1; // +1 for anchor itself

    uint64_t hit_thresh = 0;
    if (!split_hits_and_conflicts(a0_lats, res.ref_conflict, res.ref_diff, hit_thresh)) {
        uint64_t med_lat = median_u64(a0_lats);
        if (med_lat < res.ref_diff + ((res.ref_conflict - res.ref_diff) * 55) / 100) {
            res.hit_window_cap = true;
            res.row_hit_lines = res.same_bank_lines;
            res.row_conflict_lines = 0;
            res.row_size_bytes = res.row_hit_lines * opt.line_size;
            res.note = "0 conflicts in window (window smaller than N_banks * row_size)";
        } else {
            res.note = "no bimodal row-hit / row-conflict separation among same-bank lines";
        }
        return res;
    }

    std::vector<size_t> hit_offs;
    hit_offs.push_back(anchor_off);
    std::vector<uint64_t> hit_lats, conf_lats;
    uint64_t col_mask = 0;
    std::vector<uint64_t> hit_diffs;
    for (const auto &kv : meas) {
        if (kv.second < hit_thresh) {
            hit_offs.push_back(kv.first);
            hit_lats.push_back(kv.second);
            const uint64_t diff = win.has_pa ? ((win.pa + kv.first) ^ (win.pa + anchor_off))
                                             : (kv.first ^ anchor_off);
            col_mask |= diff;
            if (diff) hit_diffs.push_back(diff);
        } else {
            conf_lats.push_back(kv.second);
        }
    }

    if (!l1d_same_offs.empty()) {
        const uint8_t *probe_anchor = (hit_offs.size() > 1) ? (win.va + hit_offs[1]) : anchor;
        for (size_t off : l1d_same_offs) {
            uint64_t t = measure_pair(probe_anchor, win.va + off, opt.outer, opt.inner_prec);
            if (t < hit_thresh) {
                hit_offs.push_back(off);
                hit_lats.push_back(t);
                const uint64_t diff = win.has_pa ? ((win.pa + off) ^ (win.pa + anchor_off))
                                                 : (off ^ anchor_off);
                col_mask |= diff;
                if (diff) hit_diffs.push_back(diff);
            } else {
                conf_lats.push_back(t);
            }
        }
    }

    std::sort(hit_lats.begin(), hit_lats.end());
    std::sort(conf_lats.begin(), conf_lats.end());

    res.valid = true;
    res.row_hit_lines = hit_offs.size();
    res.row_conflict_lines = conf_lats.size();
    res.row_size_bytes = res.row_hit_lines * opt.line_size;
    res.contiguous_run_bytes = compute_contiguous_run(hit_offs, anchor_off, opt.line_size);
    res.inferred_banks = static_cast<double>(win.size) /
                         static_cast<double>(res.same_bank_lines * opt.line_size);
    res.col_bit_mask = col_mask;
    res.hit_diffs = std::move(hit_diffs);
    if (!hit_lats.empty()) {
        res.fastest_hit = hit_lats.front();
        res.median_hit = hit_lats[hit_lats.size() / 2];
        res.slowest_hit = hit_lats.back();
    }
    if (!conf_lats.empty()) {
        res.fastest_conflict = conf_lats.front();
        res.median_conflict = conf_lats[conf_lats.size() / 2];
    }
    return res;
}

// ---------------- Formatting & interpretation ----------------

static size_t nearest_power_of_two(size_t x) {
    if (x == 0) return 0;
    size_t p = 1;
    while (p < x && (p << 1) != 0) p <<= 1;
    size_t lo = p >> 1;
    if (lo == 0) return p;
    return (x - lo < p - x) ? lo : p;
}

static std::string format_bytes(size_t bytes) {
    std::ostringstream oss;
    if (bytes >= (1ULL << 20) && bytes % (1ULL << 20) == 0) {
        oss << (bytes >> 20) << " MiB";
    } else if (bytes >= 1024 && bytes % 1024 == 0) {
        oss << (bytes >> 10) << " KiB (" << bytes << " B)";
    } else {
        oss << bytes << " B";
    }
    return oss.str();
}

static std::string interpret_row_size(size_t row_bytes) {
    switch (row_bytes) {
        case 1024:
            return "1 KiB page: HBM2/HBM3 channel or narrow x4 sub-channel";
        case 2048:
            return "2 KiB page: LPDDR5 independent 16-bit BL32 sub-channel "
                   "(or LPDDR4/4X independent 16-bit channel / HBM2 2 KiB)";
        case 4096:
            return "4 KiB page: LPDDR5 paired 32-bit BL16 (2x16-bit lockstep), "
                   "LPDDR4/4X paired 32-bit, or DDR5 independent 32-bit sub-channel (x8/x16)";
        case 8192:
            return "8 KiB page: DDR4/DDR3 64-bit channel (x4/x8/x16), "
                   "DDR5 x4 sub-channel, or paired 64-bit lockstep channels";
        case 16384:
            return "16 KiB page: Wide/paired DDR4/DDR3 (e.g. 16 KiB x16 or lockstep 128-bit)";
        default:
            return "Non-standard effective row size (verify window coverage and cache-line size)";
    }
}

static void print_usage(const char *prog) {
    std::cerr
        << "Usage: " << prog << " [options]\n"
        << "Estimate the effective DRAM row-buffer size (page size) of the system.\n\n"
        << "Options:\n"
        << "  -m <map_file>  Optional drama++ bank map file (faster; also infers row/bank/column bit masks; requires /proc/self/pagemap)\n"
        << "  -t <trials>    Number of independent bank/anchor trials (default: 3)\n"
        << "  -w <size_mb>   Contiguous physical probe window in MiB, power of 2 (default: 2)\n"
        << "  -g <alloc_mb>  Total memory pool to allocate in MiB (default: 64)\n"
        << "  -i <inner>     Inner loop iterations for high-precision measurements (default: auto)\n"
        << "  -o <outer>     Outer repetitions (minimum taken; default: 3)\n"
        << "  -l <bytes>     Cache line size in bytes (default: auto-detected)\n"
        << "  -c <cpu>       Pin to specific CPU core ID (default: current CPU)\n"
        << "  -L             Disable same-L1D-set conflict filtering (enabled by default)\n"
        << "  -v             Verbose per-trial diagnostics\n"
        << "  -h             Show this help message\n";
}

} // namespace

int main(int argc, char *argv[]) {
    Options opt;
    int ch;
    while ((ch = getopt(argc, argv, "m:t:w:g:i:o:l:c:Lvh")) != -1) {
        switch (ch) {
            case 'm': opt.map_file = optarg; break;
            case 't': opt.trials = std::atoi(optarg); break;
            case 'w': opt.window_mb = std::strtoull(optarg, nullptr, 10); opt.window_explicit = true; break;
            case 'g': opt.alloc_mb = std::strtoull(optarg, nullptr, 10); break;
            case 'i': opt.inner_prec = std::strtoull(optarg, nullptr, 10); break;
            case 'o': opt.outer = std::strtoull(optarg, nullptr, 10); opt.outer_explicit = true; break;
            case 'l': opt.line_size = std::strtoull(optarg, nullptr, 10); break;
            case 'c': opt.cpu = std::atoi(optarg); break;
            case 'L': opt.enable_l1d_filter = false; break;
            case 'v': opt.verbose = true; break;
            case 'h':
                print_usage(argv[0]);
                return 0;
            default:
                print_usage(argv[0]);
                return 1;
        }
    }

    if (opt.trials < 1 || opt.trials > 64) {
        std::cerr << "Error: -t trials must be between 1 and 64\n";
        return 1;
    }
    if (!is_power_of_two(opt.window_mb) || opt.window_mb < 1 || opt.window_mb > 256) {
        std::cerr << "Error: -w window_mb must be a power of 2 in [1, 256]\n";
        return 1;
    }
    if (opt.outer < 1) {
        std::cerr << "Error: -o outer must be >= 1\n";
        return 1;
    }
    if (opt.line_size == 0) {
        opt.line_size = detect_cache_line_size();
    } else if (!is_power_of_two(opt.line_size) || opt.line_size < 16) {
        std::cerr << "Error: -l line_size must be a power of 2 >= 16\n";
        return 1;
    }
    if (opt.inner_prec == 0) {
#if defined(__aarch64__)
        opt.inner_prec = 80;
#else
        // Keep a single x86 measure_pair burst below DDR4's 7.8 us tREFI so
        // adaptive-page-close controllers (e.g. Skylake) don't close the row mid-loop.
        opt.inner_prec = 60;
#endif
    }
    if (!opt.outer_explicit && !opt.map_file.empty()) {
        opt.outer = 5;
    }

    std::vector<drama::Region> regions;
    if (!opt.map_file.empty()) {
        try {
            std::ifstream in(opt.map_file);
            if (!in) throw std::runtime_error("cannot open map file: " + opt.map_file);
            regions = drama::read_map(in);
        } catch (const std::exception &e) {
            std::cerr << "Error loading map file: " << e.what() << "\n";
            return 1;
        }
    }

    int pinned = pin_cpu(opt.cpu);
    L1dFilter l1d;
    if (opt.enable_l1d_filter) {
        int cpu_for_l1d = (pinned >= 0) ? pinned : sched_getcpu();
        if (cpu_for_l1d < 0) cpu_for_l1d = 0;
        l1d.init(cpu_for_l1d);
    }
    double timer_hz = get_timer_hz();
    auto ticks_to_ns = [&](uint64_t ticks, size_t inner) -> double {
        if (timer_hz <= 0.0 || inner == 0) return 0.0;
        // Each inner iteration performs 2 memory accesses (f and s).
        return (static_cast<double>(ticks) * 1e9) / (timer_hz * static_cast<double>(inner) * 2.0);
    };

    size_t window_bytes = opt.window_mb << 20;
    size_t alloc_bytes = std::max(opt.alloc_mb << 20,
                                  std::max(window_bytes * 4, static_cast<size_t>(16) << 20));

    MemoryPool pool;
    if (!pool.allocate(alloc_bytes, window_bytes)) {
        std::cerr << "Error: failed to allocate " << (alloc_bytes >> 20) << " MiB memory pool\n";
        return 1;
    }

    if (!opt.map_file.empty() && !pool.has_pagemap) {
        std::cerr << "Error: -m <map_file> requires physical addresses from /proc/self/pagemap "
                     "(run with CAP_SYS_ADMIN / sudo, or omit -m for standalone mode)\n";
        return 1;
    }

    std::vector<Window> windows = pool.find_windows(window_bytes);
    if (windows.empty() && !opt.window_explicit && pool.has_pagemap) {
        // On systems without THP/HugeTLB (e.g., 16 KiB-page kernels), automatically fall back
        // to the largest physically contiguous aligned power-of-2 window down to page_size.
        const size_t min_win = std::max<size_t>(pool.page_size, 16384);
        size_t try_bytes = window_bytes >> 1;
        while (try_bytes >= min_win) {
            windows = pool.find_windows(try_bytes);
            if (!windows.empty()) {
                window_bytes = try_bytes;
                break;
            }
            try_bytes >>= 1;
        }
    }
    if (windows.empty()) {
        std::cerr << "Error: could not obtain a physically contiguous " << format_bytes(window_bytes)
                  << " window.\n"
                  << "  Backing allocated: " << pool.backing_desc << "\n"
                  << "  Pagemap available: " << (pool.has_pagemap ? "yes" : "no") << "\n"
                  << "  Fix: enable Transparent Huge Pages, reserve 2 MiB hugepages\n"
                  << "       (e.g. `echo 32 | sudo tee /proc/sys/vm/nr_hugepages`), or run with sudo.\n";
        return 1;
    }

    std::cout << "DRAM Effective Row-Buffer Size Estimator\n"
              << "  Mode:       " << (opt.map_file.empty() ? "standalone (dual-witness triangulation)"
                                                           : ("map-guided (" + opt.map_file + ")")) << "\n"
              << "  CPU:        core " << (pinned >= 0 ? std::to_string(pinned) : std::string("unpinned"))
              << ", cache line = " << opt.line_size << " B\n"
              << "  L1D filter: ";
    if (!opt.enable_l1d_filter) {
        std::cout << "disabled (-L)\n";
    } else if (l1d.enabled) {
        std::cout << "enabled (" << l1d.num_sets << " sets, mask=0x"
                  << std::hex << l1d.set_mask << std::dec << ")\n";
    } else {
        std::cout << "disabled (L1D geometry unavailable in sysfs)\n";
    }
    std::cout << "  Timer:      " << std::fixed << std::setprecision(2) << (timer_hz / 1e6) << " MHz\n"
              << "  Memory:     " << (pool.size >> 20) << " MiB (" << pool.backing_desc
              << ", pagemap=" << (pool.has_pagemap ? "yes" : "no") << ")\n"
              << "  Window:     " << format_bytes(window_bytes) << " (" << windows.size()
              << " contiguous window(s) available)\n"
              << "  Warming up CPU/DRAM clocks (250 ms)...\n" << std::flush;

    dvfs_warmup(pool, opt.line_size);

    std::vector<TrialResult> results;
    bool any_window_cap = false;
    for (;;) {
        results.clear();
        results.reserve(static_cast<size_t>(opt.trials));
        any_window_cap = false;

        // In multi-region map-guided mode, discover which regions are reachable in `windows`
        // so trials cover every reachable region instead of randomly missing a selector region.
        std::vector<size_t> reachable_regions;
        if (!opt.map_file.empty() && regions.size() > 1) {
            std::vector<bool> seen(regions.size(), false);
            auto check_pa = [&](uint64_t pa) {
                for (size_t ri = 0; ri < regions.size(); ++ri) {
                    if (!seen[ri] && regions[ri].contains(pa)) {
                        seen[ri] = true;
                        reachable_regions.push_back(ri);
                        break;
                    }
                }
            };
            for (const auto &w : windows) {
                // Fine-grained probe catches low-bit selectors (e.g. bit 8 channel selector);
                // coarse-grained probe catches high-bit selectors inside the window.
                const size_t fine_limit = std::min(w.size, opt.line_size * 64);
                for (size_t probe = 0; probe < fine_limit; probe += opt.line_size) {
                    check_pa(w.pa + probe);
                }
                for (size_t probe = 0; probe < w.size; probe += std::max<size_t>(opt.line_size, w.size / 64)) {
                    check_pa(w.pa + probe);
                }
                if (reachable_regions.size() == regions.size()) break;
            }
            std::sort(reachable_regions.begin(), reachable_regions.end());
        }

        for (int t = 0; t < opt.trials; ++t) {
            // Pick distinct windows when available, and place the anchor near the middle of
            // the window (with a small per-trial offset so we sample distinct banks).
            size_t win_idx = (static_cast<size_t>(t) * 3) % windows.size();
            size_t anchor_off = (windows[win_idx].size / 2) +
                                ((static_cast<size_t>(t) * 7 * opt.line_size) %
                                 std::max<size_t>(opt.line_size, windows[win_idx].size / 8));
            anchor_off = (anchor_off / opt.line_size) * opt.line_size;

            if (!reachable_regions.empty()) {
                const size_t want_reg = reachable_regions[static_cast<size_t>(t) % reachable_regions.size()];
                bool matched = false;
                for (size_t wi_step = 0; wi_step < windows.size() && !matched; ++wi_step) {
                    const size_t cand_wi = (win_idx + wi_step) % windows.size();
                    const Window &cw = windows[cand_wi];
                    const size_t base_off = (cw.size / 2) +
                                            ((static_cast<size_t>(t) * 7 * opt.line_size) %
                                             std::max<size_t>(opt.line_size, cw.size / 8));
                    const size_t aligned_base = (base_off / opt.line_size) * opt.line_size;
                    for (size_t delta = 0; delta < cw.size; delta += opt.line_size) {
                        const size_t cand_off = (aligned_base + delta) % cw.size;
                        if (regions[want_reg].contains(cw.pa + cand_off)) {
                            win_idx = cand_wi;
                            anchor_off = cand_off;
                            matched = true;
                            break;
                        }
                    }
                }
            }
            const Window &win = windows[win_idx];

            TrialResult tr;
            if (!opt.map_file.empty()) {
                tr = run_map_trial(pool, win, anchor_off, regions, l1d, opt);
            } else {
                uint64_t seed = 0x517CC1B727220A95ULL ^ (static_cast<uint64_t>(t + 1) * 0x9E3779B97F4A7C15ULL);
                tr = run_standalone_trial(pool, win, anchor_off, l1d, opt, seed);
            }

            if (tr.hit_window_cap) any_window_cap = true;
            results.push_back(tr);

            std::cout << "  Trial " << (t + 1) << "/" << opt.trials << ": ";
            if (tr.valid) {
                std::cout << "row_hits=" << tr.row_hit_lines
                          << ", conflicts=" << tr.row_conflict_lines
                          << " (same_bank=" << tr.same_bank_lines << ")"
                          << " => row_size=" << format_bytes(tr.row_size_bytes)
                          << " | hit_max=" << tr.slowest_hit
                          << " vs conf_min=" << tr.fastest_conflict << " ticks";
                if (opt.verbose) {
                    std::cout << "\n           "
                              << std::fixed << std::setprecision(1)
                              << "hit=" << ticks_to_ns(tr.median_hit, opt.inner_prec) << " ns/acc"
                              << ", conflict=" << ticks_to_ns(tr.median_conflict, opt.inner_prec) << " ns/acc"
                              << ", contiguous_run=" << tr.contiguous_run_bytes << " B"
                              << ", inferred_banks~" << std::setprecision(1) << tr.inferred_banks;
                    if (tr.has_pa) {
                        std::cout << ", anchor_pa=0x" << std::hex << tr.anchor_pa << std::dec;
                    }
                    if (tr.has_bank_id) {
                        std::cout << ", bank_id=" << tr.bank_id;
                    }
                    std::cout << ", col_bits=[";
                    bool first_bit = true;
                    for (int b = 0; b < 32; ++b) {
                        if ((tr.col_bit_mask >> b) & 1ULL) {
                            if (!first_bit) std::cout << ",";
                            std::cout << b;
                            first_bit = false;
                        }
                    }
                    std::cout << "]";
                }
                std::cout << "\n";
            } else {
                std::cout << "FAILED (" << tr.note << ")\n";
            }
        }

        // If all trials hit the window cap (0 conflicts inside window) and a larger contiguous
        // window is available, automatically double the window and retry.
        bool any_valid = false;
        for (const auto &tr : results) if (tr.valid) any_valid = true;
        if (!any_valid && any_window_cap && !opt.window_explicit && window_bytes < (16ULL << 20)) {
            size_t next_bytes = window_bytes * 2;
            std::vector<Window> bigger = pool.find_windows(next_bytes);
            if (!bigger.empty()) {
                window_bytes = next_bytes;
                windows = bigger;
                std::cout << "  Expanding probe window to " << format_bytes(window_bytes)
                          << " (" << windows.size() << " contiguous window(s)) and retrying...\n";
                continue;
            }
        }
        break;
    }

    // Aggregate valid trials
    std::vector<size_t> valid_row_bytes;
    std::vector<size_t> valid_hit_lines;
    std::vector<size_t> valid_contig_bytes;
    std::vector<double> valid_banks;
    for (const auto &tr : results) {
        if (tr.valid) {
            valid_row_bytes.push_back(tr.row_size_bytes);
            valid_hit_lines.push_back(tr.row_hit_lines);
            valid_contig_bytes.push_back(tr.contiguous_run_bytes);
            valid_banks.push_back(tr.inferred_banks);
        }
    }

    std::cout << "\nSummary:\n";
    if (valid_row_bytes.empty()) {
        if (any_window_cap) {
            std::cout << "  Result: INCONCLUSIVE (row size >= " << format_bytes(results[0].row_size_bytes)
                      << " — 0 row conflicts inside " << format_bytes(window_bytes) << " window).\n"
                      << "  Hint:   Re-run with a larger contiguous window, e.g. `-w "
                      << std::max<size_t>(1, (window_bytes * 2) >> 20)
                      << "` (requires pagemap or 1 GiB hugepages).\n";
        } else {
            std::cout << "  Result: FAILED to detect a clean row-hit / row-conflict separation.\n"
                      << "  Hint:   Try increasing `-i` (e.g. `-i 150`), pinning to an idle core (`-c`),\n"
                      << "          or verifying the controller uses an open-page policy.\n";
        }
        return 1;
    }

    std::sort(valid_row_bytes.begin(), valid_row_bytes.end());
    std::sort(valid_hit_lines.begin(), valid_hit_lines.end());
    std::sort(valid_contig_bytes.begin(), valid_contig_bytes.end());
    std::sort(valid_banks.begin(), valid_banks.end());

    size_t med_bytes = valid_row_bytes[valid_row_bytes.size() / 2];
    size_t med_lines = valid_hit_lines[valid_hit_lines.size() / 2];
    size_t med_contig = valid_contig_bytes[valid_contig_bytes.size() / 2];
    double med_banks = valid_banks[valid_banks.size() / 2];
    size_t pow2_bytes = nearest_power_of_two(med_bytes);
    double rel_err = std::fabs(static_cast<double>(med_bytes) - static_cast<double>(pow2_bytes)) /
                     static_cast<double>(pow2_bytes);

    std::cout << "  Valid trials:           " << valid_row_bytes.size() << "/" << opt.trials << "\n"
              << "  Measured row hits:      " << med_lines << " cache lines x " << opt.line_size
              << " B = " << format_bytes(med_bytes) << "\n";
    if (rel_err <= 0.10) {
        std::cout << "  Effective row size:     " << format_bytes(pow2_bytes);
        if (pow2_bytes != med_bytes) {
            std::cout << " (nearest power-of-2; raw=" << med_bytes << " B)";
        }
        std::cout << "\n";
    } else {
        std::cout << "  Effective row size:     " << format_bytes(med_bytes)
                  << " (warning: deviates >10% from nearest power-of-2 "
                  << format_bytes(pow2_bytes) << ")\n";
    }
    std::cout << "  Contiguous same-row:    " << format_bytes(med_contig)
              << " (pure column stride before bank interleaving)\n"
              << "  Inferred banks/window:  ~" << std::fixed << std::setprecision(1) << med_banks << "\n"
              << "  Interpretation:         "
              << interpret_row_size(rel_err <= 0.10 ? pow2_bytes : med_bytes) << "\n";

    // Infer column and (when a bank map is loaded) row bit masks from the measured
    // same-bank row-hit differences via GF(2) subspace duality.
    const long phys_pages = sysconf(_SC_PHYS_PAGES);
    const long sys_page_sz = sysconf(_SC_PAGESIZE);
    const uint64_t phys_ram_bytes =
        (phys_pages > 0 && sys_page_sz > 0)
            ? (static_cast<uint64_t>(phys_pages) * static_cast<uint64_t>(sys_page_sz))
            : 0ULL;

    auto format_bytes_short = [](size_t bytes) -> std::string {
        std::ostringstream oss;
        if (bytes >= (1ULL << 20) && (bytes % (1ULL << 20)) == 0) {
            oss << (bytes >> 20) << " MiB";
        } else if (bytes >= 1024 && (bytes % 1024) == 0) {
            oss << (bytes >> 10) << " KiB";
        } else {
            oss << bytes << " B";
        }
        return oss.str();
    };

    auto print_masks = [&](const drama::RowColMasks &m, const std::string &indent) {
        std::ostringstream col_lbl, row_lbl, bnk_lbl;
        col_lbl << "Column bits (" << m.col_bits_count << " bits = "
                << format_bytes_short(size_t(1ULL << m.col_bits_count)) << "):";
        row_lbl << "Row bits    (" << m.row_bits_count << " bits):";
        bnk_lbl << "Bank/sel    (" << m.bank_bits_count
                << (m.bank_bits_count == 1 ? " function):" : " functions):");
        const size_t pad = std::max(col_lbl.str().size(),
                           std::max(row_lbl.str().size(), bnk_lbl.str().size())) + 1;
        auto print_kv = [&](const std::string &lbl, const std::string &val) {
            std::cout << indent << lbl;
            for (size_t s = lbl.size(); s < pad; ++s) std::cout << ' ';
            std::cout << val << "\n";
        };

        {
            std::ostringstream val;
            val << drama::format_bit_ranges(m.col_bit_mask)
                << " (mask=0x" << std::hex << m.col_bit_mask << std::dec << ")";
            print_kv(col_lbl.str(), val.str());
        }
        if (m.bank_bits_count > 0) {
            std::ostringstream val;
            val << drama::format_bit_ranges(m.row_bit_mask)
                << " (mask=0x" << std::hex << m.row_bit_mask << std::dec << ")";
            print_kv(row_lbl.str(), val.str());
            print_kv(bnk_lbl.str(), "see " + opt.map_file);
            bool any_multi_row = false;
            for (uint64_t rf : m.row_functions) {
                if (__builtin_popcountll(rf) > 1) { any_multi_row = true; break; }
            }
            if (any_multi_row) {
                std::ostringstream rxf;
                for (size_t i = 0; i < m.row_functions.size(); ++i) {
                    if (i) rxf << ", ";
                    rxf << drama::format_xor_mask(m.row_functions[i]);
                }
                print_kv("Row XOR functions:", rxf.str());
            }
            if (!m.bank_consistent) {
                std::cout << indent << "Warning: some map bank/selector masks were not orthogonal to measured row hits\n";
            }
        }
        if (opt.verbose && !m.hit_basis.empty()) {
            std::ostringstream hb;
            for (size_t i = 0; i < m.hit_basis.size(); ++i) {
                if (i) hb << ", ";
                hb << drama::format_xor_mask(m.hit_basis[i]);
            }
            print_kv("Measured hit basis (line):", hb.str());
        }
    };

    if (!opt.map_file.empty()) {
        std::vector<std::vector<uint64_t>> diffs_by_reg(regions.size());
        std::vector<uint64_t> max_norm_by_reg(regions.size(), 0);
        for (const auto &tr : results) {
            if (!tr.valid || !tr.has_region_index || tr.region_index >= regions.size()) continue;
            auto &dst = diffs_by_reg[tr.region_index];
            dst.insert(dst.end(), tr.hit_diffs.begin(), tr.hit_diffs.end());
            const uint64_t da = regions[tr.region_index].transform(tr.anchor_pa);
            if (da > max_norm_by_reg[tr.region_index]) max_norm_by_reg[tr.region_index] = da;
        }
        if (pool.has_pagemap) {
            for (uint64_t pa : pool.page_pa) {
                if (pa == 0) continue;
                for (size_t ri = 0; ri < regions.size(); ++ri) {
                    if (regions[ri].contains(pa)) {
                        const uint64_t da = regions[ri].transform(pa);
                        if (da > max_norm_by_reg[ri]) max_norm_by_reg[ri] = da;
                        break;
                    }
                }
            }
        }
        size_t sampled_regions = 0;
        for (size_t ri = 0; ri < regions.size(); ++ri)
            if (!diffs_by_reg[ri].empty()) ++sampled_regions;
        for (size_t ri = 0; ri < regions.size(); ++ri) {
            if (diffs_by_reg[ri].empty()) continue;
            const int top = drama::region_top_bit(regions[ri], phys_ram_bytes, max_norm_by_reg[ri]);
            const drama::RowColMasks masks =
                drama::infer_row_col_masks(diffs_by_reg[ri], regions[ri], opt.line_size, top);
            if (!masks.valid) continue;
            if (regions.size() > 1 || sampled_regions > 1) {
                std::cout << "  Region " << ri << " [0x" << std::hex << regions[ri].first
                          << "-0x" << regions[ri].last << std::dec;
                if (!regions[ri].selectors.empty()) {
                    std::cout << ", sel ";
                    for (size_t si = 0; si < regions[ri].selectors.size(); ++si) {
                        if (si) std::cout << ", ";
                        std::cout << drama::format_xor_mask(regions[ri].selectors[si].mask)
                                  << "=" << regions[ri].selectors[si].value;
                    }
                }
                std::cout << "] address masks (bits 0-" << masks.top_bit << "):\n";
                print_masks(masks, "    ");
            } else {
                std::cout << "  Address bit masks (bits 0-" << masks.top_bit << "):\n";
                print_masks(masks, "    ");
            }
        }
    } else {
        std::vector<uint64_t> all_diffs;
        for (const auto &tr : results) {
            if (tr.valid) all_diffs.insert(all_diffs.end(), tr.hit_diffs.begin(), tr.hit_diffs.end());
        }
        const drama::RowColMasks masks =
            drama::infer_row_col_masks(all_diffs, drama::Region(), opt.line_size, 0);
        if (masks.valid) {
            print_masks(masks, "  ");
        }
    }

    return 0;
}
