#ifndef _TIMING_H_
#define _TIMING_H_

#include <stdint.h>
#include <unistd.h>
#include <assert.h>
#include <sys/sysinfo.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <list>

extern int verbosity;
// -----------------------------------

typedef uint64_t pointer;

typedef std::pair<pointer, pointer> addrpair;

#define logError(f, ...) do { printf("[%-9s] ", "ERROR"); printf(f, __VA_ARGS__); } while(0);
#define logWarning(f, ...) do { if(verbosity > 0) {printf("[%-9s] ", "WARNING"); printf(f, __VA_ARGS__);} } while(0);
#define logInfo(f, ...) do { if(verbosity > 1) {printf("[%-9s] ", "INFO"); printf(f, __VA_ARGS__); }} while(0);
#define logLog(f, ...) do { if(verbosity > 2) {printf("[%-9s] ", "LOG"); printf(f, __VA_ARGS__); }} while(0);
#define logDebug(f, ...) do { if(verbosity > 3) {printf("[%-9s] ", "DEBUG"); printf(f, __VA_ARGS__); }} while(0);

#define printBinary(x) do { std::bitset<sizeof(size_t) * 8> bs(x); std::cout << bs; } while(0);

struct KMeansThreshold {
    int threshold = 0;
    double cluster1 = 0.0;
    double cluster2 = 0.0;
    int iterations = 0;
};

// Outlier-resistant 2-cluster k-means followed by valley placement between the
// different-bank and same-bank peaks. Handles extreme right-tail spikes, wide
// different-bank distributions, and multi-modal same-bank latency sub-peaks.
inline KMeansThreshold find_kmeans_threshold(const size_t *hist, int min_bin, int max_bin) {
    KMeansThreshold res;
    if (!hist || min_bin < 0 || max_bin <= min_bin) return res;

    size_t total = 0;
    for (int b = min_bin; b <= max_bin; ++b) total += hist[b];
    if (total < 2) return res;

    // Exclude isolated right-tail spikes (< 4 samples when total >= 32) from the
    // k-means upper bound so stray interrupt/refresh outliers cannot hijack cluster2.
    const size_t trim_target = (total >= 32) ? 4 : 1;
    size_t cum = 0;
    int hi = max_bin;
    for (int b = max_bin; b >= min_bin; --b) {
        cum += hist[b];
        if (cum >= trim_target) {
            hi = b;
            break;
        }
    }

    auto init_centroids = [&](int lo, int upper, double &c1, double &c2) {
        size_t sub_total = 0;
        for (int b = lo; b <= upper; ++b) sub_total += hist[b];
        size_t cc = 0;
        int md = lo;
        for (int b = lo; b <= upper; ++b) {
            cc += hist[b];
            if (cc * 2 >= sub_total) {
                md = b;
                break;
            }
        }
        // Normal case: bulk is on the left (different-bank), small peak on the right.
        // Last-bank case: bulk is on the right (same-bank), row-hit sample on the left.
        if ((upper - md) >= (md - lo)) {
            c1 = (double)md;
            c2 = (double)upper;
        } else {
            c1 = (double)lo;
            c2 = (double)md;
        }
    };

    auto run_km = [&](int lo, int upper, double &c1, double &c2,
                      int64_t &cnt1, int64_t &cnt2) -> int {
        double prev1 = -1e9, prev2 = -1e9;
        const int max_iterations = 1000;
        const double EPS = 1e-6;
        int iter = 0;
        cnt1 = cnt2 = 0;
        while ((std::fabs(c1 - prev1) > EPS || std::fabs(c2 - prev2) > EPS) &&
               iter < max_iterations) {
            prev1 = c1;
            prev2 = c2;
            double sum1 = 0.0, sum2 = 0.0;
            cnt1 = cnt2 = 0;
            for (int b = lo; b <= upper; ++b) {
                const size_t c = hist[b];
                if (c == 0) continue;
                const double d1 = std::fabs((double)b - c1);
                const double d2 = std::fabs((double)b - c2);
                if (d1 < d2) {
                    sum1 += (double)c * (double)b;
                    cnt1 += (int64_t)c;
                } else {
                    sum2 += (double)c * (double)b;
                    cnt2 += (int64_t)c;
                }
            }
            if (cnt1 > 0) c1 = sum1 / (double)cnt1;
            if (cnt2 > 0) c2 = sum2 / (double)cnt2;
            ++iter;
        }
        return iter;
    };

    double c1 = 0.0, c2 = 0.0;
    int64_t cnt1 = 0, cnt2 = 0;
    init_centroids(min_bin, hi, c1, c2);
    int iters = run_km(min_bin, hi, c1, c2, cnt1, cnt2);

    // If cluster2 still locked onto a tiny outlier tail (< 7 samples), clamp hi
    // below the midpoint and retry — accepting the retry only when it uncovers a
    // genuine separated cluster rather than splitting a unimodal peak.
    for (int attempt = 0; attempt < 4; ++attempt) {
        if (cnt2 >= 7 || total < 32 || hi <= min_bin) break;
        int new_hi = (int)((c1 + c2) / 2.0);
        while (new_hi > min_bin && hist[new_hi] == 0) --new_hi;
        if (new_hi <= min_bin) break;

        double tc1 = 0.0, tc2 = 0.0;
        int64_t tn1 = 0, tn2 = 0;
        init_centroids(min_bin, new_hi, tc1, tc2);
        const int titers = run_km(min_bin, new_hi, tc1, tc2, tn1, tn2);
        const int mid_b = (int)std::floor(0.5 * (tc1 + tc2) + 0.5);
        size_t pk1 = 0, pk2 = 0;
        for (int b = min_bin; b < mid_b; ++b) pk1 = std::max(pk1, hist[b]);
        for (int b = mid_b; b <= new_hi; ++b) pk2 = std::max(pk2, hist[b]);
        const size_t min_pk = std::min(pk1, pk2);
        const int v_lo = std::max(min_bin, (int)std::floor(tc1 + 0.20 * (tc2 - tc1)));
        const int v_hi = std::min(new_hi, (int)std::ceil(tc2 - 0.15 * (tc2 - tc1)));
        size_t val_b = min_pk;
        for (int b = v_lo; b <= v_hi; ++b) val_b = std::min(val_b, hist[b]);

        if (tn2 >= 7 && ((size_t)tn2 * 2 <= total || total < 100) &&
            min_pk > 0 && val_b * 4 <= min_pk) {
            hi = new_hi;
            c1 = tc1;
            c2 = tc2;
            cnt1 = tn1;
            cnt2 = tn2;
            iters += titers;
        } else {
            break;
        }
    }

    res.cluster1 = c1;
    res.cluster2 = c2;
    res.iterations = iters;

    const double span = c2 - c1;
    if (span < 2.0) return res;

    // Detect quantized timer step (e.g. AMD Zen 3 RDTSC ticking in 36-cycle
    // increments): adjacent timer ticks have (tick_step - 1) empty bins between
    // them that are impossible timer readings rather than real valleys.
    auto gcd_int = [](int a, int b) {
        while (b != 0) {
            const int t = a % b;
            a = b;
            b = t;
        }
        return a;
    };
    const size_t sig_min = std::max<size_t>(2, total / 1000);
    int first_sig = -1;
    int tick_step = 0;
    size_t sig_bins = 0;
    for (int b = min_bin; b <= hi; ++b) {
        if (hist[b] < sig_min) continue;
        if (first_sig < 0) first_sig = b;
        else tick_step = gcd_int(tick_step, b - first_sig);
        ++sig_bins;
    }
    if (sig_bins < 2) {
        first_sig = -1;
        tick_step = 0;
        for (int b = min_bin; b <= hi; ++b) {
            if (hist[b] == 0) continue;
            if (first_sig < 0) first_sig = b;
            else tick_step = gcd_int(tick_step, b - first_sig);
        }
    }
    if (tick_step > 1) {
        size_t on_grid = 0;
        size_t sub_total = 0;
        for (int b = min_bin; b <= hi; ++b) {
            if (hist[b] == 0) continue;
            sub_total += hist[b];
            if ((b - first_sig) % tick_step == 0) on_grid += hist[b];
        }
        if (on_grid * 100 < sub_total * 99 || double(tick_step) * 2.0 > span) {
            tick_step = 1;
        }
    } else {
        tick_step = 1;
    }

    int w_lo = std::max(min_bin + 1, (int)std::floor(c1 + 0.20 * span));
    int w_hi = std::min(hi, (int)std::ceil(c2 - 0.15 * span));
    if (w_lo > w_hi) {
        w_lo = w_hi = (int)std::floor(0.5 * (c1 + c2) + 0.5);
    }

    struct EmptyRun { int start; int end; int len; };
    std::vector<EmptyRun> runs;
    auto push_run = [&](int start, int end) {
        int gs = start;
        while (gs > min_bin && hist[gs - 1] == 0) --gs;
        int ge = end;
        while (ge < hi && hist[ge + 1] == 0) ++ge;
        // On a quantized timer, a gap of (tick_step - 1) bins between adjacent
        // ticks contains zero missing ticks and is not a valley.
        if (tick_step > 1 && (ge - gs + 1) < tick_step) return;
        runs.push_back(EmptyRun{start, end, end - start + 1});
    };
    int cur_start = -1;
    for (int b = w_lo; b <= w_hi; ++b) {
        if (hist[b] == 0) {
            if (cur_start < 0) cur_start = b;
        } else if (cur_start >= 0) {
            push_run(cur_start, b - 1);
            cur_start = -1;
        }
    }
    if (cur_start >= 0) {
        push_run(cur_start, w_hi);
    }

    int found = 0;
    int best_idx = -1;
    for (size_t i = 0; i < runs.size(); ++i) {
        if (runs[i].len >= 2 && (best_idx < 0 || runs[i].len > runs[best_idx].len)) {
            best_idx = (int)i;
        }
    }
    if (best_idx >= 0) {
        int chosen = best_idx;
        // If an earlier significant empty valley (>= 5 bins) is separated from
        // the widest valley by a real sub-peak (>= 8 samples), prefer the earlier
        // valley so multi-modal same-bank clusters are not cut in half — unless
        // the intervening mass is a large different-bank lobe (e.g. cross-rank
        // tRTRS on a dual-rank DIMM).
        for (int i = 0; i < best_idx; ++i) {
            if (runs[i].len < std::max(5, tick_step)) continue;
            size_t between = 0;
            for (int b = runs[i].end + 1; b < runs[best_idx].start; ++b) between += hist[b];
            if (between >= 8 && !(between > (size_t)cnt2 * 2 && between * 20 >= total)) {
                chosen = i;
                break;
            }
        }
        found = (runs[chosen].start + runs[chosen].end + 1) / 2;
    } else {
        // Overlapping tails: pick minimum 3-bin smoothed density in [w_lo, w_hi],
        // tie-breaking closest to the cluster midpoint.
        const double mid = 0.5 * (c1 + c2);
        int best_b = (int)std::floor(mid + 0.5);
        size_t best_d = (size_t)-1;
        for (int b = w_lo; b <= w_hi; ++b) {
            size_t d = hist[b];
            if (b > min_bin) d += hist[b - 1];
            if (b < max_bin) d += hist[b + 1];
            if (d < best_d || (d == best_d && std::fabs((double)b - mid) < std::fabs((double)best_b - mid))) {
                best_d = d;
                best_b = b;
            }
        }
        found = best_b;
    }

    // Reject unimodal splits where there is no real valley between clusters.
    size_t pk1 = 0, pk2 = 0;
    for (int b = min_bin; b < found; ++b) pk1 = std::max(pk1, hist[b]);
    for (int b = found; b <= hi; ++b) pk2 = std::max(pk2, hist[b]);
    const int v_start = std::max(min_bin, found - 1);
    const int v_end = std::min(hi, found + 1);
    size_t v_min = hist[found];
    for (int b = v_start; b <= v_end; ++b) v_min = std::min(v_min, hist[b]);
    if (pk1 == 0 || pk2 == 0 || v_min * 2 > std::min(pk1, pk2)) {
        return res;
    }

    res.threshold = found;
    return res;
}

inline int median_threshold(const std::vector<int> &thresholds) {
    if (thresholds.empty()) return 0;
    std::vector<int> sorted = thresholds;
    std::sort(sorted.begin(), sorted.end());
    return sorted[sorted.size() / 2];
}

struct TimingLoopConfig {
    size_t outer;
    size_t inner;
};

// Choose default (outer, inner) timing loop counts on AArch64 from cntfrq_el0.
// Targets an effective timer resolution (cntfrq_hz * inner) of ~500-2000 MHz so
// low-frequency timers (19.2-31.25 MHz) get clean same-bank histogram separation
// while high-frequency ARMv8.6+ timers (1 GHz) avoid unnecessary inner-loop
// amplification and use more outer repetitions to reject refresh/OS spikes.
inline TimingLoopConfig arm64_auto_timing_loops(uint64_t cntfrq_hz) {
    if (cntfrq_hz == 0) return TimingLoopConfig{3, 20};
    if (cntfrq_hz <= 40000000ULL) return TimingLoopConfig{3, 20};   // 19.2-31.25 MHz (Tegra/Orin, Apple M, Snapdragon, Graviton2)
    if (cntfrq_hz <= 80000000ULL) return TimingLoopConfig{4, 12};   // 54 MHz (Raspberry Pi 4/5)
    if (cntfrq_hz <= 250000000ULL) return TimingLoopConfig{6, 5};   // 100-200 MHz
    if (cntfrq_hz <= 500000000ULL) return TimingLoopConfig{7, 3};   // 250-500 MHz
    return TimingLoopConfig{8, 2};                                  // >500 MHz (1 GHz ARMv8.6+: Graviton3/4, Grace, AmpereOne)
}

// Minimum inner-loop read count for pairwise DRAM hierarchy probing on AArch64.
// Targets an effective timer resolution (cntfrq_hz * inner) of >= ~3 GHz so
// small (~3-4 ns/access) sub-channel or same-channel contention deltas produce
// >= 10 ticks instead of quantizing near the 5-tick noise floor on 19.2-31.25 MHz
// timers, while staying at 50 on >= 54 MHz / 1 GHz timers. Uses 110 for <= 25 MHz
// (e.g. Tegra X1 19.2 MHz) to stay away from integer LPDDR4 tREFI multiples
// (~110 iters ~= 5.3 * tREFI).
inline size_t arm64_hierarchy_min_inner(uint64_t cntfrq_hz) {
    if (cntfrq_hz > 0 && cntfrq_hz <= 25000000ULL) return 110;  // 19.2-24 MHz (Tegra X1, Snapdragon, Apple M)
    if (cntfrq_hz > 0 && cntfrq_hz <= 40000000ULL) return 100;  // 31.25 MHz (Jetson Orin Nano/NX/AGX)
    return 50;                                                  // >= 54 MHz (RPi 4/5, Graviton3/4, Grace, AmpereOne)
}

#if defined(__aarch64__)
inline uint64_t read_arm64_cntfrq() {
    uint64_t freq = 0;
    asm volatile("mrs %0, cntfrq_el0" : "=r"(freq));
    return freq;
}
#endif

// Parse available RAM in bytes from Linux /proc/meminfo text.
// Prefers MemAvailable (kernel estimate of allocatable RAM without swapping),
// falling back to MemFree + Buffers + Cached on older kernels.
inline uint64_t parse_meminfo_available_bytes(const std::string &meminfo_text) {
    uint64_t mem_avail_kb = 0;
    uint64_t mem_free_kb = 0;
    uint64_t buffers_kb = 0;
    uint64_t cached_kb = 0;
    bool have_avail = false;

    std::istringstream iss(meminfo_text);
    std::string line;
    while (std::getline(iss, line)) {
        std::istringstream ls(line);
        std::string key;
        uint64_t val = 0;
        if (!(ls >> key >> val)) continue;
        if (key == "MemAvailable:") {
            mem_avail_kb = val;
            have_avail = true;
        } else if (key == "MemFree:") {
            mem_free_kb = val;
        } else if (key == "Buffers:") {
            buffers_kb = val;
        } else if (key == "Cached:") {
            cached_kb = val;
        }
    }
    if (have_avail && mem_avail_kb > 0) return mem_avail_kb * 1024ULL;
    return (mem_free_kb + buffers_kb + cached_kb) * 1024ULL;
}

// Compute an automatic mapping size in bytes from available RAM (and optional
// free pre-allocated HugeTLB pool). Targets 75% of available memory so high PA
// bits, multi-rank splits, and asymmetric regions are covered without triggering
// swapping or OOM, rounded down to clean hugepage-friendly boundaries.
inline size_t compute_auto_mapping_size(uint64_t avail_bytes,
                                        uint64_t free_hugetlb_bytes = 0) {
    const uint64_t kMiB = 1024ULL * 1024ULL;
    const uint64_t kGiB = 1024ULL * kMiB;
    const uint64_t kMaxAuto = (sizeof(size_t) >= 8) ? (128ULL * kGiB) : (1ULL * kGiB);
    const uint64_t kFallback = 1ULL * kGiB;

    uint64_t ram_target = kFallback;
    if (avail_bytes > 0) {
        uint64_t raw = (avail_bytes / 4ULL) * 3ULL;
        if (raw > kMaxAuto) raw = kMaxAuto;

        uint64_t align = 2ULL * kMiB;
        if (raw >= 8ULL * kGiB) {
            align = 1ULL * kGiB;
        } else if (raw >= 1ULL * kGiB) {
            align = 256ULL * kMiB;
        } else if (raw >= 64ULL * kMiB) {
            align = 16ULL * kMiB;
        }
        ram_target = (raw / align) * align;

        if (ram_target < 16ULL * kMiB) {
            if (avail_bytes >= 32ULL * kMiB) {
                ram_target = 16ULL * kMiB;
            } else {
                ram_target = std::max<uint64_t>(4096ULL, (avail_bytes / 2ULL) & ~4095ULL);
            }
        }
    }

    uint64_t huge_target = std::min<uint64_t>(free_hugetlb_bytes, kMaxAuto);
    if (avail_bytes == 0 && huge_target > 0) return static_cast<size_t>(huge_target);
    return static_cast<size_t>(std::max<uint64_t>(ram_target, huge_target));
}

inline uint64_t read_system_available_bytes() {
    uint64_t avail = 0;
    {
        std::ifstream f("/proc/meminfo");
        if (f) {
            std::ostringstream oss;
            oss << f.rdbuf();
            avail = parse_meminfo_available_bytes(oss.str());
        }
    }
    if (avail == 0) {
        struct sysinfo si;
        if (sysinfo(&si) == 0) {
            avail = static_cast<uint64_t>(si.freeram) * static_cast<uint64_t>(si.mem_unit);
        }
    }
    // Clamp to cgroup v2 memory headroom if running inside a memory-limited cgroup.
    {
        std::ifstream fmax("/sys/fs/cgroup/memory.max");
        std::ifstream fcur("/sys/fs/cgroup/memory.current");
        std::string max_s;
        uint64_t cur_v = 0;
        if (fmax && fcur && (fmax >> max_s) && max_s != "max" && (fcur >> cur_v)) {
            char *end = nullptr;
            unsigned long long max_v = strtoull(max_s.c_str(), &end, 10);
            if (end && *end == '\0' && max_v > cur_v) {
                const uint64_t cg_avail = static_cast<uint64_t>(max_v) - cur_v;
                avail = (avail == 0) ? cg_avail : std::min<uint64_t>(avail, cg_avail);
            }
        }
    }
    return avail;
}

inline uint64_t read_free_hugetlb_bytes() {
    auto read_count = [](const char *path) -> uint64_t {
        std::ifstream f(path);
        uint64_t n = 0;
        return (f && (f >> n)) ? n : 0;
    };
    const uint64_t free_1g =
        read_count("/sys/kernel/mm/hugepages/hugepages-1048576kB/free_hugepages") * (1ULL << 30);
    const uint64_t free_2m =
        read_count("/sys/kernel/mm/hugepages/hugepages-2048kB/free_hugepages") * (2ULL << 20);
    return std::max<uint64_t>(free_1g, free_2m);
}

inline size_t auto_mapping_size_bytes() {
    return compute_auto_mapping_size(read_system_available_bytes(), read_free_hugetlb_bytes());
}

// Outlier-resistant right-to-left valley search for histograms (used on ARM64
// where gap search separates the same-bank conflict peak from lower clusters).
// Trims isolated extreme right-tail interrupt/refresh spikes (< tail_trim
// cumulative samples when total >= 32), then scans for the rightmost valley of
// >= min_gap empty bins (strictly 0 first, falling back to <= 1) and places
// the threshold at the valley midpoint so the left tail of the same-bank peak
// is never clipped.
inline int find_gap_threshold(const size_t *hist, int min_bin, int max_bin,
                              int min_gap = 5, size_t tail_trim = 3) {
    if (!hist || min_bin < 0 || max_bin <= min_bin || min_gap <= 0) return 0;

    size_t total = 0;
    for (int b = min_bin; b <= max_bin; ++b) total += hist[b];
    if (total < 2) return 0;

    int hi = max_bin;
    if (total >= 32 && tail_trim > 1) {
        size_t cum = 0;
        for (int b = max_bin; b >= min_bin; --b) {
            cum += hist[b];
            if (cum >= tail_trim) {
                hi = b;
                break;
            }
        }
    }

    const size_t min_above = (total >= 64) ? 4 : 2;
    for (size_t max_val = 0; max_val <= 1; ++max_val) {
        int b = hi;
        while (b >= min_bin) {
            if (hist[b] <= max_val) {
                const int gap_end = b;
                while (b >= min_bin && hist[b] <= max_val) --b;
                const int gap_start = b + 1;
                if (gap_end - gap_start + 1 >= min_gap) {
                    size_t above = 0;
                    for (int u = gap_end + 1; u <= max_bin; ++u) above += hist[u];
                    if (above >= min_above) {
                        return (gap_start + gap_end + 1) / 2;
                    }
                }
            } else {
                --b;
            }
        }
    }
    return 0;
}

struct BankProbeSample {
    size_t measured;
    size_t hits;
    BankProbeSample(size_t m = 0, size_t h = 0) : measured(m), hits(h) {}
};

struct BankCountEstimate {
    size_t estimated_banks = 0;
    double raw_estimate = 0.0;
    bool snapped = false;
    bool asymmetric = false;
    bool dropped_outlier = false;
    size_t used_samples = 0;
};

// Snap a raw bank-count estimate (1 / conflict_fraction) to a canonical DRAM
// bank count (2^k, 3*2^k, and 5*2^k only when allow_five is true for confirmed
// asymmetric/heterogeneous systems) when clearly within tolerance; otherwise
// round to the nearest multiple of 4 (or 2 for < 8).
inline size_t snap_bank_count(double est, bool *snapped_out = nullptr,
                              bool allow_five = false) {
    if (snapped_out) *snapped_out = false;
    if (!(est >= 1.5)) return 0;
    if (est > 1048576.0) est = 1048576.0;

    auto try_family = [&](size_t mult, size_t min_cand, double rel_tol, size_t &out) -> bool {
        size_t best_c = 0;
        double best_err = rel_tol + 1.0;
        for (size_t shift = 0; shift <= 20; ++shift) {
            if (mult > (1048576ULL >> shift)) break;
            const size_t cand = mult << shift;
            if (cand < min_cand || cand > 1048576) continue;
            const double err = std::fabs(est - double(cand)) / double(cand);
            if (err <= rel_tol && err < best_err) {
                best_err = err;
                best_c = cand;
            }
        }
        if (best_c > 0) {
            out = best_c;
            return true;
        }
        return false;
    };

    size_t snapped = 0;
    if (try_family(1, 2, 0.12, snapped) ||
        try_family(3, 12, 0.10, snapped) ||
        (allow_five && try_family(5, 20, 0.045, snapped))) {
        if (snapped_out) *snapped_out = true;
        return snapped;
    }

    const size_t step = (est >= 8.0) ? 4 : 2;
    size_t rounded = static_cast<size_t>(std::floor(est / double(step) + 0.5)) * step;
    if (rounded < 2) rounded = 2;
    if (rounded > 1048576) rounded = 1048576;
    return rounded;
}

// Aggregate independent fixed-N bank-conflict probes into a bank count estimate.
// - Uniform banks: uses pooled MLE (sum_m + 1) / (sum_h + 1).
// - Single-probe glitch: detected via leave-one-out Pearson chi-square test when
//   >= 5 probes are available, and excluded.
// - Asymmetric banks (different bank densities across channels/regions): uses
//   the unbiased harmonic-density mean E[(N+1)/(H+1)] = sum_b w_b * (1/w_b) = B.
inline BankCountEstimate estimate_banks_from_probes(const std::vector<BankProbeSample> &samples) {
    BankCountEstimate out;
    std::vector<BankProbeSample> valid;
    valid.reserve(samples.size());
    for (size_t i = 0; i < samples.size(); ++i) {
        if (samples[i].measured == 0 || samples[i].hits == 0) continue;
        if (samples[i].hits * 2 > samples[i].measured) continue; // requires B >= 2
        valid.push_back(samples[i]);
    }
    if (valid.empty()) return out;

    auto subset_stats = [&](int skip_idx, double &chi2_out, double &pooled_est_out,
                            double &mean_est_out, double &min_est_out, double &max_est_out) {
        size_t sum_m = 0, sum_h = 0, cnt = 0;
        double sum_b = 0.0;
        min_est_out = 1e30;
        max_est_out = 0.0;
        for (size_t i = 0; i < valid.size(); ++i) {
            if ((int)i == skip_idx) continue;
            sum_m += valid[i].measured;
            sum_h += valid[i].hits;
            const double bi = double(valid[i].measured + 1) / double(valid[i].hits + 1);
            sum_b += bi;
            if (bi < min_est_out) min_est_out = bi;
            if (bi > max_est_out) max_est_out = bi;
            ++cnt;
        }
        pooled_est_out = (sum_h > 0) ? (double(sum_m + 1) / double(sum_h + 1)) : 0.0;
        mean_est_out = (cnt > 0) ? (sum_b / double(cnt)) : 0.0;
        chi2_out = 0.0;
        if (cnt < 2 || sum_m == 0 || sum_h == 0 || sum_h >= sum_m) return;
        const double p_bar = double(sum_h) / double(sum_m);
        const double q_bar = 1.0 - p_bar;
        for (size_t i = 0; i < valid.size(); ++i) {
            if ((int)i == skip_idx) continue;
            const double exp_h = double(valid[i].measured) * p_bar;
            const double var_h = exp_h * q_bar;
            if (var_h > 0.0) {
                const double diff = double(valid[i].hits) - exp_h;
                chi2_out += (diff * diff) / var_h;
            }
        }
    };

    double chi2 = 0.0, pooled_est = 0.0, mean_est = 0.0, min_est = 0.0, max_est = 0.0;
    subset_stats(-1, chi2, pooled_est, mean_est, min_est, max_est);

    const size_t n = valid.size();
    const double het_thresh = (n >= 2) ? (3.5 * double(n - 1) + 4.0) : 0.0;
    bool heterogeneous = (n >= 2 && chi2 > het_thresh && min_est > 0.0 && (max_est / min_est) >= 1.45);

    if (heterogeneous && n >= 5) {
        // Check if a single outlier probe caused the high dispersion.
        int best_drop = -1;
        double best_chi2 = 1e30;
        double best_pooled = 0.0;
        for (size_t i = 0; i < n; ++i) {
            double c2 = 0.0, pe = 0.0, me = 0.0, mn = 0.0, mx = 0.0;
            subset_stats((int)i, c2, pe, me, mn, mx);
            if (c2 < best_chi2) {
                best_chi2 = c2;
                best_drop = (int)i;
                best_pooled = pe;
            }
        }
        const double clean_thresh = 2.2 * double(n - 2) + 3.0;
        if (best_drop >= 0 && best_chi2 <= clean_thresh) {
            // Only drop a high-hit-rate glitch (e.g. merged same-BG peak); never
            // discard a validated low-hit-rate probe from a minority rank/region.
            size_t rm = 0, rh = 0;
            for (size_t j = 0; j < n; ++j) {
                if ((int)j == best_drop) continue;
                rm += valid[j].measured;
                rh += valid[j].hits;
            }
            const double p_rest = (rm > 0) ? (double(rh) / double(rm)) : 0.0;
            const double p_drop = double(valid[best_drop].hits) / double(valid[best_drop].measured);
            if (p_rest > 0.0 && p_drop > 1.5 * p_rest) {
                out.raw_estimate = best_pooled;
                out.estimated_banks = snap_bank_count(out.raw_estimate, &out.snapped, false);
                out.asymmetric = false;
                out.dropped_outlier = true;
                out.used_samples = n - 1;
                return out;
            }
        }
    }

    if (heterogeneous) {
        out.asymmetric = true;
        out.raw_estimate = mean_est;
    } else {
        out.asymmetric = false;
        out.raw_estimate = pooled_est;
    }
    out.estimated_banks = snap_bank_count(out.raw_estimate, &out.snapped, out.asymmetric);
    out.used_samples = n;
    return out;
}

#endif
