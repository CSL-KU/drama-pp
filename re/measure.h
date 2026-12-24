#ifndef _TIMING_H_
#define _TIMING_H_

#include <stdint.h>
#include <unistd.h>
#include <assert.h>
#include <algorithm>
#include <cmath>
#include <map>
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

#if defined(__aarch64__)
inline uint64_t read_arm64_cntfrq() {
    uint64_t freq = 0;
    asm volatile("mrs %0, cntfrq_el0" : "=r"(freq));
    return freq;
}
#endif

#endif
