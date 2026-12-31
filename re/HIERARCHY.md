# Automatic DRAM Memory Hierarchy Recovery in `drama++`

**Platforms Evaluated:**
- NVIDIA Jetson Orin Nano (8 GB, 128-bit LPDDR5, Cortex-A78AE, Linux 5.15.136-tegra)
- NVIDIA Jetson TX2 (8 GiB, 128-bit Dual-Rank LPDDR4, Cortex-A57)
- Apple M1 (8 GiB, 128-bit Single-Rank LPDDR4X-4266, Firestorm/Icestorm, Asahi Linux)
- Intel Core i7-5930K (Haswell-E, Quad-Channel DDR4-2133, 4×4 GiB 1R, Gigabyte X99-Gaming 5)
- Intel x86_64 Flex-Mode Asymmetric DDR4-2133 (3×16 GiB 2Rx8 = 48 GiB: Ch A 4R / 2 DIMMs + Ch B 2R / 1 DIMM)

**Scope:** End-to-end recovery of **Banks**, **Bank Groups**, **Ranks**, **Sub-Channels**, and **Memory Controllers / Channels** via software timing side-channels and GF(2) linear subspace decomposition.

---

## 1. Motivation & Problem Statement

Classical DRAMA-style reverse engineering recovers the set of physical-address XOR hash functions that partition physical memory into individual DRAM banks by exploiting **row-buffer conflicts** (`tRP + tRCD`). However, same-bank timing alone only determines an $`m`$-dimensional vector space $`V_{\text{bank}} \subseteq \mathbb{F}_2^n`$ (up to an arbitrary invertible linear transformation over $`\mathbb{F}_2`$). It cannot tell:

1. Which logical banks share a **bank group** (and therefore contend on `tCCD_L` / `tRRD_L` / `tWTR_L`).
2. Which bank groups share a **sub-channel** (e.g., an independent 16-bit LPDDR5 channel or 32-bit DDR5 sub-channel).
3. Which sub-channels share a **memory controller / channel** (and therefore contend on controller queues or sit at different NoC distances).

Furthermore, minimum-weight basis selection over $`V_{\text{bank}}`$ often picks **mixed** XOR masks (combinations of channel, bank-group, and bank-within-group bits that cancel shared address bits and appear shorter than pure bank-group or channel masks). As a result, the recovered bank functions do not directly expose the physical memory hierarchy.

This report documents the mathematical model, probing methodology, nested map representation, and empirical validation of full multi-level DRAM hierarchy recovery implemented in `drama++` ([measure.cpp](measure.cpp), [mapping_solver.h](mapping_solver.h), [bank_mapping.h](bank_mapping.h), [bank_id.cpp](bank_id.cpp)).

---

## 2. Algebraic Model: Nested GF(2) Subspaces

Within any uniform linear addressing region $`R`$ (after stripping optional non-power-of-two `interleave` and `selector` predicates), every physical address $`a`$ maps to an $`m`$-bit local bank code $`c(a) \in \mathbb{F}_2^m`$ defined by $`m`$ linearly independent XOR masks $`f_0, \dots, f_{m-1}`$ spanning $`V_{\text{bank}} \subseteq \mathbb{F}_2^{64}`$.

Because physical containment is strictly hierarchical—*same bank $`\implies`$ same bank group $`\implies`$ same sub-channel $`\implies`$ same channel*—the corresponding XOR-function spaces form a **flag of nested subspaces**:

$$
V_{\text{ch}} \subseteq V_{\text{subch}} \subseteq V_{\text{BG}} \subseteq V_{\text{bank}} \subseteq \mathbb{F}_2^{64}
$$

Dually, in the $`m`$-bit local bank-code coordinate space $`\mathbb{F}_2^m`$, two banks with codes $`c_a, c_b`$ belong to the same equivalence class at level $`\ell`$ if and only if their XOR difference $`d = c_a \oplus c_b`$ lies in a **kernel subspace** $`K_\ell \subseteq \mathbb{F}_2^m`$:

$$
\lbrace 0 \rbrace \subseteq K_{\text{BG}} \subseteq K_{\text{subch}} \subseteq K_{\text{ch}} \subseteq \mathbb{F}_2^m, \qquad V_\ell = K_\ell^\perp \text{ inside } V_{\text{bank}}
$$

This duality yields three decisive advantages:

1. **Search-space collapse:** Instead of searching over all 64 physical address bits, each upper tier is recovered strictly inside the already-verified $`m`$-bit bank-code space (or $`d_{\text{BG}}`$-bit bank-group space).
2. **$`\sqrt{N}`$ SNR amplification via XOR-difference pooling:** For any fixed nonzero XOR difference $`d \in \mathbb{F}_2^m \setminus \lbrace 0 \rbrace`$, there are $`2^{m-1}`$ independent bank pairs $`(a, b)`$ satisfying $`c_a \oplus c_b = d`$ (e.g., 64 pairs per diff for $`m=7`$, and 256 bank pairs per BG-diff for $`d_{\text{BG}}=5`$). Taking the median over all pairs with the same $`d`$ boosts SNR dramatically and suppresses isolated cache-set collisions or OS interrupts.
3. **Strong algebraic self-verification:** A valid power-of-two grouping of size $`k = 2^r`$ must form an **exact GF(2) linear subspace** ($`x, y \in K \implies x \oplus y \in K`$). For random noise, the probability that the top $`k - 1`$ noisy diffs close under XOR is tiny ($`\sim 0.8`$% for $`k=4`$, $`< 10^{-7}`$ for $`k=8`$), preventing false positives on platforms without bank groups or sub-channels.

---

## 3. End-to-End Recovery Pipeline

```mermaid
flowchart TD
    A["Phase 0: Same-Bank Recovery (drama::recover)"] --> B["Phase 1: Inter-Bank Pairwise Probing (probe_bank_groups)"]
    B --> C["Phase 2: Serialized Single-Address Probing (probe_bank_latencies_multi)"]
    C --> D["Level 1: Bank-Group Subspace V_BG (XOR-diff pooling over bank pairs)"]
    D --> E["Level 2: Sub-Channel Subspace V_subch (XOR-diff pooling over BG-pair medians)"]
    E --> F["Level 3: Channel / MC Subspace V_ch (Baseline-latency XOR diffs & coset separation)"]
    F --> G["Top-Down Minimal-Weight Nested Basis (bank -> BG -> subch -> ch)"]
    G --> H["Comment-Grouped map.txt & bank_id (-g / -H)"]
```

### 3.1 Phase 0: Same-Bank Set Collection & Linear/Region Recovery

`measure.cpp` samples virtual/physical address pairs (via `/proc/self/pagemap`), filters same-L1D-set pairs, clusters same-bank row conflicts using alternating uncached reads (`*f; *s; clflush(f); clflush(s)`), and solves for one or more verified `Region` objects (supporting flat GF(2) regions, physical range splits, multi-bit XOR `selector` regions, and non-power-of-two `interleave` channels) via `drama::recover()`.

### 3.2 Phase 1: Inter-Bank Pairwise Probing (`probe_bank_groups`)

Implemented in [measure.cpp](measure.cpp#L368-L532) and invoked automatically at the end of live `measure` runs (immediately after bank recovery while the memory mapping is still resident; disable with `-H`) or standalone via `-P <map_file>`:

1. **DVFS Warmup (250 ms):** Runs uncached reads for 250 ms (`CLOCK_MONOTONIC`) so CPU and DRAM/EMC frequency governors settle at steady state (without warmup on Jetson Orin Nano, initial measurements ran ~4× slower during clock ramp-up).
2. **Amplified Unscaled Timing (`getTimingUnscaled`):** Executes the back-to-back alternating uncached read loop ([measure.cpp](measure.cpp#L201-L227)) with `inner = max(num_reads_inner, min_inner)` and `outer = 2`, without dividing by `g_scale_factor`. On `x86_64` and $`\ge 54\text{ MHz}`$ AArch64 timers, `min_inner = 50`; on low-frequency AArch64 timers (`arm64_hierarchy_min_inner()` in [measure.h](measure.h)), `min_inner` scales up to `100` for $`\le 40\text{ MHz}`$ (e.g., 31.25 MHz Jetson Orin) and `110` for $`\le 25\text{ MHz}`$ (e.g., 19.2 MHz Tegra X1 / 24 MHz Apple M, staying away from integer LPDDR4 `tREFI` multiples) so ~3–4 ns/access sub-channel and same-channel deltas produce $`\ge 10`$ ticks consistently across both Stage A and Stage B. Because no barrier sits between `*f` and `*s`, the two misses arrive back-to-back at the memory controller and trigger bank-group (`tCCD_L` / `tRRD_L`) and sub-channel contention.
3. **Multi-Pair Minimum:** For each bank pair $`(a, b)`$, probes up to 3 distinct non-L1D-colliding address pairs (up to 20 pairs for small regions $`B \le 32`$, suppressing `tREFI` refresh boundaries and bimodal `DC CIVAC` phase flips) drawn across `sets[a]` $`\times`$ `sets[b]` and records the minimum latency, suppressing upward L2/L3 cache-set conflicts and OS jitter.
4. **Scalability:** Measures the full $`\binom{B}{2}`$ symmetric matrix per region for $`B \le 128`$ (~1.2 s for 128 banks on Orin Nano). For $`B > 128`$, Stage A probes 32 evenly spaced anchor banks against all $`B`$ banks ($`O(B)`$ pairs), and when Stage A recovers bank groups, Stage B follows up with a dense BG-representative pass (1–2 banks per BG across all cross-BG pairs) so Level-2 sub-channel probing has full SNR.

### 3.3 Phase 2: Serialized Single-Address Probing (`probe_bank_latencies_multi`)

Implemented in [measure.cpp](measure.cpp#L235-L264) and [measure.cpp](measure.cpp#L537-L589).

> **Why pairwise timings alone are insufficient for memory-controller latency separation:**  
> In un-fenced pairwise `T(a, b)` measurements, the two loads overlap in flight. When a fast controller is paired with a slow controller, the slower access masks the faster access's latency, compressing inter-controller latency gaps (e.g., shrinking Orin Nano's Ch0–Ch1 gap to ~2 ticks at `inner=50`, which can be lost to jitter across a 1 GB mapping).

To measure pure per-controller round-trip latency without overlap masking, `getSingleTimingUnscaled()` serializes each individual uncached read with a full memory barrier (`dsb sy` on AArch64, `mfence` on x86) at `inner = max(num_reads_inner, 200)` (`outer = 2`), taking the minimum across 3 temporally interleaved passes over distinct addresses per bank (so a transient OS interrupt or DVFS blip cannot corrupt multiple samples of a bank or consecutive banks in the same controller). Because each inner loop accesses a single address 200 times, its PTE remains hot in L1 DTLB across the loop. On multi-cluster / multi-CCD / multi-socket CPUs (when `-c` was not explicitly pinned), `discover_cluster_cpus(4)` probes one vantage core per distinct topology/LLC domain (with a 250 ms DVFS warmup per secondary cluster), producing a $`D`$-dimensional latency vector per bank so controllers equidistant from one cluster are separated by another. Total single-cluster overhead is only **~70 ms** for 128 banks while boosting Orin Nano's minimum inter-controller gap by **7.5×** (from 2 ticks to 15 ticks).

### 3.4 Phase 3 (`x86_64` Fallback): 3-Stage Bandwidth-Contention Probes

On desktop/server `x86_64` DDR4/DDR5 platforms with symmetric memory channels behind a single Home Agent and hashed L3 cache slices (ring/mesh CBoxes), single-core `clflush` probes fail for two structural reasons:
1. **L3 cache-slice routing noise:** `clflush` traverses the ring/mesh CBox hash; local vs. remote half-ring slices differ by ~40–50 cycles/read, burying DDR4's `tCCD_L - tCCD_S` (~1.9 ns) and hiding uniform single-Home-Agent channel latencies.
2. **Single-core MLP ceiling:** One core's ~10 LFBs at ~65 ns DRAM latency (~9.8 GB/s) cannot saturate either a single bank group (`tCCD_L`) or a DDR4 channel (17+ GB/s).

When the standard `clflush`/latency pass does not detect channels or bank groups on `x86_64` (and $`\ge 2`$ distinct physical cores are available, avoiding SMT siblings), `run_hierarchy_recovery()` runs a 3-stage dual-core bandwidth-contention fallback ([measure.cpp](measure.cpp)):

1. **Stage 1 — Non-Temporal Write Contention (`probe_x86_channels_nt`):** Two physical cores stream SSE2 non-temporal stores (`_mm_stream_si128` / `movntdq`) across 8 same-bank lines per bank (drawn from distinct 4 KB pages per pair to prevent 128B false sharing). Bypassing L1/L2/L3 eliminates L3-slice noise completely. On DDR4 (where per-channel write-drain caps below `tCCD_L`), same-channel pairs (`k >= 8` banks) saturate the IMC per-channel write-drain ceiling while cross-channel pairs run at full per-core write-combining speed, producing a pairwise channel matrix fed into `recover_region_hierarchy(..., &ch_timings)` (using per-bank 25th-percentile baselines so dual-channel 50%/50% splits stay centered in the cross-channel half). On fast DDR5 (where sub-channel bandwidth exceeds single-BG `tCCD_L`), `movntdq` instead saturates Bank Groups (`k <= 4`), so `run_hierarchy_recovery()` routes `nt_timings` to L1 BG recovery, runs a dense BG-representative `movntdq` pass (`probe_x86_nt_bg_dense`) for `> 128`-bank regions so L2 can separate sub-channels/channels, and skips Stage 2.
2. **Stage 2 — Bank-Group / Streaming-Read Detection (`probe_x86_bank_groups_read`):** Using the channels recovered in Stage 1 (or `region.interleave`, or all banks when `movntdq` does not saturate the channel as on mobile DDR3), `collect_bank_read_lines()` gathers ~512 KB of **PA-sorted** same-bank cache lines per bank via bulk `/proc/self/pagemap` reads (coalescing contiguous 4 KB pages in the same DRAM row). On large-page kernels (`> 4 KB`, e.g., RPi 5 16 KB pages where `bit 12` toggles banks at 4 KB boundaries), each OS page is assigned to at most one bank when `<= 4` banks share the page and each 4 KB sub-page contains a single bank; conversely, banks interleaved *within* a 4 KB page (bits `6..11`, e.g., Intel DDR3 channel bits `7,8,9` or DDR4 `BG0`) are kept on shared pages so both cores walk the same DRAM row in lockstep rather than suffering cross-row same-bank conflicts from the L2 streamer/adjacent-line prefetcher. For intra-channel bank pairs, the two cores pre-flush their lines with `_mm_clflush` + `mfence` *outside* the timed loop, synchronize on a spin barrier, and time a pure 4-way-unrolled streaming read burst. Reads bypass the IMC write-drain ceiling, hitting JEDEC `tCCD_L` on same-BG pairs vs. full channel read bandwidth on different-BG pairs independent of L3 cache size.
3. **Stage 3 — Half-Duplex Read-vs-Write Channel Fallback (`probe_x86_channels_rw`):** If a region still lacks channel separation after Stages 1–2 (and did not recover a single-channel multi-rank split, e.g. fast 1Rx8 DDR4-2600+ where single-bank `movntdq` and reads stay below channel peak), Core 0 times pre-flushed streaming reads on Bank A while Core 1 continuously drives distinct-line `movntdq` writes into Bank B (and symmetrically swapped). Half-duplex R↔W bus turnaround and IMC WPQ drain stalls elevate same-channel pairs cleanly above cross-channel pairs (probing cross-BG representatives when Bank Groups are already known).

### 3.5 Phase 3 (`aarch64` Fallback): Dual-Core Pre-Flushed Streaming-Read Probe

On symmetric single-rank multi-channel `aarch64` platforms—such as Apple M1 (8 GiB, 128-bit single-rank LPDDR4X-4266 behind a unified fabric/SLC)—there are neither bank groups (`tCCD_L`) nor cross-rank turnaround (`tRTRS`), and per-controller baseline latencies are symmetric across CPU clusters. Furthermore, AArch64 `stnp` is only a non-temporal hint (not guaranteed to bypass L1/L2/SLC caches, and hits L1 at ~18 GB/s on M1).

When the standard `DC CIVAC` and serialized-latency passes do not detect channels on `aarch64`, `run_hierarchy_recovery()` runs a 2-core pre-flushed streaming-read fallback (`Arm64DualCorePool` / `probe_arm64_bw_read()` in [measure.cpp](measure.cpp)):

1. **Performance-Core Selection (`discover_physical_cpus`):** Ranks online physical cores by `(cpu_capacity DESC, cpuinfo_max_freq DESC, cpu ASC)` within the same package, automatically selecting big/performance cores on big.LITTLE SoCs (e.g., Firestorm P-cores `cpu4, cpu5` on Apple M1 rather than Icestorm E-cores `cpu0, cpu1`).
2. **Pre-Flushed Synchronized Streaming Reads:** Collects up to 8,192 PA-sorted same-bank cache lines (~512 KB/bank) via `collect_bank_read_lines()`, pre-flushes them with `DC CIVAC` + `dsb sy` outside the timed region, synchronizes both cores on a spin barrier, and times a 4-way-unrolled streaming read burst terminated by `dsb sy`. Elapsed `cntvct_el0` ticks are normalized via `cntfrq_el0` to 3 GHz-equivalent cycles/line (`3.0e9 * ticks / (cntfrq * n)`), making detection thresholds invariant across AArch64 counter frequencies (19.2 MHz–1 GHz).
3. **Full-Bank Backfill (`collect_live_banks_from_mapping`):** On platforms without SMBIOS/SPD/EDAC (such as DeviceTree-booted Asahi Linux), a live `measure` run without `-s` falls back to measuring 16 sets while still recovering all 64 bank functions. Before invoking `run_hierarchy_recovery()`, `solve_mapping()` automatically samples all recovered banks from the still-resident mapping so hierarchy recovery always operates on the full bank set.

---

## 4. Multi-Level GF(2) Hierarchy Solver

All recovery logic lives in [mapping_solver.h](mapping_solver.h#L1632-L4397) and executes independently per `Region`.

### 4.1 Additive Baseline Normalization

On multi-controller SoCs and NUMA/mesh CPUs, per-controller baseline latency differences can rival or exceed the bank-group timing penalty (e.g., +15 ticks vs. +32 ticks on Orin Nano), causing global raw thresholding to fail. Under an additive baseline model $`T(a, b) = \mu + \alpha_a + \alpha_b + \beta(a, b)`$, subtracting each bank's cross-bank 25th-percentile baseline removes per-bank controller offsets while staying strictly inside the lower cross-channel half even on dual-channel (`C = 2`) systems where 50% of pairs share a channel:

$$
\Delta(a, b) = T(a, b) - (b_a + b_b - \text{gmed})
$$

where $`b_a = \text{p25}_{j \neq a} T(a, j)`$ (`vals[vals.size() / 4]`) and $`\text{gmed} = \text{median}_i(b_i)`$.

### 4.2 Level 1: Bank-Group Recovery (`recover_region_bank_groups`)

Implemented in [mapping_solver.h](mapping_solver.h#L3077-L3227) using the shared pairwise detector `detect_pairwise_subspace()` ([mapping_solver.h](mapping_solver.h#L1707-L1844)).

First, pool $`\Delta(a, b)`$ over all same-channel pairs $`(a, b)`$ by local bank-code XOR difference $`d = c_a \oplus c_b \in \mathbb{F}_2^m \setminus \lbrace 0 \rbrace`$, and compute $`S(d) = \text{median}(\Delta_d)`$. Sort observed diffs descending by $`S(d)`$ and evaluate candidate group sizes $`k = 2^r \in \lbrace 4, 8, 16 \rbrace`$ with $`2 \le r \le m - 1`$ (`min_kernel_dim = 2` excludes $`k = 2`$ at Level 1 because no JEDEC DRAM has 2 banks per bank group and $`k = 2`$ is trivially XOR-closed; `detect_pairwise_subspace()` still supports $`k = 2`$ with stricter $`4.0 \sigma_{\text{out}}`$, $`0.40`$ relative gap, and 85% pair separation when called with `min_kernel_dim = 1` at Level 2):

* **GF(2) Closure:** Verify $`K = \lbrace 0, d_0, \dots, d_{k-2} \rbrace`$ is closed under XOR, and define $`K^{\ast} = K \setminus \lbrace 0 \rbrace`$.
* **Statistical Separation:** Define $`\mu_{\text{in}} = \min_{d \in K^{\ast}} S(d)`$, $`\mu_{\text{out}} = \max_{d \notin K} S(d)`$, $`\text{med}_{\text{out}} = \text{median}_{d \notin K} S(d)`$, and $`\sigma_{\text{out}} = 1.4826 \cdot \text{MAD}_{\text{out}}`$. Every valid candidate must satisfy both separation criteria below:

$$
\mu_{\text{in}} - \text{med}_{\text{out}} \ge 1.0, \qquad \mu_{\text{in}} - \mu_{\text{out}} \ge \max(2.5 \sigma_{\text{out}}, 0.25 (\mu_{\text{in}} - \text{med}_{\text{out}}))
$$

* **Intra-Subspace Uniformity:** Require $`\mu_{\text{in}} - \text{med}_{\text{out}} \ge 0.55 (\max_{d \in K^{\ast}} S(d) - \text{med}_{\text{out}})`$ (bypassed only for an overwhelming dual-rank coset cliff with $`\ge 10\sigma_{\text{out}}`$, $`0.80`$ relative gap, and $`\ge 95\% / 90\%`$ pair separation when no smaller candidate matched). This guarantees that a strong bank-group tier (+32 ticks) cannot be merged with a weaker sub-channel tier (+4 ticks) into a spurious larger subspace.
* **Per-Pair Consistency:** At midpoint $`\tau = \frac{1}{2}(\mu_{\text{in}} + \mu_{\text{out}})`$, require at least 75% of individual in-group pairs above $`\tau`$ and at least 85% of out-of-group pairs below $`\tau`$. When $`k \ge 4`$ has an overwhelming median cliff ($`\mu_{\text{in}} - \mu_{\text{out}} \ge \max(2.0, 5\sigma_{\text{out}})`$ and $`\ge 50\%`$ of lift) with high out-group purity ($`f_{\text{out}} \ge 90\%`$), balanced separation $`\frac{1}{2}(f_{\text{in}} + f_{\text{out}}) \ge 82.5\%`$ with $`f_{\text{in}} \ge 65\%`$ is also accepted to avoid rejecting heteroscedastic true positives at the symmetric midpoint.

Finally, select the valid $`k`$ maximizing the gap $`\mu_{\text{in}} - \mu_{\text{out}}`$, and compute $`V_{\text{BG}} = K_{\text{BG}}^\perp`$ via `orthogonal_masks()` ([mapping_solver.h](mapping_solver.h#L2795-L2811)).

### 4.3 Level 2: Sub-Channel Recovery (`recover_region_hierarchy`)

Implemented in `run_l2_subchannel()` inside `recover_region_hierarchy()` ([mapping_solver.h](mapping_solver.h#L3265-L4367), [L3717-L3954](mapping_solver.h#L3717-L3954)). When bank groups are found ($`d_{\text{BG}} \ge 2`$):

1. Remove per-controller / per-bank cross-BG baselines while excluding same-BG pairs so the large `+32` tick BG penalty does not bias baselines: when channels are already known, restrict to same-MC cross-BG pairs and subtract each MC's **25th-percentile** cross-BG latency; when unscoped, estimate additive per-bank baselines via an **8-iteration damped 15%-trimmed-mean polish** across all cross-BG pairs.
2. Aggregate cross-BG normalized deltas to the **BG-pair level**: for each distinct BG pair $`(g_1, g_2)`$, compute the median across all $`k_{\text{BG}}^2`$ bank pairs between $`g_1`$ and $`g_2`$ (e.g., 16 bank pairs per BG pair, cutting per-pair noise by $`4\times`$).
3. Pool BG-pair medians by $`x = g_1 \oplus g_2 \in \mathbb{F}_2^{d_{\text{BG}}} \setminus \lbrace 0 \rbrace`$ and invoke `detect_pairwise_subspace()` (up to $`k = 32`$) to recover $`V_{\text{subch}} \subset V_{\text{BG}}`$ (falling back to `detect_dual_rank_coset()` or `detect_fast_subspace_rank()` when cross-rank turnaround dominates).

### 4.4 Level 3: Channel / Memory-Controller Recovery (`detect_baseline_channel_subspace_vec`)

Implemented in [mapping_solver.h](mapping_solver.h#L2856-L3068). Skipped when `interleave` already partitions channels without `has_channel`.

Choose the coarsest available unit space $`V_{\text{unit}}`$ (sub-channels if found, else ranks, else bank groups, else banks) of dimension $`p`$, and compute each unit's median latency vector $`L[u] \in \mathbb{R}^D`$ across the $`D \ge 1`$ probed CPU clusters from `bank_latency_vecs` (falling back to scalar `bank_latencies` or pairwise `bank_med` when multi-cluster latencies are unavailable). For every nonzero diff $`d \in \mathbb{F}_2^p \setminus \lbrace 0 \rbrace`$, compute the dual baseline-difference metric:

$$
D(d) = \text{median}_{u} \lVert L[u] - L[u \oplus d] \rVert_\infty
$$

Same-controller pairs satisfy $`D(d) \approx 0`$, whereas cross-controller pairs satisfy $`D(d) \gg 0`$. Rank diffs **ascending** by $`D(d)`$ and test kernel dimensions $`s \in [s_{\min}, p - 1]`$ (smallest $`s`$ = most channels $`C = 2^{p-s}`$ first, allowing $`s_{\min} = 0`$ only when a coarser pairwise tier already exists):

* **GF(2) Closure:** Verify $`K_{\text{ch}} = \lbrace 0, d_0, \dots, d_{2^s - 2} \rbrace`$ is closed under XOR.
* **Diff Separation:** Require $`D_{\text{out,min}} \ge 1.5`$ and $`D_{\text{out,min}} - D_{\text{in,max}} \ge \max(1.5, 1.5 D_{\text{in,max}})`$.
* **Coset Interval Separation:** Partition units into the $`C`$ cosets of $`K_{\text{ch}}`$ (trimming `max(1, size / 10)` tails on each axis when coset size $`\ge 6`$), let $`w_c`$ be the maximum within-coset latency spread on axis $`c`$, and require every pair of cosets to have strictly disjoint intervals ($`\text{edge\_gap} > 0`$) and median separation $`\ge \max(1.5, 1.5 w_c)`$ along at least one cluster axis (relaxed to $`\ge 80\%`$ of coset pairs disjoint—with every coset disjoint from at least half and $`D_{\text{out,min}} \ge \max(1.5, 3.0 D_{\text{in,max}})`$—when $`C \ge 8`$ to tolerate symmetric equidistant controller subsets).
* **Tier Promotion:** If $`s = 0`$ (every unit of the coarsest pairwise tier is its own distinct memory controller), promote that tier directly to `Channel / memory controller` and clear the redundant `subchannel` or `bank_group` label (re-running MC-scoped L2 if finer BG bits remain). Likewise, when no latency skew exists, a lone pairwise L2 parent tier—or any $`\ge 8`$-bank/group pairwise contention subspace without a coarser tier (since all JEDEC BG architectures use 4 banks/BG)—is promoted directly to `Channel / memory controller`.

### 4.5 Dual-Rank Affine-Coset & Rank Recovery

On dual-rank platforms where alternating cross-rank accesses incur a larger rank-to-rank turnaround penalty (`tRTRS` / ODT switching) than same-rank inter-bank accesses—such as paired-BL16 dual-rank LPDDR4 (e.g., Jetson TX2) or dual-rank DDR5 (e.g., Ryzen 9 9900X)—the top $`2^q`$ XOR diffs form an **affine coset** $`C = r \oplus K_{\text{rank}}`$ ($`0 \notin C`$) rather than a linear subspace containing $`0`$.

`detect_dual_rank_coset()` and `detect_rank_split_in_kernel()` ([mapping_solver.h](mapping_solver.h)) exploit this structure directly:

1. **Affine-coset closure:** Given the top $`k_{\text{rk}} = 2^q`$ ($`q \ge 2`$) diffs $`C`$ with representative $`r`$, translate by $`r`$ to obtain $`K_{\text{rank}} = \lbrace r \oplus x : x \in C \rbrace`$ and verify that $`K_{\text{rank}}`$ is closed under XOR.
2. **Simultaneous rank & parent recovery:** Whenever $`C`$ is an exact affine coset cleanly separated above the remaining diffs, $`K_{\text{rank}}`$ directly defines the **rank** subspace ($`V_{\text{rank}} = K_{\text{rank}}^\perp`$) and $`K_{\text{parent}} = K_{\text{rank}} \cup C`$ directly defines the enclosing **channel / sub-channel** subspace ($`V_{\text{parent}} = K_{\text{parent}}^\perp`$).
3. **L1 & L2 integration:** At L1 (when no bank-group subspace was found, e.g., LPDDR4/DDR3 without bank groups), `detect_dual_rank_coset()` recovers both `Rank-within-channel` and `Channel` (or `Rank` alone on single-channel 2R systems, with relaxed uniformity for large `k_rk >= 8` affine cosets that exhibit x86 L3-slice spread above a `>= 50%` cliff). At L2 (above bank groups, e.g., dual-rank DDR4/DDR5), `detect_rank_split_in_kernel()` splits an already-recovered dual-rank sub-channel/channel subspace into `BG-within-rank` and `Rank-within-subchannel` / `Rank-within-channel`.

### 4.6 Multi-Rank Fast-Complement Recovery (2R / 4R DDR4 & In-Page Prefetcher Aliasing)

On multi-rank DDR4/DDR5 channels (2 ranks = 32 banks/ch, or 4 ranks / 2 DIMMs = 64 banks/ch), Stage-2 dual-core streaming reads trigger **both** same-BG contention (`tCCD_L`) and cross-rank read turnaround (`tRTRS`) at nearly identical penalties (`~+8`–`+9` cycles/line). This breaks both single-tier elevated-diff detectors:
1. Same-BG diffs (`K_BG*`, 3 diffs) and cross-rank diffs (`16` diffs on 2R; `48` diffs = 3 cosets on 4R) sit at the same height, so neither the top 3 diffs nor the top 16 diffs form a clean isolated subspace or affine coset.
2. On 4-rank channels, only `12 / 63 = 19.0%` of pairs are fast (same-rank, different-BG), so a 25th-percentile per-bank baseline overshoots into the slow cross-rank plateau.
3. When a bank-group bit falls inside a 4 KiB OS page (e.g., Intel DDR4 `BG0 = 7 ^ 14` or `6 ^ 13`) and the two streaming cores are on different physical pages/rows, Intel's L2 spatial/adjacent-line prefetcher on Core 0 speculatively fetches the sibling bank `c ^ 0x01` inside Core 0's 4 KiB page, triggering same-bank row-buffer conflicts against Core 1 streaming `c ^ 0x01` and elevating that single diff by `+7`–`+9` cycles/line (mitigated both by sharing 4 KiB pages in `collect_bank_read_lines()` and by `in_page_diffs` accounting below).

`detect_fast_rank_bg_pair()` and `detect_fast_subspace_rank()` ([mapping_solver.h](mapping_solver.h)) solve all three effects algebraically in one pass:

1. **10th-percentile baseline & full 64-bank coverage:** `probe_x86_bank_groups_read()` probes all `sz * (sz - 1) / 2` intra-channel pairs up to `sz <= 64` (2,016 pairs for a 4R DDR4 / 2R DDR5 channel, using a coprime anchor stride for `sz > 64`), and the fast-complement path anchors each bank at its **10th percentile** (scoped to `ch_basis` when channels are already known) so 4-rank channels stay centered in the fast tier.
2. **Exact fast-complement GF(2) decomposition:** For `F = K_rank \ K_BG` (`n_fast = k_rk - 4` fastest diffs, with `k_rk ∈ {8, 16, 32}`), `span(F)` equals the exact rank kernel $`K_{\text{rank}}`$ of dimension $`r_{\text{rk}}`$, and its complement $`K_{\text{rank}} \setminus F`$ equals the exact 2D XOR-closed bank-group kernel $`K_{\text{BG}}`$ whose 3 nonzero diffs sit in the slow tier alongside all cross-rank diffs outside $`K_{\text{rank}}`$.
3. **In-page prefetcher-alias accounting:** Computing `in_page_diffs` directly from each `Region`'s functions and selectors over bits `6..11` (a 4 KiB page) allows `K_rank \ F_clean` to contain `{0} ∪ K_BG* ∪ A` with `A ⊆ in_page_diffs` whenever `K_BG*` is the **unique** XOR-closed triple in the complement, simultaneously recovering `Bank-within-BG`, `BG-within-rank`, and `Rank` (2R or 4R) with zero magic constants.
4. **L2 4-rank fallback & multi-channel slow-set triple:** When `tCCD_L` exceeds `tRTRS` enough for L1 bank-group recovery to succeed directly on a 4-rank channel, `detect_fast_subspace_rank()` checks the bottom `k_rk - 1` BG-diffs in L2 for an exact XOR-closed same-rank subspace cleanly below all `3 * k_rk` cross-rank BG-diffs. Conversely, on multi-channel multi-rank regions where channels are not yet separated, `detect_slow_rank_bg_ch_triple()` recovers $`K_{\text{BG}}`$, $`K_{\text{rank}}`$, and $`K_{\text{parent}}`$ simultaneously from the combined top slow set $`S = K_{\text{BG}}^* \cup (K_{\text{parent}} \setminus K_{\text{rank}})`$.

### 4.7 Top-Down Minimal-Weight Nested Basis & Map Format

Once the nested subspaces $`V_{\text{ch}} \subseteq V_{\text{subch}} \subseteq V_{\text{rank}} \subseteq V_{\text{BG}} \subseteq V_{\text{bank}}`$ are recovered, `extend_minimal_basis()` ([mapping_solver.h](mapping_solver.h)) builds a canonical basis **top-down** (coarsest to finest), picking the shortest-weight linearly independent masks at each tier, and concatenates them **lowest-to-highest**:

$$
\texttt{functions} = \left[\underbrace{b_0, \dots}_{\text{Bank}}, \quad \underbrace{g_0, \dots}_{\text{BG}}, \quad \underbrace{r_0, \dots}_{\text{Rank}}, \quad \underbrace{s_0, \dots}_{\text{Subch}}, \quad \underbrace{c_0, \dots}_{\text{Channel}}\right]
$$

This guarantees that every tier ID is a simple bit-shift of `bank_id` (contiguous blocks of bank IDs per bank group, rank, sub-channel, and channel):
* `bank_group_id = bank_id >> (m - bank_group_bits)`
* `rank_id       = bank_id >> (m - rank_bits)`
* `subchannel_id = bank_id >> (m - subchannel_bits)`
* `channel_id    = bank_id >> (m - channel_bits)`

In `map.txt` ([bank_mapping.h](bank_mapping.h)), tiers are serialized as plain XOR bit lines grouped by `#` section headers (e.g., `# Bank-within-BG`, `# BG-within-rank`, `# Rank-within-channel`, `# Subchannel-within-channel`, `# Channel / memory controller`). This keeps `map.txt` **100% backward-compatible** with legacy parsers that ignore `#` comments, while `read_map()` round-trips all hierarchy bit counts for `bank_id -g`, `bank_id -r`, and `bank_id -H` ([bank_id.cpp](bank_id.cpp)).

---

## 5. Empirical Evaluation on NVIDIA Jetson Orin Nano

### 5.1 Recovered 4-Level Hierarchy

On Jetson Orin Nano (8 GB, 128-bit LPDDR5), the full hierarchy probe (`probe_bank_groups` + `probe_bank_latencies_multi` + `recover_hierarchy`) completes in **1.31 s** after bank discovery and recovers all 4 tiers with 100% round-trip consistency across all 128 banks:

| Hierarchy Level | Count | Bits | Detection Method | Measured Signal |
| :--- | :---: | :---: | :--- | :--- |
| **Banks** | 128 | 7 | Row-buffer conflict | `+83.8` ticks (`inner=50`) |
| **Bank groups** | 32 | 5 | Pairwise XOR-diff (`tCCD_L`/`tRRD_L`) | `+29.5` to `+32.5` vs. diff-BG max `+4.5`–`+5.5` (`99.5–100%` pair sep; kernel `{0x35, 0x4a, 0x7f}`) |
| **Sub-channels** | 8 | 3 | BG-pair median XOR-diff | `+3.6` to `+4.1` vs. diff max `+0.75`–`+1.25` (exact 2D kernel `{0x7, 0xb, 0xc}`) |
| **Memory controllers** | 4 | 2 | Serialized single-address latency (`inner=200`) | `Ch0≈2430`, `Ch1≈2447`, `Ch2≈2490`, `Ch3≈2526` (`min_gap = 15`, `within_spread = 1.5–5`) |

Recovered nested `map.txt` (exact 7-line basis):

```text
# Bank-within-BG (2 bits)
11 17 19 25 27 28 31
9 12 22 23 24 31 33

# BG-within-subchannel (2 bits)
9 12 15 19 20 23 25 28 32
9 12 13 14 17 21 26 30 33

# Subchannel-within-channel (1 bit)
11 14 17 18 20 21 22 25 26 27 29

# Channel / memory controller (2 bits)
10 13 15 18 21 22 23 25 27 30 31
9 12 14 16 17 18 19 22 24 27 28 29 31
```

Under this basis, every bank group, sub-channel, and channel maps to contiguous ID ranges:
* `Channel 0` = Subchannels `[0, 1]` = BGs `[0..7]` = Banks `[0..31]`
* `BG 0` = Banks `[0, 1, 2, 3]`, `BG 1` = Banks `[4, 5, 6, 7]`, etc.

### 5.2 Confirming Independent 16-bit BL32 Sub-Channels vs. Paired 32-bit BL16 Dual-Rank

Two distinct hardware organizations could yield 128 banks / 8×16-bank units / 4 controllers: (i) **8 independent 16-bit LPDDR5 BL32 sub-channels (1 rank)**, or (ii) **4 lockstep paired 32-bit BL16 channels (2 ranks)** (as used in LPDDR4/4X platforms such as Jetson TX1, Raspberry Pi 4, and Raspberry Pi 5). Two direct hardware experiments confirm independent 16-bit BL32 sub-channels on Orin Nano:

1. **Measured Row Size = 2 KB (not 4 KB):** Probing all 256 cache lines of Bank 0 inside a 2 MB hugepage yields exactly **32 row hits** (`32 × 64 B = 2,048 B`, `slowest_hit = 631` ticks) and **224 row conflicts** (`fastest_conflict = 699` ticks). Per JEDEC JESD209-5, a single 16-bit LPDDR5 channel has a 2 KB row; a lockstep 32-bit pair would exhibit a 4 KB (64-line) row.
2. **6-Core Row-Hit Bandwidth Scaling = 1.91× Across Sibling Sub-Channels:**

| Target Sub-Channels (6 pinned threads, row-hit reads) | Aggregate Bandwidth | Scaling vs. 1 SC |
| :--- | :---: | :---: |
| `SC 0` alone (1 × 16-bit sub-channel) | **8.74 GB/s** | `1.00×` |
| `SC 0 + SC 1` (**same memory controller**) | **16.70 GB/s** | **`1.91×`** |
| `SC 0 + SC 2` (different memory controllers) | 15.21 GB/s | `1.74×` |
| `SC 0..3` / `SC 0..5` | 18.43 / 18.61 GB/s | `2.11–2.13×` *(CPU/flush ceiling)* |

Saturating `SC 0` alone matches a single 16-bit LPDDR5-4266 sub-channel's theoretical peak ($`4.266\text{ GT/s} \times 2\text{ B} = 8.53\text{ GB/s}`$, Orin Nano's 68 GB/s $`\div`$ 8), and splitting load across `SC 0` and `SC 1` on the same controller nearly doubles bandwidth to 16.70 GB/s—ruling out a shared 32-bit dual-rank bus.

### 5.3 Empirical Evaluation on Intel Core i7-5930K (Quad-Channel DDR4-2133)

On a Gigabyte X99-Gaming 5 with 4×4 GiB single-rank DDR4-2133 DIMMs (64 banks across 4 symmetric channels, 4 KB small pages), the 2-stage `x86_64` fallback recovers the exact 3-level nested hierarchy end-to-end:

| Hierarchy Level | Count | Bits | Detection Method | Measured Signal |
| :--- | :---: | :---: | :--- | :--- |
| **Banks** | 64 | 6 | Row-buffer conflict (`measure -s 64`) | 64 sets, 7,702 addresses |
| **Bank groups** | 16 | 4 | Stage 2 pre-flushed 2-thread streaming reads (480 intra-channel pairs) | `same-BG delta +3.9` vs. `diff-BG max -0.1` (`96.9%` pair sep) |
| **Channels** | 4 | 2 | Stage 1 2-thread `movntdq` writes (`64 × 64` pairs) | `min controller gap 13.0` vs. `within-controller spread 0.1` (`130:1`) |

Recovered nested `map.txt`:

```text
# Bank-within-BG (2 bits)
20 24
21 25

# BG-within-channel (2 bits)
6 22
19 23

# Channel / memory controller (2 bits)
7 12 14 16 18 20 22 24 26
8 13 15 17 19 21 23 25 27
```

Sub-channel detection (`L2`) cleanly rejects noise (`in=0.5`, `out_max=0.5`), producing zero false sub-channel tiers on DDR4.

### 5.4 Empirical Evaluation on NVIDIA Jetson TX2 (Dual-Rank 128-bit LPDDR4)

On NVIDIA Jetson TX2 (8 GiB, 4 × `K4F6E304HB-MGCJ` LPDDR4 packages = 128 physical banks operating as 64 logical banks across 4 × 32-bit lockstep channels × 2 ranks/channel × 8 banks/rank, 4 KiB effective row size), single-address baseline latencies are symmetric across all 4 channels (`1509–1511` ticks), and LPDDR4 has no bank groups. Probing all 64 banks (`sudo ./measure -P map.txt -g 5 -v 2`) exposes an exact 8-element cross-rank turnaround affine coset at L1 (`+24.0` to `+25.0` ticks) cleanly above same-rank same-channel pairs (`+9.5` to `+11.0` ticks) and cross-channel pairs (`<= +1.0` tick), recovering all 3 tiers automatically:

| Hierarchy Level | Count | Bits | Detection Method | Measured Signal |
| :--- | :---: | :---: | :--- | :--- |
| **Banks** | 64 | 6 | Row-buffer conflict | 64 sets, 0 mismatches |
| **Ranks** | 8 (`2/ch`) | 3 (`1` within ch) | L1 affine-coset (`tRTRS` turnaround) | Cross-rank coset `+24.0..+25.0` vs. same-rank max `+11.0` |
| **Channels** | 4 | 2 | L1 affine-coset union ($`K_{\text{rank}} \cup C`$) | `min gap 23.0` vs. cross-channel `out_max = +1.0` (`sigma = 0.0`) |

Recovered nested `map.txt`:

```text
# Bank-within-rank (3 bits)
10 11 17 19 21 23 27 28
10 16 17 18 19 25 26 29
11 12 13 14 15 22 26 27 30

# Rank-within-channel (1 bit)
31 32

# Channel / memory controller (2 bits)
11 13 18 19 21 22 24 25 27 28 30 31
10 13 14 17 18 20 21 23 24 26 27 29 30
```

*(Because TX2's 8 GiB RAM starts at `0x80000000`, `31 32` is algebraically $`1 \oplus \text{DA}[32]`$—the exact 4 GiB Rank-0 vs. Rank-1 split.)*

### 5.5 Empirical Evaluation on Apple M1 (Single-Rank 128-bit LPDDR4X-4266)

On Apple M1 (8 GiB, 128-bit single-rank LPDDR4X-4266, 8 independent 16-bit channels × 8 banks/channel = 64 banks, 2 KiB effective row size, Asahi Linux 16 KiB pages), single-core `DC CIVAC` pairwise timing is completely flat (`out_med = +1.0`, top diffs `+2.0`–`+3.0` ticks at 24 MHz) and 2-cluster serialized single-address latencies (`cpu0` Icestorm + `cpu4` Firestorm) are symmetric across controllers (`smallest D(d) = 8.0` ticks out of an 18–22 tick span). The AArch64 dual-core pre-flushed streaming-read fallback automatically selects Firestorm P-cores `CPUs 4,5` and saturates each 16-bit LPDDR4X-4266 channel (~8.53 GB/s peak), cleanly separating all 8 channels with zero false bank groups or ranks:

| Hierarchy Level | Count | Bits | Detection Method | Measured Signal |
| :--- | :---: | :---: | :--- | :--- |
| **Banks** | 64 | 6 | Row-buffer conflict | 64 banks, 2 KiB effective row size |
| **Channels** | 8 | 3 | AArch64 2-core pre-flushed streaming reads (`CPUs 4,5`) | `min controller gap 6.0` vs. `within-controller spread 1.1` (`5.5:1`) |

Recovered nested `map.txt`:

```text
# Bank-within-channel (3 bits)
11 13 14 15 16 32
7 12 14 16 18 24 27 29
9 10 18 19 22 25 27 28 30

# Channel / memory controller (3 bits)
10 11 14 16 17 19 22 24 26 27 29 31
7 9 10 11 17 18 21 24 26 27 30 32
9 12 13 15 18 20 21 23 25 28 30 32
```

*(Algebraic confirmation: all 3 pure channel masks have weight 12—heavier than the mixed bank-plus-channel masks of weight 6–9 chosen by unguided minimal-weight basis selection—and the 1st and 3rd channel masks form a completely disjoint 12+12 partition of physical address bits `9..32`, whose XOR is all 24 consecutive bits `9..32`.)*

### 5.6 Empirical Evaluation on Asymmetric Flex-Mode DDR4-2133 (3×16 GiB 2Rx8, 4R + 2R)

On an Intel desktop system populated with **3 × 16 GiB 2Rx8 DDR4-2133** DIMMs (48 GiB total: Channel A with 2×16 GiB = 4 ranks / 64 banks; Channel B with 1×16 GiB = 2 ranks / 32 banks), Intel Flex Mode splits physical memory at `bit 35` into a 32 GiB dual-channel interleaved zone (`selector 0 35`, channel hash `8 9 12 13 18 19`) and a 16 GiB single-channel zone on Channel A (`selector 1 35`). `unify_aliased_regions()` automatically attaches `alias 0` to Region 2, unifying the 3 regions into **96 global bank IDs (`0..95`), 24 BGs (`0..23`), and 6 Ranks (`0..5`)** while skipping redundant pairwise probing on Region 2.

In Stage-2 streaming reads (`sudo ./measure -f map.txt`), same-BG `tCCD_L` (`+8.6` to `+9.0` cycles/line), cross-rank `tRTRS` (`+7.8` to `+8.2` cycles/line), and the L2-prefetcher-aliased in-page `BG0` diff `0x01` (`7 14` in Regions 0/1; `6 13` in Region 2) all sit in the slow tier above the 11 clean same-rank diff-BG diffs. `detect_fast_rank_bg_pair()` recovers all 3 nested tiers with **100.0% pair separation** and zero false channel splits:

| Region | Geometry | Bank-within-BG | BG-within-rank | Rank | Measured Signal |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Region 0** (Ch A, interleaved) | 4R × 4 BG × 4 bk (64) | `17 22`, `19 24` | `7 14`, `15 20` | `16 21`, `18 23` | BG `+9.0` vs `+0.1` (**100.0%**); Rank `+8.2` vs `+0.1` |
| **Region 1** (Ch B, interleaved) | 2R × 4 BG × 4 bk (32) | `17 21`, `18 22` | `7 14`, `15 19` | `16 20` | BG `+8.6` vs `+0.4` (**100.0%**); Rank `+7.8` vs `+0.4` |
| **Region 2** (Ch A, Flex 1-ch, `alias 0`) | 4R × 4 BG × 4 bk (aliased to R0) | `16 21`, `18 23` | `6 13`, `14 19` | `15 20`, `17 22` | Unified with Region 0 via `alias 0` (exact 1-bit shift) |

*(Region 2's recovered `Bank-within-BG`, `BG-within-rank`, and `Rank` masks are the exact 1-bit downward shift of Region 0's masks, matching Intel's single-channel vs. dual-channel IMC bit assignment across all three tiers.)*

---

## 6. Cross-Platform Behavior & Limitations

| Architecture | Expected `drama++` Recovery Behavior |
| :--- | :--- |
| **LPDDR5 BL32 (Orin Nano / NX / AGX)** | Full 4-level hierarchy: `Bank-within-BG`, `BG-within-subchannel`, `Subchannel-within-channel`, `Channel / memory controller`. |
| **DDR5 (Dual-channel, dual 32-bit sub-ch/DIMM)** | Full 4- or 5-level hierarchy (`Bank-within-BG`, `BG-within-rank`, `Rank-within-subchannel` when dual-rank turnaround separates ranks, `Subchannel-within-channel`, `Channel / memory controller`). |
| **DDR4 (Symmetric or asymmetric 1R / 2R / 4R, `x86_64`)** | Full 3- or 4-level hierarchy (`Bank-within-BG`, `BG-within-rank` / `BG-within-channel`, `Rank` / `Rank-within-channel` on 2R and 4R/2-DIMM channels via fast-complement recovery, and `Channel / memory controller` when channels share a region). |
| **Independent-16b LPDDR4X, single-rank (Apple M1)** | Full 2-level hierarchy: `Bank-within-channel` (3 bits) and `Channel / memory controller` (3 bits, 8 × 16-bit channels) via the AArch64 dual-core pre-flushed streaming-read fallback. |
| **Paired-BL16 LPDDR4/4X, single MC (RPi 4 / 5)** | Logical banks (plus `Rank` on dual-rank systems with measurable `tRTRS`); single-rank cleanly emits standard flat map. |
| **Paired-BL16 LPDDR4/4X, multi-channel (Jetson TX2)** | Full 3-level hierarchy: `Bank-within-rank`, `Rank-within-channel`, `Channel / memory controller` via L1 dual-rank affine-coset recovery (or `Channel / memory controller` via tier promotion on single-rank multi-MC). |

### Known Limitations & Future Extensions
1. **Low-MLP Symmetric Single-Rank ARM64 SoCs:** While high-MLP performance cores (such as Apple M1 Firestorm) easily saturate a single 16-bit LPDDR4X channel with 2 cores via `probe_arm64_bw_read()`, older low-MLP cores with tight shared-L2/ACE bandwidth ceilings (e.g., Cortex-A57) may require >2 cores to saturate wider 32-bit/64-bit symmetric channels when single-core latency is completely flat.
2. **Rank Selection When Cross-Rank Turnaround Is Masked:** On platforms where read-only cross-rank `tRTRS` is too small to separate from same-rank pairs, separating ranks requires write-to-read turnaround (`tWTR`/`tRTW`) or `tFAW` probes.
3. **Hypothetical 4-Bank/Channel vs. 4-Bank/BG Ambiguity:** For symmetric single-rank LPDDR4/DDR3 with 8+ banks/channel, `recover_region_hierarchy()` automatically promotes any $`\ge 8`$-bank/group pairwise contention subspace without a coarser tier directly to `Channel` (since all JEDEC BG architectures use 4 banks/BG). On a hypothetical non-JEDEC architecture with only 4 banks per channel and no controller latency skew, a single pairwise timing probe would still require a bandwidth-contention pass or `tFAW` probe to distinguish 4-bank channels from 4-bank bank groups.

---

## 7. Verification Suite

Unit and CLI regression coverage in [tests/test_mapping.cpp](tests/test_mapping.cpp) and [tests/test_cli.py](tests/test_cli.py) (`make test`) validates:
* Full 4-level Orin Nano / AGX Orin recovery (128 / 256 banks $`\to`$ BGs $`\to`$ sub-channels $`\to`$ MCs) under controller skew, multi-cluster latency vectors, and noise.
* Full 5-level dual-rank DDR5 recovery (Ryzen 9 9900X 256-bank model: `64 BGs` $`\to`$ `8 Ranks` $`\to`$ `4 Sub-channels` $`\to`$ `2 Channels`, both with 2-CCD latency skew and single-CCD symmetric).
* Full 3-level dual-rank LPDDR4 recovery (Jetson TX2 64-bank model: `8 banks/rank` $`\to`$ `2 ranks/channel` (`31 32`) $`\to`$ `4 Channels` under symmetric latencies and bimodal `DC CIVAC` phase noise) plus single-channel 2R recovery (`Rank` + `Bank-within-rank`).
* Full 2-level single-rank 128-bit LPDDR4X recovery (Apple M1 64-bank model: `8 banks/channel` $`\to`$ `8 Channels` via pairwise bandwidth contention under flat single-core timings and symmetric 2-cluster latencies).
* Non-power-of-two 3-channel interleaved DDR4/5 bank-group & sub-channel recovery.
* Symmetric `x86_64` DDR4 pairwise bandwidth hierarchy recovery (quad-, dual-, and single-channel, including 2R 4-level `Bank-within-BG` $`\to`$ `BG-within-rank` $`\to`$ `Rank-within-channel` $`\to`$ `Channel`) and DDR3 1R/2R channel promotion.
* Asymmetric Flex-Mode 3×16 GiB 2Rx8 DDR4 recovery (4R + 2R + 4R regions with equal `tCCD_L`/`tRTRS`, in-page L2 prefetcher aliasing on `BG0`, wide L3-slice `clflush` cosets, and L2 4-rank separation).
* Negative tests: pure noise and random outlier spikes produce zero false hierarchy detections.
* Map serialization round-trips (flat, sectioned, comment-grouped hierarchy including `# Rank`, legacy `bank_group` keyword, malformed rejection) and `bank_id -g` / `bank_id -r` / `bank_id -H` CLI outputs.
