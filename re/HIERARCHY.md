# Automatic DRAM Memory Hierarchy Recovery in `drama++`

**Platforms Evaluated:**
- NVIDIA Jetson Orin Nano (8 GB, 128-bit LPDDR5, Cortex-A78AE, Linux 5.15.136-tegra)
- Intel Core i7-5930K (Haswell-E, Quad-Channel DDR4-2133, 4×4 GiB 1R, Gigabyte X99-Gaming 5)

**Scope:** End-to-end recovery of **Banks**, **Bank Groups**, **Sub-Channels**, and **Memory Controllers / Channels** via software timing side-channels and GF(2) linear subspace decomposition.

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

Implemented in [measure.cpp](measure.cpp#L368-L503) and invoked automatically at the end of live `measure` runs (immediately after bank recovery while the memory mapping is still resident; disable with `-H`) or standalone via `-P <map_file>`:

1. **DVFS Warmup (250 ms):** Runs uncached reads for 250 ms (`CLOCK_MONOTONIC`) so CPU and DRAM/EMC frequency governors settle at steady state (without warmup on Jetson Orin Nano, initial measurements ran ~4× slower during clock ramp-up).
2. **Amplified Unscaled Timing (`getTimingUnscaled`):** Executes the back-to-back alternating uncached read loop ([measure.cpp](measure.cpp#L201-L227)) with `inner = max(num_reads_inner, 50)` and `outer = 2`, without dividing by `g_scale_factor`. Because no barrier sits between `*f` and `*s`, the two misses arrive back-to-back at the memory controller and trigger bank-group (`tCCD_L` / `tRRD_L`) and sub-channel contention.
3. **Multi-Pair Minimum:** For each bank pair $`(a, b)`$, probes up to 3 distinct non-L1D-colliding address pairs drawn across `sets[a]` $`\times`$ `sets[b]` and records the minimum latency, suppressing upward L2/L3 cache-set conflicts and OS jitter.
4. **Scalability:** Measures the full $`\binom{B}{2}`$ symmetric matrix for $`B \le 128`$ (~1.2 s for 128 banks on Orin Nano). For $`B > 128`$, probes 32 evenly spaced anchor banks against all $`B`$ banks ($`O(B)`$ pairs).

### 3.3 Phase 2: Serialized Single-Address Probing (`probe_bank_latencies_multi`)

Implemented in [measure.cpp](measure.cpp#L235-L264) and [measure.cpp](measure.cpp#L508-L560).

> **Why pairwise timings alone are insufficient for memory-controller latency separation:**  
> In un-fenced pairwise `T(a, b)` measurements, the two loads overlap in flight. When a fast controller is paired with a slow controller, the slower access masks the faster access's latency, compressing inter-controller latency gaps (e.g., shrinking Orin Nano's Ch0–Ch1 gap to ~2 ticks at `inner=50`, which can be lost to jitter across a 1 GB mapping).

To measure pure per-controller round-trip latency without overlap masking, `getSingleTimingUnscaled()` serializes each individual uncached read with a full memory barrier (`dsb sy` on AArch64, `mfence` on x86) at `inner = max(num_reads_inner, 200)` (`outer = 2`), taking the median over 3 addresses per bank. Because each inner loop accesses a single address 200 times, its PTE remains hot in L1 DTLB across the loop. Total overhead is only **~70 ms** for 128 banks while boosting Orin Nano's minimum inter-controller gap by **7.5×** (from 2 ticks to 15 ticks).

### 3.4 Phase 3 (`x86_64` Fallback): 2-Stage Bandwidth-Contention Probes

On desktop/server `x86_64` DDR4/DDR5 platforms with symmetric memory channels behind a single Home Agent and hashed L3 cache slices (ring/mesh CBoxes), single-core `clflush` probes fail for two structural reasons:
1. **L3 cache-slice routing noise:** `clflush` traverses the ring/mesh CBox hash; local vs. remote half-ring slices differ by ~40–50 cycles/read, burying DDR4's `tCCD_L - tCCD_S` (~1.9 ns) and hiding uniform single-Home-Agent channel latencies.
2. **Single-core MLP ceiling:** One core's ~10 LFBs at ~65 ns DRAM latency (~9.8 GB/s) cannot saturate either a single bank group (`tCCD_L`) or a DDR4 channel (17+ GB/s).

When the standard `clflush`/latency pass does not detect channels or bank groups on `x86_64` (and $`\ge 2`$ distinct physical cores are available, avoiding SMT siblings), `run_hierarchy_recovery()` runs a 2-stage dual-core bandwidth-contention fallback ([measure.cpp](measure.cpp)):

1. **Stage 1 — Channel Detection (`probe_x86_channels_nt`):** Two physical cores stream SSE2 non-temporal stores (`_mm_stream_si128` / `movntdq`) across 8 same-bank lines per bank (drawn from distinct 4 KB pages per pair to prevent 128B false sharing). Bypassing L1/L2/L3 eliminates L3-slice noise completely; same-channel pairs saturate the IMC per-channel write-drain ceiling while cross-channel pairs run at full per-core write-combining speed, producing a sharp pairwise channel matrix fed into `recover_region_hierarchy(..., &ch_timings)` (using per-bank 25th-percentile baselines so dual-channel 50%/50% splits stay centered in the cross-channel half).
2. **Stage 2 — Bank-Group Detection (`probe_x86_bank_groups_read`):** Using the channels recovered in Stage 1 (or `region.interleave`), `collect_bank_read_lines()` gathers ~512 KB of **PA-sorted** same-bank cache lines per bank via bulk `/proc/self/pagemap` reads (coalescing contiguous 4 KB pages in the same DRAM row). For intra-channel bank pairs only, the two cores pre-flush their lines with `_mm_clflush` + `mfence` *outside* the timed loop, synchronize on a spin barrier, and time a pure 4-way-unrolled streaming read burst. Reads bypass the IMC write-drain ceiling, hitting JEDEC `tCCD_L` on same-BG pairs vs. full channel read bandwidth on different-BG pairs independent of L3 cache size.

---

## 4. Multi-Level GF(2) Hierarchy Solver

All recovery logic lives in [mapping_solver.h](mapping_solver.h#L1646-L2981) and executes independently per `Region`.

### 4.1 Additive Baseline Normalization

On multi-controller SoCs and NUMA/mesh CPUs, per-controller baseline latency differences can rival or exceed the bank-group timing penalty (e.g., +15 ticks vs. +32 ticks on Orin Nano), causing global raw thresholding to fail. Under an additive baseline model $`T(a, b) = \mu + \alpha_a + \alpha_b + \beta(a, b)`$, subtracting each bank's cross-bank median removes 100% of per-bank controller offsets:

$$
\Delta(a, b) = T(a, b) - (\text{med}_a + \text{med}_b - \text{gmed})
$$

where $`\text{med}_a = \text{median}_{j \neq a} T(a, j)`$ and $`\text{gmed} = \text{median}_i(\text{med}_i)`$.

### 4.2 Level 1: Bank-Group Recovery (`recover_region_bank_groups`)

Implemented in [mapping_solver.h](mapping_solver.h#L2128-L2274) using the shared pairwise detector `detect_pairwise_subspace()` ([mapping_solver.h](mapping_solver.h#L1706-L1842)).

First, pool $`\Delta(a, b)`$ over all same-channel pairs $`(a, b)`$ by local bank-code XOR difference $`d = c_a \oplus c_b \in \mathbb{F}_2^m \setminus \lbrace 0 \rbrace`$, and compute $`S(d) = \text{median}(\Delta_d)`$. Sort observed diffs descending by $`S(d)`$ and evaluate candidate group sizes $`k = 2^r \in \lbrace 2, 4, 8, 16 \rbrace`$ with $`r \le m - 1`$:

* **GF(2) Closure:** Verify $`K = \lbrace 0, d_0, \dots, d_{k-2} \rbrace`$ is closed under XOR, and define $`K^{\ast} = K \setminus \lbrace 0 \rbrace`$.
* **Statistical Separation:** Define $`\mu_{\text{in}} = \min_{d \in K^{\ast}} S(d)`$, $`\mu_{\text{out}} = \max_{d \notin K} S(d)`$, $`\text{med}_{\text{out}} = \text{median}_{d \notin K} S(d)`$, and $`\sigma_{\text{out}} = 1.4826 \cdot \text{MAD}_{\text{out}}`$. Every valid candidate must satisfy both separation criteria below (with stricter $`4.0 \sigma_{\text{out}}`$ and $`0.40`$ relative gap for $`k = 2`$, which is trivially XOR-closed):

$$
\mu_{\text{in}} - \text{med}_{\text{out}} \ge 1.0, \qquad \mu_{\text{in}} - \mu_{\text{out}} \ge \max(2.5 \sigma_{\text{out}}, 0.25 (\mu_{\text{in}} - \text{med}_{\text{out}}))
$$

* **Intra-Subspace Uniformity:** Require $`\mu_{\text{in}} - \text{med}_{\text{out}} \ge 0.55 (\max_{d \in K^{\ast}} S(d) - \text{med}_{\text{out}})`$. This guarantees that a strong bank-group tier (+32 ticks) cannot be merged with a weaker sub-channel tier (+4 ticks) into a spurious larger subspace.
* **Per-Pair Consistency:** At midpoint $`\tau = \frac{1}{2}(\mu_{\text{in}} + \mu_{\text{out}})`$, require at least 75% (85% for $`k = 2`$) of individual in-group pairs above $`\tau`$ and at least 85% of out-of-group pairs below $`\tau`$.

Finally, select the valid $`k`$ maximizing the gap $`\mu_{\text{in}} - \mu_{\text{out}}`$, and compute $`V_{\text{BG}} = K_{\text{BG}}^\perp`$ via `orthogonal_masks()` ([mapping_solver.h](mapping_solver.h#L1846-L1862)).

### 4.3 Level 2: Sub-Channel Recovery (`recover_region_hierarchy`)

Implemented in [mapping_solver.h](mapping_solver.h#L2635-L2855). When bank groups are found ($`d_{\text{BG}} \ge 2`$):

1. Recompute per-bank baseline medians excluding same-BG pairs so the large `+32` tick BG penalty does not bias baselines.
2. Aggregate cross-BG normalized deltas to the **BG-pair level**: for each distinct BG pair $`(g_1, g_2)`$, compute the median across all $`k_{\text{BG}}^2`$ bank pairs between $`g_1`$ and $`g_2`$ (e.g., 16 bank pairs per BG pair, cutting per-pair noise by $`4\times`$).
3. Pool BG-pair medians by $`x = g_1 \oplus g_2 \in \mathbb{F}_2^{d_{\text{BG}}} \setminus \lbrace 0 \rbrace`$ and invoke `detect_pairwise_subspace()` to recover $`V_{\text{subch}} \subset V_{\text{BG}}`$.

### 4.4 Level 3: Channel / Memory-Controller Recovery (`detect_baseline_channel_subspace`)

Implemented in [mapping_solver.h](mapping_solver.h#L1907-L2119). Skipped when `interleave` already partitions channels without `has_channel`.

Choose the coarsest available unit space $`V_{\text{unit}}`$ (sub-channels if found, else bank groups, else banks) of dimension $`p`$, and compute each unit's median latency $`L[u]`$ from `bank_latencies` (falling back to pairwise `bank_med` when single-address latencies are unavailable). For every nonzero diff $`d \in \mathbb{F}_2^p \setminus \lbrace 0 \rbrace`$, compute the dual baseline-difference metric:

$$
D(d) = \text{median}_{u} \lvert L[u] - L[u \oplus d] \rvert
$$

Same-controller pairs satisfy $`D(d) \approx 0`$, whereas cross-controller pairs satisfy $`D(d) \gg 0`$. Rank diffs **ascending** by $`D(d)`$ and test kernel dimensions $`s \in [s_{\min}, p - 1]`$ (smallest $`s`$ = most channels $`C = 2^{p-s}`$ first, allowing $`s_{\min} = 0`$ only when a coarser pairwise tier already exists):

* **GF(2) Closure:** Verify $`K_{\text{ch}} = \lbrace 0, d_0, \dots, d_{2^s - 2} \rbrace`$ is closed under XOR.
* **Diff Separation:** Require $`D_{\text{out,min}} \ge 1.5`$ and $`D_{\text{out,min}} - D_{\text{in,max}} \ge \max(1.5, 1.5 D_{\text{in,max}})`$.
* **Coset Interval Separation:** Partition units into the $`C`$ cosets of $`K_{\text{ch}}`$ (trimming 10% tails when coset size $`\ge 8`$), let $`w_{\max}`$ be the maximum within-coset latency spread, sort cosets by median latency, and require strictly disjoint intervals ($`\text{hi}_{i-1} < \text{lo}_i`$) and median separation $`\ge \max(1.5, 1.5 w_{\max})`$.
* **Tier Promotion:** If $`s = 0`$ (every unit of the coarsest pairwise tier is its own distinct memory controller), promote that tier directly to `Channel / memory controller` and clear the redundant `subchannel` or `bank_group` label. This cleanly handles multi-controller LPDDR4 platforms without bank groups (e.g., Jetson TX2).

### 4.5 Top-Down Minimal-Weight Nested Basis & Map Format

Once the nested subspaces $`V_{\text{ch}} \subseteq V_{\text{subch}} \subseteq V_{\text{BG}} \subseteq V_{\text{bank}}`$ are recovered, `extend_minimal_basis()` ([mapping_solver.h](mapping_solver.h#L1866-L1890)) builds a canonical basis **top-down** (coarsest to finest), picking the shortest-weight linearly independent masks at each tier, and concatenates them **lowest-to-highest**:

$$
\texttt{functions} = \left[\underbrace{b_0, \dots}_{\text{Bank-within-BG}}, \quad \underbrace{g_0, \dots}_{\text{BG-within-subch}}, \quad \underbrace{s_0, \dots}_{\text{Subch-within-ch}}, \quad \underbrace{c_0, \dots}_{\text{Channel}}\right]
$$

This guarantees that every tier ID is a simple bit-shift of `bank_id` (contiguous blocks of bank IDs per bank group, sub-channel, and channel):
* `bank_group_id = bank_id >> (m - bank_group_bits)`
* `subchannel_id = bank_id >> (m - subchannel_bits)`
* `channel_id    = bank_id >> (m - channel_bits)`

In `map.txt` ([bank_mapping.h](bank_mapping.h#L242-L501)), tiers are serialized as plain XOR bit lines grouped by `#` section headers (`# Bank-within-BG`, `# BG-within-subchannel`, `# Subchannel-within-channel`, `# Channel / memory controller`). This keeps `map.txt` **100% backward-compatible** with legacy parsers that ignore `#` comments, while `read_map()` round-trips all hierarchy bit counts for `bank_id -g` and `bank_id -H` ([bank_id.cpp](bank_id.cpp#L55-L115)).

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

---

## 6. Cross-Platform Behavior & Limitations

| Architecture | Expected `drama++` Recovery Behavior |
| :--- | :--- |
| **LPDDR5 BL32 (Orin Nano / NX / AGX)** | Full 4-level hierarchy: `Bank-within-BG`, `BG-within-subchannel`, `Subchannel-within-channel`, `Channel / memory controller`. |
| **DDR5 (Dual-channel, dual 32-bit sub-ch/DIMM)** | Full 4-level hierarchy (`Bank-within-BG`, `BG-within-subchannel`, `Subchannel-within-channel`, `Channel / memory controller`) via `x86_64` `movntdq` + dense BG-representative pass (or `interleave`/`selector` / latency skew). |
| **DDR4 (Symmetric dual/quad-channel, `x86_64`)** | Full 3-level hierarchy: `Bank-within-BG`, `BG-within-channel`, `Channel / memory controller` via 2-stage `movntdq` + pre-flushed streaming-read fallback (or `interleave` / `selector` for 3-ch / asymmetric DIMMs). |
| **Paired-BL16 LPDDR4/4X, single MC (RPi 4 / 5)** | Logical banks only (half of physical banks); hierarchy detector cleanly returns `not detected` and emits standard flat map. |
| **Paired-BL16 LPDDR4/4X, multi-MC (Jetson TX1 / TX2)** | Logical banks + `Channel / memory controller` (tier promotion prevents mislabeling channels as bank groups). |

### Known Limitations & Future Extensions
1. **Symmetric Multi-Channel Systems on Non-`x86_64` Platforms Without Latency Skew:** On `x86_64`, the 2-stage `movntdq` + pre-flushed streaming-read fallback resolves symmetric channels even under uniform single-Home-Agent latency. Extending the same non-temporal/streaming-bandwidth fallback to AArch64 (`STNP` / `DC CIVAC` pre-flushed reads) would cover symmetric ARM64 servers with zero controller latency skew.
2. **Rank Selection Within a Shared Channel:** Ranks sharing a channel DQ/CA bus do not scale bandwidth independently and do not exhibit a large `tCCD_L` penalty. Separating ranks requires dedicated probes targeting rank-to-rank bus turnaround (`tRTRS` on alternating write→read bursts, typically 1–3 ns) or the Four Activate Window (`tFAW` across $`\ge 5`$ concurrent row misses).
3. **Symmetric LPDDR4 Channel-vs-BG Ambiguity:** If a symmetric LPDDR4 platform has *no* bank groups and *no* controller latency skew, yet exhibits strong pairwise bus contention across all 8 banks of a channel, a single pairwise timing probe cannot distinguish an 8-bank/BG geometry (e.g., 32 Gb DDR5) from an 8-bank/channel LPDDR4 geometry without a secondary bandwidth or `tFAW` probe.

---

## 7. Verification Suite

Unit and CLI regression coverage in [tests/test_mapping.cpp](tests/test_mapping.cpp) and [tests/test_cli.py](tests/test_cli.py) (`make test`) validates:
* Full 4-level Orin-like recovery (128 banks $`\to`$ 32 BGs $`\to`$ 8 sub-channels $`\to`$ 4 channels) under controller skew, sub-channel tier, Gaussian noise, and 3% cache-conflict outliers.
* Sparse anchor-matrix recovery (24 anchors out of 128 banks).
* Non-power-of-two 3-channel interleaved DDR4/5 bank-group recovery (`12` bank groups across 3 channels).
* Paired-BL16 LPDDR4 multi-controller promotion (TX2-style 64-bank model with pairwise contention + 4 distinct controllers $`\to`$ promotes cleanly to `Channel / memory controller`).
* Explicit serialized single-address latency channel recovery when pairwise timings have zero controller skew.
* Symmetric `x86_64` DDR4 pairwise bandwidth hierarchy recovery: quad-channel (64-bank Haswell-E model with noisy L3-slice latencies guarding against `s=0` singleton-coset false positives), dual-channel (32-bank 50%/50% split), and single-channel (16-bank negative channel test).
* Negative tests: pure noise and random outlier spikes produce zero false hierarchy detections.
* Map serialization round-trips (flat, sectioned, comment-grouped hierarchy, legacy `bank_group` keyword, malformed rejection) and `bank_id -g` / `bank_id -H` CLI outputs.
