# L1D Cache-Set Conflict Serialization in DRAM Timing Measurements

**Reference Platform:** NVIDIA Jetson TX2 (ARM Cortex-A57, 32 KiB 2-way L1D, 8 GiB 128-bit LPDDR4, 4 × Samsung `K4F6E304HB-MGCJ`, 64 logical banks, 4 KiB effective row size)  
**Scope:** Microarchitectural analysis of same-L1D-set miss/flush serialization in DRAMA-style memory timing probes, its failure modes during bank-mapping and row-buffer size recovery, and how `drama++` eliminates it across both [measure.cpp](measure.cpp) and [row_size.cpp](row_size.cpp).

---

## 1. The Microarchitectural Phenomenon

Software DRAM reverse-engineering tools—including `drama++`'s bank mapper ([measure.cpp](measure.cpp)) and effective row-buffer size estimator ([row_size.cpp](row_size.cpp))—measure pairwise memory latency using a tight, unfenced alternating load-and-flush loop:

```cpp
for (size_t j = 0; j < inner; ++j) {
    sink += *f;
    sink += *s;
    clflush(f);   // DC CIVAC on AArch64
    clflush(s);   // DC CIVAC on AArch64
}
```

The timing signal depends on **memory-level parallelism (MLP ≈ 2)**:
- When `f` and `s` map to **different DRAM banks** (or the **same open row**), the out-of-order core overlaps the two cache misses in flight, yielding a fast baseline latency.
- When `f` and `s` map to **different rows of the same DRAM bank**, the memory controller must serialize them with a precharge and activate (`tRP + tRCD`), producing a measurable timing spike.

However, this assumes the **CPU cache hierarchy itself does not serialize `f` and `s`**. On processors whose L1 data cache enforces **same-set structural or coherency hazard interlocks**, accessing and flushing two distinct cache lines that map to the **same L1D cache set** destroys MLP inside the core—producing a latency penalty that can **exceed a true DRAM row-buffer conflict**.

### 1.1 Why Same-L1D-Set Pairs Serialize

In a non-blocking L1D cache backed by Miss Status Handling Registers (MSHRs) / Line Fill Buffers (LFBs), two mechanisms cause same-set serialization in the alternating load+flush loop:

1. **Same-set MSHR / linefill interlock:** Allowing multiple concurrent linefills and evictions to target the *same* cache set complicates victim selection, LRU/PLRU state updates, and duplicate-line/coherence race checks—especially in low-associativity caches such as the ARM Cortex-A57's **2-way** 32 KiB L1D (256 sets, 64 B lines, index bits `[13:6]`, 16 KiB set stride), where two concurrent fills span the entire set. To simplify hardware hazard logic, L1D controllers frequently match pending fill/evict entries by **set index** and stall a second miss to that set until the first fill completes.
2. **Cache-maintenance (`DC CIVAC` / `clflush`) vs. in-flight linefill hazard:** Explicit cache invalidations must synchronize with active LFB entries before broadcasting coherency maintenance to the Point of Coherency. If the Load/Store Unit checks in-flight fills using the L1D set index, `DC CIVAC(f)` or the next iteration's loads stall behind the sibling address's in-flight fill/flush in the same set.

### 1.2 Four-Regime Latency Hierarchy on Jetson TX2 (Cortex-A57)

Measured on Jetson TX2 (Cortex-A57 core, 31.25 MHz `cntvct_el0`, `inner = 80` iterations = 160 memory accesses per sample):

| Pair Relationship `(f, s)` | Measured Latency (ticks) | ns / access | Delta vs. Baseline | Dominant Mechanism |
|---|---:|---:|---:|---|
| Diff L1D set, diff DRAM bank (or same row) | `604 – 627` | `~121 ns` | `0 ns` | Overlapped misses (MLP ≈ 2) |
| Diff L1D set, same DRAM bank (diff row) | `739 – 741` | `~148 ns` | `+27 ns` | DRAM row conflict (`tRP + tRCD`) |
| **Same L1D set**, diff DRAM bank | `806 – 809` | `~161 ns` | `+40 ns` | L1D-set miss/flush serialization |
| **Same L1D set**, same DRAM bank (diff row) | `958 – 961` | `~192 ns` | `+71 ns` | Additive L1D-set + DRAM conflict |

Two properties make this artifact unusually dangerous for DRAM probing:
- **Inversion:** The L1D-set serialization penalty (`+~200 ticks` / `+~40 ns/acc`) is **~1.5× larger** than the true DRAM row-conflict signal (`+~140 ticks` / `+~27 ns/acc`).
- **Linear additivity:** When `f` and `s` share *both* an L1D set and a DRAM bank (different rows), the two penalties stack almost linearly (`600 + 140 + 208 = 948 ≈ 960` ticks), creating a spurious third timing cluster above both individual signals.

---

## 2. Failure Modes Without L1D-Set Filtering

### 2.1 Bank-Mapping & Hierarchy Recovery (`measure`)

When same-L1D-set pairs are not excluded from pairwise probes:
- **Histogram & threshold corruption:** Same-L1D-set pairs land in the far-right tail of the timing histogram *above* the true DRAM row-conflict peak. Right-to-left empty-bin gap search or 2-means clustering can lock onto the gap between DRAM conflicts (`~740`) and L1D conflicts (`~808` / `~960`) instead of separating different-bank from same-bank timings.
- **Set contamination:** Different-bank addresses that happen to share `base`'s L1D set exceed the same-bank threshold and enter the discovered bank set, violating GF(2) linearity during solver recovery.
- **Duplicate-base false positives & hierarchy noise:** Probing a candidate `base` against an existing set can falsely flag it as a duplicate bank if the probe pair shares an L1D set, and inter-bank hierarchy probing (`probe_bank_groups`) can absorb huge upward spikes that obscure smaller bank-group (`tCCD_L`/`tRRD_L`) or sub-channel deltas.

### 2.2 Standalone Row-Buffer Size Estimation (`row_size`) — TX2 Case Study

Without L1D-set filtering, standalone `row_size` (`./row_size -L`) completely fails on Jetson TX2 in a mathematically deterministic way that directly exposes Cortex-A57's L1D geometry:

**1. Stage 0 hijacking (witness selection):** Stage 0 draws 8,192 external samples and selects a mutually conflicting witness pair `(w1, w2)` from the **highest latency plateau**. Because same-L1D-set lines (`~808` ticks) are slower than pure DRAM row conflicts (`~740` ticks), Stage 0 locks onto **same-L1D-set witnesses** (`~32` external samples land in `anchor`'s L1D set out of 8,192).

**2. Stage 1 & 2a (L1D set instead of DRAM bank):** Scanning a 2 MiB contiguous window against same-L1D-set witnesses selects all cache lines sharing `anchor`'s L1D set (`bits [13:6]` fixed, 16 KiB stride):

$$
\frac{2\text{ MiB}}{16\text{ KiB}} = 128\text{ cache lines} \qquad\Longrightarrow\qquad \text{Inferred banks/window} = \frac{2\text{ MiB}}{128 \times 64\text{ B}} = 256.0\text{ (exact L1D set count)}
$$

Because consecutive same-L1D-set lines are 16 KiB apart, `Contiguous same-row` collapses from `1 KiB` to `64 B`.

**3. Stage 2b (misclassifying L1D conflicts as "row hits"):** Fixing L1D set bits `[13:6]` leaves 7 varying bits `{14..20}` inside the 2 MiB window. Projecting TX2's 5 intra-window DRAM bank XOR functions ([Found-DRAM-BankMap.md](../Found-DRAM-BankMap.md#L114-L116) and [L122-L123](../Found-DRAM-BankMap.md#L122-L123)) onto `{14..20}` retains full GF(2) rank 5 ($`2^5 = 32`$ banks), so exactly:

$$
\frac{128}{32} = 4\text{ lines}
$$

in `anchor`'s L1D set also hit `anchor`'s DRAM bank (`anchor` itself plus **3** other rows). Those **3** lines measure `~958–961` ticks (L1D + DRAM conflict), while the other **124** same-L1D-set lines (different DRAM banks) measure `~806–809` ticks. `split_hits_and_conflicts()` cleanly splits 124 lines from 3 lines and reports `row_hits = 125` (`125 × 64 B = 8000 B`, rounded to a bogus **`8 KiB`** row size) and `conflicts = 3`.

**4. Intermittent trial failures (~26% probability):** Over a 64 MiB pool residing within one 4 GiB rank (`bits [32:31]` constant), there are $`32 \text{ banks} \times 256 \text{ L1D sets} = 8{,}192`$ combinations, so 8,192 external samples yield $`\lambda \approx 1`$ expected sample matching *both* `anchor`'s L1D set and DRAM bank (`~960` ticks). With probability $`1 - 2/e \approx 26.4\%`$, at least 2 external samples land in that `~960`-tick plateau. Stage 0 then selects `(w1, w2)` from the double-conflict plateau, Stage 2a keeps only the **3** double-conflict lines in the window (all 3 are different rows → 0 row hits, unimodal at `~960` ticks), and Stage 2b fails with `"no bimodal row-hit / row-conflict separation among same-bank lines"`.

### 2.3 Map-Guided Row-Buffer Size Estimation (`row_size -m <map>`)

Even when `map.txt` supplies exact same-bank lines, unfiltered L1D-set collisions can still cause two subtle errors:
- **Clustering skew:** Same-L1D-set row-conflict outliers (`~960` ticks) sit well above normal row conflicts (`~740` ticks). When the row-hit count is small relative to the number of L1D-colliding conflicts, 1D 2-means variance minimization can place the cut between `~740` and `~960` instead of between `~600` and `~740`.
- **False conflicts inside a single row:** On architectures where the effective row size exceeds the L1D set stride (for example, an 8 KiB DDR4 row on an x86 CPU with a 32 KiB 8-way L1D = 64 sets = 4 KiB set stride), `anchor + 4 KiB` is a **genuine same-row hit** that shares `anchor`'s L1D set. An unfiltered `T(anchor, anchor + 4 KiB)` probe can suffer L1D-set serialization and be misclassified as a row conflict.

---

## 3. How `drama++` Handles L1D-Set Conflicts

Both `measure` and `row_size` enable same-L1D-set filtering **by default** and expose **`-L`** to disable it (e.g., for diagnostics or reproducing the unfiltered behavior).

### 3.1 Sysfs L1D Geometry Discovery & Address Keys

After pinning to the target CPU core (`cpu`), both tools inspect `/sys/devices/system/cpu/cpu<N>/cache/index*` for the level-1 `Data` (or `Unified`) cache and read:
- `coherency_line_size` ($`L`$)
- `number_of_sets` ($`S`$)

Provided both $`L`$ and $`S`$ are valid powers of two without overflow, the contiguous L1D set-index bitmask (`set_mask`, denoted $`M_{\text{set}}`$) is:

$$
M_{\text{set}} = (S - 1) \cdot L
$$

For example, on Cortex-A57 ($`L = 64`$, $`S = 256`$): $`M_{\text{set}} = 255 \times 64 = \text{0x3fc0}`$ (bits `[13:6]`). Two addresses $`a`$ and $`b`$ map to the same L1D set iff $`((a \oplus b) \mathbin{\&} M_{\text{set}}) = 0`$.

If sysfs geometry is unavailable or non-power-of-two, the filter gracefully disables itself with a diagnostic message rather than aborting.

**Physical vs. virtual address key (`row_size.cpp`):**
- When `/proc/self/pagemap` is readable (root / `CAP_SYS_ADMIN`), `L1dFilter::addr_key()` ([row_size.cpp](row_size.cpp#L518-L524)) uses the exact physical address—handling both PIPT and VIPT caches even under 4 KiB pages.
- In unprivileged standalone mode (`pagemap=no`), `row_size` requires 2 MiB THP or 2 MiB / 1 GiB HugeTLB backing, which guarantees $`\text{VA}[20:0] = \text{PA}[20:0]`$. Using the virtual address is therefore exact for all conventional L1D set-index bits.

### 3.2 Filtering in `measure.cpp`

`measure.cpp` initializes `l1d_set_mask` in `init_l1d_set_mask()` ([measure.cpp](measure.cpp#L2412-L2453)) and applies `same_l1d_set(pa1, pa2)` at all three pairwise timing sites:

1. **Same-bank set discovery ([measure.cpp](measure.cpp#L2922-L2926)):** When scanning `addr_pool` against `base`, any candidate sharing `base`'s L1D set is skipped and **left in `addr_pool`** so it can still be discovered later by another base in a different L1D set.
2. **Duplicate-base verification ([measure.cpp](measure.cpp#L2832-L2900)):** When checking whether a freshly picked `base` belongs to an already-discovered set `sets[s]`, up to 3 candidate members of `sets[s]` are tested, skipping any member with `same_l1d_set(base_phys, cand.second)` (falling back to index 0 only if all 3 collide).
3. **Inter-bank hierarchy probing ([measure.cpp](measure.cpp#L393-L417)):** In `probe_bank_groups()`, for each bank pair `(a, b)`, `measure_banks()` scans `live_sets[b]` to select a partner address with `!same_l1d_set(sa[ia].second, sb[ib].second)` before measuring `getTimingUnscaled()`.

### 3.3 Zero-Drop Filtering in `row_size.cpp`

Unlike `measure.cpp` (which only needs a sample of addresses per bank and can safely skip colliding candidates), `row_size.cpp` counts the **exact number of same-row cache lines** in a contiguous window. Simply skipping lines that collide with a witness or with `anchor` would drop genuine same-row lines and bias the row-size count.

Instead, `row_size.cpp` uses **L1D-disjoint witness/anchor substitution** so **every cache line in the window is measured with zero L1D-set collisions**:

```mermaid
flowchart TD
    S0["Stage 0: Sample external lines with !same_set(anchor, p)<br/>Pick pairwise L1D-disjoint witnesses w1, w2 (+ optional w3)"] --> S1
    S1["Stage 1 (Window Scan):<br/>For each line x in window:<br/>use w2 if same_set(w1, x), else w1"] --> S2a
    S2a["Stage 2a (Dual-Witness Verify):<br/>!same_set(w1,x) & !same_set(w2,x) -> (w1, w2)<br/>same_set(w1,x) -> (w2, w3) [or w2]<br/>same_set(w2,x) -> (w1, w3) [or w1]"] --> S2b1
    S2b1["Stage 2b / Map Mode — Pass 1:<br/>Measure T(anchor, x) for all x with !same_set(anchor, x)<br/>Cluster hits vs. conflicts -> threshold & anchor2"] --> S2b2
    S2b2["Stage 2b / Map Mode — Pass 2:<br/>Re-probe deferred same_set(anchor, x) lines<br/>using T(anchor2, x) (guaranteed L1D-disjoint)"]
```

- **Stage 0 ([row_size.cpp](row_size.cpp#L833-L960)):** External candidates in `anchor`'s L1D set are skipped during sampling. Witness selection enforces pairwise distinct L1D sets across $`\lbrace\text{anchor}, w_1, w_2\rbrace`$ and additionally searches the conflict plateau for a third pairwise L1D-disjoint witness $`w_3`$.
- **Stage 1 ([row_size.cpp](row_size.cpp#L977-L999)):** Because $`\text{L1D}(w_1) \neq \text{L1D}(w_2)`$, any window line $`x`$ colliding with $`w_1`'s L1D set is guaranteed **not** to collide with $`w_2`$; Stage 1 automatically probes $`x`$ with $`w_2`$ instead of $`w_1`$.
- **Stage 2a ([row_size.cpp](row_size.cpp#L1005-L1032)):** Survivors are verified with two witnesses that do not share $`x`'s L1D set: $`(w_1, w_2)`$ normally, $`(w_2, w_3)`$ when $`\text{L1D}(x) = \text{L1D}(w_1)`$, or $`(w_1, w_3)`$ when $`\text{L1D}(x) = \text{L1D}(w_2)`$ (falling back to the single non-colliding witness if no $`w_3`$ was found).
- **Stage 2b & Map-guided mode ([row_size.cpp](row_size.cpp#L710-L788), [row_size.cpp](row_size.cpp#L1068-L1139)):**
  1. Partition same-bank lines into `normal_offs` ($`\text{L1D}(x) \neq \text{L1D}(\text{anchor})`$) and `l1d_same_offs` ($`\text{L1D}(x) = \text{L1D}(\text{anchor})`$).
  2. Measure `T(anchor, x)` over `normal_offs` only and compute the hit/conflict threshold via `split_hits_and_conflicts()`—completely free of L1D-conflict outliers.
  3. Pick a confirmed row-hit line `anchor2` from `normal_offs`. Since $`\text{L1D}(\text{anchor2}) \neq \text{L1D}(\text{anchor})`$ and every $`x`$ in `l1d_same_offs` satisfies $`\text{L1D}(x) = \text{L1D}(\text{anchor})`$, we are guaranteed $`\text{L1D}(\text{anchor2}) \neq \text{L1D}(x)`$ while `anchor2` resides in the exact same DRAM bank and row as `anchor`.
  4. Classify each deferred line $`x`$ in `l1d_same_offs` using `T(anchor2, x)` against the threshold.

---

## 4. Empirical Validation on Jetson TX2

All measurements below were collected on NVIDIA Jetson TX2 (`devboard-tx2`, 64 MiB 2 MiB-THP pool, 2 MiB probe window, Cortex-A57 cores, 31.25 MHz timer):

| Mode & Command | L1D Filter | Valid Trials | Same-Bank Lines / 2 MiB | Row Hits / Conflicts | Measured Row Size | Contiguous Same-Row | Inferred Banks / Window | Hit Max vs. Conf Min (ticks) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Standalone unfiltered (`./row_size -L`) | Disabled (`-L`) | 2/3 (or noisy) | `128` (L1D set) | `125 / 3` | `8000 B` → `8 KiB` (wrong) | `64 B` | `~256.0` (L1D sets) | `806–809` vs `958–961` |
| **Standalone filtered (`./row_size -v`)** | **Enabled (`0x3fc0`)** | **3/3** | **`1024`** | **`64 / 960`** | **`4 KiB (4096 B)`** | **`1 KiB`** | **`~32.0`** | **`613–627` vs `739`** |
| Map-guided (`sudo ./row_size -m map.txt`) | Enabled / Ground Truth | 3/3 | `1024` | `64 / 960` | `4 KiB (4096 B)` | `1 KiB` | `~32.0` | `604–619` vs `739–741` |

**Result:** With L1D-set filtering enabled, unprivileged standalone `./row_size` (no `sudo`, no `map.txt`) matches the map-guided ground truth **to the exact single cache line** (`64` hits, `960` conflicts, `1024` same-bank lines, `1 KiB` contiguous run, `~32.0` intra-window banks across all 3/3 trials).

*(Note: Jetson TX2's 4 × `K4F6E304HB-MGCJ` LPDDR4 packages have 2 KiB pages per 16-bit sub-channel—1,024 columns × 2 B per JESD209-4—so paired 32-bit BL16 lockstep channels yield a `2 × 2 KiB = 4 KiB` effective row size. Only 32 of the 64 logical banks appear inside a single 2 MiB window because the rank function `31 32` in [Found-DRAM-BankMap.md](../Found-DRAM-BankMap.md#L119) is constant across bits `0..20`.)*

---

## 5. Assumptions, Scope & Related Work

### Assumptions & Limitations
- **Contiguous power-of-two L1D indexing:** `set_mask = (S - 1) * L` assumes conventional contiguous set-index bits rather than a hashed L1D index.
- **Heterogeneous CPUs:** On big.LITTLE / heterogeneous SoCs (such as TX2's Cortex-A57 + Denver 2 clusters), pinning to a specific core (`-c <cpu>`) ensures the L1D geometry read from sysfs matches the core executing the timing loop.
- **Higher-level cache conflicts (L2/LLC):** L2/L3 set-conflict penalties are normally much smaller than DRAM row conflicts and are suppressed by taking the minimum over outer repetitions (`-o`) and multi-pair probing; if an L2 cache ever exhibits strong same-set serialization, a similar set-mask check can be extended to level 2.

### Related Microarchitectural Literature
- **Non-blocking cache & MSHR conflict tradeoffs:** D. Kroft, *"Lockup-Free Instruction Fetch/Prefetch Cache Organization"* (ISCA 1981); K. I. Farkas & N. P. Jouppi, *"Complexity/Performance Tradeoffs with Non-Blocking Loads"* (ISCA 1994); J. Tuck, L. Ceze, & J. Torrellas, *"Scalable Cache Miss Handling for High Memory-Level Parallelism"* (MICRO 2006).
- **MSHR / cache-buffer contention in COTS multicore systems:** P. K. Valsan, H. Yun, & F. Farshchi, *"Taming Non-Blocking Caches to Improve Isolation in Multicore Real-Time Systems"* (RTAS 2016); M. Bechtel & H. Yun, *"Denial-of-Service Attacks on Shared Cache in Multicore: Analysis and Prevention"* (RTAS 2019).
- **L1D partial-address / set & way-predictor aliasing:** *Intel 64 and IA-32 Architectures Optimization Reference Manual* (4K / 64K aliasing and LFB stalls); M. Lipp et al., *"Take A Way: Exploring the Security Implications of AMD's Cache Way Predictors"* (ACM AsiaCCS 2020).
- **DRAM timing reverse engineering & ARM cache maintenance:** P. Pessl et al., *"DRAMA: Exploiting DRAM Addressing for Cross-CPU Attacks"* (USENIX Security 2016); M. Lipp et al., *"ARMageddon: Cache Attacks on Mobile Devices"* (USENIX Security 2016).
