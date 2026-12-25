# Early-Quit Bank Discovery (`-q`): Theory and Practical Guidelines

## 1. Overview

By default, `measure` discovers every logical DRAM bank (all $`B`$ same-bank sets) before running GF(2) bank-function recovery and DRAM hierarchy detection. On small-to-medium systems ($`B \le 128`$), exhaustive discovery finishes in a few seconds. On high-bank-count platforms—especially ARM64 SoCs with low-frequency timers such as the 512-bank NVIDIA Jetson Orin AGX—probing scales quadratically with $`B`$, pushing full discovery past 3 minutes.

Because `measure` solves a linear (or piecewise-linear) system over $`\text{GF}(2)`$, **exhaustive discovery of all $`B`$ sets is not required** to recover the exact bank mapping. Passing `-q <N>` stops probing after discovering $`q \lt B`$ sets, cutting both probing time and solver time by **2–3×** on 512-bank systems. Once the mapping is recovered, `collect_live_banks_from_mapping()` in [measure.cpp](measure.cpp) automatically bins addresses from the live memory pool across **all $`B`$ banks in $`O(1)`$ time per address**, so bank-group, rank, sub-channel, and channel hierarchy probing still runs at full fidelity across every bank.

---

## 2. Complexity Analysis: Why Probing Scales as $`O(B^2)`$

In [measure.cpp](measure.cpp), the address pool size scales linearly with the expected bank count $`B`$ and target samples per set $`k`$ (default `target_n = 50`):

$$
P = B \cdot k
$$

To discover each bank set $`b = 1, \dots, B`$, `measure` picks an unmapped base address and times it against **every remaining address** in `addr_pool`, removing roughly $`k`$ same-bank siblings after each set is found.

**Full discovery ($`q = B`$):**

$$
T_{\text{full}} = \sum_{b=1}^{B} (B - b + 1)\,k = \frac{B(B + 1)}{2}\,k \approx \frac{1}{2} B^2 k
$$

Doubling $`B`$ quadruples the number of `getTiming()` calls; quadrupling $`B`$ multiplies `getTiming()` calls by **16×**. For example, comparing two Cortex-A78AE Orin platforms that both use a 31.25 MHz timer (`outer = 3`, `inner = 20`, ~25–28 µs per `getTiming()` call):

| Phase | Jetson Orin Nano ($`B = 128`$) | Jetson Orin AGX 64 GB ($`B = 512`$, 4×) | Ratio | Scaling |
|---|---:|---:|---:|---|
| `setup` | 0.91 s | 2.84 s | 3.1× | Linear in allocated RAM |
| `pilot` | 2.82 s | 10.38 s | 3.7× | $`O(B)`$ (`probe_n` scales with $`B`$) |
| **`probing`** | **11.66 s** | **163.74 s** | **14.0×** | **$`O(B^2 k)`$** (~0.41M vs. ~6.55M calls) |
| `gf2_solve` | 0.003 s | 9.97 s | ~3300× | 1 uniform region vs. 2-region split search |
| `hierarchy` | 1.40 s | 4.10 s | 2.9× | 128 vs. 2 × 256 banks |
| **Total** | **16.82 s** | **191.05 s** | **11.4×** | |

The duplicate-base guard (`duplicate_check`) also scales quadratically, performing up to 3 probes against each previously discovered set ($`\approx \frac{3}{2} B^2`$ calls total, or ~6% of the main scan).

**Early quit after $`q \lt B`$ sets (`-q <q>`):**

Stopping after $`q`$ sets executes only the first $`q`$ terms of the sum:

$$
T(q) = \sum_{b=1}^{q} (B - b + 1)\,k \approx k \left(B q - \frac{q^2}{2}\right)
$$

The fraction of full probing work performed is therefore:

$$
f(q) = \frac{T(q)}{T_{\text{full}}} \approx 1 - \left(1 - \frac{q}{B}\right)^2 = \frac{2q}{B} - \left(\frac{q}{B}\right)^2
$$

Because early sets scan the largest remaining pool, stopping at $`q / B = 0.25`$ performs $`f = 43.75\%`$ of the probing work (**2.3× probing speedup**), and stopping at $`q / B = 0.1875`$ (`-q 96` on 512 banks) performs $`f = 34.0\%`$ (**2.9× probing speedup**), while also shrinking the input to the asymmetric GF(2) partitioner by 4–5×.

---

## 3. Theory: How Many Sets Are Needed for Exact Recovery?

Recovering an $`m`$-bit linear bank mapping ($`N = 2^m`$ banks) over $`n`$ active physical address bits has **two distinct statistical thresholds**.

**1. Nullspace recovery (2–3 sets per region):**

Every same-bank pair $`(a_i, a_0)`$ within a set gives a homogeneous linear constraint $`(a_i \oplus a_0) \in V^\perp`$, where $`V`$ is the $`m`$-dimensional bank-function subspace and $`\dim(V^\perp) = n - m`$. With $`k = 50`$ addresses per set and $`n - m \approx 22`$, even 2 sets (~98 random equations) span the entire $`(n - m)`$-dimensional orthogonal complement $`V^\perp`$ with probability exceeding $`1 - 2^{-25}`$. Thus, all $`m`$ true bank functions already lie inside the GF(2) nullspace after only a handful of sets.

**2. Basis compaction and the Birthday Paradox (the binding lower bound):**

The raw nullspace of same-bank differences also contains unused or constant physical address bits (for instance, high address bits that never vary in the allocation). To discard spurious constant bits, `fit_and_compact_grouped()` in [mapping_solver.h](mapping_solver.h) compacts the nullspace to the **smallest basis that assigns distinct bank codes to all $`q`$ observed sets**.

If too few sets are supplied, a strictly smaller $`(m - 1)`$-bit subspace can accidentally separate all $`q_r`$ sets in a region, causing the compactor to **drop one or more real bank functions**.

Consider a region with $`N = 2^m`$ banks from which $`q_r`$ distinct bank sets are drawn at random. Any $`(m - 1)`$-bit linear projection corresponds to a nonzero dual vector (hyperplane) $`H`$, which collapses $`N / 2`$ pairs of distinct banks onto identical codes. The probability that $`q_r`$ random sets avoid colliding under a fixed hyperplane $`H`$ is bounded by the birthday approximation:

$$
\Pr[\text{no collision on } H] \approx \exp\!\left(-\frac{q_r (q_r - 1)}{2 N}\right)
$$

Since an $`m`$-bit space has $`2^m - 1`$ distinct $`(m - 1)`$-bit hyperplanes, a union bound gives the probability that **any** true bank function can be dropped without creating a collision:

$$
\Pr[\text{any bank bit dropped}] \le (2^m - 1)\,\exp\!\left(-\frac{q_r (q_r - 1)}{2 \cdot 2^m}\right)
$$

Solving for a target failure probability $`\le \delta`$ yields the minimum number of sets per region:

$$
q_r \gtrsim \sqrt{2 \cdot 2^m \left(m \ln 2 + \ln(1 / \delta)\right)}
$$

For $`\delta = 0.05`$ ($`95\%`$ confidence that every single bank bit is forced):

| Region Size $`N = 2^m`$ | $`m`$ bits | Theoretical $`q_r`$ ($`\delta = 0.05`$) | Theoretical $`q_r`$ ($`\delta = 0.01`$) |
|---:|---:|---:|---:|
| 16 | 4 | 14 | 16 |
| 32 | 5 | 20 | 23 |
| 64 | 6 | 30 | 34 |
| 128 | 7 | 45 | 49 |
| 256 | 8 | 66 | 72 |
| 512 | 9 | 97 | 105 |

**3. Multi-region / asymmetric configurations:**

When physical memory consists of $`R`$ asymmetric regions with bank counts $`N_1, \dots, N_R`$ and sampling probabilities $`p_1, \dots, p_R`$ (the fraction of `addr_pool` falling in region $`r`$), every region must independently clear its birthday threshold (and provide enough samples on both sides of any physical range boundary or XOR selector):

$$
q \ge \max_{r \in \lbrace 1, \dots, R \rbrace} \frac{q_r}{p_r}
$$

For example, Jetson Orin AGX has two 256-bank regions ($`R = 2`$, $`N_1 = N_2 = 256`$). If the allocation splits roughly 40% / 60% across the rank boundary (`0x480000000` on 32 GB, `0x880000000` on 64 GB), the smaller region needs $`q_1 \approx 40\text{–}50`$ sets, implying a total of $`q \approx 96\text{–}128`$ sets across both regions.

---

## 4. Empirical Validation

### 4.1 Offline Partial-Set Sweep Across Platforms

Using live captures from 7 evaluation platforms (each run with zero flags), we fed only the first $`q`$ sets (`measure -I set1..set<q>.txt`, no `-A`) and verified whether the recovered mapping achieved **0 mismatches** (exact 1-to-1 bank bijection) across **all $`B`$ full-run banks**:

| Platform (CPU / SoC) | Total $`B`$ (Regions) | Min $`q`$ for 0 Mismatches | Fraction $`q / B`$ | `gf2_solve` at Min $`q`$ | Failure Mode Below Min $`q`$ |
|---|---:|---:|---:|---:|---|
| AMD Ryzen 5 5500 (16 GB DDR4) | 48 (2) | **24** | 50.0% | 0.11 s | $`q = 16`$ missed the 2nd region (32 banks) |
| Intel Core i7-11700KF (64 GB DDR4) | 96 (2) | **24** | 25.0% | 0.25 s | $`q = 16`$ dropped 1 bank bit (64 banks) |
| Intel Core i5-6500 (48 GB DDR4 Flex) | 96 (3) | **32** | 33.3% | 0.39 s | $`q = 24`$ dropped 1 bit in one region |
| NVIDIA Jetson Orin Nano (Cortex-A78AE, 8 GB) | 128 (1) | **32** | 25.0% | 0.001 s | $`q = 24`$ dropped 1 bank bit (64 banks) |
| AMD Ryzen 9 9900X (64 GB DDR5) | 256 (1) | **24** | 9.4% | 0.016 s | $`q = 16`$ dropped 1 bank bit (128 banks) |
| NVIDIA Jetson Orin AGX (Cortex-A78AE, 64 GB) | 512 (2 × 256) | **64** | 12.5% | 1.64 s | $`q = 48`$ compacted to 320 banks |
| NVIDIA Jetson Orin AGX (Cortex-A78AE, 32 GB) | 512 (2 × 256) | **96** | 18.8% | 1.66 s | $`q = 64`$ under-constrained split (759/25,342 mism.) |

In every case, the empirical threshold matches the birthday bound closely—and whenever $`q`$ was too small, the symptom was immediately visible as a recovered bank count strictly below $`B`$ (or an under-constrained region split).

### 4.2 Live End-to-End Benchmarks on Jetson Orin AGX

Live measurements on both 512-bank Jetson Orin AGX boards (auto-tuned mapping size, auto bank-count pilot, auto-asymmetric fallback, full 4-tier hierarchy recovery):

| Host | Mode | `setup` | `pilot` | `probing` | `gf2_solve` | `hierarchy` | **End-to-End** | Speedup | vs. Full `map.txt` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| Orin AGX 32 GB | full (512) | 2.81 s | 13.56 s | 169.44 s | 7.32 s | 4.02 s | **197.19 s** | 1.0× | Reference |
| Orin AGX 32 GB | `-q 128` | 2.77 s | 9.74 s | 74.87 s | 2.20 s | 4.10 s | **93.70 s** | **2.1×** | Exact byte-for-byte match |
| Orin AGX 32 GB | `-q 96` | 2.79 s | 4.99 s | 57.70 s | 1.61 s | 4.09 s | **71.21 s** | **2.8×** | Exact byte-for-byte match |
| Orin AGX 64 GB | full (512) | 2.84 s | 10.38 s | 163.74 s | 9.97 s | 4.10 s | **191.05 s** | 1.0× | Reference |
| Orin AGX 64 GB | `-q 128` | 2.86 s | 10.39 s | 71.54 s | 3.17 s | 4.10 s | **92.07 s** | **2.1×** | Exact byte-for-byte match |
| Orin AGX 64 GB | `-q 96` | 2.86 s | 6.11 s | 57.70 s | 2.21 s | 4.10 s | **72.99 s** | **2.6×** | Exact byte-for-byte match |

The measured probing reductions (`163.7 s` → `57.7 s` at `-q 96`, ratio `0.352`, and `71.5 s` at `-q 128`, ratio `0.437`) match the theoretical $`f(q)`$ curve (`0.340` and `0.438`) within ~1%.

---

## 5. Practical Guidelines for Using `-q`

### Recommended `-q` Values

| Expected Banks $`B`$ | Topology | Recommended `-q` | Rationale |
|---:|---|---|---|
| $`B \le 64`$ | Any | Omit `-q` | Full discovery already takes 1–5 s |
| $`B = 96`$ | 2–3 asymmetric regions | Omit `-q` (or `-q 48`) | Full run is ~12–15 s; `-q 48` gives ample margin over 24–32 min |
| $`B = 128`$ | 1 symmetric region | Omit `-q` (or `-q 48`) | Full run is ~16 s on ARM64; `-q 48` cuts probing in half |
| $`B = 256`$ | 1 symmetric region | `-q 64` | Cuts probing by ~56% with large margin over the 24–48 threshold |
| $`B = 512`$ | 2 × 256 asymmetric regions | **`-q 128`** (safe) / **`-q 96`** (fast) | Cuts AGX runtime from ~195 s to **~92 s** (2.1×) or **~72 s** (2.7×) |

### Verifying an Early-Quit Run

Because `-q` stops before exhaustively enumerating every bank, confirm three quick checks on the output:

1. **Total recovered bank count matches expected banks:** Sum $`2^{\text{functions}}`$ across all output regions (for N-way interleaved regions, $`\text{WAYS} \times 2^{\text{functions}}`$) and compare against the `Detected memory` or `Estimated memory banks` line. If the recovered total is strictly smaller (e.g., 256 or 384 instead of 512), a bank bit was compacted away—re-run with a larger `-q` (or omit `-q`).
2. **All asymmetric regions are present:** On multi-rank or mixed-DIMM platforms with skewed region sampling shares $`p_r`$, ensure every expected region appears with its full local bank count.
3. **Hierarchy reconstruction succeeds:** With `-v 2`, `measure` logs `Recovered <B> banks from <q> measured sets; sampling all banks from mapping for hierarchy probing...` and verifies clean bank-group / rank / sub-channel / channel separation across all $`B`$ banks.

### Example Commands

```sh
# Safe 2.1x speedup on 512-bank Jetson Orin AGX (auto map size, banks, regions):
sudo ./measure -q 128

# Aggressive 2.7x speedup on 512-bank Jetson Orin AGX:
sudo ./measure -q 96

# Fast recovery on 256-bank DDR5 platforms:
sudo ./measure -q 64
```
