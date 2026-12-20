# Paired BL16 vs. Independent BL32 in LPDDR4/4X and LPDDR5 Systems

**Reference Platforms:**
- **Paired 32-bit BL16 (LPDDR4/4X):** NVIDIA Jetson TX1 / Nano (Tegra X1), NVIDIA Jetson TX2 (Tegra X2), Raspberry Pi 5 (BCM2712)
- **Independent 16-bit BL32 (LPDDR4X):** Apple M1 (128-bit single-rank LPDDR4X-4266)
- **Independent 16-bit BL32 (LPDDR5):** NVIDIA Jetson Orin Nano (128-bit single-rank LPDDR5-4266, BG mode)

**Scope:** Architectural comparison between lockstep **paired 32-bit BL16** and **independent 16-bit BL32** memory-channel organizations across LPDDR4/4X (JESD209-4) and LPDDR5 (JESD209-5), their effects on logical bank count, row-buffer size, parallelism, and energy, and how `drama++`'s effective row-buffer estimator ([row_size.cpp](row_size.cpp)) and hierarchy recovery pipeline ([measure.cpp](measure.cpp), [HIERARCHY.md](HIERARCHY.md)) empirically distinguish them on real hardware.

---

## 1. The Fundamental Cache-Line-to-Burst Mismatch

Every JEDEC **LPDDR4/4X** (JESD209-4) and **LPDDR5/5X** (JESD209-5) physical DRAM channel is **16 bits ($`2\text{ B}`$) wide** on its data bus (`DQ[15:0]`). A standard `x32` LPDDR4/4X or LPDDR5 package does **not** house a single 32-bit DRAM array; internally it packages **two physically separate 16-bit channels** (Channel A and Channel B), each with its own command/address (`CA`) bus, chip select (`CS`), clock (`CK`), and bank array.

The atomic payload transferred by one column `READ` or `WRITE` command on a channel of byte width $`W_{\text{ch}}`$ with burst length $`\text{BL}`$ is:

$$
B_{\text{burst}} = W_{\text{ch}} \times \text{BL}
$$

On a single 16-bit ($`W_{\text{ch}} = 2\text{ B}`$) LPDDR channel:

- **BL16:** $`2\text{ B} \times 16 = \mathbf{32\text{ B}}`$ — only **half** of a standard 64-byte CPU cache line (and one-quarter of Apple Silicon's 128-byte L2/SLC cache line).
- **BL32:** $`2\text{ B} \times 32 = \mathbf{64\text{ B}}`$ — one **full** 64-byte cache line per single 16-bit channel command (or half of a 128-byte line, filled via two consecutive BL32 transfers or 64 B sub-sector transfers on the same 16-bit channel).

This creates a fundamental memory-controller design fork for serving 64-byte (or 128-byte) cache lines over 16-bit LPDDR channels:

1. **Paired (Lockstep) 32-bit BL16:** Gang two 16-bit channels (`Ch A + Ch B`) into one 32-bit logical channel (`4 B × 16 = 64 B`). The memory controller broadcasts identical bank, row, and column addresses to both 16-bit channels simultaneously on every transaction.
2. **Independent 16-bit BL32:** Keep each 16-bit channel independently scheduled and transfer `2 B × 32 = 64 B` per channel using BL32, so one 16-bit channel serves an entire cache line without touching its sibling channel.

```text
(A) Paired 32-bit BL16 (Lockstep Pair: TX1, Nano, TX2, RPi 5)
    1 × 64 B Cache Line  =  [ 32 B (BL16) ] + [ 32 B (BL16) ]
                                  │                 │
                       ┌──────────▼─────┐   ┌───────▼──────────┐
    Same Bank/Row/Col  │ 16-bit Ch A    │   │ 16-bit Ch B      │
    (issued in lockstep│ Bank k, Row r  │   │ Bank k, Row r    │
     over 8 tCK)       │ 2 KiB Row Buf  │   │ 2 KiB Row Buf    │
                       └────────────────┘   └──────────────────┘
    Result: 1 logical bank = pair(Ch A Bk k, Ch B Bk k)
            Logical bank count = physical / 2
            Effective row buffer = 2 × 2 KiB = 4 KiB (64 × 64 B lines)

(B) Independent 16-bit BL32 (Jetson Orin Nano LPDDR5; Apple M1 LPDDR4X)
    1 × 64 B Cache Line  =  [       64 B (BL32)        ]
                                         │
                       ┌─────────────────▼──┐   ┌──────────────────┐
    Independent Cmds   │ 16-bit Ch A        │   │ 16-bit Ch B      │
    (issued separately │ Bank k1, Row r1    │   │ Bank k2, Row r2  │
     per 16-bit ch)    │ 2 KiB Row Buf      │   │ 2 KiB Row Buf    │
                       └────────────────────┘   └──────────────────┘
    Result: Every physical bank is independently addressable
            Logical bank count = physical (no halving)
            Effective row buffer = 1 × 2 KiB = 2 KiB (32 × 64 B lines)
```

---

## 2. JEDEC Foundations: LPDDR4/4X vs. LPDDR5

A common misconception is that LPDDR4/4X *cannot* run BL32 and that BL32 is exclusive to LPDDR5. In reality, **both JESD209-4 (LPDDR4/4X) and JESD209-5 (LPDDR5) support BL16 and BL32**, but their internal clocking, prefetch, and bank-group architectures shift the engineering trade-off dramatically.

### 2.1 LPDDR4 / LPDDR4X (JEDEC JESD209-4)

- **Channel & Bank Structure:** 16-bit DQ bus per channel, **8 flat banks** per channel (no bank groups), **16n internal prefetch**, and a **2 KiB physical row buffer** ($`1{,}024\text{ columns} \times 2\text{ B}`$ per 16-bit channel).
- **Burst Length Selection (`MR1 OP[1:0]`):**
  - `00b` = Fixed **BL16** (default)
  - `01b` = Fixed **BL32**
  - `10b` = On-The-Fly (**OTF** BL16/BL32 per command)
- **Why legacy & embedded LPDDR4/4X SoCs (TX1, Nano, TX2, RPi 4/5) chose Paired BL16:**
  - Because LPDDR4 uses a **16n** prefetch and a single differential clock (`CK`), a BL32 access executes internally as two back-to-back 16n transfers: it occupies the DQ bus for **`16 tCK`** (twice BL16's **`8 tCK`**), doubles minimum column-to-column spacing ($`t_{\text{CCD}} = 16\text{ tCK}`$ vs. $`8\text{ tCK}`$), and adds $`+8\text{ tCK}`$ to read-to-precharge (`nRTP`).
  - At LPDDR4-3200 (`tCK = 0.625 ns`, used on Jetson TX1 and Nano), a single-channel BL32 burst takes `10.0 ns` of bus serialization time, whereas a paired 32-bit BL16 burst delivers the same 64 B in `5.0 ns` — cutting critical-word-to-line-fill latency in half.
  - Legacy 32-bit memory controller IPs (NVIDIA Tegra X1/X2 EMC, Broadcom BCM2711/BCM2712 SDRAM controller) also save controller area and power by running one 32-bit scheduler, one reorder queue, and one open-page tracker per ganged pair rather than duplicating them for every 16-bit sub-channel.
- **Why Apple M1 chose Independent 16-bit BL32 on LPDDR4X:**
  - Apple M1 connects a **128-bit LPDDR4X-4266** bus as **8 independent 16-bit channels** rather than 4 paired 32-bit channels ([HIERARCHY.md](HIERARCHY.md#L318-L341)).
  - At 4266 MT/s, a 32-beat BL32 transfer takes `7.5 ns` (`32 / 4.266 GT/s`). In a unified-memory SoC serving wide CPU cores (Firestorm/Icestorm), GPU, ANE, and media engines simultaneously, doubling the independent channel count (8 vs. 4) and doubling the visible bank count (64 vs. 32 in single-rank) drastically reduces bank and channel contention and cuts per-miss row activation energy in half (`2 KiB` vs. `4 KiB`).
  - Empirically, M1's recovered channel hash includes **bit 7** (`128 B`, [HIERARCHY.md](HIERARCHY.md#L335-L338)) while excluding bit 6 (`64 B`), confirming that each 128-byte Apple Silicon L2/SLC cache line resides entirely within **one** independent 16-bit LPDDR4X channel (two sequential 64 B BL32 bursts / 64 B sub-line transfers) rather than striping across a lockstep pair.

### 2.2 LPDDR5 / LPDDR5X (JEDEC JESD209-5)

- **Decoupled High-Speed Clocking (`CK` + `WCK`):** LPDDR5 separates the lower-frequency command/address clock (`CK`) from a high-speed forwarded data clock (`WCK`, running at 2:1 or 4:1 `WCK:CK` ratio). At 4266–8533 MT/s, 32-beat burst serialization shrinks to **`7.5 ns` down to `3.75 ns`**, eliminating the main latency incentive for lockstep channel pairing.
- **Flexible Bank Modes (`MR3`) & Bank Groups:** LPDDR5 organizes its 32 internal bank tiles per 16-bit channel into three modes:

| LPDDR5 Bank Mode (`MR3`) | Speed Range | Banks per 16-bit Ch | Internal Access Width | Supported Burst Lengths |
| :--- | :--- | :---: | :---: | :--- |
| **BG Mode** (Bank Group) | `> 3200 Mbps` | **16** (4 BGs × 4 banks) | 256-bit (16n) | **BL16 or BL32** |
| **16-Bank Mode** | `<= 3200 Mbps` | **16** (flat) | 256-bit (16n) | **BL16 or BL32** |
| **8-Bank Mode** | All speeds | **8** (flat) | 512-bit (32n) | **BL32 only** |

- **Physical Row Buffer:** Just like LPDDR4/4X, a single 16-bit LPDDR5 channel has a **2 KiB physical row buffer** ($`1{,}024\text{ columns} \times 2\text{ B}`$).
- **Compounded Bank Parallelism:** On Jetson Orin Nano (128-bit single-rank LPDDR5-4266 in BG mode), combining **independent 16-bit BL32** sub-channels (8 sub-channels across 4 MCs) with **BG mode** (4 BGs × 4 banks = 16 banks/sub-channel) exposes **128 independently addressable banks** in a single rank — **4×** the logical bank count of a single-rank 128-bit paired-BL16 LPDDR4 system (`32` logical banks).

### 2.3 Side-by-Side Architectural Comparison

| Property | Paired 32-bit BL16 (LPDDR4/4X) | Independent 16-bit BL32 (LPDDR4X, e.g. M1) | Independent 16-bit BL32 (LPDDR5 BG Mode) |
| :--- | :--- | :--- | :--- |
| **Logical channel width** | `32-bit` (2 × 16-bit lockstep) | `16-bit` | `16-bit` |
| **Payload per column cmd** | `4 B × 16 = 64 B` | `2 B × 32 = 64 B` | `2 B × 32 = 64 B` |
| **Bus transfer duration** | `8 tCK` (`16` DDR beats) | `16 tCK` (`32` DDR beats) | `16 tWCK` (`32` DDR beats; `4–8 tCK` at 4:1/2:1) |
| **Physical row / 16-bit ch** | `2 KiB` | `2 KiB` | `2 KiB` |
| **Effective row buffer ($`R_{\text{eff}}`$)** | **`4 KiB`** (`64 × 64 B` lines) | **`2 KiB`** (`32 × 64 B` lines) | **`2 KiB`** (`32 × 64 B` lines) |
| **Visible logical banks** | **`N_phys / 2`** (halved) | **`N_phys`** (100% visible) | **`N_phys`** (100% visible) |
| **Banks per logical ch (1R)** | `8` (flat) | `8` (flat) | `16` (`4 BGs × 4 banks`) |
| **Bank groups (`tCCD_L`/`tCCD_S`)** | None | None | Yes (`4` banks/BG) |
| **Row activation energy / miss** | `2×` (activates two 2 KiB rows) | `1×` (activates one 2 KiB row) | `1×` (activates one 2 KiB row) |
| **Bank-level parallelism (BLP)** | Lower (half the logical banks) | `2×` vs. paired LPDDR4 | `4×` vs. paired 1R LPDDR4 |
| **Independent channels / 128-bit** | `4` (32-bit each) | `8` (16-bit each) | `8` sub-channels (`4` MCs × `2` SC) |
| **Controller queue complexity** | Lower (1 scheduler / 32-bit) | Higher (1 scheduler / 16-bit) | Higher (1 scheduler / 16-bit SC) |

---

## 3. Structural Equations & Real-World Platform Survey

Let $`P \in \lbrace 1, 2 \rbrace`$ denote the lockstep pairing factor ($`P = 2`$ for paired 32-bit BL16; $`P = 1`$ for independent 16-bit BL32). For a system with $`N_{\text{ch,phys}}`$ physical 16-bit channels, $`R`$ ranks per channel, $`B_{\text{ch}}`$ physical banks per channel per rank ($`8`$ for LPDDR4/4X, $`16`$ for LPDDR5 BG/16B mode), and physical 16-bit row size $`R_{\text{phys}} = 2\text{ KiB}`$:

$$
N_{\text{banks,logical}} = \frac{N_{\text{ch,phys}}}{P} \times R \times B_{\text{ch}} = \frac{N_{\text{banks,physical}}}{P}
$$

$$
R_{\text{eff}} = P \times R_{\text{phys}} = \begin{cases}
4\text{ KiB} & \text{if } P = 2 \text{ (Paired 32-bit BL16)} \\
2\text{ KiB} & \text{if } P = 1 \text{ (Independent 16-bit BL32)}
\end{cases}
$$

### 3.1 Why Bank Counts Alone Are Ambiguous

Inspecting only the recovered logical bank count from `measure` cannot distinguish paired BL16 from independent BL32 when rank count differs by a factor of 2:

1. **64-Bank 128-bit LPDDR4/4X Ambiguity (Jetson TX2 vs. Apple M1):**
   - **Jetson TX2:** $`(8 / 2)\text{ paired ch} \times 2\text{ ranks} \times 8\text{ banks} = \mathbf{64\text{ logical banks}}`$ (out of 128 physical banks), with $`R_{\text{eff}} = \mathbf{4\text{ KiB}}`$.
   - **Apple M1 (8 GiB):** $`(8 / 1)\text{ indep. ch} \times 1\text{ rank} \times 8\text{ banks} = \mathbf{64\text{ logical banks}}`$ (all 64 physical banks), with $`R_{\text{eff}} = \mathbf{2\text{ KiB}}`$.
   Both platforms have a 128-bit LPDDR4/4X interface and expose **exactly 64 logical banks**, yet TX2 pairs sub-channels in lockstep while M1 addresses all 8 × 16-bit channels independently.

2. **128-Bank 128-bit LPDDR5 Ambiguity (Orin Nano 1R BL32 vs. Hypothetical 2R Paired BL16):**
   - **Independent 16-bit BL32 (1R):** $`4\text{ MCs} \times 2\text{ indep. 16-bit SC} \times 1\text{ rank} \times 16\text{ banks} = \mathbf{128\text{ banks}}`$, $`R_{\text{eff}} = \mathbf{2\text{ KiB}}`$.
   - **Paired 32-bit BL16 (2R):** $`4\text{ MCs} \times 1\text{ paired 32-bit ch} \times 2\text{ ranks} \times 16\text{ banks} = \mathbf{128\text{ banks}}`$, $`R_{\text{eff}} = \mathbf{4\text{ KiB}}`$.
   Both produce 128 logical banks, 8 × 16-bank groups, and 4 memory controllers!

### 3.2 Platform Reference Matrix

| Platform (SoC) | Memory Standard & Bus | Mode ($`P`$) | Logical Channels | Ranks | Physical Banks | Logical Banks | Effective Row ($`R_{\text{eff}}`$) | Verification Basis |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Raspberry Pi 5** (BCM2712) | 32-bit LPDDR4X-4267 | Paired BL16 ($`P=2`$) | `1 × 32-bit` (`2 × 16-bit` phys) | 1R or 2R (by density) | `16` (1R) / `32` (2R) | **`8`** (1R) / **`16`** (2R) | **`4 KiB`** | BCM2712 32-bit MC + JESD209-4 |
| **Jetson TX1 / Nano** (Tegra X1) | 64-bit LPDDR4-3200 | Paired BL16 ($`P=2`$) | `2 × 32-bit` (`4 × 16-bit` phys) | 1R or 2R (by BOM) | `32` (1R) / `64` (2R) | **`16`** (1R) / **`32`** (2R) | **`4 KiB`** | Tegra X1 EMC + JESD209-4 |
| **Jetson TX2** (Tegra X2, 8 GiB) | 128-bit LPDDR4-3733 | Paired BL16 ($`P=2`$) | `4 × 32-bit` (`8 × 16-bit` phys) | 2R | `128` (`4 × K4F6E304HB`) | **`64`** | **`4 KiB`** | Measured (`row_size`, `measure`) |
| **Apple M1** (8 GiB) | 128-bit LPDDR4X-4266 | Indep. BL32 ($`P=1`$) | `8 × 16-bit` | 1R | `64` | **`64`** | **`2 KiB`** | Measured (`row_size`, `measure`) |
| **Jetson Orin Nano** (8 GB) | 128-bit LPDDR5-4266 (BG) | Indep. BL32 ($`P=1`$) | `8 × 16-bit` (`4 MC × 2 SC`) | 1R | `128` | **`128`** (`32` BGs) | **`2 KiB`** | Measured (`row_size`, `measure`, 6-core BW) |

*(On TX1, Nano, and Raspberry Pi 5, exact rank count depends on the soldered package density/BOM, e.g., 4 GiB vs. 8 GiB/16 GiB; in all cases, lockstep pairing halves the physical bank count and yields a 4 KiB effective row.)*

---

## 4. How `row_size` Detection Confirms Paired BL16 vs. Independent BL32

The cleanest, assumption-free way to distinguish paired BL16 ($`P = 2`$) from independent BL32 ($`P = 1`$) in software is to directly measure the **effective DRAM row-buffer size** $`R_{\text{eff}}`$ using `drama++`'s `row_size` utility ([row_size.cpp](row_size.cpp)).

### 4.1 Why Naive Stride Sweeps Fail (and Why Counting Same-Row Lines Works)

A naive row-size probe steps linearly from an anchor address `a0` (`a0 + 64 B`, `a0 + 128 B`, …) until it sees the first row conflict. That fails on modern SoCs because **channel and bank XOR hashes fold low/mid physical address bits** (e.g., bit 7 on Apple M1, bit 9 on Orin Nano, bit 10 on TX2). Consequently, a single 2 KiB or 4 KiB DRAM row is **fragmented into multiple disjoint chunks** scattered across a physically contiguous region:

- On **Jetson TX2**, the contiguous same-row run around an anchor is only **`1 KiB`** (`bits [9:0]`), yet the full open row is **`4 KiB`** (`64` cache lines) split across 4 non-contiguous 1 KiB chunks inside a 2 MiB window.

Instead of measuring contiguous stride, `row_size` enumerates **every cache line inside a physically contiguous window $`W`$ (default `2 MiB`) that maps to the same logical DRAM bank as `anchor`**, separates those same-bank lines into **row hits** versus **row conflicts** against `anchor`, and computes:

$$
R_{\text{eff}} = N_{\text{row hits}} \times L_{\text{line}}
$$

where $`L_{\text{line}}`$ is the auto-detected cache line / flush granularity (`64 B` on Cortex-A57/A76/A78AE and x86_64; configurable via `-l`).

Because every standard 16-bit LPDDR4/4X/5 channel has a `2 KiB` physical row buffer:
- Counting **`32` row hits** (`32 × 64 B = 2 KiB`) confirms **independent 16-bit BL32 ($`P = 1`$)**.
- Counting **`64` row hits** (`64 × 64 B = 4 KiB`) confirms **paired 32-bit BL16 ($`P = 2`$)**.

### 4.2 Dual-Witness Triangulation (`row_size` Standalone) vs. Map-Guided Mode

`row_size` supports two modes that execute the same final row-hit/row-conflict classifier:

```mermaid
flowchart TD
    A["Allocate 64 MiB Pool & Find Contiguous Window W (default 2 MiB)"] --> B{"Bank map provided (-m)?"}
    B -- "Yes (Map-Guided)" --> M1["Read /proc/self/pagemap; enumerate all lines in W with bank_id(pa) == bank_id(anchor)"]
    B -- "No (Standalone, no root)" --> S0["Stage 0: Sample 8,192 external lines outside W; pick mutually conflicting L1D-disjoint witnesses (w1, w2, w3)"]
    S0 --> S1["Stage 1: Scan all lines x in W (coprime stride) against w1 (or w2 if L1D collides); keep T >= tau_fast"]
    S1 --> S2a["Stage 2a: Dual-witness verify survivors with min(T(w1, x), T(w2, x)) >= tau_bank"]
    M1 --> S2b
    S2a --> S2b["Stage 2b: Measure T(anchor, x) on all confirmed same-bank lines; 1D 2-means split -> hits vs. conflicts"]
    S2b --> R["Compute R_eff = N_row_hits * line_size & classify via interpret_row_size()"]
    R --> C{"Effective Row Size (LPDDR4/4X/5)"}
    C -- "2 KiB (32 x 64 B)" --> BL32["Independent 16-bit BL32 (P = 1)"]
    C -- "4 KiB (64 x 64 B)" --> BL16["Paired 32-bit BL16 Lockstep (P = 2)"]
```

#### Mode 1 — Standalone Dual-Witness Triangulation (Default, Unprivileged, No `map.txt`)

Implemented in `run_standalone_trial()` ([row_size.cpp](row_size.cpp#L815-L1162)). Requires only 2 MiB HugeTLB or Transparent Huge Pages (which guarantee $`\text{VA}[20:0] = \text{PA}[20:0]`$) or `/proc/self/pagemap`:

1. **Stage 0 — External Witness Hunt ([row_size.cpp](row_size.cpp#L833-L960)):** Draws 8,192 random external cache lines outside the probe window $`W`$ (keeping $`\ge 2\text{ MiB}`$ separation when possible), takes the slowest 160 candidates, and re-measures them at high precision (`inner = 80` on AArch64, `40` on x86_64; minimum of `outer = 3`). It then finds a mutually conflicting witness pair $`(w_1, w_2)`$ such that all three pairs $`(\text{anchor}, w_1)`$, $`(\text{anchor}, w_2)`$, and $`(w_1, w_2)`$ exceed $`80\%`$ of the conflict gap above baseline `ref_diff`. By transitivity of same-bank row conflicts, $`\lbrace \text{anchor}, w_1, w_2 \rbrace`$ are guaranteed to reside in **three distinct rows of the exact same logical DRAM bank**.
2. **Stage 1 — Coprime-Stride Window Scan ([row_size.cpp](row_size.cpp#L977-L999)):** Scans every cache line $`x \in W`$ (`32,768` lines for `2 MiB` at `64 B`) using a coprime stride permutation (`stride = 9973`) to defeat hardware stream prefetchers, probing $`T(w_1, x)`$ against `tau_fast` ($`58\%`$ of the fast conflict gap — cleanly above LPDDR5/DDR4 bank-group `tCCD_L` contention at $`\sim 40\%`$). Because $`w_1`$ lives in an external row far outside $`W`$, **every** line in `anchor`'s bank inside $`W`$ — *including all lines in `anchor`'s own open row* — conflicts with $`w_1`$ and survives Stage 1.
3. **Stage 2a — Dual-Witness Verification ([row_size.cpp](row_size.cpp#L1005-L1066)):** Re-measures each survivor against both $`w_1`$ and $`w_2`$, retaining only lines where $`\min(T(w_1, x), T(w_2, x)) \ge \tau_{\text{bank}}`$ (`72%` default anchor, refined by bimodal valley detection if same-BG survivors exist). Taking the minimum suppresses upward OS-interrupt spikes and isolates the exact same-bank line set in $`W`$.
4. **Stage 2b — Row-Hit vs. Row-Conflict Separation ([row_size.cpp](row_size.cpp#L1068-L1161)):** Probes $`T(\text{anchor}, x)`$ on every confirmed same-bank line. Lines sharing `anchor`'s open row execute as fast **row hits**, while lines in all other rows of that bank incur `tRP + tRCD` **row conflicts**. Exact 1D 2-means variance minimization (`split_hits_and_conflicts()`, [row_size.cpp](row_size.cpp#L537-L603)) splits the two clusters and computes:
   - `row_size_bytes = row_hit_lines * line_size`
   - `contiguous_run_bytes`: pure low-bit column stride before bank/channel interleaving
   - `inferred_banks = W / (same_bank_lines * line_size)`: number of distinct logical banks active inside $`W`$
   - `col_bit_mask`: bitwise OR of `off ^ anchor_off` across all row hits (directly exposing the DRAM column address bits inside $`W`$)

#### Mode 2 — Map-Guided Mode (`-m <map.txt>`)

Implemented in `run_map_trial()` ([row_size.cpp](row_size.cpp#L643-L811)). Uses `/proc/self/pagemap` and `drama::bank_id(regions, pa)` to select all same-bank lines in $`W`$ instantaneously (skipping Stages 0–2a), calibrates `ref_conflict` and `ref_diff` on external lines, and runs the exact same Stage 2b bimodal row-hit/row-conflict split.

### 4.3 Critical Safeguards in `row_size`

**1. Zero-Drop L1D-Set Conflict Filtering ([row_size.cpp](row_size.cpp#L518-L530), [L1D_SET_CONFLICT.md](L1D_SET_CONFLICT.md)):**
On low-associativity ARM cores such as Cortex-A57 (Jetson TX1, Nano, and TX2: 32 KiB 2-way L1D, `set_mask = 0x3fc0`), accessing two cache lines in the same L1D set serializes inside the L1D MSHR/flush logic with a penalty larger than a DRAM row conflict (`+40 ns` vs. `+27 ns`). Disabling the filter (`-L`) on TX2 causes Stage 0 to lock onto L1D sets and report a bogus **`8 KiB`** row. Instead of skipping colliding window lines (which would under-count the row), `row_size` selects pairwise L1D-disjoint witnesses $`(w_1, w_2, w_3)`$ and re-probes deferred `same_set(anchor, x)` lines against a confirmed non-colliding row hit `anchor2` — measuring **100% of window lines with zero L1D-set interference**.

**2. Window Coverage Condition & Auto-Expansion ([row_size.cpp](row_size.cpp#L1418-L1431)):**
To observe both row hits and at least one row conflict inside window $`W`$, the window must strictly exceed one row across all banks active in $`W`$:

$$
W \gt N_{\text{banks,window}} \times R_{\text{eff}}
$$

If 0 conflicts occur (`hit_window_cap`), `row_size` automatically doubles $`W`$ (up to `16 MiB`) and retries. For all LPDDR4/4X/5 systems:
- **Jetson TX2 (4 KiB row, 32 intra-window banks):** $`32 \times 4\text{ KiB} = 128\text{ KiB}`$ $`\Longrightarrow`$ `16` rows per bank inside `2 MiB` (`64` hits vs. `960` conflicts).
- **Jetson Orin Nano (2 KiB row, 128 banks):** $`128 \times 2\text{ KiB} = 256\text{ KiB}`$ $`\Longrightarrow`$ `8` rows per bank inside `2 MiB` (`32` hits vs. `224` conflicts).
- **Apple M1 (2 KiB row, 64 banks):** $`64 \times 2\text{ KiB} = 128\text{ KiB}`$ $`\Longrightarrow`$ `16` rows per bank inside `2 MiB`.
- **Raspberry Pi 5 (4 KiB row, 8–16 banks):** $`32\text{–}64\text{ KiB}`$ $`\Longrightarrow`$ `32–64` rows per bank inside `2 MiB`.

**3. Automated Classification (`interpret_row_size()`, [row_size.cpp](row_size.cpp#L1187-L1205)):**

| Measured Effective Row Size | Row Hits (`64 B` lines) | Built-in `row_size` Interpretation |
| :--- | :---: | :--- |
| **`1 KiB`** (`1,024 B`) | `16` | HBM2/HBM3 channel or narrow `x4` sub-channel |
| **`2 KiB`** (`2,048 B`) | **`32`** | **LPDDR5 independent 16-bit BL32 sub-channel** (or **LPDDR4/4X independent 16-bit channel** / HBM2 2 KiB) |
| **`4 KiB`** (`4,096 B`) | **`64`** | **LPDDR4/4X paired 32-bit BL16** (`2 × 16-bit` lockstep), LPDDR5 paired 32-bit BL16, or DDR5 independent 32-bit sub-channel (`x8`/`x16`) |
| **`8 KiB`** (`8,192 B`) | `128` | DDR4/DDR3 64-bit channel (`x4`/`x8`/`x16`), DDR5 `x4` sub-channel, or paired 64-bit lockstep channels |
| **`16 KiB`** (`16,384 B`) | `256` | Wide/paired DDR4/DDR3 (e.g., 16 KiB `x16` or lockstep 128-bit) |

---

## 5. Empirical Validation Across Real Platforms

Combining `row_size` with `drama++`'s hierarchy recovery (`measure` / `bank_id -H`, [HIERARCHY.md](HIERARCHY.md)) and bandwidth scaling provides independent, airtight hardware proof on all three reference classes.

### 5.1 Jetson TX2 — Paired 32-bit BL16 (Dual-Rank 128-bit LPDDR4)

Measured on NVIDIA Jetson TX2 (`4 × K4F6E304HB-MGCJ`, Cortex-A57, 31.25 MHz timer, 2 MiB window; full details in [L1D_SET_CONFLICT.md](L1D_SET_CONFLICT.md#L150-L163) and [HIERARCHY.md](HIERARCHY.md#L290-L316)):

- **Standalone `./row_size -v` (unprivileged, no map):** `3/3` trials report **`64` row hits / `960` conflicts** (`1,024` same-bank lines), **`4 KiB` (`4,096 B`)** effective row size, `1 KiB` contiguous run, `~32.0` banks/window (`hit_max = 613–627` vs. `conf_min = 739` ticks).
- **Map-guided `sudo ./row_size -m map.txt`:** Matches standalone **to the exact cache line** (`64` hits, `960` conflicts, `4 KiB`).
- **Hierarchy recovery (`measure -P map.txt`):** Recovers **64 logical banks** = `4 Channels × 2 Ranks/ch (bit 31^32) × 8 Banks/rank` — exactly half of the `128` physical banks inside the four `x32` dual-rank packages.
- **Conclusion:** **`4 KiB` row + `64` logical banks (`128 / 2`) + `4` channels** unambiguously confirms **4 × paired 32-bit BL16 lockstep channels**.

### 5.2 Jetson Orin Nano — Independent 16-bit BL32 (Single-Rank 128-bit LPDDR5 BG Mode)

Measured on NVIDIA Jetson Orin Nano (8 GB, 128-bit LPDDR5-4266, Cortex-A78AE; full details in [HIERARCHY.md](HIERARCHY.md#L210-L260)):

- **Row-size measurement (Bank 0 inside a 2 MiB hugepage):** Exactly **`32` row hits (`32 × 64 B = 2 KiB`)** (`slowest_hit = 631` ticks) and **`224` row conflicts** (`fastest_conflict = 699` ticks — clean 68-tick gap).
- **Hierarchy recovery (`measure`):** Recovers all **4 tiers** across **128 banks**: `4 Memory Controllers × 2 Sub-channels/MC × 4 Bank Groups/SC × 4 Banks/BG`.
- **Direct 6-Core Row-Hit Bandwidth Scaling (Independent Confirmation):**

| Target Sub-Channels (6 pinned threads, row-hit streaming reads) | Aggregate Bandwidth | Scaling vs. 1 SC |
| :--- | :---: | :---: |
| `SC 0` alone (`1 × 16-bit` sub-channel) | **8.74 GB/s** | `1.00×` |
| `SC 0 + SC 1` (**same memory controller**) | **16.70 GB/s** | **`1.91×`** |
| `SC 0 + SC 2` (different memory controllers) | 15.21 GB/s | `1.74×` |
| `SC 0..3` / `SC 0..5` | 18.43 / 18.61 GB/s | `2.11–2.13×` *(CPU/flush cap)* |

- A single 16-bit LPDDR5-4266 sub-channel has theoretical peak bandwidth $`4.266\text{ GT/s} \times 2\text{ B} = 8.53\text{ GB/s}`$ (Orin Nano's 68 GB/s $`\div`$ 8), matching `SC 0`'s **8.74 GB/s** saturation ceiling. Adding sibling `SC 1` on the **exact same memory controller** nearly doubles throughput to **16.70 GB/s (`1.91×`)**. If `SC 0` and `SC 1` were two ranks sharing a paired 32-bit BL16 bus, `SC 0` alone would already saturate the 32-bit bus (~17 GB/s) and `SC 0 + SC 1` could never scale by `~2×`.
- **Conclusion:** **`2 KiB` row + `128` banks + `1.91×` intra-MC sub-channel bandwidth scaling** independently confirms **8 × independent 16-bit BL32 sub-channels**.

### 5.3 Apple M1 — Independent 16-bit BL32 (Single-Rank 128-bit LPDDR4X)

Measured on Apple M1 (8 GiB, 128-bit single-rank LPDDR4X-4266, Firestorm/Icestorm, Asahi Linux; full details in [HIERARCHY.md](HIERARCHY.md#L318-L341)):

- **Row-size measurement:** **`2 KiB`** effective row size — matching a single independent 16-bit LPDDR4X channel (`1,024 cols × 2 B`), immediately ruling out 32-bit lockstep pairing (which would yield `4 KiB`).
- **Hierarchy recovery (`measure`, dual-core Firestorm pre-flushed streaming reads):** Recovers **64 banks** = **`8 Independent Channels × 8 Banks/channel`** (`min controller gap 6.0` vs. `within-controller spread 1.1` cycles/line), with each 16-bit LPDDR4X-4266 channel saturating at its ~8.53 GB/s ceiling and zero false bank groups or ranks.
- **Conclusion:** Contrasting Apple M1 (`2 KiB` row, `8` channels × `8` banks, 1R) against Jetson TX2 (`4 KiB` row, `4` channels × `2` ranks × `8` banks) illustrates that `row_size` immediately resolves the 64-bank 128-bit LPDDR4/4X topology ambiguity.

### 5.4 Diagnostic Decision Matrix for Unknown LPDDR4/4X/5 Boards

| Measured `row_size` | Bank Groups Detected (`measure`) | Sibling Unit BW Scaling (same MC) | Confirmed Topology |
| :--- | :---: | :---: | :--- |
| **`4 KiB`** (`64 × 64 B`) | No | `~1.0×` (shared 32-bit bus across ranks) | **Paired 32-bit BL16 LPDDR4/4X** (e.g., TX1, Nano, TX2, RPi 4/5) |
| **`4 KiB`** (`64 × 64 B`) | Yes (`4` banks/BG) | `~1.0×` (shared 32-bit bus) | **Paired 32-bit BL16 LPDDR5** (or DDR5 independent 32-bit sub-channel) |
| **`2 KiB`** (`32 × 64 B`) | No | `~1.8–2.0×` (independent 16-bit bus) | **Independent 16-bit BL32 LPDDR4/4X** (e.g., Apple M1) or LPDDR5 8B/16B mode |
| **`2 KiB`** (`32 × 64 B`) | Yes (`4` banks/BG) | `~1.8–2.0×` (independent 16-bit bus) | **Independent 16-bit BL32 LPDDR5 BG mode** (e.g., Jetson Orin Nano/NX/AGX) |

---

## 6. Practical Verification Workflow & Caveats

### 6.1 Quick Verification Commands on a New Platform

```bash
# 1. Fast unprivileged check (no root, no bank map required; needs 2 MiB THP/HugeTLB)
./row_size -v

# 2. Recover full bank & hierarchy map (banks, BGs, ranks, sub-channels, channels)
sudo ./measure

# 3. Cross-check effective row size against the recovered map
sudo ./row_size -m map.txt -v

# 4. Inspect full hierarchical bank/BG/subchannel/channel/rank mapping for any PA
./bank_id -H -r map.txt 0x80000000
```

### 6.2 Practical Caveats & System-Level Implications

1. **Closed-Page Controllers:** If a memory controller uses a strict closed-page (auto-precharge) policy, every access incurs `tRP + tRCD` regardless of row locality, so `row_size` will report `"no bimodal row-hit / row-conflict separation"` rather than a false row size.
2. **Cache-Line Granularity (`-l`):** `row_size` auto-detects `coherency_line_size` via `sysconf(_SC_LEVEL1_DCACHE_LINESIZE)` and sysfs ([row_size.cpp](row_size.cpp#L188-L197)). On systems where L1D line size / `DC CIVAC` granularity (`64 B`) differs from L2/SLC line size (`128 B`, e.g., Apple Silicon), the product $`N_{\text{row hits}} \times L_{\text{line}}`$ remains invariant (`32 × 64 B = 16 × 128 B = 2 KiB`) as long as `-l` matches the probe step and flush granularity.
3. **Core Pinning on Heterogeneous SoCs:** On big.LITTLE SoCs (TX2 Cortex-A57 + Denver 2, Apple M1 Firestorm + Icestorm), pin with `-c <cpu>` so the sysfs L1D set mask matches the executing core and timer jitter is minimized.
4. **Impact on DRAM Bank Partitioning & Real-Time Isolation:**
   - **Color Count Halving:** Paired BL16 cuts the number of partitionable DRAM bank colors in half (e.g., 8 colors on single-rank RPi 5 instead of 16; 32 banks per rank on TX2 instead of 64).
   - **Bus Isolation vs. Shared-Bus Interference:** Under independent 16-bit BL32 (Orin Nano, Apple M1), partitioning workloads across distinct 16-bit sub-channels isolates not only row buffers (banks) but also the physical 16-bit DQ/CA data bus (`~1.91×` bandwidth scaling). Under paired BL16, two logical banks on different ranks of the same 32-bit channel still contend on the shared 32-bit DQ bus and incur cross-rank turnaround (`tRTRS`), making sub-channel vs. rank disambiguation via `row_size` + `measure` essential for tight worst-case memory interference bounds.
