# Asymmetric DIMM Support in `drama++`

**Scope:** How `drama++` measures, models, automatically recovers, verifies, and evaluates DRAM bank mappings on systems with asymmetric DIMM populations (mixed ranks, unequal capacities / Flex Mode, hashed multi-channel controllers, and non-power-of-two channel counts).  
**Key Files:** [bank_mapping.h](bank_mapping.h), [mapping_solver.h](mapping_solver.h), [measure.cpp](measure.cpp), [bank_id.cpp](bank_id.cpp), [tests/test_mapping.cpp](tests/test_mapping.cpp), [tests/test_cli.py](tests/test_cli.py).

---

## 1. Why Asymmetric DIMMs Break Classical DRAMA

Classical DRAMA assumes a **single global GF(2) linear map** over the entire physical address space, which implies:
* Total banks must be a power of two ($`2^k`$).
* Every bank receives roughly the same share of physical addresses.
* Every physical address uses the exact same XOR hash functions.

Asymmetric DIMM configurations violate all three assumptions:

| Configuration Example | Why a Single Global XOR Map Fails |
| :--- | :--- |
| **Mixed ranks across channels** (e.g., 1R + 2R dual-channel = 48 banks; Xeon 4-ch `1×2R + 3×1R` = 160 banks) | Total banks is not a power of two; one channel has an extra rank bit/range split that the sibling channel does not. |
| **Unequal capacities / Flex Mode** (e.g., 4 GiB + 8 GiB, or 8 GiB + 16 GiB) | Lower memory is dual-channel interleaved; upper memory above the smaller DIMM's capacity falls back to single-channel addressing (different XOR functions and bank count) at a non-power-of-two boundary. |
| **Mixed DIMMs per channel** (e.g., 2 × 4 GiB on Ch0 + 1 × 8 GiB on Ch1 = 32 banks) | Different channels/slots are selected by low/mid physical bits (or multi-bit XOR hashes) and have different rank/bank geometries. |
| **Non-power-of-two channels** (e.g., 3-channel X99 or 6-channel Xeon, symmetric or asymmetric per channel) | Channel selection uses integer modulo `((PA - offset) >> shift) % ways`, which is non-linear over GF(2), and channels may host different DIMM geometries. |
| **PCI/MMIO holes & remapped tails** | Memory above 4 GiB is shifted by the hole size and may end with a small remapped tail region (e.g., 32 MiB) using a distinct addressing mode. |

---

## 2. Multi-Region Map Model (`drama::Region`)

Instead of one flat list of XOR functions, [bank_mapping.h](bank_mapping.h#L142-L355) represents a machine's DRAM map as an ordered list of disjoint **`Region`** objects. Each `Region` specifies:

1. **Inclusive physical address bounds** `[first-last]` (always system physical addresses, never allocation offsets).
2. **Optional address normalization** (`hole START-END` or `offset BYTES`) applied first (`PA -> DA`).
3. **Optional non-power-of-two interleaving** (`interleave WAYS SHIFT [OFFSET] [raw_ch]`, plus optional `channel C` when a region applies to a single channel `C`, or `df4_hash CTL` for AMD DF4 NP2 hashed interleaving). When `raw_ch` is set, channel selection evaluates on raw `PA` while channel-local `CA` divides the hole-subtracted `DA` (modeling SAD-before-TAD controllers such as Intel Haswell-E/X99 across a 1 GiB PCI hole).
4. **Zero or more XOR selector predicates** (`selector VALUE BIT...`), matched against the transformed address (`parity(target & mask) == value`). Selectors may be single bits (e.g., `selector 0 8`) or multi-bit XOR hashes (e.g., `selector 0 7 17`).
5. **Optional cross-region physical bank alias** (`alias REF_IDX [XOR_BIAS]`), indicating that this region represents the exact same physical banks as earlier non-aliased region `REF_IDX` under a different addressing regime (e.g., Intel Flex Memory where Channel A spans both dual-channel and single-channel zones).
6. **Local GF(2) XOR bank functions** (optionally grouped into nested hierarchy tiers: Bank-within-BG, BG, Rank, Subchannel, Channel).

### Global Bank ID Assignment (`drama::bank_id`)

In [bank_mapping.h](bank_mapping.h#L666-L716), `region_bank_offsets()`, `total_bank_count()`, and `bank_id(regions, address)` assign global bank IDs across regions while unifying aliased regions:

* Each **non-aliased** region contributes `region.bank_count()` IDs ($`2^m`$, or $`W \cdot 2^m`$ for a symmetric unspecialized `interleave` region) and receives the cumulative base offset of preceding non-aliased regions.
* Each **aliased** region (`alias REF_IDX [XOR_BIAS]`) adds `0` to `total_bank_count()`, reuses `REF_IDX`'s base offset across all five hierarchy tiers (`bank_id`, `try_bank_group_id`, `try_rank_id`, `try_subchannel_id`, `try_channel_id`), and XORs `XOR_BIAS` into its local bank code (and `XOR_BIAS >> shift` into upper hierarchy suffix codes).
* An address must match **exactly one** region (`region.contains(address)`). Matching zero regions (unmapped / in-hole) or more than one region (overlapping map) raises an error.
* If region $`r`$ matches, its global ID is $`\text{offset}[r] + c_r`$, where $`c_r`$ is `regions[r].color(address)`.

### Example Map Formats

#### A. Physical Range Split (Flex Mode / Non-Power-of-Two Boundary)
```text
[0x0-0x1ffffffff]
14 19
15 20
17 21
18 22

[0x200000000-0x3ffffffff]
14 18
15 19
17 20
```

#### B. Single-Bit & Multi-Bit XOR Selectors (e.g., Xeon 4-Ch Hashed Asymmetric DIMMs: 64 + 32 + 64 = 160 Banks)
```text
[0xf00000000-0xf3fffffff]
selector 0 7 17
selector 0 8 12 14 16 18 20 22 24 26
15
16
6 24
21 25
22 26
23 27

[0xf00000000-0xf3fffffff]
selector 0 7 17
selector 1 8 12 14 16 18 20 22 24 26
15
6 23
20 24
21 25
22 26

[0xf00000000-0xf3fffffff]
selector 1 7 17
15
8 12 14 16 18
6 23
20 24
21 25
22 26
```

#### C. Asymmetric 1R + 2R Dual-Channel (48 Banks: Ch0 Split Across Rank Boundary, Ch1 Intact)
```text
[0x1000000-0x23fffffff]
selector 0 8
14
15
16
17

[0x240000000-0x42fffffff]
selector 0 8
14
15
16
17

[0x1000000-0x42fffffff]
selector 1 8
14
15
16
17
```

#### D. Asymmetric 3-Channel Interleaving (`16 + 8 + 8 = 32` Banks)
```text
[0x0-0x17fffffff]
interleave 3 6 0x0
channel 0
14 19
15 20
17 21
18 22

[0x0-0x17fffffff]
interleave 3 6 0x0
channel 1
14 18
15 19
17 20

[0x0-0x17fffffff]
interleave 3 6 0x0
channel 2
14 17
15 18
16 19
```

#### E. Flex Memory with Cross-Region Bank Aliasing (Intel Core i5-6500 Skylake, `3×16 GiB = 96` Banks)
```text
[0x0-0xffffffffffffffff]
selector 0 35
selector 0 8 9 12 13 18 19
# Bank-within-BG (2 bits)
17 22
19 24
# BG-within-rank (2 bits)
7 14
15 20
# Rank (2 bits)
16 21
18 23

[0x0-0xffffffffffffffff]
selector 0 35
selector 1 8 9 12 13 18 19
# Bank-within-BG (2 bits)
17 21
18 22
# BG-within-rank (2 bits)
7 14
15 19
# Rank (1 bit)
16 20

[0x0-0xffffffffffffffff]
alias 0
selector 1 35
# Bank-within-BG (2 bits)
16 21
18 23
# BG-within-rank (2 bits)
6 13
14 19
# Rank (2 bits)
15 20
17 22
```
*(Region 2 aliases Region 0 via `alias 0`, unifying 160 region-scoped IDs down to 96 global bank IDs `0..95`, 24 BGs `0..23`, and 6 Ranks `0..5`.)*

#### F. SAD-before-TAD 3-Channel Interleaving Across a 1 GiB PCI Hole (Intel Core i7-5930K X99, 48 Banks)
```text
[0x0-0xffffffffffffffff]
hole 0xc0000000-0xffffffff
interleave 3 6 0x0 raw_ch
# Bank-within-BG (2 bits)
18 22
19 23
# Bank-group (2 bits)
6 20
17 21
```

---

## 3. Measurement-Phase Adaptations ([measure.cpp](measure.cpp))

Before solving, live timing collection in `measure.cpp` adapts to asymmetric configurations in three ways:

1. **Arbitrary bank count (`-s`):** `-s` accepts any integer $`\ge 2`$ (e.g., `-s 24`, `-s 32`, `-s 48`, `-s 160`) equal to the total number of physical banks across all installed ranks and channels; when omitted, `measure` auto-detects the per-module sum from SPD/SMBIOS/EDAC ([memory_info.h](memory_info.h)) or a PA-stratified timing pilot.
2. **Relaxed per-set size filtering under `-A` / `-R` ([measure.cpp](measure.cpp#L3588-L3598)):** On uniform systems, `measure.cpp` rejects candidate sets smaller than `0.1 × expected_sz` or larger than `2 × expected_sz` to discard bad thresholds. On asymmetric systems, banks on a larger rank or single-channel tail naturally contain far more (or far fewer) addresses than average, so `-A` and `-R` (or asymmetric pilot detection) disable the `[0.1×, 2×]` uniformity bounds and only require `new_set.size() >= 8`.
3. **Explicit range pre-filtering (`-R <start:end>`):** Users who already know physical boundaries (e.g., from `/proc/iomem` or Flex-Mode capacities) can pass multiple non-overlapping `-R` ranges; the address pool only samples addresses inside those ranges and solves each range independently (and can still combine with `-A` to discover further splits inside each range).

---

## 4. Automatic Region Discovery Solver ([mapping_solver.h](mapping_solver.h))

When invoked with `-A` (`SolverOptions::automatic = true`), or automatically as a fallback when global single-region recovery fails, `drama::recover()` runs recursive top-down partitioning in `discover()` ([mapping_solver.h](mapping_solver.h#L1516-L1760)), bounded by `max_depth = 8`, `max_regions = 16`, and `max_nodes = 256`.

```mermaid
flowchart TD
    S["discover(sets, region, depth)"] --> F1["1. Fit single GF(2) linear map<br/>(exact, or RANSAC under -n)"]
    F1 -- "Verified" --> OK["Emit Region"]
    F1 -- "Failed" --> F2["2. try_interleave()<br/>Mode 1a: hole + raw_ch N-way<br/>Mode 1: symmetric N-way<br/>Mode 2 (-A): asymmetric per-channel"]
    F2 -- "Verified" --> OK
    F2 -- "Failed" --> F3["3. try_address_offset()<br/>PCI/MMIO hole or base offset"]
    F3 -- "Verified" --> OK
    F3 -- "Failed & -A enabled" --> C["4. Generate candidate splits:<br/>- Single-bit selectors (low..high)<br/>- Multi-bit XOR selectors (nullspace)<br/>- Data-driven physical range cuts"]
    C --> R["5. Score splits by weighted collision loss,<br/>bank repetition, and alignment"]
    R --> B["6. Bounded backtracking:<br/>prefer zero-fragmentation partitions;<br/>use majority partitioning under -n"]
    B --> REC["Recurse on left & right children"]
    REC --> V["7. verify_recovered_regions() +<br/>align_region_bases() +<br/>unify_aliased_regions()"]
```

### 4.1 Non-Power-of-Two Interleaving (`try_interleave`, Modes 1a / 1 / 2)

In [mapping_solver.h](mapping_solver.h#L531-L570) and [L788-L1042](mapping_solver.h#L788-L1042), `detect_interleave()` / `try_interleave()` tests $`W \in \lbrace 3, 6, 5, 7, 12 \rbrace`$ and shift $`s \in [\text{low}, \min(\text{high}, 20)]`$ (plus AMD DF4 NP2 hashed modes). If every bank set has a consistent channel residue $`(\text{PA} \gg s) \bmod W`$:
* **Mode 1a (SAD-before-TAD PCI hole + modulo interleave)** runs when samples straddle an empty physical gap: it tests candidate PCI holes from `detect_hole_candidates()`, computes `CA` from hole-subtracted `DA`, and sets `raw_ch` automatically whenever $`(H_{\text{size}} \gg s) \bmod W \neq 0`$ (e.g., Haswell-E/X99 across a 1 GiB PCI hole where $`2^{30}/64 \equiv 1 \pmod 3`$), unifying low and high RAM into a single region.
* **Mode 1 (symmetric)** attempts a single shared XOR basis across all $`W`$ channels after trying candidate PCI-hole/TAD offsets.
* **Mode 2 (asymmetric, `-A`)** activates when channels host different DIMM geometries: it ranks candidate offsets by how many channels fit cleanly, partitions bank sets by their dominant channel $`c \in \lbrace 0, \dots, W-1 \rbrace`$, attaches `channel c` to each child `Region`, and recurses with `discover()`—allowing each channel to recover its own XOR functions, bank count, or even further rank/range sub-splits.

### 4.2 Multi-Bit XOR Channel/DIMM Selectors (`collect_xor_selectors`)

Modern multi-channel controllers (such as Intel Xeon Haswell-EP / Skylake-SP) hash channel selection across multiple physical bits (e.g., `7 ^ 17` or `8 ^ 12 ^ 14 ^ 16 ^ 18 ^ 20 ^ 22 ^ 24 ^ 26`). A single-bit split cannot separate such channels.

`collect_xor_selectors()` ([mapping_solver.h](mapping_solver.h#L1266-L1436)) discovers these selectors automatically:
1. Any linear XOR channel hash that separates asymmetric DIMMs is **constant within every bank**, so it lies inside the parent's GF(2) same-bank nullspace (under `-n`, an approximate nullspace is first estimated via 32 RANSAC trials).
2. The solver computes each nullspace vector's bank-partition signature, quotients out masks that are constant across all banks, simplifies each distinct partition to its minimum-weight mask, and evaluates the resulting multi-bit masks alongside single-bit selectors.

### 4.3 Data-Driven Physical Range Boundaries

Rather than scanning a fixed coarse grid (such as multiples of 256 MiB), `discover()` ([mapping_solver.h](mapping_solver.h#L1665-L1695)) derives candidate range cuts directly from the sorted observed physical addresses. Between every pair of consecutive addresses $`(a_{i-1}, a_i)`$, it computes the **most aligned power-of-two boundary** separating them (`b = 63 - clz(a_{i-1} ^ a_i)`, `boundary = a_i & (~0ULL << b)`):

$$
b = 63 - \text{clz}(a_{i-1} \oplus a_i), \qquad \text{boundary} = \left\lfloor \frac{a_i}{2^b} \right\rfloor \cdot 2^b
$$

* Candidates are prioritized by trailing-zero alignment (`ctz`), capped at 512 per node, and refine locally as ranges shrink.
* This automatically captures **arbitrary non-power-of-two boundaries** (e.g., 3 GiB Flex-Mode splits, `0x240000000` rank splits above a 1 GiB PCI hole, and 32 MiB remapped tails with as few as 3–8 addresses per bank).

### 4.4 Preventing Bank Fragmentation Across Splits

A subtle failure mode occurs in **asymmetric 1R + 2R dual-channel** systems (e.g., Ch0 has 2 ranks split at `0x240000000`, Ch1 has 1 rank spanning the full physical range):
* Splitting at the physical range boundary `0x240000000` *first* achieves zero collisions on both sides, **but** tears all 16 of Ch1's physical banks in half—producing 2 regions × 32 banks = 64 bank IDs instead of the true 48 banks!
* To prevent this, `discover()` tracks `split.repeated = a.banks + b.banks - parent.banks` and `count_region_fragmentation()` ([mapping_solver.h](mapping_solver.h#L1488-L1504)):
  * Whenever the lowest-loss split fragments banks (`repeated > 0`), the solver explicitly adds lossless (`repeated == 0`) splits—such as channel selector bit 8—to the backtracking candidates.
  * Among valid recursive solutions, it selects the one minimizing **bank fragmentation** (breaking ties by fewest regions), stopping immediately once a zero-fragmentation solution (`frag == 0`) is found.
  * In the 1R+2R case, this splits by channel (`selector 0 8` vs `selector 1 8`) first, then splits only Ch0 at `0x240000000`—yielding 3 regions and exactly 48 unfragmented banks.

### 4.5 Timing-Outlier Tolerance Across Regions (`-n`)

Under tolerant fallback (`-n 1.0`, the default 1% outlier budget), a single misclustered address from Channel 0 landing in a Channel 1 bank set (or across a range boundary) would otherwise create a 1-element colliding fragment on the wrong side of the split.

`majority_partition_banks()` ([mapping_solver.h](mapping_solver.h#L1442-L1460)) and `majority_partition_range()` ([mapping_solver.h](mapping_solver.h#L1467-L1486)) handle this cleanly:
* If every bank set lies strictly (> 50%) on one side of a selector or range boundary and total cross-side outlier addresses stay within the budget, each entire bank set is assigned to its majority side before recursing.
* Finally, `verify_recovered_regions()` ([mapping_solver.h](mapping_solver.h#L655-L735)) re-checks the complete multi-region map against the **unmodified** original timing sets so no outlier is ever hidden or double-counted.

### 4.6 Post-Recovery Basis Alignment (`align_region_bases`)

Different regions in an asymmetric map often share the same underlying bank XOR functions, except a smaller region has fewer varying upper address bits. `align_region_bases()` ([mapping_solver.h](mapping_solver.h#L1878-L1957)) projects the richer region's GF(2) basis onto each smaller region's active varying bits; whenever the projected masks span the exact same GF(2) subspace (including any recovered hierarchy tiers), the smaller region adopts the aligned basis for consistent, readable output.

### 4.7 Cross-Region Physical Bank Aliasing (`unify_aliased_regions`)

On Intel Flex Memory (e.g., Skylake 3×16 GiB), Channel A's 64 physical banks appear in both Region 0 (dual-channel, `PA[35]=0`) and Region 2 (single-channel, `PA[35]=1`) under two different GF(2) XOR bases. `unify_aliased_regions()` ([mapping_solver.h](mapping_solver.h#L1966-L2096)) unifies them automatically:

1. For each pair of regions $`(r, t)`$ with matching `bank_count()` and at least half of `bank_count()` spanning bank sets shared across both regions, it extracts the 1-to-1 correspondence $`(c_{\text{ref}}, c_{\text{target}})`$ from each spanning set's dominant local colors.
2. Using GF(2) Gaussian elimination on differences $`(c_{\text{target}} \oplus t_0) \mapsto (c_{\text{ref}} \oplus r_0)`$, it solves for the unique invertible binary matrix $`A \in \text{GL}_m(\mathbb{F}_2)`$ and affine bias $`b \in \mathbb{F}_2^m`$ satisfying:

$$
c_{\text{ref}} = A \cdot c_{\text{target}} \oplus b
$$

3. After verifying that $`A`$ satisfies every spanning set exactly and preserves any recovered nested hierarchy tiers (`bank_group_bits`, `rank_bits`, `subchannel_bits`, `channel_bits`), it replaces `target.functions` with the $`A`$-transformed basis and sets `alias r [b]`.

---

## 5. DRAM Hierarchy Recovery on Asymmetric Maps

`recover_hierarchy()` ([mapping_solver.h](mapping_solver.h#L4964-L4993)) runs on each recovered `Region`, discovering bank groups, ranks, sub-channels, and memory controllers within every non-aliased region that has enough banks ($`\ge 4`$), and then re-runs `align_region_bases()` and `unify_aliased_regions()` so matching tiers stay aligned across regions. During live probing in `measure.cpp`, aliased regions skip redundant pairwise probing (reusing the physical bank measurements from their reference region), and `bank_id -g`, `bank_id -r`, and `bank_id -H` return unified global hierarchy IDs across aliased zones automatically.

---

## 6. Practical Usage & Verification

### CLI Recipes

```bash
# Automatic asymmetric recovery (e.g., 2x4GB 1R + 1x8GB 2R = 32 banks):
sudo ./measure -A -s 32 -g 4 -f asymmetric-map.txt

# Explicit physical ranges (combinable with -A for inner selector splits):
sudo ./measure -A -s 32 -g 4 \
  -R 0x0:0x1ffffffff -R 0x200000000:0x3ffffffff -f asymmetric-map.txt

# Offline re-solving from a saved run directory or glob:
./measure -A -I . -f asymmetric-map.txt
./measure -A -I set*.txt -f asymmetric-map.txt

# Strict zero-outlier mode (-n 0) vs. tolerant fallback (default -n 1.0):
./measure -A -n 0 -I . -f asymmetric-map.txt

# Query global bank_id (and optional -g / -r / -H hierarchy or -c cache sets):
./bank_id asymmetric-map.txt 0x240000100
```

> **Tip on `-g` / `-m`:** Allocate enough memory for the OS to touch all installed ranks and asymmetric regions (e.g., `-g 4` or larger on multi-DIMM systems), while leaving headroom so the system does not swap.

### Automated Test Coverage

`make test` validates every asymmetric DIMM path in [tests/test_mapping.cpp](tests/test_mapping.cpp) and [tests/test_cli.py](tests/test_cli.py):
* 3-DIMM / 4-rank single-bit selector split (`16 + 8 + 8 = 32` banks), including unequal bank sample populations (`24` vs `80` vs `200` samples/bank).
* Non-power-of-two physical range splits (3 GiB boundary) and combined range + selector trees.
* 9-region fragmented address-mode regression including a sparse 32 MiB remapped tail (3–8 PAs per bank).
* Asymmetric 1R + 2R dual-channel (`48` banks, rank split at `0x240000000` on Ch0 only), verifying zero-fragmentation selector-first recovery and cross-range/inter-channel outlier tolerance.
* Hashed 4-channel Xeon-style asymmetric DIMMs (`64 + 32 + 64 = 160` banks) with 2-bit and 9-bit XOR channel selectors, partial sampling (128/160 banks), and inter-channel outliers.
* Asymmetric 3-channel interleaving (`16 + 8 + 8 = 32` banks with `interleave` + `channel`) and SAD-before-TAD 3-channel Haswell-E/X99 across a 1 GiB PCI hole (`hole 0xc0000000-0xffffffff` + `interleave 3 6 0x0 raw_ch`, 48 unified banks + 12 BGs + in-hole rejection).
* Skylake-style 3-region Flex Memory (`alias <ref> [bias]` with nontrivial affine permutation + nonzero XOR bias), verifying unified 96-bank / 24-BG / 6-Rank global IDs and `write_map`/`read_map` round-tripping.
