# DRAMA++: A fast and robust DRAM address-map reverse-engineering tool

This code is based on [DRAMA](https://github.com/isec-tugraz/drama) and includes the following improvements:

- Added support for the ARM64 architecture.
- Implemented a faster GF(2) solver with polynomial-time complexity (the original version has exponential-time complexity).
- Fixed a logical bug that prevented high-order physical address bits from being considered.
- Fixed a logical bug that left the `base` address in the address pool when it should have been added to the set.
- Improved timing measurements.
- Added recovery of separate XOR mappings for asymmetric physical ranges and
  single-bit or multi-bit XOR-selected regions (e.g., hashed multi-channel
  controllers with mixed single-rank and dual-rank DIMMs), with
  zero-fragmentation splitting, cross-region basis alignment, and automatic
  cross-region physical bank aliasing (`alias`) for Intel Flex Memory.
- Added recovery of non-power-of-two N-way channel interleaving (e.g., 3-channel
  X99/Haswell-E including SAD-before-TAD `raw_ch` across PCI holes, 6-channel
  Xeon, and AMD DF4 NP2 hashed 3/5/6/10/12-channel interleaving such as EPYC
  Genoa NPS4/NPS2/NPS1) and automatic PCI/MMIO hole / base-offset normalization
  (`hole` / `offset`) for power-of-two and interleaved regions, with optional
  timing-outlier tolerance.
- Added multi-level DRAM hierarchy recovery (bank groups, ranks, sub-channels, and
  memory controllers), automatic memory-type / expected-bank-count detection
  (SPD, SMBIOS/DMI, EDAC), and a `row_size` detector.
- Additional changes for improved functionality, usability, reliability, and portability.

To see all changes, run:

```
git diff c5c83471...HEAD re/measure.cpp
```

## Usage

### Prerequisites

- Linux (x86-64 or ARM64) with a recent kernel.
- `g++` and `make` installed.
- Permission to read `/proc/self/pagemap` (often requires `sudo`).
- The tool attempts huge pages first and falls back to regular pages if unavailable.

### Build

```
cd re
make
```

This produces the `measure`, `bank_id`, and `row_size` binaries in `re/`. Run
`make test` to exercise the solver and command-line tools with synthetic
physical addresses; these tests do not require root or access to DRAM timing
measurements.

### Run

Measure DRAM bank functions and save them to `map.txt`:

```
./measure [-A] [-R <physical start:end>] [-I <file|dir>] [-P <map file>] [-b <start bit>] [-e <end bit>] [-c <cpu core>] [-r <scale factor>] [-m <memory size in MB>] [-g <memory size in GB>] [-i <outer loops>] [-j <inner loops>] [-k <samples per set>] [-s <expected sets>] [-q <sets for early quit>] [-t <threshold cycles>] [-T <val tolerance>] [-v <verbosity>] [-f <output file>] [-n <max noise pct>] [-L] [-V] [-D] [-H] [-M]
```

Notes:
- `-s`: expected sets = sum of ranks × banks over installed DIMMs
  (e.g., two 4GB single-rank DIMMs plus one 8GB dual-rank DIMM, each with
  eight banks per rank: 8 + 8 + 16 = 32). When omitted, `measure`
  auto-detects the memory type and expected bank count from Linux SPD EEPROMs,
  SMBIOS/DMI tables, or EDAC sysfs (falling back to 16 if unavailable).
- `-m`/`-g`: memory to map in MB or GB (e.g., `-m 1024` or `-g 1`). When
  omitted, `measure` automatically tunes the allocation to ~75% of available
  RAM (from `/proc/meminfo` `MemAvailable`, clamped to any cgroup v2 limit and
  capped at 128 GiB, or using a larger pre-allocated HugeTLB pool if available)
  so high physical address bits, multi-rank splits, and asymmetric regions are
  covered by default.
- `-c`: pin to a CPU core (you can also use `taskset`).
- `-r`: timing scale factor (advanced tuning).
- `-i`/`-j`: outer/inner loop counts; ARM64 may benefit from a higher `-j`.
- `-k`: target number of addresses to sample per set (default: `125`).
- `-t`: timing threshold (cycles) to override auto threshold detection (k-means
  clustering on x86, gap search on ARM64; pass `0` to force gap search or `-2`
  to force k-means).
- `-T`: validation tolerance in cycles below threshold (`0` for strict
  `timing >= threshold`; default: auto `max(1, threshold / 50)` ≈ 2%).
- `-b`/`-e`: search bit window (defaults: 5..40).
- `-q`: stop after N sets are found (useful for speeding up high-bank-count
  systems; see [re/EARLY_QUIT.md](re/EARLY_QUIT.md) for the theory and
  recommended `-q` values).
- `-v`: verbosity level.
- `-f`: output file for discovered functions (default `map.txt`).
- `-n`: maximum percentage of timing outlier addresses to tolerate as a fallback
  when strict zero-error recovery fails (`0` enforces strict exact matching;
  default: `1.0`).
- `-A`: prioritize strict asymmetric region discovery before the `-n` outlier
  fallback (and disable uniform set-size checks during live probing). Even
  without `-A`, asymmetric region discovery is now triggered automatically if
  global single-region solving fails.
- `-R`: restrict sampling and recovery to an inclusive physical address range;
  repeat for multiple non-overlapping ranges. Addresses accept hexadecimal or
  decimal values. Each range gets its own mapping. Combine with `-A` to discover
  additional partitions within these ranges.
- `-I`: solve saved same-bank address sets instead of measuring. Accepts one or
  more set files (repeatable or via trailing positional args / shell globs such
  as `-I set*.txt`) or a directory (e.g., `-I .`, automatically loading all
  numerically sorted `set<N>.txt` files inside it). This bypasses memory
  allocation, pagemap access, and CPU/priority changes; each file contains one
  physical address per line, with optional `#` comments.
- `-P`: probe DRAM hierarchy directly using an existing `map.txt` without
  re-discovering same-bank sets.
- `-L`: disable same-L1D-set filtering (enabled by default).
- `-V`: disable validation of discovered set members (enabled by default).
- `-D`: disable duplicate base-address checking across found sets.
- `-H`: disable bank-group / rank / sub-channel / channel hierarchy detection at
  the end of `measure` (enabled by default; can also be run standalone via
  `-P <map_file>`).
- `-M`: auto-detect system memory type and expected bank count, print a
  per-device summary, and exit.

When enabled, the same-L1D-set filter derives its address mask from the
selected CPU's L1 data (or unified) cache line size and number of sets in Linux
sysfs. Use `-v 2` to see the detected geometry and mask. This assumes
contiguous, un-hashed physical-address set bits and power-of-two geometry. If
the geometry cannot be read or is unsupported, the tool warns and disables the
filter.

### Outputs

- `setN.txt`: physical addresses of each discovered same-bank set.
- `map.txt`: one line per XOR function with the physical address bit indices
  (grouped under `# Bank-within-BG`, `# BG-within-rank`, `# Rank-within-subchannel`,
  `# Subchannel-within-channel`, `# Channel / memory controller`, and similar
  tier section comments when hierarchy detection succeeds). With `-A` or `-R`,
  functions are grouped under inclusive physical range headers.

### Example

Run with automatic bank-count, mapping-size, and asymmetric-region detection:

```
sudo ./measure
```

Or specify expected sets and mapping size explicitly (e.g. 1 DIMM, 1 channel, 2
ranks, 8 banks = 16 sets, mapping 1 GB):

```
sudo ./measure -s 16 -g 1
```

### Asymmetric memory

When global single-region solving fails (both strict and within the `-n` outlier
tolerance), `measure` automatically falls back to asymmetric region discovery
(range splits and single/multi-bit XOR selectors). For the 2×4GB + 1×8GB
configuration (32 banks), you can run directly or pass `-A` to prioritize strict
asymmetric discovery ahead of `-n` outlier fallback and disable uniform set-size
guards during live probing:

```sh
sudo ./measure -s 32 -g 4 -f asymmetric-map.txt
```

`-g` controls the amount allocated, not the physical address range. The OS may
place an allocation within only part of installed RAM. Increase it if necessary
to sample all ranks/regions, while leaving memory available for the OS. SPD
describes DIMM geometry; it does not specify controller region boundaries or
XOR functions, which must be recovered from measurements.

For known boundaries, pass explicit ranges instead. For example, to analyze
regions separated at physical address 8GiB, with the second ending at 16GiB:

```sh
sudo ./measure -s 32 -g 4 \
  -R 0x0:0x1ffffffff -R 0x200000000:0x3ffffffff -f asymmetric-map.txt
```

These are example boundaries, not boundaries inferred from the SPD dump. The
map format is:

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

Interleaved regions also include `selector VALUE BIT...` lines before their
functions. A region matches when the address is in its range **and** the XOR of
each selector's bits equals its value. For example, the following describes
three regions selected by PA6 and PA16, with 16, 8, and 8 local bank codes:

```text
[0x0-0x3ffffffff]
selector 0 6
selector 0 16
14 19
15 20
17 21
18 22

[0x0-0x3ffffffff]
selector 0 6
selector 1 16
14 18
15 19
17 20

[0x0-0x3ffffffff]
selector 1 6
14 17
15 18
16 19
```

### Non-power-of-two channel interleaving (e.g., 3-channel X99 / 6-channel Xeon)

Memory controllers with a non-power-of-two number of channels (such as 3×4GB on
a quad-channel Haswell-E/X99 board) interleave across channels using modulo and
integer division by `WAYS` after subtracting any PCI MMIO hole offset (`DA`):

- `channel = ((DA - OFFSET) >> SHIFT) % WAYS` (or `((PA - OFFSET) >> SHIFT) % WAYS` when `raw_ch` is set)
- `CA = ((((DA - OFFSET) >> SHIFT) / WAYS) << SHIFT) | ((DA - OFFSET) & ((1 << SHIFT) - 1))`

The recovered map represents this with an `interleave WAYS SHIFT [OFFSET] [raw_ch]`
line (and an optional `channel C` line when channels have different DIMM
geometries), followed by the intra-channel XOR functions over `CA` bits. On
SAD-before-TAD controllers such as Intel Haswell-E/X99 across a 1 GiB PCI hole
(`0x40000000 / 64 ≡ 1 mod 3`), `raw_ch` indicates that channel selection runs on
raw `PA` while `CA` divides the hole-subtracted `DA`, unifying low and high RAM
into a single 48-bank region:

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

`bank_id` automatically evaluates `hole`, `interleave` (including `raw_ch`), and
`channel` directives, rejects in-hole MMIO addresses, and assigns
`WAYS × 2^(number of functions)` disjoint bank IDs to a symmetric interleaved
region (or `2^(number of functions)` per channel-specialized region).

For AMD Data Fabric 4 (DF4) non-power-of-two hashed interleaving (such as EPYC
Genoa `DF4_NPS4_3CHAN_HASH`, `DF4_NPS2_6CHAN_HASH`, `DF4_NPS1_12CHAN_HASH`,
`DF4_NPS2_5CHAN_HASH`, and `DF4_NPS1_10CHAN_HASH`), `measure` automatically
recovers the DF4 hash control mask `CTL` (`bit0 = 64K`, `bit1 = 2M`,
`bit2 = 1G`), optional PCI `hole` or NUMA base `OFFSET`, and normalized UMC
XOR functions, emitting `interleave WAYS 14 OFFSET df4_hash CTL`:

```text
[0x0-0xffffffffffffffff]
hole 0x80000000-0xffffffff
interleave 3 14 0x0 df4_hash 0x7
11 20 25 30
12 21 26 31
9 22 27 32
13 24 29 34
```

### PCI/MMIO holes and base offsets

On systems with a PCI/MMIO hole (e.g., a 2 GiB hole at `0x80000000-0xffffffff`
on AMD Zen 5 DDR5), memory controllers subtract the hole size from physical
addresses above 4 GiB before applying XOR bank hashes. When sampled addresses
span multiple GiB regions, `measure` automatically detects this normalization
(without needing `-A`) and emits either `hole START-END` (when samples sit on
both sides of the hole) or `offset BYTES` (when all samples lie above it):

```text
[0x0-0xffffffffffffffff]
hole 0x80000000-0xffffffff
8
19
12 21 26 31
9 22 27 32
10 23 28 33
13 24 29 34
11 20 25 30 35
6 9 10 11 12 13
```

See [re/PCI_HOLE_ADDRESSING.md](re/PCI_HOLE_ADDRESSING.md) for details on the
`PA -> DA -> bank_id` conversion.

### Offline solving and `bank_id`

To solve existing timing sets from **one measurement run** without repeating
measurements, pass a directory or shell glob to `-I`:

```sh
./measure -A -I . -f asymmetric-map.txt
./measure -A -I set*.txt -f asymmetric-map.txt
```

Do not combine stale `setN.txt` files from different runs. Recovery verifies
that every sampled address within each region has its set's local bank code
(within any `-n` outlier budget), and that distinct sets in that region have
distinct codes. Recovery failure returns a nonzero status and leaves the
existing map file untouched. Small bank fragments, including single addresses,
are allowed when the region as a whole provides enough equations: at least
eight nonzero same-bank differences and at least as many as there are varying
address bits in the search window. All fragments still have to satisfy the
recovered functions and have distinct codes.

Region discovery searches single address-bit selectors, multi-bit linear XOR
selectors derived from the parent GF(2) nullspace (for hashed channel/DIMM
interleaving), and physical boundaries inferred from gaps between sampled
addresses (up to 512 boundary candidates per node), preferring zero-fragmentation
partitions (separating intact channels before splitting a multi-rank channel),
strongly aligned boundaries, and lower-weight selectors when the evidence is
similar. Under `-n` outlier tolerance, majority partitioning keeps isolated
timing outliers from creating spurious fragments across split boundaries, and
equivalent GF(2) bases are aligned across regions after recovery. The search
allows eight splits along each path, 16 output regions, and up to 256 search
nodes per input range. Use `-R` for known boundaries. Without `-R`, automatic
output starts from the full `[0x0-0xffffffffffffffff]` range (bounding to the
4KiB-rounded sampled envelope only when non-power-of-two `interleave` detects a
non-zero offset, or raising the lower bound when `offset` is inferred); it does
not establish the mapping of unsampled RAM (aside from PCI/MMIO holes inferred
via `hole`/`offset`). Recovered boundaries are hypotheses supported by samples;
measurements close to a boundary or explicit `-R` ranges are needed to establish
its exact location. Capture both output streams to include recovery errors in a
log:

```sh
sudo ./measure -A -s 32 -g 4 -v 2 -f asymmetric-map.txt > log.txt 2>&1
```

Look up an address using either a legacy flat map or a region map:

```sh
./bank_id asymmetric-map.txt 0x123456780
./bank_id -g asymmetric-map.txt 0x123456780  # Also print bank-group ID
./bank_id -r asymmetric-map.txt 0x123456780  # Also print rank ID
./bank_id -H asymmetric-map.txt 0x123456780  # Also print BG, sub-channel, channel IDs
./bank_id -c asymmetric-map.txt 0x123456780  # Also print L1D/L2/L3 cache set indices
```

`bank_id` selects the matching region, applies any `hole`/`offset` and
`interleave` transforms to obtain the normalized DRAM address, and evaluates
the region's XOR functions. Non-aliased regions receive disjoint bank-code
spaces using cumulative offsets of each region's `bank_count()`
(`2^(number of functions)`, or `WAYS × 2^(number of functions)` for symmetric
interleaved regions). When a physical channel spans multiple addressing regimes
(e.g., Intel Flex Memory where Channel A appears in both a dual-channel zone
and a single-channel zone), `measure` emits `alias <ref_region_idx> [xor_bias]`
on the second region so `bank_id` reuses the referenced region's global bank,
bank-group, rank, sub-channel, and channel IDs (applying the optional XOR bias
to the local code) without double-counting spanning physical banks. Bank codes
are inferred labels, not controller bank numbers; their ordering can change
between recoveries. Unmatched, in-hole, or ambiguously matched addresses are
errors. The older `region` / `selector` file format is also accepted.

### Design Documentation

- [re/ASYMMETRIC_DIMMS.md](re/ASYMMETRIC_DIMMS.md): Multi-region modeling, automatic partitioning, and asymmetric DIMM recovery.
- [re/PCI_HOLE_ADDRESSING.md](re/PCI_HOLE_ADDRESSING.md): `PA -> DA -> bank_id` translation with PCI/MMIO holes and base offsets.
- [re/HIERARCHY.md](re/HIERARCHY.md): Automatic bank-group, rank, sub-channel, and memory-controller hierarchy recovery.
- [re/PAIRED_BL16_VS_BL32.md](re/PAIRED_BL16_VS_BL32.md): Paired 32-bit BL16 vs. independent 16-bit BL32 LPDDR4/4X/5 organizations and `row_size` detection.
- [re/L1D_SET_CONFLICT.md](re/L1D_SET_CONFLICT.md): L1D cache-set conflict serialization in DRAMA timing loops and mitigation in `measure` and `row_size`.
- [re/EARLY_QUIT.md](re/EARLY_QUIT.md): Complexity analysis, birthday-bound theory, benchmarks, and practical guidelines for early-quit bank discovery (`-q`).

## DRAM Bank Map Database
See: [Found-DRAM-BankMap.md](./Found-DRAM-BankMap.md) for examples of discovered DRAM bank-mapping functions.

## Speed Comparison

| Platform | DRAMA | DRAMA++ |
|-----------------------|------------|----------|
| Xeon E3-1220 v5 (64 banks) | 54.5s<sup>1</sup> | 3.4s<sup>2</sup> |
| Raspberry Pi 4 (8 banks) | N/A | 0.6s |

- <sup>1</sup> DRAMA option used: `-s 64 -n 10` (the default `n=5000` took more than 10 minutes and did not recover the map).
- <sup>2</sup> DRAMA++ option used: `-s 64` (manually setting a threshold such as `-t 300` can make it even faster and more reliable).

## Limitations
Each recovered region must have a linear or affine XOR mapping over the selected
physical address bits (after optional `hole`/`offset` normalization and/or N-way
channel de-interleaving). Automatic partitioning supports contiguous ranges,
PCI/MMIO holes and base offsets, N-way modulo channel interleaving, and
single-bit or multi-bit linear XOR selectors; arbitrary nonlinear selectors and
excessively noisy or mislabeled timing sets may prevent recovery. The map is
validated against supplied samples, so sufficient address diversity and coverage
remain necessary.

## Citation

If you use this tool, please cite:

    @inproceedings{sullivan2026rtas,
        title = {{Per-Bank Memory Bandwidth Regulation for Predictable and Performant Real-Time Systems}},
        author = {Connor Sullivan and Amin Mamandipoor and Cole Strickler and Heechul Yun},
        booktitle = {IEEE Real-Time and Embedded Technology and Applications Symposium (RTAS)},
        year = {2026},
        month = {May}
    }
