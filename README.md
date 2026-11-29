# DRAMA++: A fast and robust DRAM address-map reverse-engineering tool

This code is based on [DRAMA](https://github.com/isec-tugraz/drama) and includes the following improvements:

- Added support for the ARM64 architecture.
- Implemented a faster GF(2) solver with polynomial-time complexity (the original version has exponential-time complexity).
- Fixed a logical bug that prevented high-order physical address bits from being considered.
- Fixed a logical bug that left the `base` address in the address pool when it should have been added to the set.
- Improved timing measurements.
- Added recovery of separate XOR mappings for asymmetric physical ranges and
  single-bit or multi-bit XOR-selected regions (e.g., hashed multi-channel
  controllers with mixed single-rank and dual-rank DIMMs).
- Added recovery of non-power-of-two N-way channel interleaving (e.g., 3-channel
  X99/Haswell-E and 6-channel Xeon) with automatic PCI-hole offset discovery and
  optional timing-outlier tolerance.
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

This produces the `measure` and `bank_id` binaries in `re/`. Run `make test`
to exercise the solver and command-line tools with synthetic physical addresses;
these tests do not require root or access to DRAM timing measurements.

### Run

Measure DRAM bank functions and save them to `map.txt`:

```
./measure [-A] [-R <physical start:end>] [-I <set file>] [-b <start bit>] [-e <end bit>] [-c <cpu core>] [-r <scale factor>] [-m <memory size in MB>] [-g <memory size in GB>] [-i <outer loops>] [-j <inner loops>] [-s <expected sets>] [-q <sets for early quit>] [-t <threshold cycles>] [-T <val tolerance>] [-v <verbosity>] [-f <output file>] [-n <max noise pct>] [-L] [-V]

```

Notes:
- `-s`: expected sets = sum of ranks × banks over installed DIMMs
  (e.g., two 4GB single-rank DIMMs plus one 8GB dual-rank DIMM, each with
  eight banks per rank: 8 + 8 + 16 = 32).
- `-m`/`-g`: memory to map. (e.g., `-m 1024` or `-g 1` for 1024MB or 1GB, respectively).
- `-c`: pin to a CPU core (you can also use `taskset`).
- `-r`: timing scale factor (advanced tuning).
- `-i`/`-j`: outer/inner loop counts; ARM64 may benefit from a higher `-j`.
- `-t`: timing threshold (cycles) to override auto gap detection.
- `-T`: validation tolerance in cycles below threshold (`0` for strict
  `timing >= threshold`; default: auto `max(1, threshold / 50)` ≈ 2%).
- `-b`/`-e`: search bit window (defaults: 5..40).
- `-q`: stop after N sets are found.
- `-v`: verbosity level.
- `-f`: output file for discovered functions (default `map.txt`).
- `-n`: maximum percentage of timing outlier addresses to tolerate as a fallback
  when strict zero-error recovery fails (`0` enforces strict exact matching;
  default: `1.0`).
- `-A`: automatically partition the sampled physical addresses when one XOR
  mapping cannot distinguish all measured banks.
- `-R`: restrict sampling and recovery to an inclusive physical address range;
  repeat for multiple non-overlapping ranges. Addresses accept hexadecimal or
  decimal values. Each range gets its own mapping. Combine with `-A` to discover
  additional partitions within these ranges.
- `-I`: read a saved same-bank address set instead of measuring. Repeat once per
  input set. This bypasses memory allocation, pagemap access, and CPU/priority
  changes; each file contains one physical address per line, with optional `#`
  comments. Only files explicitly passed to `-I` are read.
- `-L`: disable same-L1D-set filtering (enabled by default).
- `-V`: disable validation of discovered set members (enabled by default).

When enabled, the same-L1D-set filter derives its address mask from the
selected CPU's L1 data (or unified) cache line size and number of sets in Linux
sysfs. Use `-v 2` to see the detected geometry and mask. This assumes
contiguous, un-hashed physical-address set bits and power-of-two geometry. If
the geometry cannot be read or is unsupported, the tool warns and disables the
filter.

### Outputs

- `setN.txt`: physical addresses of each discovered same-bank set.
- `map.txt`: one line per XOR function with the physical address bit indices.
  With `-A` or `-R`, functions are grouped under inclusive physical range headers.

### Example

1 DIMM, 1 channel, 2 ranks, 8 banks (16 sets), mapping 1 GB:

```
sudo ./measure -s 16 -g 1
```

### Asymmetric memory

For the 2×4GB + 1×8GB configuration (32 banks), enable region discovery:

```sh
sudo ./measure -A -s 32 -g 4 -f asymmetric-map.txt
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
integer division by `WAYS` after subtracting any PCI MMIO hole offset:

- `channel = ((PA - OFFSET) >> SHIFT) % WAYS`
- `CA = ((((PA - OFFSET) >> SHIFT) / WAYS) << SHIFT) | ((PA - OFFSET) & ((1 << SHIFT) - 1))`

The recovered map represents this with an `interleave WAYS SHIFT OFFSET` line
(and an optional `channel C` line when channels have different DIMM geometries),
followed by the intra-channel XOR functions over `CA` bits:

```text
[0x10f1c3000-0x27e369fff]
interleave 3 6 0x40000000
6 20
17 21
18 22
19 23
```

`bank_id` automatically evaluates `interleave` and `channel` directives and
assigns `WAYS × 2^(number of functions)` disjoint bank IDs to a symmetric
interleaved region (or `2^(number of functions)` per channel-specialized region).

To solve existing timing sets without repeating measurements, explicitly list
the files from **one measurement run**:

```sh
args=()
for n in {1..32}; do args+=(-I "set${n}.txt"); done
./measure -A "${args[@]}" -f asymmetric-map.txt
```

Do not combine stale `setN.txt` files from different runs. Recovery verifies
that every sampled address within each region has its set's local bank code,
and that distinct sets in that region have distinct codes. Recovery failure
returns a nonzero status and leaves the existing map file untouched. Small bank
fragments, including single addresses, are allowed when the region as a whole
provides enough equations: at least eight nonzero same-bank differences and at
least as many as there are varying address bits in the search window. All
fragments still have to satisfy the recovered functions and have distinct codes.
Region discovery searches single address-bit selectors, multi-bit linear XOR
selectors derived from the parent GF(2) nullspace (for hashed channel/DIMM
interleaving), and physical boundaries inferred from gaps between sampled
addresses (up to 512 boundary candidates per node), preferring strongly aligned
boundaries and lower-weight selectors when the evidence is similar.
The search allows eight splits along each path, 16 output regions, and up to
256 search nodes per input range. Use `-R` for known boundaries. Without
`-R`, automatic output covers the sampled address envelope rounded to 4KiB;
it does not establish the mapping of unsampled RAM or locate reserved holes.
Recovered boundaries are hypotheses supported by samples; measurements close
to a boundary or explicit `-R` ranges are needed to establish its exact location.
Capture both output streams to include recovery errors in a log:

```sh
sudo ./measure -A -s 32 -g 4 -v 2 -f asymmetric-map.txt > log.txt 2>&1
```

Look up an address using either a legacy flat map or a region map:

```sh
./bank_id asymmetric-map.txt 0x123456780
./bank_id -c asymmetric-map.txt 0x123456780  # Also print cache set indices
```

`bank_id` selects the matching region and applies its functions to the original
physical address. It gives regions disjoint bank-code spaces using cumulative
offsets of `2^(number of functions)`. Bank codes are inferred labels, not
controller bank numbers; their ordering can change between recoveries. Regions
are labeled independently, including when a physical bank spans two ranges.
Unmatched or ambiguously matched addresses are errors. The older `region` /
`selector` file format is also accepted.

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
physical address bits (or after N-way channel de-interleaving). Automatic
partitioning supports contiguous ranges, N-way modulo channel interleaving, and
single-bit or multi-bit linear XOR selectors; arbitrary nonlinear selectors and
excessively noisy or mislabeled timing sets may prevent recovery. The map is
validated against supplied samples, so sufficient address diversity and coverage
remain necessary. The standalone Python `gf2_bank_solver.py` remains a
uniform-mapping solver; use `measure -A -I` for asymmetric offline recovery.

## Citation

If you use this tool, please cite:

    @inproceedings{sullivan2026rtas,
        title = {{Per-Bank Memory Bandwidth Regulation for Predictable and Performant Real-Time Systems}},
        author = {Connor Sullivan and Amin Mamandipoor and Cole Strickler and Heechul Yun},
        booktitle = {IEEE Real-Time and Embedded Technology and Applications Symposium (RTAS)},
        year = {2026},
        month = {May}
    }
