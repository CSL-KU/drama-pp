# Physical-to-Bank Address Translation with PCI/MMIO Holes

**Reference Platform:** AMD Ryzen 9 9900X (Zen 5, AM5), 64 GiB DDR5 (2 × 32 GiB dual-rank DIMMs, 4 × 32-bit sub-channels, 256 banks)  
**Scope:** Converting system physical addresses (`PA`) to DRAM bank indices on platforms whose physical address space contains a PCI/MMIO hole or base-address offset, and how `drama++` represents and automatically recovers these mappings ([bank_mapping.h](bank_mapping.h), [mapping_solver.h](mapping_solver.h), [measure.cpp](measure.cpp), [bank_id.cpp](bank_id.cpp)).

---

## 1. Why a PCI/MMIO Hole Breaks Raw-PA XOR Hashing

On x86-64 (and many ARM64) systems, firmware reserves a contiguous **PCI/MMIO hole** below 4 GiB—typically `[H_start, 0xffffffff]`—for PCIe configuration space, GPU BARs, APICs, and platform MMIO. DRAM that would have resided in `[H_start, 4 GiB)` is hoisted above 4 GiB (`0x100000000`):

```text
System Physical Address (PA)                      Normalized DRAM Address (DA)
────────────────────────────                      ────────────────────────────
0x0000000000 ──┐                                  0x0000000000 ──┐
               │ Low DRAM (2 GiB)                                │ Low DRAM (2 GiB)
0x007fffffff ──┘                                  0x007fffffff ──┘
0x0080000000 ──┐                                  0x0080000000 ──┐
               │ PCI / MMIO Hole (2 GiB)                         │
0x00ffffffff ──┘   (not backed by DRAM)                          │ High DRAM (62 GiB)
0x0100000000 ──┐                     PA - 2 GiB                  │ (hoisted above 4 GiB)
               │ High DRAM (62 GiB)  ──────────►                 │
0x107fffffff ──┘                                  0x0fffffffff ──┘
```

Inside the memory controller (AMD Data Fabric / UMC, Intel IMC / TAD), the hole is **removed first** to obtain a contiguous **normalized DRAM address (`DA`)**. Channel, rank, bank-group, bank, row, and column XOR hash functions operate on **`DA`**, not on raw `PA`.

### Non-Linearity of Binary Borrow Over GF(2)

Subtracting a hole size $`H_{\text{size}}`$ (for example, $`2\text{ GiB} = 2^{31} = \text{0x80000000}`$) is **not linear over $`\mathbb{F}_2`$** whenever the bit at $`\log_2(H_{\text{size}})`$ varies:

* When $`\text{PA} \ge 4\text{ GiB}`$ and **bit 31 = 1**: subtracting $`2^{31}`$ flips bit 31 with **no borrow** into bits 32+.
* When $`\text{PA} \ge 4\text{ GiB}`$ and **bit 31 = 0**: subtracting $`2^{31}`$ flips bit 31 **and borrows from bit 32**, cascading into bits 33, 34, 35, … whenever consecutive upper bits are 0.

Because DDR5 memory controllers commonly fold upper row bits (such as bits 30–35) into the bank hash functions, evaluating XOR masks on raw `PA` fails across multi-GiB address ranges:

* Within a **single 1 GiB hugepage**, bits 30–35 are constant across all addresses, so the borrow is a fixed constant and raw-`PA` recovery appears linear—yielding a **truncated** map missing bits 30–35.
* Across **4 KiB pages or multi-GiB mappings**, bits 31–35 vary, exposing the borrow and breaking raw-`PA` GF(2) linearity (up to ~46% mismatch on functions containing bit 32).

---

## 2. General Physical-to-Bank Conversion Pipeline

For any platform with a PCI/MMIO hole $`[H_{\text{start}}, H_{\text{end}}]`$ (where $`T = H_{\text{end}} + 1`$ and $`H_{\text{size}} = T - H_{\text{start}}`$), translating a physical address `PA` to a bank index requires three steps:

```mermaid
flowchart LR
    PA["System Physical Address (PA)"] --> V{"In hole?<br/>H_start <= PA <= H_end"}
    V -- "Yes" --> ERR["Invalid (MMIO / non-DRAM)"]
    V -- "No" --> N["Normalize PA -> DA<br/>DA = (PA >= T) ? (PA - H_size) : PA"]
    N --> I["Optional Interleave<br/>ch = (DA >> s) % W<br/>DA' = compact(DA)"]
    I --> X["Evaluate k XOR Masks on DA'<br/>b_i = parity(DA' & M_i)"]
    X --> B["Bank Index<br/>bank_id = sum(b_i << i)"]
```

### Step 1 — Range & Hole Check
Verify `PA` falls within the region `[first, last]` and is **not** inside the MMIO hole:
* Reject if $`H_{\text{start}} \le \text{PA} \le H_{\text{end}}`$ (in-hole address; not DRAM).
* For an unconditional base/TAD offset (`offset S`, used when only memory above a hole or TAD base is mapped), reject if $`\text{PA} < S`$.

### Step 2 — Normalize `PA` to `DA`
Remove the hole shift before any bit extraction or XORing:

$$
\text{DA} = \begin{cases}
\text{PA} & \text{if } \text{PA} \lt H_{\text{start}} \\
\text{PA} - H_{\text{size}} & \text{if } \text{PA} \ge T
\end{cases}
$$

*(On systems with multiple disjoint MMIO holes or multiple TAD windows, subtract the cumulative size of all holes below `PA`, i.e., apply the TAD region's base offset.)*

### Step 3 — Evaluate Interleave (if any) and XOR Functions on `DA`

**1. Optional non-power-of-two channel interleave** (e.g., 3-channel or 6-channel platforms with ways $`W`$ and granularity shift $`s`$):

$$
\text{ch} = \left\lfloor \frac{A_{\text{ch}}}{2^s} \right\rfloor \bmod W, \qquad
\text{DA}' = \left\lfloor \frac{\lfloor \text{DA} / 2^s \rfloor}{W} \right\rfloor \cdot 2^s + (\text{DA} \bmod 2^s)
$$

where $`A_{\text{ch}} = \text{PA}`$ on SAD-before-TAD controllers (`interleave ... raw_ch`, such as Intel Haswell-E/X99 across a 1 GiB PCI hole where $`2^{30}/64 \equiv 1 \pmod 3`$) and $`A_{\text{ch}} = \text{DA}`$ otherwise. *(For standard power-of-two systems, $`\text{DA}' = \text{DA}`$.)*

**2. XOR bank hash evaluation:** Given $`k`$ linearly independent bit masks $`M_0, \dots, M_{k-1}`$:

$$
b_i = \bigoplus_{j \in M_i} \left(\left\lfloor \frac{\text{DA}'}{2^j} \right\rfloor \bmod 2\right)
$$

**3. Pack into a bank index:**

$$
\text{bank} = \sum_{i=0}^{k-1} b_i \cdot 2^i \in [0, 2^k - 1]
$$

*(With non-power-of-two interleaving: $`\text{bank} = \text{ch} \cdot 2^k + \sum_{i=0}^{k-1} b_i \cdot 2^i`$.)*

> **Note on bank numbering:** Software timing side-channels recover the $`k`$-dimensional GF(2) subspace $`V_{\text{bank}}`$ up to an invertible linear transformation over $`\mathbb{F}_2`$. Whether two addresses map to the **same physical bank** (row-buffer conflict equivalence class) is basis-invariant; the integer label `0 .. 2^k - 1` depends on the chosen basis in `map.txt`.

---

## 3. Case Study: AMD Ryzen 9 9900X (64 GiB DDR5, 256 Banks)

### 3.1 Why 256 Banks?

Unlike DDR4 (one 64-bit channel per DIMM), **each DDR5 DIMM is split into two independent 32-bit sub-channels** (Channel A and Channel B) with independent command/address buses and bank state machines:

$$
2\text{ DIMMs} \times 2\text{ sub-channels/DIMM} \times 2\text{ ranks/DIMM} \times 32\text{ banks/rank} = 256\text{ independent banks}\;(2^8)
$$

### 3.2 Recovered Mapping (`map.txt`)

Running `drama++` automatically recovers the 2 GiB PCI/MMIO hole (`0x80000000–0xffffffff`) and all 8 full 35-bit XOR functions in a single unified 256-bank region:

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

Explicitly, for any DRAM address `PA` (`PA < 0x80000000` or `PA >= 0x100000000`):

**1. Normalize:**

$$
\text{DA} = \begin{cases}
\text{PA} & \text{if } \text{PA} \lt \text{0x80000000} \\
\text{PA} - \text{0x80000000} & \text{if } \text{PA} \ge \text{0x100000000}
\end{cases}
$$

**2. Compute the 8 bits of `bank_id` (LSB0 bit numbering):**

| `bank_id` bit | XOR equation on `DA` | Hex mask |
| :---: | :--- | :--- |
| `b0` | `DA[8]` | `0x000000100` |
| `b1` | `DA[19]` | `0x000080000` |
| `b2` | `DA[12] ^ DA[21] ^ DA[26] ^ DA[31]` | `0x084201000` |
| `b3` | `DA[9]  ^ DA[22] ^ DA[27] ^ DA[32]` | `0x108400200` |
| `b4` | `DA[10] ^ DA[23] ^ DA[28] ^ DA[33]` | `0x210800400` |
| `b5` | `DA[13] ^ DA[24] ^ DA[29] ^ DA[34]` | `0x421002000` |
| `b6` | `DA[11] ^ DA[20] ^ DA[25] ^ DA[30] ^ DA[35]` | `0x842100800` |
| `b7` | `DA[6]  ^ DA[9]  ^ DA[10] ^ DA[11] ^ DA[12] ^ DA[13]` | `0x000003e40` |

### 3.3 Worked Examples

| Scenario | Raw `PA` | Normalized `DA` | `bank_id` | Notes |
| :--- | :--- | :--- | :---: | :--- |
| Low RAM (`< 2 GiB`) | `0x02a621600` | `0x02a621600` | `248` (`0b11111000`) | Below hole: `DA = PA` |
| High RAM (`bit 31 = 1`) | `0x2b8b05000` | `0x238b05000` | `248` (`0b11111000`) | Same physical DRAM bank as `0x02a621600` |
| High RAM (`bit 31 = 0`) | `0xb291fbcc0` | `0xaa91fbcc0` | `234` (`0b11101010`) | Subtracting `0x80000000` borrows into bit 32; raw `PA` would wrongly give `230` (`0b11100110`) |
| Inside hole | `0x080000000` | — | *invalid* | Rejected (PCI/MMIO hole, not DRAM) |

---

## 4. Reference Implementations

### C / C++

```c
#include <stdint.h>

// Generic single-hole PA -> bank_id translation.
// Returns -1 if `pa` lies inside [hole_first, hole_last].
int pa_to_bank_generic(uint64_t pa,
                       uint64_t hole_first, uint64_t hole_last,
                       const uint64_t *masks, int num_masks) {
    if (hole_last >= hole_first && pa >= hole_first && pa <= hole_last)
        return -1; // inside PCI/MMIO hole

    const uint64_t hole_size = (hole_last - hole_first) + 1;
    const uint64_t da = (pa > hole_last) ? (pa - hole_size) : pa;

    int bank = 0;
    for (int i = 0; i < num_masks; i++)
        bank |= __builtin_parityll(da & masks[i]) << i;
    return bank;
}

// Specialized for AMD Ryzen 9 9900X (64 GiB DDR5, 2 GiB hole at 0x80000000-0xffffffff).
int pa_to_bank_ryzen9900x(uint64_t pa) {
    static const uint64_t masks[8] = {
        (1ULL << 8),
        (1ULL << 19),
        (1ULL << 12) | (1ULL << 21) | (1ULL << 26) | (1ULL << 31),
        (1ULL << 9)  | (1ULL << 22) | (1ULL << 27) | (1ULL << 32),
        (1ULL << 10) | (1ULL << 23) | (1ULL << 28) | (1ULL << 33),
        (1ULL << 13) | (1ULL << 24) | (1ULL << 29) | (1ULL << 34),
        (1ULL << 11) | (1ULL << 20) | (1ULL << 25) | (1ULL << 30) | (1ULL << 35),
        (1ULL << 6)  | (1ULL << 9)  | (1ULL << 10) | (1ULL << 11) | (1ULL << 12) | (1ULL << 13),
    };
    return pa_to_bank_generic(pa, 0x80000000ULL, 0xffffffffULL, masks, 8);
}
```

### Python

```python
MASKS_RYZEN9900X = [
    [8],
    [19],
    [12, 21, 26, 31],
    [9, 22, 27, 32],
    [10, 23, 28, 33],
    [13, 24, 29, 34],
    [11, 20, 25, 30, 35],
    [6, 9, 10, 11, 12, 13],
]

def pa_to_bank(pa: int, hole_first: int = 0x80000000, hole_last: int = 0xFFFFFFFF,
               masks=MASKS_RYZEN9900X) -> int:
    if hole_first <= pa <= hole_last:
        raise ValueError(f"0x{pa:x} lies inside PCI/MMIO hole [0x{hole_first:x}-0x{hole_last:x}]")
    da = pa - (hole_last - hole_first + 1) if pa > hole_last else pa
    bank = 0
    for i, bits in enumerate(masks):
        parity = 0
        for b in bits:
            parity ^= (da >> b) & 1
        bank |= parity << i
    return bank
```

---

## 5. Representation & Usage in `drama++`

### Map Directives ([bank_mapping.h](bank_mapping.h#L117-L140))

`drama++` represents address normalization with `AddressOffset` on each `Region`, serialized directly after the `[first-last]` region header:

| Directive | Meaning | Valid `PA` domain | Transform `PA -> DA` |
| :--- | :--- | :--- | :--- |
| `hole START-END` | Inclusive MMIO hole `[START, END]` | `PA < START` or `PA > END` | `PA > END ? PA - (END - START + 1) : PA` |
| `offset BYTES` | Unconditional base/TAD subtraction | `PA >= BYTES` | `PA - BYTES` |
| `interleave W S [O] raw_ch` | SAD-before-TAD modulo interleave paired with `hole` | Valid for `hole` and `DA >= O` | Channel from raw `PA`; `CA` divides hole-adjusted `DA` |

* **`hole`** is emitted automatically when sampled addresses exist on **both sides** of a physical gap (keeping low and high RAM unified in one bank-ID space).
* **`offset`** is emitted automatically when all sampled addresses lie **above** the hole/TAD base (e.g., `[0x100000000-0xffffffffffffffff]` with `offset 0x80000000`).
* **`raw_ch`** is appended automatically to `interleave` when a modulo-interleaved platform straddles a PCI hole whose size is not divisible by $`W \cdot 2^s`$ (such as Intel Haswell-E/X99 with `hole 0xc0000000-0xffffffff` and `interleave 3 6 0x0 raw_ch`).

### Automatic Recovery & CLI Tools

No extra flags are needed—`try_interleave()` (Mode 1a, [mapping_solver.h](mapping_solver.h#L812-L876)) and `try_address_offset()` ([mapping_solver.h](mapping_solver.h#L1045-L1200)) run automatically inside `discover()` whenever raw-`PA` GF(2) recovery fails:

```bash
# Online measurement + automatic hole/offset recovery:
sudo ./measure -s 256 -k 50

# Offline recovery from a directory of set*.txt files or a shell glob:
./measure -I . -f map.txt
./measure -I set*.txt -f map.txt

# Query the bank index (and optional hierarchy / cache sets) for any physical address:
./bank_id map.txt 0x2a621600      # -> 0x2a621600 248
./bank_id map.txt 0x2b8b05000     # -> 0x2b8b05000 248
./bank_id map.txt 0xb291fbcc0     # -> 0xb291fbcc0 234
./bank_id map.txt 0x80000000      # -> Error: physical address is outside the mapped regions
```
