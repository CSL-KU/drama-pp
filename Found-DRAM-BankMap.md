
## Dell XPS-13/i5-6200U (Skylake, LPDDR3 2x4 GB, 2 ch x 2rk x 8 bk = 32 banks)

	# Bank-within-channel (4 bits)
	14 18
	15 19
	16 20
	17 21
	
	# Channel / memory controller (1 bit)
	8 9 12 13 18 19


## Toshiba PORTEGE R835P-56X (Sandybridge)

	14 18
	15 19
	16 20
	17 21

## Dell E6420/i5-2520M (Sandybridge, DDR3 2x4GB, 2 ch x 2 rk x 8 bk = 32 banks)

	# Bank-within-channel (4 bits)
	14 18
	15 19
	16 20
	17 21 33
	
	# Channel / memory controller (1 bit)
	6

## Intel Xeon W3553 (Nehalem, 2xdimms) 

	13
	14
	16
	20
	21

## Intel Xeon E3-1220 v5 (Skylake, 4xdimms, 1 dimm = DDR4 4GB)

	7 14
	15 19
	16 20
	17 21
	18 22
	8 9 12 13 15 18

## Intel Xeon E5-2608L v3 (Haswell-EP, DDR4 4x8GB, 4 ch x 1 rk x 16 bk = 64 banks)

	# Bank-within-channel (4 bits)
	6 22
	19 23
	20 24
	21 25
	
	# Channel / memory controller (2 bits)
	7 12 14 16 18 20 22 24 26
	8 13 15 17 19 21 23 25 27


## Intel Core i7-5930K (Haswell-E, DDR4 4x4GB, 4ch x 1rk x 16bk = 64 banks)

	# Bank-within-BG (2 bits)
	20 24
	21 25
	
	# BG-within-channel (2 bits)
	6 22
	19 23
	
	# Channel / memory controller (2 bits)
	7 12 14 16 18 20 22 24 26
	8 13 15 17 19 21 23 25 27

## Raspberry Pi Zero 2 (Cortex-A53, LPDDR2, 512MB)

	12
	13
	14

## Raspberry Pi 4 (Cortex-A72, LPDDR4, 2GB)

	12
	13
	14

## Raspberry Pi 5 (Cortex-A76, 32bit LPDDR4X, 4GB)

SDRAM_BANKLOW = 4:

	# Bank-within-rank (3 bits)
	12
	13
	14
	
	# Rank (1 bit)
	31


## Raspberry Pi 5 (Cortex-A76, 32bit LPDDR4X, 8GB)

SDRAM_BANKLOW = 1 (default):

	# Bank-within-rank (3 bits)
	12
	30
	31
	
	# Rank (1 bit)
	32


## Raspberry Pi 5 (Cortex-A76, 32bit LPDDR4X, 16GB)

SDRAM_BANKLOW = 1 (default):

	# Bank-within-rank (3 bits)
	12
	31
	32
	
	# Rank (1 bit)
	33


## AMD/Xilinx KRIA KR260/ZCU102 (Cortex-A53, 64bit DDR4, 4GB)

	6
	14
	15

## NVIDIA Jetson TX1 (Cortex-A57, 64bit LPDDR4, 4GB, 32 banks)

	# Bank-within-rank (3 bits)
	13 19 20 21 24 25 26 28
	10 12 14 16 17 21 25 27 28
	10 11 13 15 16 20 22 24 25 29
	
	# Rank-within-channel (1 bit)
	31
	
	# Channel / memory controller (1 bit)
	10 13 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31

## NVIDIA Jetson TX2 (Cortex-A57, 128bit LPDDR4, 8GB, 64 banks)

	# Bank-within-rank (3 bits)
	10 11 17 19 21 23 27 28
	10 16 17 18 19 25 26 29
	11 12 13 14 15 22 26 27 30

	# Rank-within-channel (1 bit)
	31 32

	# Channel / memory controller (2 bits)
	11 13 18 19 21 22 24 25 27 28 30 31
	10 13 14 17 18 20 21 23 24 26 27 29 30

## NVIDIA Jetson Nano (Cortex-A57, 64bit LPDDR4, 4GB, 16 banks)

	# Bank-within-channel (3 bits)
	10 12 14 16 17 21 25 27 28
	10 16 17 18 22 23 27 29 30
	10 11 13 15 16 20 22 24 25 29
	
	# Channel / memory controller (1 bit)
	10 13 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31

## NVIDIA Jetson Orin Nano (Cortex-A78E, LPDDR5, 8GB, 128 banks)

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


## NVIDIA Jetson Orin AGX (Cortex-A78E, LPDDR5, 32GB, 512 banks)

	# Bank-within-BG (2 bits: m_0..1)
	11 14 16 20 21 22 33
	11 12 13 16 19 24 33

	# BG-within-subchannel (2 bits: m_2..3)
	10 13 16 17 20 23 24 32 33
	9 10 11 14 18 23 24 33 34

	# Subchannel-within-channel (1 bit: m_4)
	9 11 12 16 19 23 27 28

	# Channel / memory controller (3 bits: m_5..7)
	12 13 18 22 25 29 30 31
	10 13 15 18 19 20 21 25 26 28 30
	9 12 14 16 17 18 19 21 23 24 25 26 29

	# AGX Orin 32 GB (16 GiB/rank, DRAM base = 0x80000000)
	# rank(a) = ((a - 0x80000000) >> 34) & 1    # split at 0x480000000
	# bank_id(a) = (rank(a) << 8) | sum_{i=0..7} (parity(a & m_i) << i)
	# where `parity(x) = popcount(x) & 1` (XOR of the bits selected by mask `m_i`).

## AMD Ryzen 9 9900X 12-Core Processor (Zen 5, 2x 32GB DDR5 dimm, 2 ranks/dimm)

	[0x100000000-0xffffffffffffffff]
	offset 0x80000000
	# Bank-within-BG (2 bits)
	12 21 26 31
	11 20 25 30 35

	# BG-within-rank (3 bits)
	9 22 27 32
	10 23 28 33
	13 24 29 34

	# Rank-within-subchannel (1 bit)
	19

	# Subchannel-within-channel (1 bit)
	6 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35

	# Channel / memory controller (1 bit)
	8

## Intel i7-8700 6-Core Processor (Coffee Lake, 4x 8GB DDR4 dimm, 2 ranks/dimm)

	7 14
	15 20
	16 21
	17 22
	18 23
	19 24
	8 9 12 13 18 19

## Apple M1 (Firestorm/Icestorm, 128bit LPDDR4X-4266, 8GB, 64 banks)

	# Bank-within-channel (3 bits)
	11 13 14 15 16 32
	7 12 14 16 18 24 27 29
	9 10 18 19 22 25 27 28 30

	# Channel / memory controller (3 bits)
	10 11 14 16 17 19 22 24 26 27 29 31
	7 9 10 11 17 18 21 24 26 27 30 32
	9 12 13 15 18 20 21 23 25 28 30 32

## 13th Gen Intel(R) Core(TM) i9-13900K (Raptor Lake, 2x 32 GiB DDR5; 2 ranks/dimm; 256 banks)

	# Bank-within-BG (2 bits)
	19 25 29
	18 24 28 32	
	# BG-within-rank (3 bits)
	8 13 20	
	15 21 26 30	
	16 22 27 31	
	# Rank-within-channel (1 bit)
	17 23
	# Channel / memory controller (2 bits)
	9 14 20	
	9 10 13 19

## Intel(R) Xeon(R) CPU Max 9462 (HBM2e: 4 x 16 GB stacks;  Per stack: 8 DRAM dies, 2 channels/die; 8 stack channels x 2 ranks/channel x 2 pseudochannels/channel x 4 bank groups/pseudochannel/rank x 4 banks/group = 512 banks/stack)

    # Bank-within-BG (2 bits)
	15
	17
	# BG-within-channel (4 bits)
	6
	12
	14
	18
	# Channel / memory controller (3 bits)
	8 14 22
	9 15 23
	10 16 24

## AMD EPYC 9354P 32-Core (3x 16 GiB DDR5 dimm, 1 rank/dimm; 192 banks)

	interleave 3 14 0x80000000 df4 8 14 16 21 30
	# Bank-within-BG (2 bits)
	11 19 24 29
	10 18 23 28 33

	# BG-within-subchannel (3 bits)
	8 20 25 30
	9 21 26 31
	12 22 27 32

	# Subchannel (1 bit)
	6 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33