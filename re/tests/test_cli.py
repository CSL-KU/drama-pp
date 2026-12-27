"""Exercise the real offline measure -> map -> bank_id path without root."""
import pathlib
import random
import subprocess
import tempfile
import unittest

RE = pathlib.Path(__file__).resolve().parents[1]


class CliTests(unittest.TestCase):
    def run_cli(self, program, *args, ok=True):
        result = subprocess.run([str(RE / program), *map(str, args)],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                universal_newlines=True, timeout=30)
        self.assertEqual(result.returncode == 0, ok, result.stdout + result.stderr)
        return result

    def test_offline_and_bank_id(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(12345)
            banks = [[] for _ in range(16)]
            while any(len(bank) < 32 for bank in banks):
                address = rng.randrange(1 << 30) & ~31
                if address & 64:
                    color = (((address >> 14) ^ (address >> 17)) & 1)
                    color |= ((((address >> 15) ^ (address >> 18)) & 1) << 1)
                    color |= ((((address >> 16) ^ (address >> 19)) & 1) << 2)
                    color += 8
                else:
                    color = (((address >> 14) ^ (address >> 19)) & 1)
                    color |= ((((address >> 15) ^ (address >> 20)) & 1) << 1)
                    color |= ((((address >> 17) ^ (address >> 21)) & 1) << 2)
                if len(banks[color]) < 32:
                    banks[color].append(address)
            args = []
            for i, bank in enumerate(banks):
                path = directory / f"set{i}.txt"
                path.write_text("# synthetic same-bank set\n" + "\n".join(hex(a) for a in bank))
                args += ["-I", path]
            output = directory / "map.txt"
            res = self.run_cli("measure", "-A", *args, "-f", output)
            self.assertIn("Timing breakdown:", res.stdout)
            self.assertIn("gf2_solve=", res.stdout)
            self.assertIn("end_to_end=", res.stdout)
            self.assertEqual(output.read_text().count("["), 2)
            colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, colors)
                colors.add(color)
                for address in bank[1:3]:
                    self.assertEqual(self.run_cli("bank_id", output, hex(address)).stdout.split()[1], color)
            original = output.read_text()
            # Without -A, global single-region solving fails and automatically falls back to asymmetric discovery.
            output_auto = directory / "map_auto.txt"
            auto_res = self.run_cli("measure", *args, "-f", output_auto)
            self.assertIn("recovered asymmetric mapping", auto_res.stderr)
            self.assertEqual(output_auto.read_text().count("["), 2)
            auto_colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output_auto, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, auto_colors)
                auto_colors.add(color)
                for address in bank[1:3]:
                    self.assertEqual(self.run_cli("bank_id", output_auto, hex(address)).stdout.split()[1], color)
            # Supplying the same timing set twice is a label collision and preserves the existing map.
            failure = self.run_cli("measure", *args, "-I", directory / "set0.txt", "-f", output, ok=False)
            self.assertIn("bank fragments", failure.stderr)
            self.assertIn("same-bank equations", failure.stderr)
            self.assertEqual(output.read_text(), original)  # Failed recovery preserves the map.
            self.run_cli("measure", "-A", *args, "-I", directory / "set0.txt", "-f", output, ok=False)
            self.assertEqual(output.read_text(), original)

    def test_inputs_and_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            path = directory / "map.txt"
            path.write_text("[0x100-0x1ff]\n6\n[0x200-0x2ff]\n7\n")
            self.assertEqual(self.run_cli("bank_id", path, "0x1ff").stdout.strip(), "0x1ff 1")
            self.assertEqual(self.run_cli("bank_id", path, "0x200").stdout.strip(), "0x200 2")
            self.assertEqual(len(self.run_cli("bank_id", "-c", path, "0x200").stdout.split()), 5)
            self.run_cli("bank_id", path, "0xff", ok=False)
            self.run_cli("bank_id", path, "-1", ok=False)
            path.write_text("region\nselector 1 6\n14 17\n")
            self.assertEqual(self.run_cli("bank_id", path, "0x40").stdout.strip(), "0x40 0")
            path.write_text("64\n")
            self.run_cli("bank_id", path, "0", ok=False)
            self.run_cli("measure", "-R", "100:50", ok=False)
            self.run_cli("measure", "-R", "0:100", "-R", "100:200", ok=False)
            self.run_cli("measure", "-I", directory / "missing.txt", ok=False)
            self.run_cli("measure", "-b", "-1", ok=False)
            self.run_cli("measure", "-e", "64", ok=False)
            self.run_cli("measure", "-b", "64", "-e", "64", ok=False)
            path.write_text("0x100\ninvalid\n")
            self.run_cli("measure", "-I", path, ok=False)
            self.run_cli("measure", "-n", "-1", ok=False)
            self.run_cli("measure", "-n", "50", ok=False)
            self.run_cli("measure", "-T", "-1", ok=False)
            self.run_cli("measure", "-T", "abc", ok=False)
            help_out = self.run_cli("measure", "-h").stdout
            self.assertIn("  -H                  Disable bank-group / rank / sub-channel / channel hierarchy detection", help_out)
            self.assertIn("-M", help_out)
            self.assertIn("auto-detect", help_out)
            self.assertNotIn("  -G ", help_out)
            self.run_cli("measure", "-G", ok=False)
            self.run_cli("measure", "-s", "0", ok=False)
            self.run_cli("measure", "-s", "1", ok=False)
            self.run_cli("measure", "-g", "0", ok=False)
            self.run_cli("measure", "-g", "-2", ok=False)
            self.run_cli("measure", "-g", "abc", ok=False)
            self.run_cli("measure", "-m", "0", ok=False)
            self.run_cli("measure", "-m", "-16", ok=False)
            self.assertIn("default: auto", help_out)

    def test_three_channel_interleave(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(5930)
            hole = 0x40000000
            masks = [(1 << 6) | (1 << 20), (1 << 17) | (1 << 21),
                     (1 << 18) | (1 << 22), (1 << 19) | (1 << 23)]
            banks = [[] for _ in range(48)]
            while any(len(bank) < 40 for bank in banks):
                address = rng.randrange(0x100000000, 0x340000000) & ~31
                adj = address - hole
                line = adj >> 6
                ch = line % 3
                ca = ((line // 3) << 6) | (adj & 0x3f)
                local = 0
                for i, mask in enumerate(masks):
                    if bin(ca & mask).count("1") & 1:
                        local |= 1 << i
                color = ch * 16 + local
                if len(banks[color]) < 40:
                    banks[color].append(address)

            args = []
            for i, bank in enumerate(banks):
                path = directory / f"set{i}.txt"
                path.write_text("\n".join(hex(a) for a in bank) + "\n")
                args += ["-I", path]
            output = directory / "map3ch.txt"
            self.run_cli("measure", "-n", "0", *args, "-f", output)
            text = output.read_text()
            self.assertIn("interleave 3 6", text)

            colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, colors)
                colors.add(color)
                for address in bank[1:4]:
                    self.assertEqual(
                        self.run_cli("bank_id", output, hex(address)).stdout.split()[1],
                        color,
                    )

            # Inject 2 outliers: strict (-n 0) fails, default tolerant fallback succeeds.
            (directory / "set0.txt").write_text(
                (directory / "set0.txt").read_text() + hex(banks[17][0]) + "\n"
            )
            (directory / "set5.txt").write_text(
                (directory / "set5.txt").read_text() + hex(banks[6][0]) + "\n"
            )
            self.run_cli("measure", "-A", "-n", "0", *args, "-f", output, ok=False)
            res = self.run_cli("measure", "-A", *args, "-f", output)
            self.assertIn("timing outliers excluded", res.stderr)

    def test_hashed_asymmetric_channels(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(2658)
            ch_mask = (1 << 7) | (1 << 17)
            fn0 = [(1 << 15), (1 << 16), (1 << 6) | (1 << 24), (1 << 21) | (1 << 25)]
            fn1 = [(1 << 15), (1 << 6) | (1 << 23), (1 << 20) | (1 << 24)]
            banks = [[] for _ in range(24)]
            while any(len(bank) < 40 for bank in banks):
                address = (0xf00000000 + rng.randrange(1 << 30)) & ~31
                ch = bin(address & ch_mask).count("1") & 1
                fns = fn0 if ch == 0 else fn1
                local = 0
                for i, mask in enumerate(fns):
                    if bin(address & mask).count("1") & 1:
                        local |= 1 << i
                color = local if ch == 0 else 16 + local
                if len(banks[color]) < 40:
                    banks[color].append(address)

            args = []
            for i, bank in enumerate(banks):
                path = directory / f"set{i}.txt"
                path.write_text("\n".join(hex(a) for a in bank) + "\n")
                args += ["-I", path]
            output = directory / "map_xor.txt"
            # Without -A, asymmetric hashed channels are recovered automatically on fallback.
            res = self.run_cli("measure", "-n", "0", *args, "-f", output)
            self.assertIn("recovered asymmetric mapping", res.stderr)
            text = output.read_text()
            self.assertIn("selector 0 7 17", text)
            self.assertIn("selector 1 7 17", text)

            colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, colors)
                colors.add(color)
                for address in bank[1:4]:
                    self.assertEqual(
                        self.run_cli("bank_id", output, hex(address)).stdout.split()[1],
                        color,
                    )

            # Inject 2 timing outliers (<1%): automatic asymmetric + outlier fallback succeeds without -A.
            (directory / "set0.txt").write_text(
                (directory / "set0.txt").read_text() + hex(banks[17][0]) + "\n"
            )
            (directory / "set5.txt").write_text(
                (directory / "set5.txt").read_text() + hex(banks[2][0]) + "\n"
            )
            noisy_out = directory / "map_xor_noisy.txt"
            noisy_res = self.run_cli("measure", *args, "-f", noisy_out)
            self.assertIn("recovered asymmetric mapping", noisy_res.stderr)
            self.assertIn("timing outliers excluded", noisy_res.stderr)
            self.assertIn("selector 0 7 17", noisy_out.read_text())
            self.assertIn("selector 1 7 17", noisy_out.read_text())

    def test_noisy_symmetric_stays_single_region(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(4242)
            masks = [
                (1 << 14) | (1 << 18),
                (1 << 15) | (1 << 19),
                (1 << 16) | (1 << 20),
                (1 << 17) | (1 << 21),
            ]
            banks = [[] for _ in range(16)]
            while any(len(bank) < 40 for bank in banks):
                address = rng.randrange(1 << 30) & ~63
                color = 0
                for i, mask in enumerate(masks):
                    if bin(address & mask).count("1") & 1:
                        color |= 1 << i
                if len(banks[color]) < 40:
                    banks[color].append(address)

            # Inject 2 timing outliers (<1%): single-region tolerant pass must handle them without splitting.
            banks[0].append(banks[1][0])
            banks[3].append(banks[4][0])
            for i, bank in enumerate(banks):
                (directory / f"set{i}.txt").write_text("\n".join(hex(a) for a in bank) + "\n")

            output = directory / "map_sym.txt"
            res = self.run_cli("measure", "-I", directory, "-f", output)
            self.assertIn("timing outliers excluded", res.stderr)
            self.assertNotIn("recovered asymmetric mapping", res.stderr)
            self.assertNotIn("[", output.read_text())

    def test_bank_group_id(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            # Nested flat map: 2 bank-within-BG + 2 bank_group = 4 total bank functions (16 banks, 4 BGs).
            flat = directory / "flat_bg.txt"
            flat.write_text(
                "16 20\n17 21\n"
                "bank_group 6 14\nbank_group 15 19\n"
            )
            # Flipping bank-in-BG bit 16 changes bank_id (0 -> 1) while preserving bank_group_id == bank_id // 4.
            out0 = self.run_cli("bank_id", "-g", flat, "0x0").stdout.split()
            out1 = self.run_cli("bank_id", "-g", flat, hex(1 << 16)).stdout.split()
            out2 = self.run_cli("bank_id", "-g", flat, hex(1 << 14)).stdout.split()
            self.assertEqual(out0, ["0x0", "0", "0"])
            self.assertEqual(out1, [hex(1 << 16), "1", "0"])
            self.assertEqual(out2, [hex(1 << 14), "4", "1"])

            # -g -c prints addr, bank, bg, L1, L2, L3 (6 fields).
            out_gc = self.run_cli("bank_id", "-g", "-c", flat, "0x0").stdout.split()
            self.assertEqual(len(out_gc), 6)
            self.assertEqual(out_gc[2], out0[2])

            # Map without bank_group lines prints N/A under -g.
            no_bg = directory / "no_bg.txt"
            no_bg.write_text("6 14\n15 19\n")
            self.assertEqual(self.run_cli("bank_id", "-g", no_bg, "0x0").stdout.strip(), "0x0 0 N/A")

            # Malformed bank_group map (no bank-within-BG function) fails cleanly.
            bad = directory / "bad_bg.txt"
            bad.write_text("bank_group 6\nbank_group 7\n")
            self.run_cli("bank_id", "-g", bad, "0x0", ok=False)

            # Full 4-level comment-grouped hierarchy format + bank_id -H.
            hier = directory / "hier.txt"
            hier.write_text(
                "# Bank-within-BG (2 bits)\n"
                "10\n11\n\n"
                "# BG-within-subchannel (2 bits)\n"
                "12\n13\n\n"
                "# Subchannel-within-channel (1 bit)\n"
                "14\n\n"
                "# Channel / memory controller (2 bits)\n"
                "15\n16\n"
            )
            # addr = bit10 | bit12 | bit14 | bit16 -> bank = 1 + 4 + 16 + 64 = 85
            # bg = 85 // 4 = 21, subch = 85 // 16 = 5, ch = 85 // 32 = 2
            addr = (1 << 10) | (1 << 12) | (1 << 14) | (1 << 16)
            out_h = self.run_cli("bank_id", "-H", hier, hex(addr)).stdout.split()
            self.assertEqual(out_h, [hex(addr), "85", "21", "5", "2"])
            out_g = self.run_cli("bank_id", "-g", hier, hex(addr)).stdout.split()
            self.assertEqual(out_g, [hex(addr), "85", "21"])
            # Map without hierarchy prints N/A N/A N/A under -H and N/A under -r.
            self.assertEqual(
                self.run_cli("bank_id", "-H", no_bg, "0x0").stdout.strip(),
                "0x0 0 N/A N/A N/A",
            )
            self.assertEqual(
                self.run_cli("bank_id", "-r", no_bg, "0x0").stdout.strip(),
                "0x0 0 N/A",
            )
            # Rank + Channel hierarchy (e.g. TX2 LPDDR4) with bank_id -r and -H.
            rk_map = directory / "rank_ch.txt"
            rk_map.write_text(
                "# Bank-within-rank (3 bits)\n10\n11\n12\n\n"
                "# Rank-within-channel (1 bit)\n13\n\n"
                "# Channel / memory controller (2 bits)\n14\n15\n"
            )
            rk_addr = (1 << 10) | (1 << 13) | (1 << 15) # bank = 1 + 8 + 32 = 41, rk = 5, ch = 2
            self.assertEqual(
                self.run_cli("bank_id", "-r", rk_map, hex(rk_addr)).stdout.split(),
                [hex(rk_addr), "41", "5"],
            )
            self.assertEqual(
                self.run_cli("bank_id", "-H", rk_map, hex(rk_addr)).stdout.split(),
                [hex(rk_addr), "41", "N/A", "N/A", "2"],
            )

    def test_row_size_cli(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            # Help exits 0 and prints usage.
            help_res = self.run_cli("row_size", "-h")
            self.assertIn("row-buffer", help_res.stderr)
            self.assertIn("-L", help_res.stderr)
            self.run_cli("row_size", "-L", "-h")
            # Invalid arguments fail cleanly.
            self.run_cli("row_size", "-t", "0", ok=False)
            self.run_cli("row_size", "-w", "3", ok=False)
            self.run_cli("row_size", "-l", "48", ok=False)
            self.run_cli("row_size", "-m", directory / "missing.txt", ok=False)
            bad_map = directory / "bad_map.txt"
            bad_map.write_text("64\n")
            self.run_cli("row_size", "-m", bad_map, ok=False)

    def test_pci_hole_offset_recovery(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(9900)
            hole_first = 0x80000000
            hole_thresh = 0x100000000
            hole_size = hole_thresh - hole_first
            masks = [
                (1 << 8),
                (1 << 11) | (1 << 20) | (1 << 25) | (1 << 30) | (1 << 35),
                (1 << 12) | (1 << 21) | (1 << 26) | (1 << 31),
                (1 << 9) | (1 << 22) | (1 << 27) | (1 << 32),
            ]
            banks = [[] for _ in range(16)]
            while any(len(bank) < 40 for bank in banks):
                if rng.randrange(10) == 0:
                    pa = rng.randrange(0x1000000, hole_first) & ~63
                else:
                    pa = rng.randrange(hole_thresh, 0x1000000000) & ~63
                da = pa - hole_size if pa >= hole_thresh else pa
                color = 0
                for i, m in enumerate(masks):
                    if bin(da & m).count("1") & 1:
                        color |= 1 << i
                if len(banks[color]) < 40:
                    banks[color].append(pa)

            args = []
            for i, bank in enumerate(banks):
                path = directory / f"set{i}.txt"
                path.write_text("\n".join(hex(a) for a in bank) + "\n")
                args += ["-I", path]
            output = directory / "map_hole.txt"
            # Directory mode: `-I <dir>` loads all set*.txt automatically.
            self.run_cli("measure", "-n", "0", "-I", directory, "-f", output)
            text = output.read_text()
            self.assertIn("hole 0x80000000-0xffffffff", text)

            # Glob / trailing positional args mode: `-I set0.txt set1.txt ...`.
            output_glob = directory / "map_hole_glob.txt"
            set_files = sorted(directory.glob("set*.txt"))
            self.run_cli("measure", "-n", "0", "-f", output_glob, "-I", *set_files)
            self.assertEqual(output_glob.read_text(), text)

            # Empty directory under -I fails cleanly.
            empty_dir = directory / "empty"
            empty_dir.mkdir()
            self.run_cli("measure", "-I", empty_dir, ok=False)

            # Addresses inside the hole are rejected; addresses below and above agree per bank.
            self.run_cli("bank_id", output, "0x80000000", ok=False)
            self.run_cli("bank_id", output, "0xffffffff", ok=False)
            colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, colors)
                colors.add(color)
                low_sample = next(a for a in bank if a < hole_first)
                high_sample = next(a for a in bank if a >= hole_thresh)
                self.assertEqual(self.run_cli("bank_id", output, hex(low_sample)).stdout.split()[1], color)
                self.assertEqual(self.run_cli("bank_id", output, hex(high_sample)).stdout.split()[1], color)

    def test_amd_df4_np2_hashed_interleave(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = pathlib.Path(directory)
            rng = random.Random(9354)
            hole_base = 0x80000000
            hole_size = 0x80000000
            masks = [
                (1 << 11) | (1 << 20) | (1 << 25) | (1 << 30),
                (1 << 12) | (1 << 21) | (1 << 26) | (1 << 31),
                (1 << 9)  | (1 << 22) | (1 << 27) | (1 << 32),
                (1 << 13) | (1 << 24) | (1 << 29) | (1 << 34),
            ]

            def df4_3ch_denorm(norm, ch):
                h8 = (norm >> 13) & 1
                a = ((norm >> 14) << 13) | (norm & ((1 << 13) - 1))
                a = (((a >> 8) << 9) | (a & 0xff)) & ((1 << 14) - 1)
                goff = (ch - h8) % 3
                b = (((norm >> 14) * 3) + goff) << 14
                da = a | b
                hb = h8 ^ ((da >> 14) & 1) ^ ((da >> 16) & 1) ^ ((da >> 21) & 1) ^ ((da >> 30) & 1)
                return da | (hb << 8)

            banks = [[] for _ in range(48)]
            while any(len(bank) < 40 for bank in banks):
                ch = rng.randrange(3)
                if rng.randrange(8) == 0:
                    norm = rng.randrange(hole_base // 3) & ~63
                else:
                    norm = ((hole_base // 3) + rng.randrange(8 << 30)) & ~63
                da = df4_3ch_denorm(norm, ch)
                pa = da + hole_size if da >= hole_base else da
                local = 0
                for i, m in enumerate(masks):
                    if bin(norm & m).count("1") & 1:
                        local |= 1 << i
                bid = ch * 16 + local
                if len(banks[bid]) < 40:
                    banks[bid].append(pa)

            for i, bank in enumerate(banks):
                (directory / f"set{i}.txt").write_text("\n".join(hex(a) for a in bank) + "\n")

            output = directory / "map_df4.txt"
            self.run_cli("measure", "-n", "0", "-I", directory, "-f", output)
            text = output.read_text()
            self.assertIn("hole 0x80000000-0xffffffff", text)
            self.assertIn("interleave 3 14 0x0 df4_hash 0x7", text)

            colors = set()
            for bank in banks:
                color = self.run_cli("bank_id", output, hex(bank[0])).stdout.split()[1]
                self.assertNotIn(color, colors)
                colors.add(color)
                for address in bank[1:4]:
                    self.assertEqual(
                        self.run_cli("bank_id", output, hex(address)).stdout.split()[1],
                        color,
                    )

            # Invalid df4_hash syntax is rejected by bank_id.
            bad_map = directory / "bad_df4.txt"
            bad_map.write_text("[0x0-0xffffffffffffffff]\ninterleave 4 14 0x0 df4_hash 0x7\n14\n")
            self.run_cli("bank_id", bad_map, "0x1000", ok=False)
            bad_map.write_text("[0x0-0xffffffffffffffff]\ninterleave 3 6 0x0 df4_hash 0x7\n14\n")
            self.run_cli("bank_id", bad_map, "0x1000", ok=False)
            bad_map.write_text("[0x0-0xffffffffffffffff]\ninterleave 3 14 0x0 df4_hash 0x8\n14\n")
            self.run_cli("bank_id", bad_map, "0x1000", ok=False)


if __name__ == "__main__":
    unittest.main()
