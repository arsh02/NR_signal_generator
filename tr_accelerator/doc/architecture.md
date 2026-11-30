# NR TX OFDM Accelerator (`tr_accelerator`)

A VHDL peripheral that turns a packed bit stream into one 5G NR downlink OFDM
symbol (QAM mapping, subcarrier mapping, IFFT, cyclic prefix). It is meant to
sit next to the MIPS core (`MIPS` repository) as a memory-mapped slave and to
run in parallel with the Python NR signal generator, which is its golden
reference.

- **Language:** VHDL (`numeric_std` only, compiles as VHDL-93).
- **Top level:** `hdl/tr_accel_top.vhd`
- **Flow:** `scripts/Makefile` (nvc or GHDL), `make -C scripts test`
- **Golden model:** `model/gen_vectors.py` (numpy), vectors in `sim/vectors/`

## Contents

1. [Spec background](#spec-background)
2. [Function](#function)
3. [Block diagram](#block-diagram)
4. [Number formats](#number-formats)
5. [Register map](#register-map)
6. [Operation sequence](#operation-sequence)
7. [Module reference](#module-reference)
8. [Verification](#verification)
9. [MIPS integration](#mips-integration)
10. [Performance and limitations](#performance-and-limitations)

---

## Spec background

| Topic | Source | Used for |
|-------|--------|----------|
| Numerologies, `SCS = 15 * 2^mu` kHz, 14 symbols per slot, `2^mu` slots per subframe | TS 38.211 clause 4.2, 4.3 | `mu` (0 to 3), symbol index `l` |
| Modulation mapper: QPSK, 16/64/256QAM, Gray, `1/sqrt(M)` normalisation | TS 38.211 clause 5.1 | `qam_mapper` |
| OFDM baseband generation, normal cyclic prefix: `N_CP = 144*k*2^-mu (+16*k for l = 0 and l = 7*2^mu)` | TS 38.211 clause 5.3.1 | `cp_inserter`, `tr_pkg.cp_len` |
| Multiple access: OFDM with CP, resource block = 12 subcarriers | TS 38.201 clause 4.2.1 | Background |

Specs: [TS 38.211](https://www.etsi.org/deliver/etsi_ts/138200_138299/138211/19.01.00_60/ts_138211v190100p.pdf),
[TS 38.201](https://www.etsi.org/deliver/etsi_ts/138200_138299/138201/19.00.00_60/ts_138201v190000p.pdf).

In samples at `Fs = NFFT * SCS`, the cyclic prefix is

```
Ncp = (144 + 16 * 2^mu * first) * NFFT / 2048
first = (l == 0) or (l == 7 * 2^mu)
```

which is exactly `Ncp1` / `Ncp2` of `NRparameters` in `NR_generator.py`. With
`NFFT >= 128` it is an integer: `(9 + first * 2^mu) << (log2n - 7)`.

## Function

Per run the accelerator produces one OFDM symbol of `Ncp + NFFT` samples:

1. Reads `Nsc * Qm` bits (`Qm = 2, 4, 6, 8`), LSB first, from the input window.
2. Maps them to constellation points (resource elements, RE).
3. Places the REs on the IFFT bins like `genNRdownlink`:
   `RE[0 .. Nsc/2-1]` to bins `NFFT-Nsc/2 .. NFFT-1`, and
   `RE[Nsc/2 .. Nsc-1]` to bins `0 .. Nsc/2-1`. Note that, as in the Python
   model, the DC bin (bin 0) carries `RE[Nsc/2]`. All other bins are zero.
4. Runs an inverse FFT of size `NFFT = 2^log2n` (128 to 2048) with total
   scaling `1/NFFT`, identical to `numpy.fft.ifft`.
5. Prepends the cyclic prefix and applies the output gain.

Not in the first version: DMRS and PSS insertion, Tukey windowing and the
baseband filter of the Python model. The software (MIPS or a test script)
provides the bits of the complete resource grid row.

## Block diagram

```mermaid
flowchart LR
    MIPS["MIPS lw/sw"] --> Regs["tr_regs: registers + decode"]
    Regs --> InRam["input RAM: packed bits"]
    InRam --> ReMap["re_mapper"]
    Qam["qam_mapper"] --> ReMap
    ReMap --> Ifft["ifft_core: radix-2 DIT, 1/2 per stage"]
    Rom["twiddle_rom"] --> Ifft
    Ifft --> Cp["cp_inserter + gain/saturation"]
    Cp --> OutRam["output RAM"]
    OutRam --> Regs
    Ctrl["tr_ctrl FSM"] --> ReMap
    Ctrl --> Ifft
    Ctrl --> Cp
```

## Number formats

| Item | Format |
|------|--------|
| Constellation point | 16-bit signed, `level * QAM_AMP`, `QAM_AMP = 5793, 2591, 1264, 628` for QPSK, 16, 64, 256QAM (`round(8192/sqrt(M))`). Complex RMS = 0.25 full scale. |
| IFFT internal word | 24-bit signed with 8 fractional guard bits (input shifted left by 8) |
| Twiddle | 16-bit signed Q1.15 (`round(32767 * cos/sin)`), `exp(+j2 pi k/N)` |
| Butterfly | `(a +/- W*b) / 2`, rounded, per stage, so the total scaling is `1/N` |
| Output sample | `sat16( round( x_int * 2^gain / 2^8 ) )`, I = `[31:16]`, Q = `[15:0]` |

The IFFT output RMS is `8192 * sqrt(Nsc) / N`, so a software-selected `gain`
(0 to 15) is applied on output. `model/gen_vectors.py` picks the largest gain
that keeps the peak below 30000. The golden samples are
`ifft(RE) * 8192 * 2^gain`, so the test compares against the ideal
floating-point model, not against a bit-exact copy of the hardware.

## Register map

Word-addressed slave; byte address = `4 * word address`. Reads are
combinational (like the MIPS `DMEM`), writes take effect on the rising clock
edge. Window size is 8192 words (32 KiB).

| Word addr | Name | Access | Fields |
|-----------|------|--------|--------|
| `0x0000` | `CTRL` | W | `[0]` START (ignored while busy, clears DONE and ERR), `[1]` CLR (clears DONE and ERR) |
| `0x0001` | `CFG` | RW | `[3:0]` LOG2N (7 to 11), `[5:4]` MU, `[7:6]` QM (0 QPSK, 1 16QAM, 2 64QAM, 3 256QAM), `[14:8]` L (symbol index in the subframe, `< 14*2^MU`), `[19:16]` GAIN |
| `0x0002` | `NSC` | RW | `[11:0]` occupied subcarriers, even, `2 <= NSC <= NFFT` |
| `0x0003` | `STATUS` | R | `[0]` BUSY, `[1]` DONE (sticky), `[2]` ERR (sticky), `[31:16]` OUT_LEN = `Ncp + NFFT` for the current CFG |
| `0x0004` | `ID` | R | `0x54520001` |
| `0x0400` to `0x05FF` | IN window | W | Packed bits, 32 per word, LSB first. RE `i` uses bits `[i*Qm, (i+1)*Qm)` of the stream, `b(0)` first. |
| `0x0800` onwards | OUT window | R | Sample `n` of the symbol: `I[31:16]`, `Q[15:0]` (two's complement), `n < OUT_LEN` |

- `CFG`, `NSC` and the IN window ignore writes while BUSY.
- An invalid configuration (see `tr_ctrl`) does not run anything; it sets ERR
  and DONE.
- The IN window is write-only (reads return 0). The OUT window is read-only.
- IN holds `NFFT_MAX/4` words (512 for 2048): enough for `Nsc = NFFT` at 256QAM.
- OUT holds `NFFT_MAX + 17*NFFT_MAX/128` words (2320 for 2048).

Bit packing example (QPSK): bits `b0 b1` of RE 0 are word 0 bits 0 and 1, and
RE 1 uses bits 2 and 3. For 64QAM, six bits per RE, so RE 5 straddles words 0
and 1; `re_mapper` handles that with a 40-bit shift buffer.

## Operation sequence

1. Write `CFG` and `NSC`.
2. Write the packed bits to the IN window.
3. Write `CTRL = 1`.
4. Poll `STATUS` until DONE (or use `irq`).
5. Read `OUT_LEN` samples from the OUT window.
6. Optionally write `CTRL = 2` to clear DONE.

Internally `tr_ctrl` runs `re_mapper` (clear all NFFT entries, then map
`Nsc` REs), `ifft_core`, then `cp_inserter`. The IFFT RAM is loaded at
bit-reversed addresses so the result is in natural order.

## Module reference

| File | Entity | Role |
|------|--------|------|
| `hdl/tr_pkg.vhd` | `tr_pkg` | Constants, `cp_len`, `bitrev_n`, `scale_sat`, `clog2` |
| `hdl/tr_ram.vhd` | `tr_ram` | 1 write / 1 async read RAM (input and output buffers) |
| `hdl/twiddle_rom.vhd` | `twiddle_rom` | Q1.15 twiddles, computed at elaboration with `ieee.math_real` |
| `hdl/qam_mapper.vhd` | `qam_mapper` | TS 38.211 5.1 mapper, combinational |
| `hdl/re_mapper.vhd` | `re_mapper` | Bit reader, subcarrier mapping, IFFT load |
| `hdl/ifft_core.vhd` | `ifft_core` | In-place radix-2 DIT IFFT, 1 butterfly per clock, 3-stage pipeline |
| `hdl/cp_inserter.vhd` | `cp_inserter` | Cyclic prefix, gain, saturation, output write |
| `hdl/tr_ctrl.vhd` | `tr_ctrl` | Config check and engine sequencing |
| `hdl/tr_regs.vhd` | `tr_regs` | Bus slave: registers, decode, status |
| `hdl/tr_accel_top.vhd` | `tr_accel_top` | Top level, ports `clk, reset, we, addr, wdata, rdata, busy, irq` |

`reset` is asynchronous and active high, like the MIPS core.

## Verification

```sh
make -C scripts setup      # check nvc/ghdl, python3/numpy
make -C scripts test       # tb_qam, tb_cp, tb_ifft, tb_tr_accel
make -C scripts vectors    # regenerate sim/vectors/*.txt (python3 + numpy)
```

| Testbench | Checks |
|-----------|--------|
| `tb_qam` | All 340 constellation points of QPSK to 256QAM, exact |
| `tb_cp` | 1050 `cp_len` values (NFFT 128 to 2048, mu 0 to 3, every symbol index) against the `NRparameters` formulas, plus `bitrev_n` |
| `tb_ifft` | `ifft_core` for N = 128, 256, 2048 against `numpy.fft.ifft`, EVM < 0.05 percent |
| `tb_tr_accel` | Full chain through `sw`/`lw` accesses at byte addresses `0x1002_0000` and up. 8 OFDM symbols covering NFFT 128 to 2048, mu 0 to 3, all four modulations, first and normal symbols; EVM < 0.2 percent against the numpy model. Also checks ID, CFG readback, OUT_LEN, `irq`, CLR, and ERR for an invalid configuration. |

Measured with nvc 1.23.1: EVM of 0.008 to 0.06 percent. The 256QAM cases are at
the top of that range, dominated by the rounding of `QAM_AMP` to integers
(628 versus 628.3).

Only nvc was run. The Makefile also has a GHDL path (`SIM=ghdl`) that has not
been exercised. Metavalue warnings from `numeric_std` appear at time 0, before
the first clock edge.

## MIPS integration

The accelerator needs a data-bus decode in the MIPS core. This repository does
not change the `MIPS` repository; the sketch below shows the change in
`MIPS_top.vhd`. It has not been applied or simulated on the core.

Window: byte addresses `0x1002_0000 .. 0x1002_7FFF`, so
`ALUResultFromEXMEMRegSig(31 downto 15) = "00010000000000100"`.

```vhdl
signal acc_sel    : std_logic;
signal acc_rdata  : std_logic_vector(31 downto 0);
signal dmem_rdata : std_logic_vector(31 downto 0);

acc_sel <= '1' when ALUResultFromEXMEMRegSig(31 downto 15) = "00010000000000100"
           else '0';

DMEM_inst : DMEM
  port map (clk => clk,
            we    => MemWritesigFromEX and not acc_sel,
            addr  => ALUResultFromEXMEMRegSig(9 downto 2),
            wdata => ReadData2fromEXRegSig,
            rdata => dmem_rdata);

TR_inst : entity work.tr_accel_top
  port map (clk => clk, reset => reset,
            we    => MemWritesigFromEX and acc_sel,
            addr  => ALUResultFromEXMEMRegSig(14 downto 2),
            wdata => ReadData2fromEXRegSig,
            rdata => acc_rdata, busy => open, irq => open);

DataOutFromDMSig <= acc_rdata when acc_sel = '1' else dmem_rdata;
```

Why this works with the existing core: `lw` data is read asynchronously in MEM
and `sw` writes on the clock edge, which matches the `tr_regs` timing. The
MIPS has only word accesses, which is what the register map uses.

Illustrative program fragment (not run): start a QPSK, N = 128 symbol.

```asm
    lui   $8, 0x1002          # accelerator base
    lui   $9, 4               # CFG: gain 4, l 0, qm 0, mu 0, log2n 7
    addiu $9, $9, 7
    sw    $9, 4($8)           # CFG   (word 1)
    addiu $10, $0, 108
    sw    $10, 8($8)          # NSC   (word 2)
    # ... sw each packed input word to 0x1002_1000 + 4*i  (IN window)
    addiu $11, $0, 1
    sw    $11, 0($8)          # CTRL.START
    addiu $13, $0, 2
poll:
    lw    $12, 12($8)         # STATUS (word 3)
    and   $12, $12, $13       # DONE bit
    beq   $12, $0, poll
```

The IN window starts at byte offset `4 * 0x400 = 0x1000`, the OUT window at
`4 * 0x800 = 0x2000`.

## Performance and limitations

Cycles for one symbol, from START to DONE (measured, 1 butterfly per clock):

| NFFT | Nsc | Cycles |
|------|-----|--------|
| 128 | 108 | 974 (includes the polling overhead of the testbench) |
| 1024 | 864 | 9179 |
| 2048 | 1200 | 18182 |

- The IFFT is about `(N/2 + 4) * log2n` cycles (11310 for N = 2048). At 25 MHz
  that is about 0.7 ms per 2048-point symbol, so this version is not real time
  for 15 kHz spacing (71 microseconds per symbol). A streaming SDF IFFT is the
  obvious next step.
- RAMs are written for distributed (LUT) RAM like the MIPS memories. The IFFT
  RAM has two write and three read ports, which maps to block RAM only with
  a ping-pong or banked variant.
- `NFFT_MAX` is limited to 2048 by the address map.
- Normal cyclic prefix only; no extended CP, no PRACH, no uplink DFT-s-OFDM.
- `STATUS.OUT_LEN` follows the current `CFG`, not the last run.
- DMRS, PSS, Tukey windowing and filtering of the Python model are not
  implemented.
