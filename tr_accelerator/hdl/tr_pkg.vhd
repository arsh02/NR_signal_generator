-- tr_pkg: constants and helper functions for the NR TX OFDM accelerator.
--
-- Fixed-point conventions
--   SAMP_W   16-bit signed samples / constellation points (I = real, Q = imag)
--   INT_W    24-bit internal IFFT word, with FRAC_W = 8 fractional guard bits
--   TW_W     16-bit signed twiddle factors, Q1.15
--
-- Constellation amplitude: unit-average-power points scaled to a complex RMS
-- of 0.25 full scale (8192 LSB), i.e. level * QAM_AMP(qm) with
-- QAM_AMP = round(8192 / sqrt(M)), M = 2, 10, 42, 170.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;

package tr_pkg is

  constant SAMP_W    : natural := 16;
  constant INT_W     : natural := 24;
  constant FRAC_W    : natural := 8;
  constant TW_W      : natural := 16;
  constant LOG2N_MIN : natural := 7;   -- smallest supported FFT: 128

  type amp_array_t is array (0 to 3) of integer;
  constant QAM_AMP : amp_array_t := (5793, 2591, 1264, 628);

  constant ID_VALUE : std_logic_vector(31 downto 0) := x"54520001";

  -- ceil(log2(n)), clog2(1) = 0
  function clog2 (n : natural) return natural;

  -- Cyclic prefix length in samples for FFT size 2**log2n, numerology mu and
  -- OFDM symbol index l within the subframe (TS 38.211 5.3.1, normal CP).
  --   (144 + 16 * 2**mu * first) * NFFT / 2048,  first = (l = 0 or l = 7*2**mu)
  function cp_len (log2n : natural; mu : natural; l : natural) return natural;

  -- Output RAM depth for the largest FFT: NFFT_MAX plus the longest CP.
  function out_depth (nfft_max : natural) return natural;

  -- Reverse the low log2n bits of idx (bit-reversed IFFT input addressing).
  function bitrev_n (idx : unsigned(11 downto 0); log2n : natural) return unsigned;

  -- (x << g) / 2**FRAC_W with rounding and saturation to SAMP_W bits.
  function scale_sat (x : signed(INT_W - 1 downto 0); g : natural) return signed;

end package tr_pkg;

package body tr_pkg is

  function clog2 (n : natural) return natural is
    variable r : natural := 0;
    variable v : natural := 1;
  begin
    while v < n loop
      v := v * 2;
      r := r + 1;
    end loop;
    return r;
  end function;

  function cp_len (log2n : natural; mu : natural; l : natural) return natural is
    variable base : natural := 9;      -- 144 * 128 / 2048 samples at NFFT = 128
  begin
    if log2n < LOG2N_MIN then
      return 0;
    end if;
    if l = 0 or l = 7 * (2 ** mu) then
      base := 9 + 2 ** mu;             -- + 16 * 2**mu * 128 / 2048
    end if;
    return base * (2 ** (log2n - LOG2N_MIN));
  end function;

  function out_depth (nfft_max : natural) return natural is
  begin
    return nfft_max + (nfft_max / 128) * 17;
  end function;

  function bitrev_n (idx : unsigned(11 downto 0); log2n : natural) return unsigned is
    variable r : unsigned(11 downto 0);
  begin
    for i in 0 to 11 loop
      r(11 - i) := idx(i);
    end loop;
    return shift_right(r, 12 - log2n);
  end function;

  function scale_sat (x : signed(INT_W - 1 downto 0); g : natural) return signed is
    variable v : signed(INT_W + 15 downto 0);
  begin
    v := shift_left(resize(x, v'length), g);
    v := v + to_signed(2 ** (FRAC_W - 1), v'length);
    v := shift_right(v, FRAC_W);
    if v > to_signed(32767, v'length) then
      return to_signed(32767, SAMP_W);
    elsif v < to_signed(-32768, v'length) then
      return to_signed(-32768, SAMP_W);
    else
      return resize(v, SAMP_W);
    end if;
  end function;

end package body tr_pkg;
