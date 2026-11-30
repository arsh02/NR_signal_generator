-- cp_inserter: reads the IFFT result and streams one OFDM symbol with cyclic
-- prefix into the output RAM:
--
--     out[0 .. Ncp-1]        = x[N-Ncp .. N-1]     (cyclic prefix)
--     out[Ncp .. Ncp+N-1]    = x[0 .. N-1]
--
-- Ncp comes from tr_pkg.cp_len (TS 38.211 5.3.1, normal CP). Each sample is
-- converted from the 24-bit internal format to 16 bits with an output gain
-- (left shift by 'gain', 0 .. 15) and rounding/saturation (tr_pkg.scale_sat).
-- Output word: I (real) in [31:16], Q (imag) in [15:0].
--
-- out_len = Ncp + N follows the current configuration inputs combinationally.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity cp_inserter is
  generic (
    NFFT_MAX : natural := 2048
  );
  port (
    clk, reset : in  std_logic;
    start      : in  std_logic;
    log2n      : in  std_logic_vector(3 downto 0);
    mu         : in  std_logic_vector(1 downto 0);
    l          : in  std_logic_vector(6 downto 0);
    gain       : in  std_logic_vector(3 downto 0);
    busy       : out std_logic;
    done       : out std_logic;
    out_len    : out std_logic_vector(15 downto 0);
    -- IFFT result read port
    rd_addr    : out std_logic_vector(clog2(NFFT_MAX) - 1 downto 0);
    rd_re      : in  std_logic_vector(INT_W - 1 downto 0);
    rd_im      : in  std_logic_vector(INT_W - 1 downto 0);
    -- output RAM write port
    out_we     : out std_logic;
    out_addr   : out std_logic_vector(clog2(out_depth(NFFT_MAX)) - 1 downto 0);
    out_data   : out std_logic_vector(31 downto 0)
  );
end entity cp_inserter;

architecture rtl of cp_inserter is
  constant LOGMAX : natural := clog2(NFFT_MAX);
  constant OUT_AW : natural := clog2(out_depth(NFFT_MAX));

  signal run   : std_logic := '0';
  signal cnt   : integer range 0 to 65535 := 0;
  signal ncp   : integer range 0 to 65535;
  signal nn    : integer range 0 to 65535;
  signal total : integer range 0 to 131071;
begin

  ncp   <= cp_len(to_integer(unsigned(log2n)), to_integer(unsigned(mu)),
                  to_integer(unsigned(l)));
  nn    <= 2 ** to_integer(unsigned(log2n));
  total <= ncp + nn;

  out_len <= std_logic_vector(to_unsigned(total mod 65536, 16));
  busy    <= run;

  process (cnt, ncp, nn)
    variable idx : integer;
  begin
    if cnt < ncp then
      idx := nn - ncp + cnt;
    else
      idx := cnt - ncp;
    end if;
    rd_addr <= std_logic_vector(to_unsigned(idx mod 2 ** LOGMAX, LOGMAX));
  end process;

  out_we   <= run;
  out_addr <= std_logic_vector(to_unsigned(cnt mod 2 ** OUT_AW, OUT_AW));
  out_data <= std_logic_vector(scale_sat(signed(rd_re), to_integer(unsigned(gain)))) &
              std_logic_vector(scale_sat(signed(rd_im), to_integer(unsigned(gain))));

  process (clk, reset)
  begin
    if reset = '1' then
      run  <= '0';
      cnt  <= 0;
      done <= '0';
    elsif rising_edge(clk) then
      done <= '0';
      if run = '0' then
        if start = '1' then
          run <= '1';
          cnt <= 0;
        end if;
      else
        if cnt = total - 1 then
          run  <= '0';
          done <= '1';
        else
          cnt <= cnt + 1;
        end if;
      end if;
    end if;
  end process;

end architecture rtl;
