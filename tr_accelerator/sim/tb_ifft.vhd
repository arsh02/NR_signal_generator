-- tb_ifft: stand-alone test of ifft_core against numpy.fft.ifft.
--
-- ifft_cases.txt: ncases, then per case: log2n, N lines "re im" (natural order
-- input, 16-bit ints), N lines "re im" golden (ifft(x) * 2**FRAC_W).
-- The input is loaded at bit-reversed addresses, as re_mapper does.
-- Pass criterion: EVM = rms(error) / rms(golden) < EVM_MAX.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use std.textio.all;
use work.tr_pkg.all;

entity tb_ifft is
  generic (
    VEC_FILE : string := "../../sim/vectors/ifft_cases.txt";
    EVM_MAX  : real   := 0.0005
  );
end entity tb_ifft;

architecture sim of tb_ifft is
  constant NFFT_MAX : natural := 2048;
  constant LOGMAX   : natural := clog2(NFFT_MAX);
  constant TCLK     : time := 10 ns;

  signal clk, reset : std_logic := '0';
  signal start, busy, done : std_logic := '0';
  signal log2n : std_logic_vector(3 downto 0) := (others => '0');
  signal ld_we : std_logic := '0';
  signal ld_addr, rd_addr : std_logic_vector(LOGMAX - 1 downto 0) := (others => '0');
  signal ld_re, ld_im : std_logic_vector(SAMP_W - 1 downto 0) := (others => '0');
  signal rd_re, rd_im : std_logic_vector(INT_W - 1 downto 0);
  signal fin : boolean := false;
begin

  clk <= not clk after TCLK / 2 when not fin else clk;

  dut : entity work.ifft_core
    generic map (NFFT_MAX => NFFT_MAX)
    port map (clk => clk, reset => reset, start => start, log2n => log2n,
              busy => busy, done => done,
              ld_we => ld_we, ld_addr => ld_addr, ld_re => ld_re, ld_im => ld_im,
              rd_addr => rd_addr, rd_re => rd_re, rd_im => rd_im);

  process
    file f      : text;
    variable st : file_open_status;
    variable l  : line;
    variable ncases, lg, n, a, b : integer;
    type vec_t is array (0 to NFFT_MAX - 1) of integer;
    variable gre, gim : vec_t;
    variable err_e, sig_e, evm, dr, di : real;
    variable fails : natural := 0;
    variable cyc   : natural;
  begin
    reset <= '1';
    wait for 3 * TCLK;
    reset <= '0';
    wait until rising_edge(clk);

    file_open(st, f, VEC_FILE, read_mode);
    assert st = open_ok report "cannot open " & VEC_FILE severity failure;
    readline(f, l);
    read(l, ncases);

    for c in 1 to ncases loop
      readline(f, l);
      read(l, lg);
      n := 2 ** lg;
      log2n <= std_logic_vector(to_unsigned(lg, 4));
      -- load
      for i in 0 to n - 1 loop
        readline(f, l);
        read(l, a);
        read(l, b);
        ld_we   <= '1';
        ld_addr <= std_logic_vector(resize(bitrev_n(to_unsigned(i, 12), lg), LOGMAX));
        ld_re   <= std_logic_vector(to_signed(a, SAMP_W));
        ld_im   <= std_logic_vector(to_signed(b, SAMP_W));
        wait until rising_edge(clk);
      end loop;
      ld_we <= '0';
      for i in 0 to n - 1 loop
        readline(f, l);
        read(l, a);
        read(l, b);
        gre(i) := a;
        gim(i) := b;
      end loop;
      -- run
      start <= '1';
      wait until rising_edge(clk);
      start <= '0';
      cyc := 1;
      while done /= '1' loop
        wait until rising_edge(clk);
        cyc := cyc + 1;
        assert cyc < 200000 report "timeout waiting for ifft done" severity failure;
      end loop;
      wait until rising_edge(clk);
      -- compare
      err_e := 0.0;
      sig_e := 0.0;
      for i in 0 to n - 1 loop
        rd_addr <= std_logic_vector(to_unsigned(i, LOGMAX));
        wait for 1 ns;
        dr := real(to_integer(signed(rd_re)) - gre(i));
        di := real(to_integer(signed(rd_im)) - gim(i));
        err_e := err_e + dr * dr + di * di;
        sig_e := sig_e + real(gre(i)) ** 2 + real(gim(i)) ** 2;
      end loop;
      evm := sqrt(err_e / sig_e);
      report "ifft N=" & integer'image(n) & " cycles=" & integer'image(cyc) &
             " EVM=" & real'image(evm);
      if evm >= EVM_MAX then
        fails := fails + 1;
        report "EVM too high for N=" & integer'image(n) severity error;
      end if;
    end loop;
    file_close(f);

    assert fails = 0 report "tb_ifft FAIL" severity failure;
    report "tb_ifft PASS: " & integer'image(ncases) & " transforms checked";
    fin <= true;
    wait;
  end process;

end architecture sim;
