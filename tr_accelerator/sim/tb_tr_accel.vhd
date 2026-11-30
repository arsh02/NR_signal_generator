-- tb_tr_accel: system test of tr_accel_top driven like a MIPS program would,
-- i.e. only through word 'sw' / 'lw' accesses at byte addresses in the
-- accelerator window 0x1002_0000 .. 0x1002_7FFF.
--
-- sys_cases.txt: ncases, then per case
--     log2n mu qm l gain nsc nwords nout
--     nwords lines of 8 hex digits (packed bit stream, LSB first)
--     nout   lines "I Q" golden samples (numpy model, incl. cyclic prefix)
-- Pass criterion per case: EVM = rms(error) / rms(golden) < EVM_MAX.
-- Also checks STATUS (out_len, done, err), the CLR bit, and that an invalid
-- configuration is rejected with ERR.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use std.textio.all;
use work.tr_pkg.all;

entity tb_tr_accel is
  generic (
    VEC_FILE : string := "../../sim/vectors/sys_cases.txt";
    EVM_MAX  : real   := 0.002
  );
end entity tb_tr_accel;

architecture sim of tb_tr_accel is

  constant NFFT_MAX : natural := 2048;
  constant TCLK     : time := 40 ns;       -- 25 MHz, like the MIPS testbench
  constant BASE     : natural := 16#10020000#;

  -- word offsets inside the window
  constant W_CTRL   : natural := 0;
  constant W_CFG    : natural := 1;
  constant W_NSC    : natural := 2;
  constant W_STATUS : natural := 3;
  constant W_ID     : natural := 4;
  constant W_IN     : natural := 16#400#;
  constant W_OUT    : natural := 16#800#;

  signal clk   : std_logic := '0';
  signal reset : std_logic := '1';
  signal we    : std_logic := '0';
  signal addr  : std_logic_vector(12 downto 0) := (others => '0');
  signal wdata : std_logic_vector(31 downto 0) := (others => '0');
  signal rdata : std_logic_vector(31 downto 0);
  signal busy, irq : std_logic;
  signal fin   : boolean := false;
  signal cyc   : natural := 0;

  function hex8 (s : string) return std_logic_vector is
    variable r : std_logic_vector(31 downto 0);
    variable c : character;
    variable v : integer;
  begin
    for i in 0 to 7 loop
      c := s(s'low + i);
      case c is
        when '0' to '9' => v := character'pos(c) - character'pos('0');
        when 'a' to 'f' => v := character'pos(c) - character'pos('a') + 10;
        when 'A' to 'F' => v := character'pos(c) - character'pos('A') + 10;
        when others     => v := 0;
      end case;
      r(31 - 4 * i downto 28 - 4 * i) := std_logic_vector(to_unsigned(v, 4));
    end loop;
    return r;
  end function;

begin

  clk <= not clk after TCLK / 2 when not fin else clk;

  process (clk)
  begin
    if rising_edge(clk) then
      cyc <= cyc + 1;
    end if;
  end process;

  dut : entity work.tr_accel_top
    generic map (NFFT_MAX => NFFT_MAX)
    port map (clk => clk, reset => reset, we => we, addr => addr,
              wdata => wdata, rdata => rdata, busy => busy, irq => irq);

  stim : process
    file f      : text;
    variable st : file_open_status;
    variable l  : line;
    variable s8 : string(1 to 8);
    variable ncases, log2n, mu, qm, ln, gain, nsc, nwords, nout : integer;
    variable gi, gq, hi, hq : integer;
    variable d  : std_logic_vector(31 downto 0);
    variable err_e, sig_e, evm : real;
    variable maxerr : integer;
    variable t0, t1 : natural;
    variable fails : natural := 0;
    variable polls : natural;

    -- MIPS-style single-cycle bus accesses (byte address, word aligned)
    procedure sw (ba : in natural; d : in std_logic_vector(31 downto 0)) is
    begin
      assert ba / 32768 = BASE / 32768 and ba mod 4 = 0
        report "sw outside accelerator window" severity failure;
      addr  <= std_logic_vector(to_unsigned((ba mod 32768) / 4, 13));
      wdata <= d;
      we    <= '1';
      wait until rising_edge(clk);
      we    <= '0';
    end procedure;

    procedure lw (ba : in natural; d : out std_logic_vector(31 downto 0)) is
    begin
      assert ba / 32768 = BASE / 32768 and ba mod 4 = 0
        report "lw outside accelerator window" severity failure;
      addr <= std_logic_vector(to_unsigned((ba mod 32768) / 4, 13));
      we   <= '0';
      wait for 1 ns;
      d := rdata;
      wait until rising_edge(clk);
    end procedure;
  begin
    reset <= '1';
    wait for 3 * TCLK;
    reset <= '0';
    wait until rising_edge(clk);

    -- identification register
    lw(BASE + 4 * W_ID, d);
    assert d = ID_VALUE report "bad ID register" severity failure;

    file_open(st, f, VEC_FILE, read_mode);
    assert st = open_ok report "cannot open " & VEC_FILE severity failure;
    readline(f, l);
    read(l, ncases);

    for c in 1 to ncases loop
      readline(f, l);
      read(l, log2n);
      read(l, mu);
      read(l, qm);
      read(l, ln);
      read(l, gain);
      read(l, nsc);
      read(l, nwords);
      read(l, nout);

      -- "program": configure, copy bit words, start
      sw(BASE + 4 * W_CFG,
         x"000" & std_logic_vector(to_unsigned(gain, 4)) & '0' &
         std_logic_vector(to_unsigned(ln, 7)) &
         std_logic_vector(to_unsigned(qm, 2)) &
         std_logic_vector(to_unsigned(mu, 2)) &
         std_logic_vector(to_unsigned(log2n, 4)));
      sw(BASE + 4 * W_NSC, std_logic_vector(to_unsigned(nsc, 32)));
      for i in 0 to nwords - 1 loop
        readline(f, l);
        read(l, s8);
        sw(BASE + 4 * (W_IN + i), hex8(s8));
      end loop;

      -- read back CFG to check the register packing
      lw(BASE + 4 * W_CFG, d);
      assert to_integer(unsigned(d(3 downto 0))) = log2n and
             to_integer(unsigned(d(19 downto 16))) = gain
        report "CFG readback mismatch" severity failure;

      t0 := cyc;
      sw(BASE + 4 * W_CTRL, x"00000001");

      -- poll STATUS.DONE
      polls := 0;
      loop
        lw(BASE + 4 * W_STATUS, d);
        exit when d(1) = '1';
        polls := polls + 1;
        assert polls < 400000 report "timeout waiting for DONE" severity failure;
      end loop;
      t1 := cyc;
      assert d(2) = '0' report "unexpected ERR" severity failure;
      assert d(0) = '0' report "BUSY still set when DONE" severity failure;
      assert to_integer(unsigned(d(31 downto 16))) = nout
        report "OUT_LEN " & integer'image(to_integer(unsigned(d(31 downto 16)))) &
               " /= expected " & integer'image(nout) severity failure;
      assert irq = '1' report "irq not set" severity failure;

      -- copy results out and compare with the golden samples
      err_e  := 0.0;
      sig_e  := 0.0;
      maxerr := 0;
      for i in 0 to nout - 1 loop
        lw(BASE + 4 * (W_OUT + i), d);
        readline(f, l);
        read(l, gi);
        read(l, gq);
        hi := to_integer(signed(d(31 downto 16)));
        hq := to_integer(signed(d(15 downto 0)));
        err_e := err_e + real(hi - gi) ** 2 + real(hq - gq) ** 2;
        sig_e := sig_e + real(gi) ** 2 + real(gq) ** 2;
        if abs(hi - gi) > maxerr then maxerr := abs(hi - gi); end if;
        if abs(hq - gq) > maxerr then maxerr := abs(hq - gq); end if;
      end loop;
      evm := sqrt(err_e / sig_e);
      report "case " & integer'image(c) & ": N=" & integer'image(2 ** log2n) &
             " mu=" & integer'image(mu) & " qm=" & integer'image(qm) &
             " nsc=" & integer'image(nsc) & " out=" & integer'image(nout) &
             " cycles=" & integer'image(t1 - t0) &
             " EVM=" & real'image(evm) & " maxerr=" & integer'image(maxerr);
      if evm >= EVM_MAX then
        fails := fails + 1;
        report "case " & integer'image(c) & " EVM above limit" severity error;
      end if;

      -- CTRL.CLR clears DONE
      sw(BASE + 4 * W_CTRL, x"00000002");
      lw(BASE + 4 * W_STATUS, d);
      assert d(1) = '0' and irq = '0' report "CLR did not clear DONE" severity failure;
    end loop;
    file_close(f);

    -- invalid configuration (odd Nsc) must be rejected with ERR
    sw(BASE + 4 * W_CFG, x"00000007");
    sw(BASE + 4 * W_NSC, x"00000003");
    sw(BASE + 4 * W_CTRL, x"00000001");
    for i in 0 to 3 loop
      lw(BASE + 4 * W_STATUS, d);
    end loop;
    assert d(2) = '1' and d(1) = '1' and d(0) = '0'
      report "invalid config not flagged as ERR" severity failure;
    sw(BASE + 4 * W_CTRL, x"00000002");
    lw(BASE + 4 * W_STATUS, d);
    assert d(2) = '0' and d(1) = '0' report "CLR did not clear ERR" severity failure;

    assert fails = 0 report "tb_tr_accel FAIL" severity failure;
    report "tb_tr_accel PASS: " & integer'image(ncases) & " OFDM symbols checked";
    fin <= true;
    wait;
  end process;

end architecture sim;
