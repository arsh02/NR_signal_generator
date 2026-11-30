-- tb_cp: checks tr_pkg.cp_len and bitrev_n against golden tables.
-- cp_table.txt lines: log2n mu l ncp (from the NRparameters formulas).

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use std.textio.all;
use work.tr_pkg.all;

entity tb_cp is
  generic (
    VEC_FILE : string := "../../sim/vectors/cp_table.txt"
  );
end entity tb_cp;

architecture sim of tb_cp is
begin
  process
    file f      : text;
    variable st : file_open_status;
    variable l  : line;
    variable lg, mu, sl, ex, got : integer;
    variable n, bad : natural := 0;
    variable r : unsigned(11 downto 0);
  begin
    file_open(st, f, VEC_FILE, read_mode);
    assert st = open_ok report "cannot open " & VEC_FILE severity failure;
    while not endfile(f) loop
      readline(f, l);
      read(l, lg);
      read(l, mu);
      read(l, sl);
      read(l, ex);
      got := cp_len(lg, mu, sl);
      n := n + 1;
      if got /= ex then
        bad := bad + 1;
        report "cp_len(" & integer'image(lg) & "," & integer'image(mu) & "," &
               integer'image(sl) & ") = " & integer'image(got) &
               ", expected " & integer'image(ex) severity error;
      end if;
    end loop;
    file_close(f);

    -- bit reversal sanity: 7-bit reversal of 1 is 64, of 0b0000011 is 0b1100000
    r := bitrev_n(to_unsigned(1, 12), 7);
    assert to_integer(r) = 64 report "bitrev_n(1,7) /= 64" severity failure;
    r := bitrev_n(to_unsigned(3, 12), 7);
    assert to_integer(r) = 96 report "bitrev_n(3,7) /= 96" severity failure;
    r := bitrev_n(to_unsigned(1, 12), 11);
    assert to_integer(r) = 1024 report "bitrev_n(1,11) /= 1024" severity failure;

    assert bad = 0 report "tb_cp FAIL: " & integer'image(bad) & " mismatches" severity failure;
    report "tb_cp PASS: " & integer'image(n) & " cyclic prefix lengths checked";
    wait;
  end process;
end architecture sim;
