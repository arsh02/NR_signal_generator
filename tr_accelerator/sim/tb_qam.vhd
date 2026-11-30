-- tb_qam: exhaustive check of qam_mapper against the golden constellation
-- table (vectors/qam_table.txt, lines: qm code I Q).

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use std.textio.all;
use work.tr_pkg.all;

entity tb_qam is
  generic (
    VEC_FILE : string := "../../sim/vectors/qam_table.txt"
  );
end entity tb_qam;

architecture sim of tb_qam is
  signal qm    : std_logic_vector(1 downto 0) := "00";
  signal sym   : std_logic_vector(7 downto 0) := (others => '0');
  signal i_out : std_logic_vector(SAMP_W - 1 downto 0);
  signal q_out : std_logic_vector(SAMP_W - 1 downto 0);
begin

  dut : entity work.qam_mapper
    port map (qm => qm, sym => sym, i_out => i_out, q_out => q_out);

  process
    file f      : text;
    variable st : file_open_status;
    variable l  : line;
    variable vq, vc, ei, eq : integer;
    variable n, bad : natural := 0;
  begin
    file_open(st, f, VEC_FILE, read_mode);
    assert st = open_ok report "cannot open " & VEC_FILE severity failure;
    while not endfile(f) loop
      readline(f, l);
      read(l, vq);
      read(l, vc);
      read(l, ei);
      read(l, eq);
      qm  <= std_logic_vector(to_unsigned(vq, 2));
      sym <= std_logic_vector(to_unsigned(vc, 8));
      wait for 1 ns;
      n := n + 1;
      if to_integer(signed(i_out)) /= ei or to_integer(signed(q_out)) /= eq then
        bad := bad + 1;
        report "QAM mismatch qm=" & integer'image(vq) & " code=" & integer'image(vc) &
               " got " & integer'image(to_integer(signed(i_out))) & "," &
               integer'image(to_integer(signed(q_out))) &
               " expected " & integer'image(ei) & "," & integer'image(eq)
          severity error;
      end if;
    end loop;
    file_close(f);
    assert bad = 0 report "tb_qam FAIL: " & integer'image(bad) & " mismatches" severity failure;
    report "tb_qam PASS: " & integer'image(n) & " constellation points checked";
    wait;
  end process;

end architecture sim;
