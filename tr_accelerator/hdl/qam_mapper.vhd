-- qam_mapper: TS 38.211 clause 5.1 modulation mapper (combinational).
--
--   qm  = 0 QPSK, 1 16QAM, 2 64QAM, 3 256QAM
--   sym = bits b(0) .. b(7) of one symbol, b(i) at sym(i); only the lowest
--         2*(qm+1) bits are used. I uses b0,b2,b4,b6 and Q uses b1,b3,b5,b7.
--
--   QPSK  : (1-2b0)
--   16QAM : (1-2b0)(2-(1-2b2))
--   64QAM : (1-2b0)(4-(1-2b2)(2-(1-2b4)))
--   256QAM: (1-2b0)(8-(1-2b2)(4-(1-2b4)(2-(1-2b6))))
--
-- The integer level is multiplied by QAM_AMP(qm) = round(8192 / sqrt(M)).

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity qam_mapper is
  port (
    qm    : in  std_logic_vector(1 downto 0);
    sym   : in  std_logic_vector(7 downto 0);
    i_out : out std_logic_vector(SAMP_W - 1 downto 0);
    q_out : out std_logic_vector(SAMP_W - 1 downto 0)
  );
end entity qam_mapper;

architecture rtl of qam_mapper is

  function s (b : std_logic) return integer is
  begin
    if b = '1' then
      return -1;
    else
      return 1;
    end if;
  end function;

  function level (q : natural; b0, b1, b2, b3 : std_logic) return integer is
    variable a0, a1, a2, a3 : integer;
  begin
    a0 := s(b0);
    a1 := s(b1);
    a2 := s(b2);
    a3 := s(b3);
    case q is
      when 0      => return a0;
      when 1      => return a0 * (2 - a1);
      when 2      => return a0 * (4 - a1 * (2 - a2));
      when others => return a0 * (8 - a1 * (4 - a2 * (2 - a3)));
    end case;
  end function;

begin

  process (qm, sym)
    variable q  : natural range 0 to 3;
    variable li : integer;
    variable lq : integer;
  begin
    q  := to_integer(unsigned(qm));
    li := level(q, sym(0), sym(2), sym(4), sym(6));
    lq := level(q, sym(1), sym(3), sym(5), sym(7));
    i_out <= std_logic_vector(to_signed(li * QAM_AMP(q), SAMP_W));
    q_out <= std_logic_vector(to_signed(lq * QAM_AMP(q), SAMP_W));
  end process;

end architecture rtl;
