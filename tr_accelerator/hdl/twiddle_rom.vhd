-- twiddle_rom: IFFT twiddle factors exp(+j*2*pi*m/NMAX), m = 0 .. NMAX/2-1,
-- Q1.15 (cos/sin scaled by 32767). Table is computed at elaboration time with
-- ieee.math_real; asynchronous read.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use ieee.math_real.all;
use work.tr_pkg.all;

entity twiddle_rom is
  generic (
    NMAX : natural := 2048
  );
  port (
    addr  : in  std_logic_vector(clog2(NMAX) - 2 downto 0);
    cos_o : out std_logic_vector(TW_W - 1 downto 0);
    sin_o : out std_logic_vector(TW_W - 1 downto 0)
  );
end entity twiddle_rom;

architecture rtl of twiddle_rom is
  type tw_t is array (0 to NMAX / 2 - 1) of std_logic_vector(TW_W - 1 downto 0);

  function init_tw (is_sin : boolean) return tw_t is
    variable t : tw_t;
    variable a : real;
    variable v : integer;
  begin
    for m in 0 to NMAX / 2 - 1 loop
      a := 2.0 * MATH_PI * real(m) / real(NMAX);
      if is_sin then
        v := integer(round(sin(a) * 32767.0));
      else
        v := integer(round(cos(a) * 32767.0));
      end if;
      t(m) := std_logic_vector(to_signed(v, TW_W));
    end loop;
    return t;
  end function;

  constant COS_T : tw_t := init_tw(false);
  constant SIN_T : tw_t := init_tw(true);
begin
  cos_o <= COS_T(to_integer(unsigned(addr)));
  sin_o <= SIN_T(to_integer(unsigned(addr)));
end architecture rtl;
