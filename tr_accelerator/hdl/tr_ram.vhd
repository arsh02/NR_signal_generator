-- tr_ram: simple RAM, one synchronous write port, one asynchronous read port.
-- Same style as the MIPS DMEM: infers distributed (LUT) RAM.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;

entity tr_ram is
  generic (
    ADDR_W : natural := 9;
    DATA_W : natural := 32
  );
  port (
    clk   : in  std_logic;
    we    : in  std_logic;
    waddr : in  std_logic_vector(ADDR_W - 1 downto 0);
    wdata : in  std_logic_vector(DATA_W - 1 downto 0);
    raddr : in  std_logic_vector(ADDR_W - 1 downto 0);
    rdata : out std_logic_vector(DATA_W - 1 downto 0)
  );
end entity tr_ram;

architecture rtl of tr_ram is
  type ram_t is array (0 to 2 ** ADDR_W - 1) of std_logic_vector(DATA_W - 1 downto 0);
  signal ram : ram_t := (others => (others => '0'));
begin

  process (clk)
  begin
    if rising_edge(clk) then
      if we = '1' then
        ram(to_integer(unsigned(waddr))) <= wdata;
      end if;
    end if;
  end process;

  rdata <= ram(to_integer(unsigned(raddr)));

end architecture rtl;
