-- tr_regs: 32-bit word-addressed memory-mapped slave (MIPS lw/sw friendly).
-- Same port shape as the MIPS DMEM: clk, we, addr, wdata, rdata; rdata is
-- combinational (asynchronous read), writes happen on the rising clock edge.
--
-- Word address map (addr is a WORD address, byte address = 4 * addr):
--
--   0x0000 CTRL    W   [0] START (ignored while busy), [1] CLR (clear DONE/ERR)
--   0x0001 CFG     RW  [3:0] LOG2N  [5:4] MU  [7:6] QM  [14:8] L  [19:16] GAIN
--   0x0002 NSC     RW  [11:0] number of occupied subcarriers (even)
--   0x0003 STATUS  R   [0] BUSY  [1] DONE  [2] ERR  [31:16] OUT_LEN
--   0x0004 ID      R   0x54520001
--   0x0400 - 0x05FF    IN window  (W)  packed QAM bits, 32 per word, LSB first
--   0x0800 - ...       OUT window (R)  samples, I = [31:16], Q = [15:0]
--
-- CFG, NSC and the IN window ignore writes while BUSY. DONE is sticky: set
-- when a run (or a rejected start) finishes, cleared by START or CTRL.CLR.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity tr_regs is
  port (
    clk, reset : in  std_logic;
    -- bus slave
    we         : in  std_logic;
    addr       : in  std_logic_vector(12 downto 0);
    wdata      : in  std_logic_vector(31 downto 0);
    rdata      : out std_logic_vector(31 downto 0);
    -- configuration
    cfg_log2n  : out std_logic_vector(3 downto 0);
    cfg_mu     : out std_logic_vector(1 downto 0);
    cfg_qm     : out std_logic_vector(1 downto 0);
    cfg_l      : out std_logic_vector(6 downto 0);
    cfg_gain   : out std_logic_vector(3 downto 0);
    cfg_nsc    : out std_logic_vector(11 downto 0);
    start      : out std_logic;
    -- status from the sequencer
    busy       : in  std_logic;
    done_pulse : in  std_logic;
    err_pulse  : in  std_logic;
    out_len    : in  std_logic_vector(15 downto 0);
    done_flag  : out std_logic;
    -- input RAM write port
    in_we      : out std_logic;
    in_addr    : out std_logic_vector(8 downto 0);
    in_wdata   : out std_logic_vector(31 downto 0);
    -- output RAM read port
    out_raddr  : out std_logic_vector(11 downto 0);
    out_rdata  : in  std_logic_vector(31 downto 0)
  );
end entity tr_regs;

architecture rtl of tr_regs is
  signal log2n_r : std_logic_vector(3 downto 0) := std_logic_vector(to_unsigned(LOG2N_MIN, 4));
  signal mu_r    : std_logic_vector(1 downto 0) := (others => '0');
  signal qm_r    : std_logic_vector(1 downto 0) := (others => '0');
  signal l_r     : std_logic_vector(6 downto 0) := (others => '0');
  signal gain_r  : std_logic_vector(3 downto 0) := (others => '0');
  signal nsc_r   : std_logic_vector(11 downto 0) := (others => '0');
  signal done_s  : std_logic := '0';
  signal err_s   : std_logic := '0';

  signal sel_reg, sel_in, sel_out : std_logic;
  signal start_i : std_logic;
begin

  sel_reg <= '1' when addr(12 downto 10) = "000" else '0';
  sel_in  <= '1' when addr(12 downto 10) = "001" else '0';
  sel_out <= addr(12) or addr(11);

  start_i <= we and sel_reg and wdata(0) and (not busy)
             when addr(3 downto 0) = "0000" else '0';
  start   <= start_i;

  cfg_log2n <= log2n_r;
  cfg_mu    <= mu_r;
  cfg_qm    <= qm_r;
  cfg_l     <= l_r;
  cfg_gain  <= gain_r;
  cfg_nsc   <= nsc_r;
  done_flag <= done_s;

  in_we    <= we and sel_in and (not busy);
  in_addr  <= addr(8 downto 0);
  in_wdata <= wdata;

  out_raddr <= (not addr(11)) & addr(10 downto 0);

  process (clk, reset)
  begin
    if reset = '1' then
      log2n_r <= std_logic_vector(to_unsigned(LOG2N_MIN, 4));
      mu_r    <= (others => '0');
      qm_r    <= (others => '0');
      l_r     <= (others => '0');
      gain_r  <= (others => '0');
      nsc_r   <= (others => '0');
      done_s  <= '0';
      err_s   <= '0';
    elsif rising_edge(clk) then
      if we = '1' and sel_reg = '1' then
        case addr(3 downto 0) is
          when "0000" =>
            if wdata(1) = '1' or start_i = '1' then
              done_s <= '0';
              err_s  <= '0';
            end if;
          when "0001" =>
            if busy = '0' then
              log2n_r <= wdata(3 downto 0);
              mu_r    <= wdata(5 downto 4);
              qm_r    <= wdata(7 downto 6);
              l_r     <= wdata(14 downto 8);
              gain_r  <= wdata(19 downto 16);
            end if;
          when "0010" =>
            if busy = '0' then
              nsc_r <= wdata(11 downto 0);
            end if;
          when others => null;
        end case;
      end if;
      if done_pulse = '1' then
        done_s <= '1';
      end if;
      if err_pulse = '1' then
        err_s <= '1';
      end if;
    end if;
  end process;

  process (sel_out, sel_reg, addr, out_rdata, log2n_r, mu_r, qm_r, l_r, gain_r,
           nsc_r, busy, done_s, err_s, out_len)
  begin
    rdata <= (others => '0');
    if sel_out = '1' then
      rdata <= out_rdata;
    elsif sel_reg = '1' then
      case addr(3 downto 0) is
        when "0001" =>
          rdata(3 downto 0)   <= log2n_r;
          rdata(5 downto 4)   <= mu_r;
          rdata(7 downto 6)   <= qm_r;
          rdata(14 downto 8)  <= l_r;
          rdata(19 downto 16) <= gain_r;
        when "0010" =>
          rdata(11 downto 0) <= nsc_r;
        when "0011" =>
          rdata(0)            <= busy;
          rdata(1)            <= done_s;
          rdata(2)            <= err_s;
          rdata(31 downto 16) <= out_len;
        when "0100" =>
          rdata <= ID_VALUE;
        when others => null;
      end case;
    end if;
  end process;

end architecture rtl;
