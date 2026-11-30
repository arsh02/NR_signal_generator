-- tr_accel_top: NR TX OFDM accelerator (one OFDM symbol per run).
--
--   MIPS lw/sw -> tr_regs -> input RAM -> re_mapper (QAM + RE mapping)
--                                      -> ifft_core -> cp_inserter -> output RAM
--
-- Bus: word-addressed slave with the MIPS DMEM shape (see tr_regs for the map).
--   busy : high while a symbol is processed
--   irq  : sticky DONE flag (cleared by START or CTRL.CLR)
-- NFFT_MAX must be a power of two between 128 and 2048.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity tr_accel_top is
  generic (
    NFFT_MAX : natural := 2048
  );
  port (
    clk, reset : in  std_logic;
    we         : in  std_logic;
    addr       : in  std_logic_vector(12 downto 0);
    wdata      : in  std_logic_vector(31 downto 0);
    rdata      : out std_logic_vector(31 downto 0);
    busy       : out std_logic;
    irq        : out std_logic
  );
end entity tr_accel_top;

architecture rtl of tr_accel_top is

  constant LOGMAX : natural := clog2(NFFT_MAX);
  constant IN_AW  : natural := clog2(NFFT_MAX / 4);
  constant OUT_AW : natural := clog2(out_depth(NFFT_MAX));

  -- configuration
  signal cfg_log2n : std_logic_vector(3 downto 0);
  signal cfg_mu    : std_logic_vector(1 downto 0);
  signal cfg_qm    : std_logic_vector(1 downto 0);
  signal cfg_l     : std_logic_vector(6 downto 0);
  signal cfg_gain  : std_logic_vector(3 downto 0);
  signal cfg_nsc   : std_logic_vector(11 downto 0);

  -- control
  signal start_s, busy_s, done_s, err_s : std_logic;
  signal go_map, go_fft, go_cp          : std_logic;
  signal map_done, fft_done, cp_done    : std_logic;
  signal out_len                        : std_logic_vector(15 downto 0);

  -- input RAM
  signal in_we_s    : std_logic;
  signal in_waddr   : std_logic_vector(8 downto 0);
  signal in_wdata   : std_logic_vector(31 downto 0);
  signal in_raddr   : std_logic_vector(IN_AW - 1 downto 0);
  signal in_rdata   : std_logic_vector(31 downto 0);

  -- IFFT ports
  signal ld_we      : std_logic;
  signal ld_addr    : std_logic_vector(LOGMAX - 1 downto 0);
  signal ld_re, ld_im : std_logic_vector(SAMP_W - 1 downto 0);
  signal fft_rd_addr  : std_logic_vector(LOGMAX - 1 downto 0);
  signal fft_rd_re, fft_rd_im : std_logic_vector(INT_W - 1 downto 0);

  -- output RAM
  signal out_we_s    : std_logic;
  signal out_waddr   : std_logic_vector(OUT_AW - 1 downto 0);
  signal out_wdata   : std_logic_vector(31 downto 0);
  signal out_raddr12 : std_logic_vector(11 downto 0);
  signal out_raddr   : std_logic_vector(OUT_AW - 1 downto 0);
  signal out_rdata   : std_logic_vector(31 downto 0);

  signal busy_map, busy_fft, busy_cp : std_logic;
  signal done_flag : std_logic;

begin

  assert NFFT_MAX >= 128 and NFFT_MAX <= 2048 and 2 ** LOGMAX = NFFT_MAX
    report "tr_accel_top: NFFT_MAX must be a power of two in 128 .. 2048"
    severity failure;

  busy <= busy_s;
  irq  <= done_flag;

  regs_i : entity work.tr_regs
    port map (
      clk => clk, reset => reset,
      we => we, addr => addr, wdata => wdata, rdata => rdata,
      cfg_log2n => cfg_log2n, cfg_mu => cfg_mu, cfg_qm => cfg_qm,
      cfg_l => cfg_l, cfg_gain => cfg_gain, cfg_nsc => cfg_nsc,
      start => start_s,
      busy => busy_s, done_pulse => done_s, err_pulse => err_s,
      out_len => out_len, done_flag => done_flag,
      in_we => in_we_s, in_addr => in_waddr, in_wdata => in_wdata,
      out_raddr => out_raddr12, out_rdata => out_rdata
    );

  ctrl_i : entity work.tr_ctrl
    generic map (NFFT_MAX => NFFT_MAX)
    port map (
      clk => clk, reset => reset, start => start_s,
      log2n => cfg_log2n, nsc => cfg_nsc, mu => cfg_mu, l => cfg_l,
      go_map => go_map, go_fft => go_fft, go_cp => go_cp,
      map_done => map_done, fft_done => fft_done, cp_done => cp_done,
      busy => busy_s, done => done_s, err => err_s
    );

  in_ram_i : entity work.tr_ram
    generic map (ADDR_W => IN_AW, DATA_W => 32)
    port map (
      clk => clk, we => in_we_s,
      waddr => in_waddr(IN_AW - 1 downto 0), wdata => in_wdata,
      raddr => in_raddr, rdata => in_rdata
    );

  map_i : entity work.re_mapper
    generic map (NFFT_MAX => NFFT_MAX)
    port map (
      clk => clk, reset => reset, start => go_map,
      log2n => cfg_log2n, nsc => cfg_nsc, qm => cfg_qm,
      busy => busy_map, done => map_done,
      in_addr => in_raddr, in_data => in_rdata,
      ld_we => ld_we, ld_addr => ld_addr, ld_re => ld_re, ld_im => ld_im
    );

  fft_i : entity work.ifft_core
    generic map (NFFT_MAX => NFFT_MAX)
    port map (
      clk => clk, reset => reset, start => go_fft, log2n => cfg_log2n,
      busy => busy_fft, done => fft_done,
      ld_we => ld_we, ld_addr => ld_addr, ld_re => ld_re, ld_im => ld_im,
      rd_addr => fft_rd_addr, rd_re => fft_rd_re, rd_im => fft_rd_im
    );

  cp_i : entity work.cp_inserter
    generic map (NFFT_MAX => NFFT_MAX)
    port map (
      clk => clk, reset => reset, start => go_cp,
      log2n => cfg_log2n, mu => cfg_mu, l => cfg_l, gain => cfg_gain,
      busy => busy_cp, done => cp_done, out_len => out_len,
      rd_addr => fft_rd_addr, rd_re => fft_rd_re, rd_im => fft_rd_im,
      out_we => out_we_s, out_addr => out_waddr, out_data => out_wdata
    );

  out_raddr <= out_raddr12(OUT_AW - 1 downto 0);

  out_ram_i : entity work.tr_ram
    generic map (ADDR_W => OUT_AW, DATA_W => 32)
    port map (
      clk => clk, we => out_we_s,
      waddr => out_waddr, wdata => out_wdata,
      raddr => out_raddr, rdata => out_rdata
    );

end architecture rtl;
