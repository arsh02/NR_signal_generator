-- ifft_core: iterative in-place radix-2 DIT IFFT, 1 butterfly per clock,
-- run-time size 2**log2n (128 .. NFFT_MAX).
--
--   * Input is loaded through the load port at BIT-REVERSED addresses
--     (re_mapper does this); the output is read in natural order.
--   * exp(+j*2*pi*k/N) twiddles (inverse transform).
--   * Every stage halves its result (rounded), so the total scaling is 1/N,
--     identical to numpy.fft.ifft. Internal words are INT_W = 24 bits with
--     FRAC_W = 8 guard bits (input is shifted left by FRAC_W on load).
--   * Butterfly pipeline: address -> RAM/ROM read -> multiply -> add/write.
--     Butterflies within a stage touch disjoint addresses, so the pipeline is
--     simply drained (DRAIN idle cycles) between stages.
--   * Latency: about (N/2 + DRAIN) * log2n cycles.
--
-- The RAM is written by two ports in the same cycle and read by two ports
-- plus the readout port (distributed RAM style, like the MIPS memories).

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity ifft_core is
  generic (
    NFFT_MAX : natural := 2048
  );
  port (
    clk, reset : in  std_logic;
    start      : in  std_logic;   -- one-cycle pulse, only while idle
    log2n      : in  std_logic_vector(3 downto 0);
    busy       : out std_logic;
    done       : out std_logic;   -- one-cycle pulse
    -- load port (idle only), samples are shifted left by FRAC_W
    ld_we      : in  std_logic;
    ld_addr    : in  std_logic_vector(clog2(NFFT_MAX) - 1 downto 0);
    ld_re      : in  std_logic_vector(SAMP_W - 1 downto 0);
    ld_im      : in  std_logic_vector(SAMP_W - 1 downto 0);
    -- result read port (asynchronous)
    rd_addr    : in  std_logic_vector(clog2(NFFT_MAX) - 1 downto 0);
    rd_re      : out std_logic_vector(INT_W - 1 downto 0);
    rd_im      : out std_logic_vector(INT_W - 1 downto 0)
  );
end entity ifft_core;

architecture rtl of ifft_core is

  constant LOGMAX : natural := clog2(NFFT_MAX);
  constant DRAIN  : natural := 4;
  constant WORD_W : natural := 2 * INT_W;
  constant PROD_W : natural := INT_W + TW_W;

  type ram_t is array (0 to NFFT_MAX - 1) of std_logic_vector(WORD_W - 1 downto 0);
  signal ram : ram_t := (others => (others => '0'));

  type state_t is (S_IDLE, S_RUN);
  signal state : state_t := S_IDLE;
  signal stage : integer range 0 to LOGMAX := 0;
  signal cnt   : integer range 0 to NFFT_MAX + DRAIN := 0;
  signal l2n   : integer range 1 to LOGMAX := 1;

  -- pipeline stage 1: addresses
  signal v1   : std_logic := '0';
  signal a0_1 : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal a1_1 : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal tw_1 : unsigned(LOGMAX - 2 downto 0) := (others => '0');

  -- pipeline stage 2: operands
  signal v2    : std_logic := '0';
  signal a0_2  : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal a1_2  : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal xa_re_2, xa_im_2 : signed(INT_W - 1 downto 0) := (others => '0');
  signal xb_re_2, xb_im_2 : signed(INT_W - 1 downto 0) := (others => '0');
  signal w_re_2, w_im_2   : signed(TW_W - 1 downto 0)  := (others => '0');

  -- pipeline stage 3: products
  signal v3    : std_logic := '0';
  signal a0_3  : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal a1_3  : unsigned(LOGMAX - 1 downto 0) := (others => '0');
  signal xa_re_3, xa_im_3 : signed(INT_W - 1 downto 0) := (others => '0');
  signal p_rr, p_ii, p_ri, p_ir : signed(PROD_W - 1 downto 0) := (others => '0');

  -- async reads
  signal ra0, ra1 : std_logic_vector(WORD_W - 1 downto 0);
  signal tw_cos, tw_sin : std_logic_vector(TW_W - 1 downto 0);

  -- butterfly outputs (combinational from stage 3)
  signal word0, word1 : std_logic_vector(WORD_W - 1 downto 0);
  signal ld_word : std_logic_vector(WORD_W - 1 downto 0);

begin

  busy <= '1' when state = S_RUN else '0';

  ------------------------------------------------------------------
  -- twiddle ROM and RAM reads
  ------------------------------------------------------------------
  rom_i : entity work.twiddle_rom
    generic map (NMAX => NFFT_MAX)
    port map (addr => std_logic_vector(tw_1), cos_o => tw_cos, sin_o => tw_sin);

  ra0 <= ram(to_integer(a0_1));
  ra1 <= ram(to_integer(a1_1));

  rd_re <= ram(to_integer(unsigned(rd_addr)))(INT_W - 1 downto 0);
  rd_im <= ram(to_integer(unsigned(rd_addr)))(WORD_W - 1 downto INT_W);

  ld_word <= std_logic_vector(shift_left(resize(signed(ld_im), INT_W), FRAC_W)) &
             std_logic_vector(shift_left(resize(signed(ld_re), INT_W), FRAC_W));

  ------------------------------------------------------------------
  -- Butterfly add / subtract (stage 3 -> RAM write data)
  ------------------------------------------------------------------
  process (p_rr, p_ii, p_ri, p_ir, xa_re_3, xa_im_3)
    variable wb_re, wb_im : signed(PROD_W downto 0);
    variable s_re, s_im, d_re, d_im : signed(INT_W downto 0);
    variable o0_re, o0_im, o1_re, o1_im : signed(INT_W - 1 downto 0);
  begin
    -- W * b, Q1.15 rounded
    wb_re := resize(p_rr, PROD_W + 1) - resize(p_ii, PROD_W + 1)
             + to_signed(2 ** (TW_W - 2), PROD_W + 1);
    wb_im := resize(p_ri, PROD_W + 1) + resize(p_ir, PROD_W + 1)
             + to_signed(2 ** (TW_W - 2), PROD_W + 1);
    wb_re := shift_right(wb_re, TW_W - 1);
    wb_im := shift_right(wb_im, TW_W - 1);

    s_re := resize(xa_re_3, INT_W + 1) + resize(wb_re, INT_W + 1);
    s_im := resize(xa_im_3, INT_W + 1) + resize(wb_im, INT_W + 1);
    d_re := resize(xa_re_3, INT_W + 1) - resize(wb_re, INT_W + 1);
    d_im := resize(xa_im_3, INT_W + 1) - resize(wb_im, INT_W + 1);

    -- divide by 2 with rounding
    o0_re := resize(shift_right(s_re + 1, 1), INT_W);
    o0_im := resize(shift_right(s_im + 1, 1), INT_W);
    o1_re := resize(shift_right(d_re + 1, 1), INT_W);
    o1_im := resize(shift_right(d_im + 1, 1), INT_W);

    word0 <= std_logic_vector(o0_im) & std_logic_vector(o0_re);
    word1 <= std_logic_vector(o1_im) & std_logic_vector(o1_re);
  end process;

  ------------------------------------------------------------------
  -- RAM write ports
  ------------------------------------------------------------------
  process (clk)
  begin
    if rising_edge(clk) then
      if ld_we = '1' then
        ram(to_integer(unsigned(ld_addr))) <= ld_word;
      end if;
      if v3 = '1' then
        ram(to_integer(a0_3)) <= word0;
        ram(to_integer(a1_3)) <= word1;
      end if;
    end if;
  end process;

  ------------------------------------------------------------------
  -- Sequencer and pipeline registers
  ------------------------------------------------------------------
  process (clk, reset)
    variable n_half : integer;
    variable lg     : integer;
    variable j, mask, pos, i0v, i1v : unsigned(LOGMAX - 1 downto 0);
  begin
    if reset = '1' then
      state <= S_IDLE;
      stage <= 0;
      cnt   <= 0;
      v1    <= '0';
      v2    <= '0';
      v3    <= '0';
      done  <= '0';
    elsif rising_edge(clk) then
      done <= '0';
      v1   <= '0';

      case state is
        when S_IDLE =>
          if start = '1' then
            lg := to_integer(unsigned(log2n));
            if lg < 1 then
              lg := 1;
            elsif lg > LOGMAX then
              lg := LOGMAX;
            end if;
            l2n   <= lg;
            stage <= 0;
            cnt   <= 0;
            state <= S_RUN;
          end if;

        when S_RUN =>
          n_half := 2 ** (l2n - 1);
          if cnt < n_half then
            j    := to_unsigned(cnt, LOGMAX);
            mask := shift_left(to_unsigned(1, LOGMAX), stage) - 1;
            pos  := j and mask;
            i0v  := shift_left(shift_right(j, stage), stage + 1) or pos;
            i1v  := i0v or shift_left(to_unsigned(1, LOGMAX), stage);
            v1   <= '1';
            a0_1 <= i0v;
            a1_1 <= i1v;
            tw_1 <= resize(shift_left(pos, LOGMAX - 1 - stage), LOGMAX - 1);
          end if;
          if cnt = n_half + DRAIN - 1 then
            cnt <= 0;
            if stage = l2n - 1 then
              state <= S_IDLE;
              done  <= '1';
            else
              stage <= stage + 1;
            end if;
          else
            cnt <= cnt + 1;
          end if;
      end case;

      -- stage 2: capture operands
      v2      <= v1;
      a0_2    <= a0_1;
      a1_2    <= a1_1;
      xa_re_2 <= signed(ra0(INT_W - 1 downto 0));
      xa_im_2 <= signed(ra0(WORD_W - 1 downto INT_W));
      xb_re_2 <= signed(ra1(INT_W - 1 downto 0));
      xb_im_2 <= signed(ra1(WORD_W - 1 downto INT_W));
      w_re_2  <= signed(tw_cos);
      w_im_2  <= signed(tw_sin);

      -- stage 3: multiply
      v3      <= v2;
      a0_3    <= a0_2;
      a1_3    <= a1_2;
      xa_re_3 <= xa_re_2;
      xa_im_3 <= xa_im_2;
      p_rr    <= xb_re_2 * w_re_2;
      p_ii    <= xb_im_2 * w_im_2;
      p_ri    <= xb_re_2 * w_im_2;
      p_ir    <= xb_im_2 * w_re_2;
    end if;
  end process;

end architecture rtl;
