-- re_mapper: bit stream -> QAM -> resource elements -> IFFT input bins.
--
-- Input bits are read from the input RAM (asynchronous read), 32 bits per
-- word, LSB first: word 0 bit 0 is b(0) of resource element 0. Resource
-- element i consumes bits [i*Qm, (i+1)*Qm) with Qm = 2*(qm+1).
--
-- Subcarrier mapping is the one used by NR_generator.py (genNRdownlink):
--     RE[0 .. Nsc/2-1]   -> bins NFFT-Nsc/2 .. NFFT-1
--     RE[Nsc/2 .. Nsc-1] -> bins 0 .. Nsc/2-1
-- all other bins are zero. The IFFT load address is the bit-reversed bin.
--
-- Phases: CLR (zero all NFFT entries) -> per RE: RD (refill bit buffer) -> MAP.

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity re_mapper is
  generic (
    NFFT_MAX : natural := 2048
  );
  port (
    clk, reset : in  std_logic;
    start      : in  std_logic;
    log2n      : in  std_logic_vector(3 downto 0);
    nsc        : in  std_logic_vector(11 downto 0);
    qm         : in  std_logic_vector(1 downto 0);
    busy       : out std_logic;
    done       : out std_logic;
    -- input RAM (asynchronous read)
    in_addr    : out std_logic_vector(clog2(NFFT_MAX / 4) - 1 downto 0);
    in_data    : in  std_logic_vector(31 downto 0);
    -- IFFT load port
    ld_we      : out std_logic;
    ld_addr    : out std_logic_vector(clog2(NFFT_MAX) - 1 downto 0);
    ld_re      : out std_logic_vector(SAMP_W - 1 downto 0);
    ld_im      : out std_logic_vector(SAMP_W - 1 downto 0)
  );
end entity re_mapper;

architecture rtl of re_mapper is

  constant LOGMAX : natural := clog2(NFFT_MAX);
  constant IN_AW  : natural := clog2(NFFT_MAX / 4);

  type state_t is (S_IDLE, S_CLR, S_RD, S_MAP);
  signal state : state_t := S_IDLE;

  signal cnt   : integer range 0 to NFFT_MAX := 0;
  signal wptr  : integer range 0 to NFFT_MAX / 4 := 0;
  signal buf   : unsigned(39 downto 0) := (others => '0');
  signal bcnt  : integer range 0 to 40 := 0;
  signal l2n   : integer range 0 to 15 := 7;
  signal nsc_i : integer range 0 to 4095 := 0;
  signal qmb   : integer range 0 to 8 := 2;

  signal qi, qq : std_logic_vector(SAMP_W - 1 downto 0);

begin

  busy <= '0' when state = S_IDLE else '1';

  in_addr <= std_logic_vector(to_unsigned(wptr mod (NFFT_MAX / 4), IN_AW));

  qam_i : entity work.qam_mapper
    port map (qm => qm, sym => std_logic_vector(buf(7 downto 0)), i_out => qi, q_out => qq);

  ------------------------------------------------------------------
  -- Load port (combinational from state)
  ------------------------------------------------------------------
  process (state, cnt, l2n, nsc_i, qi, qq)
    variable n, half, bin : integer;
  begin
    ld_we   <= '0';
    ld_addr <= (others => '0');
    ld_re   <= (others => '0');
    ld_im   <= (others => '0');
    n    := 2 ** l2n;
    half := nsc_i / 2;
    if cnt < half then
      bin := n - half + cnt;
    else
      bin := cnt - half;
    end if;
    if bin < 0 or bin > 4095 then
      bin := 0;
    end if;
    if state = S_CLR then
      ld_we   <= '1';
      ld_addr <= std_logic_vector(to_unsigned(cnt mod 2 ** LOGMAX, LOGMAX));
    elsif state = S_MAP then
      ld_we   <= '1';
      ld_addr <= std_logic_vector(resize(bitrev_n(to_unsigned(bin, 12), l2n), LOGMAX));
      ld_re   <= qi;
      ld_im   <= qq;
    end if;
  end process;

  ------------------------------------------------------------------
  -- Sequencer
  ------------------------------------------------------------------
  process (clk, reset)
  begin
    if reset = '1' then
      state <= S_IDLE;
      done  <= '0';
      cnt   <= 0;
      wptr  <= 0;
      buf   <= (others => '0');
      bcnt  <= 0;
    elsif rising_edge(clk) then
      done <= '0';
      case state is
        when S_IDLE =>
          if start = '1' then
            l2n   <= to_integer(unsigned(log2n));
            nsc_i <= to_integer(unsigned(nsc));
            qmb   <= 2 * (to_integer(unsigned(qm)) + 1);
            cnt   <= 0;
            wptr  <= 0;
            buf   <= (others => '0');
            bcnt  <= 0;
            state <= S_CLR;
          end if;

        when S_CLR =>
          if cnt = 2 ** l2n - 1 then
            cnt   <= 0;
            state <= S_RD;
          else
            cnt <= cnt + 1;
          end if;

        when S_RD =>
          if bcnt < qmb then
            buf  <= buf or shift_left(resize(unsigned(in_data), 40), bcnt);
            bcnt <= bcnt + 32;
            wptr <= wptr + 1;
          else
            state <= S_MAP;
          end if;

        when S_MAP =>
          buf  <= shift_right(buf, qmb);
          bcnt <= bcnt - qmb;
          if cnt = nsc_i - 1 then
            state <= S_IDLE;
            done  <= '1';
          else
            cnt   <= cnt + 1;
            state <= S_RD;
          end if;
      end case;
    end if;
  end process;

end architecture rtl;
