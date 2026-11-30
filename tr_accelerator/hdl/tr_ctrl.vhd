-- tr_ctrl: top-level sequencer. On 'start' it validates the configuration and
-- runs the three engines one after the other:
--     re_mapper (QAM + subcarrier mapping) -> ifft_core -> cp_inserter
-- Invalid configuration: no engine runs, 'err' and 'done' pulse for one cycle.
--
-- Valid configuration:
--   LOG2N_MIN <= log2n <= log2(NFFT_MAX)
--   nsc even, 2 <= nsc <= 2**log2n
--   l < 14 * 2**mu   (OFDM symbol index within the subframe)

library ieee;
use ieee.std_logic_1164.all;
use ieee.numeric_std.all;
use work.tr_pkg.all;

entity tr_ctrl is
  generic (
    NFFT_MAX : natural := 2048
  );
  port (
    clk, reset : in  std_logic;
    start      : in  std_logic;
    log2n      : in  std_logic_vector(3 downto 0);
    nsc        : in  std_logic_vector(11 downto 0);
    mu         : in  std_logic_vector(1 downto 0);
    l          : in  std_logic_vector(6 downto 0);
    go_map     : out std_logic;
    go_fft     : out std_logic;
    go_cp      : out std_logic;
    map_done   : in  std_logic;
    fft_done   : in  std_logic;
    cp_done    : in  std_logic;
    busy       : out std_logic;
    done       : out std_logic;   -- one-cycle pulse (also after an error)
    err        : out std_logic    -- one-cycle pulse
  );
end entity tr_ctrl;

architecture rtl of tr_ctrl is
  type state_t is (S_IDLE, S_MAP_GO, S_MAP_WAIT, S_FFT_GO, S_FFT_WAIT,
                   S_CP_GO, S_CP_WAIT);
  signal state : state_t := S_IDLE;

  signal valid : std_logic;
begin

  process (log2n, nsc, mu, l)
    variable lg, ns, m, ll : integer;
  begin
    lg := to_integer(unsigned(log2n));
    ns := to_integer(unsigned(nsc));
    m  := to_integer(unsigned(mu));
    ll := to_integer(unsigned(l));
    valid <= '0';
    if lg >= LOG2N_MIN and lg <= clog2(NFFT_MAX) then
      if ns >= 2 and ns mod 2 = 0 and ns <= 2 ** lg and ll < 14 * 2 ** m then
        valid <= '1';
      end if;
    end if;
  end process;

  go_map <= '1' when state = S_MAP_GO else '0';
  go_fft <= '1' when state = S_FFT_GO else '0';
  go_cp  <= '1' when state = S_CP_GO  else '0';
  busy   <= '0' when state = S_IDLE   else '1';

  process (clk, reset)
  begin
    if reset = '1' then
      state <= S_IDLE;
      done  <= '0';
      err   <= '0';
    elsif rising_edge(clk) then
      done <= '0';
      err  <= '0';
      case state is
        when S_IDLE =>
          if start = '1' then
            if valid = '1' then
              state <= S_MAP_GO;
            else
              err  <= '1';
              done <= '1';
            end if;
          end if;
        when S_MAP_GO   => state <= S_MAP_WAIT;
        when S_MAP_WAIT => if map_done = '1' then state <= S_FFT_GO; end if;
        when S_FFT_GO   => state <= S_FFT_WAIT;
        when S_FFT_WAIT => if fft_done = '1' then state <= S_CP_GO; end if;
        when S_CP_GO    => state <= S_CP_WAIT;
        when S_CP_WAIT  =>
          if cp_done = '1' then
            state <= S_IDLE;
            done  <= '1';
          end if;
      end case;
    end if;
  end process;

end architecture rtl;
