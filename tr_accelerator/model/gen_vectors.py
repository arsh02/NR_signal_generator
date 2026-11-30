#!/usr/bin/env python3
"""Golden-vector generator for the NR TX OFDM accelerator (tr_accelerator).

The model is a minimal numpy re-implementation of the downlink path of
NR_signal_generator/NR_generator.py (NRparameters + genNRdownlink) with
windowing and filtering switched off, i.e. for each OFDM symbol:

    bits -> QAM (TS 38.211 5.1) -> resource elements -> subcarrier mapping
         -> IFFT (1/N, as numpy.fft.ifft) -> cyclic prefix (TS 38.211 5.3.1)

It deliberately does not import the NR class (which needs scipy/matplotlib).

Files written to --outdir (default ../sim/vectors):

    qam_table.txt   qm code I Q          exact integer constellation table
    cp_table.txt    log2n mu l ncp       cyclic prefix lengths
    ifft_cases.txt  IFFT core stimulus + golden (internal fixed-point units)
    sys_cases.txt   full-chain stimulus (packed bit words) + golden samples

Usage:  python3 gen_vectors.py [--outdir DIR] [--seed N]
"""
import argparse
import os

import numpy as np

# ----------------------------------------------------------------------------
# Fixed-point conventions (must match hdl/tr_pkg.vhd)
# ----------------------------------------------------------------------------
K_AMP = 0.25 * 32768.0            # constellation RMS (complex) in LSB
QAM_AMP = (5793, 2591, 1264, 628)  # round(K_AMP / sqrt(M)), M = 2,10,42,170
QAM_NORM = (2.0, 10.0, 42.0, 170.0)  # M: sqrt(M) normalises avg power to 1
FRAC_W = 8                        # IFFT internal fractional guard bits
SAMP_MAX = 30000                  # target peak for output gain selection


def check_constants():
    for qm in range(4):
        exact = K_AMP / np.sqrt(QAM_NORM[qm])
        assert abs(exact - QAM_AMP[qm]) < 0.5, (qm, exact, QAM_AMP[qm])


# ----------------------------------------------------------------------------
# TS 38.211 clause 5.1 constellation mapping (QPSK, 16/64/256QAM)
# ----------------------------------------------------------------------------
def qam_levels(qm, bits):
    """Integer constellation levels (before 1/sqrt(M) normalisation).

    bits: array (M, 2*(qm+1)), column i is b(i) of each symbol.
    """
    s = 1.0 - 2.0 * bits.astype(float)

    def axis(a):
        if qm == 0:
            return a[0]
        if qm == 1:
            return a[0] * (2 - a[1])
        if qm == 2:
            return a[0] * (4 - a[1] * (2 - a[2]))
        return a[0] * (8 - a[1] * (4 - a[2] * (2 - a[3])))

    nb = qm + 1
    lev_i = axis([s[:, 2 * k] for k in range(nb)])
    lev_q = axis([s[:, 2 * k + 1] for k in range(nb)])
    return lev_i, lev_q


def qam_map(qm, bits):
    """Unit average power complex constellation points."""
    lev_i, lev_q = qam_levels(qm, bits)
    return (lev_i + 1j * lev_q) / np.sqrt(QAM_NORM[qm])


# ----------------------------------------------------------------------------
# NRparameters (cyclic prefix part), kept in the original floating point form
# ----------------------------------------------------------------------------
def nr_cp_lengths(mu, nfft):
    Tc = 1.0 / (15e3 * 2 ** mu * nfft)
    Ts = 1.0 / (15e3 * 2048)
    k = Ts / Tc
    ncp1 = 144 * k * (1 / (2 ** mu)) + 16 * k   # first symbol of half subframe
    ncp2 = 144 * k * (1 / (2 ** mu))            # all other symbols
    return int(round(ncp1)), int(round(ncp2))


def cp_samples(log2n, mu, l):
    ncp1, ncp2 = nr_cp_lengths(mu, 2 ** log2n)
    # genNRdownlink: first window for symbol 0 and every 7*2^mu-th symbol
    return ncp1 if (l % (7 * 2 ** mu)) == 0 else ncp2


# ----------------------------------------------------------------------------
# One OFDM symbol (genNRdownlink with Lroll = 0)
# ----------------------------------------------------------------------------
def ofdm_symbol(re_vec, log2n, mu, l):
    nfft = 2 ** log2n
    nsc = len(re_vec)
    sc = np.zeros(nfft, complex)
    sc[nfft - nsc // 2:nfft] = re_vec[0:nsc // 2]
    sc[0:nsc // 2] = re_vec[nsc // 2:]
    x = np.fft.ifft(sc)
    ncp = cp_samples(log2n, mu, l)
    return np.concatenate((x[nfft - ncp:], x)), x, ncp


def pack_bits(bits):
    """Pack a 1-D bit array LSB first into 32-bit words (zero padded)."""
    nwords = (len(bits) + 31) // 32
    padded = np.zeros(nwords * 32, dtype=np.uint64)
    padded[:len(bits)] = bits
    words = []
    for w in range(nwords):
        v = 0
        for i in range(32):
            v |= int(padded[32 * w + i]) << i
        words.append(v)
    return words


# ----------------------------------------------------------------------------
# File writers
# ----------------------------------------------------------------------------
def write_qam_table(path):
    with open(path, "w") as f:
        for qm in range(4):
            qmb = 2 * (qm + 1)
            codes = np.arange(2 ** qmb)
            bits = np.array([[(c >> i) & 1 for i in range(qmb)] for c in codes])
            lev_i, lev_q = qam_levels(qm, bits)
            for c in codes:
                f.write("%d %d %d %d\n" % (qm, c,
                                           int(round(lev_i[c])) * QAM_AMP[qm],
                                           int(round(lev_q[c])) * QAM_AMP[qm]))


def write_cp_table(path):
    with open(path, "w") as f:
        for log2n in range(7, 12):
            for mu in range(4):
                for l in range(14 * 2 ** mu):
                    f.write("%d %d %d %d\n" % (log2n, mu, l,
                                               cp_samples(log2n, mu, l)))


def write_ifft_cases(path, rng, log2ns):
    with open(path, "w") as f:
        f.write("%d\n" % len(log2ns))
        for log2n in log2ns:
            n = 2 ** log2n
            x = rng.randint(-8000, 8001, n) + 1j * rng.randint(-8000, 8001, n)
            y = np.fft.ifft(x) * (2 ** FRAC_W)
            f.write("%d\n" % log2n)
            for v in x:
                f.write("%d %d\n" % (int(v.real), int(v.imag)))
            for v in y:
                f.write("%d %d\n" % (int(round(v.real)), int(round(v.imag))))


# (log2n, mu, qm, l, nsc, comment)
SYS_CASES = [
    (7, 0, 0, 0, 108, "N=128  mu0 QPSK   first symbol"),
    (7, 1, 1, 14, 108, "N=128  mu1 16QAM  first symbol of 2nd half-subframe"),
    (7, 0, 0, 1, 12, "N=128  mu0 QPSK   one RB only"),
    (8, 0, 2, 3, 216, "N=256  mu0 64QAM  normal symbol"),
    (8, 3, 3, 0, 216, "N=256  mu3 256QAM first symbol"),
    (9, 2, 3, 5, 432, "N=512  mu2 256QAM normal symbol"),
    (10, 1, 2, 7, 864, "N=1024 mu1 64QAM"),
    (11, 1, 2, 7, 1200, "N=2048 mu1 64QAM  100 RB"),
]


def write_sys_cases(path, rng):
    with open(path, "w") as f:
        f.write("%d\n" % len(SYS_CASES))
        for (log2n, mu, qm, l, nsc, _c) in SYS_CASES:
            qmb = 2 * (qm + 1)
            bits = rng.randint(0, 2, nsc * qmb)
            re_vec = qam_map(qm, bits.reshape(nsc, qmb))
            sym, x, ncp = ofdm_symbol(re_vec, log2n, mu, l)
            peak = np.max(np.abs(np.concatenate((x.real, x.imag)))) * K_AMP
            gain = int(min(15, np.floor(np.log2(SAMP_MAX / peak))))
            scale = K_AMP * 2 ** gain
            words = pack_bits(bits)
            f.write("%d %d %d %d %d %d %d %d\n" %
                    (log2n, mu, qm, l, gain, nsc, len(words), len(sym)))
            for w in words:
                f.write("%08x\n" % w)
            for v in sym * scale:
                f.write("%d %d\n" % (int(round(v.real)), int(round(v.imag))))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default=os.path.join(here, "..", "sim", "vectors"))
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    check_constants()
    os.makedirs(args.outdir, exist_ok=True)
    rng = np.random.RandomState(args.seed)

    write_qam_table(os.path.join(args.outdir, "qam_table.txt"))
    write_cp_table(os.path.join(args.outdir, "cp_table.txt"))
    write_ifft_cases(os.path.join(args.outdir, "ifft_cases.txt"), rng, [7, 8, 11])
    write_sys_cases(os.path.join(args.outdir, "sys_cases.txt"), rng)
    print("vectors written to", os.path.abspath(args.outdir))


if __name__ == "__main__":
    main()
