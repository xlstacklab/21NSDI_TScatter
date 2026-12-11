"""802.11a/g (non-HT OFDM, 20 MHz) packet receiver in numpy, written from the 802.11 standard (no Wi-Fi library).

decode(x, n0, fc) decodes the packet whose L-STF starts near sample n0 of x (20 MS/s, channel centred at 0 Hz).
Steps: coarse CFO (L-STF), timing (L-LTF correlation), fine CFO (L-LTF), channel estimate, L-SIG, data symbols with
pilot phase tracking and sample-clock correction (offset = CFO / fc, since each radio derives carrier and sample
clock from one crystal), soft demapping, deinterleaving, depuncturing, Viterbi (C, libviterbi.so), descrambling,
CRC-32 check of the FCS.
"""
import ctypes, os, zlib
import numpy as np

FS = 20e6
_lib = None


def _load():
    """libviterbi.so (build it once: gcc -O2 -shared -fPIC viterbi.c -o libviterbi.so)."""
    global _lib
    if _lib is None:
        _lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libviterbi.so"))
        _lib.viterbi.argtypes = [ctypes.POINTER(ctypes.c_float), ctypes.c_int, ctypes.POINTER(ctypes.c_ubyte)]
    return _lib


def viterbi(llr):
    _load(); llr = np.ascontiguousarray(llr, np.float32); n = llr.size // 2
    out = np.zeros(n, np.uint8)
    _lib.viterbi(llr.ctypes.data_as(ctypes.POINTER(ctypes.c_float)), n, out.ctypes.data_as(ctypes.POINTER(ctypes.c_ubyte)))
    return out


# ---- constants ----
_L = np.array([1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1, 0,
               1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, 1, 1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1], float)
KS = np.arange(-26, 27)
LTF64 = np.zeros(64, complex); LTF64[KS % 64] = _L
LTF_T = np.fft.ifft(LTF64)                                  # one 64-sample L-LTF symbol
USED = np.array([k for k in KS if k != 0])                  # 52 used subcarriers
PILOT_K = np.array([-21, -7, 7, 21]); PILOT_V = np.array([1, 1, 1, -1], float)
DATA_K = np.array([k for k in USED if k not in PILOT_K])    # 48 data subcarriers, ascending


def _scr(first7, n):
    s = [int(b) for b in first7]
    for k in range(7, 127): s.append(s[k - 7] ^ s[k - 4])
    return np.resize(np.array(s, np.uint8), n)            # the sequence repeats every 127 bits


POLARITY = 1 - 2 * _scr([0, 0, 0, 0, 1, 1, 1], 127).astype(float)
# rate bits R1..R4 -> (Mb/s, bits per subcarrier, coding rate)
RATES = {(1, 1, 0, 1): (6, 1, "1/2"), (1, 1, 1, 1): (9, 1, "3/4"), (0, 1, 0, 1): (12, 2, "1/2"),
         (0, 1, 1, 1): (18, 2, "3/4"), (1, 0, 0, 1): (24, 4, "1/2"), (1, 0, 1, 1): (36, 4, "3/4"),
         (0, 0, 0, 1): (48, 6, "2/3"), (0, 0, 1, 1): (54, 6, "3/4")}
_PAM = {1: ([-1, 1], [[0], [1]]),
        2: ([-1, 1], [[0], [1]]),
        4: ([-3, -1, 1, 3], [[0, 0], [0, 1], [1, 1], [1, 0]]),
        6: ([-7, -5, -3, -1, 1, 3, 5, 7], [[0, 0, 0], [0, 0, 1], [0, 1, 1], [0, 1, 0],
                                           [1, 1, 0], [1, 1, 1], [1, 0, 1], [1, 0, 0]])}
_NORM = {1: 1.0, 2: np.sqrt(2), 4: np.sqrt(10), 6: np.sqrt(42)}


def _deint_idx(ncbps, nbpsc):
    s = max(nbpsc // 2, 1); k = np.arange(ncbps)
    i = (ncbps // 16) * (k % 16) + k // 16
    j = s * (i // s) + (i + ncbps - (16 * i // ncbps)) % s
    return j          # coded bit k sits at interleaved position j[k]


_DEINT = {n: _deint_idx(48 * n, n) for n in (1, 2, 4, 6)}


def demap(eq, nbpsc, w):
    """eq: (nsym, 48) equalized symbols; w: (1, 48) reliability weights. Returns (nsym, 48*nbpsc) LLRs."""
    z = eq * _NORM[nbpsc]
    if nbpsc == 1:
        l = _axis_llr_n(z.real, 1)
    else:
        k = nbpsc // 2
        l = np.concatenate([_axis_llr_n(z.real, k), _axis_llr_n(z.imag, k)], -1)
    return (l * w[..., None]).reshape(eq.shape[0], -1)


def _axis_llr_n(y, nbits):
    key = {1: 2, 2: 4, 3: 6}[nbits]
    lv, lab = _PAM[key]; lv = np.array(lv, float); lab = np.array(lab)
    d = (y[..., None] - lv) ** 2
    return np.stack([d[..., lab[:, b] == 1].min(-1) - d[..., lab[:, b] == 0].min(-1) for b in range(lab.shape[1])], -1)


def depuncture(c, rate):
    if rate == "1/2": return c
    if rate == "2/3":       # A0 B0 A1 (B1 punctured)
        c = c[: len(c) // 3 * 3].reshape(-1, 3)
        o = np.zeros((c.shape[0], 4), np.float32); o[:, 0], o[:, 1], o[:, 2] = c[:, 0], c[:, 1], c[:, 2]
        return o.ravel()
    c = c[: len(c) // 4 * 4].reshape(-1, 4)    # 3/4: A0 B0 A1 B2 (B1, A2 punctured)
    o = np.zeros((c.shape[0], 6), np.float32); o[:, 0], o[:, 1], o[:, 2], o[:, 5] = c[:, 0], c[:, 1], c[:, 2], c[:, 3]
    return o.ravel()


def _fft_sym(x, pos, kk):
    """FFT of the 64 samples at fractional position pos, returned on subcarriers kk (signed)."""
    ip = int(np.floor(pos + 0.5)); f = pos - ip
    Y = np.fft.fft(x[ip:ip + 64])[kk % 64]
    return Y * np.exp(2j * np.pi * kk * f / 64)


def decode(x, n0, fc=2437e6, want_eq=False):
    """x: complex IQ at 20 MS/s; n0: approximate L-STF start. Returns a dict (ok=False plus 'stage' on failure)."""
    r = {"ok": False, "stage": "preamble"}
    if n0 < 0 or n0 + 480 > len(x): return r
    x = x[n0:n0 + 120000]; base = n0; n0 = 0            # longest 6 Mb/s packet (4095 B) is 110 k samples
    a = x[n0 + 16:n0 + 144]
    if abs(np.vdot(a[:-16], a[16:])) < 0.6 * np.sum(np.abs(a[16:]) ** 2):   # L-STF repeats every 16 samples
        return r
    cfo1 = np.angle(np.vdot(a[:-16], a[16:])) * FS / (2 * np.pi * 16)
    y = x[:600] * np.exp(-2j * np.pi * cfo1 / FS * np.arange(600))
    # L-LTF: first 64-sample symbol nominally at 192 (160 L-STF + 32 GI2)
    seg = y[100:420]
    c = np.abs(np.correlate(seg, LTF_T, "valid"))
    c2 = c[:-64] + c[64:]
    t1 = 100 + int(np.argmax(c2))
    l1, l2 = y[t1:t1 + 64], y[t1 + 64:t1 + 128]
    cfo2 = np.angle(np.vdot(l1, l2)) * FS / (2 * np.pi * 64)
    cfo = cfo1 + cfo2

    def rot(m):          # first m samples with the whole CFO removed
        m = min(m, len(x)); return x[:m] * np.exp(-2j * np.pi * cfo / FS * np.arange(m))
    y = rot(t1 + 400)
    ep = cfo / fc
    B = 3                                   # FFT windows start 3 samples into the cyclic prefix
    Y1 = _fft_sym(y, t1 - B, USED); Y2 = _fft_sym(y, t1 + 64 - B, USED)
    Lu = _L[USED + 26]
    H = (Y1 + Y2) / 2 * Lu
    nv = np.mean(np.abs(Y1 - Y2) ** 2) / 2
    snr = 10 * np.log10(np.mean(np.abs(H) ** 2) / max(nv, 1e-20))
    pw = 10 * np.log10(np.mean(np.abs(np.r_[l1, l2]) ** 2) + 1e-20)
    r.update(cfo=cfo, snr=snr, pow=pw, t_ltf=base + t1, start=base + t1 - 192)
    if snr < 3: r["stage"] = "L-SIG"; return r          # no OFDM preamble: noise or a non-OFDM burst
    Hd = H[np.searchsorted(USED, DATA_K)]; Hp = H[np.searchsorted(USED, PILOT_K)]
    w = (np.abs(Hd) ** 2 / max(nv, 1e-20))[None, :]

    PI_ = np.searchsorted(USED, PILOT_K); DI_ = np.searchsorted(USED, DATA_K); K64 = USED % 64

    def syms(m):
        """equalized data subcarriers of OFDM symbols m (0 = L-SIG), pilot phase removed; None if past the end."""
        pos = t1 + (128 + 80 * m + 16 - B) / (1 + ep)
        ip = np.floor(pos + 0.5).astype(int); f = pos - ip
        if ip[-1] + 64 > len(y): return None
        Y = np.fft.fft(y[ip[:, None] + np.arange(64)], axis=1)[:, K64] * np.exp(2j * np.pi * USED[None, :] * f[:, None] / 64)
        P = Y[:, PI_] / Hp
        ph = np.angle(np.sum(P * PILOT_V * POLARITY[m % 127][:, None], axis=1))
        return Y[:, DI_] / Hd * np.exp(-1j * ph)[:, None]

    s0 = syms(np.array([0]))
    if s0 is None: return r
    llr = demap(s0, 1, w)[0]
    bits = viterbi(llr[_DEINT[1]])
    rk = tuple(int(b) for b in bits[:4])
    ln = int(sum(int(b) << i for i, b in enumerate(bits[5:17])))
    if rk not in RATES or int(bits[:18].sum()) % 2 or ln < 14:
        r["stage"] = "L-SIG"; return r
    mbps, nb, cr = RATES[rk]
    if mbps == 6:      # 802.11n/ac/ax also start with a 6 Mb/s L-SIG: look at the next two symbols
        e = syms(np.array([1, 2]))
        if e is not None:
            q = np.mean(e.imag ** 2, 1) / (np.mean(e.real ** 2, 1) + 1e-12)          # QBPSK: HT-SIG, VHT-SIG-A2
            rho = abs(np.vdot(s0[0], e[0])) / (np.linalg.norm(s0[0]) * np.linalg.norm(e[0]) + 1e-12)  # HE RL-SIG
            fmt = "HT" if q[0] > 2 else "VHT" if q[1] > 2 else "HE" if rho > 0.8 else None
            if fmt:
                r.update(stage=fmt, nsamp=400 + 80 * int(np.ceil((16 + 8 * ln + 6) / 24))); return r
    ndbps = {"1/2": 24, "2/3": 32, "3/4": 36}[cr] * nb
    nsym = int(np.ceil((16 + 8 * ln + 6) / ndbps))
    r.update(stage="data", mbps=mbps, len=ln, nsym=nsym, nsamp=400 + 80 * nsym)
    y = rot(t1 + int((128 + 80 * (nsym + 1)) / (1 + ep)) + 80)
    if t1 + int((128 + 80 * (nsym + 1)) / (1 + ep)) + 70 > len(y): r["stage"] = "short"; return r
    eqs = syms(np.arange(1, nsym + 1))
    if eqs is None: r["stage"] = "short"; return r
    L = demap(eqs, nb, w)
    L = L[:, _DEINT[nb]].ravel()
    db = viterbi(depuncture(L, cr))
    sc = _scr(db[:7], len(db))
    d = db ^ sc
    psdu = np.packbits(d[16:16 + 8 * ln].reshape(-1, 8)[:, ::-1], axis=1).ravel().tobytes()
    ok = zlib.crc32(psdu[:-4]) == int.from_bytes(psdu[-4:], "little")
    evm = 10 * np.log10(np.mean(np.abs(eqs - _nearest(eqs, nb)) ** 2) + 1e-20)
    r.update(ok=bool(ok), stage="fcs" if not ok else "ok", psdu=psdu, evm=evm,
             src=":".join(f"{b:02x}" for b in psdu[10:16]) if ln >= 24 else "", fctl=psdu[0])
    if want_eq: r["eq"] = eqs
    if want_eq:          # for the tag decoder: FFT outputs of the data symbols on USED, before equalization and pilot tracking
        m = np.arange(1, nsym + 1); pos = t1 + (128 + 80 * m + 16 - B) / (1 + ep)
        ip = np.floor(pos + 0.5).astype(int); f = pos - ip
        r["raw"] = np.fft.fft(y[ip[:, None] + np.arange(64)], axis=1)[:, K64] * np.exp(2j * np.pi * USED[None, :] * f[:, None] / 64)
        r["H"] = H; r["nv"] = nv; r["B"] = B
        r["scr7"] = [int(b) for b in db[:7]]          # scrambler state: the first 7 scrambled SERVICE bits
    return r


def _nearest(eq, nb):
    lv = np.array(_PAM[nb][0], float) / _NORM[nb]
    if nb == 1: return lv[np.abs(eq.real[..., None] - lv).argmin(-1)] + 0j
    return lv[np.abs(eq.real[..., None] - lv).argmin(-1)] + 1j * lv[np.abs(eq.imag[..., None] - lv).argmin(-1)]


def find_bursts(x, thr_db=10.0, floor=None, blk=16, min_us=4.0):
    """Start indices of energy bursts (block power above floor + thr_db for at least min_us)."""
    nb = len(x) // blk
    p = (np.abs(x[:nb * blk]) ** 2).reshape(nb, blk).mean(1)
    if floor is None: floor = np.percentile(p, 20)
    on = p > floor * 10 ** (thr_db / 10)
    e = np.flatnonzero(np.diff(np.r_[0, on.astype(np.int8), 0]))
    st, en = e[0::2], e[1::2]
    keep = (en - st) * blk >= min_us * 1e-6 * FS
    return st[keep] * blk, floor


if __name__ == "__main__":
    import sys, time
    fn = sys.argv[1]
    x = np.fromfile(fn, np.complex64).astype(np.complex128)
    st, fl = find_bursts(x)
    t0 = time.time(); nok = 0; nall = 0; nxt = 0
    for s in st:
        if s < nxt: continue
        r = decode(x, max(0, s - 8))
        if r.get("stage") in ("preamble",): continue
        nall += 1; nok += r["ok"]
        print(f"{r.get('start', s):9d} {r.get('mbps', 0):2d} Mb/s {r.get('len', 0):5d} B  {r['stage']:6s} "
              f"{r.get('src', ''):17s} CFO {r['cfo']:8.0f} Hz  {r['pow']:6.1f} dBFS  SNR {r['snr']:5.1f}  "
              f"EVM {r.get('evm', 0):6.1f}")
        nxt = s + r.get("nsamp", 400)
    print(f"{nall} packets with a preamble, {nok} FCS ok, {time.time() - t0:.2f} s")
