"""Shared pieces of the TScatter receiver: 802.11a/g transmitter model, tag model and the tag's rate-2/3 code.

Tag model (continuous time). The tag multiplies the Wi-Fi waveform s(t) by p(t) = +-1, constant over one 50 ns chip
(one cycle of its 20 MHz square wave, turned by 0 or pi). The receiver keeps only its own 20 MHz, so what subcarrier k
of a 64-sample FFT window sees is the Fourier coefficient of s(t) p(t) at k * 312.5 kHz:
    Y_k / H_k = (1 / T) * integral over the window of s(t) p(t) exp(-j 2 pi k t / T) dt = sum_n v_n A_kn
with v_n = +-1 the chips and A_kn the same integral over chip n alone. s(t) is known (known frame), so A is known
once the chip timing tau (time of the first tag chip after the start of an OFDM symbol) is known. H is the channel
estimate from the preamble, which the tag reflects with all chips +1.
"""
import numpy as np

USED = np.array([k for k in range(-26, 27) if k != 0])
PILOT_K = np.array([-21, -7, 7, 21]); PILOT_V = np.array([1.0, 1, 1, -1])
DATA_K = np.array([k for k in USED if k not in PILOT_K])
PI_ = np.searchsorted(USED, PILOT_K); DI_ = np.searchsorted(USED, DATA_K)
RATE = {6: (1, '1/2'), 9: (1, '3/4'), 12: (2, '1/2'), 18: (2, '3/4'), 24: (4, '1/2'), 36: (4, '3/4'), 48: (6, '2/3'), 54: (6, '3/4')}
NDBPS = {m: int(48 * nb * eval(cr)) for m, (nb, cr) in RATE.items()}
MOD = {1: 'BPSK', 2: 'QPSK', 4: '16-QAM', 6: '64-QAM'}
_LEV = {1: (np.array([-1.0, 1]), 1.0), 2: (np.array([-1.0, 1]), np.sqrt(2)),
        4: (np.array([-3.0, -1, 3, 1]), np.sqrt(10)), 6: (np.array([-7.0, -5, -1, -3, 7, 5, 1, 3]), np.sqrt(42))}   # index = bits as a number, first bit = MSB


def scr_seq(first7, n):
    s = [int(b) for b in first7]
    for k in range(7, 127): s.append(s[k - 7] ^ s[k - 4])
    return np.resize(np.array(s, np.uint8), n)


POLARITY = 1 - 2 * scr_seq([0, 0, 0, 0, 1, 1, 1], 127).astype(float)
SEEDS = [[(v >> i) & 1 for i in range(7)] for v in range(1, 128)]


def _interleave_idx(ncbps, nbpsc):
    s = max(nbpsc // 2, 1); k = np.arange(ncbps)
    i = (ncbps // 16) * (k % 16) + k // 16
    return s * (i // s) + (i + ncbps - (16 * i // ncbps)) % s          # coded bit k goes to position j[k]


def conv_half(b):
    """rate-1/2 encoder of 802.11 (133, 171 octal): returns A, B streams."""
    p = np.concatenate([np.zeros(6, np.uint8), b])
    n = len(b); x = [p[6 - d:6 - d + n] for d in range(7)]            # x[d] = input delayed by d
    return x[0] ^ x[2] ^ x[3] ^ x[5] ^ x[6], x[0] ^ x[1] ^ x[2] ^ x[3] ^ x[6]


def tx_symbols(psdu: bytes, mbps: int, first7):
    """Frequency-domain data symbols [nsym, 64] (FFT order) of an 802.11a/g frame, pilots included."""
    nb, cr = RATE[mbps]; ndbps = NDBPS[mbps]; nsym = -(-(16 + 8 * len(psdu) + 6) // ndbps)
    bits = np.zeros(nsym * ndbps, np.uint8)
    bits[16:16 + 8 * len(psdu)] = np.unpackbits(np.frombuffer(psdu, np.uint8)[:, None], axis=1)[:, ::-1].ravel()
    d = bits ^ scr_seq(first7, len(bits)); d[16 + 8 * len(psdu):16 + 8 * len(psdu) + 6] = 0
    A, Bb = conv_half(d)
    if cr == '1/2': c = np.stack([A, Bb], 1).ravel()
    elif cr == '2/3': c = np.stack([A[0::2], Bb[0::2], A[1::2]], 1).ravel()                       # drop B of every 2nd pair
    else: c = np.stack([A[0::3], Bb[0::3], A[1::3], Bb[2::3]], 1).ravel()                          # 3/4: drop B2, A3
    ncbps = 48 * nb; c = c.reshape(nsym, ncbps); il = np.empty_like(c); il[:, _interleave_idx(ncbps, nb)] = c
    g = il.reshape(nsym, 48, nb); lev, norm = _LEV[nb]
    if nb == 1: q = lev[g[:, :, 0]].astype(complex)
    else:
        h = nb // 2; w = 1 << np.arange(h - 1, -1, -1)
        q = (lev[g[:, :, :h] @ w] + 1j * lev[g[:, :, h:] @ w]) / norm
    X = np.zeros((nsym, 64), complex); X[:, DATA_K % 64] = q
    for m in range(nsym): X[m, PILOT_K % 64] = PILOT_V * POLARITY[(m + 1) % 127]
    return X


_L = np.array([1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1, 1, 1, 1,
               1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, 1, 1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1], float)   # L-LTF on USED


class Tag:
    """The tag's switch waveform on the time grid of its own clock (meta['slot_rate'] switching instants per second),
    from the tag frame description (tag_frame.py): for slot i (time (i + 0.5) / slot_rate after the tag's trigger)
    q[i] = +-1 is the 20 MHz square wave with all chips at phase 0, and chip[i] the chip number that slot belongs to
    (-1 outside the chip stream, where the phase is 0). Outside the frame the switch rests."""

    def __init__(self, meta):
        self.slot = meta['slot_rate']; self.fb = meta['fb']; n = meta['slots']; t = (np.arange(n) + 0.5) / self.slot
        self.q = np.where(np.mod(self.fb * t, 1.0) < 0.5, 1.0, -1.0)
        self.q2 = np.where(np.mod(self.fb * t + 0.25, 1.0) < 0.5, 1.0, -1.0)   # the same wave turned by pi/2 (4-phase chips)
        self.nph = meta.get('phases', 2)
        c = np.floor((t - meta['start_us'] * 1e-6) * self.fb + 1e-9).astype(int)
        self.nchips = 80 * len(meta['chip40'])
        self.chip = np.where((c >= 0) & (c < self.nchips), c, -1)
        self.n = n


class TagModel:
    """Predicts what the receiver's 64-sample FFT sees, on USED, relative to the transmitted subcarriers.
    Frame time n is in samples (50 ns), n = 0 at the start of the first L-LTF symbol; data symbol m has its useful part
    at 224 + 80 m. theta0 = time after the tag's trigger (us) of frame time 0. U fine steps per sample. The receiver's
    window starts B + delta samples before the useful part. Because 20 MHz is exactly 64 subcarrier spacings, the tag's
    carrier is the factor exp(-j 2 pi n) on the fine grid."""

    def __init__(self, tag, U=16, B=3):
        self.tag = tag; self.U = U; self.B = B; self._b = {}

    def _basis(self, delta):
        if delta not in self._b:
            u = -(self.B + delta) + (np.arange(64 * self.U) + 0.5) / self.U
            self._b[delta] = (u, np.exp(2j * np.pi * np.outer(u, USED) / 64) / 64,
                              np.exp(-2j * np.pi * np.outer(u, USED + 64) / 64) / (64 * self.U) * 64)
        return self._b[delta]

    def _slots(self, n_u, theta0, delta):
        u, _, _ = self._basis(delta)
        i = np.floor((theta0 * 1e-6 + (n_u + u) * 50e-9) * self.tag.slot).astype(int); ok = (i >= 0) & (i < self.tag.n)
        ic = np.clip(i, 0, self.tag.n - 1)
        return np.where(ok, self.tag.q[ic], 0.0), np.where(ok, self.tag.chip[ic], -1)

    def ltf(self, theta0, delta):
        """D [52]: what the channel estimate from the two L-LTF symbols picks up from the tag's square wave."""
        u, Ei, Eo = self._basis(delta); s = Ei @ _L; d = 0
        for n_u in (0, 64):
            q, _ = self._slots(n_u, theta0, delta); d = d + (s * q) @ Eo
        return d / 2 * _L

    def predict(self, Xu, m, chips_pm, theta0, delta, D=None):
        """Z = FFT output / channel estimate, [len(m), 52], for known chips (+-1). Xu [len(m), 52]: transmitted symbols.
        theta0: one value, or one per symbol (the tag's clock runs at its own rate, so the chip timing moves along the packet);
        D: the L-LTF term at its own theta0 (default: at theta0)."""
        u, Ei, Eo = self._basis(delta); out = np.empty((len(m), len(USED)), complex)
        th = np.broadcast_to(np.asarray(theta0, float), (len(m),))
        if D is None: D = self.ltf(float(th[0]), delta)
        for r, mm in enumerate(m):
            q, c = self._slots(224 + 80 * mm, th[r], delta)
            out[r] = ((Xu[r] @ Ei.T) * q * np.where(c >= 0, chips_pm[np.clip(c, 0, None)], 1.0)) @ Eo
        return out / D

    def predict_wave(self, Xu, m, wave, theta0, delta, sign=-1):
        """As predict, for an arbitrary per-slot switch waveform (array over the buffer's slots), not divided by D."""
        u, Ei, Eo = self._basis(delta); out = np.empty((len(m), len(USED)), complex)
        if sign > 0: Eo = np.exp(-2j * np.pi * np.outer(u, USED - 64) / 64) / self.U
        for r, mm in enumerate(m):
            i = np.floor((theta0 * 1e-6 + (224 + 80 * mm + u) * 50e-9) * self.tag.slot).astype(int)
            w = np.where((i >= 0) & (i < self.tag.n), wave[np.clip(i, 0, self.tag.n - 1)], 0.0)
            out[r] = ((Xu[r] @ Ei.T) * w) @ Eo
        return out

    def matrix(self, Xu_m, m, theta0, delta, D=None, quad=False):
        """For one data symbol: Z = A @ v + rest, v[c] = +-1 for the chip numbers c listed in `cols`.
        Returns A [52, len(cols)], cols (chip numbers present in the window), rest [52] (slots outside the chip stream).
        quad=True: the same for the square wave turned by pi/2 (chip phases pi/2 and 3 pi/2), rest = 0."""
        u, Ei, Eo = self._basis(delta)
        if D is None: D = self.ltf(theta0, delta)
        q, c = self._slots(224 + 80 * m, theta0, delta)
        if quad:
            i = np.floor((theta0 * 1e-6 + (224 + 80 * m + u) * 50e-9) * self.tag.slot).astype(int)
            q = np.where((i >= 0) & (i < self.tag.n), self.tag.q2[np.clip(i, 0, self.tag.n - 1)], 0.0)
        g = (Xu_m @ Ei.T) * q
        if c[0] >= 0 and c[-1] >= 0:                                   # window inside the chip stream: chips come in time order
            st = np.flatnonzero(np.r_[True, c[1:] != c[:-1]]); cols = c[st]
            A = np.add.reduceat(g[:, None] * Eo, st, axis=0).T; rest = np.zeros(len(USED), complex)
        else:
            cols = np.unique(c[c >= 0]); A = np.empty((len(USED), len(cols)), complex)
            for k, cc in enumerate(cols): A[:, k] = g[c == cc] @ Eo[c == cc]
            rest = g[c < 0] @ Eo[c < 0]
        return A / D[:, None], cols, rest / D


# ---- tag code of the high-throughput mode: rate-2/3 feedforward convolutional code ------------------------------------
# poly2trellis([5 4], [23 35 0; 0 5 13]) (MATLAB's rate-2/3 feedforward example). Inputs (u1, u2) per step, outputs
# o1 = u1 + D^3 u1 + D^4 u1;  o2 = u1 + D u1 + D^2 u1 + D^4 u1 + D u2 + D^3 u2;  o3 = u2 + D^2 u2 + D^3 u2.
def _c23_tables():
    nxt = np.zeros((128, 4), int); out = np.zeros((128, 4), int)
    for st in range(128):
        r1 = [(st >> (6 - i)) & 1 for i in range(4)]; r2 = [(st >> (2 - i)) & 1 for i in range(3)]
        for u in range(4):
            u1, u2 = u >> 1, u & 1
            o = (u1 ^ r1[2] ^ r1[3], u1 ^ r1[0] ^ r1[1] ^ r1[3] ^ r2[0] ^ r2[2], u2 ^ r2[1] ^ r2[2])
            b = [u1] + r1[:3] + [u2] + r2[:2]
            nxt[st, u] = int(''.join(map(str, b)), 2); out[st, u] = o[0] * 4 + o[1] * 2 + o[2]
    PS = np.zeros((128, 4), int); PU = np.zeros((128, 4), int); PO = np.zeros((128, 4), int); cnt = np.zeros(128, int)
    for st in range(128):
        for u in range(4):
            n = nxt[st, u]; PS[n, cnt[n]] = st; PU[n, cnt[n]] = u; PO[n, cnt[n]] = out[st, u]; cnt[n] += 1
    assert (cnt == 4).all()
    return nxt, out, PS, PU, PO


C23 = _c23_tables()
C23_TAIL = 8                                       # zero bits that return the encoder to state 0


def c23_encode(bits):
    """bits (even count, the last 8 zero) -> 3/2 as many coded bits."""
    nxt, out = C23[0], C23[1]; st = 0; o = np.empty(len(bits) // 2 * 3, np.uint8)
    for t in range(len(bits) // 2):
        u = int(bits[2 * t]) * 2 + int(bits[2 * t + 1]); w = out[st, u]; o[3 * t:3 * t + 3] = (w >> 2 & 1, w >> 1 & 1, w & 1); st = nxt[st, u]
    assert st == 0, 'encoder not terminated'
    return o


def c23_decode(soft):
    """soft [3T]: > 0 means coded bit 0. Returns 2T decoded bits (maximum likelihood, terminated trellis)."""
    _, _, PS, PU, PO = C23; T = len(soft) // 3; sv = np.asarray(soft, float).reshape(T, 3)
    sg = 1.0 - 2.0 * np.array([[w >> 2 & 1, w >> 1 & 1, w & 1] for w in range(8)]); bm = sv @ sg.T
    pm = np.full(128, -1e18); pm[0] = 0; tb = np.empty((T, 128), np.int8); ar = np.arange(128)
    for t in range(T):
        cand = pm[PS] + bm[t][PO]; k = np.argmax(cand, 1); pm = cand[ar, k]; tb[t] = k
    st = 0; bits = np.empty(2 * T, np.uint8)
    for t in range(T - 1, -1, -1):
        k = tb[t, st]; u = PU[st, k]; bits[2 * t] = u >> 1; bits[2 * t + 1] = u & 1; st = PS[st, k]
    return bits


PRE = np.arange(0, 40, 5)                          # the 8 predefined chips of each 40 (phase 0)
DAT = np.setdiff1d(np.arange(40), PRE)             # the 32 chips that carry coded tag bits
