#!/usr/bin/env python3
"""TScatter tag decoder, high-throughput mode, working on the subcarriers themselves ("decoder A").

Tag: a 20 MHz square wave whose phase in every 50 ns cycle (one Wi-Fi sample) is one chip; per OFDM symbol 40 chips are
sent twice; of the 40, 32 carry tag bits coded with a rate-2/3 convolutional code and 8 are predefined (phase 0).
Two phases (0, pi: 1 coded bit per chip) or four (0, pi/2, pi, 3pi/2: 2 coded bits per chip).
Receiver on the tag's channel:
  1. 802.11a/g front end (wifi_rx.decode): timing, CFO, channel estimate from the preamble, FFT of every data symbol.
  2. chip timing, clock drift and the common phase of each symbol from the tag's header and trailer symbols (known chips).
  3. per data symbol: the unknown chips by least squares on all 52 subcarriers (tsc_lib.TagModel gives the matrix),
     using the equalized subcarriers before any pilot correction or decision.
  4. soft chips of the whole packet -> Viterbi decoder of the rate-2/3 code -> tag bits; then 3 rounds of re-encoding the
     decoded bits and estimating every chip again alone.
decoder_qam.py decodes the same packets the way the paper describes: from the 64-QAM points a standard receiver decides.

Offline use on a recording of the tag's channel (complex64, 20 MS/s, centred on the tag's channel):
    python3 decoder_subcarrier.py --file rec.c64 --frm <MPDU hex> --frame ../frames/ht2.json
"""
import argparse, json, os, sys, time, zlib
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import tsc_lib as L


def load_frame(path):
    """The tag frame description written by tag_frame.py (chips, timing, tag bits)."""
    return json.load(open(path))


class HT:
    """Tag decoder for one tag frame description (meta) and one known Wi-Fi frame."""

    def __init__(self, meta, mpdu, mbps, U=16, nvx=1.5, delta=0.5, known=True, iters=3):
        self.vk = None                                            # per-subcarrier residual power of the last packets (in Z units)
        self.iters = iters; self.dr = 0.0; self.ndr = 0             # chip timing drift per OFDM symbol (us): the tag's clock against the sender's
        self.meta = meta; self.mbps = mbps; self.psdu = mpdu + zlib.crc32(mpdu).to_bytes(4, 'little')
        self.M0 = meta['m0']; self.c40 = np.array([[int(c) for c in s] for s in meta['chip40']]); self.NT = len(self.c40)
        self.nph = meta.get('phases', 2)                          # 2: chip40 holds 0/1 (phase 0 or pi); 4: the phase in quarter turns
        self.chips = (1.0 - 2.0 * np.tile(self.c40, (1, 2)).ravel()) if self.nph == 2 else np.where(np.tile(self.c40, (1, 2)).ravel() == 2, -1.0, 1.0)
        # (4 phases: +-1 is right for the header and trailer, which stay two-phase; data chips are not used through self.chips)
        self.tag = L.Tag(meta); self.tm = L.TagModel(self.tag, U=U); self.delta = delta; self.nvx = nvx
        self.MS = np.arange(self.M0, self.M0 + self.NT); self.KN = np.array([0, 1, self.NT - 2, self.NT - 1])
        self.info = np.array(meta['info'], np.uint8); self.ND = self.NT - 4
        self.nom = 9.56 - meta.get('lead_us', 1.32); self.th = None; self.miss = 0; self.win = 0.035; self.span0 = 0.5
        self.XS = np.array([L.tx_symbols(self.psdu, mbps, s) for s in L.SEEDS])[:, :, L.USED % 64] if known else None
        ts = (16 + 8 * 24) // L.NDBPS[mbps]                      # first data symbol a beacon's timestamp (bytes 24-31) changes
        self.SS = np.arange(max(1, min(2, ts)))                  # plain symbols used to find the scrambler seed
        assert self.M0 > (16 + 8 * 32 + 6) // L.NDBPS[mbps], 'tag symbols overlap the timestamp'
        assert self.M0 + self.NT <= (16 + 8 * (len(self.psdu) - 4)) // L.NDBPS[mbps], 'tag symbols overlap the FCS'

    def _fit(self, P, Zr, w):
        g = np.sum(P.conj() * Zr * w, 1) / np.sum(np.abs(P) ** 2 * w, 1)
        return np.sum(np.abs(Zr - g[:, None] * P) ** 2 * w), g

    def frame(self, r, Xfull=None, wmask=None):
        """r: result of wifi_rx.decode(..., want_eq=True) for the tag's copy. Xfull [nsym, 52]: the frame's transmitted
        symbols when they are known from the original channel (TScatter's first receiver); None = the known test frame,
        scrambler seed searched. wmask [52]: weights (0 = leave this subcarrier out)."""
        Z = r['raw'] / r['H']; w = np.abs(r['H']) ** 2 / (r['nv'] * self.nvx); out = dict(ok=False, snr=r['snr'])
        if self.vk is not None and getattr(self, 'rew', True): w = 1.0 / self.vk   # the noise each subcarrier really had on the last packets
        if wmask is not None: w = w * wmask
        if Xfull is None:
            c = np.abs(np.einsum('smk,mk->s', self.XS[:, self.SS].conj(), Z[self.SS])); i = int(np.argmax(c)); Xfull = self.XS[i]
            fit = c[i] / (np.linalg.norm(self.XS[i, self.SS]) * np.linalg.norm(Z[self.SS]) + 1e-12); out.update(seed=i, fit=fit)
            if fit < 0.5: return out
        Xu = Xfull[self.MS]; Zt = Z[self.MS]; KN = self.KN; tm = self.tm; d = self.delta; i = None
        jc = (self.NT - 1) / 2; jl = -2.4 - self.M0; dr = self.dr   # tag-symbol axis: packet centre, the L-LTF; th = chip timing at the centre
        def P(th, kn, D=None): return tm.predict(Xu[kn], self.MS[kn], self.chips, th + dr * (kn - jc), d, D=tm.ltf(th + dr * (jl - jc), d) if D is None else D)
        # chip timing from the header and trailer
        def search(cen, span):
            best = (np.inf, cen, None); D0 = tm.ltf(cen + dr * (jl - jc), d)   # the L-LTF term barely changes over the search range
            for th in cen + np.arange(-span, span + 1e-9, 0.0025):
                e, g = self._fit(P(th, KN, D0), Zt[KN], w)
                if e < best[0]: best = (e, th, g)
            for th in best[1] + np.arange(-0.002, 0.0021, 0.0005):
                e, g = self._fit(P(th, KN, D0), Zt[KN], w)
                if e <= best[0]: best = (e, th, g)
            return best
        e, th, g = search(self.nom, self.span0) if self.th is None else search(self.th, self.win)   # first packet: the detector's delay is known to +-span0 us only
        resid = e / np.sum(np.abs(Zt[KN]) ** 2 * w)
        if resid > 0.5 and self.th is not None:
            self.miss += 1
            if self.miss >= 4:                                     # lost (the tag was restarted): look again over the wide range
                e, th, g = search(self.nom, self.span0); resid = e / np.sum(np.abs(Zt[KN]) ** 2 * w)
                if resid <= 0.5: self.th = th
        out.update(th=th, resid=resid)
        if resid > 0.5: return out                                # header / trailer not there: no tag data on this frame
        self.miss = 0; self.th = th if self.th is None else 0.9 * self.th + 0.1 * th
        # the tag's clock and the sender's differ by tens of ppm: the chip timing found on the header alone and on the trailer
        # alone gives the drift per symbol; it is a property of the two clocks, so it is averaged over packets
        offs = np.array([-0.006, -0.003, 0.0, 0.003, 0.006]); D0 = tm.ltf(th + dr * (jl - jc), d); tt = []
        for kn in (KN[:2], KN[2:]):                               # five timings each, then the minimum of a parabola through the best three
            es = np.array([self._fit(P(th + o_, kn, D0), Zt[kn], w)[0] for o_ in offs]); i0 = int(np.clip(np.argmin(es), 1, 3))
            den = es[i0 - 1] - 2 * es[i0] + es[i0 + 1]
            tt.append(offs[i0] + (0.0015 * (es[i0 - 1] - es[i0 + 1]) / den if den > 0 else 0.0))
        tt = np.clip(tt, -0.008, 0.008)
        self.ndr += 1; self.dr += ((tt[1] - tt[0]) / (KN[2:].mean() - KN[:2].mean())) / min(self.ndr, 20); dr = self.dr
        e, g = self._fit(P(th, KN), Zt[KN], w); out.update(drift_ppm=dr / 4.0 * 1e6)
        # common phase of each tag symbol: 0 at the preamble (the channel estimate), measured on the header; the slope from
        # these two predicts the trailer, whose measured phase is then taken at the nearest turn (2 pi) to the prediction
        ph = np.angle(g); ph[:2] = ph[:2] - 2 * np.pi * np.round(ph[:2] / (2 * np.pi))
        sl = np.mean(ph[:2]) / (0.5 - jl)
        ph[2] += 2 * np.pi * np.round((sl * (KN[2] - jl) - ph[2]) / (2 * np.pi))
        ph[3] += 2 * np.pi * np.round((ph[2] - ph[3]) / (2 * np.pi))   # the two trailer symbols are neighbours: the same turn for both
        D = tm.ltf(th + dr * (jl - jc), d); mats = []; Bs = []; q4 = self.nph == 4
        for j in range(2, self.NT - 2):
            A, cols, rest = tm.matrix(Xu[j], self.MS[j], th + dr * (j - jc), d, D)
            own = cols // 80 == j; A40 = np.zeros((52, 40), complex); np.add.at(A40.T, cols[own] % 40, A[:, own].T)
            if not own.all(): rest = rest + A[:, ~own] @ (self.chips[cols[~own]] * np.isin(cols[~own] // 80, KN))
            mats.append((A40, rest + A40[:, L.PRE].sum(1)))       # predefined chips = phase 0
            if q4:                                                # unknowns per chip: a (wave at 0 / pi) and b (wave at pi/2 / 3pi/2), both real
                A2, cols2, _ = tm.matrix(Xu[j], self.MS[j], th + dr * (j - jc), d, D, quad=True)
                own2 = cols2 // 80 == j; A40q = np.zeros((52, 40), complex); np.add.at(A40q.T, cols2[own2] % 40, A2[:, own2].T)
                Bs.append(np.hstack([A40[:, L.DAT], A40q[:, L.DAT]]))
            else: Bs.append(A40[:, L.DAT])
        nu = Bs[0].shape[1]; lam = 2.0 if q4 else 1.0             # prior: E[a^2] = E[b^2] = 1/2 with four phases
        Minv = [np.linalg.inv(np.real(B.conj().T @ (B * w[:, None])) + lam * np.eye(nu)) for B in Bs]
        def hard(x):                                              # nearest allowed chip
            if not q4: return np.sign(x)
            a, b = x[:32], x[32:]; pa = np.abs(a) >= np.abs(b)
            return np.r_[np.where(pa, np.sign(a), 0.0), np.where(pa, 0.0, np.sign(b))]
        def solve(gm):
            soft = np.empty((self.ND, nu))
            for n, (A40, known) in enumerate(mats):
                y = Zt[n + 2] / gm[n + 2] - known
                soft[n] = Minv[n] @ np.real(Bs[n].conj().T @ (y * w))
            return soft
        # the trailer's phase is known up to whole turns; the slope above picks the turn, and the two neighbours are tried too:
        # with the wrong turn the middle of the packet is rotated by pi and its predefined chips no longer fit
        def trial(turn):
            p = ph.copy(); p[2:] += 2 * np.pi * turn
            pf = np.polyfit(np.r_[jl, KN], np.r_[0.0, p], 1); gm = np.mean(np.abs(g)) * np.exp(1j * np.polyval(pf, np.arange(self.NT))); e = 0.0
            for n in range(1, self.ND, 4):
                y = Zt[n + 2] / gm[n + 2] - mats[n][1]
                e += np.sum(np.abs(y - Bs[n] @ hard(Minv[n] @ np.real(Bs[n].conj().T @ (y * w)))) ** 2 * w)
            return e, pf, gm
        e, pf, gm = min((trial(t) for t in (0, -1, 1)), key=lambda x: x[0])
        soft = solve(gm)
        # second pass: common factor of every symbol from its own hard decisions, smoothed over the packet
        mod = [Bs[n] @ hard(soft[n]) + mats[n][1] for n in range(self.ND)]
        gj = np.array(g[:2].tolist() + [np.vdot(mod[n] * w, Zt[n + 2]) / np.sum(np.abs(mod[n]) ** 2 * w) for n in range(self.ND)] + g[2:].tolist())
        ph = np.angle(gj * np.conj(gm)) + np.angle(gm * np.exp(-1j * np.polyval(pf, np.arange(self.NT)))) + np.polyval(pf, np.arange(self.NT))
        pf = np.polyfit(np.arange(self.NT), ph, 2); out.update(slope=sl)
        gm2 = np.median(np.abs(gj)) * np.exp(1j * np.polyval(pf, np.arange(self.NT)))
        soft = solve(gm2); dg = np.array([np.diag(M) for M in Minv]); k = self.c40[2:-2][:, L.DAT]
        # coded bits of a four-phase chip: (x, y) = signs of a - b and a + b; phase 0 -> ++, pi/2 -> -+, pi -> --, 3pi/2 -> +-
        def tobits(x, dv):                                        # unknowns of one packet [ND, nu] and their error variances -> soft coded bits, weights
            if q4: return np.stack([x[:, :32] - x[:, 32:], x[:, :32] + x[:, 32:]], 2), np.repeat(1.0 / (dv[:, :32] + dv[:, 32:]), 2).reshape(self.ND, 32, 2)
            return x, 1.0 / dv
        sb, rel = tobits(soft, dg); sb0 = sb
        if getattr(self, 'genie', False):                        # check only: every chip estimated alone with all other chips known
            kt = self.c40[2:-2][:, L.DAT]
            xt = (np.concatenate([np.where(kt == 0, 1.0, 0.0) - np.where(kt == 2, 1.0, 0.0), np.where(kt == 1, 1.0, 0.0) - np.where(kt == 3, 1.0, 0.0)], 1) if q4 else 1.0 - 2.0 * kt)
            Eg = [np.real(np.sum(np.abs(B) ** 2 * w[:, None], 0)) for B in Bs]; zg = np.empty((self.ND, nu)); res = 0.0; tot = 0.0
            mg = [Bs[n] @ xt[n] + mats[n][1] for n in range(self.ND)]
            gg = np.array([np.vdot(mg[n] * w, Zt[n + 2]) / np.sum(np.abs(mg[n]) ** 2 * w) for n in range(self.ND)])
            for n in range(self.ND):
                r = Zt[n + 2] / gg[n] - mg[n]; zg[n] = xt[n] + np.real(Bs[n].conj().T @ (r * w)) / Eg[n]
                res += np.sum(np.abs(r) ** 2 * w); tot += np.sum(np.abs(mg[n]) ** 2 * w)
            sg, _ = tobits(zg, np.ones((self.ND, nu)))
            tr = (np.stack([np.where(np.isin(kt, (0, 3)), 1.0, -1.0), np.where(np.isin(kt, (0, 1)), 1.0, -1.0)], 2) if q4 else 1.0 - 2.0 * kt)
            out['genie'] = (int(np.sum(np.sign(sg) != tr)), tr.size, float(10 * np.log10(tot / res)), float(np.std(sg * tr)), float(np.mean(sg * tr)),
                            float(np.mean(1.0 / np.sqrt(np.concatenate(Eg)))), float(np.std(np.abs(gg)) / np.mean(np.abs(gg))), float(np.std(np.angle(gg * np.conj(gm2[2:-2])))))
        bits = L.c23_decode((sb * rel).ravel() / np.mean(rel))[:-L.C23_TAIL]       # weak chips count less in the Viterbi decoder
        # decode, rebuild the chips from the decoded bits, take them out of each symbol and estimate every chip again alone:
        # one chip against noise instead of 32 (or 64) unknowns at once
        wv = w
        for _ in range(self.iters):
            cb = L.c23_encode(np.r_[bits, np.zeros(L.C23_TAIL, np.uint8)]).reshape(self.ND, 32, -1)
            if q4:
                kk = np.array([[0, 3], [1, 2]])[cb[:, :, 0], cb[:, :, 1]]
                xh = np.concatenate([np.where(kk == 0, 1.0, 0.0) - np.where(kk == 2, 1.0, 0.0), np.where(kk == 1, 1.0, 0.0) - np.where(kk == 3, 1.0, 0.0)], 1)
            else: xh = 1.0 - 2.0 * cb[:, :, 0]
            mod = [Bs[n] @ xh[n] + mats[n][1] for n in range(self.ND)]
            mod = np.array(mod)
            gj = np.sum(mod.conj() * Zt[2:-2] * wv, 1) / np.sum(np.abs(mod) ** 2 * wv, 1)
            pf2 = np.polyfit(np.arange(self.ND), np.unwrap(np.angle(gj)), 3)
            gm3 = np.median(np.abs(gj)) * np.exp(1j * np.polyval(pf2, np.arange(self.ND)))
            Rr = Zt[2:-2] / gm3[:, None] - mod
            # what is left on each subcarrier over the packet's symbols is its real noise (receiver noise, the sender's own
            # emission in this channel, spurs): weight the subcarriers by it
            if getattr(self, 'rew', True): vz = np.mean(np.abs(Rr) ** 2, 0) + 1e-6; wv = 1.0 / vz
            z = np.empty((self.ND, nu)); En = [np.real(np.sum(np.abs(B) ** 2 * wv[:, None], 0)) for B in Bs]
            for n in range(self.ND):
                z[n] = xh[n] + np.real(Bs[n].conj().T @ (Rr[n] * wv)) / En[n]
            sb, rel = tobits(z, np.array([1.0 / e for e in En]))
            bits = L.c23_decode((sb * rel).ravel() / np.mean(rel))[:-L.C23_TAIL]
        if self.iters and getattr(self, 'rew', True):
            vz = vz * np.median(np.abs(gm3)) ** 2; self.vk = vz if self.vk is None else 0.8 * self.vk + 0.2 * vz
        if q4:                                                    # for checks: mean (a, b) of the first-pass estimate per true phase, and wrong x / y bits per true phase
            out['cent'] = [(float(soft[:, :32][k == q].mean()), float(soft[:, 32:][k == q].mean())) for q in range(4)]
            out['errk'] = [(int(np.sum((np.sign(sb0[:, :, 0]) != np.where(np.isin(k, (0, 3)), 1.0, -1.0)) & (k == q))), int(np.sum((np.sign(sb0[:, :, 1]) != np.where(np.isin(k, (0, 1)), 1.0, -1.0)) & (k == q))), int(np.sum(k == q))) for q in range(4)]
        if q4:
            truth = np.stack([np.where(np.isin(k, (0, 3)), 1.0, -1.0), np.where(np.isin(k, (0, 1)), 1.0, -1.0)], 2)
            hk = np.array([[0, 3], [1, 2]])[(sb[:, :, 0] < 0).astype(int), (sb[:, :, 1] < 0).astype(int)]
        else: truth = 1.0 - 2.0 * k; hk = 2 * (sb < 0).astype(int); k = 2 * k
        out.update(ok=True, soft=sb, bits=bits, bit_err=int(np.sum(bits != self.info)), nbits=len(self.info),
                   chip_err=int(np.sum(np.sign(sb0) != truth)), nchips=truth.size, gm=gm2, softx=sb * truth, Zt=Zt, mats=mats, w=w,
                   hardk=hk, truek=k, Bs=Bs, dr=dr, D=D)                             # decided and true chip phase, in quarter turns
        return out


SubcarrierDecoder = HT


if __name__ == '__main__':
    import wifi_rx as W
    ap = argparse.ArgumentParser()
    ap.add_argument('--file', required=True, help='complex64 recording of the tag channel, 20 MS/s')
    ap.add_argument('--frm', required=True, help='the Wi-Fi MPDU the source sent, hex (FCS is added here)')
    ap.add_argument('--frame', required=True, help='tag frame description (tag_frame.py)')
    ap.add_argument('--mbps', type=int, default=54); ap.add_argument('--thr', type=float, default=4.0)
    ap.add_argument('--fc', type=float, default=2437e6, help='the source\'s carrier (Hz), for the sample-clock correction')
    ap.add_argument('--iters', type=int, default=3); ap.add_argument('--max', type=int, default=0)
    a = ap.parse_args()
    meta = load_frame(a.frame); mpdu = bytes.fromhex(a.frm); x = np.fromfile(a.file, np.complex64)
    ht = HT(meta, mpdu, a.mbps, iters=a.iters)
    st_, fl = W.find_bursts(x, thr_db=a.thr); nxt = 0; res = []; t0 = time.time()
    for s in st_:
        if s < nxt: continue
        r = W.decode(x, max(0, s - 8), a.fc, want_eq=True)
        if r['stage'] in ('preamble', 'L-SIG'): continue
        nxt = r.get('start', s) + r.get('nsamp', 400)
        if r.get('mbps') == a.mbps and r.get('len') == len(ht.psdu) and 'raw' in r: res.append(ht.frame(r))
        if a.max and len(res) >= a.max: break
    good = [o for o in res if o['ok']]
    print(f'{len(x) / 20e6:.1f} s, {len(res)} Wi-Fi frames on the tag channel, SNR median {np.median([o["snr"] for o in res]) if res else 0:.1f} dB, '
          f'{1e3 * (time.time() - t0) / max(len(res), 1):.0f} ms per frame')
    if not good: sys.exit('no tag packet found (header and trailer)')
    be = sum(o['bit_err'] for o in good); nb = sum(o['nbits'] for o in good); ce = sum(o['chip_err'] for o in good); nc = sum(o['nchips'] for o in good)
    print(f'tag packets {len(good)}, all {good[0]["nbits"]} bits right in {sum(o["bit_err"] == 0 for o in good)}; '
          f'BER {be / nb:.2e} ({be} of {nb} bits); chip errors before the code {ce / nc:.4f}; tag rate {meta["tag_mbps"]:.2f} Mb/s; '
          f'clock drift tag vs source {good[-1]["drift_ppm"]:+.1f} ppm')
