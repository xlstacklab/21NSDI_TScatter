#!/usr/bin/env python3
"""TScatter tag decoder from what a standard 802.11g receiver hands over, as in the paper (NSDI'21 Sec. 6) ("decoder C").

decoder_subcarrier.py decodes the tag from the equalized subcarriers themselves (FFT output / channel estimate, all 52,
common phase taken from the tag's header and trailer). A standard receiver does two more things before it has "the
received symbols", and the paper decodes from their result:
  1. phase error correction: every symbol is turned by -Psi, Psi = the phase of its four pilots against the pilot values
     (paper Eq. 13). With a tag, Psi = common phase + angle(Gamma), and Gamma depends on the tag's own phases (Eq. 14).
  2. decision: each of the 48 data subcarriers is mapped to the nearest 64-QAM point.
HTQ.frame_q(r, quant=True) decodes from these decided points (C); quant=False stops before the decision (B).
Model: decided point = e^{-j angle Gamma(v)} * sum_n v_n A_kn. Per symbol: the 8 predefined phases go to the right-hand
side, the remaining phase is tried on a grid (as the MATLAB PoC in this repository does), least squares for the 32
unknown phases, hard decision, best cost; then soft values -> Viterbi of the rate-2/3 code -> re-encode -> each phase
estimated again alone (cost with the phase flipped against cost as decoded), 3 rounds.
The symbol's phase is one more unknown, fitted on the 48 data subcarriers, not computed from the Gamma formula: the
receiver measures Psi on four noisy pilots, and where |Gamma| is small (a quarter of the symbols on our bench) that
measurement is far from the formula (0.6 rad rms); the formula then gives a BER of about 0.1.
Two or four phases (the tag frame description says which).

Offline: decode one recording three ways (A, B, C) side by side:
    python3 decoder_qam.py --file rec.c64 --frm <MPDU hex> --frame ../frames/ht2.json
"""
import argparse, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import tsc_lib as L, decoder_subcarrier as T

S42 = np.sqrt(42.0); QV = (2 / S42) ** 2 / 6                      # 64-QAM grid step 2/sqrt(42); error power of rounding to it


def qam64(z):
    """nearest 64-QAM point (802.11 scaling) of each value"""
    q = lambda x: (2 * np.clip(np.floor(x * S42 / 2), -4, 3) + 1) / S42
    return q(z.real) + 1j * q(z.imag)


class HTQ(T.HT):
    """decoder B (quant=False) or C (quant=True); one instance per way, it keeps its own timing, drift and weights"""

    def frame_q(self, r, quant=True, Xfull=None, wmask=None, view=False):
        """r: wifi_rx.decode(..., want_eq=True) of the tag's copy. Xfull [nsym, 52]: the frame's transmitted symbols when the
        first receiver (original channel) decoded them; None = the known test frame, seed searched. wmask [52]: 0 = leave this
        subcarrier out. view: also return what the live page draws (pts: the tag's phases as complex numbers; hardk)."""
        q4 = self.nph == 4; nu = 64 if q4 else 32; lam = 2.0 if q4 else 1.0   # four phases: two real unknowns per phase (see decoder_subcarrier)
        Z = r['raw'] / r['H']; out = dict(ok=False, snr=r['snr'])
        if Xfull is None:
            c = np.abs(np.einsum('smk,mk->s', self.XS[:, self.SS].conj(), Z[self.SS])); i = int(np.argmax(c)); X = self.XS[i]
            if c[i] / (np.linalg.norm(X[self.SS]) * np.linalg.norm(Z[self.SS]) + 1e-12) < 0.5: return out   # (which known frame: stands for the first receiver)
        else: X = Xfull
        mk = np.ones(48) if wmask is None else np.asarray(wmask, float)[L.DI_]
        # ---- the standard receiver: pilot phase correction, then the decision ------------------------------------------
        psi = np.angle(np.sum(Z[:, L.PI_] * X[:, L.PI_].conj(), 1))
        Zb = Z[:, L.DI_] * np.exp(-1j * psi)[:, None]; Y = qam64(Zb) if quant else Zb
        Yt = Y[self.MS]; Xu = X[self.MS]; Xp = Xu[:, L.PI_]; ND = self.ND
        out['qerr'] = float(np.mean(np.abs(qam64(Zb[self.MS]) - Zb[self.MS]) ** 2)); out['clip'] = float(np.mean(np.maximum(np.abs(Zb[self.MS].real), np.abs(Zb[self.MS].imag)) > 8 / S42))
        wd = mk * (1.0 / self.vk if self.vk is not None else 1.0 / (r['nv'] * self.nvx / np.abs(r['H'][L.DI_]) ** 2 + (QV if quant else 0.0)))
        KN = self.KN; tm = self.tm; d = self.delta; jc = (self.NT - 1) / 2; jl = -2.4 - self.M0; dr = self.dr

        def model(Pk, Xpk):                                       # [n, 52] predicted Z -> the 48 data subcarriers after the pilot correction
            G = np.sum(Pk[:, L.PI_] * Xpk.conj(), 1); return Pk[:, L.DI_] * (G.conj() / np.abs(G))[:, None]
        def P(th, kn, D=None): return tm.predict(Xu[kn], self.MS[kn], self.chips, th + dr * (kn - jc), d, D=tm.ltf(th + dr * (jl - jc), d) if D is None else D)
        def fit(th, kn, D0=None):
            M = model(P(th, kn, D0), Xp[kn]); g = np.sum(M.conj() * Yt[kn] * wd, 1) / np.sum(np.abs(M) ** 2 * wd, 1)
            return np.sum(np.abs(Yt[kn] - g[:, None] * M) ** 2 * wd), g
        def search(cen, span):                                    # chip timing from the header and trailer (as decoder_subcarrier)
            best = (np.inf, cen, None); D0 = tm.ltf(cen + dr * (jl - jc), d)
            for th in cen + np.arange(-span, span + 1e-9, 0.0025):
                e, g = fit(th, KN, D0)
                if e < best[0]: best = (e, th, g)
            for th in best[1] + np.arange(-0.002, 0.0021, 0.0005):
                e, g = fit(th, KN, D0)
                if e <= best[0]: best = (e, th, g)
            return best
        e, th, g = search(self.nom, self.span0) if self.th is None else search(self.th, self.win)
        den = np.sum(np.abs(Yt[KN]) ** 2 * wd); resid = e / den
        if resid > 0.5 and self.th is not None:
            self.miss += 1
            if self.miss >= 4:
                e, th, g = search(self.nom, self.span0); resid = e / den
                if resid <= 0.5: self.th = th
        out.update(th=th, resid=resid)
        if resid > 0.5: return out
        self.miss = 0; self.th = th if self.th is None else 0.9 * self.th + 0.1 * th
        offs = np.array([-0.006, -0.003, 0.0, 0.003, 0.006]); D0 = tm.ltf(th + dr * (jl - jc), d); tt = []
        for kn in (KN[:2], KN[2:]):                               # clock drift between tag and sender, as decoder_subcarrier
            es = np.array([fit(th + o_, kn, D0)[0] for o_ in offs]); i0 = int(np.clip(np.argmin(es), 1, 3))
            dn = es[i0 - 1] - 2 * es[i0] + es[i0 + 1]
            tt.append(offs[i0] + (0.0015 * (es[i0 - 1] - es[i0 + 1]) / dn if dn > 0 else 0.0))
        tt = np.clip(tt, -0.008, 0.008)
        self.ndr += 1; self.dr += ((tt[1] - tt[0]) / (KN[2:].mean() - KN[:2].mean())) / min(self.ndr, 20); dr = self.dr
        e, g = fit(th, KN)
        # ---- per data symbol: Z = B v + known on the data rows; Gamma(v) = gB . v + gk from the pilot rows --------------
        D = tm.ltf(th + dr * (jl - jc), d); sym = []
        for j in range(2, self.NT - 2):
            A, cols, rest = tm.matrix(Xu[j], self.MS[j], th + dr * (j - jc), d, D)
            own = cols // 80 == j; A40 = np.zeros((52, 40), complex); np.add.at(A40.T, cols[own] % 40, A[:, own].T)
            if not own.all(): rest = rest + A[:, ~own] @ (self.chips[cols[~own]] * np.isin(cols[~own] // 80, KN))
            known = rest + A40[:, L.PRE].sum(1); B = A40[:, L.DAT]; xp = Xp[j].conj()
            if q4:
                A2, cols2, _ = tm.matrix(Xu[j], self.MS[j], th + dr * (j - jc), d, D, quad=True)
                own2 = cols2 // 80 == j; A40q = np.zeros((52, 40), complex); np.add.at(A40q.T, cols2[own2] % 40, A2[:, own2].T)
                B = np.hstack([B, A40q[:, L.DAT]])
            sym.append((B[L.DI_], known[L.DI_], xp @ B[L.PI_], xp @ known[L.PI_]))
        # The phase the pilot correction leaves on a symbol is -angle(Gamma(v)) in the model, but the receiver measured it on four
        # noisy pilots, and where |Gamma| is small it is far off. So each symbol's phase is one more unknown, found from the 48
        # data subcarriers: for given phases v the best phase is that of sum(conj(model) * y), cost = sum|model|^2 - 2 |sum(...)|.
        def hard(x):                                              # nearest allowed phase, for [..., nu]
            if not q4: return np.where(x >= 0, 1.0, -1.0)
            xa, xb = x[..., :32], x[..., 32:]; pa = np.abs(xa) >= np.abs(xb)
            return np.concatenate([np.where(pa, np.where(xa >= 0, 1.0, -1.0), 0.0), np.where(pa, 0.0, np.where(xb >= 0, 1.0, -1.0))], -1)
        def tobits(x, dv):                                        # unknowns [ND, nu] and their error variances -> soft coded bits, weights
            if q4: return np.stack([x[:, :32] - x[:, 32:], x[:, :32] + x[:, 32:]], 2), np.repeat(1.0 / (dv[:, :32] + dv[:, 32:]), 2).reshape(ND, 32, 2)
            return x, 1.0 / dv
        def chips_of(bits):                                       # decoded bits -> the unknowns they imply
            cb = L.c23_encode(np.r_[bits, np.zeros(L.C23_TAIL, np.uint8)]).reshape(ND, 32, -1)
            if not q4: return 1.0 - 2.0 * cb[:, :, 0]
            kk = np.array([[0, 3], [1, 2]])[cb[:, :, 0], cb[:, :, 1]]
            return np.concatenate([np.where(kk == 0, 1.0, 0.0) - np.where(kk == 2, 1.0, 0.0), np.where(kk == 1, 1.0, 0.0) - np.where(kk == 3, 1.0, 0.0)], 1)
        a0 = np.mean(np.abs(g)); phs = np.exp(2j * np.pi * np.arange(48) / 48); soft = np.empty((ND, nu)); dg = np.empty((ND, nu))
        for n, (Bd, kd, gB, gk) in enumerate(sym):
            y = Yt[n + 2] / a0; Minv = np.linalg.inv(np.real(Bd.conj().T @ (Bd * wd[:, None])) + lam * np.eye(nu))
            u = Bd.conj().T @ (y * wd); k0 = np.real(Bd.conj().T @ (kd * wd))
            XH = hard((np.real(phs.conj()[:, None] * u[None, :]) - k0) @ Minv.T)                          # least squares + hard decision for each trial phase
            cand = XH @ Bd.T + kd; sc = np.sum(cand.conj() * y[None, :] * wd, 1)
            b = int(np.argmin(np.sum(np.abs(cand) ** 2 * wd, 1) - 2 * np.abs(sc))); cc = sc[b] / np.abs(sc[b])
            for _ in range(2):                                    # phase from the decisions, least squares again
                soft[n] = Minv @ (np.real(np.conj(cc) * u) - k0)
                sc1 = np.sum((Bd @ hard(soft[n]) + kd).conj() * y * wd); cc = sc1 / np.abs(sc1)
            dg[n] = np.diag(Minv)
        k = self.c40[2:-2][:, L.DAT]
        truth = np.stack([np.where(np.isin(k, (0, 3)), 1.0, -1.0), np.where(np.isin(k, (0, 1)), 1.0, -1.0)], 2) if q4 else 1.0 - 2.0 * k
        sb0, rel = tobits(soft, dg)
        bits = L.c23_decode((sb0 * rel).ravel() / np.mean(rel))[:-L.C23_TAIL]; be = [int(np.sum(bits != self.info))]
        wv = wd; Yd = Yt[2:-2]; fitdb = 0.0; sw = sb0
        for _ in range(self.iters):
            xh = chips_of(bits)
            base = np.array([Bd @ xh[n] + kd for n, (Bd, kd, gB, gk) in enumerate(sym)])
            sn = np.sum(base.conj() * Yd * wv, 1); a1 = np.sum(np.abs(sn)) / np.sum(np.abs(base) ** 2 * wv); Ys = Yd / a1
            Rr = Ys - (sn / np.abs(sn))[:, None] * base
            vz = np.mean(np.abs(Rr) ** 2, 0) + 1e-6; wv = mk / vz
            fitdb = 10 * np.log10(np.sum(np.abs(base) ** 2) / np.sum(np.abs(Rr) ** 2))
            sw = np.empty((ND, 32, 2) if q4 else (ND, 32))       # soft coded bits, already weighted: cost differences
            cost = lambda bb, yy: np.sum(np.abs(bb) ** 2 * wv[:, None], 0) - 2 * np.abs(np.sum(bb.conj() * (yy * wv)[:, None], 0))   # the symbol's phase refitted
            for n, (Bd, kd, gB, gk) in enumerate(sym):            # each phase alone, all others as decoded: the cost of every value it can take
                if q4:
                    Ba, Bb = Bd[:, :32], Bd[:, 32:]; b0 = base[n][:, None] - Ba * xh[n][None, :32] - Bb * xh[n][None, 32:]   # this phase taken out
                    c0, c1, c2, c3 = cost(b0 + Ba, Ys[n]), cost(b0 + Bb, Ys[n]), cost(b0 - Ba, Ys[n]), cost(b0 - Bb, Ys[n])     # 0, pi/2, pi, 3 pi/2
                    sw[n, :, 0] = np.minimum(c1, c2) - np.minimum(c0, c3); sw[n, :, 1] = np.minimum(c2, c3) - np.minimum(c0, c1)   # bits: 0 ++, pi/2 -+, pi --, 3pi/2 +-
                else: sw[n] = xh[n] * (cost(base[n][:, None] - 2 * Bd * xh[n][None, :], Ys[n]) - cost(base[n][:, None], Ys[n]))   # cost flipped minus cost as decoded
            bits = L.c23_decode(sw.ravel() / np.mean(np.abs(sw)))[:-L.C23_TAIL]; be.append(int(np.sum(bits != self.info)))
        # how far the pilot-measured phase is from the model's -angle(Gamma), with the decoded phases, by |Gamma|
        xh = chips_of(bits)
        Gm = np.array([xh[n] @ gB + gk for n, (Bd, kd, gB, gk) in enumerate(sym)]); base = np.array([Bd @ xh[n] + kd for n, (Bd, kd, gB, gk) in enumerate(sym)])
        out['gam'] = np.stack([np.abs(Gm), np.angle(np.sum(base.conj() * Yd * wv, 1) * Gm / np.abs(Gm))], 1); out['be'] = be
        if self.iters: self.vk = vz if self.vk is None else 0.8 * self.vk + 0.2 * vz
        out['hardk'] = np.array([[0, 3], [1, 2]])[(sw[:, :, 0] < 0).astype(int), (sw[:, :, 1] < 0).astype(int)] if q4 else 2 * (sw < 0).astype(int)   # decided phase, quarter turns
        if view:                                                  # the picture only: each phase estimated alone from the decided points, all others as decoded
            sn = np.sum(base.conj() * Yd * wv, 1); a1 = np.sum(np.abs(sn)) / np.sum(np.abs(base) ** 2 * wv); pts = []
            for n in np.random.default_rng().choice(ND, 14, replace=False):
                Bd = sym[n][0]; yv = Yd[n] / a1 * np.conj(sn[n] / np.abs(sn[n]))
                if q4:
                    Ba, Bb = Bd[:, :32], Bd[:, 32:]; rr = (yv - base[n])[:, None] + Ba * xh[n][None, :32] + Bb * xh[n][None, 32:]   # this phase taken out of the model
                    pts.append(np.real(np.sum(Ba.conj() * wv[:, None] * rr, 0)) / np.sum(np.abs(Ba) ** 2 * wv[:, None], 0)
                               + 1j * np.real(np.sum(Bb.conj() * wv[:, None] * rr, 0)) / np.sum(np.abs(Bb) ** 2 * wv[:, None], 0))
                else:
                    rr = (yv - base[n])[:, None] + Bd * xh[n][None, :]
                    pts.append(np.sum(Bd.conj() * wv[:, None] * rr, 0) / np.sum(np.abs(Bd) ** 2 * wv[:, None], 0))
            out['pts'] = np.concatenate(pts)
        out.update(ok=True, bits=bits, bit_err=int(np.sum(bits != self.info)), nbits=len(self.info), fit=fitdb,
                   chip_err=int(np.sum(np.sign(sb0) != truth)), nchips=truth.size, drift_ppm=dr / 4.0 * 1e6)
        return out


QamDecoder = HTQ


if __name__ == '__main__':
    import wifi_rx as W
    ap = argparse.ArgumentParser()
    ap.add_argument('--file', required=True); ap.add_argument('--frm', required=True); ap.add_argument('--frame', required=True)
    ap.add_argument('--mbps', type=int, default=54); ap.add_argument('--thr', type=float, default=4.0); ap.add_argument('--max', type=int, default=0)
    ap.add_argument('--json', default='', help='also write the counts here'); ap.add_argument('--tag', default='')
    ap.add_argument('--fc', type=float, default=2437e6)
    a = ap.parse_args()
    meta = T.load_frame(a.frame); mpdu = bytes.fromhex(a.frm); x = np.fromfile(a.file, np.complex64)
    dec = dict(A=T.HT(meta, mpdu, a.mbps), B=HTQ(meta, mpdu, a.mbps), C=HTQ(meta, mpdu, a.mbps)); res = {k: [] for k in dec}
    st_, fl = W.find_bursts(x, thr_db=a.thr); nxt = 0; nfr = 0; snr = []; t0 = time.time()
    for s in st_:
        if s < nxt: continue
        r = W.decode(x, max(0, s - 8), a.fc, want_eq=True)
        if r['stage'] in ('preamble', 'L-SIG'): continue
        nxt = r.get('start', s) + r.get('nsamp', 400)
        if not (r.get('mbps') == a.mbps and r.get('len') == len(dec['A'].psdu) and 'raw' in r): continue
        nfr += 1; snr.append(r['snr'])
        res['A'].append(dec['A'].frame(r)); res['B'].append(dec['B'].frame_q(r, quant=False)); res['C'].append(dec['C'].frame_q(r, quant=True))
        if a.max and nfr >= a.max: break
    print(f'{len(x) / 20e6:.1f} s, {nfr} Wi-Fi frames on ch 10 (the tag\'s copy), SNR median {np.median(snr):.1f} dB; {time.time() - t0:.0f} s to decode')
    J = dict(tag=a.tag, frame=a.frame, phases=meta.get('phases', 2), frames=nfr, snr=float(np.median(snr)) if snr else 0.0, secs=len(x) / 20e6,
             seeds=sorted(set(int(o['seed']) for o in res['A'] if 'seed' in o)), mpdu_crc=__import__('zlib').crc32(mpdu))
    name = dict(A='A  subcarriers, before pilot correction and decision (decoder_subcarrier)', B='B  after pilot phase correction, before the decision', C='C  after the decision: nearest 64-QAM points')
    for kx in 'ABC':
        good = [o for o in res[kx] if o['ok']]
        if not good: print(name[kx], ': no tag packet decoded'); continue
        be = sum(o['bit_err'] for o in good); nb = sum(o['nbits'] for o in good); ce = sum(o['chip_err'] for o in good); nc = sum(o['nchips'] for o in good)
        J[kx] = dict(packets=len(good), clean=sum(o['bit_err'] == 0 for o in good), bit_err=be, bits=nb, chip_err=ce, chips=nc)
        print(f'{name[kx]}: tag packets {len(good)} of {nfr}, all bits right {sum(o["bit_err"] == 0 for o in good)}; BER {be / nb:.2e} ({be} of {nb}); '
              f'first-pass phase errors {ce / nc:.4f}' + (f'; model fit {np.median([o["fit"] for o in good]):.1f} dB' if kx != 'A' else ''))
        if kx != 'A':
            B_ = np.array([o['be'] for o in good]).sum(0); G = np.concatenate([o['gam'] for o in good])
            print(f'     bit errors after the first pass and after each round: {B_.tolist()}; pilot-measured phase against the model (rad, rms): '
                  f'|Gamma| > 2: {np.sqrt(np.mean(G[G[:, 0] > 2, 1] ** 2)):.2f}, 1 to 2: {np.sqrt(np.mean(G[(G[:, 0] > 1) & (G[:, 0] <= 2), 1] ** 2)):.2f}, '
                  f'< 1: {np.sqrt(np.mean(G[G[:, 0] <= 1, 1] ** 2)):.2f} ({100 * np.mean(G[:, 0] <= 1):.0f} % of symbols)')
    gq = [o for o in res['C'] if 'qerr' in o]
    if gq: print(f'decision: error power it adds {10 * np.log10(np.mean([o["qerr"] for o in gq])):.1f} dB against a unit-power symbol; values outside the 64-QAM square {100 * np.mean([o["clip"] for o in gq]):.1f} %')
    if gq: J.update(qerr_db=float(10 * np.log10(np.mean([o['qerr'] for o in gq]))), outside=float(np.mean([o['clip'] for o in gq])))
    if a.json: __import__('json').dump(J, open(a.json, 'w'))
