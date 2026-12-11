#!/usr/bin/env python3
"""Try the TScatter decoders without any hardware: a software tag on a known 802.11g packet, plus noise.

For each packet: a random 1496-byte MPDU is sent as 802.11g OFDM (54 Mb/s, 64-QAM by default); the tag (tag_frame.py)
multiplies the waveform by its 20 MHz square wave, each 50 ns cycle turned by its chip's phase; the receiver on the tag's
channel sees the FFT outputs that tsc_lib.TagModel predicts, times a random channel, with a phase that turns slowly
after the preamble (the channel estimate holds the phase at the preamble), plus white noise at --snr dB. The same packets are then decoded three ways:
  A  decoder_subcarrier: equalized subcarriers, before any pilot correction or decision
  B  decoder_qam (quant=False): after the pilot phase correction, before the decision
  C  decoder_qam (quant=True): from the nearest 64-QAM points, as in the paper

    python3 simulate.py                       # two phases, 17 dB, 20 packets
    python3 simulate.py --phases 4 --snr 20 --packets 50
"""
import argparse
import time
import zlib

import numpy as np

import decoder_qam as Q
import decoder_subcarrier as A
import tag_frame as F
import tsc_lib as L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--phases', type=int, default=2, choices=[2, 4])
    ap.add_argument('--snr', type=float, default=17.0, help='SNR of the tag\'s copy at the receiver (dB per subcarrier)')
    ap.add_argument('--packets', type=int, default=20)
    ap.add_argument('--mbps', type=int, default=54)
    ap.add_argument('--seed', type=int, default=7)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    meta = F.build(a.phases); wave = F.switch_wave(meta)
    mpdu = bytes(rng.integers(0, 256, 1496, dtype=np.uint8)); psdu = mpdu + zlib.crc32(mpdu).to_bytes(4, 'little')
    dec = dict(A=A.HT(meta, mpdu, a.mbps, known=False), B=Q.HTQ(meta, mpdu, a.mbps, known=False), C=Q.HTQ(meta, mpdu, a.mbps, known=False))
    tm = dec['A'].tm; delta = dec['A'].delta; nom = dec['A'].nom
    cnt = {k: dict(packets=0, clean=0, bit_err=0, bits=0) for k in dec}; t0 = time.time()
    print(f'{a.phases} phases, {meta["tag_bits"]} tag bits per packet ({meta["tag_mbps"]:.2f} Mb/s), {a.mbps} Mb/s Wi-Fi, SNR {a.snr:.0f} dB, {a.packets} packets')
    for p in range(a.packets):
        scr7 = [int(b) for b in f'{int(rng.integers(1, 128)):07b}']                        # scrambler seed of this packet
        X = L.tx_symbols(psdu, a.mbps, scr7)[:, L.USED % 64]; m = np.arange(len(X))
        th = nom + rng.uniform(-0.02, 0.02)                                               # the tag's timing, us
        Z = tm.predict_wave(X, m, wave, th, delta) / tm.ltf(th, delta)                     # what the tag channel carries, per subcarrier
        Z = Z * np.exp(0.002j * (m + 3))[:, None]                                         # common phase turning slowly after the preamble
        h = (rng.normal(size=52) + 1j * rng.normal(size=52)) / np.sqrt(2); h = 0.3 * h + 0.95 * np.exp(1j * rng.uniform(0, 2 * np.pi))
        nv = np.mean(np.abs(h) ** 2) * 10 ** (-a.snr / 10)
        raw = Z * h + np.sqrt(nv / 2) * (rng.normal(size=Z.shape) + 1j * rng.normal(size=Z.shape))
        r = dict(raw=raw, H=h, nv=nv, snr=a.snr)
        out = dict(A=dec['A'].frame(r, Xfull=X), B=dec['B'].frame_q(r, quant=False, Xfull=X), C=dec['C'].frame_q(r, quant=True, Xfull=X))
        for k, o in out.items():
            if o['ok']:
                c = cnt[k]; c['packets'] += 1; c['clean'] += o['bit_err'] == 0; c['bit_err'] += o['bit_err']; c['bits'] += o['nbits']
    name = dict(A='A  subcarriers (no pilot correction, no decision)', B='B  pilot phase correction, no decision',
                C='C  decided 64-QAM points (as the paper)')
    for k in 'ABC':
        c = cnt[k]
        print(f'{name[k]:52s} packets {c["packets"]}/{a.packets}, all bits right {c["clean"]}, BER {c["bit_err"] / max(c["bits"], 1):.2e} ({c["bit_err"]} of {c["bits"]})')
    print(f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
