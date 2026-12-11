#!/usr/bin/env python3
"""TScatter tag frame, high-throughput mode (NSDI'21 Sec. 4-5): what the tag sends on one Wi-Fi packet.

The tag toggles its switch at 20 MHz; one switching cycle (50 ns) covers one OFDM sample, and the phase of that cycle is
one chip. Layout after the tag detects the packet:
  CSW      continuous square wave, phase 0: reflects the preamble, the SIGNAL symbol and the first data symbols
  header   2 OFDM symbols of fixed chips (known to the receiver)
  data     N OFDM symbols; per symbol 40 chips sent twice (80 chips = 4 us, so a whole copy of the 40 survives the
           receiver's cyclic-prefix removal); of the 40, 8 are predefined (phase 0) and 32 carry tag bits coded with a
           rate-2/3 convolutional code
  trailer  2 OFDM symbols of fixed chips
  CSW      to the end of the packet
Two phases: chip = 0 or pi (1 coded bit). Four phases: 0, pi/2, pi, 3pi/2 (2 coded bits, Gray: 00, 10, 11, 01).

This script writes the frame description the receiver needs (JSON): the chips, where they start, the tag bits. How the
tag hardware produces the square wave is up to the tag; the receiver models the tag's switch on the time grid of the
tag's own clock (--slot-rate ticks per second; default 80 M/s = 4 per 20 MHz cycle, the clock of tag/tscatter_tag.v).

    python3 tag_frame.py --out ../frames/ht2.json                 # two phases, 48 data symbols, 1016 tag bits
    python3 tag_frame.py --out ../frames/ht4.json --phases 4      # four phases, 2040 tag bits

Timing: the first header chip starts 20 + 4 * m0 + 0.3 - lead_us microseconds after the tag's trigger: data symbols
start 20 us into the packet, the tag's symbol sits 6 samples (0.3 us) after the OFDM symbol start (inside the cyclic
prefix), and the tag's copy starts lead_us after the packet edge (the detector's delay; 1.55 us on our bench).
m0 = 2: the first two OFDM data symbols carry no tag data (the receiver reads the scrambler seed there). The source
sends a probe response, whose timestamp the ESP32 hardware leaves alone (it rewrites a beacon's, which changes data symbols).
"""
import argparse
import json

import numpy as np

import tsc_lib as L

# TScatter NSDI'21 Appendix A: 16 PN sequences of 40 chips; two of them mark the header and the trailer
PN = ['0110100111111011101100110011110101001010', '1001011011011101000100000101111110001010',
      '1000101101010011011010011111001010011000', '1111000001000111010111101010000010001111',
      '0010100001000100100011011001111011110111', '1101011101101000110001111000011001100001',
      '0101110011101010011010000100100101110101', '0010011111110100101101100110000100110100',
      '0101001101110100011100000101011101011100', '1100110011010010110100110011000110011100',
      '1011000111011100101010101001100010001110', '1110101111001001100111011100111010011001',
      '0001001011001011010011101111010011100001', '1000110101100111000001001110100001110111',
      '0110011001100101101010110010001101100011', '0011110001111010011101010000111100100010']
HEADER = [5, 10]
TRAILER = [10, 5]


def build(phases=2, data_syms=48, m0=2, lead_us=1.55, total_us=250.0, fb=20e6, slot_rate=80e6, seed=1):
    assert data_syms % 3 == 0, 'data symbols must be a multiple of 3 (32 coded chips each, code rate 2/3)'
    start_us = round(20 + 4 * m0 + 0.3 - lead_us, 3)
    start_us = round(round(start_us * 1e-6 * fb) / fb * 1e6, 6)          # chips start on a cycle boundary of the square wave
    rng = np.random.default_rng(seed)
    bpc = phases // 2                                                      # coded bits per chip
    info = rng.integers(0, 2, 32 * bpc * data_syms * 2 // 3 - L.C23_TAIL).tolist()
    coded = L.c23_encode(np.array(info + [0] * L.C23_TAIL, np.uint8)).reshape(data_syms, 32, bpc)
    body = np.zeros((data_syms, 40), np.uint8)                             # predefined chips stay at phase 0
    if phases == 2:
        body[:, L.DAT] = coded[:, :, 0]                                    # chip40: 0 / 1 = phase 0 / pi
        flag = lambda d: [int(c) for c in PN[d]]
    else:                                                                  # chip40: the phase in quarter turns
        body[:, L.DAT] = np.array([[0, 3], [1, 2]])[coded[:, :, 0], coded[:, :, 1]]
        flag = lambda d: [2 * int(c) for c in PN[d]]                       # header and trailer stay two-phase (0 or pi)
    chip40 = [flag(d) for d in HEADER] + body.tolist() + [flag(d) for d in TRAILER]
    return dict(m0=m0, fb=fb, start_us=start_us, lead_us=lead_us, total_us=total_us, slot_rate=slot_rate, slots=int(round(total_us * 1e-6 * slot_rate)),
                phases=phases, header=HEADER, trailer=TRAILER, pn=PN, info=info, tag_bits=len(info),
                chip40=[''.join(map(str, c)) for c in chip40], chips_per_symbol=80, tag_mbps=len(info) / (4.0 * data_syms), seed=seed)


def switch_wave(meta):
    """The tag's switch over its slots (+1 / -1): the 20 MHz square wave, each 50 ns cycle turned by its chip's phase."""
    n = meta['slots']; t = (np.arange(n) + 0.5) / meta['slot_rate']
    chips = np.concatenate([np.array([int(c) for c in s] * 2) for s in meta['chip40']])
    c = np.floor((t - meta['start_us'] * 1e-6) * meta['fb'] + 1e-9).astype(int); inside = (c >= 0) & (c < chips.size)
    k = np.zeros(n); k[inside] = chips[c[inside]]
    turn = 0.5 if meta['phases'] == 2 else 0.25                            # chip value in half (two phases) or quarter turns
    return np.where(np.mod(meta['fb'] * t + turn * k, 1.0) < 0.5, 1.0, -1.0)


def rom_quarters(meta):
    """The chip ROM of tag/tscatter_tag.v: 40 chips per OFDM symbol, each the phase in quarter turns (0..3)."""
    mul = 2 if meta['phases'] == 2 else 1
    return [mul * int(c) for s in meta['chip40'] for c in s]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--phases', type=int, default=2, choices=[2, 4])
    ap.add_argument('--data-syms', type=int, default=48)
    ap.add_argument('--m0', type=int, default=2)
    ap.add_argument('--lead-us', type=float, default=1.55, help='the tag starts this long after the packet edge (its detector\'s delay)')
    ap.add_argument('--slot-rate', type=float, default=80e6, help='ticks per second of the tag\'s clock (80e6: four per 20 MHz cycle, tag/tscatter_tag.v)')
    ap.add_argument('--rom', default='', help='also write the chip ROM for tag/tscatter_tag.v here (one hex digit per line: the phase in quarter turns)')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    meta = build(a.phases, a.data_syms, a.m0, a.lead_us, slot_rate=a.slot_rate, seed=a.seed)
    json.dump(meta, open(a.out, 'w'), indent=1)
    if a.rom:
        open(a.rom, 'w').write(''.join(f'{q:x}\n' for q in rom_quarters(meta)))
    print(f'{a.out}: {a.phases} phases, {meta["tag_bits"]} tag bits in {a.data_syms} OFDM symbols = {meta["tag_mbps"]:.2f} Mb/s, '
          f'first chip {meta["start_us"]} us after the trigger')
