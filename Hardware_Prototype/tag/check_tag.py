#!/usr/bin/env python3
"""Compare the Verilog tag's simulated switch output (sw.txt from tb_tscatter_tag.v) with the frame description.

    python3 check_tag.py sw.txt ../frames/ht2.json
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'receiver'))
import tag_frame as F

sw = np.array([int(c) for c in open(sys.argv[1]).read().strip()])
meta = json.load(open(sys.argv[2]))
assert meta['slot_rate'] == 80e6, 'the Verilog tag has an 80 MHz clock: make the frame with --slot-rate 80e6'
want = (F.switch_wave(meta) > 0).astype(int)
n = len(want); bad = int(np.sum(sw[:n] != want))
print(f'{n} ticks ({n / 80:.0f} us): {bad} differ; after the frame the switch rests at {set(sw[n:].tolist())}')
sys.exit(1 if bad else 0)
