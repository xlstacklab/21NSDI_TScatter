#!/usr/bin/env python3
"""Live TScatter demo: one USRP B210 receives the Wi-Fi channel and the tag's copy at once; a web page shows both.

    python3 tsc_live.py --frame ../frames/ht2.json [--dec qam]       # page on http://<this machine>:8080

Chain: an ESP32-S3 (esp32/s3_ofdm_beacon) sends 802.11g OFDM (54 Mb/s, 64-QAM) on Wi-Fi channel 6; the tag switches at
20 MHz and turns the phase of every 50 ns Wi-Fi sample (TScatter high-throughput mode: rate-2/3 convolutional code,
32 coded + 8 predefined chips per 40, sent twice per OFDM symbol); the copy appears on channel 10.
The B210 records 56 MS/s centred on 2456 MHz in short bursts (ch 6 at -19 MHz, ch 10 at +1 MHz). Per Wi-Fi frame:
  ch 6  -> 802.11g receiver (wifi_rx): the original Wi-Fi bits (TScatter's first receiver)
  ch 10 -> tag decoder with the frame's symbols rebuilt from the ch 6 bits (the second receiver):
           --dec qam         as the paper: pilot phase correction, nearest 64-QAM point, then the tag (decoder_qam)
           --dec subcarrier  from the equalized subcarriers themselves (decoder_subcarrier)
--frame: the tag frame description the tag plays (tag_frame.py), for the tag bits and the chip timing.
The tag is not controlled from here. --tag-stop / --tag-start (shell commands), if given, switch it off once at the start
to record the tag-off spectrum the page draws for comparison, and on again.
The receiver gain is set so that the Wi-Fi frame sits at --level dBFS and is kept there.
Packets that another device spoils are left out of every count: a packet that follows another device's packet within the
tag detector's hold-off (--holdoff-us), and a packet whose copy on ch 10 has a preamble SNR --hit-db under the median.
Needs: python3-uhd, numpy, scipy, pyserial; libviterbi.so (gcc -O2 -shared -fPIC viterbi.c -o libviterbi.so).
"""
import argparse, collections, glob, json, multiprocessing, os, queue, subprocess, sys, threading, time
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_k, '1')   # one frame per core, see work()
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import numpy as np
from scipy.signal import resample_poly

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import wifi_rx as W, tsc_lib as L, decoder_subcarrier as T, decoder_qam as Q

ap = argparse.ArgumentParser()
ap.add_argument('--frame', default=os.path.join(HERE, '..', 'frames', 'ht2.json')); ap.add_argument('--gain', type=float, default=36); ap.add_argument('--pwr', type=int, default=40)
ap.add_argument('--int-us', type=int, default=40000); ap.add_argument('--cap', type=float, default=0.22); ap.add_argument('--port', type=int, default=8080)
ap.add_argument('--mbps', type=int, default=54); ap.add_argument('--len', type=int, default=1496); ap.add_argument('--sa', default='', help='MAC address of the ESP32 (any Espressif serial port if empty)')
ap.add_argument('--debug', action='store_true'); ap.add_argument('--fresh', action='store_true'); ap.add_argument('--xsrc', default='ideal', choices=['ideal', 'eq', 'both']); ap.add_argument('--level', type=float, default=-13.0); ap.add_argument('--bw', type=float, default=24e6, help='analog filter width (Hz), centred on 2456 MHz: a narrower one lowers ch 6 at the ADC'); ap.add_argument('--fix-gain', action='store_true', help='keep --gain: no levelling at the start, no tracking'); ap.add_argument('--block-db', type=float, default=20.0); ap.add_argument('--workers', type=int, default=5); ap.add_argument('--iters', type=int, default=2); ap.add_argument('--genie', action='store_true'); ap.add_argument('--tag-start', default='', help='shell command that starts the tag'); ap.add_argument('--tag-stop', default='', help='shell command that stops the tag'); ap.add_argument('--holdoff-us', type=int, default=5000, help='after every trigger the tag\'s detector ignores packets this long')
ap.add_argument('--dec', default='qam', choices=['subcarrier', 'qam'], help='tag decoder. subcarrier: from the equalized subcarriers (decoder_subcarrier). qam: as the paper, '
                'from the points a standard receiver outputs on the tag\'s channel: pilot phase correction, then the nearest 64-QAM point (decoder_qam)')
ap.add_argument('--hit-db', type=float, default=6.0, help='leave out packets whose copy on ch 10 has a preamble SNR this far under the median (another device on ch 10); 0 = off')
args = ap.parse_args()

FS = 56e6; FC = 2456e6; F6 = 2437e6; F10 = 2457e6
meta = T.load_frame(args.frame); ht = (Q.HTQ if args.dec == 'qam' else T.HT)(meta, b'\x00' * args.len, args.mbps, known=False, iters=args.iters); ht.genie = args.genie
NB, CR = L.RATE[args.mbps]; NSYM = -(-(16 + 8 * (args.len + 4) + 6) // L.NDBPS[args.mbps]); FRAME_US = 20 + 4 * NSYM
lock = threading.Lock(); run = True
tot = collections.Counter(); hist = collections.deque(maxlen=400)       # one entry per burst: (time, counters of that burst)
view = {}                                                                # everything the page plots
status = dict(stage='starting', t0=time.time(), s3='', err='')
WMASK = np.ones(52); WMASK[np.isin(L.USED, [-3, -4])] = 0.0             # the B210's DC (2456 MHz) falls between these two


# ---- S3 source ----------------------------------------------------------------------------------------------------
def s3_thread():
    import serial
    try:
        port = [d for d in glob.glob('/dev/serial/by-id/*Espressif*') if args.sa.upper().replace(':', '') in d.upper().replace(':', '').replace('_', '')][0]
        s = serial.Serial(); s.port = port; s.baudrate = 115200; s.timeout = 0.3; s.dtr = False; s.rts = False; s.open()
    except Exception as e:
        status['s3'] = f'S3 port error: {e}'; return
    time.sleep(4.0)
    for c in (f'RATE G{args.mbps}', 'TYPE P', f'LEN {args.len}', 'CH 6', f'PWR {args.pwr}', f'INT {args.int_us}', 'RUN', 'ST'):
        s.write(c.encode() + bytes([10])); time.sleep(1.5 if c.startswith('RATE') else 0.6)
    buf = b''
    while run:
        buf += s.read(4096); *lines, buf = buf.split(b'\n')
        for l in lines:
            l = l.decode(errors='replace').strip()
            if l.startswith('T,ssid'): status['s3'] = l[2:]
    s.close()


# ---- radio --------------------------------------------------------------------------------------------------------
class Radio:
    def __init__(self):
        import uhd
        self.uhd = uhd; u = uhd.usrp.MultiUSRP('type=b200,num_recv_frames=512')
        u.set_rx_rate(FS, 0); u.set_rx_freq(uhd.types.TuneRequest(FC), 0); u.set_rx_gain(args.gain, 0)
        u.set_rx_antenna('TX/RX', 0); u.set_rx_bandwidth(args.bw, 0)
        st = uhd.usrp.StreamArgs('fc32', 'sc16'); st.channels = [0]
        self.u = u; self.rx = u.get_rx_stream(st); self.md = uhd.types.RXMetadata(); self.n = int(args.cap * FS)
        self.bufs = [np.empty((1, self.n), np.complex64) for _ in range(3)]; self.bi = 0; time.sleep(1.0)

    def capture(self):
        uhd = self.uhd; cmd = uhd.types.StreamCMD(uhd.types.StreamMode.num_done); cmd.num_samps = self.n; cmd.stream_now = True
        self.bi = (self.bi + 1) % 3; self.buf = self.bufs[self.bi]; buf = self.buf
        self.rx.issue_stream_cmd(cmd); k = 0; ovf = 0
        while k < self.n:
            m = self.rx.recv(buf[:, k:], self.md, 1.0)
            if self.md.error_code == uhd.types.RXMetadataErrorCode.overflow: ovf += 1
            elif self.md.error_code == uhd.types.RXMetadataErrorCode.timeout: break
            k += m
        return buf[0, :k], ovf


def frame_starts(x):
    """Start (us) of every burst as long as our Wi-Fi frame; ch 6 is by far the strongest signal in the capture."""
    p = (np.abs(x[:len(x) // 56 * 56].reshape(-1, 56)) ** 2).mean(1); thr = np.median(p) * 100
    d = np.diff(np.r_[0, (p > thr).astype(np.int8), 0]); st = np.flatnonzero(d == 1); en = np.flatnonzero(d == -1)
    ok = (en - st > FRAME_US - 20) & (en - st < FRAME_US + 20) & (st > 80) & (en < len(p) - 80)
    frame_starts.other = int(np.sum(~((en - st > FRAME_US - 20) & (en - st < FRAME_US + 20)) & (en - st >= 20)))   # other bursts of 20 us or more
    return st[ok], p


WIN = np.hanning(2048); WN = np.sum(WIN ** 2) * 2048
HC = np.ones(512)                                                        # |H|^2 of the B210's analog filter by bin (filter_cal)
FBIN = (4 * np.arange(512) + 1.5 - 1024) * 56 / 2048                     # bin centres, MHz from the centre frequency
def psd(x, st):
    P = 0
    for s in st:
        seg = x[(s + 30) * 56:(s + FRAME_US - 14) * 56]; seg = seg[:len(seg) // 2048 * 2048].reshape(-1, 2048)
        P = P + np.mean(np.abs(np.fft.fftshift(np.fft.fft(seg * WIN, axis=1), axes=1)) ** 2, 0) / WN
    return (P / max(len(st), 1)).reshape(-1, 4).mean(1) / HC             # 512 bins of 109.4 kHz, the receiver's own filter taken out


PRE = 60                                                                 # us kept before the burst
def channels(x, s):
    seg = x[(s - PRE) * 56:(s + FRAME_US + 40) * 56]; n = np.arange(len(seg))
    c6 = resample_poly(seg * np.exp(2j * np.pi * 19 / 56 * n).astype(np.complex64), 5, 14).astype(np.complex64)
    c10 = resample_poly(seg * np.exp(-2j * np.pi * 1 / 56 * n).astype(np.complex64), 5, 14).astype(np.complex64)
    return c6, c10


from scipy.signal import firwin
LP = firwin(129, 3e6, fs=FS).astype(np.float32)
def oob(x, s):
    """Power per tag data symbol just above the tag's copy (2466-2472 MHz), dB over the median, one digit per symbol."""
    seg = x[(s - 4) * 56:(s + FRAME_US + 4) * 56]; n = np.arange(len(seg))
    y = np.convolve(seg * np.exp(-2j * np.pi * 13 / 56 * n).astype(np.complex64), LP, 'same')
    a0 = (4 + 20 + 4 * (ht.M0 + 2)) * 56; p = (np.abs(y[a0:a0 + ht.ND * 224].reshape(ht.ND, 224)) ** 2).mean(1)
    return ''.join(str(int(min(9, max(0, v)))) for v in 10 * np.log10(p / np.median(p)))


HOLD_US = args.holdoff_us                                                # the tag's detector holds off this long after every trigger
PH6 = np.exp(2j * np.pi * 19 / 56 * np.arange(168)).astype(np.complex64)  # ch 6 (the detector's 20 MHz) to 0 Hz; 168 = 3 x 56
def blocked(x, s):
    """True if another device started to send inside the detector's band in the 5 ms before our frame at s (us). The tag's
    detector fires on any packet above its threshold and then holds off 5 ms, so the tag cannot answer a frame that follows one.
    Such frames are left out of every count. None: the capture does not reach back far enough to tell.
    Power in about 16 MHz around 2437 MHz (3-sample mean after the mix), 10 us steps; 'another device' = 20 us or more above
    our own frame's level - block_db (20 dB: measured on our bench, the tag answered 97 % of the frames with nothing above -30 dB before
    them, 89 % at -25..-20 dB, 9 % at -20..-15 dB and 0 % above). blocked.pre = (strongest such power in dB relative to our frame, us before our frame)."""
    a0 = s - HOLD_US - 4000
    if a0 < 0: return None
    seg = x[a0 * 56:(s + FRAME_US) * 56]; seg = seg[:len(seg) // 1680 * 1680]
    y = (seg.reshape(-1, 168) * PH6).reshape(-1, 3).mean(1)
    q = (np.abs(y[:len(y) // 560 * 560]) ** 2).reshape(-1, 560).mean(1) * 1.0     # 560 x 3 samples = 30 us steps
    i0 = (s - a0) // 30; own = np.median(q[i0 + 1:i0 + FRAME_US // 30 - 1]); w = q[i0 - HOLD_US // 30 - 1:i0 - 1]
    k = int(np.argmax(w)); blocked.pre = (10 * np.log10(w[k] / own + 1e-12), 30 * (len(w) - k))
    on = q[:i0 - 1] > own * 10 ** (-args.block_db / 10)
    b0 = np.flatnonzero(np.diff(np.r_[0, on.astype(np.int8)]) == 1)
    return bool(np.any(b0 >= i0 - HOLD_US // 30 - 1))


RNG = np.random.default_rng(1)
LEAD = HOLD_US + 4000                                                    # us of recording a frame needs before it (blocked())
POOL = None; vq = collections.deque(maxlen=16)                           # worker processes; page views waiting to be shown
def work(job):
    """One Wi-Fi frame, in a worker process: (blocked?, counts, what the page shows or None)."""
    seg, s = job; c = collections.Counter()
    try:
        blk = blocked(seg, s) if args.block_db > 0 else False
        fr = one_frame(seg, s, c); blk = bool(blk or c.get('hit10'))
        if args.debug and args.block_db > 0: print('PRE %6.1f dB %5d us  blocked %d  answered %d' % (*blocked.pre, blk, c['tag']), flush=True)
        return blk, dict(c), (make_view(fr) if fr is not None and not blk else None)
    except Exception as e:
        print('frame error:', repr(e), flush=True); return False, {'werr': 1}, None


GMIN = 35                                                               # B210 gain 34 and below: 2.6 dB less gain in one step and 4 dB less SNR on the tag's copy (measured on our B210)
LEV = collections.deque(maxlen=60)                                      # ch 6 level of the last frames (dBFS), for the gain


def process(x, ovf, count=True):
    st, p = frame_starts(x); c = collections.Counter(bursts=1, ovf=ovf, other=frame_starts.other)
    cx = collections.Counter()                                           # frames behind another device's packet: counted apart, for the log only
    c['unchecked'] = int(np.sum(st < LEAD)); st = st[st >= LEAD]
    jobs = [(x[(s - LEAD) * 56:(s + FRAME_US + 40) * 56], LEAD) for s in st]
    res = POOL.map(work, jobs, 1) if POOL is not None and len(jobs) > 1 else [work(j) for j in jobs]
    for blk, cc, v in res: (cx if blk else c).update(cc)
    LEV.extend(v['pow6'] for _, _, v in res if isinstance(v, dict) and 'pow6' in v)
    c['blocked'] = cx['wifi']; c['hit10'] = cx['hit10']; c['x_tag'] = cx['tag']; c['x_clean'] = cx['tag_clean']
    return finish(x, st[[not r[0] for r in res]] if len(res) else st, c, [r[2] for r in res if r[2] is not None], count)


SNR10 = collections.deque(maxlen=200)                                   # preamble SNR of the last copies on ch 10 (per worker)
def one_frame(x, s, c):
    """Decode one Wi-Fi frame and the tag's packet on it; counts go into c. Returns what the page shows, or None."""
    if True:
        c6, c10 = channels(x, s)
        r6 = W.decode(c6, PRE * 20 - 8, F6, want_eq=True)
        if not (r6.get('mbps') == args.mbps and r6.get('len') == args.len + 4):      # SIGNAL field is not ours: another device's
            c['foreign'] += 1; return None                                             # burst of the same length, or ours destroyed by one
        c['wifi'] += 1
        if not r6.get('ok'): return None
        c['wifi_ok'] += 1
        X6 = L.tx_symbols(r6['psdu'], args.mbps, r6['scr7'])[:, L.USED % 64]
        r10 = W.decode(c10, r6['start'] + 18, F6, want_eq=True)
        c['c10_' + r10['stage']] += 1
        if 'raw' not in r10 or r10.get('mbps') != args.mbps or r10.get('len') != args.len + 4: return None
        c['copy'] += 1
        # Another device sending on ch 10 during the packet: such packets are left out of the statistics.
        # Measured on our bench, four phases, 800 packets: 7 had the copy's preamble SNR 5-10 dB (median 17.0) with 0.3-1.1 dB
        # MORE power on ch 10 (added power, not a weaker copy), and carried 40 % of all bit errors. Rule: preamble SNR of the copy
        # more than --hit-db under the median of the last packets (this worker's) -> counted with the blocked packets.
        if args.hit_db > 0:
            if len(SNR10) >= 20 and r10['snr'] < np.median(SNR10) - args.hit_db: c['hit10'] = 1
            else: SNR10.append(r10['snr'])
        Xm = X6.copy(); Xm[:, L.DI_] = r6['eq']                        # the Wi-Fi symbols as received on ch 6 (what the tag really reflected)
        if args.xsrc == 'both':
            o2 = ht.frame(r10, Xfull=Xm, wmask=WMASK)
            if o2['ok']: c['m_tag'] += 1; c['m_clean'] += o2['bit_err'] == 0; c['m_chip_err'] += o2['chip_err']; c['m_bit_err'] += o2['bit_err']
        if args.dec == 'qam': o = ht.frame_q(r10, quant=True, Xfull=Xm if args.xsrc == 'eq' else X6, wmask=WMASK, view=True)
        else: o = ht.frame(r10, Xfull=Xm if args.xsrc == 'eq' else X6, wmask=WMASK)
        if not o['ok']:
            c['nohdr'] += 1
            if args.debug: print('no header: th %+.1f ns resid %.2f' % (1e3 * (o['th'] - ht.nom), o['resid']), flush=True)
            return None
        c['th_sum'] += int(1e4 * (o['th'] - ht.nom))
        if 'genie' in o: print('GENIE', json.dumps(o['genie']), o['bit_err'], o['chip_err'], flush=True)
        if args.debug and 'cent' in o: print('CENT', json.dumps(dict(cent=o['cent'], errk=o['errk'], be=o['bit_err'])), flush=True)
        if o['bit_err'] and args.debug: print('bad packet: bit_err %d chip_err %d th %+.1f ns resid %.2f slope %+.3f snr10 %.1f pow10 %.1f cfo6 %.0f cfo10 %.0f' % (o['bit_err'], o['chip_err'], 1e3 * (o['th'] - ht.nom), o['resid'], o['slope'], r10['snr'], r10['pow'], r6['cfo'], r10['cfo']), flush=True); print('   wrong bits', np.flatnonzero(o['bits'] != ht.info)[:12].tolist(), flush=True); print('   2466-2472 MHz ', oob(x, s), flush=True); print('   per symbol', ''.join(min(9, int(v)).__str__() for v in np.sum(o['softx'] < 0, 1)), ' phase', np.round(np.angle(o['gm'][::6]), 2).tolist(), flush=True)
        c['tag'] += 1; c['tag_clean'] += o['bit_err'] == 0; c['bits'] += o['nbits']; c['bit_err'] += o['bit_err']
        c['chips'] += o['nchips']; c['chip_err'] += o['chip_err']
        return (r6, r10, o, X6)


def make_view(last):
    """What the page shows of one frame (runs in the worker)."""
    r6, r10, o, X6 = last
    eq = r6['eq'][2:].ravel(); sel = RNG.choice(eq.size, 1400, replace=False)
    # tag chips as complex numbers, for the picture only: the same least squares without forcing them real
    if 'pts' in o: pts = o['pts']
    else:
        pts = []
        for n in RNG.choice(len(o['mats']), 14, replace=False):
            A40, known = o['mats'][n]; Bm = A40[:, L.DAT]; y = o['Zt'][n + 2] / o['gm'][n + 2] - known
            pts.append(np.linalg.solve(Bm.conj().T @ (Bm * o['w'][:, None]) + np.eye(32), Bm.conj().T @ (y * o['w'])))
        pts = np.concatenate(pts)
        if ht.nph == 4:                                                   # four phases: a on the wave at 0 / pi, b on the wave at pi/2 / 3pi/2
            sb = o['soft'][RNG.choice(len(o['soft']), 14, replace=False)]; pts = ((sb[:, :, 0] + sb[:, :, 1]) / 2 + 1j * (sb[:, :, 1] - sb[:, :, 0]) / 2).ravel()
    j = 6; sym = np.fft.ifft(np.r_[0, X6[ht.M0 + j + 2][26:], np.zeros(11), X6[ht.M0 + j + 2][:26]])   # FFT order from USED order
    s80 = np.r_[sym[48:], sym]; c40 = np.zeros(40, int); c40[L.DAT] = o['hardk'][j]; tr = ht.c40[j + 2] * (2 if ht.nph == 2 else 1)   # chip phases in quarter turns
    return dict(t=time.time(), con_i=np.round(eq[sel].real, 3).tolist(), con_q=np.round(eq[sel].imag, 3).tolist(),
                tag_i=np.round(pts.real, 3).tolist(), tag_q=np.round(pts.imag, 3).tolist(),
                wave=np.round(np.abs(s80) / np.abs(s80).max(), 3).tolist(), wave_re=np.round(s80.real / np.abs(s80).max(), 3).tolist(),
                chips=np.tile(c40, 2).astype(int).tolist(), chips_ok=np.tile(c40 == tr, 2).astype(int).tolist(),
                bits=''.join(map(str, o['bits'])), bit_ok=''.join(map(str, (o['bits'] == ht.info).astype(int))),
                snr6=round(float(r6['snr']), 1), evm6=round(float(r6.get('evm', 0)), 1), snr10=round(float(r10['snr']), 1),
                pow6=round(float(r6['pow']), 1), pow10=round(float(r10['pow']), 1), last_err=o['bit_err'])


def finish(x, st, c, views, count):
    P = psd(x, st) if len(st) else None
    with lock:
        if count: tot.update(c); hist.append((time.time(), c))
        if P is not None:
            view['spec'] = P if 'spec' not in view else 0.5 * view['spec'] + 0.5 * P
    vq.extend(views)
    return c


def presenter():
    """Show the decoded frames one after another, spread over the time until the next recording is done."""
    while True:
        if vq:
            v = vq.popleft()
            with lock: view.update(v)
            time.sleep(0.03 if len(vq) > 6 else 0.05)
        else: time.sleep(0.01)


def shell(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=400)
    return (r.stdout + r.stderr).strip().splitlines()[-1:] if (r.stdout + r.stderr).strip() else []


def state():
    now = time.time()
    with lock:
        v = dict(view); t = dict(tot); H = list(hist)
    rec = collections.Counter()
    for tt, c in H:
        if tt > now - 20: rec.update(c)
    def pack(c):
        return {k: int(c.get(k, 0)) for k in ('wifi', 'wifi_ok', 'copy', 'tag', 'tag_clean', 'bits', 'bit_err', 'chips', 'chip_err', 'ovf', 'bursts')}
    if 'spec' in v: v['spec'] = np.round(10 * np.log10(v['spec'] + 1e-15), 1).tolist()
    if 'ref' in v: v['ref'] = np.round(10 * np.log10(v['ref'] + 1e-15), 1).tolist()
    return dict(now=now, status=dict(status), total=pack(t), recent=pack(rec), view=v,
                cfg=dict(phases=ht.nph, wifi_mbps=args.mbps, wifi_mod=L.MOD[NB], wifi_code=CR, wifi_bytes=args.len + 4, wifi_syms=NSYM, f6=F6 / 1e6, f10=F10 / 1e6, fc=FC / 1e6,
                         fs=FS / 1e6, tag_mbps=round(meta['tag_mbps'], 2), tag_bits=meta['tag_bits'], tag_syms=ht.ND, int_ms=args.int_us / 1e3,
                         buf=os.path.splitext(os.path.basename(args.frame))[0], gain=args.gain, pwr_dbm=args.pwr / 4, dec=args.dec),
                page_v=os.path.getmtime(os.path.join(HERE, 'tsc.html')))


class Hd(BaseHTTPRequestHandler):
    def log_message(self, *a): pass

    def do_GET(self):
        if self.path.startswith('/state'): b = json.dumps(state()).encode(); ct = 'application/json'
        elif self.path in ('/', '/index.html', '/tsc.html'): b = open(os.path.join(HERE, 'tsc.html'), 'rb').read(); ct = 'text/html; charset=utf-8'
        else: self.send_response(404); self.end_headers(); return
        self.send_response(200); self.send_header('Content-Type', ct); self.send_header('Cache-Control', 'no-store')
        self.send_header('Content-Length', str(len(b))); self.end_headers(); self.wfile.write(b)


def main():
    global run
    global POOL
    if args.workers > 1: POOL = multiprocessing.get_context('fork').Pool(args.workers)      # before any thread and before the radio
    srv = ThreadingHTTPServer(('0.0.0.0', args.port), Hd); threading.Thread(target=srv.serve_forever, daemon=True).start()
    threading.Thread(target=presenter, daemon=True).start()
    threading.Thread(target=s3_thread, daemon=True).start()
    radio = Radio(); print(f'B210 {FS / 1e6:.0f} MS/s at {FC / 1e6:.0f} MHz, gain {args.gain}; page on port {args.port}', flush=True)
    time.sleep(9)                                                        # the S3 is configured by now
    ref_file = os.path.join(HERE, 'data', f'ref_spec_p{args.pwr}.npy'); os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
    # receiver gain: put the Wi-Fi frame on ch 6 at --level dBFS (the ESP32's power moves a few dB from one reset to the next;
    # the tag's copy is about 30 dB lower and needs the gain: at -19 dBFS its SNR was 11 dB, at -12 dBFS 14.5 dB)
    for _ in range(0 if args.fix_gain else 3):
        x, ovf = radio.capture(); st, pw = frame_starts(x)
        if not len(st): continue
        lev = 10 * np.log10(np.mean([pw[a + 30:a + FRAME_US - 14].mean() for a in st])); g = float(np.clip(round(radio.u.get_rx_gain(0) + args.level - lev), GMIN, 50))
        print(f'Wi-Fi frame at {lev:.1f} dBFS with gain {radio.u.get_rx_gain(0):.0f}; gain set to {g:.0f}', flush=True)
        if abs(g - radio.u.get_rx_gain(0)) < 1: break
        radio.u.set_rx_gain(g, 0); time.sleep(0.5)
    args.gain = radio.u.get_rx_gain(0)
    def answered(n=10):
        """Share of the Wi-Fi frames in n bursts that carry the tag's copy with a tag header."""
        c = collections.Counter()
        for _ in range(n):
            x, ovf = radio.capture(); c.update(process(x, ovf, count=False))
        return c['tag'] / max(c['wifi_ok'], 1), c['wifi_ok']

    def filter_cal():
        """|H|^2 of the --bw analog filter: the same Wi-Fi frames recorded through the 56 MHz filter and through it, at one
        gain (6 dB down, so that the frame does not clip without the filter). Fitted on ch 6, where the frame is 40 dB over
        the floor, with a 3rd-order Butterworth and one pole (the AD9361's baseband filter and TIA), both centred on 0 Hz."""
        global HC
        HC = np.ones(512); g = radio.u.get_rx_gain(0); radio.u.set_rx_gain(g - 6, 0); Ps = []
        for bw in (56e6, args.bw):
            radio.u.set_rx_bandwidth(bw, 0); time.sleep(0.5); radio.capture(); P = 0; k = 0
            for _ in range(4):
                x, ovf = radio.capture(); st, _ = frame_starts(x)
                if len(st): P = P + psd(x, st); k += 1
            Ps.append(P / max(k, 1))
        radio.u.set_rx_gain(g, 0); time.sleep(0.3)
        m = Ps[0] > np.percentile(Ps[0], 10) * 1000; r = 10 * np.log10(Ps[1][m] / Ps[0][m]); f = np.abs(FBIN); best = (1e9, 0, 0)
        for fc in np.arange(9, 22, 0.1):
            for fp in list(np.arange(14, 90, 2)) + [1e6]:
                e = np.sqrt(np.mean((r + 10 * np.log10((1 + (f[m] / fc) ** 6) * (1 + (f[m] / fp) ** 2))) ** 2))
                if e < best[0]: best = (e, fc, fp)
        e, fc, fp = best; HC = 1 / ((1 + (f / fc) ** 6) * (1 + (f / fp) ** 2)); np.save(cal_file, HC)
        print(f'analog filter {args.bw / 1e6:.0f} MHz: Butterworth-3 corner {fc:.1f} MHz, pole {fp:.0f} MHz, fit {e:.2f} dB rms on {int(m.sum())} bins; '
              f'ch 6 centre {10 * np.log10(HC[np.argmin(np.abs(FBIN + 19))]):.1f} dB, ch 10 centre {10 * np.log10(HC[np.argmin(np.abs(FBIN - 1))]):.1f} dB', flush=True)

    cal_file = os.path.join(HERE, 'data', f'rx_filter_bw{args.bw / 1e6:.0f}.npy')
    if args.bw < 56e6:
        if os.path.exists(cal_file) and not args.fresh:
            global HC
            HC = np.load(cal_file)
        else: filter_cal()

    def reference():
        P = 0; k = 0
        for _ in range(5):
            x, ovf = radio.capture(); st, _ = frame_starts(x)
            if len(st): P = P + psd(x, st); k += 1
        if k:
            np.save(ref_file, P / k)
            with lock: view['ref'] = P / k

    if os.path.exists(ref_file) and time.time() - os.path.getmtime(ref_file) < 86400:
        with lock: view['ref'] = np.load(ref_file)                       # the tag-off spectrum measured at an earlier start
    if args.tag_stop and args.tag_start:
        status['stage'] = 'tag off: reference spectrum'; print(shell(args.tag_stop), flush=True); time.sleep(2); reference()
        status['stage'] = 'starting the tag'; print(shell(args.tag_start), flush=True); time.sleep(3)
    status['stage'] = 'checking the tag'; r, n = answered()
    print(f'tag answers {100 * r:.0f} % of {n} Wi-Fi frames', flush=True)
    status['stage'] = 'live'; tlast = time.time()
    try:
        cq = queue.Queue(maxsize=1)                                      # the radio records on while the last recording is decoded
        def recorder():
            while True: cq.put(radio.capture())
        threading.Thread(target=recorder, daemon=True).start()
        while True:
            x, ovf = cq.get(); t0 = time.time()
            try: c = process(x, ovf)
            except Exception as e:
                status['err'] = repr(e); print('process error:', repr(e), flush=True); continue
            if time.time() - tlast > 5:
                tlast = time.time(); t = dict(tot)
                # keep the ch 6 frame at args.level at the ADC. Measured with the 56 MHz filter: frame above -8.5 dBFS,
                # four-phase BER 1e-2 and worse (the ADC clips the frame's peaks; the copy is 30 dB under the frame); gain under 35, the
                # copy sinks into receiver noise. The 24 MHz analog filter (--bw) takes 6.6 dB off ch 6 before the ADC and none off ch 10.
                if not args.fix_gain and len(LEV) >= 15 and abs(np.median(LEV) - args.level) > 1.5 and GMIN <= args.gain + np.sign(args.level - np.median(LEV)) <= 50:
                    m = float(np.median(LEV)); radio.u.set_rx_gain(float(np.clip(args.gain + np.sign(args.level - m), GMIN, 50)), 0)
                    args.gain = radio.u.get_rx_gain(0); LEV.clear(); print(f'Wi-Fi frame at {m:.1f} dBFS: gain set to {args.gain:.0f}', flush=True)
                print(time.strftime('%H:%M:%S'), f"Wi-Fi {t.get('wifi_ok', 0)}/{t.get('wifi', 0)}  tag packets {t.get('tag_clean', 0)}/{t.get('tag', 0)} clean  "
                      f"BER {t.get('bit_err', 0) / max(t.get('bits', 0), 1):.1e} ({t.get('bit_err', 0)}/{t.get('bits', 0)})  chips {t.get('chip_err', 0) / max(t.get('chips', 0), 1):.4f}  "
                      f"{1e3 * (time.time() - t0):.0f} ms per burst  overflows {t.get('ovf', 0)}  " + ' '.join(f'{k}={v}' for k, v in sorted(t.items()) if k.startswith('c10_') or k in ('copy', 'nohdr', 'blocked', 'hit10', 'x_tag', 'unchecked', 'foreign')) + f"  th {0.1 * t.get('th_sum', 0) / max(t.get('tag', 0), 1):+.1f} ns  other={t.get('other', 0)} bursts={t.get('bursts', 0)}" + (f"  | measured symbols: clean {t.get('m_clean', 0)}/{t.get('m_tag', 0)} bit errors {t.get('m_bit_err', 0)} chips {t.get('m_chip_err', 0) / max(t.get('chips', 0), 1):.4f}" if args.xsrc == 'both' else ''), flush=True)
    except KeyboardInterrupt:
        run = False; time.sleep(0.5); srv.shutdown()


if __name__ == '__main__':
    main()
