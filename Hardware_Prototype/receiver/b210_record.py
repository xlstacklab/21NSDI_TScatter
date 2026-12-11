#!/usr/bin/env python3
"""Record IQ with a USRP B210 into complex64 (.c64) plus a .json with the settings, for the offline decoders.

    python3 b210_record.py --fc 2457e6 --rate 20e6 --secs 2 --gain 45 --out rec       # the tag's copy on Wi-Fi channel 10
    python3 decoder_qam.py --file rec.c64 --frm <MPDU hex> --frame ../frames/ht2.json

The MPDU the ESP32 sends is printed by its FRM command (esp32/s3_ofdm_beacon).
"""
import argparse, json, time
import numpy as np
import uhd

ap = argparse.ArgumentParser()
ap.add_argument("--fc", type=float, default=2457e6)
ap.add_argument("--rate", type=float, default=20e6)
ap.add_argument("--secs", type=float, default=1.0)
ap.add_argument("--gain", type=float, default=45)
ap.add_argument("--ant", default="TX/RX")
ap.add_argument("--out", required=True)
a = ap.parse_args()

u = uhd.usrp.MultiUSRP("type=b200,num_recv_frames=512")
u.set_rx_rate(a.rate, 0)
u.set_rx_freq(uhd.types.TuneRequest(a.fc), 0)
u.set_rx_gain(a.gain, 0)
u.set_rx_antenna(a.ant, 0)
u.set_rx_bandwidth(min(56e6, a.rate), 0)
time.sleep(0.3)
st = uhd.usrp.StreamArgs("fc32", "sc16"); st.channels = [0]
rx = u.get_rx_stream(st)
n = int(a.secs * u.get_rx_rate(0)); buf = np.zeros((1, n), np.complex64); md = uhd.types.RXMetadata()
cmd = uhd.types.StreamCMD(uhd.types.StreamMode.start_cont); cmd.stream_now = True
rx.issue_stream_cmd(cmd)
k = 0; ovf = 0; step = 1 << 20
while k < n:
    r = rx.recv(buf[:, k:min(n, k + step)], md, 1.0)
    if md.error_code == uhd.types.RXMetadataErrorCode.overflow: ovf += 1
    elif md.error_code != uhd.types.RXMetadataErrorCode.none: break
    k += r
rx.issue_stream_cmd(uhd.types.StreamCMD(uhd.types.StreamMode.stop_cont))
buf[0, :k].tofile(a.out + ".c64")
info = dict(fc=a.fc, rate=u.get_rx_rate(0), gain=u.get_rx_gain(0), ant=a.ant, samples=k, overflows=ovf,
            peak_dbfs=float(20 * np.log10(np.abs(buf[0, :k]).max() + 1e-12)))
json.dump(info, open(a.out + ".json", "w"), indent=1)
print(json.dumps(info))
