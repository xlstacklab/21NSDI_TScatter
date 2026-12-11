<a id="english"></a>

# TScatter Hardware Prototype

Language: [English](#english) | [中文](#chinese)

[![TScatter live demo](../media/demo_teaser.gif)](https://xlstacklab.github.io/demo/tscatter/)

**[Watch the 3-minute demo with narration](https://xlstacklab.github.io/demo/tscatter/)**

A commercial Wi-Fi chip sends ordinary 802.11g packets. A backscatter tag
reflects each packet onto another Wi-Fi channel and rotates the phase of every
50 ns OFDM sample to carry its own data. One USRP decodes both, in real time.
This is the high-throughput mode of TScatter (NSDI 2021, Sections 4 to 6).

| | |
| --- | --- |
| Wi-Fi source | ESP32-S3, 802.11g OFDM, 54 Mb/s, 64-QAM, Wi-Fi channel 6, 1500-byte probe responses |
| Tag | RF switch and one antenna, toggled at 20 MHz by an FPGA (ZedBoard); the copy appears on channel 10 |
| Tag phases | one phase per Wi-Fi sample; 2 phases (0, π) or 4 phases (0, π/2, π, 3π/2) |
| Receiver | USRP B210, 56 MS/s centred on 2456 MHz: channel 6 and channel 10 in one capture |
| Tag rate | 5.29 Mb/s (2 phases), 10.62 Mb/s (4 phases) |

## Two decoders

Both decoders solve the same model as the paper: the received subcarriers are a
linear combination of the tag's sample phases. The 8 predefined phases of each
OFDM symbol go to the known side, the unknown phases are found by least squares,
and a rate-2/3 convolutional code protects the tag bits. They differ in what
they take from the receiver.

| | `decoder_subcarrier.py` (A) | `decoder_qam.py` (C), as in the paper |
| --- | --- | --- |
| Input | equalized subcarriers (FFT output / channel estimate), all 52 | the 48 data subcarriers after pilot phase correction (paper Eq. 13, 15), each mapped to the nearest 64-QAM point |
| Common phase of each symbol | from the tag's own header and trailer symbols | one more unknown, fitted on the 48 decided points |
| Works with | an SDR that exposes the subcarriers | the decided points any standard Wi-Fi receiver produces |

`decoder_qam.py` also reports a middle way (B): pilot phase correction, no
decision. Comparing A, B, and C shows what each step of a standard receiver
costs: the pilot correction costs nothing, the 64-QAM decision raises the BER 3 to
4 times.

Why the symbol's phase is fitted and not computed from the paper's formula: the
tag also modulates the four pilots, so after pilot correction each symbol keeps
a phase `angle(Gamma(v))` that depends on the tag's own phases (Eq. 14). The
receiver measures it on four noisy pilots. Where `|Gamma|` is small, about a
quarter of the symbols, that measurement is 0.6 rad away from the formula, and
using the formula gives a BER near 0.1.

## Measured on our bench

Offline, 12 recordings: 3 sets of tag data x 2 Wi-Fi payloads, for each number
of phases; about 940 packets per mode; SNR of the tag's copy 17.3 to 17.4 dB.

| | Tag rate | A: subcarriers | B: pilot-corrected | C: 64-QAM decisions | Paper, nearest point* |
| --- | --- | --- | --- | --- | --- |
| 2 phases | 5.29 Mb/s | 8.4e-6 | 8.4e-6 | 3.6e-5 | ~6e-4 |
| 4 phases | 10.62 Mb/s | 5.5e-4 | 4.3e-4 | 1.35e-3 | ~5e-3 |

\* read from the paper's BER figure (hallway, about 1 foot).

Decoder A models the tag's real square wave, including where its phase steps
fall on the tag's clock. Give `tag_frame.py --slot-rate` the tag's switching
grid (switching instants per second); with a wrong grid A loses accuracy, while
B and C hardly change. The frames in `frames/` assume an ideal tag (320 M/s).

## Layout

| Path | What it is |
| --- | --- |
| `receiver/wifi_rx.py`, `viterbi.c` | 802.11a/g OFDM receiver written from the standard (no Wi-Fi library): packet detection, CFO, timing, channel estimate, pilot tracking, demapping, deinterleaving, Viterbi, descrambling, FCS |
| `receiver/tsc_lib.py` | tag model: the 52 x N matrix from sample phases to subcarriers, PN codes, the convolutional code |
| `receiver/decoder_subcarrier.py` | decoder A |
| `receiver/decoder_qam.py` | decoders B and C; offline it prints A, B, and C side by side |
| `receiver/tag_frame.py` | writes the tag frame description (chips, timing, tag bits) that tag and receiver share |
| `receiver/simulate.py` | software tag and channel, then A, B, and C; no hardware needed |
| `receiver/tsc_live.py`, `tsc.html` | the live demo: one B210 receives channels 6 and 10, the page shows spectrum, constellations, tag bits, BER |
| `receiver/b210_record.py` | records IQ for the offline decoders |
| `esp32/s3_ofdm_beacon/` | ESP32-S3 firmware for the Wi-Fi source; rate, length, channel, power, and interval set over USB serial |
| `frames/ht2.json`, `ht4.json` | tag frames for 2 and 4 phases (48 data symbols, 1016 and 2040 tag bits per packet) |

## Run

Simulation only (Python 3 with numpy and scipy):

```bash
cd Hardware_Prototype/receiver
python3 simulate.py --phases 2
python3 simulate.py --phases 4
```

At 17 dB and 20 packets: 2 phases, A, B, and C all 0 bit errors; 4 phases,
A and B 0 errors, C 1 error in 40,800 bits.

With hardware (Ubuntu, UHD 4.6, `python3-uhd`, `pyserial`):

```bash
cd Hardware_Prototype/receiver
gcc -O2 -shared -fPIC viterbi.c -o libviterbi.so

# live: page on http://<this machine>:8080
python3 tsc_live.py --frame ../frames/ht2.json --dec qam          # or --dec subcarrier

# offline: record the tag's channel (ch 10), then decode
python3 b210_record.py --fc 2457e6 --rate 20e6 --secs 2 --gain 50 --out rec
python3 decoder_qam.py --file rec.c64 --frm <MPDU hex> --frame ../frames/ht2.json
```

The ESP32 prints the MPDU it sends with the serial command `FRM`. `tsc_live.py`
sets up the ESP32 itself (54 Mb/s, probe response, 1496 bytes, channel 6,
every 40 ms).

## The tag

This release has the receivers, the Wi-Fi source, and the demo page. The FPGA
design of our tag is not part of it yet. Any tag works with these receivers if,
on every Wi-Fi packet, it:

1. detects the start of the packet (our detector fires 1.32 us after the packet
   edge; `tag_frame.py --lead-us` takes yours);
2. reflects a 20 MHz square wave, which moves the copy from channel 6 to channel 10;
3. from `start_us` in the frame description, sets the phase of each 50 ns cycle
   of that square wave to the next chip in `chip40` (40 chips, sent twice per
   OFDM symbol);
4. keeps phase 0 for the rest of the packet.

`tag_frame.switch_wave(meta)` returns the ideal switch state for a frame.

---

<a id="chinese"></a>

# TScatter 硬件原型

语言： [English](#english) | [中文](#chinese)

**[观看 3 分钟演示视频（英文讲解）](https://xlstacklab.github.io/demo/tscatter/)**

商用 Wi-Fi 芯片发普通的 802.11g 包，反向散射标签把每个包反射到另一个 Wi-Fi
信道，并旋转每个 50 ns OFDM 采样的相位来携带自己的数据。一台 USRP 实时解出两者。
这是 TScatter（NSDI 2021，第 4 到 6 节）的高吞吐模式。

| | |
| --- | --- |
| Wi-Fi 源 | ESP32-S3，802.11g OFDM，54 Mb/s，64-QAM，信道 6，1500 字节 probe response |
| 标签 | 射频开关加一根天线，由 FPGA（ZedBoard）以 20 MHz 切换；副本在信道 10 |
| 标签相位 | 每个 Wi-Fi 采样一个相位；两相位（0、π）或四相位（0、π/2、π、3π/2） |
| 接收端 | USRP B210，56 MS/s，中心 2456 MHz，一次采集同时覆盖信道 6 和信道 10 |
| 标签速率 | 5.29 Mb/s（两相位），10.62 Mb/s（四相位） |

## 两个解码器

两个解码器解的是论文里的同一个模型：接收到的子载波是标签各采样相位的线性组合。
每个 OFDM 符号的 8 个预定义相位移到已知一侧，未知相位用最小二乘求出，标签比特由
2/3 卷积码保护。区别在于从接收机拿什么。

| | `decoder_subcarrier.py`（A） | `decoder_qam.py`（C），和论文一样 |
| --- | --- | --- |
| 输入 | 均衡后的子载波（FFT 输出除以信道估计），52 个 | 导频相位纠正后（论文式 13、15）的 48 个数据子载波，各自取最近的 64-QAM 点 |
| 每个符号的公共相位 | 由标签自己的包头、包尾符号定出 | 作为一个未知量，在 48 个判决点上拟合 |
| 适用 | 能拿到子载波值的 SDR | 任何标准 Wi-Fi 接收机输出的判决点 |

`decoder_qam.py` 还给出中间一种（B）：做导频相位纠正，不做判决。对比 A、B、C
可以看到标准接收机每一步的代价：导频纠正没有代价，64-QAM 判决让 BER 变成 3 到 4 倍。

为什么符号相位要拟合，而不按论文公式算：标签也调制了 4 个导频，所以导频纠正后每个
符号还剩一项 `angle(Gamma(v))`，它取决于标签自己的相位（式 14）。接收机是在 4 个带
噪声的导频上量这个相位的。约四分之一的符号 `|Gamma|` 很小，量到的值和公式差 0.6 rad，
按公式算 BER 接近 0.1。

## 实验台实测

离线，每种相位 12 段录音：3 套标签数据 × 2 种 Wi-Fi 包内容；每种模式约 940 个包；
标签副本的 SNR 17.3 到 17.4 dB。

| | 标签速率 | A：子载波 | B：导频纠正后 | C：64-QAM 判决点 | 论文最近点* |
| --- | --- | --- | --- | --- | --- |
| 两相位 | 5.29 Mb/s | 8.4e-6 | 8.4e-6 | 3.6e-5 | 约 6e-4 |
| 四相位 | 10.62 Mb/s | 5.5e-4 | 4.3e-4 | 1.35e-3 | 约 5e-3 |

\* 从论文的 BER 图（走廊，约 1 英尺）上读出。

解码器 A 按标签真实的方波建模，包括相位切换落在标签时钟的哪个时刻。请用
`tag_frame.py --slot-rate` 给出标签的切换时间格（每秒切换时刻数）；时间格不对时
A 的精度会下降，B 和 C 几乎不受影响。`frames/` 里的帧按理想标签（320 M/s）写。

## 运行

只跑仿真（Python 3，numpy、scipy）：

```bash
cd Hardware_Prototype/receiver
python3 simulate.py --phases 2
python3 simulate.py --phases 4
```

接硬件（Ubuntu，UHD 4.6，`python3-uhd`，`pyserial`）：

```bash
cd Hardware_Prototype/receiver
gcc -O2 -shared -fPIC viterbi.c -o libviterbi.so
python3 tsc_live.py --frame ../frames/ht2.json --dec qam          # 实时页面：http://<本机>:8080
python3 b210_record.py --fc 2457e6 --rate 20e6 --secs 2 --gain 50 --out rec
python3 decoder_qam.py --file rec.c64 --frm <MPDU hex> --frame ../frames/ht2.json
```

## 标签

这次发布包含接收端、Wi-Fi 源和演示页面，暂不包含我们标签的 FPGA 设计。任何标签只要
在每个 Wi-Fi 包上做到下面几点，就能配合这些接收端使用：

1. 检测到包的开始（我们的检测器在包沿之后 1.32 µs 触发；用 `tag_frame.py --lead-us` 填你的值）；
2. 反射 20 MHz 方波，把副本从信道 6 移到信道 10；
3. 从帧描述的 `start_us` 起，把方波每个 50 ns 周期的相位设成 `chip40` 里的下一个码片（40 个码片，每个 OFDM 符号发两遍）；
4. 包的其余部分保持相位 0。

`tag_frame.switch_wave(meta)` 给出一帧的理想开关状态。
