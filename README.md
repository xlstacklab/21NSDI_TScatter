<a id="english"></a>

# TScatter: MATLAB Simulations and Hardware Prototype

Language: [English](#english) | [中文](#chinese)

[![TScatter live demo](media/demo_teaser.gif)](https://xlstacklab.github.io/demo/tscatter/)

**Live over-the-air demo: [watch the 4-minute video](https://xlstacklab.github.io/demo/tscatter/).**
An ESP32 sends 54 Mb/s 802.11g packets, the tag rotates the phase of every
OFDM sample, and a USRP decodes the tag's data in real time: 5.29 Mb/s with two
phases, 10.62 Mb/s with four.

This repository contains the code for the NSDI 2021 paper
**Verification and Redesign of OFDM Backscatter**. The MATLAB simulations make
the TScatter signal model easy to inspect first, and then show the same ideas
inside an 802.11n HT SISO packet-level simulation. The hardware prototype runs
the high-throughput mode over the air, with two tag decoders in Python.

Paper: [USENIX NSDI 2021 paper page](https://www.usenix.org/conference/nsdi21/presentation/liu-xin)

## Repository layout

| Folder | Purpose | Main scripts |
| --- | --- | --- |
| `Proof-of-Concept_Simulation` | Mathematics-only proof-of-concept simulations. No 802.11n protocol stack. | `Full_TScatter_PoC.m`, `Lite_TScatter_PoC.m` |
| `802.11n_HT_SISO` | Packet-level 802.11n HT 20 MHz SISO simulations for both Full and Lite TScatter. | `Full_TScatter_80211n_SISO.m`, `Lite_TScatter_80211n_SISO.m` |
| `Hardware_Prototype` | Over-the-air prototype: the tag's switch control (Verilog), 802.11g receiver, two tag decoders, live demo page, ESP32 Wi-Fi source. See its [README](Hardware_Prototype/README.md). | `decoder_qam.py`, `decoder_subcarrier.py`, `tsc_live.py`, `simulate.py` |

## What the simulations show

The math PoC scripts expose the core equations directly:

```text
y = exp(j beta) H_b W D(v) W^{-1} H_f x
z = (H_f H_b)^{-1} y
z = exp(j beta) A v
```

The Full PoC uses 64 useful time samples, 48 unknown sample-level tag phases,
and 16 known/predefined phases. The Lite PoC uses one tag phase per OFDM
block.

The packet-level scripts in `802.11n_HT_SISO` use MATLAB WLAN Toolbox
components in the style of the MathWorks 802.11n TGn packet-error-rate
example:

```text
wlanWaveformGenerator
Tx -> tag TGn channel
TScatter modulation on HT-Data
tag -> Rx TGn channel
receiver-side CFO injection
wlanPacketDetect
wlanCoarseCFOEstimate / frequencyOffset
wlanSymbolTimingEstimate
wlanFineCFOEstimate / frequencyOffset
wlanHTLTFDemodulate
wlanHTLTFChannelEstimate
wlanHTDataRecover
```

Reference example:
[802.11n Packet Error Rate Simulation for 2x2 TGn Channel](https://www.mathworks.com/help/wlan/ug/802-11n-packet-error-rate-simulation-for-2x2-tgn-channel.html).

The packet-level tag decoders use same-realization calibration packets to
estimate frequency-selective `H_f` and/or `H_f H_b` compensation terms. This
keeps the simulation close to the paper-level channel model while still using
MATLAB's realistic 802.11n receiver pipeline.

## Hardware prototype

ESP32-S3 (802.11g, 54 Mb/s, 64-QAM, channel 6) -> tag (RF switch toggled at
20 MHz, one phase per 50 ns sample, copy on channel 10) -> USRP B210. Two tag
decoders, both solving the paper's least-squares model:

- `decoder_qam.py`, as in the paper: from the 64-QAM points a standard Wi-Fi
  receiver decides after pilot phase correction.
- `decoder_subcarrier.py`: from the equalized subcarriers themselves, before
  any pilot correction or decision.

Measured BER on our bench (about 950 packets per mode, SNR 18.4 dB):

| | Tag rate | From subcarriers | From 64-QAM decisions (paper) |
| --- | --- | --- | --- |
| 2 phases | 5.29 Mb/s | 0 errors in 987,552 bits | 1.0e-5 |
| 4 phases | 10.62 Mb/s | 6.5e-4 | 1.6e-3 |

Setup, both decoders, and how to run them: [Hardware_Prototype/README.md](Hardware_Prototype/README.md).

## Requirements

MATLAB simulations:

- MATLAB
- WLAN Toolbox
- Communications Toolbox, for functions such as `awgn` and `frequencyOffset`

The current scripts were smoke-tested with MATLAB R2024b.

Hardware prototype: Python 3 with numpy and scipy (`simulate.py` needs nothing
else); for the radio, Ubuntu with UHD 4.6, `python3-uhd`, and `pyserial`.

## Quick start

From MATLAB, run:

```matlab
cd Proof-of-Concept_Simulation
Full_TScatter_PoC
Lite_TScatter_PoC

cd ../802.11n_HT_SISO
Full_TScatter_80211n_SISO
Lite_TScatter_80211n_SISO
```

Expected high-SNR smoke-test behavior:

```text
Full_TScatter_PoC              -> 0/48 tag errors
Lite_TScatter_PoC              -> 0/8 tag errors
Full_TScatter_80211n_SISO      -> 0/48 tag errors
Lite_TScatter_80211n_SISO      -> 0/8 tag errors
```

The 802.11n scripts also print ordinary PSDU bit errors after tag modulation.
Those errors are not the TScatter tag-decoding metric; they show what a
standard WiFi receiver sees before any TScatter-aware payload repair.

## Citation

If you use this code or build on TScatter, please cite:

```bibtex
@inproceedings {tscatter,
    author = {Xin Liu and Zicheng Chi and Wei Wang and Yao Yao and Pei Hao and Ting Zhu},
    title = {Verification and Redesign of {OFDM} Backscatter},
    booktitle = {18th USENIX Symposium on Networked Systems Design and Implementation (NSDI 21)},
    year = {2021},
    isbn = {978-1-939133-21-2},
    pages = {939--953},
    url = {https://www.usenix.org/conference/nsdi21/presentation/liu-xin},
    publisher = {USENIX Association},
    month = apr
}
```

This repository also includes `CITATION.cff` so GitHub can show a
machine-readable "Cite this repository" entry.

## License

This repository is released under the MIT License. See [LICENSE](LICENSE).

---

<a id="chinese"></a>

# TScatter：MATLAB 仿真与硬件原型

语言： [English](#english) | [中文](#chinese)

**空中实时演示：[观看 4 分钟视频](https://xlstacklab.github.io/demo/tscatter/)。**
ESP32 发 54 Mb/s 的 802.11g 包，标签旋转每个 OFDM 采样的相位，USRP 实时解出标签数据：
两相位 5.29 Mb/s，四相位 10.62 Mb/s。

这个仓库包含 NSDI 2021 论文 **Verification and Redesign of OFDM Backscatter**
的代码。MATLAB 仿真先用最小数学脚本把 TScatter 的信号模型讲清楚，再把同样的机制放进
802.11n HT SISO 的 packet-level 仿真链路里验证。硬件原型在空中跑高吞吐模式，用 Python
写了两个标签解码器。

论文入口：[USENIX NSDI 2021 paper page](https://www.usenix.org/conference/nsdi21/presentation/liu-xin)

## 仓库结构

| 文件夹 | 作用 | 主脚本 |
| --- | --- | --- |
| `Proof-of-Concept_Simulation` | 纯数学 proof-of-concept 仿真，不使用 802.11n 协议栈。 | `Full_TScatter_PoC.m`, `Lite_TScatter_PoC.m` |
| `802.11n_HT_SISO` | Full 和 Lite TScatter 在 802.11n HT 20 MHz SISO 上的 packet-level 仿真。 | `Full_TScatter_80211n_SISO.m`, `Lite_TScatter_80211n_SISO.m` |
| `Hardware_Prototype` | 空中原型：标签的开关控制（Verilog）、802.11g 接收机、两个标签解码器、实时演示页面、ESP32 Wi-Fi 源。见其 [README](Hardware_Prototype/README.md#chinese)。 | `decoder_qam.py`, `decoder_subcarrier.py`, `tsc_live.py`, `simulate.py` |

## 这些仿真说明什么

数学 PoC 直接展示核心矩阵关系：

```text
y = exp(j beta) H_b W D(v) W^{-1} H_f x
z = (H_f H_b)^{-1} y
z = exp(j beta) A v
```

Full PoC 使用 64 个 useful time samples，其中 48 个 sample-level tag phases
是未知量，16 个 phase 是已知/预定义量。Lite PoC 则是每个 OFDM block 一个 tag phase。

`802.11n_HT_SISO` 文件夹里的脚本使用 MATLAB WLAN Toolbox 的真实接收流程，
结构参考 MathWorks 的 802.11n TGn packet-error-rate 示例：

```text
wlanWaveformGenerator
Tx -> tag TGn channel
HT-Data 上插入 TScatter modulation
tag -> Rx TGn channel
接收端 CFO 注入
wlanPacketDetect
wlanCoarseCFOEstimate / frequencyOffset
wlanSymbolTimingEstimate
wlanFineCFOEstimate / frequencyOffset
wlanHTLTFDemodulate
wlanHTLTFChannelEstimate
wlanHTDataRecover
```

参考示例：
[802.11n Packet Error Rate Simulation for 2x2 TGn Channel](https://www.mathworks.com/help/wlan/ug/802-11n-packet-error-rate-simulation-for-2x2-tgn-channel.html)。

packet-level 的 tag decoder 使用 same-realization calibration packet 来估计
频率选择性的 `H_f` 和/或 `H_f H_b` 补偿项。这样既保留论文中的信道补偿模型，
又使用了 MATLAB 较真实的 802.11n 接收链路。

## 硬件原型

ESP32-S3（802.11g，54 Mb/s，64-QAM，信道 6）→ 标签（射频开关 20 MHz 切换，每个
50 ns 采样一个相位，副本在信道 10）→ USRP B210。两个标签解码器都解论文的最小二乘模型：

- `decoder_qam.py`，和论文一样：从标准 Wi-Fi 接收机做完导频相位纠正后判决出的 64-QAM 点解。
- `decoder_subcarrier.py`：直接从均衡后的子载波解，不做导频纠正和判决。

实验台实测 BER（每种模式约 950 个包，SNR 18.4 dB）：

| | 标签速率 | 从子载波解 | 从 64-QAM 判决点解（论文） |
| --- | --- | --- | --- |
| 两相位 | 5.29 Mb/s | 987,552 比特 0 个错 | 1.0e-5 |
| 四相位 | 10.62 Mb/s | 6.5e-4 | 1.6e-3 |

装置、两个解码器和运行方法见 [Hardware_Prototype/README.md](Hardware_Prototype/README.md#chinese)。

## 运行环境

MATLAB 仿真：

- MATLAB
- WLAN Toolbox
- Communications Toolbox，例如 `awgn` 和 `frequencyOffset`

当前脚本已经在 MATLAB R2024b 下做过 smoke test。

硬件原型：Python 3，numpy、scipy（`simulate.py` 只需要这些）；接射频还需要 Ubuntu、
UHD 4.6、`python3-uhd` 和 `pyserial`。

## 快速运行

在 MATLAB 中运行：

```matlab
cd Proof-of-Concept_Simulation
Full_TScatter_PoC
Lite_TScatter_PoC

cd ../802.11n_HT_SISO
Full_TScatter_80211n_SISO
Lite_TScatter_80211n_SISO
```

高 SNR 默认设置下，预期 smoke-test 结果是：

```text
Full_TScatter_PoC              -> 0/48 tag errors
Lite_TScatter_PoC              -> 0/8 tag errors
Full_TScatter_80211n_SISO      -> 0/48 tag errors
Lite_TScatter_80211n_SISO      -> 0/8 tag errors
```

802.11n 脚本还会打印 tag modulation 后普通 PSDU 的 bit errors。这个不是
TScatter tag decoding 的指标；它只是说明标准 WiFi receiver 在不知道 tag phase
时会看到 payload 被扰动。真正应该看的指标是最后的 tag error count。

## 引用

如果你使用这个代码或者基于 TScatter 做后续研究，请引用：

```bibtex
@inproceedings {tscatter,
    author = {Xin Liu and Zicheng Chi and Wei Wang and Yao Yao and Pei Hao and Ting Zhu},
    title = {Verification and Redesign of {OFDM} Backscatter},
    booktitle = {18th USENIX Symposium on Networked Systems Design and Implementation (NSDI 21)},
    year = {2021},
    isbn = {978-1-939133-21-2},
    pages = {939--953},
    url = {https://www.usenix.org/conference/nsdi21/presentation/liu-xin},
    publisher = {USENIX Association},
    month = apr
}
```

这个仓库也包含 `CITATION.cff`，这样 GitHub 可以显示机器可读的
“Cite this repository” 信息。

## License

本仓库使用 MIT License 发布。详见 [LICENSE](LICENSE)。
