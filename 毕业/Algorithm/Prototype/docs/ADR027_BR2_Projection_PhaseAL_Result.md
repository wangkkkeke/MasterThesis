# ADR027 — Phase AL1: C4 hop1 力通道最小诊断

**状态：** COMPLETE（诊断；开关默认 0；非产品）
**日期：** 2026-08-13
**前置：** AK_NETWORK_CARRIES_BR_TENSION；规格 `docs/ADR027_BR2_Projection_PhaseAL_C4_Spec.md`
**红线：** packing / Bond topology / kn/ks / strip / loading / Proxy=0 / CAP-N′ / C2 form=T0 / ATTACH spring 冻结
**禁止：** hop1 x/v 写入 · AJ 跳过压缩键 · kn 扫描 · 判 M2
**OUT：** `Result/BR2_Projection_PhaseAL_AL1/` `Result/BR2_Projection_PhaseAL/report/`
**工具：** `tools/phase_al_c4_gate.py`
**用法：** `proto_br2_proj_phase_ad.exe AL1`

---

## 0. 因果句

> 对 hop1 加界面 FEM 外推的水平力 `Fx=k_ch·eps·x0`（不写 x/v）后，hop1/hop2 `ux_out` 相对 AD0 翻正，盘心 `fn_mean` 由负变正。Bond 网络与 AK1 同向。幅值约 AK1 的 1/13，盘心水平键仍 7/2（与 AD0 同拆分），首裂仍在外缘。C4 方向成立，通道幅值未达到 AK1 运动学水平。

## 1. 实现（诊断开关）

- `proto_c4_hop1_force_enable` 默认 0；仅 `AL1` 打开
- hop BFS 后 `pc_c4_hop1_bind`：hop1=38，按同侧 y 最近 attach，`eps=|uBx/x_iface|`
- 每步 `dem_step` 前：`Fx=k_ch*eps*x0` 加 hop1；反力按 attach 面权重回 FEM 节点
- hop1 保持 FREE；`force_channel_proxy_gate=0`；AK1/AJ1 关闭

## 2. first_break 对照

| 量 | AD0 | AL1 | AK1 |
|---|---|---|---|
| first_break step | 32011 | 32018 | 31962 |
| first_break r/Rd | 0.873 | 0.873 | （对照运动学） |
| hop1 ux_out | −2.34e-9 | **+2.12e-9** | +2.80e-8 |
| hop2 ux_out | −4.51e-10 | **+1.52e-10** | +3.54e-9 |
| center sep/app（19 键） | 8/10 | 9/10 | 12/7 |
| center horiz 9 键 | 7/2 | 7/2 | **9/0** |
| center fn_mean | −0.26 | **+0.090** | +2.09 |
| c01_net | −214 | −271 | −260 |
| proxy_gate | 0 | 0 | 0 |
| c4_hop1_n | — | 38 | — |

AD_3/AD_4/AD_5 = 1/1/1。AD_pass 仍 0（iface/c01 非本阶段门）。M2 不判。

## 3. 门

| 门 | 结果 |
|---|---|
| P0 Proxy=0，无 x/v 写 | **过**（n_proxy=0，c4_n=38） |
| P1 hop1 ux_out>0 | **过** |
| P2 hop2 ux_out>0 | **过** |
| P3 脚本口径：center 19 键 sep≥app | **不过**（9<10） |
| P3 规格口径：水平键 sep≥app 且 fn>0 | 7≥2 且 fn>0 **过**；未达 AK1 的 9/9 |

脚本 `phase_al_c4_gate.py` 用 19 键口径，verdict=`AL_HOP1_OUT_DEEP_FAIL`。该名称过重：hop2 已翻正，与 AK「网络能传拉伸」不矛盾。失败点是 **幅值**，不是路径断在 hop1。

本 ADR 裁决：**C4 力路径方向成立，幅值不足，不升产品。**

不称 `AL_C4_FORCE_PATH_WORKS`（未达 AK1 盘心满拉伸）。
不称 `AL_FORCE_NOT_ENOUGH`（该桶留给 P1 不过）。

## 4. 其它观察（非门）

首裂后 `pc_rms` 发散、`peak_load` 异常大。门只看 first_break，不据此改 kn/packing，不判 M2。

## 5. STOP / OPEN

STOP：把 C4 默认打开 · hop1 位移绑定产品化 · AJ 跳过压缩键 · kn/packing/strip/gap/loading · C2 form 扫描 · 判 M2。

OPEN（另令）：加大/改写 C4 通道形式或作用点（仍不写 x/v），使盘心水平键接近 AK1 的 9/9；或接受当前幅值、改首裂位置判据。不改 Bond 拓扑。

*Phase AL1 diagnostic. No M2. Default off.*
