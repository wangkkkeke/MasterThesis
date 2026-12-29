# ADR027 — Phase V: C1 Attach Topology Causal Test

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** 固定 O1/T0 C2；V0=当前拓扑；V1=只删 ATTACH 朝内辐条
**红线：** 不改 packing/strip/kn/加载/k_ch；不 Proxy；不判 M2/峰值
**OUT：** `Result/BR2_Projection_PhaseV_V0/` `..._V1/`

---

## 0. 因果句

> removing inward spokes disconnects ATTACH from hop1 (FAIL_NO_PATH); no remaining equal-r/circumferential ATTACH path to carry load

V0 overall=FAIL；V1 overall=FAIL_NO_PATH。

## 1. 拓扑

| | V0 | V1 |
|---|---|---|
| n_spoke_cut | 0 | 36 |
| n_hop1 | 36 | 0 |
| n_unreach | 0 | 76 |
| max_hop | 3 | 0 |
| cross_0_1_n | 34 | 0 |

## 2. 传力门（不判峰值/M2）

| gate | V0 | V1 |
|---|---|---|
| G2_cross01_net_ge0 | FAIL | FAIL_NO_PATH |
| G3_hop1_no_first_cancel | PASS | FAIL_NO_PATH |
| G4_hop1_hop2_outward | PASS | FAIL_NO_PATH |
| G5_center_horiz_sep | PASS | FAIL |
| G6_proxy0 | PASS | PASS |
| overall | FAIL | FAIL_NO_PATH |

## 3. 数值

| | V0 | V1 |
|---|---|---|
| c01_net | -9.751e+01 | 0.000e+00 |
| hop0 ux_out | 1.049e-09 | 3.836e-17 |
| hop1 ux_out | 8.535e-10 | 0.000e+00 |
| hop2 ux_out | 2.685e-10 | 0.000e+00 |
| center du_axial_mean | 3.790e-14 | 0.000e+00 |
| center n_sep / n | 6/9 | 0/0 |
| proxy | 0 | 0 |

## 4. 结论

V1 删朝内辐条后 ATTACH 到 hop1 无路径。这是合法因果：当前 packing 下 36 根 ATTACH–内部键全部是朝内辐条，没有可保留的周向/等径传力边。不补 packing、不补键。

V0 与 U 一致：c01_net=-97.5。V0 的 G3/G4 PASS 只是 hop ux 同号噪声（1e-9），不推翻力取消。G5 盘心 du=3.8e-14，不是物理分离。V1 无 first_break（broken=0）。Proxy=0。

*Phase V C1 causal. No M2. No packing cure.*
