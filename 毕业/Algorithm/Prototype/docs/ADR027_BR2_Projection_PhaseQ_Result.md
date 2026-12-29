# ADR027 — Phase Q: Attach→Center DEM Hop Propagation

**状态：** COMPLETE  
**日期：** 2026-08-13  
**配置：** 固定 O1；不改耦合；不调 k_ch/kn/ks  
**红线：** 不 Proxy · 不峰值拟合 · 不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseQ/`

---

## 0. 一句话

> **FIRST_CANCEL_AT_HOP1** — cross_0_1 sep/app=17/17 bal=1.00 du=-9.642e-09

## 1. first_break 逐层粒子

| hop | n | n_center | ux_out | abs_ux | ax | r_mean |
|----:|--:|---------:|-------:|-------:|---:|-------:|
| 0 | 36 | 0 | 1.049e-09 | 5.101e-08 | 1.532e+02 | 0.0269 |
| 1 | 36 | 6 | 8.535e-10 | 1.054e-08 | -4.983e+01 | 0.0244 |
| 2 | 38 | 6 | 2.685e-10 | 1.057e-09 | -3.468e+01 | 0.0240 |
| 3 | 2 | 0 | 0.000e+00 | 0.000e+00 | -1.748e-10 | 0.0451 |

## 2. 层内/跨层水平键

| edge | n | du | fn | sep/app |
|------|--:|---:|---:|--------:|
| cross_0_1 | 34 | -9.642e-09 | -2.868e+00 | 17/17 |
| cross_1_2 | 36 | 5.700e-10 | 1.713e-01 | 21/15 |
| cross_2_3 | 2 | 0.000e+00 | 0.000e+00 | 0/0 |
| within_0 | 0 | 0.000e+00 | 0.000e+00 | 0/0 |
| within_1 | 0 | 0.000e+00 | 0.000e+00 | 0/0 |
| within_2 | 18 | 5.669e-10 | 1.697e-01 | 9/9 |
| within_3 | 1 | 0.000e+00 | 0.000e+00 | 0/0 |

## 3. 首次事件

- hop = **1**
- kind = **CANCEL**
- detail: cross_0_1 sep/app=17/17 bal=1.00 du=-9.642e-09

对应 Phase P 的 S3_CENTER_DISP：盘心 ux 噪声来自 DEM 内网在上述 hop 的传播异常。

## 4. 总判

| verdict | FIRST_CANCEL_AT_HOP1 |
| meaning | cross_0_1 sep/app=17/17 bal=1.00 du=-9.642e-09 |
| implies_M2 | NO |
| retuned_k | NO |

---

*Phase Q hop diagnosis only. No M2. No coupling change.*
