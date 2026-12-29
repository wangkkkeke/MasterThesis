# ADR027 — Phase K: DEM Center Load-Bearing Diagnosis

**状态：** COMPLETE（只读诊断）  
**日期：** 2026-08-13  
**冻结：** G1 / I1 / Phase J（不重跑）  
**红线：** 不改代码/参数/packing/strip/immortal/默认  
**OUT：** `Result/BR2_Projection_PhaseK/`  
**工具：** `tools/phase_k_center_load_bearing.py`

---

## 0. 一句话

> **K-A / SUPPORT** — Inner disk has Bonds (incl. horizontal carriers), but tensile util~0; horizontal bonds are compression-dominated while Hondros expects center horizontal TENSION. Continuum center tension is NOT entering DEM as tensile bond load — load-path / force-transfer (K-A), not missing topology.

## 1. 问题

为何 Hondros 盘心拉应力峰在当前 Projection DEM 中几乎没有 对应的高拉伸键竞争（`r/Rd<0.20` util≈0），而 `r/Rd≈0.54` util≈0.995？

## 2. 径向剖面（I1 首裂帧）

| r/Rd | n_topo | n_horiz | util_max | |fn|_max | Z | |u| | Hondros sxx/sxx0 |
|------|-------:|--------:|---------:|--------:|--:|----:|-----------------:|
| 0.00-0.20 | 25 | 13 | **0.000** | 6.14 | 3.92 | 1.44e-08 | 1.008 |
| 0.20-0.40 | 56 | 24 | **0.831** | 183.54 | 3.57 | 2.80e-07 | 1.073 |
| 0.40-0.55 | 34 | 18 | **0.995** | 406.01 | 3.55 | 4.70e-07 | 1.177 |
| 0.55-0.70 | 34 | 10 | **1.359** | 859.73 | 3.65 | 2.17e-06 | 1.276 |
| 0.70-1.00 | 50 | 28 | **1.305** | 1400.70 | 3.16 | 3.54e-06 | 1.328 |

| DEM 中心带 util 峰值 bin | **0.40-0.55** |
| Hondros 圆心 sxx | **tension+** (sxx0>0) |
| 中心带形状/符号一致 | **NO** |

## 3. K1 — 盘心有没有 DEM Bond？

| 项 | 值 |
|----|----|
| `r<0.20` 拓扑键数 | **25** |
| 其中水平键（∠x<30°） | **13** |
| 首裂帧 active | 25 |
| util_max（拉伸） | **2.180e-07** |
| |fn|_max | **6.142e+00** |
| 水平键 fn 符号 | **全部受压**（fn_max_signed=-5.519e-01） |
| 结论 | 有键、有水平向；**水平键受压，无拉伸竞争** |

力份额（inner）：{'horiz': 0.9999462479254886, 'diag': 0.0, 'vert': 5.375207451134759e-05, 'tensile_share': 9.940651065984866e-07, 'compress_share': 0.9999990059348933}

> 这不是「没有键」，而是「有键但符号与 Hondros 盘心水平拉相反」。

## 4. K2 — 0.20–0.54 为何开始承载

| 区 | util_max | |fn|_max | n_horiz_tensile |
|----|---------:|--------:|----------------:|
| 0.00-0.20 | 0.000 | 6.14 | 0 |
| 0.20-0.40 | 0.831 | 183.54 | 22 |
| 0.40-0.55 | 0.995 | 406.01 | 17 |

- 拓扑在各带均有水平键 → **排除纯 K-B 缺键**。
- mid Z≈3.55 与 inner Z≈3.92 同量级 → **排除 mid 局部 Z 塌陷主因**。
- `r<0.20`：水平键全压；`0.20–0.40` 起出现高水平拉伸 → **拉伸力链从外侧/中带形成，未穿透最内盘心**。
- 分型：**K-A（传力/符号）**；非 K-B；非 K-C（不是「有拉但 util 低」）。

## 5. K3 — Hondros vs DEM 实际力

| bin | Hondros sxx/sxx0 | DEM util_max | DEM horiz 状态 |
|-----|-----------------:|-------------:|----------------|
| 0.00-0.20 | 1.0081905732926408 | 0.000 | 水平键全压 / util~0 |
| 0.20-0.40 | 1.0733187215030071 | 0.831 |  |
| 0.40-0.55 | 1.1772221693319986 | 0.995 | 拉伸近 Ft |
| 0.55-0.70 | 1.2759516238512008 | 1.359 |  |
| 0.70-1.00 | 1.3278018896258674 | 1.305 |  |

> **Hondros：盘心水平应拉；DEM：盘心水平键受压、拉伸 util≈0；拉伸峰值在 mid。**
> 强信号：连续中心拉应力场**没有以拉伸键力**进入 DEM 网络。

G1（无 immortal）同样：inner util≈0 且水平键受压 → **非 I1 immortal 伪影**。

## 6. 判定树

| 分支 | 条件 | 本 Phase |
|------|------|----------|
| K-A | 有键但几乎不受拉（且水平键受压） | **ACTIVE** |
| K-B | 键数/方向不足 | 否（25 键 / 13 水平） |
| K-C | 有力但拉伸 util 低 | 否（问题是符号/无拉，非尺度） |
| K-D | 径向趋势吻合 Hondros | 否（中心带峰值错位+符号错） |

## 7. 总判

| 因子 | 值 |
|------|----|
| frozen | G1 + I1 + PhaseJ |
| primary_case | I1_fb_step |
| I1_fb_rRd | 0.538491 |
| K1_n_inner_topo_bonds | 25 |
| K1_n_inner_horiz_topo | 13 |
| K1_inner_util_max | 2.180e-07 |
| K1_inner_abs_fn_max | 6.142e+00 |
| K1_inner_horiz_fn_max_signed | -5.519e-01 |
| K1_inner_horiz_all_compress | YES |
| K1_topology_present | YES |
| K1_sign_vs_hondros | MISMATCH_compression_vs_tension |
| K2_mid_util_max | 0.994570 |
| K2_outer_core_util_max | 0.831360 |
| K3_hondros_center_sxx_sign | tension+ |
| K3_dem_central_util_peak_bin | 0.40-0.55 |
| K3_central_shape_match | NO |
| G1_also_inner_empty | YES |
| G1_inner_horiz_compress | NO |
| branch | K-A |
| verdict | SUPPORT |
| meaning | Inner disk has Bonds (incl. horizontal carriers), but tensile util~0; horizontal bonds are compression-dominated while Hondros expects center horizontal TENSION. Continuum center tension is NOT entering DEM as tensile bond load — load-path / force-transfer (K-A), not missing topology. |
| implies_JA_domain | NO |
| implies_immortal | NO |
| implies_kn_now | NO |
| next | Projection_to_DEM_center_tensile_path_diagnosis_另令 |

> **K-A：盘心空载（无拉伸）是载荷承接/力路径与符号问题，不是缺键，也不是简单离散首裂落点。下一步应查 Projection→DEM 中心拉伸路径——另令；不改边界/immortal/kn。**

## 8. 明确不做

- 不执行 J-A 改域/布球边界。
- 不做 immortal / kn / strip / packing / 默认变更。
- 不宣称 M2 / Hondros 场 PASS。

---

*Phase K read-only. G1/I1 frozen.*
