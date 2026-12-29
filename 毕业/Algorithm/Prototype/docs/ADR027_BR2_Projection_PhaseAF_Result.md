# ADR027 — Phase AF: Boundary–Bond Closure + 70-Bond Decomposition

**状态：** COMPLETE（只读，无产品修改）
**日期：** 2026-08-13
**配置冻结：** AD0 / Z1 首裂；AE 已证单键参考几何 PASS
**红线：** 不改代码/参数/拓扑/packing/loading；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAF/report/`

---

## 0. 因果句

> Per-ATTACH C2+spring+Bond closes exactly. Of 70 ATTACH→hop1 bonds, oblique_down compression carries most of hop1 NET_IN (-246 of -214), while oblique_up is near-balanced (comp -50 vs ten +74). Multi-bond mixed states exist but the dominant pattern is directional: down-oblique compression under Brazilian kinematics.

## 1. ATTACH 闭合（AF 门）

`Fout_C2 + Fout_spring + Fout_Bond_h1 = residual`

| | 值 |
|---|---|
| n_attach | 36 |
| closure | **36/36**，max_err≈3e-7 |
| sum iface | +22.7 |
| sum Bond on ATTACH | +214.5 |
| sum fout_h1 | -214.5 |

## 2. 70 键几何 × 拉压

全部为 oblique 45°。按 `ny0`（hop1 相对 ATTACH 上下）分箱：

| geom_bin \| mode | n | sum fout_h1 |
|---|---|---|
| oblique_down \| compression | 24 | **-246.3** |
| oblique_down \| tension | 10 | +8.4 |
| oblique_up \| compression | 26 | -50.1 |
| oblique_up \| tension | 8 | **+73.6** |
| zero | 2 | 0 |

## 3. 局部合力 / 竞争

| | n |
|---|---|
| ATTACH 仅压缩键 | 22 |
| ATTACH 仅拉伸键 | 4 |
| ATTACH 拉压混合 | 10 |
| multi-hop1 中混合 | 10/32 |
| iface 外向且 hop1 内向 | 12 |

Top 内向：bond 322、51（均为 **oblique_down / compression**，fout≈-96×2）。

## 4. 结论

verdict=**GEOM_DIRECTION_ASYMMETRY**

> 在 AE 已排除单键 L0 反号之后：NET_IN 主要由 **oblique_down 受压键** 贡献；oblique_up 近似自平衡。断点是**方向性几何 × 巴西竖向运动学下的多键力状态**，不是 Boundary 总力，也不是单键参考构型。

overall=**AF_DOWN_OBLIQUE_COMPRESS_DOMINANT**。不进 M2。

*Phase AF read-only decomp. No M2.*
