# ADR027 — Phase Z: Local Bond Force-Balance Diagnosis

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** Z0=legacy TOUCH 加载；Z1=CAP-N′ oblique 最小子集加载；首裂逐键分解
**红线：** 不改 packing/gap_tol/kn/strip；不做新拓扑搜索；不判 M2
**OUT：** `Result/BR2_Projection_PhaseZ_Z0/` `..._Z1/` `..._Z2/`

---

## 0. 因果句

> Oblique ATTACH-hop1 bonds are mostly compressed at first_break; compression pushes hop1 away from ATTACH (inward). Two 45-deg bonds alone account for most of the worse NET_IN.

## 1. Z0 vs Z1 对照（first_break）

| | Z0 TOUCH | Z1 CAP-N′ min |
|---|---|---|
| n_bond | 199 | 341 |
| cross_0_1 | 36 horiz | 70 oblique |
| first_break step | 32142 | 32011 |
| c01_fout_net | -97.5 | -214.5 |
| compression / tension | 17 / 17 | 50 / 18 |
| fout in / out | 17 / 17 | 50 / 18 |
| sum_fout from compression | -216.9 | -296.4 |
| sum_fout from tension | +119.3 | +82.0 |
| sum_frad_h1 | -12.9 | -414.7 |

与 Y3 / W0 对照复现：Z0=-97.5，Z1=-214.5。

## 2. Z2 排序（对 c01_net 贡献，内向优先）

Z1 全部 cross_0_1 为 oblique（ang=45, lambda0=1.414）。

| rank | bond | mode | fout_h1 | frad_h1 |
|---|---|---|---|---|
| 1 | 322 | compression | -96.0 | -112.0 |
| 2 | 51 | compression | -95.9 | -112.0 |
| 3 | 319 | compression | -23.1 | -27.4 |
| 4 | 49 | compression | -23.1 | -27.4 |
| 5 | 276 | compression | -19.0 | -22.6 |

bond 322+51 合计约 -192，约占 Z1 净内向 -214 的 90%。

## 3. 机制

fn = kn*(L-L0)；fn<0 为压缩。压缩把两端推开：hop1 被推离 ATTACH。ATTACH 更靠外，故 hop1 的 fout 为负（朝盘心）。

Z1：50 根斜向受压贡献 -296；18 根受拉仅 +82。切向总和近 0，径向总和 -415。不是“缺边”，是斜向几何把压缩映射成净内向，且比水平径向更差。

## 4. 结论

overall=**FORCE_IN_BY_COMPRESSION**。拓扑已连通；净内向由斜向受压主导。不进 BR2 宣称。不调 packing。

*Phase Z local mech. No M2.*
