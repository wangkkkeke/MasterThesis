# ADR027 — Phase AG: Up/Down Oblique Bond Kinematic Source

**状态：** COMPLETE（只读）
**日期：** 2026-08-13
**数据：** AD0 first_break step=32011；DEM 粒子 VTK；FEM mesh displacement
**红线：** 不改代码/参数/拓扑/packing；不删键；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAG/report/`

---

## 0. 因果句

> oblique_down compression shortens and oblique_up tension elongates systematically; DEM uy sign matches FEM midplane-ward field (mismatch rate=0). Direction selectivity is Brazilian vertical kinematics on oblique geometry — not DEM FREE uy sign error, not single-bond L0 invert.

## 1. AG1 — down compression（n=24）

| 量 | 均值 |
|---|---|
| dL | **-4.89e-8** |
| du_axial | -4.89e-8 |
| uy_att / uy_h1 | -8.21e-8 / -5.18e-9 |
| dL 来源 | attach_shorten 42%，hop1_shorten 17%，zero 42% |

ATTACH 竖向位移幅值远大于 hop1 → 相对轴向缩短。

## 2. AG2 — 镜像对照

| 组 | n | mean dL | mean du_axial | mean fn |
|---|---|---|---|---|
| oblique_down compression | 24 | **-4.89e-8** | -4.89e-8 | -14.5 |
| oblique_up tension | 8 | **+4.41e-8** | +4.41e-8 | +13.0 |
| oblique_up compression | 26 | -9.2e-9 | -9.2e-9 | -2.7 |
| oblique_down tension | 10 | +4.1e-9 | +4.1e-9 | +1.2 |

down 压缩 vs up 拉伸：ΔL / du_axial **符号相反、量级同阶**。

## 3. AG3 — FEM 对照

| | down_comp | up_ten |
|---|---|---|
| DEM–FEM uy 符号失配率 | **0.00** | **0.00** |
| mean br_uy DEM (att) | -8.2e-8 | -6.1e-8 |
| mean br_uy FEM (att) | -3.7e-7 | -2.5e-7 |

DEM 与 FEM 均为朝向中面（巴西竖向）。不是 FREE 粒子 uy 反号。

## 4. 结论

verdict=**REAL_BR_VERTICAL_SELECTIVITY**

> 外向 Boundary 下，巴西竖向场使 ATTACH 相对 hop1 的轴向投影在 down-oblique 上缩短、在 up-oblique 上伸长。AF 的 −246 群体压缩是该运动学的群体表现。

overall=**AG_BR_KINEMATIC_SELECTIVITY**。

STOP：删 down 键、Boundary clamp、改 kn/packing。
OPEN（另令）：架构层 — FEM→Interface→DEM 内部连续运动/力传递（Phase N 遗留），使条带内 DEM 与 FEM 竖向场兼容，而不是修补单键。

*Phase AG kinematics. No M2.*
