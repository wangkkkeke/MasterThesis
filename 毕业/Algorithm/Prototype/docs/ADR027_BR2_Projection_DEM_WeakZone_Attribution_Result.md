# ADR027 — BR2 Projection DEM-Network Weak-Zone Attribution

**状态：** COMPLETE（网络弱区归因）  
**日期：** 2026-08-13  
**固定：** Projection Product Trial 全部参数（不改代码、不调参、不切默认）  
**范围：** 首裂端区 vs 中心 — 配位 Z、Bond 数、边界距离、局部拓扑  
**二分：** packing 随机性弱区 vs DEM strip / 几何裁剪弱区  
**OUT：** `Result/BR2_Projection_DEM_WeakZone/`  
**工具：** `tools/dem_weakzone_attribution.py`

---

## 0. 一句话

> 当前 Product Trial 为 **SC 确定性布球 + 单层条带**；首裂端弱区主因是 **DEM strip 边界裁剪 + 加载端自由面/圆盘裁剪**，**不是** packing 随机空洞弱区。

## 1. 冻结几何（只读）

| 项 | 值 |
|----|----|
| packing | **SC**（非 RSA） |
| Rd / spacing / R / BAND_HALF | 0.05 / 0.005 / 0.0025 / 0.0125 |
| z 层数 | 1（单层 → 理想内点 XY 配位 Z=4） |
| n_sphere / n_bond | 112 / 199 |
| first_break | bond 178, Z=(4,3), tags=(strip_edge,strip_edge) |

## 2. 区分配位

| zone | n | Z_mean | Z_min | missing_clip_mean | missing_void_mean |
|------|--:|------:|------:|------------------:|------------------:|
| interior | 30 | 4.0 | 4 | 0.0 | 0.0 |
| strip_edge | 74 | 3.3783783783783785 | 2 | 0.6216216216216216 | 0.0 |
| load_end_near | 22 | 3.090909090909091 | 2 | 0.9090909090909091 | 0.0 |
| center r/Rd<0.4 | 42 | 3.7142857142857144 | 3 | 0.2857142857142857 | 0.0 |
| fb neighborhood | 6 | 3.5 | 3 | 0.5 | 0.0 |
| origin neighborhood | 6 | 4.0 | 4 | 0.0 | 0.0 |

全网 missing XY slot：clip(+induced)=50，interior_void=0。内点 void=0 → 无随机缺键主导；端缘空位记为裁剪诱导。

## 3. 首裂键局部拓扑

| 项 | 值 |
|----|----|
| near_strip / near_load | 1 / 0 |
| endpoints missing_clip | 0, 1 |
| endpoints missing_void | 0, 0 |
| d_strip (a,b) | 0.0050, 0.0000 |
| d_load (a,b) | 0.0159, 0.0159 |
| fb_nb Z_mean vs origin_nb | 3.5 vs 4.0 |

## 4. 二分结论

| 假说 | 判读 |
|------|------|
| packing_scheme | SC |
| packing_randomness_weak_zone | REJECTED |
| packing_note | PACK=SC deterministic; interior void slots=0; rim empty slots=clip/clip-induced only |
| DEM_strip_edge_clip_weak_zone | SUPPORT |
| load_end_free_surface_weak_zone | SUPPORT |
| disk_geometry_clip_present | YES |
| first_break_on_structural_clip_zone | YES |
| first_break_on_interior_void | NO |
| primary_attribution | DEM_strip_boundary_clip_+_load_end_free_surface |
| secondary | NOT_packing_random_SC |

### 判据说明

1. **packing 随机性弱区：** 需 RSA/无序空洞导致内点缺邻。当前 **SC** 且 interior_void=0 → **排除**。
2. **DEM strip 边界裁剪弱区：** `|x|→BAND_HALF` 丢失 ±x 晶格邻；strip_edge Z_mean=3.3783783783783785 < interior 4.0 → **成立**。
3. **加载端/圆盘裁剪：** `|y|→Rd` 自由面 + `sphere_clip_to_geometry`；load_end Z_mean=3.090909090909091 < center 3.7142857142857144 → **成立**。
4. 首裂键落在 strip/load 结构弱区，**非**内点 void。

## 5. 与 M2 归因的关系

本结论支撑「端区网络偏弱」的**几何来源**是裁剪/自由面，而非随机 packing。不改参数；不宣称换 packing 即 M2 PASS；RSA/致密化属另令。

---

*Weak-zone attribution only. Product Trial frozen.*
