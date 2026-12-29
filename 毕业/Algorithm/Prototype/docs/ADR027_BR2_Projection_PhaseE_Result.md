# ADR027 — Phase E: Loading-end / Free-surface Load-transfer Attribution

**状态：** COMPLETE（只读归因）  
**日期：** 2026-08-13  
**对照：** 固定 Phase D **D0 / D1**（不改参数、几何、Projection、Proxy）  
**问题：** 为何加载端自由面附近比盘心更易先达断裂？  
**OUT：** `Result/BR2_Projection_PhaseE/`  
**工具：** `tools/phase_e_load_transfer_attribution.py`

---

## 0. 一句话

> 在去掉 strip-edge 后，端区优先破坏仍由 **圆盘自由面低配位 + 板–DEM 接触/反力不对称导致的端区载荷集中** 主导；首裂邻域 Bond 拉伸利用率与粒子合力均高于盘心。

## 1. D0 / D1 关键对照

| 指标 | D0 | D1 | 含义 |
|------|---:|---:|------|
| r/Rd | 0.710 | 0.841 | 端区倾向仍在（D1 更外） |
| fb d_plate | 0.0159 | 0.0091 | 距加载板 |
| fb d_free_surface | 0.0145 | 0.0079 | 距圆盘自由边 |
| Z_load / Z_center | 3.09 / 3.67 | 3.12 / 3.80 | 端区配位仍偏低 |
| Z_rim (disk) | 2.33 | 2.33 | 自由面低 Z 仍在 |
| util_end_max / util_cen_max | 0.506 / 0.100 | 0.853 / 0.022 | 端区拉伸利用率更高 |
| |f|_end / |f|_cen | 839.2 / 25.5 | 509.7 / 98.0 | 端区粒子合力更大 |
| R_top / R_bot @fb | 1746 / 11397 | 6114 / 43008 | 板反力不对称 |
| first cd_top/cd_bot | 0/4 | 0/4 | 首触板–DEM 不对称 |
| early10 mean r/Rd | 0.525 | 0.650 | 级联从端区起 |
| early10 mean d_plate | 0.0259 | 0.0191 | 早期断键靠近板 |

## 2. 三问答复

### Q1 加载端为何更高 Bond 拉伸利用率？

**SUPPORT_end_util_and_load_path_asymmetry**

- 首裂帧存活键：`util_end_max ≫ util_cen_max`（D0/D1 皆然）。
- 板反力 `R_top`/`R_bot` 严重不对称；首触 `cd_top`/`cd_bot` 不对称（先单侧接触）。
- 载荷经板→局部 DEM 端区进入，盘心尚未形成同等拉伸利用率。

### Q2 圆盘自由面低配位是否仍在？

**YES** — D1 Z_load=3.12 Z_cen=3.80 Z_rim=2.33; free-surface deficit remains

- D1 已消 strip-edge，但 `Z_load_end` / `Z_rim` 仍低于 `Z_center`。
- 首裂点 `d_free_surface`、`d_plate` 都很小 → 落在自由面∩加载端交界。

### Q3 板→DEM→内部是否端区集中/不均传力？

**SUPPORT_end_concentrated_transfer**

- D0 |f|_end/|f|_cen=32.88
- D0 load_dem/load=0.76 at fb sample
- D1 |f|_end/|f|_cen=5.20
- D1 load_dem/load=0.75 at fb sample
- D1 early breaks mean d_plate=0.0191 (near plates)
- `load_dem` 与 `load_fem` 分流；PC `pc_rms` 在接触后跃升，但首裂仍在 DEM-FF。
- 断键级联：从近板端区向内推进（非盘心萌生）。

## 3. 归因总判

| 项 | 判读 |
|----|------|
| Q1_higher_end_bond_util | SUPPORT_end_util_and_load_path_asymmetry |
| Q1_evidence | D0 util_end/cen=5.08 | D0 plate reaction asymmetric R_top=1746.3 R_bot=11396.8 | D0 first plate-DEM contact asymmetric cd_top=0 cd_bot=4 | D1 util_end/cen=38.35 | D1 plate reaction asymmetric R_top=6114.0 R_bot=43008.0 | D1 first plate-DEM contact asymmetric cd_top=0 cd_bot=4 |
| Q2_free_surface_low_Z_still | YES |
| Q2_note | D1 Z_load=3.12 Z_cen=3.80 Z_rim=2.33; free-surface deficit remains |
| Q3_uneven_load_path | SUPPORT_end_concentrated_transfer |
| Q3_evidence | D0 |f|_end/|f|_cen=32.88 | D0 load_dem/load=0.76 at fb sample | D1 |f|_end/|f|_cen=5.20 | D1 load_dem/load=0.75 at fb sample | D1 early breaks mean d_plate=0.0191 (near plates) |
| primary_attribution | loading_end_free_surface_and_plate_DEM_load_transfer_asymmetry |
| secondary_attribution | disk_rim_coordination_deficit_persists_after_strip_widen |
| strip_edge_sole_cause | REJECTED_by_PhaseD |
| implies_param_tune | NO |
| next_authorized | geometry_or_load_transfer_architecture_diagnosis_order |

> **当前 Projection 模型在加载端自由面附近形成更易断裂的局部状态，主因是：自由面配位赤字 + 板–DEM 接触/反力路径的端区集中与不对称；strip-edge 仅为 D0 上的附加干扰（Phase D 已证非充分）。**

## 4. 明确不做

- 不改 kn / gap_tol / RSA / 再加宽 strip / 峰值对齐 Proxy / M3。
- 不把裂纹“调到中心”。
- 下一步若改：须另令（传力架构 / 板–DEM 接触对称性 / 端区几何），本 Phase 仅归因。

---

*Phase E attribution only. D0/D1 frozen.*
