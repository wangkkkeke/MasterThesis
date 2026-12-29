# ADR027 — Phase F: Contact / Load Symmetry Diagnosis

**状态：** COMPLETE（只读诊断）  
**日期：** 2026-08-13  
**红线：** 不改仿真物理代码、参数、packing、strip、Projection、Proxy  
**对象：** 为何 `cd_top=0 / cd_bot=4`  
**OUT：** `Result/BR2_Projection_PhaseF/`  
**工具：** `tools/phase_f_contact_symmetry_diagnosis.py`

---

## 0. 一句话

> **Plate faces and contact kernels are symmetric by construction; SC+disk-clip packing places spheres closer to bottom than top (y_max+|ymin| asymmetry) -> smaller bot gap -> bot contacts first (cd_bot>0, cd_top=0) -> R_bot >> R_top in elastic stage.**

因果门：`geometry_plate_sym -> packing_asym -> contact_asym -> reaction_asym`

## 1. 几何对称性（板）

| 项 | 值 |
|----|----|
| top_face_y0 / bot_face_y0 | +Rd / −Rd = ±0.05 |
| top/bot kn, gap_tol | 相同（E·spacing, 0） |
| 运动律 | top u→−U_MAX，bot u→+U_MAX（镜像） |
| 板几何对称 | **YES** |

## 2. 布球 / 初始间隙（非对称来源）

| 指标 | D0 | D1 |
|------|---:|---:|
| y_min / y_max | -0.045912 / 0.044088 | -0.045912 / 0.044088 |
| y_max+y_min（0=对称） | **-0.001825** | **-0.001825** |
| gap_top0 / gap_bot0 | 0.003412 / 0.001588 | 0.003412 / 0.001588 |
| gap_top−gap_bot | **0.001825** | **0.001825** |
| 预测首触位移 bot / top | 0.001588 / 0.003412 | 0.001588 / 0.003412 |

SC + 圆盘裁剪后，球列在 y 向**不关于 0 对称** → 底侧初始间隙更小 → 底侧先接触。

## 3. 接触生成对称性

| 项 | 判读 |
|----|------|
| 代码路径 | **对称**（同一 `plate_contact_apply_to_dem`，仅 `normal_sign` 镜像） |
| 运行时 cd | **不对称**（弹性段 cd_bot>0 而 cd_top=0） |
| D0 首触样本 | step=32000 disp=0.0016 cd_top/bot=0/4 |
| D1 首触样本 | step=32000 disp=0.0016 cd_top/bot=0/4 |
| 采样窗内 top 先触 | D0=NEVER D1=NEVER |

因此 `cd_top=0/cd_bot=4` **不是** top/bot 两套不同接触构造，而是**同一算法 + 不对称初始间隙**的必然结果。

## 4. 反力对称性（未断弹性段末）

| 指标 | D0 | D1 |
|------|---:|---:|
| cd_top / cd_bot | 0 / 4 | 0 / 4 |
| R_top / R_bot | 1746.3 / 11396.8 | 6114.0 / 43008.0 |
| R_bot/R_top | **6.53** | **7.03** |

## 5. 载荷路径

TopPlate→DEM 与 BottomPlate→DEM 走**完全相同**的 Projection 外板接触机制（`plate_contact_apply_to_dem`）；PC attachment 为球–面投影，不参与 `cd_*` 计数。
`cd_*` 仅计 plate–DEM penalty 接触数。

## 6. 总判

| 因子 | 判读 |
|------|------|
| geometry_plate_faces_symmetric | YES |
| packing_sphere_y_symmetric | NO |
| initial_gap_symmetric | NO |
| contact_code_path_symmetric | YES |
| contact_runtime_cd_symmetric | NO |
| elastic_reaction_asymmetric | YES |
| top_contact_seen_before_break_in_samples | NO_OR_LATE |
| root_cause_lock | PACKING_Y_ASYMMETRY_DRIVES_GAP_THEN_CONTACT_THEN_REACTION |
| causal_gate | geometry_plate_sym -> packing_asym -> contact_asym -> reaction_asym |
| meaning | Plate faces and contact kernels are symmetric by construction; SC+disk-clip packing places spheres closer to bottom than top (y_max+|ymin| asymmetry) -> smaller bot gap -> bot contacts first (cd_bot>0, cd_top=0) -> R_bot >> R_top in elastic stage. |
| implies_kn_retune | NO |
| implies_strip_widen | NO |
| next | packing_y_centering_or_plate_gap_equalization_order_only |

> **根因锁定：** 理想板几何/接触核对称，但 **SC+裁剪布球的 y 不对称** 制造了底侧更小间隙 → 底侧先接触 → 反力不对称 → 端区优先破坏（承接 Phase E）。

## 7. 明确不做

- 不在本 Phase 改代码/kn/gap/strip/RSA。
- 下一步若改：须另令（例如 y 向对心布球 / 等化初始板间隙 / 对称化接触候选），而非调 Bond 参数掩盖。

---

*Phase F diagnosis only.*
