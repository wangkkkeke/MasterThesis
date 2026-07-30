# BR2 Case Package — Brazilian Disc (Elastic Stage)

**Status:** Accepted (Frozen)  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/BR2_CasePackage.md`

**Related:**

| Document | Role |
|----------|------|
| `docs/BR2_Definition.md` | 验证什么 |
| `docs/BR2_Elastic_Acceptance.md` | 是否通过（已 Validated） |
| `docs/BR2_ObservationSpec.md` | 观测项 → CSV/VTK → 论文图 |
| `docs/Prototype_Postprocess_Standard.md` | 怎么导出 |
| `docs/ADR015_DefaultLoadingArchitecture.md` | 怎么加载 |
| `docs/ADR014_ContactLoadingFramework.md` | Plate 验证证据 |

本包回答：**从前处理到加载，如何完整复现 BR2 Elastic**，并为应力–Hondros 对标提供 Case 级约定。

---

## 0. Purpose of this package

PASS 已归档。重算目标不是推翻 Acceptance，而是：

1. 后处理对齐 Postprocess Standard v1.0  
2. 输出可与解析解对比的应力曲线  
3. 留下可阅读的前处理→求解→后处理案卷  

---

## 1. Geometry（前处理 · Gmsh）

### 1.1 Files

| Item | Path |
|------|------|
| Geo | `gmsh/brazilian/disk_br15.geo` |
| Mesh | `gmsh/brazilian/disk_br15.msh` |
| Build | `gmsh disk_br15.geo -3 -o disk_br15.msh -format msh2` |

### 1.2 Dimensions

| Symbol | Value | Meaning |
|--------|------:|---------|
| `Rd` | 0.050 m | Specimen radius（D = 0.100 m） |
| `band` | 0.0125 m | DEM 条带半宽 |
| `t` | 0.005 m | 厚度（挤出） |
| `lc` | 0.005 m | 特征尺寸 |
| `gap` | 1.0e-4 m | 板–试件间隙 |
| `plate_h` | 0.010 m | 刚板高度 |
| `pw` | = Rd | 板半宽 |

### 1.3 Physical volumes（ADR014 / ADR015）

| ID | Name | Role |
|----|------|------|
| 1 | RightFEM | Specimen FEM |
| 2 | DEMVoid | Specimen DEM band（无 FEM tet 求解，球嵌入） |
| 3 | LeftFEM | Specimen FEM |
| 4 | LowerRigidPlate | Rigid plate（mesh 存在；球不生成） |
| 5 | UpperRigidPlate | Rigid plate |

Driver FEM import：`FEM_SPECIMEN_IDS = {1, 3}`（仅左右 FEM）。

### 1.4 Design notes

* 板与试件 **Boolean 分离**（gap > 0），避免共面。  
* 网格只定义几何；**无求解参数**写在 `.geo` 内。  

---

## 2. Materials

| Property | Value | Source |
|----------|------:|--------|
| E | 60 GPa | Driver |
| ν | 0.20 | Driver |
| ρ | 2000 kg/m³ | Driver |

Sphere mass：`m = ρ · spacing³`（规则格子代表体积）。

---

## 3. Generator / Identity / Bond（Frozen modules）

| Item | Value |
|------|------:|
| Generator | Global regular pack |
| `spacing` | 0.005 m |
| Sphere radius R | 0.5 × spacing = 0.0025 m |
| `bond_rcut` | spacing × 1.42 |
| Bond policy | CONTACT |
| `kn_bond` | E × spacing |
| `ks` | 0（本算例） |
| Boundary completion | 上下接触弧 ±θc，θc = 25° |
| Expected topology（reference run） | spheres≈311，proxy≈206，free≈105，bonds≈566，PP≈352，PF≈38，FF≈176 |

Identity / Interaction / Solver：**Frozen**（不改模块刷门禁）。

---

## 4. Loading（ADR015 Rigid Plate Contact）

| Item | Value |
|------|------:|
| Architecture | ADR015 default Rigid Plate |
| `kn_plate` | E × spacing |
| `PLATE_GAP` | 1.0e-4 m |
| `disp_close` | PLATE_GAP + 1.0e-5 m |
| Top `disp_max` | −disp_close |
| Bottom `disp_max` | +disp_close |
| `T_RAMP` | 4.0e-3 s |
| Wall | Reference Only（本算例不用） |

Contact 作用对象：Plate → FEM 表面节点 + DEM free 球（boundary complete 弧段）。

---

## 5. Time / Solver

| Item | Value |
|------|------:|
| Time mode | LAG（ADR005） |
| `dt` | 1.0e-8 s |
| `MAX_STEPS` | 600000 |
| FEM damp | 200 |
| DEM damp（free） | 150 |
| Settle | relative KE + reaction streak（见 Driver） |

Reference converged run：`steps_end ≈ 455000`，`t ≈ 4.55e-3 s`。

---

## 6. Verification layers（unchanged meaning）

| Layer | Content | Status at Acceptance |
|-------|---------|----------------------|
| Layer 1 | Numerical integrity | PASS |
| Layer 2 | Reaction balance / PF–FF continuity / PF active | PASS |

Acceptance：`docs/BR2_Elastic_Acceptance.md` — **Accepted (Validated)**。  
重算后若数值门禁仍 PASS，Acceptance 保持；若仅输出格式变化，**不**重开 Definition。

---

## 7. Stress vs analytical（本重算新增）

### 7.1 Scope（confirmed defaults）

| Item | Choice |
|------|--------|
| Geometric center | DEM void（无 FEM tet） |
| Primary probe | **Near-center FEM**：\|y\| 小、\|x\| 刚出 DEM 条带的左右 FEM 单元均值 |
| Stress source | FEM tet Voigt stress（相对参考构型位移） |
| Analytic | Hondros **圆心**公式（理想线荷载）；与近心 FEM 对比属量级/趋势锚，非点对点理想 |
| Optional later | Diameter profile；DEM Love–Weber 圆心对照 |

**Caveat:** 共生盘圆心在 DEM 带内，故不存在「圆心 FEM 应力」。本轮用 **界面邻域 FEM** 对 Hondros 圆心解析值做弹性锚点对比，并在 Report 中写明该几何事实。

**重算实测（2026-07-23）：**

* Plate penalty 反力 `P≈2.7e8` 代入圆心公式得 `σ~1e11`，与近心 FEM `σ~1e3` **量级不可比**（`err_t/err_c≈1`）。绝对 Hondros **不作门禁**。  
* `ratio_fem = sxx/syy ≈ +0.27`（近心两侧 FEM 同号压缩），Hondros 圆心期望 `−1/3`（拉/压）。界面邻域 **不是** 圆心拉应力场 → `err_ratio` 大属预期。  
* 后续若要定量对标：优先 **纯 FEM 对照盘** 或 **沿直径 FEM 剖面（避开 DEM 空心）**；本包当前交付为 **曲线通道 + 几何诚实说明**。

### 7.2 Hondros / Brazilian center formulas

线荷载 / 等效集中力口径（与既有 BR3-B 一致）：

```text
P      = 0.5 * (|R_top| + |R_bot|)     // plate reactions
D      = 2 * Rd
t      = thickness = 0.005 m
σ_t^a  =  2 P / (π D t)                 // center horizontal tension
σ_c^a  = -6 P / (π D t)                 // center vertical compression (classic)
```

Compare FEM（near-center interface band）:

```text
σ_xx^FEM , σ_yy^FEM   mean over FEM tets with
                      |y_c| < y_cut and band < |x_c| < band + 2*spacing
                      y_cut = 0.5*spacing (or 0.01)
err_t = |σ_xx^FEM − σ_t^a| / max(|σ_t^a|, eps)
err_c = |σ_yy^FEM − σ_c^a| / max(|σ_c^a|, eps)
ratio_fem     = σ_xx^FEM / σ_yy^FEM   (|σ_yy| > eps)
ratio_hondros = -1/3
err_ratio     = |ratio_fem − (-1/3)| / (1/3)
```

**Note:** Plate contact ≠ 理想解析线荷载；圆心在 DEM 带内。绝对误差可能与 continuum 尺度不一致（penalty P）；**ratio 为 P 无关锚点**。绝对误差 **不** 作为 PASS 门（Acceptance 仍为 Layer1/2）。

### 7.3 Output files（stress）

| File | Role |
|------|------|
| `monitor/CenterStress.csv` | step, time, P, sxx_fem, syy_fem, sxx_hondros, syy_hondros, err_t, err_c, ratio_fem, ratio_hondros, err_ratio, n_tet |
| `curve/history.csv` | step,time,load,disp,reaction_top,reaction_bottom,residual,KE,SE,TotalEnergy,PF_force,FF_force,PF_active,bond_break,gap_u_max,tx_ok,pfa_ok,bal_ok |

---

## 8. Postprocess layout（重算目标）

对齐 `Prototype_Postprocess_Standard` v1.0：

```text
Result/BR2/
├── curve/
│     history.csv
│     prototype_history.dat
├── monitor/
│     CenterStress.csv
│     Gauge.csv                 (optional)
├── vtk/
│     Solid_step_NNNNNN.vtk
│     Particle_step_NNNNNN.vtk
│     Bond_step_NNNNNN.vtk
│     InterfaceBond_step_NNNNNN.vtk
│     Crack_step_NNNNNN.vtk
├── events/
│     bond_break.csv            (header; elastic → no dynamic breaks expected)
├── report/
│     BR2_Report.md
└── debug/
      console.txt
```

Elastic：`monitor/COD.csv` / `CrackTip.csv` = **N/A**（非 Mode I）。

---

## 9. Report expectations（重算后）

`report/BR2_Report.md` 应含：

1. Case package pointer  
2. Topology（Mesh / Particles / Bonds）  
3. Layer1 / Layer2（门禁含义不变）  
4. Postprocess Export checklist  
5. Center stress vs Hondros（绝对误差 + ratio；曲线引用 `CenterStress.csv`；绝对误差非 PASS 门）  
6. VERDICT Layer1+Layer2  
7. 声明：Acceptance 物理结论不因目录迁移而自动作废；Evidence 路径见 `docs/BR2_Elastic_Acceptance.md`  

---

## 10. Reproduction checklist

```text
[ ] gmsh disk_br15.geo → disk_br15.msh (msh2)
[ ] Build proto_br2 with postprocess-aligned driver
[ ] Run → Result/BR2/{curve,monitor,vtk,events,report,debug}
[ ] Confirm Layer1+Layer2 still PASS (or document delta)
[ ] Confirm CenterStress.csv populated
[ ] Update Acceptance Evidence paths if report moved log/ → report/
```

---

## 11. Out of this package

* BR2 fracture / bond break physics  
* Mode I  
* Changing ADR015 / Generator / Identity / Interaction / Solver  
* Mandatory diameter stress profile（optional extension）  
* Experimental peak strength fit  

---

## 12. One-sentence intent

> **BR2 Case Package freezes the Brazilian elastic recipe from Gmsh through ADR015 Plate loading, so a postprocess-aligned re-run can reproduce topology, Layer1/2 gates, and center-stress comparison to Hondros without reopening architecture.**
