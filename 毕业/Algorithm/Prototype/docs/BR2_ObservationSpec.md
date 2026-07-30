# BR2 Observation Spec — Brazilian Symbiotic Validation

**Status:** Accepted (Frozen)  
**Date:** 2026-07-24  
**Path:** `Prototype/docs/BR2_ObservationSpec.md`  
**Loading architecture:** `docs/ADR016_LoadingArchitecture.md` — **v1.0 Frozen**

**Related:**

| Document | Role |
|----------|------|
| `BR2_Definition.md` | Gates（what must PASS） |
| `BR2_CasePackage.md` | How to reproduce |
| `BR2_Elastic_Acceptance.md` | Elastic PASS archive |
| `ADR016_LoadingArchitecture.md` | Motion / Contact / Reaction / Plate VTK freeze |
| `Prototype_Postprocess_Standard.md` | Export layout |
| `Result/BR2/README.md` | Field dictionary for this run |

**Rule:** Acceptance gates **unchanged**. Loading stack **frozen**（ADR016）；further work prioritizes observation, not Motion/Contact polish.

### 0d. RQ-M1 Physical Contact Verification（Coverage Study）

**归属：** Observation Specification（**非** Requirement 正文、**非** Strategy Decision）。  
**引用：** `VS-1.4_Representation_Coverage_Study.md` §11.4 RQ-M1。

**三层结构（Frozen）：**

```text
RQ-M1
    ├── Observation Specification     导出规则（本节）
    ├── Freeze Record                 已冻结参数（2026-07-28）
    └── Verification                  所有 Candidate 共用判据
```

**Observation ≠ Specification：** 基线运行中的 Reaction 读数是 *Observation*；ε_R、N 是由规则导出的 *Specification*。二者不得混写。

---

#### Layer 1 — Observation Specification（导出规则）

**状态：** **Frozen**（2026-07-28）— Derivation Rule + Noise Estimation Procedure + Layer 2 数值。

##### Reaction Threshold — ε_R Derivation Rule（Frozen）

| Item | Definition |
|------|------------|
| **Source** | Frozen Legacy BR2 Elastic Baseline（`Result/BR2/`；`BR2_Elastic_Acceptance.md`）或 Frozen BR2 Case Package |
| **Observation** | Source 的 Reaction–step 曲线（`force_displacement.csv`：`reaction_top` / `reaction_bottom` / `load`） |
| **Type** | **绝对阈值**（**禁止** Legacy 首非零 Reaction 的比例阈值，如 `ε_R = 7.35 N × 10%`） |
| **Derivation** | 见下式 |
| **Independence** | 导出后不得因 Candidate Evaluation 或 Strategy Decision 修改 |

**公式（Frozen）：**

```text
ε_R = max( ε_instr ,  κ · R_noise )
```

| Symbol | Meaning | Status |
|--------|---------|--------|
| **ε_instr** | 仪器/数值分辨率下限（SI：N）；见 **ε_instr Source Rule** | **Frozen** — 1e-3 N |
| **R_noise** | 预接触段噪声上界；见 **Noise Estimation Procedure** | **Frozen** — 0.0 N |
| **κ** | **Engineering Safety Factor**（≥ 1；**非** Numerical fitting parameter） | **Frozen** — 1.0 |

**ε_instr Source Rule（Frozen）：**

| 来源 | 说明 | 选用 |
|------|------|------|
| Solver output precision | 求解器力/反力输出有效精度 | — |
| Measurement resolution | 后处理/CSV 有效分辨率 | — |
| Numerical tolerance | 已冻结数值容差（`BR2_Definition.md` Layer 2） | **已选用** |

冻结时须在 Freeze Record 写明 **选用来源及理由**；不得仅填数值。

**已冻结（2026-07-28）：**

| 选用来源 | 数值 | 理由 |
|----------|------|------|
| **Numerical tolerance** | **ε_instr = 1×10⁻³ N** | `BR2_Definition.md` Layer 2 建议默认 PF force tol `> 1e−3`（与 ADR014 同量级精神）；作为宏观 Reaction 非零判定下限（SI：N） |

**κ Definition（Frozen）：**

| Item | Definition |
|------|------------|
| **语义** | Engineering Safety Factor（工程安全系数） |
| **禁止** | 作为 Numerical fitting parameter；不得据 Candidate 结果调整 |
| **Source** | Engineering Review |
| **Status** | **Frozen** — **κ = 1.0**（取下界；`R_noise = 0` 时 `κ·R_noise` 不贡献，ε_R 由 ε_instr 决定） |

##### Noise Estimation Procedure（Frozen — 2026-07-28）

**目的：** 唯一化 `R_noise` 计算，使任何人复现同一标量。

```text
Input:   Frozen Legacy BR2 Elastic Baseline（Version 写入 Freeze Record）
Window:  Pre-contact interval only
Metric:  R_noise = max(|Reaction|) over Window
Output:  Single scalar R_noise
```

| # | Rule | Frozen |
|---|------|--------|
| 1 | **采样窗口** | 仅 **Pre-contact** 步；`active_contact = 0` |
| 2 | **禁止** | 人为截取其他区间；不得含已建立接触步 |
| 3 | **统计量** | **仅** `max(\|Reaction\|)`；**禁止** RMS、均值、分位数等替代 |
| 4 | **数据来源** | Frozen Legacy BR2 Elastic；Version 必须写入 Freeze Record |

**`|Reaction|` 定义（Frozen）：** 对每个采样步 `t`：

```text
R_step(t) = max( |reaction_top(t)| , |reaction_bottom(t)| , |load(t)| )
```

```text
R_noise = max over Window of R_step(t)
```

**Legacy 基线回退（Frozen）：** 若 Source 产物无 `active_contact` 列（如 `force_displacement.csv`），Pre-contact 窗口定义为：

```text
load = 0  AND  reaction_top = 0  AND  reaction_bottom = 0
```

（与 `active_contact = 0` 语义等价；仅用于 Legacy 归档格式。）

**Procedure（Frozen）：**

1. 按 **Noise Estimation Procedure** 自 Source 计算 `R_noise`。
2. 读取已冻结的 `ε_instr`、`κ`。
3. `ε_R = max(ε_instr, κ · R_noise)`；写入 Freeze Record。
4. 按 **N Derivation Rule** 确定 `N`；写入 Freeze Record。
5. **禁止** 使用 Legacy 首非零 Reaction 或其比例作为 ε_R。

##### Sustained Contact — N Derivation Rule（Frozen）

**定义（先于数值）：**

```text
N = 连续满足下列 AND 条件的最小步数：

    (1) |Reaction| > ε_R
    (2) active_contact > 0

在 Verification 窗口内须持续 ≥ N 步。
```

| Item | Rule | Status |
|------|------|--------|
| **N 的含义** | 最小**连续**满足步数（非累计步数） | Frozen |
| **N 的下界** | N ≥ 1 | Frozen |
| **N 的数值** | 写入 Freeze Record | **Frozen** — **N = 1**（取下界；BR2 Elastic 最小连续满足步数） |

##### Verification Config（Frozen）

| Parameter | Value |
|-----------|-------|
| **Config** | BR2 Elastic；`gap_tol=0`（物理配置） |
| **Artifact** | `reaction_validation.csv`（或等价） |

**Pass（AND）：** (1) \|Reaction\| > ε_R **且** (2) Runtime active contact > 0 **且** (3) 持续 ≥ N 步。

---

#### Layer 2 — Freeze Record（**Frozen** — 2026-07-28）

**状态：** **Frozen**。按 Layer 1 Procedure 自 Legacy 基线计算；可审计、可复现。

```text
Freeze Record
    Source              Legacy BR2 Elastic
    Version             BR2_Elastic_Acceptance 2026-07-23 / CasePackage 2026-07-23
    Freeze Date         2026-07-28
    Noise Window        Pre-contact（load=rt=rb=0；182 steps，step 0–362000）
    Noise Metric        max(|Reaction|) = max(R_step) over Window
    R_noise             0.0 N
    ε_instr             1×10⁻³ N（Numerical tolerance — BR2_Definition Layer 2）
    κ                   1.0（Engineering Safety Factor — Engineering Review）
    ε_R                 1×10⁻³ N  (= max(ε_instr, κ·R_noise))
    N                   1
```

| Field | Value | Status |
|-------|-------|--------|
| **Source** | Legacy BR2 Elastic — `Result/BR2/` | Frozen |
| **Version** | `BR2_Elastic_Acceptance.md` 2026-07-23；`BR2_CasePackage.md` 2026-07-23 | Frozen |
| **Freeze Date** | 2026-07-28 | Frozen |
| **Noise Window** | Pre-contact：`load=0` ∧ `reaction_top=0` ∧ `reaction_bottom=0`；182 行，step 0–362000 | Frozen |
| **Noise Metric** | `R_step(t)=max(|rt|,|rb|,|load|)`；`R_noise=max(R_step)` | Frozen |
| **R_noise** | **0.0 N** | Frozen |
| **ε_instr** | **1×10⁻³ N**；Numerical tolerance（`BR2_Definition.md` §Layer 2 PF force tol 精神） | Frozen |
| **κ** | **1.0**；Engineering Safety Factor；Engineering Review | Frozen |
| **ε_R** | **1×10⁻³ N**（`= max(1e-3, 1.0×0)`） | Frozen |
| **N** | **1**（N Derivation Rule 下界） | Frozen |
| **Artifact** | `Result/BR2/curve/force_displacement.csv` | Frozen |

---

#### Preliminary Observation（Not Frozen）

以下为预查读数，**不是** Specification；**不得**写入 ε_R。

| Item | Value | Note |
|------|-------|------|
| Legacy BR2 Elastic | `Result/BR2/curve/force_displacement.csv` | Accepted baseline |
| First measurable reaction | ≈ 7.35 N（step 364000） | **Observation only** |
| Use | 仅供人工核对 Procedure 合理性 | 不参与 ε_R 公式 |

---

#### 冻结原则（Frozen）

> ε_R 与 N 为 Observation Specification 的组成部分，应依据 **导出规则（Layer 1）** 自 Frozen Legacy Baseline 或 Frozen Case Package 计算；一经写入 Freeze Record，**不得因 Candidate 评价结果而调整**。
>
> **Observation Spec 必须独立于 Candidate。**

**Observation Specification Freeze Principle（Frozen）：**

> Once ε_R and N are frozen, they shall remain independent of Candidate evaluation results. Any modification to ε_R or N shall require a revision of the Observation Specification itself, rather than a Coverage Strategy decision.
>
> **Observation Specification 冻结原则：** ε_R 与 N 一经冻结，其后不得因 Candidate Evaluation 或 Strategy Decision 的结果进行调整。若需修改，应作为 Observation Specification 的独立修订处理，而不得作为 Coverage Strategy 评估过程的一部分。

（与 **Verified Baseline Principle** 同构：架构层默认正确；观测层阈值独立于 Strategy。）

**冻结顺序（Frozen）：**

```text
(1)  Derivation Rule + Noise Estimation Procedure    ✓ 2026-07-28
(2)  ε_instr（来源 + 取值）                           ✓ 2026-07-28
(3)  κ（Engineering Safety Factor）                  ✓ 2026-07-28
(4)  Compute R_noise → ε_R → N                       ✓ 2026-07-28
(5)  Fill Freeze Record                              ✓ 2026-07-28
(6)  RQ-M1 Definition Frozen                       ✓ 2026-07-28
```

---

## 0b. Boundary Condition（loading architecture）

| Item | Definition |
|------|------------|
| **Loading Method** | Displacement-controlled rigid platen |
| **Contact** | Penalty (`kn · penetration`) |
| **Reaction** | **Measured** from contact (`reaction_top` / `reaction_bottom`) |
| **Load** | `0.5·(\|R_top\|+\|R_bot\|)` — derived, **not prescribed** |

Motion history is abstracted as `plate_motion_u(law, t)`（Ramp / Velocity / Smooth / Sin）.  
Contact module only consumes `face_y(t) = face_y0 + u(t)`.  
Do **not** interpret CSV `load` as Force BC.

VTK: `Plate_step_*.vtk` = Gmsh phys 4/5 **display-only** rigid mesh（not in FEM solve）.

### ParaView convention（thesis screenshots）

| Object | Style |
|--------|--------|
| Top / Bottom Plate | Neutral grey；**Wireframe** |
| Specimen Solid | **Surface**；color by σxx or displacement |

---

## 0c. Next observation priorities（after loading freeze）

| Priority | Item | Output |
|:--------:|------|--------|
| **P1** | Line Probe | `monitor/probe_mid.csv` / `probe_surface.csv`（distance, σxx, σyy + Hondros）vs Irazu Fig.9 |
| **P2** | Stress Contour | `vtk/stress_step_*.vtk` CELL：`sigma_xx`, `sigma_yy`（+`sigma_xy`） |
| **P3** | BR2 Fracture | Phase1 Definition Frozen；Phase2 Pipeline Frozen；Phase3 Layer3 Observation |

### P1 Line Probe contract

| File | Plane | Notes |
|------|-------|--------|
| `probe_mid.csv` | Mid-thickness | `z ≈ t/2` |
| `probe_surface.csv` | Surface | `z ≈ 0` |

Columns: `distance,y_over_R,sigma_xx,sigma_yy,sigma_xx_hondros,sigma_yy_hondros,n_tet,x_probe,z_probe`

- `distance` = y along loading axis  
- Pure FEM（A1）: `x_probe ≈ 0`  
- Symbiotic BR2: geometric centerline `x=0` is DEM void → probe on FEM corridor `x = BAND + 0.5·spacing`（documented in CSV `x_probe`）

**Planned Fig:** Fig5-9b Stress along diameter（mid vs surface）vs Hondros.

### P2 Stress Contour contract

| File | Fields |
|------|--------|
| `stress_step_*.vtk` | CELL `sigma_xx`, `sigma_yy`, `sigma_xy`；POINT `displacement` |

Same dump cadence as `Solid_step_*`（`VTK_EVERY` + final）. ParaView: Surface + color by `sigma_xx`.

**Planned Fig:** Fig5-11 stress contour（midplane clip optional）.

### P3 Fracture Observation contract（Phase 3）

| Artifact | Role |
|----------|------|
| `vtk/Crack_step_*.vtk` | **Broken-bond PolyData** only（BondID, BondType, BreakStep, BreakTime, Broken=1） |
| `curve/broken_ratio.csv` | Broken Ratio(t) |
| `monitor/layer3_observations.csv` | First break / cluster / prop direction |
| `events/bond_break.csv` | Event log（Phase-2 contract Frozen） |
| `curve/force_displacement.csv` | Fig. A P–u |

**Thesis figure closure（BR2_F）:**

| Figure | Content | Source |
|--------|---------|--------|
| Fig. A | Force–Displacement | `force_displacement.csv` |
| Fig. B | Broken Ratio | `broken_ratio.csv` |
| Fig. C | Crack VTK | `Crack_step_*.vtk` |
| Fig. D | First Break Timeline（optional） | `bond_break.csv` |

Completion label: **Layer3 Observation Complete**（not Fracture Validation PASS）.

Do **not** further optimize loading interfaces unless ADR016 is revised.

---

## 0. Stage split

| Stage | Produces | Does **not** claim |
|-------|----------|-------------------|
| **Elastic（当前）** | P–u, reaction balance, PF/FF continuity, bond census (broken=0), displacement VTK, near-band stress note | Peak strength, crack path, initiation |
| **Fracture（未来 BR2 Fracture / Mode I）** | Broken bonds, crack vs time, fracture energy, final pattern | — |

Elastic: `alive == total`, `broken == 0`.  
Fracture: `broken↑`, `alive↓` → paper plots **Broken Ratio**.

---

## 1. Eight observation classes

| # | Class | Elastic | Fracture |
|---|-------|:-------:|:--------:|
| 1 | Load–Displacement | YES | YES（含峰后） |
| 2 | Reaction balance | YES | YES |
| 3 | σxx field / center tension | A1 / VTK；共生圆心 DEM | YES |
| 4 | σyy field | A1 / VTK | YES |
| 5 | Crack initiation | N/A | YES |
| 6 | Crack path | N/A | YES |
| 7 | Bond PP/PF/FF census | YES（broken=0） | YES |
| 8 | Particle motion / opening | Displacement VTK | Velocity + opening |

Plus（recommended）: energy curves；symbiotic PF Active / transmission.

---

## 2. File map（Elastic）

| Observation | File | Notes |
|-------------|------|-------|
| Master history | `curve/history.csv` | Authoritative multi-column |
| Load–Displacement | `curve/force_displacement.csv` | Clean P–u for Fig |
| Bond census | `curve/bond_history.csv` | PP/PF/FF total/alive/broken |
| History twin | `curve/prototype_history.dat` | Compact DAT |
| Center stress probe | `monitor/CenterStress.csv` | Near-band；absolute Hondros not gate |
| Events header | `events/bond_break.csv` | Elastic: header only |
| Fields | `vtk/*_step_*.vtk` | Solid / Particle / Bond / … |
| Report | `report/BR2_Report.md` | Gates + export checklist |

---

## 3. Column contracts（new / key）

### 3.1 `force_displacement.csv`

```text
step,time,disp,load,reaction_top,reaction_bottom,residual
```

| Column | Meaning |
|--------|---------|
| `disp` | \|u_top\|+\|u_bot\|（板刚性位移幅） |
| `load` | P = 0.5·(\|R_top\|+\|R_bot\|) |
| `residual` | \|R_top−R_bot\|/max |

### 3.2 `bond_history.csv`

```text
step,time,
PP_total,PP_alive,PP_broken,
PF_total,PF_alive,PF_broken,
FF_total,FF_alive,FF_broken
```

| Column | Meaning |
|--------|---------|
| `*_total` | Bonds of that topology |
| `*_alive` | not `BOND_BROKEN`（含力 ACTIVE，以及 PP 拓扑 INACTIVE） |
| `*_broken` | `bond_active == BOND_BROKEN` |

Note: PP bonds are force-inactive by design（topology kept）；elastic still has `PP_alive == PP_total`, `PP_broken == 0`.

Derived for paper: `PF_broken_ratio = PF_broken / max(PF_total,1)`.

### 3.3 `history.csv`（existing — see README）

Includes `load,disp,reaction_*,residual,KE,SE,TotalEnergy,PF_force,FF_force,PF_active,…`.

---

## 4. Planned thesis figures

| Planned Figure | Source | Stage |
|---------------|--------|-------|
| Fig5-8 Load–Displacement | `force_displacement.csv` | Elastic / Fracture |
| Fig5-9 PF Active Ratio | `history.csv`（`PF_active`）or extract | Elastic / Fracture |
| Fig5-10 Bond Statistics | `bond_history.csv` | Elastic baseline；Fracture evolution |
| Fig5-11 Displacement Field | `vtk/Solid_step_*` / Particle | Elastic |
| Fig5-12 Stress Field | `vtk/Solid_*` + A1 `CenterStress` | A1 quantitative；BR2 qualitative |
| Fig5-13 Reaction Balance | `force_displacement.csv` top/bot | Elastic |
| Fig5-14 Final Crack Pattern | `vtk/Crack_step_*` broken-bond PolyData | **Fracture Phase 3** |
| Fig5-15 Broken Ratio | `curve/broken_ratio.csv` | **Fracture Phase 3** |
| Fig. A–D (BR2_F pack) | P–u / Broken Ratio / Crack / Timeline | ObservationSpec §0c P3 |

Figure numbers are **planned placeholders** for thesis Ch.5；renumber later without changing file contracts.

---

## 5. Paper validation layers（mapping）

| Thesis layer | Spec classes | Definition |
|--------------|--------------|------------|
| 整体响应 | 1, 2 | Layer1 residual / Layer2 balance |
| 物理行为 | 3–6 | A1 stress；Fracture for crack |
| 共生耦合 | 7, PF Active, transmission | Layer2 |
| 数值稳定 | Energy, residual, no NaN | Layer1 |

---

## 6. Out of Elastic Spec

* Peak load / Brazilian tensile strength fit  
* Crack initiation / path / post-peak  
* Fracture energy channel  
* Changing ADR015 / Acceptance gates  

---

## 7. One-sentence intent

> **ObservationSpec freezes the chain Program Output → CSV/VTK → Planned Thesis Figure for Brazilian symbiotic validation, without mixing elastic export with fracture claims.**
