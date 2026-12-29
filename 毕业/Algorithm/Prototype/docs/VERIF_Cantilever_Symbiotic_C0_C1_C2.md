# Verification Note — Cantilever Symbiotic Chain (C0 / C1 / C2)

**Document type:** Verification (acceptance process)  
**Status:** **Baseline V1 (Overlay) closed loop** — research Q completed; **frozen**  
**Baseline identity:** **V1 Overlay** (`C0_VERIFIED`) — **not** Pre-partition V2  
**V2 phase:** see **`VERIF_Baseline_V2_Equivalent_Bridge.md`** (`Bridge_VERIFIED` / Equivalent Bridge Calibration)  
**Mesh policy (architecture):** **ADR026** — continuum Gmsh; V1 historical overlay vs V2 gap mesh  
**V1 freeze result:** e_tip ≈ **5.9%** vs pure (historical solid+overlay pack) under `C0_VERIFIED=YES`  
**Pipeline:** Geometry → Mask → Sphere → Clip → Proxy → Bond → VTK/Monitor  
**C2 scope (V1 pack):** **C2A Failure Mode** — not C2B

> **Do not** grade V2 gap runs against this document’s e_tip freeze or overwrite `C0_VERIFIED` with Bridge outcomes.

---

## Purpose (not classical beam theory alone)

Under pre-partition FEM–DEM symbiotic coupling, the cantilever verifies:

> **Motion, force, and energy transfer continuity through**  
> **FEM → Interface → DEM → Interface → FEM**

Euler–Bernoulli (EB) and pure FEM tip values are **rulers**, not the sole mission.

---

## Two layers — do not conflate

| Layer | Meaning | Current (Prototype v1 freeze) |
|-------|---------|-------------------------------|
| **Pipeline / Framework** | Driver + geometry + coupling chain *can run* | C0-L0 **PASS** |
| **Physical Verification** | Elastic / field credibility under frozen calib params | C0-L1 **PASS**; **C0_VERIFIED=YES** (e_tip≈5.9% vs Pure FEM) |
| **Failure Mode (C2A)** | Crack initiates where designed (DEM FF first) | **PASS** (broken 0→4 FF; first=FF; PF=0) |

`c0_package=PASS` (legacy name) ≡ **C0-L0 only**.  
Physical claims require **C0_VERIFIED** + C1/Calib narrative (see Freeze Summary).  
Do **not** rewrite C2A as “fracture is correct / matches experiment”.

---

## Verification ladder

| Stage | Role | Bond break |
|-------|------|:----------:|
| **F1** | Pure FEM cantilever (foundation) | no |
| **C0-L0** | Framework / pipeline for symbiotic cantilever | no |
| **C0-L1** | Elastic physical verification → may claim **C0_VERIFIED** | no |
| **C1** | Field continuity (start: \(u(x)\); then rotation / curvature) | no |
| **C2A** | **Failure Mode Verification** (first break + FF/PF mode) | yes |
| **C2B** | Fracture Evolution (optional later: F–D, path length, energy) | yes |
| **BR2** | Brazilian (contact + indirect tension) | optional |

Responsibilities:

- **F1** — FEM solve itself  
- **C0-L0** — architecture can express cantilever symbiotic case  
- **C0-L1** — no pathological compliance / force path failure in elasticity  
- **C1** — along-beam field continuous (not stress-first)  
- **C2A** — crack initiates in pre-partition **DEM Fracture Zone (FF)**; avoid **Interface Debonding (PF first)**  
- **C2B** — not claimed by Prototype v1 pack  
- **BR2** — complex contact  

---

## C0-L0 — Framework (Pipeline)

**Prove:** Prototype has cantilever symbiotic *capability*.

| Item | Check |
|------|--------|
| Geometry Mask | beam AABB box-strip |
| Strip Clip | DEM+INTERFACE keep; FAR empty |
| Proxy / Free | both > 0 |
| PF / FF bonds | PF > 0 (interface chain exists) |
| VTK | Particle/Bond timeline files |
| Driver | independent `make c0` product |
| Stable run | no NaN; energy finite; tip sign coherent |

**Gate name:** `c0_L0` (alias `c0_package` legacy)  
**Status freeze:** **PASS** (see `Result/C0_Cantilever_Strip/`)

Does **not** require reaction balance, tip table, or stiffness claim.

---

## C0-L1 — Elastic Verification (physical)

**Two claim levels (must not be conflated):**

| Level | Meaning |
|-------|---------|
| **Prototype / project gate** | Soft pack PASS → may mark `c0_L1` / `C0_VERIFIED` for development milestones |
| **Thesis / paper wording** | Must **not** overclaim stiffness match; see **Thesis language freeze** below |

**Primary physical reference:** same-mesh **Pure FEM**  
**Secondary / trend only:** Euler–Bernoulli (linear).  
EB vs Pure FEM can differ by tens of× on this L/H tet setup — that is **not** a symbiotic error; **do not** use EB as accuracy acceptance.

Required comparison table (example columns):

| Method | tip | Role |
|--------|----:|------|
| Pure FEM (same mesh) | … | **Primary reference** |
| Symbiotic C0 | … | case under test |
| Relative error vs Pure FEM | … | primary metric |
| Euler Beam (linear) | … | **Secondary trend info only** |
| Relative error vs EB | … | INFO (locking / applicability) |

Additional L1 items:

| Object | Indicator |
|--------|-----------|
| Free residual / \|F\| | QS staticity (primary force residual metric) |
| Fixed-end `react_err` | INFO/diagnostic only (slender tet often large — F26) |
| Energy curve | KE, SE vs time; QS-ish after ramp |
| PF force | PF \|fn\| order present and finite |
| Interface jump | FREE–PROXY mean \(u\) jump small vs tip scale |

**Gate name:** `c0_L1`  
**Claim `C0_VERIFIED`:** only if `c0_L0`∧`c0_L1` PASS **as Prototype milestone**  

Soft tolerances (driver defaults; **not** frozen ≤1% vs EB):

| Check | Soft default | Role |
|-------|--------------|------|
| free residual / \|F\| (pure + symbiotic) | ≤ 0.20 | primary staticity |
| \|tip_sym − tip_pure\| / \|tip_pure\| | ≤ 0.35 | Prototype soft gate (post-calib e≈6% ≪ 35%) |
| KE/SE after settle | ≤ 0.05 | energy QS |
| iface jump / \|tip\| | ≤ 0.10 | kinematics continuity |
| fixed-end `react_err` | ≤ 0.15 | **INFO only** |

**Recorded packs:**

| Pack | e_tip (vs Pure FEM) | Note |
|------|--------------------:|------|
| Pre-calib baseline (`BAND_HALF=0.025`) | ≈ **0.33** | method history; GLOBAL_STIFFNESS in C1 |
| **Prototype v1 freeze** (`BAND_HALF=0.0125`, kn=1) | ≈ **0.059** | design & accept targets met |

Products: `report/tip_comparison.csv`, `curve/pure_fem_tip_history.csv`,  
`curve/energy_symbiotic.csv`, `curve/tip_history.csv`.

---

## Thesis language freeze (C0-L1)

**Allowed — architecture (pre- and post-calib):**

- Pipeline stable; Pure FEM and symbiotic complete the same cantilever case.  
- No divergence, energy blow-up, or wholesale interface failure in the elastic pack.  
- Symbiotic framework **can transfer bending load** with coherent deformation mode **without architecture change**.  

**Allowed — after Prototype v1 freeze (with scope):**

- Under frozen **DEM Fracture Zone Width** + kn=1, e_tip ≈ **6%** vs same-mesh Pure FEM; uniform mild residual (C1).  
- **Identify–calibrate–revalidate** evidence that zone width is dominant (kn not sole cause in this pack).  

**Method-section only (pre-calib):**

- Default zone gave **~33%** global stiffness bias → motivates calibration, not a failure of architecture.

**Forbidden (pre-calib dishonest claims / absolute overclaim):**

- Treating pre-calib ~33% gap as “matches Pure FEM”  
- Claiming “界面刚度无损失 / 零附加柔度” as general architecture theorem  
- Treating **EB tip** as acceptance criterion (EB still secondary only)  
- Claiming kn is the unique stiffness cause without screen evidence  

**After Prototype v1 freeze (allowed with scope):**

> 在不修改共生架构的前提下，通过 **DEM 断裂区宽度标定**，可将整体弯曲响应校准到与同网格 Pure FEM 接近（本 Prototype：e_tip≈6%）；C1 显示误差为沿梁相对均匀的小偏差，而非界面主导的局部异常。

**Recommended paragraph — pre-calib method history (Chinese):**

> 标定前：共生模型能够正确传递弯曲载荷，并获得合理变形模式；在默认条带宽度下自由端相对 Pure FEM 约 33% 偏刚，C1 诊断为整体刚度偏差而非界面位移跳。

**Recommended paragraph — post-freeze (Chinese):**

> 标定后（DEM Fracture Zone Width 主导）：在架构不变条件下，整体刚度由断裂区几何参数主导控制；采用 Prototype v1 冻结参数后，tip 与中线误差降至约 6% 量级且近似均匀，具备进入 C2 断裂验证的条件。

---

## C1 — Field Continuity + error source (priority)

C0-L1 baseline (pre-calib) asked:

> **Where does the ~33% tip error come from?**

C1 after freeze revalidation should instead show:

> **Is residual error still global/uniform, or a new local defect after zone-width calibration?**

Order of analysis:

1. **Centerline \(u(x)\)** — Pure FEM vs symbiotic  
2. **Interface jump** — localized vs smooth  
3. **DEM strip bulk** — zone deformation  
4. **PF force** — InterfaceBond share  
5. Rotation / curvature; stress last  

**Post-freeze C1 pack (current):** tip_rel≈max_cline_rel≈0.059; rms_far≈0.041, rms_strip≈0.038 → hypothesis **MIXED_or_MILD** (global bias largely removed relative to pre-calib GLOBAL_STIFFNESS).

C2 fracture deferred until C0/C1 revalidation closed — **now closed under Prototype v1 freeze**.

---

## C2 — Failure Mode Verification (C2A) vs Fracture Evolution (C2B)

### Scope split (do not conflate)

| Level | Name | Proves | Status |
|-------|------|--------|--------|
| **C2A** | **Failure Mode Verification** | First break location/type; FF vs PF; crack VTK on | **PASS** (current pack) |
| **C2B** | Fracture Evolution / Mechanics | Path, peak load, G, speed vs experiment | **Not claimed** (future) |

**C2A allowed claim (aligned with data):**

> Prototype 已能在预分区 DEM 条带内稳定触发 **FF 断裂**，并避免界面 **PF 首先失效**（Interface Debonding is not the observed initiation mode under design Ft policy）。

**C2A data pack (`Result/C2_Cantilever_Strip_F/`):**

| Observables | Recorded |
|-------------|----------|
| broken | 0 → 4 |
| first break | FF (type 0) @ step 11011 |
| FF / PF / PP broken | 4 / 0 / 0 |
| Crack VTK timeline | PASS |
| C2 package / Phase2 / Layer3 | PASS / PASS / COMPLETE |

**C2A target mode (design):**

```text
Target Failure Mode
  → DEM Fracture Zone (FF first)
Not target initiation
  → Interface Debonding (PF first)
```

**Forbidden (unless C2B + external refs added later):**

- “断裂正确 / 裂纹物理一致 / 与实验一致”  
- crack speed, path vs lab, peak load accuracy, energy release rate  
- treating `FT_FF` as calibrated material strength (it is **pipeline-enable**)

### Implementation notes

**Driver:** `make c2` → `Result/C2_Cantilever_Strip_F/`  
**Geometry:** Prototype v1 freeze (`BAND_HALF=0.0125`, kn_scale=1.0)  
**Ft policy:** FF breakable; PF/PP strong  
**Gates (auto):** broken↑; event_count=Δbroken; no NaN; crack VTK; FF_broken>0  
**Target-mode gate:** first_break type = FF; pf_broken = 0  

### C2B backlog (optional extension)

- Load–displacement through damage  
- Broken-bond evolution curves  
- Crack length measure  
- Energy / dissipation  
→ then “Fracture Mechanics Validation” language may be considered  

---

## Prototype v1 full chain (paper table)

| 阶段 | 证明内容 | 状态 |
|------|----------|------|
| Case01 | Proxy Mapping | PASS |
| Case02 | Interface Transmission | PASS |
| Case03 | Global Embedding | PASS |
| BR2 | Contact / Observation | PASS |
| C0 | Elastic Response | PASS |
| C1 | Field Continuity & Diagnosis | PASS |
| Calibration | Parameter Identification (DEM zone width) | PASS |
| C0/C1 Revalidation | Post-calib agreement (~6% tip) | PASS |
| **C2A** | **Failure Mode Verification** (FF first, PF intact) | **PASS** |
| C2B | Fracture Evolution / Mechanics | OPEN |

### Thesis through-line (recommended Chinese)

> Prototype v1 已完成从弹性响应、场连续性、参数标定到**断裂模式验证（C2A）**的全流程验证。验证结果表明，在保持共生架构不变的前提下，通过预分区 DEM 条带参数标定，可获得与 Pure FEM 接近的弹性响应，并实现预期的 DEM 条带内 **FF 首断**模式（避免 PF 首失），为后续巴西劈裂及更复杂断裂算例提供了统一的验证框架。本阶段 **C2 不构成断裂力学量的完整验证**（扩展见 C2B）。

---

## Driver / product layout

| Target | Result dir |
|--------|------------|
| `make c0` | `Result/C0_Cantilever_Strip/` |
| C0-L1 / revalidation | same; `C0_VERIFIED` |
| `make c1` | `Result/C1_Cantilever_Field/` |
| `make calib_c0` | `Result/Calib_C0/` |
| `make c2` | `Result/C2_Cantilever_Strip_F/` (C2A pack) |

---

## Milestone freeze

| Stage | Status | Evaluation |
|-------|--------|------------|
| C0-L0 Pipeline | **PASS** | Done |
| C0-L1 Elastic (Prototype gate) | **PASS** | Post-calib e_tip≈**5.9%** vs Pure FEM; **C0_VERIFIED=YES** |
| DEM Fracture Zone Width calibration | **PASS** | Dominant over kn; see Calib_C0 + Freeze Summary |
| Thesis stiffness claim “architecture fixed → calib → agreement” | **Supported (Prototype)** | Do **not** claim zero error / permanent optimal BAND |
| C1 Field continuity | **PASS** | After freeze: rms_far≈rms_strip≈0.04; MIXED_or_MILD |
| **C2A Failure Mode** | **PASS** | FF 0→4, first=FF, PF=0; not C2B mechanics |
| C2B Evolution | **OPEN** | Optional later |

Re-run: `make c0` / `make c1` / `make c2` → corresponding `Result/` dirs.  
Calibration: `make calib_c0` → `Result/Calib_C0/`.

| Target types | e_tip |
|--------------|------:|
| Design Target | ≤ 10% |
| Prototype Acceptance | ≤ 15% |
| **Achieved (freeze)** | **≈ 5.9%** |

---

## Freeze Summary (Prototype v1)

**Scope:** **Freeze for Prototype Verification** — not a permanent claim for all particle scales / meshes.

| Item | Freeze value / state |
|------|----------------------|
| Geometry Pipeline | Freeze |
| Proxy / PF | Freeze |
| **DEM Fracture Zone half-width** (`BAND_HALF`) | **0.0125** |
| InterfaceBond kn scale | **1.0** (non-dominant under current screen) |
| C0 | PASS · `C0_VERIFIED=YES` |
| C1 | PASS · diagnostic hypothesis **MIXED_or_MILD** |
| **C2A Failure Mode** | **PASS** (FF first; PF peel avoided under design Ft) |
| Coupling architecture | **Unchanged** throughout calibration |

### Closed loop (paper narrative)

```text
Architecture (frozen)
        │
        ▼
Verification (C0-L0 / C0-L1 baseline)
        │
        ▼
Diagnosis (C1) → Identification (Screen: zone width ≫ kn)
        │
        ▼
Calibration (zone-width fine) → Revalidation (C0/C1)
        │
        ▼
Physical Agreement (Prototype)
        │
        ▼
C2A Failure Mode Verification  →  (optional) C2B / BR2 physics
```

### Chinese freeze paragraph (recommended)

> 基于 Pure FEM 悬臂梁响应，对预分区 **DEM 断裂区宽度（DEM Fracture Zone Width）** 进行了参数标定。Screen 表明：断裂区宽度是影响整体弯曲刚度的主导因素，而 InterfaceBond 法向刚度 `kn` 在当前配置下并非主导因素。采用 `BAND_HALF=0.0125`、`kn=1.0`（Prototype v1）后，共生模型自由端位移相对同网格 Pure FEM 的误差由约 33% 降至约 **6%**；C1 中线相对误差沿梁近似均匀（rms_far≈rms_strip），无明显界面位移跳或局部刚度异常。该结果是在**不修改 FEM–DEM 共生架构**的前提下取得的。在相同冻结几何下，C2A 表明可在 DEM 区触发 **FF 首断**且 **PF 未先失效**。以上参数冻结为 **Prototype 验证用配置**；若更换颗粒尺度或网格，断裂区宽度可能需要重新标定。

### Thesis-safe wording

| Prefer | Avoid |
|--------|--------|
| DEM Fracture Zone Width Calibration | “调 BAND” as physics claim |
| diagnose → identify → calibrate → revalidate | “改一处宏就结束” 无实验设计 |
| e_tip reduced under frozen architecture | kn 先验唯一主因 / “永远最优” |
| unified mild residual after calib | “界面无损失、完全一致” |
| **C2A Failure Mode** (FF first) | “断裂正确 / 断裂力学验证完成” |
| Ft pipeline-enable | Ft = 材料本征强度标定完成 |

**Historical baseline (pre-calib, for method section only):** tip e≈33%、C1 **GLOBAL_STIFFNESS**、rms_far≈rms_strip≈0.49 — replaced by post-freeze pack in `Result/C0_*` / `C1_*`.

---

## Relation to ADR025 / BR2

- Does **not** rewrite ADR025 frozen architecture text.  
- Reuses BR2 geometry–proxy–bond pipeline API.  
- Brazilian contact morphology remains independent freeze.  
- F1 remains the pure-FEM foundation gate.  
- C2A uses Prototype v1 cantilever freeze as default DEM zone / kn.  
- Further Brazilian Mode-I / experiment quantitative compare is **beyond C2A**.  
