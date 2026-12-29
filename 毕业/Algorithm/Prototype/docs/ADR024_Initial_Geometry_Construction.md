# ADR024 — Initial Geometry Construction & Geometry/Particle Separation

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted — Frozen design**（2026-08-04；用户 Accept）  
**性质：** 连续域之后、身份初始化之前的 **Particle Origin / Model Builder** 层（非 Interaction 迁移后续；非 bug fix）  
**路径：** `Prototype/docs/ADR024_Initial_Geometry_Construction.md`  
**编号说明：** 编号按时间递增（在 ADR023 之后归档编号）；**逻辑依赖图见 §0，不按编号当序。**

---

## 0. Dependency placement (normative)

**Logical stack（职责序）：**

```text
ADR010  Continuous Domain
        │
        ▼
ADR024  Initial Geometry Construction   ← Sphere 从哪来（本 ADR）
        │   Geometry Extractor
        │   Sphere Generator
        │   Sphere Clip  (+ freeze)
        ▼
ADR011  Identity Initialization         ← Proxy/Free 如何定
        │
        ▼
ADR012  Interaction Policy
        │
        ▼
… Loading (ADR015/016) / Interaction (ADR017+) / Solver
```

**非逻辑顺序（仅时间/文档编号）：** ADR023 是 Interaction 验证门控；**不**构成 ADR024 的父依赖。

```text
Chronology only:  … → ADR022 → ADR023  |  ADR024 (separate model-builder track)
```

---

## Related

| Document | Role |
|----------|------|
| **ADR010** | Continuous domain — **parent logical dependency** |
| **ADR011** | Sphere identity — **child logical dependency**（Clip 冻结后才 classify） |
| ADR015 / ADR016 | Loading / Plate 语义；**本 ADR 不改 Contact 本构/算法** |
| ADR017–023 | Interaction 栈（并行线；本 ADR 不扩展其证据链） |
| ADR018 §7 | BC ≠ Boundary 物理定义 |
| L-001 | BC 重叠 / 重复球遗留 |
| `Geometry_Extractor_Interface.md` | 本 ADR 配套接口（几何侧不持有 Sphere 指标） |

---

## 1. Context

### 1.1 Problem

1. 连续体几何来自 Gmsh `.msh`，DEM 球由程序生成（合理）。  
2. 默认路径中 **Boundary Completion（BC）** 后处理增球，引入初始 overlap 与瞬态巨力风险。  
3. BC 历史目的是 **载荷入口 / FREE 外缘可达板**，不是配位、不是正规几何定义。  
4. 在 BC 上补丁会把 **加载修补** 与 **颗粒生成** 绑死，无法跨算例复用。

### 1.2 Non-goals

- 不修复或增强 `dem_boundary_completion` 作为默认路径。  
- 不删除 BC 源码（Diagnostics / Legacy 仅）。  
- 不修改 Prototype v1 Interaction 证据链（ADR022/023）。  
- 不把球体生成放入 Gmsh。  
- **不重定义接触力学（contact mechanics）**：板位置几何与 Contact 律 / penalty / 算法职责仍属 ADR015/016 等；本 ADR 只定 **几何来源与建模管线**。  
- 本 ADR 本身不完成代码落地（需执行令 + Verification）。

### 1.3 Separation principle

```text
GEOMETRY (continuous)              PARTICLE (discrete)
──────────────────────             ───────────────────
Gmsh / Mesh Reader                 Sphere Generator
Geometry Extractor                 Sphere Clip (DELETE only)
  → Geometry Context               Sphere set FREEZE
  → packing domain + plate faces   ADR011 Identity → Bond → …
```

**Geometry source of truth = mesh (+ physical groups).**  
**Particle source of truth = packing over extracted domain, then freeze.**

---

## 2. Decision

### 2.1 Model Builder pipeline (build-time)

```text
Read .msh / .inp
      │
      ▼
Geometry Extractor
  → Geometry Context
     (specimen AABB/shape, packing box, plate faces)
      │
      ▼
Sphere Generator
  (alternative packing schemes — plug-in)
      │
      ▼
Sphere Clip
  (point-in-geometry; DELETE only)
      │
      ▼
Sphere set IMMUTABLE / FROZEN
      │
      ▼
ADR011 Classification → Bond Build
      │
      ▼
Plate Placement from Geometry Context (0 initial geometric gap)
      │
      ▼
Solve
```

**Verification（非 Solver 段，不进时间步进内核）：**

```text
Build complete
      │
      ├── Particle Verification: overlap_pairs = 0, …
      └── Loading Acceptance Gate (when promoting a default physical case)
              Reaction / contact path / rising P–u as defined by verification plan
      │
      ▼
Optional: mark baseline “Default-physical ready”
```

### 2.2 Frozen rules

| Rule | Statement |
|------|-----------|
| **R1** | After Sphere Clip completes, **no new spheres** may be inserted (default pipeline). |
| **R2** | Loading-tool contact shall be established by **geometry placement** (plate faces, motion law), not by **adding particles**. |
| **R3** | **Forbidden** as default: Boundary Completion / ad-hoc rim spheres / load-path patches by packing. |
| **R4** | Initial **sphere–sphere overlap count = 0** is a hard gate on the **particle** side (`dist_ij ≥ R_i + R_j − ε`). |
| **R5** | **After Sphere Clip, sphere centers shall remain immutable** (frozen set). Plate faces may be chosen/adjusted from **Geometry Context**. Sphere centers shall not be moved, reprojected, or “chased” to contact. Replacing the set requires a **full regenerate** from Generator+Clip, not an in-place patch. |
| **R6** | Promoting a **default physical** case requires a written **Loading Acceptance** verification (Reaction significant, contact path without default BC). A geometry-only NoBC run without acceptance is **diagnostic**, not default. |
| **R7** | `dem_boundary_completion`: source retained; **Deprecated for default**; Diagnostics / Legacy only. |
| **R8** | Packing domain + Clip contract shall support **alternative packing schemes** via Generator plug-in only (e.g. SC, RSA, dense, hexagonal, …). This ADR does **not** mandate a future algorithm. |
| **R9** | **Sphere Clip shall only remove particles.** It shall never **move**, **project**, **insert**, or **resize** particles. (Not Boolean geometry ops; not contact projection.) |

### 2.3 Naming

| Term | Meaning |
|------|---------|
| **Geometry Extractor** | From mesh/physical groups: extract AABB, shape metadata, plate faces. Does **not** create CAD geometry. |
| **Geometry Context** | Immutable output record of the Extractor (domain + plates for one case run). |
| ~~Geometry Builder~~ | **Deprecated naming** in this ADR — avoided (suggests creating geometry). |

### 2.4 BC historical record

| Claim | Status |
|-------|--------|
| Contact / load-path enablement | Historical purpose — YES |
| Coordination number | NO |
| Canonical geometry construction | NO — not default |
| Compatible with arbitrary future packing by default BC | NO without redesign |

### 2.5 Plate policy (geometry placement)

- Initial **geometric gap = 0**.  
- **No preload penetration** at step 0.  
- Face from **Geometry Context**.  
- Does **not** redefine how `plate_contact_*` computes forces once faces exist.

### 2.6 Dual baseline & default entry (governance)

| Role | Result root | Makefile | Treatment |
|------|-------------|----------|-----------|
| **Baseline-G0** (geometry default) | `Result/BR2_G0*` | `br2` → `br2_g0_f` (+ `br2_g0`, `br2_g0_ab`) | ADR024 true source; new work |
| **Baseline-F** (historical) | `Result/BR2_F` (+ BC) | `br2_f` (LEGACY) | Frozen; **never overwrite** |
| Numeric identity G0↔F | — | — | **Not required** (onset/peak differ by design) |

```text
Capability inherits (solver / plate / bond-break gates).
Numbers do not inherit (BC rims vs no BC; mesh–Rd travel).

BC module: retained OFF by default; optional diagnostic only
            with its own output root — never re-become default patch.
```

**Default case level:** fracture observation (`br2_g0_f` → `Result/BR2_G0_F`).  
Loading smoke (`br2_g0`) and elastic A/B (`br2_g0_ab`) stay regression suite, not the daily alias.

---

## 3. Module ownership

| Module | Knows about | Does not know |
|--------|-------------|----------------|
| Mesh Reader | Nodes, tets, physical ids | Spheres |
| **Geometry Extractor** | Specimen/plate physical map → Geometry Context | Sphere positions, overlap, λ, bonds |
| **Sphere Generator** | Packing box + scheme params → candidate spheres | Contact forces; Proxy identity |
| **Sphere Clip** | Geometry Context + candidates → subset by **delete** | Moving balls into contact |
| ADR011 Classify | Host tet → Proxy/Free | Packing algorithm |
| Verification gates | Metrics after build / after sample solve | Core time step |

Particle hygiene metrics (`n_spheres`, `overlap_pairs`, `min_lambda`) belong to **Generator+Clip verification**, never Geometry Extractor reports.

---

## 4. Consequences

**Positive:** Geometry/Particle one-way flow; default overlap source removed; scheme-pluggable packing; multi-specimen meshes via physical map.

**Risks:** Loading path currently tied to BC history → requires separate Loading Acceptance, not re-enabled default BC.

**Deferred:** Dense packing algorithms beyond default SC; full mesh-volume clip schemes; deleting BC source files.

**Implemented (governance promote 2026-08-04):** Extractor+Clip; no-BC default path; Loading / Elastic A/B / Fracture on G0; Makefile default alias `br2` → Baseline-G0.

---

## 5. Implementation order (done / residual)

1. Geometry Extractor + Geometry Context — **done**  
2. Generator + Clip (SC; DELETE-only) — **done**  
3. Default path: no BC — **done**  
4. Plate 0 gap from Context — **done**  
5. Particle gate: overlap=0 — **done** (`BR2_G0`)  
6. Loading Acceptance — **PASS** (`BR2_G0`)  
7. Elastic A/B (no anomaly) — **PASS_NO_ANOMALY** (`BR2_G0_AB`)  
8. Fracture observation — **PASS** (`BR2_G0_F`)  
9. Dual-baseline promote — **done** (`br2` = G0_F; `br2_f` = LEGACY)

Residual (not promote blockers): denser schemes; arc platens; physical strength calibration.

---

## 6. Status

```text
ADR024          ACCEPTED — Frozen design (2026-08-04)
Logical parent  ADR010
Logical child   ADR011
Interface       Geometry_Extractor_Interface.md

Core hypothesis Boundary Completion is NOT required for load-path
                VERIFIED:
                  Loading  Result/BR2_G0     PASS
                  Elastic  Result/BR2_G0_AB  PASS_NO_ANOMALY
                  Fracture Result/BR2_G0_F   Phase2 PASS / Layer3 COMPLETE

Default geometry (promote locked 2026-08-04):
  Baseline-G0  = ADR024 path; daily entry `make br2` → br2_g0_f → Result/BR2_G0_F
  Baseline-F   = SC+BC history; entry `make br2_f` (LEGACY); Result/BR2_F never overwrite
  BC           = module retained, default OFF

NoBC diagnosis  CORRECTED (historical):
  Fail was plate vs mesh surface gap (~Rd − ymax),
  NOT “architecture requires BC”.
  Contact narrative: Plate → Geometry → FEM (primary) → PF → DEM

Reproduce suite (G0):
  make br2_g0     # Loading Acceptance
  make br2_g0_ab  # Elastic A/B window
  make br2_g0_f   # Fracture observation  (= make br2)
```


---

## 7. One-line record

> **After Continuous Domain, particles originate from Geometry Context + packing schemes + DELETE-only clip, then freeze before Identity; loading uses plate geometry, never default Boundary Completion; initial sphere overlap is forbidden; Baseline-G0 is the default geometry entry, Baseline-F remains historical only.**
