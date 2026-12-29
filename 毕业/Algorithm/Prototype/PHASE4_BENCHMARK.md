# Phase-4 — Benchmark Validation

Core algorithm (Phase-1..3) is frozen. This phase is thesis Benchmark /
Calibration — not new solver features.

**Priority source of truth:** `ACCEPTANCE_ROADMAP.md`  
（验收重排后：旧 B1R/B2/B3 = Method Verification；验收主算例 = B4 Brazilian / B5 Rock Cutter。）

Foundation (Explicit FEM): see `PHASE0_EXPLICIT_FEM.md`.  
Visualization: see `VISUALIZATION_ARCHITECTURE.md` (V1 FROZEN).  
Benchmarks **B1R / B2 / B2plus / B3** already use `view_export` with flat
`Result/<Case>/{physical,mesh,hybrid,debug}` + Simulation-Step naming.

---

## Parameter freeze (after B2)

| Symbol | Value | Note |
|--------|-------|------|
| E | 60 GPa | continuum |
| ν | 0.20 | continuum |
| ρ | 2000 kg/m³ | |
| spacing | 0.005 m | DEM lattice |
| **kn** | **E × spacing** (= 3e8) | **FROZEN** |
| kn_scale | 1 | **FROZEN** |
| kt | 0 | deferred |
| Source | `Result/B2/log/calibration.txt` | |

All later Benchmarks must use this set unless Acceptance case documents a deliberate override.

---

## Route

### A. Method Verification（非验收终局）

| ID | Alias | Case | Mission | Status |
|----|-------|------|---------|--------|
| **B2** | MV-Tension | Uniaxial Tension | Calibration (kn → E) | **PASS / FROZEN** |
| **B2+** | MV-Tension+ | Uniaxial Profiles | Analytic `u/ε/σ` vs bar theory | **PASS** |
| **B1** | — | Cantilever (old) | Continuity (pre-cal) | superseded |
| **B1R** | MV-Cantilever | Cantilever Re-run | Continuity with B2 kn | **PASS / FROZEN** |
| **B3** | MV-Wave | Stress Wave | Interface wave transmission | **PASS / FROZEN** |
| **B3+** | MV-Wave+ | Wave Speed | `c=Δx/Δt` vs `√(E/ρ)` | low priority |

### B. Acceptance Benchmarks（附件主算例）

每个验收级算例默认三套：`B0` Pure DEM · `B1-Ref` Pure FEM · Symbiotic，再 Compare（尤其 vs DEM ≤20%）。  
**Naming:** `B1-Ref` ≠ 旧悬臂 `B1`/`B1R`。

| ID | Case | Mission | Status |
|----|------|---------|--------|
| **B0** | Pure DEM Reference | 对照底座 | with B4/B5 |
| **B1-Ref** | Pure FEM Reference | 对照底座 | with B4/B5 |
| **B4** | Brazilian | 岩石压溃；三模型对照；Acceptance B | **next / highest** |
| **B5** | Rock Cutter | 二维压入；设计：`B5_CUTTER_VERIFICATION_DESIGN.md` | **Formal BLOCKED / Exploratory ALLOWED**（`B5E_*`≠正式 PASS） |
| **B5-ModeI** | Mode I (deferred) | Prefcrack / SIF / path | post-acceptance |

**Active order:** F2 → **B4**（正式材料）∥ **B5-E**（探针，`B5E_*`）→ **B5 Formal**（`B5_*`）→ MxSim / Large deflection（A）。

---

## Claim discipline

| Case | Primary | Not primary |
|------|---------|-------------|
| B2 | `E_app≈E`, kn freeze | — |
| B2+ | Profiles `u(x)=Fx/(EA)`, `ε=F/(EA)`, `σ=F/A` | Element-local FEM stress recovery |
| B1R | Interface continuity (jump) | EB tip accuracy |
| B3 | A→B→C arrival; continuous FEM–DEM–FEM transmission; bond stable | Classic wave T/R or rod cp accuracy |
| B4 | Brazilian：强度/裂纹 + 三模型对照（vs DEM ≤20%） | 仅展示共生云图 |
| B5 | Rock Cutter Formal：`F_peak`/`F–δ`/破坏区 vs Pure DEM ≤20%（B4 后；`B5_*`） | Mode-I 后置；滚动/温度；**B5-E（`B5E_*`）不得当正式 PASS** |
| B3+ | Measured `c` from probe arrival | Window ratios as reflection coeff. |

B2+ evidence (`Result/B2plus/`):

| Metric | Value |
|--------|-------|
| tip ux vs FL/EA | 0.81% |
| u(x) max / rms | 4.15% / 2.51% |
| eps rms / sig rms | 4.78% / 4.78% |
| Method | plane-interp u; ε=du/dx (h=0.02); σ=Eε |

B3 wording (thesis):

> Primary: stress wave crosses the symbiotic FEM–DEM–FEM interface in A→B→C
> order without numerical discontinuity; InterfaceBond remain active; energy
> finite. Auxiliary: windowed |ux| ratios `T_win`/`R_win` are reported only as
> diagnostic displacement ratios (not classic impedance reflection coefficients).

---

*End Phase-4 control document*
