# Mode I Case Configuration

**Status:** Draft（Phase-1 Evidence）  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/ModeI_CaseConfiguration.md`  
**Definition:** `docs/ModeI_Fracture_Definition.md`（Accepted Frozen）  
**Validation Plan:** `docs/ModeI_ValidationPlan.md`（Accepted Frozen）  
**Postprocess:** `docs/Prototype_Postprocess_Standard.md`（v1.0 Accepted Frozen）

This file holds **case numbers**（geometry, sampling overrides, provisional strengths）.  
It does **not** change Definition gates or Validation Plan anchors.  
It does **not** prescribe PASS outcomes.

---

## 0. Driver discipline（Phase-1）

> **Observables First, Accuracy Second.**

| Round | Goal |
|-------|------|
| **Phase-1**（本配置） | Export all Definition / Plan / Postprocess observables |
| Phase-2 | Improve physical accuracy |
| Phase-3 | Publication-quality figures |

Phase-1 success = **evidence complete**, not Mode I PASS.

---

## 1. Geometry

| Item | Value |
|------|--------|
| Class | Mode I SEN plate（pre-cracked），ADR015 five-body pattern |
| Mesh | `gmsh/mode_i/mode_i_sen.msh` |
| Source | `gmsh/mode_i/mode_i_sen.geo` |
| W × H × t | 0.100 × 0.200 × 0.005 m |
| DEM band half-width | 0.0125 m（center strip） |
| Pre-crack length a | 0.040 m（from bottom along centerline） |
| Pre-crack method（Phase-1） | Bond deactivation along ligament（mesh has solid DEM strip; no geometric hole） |
| Plate gap / height | 1e−4 m / 0.010 m |

Physical Volume IDs（same ADR014/015 convention）:

| ID | Region |
|----|--------|
| 1 | RightFEM |
| 2 | DEMVoid |
| 3 | LeftFEM |
| 4 | LowerRigidPlate |
| 5 | UpperRigidPlate |

Loading: **ADR015 Rigid Plate Contact**（top/bottom tension opening the Mode I crack）.  
Generator / Identity / Interaction / Solver: **Frozen**.

---

## 2. Material / bond（provisional — not validation answers）

| Symbol | Provisional | Note |
|--------|-------------|------|
| E | 60 GPa | Same order as BR2 elastic |
| ν | 0.20 | |
| ρ | 2000 kg/m³ | |
| spacing | 0.005 m | |
| kn | E × spacing | |
| Ft | finite（Phase-1 enables break） | Not a calibrated strength |

Do **not** treat Ft as a paper result. Traceability of break events matters in Phase-1.

---

## 3. Time / sampling（Postprocess v1.0 defaults）

| Channel | Cadence |
|---------|---------|
| CSV / DAT / monitor | every 100 steps |
| VTK | every 5000 steps |
| Event | immediate |

Phase-1 may use a **short max_steps** smoke window to prove exporters; full-length runs are Phase-2+.

---

## 4. Required evidence checklist（Phase-1）

| Observable | Channel | Path |
|------------|---------|------|
| Force–Displacement | CSV | `Result/ModeI/curve/history.csv` |
| History DAT twin | DAT | `Result/ModeI/curve/prototype_history.dat` |
| COD | monitor | `Result/ModeI/monitor/COD.csv` |
| Crack tip | monitor | `Result/ModeI/monitor/CrackTip.csv` |
| Gauge | monitor | `Result/ModeI/monitor/Gauge.csv` |
| PF / FF | history columns | `PF_force`, `FF_force`, `PF_active` |
| Bond break | Event | `Result/ModeI/events/bond_break.csv` |
| FailureMode | Event + VTK | tension（v1: normal criterion） |
| Solid / Particle / Bond / InterfaceBond / Crack | VTK | `Result/ModeI/vtk/*_step_*.vtk` |
| Report | report | `Result/ModeI/report/ModeI_Phase1_Observables.md` |

Phase-1 Report answers: **were all rows above produced?**  
It does **not** claim V1–V4 PASS.

---

## 5. Out of this Case Configuration

* KI / G mandatory postprocess  
* Calibrated peak load  
* Changing ADR015 modules  
* Claiming Mode I PASS from Phase-1 smoke run  
