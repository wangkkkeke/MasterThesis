# Prototype Postprocess Standard

**Version:** v1.0  
**Status:** **Accepted (Frozen)**  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/Prototype_Postprocess_Standard.md`

**Purpose:** Independent output architecture for Prototype.  
Shared by BR2, Mode I, Beam, and future benchmarks.  
**Not** a Mini MultiFracS field dump.

**Output channels（v1.0 frozen）:**

| Channel | Form | Role |
|---------|------|------|
| **CSV** | `curve/` + `monitor/` | Curves and probes（paper quantitative） |
| **DAT** | `curve/prototype_history.dat` | Compact master simulation history（optional companion to `history.csv`） |
| **VTK** | `vtk/*_step_NNNNNN.vtk` | Spatial fields / animation（paper figures） |
| **Event** | `events/` | Discrete break / contact / PF events（mechanism） |

Goals (three uses, different products):

| Goal | Primary product |
|------|-----------------|
| Debug | `debug/` logs |
| Verification | CSV + DAT + Event + Report |
| Publication | VTK sequences + CSV / monitor curves |

Division:

* Definition / Validation Plan = **what** to prove  
* This Standard = **how** evidence is exported  

Mechanical fields only in v1.0（no temperature / moisture / fluid / seepage / heat）.  
Later additions（e.g. stress tensor extras）→ **v1.1+** without breaking v1.0 case contracts.

---

## 1. Result layout（per case）

```text
Result/<CASE>/
│
├── curve/
│      history.csv                 ← Required (CSV)
│      prototype_history.dat       ← Optional (DAT; same columns as history, compact)
│      reaction.csv                ← Optional
│      energy.csv                  ← Optional
│      interface.csv               ← Optional
│
├── monitor/
│      COD.csv
│      CrackTip.csv
│      Gauge.csv
│
├── vtk/
│      Solid_step_000000.vtk
│      Particle_step_000000.vtk
│      Bond_step_000000.vtk
│      InterfaceBond_step_000000.vtk
│      Crack_step_000000.vtk
│      ...
│
├── events/
│      bond_break.csv
│      pf.csv
│      contact.csv
│
├── report/
│      <CASE>_Report.md
│
└── debug/
       contact.log
       mapping.log
       identity.log
```

Rules:

* Paper / verification data **never** mix with `debug/`.  
* All cases reuse the **same** directory meanings.  
* Format is **legacy `.vtk` only**（ParaView）. **No `.vtu` / XML requirement in v1.0.**  
* Object names are unified: **Solid / Particle / Bond / InterfaceBond / Crack**（not fem/particle aliases）.  
* If both `history.csv` and `prototype_history.dat` exist, **CSV is authoritative** for verification; DAT is a compact twin（same column order）.

---

## 2. Level 1 — History（CSV + DAT）

Answers: **How does the run behave as a whole?**

### 2.1 Files

| File | Status | Role |
|------|--------|------|
| `curve/history.csv` | **Required** | Master time series；authoritative for global curves |
| `curve/prototype_history.dat` | Optional | Compact DAT twin of `history`（same columns；space-separated） |
| `curve/reaction.csv` | Optional | Thin extract only if needed；must not disagree with `history` |
| `curve/energy.csv` | Optional | Same rule |
| `curve/interface.csv` | Optional | Same rule |

Prefer putting reaction / energy / PF / FF aggregates **inside `history.csv`**.  
Optional CSV extracts and DAT are convenience forms, not a second source of truth.

### 2.2 Minimum `history.csv` columns

```text
step
time
load
disp
reaction_top
reaction_bottom
residual
KE
SE
TotalEnergy
PF_force
FF_force
PF_active
bond_break
```

---

## 3. Monitor layer（v1.0）

Answers: **What do local probes / fracture monitors say?**  
Not the same as global history.

| File | Role |
|------|------|
| `monitor/COD.csv` | Crack opening vs time（Mode I V1/V2） |
| `monitor/CrackTip.csv` | Tip location / advance vs time |
| `monitor/Gauge.csv` | Gauge / monitor-point displacements |

Typical columns（adapt per case）:

```text
step, time, COD
step, time, tip_x, tip_y, tip_z, a
step, time, gauge_id, ux, uy, uz
```

Monitors are first-class for Mode I paper quantities（COD, tip, gauges）.

---

## 4. Level 2 — Field（`.vtk`）

Answers: **What is happening in space at this time?**  
VTK = publication / inspection interface, not a variable warehouse.

### 4.1 Naming（frozen）

```text
vtk/Solid_step_NNNNNN.vtk
vtk/Particle_step_NNNNNN.vtk
vtk/Bond_step_NNNNNN.vtk
vtk/InterfaceBond_step_NNNNNN.vtk
vtk/Crack_step_NNNNNN.vtk
```

Zero-padded step index for ParaView animation.  
Still frames: early load → initiation → growth → through-going.

### 4.2 Field kinds

Every exported quantity is one of:

| Kind | ParaView use |
|------|----------------|
| **Scalar** | Colour / contour |
| **Vector** | Glyph / arrow |
| **Category** | Discrete colour map |

### 4.3 Solid（continuum / FEM）

| Kind | Fields |
|------|--------|
| Vector | `U`, `V`, `A` |
| Scalar | Stress / Strain components when available（v1.0 optional；do not block Particle/Bond） |

### 4.4 Particle

| Kind | Fields |
|------|--------|
| Scalar | `Radius`, `BodyID`, `HostTet` |
| Vector | `Displacement`, `Velocity`, `Acceleration` |
| Category | `ParticleType`（Proxy / Free） |

### 4.5 Bond

| Kind | Fields |
|------|--------|
| Scalar | `Damage`, `Fn`, `Ft`, `BondForce` |
| Category | `BondType`（PP / PF / FF）, `BondState`（intact / softening / broken） |

Suggested legend: green intact → yellow softening → red broken.

### 4.6 InterfaceBond

| Kind | Fields |
|------|--------|
| Scalar | `Fn`, `Ft` |
| Category | `FailureMode`（intact / tension / shear / mixed）, `Broken` |
| Trace | `ProxyID`, `FreeID` |

### 4.7 Crack

| Kind | Fields |
|------|--------|
| Category | `FailureMode`（Tension / Shear / Mixed） |
| Scalar / meta | step / time of break |

Lean geometry of broken bonds only.

---

## 5. Level 3 — Events

Answers: **When / where / why did discrete events occur?**

| File | Role |
|------|------|
| `events/bond_break.csv` | Each break: step, time, bond id, Fn, Ft, mode, energy, type, position |
| `events/pf.csv` | PF active / broken / new（or PF-specific breaks） |
| `events/contact.csv` | Contact events if needed |

`bond_break.csv` must support **criterion traceability**（Mode I Definition）.

---

## 6. Sampling Policy（frozen defaults）

| Channel | Default cadence | Rule |
|---------|-----------------|------|
| CSV（`curve/` + `monitor/`）+ optional DAT | every **100** steps | Dense enough for curves；override in Case Configuration if needed |
| VTK | every **5000** steps | Sparse；for animation / stills；never every step on long runs |
| Event | **immediate**（on occurrence） | No sampling delay for breaks |

Case Configuration may tighten/loosen numbers **without** changing this Standard’s meanings.  
Do **not** write VTK every step on O(10⁶) runs.

---

## 7. Debug layer

```text
debug/
  contact.log
  mapping.log
  identity.log
```

Optional: `bond.txt`, `topology.txt`, `timing.txt`.  
Never required for paper figures；never gate PASS/FAIL by absence of pretty VTK.

---

## 8. Prototype-specific fields（prefer）

| Field | Why |
|-------|-----|
| `ParticleType`（Proxy / Free） | Symbiotic region |
| `BondType`（PP / PF / FF） | Core topology |
| `FailureMode` | Mechanism map |
| `BodyID` | Unified multi-body cases |
| `HostTet` | Mapping localization |

Out of v1.0 scope: Temperature, Moisture, Fluid, Seepage, Heat.  
Optional later（v1.1+）: `proxy_info`（shape function / mapping error / proxy force）.

---

## 9. Paper Figure Matrix

| Figure | Source |
|-------|--------|
| Force–Displacement | `curve/history.csv` |
| Reaction | `curve/history.csv`（or optional `reaction.csv` extract） |
| Energy | `curve/history.csv`（or optional `energy.csv`） |
| COD | `monitor/COD.csv` |
| Crack tip advance | `monitor/CrackTip.csv` |
| Gauge displacement | `monitor/Gauge.csv` |
| Displacement contour | `vtk/Solid_*.vtk`（`U`） |
| Proxy / Free map | `vtk/Particle_*.vtk`（`ParticleType`） |
| PP / PF / FF topology | `vtk/Bond_*.vtk`（`BondType`） |
| Bond intact / broken | `vtk/Bond_*.vtk`（`BondState`） |
| Tension / shear / mixed | `vtk/Crack_*.vtk` / InterfaceBond `FailureMode` |
| Force chains | Bond / InterfaceBond `Fn`/`Ft` |
| PF / FF evolution | `curve/history.csv`（or optional `interface.csv`） |
| Crack sequence | VTK animation（`*_step_*.vtk`） |
| Initiation timing / location | `events/bond_break.csv` + Report |

---

## 10. Relation to Mode I / BR2

| Document | Role |
|----------|------|
| `ModeI_Fracture_Definition.md` | Observables / gates |
| `ModeI_ValidationPlan.md` | Compare-to anchors（V1–V4） |
| **This Standard v1.0** | Export contract |

Driver order:

1. Required `history.csv` + monitors needed by the case  
2. Events with criterion trace  
3. VTK objects needed for planned figures  
4. Respect Sampling Policy  

First-round Mode I: **observables exist before chasing PASS**.

---

## 11. Versioning

| Version | Meaning |
|---------|---------|
| **v1.0** | This freeze：CSV + DAT + `.vtk` + Event；`monitor/`；Required `history`；Solid/Particle/Bond/InterfaceBond/Crack；Sampling Policy；Paper Figure Matrix |
| v1.1+ | Additive fields（e.g. richer stress/tensor）without invalidating v1.0 cases |

---

## 12. Out of scope（v1.0）

* Implementing writers in code（separate task）  
* Changing ADR014 / ADR015 / Generator / Identity / Interaction / Solver  
* `.vtu` / XML writers as a requirement  
* Copying MultiFracS multi-physics outputs  

---

## 13. One-sentence intent

> **Prototype Postprocess Standard v1.0 is a frozen CSV + DAT + monitor + legacy-VTK + Event contract for debug, verification, and publication of symbiotic FEM–DEM—mechanical and Prototype-specific fields only, with explicit sampling so long runs stay tractable.**
