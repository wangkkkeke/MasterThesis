# ADR016 — Prototype Loading Architecture (BR2 Elastic Baseline) v1.0

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted (Frozen)** — 2026-07-24  
**日期：** 2026-07-24  
**路径：** `Prototype/docs/ADR016_LoadingArchitecture.md`

```text
Status: Accepted (Frozen)

Tag:
  BR2 Elastic Loading Architecture v1.0 (Frozen)
  Scope: Prototype Framework（BR2 baseline; reusable by Mode I / UCS / …）

Purpose:
  Freeze the displacement-controlled rigid-platen loading stack
  used by BR2 Elastic and reusable by Fracture / Mode I / UCS.

Not:
  Fracture gates, Hondros probe implementation, or Irazu twin parameters.
```

---

## 1. Relation to ADR014 / ADR015

| ADR | Role |
|-----|------|
| **ADR015** | Default loading choice: Rigid Plate Contact（Wall = Reference Only） |
| **ADR014** | Validation evidence that Plate Contact works（BR1.5） |
| **ADR016** | **Implementation architecture** of that choice：Motion / Driver / Contact / Reaction / Plate VTK |

ADR015 answers *what* to use.  
ADR016 answers *how modules share duties* so loading is not re-debated per benchmark.

> ADR014 proves correctness.  
> ADR015 chooses the loading strategy.  
> **ADR016 freezes the software architecture implementing that strategy.**

---

## 2. Frozen module split

| Module | Duty | Status |
|--------|------|--------|
| **Motion**（`plate_motion`） | Generate platen displacement history `u(t)` | Independent |
| **Driver** | Set `face_y = face_y0 + u(t)`；orchestrate step | Single duty |
| **Contact**（`contact_plate`） | Penalty contact → forces | Does **not** own loading history |
| **Reaction** | Measure `reaction_top`, `reaction_bottom`；`load = 0.5*(|top|+|bottom|)` | Measured, not BC |
| **Plate VTK** | Display-only phys 4/5 mesh | Visualization only |
| **ObservationSpec** | BC wording + observation → figure map | Complete for Elastic |

```text
Motion u(t)
    │
    ▼
Driver  face_y(t)
    │
    ▼
Contact  Penalty → F
    │
    ▼
Reaction  Measured Load / residual
```

---

## 3. Decisions（why）

### 3.1 Displacement-controlled rigid platen

Quasi-static BR validation needs a **prescribed motion history** and **measured reaction**.  
Force-prescribed platen BC is not the default.

### 3.2 Motion independent of Contact

Contact must stay a reusable penalty kernel.  
Ramp / `v·t` / smooth / sin are **law swaps** in Motion, not Contact edits.

> **Changing the loading law shall not require changes to Contact.**

### 3.3 Reaction is measured, not a boundary condition

CSV `load` is derived from contact reactions.  
Never interpret `load` as a prescribed force BC.

### 3.4 Irazu constant-velocity platen is not the default implementation

Physically, `u(t)=v·t` is available as `PLATE_MOTION_VELOCITY`.  
Default remains **Ramp** for BR2 Elastic.  
Do **not** rewrite Contact to nodal velocity BCs “to match Irazu.”

### 3.5 Plate VTK is visualization only

Gmsh phys 4/5 are imported as **display mesh**; they do **not** enter FEM solve or symbiotic coupling.

---

## 4. Design Principles

```text
Single Responsibility

Motion generates displacement only.

Driver updates rigid body position only.

Contact computes interaction only.

Reaction measures response only.

Visualization never affects physics.
```

---

## 5. ParaView display convention（paper screenshots）

| Object | Style |
|--------|--------|
| Top / Bottom Plate | Neutral grey；**Wireframe** |
| Specimen Solid | **Surface**；color by σxx or displacement |
| Particles / Bonds | As needed；do not hide plates |

Keep this convention across thesis figures for visual consistency.

---

## 6. Freeze statement

```text
BR2 Elastic Loading Architecture v1.0
Status: Frozen (2026-07-24)

This ADR establishes the loading baseline reused by subsequent
benchmark cases unless superseded by a later ADR.

Do not further optimize Motion / Contact loading interfaces
unless a new ADR revises this document.

Next focus: Observation capability
  P1 Line Probe (probe_mid / probe_surface vs Hondros)
  P2 Stress contour VTK (σxx, σyy)
  P3 BR2 Fracture (Bond Break → Broken Ratio → Crack VTK)
```

---

## 7. Out of scope

* Changing penalty formulation to chase Hondros %  
* Making Wall the default  
* Fracture initiation gates（future BR2 Fracture Definition）  
* Mode I Phase-2 implementation  
* **Acceptance thresholds**（belong to Definition / ObservationSpec / Report, not this ADR）  

---

## 8. One-sentence intent

> **Loading is frozen infrastructure: Motion supplies u(t), Contact only penalizes gap, Reaction is measured, Plate VTK is display-only. Future development focuses on observation capability rather than loading implementation.**
