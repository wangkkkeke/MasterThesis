# BR2 Fracture Definition — Brazilian Fracture Extension

**Status:** **Accepted (Frozen)** — Phase 1 Definition only  
**Date:** 2026-07-24  
**Path:** `Prototype/docs/BR2_Fracture_Definition.md`

**Related (read-only baselines):**

| Document | Role |
|----------|------|
| `BR2_Definition.md` | Elastic physical consistency（Frozen） |
| `BR2_Elastic_Acceptance.md` | Elastic PASS archive |
| `BR2_CasePackage.md` | Elastic reproduce path |
| `BR2_ObservationSpec.md` | Elastic / Fracture observation split |
| `ADR016_LoadingArchitecture.md` | Motion / Contact / Reaction / Plate VTK（v1.0 Frozen） |
| `ADR015` / ADR014 | Loading architecture / validation spine |
| `ModeI_Fracture_Definition.md` | Separate Mode I specimen class（not this case） |

Driver must implement this Definition; Definition does **not** chase the Driver.  
Definition specifies **what to verify**, not **what numeric peak / crack path must occur**.

---

## 0. Governing Principle

> **BR2 Fracture is an extension benchmark built upon the validated BR2 Elastic baseline. It inherits the Elastic loading architecture and acceptance criteria, while introducing fracture-specific observables and evaluation gates.**

Implications:

* Not a new independent Brazilian case geometry.
* Not a re-validation of elastic load transfer as the primary goal.
* Elastic Layer 1（and Elastic Layer 2 meaning）remain **in force** for the shared pre-fracture / integrity spine.
* Fracture adds **Layer 3** observables and gates only.

---

## 1. Purpose

> **Verify fracture behavior of the symbiotic Brazilian disc under the frozen ADR015/ADR016 displacement-controlled rigid-plate loading — not re-verify elastic transmission.**

| Stage | Focus |
|-------|--------|
| **BR2 Elastic** | Physical force transmission + reaction balance（PASS archived） |
| **BR2 Fracture（本定义）** | Bond break → crack observability → post-peak response |

BR2 Fracture is **not**:

* a re-open of ADR016 Motion / Contact / Reaction;
* a substitute for Mode I（different specimen class）;
* a strength-calibration benchmark that freezes peak load or crack angle numbers.

---

## 2. Relationship to BR2 Elastic

```text
ADR015 / ADR016 Loading Architecture（Frozen）
        │
        ▼
BR2 Elastic Physical Consistency（Accepted / Archived）
        │
        ▼
BR2 Fracture Extension（this Definition）
```

| Item | Rule |
|------|------|
| Geometry | Same class：`disk_br15.msh` Brazilian symbiotic disc |
| Loading | Same：ADR016 displacement-controlled rigid platen + penalty contact |
| Elastic gates | **Inherited**：Layer 1 numerical；Elastic Layer 2 meaning remains valid on the elastic / pre-break spine |
| New content | Fracture-specific observables + Layer 3 gates |
| Result root | Separate：`Result/BR2_F/`（do **not** overwrite `Result/BR2/` Elastic archive） |

```text
BR2 Fracture extends BR2 Elastic.
All Elastic Layer-1 gates remain in force.
Scope increases only by fracture observables.
```

---

## 3. Frozen Configuration

| Item | Frozen |
|------|--------|
| Geometry | Brazilian Disk — `gmsh/brazilian/disk_br15.msh` |
| Loading | ADR015 Rigid Plate + ADR016 Motion / Contact / Reaction / Plate display |
| Generator / Identity / Interaction / Solver | Frozen（same spirit as Elastic） |
| Time Mode | LAG（same as Elastic baseline） |
| Contact / Plate / Motion modules | **Do not modify** to “fix” Fracture |

Single variable relative to Elastic baseline:

> **Bond break capability is enabled； loading architecture and Elastic acceptance meaning do not change.**

Case-specific strength / break thresholds belong to a future **Case Configuration / Driver Phase** — not this Definition’s numeric PASS table.

---

## 4. Scope

### In Scope

* Enable bond break on the Elastic-validated configuration.
* Record and judge fracture-specific observables（§5–§6）.
* Keep Elastic Layer 1 gates meaningful through the run（no NaN / energy birth / residual collapse as the *only* story）.

### Out of Scope

* ADR016 reopen；new contact algorithms；Wall as default loader.
* Changing mesh / Generator / Solver to chase a prettier crack.
* Freezing numeric peak load, initiation coordinate, or crack angle as PASS criteria.
* Replacing or weakening Elastic Acceptance archive.
* Mode I specimen geometry（owned by `ModeI_Fracture_Definition.md`）.

---

## 5. Observables（Fracture-specific）

| Observable | Intent | Primary artifacts（Phase 3 layout） |
|------------|--------|-------------------------------------|
| **Broken Ratio** | Time evolution of broken / total（by PP/PF/FF as needed） | `curve/bond_history.csv` |
| **Bond Break Events** | Event log of breaks（id, time, topology, location if available） | `events/bond_break.csv` |
| **Crack VTK** | Spatial broken-bond / crack visualization | `vtk/Crack_step_*.vtk` |
| **Post-peak P–u** | Load–displacement through peak and soft / residual branch | `curve/force_displacement.csv` |
| **PF failure traceability** | PF bonds can leave alive set；failure is countable and mappable | `bond_history` + events + Crack VTK |

Supporting（inherited, not Fracture-only）:

* Reaction top/bottom / residual（ADR016 measurement definition）  
* Stress / probe / Solid VTK may be reused for narrative； they are **not** new Fracture gates  

Elastic stage claimed `broken ≡ 0`. Fracture stage **expects** `broken` to increase when break is active.

---

## 6. Acceptance Gates

### Layer 1 — Numerical（Inherited）

Inherited **unchanged in meaning** from BR2 Elastic / ADR014 Phase 3:

* Converged（or documented terminal condition）  
* Residual within Elastic spirit  
* Energy OK / No NaN / No energy birth  

> Elastic Layer 1 remains in force. Fracture does not waive numerical integrity.

### Layer 2 — Elastic Physical（Inherited integrity baseline）

> **Layer 2 is inherited as the physical integrity baseline.**  
> Its observables remain available during the **pre-fracture** stage,  
> but Layer 2 is **no longer the primary verification target** once fracture develops.

On the **pre-fracture / elastic spine**:

* Macroscopic reaction balance  
* Transmission continuity（PF/FF）  
* PF activity interpretable before wholesale interface failure  

After fracture develops:

* Layer 2 metrics may still be **logged** for diagnosis.  
* They are **not** required to stay at Elastic PASS levels（e.g. PF active ratio need **not** remain ~100% after interface failure）.  
* Interpreting post-crack PF collapse as a Layer 2 FAIL is **incorrect** for this benchmark.

Layer 2 is **not discarded** as meaning； it is **not re-proven** as the Fracture campaign’s primary deliverable.

### Layer 3 — Fracture（New）

PASS is based on **physical behavior + observation completeness**, not fixed strength numbers.

| Gate | Requirement（meaning） |
|------|------------------------|
| **Break activity** | When break is ON and load proceeds past elastic, `Broken Ratio` leaves the Elastic flatline（broken increases；alive decreases accordingly） |
| **Event completeness** | `bond_break.csv` records break events consistent with bond census（not header-only while broken＞0） |
| **Crack observability** | `Crack_step_*.vtk`（or equivalent broken map）shows spatially interpretable broken bonds over time |
| **Post-peak P–u recorded** | `force_displacement.csv` spans through peak into a post-peak branch（shape qualitative；no mandated P_peak value） |
| **PF failure traceable** | PF broken/alive evolution is recoverable from CSV + VTK（failure is not an invisible bookkeeping leak） |

**Layer 3 Non-goal:**

> **Layer 3 does not attempt to calibrate material strength.**  
> Material calibration belongs to dedicated benchmark cases.  
> Do **not** retune break parameters solely to force a target Broken Ratio curve.

**Explicitly not Layer 3 PASS criteria:**

* Peak load magnitude  
* Exact initiation location  
* Crack angle / Brazilian textbook path match  
* Tensile strength `2P/(πDt)` calibration  

Those may appear as **report notes / Planned Figs**, not as frozen numeric gates.

---

## 7. Expected Physical Narrative（Informative — not PASS）

This section is **non-normative**. It guides Driver / Report storytelling.  
Every step is an **observation target**, not a **Must** requirement.

```text
Elastic loading
        │  Observe: P–u rises; Broken Ratio ≈ Elastic flatline
        ▼
First bond break
        │  Observe: first event in bond_break.csv
        ▼
Broken Ratio grows
        │  Observe: broken↑ / alive↓ in bond_history
        ▼
Crack becomes observable
        │  Observe: Crack_step_*.vtk shows spatial broken bonds
        ▼
Post-peak response
        │  Observe: P–u softens past peak（shape not prescribed）
        ▼
Residual carrying capacity
           Observe: residual load branch recorded（value not prescribed）
```

| Step | Observe（not Must） |
|------|---------------------|
| Elastic loading | Transmission / reaction still interpretable before break |
| First bond break | Event log non-empty when break begins |
| Broken Ratio grows | Census leaves Elastic flatline |
| Crack observable | VTK / map readable in space |
| Post-peak P–u | Curve continues past peak |
| Residual capacity | Late-time load still present in CSV |

Do **not** promote any row above into a numeric Layer 3 gate.

---

## 8. Success Criterion

> **BR2 Fracture passes if the Elastic-inherited integrity spine remains meaningful, fracture observables are complete and mutually consistent, and Broken Ratio / events / Crack VTK / post-peak P–u demonstrate an interpretable fracture process under frozen ADR016 loading.**

Checklist form:

```text
BR2 Elastic baseline:          ARCHIVED PASS
ADR016 modules untouched:      YES
Result root:                   Result/BR2_F/ (separate from Result/BR2/)
Layer 1 Numerical:             PASS (inherited)
Layer 2 Elastic meaning:       RESPECTED on pre-fracture spine (not primary after crack)
Layer 3 Fracture observables:  PASS (completeness + behavior)
Numeric peak / angle gates:    NOT REQUIRED
Strength calibration:          NON-GOAL
```

---

## 9. Implementation Phases（Frozen Process）

```text
Phase 1  BR2_Fracture_Definition.md     ← Accepted (Frozen)  [THIS DOCUMENT]
        │
        ▼
Phase 2  Driver（Bond Break = ON；ADR016 unchanged）
        │
        ▼
Phase 3  Outputs & Report → Result/BR2_F/
           curve/ → events/ → vtk/ → report/ → debug/
```

Do **not** reverse this order.  
Do **not** start Phase 2 until Phase 1 is Accepted Frozen.

---

## 10. Planned Output Layout（Phase 3 — contract only）

Ordered by **reading / delivery importance**（not filesystem magic）:

```text
Result/BR2_F/
  curve/                   # primary histories
    force_displacement.csv
    bond_history.csv
    history.csv            (optional; Elastic-compatible columns OK)
  events/                  # break event log
    bond_break.csv
  vtk/                     # spatial evidence
    Crack_step_*.vtk
    Solid_step_*.vtk       (optional reuse)
    stress_step_*.vtk      (optional reuse)
    Plate_step_*.vtk       (ADR016 display-only)
  report/                  # verdict narrative
    BR2_F_Report.md
  monitor/                 (optional probes)
  debug/                   # last; console / diagnostics
    console.txt
```

Field dictionary for Fracture belongs to Phase 3 / README under `Result/BR2_F/` — not required to exist before Phase 2.

---

## 11. Distinction from Mode I

| | **BR2 Fracture** | **Mode I Fracture** |
|--|------------------|---------------------|
| Specimen | Brazilian symbiotic disc | Mode I pre-cracked class |
| Baseline | BR2 Elastic PASS | Separate Mode I docs |
| Primary narrative | Diametral compression → central crack band story | Mode I evolution consistency |
| This Definition | Owns Brazilian Fracture extension | Does not own |

Both inherit ADR015/ADR016 loading freeze； neither reopens loading to chase crack aesthetics.

> **The two benchmark families share infrastructure but not physical objectives.**

That shared stack + separated objectives is a core Prototype advantage：one loading / coupling spine, multiple physics verification targets.

---

## 12. One-Sentence Freeze

> **Under the validated BR2 Elastic baseline and frozen ADR016 displacement-controlled rigid-plate loading, BR2 Fracture extends acceptance by fracture observables (Broken Ratio, break events, Crack VTK, post-peak P–u, PF failure traceability) without waiving Elastic integrity or fixing peak-load / crack-angle numbers as PASS criteria.**

---

## Appendix A — Phase Status

| Phase | Content | Status |
|-------|---------|--------|
| 1 | Definition（this file） | **Accepted (Frozen)** |
| 2 | Observation Pipeline（`driver_br2_fracture.c` → `Result/BR2_F/`） | **PASS (Frozen)** — not Fracture Validation |
| 3 | Physical Crack Observation（VTK / Narrative / Layer3 / Figs） | **Layer3 Observation Complete** |

Phase 2 integrity gate of record: **`event_count == Δbroken`**（retain in Phase 3）.  
Do **not** reopen Phase-2 gates or CSV column contracts.


---

## Appendix B — Cross-links to Elastic Out-of-Scope

`BR2_Definition.md` §4 reserved crack path / peak load / strength / angle / post-peak for a future Fracture extension.  
**This document is that extension’s Definition.** Elastic Definition text remains Frozen； Fracture owns the former out-of-scope list as **observables**, not as numeric Elastic gates.
