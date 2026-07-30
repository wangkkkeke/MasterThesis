# Mode I Fracture Definition — Fracture Evolution Consistency

**Status:** **Accepted (Frozen)**  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/ModeI_Fracture_Definition.md`  
**Validation Plan:** `docs/ModeI_ValidationPlan.md`（Accepted Frozen；compare-to anchors）  
**Postprocess:** `docs/Prototype_Postprocess_Standard.md`（v1.0 Accepted Frozen）

Driver must implement this Definition; Definition does **not** chase the Driver.  
Definition specifies **what to verify**, not **what numeric outcome must occur**.

---

## 1. Purpose

> **Extend verification from elastic physical consistency to fracture evolution consistency under the frozen ADR015 loading architecture.**

定位：

> 在 ADR015 默认 Rigid Plate Contact 加载架构下，验证 FEM–DEM 共生耦合对 Mode I 裂纹演化过程的描述能力。

This Definition specifies validation objectives rather than expected benchmark outcomes.

| Stage | Focus |
|-------|--------|
| **BR1 / BR1.5 / ADR014** | 加载路径与数值稳定 |
| **BR2 Elastic** | 物理传力连续性 |
| **Mode I fracture（本定义）** | 断裂演化能力 |

Mode I fracture is **not** a re-validation of Loading Architecture and **not** a re-run of BR2 Elastic gates as its primary goal.

Related:

- ADR015 = how to load（Architecture；Frozen）
- ADR014 = Rigid Plate Contact validated（Validation；Frozen）
- BR2 Elastic = physical transmission consistency（Accepted / Validated；Archived）

Verification spine:

```text
ADR015 Loading Architecture
        │
        ▼
ADR014 Loading Validation
        │
        ▼
BR2 Elastic Physical Consistency
        │
        ▼
Mode I Fracture Evolution Consistency
```

---

## 2. Frozen Configuration

| Item | Frozen |
|------|--------|
| Geometry class | Mode I pre-cracked specimen |
| Loading | ADR015 Rigid Plate Contact（default only；Wall = Reference Only） |
| Generator | Frozen |
| Identity | Frozen |
| Interaction | Frozen |
| Solver | Frozen |
| Contact / Plate / Load modules | **Do not modify** to “fix” Mode I fracture |

Also frozen / archived baseline:

- ADR015 Default Loading Architecture  
- ADR014 Contact Validation  
- BR2 Elastic Acceptance  

**Not in this Definition:** mesh size, particle spacing, crack length, material strength numbers, or other case-specific values. Those belong to **Case Configuration** when the Driver is implemented.

Single variable relative to the archived elastic baseline:

> **Verification target expands to fracture evolution； loading architecture and frozen modules do not change.**

---

## 3. Verification Target

### Layer 1 — Numerical Integrity

Inherited spirit from ADR014 / BR2 Layer 1:

* Convergence  
* Residual within tolerance  
* Energy OK  
* No NaN  

Layer 1 must remain meaningful through the elastic and fracture stages under observation. Exact numeric thresholds may be stated in Case Configuration / Report without changing gate *meaning*.

---

### Layer 2 — Coupling Integrity

验证断裂前与断裂过程中耦合通道仍物理可解释。

#### PF behavior

* PF initially exists  
* PF force evolves under loading  
* PF failure occurs according to the predefined InterfaceBond criterion  
* Failure events shall be traceable to the corresponding InterfaceBond criterion  

#### FF evolution

* FF force redistributes as damage progresses  
* Internal DEM force path evolves with damage  

Layer 2 does **not** require a prescribed peak PF magnitude or a fixed FF fraction.

---

### Layer 3 — Fracture Behavior

#### Crack initiation

* Initiation location shall be observable and reportable  
* For the benchmark configuration, the observed initiation shall be compared with the expected pre-crack-tip vicinity（comparison belongs to Report, not a prescribed answer in this Definition）  

#### Crack propagation

* Crack path is observable / reportable  
* Continuity of cracking across FEM / DEM regions is checkable（no requirement to prescribe a unique path a priori）  

#### InterfaceBond fracture

* Normal tensile criterion is exercised  
* Shear criterion is exercised where relevant  
* Bond break events are consistent with the stated criterion（no silent break / no break without criterion）  
* Failure events shall be traceable to the corresponding InterfaceBond criterion（e.g. σn > ft vs shear / Mohr–Coulomb）  

Layer 3 defines **observables and consistency checks**. It does **not** freeze:

* a mandatory crack path equation  
* a peak load value  
* a fracture angle  

Those may appear later as evidence, not as Definition mandates.

---

## 4. Out of Scope

This Definition does **not** cover:

* Exact fit to experimental peak strength  
* Parameter inverse identification  
* Multi-material specimens  
* Dynamic impact loading  
* FEM→DEM adaptive conversion  
* Re-opening ADR014 / ADR015 / Generator / Identity / Interaction / Solver  
* Replacing Rigid Plate with Wall for the default path  

BR2 Elastic remains archived; Mode I does not overturn BR2 Elastic Acceptance.

---

## 5. Success Criterion

> **Mode I passes when numerical integrity is maintained, interface transmission remains physically meaningful before failure, and fracture evolution follows the predefined InterfaceBond failure mechanism without artificial interface-induced cracking.**

In checklist form:

```text
Mode I Geometry Loaded:       YES  (pre-cracked Mode I specimen)
Mode I Benchmark Loaded:      YES  (this definition + driver Layer 1–3)
Layer 1 Numerical Integrity:  PASS
Layer 2 Coupling Integrity:   PASS
Layer 3 Fracture Behavior:    PASS
ADR015 modules untouched:     YES
Frozen modules untouched:     YES
```

---

## 6. Implementation Order（Frozen Process）

```text
ModeI_Fracture_Definition.md   ← Accepted (Frozen)
        │
        ▼
ModeI Driver                   ← next：first deliver observables, not chase PASS
        │
        ▼
Fracture Gates
        │
        ▼
ModeI Report
```

Do **not** reverse this order.

**Driver discipline (first round):** first answer whether Layer 1–3 observables can be generated (initiation event, PF break history with criterion trace, FF evolution, crack path). A FAIL on Layer 3 with complete evidence is still a successful first-round Driver.

---

## 7. One-Sentence Intent

> **Under frozen ADR015 Rigid Plate Contact and frozen Generator/Identity/Interaction/Solver, Mode I fracture validation checks whether symbiotic FEM–DEM coupling can describe Mode I crack evolution via InterfaceBond failure, without prescribing a unique path or peak load in the Definition.**
