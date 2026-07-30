# Mode I Validation Plan

**Status:** **Accepted (Frozen)**  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/ModeI_ValidationPlan.md`  
**Related Definition:** `docs/ModeI_Fracture_Definition.md`（Accepted Frozen）  
**Postprocess contract:** `docs/Prototype_Postprocess_Standard.md`（**v1.0 Accepted Frozen**）

**Division of labour:**

| Document | Answers |
|----------|---------|
| `ModeI_Fracture_Definition.md` | **What** to verify（objectives / observables） |
| `ModeI_ValidationPlan.md`（本文件） | **Against what** to compare（reference anchors） |
| `Prototype_Postprocess_Standard.md` | **How** evidence is exported（CSV / DAT / VTK / Event） |

This Plan does **not** change Definition gates.  
It does **not** prescribe Driver implementation details.

---

## 0. Positioning

Paper focus:

> Explicit dynamic FEM–DEM symbiotic coupling method and its verification.

Therefore:

* **Quantitative** checks use stages that admit analytical / FE reference solutions.  
* **Mechanism** checks use stages that best show symbiotic value（even without a closed-form solution）.

Refined strategy (selected):

> **A = elastic quantitative anchor + LEFM initiation as semi-quantitative anchor + C = propagation as mechanism / trend validation.**

Not a LEFM solver paper; not an XFEM paper. KI/G extraction is **optional**, not mandatory.

Evidence triangle for the paper:

```text
             Mode I Validation
                    │
    ┌───────────────┼───────────────┐
    │               │               │
Numerical      Visualization     Physics
(定量/半定量)      (定性过程)        (机制)
```

---

## 1. Four validation layers

| Layer | Content | Compare to | Nature |
|-------|---------|------------|--------|
| **V1** | Elastic response | Analytical / Abaqus | **Quantitative** |
| **V2** | Initiation | LEFM theory / Abaqus | **Semi-quantitative** |
| **V3** | Crack propagation | Literature / XFEM / FDEM | **Qualitative + trend** |
| **V4** | Symbiotic mechanism | Internal criterion consistency | **Mechanism** |

Natural paper arc: elastic → initiation → propagation → symbiotic mechanism.

---

## 2. Layer detail

### V1 — Elastic response（必须）

Primary quantitative anchors.

| Quantity | Compare to | Notes |
|----------|------------|--------|
| Force–Displacement | Abaqus and/or LEFM elastic branch | Relative error reportable |
| COD（Crack Opening Displacement） | LEFM / analytical opening | Strongly recommended for Mode I |

V1 must be obtainable **before** fracture dominates.  
Case Configuration later fixes geometry/load so that an elastic window exists.

---

### V2 — Initiation（建议）

Semi-quantitative; do **not** require KI error ≤ 2%.

| Quantity | Compare to | Notes |
|----------|------------|--------|
| Load at initiation（or COD at initiation） | LEFM / Abaqus onset | Prefer load or COD over KI |
| Initiation position | Expected pre-crack-tip vicinity | Observable + comparable in Report（Definition wording） |

Initiation sits between elastic quantitative and full fracture mechanism: LEFM can still inform onset.

---

### Optional — KI / G

| Quantity | Compare to | Status |
|----------|------------|--------|
| KI / G | LEFM | **Optional** |

Not mandatory: Prototype has no dedicated KI / J-integral post-process yet.  
May be upgraded later without reopening V1–V4 meanings.

---

### V3 — Crack propagation（定性 + 趋势）

Do **not** require path error percentages（DEM spacing / bond / packing sensitivity）.

| Quantity | Compare to | Notes |
|----------|------------|--------|
| Crack path | Literature / XFEM / FDEM | Trend / topology, not % error |
| Through-going vs arrested | Same family of references | Binary / qualitative |
| Follows pre-crack corridor | Expected vicinity | Report comparison |
| Artificial interface cracking | Internal / visual | Must be discussable as fail mode |

---

### V4 — Symbiotic mechanism（特色）

Internal evidence; no external closed-form required.

| Quantity | Compare to | Notes |
|----------|------------|--------|
| PF evolution | Internal history | Active count / force vs time |
| FF evolution | Internal history | Redistribution with damage |
| InterfaceBond failure map | Stated criterion | Normal / Shear / Mixed；events **traceable** to criterion |
| No silent break / no break without criterion | Definition Layer 2–3 | Mechanism, not spectacle |

---

## 3. Master comparison table

| Category | Quantity | Compare To |
|----------|----------|------------|
| Numerical | Force–Displacement | Abaqus / LEFM |
| Numerical | COD | LEFM |
| Numerical (Optional) | KI / G | LEFM |
| Fracture | Initiation Load（or COD） | LEFM / Abaqus |
| Fracture | Initiation Position | Expected vicinity（Report） |
| Fracture | Crack Path | Literature / XFEM / FDEM |
| Coupling | PF Evolution | Internal evidence |
| Coupling | FF Evolution | Internal evidence |
| Coupling | InterfaceBond Failure | Criterion consistency |
| Visualization | Crack Sequence | VTK |
| Visualization | Bond Break | VTK |
| Visualization | Displacement Field | VTK |

---

## 4. Mapping to Definition layers

| Definition | Validation Plan |
|------------|-----------------|
| Layer 1 Numerical Integrity | Enables V1–V3 credibility |
| Layer 2 Coupling Integrity | Feeds V4（PF/FF） |
| Layer 3 Fracture Behavior | Feeds V2–V3 observables；Report does the comparison |

Definition = observables.  
Plan = reference anchors.  
Report = observed vs expected / reference.

---

## 5. Out of Plan（for now）

* Mandatory KI / J-integral infrastructure  
* Path RMSE / angle error as hard PASS  
* Experimental peak-strength calibration  
* Multi-material / impact / adaptive FEM→DEM  

---

## 6. Driver implication（discipline only）

When Driver starts（separate step）:

1. First deliver **exportable evidence** for V1–V4 quantities（CSV / events / VTK）.  
2. Do **not** chase PASS by changing ADR015 / frozen modules.  
3. First-round success = observables exist；FAIL with complete evidence is still a valid first round.

---

## 7. One-sentence freeze intent

> **Mode I validation uses elastic F–u and COD as quantitative anchors, LEFM-informed initiation as semi-quantitative anchors, propagation as qualitative/trend checks, and PF/FF/InterfaceBond traces as symbiotic mechanism evidence—without requiring KI as mandatory.**
