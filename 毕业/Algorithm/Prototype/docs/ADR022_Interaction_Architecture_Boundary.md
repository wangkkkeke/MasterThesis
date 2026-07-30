# ADR022 — Interaction Architecture Boundary (Evidence Baseline)

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted — Evidence Baseline**（2026-07-30）  
**性质：** 证据归纳 ADR — **非**实现 ADR、**非**迁移授权  
**日期：** 2026-07-30  
**路径：** `Prototype/docs/ADR022_Interaction_Architecture_Boundary.md`

```text
Status:     Accepted (Evidence Baseline only)
Version:    v1.0
Supersedes: None (consolidates Phase 2A + C1 + C2 + C3 evidence)
Implements: Nothing — Migration NOT STARTED; Kernel NOT CLAIMED

Purpose:
  Freeze the Prototype interaction architecture boundary established by
  the Phase 2A → C1 → C2 → C3 evidence chain.

Not:
  Bond migration plan, Result schema extension, Kernel API design,
  Contact/Bond code refactor, or H3-B full proof.
```

**Related evidence documents:**

| ID | Document | Status |
|----|----------|--------|
| Phase 2A | `Phase2A_Contact_Reorganization_Evidence.md` | CLOSED |
| C1 | `C1_Boundary_Capability_Evidence.md` | CLOSED |
| C2 | `C2_Mechanical_Endpoint_Evidence.md` | CLOSED — marginal |
| C3 Plan | `C3_Bond_Result_Research_Plan.md` | CLOSED |
| C3-A | `C3_A_Result_Expressiveness_Audit.md` | COMPLETE |
| C3-C | `C3_C_History_State_Compatibility_Audit.md` | COMPLETE |
| C3-B | `C3_B_Temporary_Result_Transmission_Audit.md` | COMPLETE |

**Related ADRs (design layer — unchanged by this evidence ADR):**

- ADR017 Interaction Architecture (Proposed)
- ADR020 Interaction Result Data Design (Proposed)
- ADR021 Interaction Assembly Design (Proposed)

> ADR022 does **not** promote ADR017–021 to Accepted. It records **what Prototype evidence has proven** about architecture **boundaries** since those ADRs were written.

---

## 1. Context

### 1.1 Evidence chain completed (2026-07-30)

```text
Phase 2A   Contact lifecycle separation          CLOSED
C1 v1      Boundary Capability                   CLOSED
C2 v1      Mechanical Endpoint                   CLOSED — marginal
C3 v1      Bond Result Classification            CLOSED — Case 2
```

```text
Migration:              NOT STARTED
Kernel claim:           NOT CLAIMED
ADR Consolidation:      THIS DOCUMENT (complete)
Implementation freeze:  CONTINUES
```

### 1.2 Problem this ADR closes

After C1–C3, the open question is no longer “how do we wire Bond into Result?” but:

> **Which parts of Interaction belong to a shared force-exchange layer, and which belong to interaction-specific persistent state?**

This ADR freezes the **evidence-backed answer** without authorizing implementation.

---

## 2. Decision

### Decision — Layered interaction architecture (evidence baseline)

> **Prototype evidence supports a layered interaction architecture in which transient mechanical exchange is represented by a shared force record (`InteractionForceRecord` / `InteractionResult` v1), while topology-dependent history and irreversible state transitions remain in specialized persistent state models (notably `BondState` for Bond).**

**C3 classification (frozen):** **Case 2 — Shared Result + Separate Bond State**

### Decision boundary

**Included in this baseline (evidence-supported concepts):**

| Item | Evidence |
|------|----------|
| `InteractionForceRecord` as shared instantaneous exchange | C3-A; ADR020 schema role |
| `InteractionResult` → `interaction_assembly_apply` channel | Phase 2A; C3-B |
| Endpoint identity + force transmission audit path | C2 M1/M2; C3-B |
| Contact lifecycle: Facts / Law / Adapter / Emit | Phase 2A |
| Geometry capability ≠ Discovery eligibility | C1 |
| Bond dual-record emit under frozen Assembly (`entity_b` deposit) | C3-B |
| Independent `BondState` for topology / history / break | C3-C |

**Excluded (not authorized by this ADR):**

| Item | Status |
|------|--------|
| Bond migration to permanent Result emit | NOT STARTED |
| `InteractionResult` schema extension | NOT AUTHORIZED |
| Unified Interaction Kernel implementation | NOT CLAIMED |
| Contact / Bond full unification | REJECTED by C3 |
| Proxy replaces FEM boundary endpoint | REJECTED by C2 M3 |
| Boundary auto-fix (Builder / Completion / Discovery policy) | OUT OF C1/C2/C3 scope |

---

## 3. Architecture — Frozen boundary diagram

### 3.1 Two-layer model

```text
                 Interaction Architecture (Evidence Baseline)
                           |
          +----------------+----------------+
          |                                 |
          v                                 v
   Force Exchange Layer              Persistent State Layer
          |                                 |
          v                                 v
 InteractionForceRecord                  BondState
 (InteractionResult v1)                  (Bond SoA + events)
          |                                 |
          v                                 v
 Assembly / Mapping                 Topology / History / Event
          |
          v
 FEM / DEM force response
```

### 3.2 Interaction families (evidence placement)

```text
                    Interaction Concept
                           |
        +------------------+------------------+
        |                  |                  |
     Contact             Proxy              Bond
        |                  |                  |
   transient           endpoint           BondState
   discovery           + mapping          (persistent)
        |                  |                  |
        +--------+---------+---------+--------+
                 |                   |
                 v                   |
      InteractionForceRecord <------+  (instantaneous force only)
                 |
                 v
          Assembly Channel
```

**Contact:**

```text
transient interaction  →  ForceRecord  →  Assembly
(no persistent interaction SoA in Result path)
```

**Proxy (mechanical endpoint):**

```text
InteractionResult  →  Assembly  →  sphere_f  →  mapping  →  node_f
(C2: identity + transmission validated; response equivalence unresolved)
```

**Bond:**

```text
BondState (persistent)  +  ForceRecord (instantaneous, 2 records/bond)
         |                            |
    topology/history/break      Assembly → sphere_f → mapping
```

### 3.3 Bond → ForceRecord emit convention (C3-B, frozen)

Current Assembly deposits force on **`entity_b` only**. One Bond with action-reaction on spheres A and B requires **two** `InteractionForceRecord` entries per step:

```text
Record 1:  entity_b = A,   f = −F
Record 2:  entity_b = B,   f = +F
```

This is **one Bond, two unidirectional force records** — not two independent interactions.

Single-record emit (Contact-style, force on B only) **fails** transmission equivalence (C3-B: Δsphere_f ≈ 1.3e-2).

---

## 4. Evidence chain summary

### 4.1 Phase 2A — Contact lifecycle separation

**Proved:**

```text
Discovery Facts  →  Law  →  Binding/Adapter  →  InteractionResult  →  Assembly
```

- Contact refactored without changing BR2 Target CSV hash baseline
- Lifecycle separable; Result channel stable

**Did not prove:** Unified Interaction Kernel; Bond equivalence

**Reference:** `Phase2A_Contact_Reorganization_Evidence.md`

---

### 4.2 C1 — Boundary Capability

**Proved:**

| Finding | Detail |
|---------|--------|
| Geometry reachability | B1 high (loading corridor) |
| Discovery completeness | B2 low — `motion_mode_excluded` (Proxy ownership) |

```text
Geometry capability exists
        ≠
Discovery eligibility for Candidate A
```

**Did not prove:** Boundary auto-adaptation; Proxy mechanical validity

**Reference:** `C1_Boundary_Capability_Evidence.md`

---

### 4.3 C2 — Mechanical Endpoint

**Proved:**

| Step | Result |
|------|--------|
| M1 Identity | PASS |
| M2 Transmission | PASS |
| M3a Reaction | PASS |
| M3b Field | FAIL |
| M3c Energy | FAIL |

```text
Proxy is a valid force-receiving endpoint
        ≠
Proxy ≡ FEM boundary response
```

**Verdict:** `marginal`

**Reference:** `C2_Mechanical_Endpoint_Evidence.md`

---

### 4.4 C3 — Bond Result Classification

| Step | Verdict |
|------|---------|
| C3-A | Result v1 = InteractionForceRecord |
| C3-C | History/State outside Result: **validated** |
| C3-B | Temporary transmission: **validated** (dual-record) |

**Final classification:** **Case 2 — Shared Result + Separate Bond State**

**Reference:** `C3_*_Audit.md`, `C3_Bond_Result_Evidence.md`

---

## 5. H3-B evidence status (frozen)

```text
H3-B = Geometry Capability  ∧  Mechanical Endpoint
```

| Leg | Evidence | Status | Citation |
|-----|----------|--------|----------|
| **Geometry Capability** | C1 B1 high; B2 Discovery limits | **Partially supported** | Geometry reachable; Proxy excluded from Candidate A Discovery |
| **Mechanical Endpoint** | C2 M1/M2/M3a; M3b/M3c fail | **Partially supported** | Force path valid; response equivalence unresolved |

```text
H3-B:  TWO positive evidence legs
       NOT fully validated
```

**Allowed:**

> H3-B has partial support on both geometry and mechanical legs; full validation is not claimed.

**Forbidden:**

> H3-B is proven / Proxy replaces boundary / Discovery is fixed.

---

## 6. Citation guide (frozen phrasing)

### May cite

| Statement | Basis |
|-----------|-------|
| Contact demonstrates lifecycle separation | Phase 2A |
| Geometry exists but Discovery eligibility may block Proxy | C1 |
| Proxy is a validated force endpoint | C2 M1/M2 |
| Mapping conserves force budget | C2 M2 |
| Proxy response ≠ R1 boundary equivalence | C2 M3 |
| Result v1 carries instantaneous force exchange | C3-A |
| BondState is independent of Result | C3-C |
| Bond force can traverse Result+Assembly with dual-record emit | C3-B |
| Case 2: Shared Result + Separate Bond State | C3 |

### Must not cite

| Statement | Reason |
|-----------|--------|
| Interaction Kernel completed | No kernel evidence |
| Bond migrated to Result | Migration NOT STARTED |
| Contact and Bond unified | C3 rejects Case 1/3 full unification |
| Proxy replaces FEM boundary | C2 M3 fail |
| Result schema extended for Bond | Not authorized |
| H3-B fully validated | Both legs partial only |

---

## 7. Migration Gate (planning only — NOT STARTED)

Future implementation work requires **explicit** gate approval per item. This section lists **candidates only** — not a roadmap.

| Gate ID | Candidate work | Prerequisite evidence | Status |
|---------|----------------|----------------------|--------|
| G-MIG-1 | Bond permanent Result emit (dual-record adapter) | C3-B validated | NOT STARTED |
| G-MIG-2 | `InteractionResult` schema extension | New ADR + C3 re-audit | NOT AUTHORIZED |
| G-MIG-3 | BondState formal type / API | ADR + design review | NOT STARTED |
| G-MIG-4 | Proxy Discovery policy change | C1 policy ADR (separate) | OUT OF SCOPE |
| G-MIG-5 | C2 matched-discretization M3 retry | C2.1 plan (separate) | NOT STARTED |
| G-MIG-6 | Kernel unification API | All of G-MIG-1..5 + integration evidence | NOT CLAIMED |

**Default rule:** Evidence frozen → ADR decision → explicit Migration Gate → implementation.  
**Current position:** Stop after ADR022; no gate open.

---

## 8. Consequences

### Positive

- Prototype has a **stable architecture citation baseline** for papers, reviews, and future ADRs
- Bond integration questions decomposed: force channel vs state channel
- H3-B claims bounded by C1/C2 evidence
- Phase 2A Contact path remains regression baseline

### Negative / limitations

- Bond still writes `sphere_f` directly in production code — evidence only
- Proxy mechanical endpoint `marginal` — not production-endpoint certified for BR2 response
- C1 Discovery limits unchanged — Candidate A still blocked
- ADR017–021 remain Proposed until separate promotion criteria met

### Neutral

- This ADR does not change any source file
- ADR017–021 design intent remains compatible with Case 2 evidence

---

## 9. Status diagram — Prototype evidence milestones

```text
Phase 2A  ████████████████████  CLOSED
C1        ████████████████████  CLOSED
C2        ████████████████████  CLOSED (marginal)
C3        ████████████████████  CLOSED (Case 2)
ADR022    ████████████████████  ACCEPTED (evidence baseline)
─────────────────────────────────────────────────────────
Migration ░░░░░░░░░░░░░░░░░░░░  NOT STARTED
Kernel    ░░░░░░░░░░░░░░░░░░░░  NOT CLAIMED
```

---

## 10. Review checklist

| Item | Status |
|------|--------|
| Evidence sources cited | Yes (§4, Related table) |
| Decision vs implementation separated | Yes (§2, §7) |
| Case 2 frozen | Yes |
| H3-B bounded | Yes (§5) |
| No migration authorization | Yes |
| No Kernel claim | Yes |
| Code unchanged | Yes |

---

*Record date: 2026-07-30*  
*Mode: Evidence consolidation ADR — Architecture Baseline Frozen*
