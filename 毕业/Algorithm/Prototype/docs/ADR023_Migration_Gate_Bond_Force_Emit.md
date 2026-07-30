# ADR023 — Migration Gate 1: Bond Force Exchange Emit

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted — G-MIG-1 Validated**（2026-07-30）  
**性质：** G-MIG-1 全量验证完成；M4a–M4e PASS；M4f PASS（BR2_F）  
**日期：** 2026-07-30  
**路径：** `Prototype/docs/ADR023_Migration_Gate_Bond_Force_Emit.md`

```text
ADR022   ACCEPTED — Evidence Baseline
    |
ADR023   ACCEPTED — G-MIG-1 Validated
    |
G-MIG-1  IMPLEMENTED + VERIFIED
    |
M4a–M4e  PASS (frozen)
    |
M4f      PASS (BR2_F fracture lifecycle)

Gate ID:    G-MIG-1
Version:    v1.3
Prerequisite: ADR022 Accepted — Evidence Baseline
Implementation: bond_result_emit.c + proto_bond_emit_via_result (default 0)
Evidence:   G1_Bond_Result_Migration_Evidence.md
M4 driver:  proto_gmig1 → Result/G1_Bond_Result_Emit/
M4f driver: proto_gmig1_m4f → Result/G1_Bond_Result_Emit_BR2_F/
```

**Related:**

| Document | Role |
|----------|------|
| ADR022 | Evidence baseline — Case 2, dual-record rule |
| C3-B audit | `C3_B_Temporary_Result_Transmission_Audit.md` |
| C3-B driver | `driver_c3_b_transmission.c` (temporary path proof) |
| ADR020 | InteractionResult v1 schema (unchanged) |
| ADR021 | Assembly `entity_b` deposit semantics (unchanged) |

---

## 1. Context

### 1.1 Why a Migration Gate exists

ADR022 froze **what evidence supports**. It does **not** authorize code changes.

```text
Evidence Phase (Phase 2A → C1 → C2 → C3 → ADR022)     COMPLETE
Migration Gate Design (ADR023)                        ACCEPTED — G-MIG-1 Validated
G-MIG-1 Implementation                                COMPLETE
M4a–M4e (core migration compatibility)                PASS — frozen
M4f (fracture event lifecycle)                        PASS — frozen
```

**Research question for G-MIG-1:**

> Can ADR022 Case 2 be **low-risk landed** in production coupling without breaking BondState, break events, or BR2 regression artifacts?

This is **not** “implement Interaction Kernel.” It is **minimal force-channel unification**.

### 1.2 What C3-B already proved (audit-only)

| Packing | max Δsphere_f | max Δnode_f | Verdict |
|---------|---------------|-------------|---------|
| Single `entity_b` record / bond | 1.30e-02 | 3.21e-03 | FAIL |
| Dual `entity_b` records / bond | 0.00 | 0.00 | PASS |

**Frozen emit rule (from ADR022):**

```text
Bond (A ←——→ B)
  Record 1:  entity_b = A,  f = −F
  Record 2:  entity_b = B,  f = +F
```

G-MIG-1 must implement **exactly this convention** under frozen `interaction_assembly_apply`.

---

## 2. Gate decision (proposed — not yet approved)

### Gate G-MIG-1 — Bond permanent force emit via dual-record adapter

**If approved**, Prototype may add a **parallel emit path**:

```text
BondState (unchanged)
    |
    | bond_compute_force logic OR equivalent force pair
    v
Dual InteractionForceRecord emit (new adapter module)
    |
    v
interaction_assembly_apply (unchanged)
    |
    v
sphere_f → mapping → node_f
```

**Explicitly NOT in G-MIG-1:**

```text
Bond → InteractionResult fully replaces BondState
Bond → single-record Contact-style emit
InteractionResult schema extension
bond_force.c behavior change without baseline comparison
Contact / Proxy / Discovery changes
```

### 2.1 In-scope files (if gate approved)

| Action | Target | Notes |
|--------|--------|-------|
| **Add** | `bond/bond_result_emit.c` (or `interaction/bond_force_emit.c`) | Dual-record pack + optional flag |
| **Add** | `driver/driver_c3_m4_migration.c` | M4 verification vs legacy path |
| **Wire (optional flag)** | Coupling step behind `proto_bond_emit_via_result` | Default **OFF** until M4 PASS |
| **Unchanged** | `bond_force.c`, `bond_break.c`, `bond_create.c` | Legacy path remains source of truth |
| **Unchanged** | `interaction_result.h`, `interaction_assembly.c` | ADR022 boundary |

### 2.2 Out-of-scope (frozen for G-MIG-1)

| Item | Gate |
|------|------|
| G-MIG-2 Result schema extension | NOT AUTHORIZED |
| G-MIG-3 BondState formal API | NOT STARTED |
| G-MIG-4 Proxy Discovery | OUT OF SCOPE |
| G-MIG-5 C2 M3 retry | Separate track |
| G-MIG-6 Kernel | NOT CLAIMED |
| Remove `bond_compute_force` direct write | **Forbidden** in G-MIG-1 |

---

## 3. Verification — M4 Bond Migration Compatibility

M4 is the **only** acceptance test for opening G-MIG-1 implementation to production default.

### 3.1 Comparison protocol

Each test run executes **both** paths on identical state snapshot:

```text
Path Legacy (A):
  bond_compute_force → sphere_f → [mapping] → node_f

Path Migrated (B):
  bond_emit_dual_result → interaction_assembly_apply → sphere_f → [mapping] → node_f
```

Same: mesh, spheres, bond topology, `bond_active`, positions, `bond_ft`, step index.

### 3.2 M4 metrics (frozen)

| ID | Metric | Definition | Pass threshold |
|----|--------|------------|----------------|
| **M4a** | `Δ_sphere_f` | max over spheres \|sphere_f^A − sphere_f^B\| | ≤ 1e-12 (rel to max \|F\|) |
| **M4b** | `Δ_node_f` | max over nodes \|node_f^A − node_f^B\| after mapping | ≤ 1e-9 |
| **M4c** | action-reaction | max per bond \|F_A_pair + F_B_pair\| from force pair | ≤ 1e-12 |
| **M4d** | `ΣF` conservation | \|Σ sphere_f^A − Σ sphere_f^B\| | ≤ C2 M2 scale (1e-9 rel) |
| **M4e** | bond_history | PP/PF/FF alive/broken census vs legacy | **byte-identical** CSV on elastic run |
| **M4f** | break events | `events/bond_break.csv` row set vs legacy | **identical** on fracture run |

**M4 overall PASS:** M4a–M4d on unit driver + M4e on `BR2_Target` elastic subset + M4f on `BR2_F` fracture subset (or designated regression package).

### 3.3 Regression scope (proposed)

| Package | Purpose | M4 clauses |
|---------|---------|------------|
| `proto_c3_m4` minimal | Same family as C3-B (disk_br15 + bonds) | M4a–M4d |
| BR2 Target elastic | No break; bond_history | M4e |
| BR2_F fracture | Break events | M4f |

**Not required for G-MIG-1 gate:** Full BR2 hash match on all CSVs (Contact path untouched).

---

## 4. Rollback strategy

### 4.1 Default-off flag

```c
/* Proposed — not implemented until gate approved */
extern int proto_bond_emit_via_result;  /* 0 = legacy bond_compute_force only */
```

- `0` (default): **zero** behavior change — production uses `bond_compute_force` only.
- `1`: run migrated emit; legacy still available for M4 diff in same binary.

### 4.2 Rollback triggers

Revert to legacy-only if any:

- M4a–M4d fail on approved test matrix
- M4e/M4f regression diff on frozen baselines
- Unexplained `bond_break` event loss or duplicate
- Performance regression > agreed bound (optional; defer unless measured)

### 4.3 Rollback action

1. Set `proto_bond_emit_via_result = 0`
2. No schema rollback (schema unchanged)
3. Adapter code may remain compiled but dead — **no** requirement to delete adapter on rollback

---

## 5. Approval workflow

### 5.1 Current status

```text
ADR023:              ACCEPTED — G-MIG-1 Validated
G-MIG-1:             IMPLEMENTED + VERIFIED
M4a–M4e:             PASS (frozen — proto_gmig1, disk_br15)
M4f:                 PASS (frozen — BR2_F dual-path, BC ON)
proto_bond_emit_via_result: 0 (default OFF — enable only with separate approval)
```

### 5.2 Implementation approval (closed)

Reviewer confirmed scope (§2), M4 metrics (§3), rollback (§4), ADR022 boundaries.  
Signal received: **进入执行模式**. Implementation complete.

### 5.3 G-MIG-1 closed (M4f PASS)

M4f BR2_F fracture regression PASS (2026-07-30):

- Evidence: `G1_Bond_Result_Migration_Evidence.md` §7
- Output: `Result/G1_Bond_Result_Emit_BR2_F/`
- Status → **Accepted — G-MIG-1 Validated**
- Flag default remains OFF until separate user approval

**Still not authorized:** Kernel claim, schema extension, removing legacy path.

---

## 6. Architecture alignment (ADR022)

G-MIG-1 implements **only** the force-exchange half of Case 2:

```text
BondState                    Force Exchange (G-MIG-1 target)
    |                              |
    +-- topology, L0, kn/ft        +-- dual InteractionForceRecord
    +-- bond_active, break_*       +-- Assembly → sphere_f
    (unchanged)                    (new adapter; schema frozen)
```

**Citation after successful M4 (future — not now):**

> Bond production coupling can emit instantaneous force through the shared InteractionForceRecord channel while BondState remains independent.

**Still forbidden after M4:**

> Bond migrated to Interaction Kernel / Contact-Bond unified / ADR017–021 promoted automatically.

---

## 7. Risks and mitigations

| Risk | Mitigation |
|------|------------|
| Single-record emit reintroduced | Code review + M4a fail gate; C3-B documents FAIL case |
| Break ordering change | M4f; `bond_check_break` unchanged; emit after force compute same as today |
| Coupling loop timing | Document emit point in coupling_step; compare step-for-step in M4 |
| Scope creep to schema | ADR023 §2.2 frozen; G-MIG-2 requires new ADR |
| ADR022 reinterpreted as “Kernel done” | §6 citation guide; status remains Gate 1 only |

---

## 8. Deliverables (upon gate approval)

| Phase | Deliverable | Type |
|-------|-------------|------|
| Design | ADR023 (this doc) | Gate plan |
| Implement | `bond_result_emit.c` + flag | Code |
| Verify | `driver_c3_m4_migration.c` | Audit driver |
| Evidence | `Migration_G1_Evidence.md` + `Result/C3_M4_Migration/` | Read-only report |
| Index | ADR_INDEX update | Doc |

**Not in G-MIG-1 deliverables:** BR2 full re-baseline, Contact refactor, Proxy changes.

---

## 9. Timeline (recommended)

```text
Now
  |
  v
ADR023 Proposed (this document)          ← current
  |
  v
[Reviewer] Migration Gate 1 Approved?
  |
  +-- No  → remain frozen
  |
  v Yes
G-MIG-1 implementation + M4 evidence
  |
  v
ADR023 Accepted — Gate 1 Closed (if M4 PASS)
  |
  v
Separate decision: G-MIG-2 / default-on / Kernel  (NOT automatic)
```

---

## 10. Review checklist

| Item | Status |
|------|--------|
| Tied to ADR022 Case 2 | Yes |
| Dual-record rule mandatory | Yes (§1.2) |
| M4 metrics defined | Yes (§3) |
| Rollback defined | Yes (§4) |
| Implementation NOT auto-approved | Yes (§5) |
| Schema/Kernel excluded | Yes (§2.2) |
| ADR022 unchanged | Yes |

---

*Record date: 2026-07-30*  
*Mode: Migration Gate design — awaiting "Migration Gate 1 Approved" for implementation*
