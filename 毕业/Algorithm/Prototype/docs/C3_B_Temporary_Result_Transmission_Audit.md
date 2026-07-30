# C3-B — Temporary Result Transmission Audit

## Status

```
Phase: C3-B (temporary transmission test)
Status: COMPLETE — 2026-07-30
Mode:  Hypothesis verification — no permanent adapter, no schema/assembly change
Tool:  driver/driver_c3_b_transmission.c → proto_c3_b
Output: Result/C3_B_Transmission/
```

**Discipline respected:**

- `bond_force.c`, `interaction_result.h`, `interaction_assembly.c` — **unchanged**
- Packing logic only in audit driver (temporary)
- No Bond topology/state modification, no break events in Result

---

# 1. Question

> If Bond **instantaneous force output** is routed through a **temporary** `InteractionResult` → `interaction_assembly_apply`, does it preserve existing force transmission semantics?

This is **not** a migration proof or Kernel claim.

---

# 2. Experiment Closure

**Setup:** `disk_br15.msh` + `gen_global_spheres` (same family as C2); `bond_search_neighbor` (DISTANCE legacy, `rcut=1.5*SPACING`); `bond_create`; `bond_ft=0` (no break); small Free-sphere perturbation for nonzero stretch.

| Quantity | Value |
|----------|-------|
| Total bonds | 1080 |
| Active bonds (`BOND_ACTIVE`) | 420 |
| Proxy spheres (mapping path) | 198 |

## Path A (baseline)

```text
bond_compute_force → sphere_f → force_mapping_proxy_to_tet → node_f
```

## Path B (temporary — two packing conventions tested)

```text
bond force pair (driver mirror of bond_compute_force math)
        ↓
temporary InteractionResult
        ↓
interaction_assembly_apply
        ↓
sphere_f → mapping → node_f
```

### B-single (negative control)

One Result record per bond: force deposited on `entity_b` only (+F on sphere B).  
**Expected failure** from C3-A Assembly semantics (unidirectional `entity_b` deposit).

### B-dual (transmission test)

Two Result records per bond: force on `entity_b = sphereA` (−F) and `entity_b = sphereB` (+F).  
Tests whether existing Assembly can reproduce dual-endpoint Bond output **without** modifying Assembly.

---

# 3. Results

| Metric | B-single | B-dual | Tolerance |
|--------|----------|--------|-----------|
| **C3-Ba** max \|Δsphere_f\| | 1.30e-02 | **0.00e+00** | 1e-12 |
| **C3-Bb** max \|Δnode_f\| | 3.21e-03 | **0.00e+00** | 1e-9 |
| **C3-Bc** max \|F_A + F_B\| per bond (pair) | 0.00e+00 | 0.00e+00 | 1e-12 |

**Interpretation:**

- **B-single FAIL:** Confirms C3-A risk — one record per bond with force on `entity_b` only **does not** reproduce `bond_compute_force` (missing endpoint A deposit).
- **B-dual PASS:** With **two records per bond** (both via `entity_b` slot), temporary Result + frozen Assembly **exactly** matches Path A at sphere and mapped node level (machine zero).

Artifact: `Result/C3_B_Transmission/c3_b_summary.csv`

---

# 4. C3-B Verdict

```text
Temporary Result Transmission:  validated
```

**Meaning (frozen):**

- Bond instantaneous force **can** traverse `InteractionResult` → Assembly without changing frozen Assembly code, **provided** the emit convention deposits force on **both** endpoints (two records per bond under current `entity_b`-only Assembly semantics).
- Single-sided emit (Contact-style one target per interaction) is **not supported** for Bond dual-endpoint physics — this is an **emit convention** requirement, not a Result schema extension.

**Not claimed:**

- Permanent Bond→Result migration approved
- One record per bond is sufficient
- BondState should move into Result
- Interaction Kernel complete

---

# 5. C3 Synthesis — Classification Statement

Combining C3-A, C3-C, C3-B:

| Step | Conclusion |
|------|------------|
| **C3-A** | Result v1 ≈ InteractionForceRecord; persistent/history/event **not** in Result |
| **C3-C** | History/State Compatibility **validated** — BondState independent of Result |
| **C3-B** | Temporary transmission **validated** with dual-record emit convention |

## Final C3 classification (frozen)

```text
Case 2 — Shared Result + Separate Bond State
```

**Statement:**

> Bond instantaneous mechanical output can use the shared `InteractionResult` → Assembly force channel, while persistent topology, law parameters, state machine, and break events remain in an independent Bond State layer (current Bond SoA + event/history side channels). Emit must account for dual-endpoint action-reaction under frozen Assembly (`entity_b` deposit).

**Rejected by evidence:**

| Case | Reason |
|------|--------|
| **Case 1** — Full lifecycle in Result | C3-A/C: history, break, topology not expressible in v1 Result |
| **Case 3** — Separate interaction family | C3-B: force channel shareable; not semantically isolated from Interaction abstraction |

## C3 overall status

```text
C3 Bond Result Classification:  CLOSED — Case 2
```

**C3 label:** `shared_result_separate_state`

---

# 6. Downstream Citation Constraints (frozen)

| Say | Do not say |
|-----|------------|
| Bond force can use Result channel with dual-record emit | Bond unified into Contact |
| BondState remains separate (SoA + events) | Result schema must extend for Bond |
| Temporary transmission validated | Kernel complete |
| Case 2 closed by C3 evidence | C3 authorizes immediate migration |

---

# 7. Artifacts

| Document | Path |
|----------|------|
| C3-A | `C3_A_Result_Expressiveness_Audit.md` |
| C3-C | `C3_C_History_State_Compatibility_Audit.md` |
| C3-B | This document |
| Driver | `driver/driver_c3_b_transmission.c` |
| Data | `Result/C3_B_Transmission/c3_b_summary.csv` |

---

*Audit date: 2026-07-30*  
*Mode: C3-B complete — C3 classification CLOSED (Case 2)*
