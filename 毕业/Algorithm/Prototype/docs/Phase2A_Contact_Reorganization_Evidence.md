# Phase2A Contact Reorganization Evidence

## Status

```
Phase: 2A
Scope: Contact only
Purpose: Architecture Boundary Validation
Code Change: interaction_contact.c only
Physics Behavior: Preserved
```

---

# 1. Objective

Phase 2A does **not** attempt to establish a complete Interaction Kernel.

The sole validation target:

> Can the existing Contact implementation be explicitly separated into Discovery, Law, Binding, Result, and Assembly responsibilities **without changing Contact physical behavior**?

---

# 2. Initial Condition

Prior structure (`interaction_contact.c`):

```text
interaction_contact
    |
    +-- geometry search
    +-- gap calculation
    +-- penalty force
    +-- entity selection
    +-- result emission
```

The issue was not incorrect physics, but **coupled responsibilities**:

- Geometry logic determined the mechanical path implicitly;
- Law lived inside the search loop;
- Binding was implicit in entity field generation (`ENTITY_SPHERE` / `ENTITY_NODE`).

Two public entry points (`interaction_contact_sphere_plane`, `interaction_contact_sphere_plane_rep`) duplicated ~80% of this mixed loop.

---

# 3. Target Architecture

Phase 2A target (organizational only):

```text
Geometry Representation

        ↓

Discovery
(ContactDiscoveryFacts)

        ↓

Law
(contact_law_penalty_plane)

        ↓
Binding Adapter
(contact_bind_plane_adapter)

        ↓

InteractionResult
(SoA, unchanged schema)

        ↓

Assembly
(interaction_assembly_apply, unchanged)
```

Constraint:

> Phase 2A changes **organization only**, not the physical model.

Frozen naming rule: Discovery output is **Facts**, not **Candidate** (no Candidate ABI).

Frozen Binding rule: **Compatibility Adapter only** — existing `ENTITY_*` encoding, no Endpoint abstraction, no Geometry/Mechanical split.

---

# 4. Implementation Evidence

## 4.1 Code Boundary

| Component | Change |
|-----------|--------|
| `interaction/interaction_contact.c` | modified |
| `include/interaction_contact.h` | unchanged (public API) |
| `result/interaction_result.c`, `include/interaction_result.h` | unchanged |
| `assembly/interaction_assembly.c` | unchanged |
| `bond/*` | unchanged |
| `coupling/force_mapping_proxy_to_tet.c` | unchanged |
| `interaction/interaction_generate.c` | unchanged |
| drivers | unchanged |

## 4.2 New Internal Separation

### Discovery

Functions: `contact_discover_plane_free`, `contact_discover_plane_rep`

Output (stack struct, not SoA collection):

```text
ContactDiscoveryFacts
```

Responsibilities:

- geometry filtering (`MOTION_FREE` or `BoundarySphereRep` + x-band)
- gap / penetration (`pen`, `gap_raw`)
- surface position, reconstructed gap, normal sign context

Does **not**:

- compute force
- select entity type
- touch Assembly or global force arrays

### Law

Function:

```text
contact_law_penalty_plane(pen, kn, gap_tol, normal_sign)
  → { active, Fy }
```

Pure function. No append, stats, entity, id, or runtime globals.

Preserves original Penalty formulas:

- `active = (pen > -gap_tol)`
- top plate (`normal_sign < 0`): `Fy = -kn * (pen + gap_tol)`
- bottom plate: `Fy = +kn * (pen + gap_tol)`

### Binding Adapter

Function:

```text
contact_bind_plane_adapter(plane, facts) → EntityRef ea, eb
```

Responsibilities:

- `ea = ENTITY_BOUNDARY, plane->boundary_id`
- Free path: `eb = ENTITY_SPHERE, sphere_id`
- Rep path: `geom_source == 1 → ENTITY_NODE` else `ENTITY_SPHERE`

Does **not** introduce:

- Endpoint abstraction
- Geometry Endpoint vs Mechanical Endpoint split
- new architecture semantics

### Emit

Unchanged channel: `interaction_result_append` → `InteractionResult` SoA.

Legacy semantics preserved: `gap` slot stores `pen`; force `(0, Fy, 0)`.

### Orchestration order (both entry points)

```text
Discover → Law → (if active) Bind → Emit
```

Stats (`InteractionContactStats`) remain in the orchestration layer via `contact_stats_*` helpers; fill logic unchanged.

---

# 5. Regression Evidence

## 5.1 Baseline Method

Pre-refactor reference: archived `Result/BR2_Target/curve/*.csv` (same driver configuration: `driver_br2_target_elastic.c`, `TARGET_CONTACT_ENABLE=1`, output `Result/BR2_Target_Compare/Target/`).

Post-refactor: full `proto_br2_target` run after `interaction_contact.c` reorganization.

Comparison: SHA-256 hash, file size.

## 5.2 Numerical Identity

| Output | Result |
|--------|--------|
| `force_displacement.csv` | HASH MATCH |
| `contact_diagnostics.csv` | HASH MATCH |
| `history.csv` | HASH MATCH |
| `bond_history.csv` | HASH MATCH |

Interpretation:

- Contact behavior unchanged;
- global dynamics unchanged;
- Bond → Mapping → FEM path not affected by Contact reorganization.

`bond_history` match is the strongest cross-subsystem boundary check: Contact refactor did not leak into the validated Bond pipeline.

## 5.3 Long-Time Stability

```text
Case:   BR2 Target (driver_br2_target_elastic)
Steps:  ~600,000
Status: Completed
```

BR2 overall VERDICT remains FAIL — **same as pre-refactor baseline**, not introduced by Phase 2A.

---

# 6. Evidence Interpretation

## Confirmed

### Contact lifecycle separation is viable in Prototype

Validated pipeline:

```text
Discovery (Facts)
    ↓
Law
    ↓
Result (SoA)
    ↓
Assembly
```

At minimum for **Plate Contact** under the existing Penalty + rigid-plate loading path.

### Architecture evolution method is reliable at this boundary

Same physical path, different organization → **identical numerical outputs**. This supports treating Phase 2A as **architecture boundary validation**, not cosmetic refactor.

## Not Confirmed

### Unified InteractionResult for all interactions

Bond current path:

```text
Bond topology (search/create)
    ↓
Bond Law (bond_compute_force)
    ↓
sphere_f
    ↓
force_mapping_proxy_to_tet
    ↓
node_f
```

Does **not** pass through `InteractionResult`.

Therefore:

> Phase 2A does **not** prove that an Interaction Kernel is complete.

---

# 7. Current Architecture State

```text
              Interaction Concept

                    |
          -------------------
          |                 |

      Contact             Bond
   Instance             Instance

 Discovery-Law          Search-Law
      |                     |
   Result               sphere_f
      |                     |
  Assembly               Mapping
```

Status:

```text
Concept can explain both paths
Implementation unified on Contact side only
```

---

# 8. Next Decision Boundary

After Phase 2A, the following remain **open** (not decided here):

- Contact extensions (e.g. additional geometry sources, Crack Contact)
- Boundary Capability / geometry representation adequacy (H3-B geometry side)
- Whether Bond should migrate to `InteractionResult` (Phase 2B candidate)

**Not automatic:**

```text
Phase 2B: Bond → InteractionResult
```

Reason:

> Contact success is **not** a sufficient condition for Bond migration. Bond remains a separately validated, stable path (PF transfer, Mapping, BR1.5, BR2 Elastic). Unifying variables prematurely would break evidence isolation.

---

# 9. Final Statement

> Phase 2A demonstrates that an existing FEM–DEM interaction implementation can be reorganized into explicit lifecycle stages without modifying physical behavior. The evidence supports Contact-level architectural separation, while broader Interaction unification remains an open research question.

---

*Record date: 2026-07-30*
*Verification: `proto_br2_target` vs archived `Result/BR2_Target` curve CSVs (hash match)*
