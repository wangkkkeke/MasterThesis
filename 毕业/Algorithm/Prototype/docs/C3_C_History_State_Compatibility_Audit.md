# C3-C — Bond History / State Compatibility Audit

## Status

```
Phase: C3-C (read-only)
Status: COMPLETE — 2026-07-30
Mode:  Classification only — no code, no BondState type, no migration
Input: C3-A complete; frozen bond implementation + BR2 archives
Next:  C3-B Temporary Result Transmission Test (gated — not started)
```

**Audit sources (read-only):**

| Source | Role |
|--------|------|
| `bond/bond_search_neighbor.c` | Topology discovery |
| `bond/bond_search_interface.c` | Interface bond discovery |
| `bond/bond_create.c` | Initialization, L0, active class |
| `bond/bond_force.c` | Per-step force output |
| `bond/bond_break.c` | Irreversible break transition |
| `include/proto_soa.h` | Bond SoA fields |
| `Result/BR2_Target/curve/bond_history.csv` | Aggregate census (elastic) |
| `Result/BR2_F/events/bond_break.csv` | Per-bond break events (fracture) |
| `driver/driver_br2_fracture.c` | `measure_bond_census`, `log_new_breaks` |

**Forbidden items respected:** no bond struct change, no break logic change, no output format change, no BondState type added, no migration design.

---

# 1. Bond Lifecycle Audit

## 1.1 Lifecycle stages (frozen implementation)

```text
Discovery          bond_search_neighbor / bond_search_interface
        ↓
Create             bond_create
        ↓
Active force       bond_compute_force          (per timestep, if BOND_ACTIVE)
        ↓
Break check        bond_check_break(step)      (if Ft set; tension criterion)
        ↓
Broken             BOND_BROKEN (permanent)
```

## 1.2 Stage detail

### Discovery

- Creates bond **topology**: `bond_sphereA`, `bond_sphereB`, initial `bond_kn`, `bond_ks`, `bond_active`.
- Assigns persistent index `b` (array slot). Topology **survives** all later timesteps.
- Policies differ (neighbor contact vs interface PF) but share same SoA.

### Create (`bond_create`)

- Sets `bond_L0` from initial sphere separation ( **persistent** ).
- Sets `bond_active`:
  - `BOND_INACTIVE` if both endpoints are `MOTION_PROXY` (PP — topology kept, no force).
  - `BOND_ACTIVE` otherwise.
- Initializes `bond_fn/fs = 0`, `bond_ft` (driver-set; `0` = no break), `bond_break_step = -1`, `bond_break_force = 0`.

### Active force (`bond_compute_force`)

- Skips non-`BOND_ACTIVE` bonds (zeros `bond_fn/fs`).
- Recomputes stretch from **current** positions vs **persistent** `L0`.
- Writes **instantaneous** action-reaction to `sphere_f` on both endpoints.
- Updates `bond_fn` (and `bond_fs=0` in v1 spring) as **per-step cache** for break check.

### Break (`bond_check_break`)

- Criterion: `BOND_ACTIVE` and `bond_fn > bond_ft` and tensile stretch.
- Transition: `bond_active → BOND_BROKEN` ( **irreversible** ).
- Event freeze: `bond_break_step`, `bond_break_force` written **once**.
- Post-break: `bond_fn/fs` zeroed; `bond_compute_force` skips broken bonds.

## 1.3 What survives across timesteps?

| Item | Persists? | Notes |
|------|-----------|-------|
| Bond index `b` | Yes | Fixed after discovery |
| Endpoints A, B | Yes | Unless spheres removed (not in v1 break path) |
| `L0`, `kn`, `ks`, `ft` | Yes | Law parameters |
| `bond_active` state | Yes | State machine: INACTIVE / ACTIVE / BROKEN |
| `bond_break_step`, `bond_break_force` | Yes (after break) | Frozen event record |
| Stretch `L - L0` | No (derived) | Recomputed each step from positions |
| Force vector on spheres | No | Written to `sphere_f` each coupling step |
| `bond_fn`, `bond_fs` | Per-step cache | Overwritten each `bond_compute_force`; not a long history buffer |

## 1.4 Irreversible events

| Event | Reversible? | Storage |
|-------|-------------|---------|
| `BOND_ACTIVE → BOND_BROKEN` | **No** | `bond_active`, `bond_break_step`, `bond_break_force` |
| `BOND_ACTIVE → BOND_INACTIVE` | N/A at runtime | Set once at `bond_create` for PP |
| Force application | N/A | Instantaneous; not stored in bond SoA as trajectory |

## 1.5 Contact contrast (why Bond is state-centric)

```text
Contact (Phase 2A):
    t:  discover facts → law → Result record → Assembly
    no bond id; no memory in Result

Bond (frozen):
    t0: create topology + L0
    t:  read bond_active → compute force → optionally break
    break: permanent topology state change + event record
```

Bond’s primary long-lived object is **Bond State** (topology + state machine + event freeze). Force is a **derived per-step output** gated by that state.

---

# 2. State Inventory

| State / artifact | Lifecycle | Result v1 can carry? | Current location |
|------------------|-----------|----------------------|------------------|
| Bond endpoints (`sphereA`, `sphereB`) | Persistent | Partial (entity pair per record) | `bond_sphereA/B` |
| Bond index `b` | Persistent | No | Array index |
| Rest length `L0` | Persistent | No | `bond_L0` |
| Stiffness `kn`, `ks` | Persistent | No | `bond_kn`, `bond_ks` |
| Strength `ft` | Persistent | No | `bond_ft` |
| Stretch `L - L0` | Derived / instant | Partial (`gap` slot; semantic overload) | Positions + `L0` |
| Force vector | Instant | Yes (`fx,fy,fz`) | `sphere_f` (output path) |
| Direction `n` | Instant | Yes (`nx,ny,nz`) | Computed in `bond_force` |
| `bond_fn`, `bond_fs` | Per-step cache | No | `bond_fn`, `bond_fs` |
| `bond_active` (INACTIVE/ACTIVE/BROKEN) | Persistent state machine | Partial (`active` int; no 3-state encoding) | `bond_active` |
| Break event (step, time) | Discrete, frozen | No | `bond_break_step`; `events/bond_break.csv` |
| Break force at event | Discrete, frozen | No | `bond_break_force` |
| Damage scalar | N/A in v1 | No | Implicit via `Fn` vs `Ft` |
| Population census (PP/PF/FF) | Aggregated time series | No | `bond_history.csv` |

---

# 3. Result / State Boundary Judgment

## 3.1 Question

Does a **minimal closure** exist of the form:

```text
Shared Result          (instantaneous force message)
        +
Independent Bond State (topology, parameters, state machine, events)
```

## 3.2 Evidence from current implementation

**Already layered in practice:**

| Layer | Current channel | InteractionResult involved? |
|-------|-----------------|------------------------------|
| Instantaneous force | `bond_compute_force` → `sphere_f` | **No** |
| Persistent state | Bond SoA (`bond_*`) | **No** |
| Break events | `bond_check_break` + `bond_break_step/force` | **No** |
| Event log (audit) | `events/bond_break.csv` | **No** |
| Aggregate history | `bond_history.csv` | **No** |

Force generation **reads** `bond_active` and law parameters from Bond State but **does not require** those fields to live in `InteractionResult`. Break logic runs **after** force computation and mutates Bond State independently of any Result record.

**Contact path for comparison:** `InteractionResult` carries Contact’s instantaneous force; Contact has no analogous persistent SoA.

## 3.3 Coupling points (not blockers for layering)

1. **State gates force:** `bond_compute_force` branches on `bond_active` — Bond State must be consulted before emitting force whether output goes to `sphere_f` or Result.
2. **Break uses force cache:** `bond_check_break` reads `bond_fn` produced in the same step — ordering dependency within the coupling loop, not a Result schema requirement.
3. **No damage field:** Failure is threshold on `Fn` vs `Ft`; no separate damage state to serialize.
4. **Dual audit channels:** Per-bond events (`bond_break.csv`) and aggregate census (`bond_history.csv`) already exist **outside** Result — consistent with side-channel state/event model.

## 3.4 Minimal closure (audit conclusion)

```text
Bond instantaneous mechanical output:
    suitable for InteractionForceRecord (Result v1)  [C3-A]

Bond persistent topology, law parameters, state machine, break events:
    must remain outside Result v1                    [C3-A + this audit]

Therefore:
    Shared Result + Independent Bond State
    is a coherent minimal closure for the frozen codebase.
```

This audit **does not** implement BondState as a new type. It observes that **Bond SoA + event CSV channels already function as Bond State**, separate from any Result path.

## 3.5 What Result must NOT be asked to carry

Per this audit, the following **must not** be folded into Result v1 without a separate design phase:

- Bond index and persistent topology identity
- `L0`, `kn`, `ks`, `ft`
- Irreversible `BOND_BROKEN` state machine
- Frozen break events (`break_step`, `break_force`)
- Aggregate `bond_history` census
- Per-step `fn/fs` history trajectory

---

# 4. C3-C Output

## 4.1 History/State Compatibility verdict

```text
History/State Compatibility:  validated
```

**Meaning (frozen):**

- Bond history and persistent state **can** remain independent of `InteractionResult` while Bond instantaneous force **could** use Result as carrier (C3-A).
- Current implementation **already** separates force output (`sphere_f`) from state (`bond_*`) and events (CSV / `bond_break_*`).
- No evidence found that break semantics **require** Result to carry lifecycle data.

**Not claimed:**

- BondState formal type exists or should be named now
- Bond should migrate to Result (C3-B not run)
- Case 1 / 2 / 3 final classification (awaits C3-A + C3-C + C3-B synthesis)
- Interaction Kernel complete

## 4.2 Compatibility nuance (partial aspects)

| Aspect | Status |
|--------|--------|
| State machine outside Result | Validated |
| Break events as side channel | Validated (already in BR2_F) |
| Force gated by external state | Validated (expected coupling) |
| Formal BondState abstraction | Not present — **conceptual only** |
| Dual-endpoint Assembly vs Result | Unresolved — **C3-B gate** (from C3-A §2.2) |

If a stricter label is required for the formal-type gap only: **partially_supported** on “BondState as named layer” — but **validated** on “history/state need not live in Result.”

**Audit uses:** `validated` for the layering hypothesis.

## 4.3 Synthesis gate (not closed)

```text
C3-A  COMPLETE  →  Result = InteractionForceRecord
C3-C  COMPLETE  →  State/History outside Result: validated
C3-B  PENDING   →  Temporary Result transmission equivalence
```

Final Case 1 / 2 / 3 classification: **deferred** until C3-B (if gated open).

---

# 5. Artifacts

| Artifact | Path |
|----------|------|
| C3-A audit | `C3_A_Result_Expressiveness_Audit.md` |
| C3-C audit | This document |
| Plan / framework | `C3_Bond_Result_Research_Plan.md`, `C3_Bond_Result_Evidence.md` |

---

*Audit date: 2026-07-30*  
*Mode: C3-C read-only complete — no code modified*
