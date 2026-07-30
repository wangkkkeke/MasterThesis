# C3 Bond Result Evidence

## Status

```
Phase: C3 (Bond Result Classification)
Status: CLOSED — Case 2 (shared_result_separate_state)
Plan:  Prototype/docs/C3_Bond_Result_Research_Plan.md
Prior: C1 v1 CLOSED | C2 v1 CLOSED (marginal)
Mode:  Read-only classification — no code, no migration
```

```text
C3 Bond Result

Plan:      C3_Bond_Result_Research_Plan.md     [PLAN ONLY]
Evidence:  This document                        [FRAMEWORK ONLY]
Execution: Not started
```

**Frozen upstream boundary:**

| Phase | Status | Conclusion boundary |
|-------|--------|---------------------|
| Phase 2A | CLOSED | Contact: Discovery → Law → Binding → Result → Assembly |
| C1 | CLOSED | Geometry reachable; Discovery/Ownership limits eligibility |
| C2 | CLOSED — marginal | Proxy: valid force endpoint; response equivalence unresolved |
| C3 | OPEN — PLAN ONLY | Bond → Result semantics undecided |

**Execution discipline (frozen):**

- Do not modify `bond_*`, `InteractionResult`, or Assembly during framework/plan phase
- Do not preset Path A (shared Result) vs Path B (shared lifecycle, separate state)
- C3-A must complete before C3-C; C3-B last (hypothesis verification only)

**Three axes (independent):**

```text
C1 → Geometry    C2 → Endpoint    C3 → Interaction abstraction
```

---

# 0. Position in Evidence Chain

```text
Phase 2A   Contact lifecycle separation     [Complete]
C1 v1      Boundary Capability              [CLOSED]
C2 v1      Mechanical Endpoint              [CLOSED — marginal]
C3         Bond Result abstraction          [OPEN — this document]
```

**C2 baseline for C3 (not re-litigated):**

Any future Bond→Result path must satisfy **at least** C2 M1/M2 transmission constraints on the force endpoint chain.

---

# 1. Core Question

> Is Bond an instance of the same Interaction abstraction as Contact (sharing Result → Assembly), or does Bond require a separate mechanical/state path due to topology persistence, history, and break events?

**C3 does not ask:** “How do we migrate Bond to InteractionResult?” (implementation deferred)

**C3 asks first:** “Does Bond belong at the same abstraction layer?”

---

# 2. Two Architectural Paths (not preset)

## Path A — Shared Result channel

```text
Contact ──→ InteractionResult ──→ Assembly
Bond    ──→ InteractionResult ──→ Assembly
```

Implication: Interaction is unified; Contact and Bond are different **instances**.

## Path B — Shared lifecycle, separate data model

```text
Interaction Concept
      |
  +---+---+
  |       |
Contact   Bond
Result    BondState (+ force output)
 |         |
Assembly  Direct or adapted Assembly
```

Implication: Lifecycle vocabulary may unify; **data model may not**.

C3 evidence must discriminate A vs B vs **separate family** (Case 3) — not assume A.

---

# 3. Execution Order (frozen when C3-exec starts)

```text
C3-A   Result Expressiveness Audit      [pending — read-only first]
        ↓
C3-C   State/History Compatibility      [pending — decisive; before C3-B]
        ↓
C3-B   Assembly Equivalence Audit       [pending — hypothesis only; last]
```

**Gates:**

- If C3-A shows Result cannot express Bond **instantaneous force** closure → stop (no C3-B)
- C3-C determines whether BondState is separate from Result (Case 2 likely)
- C3-B compares **temporary** Result path — not permanent migration; no adapter before C3-A/C

**First deliverable:** `C3_A_Result_Expressiveness_Audit.md`

---

# 3.1 InteractionResult — ForceRecord vs StateRecord

v1 Result (`entity_a/b, normal, gap, force, active`) ≈ **InteractionForceRecord**, not **InteractionStateRecord**.

| Responsibility | C3 question |
|----------------|-------------|
| Force transfer (`interaction → force → assembly`) | Result v1 likely sufficient for instantaneous Bond force |
| State management (history, damage, break) | Requires **BondState** layer — do not “expand Result” before classifying |

---

# 4. C3-A — Result Expressiveness (framework)

## 4.1 Bond minimal information closure

Read-only inventory from frozen implementation (`proto_soa.h`, `bond_force.c`, `bond_break.c`):

| Category | Bond field / artifact | Role | Required for mechanics? |
|----------|----------------------|------|-------------------------|
| **Endpoint** | `bond_sphereA`, `bond_sphereB` | Action-reaction pair | Yes |
| **Topology id** | bond index `b` | Persistent identity across steps | Yes (history) |
| **Geometry** | `bond_L0` | Rest length | Yes |
| **Geometry** | direction `n` (from positions) | Force direction | Yes (derived each step) |
| **Law params** | `bond_kn`, `bond_ks`, `bond_ft` | Stiffness, strength | Yes |
| **Law state** | stretch `L - L0` | Drives Fn | Yes (derived) |
| **Law state** | `bond_fn`, `bond_fs` | Normal/shear force scalars | Yes (output + break check) |
| **History** | `bond_active` (ACTIVE/BROKEN) | Irreversible state | Yes |
| **History** | `bond_break_step`, `bond_break_force` | Frozen break event | Yes (audit/fracture) |
| **Event** | `bond_check_break(step)` return | Discrete transition | Yes (not in Result today) |
| **Output** | force vector on A,B | `sphere_f` write | Yes |
| **Output** | energy (implicit) | Via Fn, stretch in drivers | Observational |

## 4.2 InteractionResult v1 fields (frozen, ADR020)

| Result field | Semantics |
|--------------|-----------|
| `entity_a`, `entity_b` | Endpoint pair |
| `nx, ny, nz` | Contact normal / direction |
| `gap` | Separation measure |
| `fx, fy, fz` | Force vector |
| `active` | Record active flag |

**Absent in v1 Result:** bond id, L0, kn/ks/ft, stretch history, damage, break step, break force, BOND_BROKEN state.

## 4.3 Expressiveness mapping (pre-audit hypothesis)

| Bond closure item | Maps to Result v1? | Notes |
|-------------------|-------------------|-------|
| Endpoints A,B | Yes | `ENTITY_SPHERE` + ids |
| Force vector | Yes | `fx, fy, fz` (one record per bond or per endpoint TBD) |
| Direction | Yes | `nx, ny, nz` |
| Stretch / gap proxy | Partial | `gap` may hold `L - L0`; semantics differ from Contact gap |
| `active` (broken) | Partial | `active` flag; no BROKEN vs inactive distinction |
| Bond id | **No** | |
| L0, kn, ks, ft | **No** | Law parameters — external state |
| `bond_fn`, `bond_fs` history | **No** | |
| Break event (step, force) | **No** | Side channel today (`bond_break_*`) |
| Persistent topology | **No** | Contact facts are transient |

## 4.4 C3-A decisive sub-question (frozen for audit)

```text
Does InteractionResult need to express ONLY instantaneous force output?
Or must it also carry history / law state / break events?
```

| Answer | Likely classification |
|--------|----------------------|
| Output only; history stays external | **Case 2** candidate (Shared Result + separate BondState) |
| Output + minimal state in Result | **Case 2** variant (schema extension) |
| History/break inseparable from force semantics | **Case 3** candidate (separate family) |

**C3-A status:** `PENDING` — table above is framework; formal audit not executed.

**C3-A deliverable (when executed):**

- Document: `C3_A_Result_Expressiveness_Audit.md` — **read-only only**
- Answers: Result v1 coverage of Bond **instantaneous force** closure; what belongs in Result vs BondState
- **Must not** prescribe schema extension or adapter design

### C3-A document scope (frozen — only these three sections)

**§1 Bond minimal mechanical closure**

```text
Endpoint:        sphereA, sphereB
Instantaneous:   force, direction, length/gap (stretch)
Persistent:      bond_id, L0, kn/ks, damage, active state
Event:           break event
History:         fn/fs, break_step, break_force, ...
```

**§2 InteractionResult v1 mapping table**

For each Bond item: expressible in Result v1? (Yes/Partial/No) and class (Instant / Derived / Persistent / State / Event).

Example classification (hypothesis — to be verified in audit):

| Bond information | Result expressible? | Type |
|------------------|----------------------|------|
| Endpoint | Yes | Instant |
| Force | Yes | Instant |
| Direction | Yes | Instant |
| Stretch/gap | Partial | Derived |
| Bond ID | No | Persistent |
| Damage | No | State |
| Break event | No | Event |
| History | No | State |

**§3 Expressiveness gap statement**

Answer only:

```text
Result v1 can express:     instantaneous interaction force (TBD confirm in audit)
Result v1 cannot express:  persistent topology / history / events (TBD confirm in audit)
```

Do **not** conclude “schema must be extended” in C3-A.

### C3-A forbidden during execution

- Modify `interaction_result.h`
- Add Bond adapter
- Modify `bond_compute_force` / `bond_check_break`
- Modify `interaction_assembly.c`
- Run BR2 fracture validation

### C3-A expected classification exits (hypothesis)

| Finding | Likely case |
|---------|-------------|
| Result = force carrier; BondState independent | **Case 2** — Shared Result + Separate State |
| Result must carry full bond lifecycle | **Case 1** — Lifecycle extension |
| Force semantics inseparable from persistent state | **Case 3** — Separate family |

**C3-A status:** `COMPLETE` — see `C3_A_Result_Expressiveness_Audit.md` (2026-07-30).

**C3-A summary (frozen):**

- Result v1 ≈ InteractionForceRecord: covers instantaneous force message
- Bond persistent topology / history / break: **not** in Result v1 → BondState layer
- Assembly deposits to `entity_b` only; Bond dual-endpoint deposit: **partial** gap (noted for C3-B gate)
- Preliminary input: **Case 2** candidate; C3-C required before classification close

**Next gate:** C3-B Temporary Result Transmission Test — not started unless approved.

---

# 5. C3-C — State/History (COMPLETE)

See `C3_C_History_State_Compatibility_Audit.md` (2026-07-30).

**C3-C verdict:** `History/State Compatibility: validated`

- Bond lifecycle: create → active → break (irreversible) audited
- State inventory: persistent fields live in Bond SoA; events in `bond_break.csv` / `bond_history.csv`
- Shared Result + Independent Bond State: **coherent minimal closure** for frozen code
- Final Case 1/2/3: deferred until C3-B

---

**C3 verdict (frozen):** `Case 2 — Shared Result + Separate Bond State`

| Step | Status | Verdict |
|------|--------|---------|
| C3-A | COMPLETE | Result = InteractionForceRecord |
| C3-C | COMPLETE | History/State: validated (outside Result) |
| C3-B | COMPLETE | Transmission: validated (dual-record emit) |

---

# 6. C3-B — Transmission (COMPLETE)

See `C3_B_Temporary_Result_Transmission_Audit.md` (2026-07-30).

| Packing | max Δsphere_f | max Δnode_f | Result |
|---------|---------------|-------------|--------|
| single entity_b | 1.30e-02 | 3.21e-03 | FAIL (expected) |
| dual entity_b (2 records/bond) | 0.00 | 0.00 | PASS |

**C3-B verdict:** `Temporary Result Transmission: validated`

---

# 7. Classification (CLOSED)

**Question:** If Bond force were emitted as `InteractionResult` and passed through `interaction_assembly_apply`, would `sphere_f` and mapped `node_f` match direct `bond_compute_force`?

```text
Path A (baseline): bond_compute_force → sphere_f → mapping → node_f
Path B (hypothesis): bond_compute_force → temporary Result → Assembly → sphere_f → mapping → node_f
```

| ID | Metric | Status |
|----|--------|--------|
| C3-Ba | `Δ_sphere_f` | PENDING |
| C3-Bb | `Δ_node_f` | PENDING |
| C3-Bc | action-reaction | PENDING |

**Gate:** C3-B **last**; blocked until C3-A/C; no adapter before classification.

---

# 7. Classification Outcomes (template — not filled)

| Case | Statement | Status |
|------|-----------|--------|
| **Case 1** | Full lifecycle in Result | **Rejected** (C3-A/C) |
| **Case 2** | Shared Result + separate BondState | **CLOSED** |
| **Case 3** | Separate interaction family | **Rejected** (C3-B) |

**C3 label:** `shared_result_separate_state`

---

# 8. Kernel Boundary (frozen)

Even if C3 concludes “Bond can produce InteractionResult”:

```text
Allowed:  Result abstraction can include Bond
Forbidden: Interaction Kernel completed
```

Kernel unification still requires evidence on:

- Candidate lifecycle
- Binding
- State management
- Geometry / Mechanical Endpoint abstraction

C3 does **not** prove H3-B.

---

# 9. What C3 Does NOT Do

Same as Research Plan §9 — no `bond_*` changes, no Assembly changes, no C1/C2 reopening, no Kernel claim.

---

# 10. C3 Execution Gate

| Item | Status |
|------|--------|
| `interaction_result.h` snapshot | Pending confirm |
| `bond_force.c` snapshot | Pending confirm |
| `bond_break.c` snapshot | Pending confirm |
| `BR2_Target/bond_history.csv` sample | Pending confirm |
| No-modify list | Frozen |
| Case 1/2/3 | TBD after C3-A/C |

---

# 11. Artifacts (planned)

| Step | Document / output | Status |
|------|-------------------|--------|
| Plan | `C3_Bond_Result_Research_Plan.md` | Complete |
| Evidence | This document | Framework only |
| C3-A | `C3_A_Result_Expressiveness_Audit.md` | Not started |
| C3-C | State/history inventory | Not started |
| C3-B | Temporary-path equivalence (if gated) | Not started |

---

# 12. Next Action

```text
C3: OPEN — Question defined, execution not started
```

To begin C3-A read-only audit:

```text
进入执行模式
```

Start with **C3-A read-only** → `C3_A_Result_Expressiveness_Audit.md` only. No adapter.

---

*Record date: 2026-07-30*  
*Mode: Evidence framework only — no execution*
