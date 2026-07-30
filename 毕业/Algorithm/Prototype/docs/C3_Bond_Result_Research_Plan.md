# C3 Bond Result Research Plan

## Status

```
Phase: C3 (Bond Result Classification)
Status: PLAN ONLY — no execution, no code, no migration
Prior: C1 v1 CLOSED | C2 v1 CLOSED (marginal)
Purpose: Architecture classification — not refactor, not Kernel claim
```

```text
C3 Bond Result

Status:          OPEN
Mode:            Question definition only
Code change:     None (during plan phase)
Migration:       None
Kernel claim:     None
```

**Execution boundary (frozen, same discipline as C1/C2):**

- Do **not** modify `bond_*` implementation
- Do **not** migrate Bond onto `InteractionResult`
- Do **not** change `interaction_assembly.c`
- Do **not** pursue Kernel-unification conclusions from plan alone

**Reference documents:**

| Document | Role | Status |
|----------|------|--------|
| `C3_Bond_Result_Research_Plan.md` | Questions, hypotheses, procedure | PLAN ONLY |
| `C3_Bond_Result_Evidence.md` | Expressiveness framework, audit tables, verdict template | FRAMEWORK ONLY |

When C3-exec starts, evidence artifacts append to Evidence doc; Plan remains frozen unless scope revision is explicitly approved.

**Plan review verdict (2026-07-30):** FROZEN — no Plan revision required; execution not started.

**C2 v1 baseline (input to C3, not re-litigated):**

---

# 0. Position in Architecture Evidence Chain

```text
Phase 2A     Contact lifecycle separation          [Complete]
Phase 2A.5   Contact architecture evidence         [Complete]
C1 v1        Boundary Capability                   [CLOSED]
C2 v1        Mechanical Endpoint                   [CLOSED — marginal]
C3           Bond → InteractionResult              [This document — PLAN ONLY]
```

**Frozen research boundary (upstream):**

```text
C1 Boundary Capability
    Geometry:       partially supported
    Discovery:      eligibility limitation identified

C2 Mechanical Endpoint
    Force endpoint: validated
    Response equivalence: unresolved
    Status:          marginal, CLOSED

C3 Bond Result
    Status:          OPEN
    Question only
```

**Downstream citation constraints (frozen):**

| Topic | Say | Do not say |
|-------|-----|------------|
| Contact | Lifecycle separation demonstrated | Contact Kernel complete |
| Proxy | Validated force endpoint; equivalence unresolved | Proxy replaces FEM boundary |
| Boundary (C1) | Geometry reachable; Discovery/ownership limits eligibility | Sphere geometry failure |
| Bond (C3) | Classification open | Bond already unified |

---

# 1. Question

> **Can Bond be treated as another instance within the Interaction lifecycle** (Discovery → Law → Result → Assembly), or does Bond require an independent mechanical path because of **topology persistence**, **history variables**, and **break events**?

This is an **architecture classification** question. C3 does **not** ask for a refactor design in the plan phase.

---

# 2. Known State (read-only inputs)

## 2.1 Contact path (validated)

```text
ContactDiscoveryFacts
        ↓
Contact Law (penalty plane)
        ↓
InteractionResult          (entity_a, entity_b, n, gap, f)
        ↓
interaction_assembly_apply
        ↓
sphere_f / node_f
```

**Established by Phase 2A / 2A.5:**

- Lifecycle is separable (Facts / Law / Adapter / Emit)
- `InteractionResult` channel exists and is stable
- Assembly is compatible with Contact-emitted Result
- BR2 Target CSV regression: hash match after Phase 2A reorganization

**Reference:** `Prototype/docs/Phase2A_Contact_Reorganization_Evidence.md`

## 2.2 Bond path (current implementation)

```text
bond_search_neighbor / bond_search_interface
        ↓
bond_create
        ↓
bond_compute_force         → sphere_f (direct write, action-reaction)
        ↓
force_mapping_proxy_to_tet → node_f
        ↓
bond_check_break           → BOND_BROKEN + event (not in Result)
```

**Bond-specific artifacts (present, not in InteractionResult):**

| Artifact | Location / role |
|----------|-----------------|
| Persistent topology | `bond_sphereA/B`, `bond_L0`, `bond_kn`, `bond_active` |
| Per-bond history | `bond_fn`, `bond_fs`, stretch state |
| Break event | `bond_check_break()` — state transition, not Result record |
| Bond id | bond index `b` in SoA |

**Reference implementation:** `bond/bond_force.c` — writes directly to `sphere_fx/y/z`; no `InteractionResult` append.

## 2.3 InteractionResult schema (frozen, ADR020 minimum)

Current fields per record (`include/interaction_result.h`):

```text
entity_a (type, id)
entity_b (type, id)
normal (nx, ny, nz)
gap
force (fx, fy, fz)
active
```

No bond-id, no stretch, no damage scalar, no break-event slot in v1 schema.

## 2.4 C2 constraint on any future Bond→Result path

C2 v1 established that the Proxy transmission chain must preserve:

- M1: endpoint identity (force on declared entity)
- M2: mapping conservation (ΣF_proxy ≈ ΣF_node)

Any C3 evidence that proposes Bond→Result→Assembly must eventually be judged against **equivalent or stricter** transmission audits — not assumed from Contact parity alone.

---

# 3. Hypotheses

## H-C3-A — Lifecycle isomorphism

Bond already has implicit stages mappable to Interaction lifecycle:

```text
Discovery     bond_search_* / bond_create
Mechanical Law bond_compute_force (spring + break criterion)
Force output  sphere_f (today) — could be Result (hypothesis)
Assembly      (today: direct write; hypothesis: via assembly_apply)
```

**If true:** Bond is another Interaction **instance**; current direct `sphere_f` write is implementation debt, not semantic necessity.

## H-C3-B — Topology / history specialization

Contact candidates are **transient** per step (discovery facts, no persistent bond id in Result).

Bond candidates are **persistent**:

```text
created → stretched → damaged → broken
```

Bond state survives across timesteps; break is a **discrete event** with topology change.

**If true:** Bond may **share Result output semantics** for instantaneous force, but cannot reuse Contact Candidate / Discovery model without a separate **persistent state model**.

## H-C3-null

Bond semantics (persistence + break + history) **exceed** what `InteractionResult` v1 expresses; Bond remains a **separate interaction family** with its own force path.

---

# 4. What C3 Does NOT Answer

| Question | Belongs to |
|----------|------------|
| Whether Bond **must** use InteractionResult | C3 classification (outcome TBD) |
| Whether Bond **must** enter Kernel | Post-C3 / implementation phase |
| How Bond state should be stored | Implementation phase |
| Whether Bond→Result changes fracture outcome | Separate validation (BR2 fracture drivers) |
| Whether Contact and Bond share one public interface | Post-classification design |
| Proxy Discovery eligibility | C1 (closed) |
| Proxy response equivalence | C2 (closed, unresolved) |
| H3-B full proof | Not C3 |

**Three independent axes (frozen):**

```text
C1 → Geometry Capability
C2 → Mechanical Endpoint
C3 → Interaction abstraction (Bond vs Contact Result semantics)
```

C3 does not depend on H3-B or C2 response equivalence.

---

# 4.1 InteractionResult v1 — ForceRecord vs StateRecord (plan observation)

Current `InteractionResult` v1 fields:

```text
entity_a, entity_b, normal, gap, force, active
```

This schema is closer to an **InteractionForceRecord** (instantaneous force transfer) than an **InteractionStateRecord** (persistent topology, history, irreversible transitions).

**Classification question for C3-A (do not preset “expand Result fields”):**

| Responsibility | Question | If yes |
|----------------|----------|--------|
| **A. Force transfer** | Does Result only carry `interaction → force → assembly`? | v1 schema likely sufficient for instantaneous Bond force |
| **B. State management** | Must Result carry history, damage, break events? | Requires separate **BondState** (or equivalent) layer — Case 2 |

C3 value: discriminate A vs B before any schema extension or adapter work.

---

# 5. Evidence Sub-Questions (proposed execution design — not executed)

C3 evidence, when executed, should be decomposed into three audits. **Plan only** — metrics and drivers are specified here; no runs in plan phase.

## 5.1 C3-A — Result expressibility

**Question:** Is `InteractionResult` sufficient to represent Bond mechanical output without information loss?

**Bond outputs today (per active bond `b`):**

| Quantity | Available | Maps to Result field? |
|----------|-----------|------------------------|
| Endpoint A | `bond_sphereA[b]` | `entity_a` (ENTITY_SPHERE) |
| Endpoint B | `bond_sphereB[b]` | `entity_b` (ENTITY_SPHERE) |
| Force vector | computed in `bond_compute_force` | `fx, fy, fz` |
| Normal direction | unit vector A←B | `nx, ny, nz` |
| Gap / stretch proxy | `L - bond_L0[b]` | `gap` (candidate) |
| Moment | none in v1 spring | N/A |
| Damage / broken | `bond_active`, break event | **no field in v1 Result** |
| Bond id | index `b` | **no field in v1 Result** |
| History (`bond_fn`, `bond_fs`) | per-step scalars | **no field in v1 Result** |

**C3-A decisive audit (see Evidence doc §4.4):** List Bond **minimal information closure**, then ask whether `InteractionResult` must express **output only** or also **history/state/break events**. This discriminates Case 1/2/3 before any migration.

**First C3-exec deliverable (read-only):** `Prototype/docs/C3_A_Result_Expressiveness_Audit.md`

Scope frozen to three sections only (see Evidence doc §4 — C3-A document scope):

1. Bond minimal mechanical closure
2. InteractionResult v1 mapping table (Instant / State / Event — no schema prescription)
3. Expressiveness gap statement

**C3-A forbidden:** modify Result schema, Bond adapter, `bond_*`, Assembly, BR2 fracture runs.

**Pass/fail not predefined.** Outcome informs Case 1/2/3 (§7).

## 5.2 C3-C — History / state compatibility (decisive; before C3-B)

**Question:** Is Bond’s core object **Force** or **Bond State**?

```text
Contact:  detect → force → disappear     (transient)
Bond:     create → accumulate history → break → topology change   (persistent)
```

| Interaction type | Memory model |
|------------------|--------------|
| Contact (Phase 2A) | Stateless per step (facts rediscovered; no bond id) |
| Bond | Stateful (L0, stretch history, break irreversible) |

**Sub-questions:**

1. Can break events remain **outside** Result (side channel) while force enters Result?
2. Does Assembly need bond-id to disambiguate multiple bonds on same sphere pair?
3. Does BR2 `bond_history` / `bond_check_break` CSV evidence require Result schema extension?

**Proposed audit (read-only):**

- Inventory break events in `Result/BR2_Target/bond_history.csv` vs Contact InteractionResult path
- Document whether **Shared Result + separate BondState** (Case 2) is minimally sufficient

**Gate:** C3-C follows C3-A; informs whether C3-B is meaningful.

## 5.3 C3-B — Assembly compatibility (hypothesis verification only; last)

**Question:** If Bond instantaneous force were written to a **temporary** `InteractionResult` and passed through `interaction_assembly_apply`, would `sphere_f` match direct `bond_compute_force`?

**Not:** migrate Bond to Result permanently. **Is:** virtual path comparison.

```text
Path A (baseline):  bond_compute_force → sphere_f → mapping → node_f
Path B (hypothesis): bond_compute_force → temporary Result → Assembly → sphere_f → mapping → node_f
```

**Proposed metrics:**

| ID | Metric | Definition |
|----|--------|------------|
| C3-Ba | `Δ_sphere_f` | max \|sphere_f^A − sphere_f^B\| over active bonds / spheres |
| C3-Bb | `Δ_node_f` | max \|node_f^A − node_f^B\| after mapping |
| C3-Bc | `action_reaction` | pairwise sum on bond endpoints ≈ 0 |

**C2 inheritance:** C3-B must not regress below C2 M2 conservation tolerance order-of-magnitude.

**Gates:**

- C3-B **blocked** until C3-A does not foreclose Result as force channel
- C3-B **blocked** until C3-C clarifies state side-channel vs Result extension
- Do **not** write Bond adapter before C3-A/C classification

**Constraint:** Single-step or short-window on frozen topology — no fracture/break mixing in v1 audit.

---

# 6. Proposed Procedure (plan only)

## Step 0 — Freeze inputs

```text
Bond implementation:     frozen (bond_force.c, bond_break.c, ...)
InteractionResult schema:  frozen (ADR020 v1)
Assembly:                  frozen (interaction_assembly.c)
Contact evidence:          Phase 2A frozen
Proxy endpoint evidence:   C2 v1 frozen
Fracture drivers:          reference only (BR2_Target), not modified
```

## Step 1 — C3-A expressiveness audit (read-only)

- Schema mapping table (§5.1)
- ForceRecord vs StateRecord classification (§4.1)
- List `expressibility_gap`
- **Deliverable:** `C3_A_Result_Expressiveness_Audit.md`
- No code change; no adapter

## Step 2 — C3-C history / state audit (read-only)

- Break event inventory from archived BR2 outputs
- Bond State vs Force centrality
- Case 1/2/3 discrimination input

## Step 3 — C3-B assembly equivalence (hypothesis verification — only if gated open)

- Temporary Result path vs direct `bond_compute_force`
- Compare Δsphere_f, Δnode_f, action-reaction
- **Not started in plan phase**; no permanent migration

## Step 4 — Classification statement

Select one of Case 1 / 2 / 3 (§7). Do **not** claim Kernel unification.

---

# 7. Possible Outcomes (classification only)

C3 does **not** conclude “Bond unified.” It concludes one of:

### Case 1 — Full lifecycle extension

```text
Bond can use InteractionResult
Conclusion:
    Interaction abstraction extends to Bond
    (persistent state still TBD)
```

### Case 2 — Shared Result, separate state

```text
Bond can emit force through InteractionResult
Bond retains independent topology / history / break model
Conclusion:
    Shared Result channel; separate state model
```

### Case 3 — Separate interaction family

```text
Bond semantics exceed Result v1 abstraction
Conclusion:
    Bond remains separate interaction family
    Contact/Bond unification not justified by evidence
```

**All three are valid C3 closures.** None implies Kernel complete.

---

# 8. Relation to H3-B and Kernel

C3 does **not** prove H3-B.

```text
H3-B = Geometry Capability ∧ Mechanical Endpoint
```

| Leg | Status (post C2) |
|-----|------------------|
| Geometry | partially supported (C1) |
| Mechanical | partially supported (C2 marginal) |

C3 addresses a **different axis**:

```text
Interaction Concept
        |
        +-- Contact instance     (lifecycle proven)
        |
        +-- Proxy endpoint       (force path partial)
        |
        +-- Bond instance        (open)
```

**Kernel question is deferred:** C3 may show Contact and Bond **could** share Result semantics; it does not prove they **should** share a Kernel API.

---

# 9. What C3 Does NOT Do (frozen)

- Modify `bond_search_*`, `bond_create`, `bond_compute_force`, `bond_check_break`
- Add Bond adapter to `interaction_contact.c`
- Change `InteractionResult` schema without separate ADR
- Change Assembly aggregation rules
- Use C3 plan to justify reopening C1 Discovery or C2 response equivalence
- Claim BR2 fracture correctness from classification alone

---

# 10. C3 Execution Gate (pre C3-exec)

All items must be confirmed before **进入执行模式**:

| Item | Status |
|------|--------|
| `include/interaction_result.h` snapshot frozen | Pending confirm |
| `bond/bond_force.c` snapshot frozen | Pending confirm |
| `bond/bond_break.c` snapshot frozen | Pending confirm |
| `Result/BR2_Target/bond_history.csv` sample available | Pending confirm |
| No-modify list (bond_*, Result schema, Assembly) | Frozen |
| Case 1/2/3 selection | TBD after C3-A/C |

**First exec step:** C3-A read-only audit → `C3_A_Result_Expressiveness_Audit.md`

---

# 11. Open Issues (plan phase)

| ID | Issue | Notes |
|----|-------|-------|
| O1 | Result schema extension | Deferred — C3-A may require ADR if gap non-empty |
| O2 | Break event channel | C3-C — side channel vs Result field |
| O3 | Interface vs neighbor bonds | `bond_search_interface` vs `bond_search_neighbor` — same Result? |
| O4 | BR2 regression baseline | Use `Result/BR2_Target/` read-only for history inventory |
| O5 | C3 execution drivers | Specified in §5; not implemented in plan phase |

---

# 12. Relation to Research Phases

```text
Phase 2A     Contact lifecycle separation     [Complete]
C1 v1        Boundary Capability              [CLOSED]
C2 v1        Mechanical Endpoint              [CLOSED — marginal]
C3           Bond Result classification       [PLAN ONLY — this document]
C3-exec      Bond Result evidence             [Not started]
```

**Method consistency:**

```text
Validate one boundary → freeze → attack next question
```

Same pattern as Phase 2A → C1 → C2. C3 plan defines the next boundary **before** any Bond migration.

---

# 13. Implementation Checklist (pre-execution)

1. [ ] Review plan against frozen `interaction_result.h` and `bond_force.c`
2. [ ] Confirm C3-A expressibility table with bond SoA fields
3. [ ] Confirm C3-C break inventory scope (BR2_Target read-only)
4. [ ] Confirm C3 Execution Gate (§10) snapshots
5. [ ] User approval: **进入执行模式**
6. [ ] C3-A read-only → `C3_A_Result_Expressiveness_Audit.md` (no adapter)
7. [ ] C3-C read-only (after C3-A)
8. [ ] C3-B hypothesis verification (only if gated open)

---

*Record date: 2026-07-30*  
*Mode: PLAN ONLY — no code, no migration, no Kernel claim*
