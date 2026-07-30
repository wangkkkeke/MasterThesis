# C3-A — Bond Result Expressiveness Audit

## Status

```
Phase: C3-A (read-only)
Status: COMPLETE — 2026-07-30
Mode:  Classification only — no code, no adapter, no schema change
Input: Frozen snapshots (see §0)
Next:  C3-C History/State Compatibility (gate — not started)
```

**Execution Gate (confirmed at audit time):**

| Item | Snapshot | Status |
|------|----------|--------|
| `include/interaction_result.h` | ADR020 v1 | Confirmed |
| `bond/bond_force.c` | Stage 6 freeze | Confirmed |
| `bond/bond_break.c` | G6-5 | Confirmed |
| `include/proto_soa.h` (bond SoA) | bond_* fields | Confirmed |
| `assembly/interaction_assembly.c` | entity_b deposit | Confirmed |
| `Result/BR2_Target/curve/bond_history.csv` | aggregate counts | Confirmed (read-only sample) |

**Forbidden items respected:** no `interaction_result.h` change, no adapter, no `bond_*` / Assembly change, no BR2 fracture run, no Kernel claim.

---

# 1. Bond Minimal Mechanical Closure

Inventory from frozen implementation (`proto_soa.h`, `bond_create.c`, `bond_force.c`, `bond_break.c`).

## 1.1 Endpoint (topology anchor)

| Item | Storage | Source |
|------|---------|--------|
| Sphere A | `bond_sphereA[b]` | Set at bond search/create |
| Sphere B | `bond_sphereB[b]` | Set at bond search/create |
| Bond index | `b` (0 … `bond_num-1`) | Persistent identity |

## 1.2 Instantaneous mechanical state (per step, recomputable)

| Item | Storage / derivation | Role |
|------|---------------------|------|
| Current length `L` | `sqrt(dx²+dy²+dz²)` from sphere positions | Geometry |
| Direction `n` | `(dx,dy,dz)/L` | Force direction |
| Stretch | `L - bond_L0[b]` | Drives normal force |
| Normal force scalar `Fn` | `bond_kn[b] * stretch` → `bond_fn[b]` | Law output |
| Shear force scalar `Fs` | `bond_fs[b]` (v1 spring: always 0) | Law output |
| Force vector on A | `(-Fn*n)` → `sphere_fx/y/z[a]` | Mechanical output |
| Force vector on C | `(+Fn*n)` → `sphere_fx/y/z[c]` | Mechanical output (action-reaction) |

## 1.3 Persistent topology / law parameters (created once, updated only by break)

| Item | Storage | Role |
|------|---------|------|
| Rest length `L0` | `bond_L0[b]` | Reference geometry |
| Normal stiffness | `bond_kn[b]` | Law parameter |
| Shear stiffness | `bond_ks[b]` | Law parameter (unused in v1 normal spring) |
| Tensile strength | `bond_ft[b]` | Break criterion threshold |
| Active class | `bond_active[b]` | `BOND_INACTIVE` / `BOND_ACTIVE` / `BOND_BROKEN` |

## 1.4 History variables (accumulated / frozen)

| Item | Storage | Role |
|------|---------|------|
| Latest `Fn`, `Fs` | `bond_fn[b]`, `bond_fs[b]` | Per-step scalars; used by break check |
| Break step | `bond_break_step[b]` | Frozen at first break (`-1` if never) |
| Break force | `bond_break_force[b]` | `Fn` at first break; frozen |

## 1.5 Damage / break event

| Item | Mechanism | Notes |
|------|-----------|-------|
| Damage scalar | **Not stored** | Failure is threshold on `Fn > bond_ft` with `stretch > 0` |
| Break event | `bond_check_break(step)` | Sets `BOND_BROKEN`, writes `break_step` / `break_force`, zeros `fn/fs` |
| Irreversibility | `BOND_BROKEN` permanent | Never returns to `BOND_ACTIVE` |

## 1.6 External audit channel (not in bond SoA)

`Result/BR2_Target/curve/bond_history.csv` records **aggregate** bond population counts by type (PP/PF/FF) and alive/broken — not per-bond Result records.

---

# 2. InteractionResult v1 Expressiveness Mapping

**Frozen schema** (`interaction_result.h`):

```c
interaction_id
entity_a_type, entity_a_id
entity_b_type, entity_b_id
nx, ny, nz
gap
fx, fy, fz
active
```

**Semantic role (audit classification):** v1 is an **InteractionForceRecord** — one directed force record per interaction instance per step — not a **InteractionStateRecord**.

## 2.1 Item-by-item mapping

| Bond information | Maps to Result v1? | Class | Notes |
|------------------|-------------------|-------|-------|
| Endpoint A (`sphereA`) | **Yes** | Instant | `entity_a` = `ENTITY_SPHERE` + id |
| Endpoint B (`sphereB`) | **Yes** | Instant | `entity_b` = `ENTITY_SPHERE` + id |
| Force vector (single side) | **Yes** | Instant | `fx, fy, fz` — one vector per record |
| Direction `n` | **Yes** | Instant | `nx, ny, nz` |
| Stretch / length gap | **Partial** | Derived | `gap` slot *could* hold `L - L0`; Contact uses `pen` — **semantics differ** |
| `interaction_id` | **Partial** | Persistent | Field exists; no bond-id convention today |
| Bond index `b` | **No** | Persistent | Not representable |
| `L0` | **No** | Persistent | Law geometry |
| `kn`, `ks`, `ft` | **No** | Persistent | Law parameters |
| `bond_fn`, `bond_fs` (history) | **No** | State | Per-bond scalars across steps |
| `bond_active` (ACTIVE/BROKEN) | **Partial** | State | `active` int exists; no `BROKEN` vs `INACTIVE` encoding |
| Damage | **No** | State | Not in bond SoA as scalar |
| Break event (step, force) | **No** | Event | Side channel only (`bond_break_*`) |
| Paired action-reaction on **both** spheres | **Partial** | Instant | See §2.2 |

## 2.2 Assembly coupling constraint (read-only observation)

`interaction_assembly_apply` deposits force on **`entity_b` only** (plus boundary reaction stat on `entity_a` when `ENTITY_BOUNDARY`).

`bond_compute_force` writes **opposite** forces to **both** `sphereA` and `sphereB`.

Therefore, even for instantaneous force, a single Result record per bond does **not** by itself reproduce Bond’s dual-endpoint deposit under **current** Assembly semantics. This is an **expressiveness + assembly-role** gap, not a missing scalar field alone.

**C3-A does not prescribe** a fix (second record, symmetric Assembly, etc.). Noted for C3-B gate only.

## 2.3 Contact reference (why Result v1 fits Contact)

Contact emit (`interaction_contact.c`): one record per contact, `entity_b` = target sphere, force on `entity_b` via Assembly — **aligned** with Assembly contract.

Bond: intrinsic **two-body** action-reaction — **not aligned** with unidirectional `entity_b` deposit without additional convention.

---

# 3. Expressiveness Gap

## 3.1 What Result v1 **can** express (audit conclusion)

```text
Result v1 can express, for a single directed interaction instance per step:

    - Typed endpoint pair (entity_a, entity_b)
    - Unit normal / direction (nx, ny, nz)
    - A scalar gap-like measure (gap) — semantics overloaded vs Bond stretch
    - One force vector (fx, fy, fz)
    - A boolean active flag (active)
```

Equivalently:

> **Result v1 is sufficient to carry an instantaneous interaction force message** between two typed entities, in the same sense Contact already uses it.

## 3.2 What Result v1 **cannot** express (audit conclusion)

```text
Result v1 cannot express, without external state:

    - Persistent bond topology identity (bond index b)
    - Rest length and law parameters (L0, kn, ks, ft)
    - Accumulated history (fn/fs trajectories)
    - Irreversible break state machine (ACTIVE → BROKEN)
    - Discrete break events (step, break_force)
    - Implicit damage evolution (no damage field exists)
    - Dual-endpoint force deposit semantics under current Assembly (see §2.2)
```

Equivalently:

> **Persistent topology, history, and break events belong outside Result v1** in the frozen implementation. They live in Bond SoA and driver-side CSV channels today.

## 3.3 Responsibility split (classification input — not a design prescription)

| Layer | Responsibility (audit) |
|-------|------------------------|
| **InteractionResult v1** | Instantaneous mechanical exchange message (force + direction + endpoints + active) |
| **BondState** (conceptual) | Persistent topology, law params, history, break events, irreversible `bond_active` |

This audit **does not** conclude that Result schema must be extended. It concludes that **state and events are structurally outside** the current Result v1 fields.

---

# 4. Preliminary Classification Input (for C3-C gate)

**C3-A alone does not close C3.** Preliminary input to Case selection:

| Case | C3-A support |
|------|----------------|
| **Case 1** — Full lifecycle in Result | **Weak** — history/break/topology not expressible in v1 |
| **Case 2** — Shared Result + separate BondState | **Strong** — instantaneous force fits Result; persistent/event data in Bond SoA |
| **Case 3** — Separate interaction family | **Possible** if C3-C shows force semantics inseparable from state — **not decided in C3-A** |

**Recommended next step:** C3-C History/State Compatibility (read-only) — confirm whether break/history can remain a side channel while force uses Result.

**Explicitly deferred:** C3-B temporary transmission test; schema extension; adapter implementation; Kernel claims.

---

# 5. Artifacts

| Artifact | Path |
|----------|------|
| This audit | `Prototype/docs/C3_A_Result_Expressiveness_Audit.md` |
| Plan / framework | `C3_Bond_Result_Research_Plan.md`, `C3_Bond_Result_Evidence.md` |
| Code snapshots | `interaction_result.h`, `bond_force.c`, `bond_break.c`, `interaction_assembly.c` |
| BR2 sample | `Result/BR2_Target/curve/bond_history.csv` (aggregate only) |

---

*Audit date: 2026-07-30*  
*Mode: C3-A read-only complete — no code modified*
