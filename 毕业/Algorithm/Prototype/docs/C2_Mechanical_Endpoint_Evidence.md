# C2 Mechanical Endpoint Evidence

## Status

```
Phase: C2 v1 (Mechanical Endpoint)
Status: CLOSED — 2026-07-30
Case:  BR2 Brazilian Disk (reference mesh/sphere setup)
Prior: C1 v1 CLOSED
Verdict: marginal
Purpose: Mechanical Endpoint — not Geometry capability, not Discovery repair
```

**C2 v1 verdict (frozen):**

```text
M1 Identity        PASS
M2 Transmission    PASS
M3 Reaction        PASS
M3 Field           FAIL
M3 Energy          FAIL
Overall label:     marginal
```

**Plan review verdict:** FROZEN — execution complete 2026-07-30. **Do not re-run M3 with adjusted discretization to chase PASS** — M3b/M3c failure is retained as architecture evidence.

**Execution order (frozen):**

```text
C2-Step1  M1 Identity          [COMPLETE]
C2-Step2  M2 Transmission      [COMPLETE]
C2-Step3  M3 Consistency (R1)  [COMPLETE — M3a PASS; M3b/M3c FAIL]
```

**Endpoint Injection Contract (O6):** Fixed force budget `F_total = 1000 N` (+y) per case; compare schemes only after identical budget.

**Reference endpoints (O1 revised):**

| Priority | Reference | Role |
|----------|-----------|------|
| Primary | **R1** direct `node_f` endpoint | M3 consistency |
| Secondary | **R3** archived BR2 | context only, not primary proof |

**Execution boundary (frozen):** Do **not** fix C1-exposed issues (Proxy Discovery exclusion, Builder, Boundary Completion, packing, Contact filter changes for geometry).

---

# 0. Position in Architecture Evidence Chain

```text
Phase 2A     Contact lifecycle separation          [Complete]
Phase 2A.5   Contact architecture evidence         [Complete]
C1 v1        Geometry / Discovery separation       [CLOSED]
C2 v1        Mechanical Endpoint           [CLOSED — marginal]
C3           Bond → InteractionResult              [Open, evidence insufficient]
```

**C1 frozen conclusion (input to C2, not re-litigated):**

```text
Geometry capability exists (B1 high)
        ↓
Discovery eligibility excludes Proxy-owned geometry (B2 low)
        ↓
Candidate A failure: Ownership / Discovery coupling
```

C2 does **not** answer whether Global Sphere lacks boundary geometry.

---

# 1. Question

> **Can Proxy serve as a valid Mechanical Endpoint** — i.e. can interaction forces applied at Proxy entities be transmitted through the existing Proxy/FEM mapping to produce consistent, auditable FEM response, while FEM retains kinematic control of specimen motion?

**C1 already answered:** “Is there a suitable geometric object near the boundary?” → proximity exists; Discovery policy blocks Candidate A.

**C2 must answer:** “Can that object (Proxy) be a **mechanics** object?”

**Not asked in C2:**

| Excluded | Belongs to |
|----------|------------|
| Boundary coverage / rim coverage | C1 (closed) |
| Discovery completeness / R_disc | C1 (closed) |
| Builder / Boundary Completion | Out of scope |
| Crack / self-contact / new free surfaces | Later Capability Matrix |
| Whether to enable Proxy in Contact Discovery | Policy change — not C2 evidence goal |
| Bond → InteractionResult | C3 |
| Contact Law correctness in isolation | Phase 2A (answered for Target path) |

**C2 scope chain:**

```text
InteractionResult (force/state at endpoint)
        ↓
Proxy Endpoint (entity identity)
        ↓
Proxy/FEM Mapping (force_mapping_proxy_to_tet)
        ↓
FEM response (node_f / field observables)
```

---

# 2. Hypothesis

## H-C2 (primary)

Under BR2-relevant loading, forces delivered to **Proxy** endpoints via the frozen Interaction → Assembly → Mapping path produce **consistent** FEM mechanical response equivalent to applying the same load budget through an accepted reference endpoint (e.g. direct node forces or documented reference path), within defined tolerances.

## H-C2-null

Proxy Endpoint path exhibits **identity errors** (force not on intended Proxy), **transmission errors** (mapping loss or wrong host tet), or **inconsistency** vs reference endpoint under comparable loading — indicating Proxy is not yet validated as Mechanical Endpoint.

## H-C2-disc (endpoint split)

Mechanical endpoint may differ from geometric discovery source (C1/C2 split):

```text
Geometry source  ≠  Mechanical endpoint   (allowed research position)
```

C2 tests **mechanics at Proxy**, not whether Discovery currently selects Proxy for Contact.

---

# 3. Existing Evidence (read-only context)

| Source | What it shows | C2 mapping |
|--------|---------------|------------|
| Phase 2A | Contact → InteractionResult → Assembly stable; BR2 CSV hash match | Transmission **channel** exists for Contact path |
| C1 B1/B2 | Geometry near boundary; Proxy excluded from Candidate A Discovery | **Not** a mechanical invalidation of Proxy |
| Candidate B Probe | Contact activates with FEM-node **geometry** source | Proves Law/Result path; **does not** validate Proxy mechanical endpoint |
| BR1.5 / BR2 Elastic / Bond PF | Proxy kinematics + mapping used in validated runs | **Indirect** — symbiotic interior / bond path, not plate Proxy endpoint |
| `force_mapping_proxy_to_tet.c` | Proxy sphere_f → node_f | **Object of study** for transmission |
| `bond_force.c` → `sphere_f` | Alternate force injection at spheres | Reference class, not identical to InteractionResult endpoint |

**Interpretation boundary:** Prior BR2/Bond success does **not** substitute for a dedicated Proxy **Interaction endpoint** audit.

---

# 4. Metrics

**Principle:** Phase 1 uses **comparative / conservation / identity** metrics. No absolute “Proxy is best” gate until reference baselines exist.

## 4.1 M1 — Endpoint identity

| ID | Metric | Definition |
|----|--------|------------|
| M1a | `F_proxy_capture` | Fraction of InteractionResult force magnitude accounted for on intended Proxy `sphere_f` after Assembly (before mapping) |
| M1b | `entity_match` | Result `entity_b` type/id matches intended Proxy sphere index |
| M1c | `leakage` | Force appearing on non-target spheres/nodes at same step |

**Question answered:** Does force actually land on the declared Proxy endpoint?

## 4.2 M2 — Transmission (Proxy → FEM)

| ID | Metric | Definition |
|----|--------|------------|
| M2a | `map_residual` | \|Σ node_f_from_proxy − Σ sphere_f_injected\| (or documented virtual-work equivalent) |
| M2b | `host_valid_rate` | Fraction of active Proxies with valid `hostTet` at force application |
| M2c | `load_path_trace` | Documented path: InteractionResult → sphere_f → barycentric weights → node_f |

**Question answered:** Does mapping transmit Proxy load without silent loss?

## 4.3 M3 — Consistency vs reference endpoint

| ID | Metric | Definition |
|----|--------|------------|
| M3a | `Δ_reaction` | Difference in global reaction / resultant vs reference endpoint under **same load budget** |
| M3b | `Δ_field` | Norm of difference in selected FEM observable (e.g. mid-plane stress, probe line) |
| M3c | `Δ_energy` | Kinetic / strain energy trajectory divergence vs reference (if quasi-static window) |

Reference endpoint candidates (to freeze before execution):

- **R1:** Direct `node_f` on boundary nodes (FEM control path)
- **R2:** Candidate B geometry source + same Interaction Law (geometry reference, not mechanical Proxy proof)
- **R3:** Documented BR2 archived baseline where applicable

**Question answered:** Is Proxy endpoint behavior **comparable** to an accepted reference under matched loading?

## 4.4 Output label (C2 v1 result)

```text
Proxy Mechanical Endpoint: marginal
for BR2-relevant Interaction loading (injection audit)
```

Qualitative mapping (applied):

- **validated:** M1 identity holds; M2 transmission within tolerance; M3 consistent with reference — **not met**
- **marginal:** identity/transmission OK; consistency sensitive to case or partial domain — **C2 v1 verdict**
- **not_validated:** identity or transmission fails — **not met** (M1/M2 passed)

---

# 5. Execution Results (M1 / M2 / M3)

**Drivers and artifacts:**

| Step | Tool | Output |
|------|------|--------|
| M1 | `proto_c2_m1` | `Result/C2_M1_Endpoint_Identity/` |
| M2 | `proto_c2_m2` | `Result/C2_M2_Transmission/` |
| M3 | `proto_c2_m3` | `Result/C2_M3_Consistency/` |

**Frozen case package (all steps):**

```text
Mesh:        disk_br15.msh (FEM IDs {1,3})
Spheres:     gen_global_spheres — 293 total, 198 Proxy
Mapping:     force_mapping_proxy_to_tet (unchanged)
Contact:     not used (injection-only audit)
F_budget:    1000 N (+y) per experiment (O6)
```

## Step 0 — Freeze case package

```text
Mesh:        disk_br15.msh (same as C1/BR2)
Loading:     ADR015 plate (reference only — C2 may use reduced load injection)
Proxy set:   host-classified Proxy spheres (frozen classification rule)
Mapping:     force_mapping_proxy_to_tet (unchanged during evidence gather)
Contact:     frozen Phase 2A path (no refactor)
```

## Step 1 — Identity audit (M1) — COMPLETE

Tool: `driver/driver_c2_m1_endpoint_identity.c` → `proto_c2_m1`  
Output: `Result/C2_M1_Endpoint_Identity/`

Setup: `disk_br15.msh` + `gen_global_spheres` (293 spheres, 198 Proxy) — **no BR2 loop**, no Contact, no mapping.

Path tested: `InteractionResult` → `interaction_assembly_apply` → `sphere_f[]`.

Force budget: `F_total = 1000 N` in +y per case (O6).

| Case | Targets | F_captured | Leakage | entity_match | Result |
|------|---------|------------|---------|--------------|--------|
| single_proxy | 1 Proxy | 1000 | 0 | yes | PASS |
| triple_proxy_budget | 3 Proxy | 1000 | 0 | yes | PASS |
| free_sphere_control | 1 Free | 1000 | 0 | yes | PASS |

**M1 interpretation (Step 1 only):**

- `ENTITY_SPHERE` + declared id → force lands on intended `sphere_f` with **F_proxy_capture = 1.0**, **zero leakage** to other Proxies.
- Assembly does **not** block Proxy ids (identity path works when Result targets Proxy).
- Does **not** prove mapping (M2) or equivalence to node endpoint (M3).
- Does **not** contradict C1: Discovery may still exclude Proxy from Contact **generation**; M1 tests **injection** path only.

**C2 PASS boundary (if M1–M3 eventually pass):** “Proxy can function as Mechanical Endpoint under tested loading path” — supports H3-B **mechanical leg only**; Geometry leg still has Discovery eligibility limits (C1).

**C2 FAIL boundary:** Would mean implementation not validated — does not prove Node endpoint superior.

## Step 2 — Transmission audit (M2) — COMPLETE

Tool: `driver/driver_c2_m2_transmission.c` → `proto_c2_m2`  
Output: `Result/C2_M2_Transmission/`

Setup: same as M1 (`disk_br15.msh`, 293 spheres, 198 Proxy).  
Path: `InteractionResult` → Assembly → `sphere_f` → `force_mapping_proxy_to_tet` → `node_f`.

Force budget: `F_total = 1000 N` in +y, equally split across 198 Proxy (`~5.05 N` each).

| Metric | Value |
|--------|-------|
| ΣF_proxy (before mapping) | (0, 1000, 0) N |
| ΣF_node (after mapping) | (0, 1000, 0) N |
| Conservation err_mag | 1.59e-12 |
| hostTet valid rate | 100% (0 invalid) |
| weight sum error (max / mean) | 3.33e-16 / 5.94e-17 |

| Check | Result |
|-------|--------|
| M2a force conservation | PASS |
| M2b host validity | PASS |
| M2c path trace (5 samples) | PASS |
| **M2 overall** | **PASS** |

**M2 interpretation (Step 2 only):**

- Proxy → FEM mapping **conserves force budget** under tested injection.
- All 198 Proxy have valid hostTet; barycentric weights sum to 1 within machine epsilon.
- Sample path trace auditable: `sphere_id → host_tet → weights → node_ids → node contributions`.
- Does **not** prove FEM response or equivalence to R1 node endpoint (M3).
- Does **not** prove Contact/Discovery path — injection only, same boundary as M1.

## Step 3 — Consistency audit (M3) — COMPLETE

Tool: `driver/driver_c2_m3_consistency.c` → `proto_c2_m3`  
Output: `Result/C2_M3_Consistency/`

Setup (frozen): same `disk_br15.msh`, 293 spheres; top band `y >= RD - BAND_HALF`; `F_total=1000N` +y; short ramp (`T_ramp=1ms`, `DT=1e-8`, 150k steps); bottom band fixed.

| Case | Endpoint path | Load carriers |
|------|---------------|---------------|
| R1 | Direct `node_f` | 54 top-band nodes, equal Fy |
| Proxy | InteractionResult → Assembly → mapping | 8 top-band Proxy spheres, equal Fy |

| Metric | R1 | Proxy | Δ (rel) | Result |
|--------|-----|-------|---------|--------|
| M3a reaction_bottom (stable) | 996.4 N | 996.2 N | 0.02% | PASS |
| M3b uy_center | 5.49e-6 m | 7.97e-6 m | 45% | FAIL |
| M3b uy_top | 1.16e-5 m | 1.63e-5 m | 41% | FAIL |
| M3c strain energy (stable) | 4.01e-3 J | 6.39e-3 J | 59% | FAIL |

**M3 interpretation:**

- Global reaction (M3a) is consistent between R1 and Proxy — transmission + equilibrium hold at resultant level.
- Field and strain energy diverge (M3b/M3c): R1 and Proxy used **different boundary load discretization** — 54 top-band nodes vs 8 top-band Proxy spheres with barycentric mapped load clouds. Total force matched; spatial support did not.
- M3 therefore measures **endpoint transmission + load discretization mismatch** jointly — the discretization variable is **not eliminated** in C2 v1.
- **M3 overall: FAIL** for response equivalence — does not prove Proxy ≡ R1 boundary endpoint.
- Does **not** negate M1/M2; does **not** prove Proxy unusable; does **not** prove H3-B; does **not** justify Discovery policy change.

**Frozen explanation (architecture):**

```text
Force transmission:        PASS (M1 + M2 + M3a)
Mechanical equivalence:    NOT ESTABLISHED (M3b + M3c)
```

Proxy has been shown to be a **valid force-receiving endpoint**. It has **not** been shown to be an **equivalent substitute** for direct FEM boundary-node loading under the tested discretization.

## Step 4 — Endpoint Statement

See §6 (filled). C2 v1 **CLOSED**.

---

# 6. Endpoint Statement (C2 v1 — frozen)

> Under tested BR2-relevant load injection (`disk_br15.msh`, `F_total = 1000 N` +y, top boundary band), Proxy **does** function as a **validated force-receiving Mechanical Endpoint** through the frozen path InteractionResult → Assembly → `sphere_f` → `force_mapping_proxy_to_tet` → `node_f`: identity holds (M1), transmission conserves force (M2), and global reaction matches R1 within 0.02% (M3a).
>
> Proxy **does not** function as a **validated equivalent substitute** for direct FEM boundary-node endpoint under the tested pairing: field probes and strain energy diverge from R1 (M3b/M3c FAIL). C2 v1 label: **`marginal`**.

**What C2 v1 establishes:**

| Claim | Status |
|-------|--------|
| Proxy endpoint identity path is correct | Yes (M1) |
| Proxy-to-FEM mapping preserves applied force transmission | Yes (M2) |
| Proxy produces FEM reaction consistent with R1 under matched total load | Yes (M3a) |
| Proxy produces field/energy response equivalent to R1 boundary endpoint | No (M3b/M3c) |
| Proxy should replace FEM boundary nodes without further evidence | **Not claimed** |

**Not claimed:**

- Proxy should be enabled in Contact Discovery (C1 policy question)
- Global Sphere geometry is sufficient for Candidate A (C1 closed separately)
- H3-B is fully validated
- Proxy is unusable as an endpoint (M3 failure is discretization-confounded)
- BR2 physical response is already consistent with Proxy plate loading

**C2 v1 does not authorize:** modifying Proxy classification, Discovery, Boundary Completion, Mapping weights, or Contact `gap_tol` based on M3 field/energy FAIL.

---

# 7. Relation to H3-B

```text
H3-B = Geometry Capability ∧ Mechanical Endpoint
```

| Leg | Source | C2 v1 status |
|-----|--------|--------------|
| Geometry Capability | C1 | **Partially supported** — B1 high; B2 low (Discovery eligibility excludes Proxy-owned geometry) |
| Mechanical Endpoint | C2 | **Partially supported** — identity + transmission validated; equivalence to R1 boundary endpoint not demonstrated |

```text
H3-B (updated after C2 v1)
 |
 +----------------+----------------+
 |                                 |
Geometry (C1)                  Mechanical (C2)
partially supported            partially supported
B1 high, B2 low                M1/M2/M3a PASS; M3b/M3c FAIL
Discovery limits Proxy         marginal — not equivalent to R1
```

**Mechanical leg wording (frozen):**

> Proxy satisfies endpoint identity and force transmission requirements, but mechanical equivalence to direct FEM boundary endpoint has not been demonstrated under C2 v1 test conditions.

C2 v1 **does not** prove H3-B fully validated. C2 v1 **does not** prove Node/Face endpoint superior — only that equivalence was not established under tested discretization.

**Future refinement (not in scope for C2 v1 close):** C2.1 Matched Discretization — same spatial support, same number of load points, same force moment between R1 and Proxy; then re-compare field/energy. This is optional follow-up, not a blocker for closing C2 v1.

---

# 8. What C2 does NOT do (frozen)

- Modify `boundary_builder` to admit Proxy in Contact Discovery
- Enable Boundary Completion to “fix” C1 B2
- Change packing / SPACING / coverage
- Change Contact Law or `gap_tol` to compensate
- Claim Contact “fixed” or “broken” — C2 is endpoint mechanics only

---

# 9. Resolved Issues (execution)

| ID | Issue | Resolution |
|----|-------|------------|
| O1 | Reference endpoint | **R1** primary; R3 context only |
| O6 | Force budget invariance | **Frozen:** F_total = 1000 N per experiment |
| O2 | Minimal driver vs full BR2 | **Resolved:** `proto_c2_m1/m2/m3` injection-only drivers |
| O3 | Plate vs force injection | **Resolved:** direct force injection; plate is BR2 context only |
| O4 | Candidate B as reference | Not used for M3; geometry reference only |
| O5 | Absolute tolerances | M3a: 5% reaction; M3b/M3c: 10% field/energy (documented in drivers) |

---

# 10. Frozen Scope (C2 v1 — closed)

```text
C2 Mechanical Endpoint v1

Case:           BR2 Brazilian Disk (disk_br15.msh, IDs {1,3})
Interaction:    Force injection (not full BR2 Contact loop)
Endpoint:       Proxy (sphere_f + mapping) vs R1 (node_f)

Measure:
    M1 Endpoint identity          PASS
    M2 Transmission               PASS
    M3 Consistency vs R1          M3a PASS; M3b/M3c FAIL

Verdict:        marginal
Status:         CLOSED

Artifacts:
    Result/C2_M1_Endpoint_Identity/
    Result/C2_M2_Transmission/
    Result/C2_M3_Consistency/
    This document

Not modified during C2 v1:
    C1 conclusions
    Discovery ownership policy
    Builder / Completion
    Mapping / Proxy classification / Contact
    Bond / C3
```

---

# 11. Relation to Research Phases

```text
Phase 2A     Contact lifecycle separation     [Complete]
C1 v1        Boundary Capability              [CLOSED]
C2 v1        Mechanical Endpoint              [CLOSED — marginal]
C3           Bond Result                      [OPEN — do not start until C2 frozen]
```

**Architecture evidence chain (frozen):**

```text
Phase 2A   Contact lifecycle           ✅
C1         Boundary Capability       CLOSED (geometry exists; Discovery blocked)
C2         Mechanical Endpoint       CLOSED (marginal)
C3         Bond Result               OPEN
```

---

*Record date: 2026-07-30*  
*Mode: Execution complete — C2 v1 CLOSED*

---

## 实施检查清单（C2 v1）

1. [x] 冻结参考端点 R1 为主、R3 为上下文
2. [x] 冻结力预算不变性 O6
3. [x] 实现 M1 Identity 审计（`proto_c2_m1`）
4. [x] 实现 M2 Transmission 审计（`proto_c2_m2`）
5. [x] 实现 M3 与参考端点对比（`proto_c2_m3`）
6. [x] 填写 Endpoint Statement（§6）
7. [x] 明确不修改 C1 暴露的 Discovery/Builder 问题
8. [x] 更新 H3-B Mechanical leg 为 partially supported
9. [x] 冻结 C2 v1 verdict: marginal — 不追 M3 PASS
