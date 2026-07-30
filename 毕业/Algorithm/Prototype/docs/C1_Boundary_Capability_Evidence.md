# C1 Boundary Capability Evidence

## Status

```
Phase: C1 Boundary Capability v1
Status: CLOSED (Evidence complete)
Case:  BR2 Brazilian Disk + ADR015 Plate Loading Corridor
Interaction: Plate Contact only
Representation: Global Sphere (gen_global_spheres packing)
Purpose: Geometry Capability — not Contact refactor, not Proxy mechanics
Code Change: None (read-only diagnostics)
```

```text
C1 Boundary Capability v1

Step 1  Existing Geometry Evidence     COMPLETE
Step 2  B1 Reachability                COMPLETE
Step 3  B2 Discovery Audit             COMPLETE
        Capability Statement           COMPLETE

Open (out of v1 scope):
        O2 Normal error
        O3 refinement sweep
        C2 Mechanical Endpoint
```

**Execution boundary (frozen):** No changes to Contact, Proxy, Builder, Boundary Completion, packing parameters, or tolerance tuning.

---

# 1. Question

> For the current BR2 Plate Interaction, does the **Global Sphere Representation** possess sufficient **geometric capability** to serve as the Boundary Geometry input to Contact Discovery?

**Not asked here:**

| Excluded question | Belongs to |
|-------------------|------------|
| Can Contact Law compute force? | Phase 2A (answered: yes) |
| Can Proxy transfer load to FEM? | C2 Mechanical Endpoint |
| Should Bond use InteractionResult? | C3 |
| How to fix Boundary / Builder / Completion? | Out of C1 scope |

**C1 scope chain:**

```text
Geometry Representation
        ↓
Boundary Discovery Capability
        ↓
Contact Candidate Completeness
```

---

# 2. Hypothesis

## H-C1 (primary, geometry-only)

Under BR2 disk + plate loading corridor, the current Global Sphere packing (regular lattice + cull outside `Rd−R`) provides **adequate** geometric support for boundary interaction discovery.

## H-C1-null (alternative)

The representation is **marginal** or **insufficient**: loading-corridor coverage remains low and/or normalized gap / protrusion do not improve under spacing refinement.

## H-C1-disc (discovery split)

Geometry may be reachable (B1 high) while Discovery filters exclude candidates (B2 low). B1/B2 audit **not yet run** — see §5.

---

# 3. Existing Evidence

## 3.1 Geometry Representation (frozen case package)

```text
Representation:  Global Sphere
                 (regular lattice + cull outside Rd−R;
                  same rule as gen_global_spheres)

Case:            BR2 Brazilian Disk
                 mesh: gmsh/brazilian/disk_br15.msh

Interaction:     Plate Contact (ADR015 rigid-plate loading)

Region:          Loading Boundary / Rim
                 (circumferential exterior faces;
                  top/bot plate corridor: |y| ≥ Rd−SPACING = 0.045 m)

Diagnostic tool: tools/br_capability_diagnosis.py (read-only)
Output dir:      Result/BR_Capability_Diagnosis/
Run date:        archived (summary.md on disk)
```

### Packing parameters (frozen)

| Parameter | Value |
|-----------|-------|
| `Rd` | 0.050 m |
| `SPACING` | 0.005 m |
| `R` | 0.0025 m (`0.5 × SPACING`) |
| Total spheres | 293 (Proxy=198, Free=95) |
| Exterior faces | 1528 (rim=384, through-thickness=1144) |
| Cover radius (face covered if centroid within) | `1.5 × R` = 0.00375 m |
| Boundary-layer band | `|sd_center| ≤ 2R` → 55 spheres |

---

## 3.2 BR_Capability_Diagnosis — C1-A metrics (archived)

Source files: `summary.md`, `ownership_summary.csv`, `accuracy_per_sphere.csv`, `accuracy_boundary_layer.csv`, `coverage_per_face.csv`.

### 3.2.1 Coverage

| Metric | Value | C1 ID | Notes |
|--------|------:|-------|-------|
| `C_all` — all exterior faces | 43.85% | — | Includes z-faces; spheres at z=0 |
| `C_rim` — rim (loading-relevant class) | **28.65%** | A1 | 384 faces |
| `C_top` — top plate corridor (`y ≥ 0.045`) | **25.00%** | A2 | 24 faces |
| `C_bot` — bottom plate corridor (`y ≤ −0.045`) | **25.00%** | A2 | 24 faces |
| Through-thickness (z) faces | 48.95% | — | Not primary for plate loading |

**Interpretation (observational, not PASS/FAIL):**

> Current Global Sphere Representation exhibits **limited boundary geometric coverage** under the BR2 plate loading corridor. Approximately three quarters of loading-corridor exterior faces have no sphere within cover radius at this packing scale.

This does **not** by itself prove representation class failure — refinement (SPACING sweep) not yet run (Open Issue O3).

### 3.2.2 Accuracy / normalized gap

Definition: `e = signed_distance(sphere_center, FEM_exterior) + R`  
(`e ≈ 0` touch; `e < 0` retracted inside; `e > 0` protrudes outside)

| Population | n | mean\|e\| | RMS | RMS/SPACING | mean\|e\|/R | max protrusion | max protrusion/R |
|------------|--:|----------:|----:|------------:|-------------:|---------------:|-----------------:|
| All spheres | 293 | 1.33e-2 m | 1.66e-2 m | — | 5.32 | 1.50e-2 m | 6.0 |
| Boundary-layer only | 55 | 2.62e-3 m | 3.36e-3 m | **0.671** | **1.05** | 5.00e-3 m | **2.0** |
| BL p95 \|e\| | 55 | — | — | — | p95=**2.0** (in R units) | — | — |

C1 mapping: A3 (`η_g`), A5 (`η_p`). Boundary-layer RMS ≈ O(SPACING); interior spheres dominate global error tail.

**Interpretation:**

- Where boundary-layer spheres exist, signed-distance error is **scale-consistent** (RMS/SPACING ≈ 0.67, mean\|e\|/R ≈ 1.05).
- Protrusion tail on boundary layer: max `e/R = 2.0` (5 mm absolute at R=2.5 mm) — partial A5 evidence.
- Low rim coverage means large exterior regions have **no local sphere** to bound gap; global sphere statistics understate uncovered-boundary gap.

### 3.2.3 Ownership (boundary-layer identity)

| Mode | Count | Fraction |
|------|------:|---------:|
| Proxy | 32 | 58.2% |
| Free | 23 | 41.8% |

Loading-corridor boundary-layer split: top BL Proxy/Free = 2/2; bot = 2/2.  
Near-loading spheres (`|y| ≥ 0.0425`): n=14, Proxy=4, Free=10.

**Interpretation:** Mixed Proxy/Free on loading periphery. Ownership alone does not establish geometry insufficiency; it flags that Contact Discovery path (`MOTION_FREE` filter) may interact with geometry distribution — **B2 audit required** before attributing to representation.

### 3.2.4 Metric availability (Step 1 inventory)

| Metric | Status |
|--------|--------|
| Coverage (rim / corridor) | **Archived** |
| Accuracy / signed distance | **Archived** |
| RMS normalized error (BL) | **Archived** |
| Ownership Proxy/Free | **Archived** |
| Gap distribution (p95 on uncovered faces) | **Partial** — per-face `dist_to_sphere` in CSV; B1 will quantify |
| Normal error `θ_n` | **Missing** — not in current script (O2) |
| Protrusion tail (BL) | **Partial** — max e/R=2.0 archived |

---

## 3.3 Previous BR2 observations (context only)

These runs are **not** C1-A geometry metrics; they provide chain context. Do not mix Candidate B geometry into Global Sphere C1 totals.

| Observation | Source | C1 relevance |
|-------------|--------|--------------|
| **Candidate A (VS-1.6):** R2 FAIL; `gap_tol=0`; `active=0`; `min_gap ≈ 2.52–2.60 mm` | `Target_BR2_Vertical_Slice_Design.md`, ADR_INDEX | Consistent with large geometric gap between Free-sphere exterior and plate; **indirect** — not yet decomposed into B1 vs B2 |
| **Candidate B Probe:** RQ-M1 PASS at t=0 via FEM-node virtual reps (`geom_source=1`) | `Round2.1_Candidate_B_Probe_Evidence.md` | Contact **Law/Result path works** when geometric source is FEM exterior nodes, **not** Global Sphere exterior |
| **Phase 2A:** BR2 Target CSV hash match after Contact reorganization | `Phase2A_Contact_Reorganization_Evidence.md` | Rules out Contact Law / Assembly as root cause of Candidate A gap |
| **BR2 Target VERDICT FAIL** | `Result/BR2_Target_Compare/Target/report/` | Pre-existing; not introduced by C1 or Phase 2A |

**Observational link (not a Decision):**

Candidate A failure and low rim coverage are **directionally consistent**, but C1 requires B1 (geometry reachability without filters) before attributing failure to representation vs Discovery policy.

---

# 4. Geometry Capability (C1-A — from archived diagnosis)

## 4.1 Coverage

See §3.2.1. Loading corridor coverage **C ≈ 25%** (top and bottom symmetric).

## 4.2 Gap (normalized)

See §3.2.2. Boundary-layer: `mean|e|/R ≈ 1.05`, `p95|e|/R = 2.0`.  
Face-level gap-to-surface on loading corridor: **B1 archived** (§5.1). Distinct from Step 1 center-based coverage.

## 4.3 Protrusion

Boundary-layer max protrusion: **5.0 mm** (`2.0 × R`).  
Global max (all spheres): **15.0 mm** (`6.0 × R`) — includes interior-offset spheres, not loading-local.

## 4.4 Normal error

**Not measured** in `br_capability_diagnosis.py`. BR2 loading rim is predominantly flat in the plate-loading sense; `θ_n` deferred (O2). Not blocking Step 1 archive.

---

# 5. Geometry Reachability & Discovery (C1-B)

## 5.1 B1 — Geometry Reachability Audit

**Status: COMPLETE** (read-only; no Contact / Builder changes)

Tool: `tools/c1_b1_geometry_reachability.py`  
Output: `Result/C1_B1_Geometry_Reachability/`

### Method

```text
FEM loading-corridor rim face centroid (sample point)
              |
              v
nearest Global Sphere surface (min over all 293 spheres)
              |
              v
gap_geo  (unsigned distance; no gap_tol, no Contact Law)
eta_g    = gap_geo / R
```

Population: rim faces with `|y| ≥ plate_band` (`plate_band = Rd − SPACING = 0.045 m`).  
n = **48** (top=24, bot=24). Symmetric top/bot.

**Not measured here:** plate-to-sphere gap (Candidate A `min_gap`); MOTION_FREE; x-band; Discovery predicates.

### B1-1 Reachability rates

| Population | n | R_geo (η_g < 1) | R_geo (η_g < 2) | R_geo (η_g < 3) |
|------------|--:|----------------:|----------------:|----------------:|
| loading_corridor | 48 | **75.0%** | **100%** | **100%** |
| top_corridor | 24 | 75.0% | 100% | 100% |
| bot_corridor | 24 | 75.0% | 100% | 100% |
| rim_all | 384 | 64.6% | 100% | 100% |

η_g bands are **not** PASS/FAIL gates; they report geometric proximity in R units.

### B1-2 Gap distribution (loading corridor)

| Stat | gap (m) | η_g = gap/R |
|------|--------:|------------:|
| mean | 2.03e-3 | 0.81 |
| p50 | 1.91e-3 | 0.77 |
| p95 | 3.80e-3 | 1.52 |
| max | 3.80e-3 | 1.52 |

Artifacts: `b1_summary.csv`, `face_gap_distribution.csv`, `loading_face_reachability.csv`, `b1_summary.md`.

### B1 interpretation (observational, not verdict)

1. **B1 ≠ Step 1 Coverage.** Step 1 `C_corridor ≈ 25%` uses sphere-**center** within `1.5R` of face centroid. B1 uses sphere-**surface** gap; **75%** of loading-corridor faces have `η_g < 1`. Same boundary, different geometric question.

2. **B1 ≠ Candidate A `min_gap`.** Candidate A reports Free-sphere-to-**plate** gap (~2.52–2.60 mm at `gap_tol=0`). B1 reports FEM-exterior-to-nearest-sphere-surface (~1.9–3.8 mm on corridor centroids). Not directly comparable without plate geometry and Discovery entity set.

3. **Accuracy vs reachability split holds.** Boundary-layer sphere accuracy (§3.2.2) describes error **where spheres exist**; B1 describes whether **loading faces** have a nearby sphere surface. Both can be true: good local fit + incomplete sampling resolution under current packing rule.

4. **No Discovery attribution yet.** B1 does not test whether Contact would find these spheres. B2 required.

## 5.2 B2 — Discovery Completeness Audit

**Status: COMPLETE** (static; no BR2 runtime)

Tool: `tools/c1_b2_discovery_audit.py`  
Output: `Result/C1_B2_Discovery_Audit/`

### Method

```text
B1 loading-corridor face sample
        +
nearest_sphere_id (from B1)
        +
Candidate A builder predicates:
    MOTION_FREE && x in [-Rd, Rd]
        +
rep-path x-band (interaction_contact_sphere_plane_rep)
```

Rep/FEM-node path **excluded** from C1 v1 (Global Sphere Free only).

Geo denominator: faces with `η_g < 2` (aligned with B1 `R_geo(η<2)`).

### B2-1 Discovery completeness

| Metric | Value |
|--------|------:|
| n loading-corridor faces | 56 |
| N_geo (η_g < 2) | 56 |
| N_found (Discovery exposes nearest provider) | **0** |
| **R_disc** | **0%** |
| Candidate A rep spheres (Free, in x-band) | 95 |

B1 reference (same 56 faces): `R_geo(η<1)=71.4%`, `R_geo(η<2)=100%`.

### B2-2 Filter attribution (geo-reachable misses)

| Reason | Count |
|--------|------:|
| motion_mode_excluded | **56** |
| builder_x_band_excluded | 0 |
| discover_x_band_excluded | 0 |
| geometry_unavailable | 0 |

All geo-reachable loading faces have **Proxy** as nearest sphere (`modes[i] != Free`). Candidate A Discovery enumerates **Free** spheres only.

Artifacts: `reachability_vs_discovery.csv`, `filter_attribution.csv`, `b2_summary.csv`, `b2_summary.md`.

### B2 interpretation (observational)

**Case 2 pattern (frozen logic):** B1 high, B2 low.

```text
B1: geometry reachable (100% at η<2)
B2: Discovery found = 0% (nearest providers are Proxy, excluded by MOTION_FREE)
```

This is **not** “no spheres near boundary.” It is **Discovery/ownership exposure**: the geometrically nearest Global Sphere surfaces on loading-corridor samples are Proxy-classified; Candidate A does not admit them.

Does **not** claim Contact Law failure or Proxy mechanical invalidity. Does **not** run plate motion or `gap_tol`.

### B1/B2 split (C1 v1 conclusion sketch)

| Layer | Finding |
|-------|---------|
| Geometry existence (Step 1 center-coverage) | Low (~25% at 1.5R center metric) — packing resolution |
| Geometry reachability (B1 surface gap) | High (100% η<2 on corridor faces) — sphere surfaces exist nearby |
| Discovery exposure (B2 Candidate A) | **Low (R_disc=0%)** — nearest providers not in Discovery set |

---

## 5.3 B1/B2 split rule (frozen)

| B1 | B2 | Interpretation |
|----|----|----------------|
| low | low | Geometry capability question |
| high | low | **Discovery policy question** ← **C1 v1 observed** |
| high | high | Not C1 — Law / Endpoint / Assembly |

---

# 6. Capability Statement

**Status: COMPLETE** (C1 v1 closed)

> Under the investigated BR2 plate loading condition, the Global Sphere representation provides geometrically reachable boundary approximations. However, the current Discovery ownership policy excludes these boundary-proximal Proxy spheres from Plate Contact candidate generation. Therefore, the observed contact incompleteness originates from the **Geometry-to-Discovery eligibility path** rather than absence of boundary-near geometric representation.

**Three separations (frozen):**

1. **Geometry exists** (B1: η_g < 2 → 100% on loading corridor).
2. **Discovery does not use it** (B2: R_disc = 0%; motion_mode / Free-only Candidate A).
3. **Mechanical Endpoint not evaluated** (C2 open).

**Not claimed:**

- Global Sphere is universally capable for all boundary interactions.
- Proxy Endpoint is mechanically correct (C2).
- Contact Law / Assembly is defective (Phase 2A).
- Refinement (O3) would not change the Discovery/ownership finding class.

---

## 6.1 Candidate A failure — revised interpretation

Prior shorthand: “Sphere boundary insufficient.”

C1 v1 evidence:

```text
Candidate A (VS-1.6): min_gap ≈ 2.52–2.60 mm, active = 0

Geometry provider (B1): nearest sphere at loading samples = Proxy
Discovery (B2):         Candidate A accepts Free only
Result:                 no valid interaction candidate in Discovery set
```

Not: “Sphere–Plate geometry does not exist.”  
But: “Sphere–Plate path blocked by **Ownership → Discovery eligibility**.”

---

# 7. Relation to H3

H3-B posits Proxy as Mechanical Endpoint. Requires two independent legs:

```text
       H3-B
        |
   +----+----+
   |         |
Mechanical   Geometry
Endpoint     Capability
  (C2)         (C1)
```

**C1 v1 update (confidence only, not proof):**

```text
H3-B
 |
 +-- Geometry capability (C1)
 |       geometric proximity: sufficient (B1 high)
 |       Discovery eligibility: blocked (B2 low, Proxy excluded)
 |
 +-- Mechanical endpoint (C2)
         Open
```

| Leg | C1 v1 conclusion |
|-----|------------------|
| Geometry | Current Global Sphere has sufficient **geometric proximity**, but current **Discovery ownership rule** prevents using boundary-proximal Proxy spheres in Candidate A. |
| Mechanical Endpoint | **Open (C2)** — B2 does not prove Proxy force transfer; only that Proxy exists geometrically but Free-only Discovery ignores it. |

C1 attacks **Geometry ownership → Discovery eligibility**, not **Proxy force transfer**.

**Next research boundary (not C1):** If Proxy is the Mechanical Endpoint, should Proxy participate in Boundary Interaction Discovery? → **C2**, not Boundary Builder / Completion / Contact filter changes.

# 8. Open Issues

| ID | Issue | Status |
|----|-------|--------|
| O1 | B1 and B2 complete | **Closed** |
| O2 | Normal error `θ_n` | Deferred (post-v1) |
| O3 | SPACING refinement sweep | Deferred (post-v1) |
| O4 | Candidate B path must stay separate from Global Sphere metrics | Documented §3.3 |
| O5 | Absolute PASS thresholds | Deferred |
| O6 | Capability Matrix beyond plate/rim | Out of C1 v1 scope |

---

# 9. Frozen Scope (C1 v1)

```text
C1 Boundary Capability

Case:           BR2 Brazilian Disk
Interaction:    Plate Contact
Representation: Global Sphere

Measure:
    Coverage (rim / corridor)     [Step 1: archived]
    Normalized Gap (η_g)          [Step 1: partial]
    Protrusion (η_p)              [Step 1: partial]
    Normal Error (θ_n)            [missing]
    Geometry Reachability (B1)      [Step 2: archived]
    Discovery Completeness (B2)     [Complete]

Do not modify (during C1):
    Contact, Proxy, Builder, Boundary Completion

Output:
    This Evidence Record — CLOSED
    Capability Statement — COMPLETE
```

---

# 10. C1 v1 Evidence Chain (closed)

```text
Global Sphere Representation
            |
            v
      B1 Geometry Reachability     →  high (η<2 = 100%)
            |
            v
      B2 Discovery Completeness      →  low (R_disc = 0%)
            |
            v
Root cause class:
      Ownership / Discovery policy
      (not absence of boundary-near geometry)
```

**C1 v1 answered:** “Does Global Sphere lack boundary geometric capability?” → **No** (proximity exists); incompleteness is **Geometry→Discovery eligibility**.

---

# 11. Relation to Research Phases

```text
Phase 2A.5   Contact Evidence              [Complete]
Phase C1 v1  Boundary Capability          [CLOSED]
Phase C2     Mechanical Endpoint          [Next candidate — Open]
Phase C3     Bond Result                  [Open]
```

---

*Record date: 2026-07-30*  
*C1 v1 closed: 2026-07-30*  
*Artifacts: `Result/BR_Capability_Diagnosis/`, `Result/C1_B1_Geometry_Reachability/`, `Result/C1_B2_Discovery_Audit/`*

---

## 实施检查清单

1. [x] C1 首案锁定：BR2 disk + Plate loading corridor + Global Sphere
2. [x] 不扩展曲面/裂纹/自接触至 v1
3. [x] 从 `BR_Capability_Diagnosis/` 摘录 C1-A 基线数值
4. [x] loading corridor 与 `br_capability_diagnosis.py` 参数对齐（`plate_band = Rd − SPACING`）
5. [x] B1 几何可达性审计 (`Result/C1_B1_Geometry_Reachability/`)
6. [x] B2 Discovery 过滤审计 (`Result/C1_B2_Discovery_Audit/`)
7. [x] B3 排除原因分类表（含于 filter_attribution.csv）
8. [x] `η_g` 双报：R 与 SPACING 归一化（BL 层已录）
9. [ ] refinement probe（O3，post-v1）
10. [x] Capability Statement 定稿（§6）
11. [x] 明确 C1 不输出 H3-B PASS/FAIL
12. [x] B1/B2 只读诊断脚本已交付（`c1_b1_*`, `c1_b2_*`）
13. [x] C1 v1 关闭
