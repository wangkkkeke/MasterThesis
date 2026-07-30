# Phase-3 — Symbiotic Coupling

Architecture Freeze after Phase-2. Do not reopen Generator packing design or DEM fracture physics unless regression.

**Priority:** Prototype 层已完成「能跑」证明；后续验收算例与优先级见 `ACCEPTANCE_ROADMAP.md`。原则上不再新增本层功能。

---

## 1. Phase-2 Freeze

| Block | Steps | Status |
|-------|-------|--------|
| Generator | G1–G5 | **FROZEN** |
| DEM Solver | G6-1–G6-5 | **FROZEN** |
| G6-6 Fragment Motion | — | **CANCELLED** |

**G6-6 cancel reason:** Fragment motion after break does not change architecture; thesis novelty is FEM–DEM symbiotic coupling, not further DEM polishing.

**Locked deliverables:**
- PackingGenerator → Particle List（RSA + RegionTet）
- BoundaryBC（FIXED / PRESCRIBED_* / FREE）
- Wave Propagation（arrival + wave_speed.csv）
- Bond Break（`Fn = kn*(L−L0) > Ft` → BROKEN + event）

Solver Core L1–L4 remains frozen as mechanical unit tests.

---

## 2. Phase-3 Goal

> Integrate the frozen Generator and DEM Solver into the FEM–DEM Symbiotic Coupling framework.

Data already produced by Generator (not yet consumed by a coupled solver):

```
Particle[] · hostTet[] · ShapeFunction N1..N4 · region
```

Target architecture:

```
FEM Tet ── 1 Proxy (CONSTRAINED)
DEM Tet ── N Free particles (auto fill)
                │
         Interface Bond (Proxy–Free)
                │
         Force Return → FEM
```

---

## 3. Route (one capability per step)

| Step | Mission | Status |
|------|---------|--------|
| **S1** | Generator → Symbiotic Data Pipeline | **PASS** |
| **S2** | Batch Proxy Update `x = Σ Ni xi` | **PASS** |
| **S3** | Automatic Interface Bond (Proxy–Free) | **PASS** |
| **S4** | Automatic Force Return | **PASS** (frozen) |
| **S5-1** | One Coupled Step | **PASS** |
| **S5-2** | Coupled Loop (System Validation) | **PASS** → **Phase-3 FROZEN** |

```
S1 Data Pipeline
  ↓
S2 Batch Proxy Update
  ↓
S3 Interface Bond
  ↓
S4 Force Return
  ↓
S5-1 One Step → S5-2 Multi-step → Phase-3 FREEZE
```

---

## 4. Acceptance (atomic)

### S1 — Generator → Symbiotic Data Pipeline

**Mission:** Prove Generator SoA fields enter Symbiotic Runtime intact. **No new algorithms.**

| Check | Criterion |
|-------|-----------|
| Host assigned | `Particles with Host = N`, `HOST_INVALID = 0` |
| Shape function | `sum(Ni) = 1 ± 1e-12` for every particle |
| Runtime read | Dump sample: `id / hostTet / N / motion` |
| Frozen solvers | Solver Invoked = 0, Bond Invoked = 0, Mapping Invoked = 0 |

**Fail if** any host missing, Ni corrupt, or Solver/Bond/Mapping called.

### S2 — Batch Proxy Update

All Generator-fed Proxies: `x_proxy = Σ Ni xi`. Max error `< 1e-12` vs analytic FEM field (L3-scale check × batch).

### S3 — Automatic Interface Bond

Proxy–Free bonds created automatically at FEM–DEM interface. Count / topology / L0 checks. No force return yet.

### S4 — Automatic Force Return

Bond forces on Proxy map to Tet nodes (scale of L4). AR + FEM node force consistency.

### S5-1 — One Coupled Step

```
FEM Step → Proxy Update → Bond Force → DEM Step → Force Return
```

Exactly one call each; no NaN; AR; energy finite. No multi-step / wave / break.

### S5-2 — Coupled Loop (System Validation)

No new modules. FPBDM inside `for(step)`.

| Category | Criterion |
|----------|-----------|
| Runtime | 2000 steps no crash |
| Call Order | FPBDM every step |
| Stability | No NaN / Inf / out-of-bounds |
| Energy | Total energy finite (`E <= 1e3`) |
| Interface | Bond count constant (no break) |
| Mapping | Per-step map error float-scale |
| Force Balance | Global AR each step |
| Visualization | VTK sequence + `simulation.pvd` |

On PASS: **Phase-3 Symbiotic Coupling FROZEN**. Next work = case studies / calibration / thesis experiments.

---

## 5. Explicit non-goals (Phase-3)

- G6-6 Fragment Motion
- Mohr-Coulomb / shear / mixed-mode break upgrades
- New packing methods
- Cell linked list / FCC / import mesh (still deferred)
- New core solver modules after S5-2

---

## 6. Result layout

```
Result/S1/ … Result/S5-1/ Result/S5-2/
```

Each: `{vtk,curve,log}` + `VERIFICATION_LOCKED.txt` on PASS.

---

*End Phase-3 control document*
