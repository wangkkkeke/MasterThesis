# ADR025 F1 — Cantilever (Stage 1)

**Driver:** `driver/driver_adr025_f1_cantilever.c`  
**Setup:** WBS-4.1 / `docs/Abaqus_Cantilever_WBS41.md`  
**Related:** Phase-0 F2 foundation (same mesh/load)

## Case

| Item | Value |
|------|------:|
| L×W×H | 1.000 × 0.010 × 0.010 m |
| mesh nx,ny,nz | 12, 2, 2 |
| E, nu, rho | 6.000e+10, 0.20, 2000 |
| Fz, t_ramp, dt | -80.0 N, 1.0e-03 s, 1.0e-07 s |
| uz_EB (linear) | -5.333333e-01 m |
| tip_Uz final | -6.745817e-03 m |
| peak \|tip_Uz\| | 6.747940e-03 m |
| 2×section | 2.000000e-02 m |

## Gates

| Gate | Criterion | Result |
|------|-----------|--------|
| **F1.1 Foundation** | mass / reaction / energy / NaN / invert | **PASS** |
| F1.2 Large-def (project) | peak\|u\| > 2×min(W,H) | **FAIL** |
| F1.3 vs ref ≤10% | drop CSV at `Result/ADR025_F1/ref/tip_history.csv` | **PENDING** |

### F1.1 detail

- mass: PASS (m0=2.000000e-01 m=2.000000e-01)
- reaction: PASS (rz=-7.8814e+01 vs Fz=-8.0000e+01)
- energy QS: PASS (KE=1.395e-05 SE=2.667e-01)
- NaN: PASS | inverted tets: PASS

## Stage-1 policy (ADR025)

- **Stage-1 close / S0 unblock** requires **F1.1 PASS** only.
- **F1.2 + F1.3** = project Attachment acceptance A (parallel track).
- Linear tet shear-locking explains small tip vs EB; F1.2 may fail until
  element/mesh upgrade or comparable C3D4 commercial ref is supplied.

## Verdict

| Bundle | Status |
|--------|--------|
| Stage-1 Foundation (F1.1) | **PASS — proceed Stage-2 S0 Geometry Mask** |
| Project Acceptance A (F1.2∧F1.3) | **OPEN** |
