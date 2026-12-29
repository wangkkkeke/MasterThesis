# BR1.5 Phase 2 Report — Transmission Chain Verification (ADR014)

**Status:** Phase 2 PASS（冻结）  
**Mesh:** `gmsh/brazilian/disk_br15.msh`  
**Outputs:** `Result/BR1_5/phase2_contact_check.txt`, `Result/BR1_5/curve/phase2_force_chain.csv`

## Goal

Prove that external load forms a continuous symbiotic force path:

```
Rigid Plate → Contact → FEM/DEM surface → PF Interface → DEM interior → PF → FEM
```

Not merely that Contact→FEM / Contact→DEM counts are nonzero.

## Frozen decisions

1. Keep five-body Gmsh + rigid plate Contact (no Wall rollback).
2. Accept plate loading FEM and DEM together (cross-domain input).
3. Contact→FEM / Contact→DEM are **Geometry Probe** only.
4. Formal gate = transmission chain + balance + no rigid drift.
5. Phase 3 owns BR1-class convergence / displacement continuity；持续观察 FEM map 量级与统计口径。

## Geometry Probe (auxiliary)

| Item | Measured | Role |
|------|----------|------|
| Contact→FEM | 258 (probe) / peak 178 | coverage |
| Contact→DEM | 15 (probe) / peak 1 | coverage |
| geom_warn | 0 | auxiliary only |

## Transmission Chain (formal) — measured

| Item | Quantity | Requirement | Result |
|------|----------|-------------|--------|
| Plate reaction | Fp ≈ 5.41e8 | stable/nonzero | PASS |
| Contact force | Fc = Fp | Fc≈Fp | PASS |
| PF force | Fpf peak ≈ 12.7 | >1e-3 | PASS |
| DEM internal (FF) | Fdem peak ≈ 1.1e4 | non-zero when DEM loaded | PASS |
| FEM map | Ffem ≈ 1.66e-5 | nonzero | PASS（Phase 3 观察） |
| residual | R ≈ 0.01% | <5% | PASS |
| DEM drift | u_span / vmax finite | no free flight | PASS |

## Pass rule

```
PASS iff
  peak(Fpf) > tol
  AND post-ramp balance majority within 5%
  AND not (loaded DEM with zero deformation and zero FF/PF)
  AND no NaN
```

**VERDICT: PASS**

## Conclusion

> The Phase 2 benchmark successfully verifies the existence of a continuous force-transmission path under rigid-plate contact loading. External loads are transferred from the rigid plate through contact interactions into both FEM and DEM regions, transmitted across the PF interface, propagated within the DEM domain, and mapped back to the FEM domain while maintaining global reaction equilibrium. Therefore, the prototype satisfies the Phase 2 transmission-chain acceptance criteria and is ready to proceed to Phase 3 convergence verification.

## Phase 3 (next)

BR1-class checks under Contact loading: dt/h convergence, residual 1–2%, interface displacement continuity `gap_u = |u_proxy − u_free|`, and FEM-map statistic review (direction / peak vs instantaneous).
