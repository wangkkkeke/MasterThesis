# BR2 Report — Physical Consistency (Elastic Stage)

**Definition:** `docs/BR2_Definition.md` (Accepted Frozen)

```text
BR2 Geometry Loaded:     YES  (gmsh/brazilian/disk_br15.msh)
BR2 Benchmark Loaded:    YES
Loading:                 ADR015 Rigid Plate Contact
ADR015 modules untouched: YES
```

## Topology

spheres=311 proxy=206 free=105 bonds=566 PP=352 PF=38 FF=176

## Layer 1 — Numerical (Inherited ADR014 Phase 3)

| Gate | Value | Result |
|------|------:|--------|
| Converged | 1 | PASS |
| Residual | 0.000068 | PASS |
| gap_u/u_span | 0.000020 | PASS |
| Energy / No birth | — | PASS |
| No NaN | — | PASS |

**Layer 1: PASS**

## Layer 2 — Physical (BR2)

| Gate | Metric | Result |
|------|--------|--------|
| Macroscopic equilibrium (Reaction balance) | post-ramp bal_ok ratio=1.000 (n=27/27), final residual=0.000068 | PASS |
| Transmission continuity | PF>tol & FF>0 ratio=1.000 (n=27/27); final PF=1.007e+00 FF=5.456e+03 | PASS |
| PF active ratio | n_pf_active>0 ratio=1.000 (n=27/27); final n_pf_active=38 | PASS |

**Layer 2: PASS**

## Success Criterion

> BR2 passes if Layer 1 numerical gates remain satisfied while Layer 2 confirms physically continuous force transmission and macroscopic reaction balance under ADR015.

**BR2 VERDICT: PASS**

steps_end=455000  max_ke_tot=2.054e-06

CSV: `curve/history.csv`
Appendix A metrics: residual, pf_F, ff_F, n_pf_active (see Definition Appendix A).
