# C0 — Elastic Cantilever Strip (L0 + L1)

**Spec:** `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`  
**Pipeline:** BR2-identical; BC = fixed + tip force

## Verdict

| Layer | Gate | Status |
|------|------|--------|
| Framework | C0-L0 | **PASS** |
| Elastic physical | C0-L1 | **FAIL** |
| Full claim | C0_VERIFIED | **NO (Prototype soft gate only)** |

**Thesis:** do not claim zero extra compliance if tip vs pure FEM gap is tens of percent. Primary ref = Pure FEM; EB = trend only.

## Tip comparison (primary L1 table)

| Method | tip_Uz [m] | Role |
|--------|----------:|------|
| Pure FEM (same mesh Gmsh gmsh/cantilever/cantilever.msh) | -1.354571e-02 | **primary** |
| Symbiotic C0 | -6.028192e-01 | case |
| Relative \|err\| vs Pure FEM | 43.5026 (tol 0.35) | primary metric |
| Euler Beam (linear) | -5.333333e-01 | secondary INFO |
| Relative \|err\| vs EB | 0.1303 | not acceptance |

## Staticity / reaction / energy / interface

| Quantity | Pure FEM | Symbiotic |
|----------|---------:|----------:|
| free residual / \|F\| (primary) | 0.0174 | 0.0027 |
| R_fixed_z | -3.925594e+01 | -1.762178e-02 |
| react_err (INFO; tet L/H diagnostic) | 0.5093 | 0.9998 |
| KE | 0.000e+00 | 2.251e+00 |
| SE | 3.978e-01 | 5.518e-03 |
| iface jump uz | — | 1.957e-03 |
| PF \|fn\| sum / n | — | 8.014e+01 / 8 |

Note: fixed-end `react_err` often remains large on slender linear tet even when tip and free residual have settled (see F26 audit). L1 therefore uses **free residual** for force staticity.

## L1 soft criteria

| Check | Tol | Result |
|-------|----:|--------|
| pure free residual | ≤0.20 | PASS |
| sym free residual | ≤0.20 | PASS |
| tip vs pure FEM | ≤0.35 | FAIL |
| KE/SE QS | ≤0.05 | FAIL |
| iface jump / \|tip\| | ≤0.10 | PASS |
| PF force active | — | PASS |
| pure react_err (INFO) | ≤0.15 | INFO_FAIL |
| sym react_err (INFO) | ≤0.15 | INFO_FAIL |

## Geometry (L0)

proxy=8 free=16 FF/PF/PP=28/8/8 overlap=0

Curves: `curve/pure_fem_tip_history.csv`, `curve/tip_history.csv`, `curve/energy_symbiotic.csv`  
Table: `report/tip_comparison.csv`
