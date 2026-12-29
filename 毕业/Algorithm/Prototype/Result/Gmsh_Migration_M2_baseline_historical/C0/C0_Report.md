# C0 — Elastic Cantilever Strip (L0 + L1)

**Spec:** `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`  
**Pipeline:** BR2-identical; BC = fixed + tip force

## Verdict

| Layer | Gate | Status |
|------|------|--------|
| Framework | C0-L0 | **PASS** |
| Elastic physical | C0-L1 | **PASS** |
| Full claim | C0_VERIFIED | **YES (Prototype soft gate only)** |

**Thesis:** do not claim zero extra compliance if tip vs pure FEM gap is tens of percent. Primary ref = Pure FEM; EB = trend only.

## Tip comparison (primary L1 table)

| Method | tip_Uz [m] | Role |
|--------|----------:|------|
| Pure FEM (same mesh 20x2x2) | -1.287212e-02 | **primary** |
| Symbiotic C0 | -1.363482e-02 | case |
| Relative \|err\| vs Pure FEM | 0.0593 (tol 0.35) | primary metric |
| Euler Beam (linear) | -5.333333e-01 | secondary INFO |
| Relative \|err\| vs EB | 0.9744 | not acceptance |

## Staticity / reaction / energy / interface

| Quantity | Pure FEM | Symbiotic |
|----------|---------:|----------:|
| free residual / \|F\| (primary) | 0.0145 | 0.0021 |
| R_fixed_z | -2.598371e+01 | -2.043000e+01 |
| react_err (INFO; tet L/H diagnostic) | 0.6752 | 0.7446 |
| KE | 0.000e+00 | 1.504e-03 |
| SE | 3.663e-01 | 4.149e-01 |
| iface jump uz | — | 0.000e+00 |
| PF \|fn\| sum / n | — | 2.544e+03 / 8 |

Note: fixed-end `react_err` often remains large on slender linear tet even when tip and free residual have settled (see F26 audit). L1 therefore uses **free residual** for force staticity.

## L1 soft criteria

| Check | Tol | Result |
|-------|----:|--------|
| pure free residual | ≤0.20 | PASS |
| sym free residual | ≤0.20 | PASS |
| tip vs pure FEM | ≤0.35 | PASS |
| KE/SE QS | ≤0.05 | PASS |
| iface jump / \|tip\| | ≤0.10 | PASS |
| PF force active | — | PASS |
| pure react_err (INFO) | ≤0.15 | INFO_FAIL |
| sym react_err (INFO) | ≤0.15 | INFO_FAIL |

## Geometry (L0)

proxy=16 free=8 FF/PF/PP=12/8/24 overlap=0

Curves: `curve/pure_fem_tip_history.csv`, `curve/tip_history.csv`, `curve/energy_symbiotic.csv`  
Table: `report/tip_comparison.csv`
