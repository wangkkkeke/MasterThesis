# ADR025 Stage 4 — InterfaceBond (S2)

Uses existing `bond_search_interface` + `bond_compute_force` + `bond_check_break`.

## Setup

| Item | Value |
|------|------:|
| spheres | 112 |
| proxy / free | 36 / 76 |
| n_iface bonds | 106 |
| kn | 3.000e+08 |
| rcut | 7.100000e-03 |
| topo bad pairs | 0 |
| max \|Fn\| rest | 0.000e+00 |
| max \|Fn\| stretch | 4.284e+04 |
| react_err | 2.262e-16 |
| new breaks | 34 |
| active 106 → 72 |

## Gates

| Gate | Meaning | Result |
|------|---------|--------|
| IB1 | iface bonds, PROXY–FREE topology | **PASS** |
| IB2 | rest near-zero Fn | **PASS** |
| IB3 | stretch load + action-reaction | **PASS** |
| IB4 | map proxy F to FEM nodes | **PASS** |
| IB5 | break activity under Ft | **PASS** |

**Stage 4: PASS**

Next: Stage 5 fill local DEM denser / Stage 6 loading (S3/S4/S6).
