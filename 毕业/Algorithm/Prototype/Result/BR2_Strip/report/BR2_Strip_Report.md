# BR2_Strip — ADR025 D3 Symbiotic Loading

**Morphology:** far FEM (no sphere) + DEM strip + Proxy Layer + bonds  
**BC:** OFF  |  **plates:** ±Rd analytic

## Geometry / identity

| Item | Value |
|------|------:|
| spheres | 112 |
| FAR_FEM spheres | 0 |
| DEM / IFACE zones | 112 / 0 |
| proxy / free | 36 / 76 |
| shell orphan WARN | 38 |
| bonds total | 199 |
| FF / PF / PP_inact | 129 / 36 / 34 |
| overlap | 0 |

## Loading

| Item | Value |
|------|------:|
| U_LOAD | 2.500e-03 |
| peak_load | 1.229140e+05 @ step 50000 |
| final_load / disp | 5.860084e+04 / 2.500000e-03 |
| max contacts FEM / DEM | 8 / 4 |

## Gates

| Gate | Result |
|------|--------|
| far-field no sphere + DEM>0 | PASS |
| proxy & free & PF bonds | PASS |
| overlap==0 | PASS |
| loading (peak + FEM contact) | PASS |

**BR2_Strip Stage 5–6: PASS**

Next: fracture on strip / pure DEM ≤20% (`br2_dem`).
