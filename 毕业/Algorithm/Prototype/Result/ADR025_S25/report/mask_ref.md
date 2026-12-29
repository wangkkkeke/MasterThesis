# ADR025 S0 — Geometry Mask

**Stage:** 2 (Mask available; far-field no-sphere = Stage 2.5)

## Instance

| Item | Value |
|------|------:|
| kind | DISK_STRIP |
| center | (0.000000e+00, 0.000000e+00, 0.000000e+00) |
| Rd | 5.000000e-02 |
| band normal | (1.0000, 0.0000) |
| DEM half_width | 1.250000e-02 |
| INTERFACE half_shell | 2.500000e-03 |
| far_field no-sphere enforced | **no** (Stage 2.5) |

## Grid sample (41 × 41 over disk AABB)

| Zone | Count | Fraction |
|------|------:|---------:|
| OUTSIDE | 424 | 0.2522 |
| FAR_FEM | 748 | 0.4450 |
| DEM | 431 | 0.2564 |
| INTERFACE | 78 | 0.0464 |
| total samples | 1681 | 1 |

## Gates (S0)

| Gate | Result |
|------|--------|
| mask.valid | PASS |
| DEM cells > 0 | PASS |
| FAR_FEM cells > 0 | PASS |
| Brazilian strip instance | defined |
| sphere delete far field | **not this stage** |

**S0 Stage-2: PASS**
