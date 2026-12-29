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

## Grid sample (81 × 81 over disk AABB)

| Zone | Count | Fraction |
|------|------:|---------:|
| OUTSIDE | 1536 | 0.2341 |
| FAR_FEM | 3064 | 0.4670 |
| DEM | 1653 | 0.2519 |
| INTERFACE | 308 | 0.0469 |
| total samples | 6561 | 1 |

## Gates (S0)

| Gate | Result |
|------|--------|
| mask.valid | PASS |
| DEM cells > 0 | PASS |
| FAR_FEM cells > 0 | PASS |
| Brazilian strip instance | defined |
| sphere delete far field | **not this stage** |

**S0 Stage-2: PASS**
