# ADR025 Stage 2.5 — Far-field no-sphere

**keep zones:** DEM | INTERFACE  
**deleted:** FAR_FEM | OUTSIDE  
**BC:** OFF  |  Clip: DELETE-only

## Counts

| Stage | n_spheres |
|-------|----------:|
| after disk clip | 282 |
| after mask clip | 112 |

### Pre-mask zone census (disk pack)

| Zone | Count |
|------|------:|
| OUTSIDE | 0 |
| FAR_FEM | 170 |
| DEM | 112 |
| INTERFACE | 0 |

### Post-mask zone census

| Zone | Count | Gate |
|------|------:|------|
| OUTSIDE | 0 | must 0 |
| FAR_FEM | 0 | must 0 |
| DEM | 112 | must >0 |
| INTERFACE | 0 | optional |

## Particle hygiene

| Metric | Value |
|--------|------:|
| overlap_pairs | 0 |
| min_lambda | 1.00000000 |

## Gates

| Gate | Result |
|------|--------|
| FAR_FEM spheres == 0 | PASS |
| OUTSIDE spheres == 0 | PASS |
| DEM spheres > 0 | PASS |
| overlap_pairs == 0 | PASS |

**Stage 2.5: PASS**

Next: Stage 3 Proxy Layer + Mapping (S1 / S2.5).
