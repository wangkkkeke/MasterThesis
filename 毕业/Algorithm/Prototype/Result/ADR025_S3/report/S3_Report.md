# ADR025 Stage 3 — Proxy Layer + Mapping

**S1** Proxy Layer from mask | **S2.5** Motion/force Mapping

## Setup

| Item | Value |
|------|------:|
| spheres (mask keep) | 112 |
| overlap | 0 |
| Proxy Layer shell | 5.000000e-03 |
| n_proxy | 36 |
| n_free | 76 |
| proxy without host | 38 |

## Gates

| Gate | Criterion | Result |
|------|-----------|--------|
| S1 layer | proxy>0 free>0; orphan shell WARN | **PASS** |
| S1 shell host coverage | 38 demoted FREE (no host) | WARN |
| Map motion | max pos/vel err ≤ 1e-12 | **PASS** |
| Map force | relative sum err ≤ 1e-09 | **PASS** |

### Metrics

| Metric | Value |
|--------|------:|
| max \|ΣN−1\| | 4.441e-16 |
| max pos err | 0.000e+00 |
| max vel err | 0.000e+00 |
| force sum err rel | 1.316e-16 |
| F_proxy sum | (108.0000, -54.0000, 27.0000) |
| F_node sum | (108.0000, -54.0000, 27.0000) |

**Stage 3: PASS**

Next: Stage 4 InterfaceBond (S2).
