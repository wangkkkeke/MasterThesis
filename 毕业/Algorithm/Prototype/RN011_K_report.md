# RN011-K Report: Proxy–FEM Explicit Time Synchronization

Diagnostic experiment only. Formal solver / BR1 defaults unchanged.

## Setup

- Model: identical to J3 (1 Tet + 1 Proxy + 1 Free + 1 Bond, no Wall)
- Parameters: `dt=1e-8`, `kn=3e8`, Free `vx0=-5`, FEM `E=60e9`, `fem_damp=200`
- Driver: `driver/driver_rn011_phase_k_timesync.c`
- Outputs: `Result/RN011_K0/`, `Result/RN011_K1/`

## K0 — Lag coupling (baseline)

Order (same as J3 / BR1 symbiotic core):

```
fem_step(consume F_map^{n-1})
 -> clear_node -> mapping(F^{n-1} on spheres)
 -> clear_sphere -> proxy_update -> bond(F^n) -> dem_step
```

| Metric | Value |
|--------|------:|
| E0 | 3.125e-03 |
| max E | **5.460e+07** |
| cum W_consume | -6.38e+06 |
| cum W_damp | -4.60e+05 |
| creation (E−E0−W_damp) | **+5.51e+07** |
| max \|R_E\| | **~124** |
| VERDICT | **ENERGY_EXPLODE** |

## K1 — Same-layer consume (experimental)

Order (driver-only, not formal default):

```
clear -> proxy_update -> bond(F^n) -> mapping
 -> fem_step(consume F_map^n) -> dem_step
```

| Metric | Value |
|--------|------:|
| E0 | 3.125e-03 |
| max E | **3.149e-03** |
| final E | 2.316e-03 (damped decay) |
| cum W_consume | -1.50e-02 |
| cum W_damp | -7.95e-04 |
| creation (E−E0−W_damp) | **-1.37e-05** |
| max \|R_E\| | **~7.7e-03** |
| VERDICT | **ENERGY_BOUNDED** |

Also: `W_proxy ≡ W_map_same` in both branches (spatial identity retained).

## Comparison

| | K0 (lag) | K1 (sync) |
|--|----------|-----------|
| Energy growth | ~1e10× | none (mild damp decay) |
| creation | +5.5e7 | ~0 |
| R_E | O(10–100) | O(1e-3) |

**K1 improves by many orders of magnitude.**

## Verdict

> Proxy–FEM **same-config** mapping is correct (`P_map = P_proxy`, `e_v=0`).
> The J3/BR1 energy explosion is **causally tied to one-step lagged force consumption**
> (`F^n` applied with `v^{n+1}`).
> Synchronizing coupling force into the same FEM step restores energy boundedness
> on the minimal model.

This is an **algorithm / time-integration** issue, not a parameter, packing, Wall, or Bond AR issue.

## What NOT done

- Formal `fem_solver` default path not changed
- BR1 not modified
- No damping / kn / dt retune

## Next (await design decision)

Only if accepted: design a formal sync update for the symbiotic loop (central-difference half-step or equivalent), then re-check BR1 under RN011 regression — do not patch Brazilian parameters first.
