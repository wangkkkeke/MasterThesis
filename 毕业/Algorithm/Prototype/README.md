# Prototype

FEM–DEM 耦合原型。**默认几何 = Baseline-G0（ADR024）**。

## BR2 Entrypoints

```text
make br2
    Primary baseline (ADR024 / Baseline-G0 fracture)
    → Result/BR2_G0_F

make br2_f
    Historical baseline (Legacy, SC + BC)
    → Result/BR2_F   (never overwrite)

make br2_g0
    Loading acceptance
    → Result/BR2_G0

make br2_g0_ab
    Elastic regression (A/B vs F, no numeric identity)
    → Result/BR2_G0_AB

make br2_g0_f
    Fracture validation (same binary as make br2)
    → Result/BR2_G0_F
```

Daily work: `make br2`. Historical comparison only: `make br2_f`.

## Planned D3 targets（ADR025）

```text
make adr025_f1  F1 cantilever Stage-1 (Result/ADR025_F1)  — Foundation PASS
make adr025_s0  S0 Geometry Mask (Result/ADR025_S0)       — PASS
make adr025_s25 S25 far-field no-sphere (Result/ADR025_S25) — PASS
make adr025_s3  S3 Proxy Layer + Mapping (Result/ADR025_S3) — PASS
make adr025_s4  S4 InterfaceBond (Result/ADR025_S4)         — PASS
make br2_g0     Baseline-G0 global (exists as br2_g0 / br2_g0_f)
make br2_strip  D3 symbiotic local DEM subdomain  → Result/BR2_Strip*  (pending)
make br2_dem    Pure DEM control for ≤20% gate    → Result/BR2_DEM*    (pending)
```

Do **not** use `br2_g0_strip`. G0 = global baseline; strip = D3 path.

## Stage freeze — Prototype v1 geometry default

```text
Interaction Architecture   done
ADR024 Geometry            done
Loading Acceptance         done
Elastic A/B                done
Fracture Observation       done
Baseline Promotion         done
ADR025 D3 roadmap          frozen (code pending)
```

Geometry default stays G0. **D3 symbiotic** follows ADR025 WBS (F1 → Mask → Mapping → Bond → local DEM → Brazilian).  
Capability evolution (**并行能力，非实现互替**): **ADR027** `docs/ADR027_Capability_Framework.md`.  
Do not reopen ADR024 core rules for far-field packing cosmetics.

Details: `docs/ADR027_Capability_Framework.md`, `docs/ADR025_Symbiotic_Modeling_Strategy.md`, `docs/ADR024_*.md`, `docs/ProgressTracker.md` (M12–M14).
