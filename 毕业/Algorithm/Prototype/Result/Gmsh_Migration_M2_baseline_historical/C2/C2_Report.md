# C2A — Failure Mode Verification (DEM Fracture Zone)

**Spec:** `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`  
**Scope:** C2A Failure Mode only — **not** C2B Fracture Mechanics  
**Geometry freeze:** Prototype v1 (`BAND_HALF=0.0125`, kn_scale=1.0)  
**Architecture:** unchanged from C0 elastic pack  
**Bond design:** FF breakable (Ft=5.0e+01); PF/PP strong (target strip crack)

## Verdict

| Layer | Status |
|------|--------|
| C2A Phase2 (break path) | **PASS** |
| C2A Target mode (FF first, PF intact) | **PASS** |
| Layer3 observation | **COMPLETE** |
| C2A package | **PASS** |

## Setup

| Item | Value |
|------|------:|
| spheres proxy/free | 16 / 8 |
| bonds (FF/PF/PP) | 12 / 8 / 24 |
| Fz tip | -1.200e+02 N |
| max Fn peak (active) | 5.565378e+01 N |

## Fracture initiation (C2A observables)

| Item | Value |
|------|------:|
| broken | 0 → 4 |
| events | 4 |
| first break | id 20 type FF @ step 11011 |
| FF/PF/PP broken | 4 / 0 / 0 |
| broken_ratio | 0.0909 |
| tip at end | -2.398494e-02 m |

## Gates

| Gate | Result |
|------|--------|
| geometry (zone freeze + FF>0) | PASS |
| broken increases | PASS |
| event_count==Δbroken | PASS |
| no NaN | PASS |
| FF broken > 0 | PASS |
| first break is FF (target mode) | PASS |
| PF peel flag | OK |
| VTK Crack timeline | PASS |

## Claim boundary (thesis-safe)

> **Allowed (C2A):** Prototype 可在预分区 DEM 条带内触发 FF 首断，
> 并在设计 Ft 策略下避免 PF 首先脱粘；Crack VTK 可输出。
> **Not claimed (C2B):** 裂纹扩展速度、路径与实验一致性、
> 峰值载荷精度、能量释放率等断裂力学量。
> `FT_FF` 为管线开关，非材料强度标定。

Artifacts: `events/bond_break.csv`, `curve/*`, `vtk/Crack_step_*.vtk`
