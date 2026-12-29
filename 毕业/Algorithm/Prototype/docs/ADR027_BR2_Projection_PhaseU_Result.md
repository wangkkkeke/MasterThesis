# ADR027 — Phase U: ATTACH Boundary Topology / Force-Balance

**状态：** COMPLETE  
**日期：** 2026-08-13  
**配置：** 固定 O1/T0 C2；只读；Proxy=0  
**红线：** 不改 packing/strip/kn/加载/Projection；不判 M2  
**OUT：** `Result/BR2_Projection_PhaseU/`

---

## 0. 归因句

> ATTACH -> hop1 net load cancel is caused by inward horizontal ATTACH-hop1 spokes: 17/17 tension/compression count but compression magnitude dominates, so hop1 net fout<0; all 34 bonds have hop1 radially inside ATTACH; also C2+spring iface_fout already inward at first_break. iface_fout=-2.862e+01 (C2=-8.606e+00 spring=-2.001e+01); bond_h1_fout on hop1=-9.751e+01 (inward/outward pairs=17/17); geom_inward_bonds=34/34 horiz/vert/obl=34/0/0.

下一步家族：**C1** — C1 / attach topology (inward-only spokes; 2 ATTACH have 0 hop1 bonds) (C2 formulation secondary: interface not net-outward at fb)

## 1. U1 邻接

| n_ATTACH | 36 |
| ATTACH with 0 hop1 | 2 |
| n_cross_0_1 | 34 |
| mean hop1 degree | 0.94 |
| mean ang_x | 0.0 deg |
| horiz/vert/obl | 34/0/0 |
| geom inward (rh<ra) | 34/34 |

## 2. U2 力账（外向 fout）

| C2 | -8.606e+00 |
| ATTACH spring | -2.001e+01 |
| iface = C2+spring | **-2.862e+01** |
| Bond->hop1 on ATTACH | 9.751e+01 |
| Bond->hop1 on hop1 | **-9.751e+01** |
| ATTACH residual iface+bond_h1 | 6.889e+01 |

## 3. U3 hop1 方向计数

| inward on hop1 | 17 |
| outward on hop1 | 17 |
| iface_out and hop1_in pairs | 2 |

最内向 8 根见 `u3_top_inward.csv`。

## 4. U4 几何

cross_0_1 以水平键为主时，hop1 多在 ATTACH 径向内侧，Bond 轴向把 ATTACH 外向载荷分解为 hop1 的内向分力。

## 5. C1–C4（仅映射，不实施）

| 家族 | 本判 |
|------|------|
| C1 attach topology | YES |
| C2 interface force | no |
| C3 strain-equivalent | no |
| C4 two-sided coupling | no |

---

*Phase U read-only attribution. No M2. No C1–C4 code.*
