# ADR027 — Phase O: C2 Force Channel Minimal Prototype

**状态：** COMPLETE  
**日期：** 2026-08-13  
**对照：** O0=G1 基线 · O1=G1+C2 力通道  
**红线：** 不改 kn/packing/strip；不对 deep 施 u/v；不宣称 M2  
**OUT：** `Result/BR2_Projection_PhaseO_O0|O1/` + `Result/BR2_Projection_PhaseO/`

---

## 0. 一句话

> **PASS_PARTIAL** — C2 force channel ran without Proxy map; ATTACH→hop1 and/or center kinematics improved vs O0 — not yet full center tension restore.

## 1. 机制

```text
F_channel = k_ch * u_B_x   (仅 attach 球；等反向 → FEM 面节点)
球仍 FREE 积分；deep 无位移/速度映射
```

## 2. ATTACH→hop1

| 项 | O0 | O1 |
|----|---:|---:|
| n | 35 | 34 |
| du_fem | 3.0886231414502274e-07 | 1.6021261848353344e-07 |
| du_dem | -2.08300000006537e-08 | -9.636470588710115e-09 |
| n_flip | **20** | **9** |

## 3. 盘心水平键 r<0.20

| 项 | O0 | O1 |
|----|---:|---:|
| 分离/靠近 | 0/0 | 0/0 |
| du_dem_mean | 0.000e+00 | 0.000e+00 |
| fn_mean | -3.142e-04 | 1.463e-05 |

## 4. Proxy 门禁

| force_channel_enable | 1 |
| proxy_gate | 0 (0=OK) |

## 5. 总判

| O0_fb_rRd | 7.27996597e-01 |
| O1_fb_rRd | 8.24612865e-01 |
| O0_ATTACH_hop1_n | 35 |
| O1_ATTACH_hop1_n | 34 |
| O0_ATTACH_hop1_du_fem | 3.0886231414502274e-07 |
| O1_ATTACH_hop1_du_fem | 1.6021261848353344e-07 |
| O0_ATTACH_hop1_du_dem | -2.08300000006537e-08 |
| O1_ATTACH_hop1_du_dem | -9.636470588710115e-09 |
| O0_ATTACH_hop1_n_flip | 20 |
| O1_ATTACH_hop1_n_flip | 9 |
| O0_center_sep_app | 0/0 |
| O1_center_sep_app | 0/0 |
| O0_center_du_dem | 0.0 |
| O1_center_du_dem | 0.0 |
| O0_center_fn_mean | -0.00031424362319723077 |
| O1_center_fn_mean | 1.4632265738461538e-05 |
| force_channel_enable_O1 | 1 |
| force_channel_k_O1 | 3.00000000e+08 |
| proxy_gate_O1 | 0 |
| improved_flip | YES |
| center_better | YES |
| verdict | PASS_PARTIAL |
| meaning | C2 force channel ran without Proxy map; ATTACH→hop1 and/or center kinematics improved vs O0 — not yet full center tension restore. |
| implies_M2 | NO |
| implies_Proxy | NO |

---

*Phase O C2 prototype. No M2 claim.*
