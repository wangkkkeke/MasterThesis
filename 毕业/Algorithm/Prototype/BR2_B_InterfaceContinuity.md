# BR2-B — Interface Continuity（验收规范 · FROZEN）

**状态：** Design Frozen（2026-07-22）  
**前置：** BR2-A / BR2-A.1 **CLOSED**（接口存在、PF 守恒、Mapping 守恒）  
**纪律：** **只观察，不修复**。不改 coupling_step SYNC / kn / kt / Wall / dt / packing。

---

## 1. 定位

**不是：** 验证 DEM 是否「像 DEM」、η 是否够大、DEM 反力是否接近墙力。  
**而是：** Proxy–Free **共生界面**是否满足**连续介质传递**要求。

```
FEM continuum (u, σ)
       ↓
Proxy sphere
       ↓ PF Bond
Free DEM particles
       ↓
crack-zone response
```

---

## 2. 三层检查

### B1 — 位移连续性（第一优先级）

Proxy 运动学：\(u_p = \sum_i N_i u_i\)

| 输出 | `curve/displacement_jump.csv` |
|------|-------------------------------|
| 列 | `step,proxy_id,ux_fem_interp,ux_proxy,uy_fem_interp,uy_proxy,du` |
| 指标 | \(e_u = \|u_p-u_{FEM}\|/(\|u_{FEM}\|+\epsilon)\) |

**PASS-1：** 平台期 `max(du) < 1e-10`（运动学回归，应必过）

### B2 — PF 应力连续性（核心）

| 输出 | `curve/stress_jump.csv` |
|------|-------------------------|
| 列 | `step,interface_x,sigma_fem_xx,sigma_pf,sigma_dem,jump_ratio` |
| 指标 | \(J_\sigma = \|\sigma_{FEM}-\sigma_{DEM}\|/(\|\sigma_{FEM}\|+\epsilon)\) |

**PASS-2：** PF 应力方向 FEM→DEM（\(\mathrm{sign}(\sigma_{FEM,n})=\mathrm{sign}(F_n)\)）占 PF 键比例 > 80%

### B3 — 中心 DEM 拉应力传递（Brazilian 预备）

| 输出 | `vtk/dem_stress.vtk` |
|------|----------------------|
| 观测量 | 盘心附近 Free 球 / PF 键 \(F_n>0\)（拉伸） |

**PASS-3：** 平台期盘心带存在稳定拉应力键（非全部压缩）

---

## 3. 输出目录

```
Result/BR2_B/
  curve/displacement_jump.csv
  curve/stress_jump.csv
  vtk/interface_force.vtk
  vtk/dem_stress.vtk
  log/report.txt
```

---

## 4. 路线位置

```
P4 Time Sync → BR2-A 接口存在 → BR2-B 连续传递 → BR3 巴西应力场 → BR4 裂纹
```

BR2-B 未 PASS 前**不做断键/裂纹**。

---

## 5. 实现

```
make br2_b
proto_br2_b.exe
```

驱动：`driver/driver_br2_b_interface_continuity.c`
