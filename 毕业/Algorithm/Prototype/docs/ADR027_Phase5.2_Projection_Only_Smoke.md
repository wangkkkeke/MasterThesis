# ADR027 Phase 5.2 — Projection-Only Coupling Smoke（无 Proxy 壳）

**状态：** **PASS — Formal Closure**（2026-08-10）  
**前置：** P5.1 SYNC 门控 PASS  
**驱动：** `driver/driver_adr027_phase52_projection_only.c`  
**输出：** `Result/ADR027_Phase5.2/`  

**收口结论：** PC Projection 可在 **`n_proxy=0`** 下经门控 `coupling_step` 独立工作。  
**Smoke 层到此停止扩功能。** 5.2 ≠ BR2。

---

## 0. 证明什么

```text
Far FEM (tet)     — 无球壳
DEM FREE spheres  — 仅 z>0
pc_attach NEVER   — 唯一界面力路径
MOTION_PROXY = 0
```

enable 旁路对照（非 BR2）：

| enable | coupling 内 PC 力 |
|--------|-------------------|
| 0 | rms = 0 |
| 1 | rms > 0 |

---

## 1. 门禁

| Gate | 结果 | 说明 |
|------|------|------|
| zero_MOTION_PROXY | **PASS** | 没有偷偷依赖 Proxy |
| multi_pc_attach_build (4) | **PASS** | 多 attachment 数据路径 |
| enable0_no_pc_force_in_coupling | **PASS** | PC 力严格为 0 |
| enable1_pc_force_no_proxy | **PASS** | PC 力真正进入 |
| NEVER_holds | **PASS** | 不进 PP Bond break |
| **Overall** | **PASS** |

---

## 2. 能力闭环（准确表述，冻结）

> PC Projection Attachment 已完成从「独立数据契约」→「coupling 接入」→「无 Proxy 独立运行」的**最小能力闭环**。

**不等于：** BR2 PASS · 产品默认已切换 · 破坏位置已验收 · 可删 Proxy。

```text
P4.0  Projection data contract          PASS
P4.3  NEVER ≠ PP Bond break             PASS
P5.0  coupling insertion contract       PASS
P5.1  gated coupling integration        PASS
P5.2  Projection-only / no Proxy        PASS (CLOSED)
BR2   实际 FEM–DEM 共生算例              另令
```

---

## 3. VTK / 构建

`Result/ADR027_Phase5.2/vtk/` · `make adr027_p52` / `tools/adr027_phase52.exe`

---

## 4. 下一阶段（须另令）

见 `docs/ADR027_BR2_Projection_Integration_Plan.md`（Plan Frozen）：  
**BR2 Projection Integration / Physical Acceptance** —  
验 DEM 内破坏与传力，**不**叫「把 Projection 换进 BR2」；**不**在 Smoke 层继续扩。

---

*End of Phase 5.2. Smoke layer closed.*
