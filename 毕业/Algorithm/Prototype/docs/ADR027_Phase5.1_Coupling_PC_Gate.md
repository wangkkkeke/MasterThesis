# ADR027 Phase 5.1 — Product Coupling Minimal PC Gate

**状态：** **PASS — SYNC Gated Integration Smoke**（2026-08-10）  
**前置：** P5.0 Coupling Contract Audit PASS  
**实现：** `coupling/coupling_step.c`（门控）· `interaction/pc_attach.c`（已入 `CPL`）  
**冒烟：** `driver/driver_adr027_phase51_coupling_pc.c` → `Result/ADR027_Phase5.1/`  
**禁止等同：** BR2 已换 Projection · 默认可开 · 参数已标定 · 可删 Proxy

---

## 0. 做了什么

按 P5.0 契约，在 **`COUPLING_TIME_SYNC`** 中门控接入：

```text
sphere_clear_force
proxy_update
pc_attach_mapping_update()     # if proto_pc_projection_enable && SYNC
apply_pp_forces
...
clear_node_force
force_mapping_proxy_to_tet
pc_attach_apply_force()        # if enable && SYNC
fem_step / dem_step
```

| 规则 | 实现 |
|------|------|
| 默认 `proto_pc_projection_enable=0` | 保持；产品零变化 |
| LAG + enable | 警告一次并 **跳过** PC |
| 不接 BR2 | 仅独立冒烟 driver |
| break | 未拉入 `coupling_step` |

---

## 1. 冒烟门禁

| Gate | 结果 |
|------|------|
| default_enable_zero | **PASS** |
| SYNC_gated_pc_in_coupling | **PASS** |
| attach_force_nonzero | **PASS** |
| NEVER_holds | **PASS** |
| **Overall** | **PASS** |

复跑：`make adr027_p51` → `tools/adr027_phase51.exe`

---

## 2. 声明

- **已证明：** 产品 `coupling_step` 可按开关跑 PC Mapping/Apply；关开关时行为保持。  
- **未证明：** BR2 全案、复杂网格、标定、Proxy 替换。  
- 建时仍在 **driver**（本冒烟用 `pc_attach_project_build`）。

---

## 3. 下一可选令

> ~~执行 Phase 5.2：Projection-only / 旁路对照~~ → **PASS**（`ADR027_Phase5.2_…`）

产品 BR2 默认切换仍须**另令**（当前不建议自动做）。

---

*End of Phase 5.1.*
