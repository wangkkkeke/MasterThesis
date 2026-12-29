# ADR027 Phase 5.0 — PC Projection 产品 Coupling 接入前契约审计（结果）

**状态：** **PASS — Contract Audit Complete**（2026-08-10）  
**规格：** `docs/ADR027_Phase5.0_Coupling_Contract_Audit_Plan.md`  
**性质：** **只读审计**；本阶段**无业务代码修改**；**未**跑 BR2 作验收  
**代码基线：** `coupling/coupling_step.c` · `sphere/sphere_proxy_update.c` · `coupling/force_mapping_proxy_to_tet.c` · `bond/bond_break.c` · `interaction/pc_attach.c`

---

## 0. 一句话结论

> P5.1 可将 `pc_attach` 作为与 Proxy **并行能力**挂入 `coupling_step`（优先 **SYNC** 分支）；  
> 建时在 driver 初始化；步内 Mapping 邻接 `proxy_update`；Force 在 `clear_node_force` 之后写入 `node_f` 且在 `sphere_clear_force` 之后写入 FREE `sphere_f`；  
> `bond_check_break` 保持 driver 侧、仅作用于 `bond_*`；默认 `proto_pc_projection_enable=0`。

---

## 1. 现状：`coupling_step` 调用链

库默认时间模式：`COUPLING_TIME_LAG`（`g_coupling_time_mode`）。  
产品条带类 driver（如 `driver_br2_strip*.c`）显式 `coupling_set_time_mode(COUPLING_TIME_SYNC)`。

### 1.1 SYNC（产品条带实际使用）

```text
wall.advance?
sphere_clear_force
proxy_update                 ← Proxy kinematics (MOTION_PROXY only)
apply_pp_forces              ← PP Law (default Bond-led)
damp?
wall.apply_dem?
clear_node_force
force_mapping_proxy_to_tet   ← PROXY sphere_f → node_f via N1..N4
wall.apply_fem?
fem_step
dem_step
```

**不在** `coupling_step` 内：`bond_check_break`（由 fracture driver 在步后调用，如 `driver_br2_strip_f.c`）。

### 1.2 LAG（库默认；兼容分支）

```text
wall.advance?
wall.apply_fem?
fem_step
clear_node_force
force_mapping_proxy_to_tet   ← 使用**上步**残留的 PROXY sphere_f（滞后）
sphere_clear_force
proxy_update
apply_pp_forces
damp?
wall.apply_dem?
dem_step
```

### 1.3 Proxy 两段职责（定位）

| 函数 | 读写 | 对象 |
|------|------|------|
| `proxy_update` | 读节点 x/v/a + `sphere_N*`/`hostTet`；写 PROXY 球 x/v/a | 仅 `MOTION_PROXY` |
| `force_mapping_proxy_to_tet` | 读 PROXY `sphere_f` + N；**累加** `node_f` | 仅 `MOTION_PROXY`；不改球 |

建壳：`sphere_apply_proxy_layer_from_mask`（driver 初始化，非 `coupling_step`）。

---

## 2. 五问契约答案

### Q1. 建时 — `pc_attach` 在哪里建立？

| 项 | 契约 |
|----|------|
| **位置** | **Driver 初始化**（mesh + spheres 就绪之后）；**不**在 `coupling_step` 内每步重建 |
| **相对 Proxy 壳** | 可与 `sphere_apply_proxy_layer_from_mask` **并列或互斥**（见 Q5）；Projection-only 目标形态可不建 Proxy 壳 |
| **依赖数据** | `node_x/y/z`；面连接（`n0,n1,n2` 或 tet 面）；`sphere_x/y/z`（FREE）；刚度 k；`fail_mode=NEVER` |
| **API** | `pc_attach_init` → `pc_attach_project_build` / `pc_attach_project_nearest` |
| **禁止** | 写入 `bond_*`；依赖 `bond_search_interface` |

### Q2. Mapping — 何时更新 anchor？

| 项 | 契约 |
|----|------|
| **API** | `pc_attach_mapping_update`（或由 `pc_attach_apply_force` 内联 mapping） |
| **SYNC 插入点** | **紧邻 `proxy_update` 之后**（同用当前节点状态） |
| **LAG 插入点** | **紧邻 `proxy_update` 之后**（与 Proxy 同一运动学时刻） |
| **与 Proxy 关系** | **并行、独立**：Proxy 更新 PROXY 球；PC 更新 anchor B 缓存；**互不覆盖** |
| **重投影** | 默认关（P4.0）；步内只 Mapping，不改 `w[3]` |

### Q3. Apply — Attachment force 进力链何处？

**机制差异（必须写进 P5.1）：**

| 路径 | 球侧 | 节点侧 |
|------|------|--------|
| Proxy | 力先落在 **PROXY** `sphere_f`（来自 PF/PP） | `force_mapping_proxy_to_tet` 按 N 分摊 |
| PC Attach | 力直接加在 **FREE** A 的 `sphere_f` | **直接**按 `w[3]` 写入三角面 `node_f`（P4.1 已证） |

**SYNC 推荐插入（冻结给 P5.1）：**

```text
... apply_pp_forces ...
... damp / apply_dem ...
clear_node_force
force_mapping_proxy_to_tet          # Proxy → node（若有 PROXY）
if (proto_pc_projection_enable)
    pc_attach_apply_force()         # FREE sphere_f += ; node_f += via w
wall.apply_fem?
fem_step
dem_step
```

约束：

1. **必须**在 `sphere_clear_force` **之后**（SYNC 开头已清），否则球力被清掉。  
2. **必须**在 `clear_node_force` **之后**，否则节点附着力被清掉。  
3. **宜**在 `force_mapping_proxy_to_tet` **之后**（或紧挨其后），使 Proxy 与 PC 节点力相加后再 `fem_step`。  
4. **门控：** `if (proto_pc_projection_enable)`；默认 0 → **零行为变化**。

**LAG：** 因 `force_mapping` 早于 `sphere_clear`，PC 节点写入若跟 Proxy 同点会与「球力时刻」错位。  
**P5.1 契约：** **先实现 SYNC**；LAG 仅文档占位或禁用 PC（`enable` 时要求 SYNC）。

### Q4. Break — 与 `bond_check_break` 边界

| 规则 | 内容 |
|------|------|
| `bond_check_break` | **仅**遍历 `bond_*`；**仅** driver 步后调用（现状） |
| `pc_attach` | **禁止**调用 / 进入 `bond_check_break`；**禁止**共用 `bond_active` / break CSV |
| NEVER | `fail_mode=NEVER` → 保持 `valid=1`；不因 Fn/Ft 失效 |
| `coupling_step` | **不**内嵌 break（保持现状）；P5.1 不把 break 拉进 coupling |

```text
PP Bond        → bond_check_break() → BROKEN
PC Attachment  → fail_mode == NEVER → remains valid
```

### Q5. Mode — Proxy / Projection

| 开关 | 默认 | 含义 |
|------|------|------|
| `proto_pc_projection_enable` | **0** | 关 → coupling 不调 `pc_attach_*`（**生产零变化**） |
| Proxy 壳 / PROXY 球 | 现状 driver 决定 | 无单独 `proto_pc_proxy_enable` 全局时：以是否存在 `MOTION_PROXY` 为准 |

| 组合 | 策略 |
|------|------|
| proj=0, Proxy 现状 | **默认生产**（冻结） |
| proj=1, 无 PROXY 壳 | 目标「远场无球 + 面附着」；P5.1+ 证据算例 |
| proj=1, 有 PROXY | **允许并行**；报告必须分列 Proxy / PC；**禁止**混用 break 叙事 |
| 互斥 | **不强制**；若算例要互斥由 driver 不建壳 / 不建 attach |

**不删除 Proxy。** Projection 是并行能力位，不是替换令。

---

## 3. 对齐后的产品时序（SYNC + 可选 PC）

```text
Initialization (driver)
    │
    ├── [optional] Proxy shell (sphere_apply_proxy_layer_from_mask)
    ├── [optional] bond_search_* / bond_create   (PP domain / PF if Proxy)
    └── if proj: pc_attach_project_*            (NEVER; pc_attach_* table)
              │
              ↓
coupling_step (SYNC)
    sphere_clear_force
    proxy_update
    if proj: pc_attach_mapping_update           # Q2
    apply_pp_forces                             # PP only
    damp / apply_dem
    clear_node_force
    force_mapping_proxy_to_tet                  # Proxy → nodes
    if proj: pc_attach_apply_force              # Q3: FREE + face nodes
    apply_fem / fem_step / dem_step
              │
              ↓
driver (fracture cases only)
    bond_check_break                            # PP only; never PC
```

---

## 4. DoD 勾选

| DoD | 状态 |
|-----|------|
| `coupling_step` 现状调用链完整定位（LAG/SYNC） | **是** |
| Proxy mapping / force mapping 定位 | **是** |
| `pc_attach` 建立位置确定 | **是**（driver init） |
| `pc_attach` mapping 插入点确定 | **是**（`proxy_update` 后） |
| `pc_attach` force apply 插入点确定 | **是**（SYNC：`clear_node`+proxy map 后） |
| PP break 与 PC 生命周期分离 | **是** |
| Proxy / Projection mode 规则明确 | **是** |
| 默认生产路径零变化 | **是**（enable 默认 0；本阶段无代码改） |
| 无业务代码修改 | **是** |
| 不运行 BR2 作为验收 | **是** |

**Phase 5.0 = PASS。**

---

## 5. 明确未做 / 禁止等同

- 未改 `coupling_step.c`  
- 未接 BR2  
- 未标定 k  
- 未宣称产品 Projection 可用  

---

## 6. P5.1 资格与建议执行令

P5.0 DoD 已全勾 → **有资格**讨论最小实现。

建议令（仍须另发）：

> 执行 Phase **5.1**：按本审计 SYNC 插入点，在 `coupling_step` 中门控接入  
> `pc_attach_mapping_update` / `pc_attach_apply_force`（`proto_pc_projection_enable`）；  
> **默认仍为 0**；不接 BR2；另附最小 coupling 冒烟 driver（可选）。

**更新：** Phase **5.1 PASS**（2026-08-10）— 见 `docs/ADR027_Phase5.1_Coupling_PC_Gate.md`。

开放实现注意：

1. LAG 下 PC 默认拒绝或 no-op（文档已写）。  
2. `pc_attach_apply_force` 已写 `node_f`：勿再经 `force_mapping_proxy_to_tet` 二次映射。  
3. 报告：PC 力 / Proxy 力 / PP break 分列。

---

*End of Phase 5.0 Audit Result.*
