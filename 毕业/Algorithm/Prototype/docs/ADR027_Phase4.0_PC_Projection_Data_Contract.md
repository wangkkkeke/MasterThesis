# ADR027 Phase 4.0 — PC Projection Data Contract（Accepted）

**状态：** **Accepted — Data Contract Frozen & CLOSED**（2026-08-10）  
**收口纪律：** 4.0 **不再**向动力学实现扩展；动力学仅属 Phase **4.1+**。  
**执行令（已完成）：** 仅规格与头文件契约；**无**力核、**不改** Bond-led、**不替** Proxy  
**问题定义：** `docs/ADR027_Phase4_PC_Projection_Interface.md`  
**代码契约：** `include/pc_projection_attach.h`（类型/枚举/字段；**无** `.c` 力核）  

**不得声称：** Projection 已实现或已验证（4.0 无力核）。

---

## 0. 范围与非范围

| 在 4.0 内 | 不在 4.0 内 |
|-----------|-------------|
| 概念三分的数据表达 | `coupling_step` 接入 |
| 附着记录字段与策略枚举 | 面搜索算法实现 |
| 与 Proxy / PP Bond 开关约定 | 巴西/条带算例改默认界面 |
| API 名称占位（返回未实现） | `bond_check_break` 复用 |

---

## 1. 实体与命名（冻结）

| 名称 | 含义 |
|------|------|
| **PC Projection Attachment** | Particle–Continuum 界面附着关系（口语「键」的规范名） |
| **Anchor B** | 面上材料点；参数坐标冻结 |
| **Sphere A** | DEM 球心（通常 `MOTION_FREE`） |

**禁止默认：** 将本实体称为未加标签的 `bond` 并写入 `bond_sphereA/B` 主表。

存储建议名（SoA 前缀，4.1 实现时遵守）：

```text
pc_attach_*     /* 附着表，独立于 bond_* */
```

---

## 2. 三层数据职责

### 2.1 Projection 层（建时写入，默认此后只读参数）

| 字段（逻辑名） | 类型意图 | 说明 |
|----------------|----------|------|
| `sphere_id` | int | 球 A |
| `face_id` | int | 面句柄（实现定义：surface tri id 或 tet+local face） |
| `xi`, `eta` | double | 面参数 / 面积坐标（三角形可用面积坐标 3 分量，见下） |
| `L0` | double | 建时 \(\\|\mathbf{x}_A-\mathbf{x}_B\\|\) 或 0（纯罚相对位移）— **Law 参数，建时可选写** |
| `valid` | int | 1=附着有效 |

三角形面积坐标可选扩展：`w1,w2,w3` 且 `w1+w2+w3=1`，与 `xi,eta` 二选一规范；**4.1 实现前必须选定一种并写死**。

**4.0 选定（冻结）：** 三角形用 **面积坐标 `w[3]`**；四边形预留 `xi,eta` 但不在 4.1 范围。

### 2.2 Mapping 层（每步计算，可不持久化）

| 量 | 公式 |
|----|------|
| \(\mathbf{x}_B\) | \(\sum_a N_a(w)\,\mathbf{x}_{node_a}(t)\) |
| \(\mathbf{v}_B\)（可选） | \(\sum_a N_a(w)\,\mathbf{v}_{node_a}(t)\) |

不存为独立 DOF；不进入 DEM 积分。

### 2.3 Interface Interaction 层

| 字段（逻辑名） | 说明 |
|----------------|------|
| `stiffness_k` | 附着弹簧刚度 \(k\) |
| `damping_c` | 可选相对速度阻尼；默认 0 |
| `fail_mode` | 见 §3 |
| `force_ax/ay/az` | 可选诊断：上一步作用在球上的力 |

默认力律（与问题定义一致）：

\[
\mathbf{F}_A = -k(\mathbf{x}_A-\mathbf{x}_B) - c(\mathbf{v}_A-\mathbf{v}_B)
\]

节点：\(-\mathbf{F}_A\) 按 \(N_a\) 分摊。

---

## 3. `fail_mode`（不可断语义 — 契约冻结）

```text
PC_ATTACH_FAIL_NEVER     = 0   /* 默认：界面附着永不失效 */
PC_ATTACH_FAIL_OPTIONAL  = 1   /* 预留；4.0 不定义断裂准则 */
```

| 规则 | 内容 |
|------|------|
| `NEVER` | **不得**调用 `bond_check_break`；无 `BROKEN` 态 |
| `OPTIONAL` | 4.0 **不实现**；启用前须另开 ADR/Phase |

「不可断」≡ **`fail_mode = NEVER`**，≠ `bond_ft = ∞`。

---

## 4. 运行时开关（与 Proxy 并存）

```text
proto_pc_projection_enable   /* 0=关（默认）；1=允许投影附着管线 */
proto_pc_proxy_enable        /* 既有 Proxy；默认保持现行为，不因 4.0 关闭 */
```

| 组合 | 含义 |
|------|------|
| projection=0, proxy=现状 | 产品默认（4.0 不改默认） |
| projection=1, proxy=0 | 远场无壳层球 + 面附着（目标形态） |
| projection=1, proxy=1 | **允许但必须分报告**；禁止混讲 first_break |

4.0 **只声明符号名**；不改 `proto_soa.c` 默认行为（避免半接入）。符号在头文件以 `#define` / 注释占位；**4.1** 再挂 `extern int`。

---

## 5. API 契约（占位，4.0 可无实现体）

```text
pc_attach_clear(void)
pc_attach_project_build(...)     /* Projection：填表；fail_mode 默认 NEVER */
pc_attach_mapping_update(void) /* Mapping：算 x_B 缓存可选 */
pc_attach_apply_force(void)      /* Interaction：弹簧力 → sphere_f / node_f */
pc_attach_count / pc_attach_verify_never_broken(...)
```

返回值约定：未实现时返回 `-1` 且不改 SoA（4.1 起提供真实现）。

**禁止 4.0：** 在 `coupling_step` 中调用上述 API。

---

## 6. 与 PP Bond / Result 的边界

| 项 | 契约 |
|----|------|
| 存储 | 独立 `pc_attach_*`；不写入 `bond_num` 主路径 |
| 断裂 | 不进入 `bond_break.csv` 默认流 |
| Result/Assembly | 4.1+ 优先经 InteractionResult（对齐 ADR017）；4.0 不接线 |
| G-MIG emit | 不自动包含 PC attach |

---

## 7. 验收（Phase 4.0 自身）

| 门 | 判据 |
|----|------|
| 文档 Accepted | 本文 + 问题定义仍一致 |
| 头文件存在 | `include/pc_projection_attach.h` 含枚举与结构 |
| 无动力学副作用 | 无新 `.c` 力核；coupling 未改 |
| 默认物理 | Bond-led / Proxy 行为未改 |

**4.0 PASS ≠ 投影力学可用。**

---

## 8. 开放点（留给 4.1，须在实现前勾选）

| ID | 问题 | 4.0 状态 |
|----|------|----------|
| Q1 | `face_id` 编码：全局 surface id vs (tet,iface) | 头文件用 `face_id` + `tet_id`/`local_face` 可选字段 |
| Q2 | 建时 L0：用初始间距还是罚相对位移从 0 | 字段保留；默认建议 L0=建时距离 |
| Q3 | 重投影 | 默认关 |

---

## 9. 契约层正式收口（2026-08-10 确认）

**P4.0 止于此。** 不得再向本阶段追加动力学 / SoA 力核 / coupling 接入。

边界（复述冻结）：

* `w[3]` = 三角形面参数坐标数据表达  
* `fail_mode=NEVER` = **Interface Attachment Policy**（不经 `bond_ft`）  
* 不复用/改造 `bond_*` 作 PC 实现  
* 不改变 Bond-led / Proxy 默认路径  
* **无**力核 → **不得声称** Projection 已实现或已验证  

## 10. P4.1 已执行（证据，非契约扩展）

P4.1 PASS 见 `docs/ADR027_Phase4.1_PC_Projection_Evidence.md`。  
**本契约文件仍 CLOSED** — 不以 P4.1 回改 4.0 边界。

下一可选令：Phase **4.2**（多附着冒烟）。

---

*End of Phase 4.0 Data Contract. Closed.*
