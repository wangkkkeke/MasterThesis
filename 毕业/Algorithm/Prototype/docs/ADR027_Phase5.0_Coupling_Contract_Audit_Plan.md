# ADR027 Phase 5.0 — PC Projection 产品 Coupling 接入前契约审计（规格冻结）

**状态：** **PASS — Contract Audit Complete**（2026-08-10）  
**结果正文：** `docs/ADR027_Phase5.0_Coupling_Contract_Audit.md`  
**定位：** 接入前契约审计（已完成）；**不是**实现 coupling  
**本阶段：** 无业务代码修改 · 默认路径未改 · 未跑 BR2  

下一动作：仅「执行 Phase 5.1」时按审计 SYNC 插入点做最小门控接入。

---

## 0. 执行令（已执行）

> **执行 Phase 5.0（PC Projection 产品 coupling 接入前契约审计）：**  
> 只读审计现有 `coupling_step` 的 Proxy 映射与力传递链，确定 `pc_attach_*` 的建时、Mapping、Apply、失效顺序及与 Proxy 的并行开关/互斥规则；  
> **不修改代码、不改变默认路径、不接入 BR2。**

---

## 1. 与 P4 / P5.1 的边界

| 阶段 | 是什么 | 不是什么 |
|------|--------|----------|
| **P4** | 能力证据节点（已 CLOSED） | 产品耦合路径 |
| **P5.0** | 架构/时序契约审计 | 写 `coupling_step` 接入码 |
| **P5.1** | （另令）产品 coupling 最小实现 | 本阶段自动延续 |

**不向 P4 再加东西。**

---

## 2. 必须回答的 5 个问题

| # | 问题 | 必须得到的结果 |
|---|------|----------------|
| **1. 建时** | `pc_attach` 在哪里建立、依赖哪些 FEM/DEM 数据 | 建时插入点 + 前置数据清单 |
| **2. Mapping** | 每步何时更新 anchor；与 Proxy mapping 先后 | 相对 `proxy_update` 的顺序契约 |
| **3. Apply** | Attachment force 在 `coupling_step` 何处进力链 | 相对 `apply_pp_forces` / `force_mapping_proxy_to_tet` 的插入点 |
| **4. Break** | 与 `bond_check_break` 的执行边界 | **禁止**共用 break 状态；NEVER 生命周期独立 |
| **5. Mode** | Proxy / Projection 并行还是互斥；默认保持什么 | 开关规则；**默认生产路径 = 现状（Proxy / Bond-led）零变化** |

---

## 3. 目标时序图（审计须对齐或标注偏差）

```text
Initialization
    │
    ├── Proxy mapping setup / shell (existing)
    └── PC Projection attachment build (pc_attach_project_*)
              │
              ↓
       FEM / DEM state
              │
              ↓
          Mapping
       ┌──────┴──────┐
       ↓             ↓
   Proxy map     PC anchor map
   (proxy_update) (pc_attach_mapping_update)
       │             │
       └──────┬──────┘
              ↓
        Force application
       ┌──────┴──────┐
       ↓             ↓
   Proxy force    PC attach force
   (force_mapping_ (pc_attach_apply_force)
    proxy_to_tet)         │
       │             │
       └──────┬──────┘
              ↓
          DEM / FEM
              │
              ↓
       PP Bond break          ← bond_check_break (domain PP only)
       PC NEVER policy        ← fail_mode=NEVER; never share break table
```

生命周期必须独立：

```text
PP Bond
 → bond_check_break()
 → BROKEN

PC Attachment
 → fail_mode == NEVER
 → remains valid
```

---

## 4. DoD（全部勾选才算 P5.0 PASS）

* [x] `coupling_step` 现状调用链完整定位（含 LAG / SYNC 两分支）
* [x] Proxy mapping / force mapping 定位
* [x] `pc_attach` 建立位置确定（建议点，非已实现）
* [x] `pc_attach` mapping 插入点确定
* [x] `pc_attach` force apply 插入点确定
* [x] PP break 与 PC attachment 生命周期明确分离
* [x] Proxy / Projection mode 规则明确
* [x] 默认生产路径零变化（文档声明 + 代码未改）
* [x] **无业务代码修改**
* [x] **不运行 BR2 作为验收**

产出物：**`docs/ADR027_Phase5.0_Coupling_Contract_Audit.md`**（审计结果）+ 本规格。

---

## 5. 非范围

- 实现 `pc_attach_*` 接入 `coupling_step`
- 改 `proto_pc_projection_enable` 默认
- 删除 / 替换 Proxy
- BR2 / 巴西算例切换界面
- 刚度标定

---

## 6. 通过后资格

仅当本 DoD 全勾选，才有资格讨论：

> 执行 Phase **5.1**：产品 coupling 最小实现（仍须另令；默认路径策略在 5.0 已写死）。

---

*Phase 5.0 plan frozen. Wait for execute order.*
