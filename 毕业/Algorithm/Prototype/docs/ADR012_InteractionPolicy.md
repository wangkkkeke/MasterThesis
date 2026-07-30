# ADR012 — Interaction Policy

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted**（Prototype v0.1 Architecture Baseline）  
**符合性验证：** **PASS（Implementation conforms to Architecture）**（2026-07-23）  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/ADR012_InteractionPolicy.md`

**依赖：** ADR011 Sphere Identity Initialization  
**取代：** ADR009 中关于 PP/PF/FF、Wall、邻域建键策略的部分  
**索引：** `ADR_INDEX.md`  
**审查记录：** `../Result/SPHERE_VTK_AUDIT/ADR012_interaction_review.txt`  
**冻结：** `FREEZE_GENERATOR_IDENTITY.md`（Generator=Global；Identity=Legacy Host）

---

## 一句话决策

本 ADR 定义**允许哪些相互作用**（Interaction Policy），不定义 Sphere 身份，也不定义连续体几何。

---

## 与 Topology 的区别


| Topology（图）    | Policy（本 ADR）                      |
| -------------- | ---------------------------------- |
| 谁与谁在邻域内相邻      | 相邻之后是否激活、何种本构                      |
| Neighbor Graph | PP / PF / FF / Wall / Contact 允许规则 |


日后改“PP 弱连接 / 仅压缩 / 弹性”只改本 ADR，不动 ADR010/011。

---



## 决策细则（Prototype v0.1）



### 1. 邻域搜索

- 几何邻域搜索可统一（如 `bond_search_neighbor`）。
- Bond 类型（PP / PF / FF）由**两端 Sphere 身份**自动分类，不由空间分区标签预设。



### 2. Bond 激活策略


| 类型              | v0.1 策略                      |
| --------------- | ---------------------------- |
| FF（Free–Free）   | Active（DEM 本构）               |
| PF（Proxy–Free）  | Active（FEM–DEM 耦合通道）         |
| PP（Proxy–Proxy） | **默认 Inactive**（非 Forbidden） |


理由：FEM 区变形已由连续体承担；默认激活 PP 易与 FEM 刚度并联双计。  
若需弱连接/仅压缩等，通过修订本 ADR 的 Policy 条目启用，无需改 Identity。

### 3. Wall Contact

- DEM 侧墙接触：**仅 Free**。
- Proxy **不**参与 `apply_to_dem` 墙接触。
- FEM 侧载荷仍走节点 / `apply_to_fem`（或对照路径的 Dirichlet）。



### 4. 与 Solver 的接口

- 力与运动学推进遵循 **ADR005**（SYNC / Mapping）。
- 本 ADR 只回答“哪些相互作用允许进入求解器输入”。

---



## 明确非目标

- 不定 Proxy/Free 如何生成（ADR011）。
- 不定 Mesh/Zone（ADR010）。
- 不定 SYNC 顺序（ADR005）。
- 实现须另行明确下令；本 Accepted 仅冻结相互作用策略，不自动授权改代码。

---



## 验收门禁（编码后）

1. 有效相互作用集合与 Policy 表一致（默认：FF+PF active；PP inactive）。
2. Wall DEM 接触集合 ⊆ Free 集合。
3. 开启 PP 的任何实验必须先修订本 ADR 再改代码。

---

## 符合性审查结论（2026-07-23）

**判定：PASS（Implementation conforms to Architecture）。**  
**修改 Bond/Solver/SYNC：No。**

Global 基线（bonds=586）：

| 检查 | 结果 |
|------|------|
| PP total / active / inactive | 372 / 0 / 372 — Active==0 PASS |
| PF total / active | 38 / 38 PASS |
| FF total / active | 176 / 176 PASS |
| Wall→Proxy DEM | 0 PASS |
| Wall→Free eligible | 105 PASS |

`bond_create` 已实现 PP=INACTIVE；`wall_contact_apply_to_dem` 仅 Free。

---

## 符合性审查结论（2026-07-23）

**判定：PASS（Implementation conforms to Architecture）。**  
**修改 Bond/Solver/SYNC：No。**

Global 基线（`ADR012_interaction_review.txt`）：

| 项 | 结果 |
|----|------|
| PP | total=372，active=0，inactive=372 PASS |
| PF | total=38，active=38 PASS |
| FF | total=176，active=176 PASS |
| Wall→Proxy DEM | 0 PASS |
| Wall→Free eligible | 105 PASS |

既有 `bond_create` / `wall_contact_apply_to_dem` 已符合 ADR012 Policy。

