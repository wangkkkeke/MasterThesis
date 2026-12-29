# ADR027 Phase 4 — PC Projection Interface · 问题定义冻结（Pre-Code）

**状态：** Problem Definition Locked + P4.0 CLOSED + **P4.1–P4.3 PASS**（2026-08-10）  
**契约：** `docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md`  
**证据：** P4.1 · P4.2 · `docs/ADR027_Phase4.3_NEVER_vs_PP_Break.md`  
**实现：** `interaction/pc_attach.c`（证据路径；**未**改 coupling 产品默认）  

Phase 4 证据链收口（概念验证闭环）。

**准确结论：** PC Projection/Attachment 的数据契约、映射/附着机制以及
`NEVER` 与 PP Bond 断裂语义的独立性已完成**最小证据闭环**。
Interface Attachment **不是** PP Bond 的特殊情况。

**禁止等同：** 完整 FEM–DEM coupling 已验 · BR2 可直接换 Projection ·
复杂网格已验 · 界面参数已标定 · Proxy 可删。

建议下一步（另令）：**Phase 5.0** 产品 coupling 接入前契约审计  
（规格已冻结：`docs/ADR027_Phase5.0_Coupling_Contract_Audit_Plan.md`）。  
P4 不再追加工作。

---

## 0. 阶段纪律

| 允许（本文件） | 禁止（直至另下执行令） |
|----------------|------------------------|
| 问题定义、概念三分、开放问题列表 | 写 SoA / 改 coupling / 新 driver |
| 与 Proxy / PP Bond 的边界 | “先写个投影键试试” |
| 验收问题怎么问 | 巴西全案改界面 |

**下一动作：** 仅当用户明确「执行 Phase 4.1」时才编码（4.0 契约已 Accepted）。

---

## 1. 必须拆开的三个概念

```text
┌─────────────────────────────────────────────────────────────┐
│  Projection（几何）                                         │
│  回答：锚点 B 在参考/面参数空间落在哪里？                    │
│  不回答：力多大、能不能断、怎么跟 FEM 同步运动学细节名       │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Mapping / Kinematics（运动学更新）                          │
│  回答：给定面节点位移后，x_B(t) 如何由形函数得到？           │
│  不回答：球–锚点之间用什么本构；是否“键断裂”                │
└─────────────────────────────────────────────────────────────┘
                              │
                              ▼
┌─────────────────────────────────────────────────────────────┐
│  Interface Interaction（界面力学关系 + 可断性策略）           │
│  回答：A(球心) 与 B(锚点) 之间传什么力？是否允许失效？       │
│  不回答：B 在面上的参数坐标如何首次选定（那是 Projection） │
└─────────────────────────────────────────────────────────────┘
```

| 概念 | 是 | 不是 |
|------|----|------|
| **Projection** | 一次（或周期性）几何查询：球 → 面 → 面内点 + 面积坐标 | 不是 PP Bond；不是 Proxy 球 |
| **Mapping** | 每步：参数坐标固定 → `x_B = Σ N_i(ξ) x_node_i(t)` | 不是“建键”；不是 soft contact |
| **Interface Interaction** | A–B 之间的力律 + **是否允许失效** | 不得默认等同 `bond_compute_force` / `bond_check_break` |

**红线：**  
不得用「再往 `bond_*` 表塞一行、复用 `bond_check_break`」作为**未经论证的默认**，否则会把 PC 界面重新折叠回 PP Bond，破坏 ADR027 双家族原则。

---

## 2. 老师原意 → 规范表述

### 2.1 场景几何

- **DEM 子域**布球；**远场 FEM** 可不布球（与 Proxy 壳层球路径并行可选）。  
- 对靠近 FEM 外露界面的 DEM 球：找 **最近表面**（实现时再定 tet face / surface mesh）。  
- 球心 **投影（或最近点）** 到该面上的点 **B**。

### 2.2 「固定点」指什么（冻结）

> **B 是面材料点（material point on the continuum surface）**：  
> 在**面的参数坐标 / 面积坐标** \((ξ,η)\)（或等价形函数权重）上**固定**；  
> **不是**空间中的固定欧氏点。

因此：

- FEM 变形后，**B 的空间坐标变**；  
- **B 在参考面上的参数地址不变**（小变形/同拓扑网格假设下；大滑移重投影属另案）。

这与现有 **Proxy** 不同：

| | Proxy（CAP-PC-P） | Projection Anchor（CAP-PC-J 目标） |
|--|-------------------|-------------------------------------|
| 实体 | 真实球，挂在 **体** tet 内 | **无** FEM 区球；锚点在 **面** 上 |
| 运动 | 球位 = 体形函数插值 | 锚点位 = **面**形函数插值；球仍由 DEM 积分 |
| 传力 | 球上力映射回体节点 | A–B 交互力：球 + 面节点 |

---

## 3. 力学关系：A–B 之间是什么？（问题锁死）

记：

- \(A(t)\)：DEM 球心（`MOTION_FREE` 积分）  
- \(B(t)\)：面锚点（由 Mapping 从节点位移得到，**不独立积分**）

### 3.1 推荐主语义（冻结为 P4 默认假说）

> **弹性约束 / 罚弹簧（Interface Penalty / Attachment Spring）**  
> 在 \(A\) 与 \(B\) 的相对位移上产生恢复力；  
> 力回传到球与面节点。

一阶写法（规格层，非实现）：

\[
\mathbf{u}_{rel} = \mathbf{x}_A - \mathbf{x}_B,\quad
\mathbf{F}_{A\to B} = -k\,\mathbf{u}_{rel}\ \text{（可再加阻尼）}
\]

- 球：\(+\mathbf{F}\) 或 \(-\mathbf{F}\)（作用反作用）  
- 节点：按面形函数分摊 \(-\mathbf{F}\)（或 \(+\mathbf{F}\)）

### 3.2 明确**不是**默认的东西

| 易混 | P4 默认是否采用 |
|------|-----------------|
| 与两个 DEM 球之间的 **PP Bond** 同一套 `bond_active/break` | **否**（除非未来显式开「兼容适配器」议题） |
| 纯运动学：**强制** \(\mathbf{x}_A \equiv \mathbf{x}_B\)（硬约束 / Lagrange） | **不作为 Phase 4.1 默认**；可列为扩展选项 |
| 仅罚接触（只压不拉） | **不作为**老师「绑定」主语义；绑定通常拉压都有 |

### 3.3 与「键」一词的用语纪律

老师口语「形成一个键」在架构上应记为：

> **Interface Attachment（界面附着关系）**  

书面/代码命名建议：

- `iface_attach_*` / `pc_projection_attach_*`  
- **避免**未经标注直接叫 `bond_*` 且与 PP Bond 共用 break 管线  

若实现上暂时借用弹簧公式，文档必须写：**Law 同源 ≠ Entity 同类**。

---

## 4. 锚点如何随 FEM 变形更新？（Mapping 锁死）

### 4.1 建立时（Projection，一次）

1. 选球 \(i\) 与候选 FEM 外露面。  
2. 求面上距球心最近的点 → 得参数 \((ξ^*,η^*)\)（或面积坐标）。  
3. **写入附着记录并冻结参数坐标**（及面/单元 id）。

### 4.2 每步（Mapping，反复）

\[
\mathbf{x}_B(t)=\sum_{a=1}^{n_e} N_a(ξ^*,η^*)\,\mathbf{x}_{node_a}(t)
\]

同理可映射速度（若需阻尼）。

### 4.3 不在每步做的事（默认）

- **不**每步重新「最近面搜索」改变 \((ξ^*,η^*)\)（那会变成滑动接触搜索，另能力）。  
- **不**用体 tet 形函数冒充面锚点（与 Proxy 体插值区分）。

### 4.4 开放（执行前可再选，但须单列）

| ID | 问题 | 可选 |
|----|------|------|
| Q1 | 面数据来自表面三角还是 tet 外露面枚举？ | 实现选型 |
| Q2 | 大变形后面翻转/失效时是否允许重投影？ | 默认关；另 flag |
| Q3 | 一球一面 vs 一球多面附着？ | 4.1 建议一面 |

---

## 5. 「不可断」是什么？（关键锁死）

### 5.1 结论（冻结）

> **「不可断」是 Interface Attachment 的约束/策略属性（Interface Constraint Policy），  
> 不是 PP Bond 的 `bond_ft` / `bond_check_break` 语义的默认别名。**

| 说法 | 正确归属 |
|------|----------|
| 界面不允许沿 FEM–DEM 交界先坏 | **PC Interface Policy：`fail_mode = NEVER`（或等效）** |
| DEM 内部键可断 | **PP Bond Law**（Phase 3 已有） |
| 把界面行塞进 `bond_active` 并设 `ft=∞` | **仅允许作显式兼容适配**；不得当作概念定义 |

### 5.2 为什么必须分开

若「不可断 = 普通 Bond + Ft 极大」：

1. 与 PP 断裂统计、VTK BondState、first_break 语义纠缠；  
2. 老师要的是 **界面不作为破坏面**，不是「界面也是一种可标定 BPM 键」；  
3. 未来若界面要改成硬约束，应换 Constraint，而不是改 Ft。

### 5.3 策略枚举（规格层）

```text
iface_fail_mode:
  NEVER      — Phase 4 默认（对应老师「可设不可断」主用）
  OPTIONAL_BREAK — 预留；须单独 Law/准则，不得静默等同 PP break
```

`NEVER`：不调用 PP `bond_check_break`；无 `BROKEN` 态；附着关系在仿真窗内持续。

---

## 6. 与现有 Proxy / PP Bond 的并存规则

| 能力 | Phase 4 态度 |
|------|----------------|
| CAP-PC-P Proxy | **保留**；不删除、不默认替换 |
| CAP-PP-B / PP Law | **不动**默认 Bond-led |
| CAP-PC-J Projection | **新增并行**；算例开关 |

算例不得在未标注时混用「Proxy 球 + 投影附着」却共用同一 break 表讲故事。

---

## 7. Phase 4 成功问题（定义级，非代码 DoD）

P4 规格/实现要能**分别回答**：

1. **Projection：** 给定球，\((ξ,η)\) 是否唯一定义且可复现？  
2. **Mapping：** 节点动后，\(B\) 是否仍在同一材料点？  
3. **Interaction：** \(A\)–\(B\) 力是否作用反作用、节点分摊是否守恒（量级）？  
4. **Constraint Policy：** `NEVER` 下是否**永不**进入界面失效态？  

**不是** P4 必答：巴西峰值、嵌入消失、随机布球更优。

---

## 8. 建议执行切片（仍须另令）

| 代号 | 内容 | 产出 |
|------|------|------|
| **4.0** | 数据契约 + 头文件类型（**已 CLOSED**；不再扩动力学） | 规格 Accepted |
| **4.1** | 独立单球–三角面：Projection+Mapping+Attachment+NEVER + 力闭合 + **VTK**；不接 BR2、不动 P3 | **PASS**（`ADR027_Phase4.1_…`） |
| **4.2** | 条带远场无球 + 多附着冒烟（合成几何；不接 BR2 产品） | **PASS**（`ADR027_Phase4.2_…`） |
| **4.3** | 界面 NEVER vs 域内 PP 可断对照钩 | **PASS**（`ADR027_Phase4.3_…`） |

---

## 9. 执行令模板（防 scope 膨胀）

推荐：

> 执行 ADR027 Phase **4.0**：仅落地 PC Projection **问题定义与数据契约**（已锁本文），  
> **不写** 动力学驱动、**不改** Bond-led、**不替** Proxy。

或：

> 执行 Phase **4.1**：独立单球–三角面投影附着最小证据；Interface Attachment ≠ PP Bond；  
> fail_mode=NEVER；不接 BR2、不动 P3；产出含 **VTK**。

**避免：**「实现投影键并改巴西默认界面」。

---

## 10. 冻结摘要（可贴组会）

1. **Projection** = 选面上材料点参数；**Mapping** = 参数固定、随节点更新 \(B\)；**Interaction** = \(A\)–\(B\) 力学。  
2. 默认力学 = **界面附着弹簧（罚/弹性）**，不是硬锁死 \(A\equiv B\)，也不是 PP Bond。  
3. **不可断** = **Interface Constraint Policy（NEVER）**，不是 `bond_ft=∞` 的同义词。  
4. 与 Proxy / PP Bond **并行**；禁止概念混用。  
5. **无执行令 → 无编码。**

---

*Problem definition locked. Coding deferred.*
