# ADR027 — Capability Framework（可组合能力架构）

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted — Frozen route**（2026-08-06；用户确认：重要决策必须 md 完整记录；后续按清单执行）  
**路径：** `Prototype/docs/ADR027_Capability_Framework.md`  
**性质：** **Framework Capability** 决策 —— 定义 Prototype **应同时具备**的能力模块与模块契约；**不是**替代旧方案的单线 Roadmap  
**逻辑依赖：** ADR010–012 · ADR017–021 · ADR022–023 · ADR024–026 · ADR025（D3 目标语义保留）  
**会议源：** 2026-08-06 严成增–王可 研讨（巴西/共生/建键/界面/颗粒嵌入）及会后路线澄清  

---

## 0. One-line freeze

> **Prototype 的演进对象是一组可开关、可组合的能力模块（Geometry · Neighbor · Builder · Particle–Particle Law · Particle–Continuum Coupling · Loading · Validation），而不是某一种实现路径（规则布球、固定 Bond、Proxy 或 Projection）的串行替换。**

---

## 1. 背景与问题

### 1.1 既往叙述的偏窄风险

若将 Prototype 长期叙事收窄为：

```text
Global Sphere → Proxy → Bond → case driver
```

则容易产生错误后续：

1. **新算法替代旧算法**（Projection 淘汰 Proxy；RSA 淘汰 Grid）。  
2. **会会议建议当成时间顺序**（先做 A，以后做 B）。  
3. **将 Bond 绑在排法上**（规则格子即拓扑 → 建键）。  
4. **将 Contact 与 Bond 的本构顺序写死**进“架构流水线”。  
5. **将界面耦合当作粒子键的特例**，导致无法独立设置“界面不可断 / DEM 内部可断”。

### 1.2 会议真正要求的对象

导师讨论包含（并行，非整除替换）：

| 主题 | 能力含义 |
|------|----------|
| 致密 / 更随机 / 填满 / 可更小 | **多生成器** + 算例布置 |
| 加载板应先触 DEM；破坏应在 DEM 内部 | **布置与验收**（不是换架构名） |
| 任意排列；自动判断邻接后如何产生键 | **Neighbor ≠ Builder** |
| 颗粒间接触与粘结两种 | **PP Interaction Law 可组合** |
| 投影点–球心绑定、可不可断 | **PC Coupling 的另一族实现** |
| 嵌入怀疑加载速度 / Kn·Ks | **Loading + Law 参数**，非先拆架构 |

会后澄清（用户明确）：

> **不要按开发顺序理解，而要按 Framework Capability 矩阵理解。**  
> 各能力**可分别开关**、**并行研究**，**不互相消灭**。

### 1.3 决策要解决的核心问题

在不推翻已冻 ADR（加载栈、SoA、Interaction Result 证据链）的前提下，冻结：

1. 模块分层与**禁止耦合**规则；  
2. Capability 编号与完成定义；  
3. 与 ADR025 D3 / 现有代码的**映射与渐近适配策略**；  
4. **Phase 执行清单** —— 后续实现不得偏离。

---

## 2. 决策（Normative）

### 2.1 架构原则（冻结）

| # | 原则 | 说明 |
|---|------|------|
| P1 | **能力并行** | 能力矩阵上的条目是共存选项，不是阶段灭杀 |
| P2 | **实现可替换** | 每条能力可有多种 backend；算例选型 |
| P3 | **四解耦** | Generator ⊥ Bond；Neighbor ⊥ 建键决策；PP Bond ⊥ Interface；Builder ⊥ 本构积分 |
| P4 | **本构不定序** | Contact / Bond / Contact+Bond 由 Material·Law 选型；能力层只保证**可表达** |
| P5 | **双家族 Interaction** | Particle–Particle 与 Particle–Continuum **并列**；不可把后者降为前者的枚举特例而共享破坏准则 |
| P6 | **力路责任分离** | 新路径优先 **Interaction Result → Assembly**（对齐 ADR017–021）；禁止无限膨胀“一种接触文件里写死一切” |
| P7 | **交付语义保留** | ADR025：远场 FEM + 局部 DEM + 界面耦合；**挂接方式**升级为多 Interface 能力，不否定 D3 |
| P8 | **验收≠架构** | 板先触 DEM、DEM 内先裂、嵌入诊断 = 算例/V 钩；不得替代模块边界 |
| P9 | **禁止空降重写** | 适配器 + 渐进挂接；默认策略须保持现状可回归 |

### 2.2 权威架构图

```text
                         Prototype Runtime
                                │
        ┌───────────────────────┼───────────────────────┐
        │                       │                       │
    Geometry                 Interaction            Loading / BC
        │                       │                       │
 Particle Generator      Neighbor Search            Plate / Wall …
 Mask / Clip             → Candidate Pair           (ADR016 family)
        │                       │
        │              Interaction Builder
        │                 ╱              ╲
        │                ╱                ╲
        │     Particle–Particle      Particle–Continuum
        │      Contact Law              Proxy Map
        │      Bond Law                 Projection Bond
        │      (C | B | C+B …)          InterfaceBond …
        │                       │
        │              Interaction Result
        │              Assembly → sphere_f* / node_f*
        │
   FEM Solver · DEM Solver · Coupling Step (ADR005)
```

可选“更漂亮”的家族视图（与上图等价）：

```text
                 Prototype
                     │
 ┌───────────────────┼───────────────────┐
 │                   │                   │
Geometry          Interaction        Loading
 │                   │                   │
 │            ┌──────┴──────┐           │
 │            │             │           │
Particle     Particle–Particle     Particle–FEM
 │            │             │           │
Grid        Contact      Bond      Proxy
RSA         Friction     BPM…      Projection
Dense        …            …        InterfaceBond
```

**最大优点：**

- Geometry 不关心 Interaction  
- Neighbor 不关心 Bond  
- Bond 不关心 FEM  
- Interface 不关心“粒子键排法”

### 2.3 模块契约（冻结）

| 模块 | 输入 | 输出 | **禁止** |
|------|------|------|----------|
| **Particle Generator** | 区域 / 参数 / mask | 球坐标、半径、可选质量 | 写键表；写界面实体；决定破坏准则 |
| **Neighbor Search** | 球几何 + rcut 等 | **Candidate Pair** 集合 | 决定“建不建 Bond”；写 PP/PC Law 参数；写求解器 DOF |
| **Interaction Builder** | Candidate + 策略/材料标签 + 几何/角色标签 | 交互实体（Contact 槽 / Bond 槽 / Interface 槽） | 时间积分；绕开 Result 直接堆副作用于全域 |
| **PP Contact Law** | 实体状态 | 力（及可选摩擦等） | 访问 FEM 形函数；伪装 Interface |
| **PP Bond Law** | 实体状态 | 力 + 可选失效 | 独吞“所有邻接”定义 |
| **PC Proxy Law** | Proxy 身份 + 映射 | 运动学跟随 + 力回传 | 强制要求 FEM 区布满球（可由算例选择） |
| **PC Projection Law** | 球 + 面锚点参数坐标 | 键力；**可设不可断** | 与 PP Bond 共用同一“一律可断”破坏策略而不加标签 |
| **Interaction Result / Assembly** | 抽象力 / 实体引用 | `sphere_f*` `node_f*` | 与 ADR022 证据层冲突的混职责扩展（须新门） |
| **Loading** | BC 设定 | 板/墙运动与反应 | 改 Bond Policy 语义 |

### 2.4 Neighbor ≠ Builder（强化条款）

老师原话型约束：

> 程序自动判断哪些颗粒应生成键。  
> 排列无关；一旦条件满足则自动建键。

正确拆分：

```text
Neighbor Search     只回答：谁离谁近？（Candidate）
Interaction Builder 回答：这对要不要 Contact / Bond / Interface…？
Interaction Law     回答：本步如何出力、是否失效？
```

否则 Projection Bond、Boundary Bond 也会被错误塞进 Neighbor。

### 2.5 Contact 与 Bond：**能力可表达，本构不定死**

**不要**在能力层写死流水线：

```text
Neighbor → Contact → Bond   （这是实现 A 的一种，不是架构）
```

**允许的实现族（示例，均为 PP Law，非能力消灭）：**

| 实现 | 示意 | 说明 |
|------|------|------|
| **A 经典叠用** | Neighbor → Candidate → Contact 力 + （若有）Bond 弹簧 | 常见 BPM；Contact 与 Bond 可同时存在 |
| **B 键主导退化** | Neighbor → Bond 管支配；断后 → Contact | 岩石 BPM 常见另一路线 |
| **C 仅接触** | 无 Bond | “普通 DEM 接触” |
| **D 仅粘结未断** | Law 选择 | 与 A/B 材料级区分 |

**能力层推荐写法：**

```text
Interaction Model（PP）支持：
  □ Contact
  □ Bond
  □ Contact + Bond
具体组合由 Material / Interaction Law 决定
```

老师所谓「普通的」与「BPM」→ 解释为 **Law 选型**，不是两个互相删除的产品。

### 2.6 Interaction 双家族（冻结）

```text
Interaction
├── Particle–Particle
│      Contact
│      Bond（可断/准则由 Law）
│
└── Particle–Continuum
       Proxy（映射）
       Projection Bond / InterfaceBond
       （其他 PC 变体）
```

**Projection Interface 要点（规格位，实现属后续 Phase）：**

1. 仅 DEM 子域可布球；远场 FEM 可不布球。  
2. 邻近 FEM 边界的球：球心 → **最近面（三角/四面体面）上最近点** 为锚点 B。  
3. B 用形函数 / 面积坐标 **固定在面参数空间**；随 FEM 节点运动。  
4. A（球心）–B 形成绑定；相对位移 → 力；力回传到球与面节点。  
5. **可设不可断** → 降低“界面先坏、共生无意义”的失效模式。

与 Proxy：**并行能力**，不是时间线替换。

---

## 3. Capability 矩阵与编号

| ID | 名称 | 最小可验收 | 允许 backend 示例 |
|----|------|------------|-------------------|
| **CAP-G** | Particle Generation | ≥1 可复现路径 | Grid/SC · Random · Dense · RSA … |
| **CAP-N** | Neighbor Search | 任意排列下稳定邻对 | O(N²) · 网格 … |
| **CAP-Bld** | Interaction Builder | Candidate → 实体类型可策略化 | 现状等价策略为默认 |
| **CAP-PP-C** | Contact Law | 无粘结时仍可讨论接触力/嵌入 | 罚刚度 · 摩擦 … |
| **CAP-PP-B** | Bond Law | 可选粘结 + 可选失效 | BPM · 断后状态 … |
| **CAP-PC-P** | Proxy Interface | 映射与界面键（S1/S2/S2.5 族） | 层厚可变（ADR025） |
| **CAP-PC-J** | Projection Interface | 锚点 + 参数固定 + 可不可断 | 竖切片后续 |
| **CAP-L** | Loading | ADR016 板族 | 位移控制 · 反应 |
| **CAP-V** | Validation Hooks | history/VTK/门控 | 先触 DEM、FF 先断、嵌入诊断 |

**算例 = 能力子集选择**，例：

```text
Case-α: G=Grid, N, Bld→Bond, PC-P, L=dual plate
Case-β: G=Dense, N, Bld→C+B, PC-J, L=…
```

禁止写：`Case-β 完成后删除 Case-α 的架构合法性`。

---

## 4. 与现状映射（基线，防空降）

| CAP | 现状主要落点（指示性） | 规划处置 |
|-----|------------------------|----------|
| G | `sphere_generate*` / regular / packing / clip / mask | 统一门面；现实现作 backend |
| N | `bond_search_neighbor` 等 | 语义改为产出 Candidate；解绑“搜索=必建键” |
| Bld | `bond_create` 及 driver 内策略 | 抽出“建实体”与 Law；默认 = 现状行为 |
| PP-C | plate contact；球–球接触若分散 | 独立能力位；审计缺口 |
| PP-B | `bond_compute_force` + break 路径 | 标记为 PP Bond Law |
| PC-P | `sphere_proxy_layer` + `force_mapping_*` + 界面键 | **并行保留**；D3 默认可仍用 |
| PC-J | 基本缺失 | 新建规格 + 桩/竖切片；不替换默认 |
| Result | ADR017–021 · G-MIG-1 | 新力路优先 Result→Assembly |
| L | ADR015/016 plate 栈 | 原则不动 |
| V | report/gates · L2 协议 · C0–C2 | 挂算例，不写死模块 |

---

## 5. 与已冻 ADR 的关系

| ADR | 关系 |
|-----|------|
| **ADR010–012** | 域 / 身份 / Interaction Policy 仍有效；本 ADR 把 **Policy 落到 CAP 模块契约**，不推翻 Accepted 证据 |
| **ADR017–021** | Result–Assembly 解耦继续为新路径默认；Coverage 与 Builder 研究不重开架构数学 |
| **ADR022–023** | Force emit 证据终冻；CAP 演进不重写 M11 证据句 |
| **ADR024** | 颗粒起源与生成仍几何层；**生成器可多** 与 CAP-G 一致 |
| **ADR025** | D3 目标与 F/S WBS 保留；**S1/S2/S2.5 = PC-P 默认交付形态之一**；PC-J = 并行研究与可能增扩，不标注为“废除 S1” |
| **ADR026** | 正式网格源原则不变 |

**冲突处理：**

- 若执行中必须改冻结栈 → **停止编码** → 修订本 ADR / 相关 ADR → 再执行。  
- 本 ADR **不**自动启用 G-MIG-2 默认或 Kernel 完成声明。

---

## 6. 会后四研究线 → CAP 挂靠（并行）

| 研究线 | CAP | 备注 |
|--------|-----|------|
| 致密/随机/填满布球 | CAP-G (+ CAP-V 布置) | 多 Generator，不独尊 |
| 自动判断建键 | CAP-N + CAP-Bld | “自动”在 Builder，不在 Neighbor  alone |
| Contact vs Bond | CAP-PP-C · CAP-PP-B | Law 选型；不定死 A/B 顺序 |
| 投影界面不可断 | CAP-PC-J | 与 CAP-PC-P 并行 |
| 嵌入：加载速度 / Kn·Ks | CAP-L + CAP-PP-C/PP-B | Phase 算例诊断，非先拆 G |

---

## 7. 执行分期（按部就班；偏离 = 先改本 ADR）

### Phase 0 — 路线锁定

- **DoD：** 本文件为演进准则；索引引用；进度文档禁止写“新方案替代旧方案”。  
- **不做：** 改力学主循环。

### Phase 1 — 审计对齐

- 产出 CAP 现状矩阵（已有 / 半有 / 无）。  
- 列出 `bond_search` / `bond_create` / `bond_force` / `contact_*` / `proxy_*` 职责混淆点。  
- 嵌入问题挂 L/PP。  
- **DoD：** 可评审的一页矩阵 + 混淆清单。

### Phase 2 — Neighbor ↔ Builder 契约切开

- Neighbor → Candidate only。  
- Builder：`pair → flags(Contact?, Bond?, …)`。  
- 默认策略 = **现状等价**。  
- **DoD：** 默认回归（键数/关键门控自选小包）；策略可独测。

### Phase 3 — PP Law 能力位

- 结构级开关：`Contact-only | Bond-led | Contact+Bond`（或等价材料表）。  
- **DoD：** 最小证据路径；不断言参数最优。

### Phase 4 — Generator 族入口

- 门面 + Grid backend 迁入。  
- ≥1 第二生成器进入 Mask 区。  
- **DoD：** 建键不依赖格子拓扑；密化冒烟。

### Phase 5 — PC 并行

- 文档冻结 CAP-PC-P 并发合法。  
- CAP-PC-J 完整规格（锚点、形函数、不可断、回传）。  
- 桩或竖切片起点；**不改默认 BR2 唯一路径**。  
- **DoD：** 规格评审 + 非破坏性接入点。

### Phase 6 — 算例研究

- 嵌入：板速、刚度。  
- 先触 DEM。  
- DEM 内破坏 vs 界面（CAP-V）。  
- **DoD：** 可重复 Result 标签；不写“框架换代 PASS”。

### Phase 7 — 索引收口（可选）

- ProgressTracker / ADR_INDEX 更新 CAP 状态表。  
- **DoD：** 新同学能据索引找到模块边界。

---

## 8. 红线（明确禁止）

1. 用 Projection **删除** Proxy / Global 路径的架构合法性。  
2. 在 Neighbor 内永久写死 `if near then create_bond` 且拒绝策略层。  
3. 为随机布球重写整个 Bond SoA 存储而不做默认回归。  
4. 把 α、seat、板宽等巴西调参升格为架构 ADR 正文。  
5. 未完成 Phase 2 前大规模并行第二键类型淹没主线且无门控。  
6. 用 V2 Bridge e(ks) / C0 数字覆盖改写本能力决策。  
7. 把“老师以后还可以”写成“立即废除现状默认”。

---

## 9. 成功判据（框架级）

本 ADR 成功，当且仅当：

1. 任意新研究可被标记为 **改了哪条 CAP**；  
2. 两名工程师对 “Neighbor / Builder / Law / PC vs PP” 边界回答一致；  
3. 默认开关下历史基线可回归；  
4. 文档与代码命名不撒谎（不把投影塞进 `bond_search` 而不加接口种类）。

**不**等同于：

- 巴西试验定量完美；  
- BPM 与商业软件一致；  
- 投影界面已产品化。

---

## 10. 实施检查清单（原子；执行令下达后勾选）

1. [ ] Phase0：本 ADR 索引入 `ADR_INDEX.md`；路径声明为演进准则  
2. [ ] Phase0：ProgressTracker（或等价）禁止“替代路线”措辞  
3. [ ] Phase1：CAP 现状矩阵  
4. [ ] Phase1：模块职责混淆清单  
5. [ ] Phase1：嵌入诊断挂靠 L/PP  
6. [ ] Phase2：Candidate Pair 最小契约（文档；必要时字段）  
7. [ ] Phase2：Neighbor / Builder 边界落地；默认 = 现状  
8. [ ] Phase2：默认策略回归  
9. [ ] Phase3：Law 开关骨架  
10. [ ] Phase3：Contact-only 与 Bond 路径可开关证据  
11. [ ] Phase4：Generator 门面 + Grid backend  
12. [ ] Phase4：第二生成器接入  
13. [ ] Phase4：密化 + 排列无关建键冒烟  
14. [ ] Phase5：CAP-PC-P 并行保留声明  
15. [ ] Phase5：CAP-PC-J 规格  
16. [ ] Phase5：PC-J 非破坏接入点  
17. [ ] Phase6：板速/刚度嵌入审计标签  
18. [ ] Phase6：先触 DEM 检查清单与复跑  
19. [ ] Phase6：DEM 内 vs 界面破坏指标  
20. [ ] Phase7：索引与进度收口  
21. [ ] 任一偏离：停码 → 修订本 ADR → 再执行  

---

## 11. 浓缩句（答辩 / 组会）

> **不要把某一种实现（规则布球、固定 Bond、Proxy、Projection）写死到框架里，而要把它们抽象成可组合、可替换的能力模块；Neighbor Search、Interaction Builder、Interaction Law 三者必须解耦。**

共生判定句（验收，非模块定义）：

> 共生的目的是用 DEM 模拟可能破坏区的破裂过程；破坏应发生在 DEM 内部，而非 FEM–DEM 交界面先失效。

---

## 12. 变更记录

| 日期 | 变更 |
|------|------|
| 2026-08-06 | 初版 Accepted — Frozen route；会后能力矩阵 + Phase 清单完整入档 |
| 2026-08-08 | Phase 1 审计完成：`docs/ADR027_Phase1_CAP_Audit.md`（只读；无代码变更） |
| 2026-08-08 | Phase 2 Neighbor↔Builder：`docs/ADR027_Phase2_Neighbor_Builder.md`（适配；力学语义不变） |
| 2026-08-08 | **Phase 2 Accepted** — Architecture Refactor PASS, Physics Semantics Frozen. Next: Phase 2.5 generator independence verify before Phase 3 PP Law / Soft Contact. |
| 2026-08-08 | **Phase 2.5 PASS** — `docs/ADR027_Phase2.5_Generator_Independence_Result.md`; SC/RSA same mid-pipeline; auto bond. |
| 2026-08-08 | **Phase 3 PASS** — PP Law skeleton: Bond-led default + Contact-only / Contact+Bond; `docs/ADR027_Phase3_PP_Interaction_Law.md` |
| 2026-08-08 | **Phase 3 Accepted** — PP Interaction Law Capability PASS, Legacy Physics Preserved. CAP-PP-C/C+B 能力位；不宣称嵌入修复。Phase 4 PC-J 计划见 `ADR027_Phase4_PC_Projection_Interface.md` |
| 2026-08-10 | **Phase 4 问题定义锁定（未编码）** — Projection / Mapping / Interface Attachment 三分；「不可断」= Interface Constraint Policy（NEVER），≠ PP `bond_ft`。见同文件。 |
| 2026-08-10 | **Phase 4.0 Data Contract Accepted** — `docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md` + `include/pc_projection_attach.h`（仅类型）；无 coupling 接入。 |
| 2026-08-10 | **Phase 4.0 契约层正式收口** — 不向动力学扩展；`NEVER`≠`bond_ft`；不复用 `bond_*`；不改 Bond-led/Proxy；不宣称 Projection 已实现。P4.1=独立单球–三角面证据+VTK（另令）。 |
| 2026-08-10 | **Phase 4.1 PASS** — 单球–三角面：Projection/Mapping/Attachment/NEVER/力闭合 + VTK。`interaction/pc_attach.c`；未接 coupling 默认；未接 BR2。见 `ADR027_Phase4.1_PC_Projection_Evidence.md`。 |
| 2026-08-10 | **Phase 4.2 PASS** — 合成条带远场无球 + 6 附着冒烟 + nearest Projection + VTK。未接 BR2 产品路径。见 `ADR027_Phase4.2_Multi_Attach_Smoke.md`。 |
| 2026-08-10 | **Phase 4.3 PASS** — 界面 NEVER vs 域内 PP `bond_check_break` 对照；路径分离。见 `ADR027_Phase4.3_NEVER_vs_PP_Break.md`。P4 证据链 4.0–4.3 可收口。 |
| 2026-08-10 | **P4 概念验证闭环（表述冻结）** — 契约/映射附着/`NEVER`⊥PP 断裂语义已最小闭环。**不**等于完整 coupling、BR2 可换 Projection、复杂网格已验、参数已标定、可删 Proxy。建议下一步：产品 coupling 接入前契约审计（另令）；暂缓 BR2。 |
| 2026-08-10 | **Phase 5.0 Plan Frozen** — 接入前契约审计（只读）：建时/Mapping/Apply/Break/Mode；无代码、无默认变化、无 BR2。见 `ADR027_Phase5.0_Coupling_Contract_Audit_Plan.md`。P5.1 实现须另令。 |
| 2026-08-10 | **Phase 5.0 PASS** — Coupling 接入前契约审计完成：SYNC 插入点冻结；`enable` 默认 0；break 生命周期分离。结果 `ADR027_Phase5.0_Coupling_Contract_Audit.md`。无业务代码修改。 |
| 2026-08-10 | **Phase 5.1 PASS** — `coupling_step` SYNC 门控接入 `pc_attach` Mapping/Apply；默认 enable=0；冒烟 `ADR027_Phase5.1`。未接 BR2。 |
| 2026-08-10 | **Phase 5.2 PASS** — Projection-only（n_proxy=0）+ enable 0/1 旁路对照；未改 BR2 默认。见 `ADR027_Phase5.2_Projection_Only_Smoke.md`。 |
| 2026-08-10 | **P5.2 正式收口** — Smoke 层停止扩功能。能力闭环：契约→coupling→无 Proxy 独立运行。**≠** BR2。下一阶段计划冻结：`ADR027_BR2_Projection_Integration_Plan.md`（Physical Acceptance；验 DEM 内破坏，非「换进 BR2」）。 |
| 2026-08-10 | **BR2 Projection Integration PA PASS** — 正式 strip 几何、n_proxy=0、PC NEVER、first_break/裂纹在 DEM、八门全过。`Result/BR2_Projection_PA/`。**未**改产品默认 BR2_Strip。见 `ADR027_BR2_Projection_Integration_PA.md`。 |
| 2026-08-10 | **BR2 Projection PA → Accepted** — 机制链可工作（远场 FEM+局部 DEM+PC NEVER+DEM 内破坏）。**≠** 与 Proxy 路径等价；**≠** 可替默认。下一阶段计划冻结：`ADR027_BR2_Projection_vs_Proxy_Compare_Plan.md`（对照一致性，不删 Proxy）。 |
| 2026-08-10 | **BR2 Projection vs Proxy Compare PASS** — 结论：**有条件一致**。Proxy 断裂全 PF；Projection 全 DEM；peak_dem≈同；**非等价**；默认仍 Proxy。见 `ADR027_BR2_Projection_vs_Proxy_Compare.md`。 |
| 2026-08-10 | **对照节点正式收口** — Conditional Agreement / Mechanism Non-equivalence。两层：DEM 响应≈一致；全局峰载≠、破坏机制≠。`Projection ≠ Proxy replacement`。禁止调 kn 凑峰值。默认 Proxy。峰值归因见下行 STOP。 |
| 2026-08-10 | **Peak-load delta attribution — Attribution Closed / STOP** — no parameter tuning, no default switch。A→A′ +5.3%（≈21% Δ，PF 可断）；A′→B +19.2%（≈79% Δ，Interface law）；A→B +25.4%。`peak_dem`≈同；初载 +2.6%；差在 `peak_fem`。Projection ≠ Proxy replacement。核心句见 `ADR027_Peak_Load_Delta_Attribution.md`。下一问仅记录：Interface load-transfer / `peak_fem`（暂不执行）。 |
| 2026-08-12 | **Projection BR2 Baseline Phase A COMPLETE** — M1 PASS / M2 FAIL / M3 INCOMPLETE。`Result/BR2_Projection_Baseline_A/`。见 `ADR027_BR2_Projection_Baseline_Physical_Acceptance.md`。 |
| 2026-08-12 | **Phase B First-break Sensitivity COMPLETE — Partial Support** — B2：fast 改首裂(0.71→0.84)；slow 无效。B1：small 略靠中心(0.62)；large 更外(0.84)且嵌入↓。全档 M1 PASS、M2 FAIL。见 `ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity.md`。 |

---

## 13. 相关文档

| 文档 | 关系 |
|------|------|
| `ADR012_InteractionPolicy.md` | Bond 类型策略历史冻结 |
| `ADR017`–`ADR021` | Result / Assembly 职责 |
| `ADR024_Initial_Geometry_Construction.md` | 颗粒起源 |
| `ADR025_Symbiotic_Modeling_Strategy.md` | D3 交付与 S* WBS |
| `ADR026_Geometry_Mesh_Source_Principle.md` | 正式网格源 |
| `VERIF_Cantilever_Symbiotic_C0_C1_C2.md` | 悬臂验收身份 |
| `VERIF_Baseline_V2_Equivalent_Bridge.md` | 桥接研究身份（勿与本 CAP 混表） |
| `BR2_L2_Baseline/curve_acceptance_protocol.txt` | 巴西曲线验收（算例协议） |

---

*End of ADR027.*
