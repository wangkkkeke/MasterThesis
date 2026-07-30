# Target BR2 Vertical Slice Design

**类型：** Engineering Design Note（非 ADR）  
**状态：** **Draft** — v1.0  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Target_BR2_Vertical_Slice_Design.md`

```text
Type:     Engineering Design Note
Status:   Draft v1.0
Purpose:  First executable verification of Architecture Freeze v1.1
Not:      New architecture decisions (see ADR017–021)

Related:
  - ADR017 Interaction Architecture (Proposed, Review PASS)
  - ADR018 SoA Compliance Rule (Proposed, Review PASS)
  - ADR019 Boundary Representation Design (Proposed, Review PASS)
  - ADR020 Interaction Result Data Design (Proposed, Review PASS)
  - ADR021 Interaction Assembly Design (Proposed)
  - ADR016 BR2 Elastic Loading Architecture v1.0 (Frozen)
  - BR2_Symbiotic_Interface_Diagnosis.md §7.8–7.9
```

---

## 1. Purpose

> **Verify the minimum executable path of Architecture Freeze v1.1 by replacing the Legacy Plate Contact force path with Boundary Representation → Interaction Result → Assembly, without changing Solver or existing physical models.**

本设计回答一个架构验收问题：

> 新 Interaction Architecture 是否能够在 **不修改** Legacy `contact_plate.c` 的情况下，完成 **Rigid Plate → Specimen** 的最小传力闭环？

**不是：**

* 完整 BR2 迁移声明  
* 新 ADR 或原则层扩展  
* BR2 Fracture / Mode I 前置工作  

**是：**

* ADR017–021 的 **第一个 Target Path 工程验证**  
* 可回溯的证据链（Gate + 结果目录）  
* ADR017–021 从 Proposed 晋升 Accepted 的 **工程前提**

---

## 2. Position in the architecture chain

```text
ADR017  Interaction Responsibility
        |
        v
ADR018  SoA / ID
        |
        v
ADR019  Boundary Representation
        |
        v
ADR020  Interaction Result
        |
        v
ADR021  Assembly
        |
        v
        ★ Target BR2 Vertical Slice  ← this document
```

原则层（ADR017–021）已闭环；本阶段进入 **最小工程验证**，不再扩展 ADR。

---

## 3. Scope

### 3.1 Included

只验证下列传力链：

```text
Rigid Plate
      |
      v
Boundary Representation
      |
      v
Sphere–Boundary Contact
      |
      v
Interaction Result
      |
      v
Assembly
      |
      v
DEM / FEM force channel
      |
      v
Reaction measurement
```

**物理场景：** BR2 Elastic 同款位移控制刚板加载（Motion / Driver 语义沿用 ADR016）；**仅替换** Plate Contact 的力产生与装配路径。

**算例基线：** `driver_br2_elastic.c` 所代表的 BR2 Elastic 构型（几何、材料、Bond、SYNC、dt 等 **不变**）。

### 3.2 Excluded

明确 **不在** 本垂直切片内实现或验证：

| 排除项 | 原因 |
|--------|------|
| FEM face contact | 扩大 Contact 面；非 Plate 最小闭环 |
| FEM–FEM contact | 非 BR2 Plate 传力主路径 |
| InterfaceBond (PF) 经 Result | Bond Legacy 直写保留；不阻塞 Plate 验证 |
| Crack propagation / bond break | 属 BR2_F；切片只做 Elastic |
| Dynamic topology update | ADR019 拓扑重建策略不在此验证 |
| 新 neighbor search / 宽相法 | 可用最小遍历；不冻算法 |
| GPU / 并行 | 工程优化；非架构验收 |

否则 Vertical Slice 会膨胀为 **新框架开发**，偏离「最小验证」目标。

---

## 4. Target data flow

### 4.1 Target path

```text
Rigid Plate Body
        |
        v
Boundary Representation
        |
        v
Contact Interaction
        |
        v
Interaction Result SoA
        |
        v
Interaction Assembly
        |
        v
sphere_f / node_f
        |
        v
Solver Step (ADR005, unchanged)
```

### 4.2 Legacy path (reference only)

```text
PlateContact config
        |
        v
contact_plate.c
        |
        v
sphere_f / node_f  (direct write)
        |
        v
Solver Step
```

### 4.3 Replacement mapping

| Legacy | Target |
|--------|--------|
| `PlateContact` 特殊分支 | **Rigid Plate Body** + Boundary Representation |
| `contact_plate_apply` 直写 DOF | Contact → **Result** → **Assembly** → DOF |
| BC 补球作为事实载荷入口 | Boundary Builder 暴露板面几何；Contact 读 Representation |
| `PlateContact.reaction_*` 在 Contact 内 | Assembly / Reaction 通道聚合（ADR016 语义不变） |

**约束：** Legacy `contact_plate.c` **不修改、不扩展**；Target 路径为 **并行新代码**，由 Driver 编译开关或独立 driver 选择路径。

---

## 5. Relationship to current BR2 status

**重要表述：**

> **BR2 Target Vertical Slice is an architecture migration verification branch.**

| artifact | 状态 | 说明 |
|----------|------|------|
| **ADR016** BR2 Elastic Loading Architecture v1.0 | **Frozen** | Motion / Driver / Reaction 语义仍有效 |
| **Result/BR2/** 等 Legacy 存档 | **Frozen** | 不被 Target 运行覆盖 |
| **BR2 Target** | **验证分支** | 输出至独立目录（建议 `Result/BR2_Target/`） |

**不得写：**「BR2 已迁移」「BR2 默认走 Target 路径」——直至 VS-3 Gate 全部 PASS 且 ADR017–021 晋升 Accepted 后，方可单独决策切换默认路径。

---

## 6. Minimum components

本切片 **只实现五个组件**（概念模块；具体文件名在 VS-1 工程阶段确定，本设计不冻结 C API）。

### 6.1 Rigid Plate Representation

**来源：** ADR015 / ADR016 已冻结的 Plate motion（`plate_motion`、Driver `face_y(t)`）。

**Target 变化：**

```text
Legacy:  PlateContact special branch + contact_plate geometry
Target:  Rigid Plate Body
              |
              +-- Boundary Representation (analytical plane or equivalent)
```

Plate 不再作为 Contact 模块内嵌配置对象；作为 **Body** 持有 **Boundary Representation**（ADR019 Decision 2）。

**验证点：** Contact 几何输入 **仅** Representation，不扫 `MOTION_FREE` 粒子子集推断板面。

### 6.2 Boundary Builder

**职责（ADR019）：**

| 输入 | 输出 |
|------|------|
| Rigid Plate 几何（位置、法向、有效接触域） | 可供 Contact 查询的 Boundary Representation |

**本切片验证：**

* Contact **可以访问** Representation  
* Representation **隶属** Plate Body  

**本切片不验证：**

* Builder 最优实现  
* 与 `dem_boundary_completion` 的等价性证明  
* 裂纹后局部重建  

**BR2 Elastic 最小实现建议：** 顶/底刚板各一条 **解析平面** Representation（与当前 `face_y` 同步更新）；Specimen 侧可用 **FREE 球外露表面子集** 或 **简化球面代理**——只要 Contact 不直接依赖 Legacy BC 补球逻辑。

### 6.3 Contact Interaction

**职责（ADR017 + ADR020）：**

```text
Boundary Representation (Plate)
        +
Specimen surface candidates (Sphere set)
        |
        v
Interaction Result records
```

**必须：**

* 接触搜索 + 罚力（或等价本构）**在 Contact 内完成**  
* 力写入 **Interaction Result**（EntityRef + geometry + measure）  

**禁止：**

* 写 `sphere_f*`、`node_f*`  
* 调用 Assembly  

**范围：** 仅 **Sphere–Boundary**（刚板–试样球）；与 Legacy `contact_plate.c` 中 DEM 侧逻辑 **行为对齐** 即可，不要求同一实现。

### 6.4 Interaction Result

**验证 ADR020 最小子集：**

每条活跃相互作用记录至少包含（概念，非字段名）：

| 组成部分 | 示例 |
|----------|------|
| **EntityRef** | Boundary id, Sphere id |
| **Contact geometry** | normal, gap / penetration, contact point |
| **Interaction measure** | force components (normal / tangential if needed) |
| **State**（可选 VS-1） | active flag |

SoA 布局须符合 ADR018；具体数组名 **本设计不冻结**。

### 6.5 Assembly

**验证 ADR021：**

```text
Input:  Interaction Result (read-only)
Output: sphere_f contributions
        node_f contributions (if any FEM-side entries in Result)
        reaction scalars for ADR016 measurement
```

**必须：**

* 唯一 DOF 写入口（本 Target 路径内）  
* EntityRef type dispatch（Sphere → DEM channel；Boundary → reaction）  

**禁止：**

* 接触搜索、gap 判定、罚刚度计算  

---

## 7. Driver integration (conceptual)

**原则：** 最小侵入 `driver_br2_elastic.c` 或 **fork** 为 `driver_br2_target_elastic.c`。

**每步顺序（ADR021 Decision 5 + ADR005）：**

```text
1. plate_motion / face_y update
2. boundary_builder_sync(plate representation)
3. bond_compute_force()          [Legacy path, unchanged]
4. contact_target_produce(result) [NEW: writes Result only]
5. assembly_apply(result)         [NEW: writes sphere_f / node_f / reaction]
6. [optional] contact_plate skipped when TARGET_PATH enabled
7. solver sync + integrate       [unchanged]
8. reaction_measure              [ADR016, unchanged semantics]
```

**编译开关建议：** `ENABLE_TARGET_CONTACT_PATH`（名称工程阶段定）；默认 **OFF**，保证 Legacy 回归不受影响。

**Bond：** VS-1 允许 Bond 仍 Legacy 直写 `sphere_f*`；G1 只要求 **Contact 路径** 经 Result → Assembly。Bond 迁入 Result 列为 **后续切片**，不阻塞 Plate 闭环。

---

## 8. Acceptance gates

采用与 BR1.5 类似的 **Gate 证据** 结构；每项须可脚本或人工核对并写入验证报告。

### G1 — Architecture Gate

| 检查 | 要求 | 证据建议 |
|------|------|----------|
| Contact 不写 DOF | Target Contact 模块无 `sphere_f`/`node_f` 写 | 代码审查 + grep |
| Interaction Result 存在 | 每步可枚举非空 Result 记录（有接触时） | 诊断 CSV / debug dump |
| Assembly 写 DOF | 仅 Assembly 模块写 Target 路径力贡献 | 代码审查 |
| Legacy 未修改 | `contact_plate.c` diff 为空 | git diff |
| ADR018 合规 | Result 为 SoA；EntityRef 为 typed ID | 设计审查 |

**G1 PASS 条件：** 五项全部 PASS。

### G2 — Physics Transmission Gate

验证 **载荷链建立**（对应 BR2_NoBC 失败根因的反面）：

```text
Plate reaction ≈ specimen transmitted force
```

| 检查 | 要求 | 参考 |
|------|------|------|
| Runtime contacts | Target 路径 `contacts_dem > 0`（Elastic 加载段） | `contact_diagnostics.csv` 同类输出 |
| Reaction | `reaction_top` / `load` **显著非零**（量级与 Legacy BR2 同阶） | 非 ≈0（NoBC 失败模式） |
| Balance | Reaction 与 Assembly 聚合力一致（容差内） | 能量/力平衡检查 |

**G2 PASS 条件：** Target 路径在 BR2 Elastic 加载段建立 **可测传力链**；Reaction 不为零。

**注意：** 本 Gate **不要求** NoBC 对照 PASS——Target 意图是用 Representation 替代 BC 补球作为几何入口；若仍依赖 BC 补球才能接触，则 ADR019 验证失败，须回到 Builder 设计。

### G3 — Regression Gate

对比：

```text
BR2 Elastic Legacy   (Result/BR2/ 或 ENABLE_BC=1 Legacy path)
        vs
BR2 Target           (Result/BR2_Target/)
```

| 比较量 | 要求 |
|--------|------|
| Reaction–time curve | 趋势一致；峰值量级同阶（建议相对误差 < 15%，工程阶段可收紧） |
| 关键位移测点 | 同阶；不要求逐点一致 |
| 总能量 / 外力功 | 无系统性漂移 |

**G3 PASS 条件：** 架构替换 **不改变主要物理行为**；不要求 bit-identical。

**不要求：** 与 BR2_NoBC 一致（NoBC 是 Legacy 缺陷对照，不是 Target 目标）。

---

## 9. Evidence artifacts

| 产物 | 路径建议 | 用途 |
|------|----------|------|
| Target 运行结果 | `Result/BR2_Target/` | G2/G3 数据 |
| Legacy 对照 | `Result/BR2/`（已有） | G3 基线 |
| Contact 诊断 | `Result/BR2_Target/curve/contact_diagnostics.csv` | contacts / reaction 时间序列 |
| 架构验证报告 | `Result/BR2_Target/log/Target_VS_Verification.md` | G1–G3 逐项 PASS/FAIL |
| 代码审查记录 | PR / 内部 checklist | G1 Legacy 未改 |

---

## 10. Phased execution

### Phase VS-0 — Design（本文件）

* 输出：`Target_BR2_Vertical_Slice_Design.md`  
* 退出条件：设计评审确认 Scope / Gate / Legacy 关系  

### Phase VS-1 — Minimal code

实现五组件最小版：

```text
boundary/     (Builder + Plate Representation)
interaction/  (Sphere–Boundary Contact → Result)
result/       (Interaction Result SoA)
assembly/     (Result → DOF + reaction)
```

* 退出条件：**G1 PASS**；单步可运行不崩溃  

### Phase VS-2 — BR2 Elastic comparison

* Fork driver 或编译开关跑满 BR2 Elastic 历程  
* 退出条件：**G2 + G3 PASS**  

### Phase VS-3 — ADR promotion

| 前 | 后 |
|----|-----|
| ADR017–021 **Proposed** | **Accepted**（联合晋升） |

* 前提：VS-2 证据归档；`Target_VS_Verification.md` 三项 Gate 全 PASS  
* **不自动**修改 ADR016 Frozen 状态；Loading 架构仍有效，仅增加「Target Contact 路径已验证」交叉引用  

### Phase VS-1.1 — Compare switch + chain diagnostics

* 输出：`Result/BR2_Target_Compare/{Target,Legacy}/`  
* Gate：架构链可观测；Legacy 与 Target 并行、不混写力通道  

### Phase VS-1.2 — Contact activation diagnosis

* 输出：`contact_activation.csv`, `gap_histogram.csv`, `candidate_pair_samples.csv`  
* 结论：Candidate PASS；Activation 未进入（`gap>0`）；**Gap Computation 待验证**

### Phase VS-1.3 — Geometry Closure Validation

* 输出：`geometry_closure.csv`  
* **Verified：** Motion sync / Geometry consistency / Gap computation / Candidate selection / Activation under received gap  
* **已证事实：** 最近 Representation 与加载板始终约 2.5–2.6 mm 正间隙 → 无有效 Contact  
* **Open（非既定缺陷）：** Representation coverage strategy  
* 问题收敛：从 “Contact 为什么不工作？” → “**哪些几何应进入 Representation？**”

### Phase VS-1.4 — Representation Coverage Study（Frozen + Phase 1 Matrix）

* 文档：`VS-1.4_Representation_Coverage_Study.md`（Engineering Study Note，Study 研究输出完成）  
* 类型：**Study**（非 Design；不写 Builder 代码或方案）  
* 问题：Which specimen exterior geometry should participate in Boundary Representation?  
* 输出：Candidate 矩阵 + Evaluation Criteria + §4.1 Matrix（C1 全 Unknown）+ §4.2 Summary  

### Architecture Freeze v1.1 — **Complete**（2026-07-28）

```text
Design Frozen (ADR017–021, VS-1.4 Criteria/Candidates)
        ↓
VS-1.3 Geometry          ✅ PASS
VS-1.5a Builder (A)      ✅ PASS
VS-1.5b Integration      ✅ PASS
VS-1.6 Physical (A)      ✅ Evidence (R2 FAIL — valid result)
        ↓
Coverage Strategy Study Round 2  ← 下一步（B/C/D；非 VS-1.7 编号）
```

**唯一 Open：** Which Coverage Strategy satisfies BR2 physical contact under frozen v1.1?

**v1.2 触发：** Coverage Strategy 选定 + Builder + BR2 Physical PASS（不因 Round 2 研究提前启动）。

#### Verified Baseline Principle

> **自本里程碑起，Architecture Freeze v1.1 作为已验证基线。后续研究默认架构正确，除非新的工程证据直接推翻 VS-1.5b 的 Integration Validation。**
>
> **任何新的失败，默认先解释为 Coverage Strategy 问题；仅当新证据直接否定 VS-1.5b 时，才重新讨论架构。**

> **Scope：** 适用于 Architecture、Requirement Framework、Observation Specification。Candidate Evaluation 与 Builder Validation 不得在无新证据时重新解释已验证结论。

**研究对象已改变：** VS-1.x 回答「Architecture 是否正确？」— 已关闭。Round 2 回答「在设计成立前提下，应采用什么 Coverage Strategy？」

**Round 2 纪律：** `Requirement → Evidence → Strategy → Implementation`（非 Builder-first）

| 层次 | 状态 | 开放项 |
|------|------|--------|
| Architecture（ADR017–021） | Closed | 无 |
| Integration（VS-1.5a/1.5b） | Closed | 无 |
| Physical（BR2） | Coverage Open | 有 |

### Vertical Slice 两层分界（已闭合）

**第一层 — Architecture Integration（已完成）**

```text
Builder → Representation → Contact → Result → Assembly → Solver Force
```

* **VS-1.5b：Integration Validation PASS（Frozen）**
* 结论：Builder 生成的 Boundary Representation 已作为 Contact 唯一几何输入；Interaction Result 与 Assembly 形成完整数据链，作用量可装配至 Solver DOF。**验证的是 Architecture v1.1 集成闭环，非 BR2 物理正确性。**
* Integration 配置：`gap_tol = 2×SPACING`（VS-1.2 GeomProbe 窗口；**非 BR2 物理配置**）
* 证据：`Result/BR2_Target_Integration/`（`builder_contact_chain.csv`：step 0 result=20 assembly=20）

**第二层 — Physical Validation（已闭合 — 证据归档）**

```text
Rigid Plate → Boundary Rep → Contact (gap_tol=0) → Result → Assembly → Solver → Reaction
```

* **VS-1.6：Candidate A Physical Validation — Evidence Recorded**
* R1 PASS（Integration 回归）；**R2 FAIL**（`gap_tol=0`，全程 `active=0`，`min_gap≈2.52–2.60 mm`）
* R3–R5 FAIL 由 R2 导致；**不归因** Result / Assembly / Solver / ADR017–021
* 结论：Candidate A 在 BR2 物理配置下**不足以**建立传力链 — **有效工程证据，非 Bug**
* 证据：`reaction_validation.csv`

### Coverage Strategy Study — Round 2（下一步）

**VS-1.x（Vertical Slice）已结束。** Round 2 为 Coverage 策略研究；**不使用 VS-1.7+ 编号**。

```text
Round 1   Candidate A   ✓ Evaluated (VS-1.6; C1 Partial)

Round 2   四阶段（Study only）：
          Phase 1  Requirement Freeze     ✓ Complete
          Phase 2  Candidate Evaluation  ✓ Complete（No Mandatory Proof）
          Phase 3  Strategy Decision     ✓ Recommendation: None
          Phase 4  Builder Validation    Waiting
```

**里程碑：** Round 2 Phase 3 Complete — Evidence Insufficient for Strategy Selection。

**三不回退：** 不改 Requirement；不改 Observation Spec；不进入完整 Builder。

**当前：** Round 2.2 Implementation Note **Accepted / Frozen**（M-B，k=1）。  
**下一阶段：** 明确“进入实现”后改 Builder；再 B4 recheck → B5/B6。代码 **Not Started**。

**下一阶段路线：**

```text
Architecture Freeze v1.1
        ↓
Round 2 Phase 1–3 Complete（Recommendation: None）
        ↓
Round 2.1 Targeted Validation Evidence
        ↓
Strategy Selection Gate（若 RQ-M1 等证据充分）
        ↓
Phase 4 Builder Validation
        ↓
Architecture Freeze v1.2
```

* 文档：`Round2_Strategy_Decision.md`；`Round2.1_Targeted_Validation_Evidence_Study.md`
* **不**修改 ADR017–021；**不**进入完整 Builder
* Round 2 输出：**Recommendation: None**（证据不足，有效结论）
* **纪律：** Requirement → Evidence → Strategy → Implementation（architecture-driven）

### 论文结构映射（参考）

```text
Chapter 3  Architecture Design        (ADR017–021)
Chapter 4  Architecture Validation    (VS-1.3 – VS-1.6)
Chapter 5  Coverage Strategy Study    (Round 2)
```

### Phase VS-1.5a — Builder Generation（PASS）

> **Verify that the selected Coverage Strategy can be deterministically transformed into a geometrically consistent Boundary Representation, independent of Contact, Interaction Result, or Assembly.**

* Candidate：**A** 首探针  
* 输出：`Result/BR2_Target_Builder/`  
* Gate：G1 G2 G3 全 **PASS**  

### Phase VS-1.5b — Builder Integration（PASS — Frozen）

> **Integration Validation PASS** — Architecture v1.1 集成闭环；非 BR2 物理正确性。

* 驱动：`driver_br2_integration.c`  
* 输出：`Result/BR2_Target_Integration/`  
* Gate：G1–G5 全 **PASS**  

### Phase VS-1.6 — Candidate A Physical Validation（Evidence Recorded）

> BR2 物理配置（`gap_tol=0`）；R1 回归 VS-1.5b。

| Gate | 结果 |
|------|------|
| R1 | PASS |
| R2 | **FAIL**（无 active contact） |
| R3–R5 | FAIL（由 R2） |
| R6–R7 | 未触发（R2 阻塞） |

* 证据：`reaction_validation.csv`（`min_gap≈2.52–2.60 mm`）  
* **有效工程证据**：Candidate A 不足以建立 BR2 传力链；非架构 Bug  

---

## 11. Success criteria (summary)

| # | Criterion |
|---|-----------|
| 1 | Target 路径完成 Rigid Plate → Specimen 最小传力闭环 |
| 2 | `contact_plate.c` 零修改 |
| 3 | Solver / Bond 本构 / ADR005 时序未改 |
| 4 | G1 Architecture Gate PASS |
| 5 | G2 Physics Transmission Gate PASS |
| 6 | G3 Regression Gate PASS |
| 7 | 证据目录独立，不覆盖 Frozen Legacy 结果 |

---

## 12. Explicitly out of scope (post-slice)

下列工作 **在本切片 PASS 之后** 方可启动：

* BR2 Fracture (`driver_br2_fracture.c`) Target 路径  
* Mode I fracture  
* Bond → Interaction Result 迁移  
* FEM face / PF interface 经 Result  
* 默认关闭 Legacy `contact_plate` 路径  
* `dem_boundary_completion` 退役策略  

---

## 13. Risk register (brief)

| 风险 | 缓解 |
|------|------|
| 最近 Representation 与板保持正间隙 → contacts=0 | VS-1.3 已证几何闭环；VS-1.4 **Coverage Study**（Open）；VS-1.5 才实现 Builder |
| Bond Legacy 与 Assembly 双写力 | VS-1 只替换 Contact；Bond 仍 Legacy；文档标明 |
| G3 过严导致反复调参 | 先 PASS G2；G3 用趋势 + 量级，非 bit-match |
| Driver 分叉漂移 | 优先 `driver_br2_target_elastic.c` fork，减少污染 Frozen driver |

---

## 14. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Draft** | v1.0 初稿 |
| 2026-07-28 | **Draft** | VS-1.3 Geometry Closure PASS |
| 2026-07-28 | **Frozen** | VS-1.4 Coverage Study Draft v1.0 + Phase 1 Matrix |
| 2026-07-28 | **Baseline** | Architecture Freeze v1.1 Baseline 归档 |
| 2026-07-28 | **PASS** | VS-1.5a Builder Generation |
| 2026-07-28 | **Frozen** | VS-1.5b Integration Validation PASS |
| 2026-07-28 | **Complete** | **Architecture Freeze v1.1** 收尾；VS-1.6 证据归档；Next: Coverage Study Round 2 |

---

**End of Target BR2 Vertical Slice Design**
