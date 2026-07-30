# VS-1.4 — Representation Coverage Study

**类型：** Engineering Study Note（非 ADR）  
**状态：** **Frozen** — Draft v1.0 + Phase 1 Matrix + **Phase 2 Evidence**（VS-1.6）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/VS-1.4_Representation_Coverage_Study.md`

```text
Type:     Engineering Study Note
Status:   Frozen — Draft v1.0 + Phase 1 Matrix + Phase 2 Evidence (VS-1.6)
Purpose:  Study which specimen exterior geometry should participate in
          Boundary Representation — not decide Builder implementation.

Related:
  - ADR019 Boundary Representation Design (Proposed, Review PASS)
  - Target_BR2_Vertical_Slice_Design.md (VS-1.x phases)
  - Result/BR2_Target_Compare/Target/curve/geometry_closure.csv (VS-1.3)
  - Result/BR2_Target_Compare/Target/curve/reaction_validation.csv (VS-1.6)
  - Result/BR2_Target_Integration/ (VS-1.5b)
```

---

## 1. Background

### 1.1 VS-1.3 outcome (frozen evidence)

| Check | Status |
|-------|--------|
| Boundary Representation | PASS |
| Plate Motion Synchronization | PASS |
| Gap Computation | PASS（`computed_gap` 与几何重建一致） |
| Nearest Candidate Selection | PASS |
| Activation Logic | PASS（收到 `gap>0` 时不激活） |

**Open：** Representation Coverage Strategy

### 1.2 One-line summary

> VS-1.3 已证明当前 Contact 对 **已有** Representation 工作正确；当前开放问题仅为 Representation 的 **几何覆盖策略**。

### 1.3 VS-1.x convergence (context)

```text
VS-1.0   Contact 为什么没有力？
    ↓
VS-1.1   Boundary 是否建立？（架构链 + Target/Legacy 对照）
    ↓
VS-1.2   Candidate 是否存在？（Activation 诊断）
    ↓
VS-1.3   Geometry 是否正确？（Geometry Closure PASS）
    ↓
唯一 Open：Representation Coverage Strategy
    ↓
VS-1.4   Study（本文件）
    ↓
VS-1.5   Builder（实现；仅在策略选定后）
```

### 1.4 Two closed loops (Architecture Freeze v1.1)

| 层级 | 状态 |
|------|------|
| ADR017–ADR021（职责、数据、表示、Assembly） | 架构逻辑闭环 |
| VS-1.3 Geometry Closure | 工程验证闭环 |

**未要求修改 ADR017–ADR021 原则。** Result → Assembly 未被证伪，仅因无 Interaction Result 输入而未工作。Legacy `contact_plate.c` 不是当前问题的定位对象。

---

## 2. Research Question

**核心问题（唯一）：**

> Which specimen exterior geometry should participate in Boundary Representation so that the physical contact chain is complete?

**本 Study 不回答：**

* 哪种 Builder 实现
* 哪种离散算法（球/面/混合的具体工程）
* Contact / Activation / Assembly 是否正确（已闭合）

**本 Study 回答：**

* 哪些 **Coverage Candidate** 在 ADR019 抽象下可行
* 各 Candidate 相对评价标准的 **分析**（非最终决策，除非后续评审明确采纳）

---

## 3. Coverage Candidates

下列均为 **Candidate**（研究对象），**非推荐**。ADR019 允许多种离散实现；本表不冻结任何一种。

| ID | Strategy | Covered Geometry (concept) | First Plate Contact | Mode I | BR2 | Complexity | ADR019 Compatible |
|----|----------|----------------------------|---------------------|--------|-----|------------|-------------------|
| **A** | DEM surface spheres | FREE（或等价）DEM 球外露表面子集 | △ | ○ | △ | Low | Yes |
| **B** | FEM exterior faces | Specimen FEM 外露面（phys 1/3 等） | ○ | ○ | ○ | Medium | Yes |
| **C** | DEM + FEM mixed | 试样 DEM 外露 + FEM 外露组合 | ◎ | ◎ | ◎ | High | Yes |
| **D** | Independent geometric surface | 与 Particle/Element 解耦的解析或离散外表面 | ◎ | ◎ | ◎ | Highest | Yes |

**图例（评价维度示意，非本 Study 最终打分）：**

| 符号 | 含义 |
|------|------|
| ◎ | 预期覆盖较完整（待 VS-1.4 分析验证） |
| ○ | 预期部分场景可行 |
| △ | 预期存在已知缺口或依赖额外假设 |

**VS-1.3 与 Candidate A 的关系（已证事实，非策略推荐）：**

当前 Target 最小路径接近 **Plate 刚体平面 + 未显式纳入试样外露几何的 Coverage**；VS-1.3 显示最近 Representation 与加载板约 2.5–2.6 mm 正间隙。这 **不证明** A/B/C/D 孰优；仅说明 **Coverage 选择** 与接触链是否建立相关。

**中立声明：** 本表不出现 “推荐 C” 或 “采用 B”；仅列出 Candidate 供 §4 标准评估。

---

## 4. Evaluation Criteria

> **本评价标准用于比较不同 Coverage Strategy 在架构层面的适用性，与具体 Builder 实现方式、几何离散算法及代码组织无关。**
>
> The purpose of the evaluation criteria is to compare alternative coverage strategies at the architectural level. These criteria are independent of any specific Builder implementation or geometric discretization.

**顺序固定：** Coverage Strategy → Criterion → Builder（非 Criterion → Builder）。

下列标准为 **VS-1.4 及后续 Coverage 决策的评分依据**；本 Draft 冻结标准，不冻结方案。

### Criterion 1 — Physical Contact Completeness

Representation 是否使 **Rigid Plate ↔ Specimen** 在目标算例（BR2 Elastic 最小闭环）上能够建立可测传力链（非仅邻近探测）？

* 可观测：Reaction 非零、Runtime contacts > 0、与 Legacy 路径量级可比（工程阶段定义容差）

### Criterion 2 — Representation Independence

Contact 几何输入 **仅** Boundary Representation；不依赖 Contact 内临时扫 Particle/Element 推断外露几何（ADR017 Rule 1 / ADR019 Decision 1）。

### Criterion 3 — Compatibility with ADR017

相互作用止于 Interaction Result；不写 Solver DOF；Assembly 隔离（Coverage 不得绕过 Result 层）。

### Criterion 4 — Compatibility with ADR020

Coverage 产生的相互作用状态可汇入 **Interaction Result**（EntityRef、几何、作用量）；不把接触历史永久挂在 Sphere/Node 杂物字段。

### Criterion 5 — Mode I Extensibility

Coverage 策略在裂纹扩展、新自由面出现后是否可 **更新 Representation**（ADR019 拓扑变义务），而不迫使 Contact 模块膨胀。

**评分方式（本 Study 建议，非强制）：**

每个 Candidate × 每个 Criterion → `Status`（Pass / Partial / Fail / Unknown）+ `Evidence` + `Reason`。  
**§4.1 Phase 1 矩阵已填**（2026-07-28）；**Phase 2**（2026-07-28）：Candidate A C1 已更新（VS-1.6 证据）；B/C/D C1 仍为 Unknown。Coverage Strategy 仍为 Open。

---

### 4.1 Evaluation Matrix

**填表原则：** Status 评价该 Strategy **是否已有工程证据证明**满足 Criterion；架构上“可行”不等于 Pass。

**符号：**

| Status | 含义 |
|--------|------|
| Pass | 已有工程或验证证据支持 |
| Partial | 架构上可行，但关键路径未验证或存在已知限制 |
| Fail | 已有证据表明不满足 |
| Unknown | 尚无工程证据；不表示优劣 |

#### Criterion 1 — Physical Contact Completeness

| Candidate | Status | Evidence | Reason |
|-----------|--------|----------|--------|
| **A** | Partial | VS-1.6 Candidate A validation (`reaction_validation.csv`). R1 PASS (VS-1.5b regression). R2 FAIL under BR2 physical config (`gap_tol=0`): no active contact; `min_gap` ≈ 2.52–2.60 mm throughout run. | Candidate A evaluated under frozen Architecture v1.1 + BR2 physical configuration. Physical contact chain not established. **Evaluates A only**; does not validate B/C/D. |
| **B** | Unknown | Not validated. 无 FEM exterior face Coverage 的 Target Builder 运行记录。 | 未验证外露面 Strategy 能否闭合板–试件间隙并建立接触。 |
| **C** | Unknown | Not validated. 无 mixed Coverage 的 Target Builder 运行记录。 | 未验证组合 Strategy 的物理接触完整性。 |
| **D** | Unknown | Not validated. 无 independent surface Coverage 的 Target Builder 运行记录。 | 未验证解耦外表面 Strategy 的物理接触完整性。 |

#### Criterion 2 — Representation Independence

| Candidate | Status | Evidence | Reason |
|-----------|--------|----------|--------|
| **A** | Pass | ADR019 Decision 1；ADR017 Rule 1。Strategy 将外露球面纳入 Builder 产出之 Representation，Contact 仅读 Boundary。 | 架构上不要求 Contact 内扫 Particle；实现责任在 Builder。 |
| **B** | Pass | 同上。FEM 外露面由 Builder 提取并写入 Representation。 | Contact 几何输入可完全来自预建 Boundary。 |
| **C** | Pass | 同上。DEM 与 FEM 几何均在 Builder 阶段汇入同一 Representation。 | 不依赖 Contact 临时推断混合几何。 |
| **D** | Pass | 同上。外表面与 Particle/Element 解耦，由独立 Builder 写入 Representation。 | 最符合“几何在 Representation、Contact 只读”的分离。 |

#### Criterion 3 — Compatibility with ADR017

| Candidate | Status | Evidence | Reason |
|-----------|--------|----------|--------|
| **A** | Pass | ADR017 职责链；Coverage 仅扩展 Representation 内容，不改变 Contact → Result → Assembly 边界。 | Strategy 本身不绕过 Interaction Result。 |
| **B** | Pass | 同上。 | 外露面作为 Boundary 实体，相互作用仍经 Result 层。 |
| **C** | Pass | 同上。 | 混合 Coverage 不赋予 Contact 写 Solver DOF 之责。 |
| **D** | Pass | 同上。 | 独立表面 Strategy 与 ADR017 分层一致。 |

#### Criterion 4 — Compatibility with ADR020

| Candidate | Status | Evidence | Reason |
|-----------|--------|----------|--------|
| **A** | Pass | ADR020 EntityRef / 作用量模型适用于 Boundary 实体；DEM 球面可映射为 Boundary 面元。 | Coverage 产出可汇入 Interaction Result，无需永久挂接 Sphere 杂物字段。 |
| **B** | Pass | FEM 外露面天然为 Boundary 面元，与 ADR020 几何槽一致。 | 同上。 |
| **C** | Pass | DEM + FEM 实体均可编码为 Boundary 条目后汇入 Result。 | 同上。 |
| **D** | Pass | 独立离散/解析面可编码为 Boundary 实体。 | 同上。 |

#### Criterion 5 — Mode I Extensibility

| Candidate | Status | Evidence | Reason |
|-----------|--------|----------|--------|
| **A** | Partial | Architectural analysis only. 裂纹扩展后 FREE 球集变化，Representation 需随拓扑更新；无 Mode I Builder 验证。 | 策略可扩展，但更新规则与触发时机未工程验证。 |
| **B** | Partial | Architectural analysis only. 自由面出现后需重新提取 FEM 外露面；无 Mode I 验证。 | 同上。 |
| **C** | Partial | Architectural analysis only. DEM 与 FEM 双侧刷新，协调成本高于 A/B；无 Mode I 验证。 | 覆盖更全，但更新路径更复杂且未验证。 |
| **D** | Partial | Architectural analysis only. 外表面可独立于粒子网格更新，但 Builder 管线未验证。 | 架构解耦最有利，实现与验证成本最高。 |

#### Matrix overview

| Candidate | C1 | C2 | C3 | C4 | C5 |
|-----------|----|----|----|----|-----|
| **A** | Partial | Pass | Pass | Pass | Partial |
| **B** | Unknown | Pass | Pass | Pass | Partial |
| **C** | Unknown | Pass | Pass | Pass | Partial |
| **D** | Unknown | Pass | Pass | Pass | Partial |

---

### 4.2 Study Summary (Phase 1)

#### ① What has been decided?

* Evaluation Criteria（§4）已冻结。
* Candidate A–D 中立列举（§3）已冻结。
* Phase 1 评价矩阵（§4.1）已填写；**Candidate A C1 = Partial**（VS-1.6）；B/C/D C1 仍为 Unknown；**无任何 Candidate C1 Pass**。

#### ② What remains open?

* **Coverage Strategy selection** — Open。Candidate A 已工程评估但未建立物理接触（C1 Partial）；B/C/D 未验证。
* **Recommendation:** **None.**（无证据表明 B/C/D 优于 A。）
* ADR019 amendment — 仅在有充分证据且评审采纳时考虑；当前无必要。

#### ③ What is the next engineering action?

* **Coverage Strategy Round 2 — Phase 3**（Study）：**Complete** — Recommendation: **None**；见 `Round2_Strategy_Decision.md`
* **Round 2.1**（Study）：Phase 2 Spec Frozen — B Minimal Validation；Probe Not Started；Decision N/A
* Candidate A 首探针任务已完成（VS-1.5a/1.5b/1.6）；结论见 §10 Study History。

---

## 5. Non-goals

VS-1.4 **明确不回答** 下列内容（已冻结、已验证或属 VS-1.5+）：

| 主题 | 归属 |
|------|------|
| Boundary Builder 实现 | VS-1.5（策略选定后） |
| Face extraction 算法 | 工程实现 |
| Sphere completion / `dem_boundary_completion` | Legacy Builder 策略；非 Coverage 定义 |
| Hybrid Builder 代码结构 | VS-1.5 |
| Contact search / neighbor | ADR017 未冻结；非本 Study |
| Penalty law / kn | 物理参数；非 Coverage |
| Assembly 映射 | ADR021 |
| Activation 判据修改 | VS-1.3 已闭合 |
| C API / SoA 字段名 | ADR018 / 工程 |

---

## 6. Expected Output

### 6.1 VS-1.4 交付物（Study）

| 交付 | 说明 |
|------|------|
| Coverage Candidate 表（§3） | 中立列举 |
| Evaluation Criteria（§4） | 冻结评价维度 |
| 分析矩阵（§4.1） | Candidate × Criterion；Phase 1 已填 |
| **Coverage Strategy Recommendation** | **None.**（Phase 3 Decision；见 `Round2_Strategy_Decision.md`） |

### 6.2 不在 VS-1.4 交付

* Builder 设计
* 可执行 Target 路径补丁
* ADR 修订（除非评审明确发起 ADR019 amendment）

### 6.3 下游（仅概念）

```text
VS-1.4 Coverage Strategy Recommendation（Study 输出）
        ↓
VS-1.5 Builder Design / Implementation（实现）
        ↓
Target BR2 传力闭环再验证（G2/G3）
```

**冻结的是 Coverage Strategy，不是 Builder Algorithm。**

---

## 7. Research Outcome (status table)

| Question | Status |
|----------|--------|
| Contact correct for existing Representation? | Closed（VS-1.3） |
| Activation correct for received gap? | Closed（VS-1.3） |
| Geometry / gap / candidate selection correct? | Closed（VS-1.3） |
| **Coverage strategy** | **Open** — Engineering evidence: Candidate **A** evaluated (VS-1.6, C1 Partial). Remaining: **B / C / D** unvalidated. |
| Evaluation matrix (Phase 1 + 2) | **Closed**（§4.1；A C1 已更新） |
| VS-1.5a Builder (Candidate A) | **Closed**（PASS） |
| VS-1.5b Integration | **Closed**（PASS） |
| VS-1.6 Physical validation (Candidate A) | **Closed**（R2 FAIL；R3–R5 由 R2 导致） |
| Builder implementation | **Closed**（Candidate A probe complete） |
| ADR017–021 principle change required? | No evidence（as of VS-1.3） |

---

## 8. Evidence references

| Artifact | Path |
|----------|------|
| Geometry closure | `Result/BR2_Target_Compare/Target/curve/geometry_closure.csv` |
| VS-1.6 reaction validation | `Result/BR2_Target_Compare/Target/curve/reaction_validation.csv` |
| VS-1.5b integration chain | `Result/BR2_Target_Integration/builder_contact_chain.csv` |
| VS-1.5a builder output | `Result/BR2_Target_Builder/boundary_representation.csv` |
| Activation diagnosis | `Result/BR2_Target_Compare/Target/curve/contact_activation.csv` |
| Chain diagnostics | `Result/BR2_Target_Compare/Target/curve/target_chain_diagnostics.csv` |
| ADR019 engineering validation | `ADR019_Boundary_Representation_Design.md` §8.1 |
| Vertical slice phases | `Target_BR2_Vertical_Slice_Design.md` §10 |
| RQ-M1 observation thresholds | `BR2_ObservationSpec.md` §0d |
| Candidate B evaluation | `Round2_Candidate_B_Evaluation.md` |
| Candidate C evaluation | `Round2_Candidate_C_Evaluation.md` |
| Strategy Decision (Phase 3) | `Round2_Strategy_Decision.md` |
| Round 2.1 Targeted Validation | `Round2.1_Targeted_Validation_Evidence_Study.md` |
| B Minimal Validation Spec | `Round2.1_Candidate_B_Minimal_Validation_Spec.md` |

---

## 9. Status history

| Date | Status | Note |
|------|--------|------|
| 2026-07-28 | **Draft** | v1.0 初稿；Study only |
| 2026-07-28 | **Frozen** | Draft v1.0 冻结；§4 评价标准总原则补充；不再扩充 |
| 2026-07-28 | **Phase 1** | §4.1 评价矩阵已填；§4.2 Study Summary；C1 全 Unknown |
| 2026-07-28 | **Phase 2** | VS-1.6 证据纳入；Candidate A C1 → Partial；§7 Outcome 更新；Recommendation: None |
| 2026-07-28 | **v1.1 Complete** | Architecture Freeze v1.1 收尾；Round 2 → B/C/D |
| 2026-07-28 | **Round 2 Phase 1** | §11 重构：四阶段、Freeze Criteria、M/Q 分类、Traceability、Candidate 矩阵占位 |
| 2026-07-28 | **Round 2 Phase 1 Review** | 清单 13：Definition Freeze Review；M2–M5、Q2–Q4 Frozen；M1 HOLD |
| 2026-07-28 | **Round 2 Q1 Path B** | Q1 冻结为 analysis-only；8/9 Frozen；Phase 2 Entry Criteria 明确 |
| 2026-07-28 | **Phase 1 Closing** | Observation Spec Freeze Principle；Freeze Record 模板；M1 为唯一开放研究对象 |
| 2026-07-28 | **§0d Layer 1** | ε_R/N 导出规则 Frozen；绝对阈值；7.35 N 标为 Preliminary Observation |
| 2026-07-28 | **§0d M1 Freeze** | ε_instr=1e-3 N；κ=1.0；R_noise=0；ε_R=1e-3 N；N=1；Phase 1 Complete |
| 2026-07-28 | **Candidate B Eval** | `Round2_Candidate_B_Evaluation.md`；§11.6/§11.12 更新；Not Proven |
| 2026-07-28 | **Candidate C Eval** | `Round2_Candidate_C_Evaluation.md`；M1 Unknown；覆盖广度 ≠ Pass；Not Proven |
| 2026-07-28 | **Candidate D Eval** | `Round2_Candidate_D_Evaluation.md`；Phase 2 Complete；No Mandatory Proof |
| 2026-07-28 | **Phase 3 Decision** | `Round2_Strategy_Decision.md`；**Recommendation: None**；Builder Waiting |
| 2026-07-28 | **Round 2.1 Open** | Targeted Validation Evidence Study；Freeze Constraints；Evidence Gap Draft |
| 2026-07-28 | **Round 2.1 Phase 1** | Evidence Gap Matrix；Minimal Target = B（≠ Strategy Selection） |
| 2026-07-28 | **Round 2.1 Phase 2** | `Round2.1_Candidate_B_Minimal_Validation_Spec.md` Frozen；Implementation Not Started |

---

## 10. Study History (Evidence evolution)

### Round 1 — Candidate A

| Phase | Evidence | Conclusion |
|-------|----------|------------|
| **VS-1.3** | Geometry Closure | Geometry / gap / activation correct for received state |
| **VS-1.5b** | Architecture Integration | Builder → Rep → Contact → Result → Assembly → Solver force chain verified |
| **VS-1.6** | Candidate A Physical Validation (`gap_tol=0`) | Physical contact **not** established (R2 FAIL); root cause: Coverage vs BR2 geometry, not architecture chain |

### Round 2 — Coverage Requirement Study（Phase 3 Complete — Recommendation: None）

**研究范围：** BR2 Elastic Coverage Strategy（Mode I 不阻塞 Round 2）。

**四阶段（§11.2）：**

```text
Phase 1  Requirement Freeze        ✓ Complete
Phase 2  Candidate Evaluation      ✓ Complete（No Mandatory Proof）
Phase 3  Strategy Decision         ✓ Recommendation: None
Phase 4  Builder Validation        Waiting
```

* Round 2 输出：见 `Round2_Strategy_Decision.md`
* **Coverage Strategy Round 2**（Study）：Strategy selected = **None**；**非** Builder

---

## 11. Coverage Requirement Matrix（Round 2 — 核心）

**Round 2 首要任务：** 将 BR2 对 Representation Coverage 的 **Requirement** 写成可证伪的工程需求（在 Candidate B/C/D 评价之前）。每个 Candidate 回答的是 *是否满足 Requirement？* 而非 *主观上是否更好？*

**引用链（论文写作）：**

```text
ADR / §4
    ↓
Requirement
    ↓
Observation Specification（阈值参数）
    ↓
Verification
    ↓
Evidence
```

### 11.1 Round 2 纪律

```text
Requirement  →  Evidence  →  Strategy  →  Implementation
```

禁止：

```text
想到 Builder → 写代码 → 跑 BR2 → 再解释
```

### 11.2 Round 2 四阶段（Frozen）

| Phase | 名称 | 产出 | 本轮 |
|-------|------|------|------|
| **1** | Requirement Freeze | §11.4 Mandatory + §11.5 Quality；§11.10 Review | **Complete**（9/9 Frozen） |
| **2** | Candidate Evaluation | §11.6 矩阵 + §11.12 Ledger | **Complete**（A–D） |
| **3** | Strategy Decision | Recommendation（可为 None） | **Complete** — **None** |
| **4** | Builder Validation | 单一 Chosen Strategy 工程验证 | Waiting |

> **Builder 永远不是研究对象。** Builder 仅是 Phase 4 中 Chosen Strategy 的工程实现。

**Round 2 研究范围（Frozen）：** **BR2 Elastic Coverage Strategy**。Mode I 扩展属长期路径，**不阻塞** Round 2 Phase 2（见 RQ-Q1 Path B）。

#### Round 2 Phase 1 — Final Deliverables（2026-07-28，Frozen）

```text
Round 2 Phase 1
Requirement Framework              ✓ Frozen
Observation Specification          ✓ Frozen
Requirement Verification         ✓ Ready
Candidate Evaluation               Ready to Start
```

**里程碑：** Requirement、Observation、Verification 均已独立于 Candidate 冻结；M1 判据不依赖任何 Candidate；7.35 N 保持为 Observation only。

#### Phase 2 Entry Criteria（Frozen）

Phase 2 **不得启动**，直至下列三项 **全部** 满足：

```text
(1) Requirement Definition
    → 全部 Mandatory Requirements（RQ-M1–M5）Def. Status = Frozen

(2) Observation Specification
    → BR2_ObservationSpec.md §0d Layer 1 Derivation Rule Frozen
    → §0d Layer 2 Freeze Record（ε_R、N 数值）Filled
    → 禁止比例阈值；禁止因 Candidate 结果调整

(3) Quality Requirements
    → 每条 RQ-Q* 满足下列之一：
       (a) Def. Status = Frozen，或
       (b) 明确采纳为 analysis-only（Evidence = Analysis / Assumption）
```

**当前阻塞项：** 无。Phase 2 Entry Criteria **已满足**（2026-07-28）。

**Observation Specification Freeze Principle（引用 `BR2_ObservationSpec.md` §0d）：**

> ε_R 与 N 一经冻结，不得因 Candidate Evaluation 或 Strategy Decision 调整；修改须作为 Observation Specification 独立修订。
>
> **ε_R 是判据（criterion），不是观测值（observation）。** 禁止将 Legacy 首非零 Reaction 或其比例直接写入 ε_R。

#### Phase 3 Entry Criteria（Frozen）

Phase 3 **不得启动**，直至：

```text
Strategy Decision Entry

All planned Candidate Evaluations (B, C, D)
must be completed or formally terminated
before Strategy Decision begins.
```

提前进入 Phase 3 须 Ledger 明确记录为 **提前终止后续 Candidate** 的决策。

#### Phase 1 收尾状态（2026-07-28）

Round 2 Phase 1 **Complete**。§0d Freeze Record 已冻结；9/9 RQ Definition Frozen。

**下一研究对象：** Phase 4 Waiting。Strategy Decision = **None**（见 `Round2_Strategy_Decision.md`）。**非** Builder。

流程顺序（Frozen）：`Requirement → Observation → Candidate → Strategy → Builder`

### 11.3 Requirement Freeze Criteria（Frozen）

每条 RQ（Mandatory 与 Quality）在 **Def. Status → Frozen** 前，须同时满足：

| # | 条件 |
|---|------|
| 1 | **Why exists** — 物理或架构理由，可追溯到 BR2 / ADR / VS-1.x |
| 2 | **Supporting evidence** — 已有证据引用 |
| 3 | **Verification criterion** — 可观测、可重复、**不引用 Candidate A/B/C/D** |
| 4 | **Pass/Fail definition** — Mandatory：二元 Pass/Fail；Quality：Better / Equal / Trade-off |
| 5 | **Independent of Builder implementation** — 验证描述不含具体 Builder 算法或 Candidate 名称 |

**§11.4 / §11.5 章节 Frozen 条件：** 表中每一条 RQ individually 满足上表 5 条，且 §11.8 Traceability 完成交叉审阅。

**Mandatory / Quality 原则（Frozen）：**

> **Quality Attributes shall not compensate for failure of Mandatory Requirements.**
>
> **Quality Attribute 不得用于抵消 Mandatory Requirement 的失败。**

```text
Mandatory FAIL  →  Eliminated
Quality         →  仅用于 Mandatory 全 PASS 后的比较
```

**Status 字段（三维）：**

| Def. Status | 含义 |
|-------------|------|
| **Draft** | Requirement 已提出；Definition Freeze Review 未 PASS |
| **Frozen** | Requirement 定义已冻结，不再修改措辞或判据 |

| Evidence Status | 含义 |
|-----------------|------|
| **Verified** | 已存在独立工程证据（可复核产物路径） |
| **Not Verified** | 尚无满足该 RQ 的工程证据，或仅有反例 |
| **Partial** | 部分证据（如架构分析）；工程验证未闭环 |
| **Analysis** | 仅架构/文档分析可用；待 Phase 2 相对比较 |

| Verification Status | 含义 |
|---------------------|------|
| **Ready** | Verification 判据完备，可在 Candidate 评价时执行 |
| **Pending** | 依赖 Observation Spec 或其他前置项未冻结 |

**Definition Freeze 与 Evidence 独立：** Def. Status = Frozen 不表示 Evidence = Verified；反之亦然。

### 11.4 Mandatory Requirements

**类型：Pass / Fail（AND）。任一 Mandatory Fail → Candidate Eliminated。**

#### RQ-M1 — 首次物理接触可建立

| 字段 | 内容 |
|------|------|
| **Requirement** | Representation 应使 BR2 物理配置下可建立首次传力接触 |
| **Why** | BR2 初始传力；板–试件间隙须闭合至可激活接触 |
| **Source** | §4 C1；BR2 Definition |
| **Current Evidence** | VS-1.3（`min_gap≈2.5–2.6 mm`）；VS-1.6（R2 FAIL，`active=0`） |
| **Observation Spec** | `BR2_ObservationSpec.md` §0d — Layer 1 + Layer 2 **Frozen**（ε_R=1e-3 N，N=1） |
| **Verification** | BR2 Elastic；`gap_tol=0`。`reaction_validation.csv`；**AND**：(1) \|Reaction\| > 1×10⁻³ N；(2) active_contact > 0；(3) 持续 ≥ 1 步 |
| **Pass** | 三项 AND 同时满足 |
| **Fail** | 任一项不满足 |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Verified |
| **Verification Status** | Ready |

#### RQ-M2 — Contact 仅消费 Representation

| 字段 | 内容 |
|------|------|
| **Requirement** | Contact 几何输入仅来自 Boundary Representation |
| **Why** | ADR019 Decision 1；职责边界 |
| **Source** | ADR019 D1；§4 C2 |
| **Current Evidence** | ADR017–021；VS-1.5b integration chain |
| **Observation Spec** | —（路径审计，无数值阈值） |
| **Verification** | (1) `n_sphere>0` 时 Contact 热路径仅读 `brep->sphere[]`（或等价 Rep 槽），无 Particle/Element 外露几何扫描；(2) VS-1.5b integration driver step-0 链 PASS |
| **Pass** | 审计 + VS-1.5b 回归均 PASS |
| **Fail** | 任一项 FAIL |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Verified |
| **Verification Status** | Ready |

#### RQ-M3 — Interaction Result → Assembly

| 字段 | 内容 |
|------|------|
| **Requirement** | 接触状态经 Interaction Result 汇入 Assembly |
| **Why** | ADR017 职责链；ADR020 数据模型 |
| **Source** | ADR017；ADR020；§4 C3/C4 |
| **Current Evidence** | VS-1.5b：`builder_contact_chain.csv` |
| **Observation Spec** | — |
| **Verification** | Integration driver：result count > 0；assembly 收到来自 Result 的映射贡献（非 bypass） |
| **Pass** | 链上可观测且非 bypass |
| **Fail** | result=0 或 assembly 无 Result 贡献 |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Verified |
| **Verification Status** | Ready |

#### RQ-M4 — 不侵入 Solver DOF

| 字段 | 内容 |
|------|------|
| **Requirement** | Boundary / Contact / Builder 不直接写 Solver 位移/速度 DOF |
| **Why** | Verified Baseline；ADR017 Rule |
| **Source** | ADR017；ADR021；Verified Baseline Principle |
| **Current Evidence** | VS-1.5b；架构审计 |
| **Observation Spec** | — |
| **Verification** | 模块边界审计：Rep/Contact/Builder 不修改 DOF 数组；力仅经 Result→Assembly |
| **Pass** | 审计 PASS |
| **Fail** | 发现直接 DOF 写入 |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Verified |
| **Verification Status** | Ready |

#### RQ-M5 — Representation 可独立产出

| 字段 | 内容 |
|------|------|
| **Requirement** | Representation 可独立产出并满足 Builder 门禁（G1/G2/G3） |
| **Why** | Builder 与 Contact 解耦；ADR019 统一视图 |
| **Source** | ADR019；VS-1.5a |
| **Current Evidence** | VS-1.5a：`Result/BR2_Target_Builder/` |
| **Observation Spec** | VS-1.5a Gate 定义（G1/G2/G3） |
| **Verification** | Builder 单独运行产出 `boundary_representation.csv`；G1/G2/G3 全 PASS |
| **Pass** | G1/G2/G3 PASS |
| **Fail** | 任一门禁 FAIL |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Verified |
| **Verification Status** | Ready |

### 11.5 Quality Attributes

**类型：Better / Equal / Trade-off。不参与一票否决；不得抵消 Mandatory Fail（§11.3）。**

#### RQ-Q1 — Mode I 拓扑更新可行性

| 字段 | 内容 |
|------|------|
| **Attribute** | 裂纹扩展 / 新自由面出现后，Representation 可刷新 |
| **Why** | Mode I 长期路径；ADR019 Criterion 5 |
| **Source** | §4 C5；ADR019 |
| **Round 2 范围** | **Path B（已采纳）**：Round 2 限定 BR2 Elastic；Q1 冻结为 **analysis-only** Requirement；Phase 2 以架构分析填格，**不等待** Mode I 工程验证 |
| **Current Evidence** | ADR019 架构扩展义务；§4 C5 分析 |
| **Verification** | Phase 2：条目化比较各 Candidate 的更新触发条件与刷新范围（架构分析）；Mode I 工程验证属 Round 2 之后 |
| **Scale** | Better / Equal / Trade-off（Candidate 间相对比较） |
| **Def. Status** | **Frozen**（analysis-only） |
| **Evidence Status** | Analysis |
| **Verification Status** | Ready |

#### RQ-Q2 — Builder 实现复杂度

| 字段 | 内容 |
| **Why** | 工程可行性权衡 |
| **Source** | §3 Complexity 列 |
| **Current Evidence** | §3 定性预期（未工程量化） |
| **Verification** | 条目化评分：几何来源数、提取算法种类、Legacy 耦合度（Low/Med/High） |
| **Scale** | Better / Equal / Trade-off |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Analysis |
| **Verification Status** | Ready |

#### RQ-Q3 — 拓扑刷新计算代价

| 字段 | 内容 |
|------|------|
| **Attribute** | 单次 Representation 刷新的计算代价 |
| **Why** | Mode I 运行时性能 |
| **Source** | §4 C5 延伸 |
| **Current Evidence** | 无 profiling |
| **Verification** | 定性：刷新所需数据遍历范围；定量（若有）：单次刷新耗时或重提取比例 |
| **Scale** | Better / Equal / Trade-off |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Analysis |
| **Verification Status** | Ready |

#### RQ-Q4 — 可观测性与调试独立性

| 字段 | 内容 |
|------|------|
| **Attribute** | Rep 产出是否足以独立诊断 Coverage 缺口（无需全 BR2 Elastic） |
| **Why** | 工程调试与论文可复现 |
| **Source** | ADR019 工程化；VS-1.5a 统计输出 |
| **Current Evidence** | VS-1.5a statistics CSV |
| **Verification** | Rep CSV / 统计字段能否定位几何覆盖缺口（对比 geometry_closure） |
| **Scale** | Better / Equal / Trade-off |
| **Def. Status** | **Frozen** |
| **Evidence Status** | Analysis |
| **Verification Status** | Ready |

### 11.6 Candidate × Requirement 矩阵（Phase 2 — 研究结果）

**Candidate Evaluation Principle（Frozen）：**

> **All Candidates shall be evaluated against the frozen Requirement Framework and Observation Specification. During Candidate Evaluation, no Requirement, Observation threshold, or Verification criterion shall be modified. Any proposed change shall terminate the current evaluation and initiate a new Requirement Review.**
>
> **Candidate Evaluation 原则：** Candidate Evaluation 必须以已冻结的 Requirement Framework 与 Observation Specification 为**唯一**评价基线。评价过程中**不得**修改 Requirement、Observation 阈值或 Verification 判据。如需修改，应**终止当前评价**并重新启动 Requirement Review，**不得**在同一评价过程中调整评价基线。

（Verified Baseline Principle 在 Round 2 的具体体现。）

**Phase 2 纪律 — 单 Candidate 顺序（Frozen）：**

```text
Candidate B  →  Review  →  Candidate C  →  Review  →  Candidate D  →  Strategy Decision
```

**禁止：** B+C+D 并行分析。每完成一个 Candidate 即审查 Mandatory 是否满足；过程记录见 **§11.12 Ledger**；**最终结果**写入本节矩阵。

**Candidate B 工作纪律（Frozen）：**

研究目标：**B 是否满足已冻结 Requirement？**（非 *B 好不好？*）

```text
RQ-M* / RQ-Q*
    → Evidence
    → Status
    → Reason
    → Ledger 更新
```

每完成一个 RQ **即冻结该项评价**；不先讨论总体优劣。过程文档：`Round2_Candidate_*_Evaluation.md`；完成后更新本节矩阵。

**Status 纪律（Frozen）：** **Unknown 优于猜测。** 有证据 → Pass/Fail；有架构分析无工程证据 → Partial；无证据 → Unknown。不得将 Unknown 写成 Pass。

**前置条件：** §11.2 Phase 2 Entry Criteria 已满足（2026-07-28）。

**填表规则：**

* 每格：Status + Evidence + Reason
* Mandatory 任一 Fail → Candidate 标 **Eliminated**
* **不新增** §11 以外的评价标准
* Quality 列仅填 Better / Equal / Trade-off，不参与 Eliminated 判定

|  | RQ-M1 | RQ-M2 | RQ-M3 | RQ-M4 | RQ-M5 | RQ-Q1 | RQ-Q2 | RQ-Q3 | RQ-Q4 |
|--|-------|-------|-------|-------|-------|-------|-------|-------|-------|
| **A** | *VS-1.6 已有* | — | — | — | — | — | — | — | — |
| **B** | Unknown | Partial | Partial | Partial | Unknown | Partial | Trade-off | Trade-off | Unknown |
| **C** | Unknown | Partial | Partial | Partial | Unknown | Partial | Trade-off | Trade-off | Unknown |
| **D** | Unknown | Partial | Partial | Partial | Unknown | Partial | Trade-off | Trade-off | Unknown |

* **B：** 见 `Round2_Candidate_B_Evaluation.md`（2026-07-28）。M1 Unknown；非 Eliminated。
* **C：** 见 `Round2_Candidate_C_Evaluation.md`（2026-07-28）。M1 Unknown；覆盖广度 ≠ M1 Pass；非 Eliminated。
* **D：** 见 `Round2_Candidate_D_Evaluation.md`（2026-07-28）。M1 Unknown；解耦 ≠ M1 Pass；非 Eliminated。

**Phase 2 横向结论（非 Strategy Decision）：** No Candidate has Mandatory Proof。A = Not Selected（工程 Fail）；B/C/D = Not Proven。**Proven ≠ Feasible** 须区分。

### 11.12 Candidate Evaluation Ledger（Phase 2 — 研究过程）

| 文档 | 职责 |
|------|------|
| **§11.6 Matrix** | 最终评价结果（静态） |
| **§11.12 Ledger** | 评价过程（动态） |

| Candidate | Phase | Mandatory | Quality | Status | Decision |
|-----------|-------|-----------|---------|--------|----------|
| **A** | Completed | M1 Fail（VS-1.6） | — | Closed | Not Selected |
| **B** | Req. Eval Complete | M1 Unknown；M2–M4 Partial；M5 Unknown | Q1 Partial；Q2–Q3 Trade-off vs A | Completed | Not Proven |
| **C** | Req. Eval Complete | M1 Unknown；M2–M4 Partial；M5 Unknown | Q1 Partial；Q2–Q3 Trade-off vs A/B | Completed | Not Proven |
| **D** | Req. Eval Complete | M1 Unknown；M2–M4 Partial；M5 Unknown | Q1 Partial；Q2 Highest；Q3 Trade-off | Completed | Not Proven |

*可选工程字段（不冻结）：Evaluation Date、Evidence Package、Reviewer、Notes。*

**当前：** Phase 3 Strategy Decision **Complete** — Recommendation: **None**。Builder Waiting。

### 11.7 评价顺序与 Strategy Decision

```text
Phase 1 Complete
        ↓
Phase 2 A–D Complete（No Mandatory Proof）
        ↓
Phase 3 Strategy Decision → Recommendation: None
        ↓
Phase 4 Builder Validation → Waiting（未触发）
```

#### Strategy Decision（2026-07-28，Frozen）

| Field | Value |
|-------|-------|
| **Recommendation** | **None** |
| **Record** | `Round2_Strategy_Decision.md` |
| **Rule applied** | Rule 1 — 无 Candidate Mandatory 全 Pass |
| **Builder** | Not Started |

**Reason（摘要）：** A 工程验证未满足 M1；B/C/D 仅架构分析、M1 Unknown。证据不足以选择单一 Coverage Strategy 进入 Builder。**None ≠ 失败**；表示当前证据不足。

### 11.8 Source ↔ Requirement Traceability（Frozen — 2026-07-28 Review）

| Source | Requirement | 说明 |
|--------|-------------|------|
| §4 C1 | RQ-M1 | Physical Contact Completeness |
| ADR019 D1 | RQ-M2 | Contact 仅读 Representation |
| ADR017 | RQ-M3, RQ-M4 | 职责链；不写 DOF |
| ADR020 | RQ-M3 | Interaction Result 数据模型 |
| ADR021 | RQ-M4 | Assembly 隔离 |
| VS-1.5a | RQ-M5 | Builder 门禁证据 |
| §4 C5 | RQ-Q1, RQ-Q3 | Mode I 可扩展性 |
| §3 Complexity | RQ-Q2 | 实现复杂度 |
| ADR019 | RQ-Q4 | 工程可观测性 |

### 11.9 论文结构映射（参考）

| Chapter | 内容 | 回答问题 |
|---------|------|----------|
| 3 | Architecture Design (ADR017–021) | 系统如何设计 |
| 4 | Architecture Validation (VS-1.3–1.6) | 设计是否成立 |
| 5 | Coverage Strategy Study (Round 2) | 设计成立后，采用什么 Coverage Strategy |

### 11.10 Requirement Definition Freeze Review（2026-07-28）

**范围：** 清单 13 — 逐条 RQ 审查；**不**进入 Phase 2 Candidate 评价。

**审查模板（每条 RQ 独立）：**

| Item | Check | 说明 |
|------|-------|------|
| Why exists | ✔/✘ | 物理或架构理由成立 |
| Source traceable | ✔/✘ | §11.8 可追溯 |
| Evidence exists | ✔/✘ | Supporting evidence 已引用 |
| Verification independent | ✔/✘ | 不引用 Candidate A/B/C/D |
| Builder independent | ✔/✘ | 不含 Builder 算法名 |
| Mandatory/Quality correct | ✔/✘ | 分类正确 |
| **Definition Freeze** | **PASS / HOLD** | 全部 ✔ → PASS；任一阻塞 → HOLD |

#### 审查结果

| RQ | Why | Source | Evidence | Verif. indep. | Builder indep. | M/Q | **Freeze** | 阻塞项 |
|----|-----|--------|----------|---------------|----------------|-----|------------|--------|
| **M1** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | §0d Freeze Record 2026-07-28 |
| **M2** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **M3** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **M4** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **M5** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **Q1** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | Path B：analysis-only；Round 2 范围 = BR2 Elastic |
| **Q2** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **Q3** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |
| **Q4** | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | **PASS** | — |

**Phase 1 状态：** **Complete**（9/9 RQ Frozen；§0d Layer 2 Frozen）。**Phase 2 可启动**（Candidate B/C/D Requirement Evaluation；**非** Builder）。

**解除 HOLD 条件：**

| RQ | 状态 |
|----|------|
| **RQ-M1** | **已解除** — Freeze Record 2026-07-28 |
| ~~RQ-Q1~~ | **已解除** — Path B（2026-07-28） |

#### Q1 路径决策（2026-07-28，Frozen）

| 路径 | 条件 | 决策 |
|------|------|------|
| **A（严格）** | Round 2 须覆盖 Mode I 工程验证 | 未采纳 |
| **B（推荐）** | Round 2 限定 BR2 Elastic；Q1 为 analysis-only | **已采纳** |

### 11.11 Requirement Status Summary（维护入口）

**以后仅维护此表**（各 RQ 详情见 §11.4/§11.5）。

| Requirement | Def. | Evidence | Verification |
|-------------|------|----------|--------------|
| **M1** | Frozen | Verified | Ready |
| **M2** | Frozen | Verified | Ready |
| **M3** | Frozen | Verified | Ready |
| **M4** | Frozen | Verified | Ready |
| **M5** | Frozen | Verified | Ready |
| **Q1** | Frozen | Analysis | Ready |
| **Q2** | Frozen | Analysis | Ready |
| **Q3** | Frozen | Analysis | Ready |
| **Q4** | Frozen | Analysis | Ready |

**研究状态（2026-07-28）：**

```text
Architecture Freeze v1.1          ✓ Completed

Requirement Framework             ✓ Frozen

Observation Specification         ✓ Frozen

Phase 2 Candidate Evaluation      ✓ Complete

Phase 3 Strategy Decision         ✓ Recommendation: None

Builder Validation                Waiting

Round 2.1 Targeted Validation    Phase 1 Complete（Target = B；≠ Strategy）
```

**里程碑：** Round 2 Phase 3 Complete — Evidence Insufficient for Strategy Selection。  
**Round 2.1 Phase 1：** Evidence Gap Complete；Proposed Minimal Validation Target = **B**。

**三不回退：** 不改 Requirement；不改 Observation Spec（ε_R/N）；不进入完整 Builder。

**证据链（Frozen）：** `Requirement → Observation → Candidate → Strategy → Builder`

**Preliminary Observation（Not Frozen）：** Legacy 首非零 Reaction ≈ 7.35 N（step 364000）— **不是** ε_R。见 `BR2_ObservationSpec.md` §0d。

---

**End of VS-1.4 Representation Coverage Study**
