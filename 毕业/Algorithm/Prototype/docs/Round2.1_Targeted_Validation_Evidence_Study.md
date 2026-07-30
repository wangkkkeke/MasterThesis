# Round 2.1 — Targeted Validation Evidence Study

**类型：** Engineering Study Note（非 ADR）  
**状态：** Phase 0 Frozen；Phase 1 Complete；**Phase 2 Spec Frozen**（2026-07-28）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Round2.1_Targeted_Validation_Evidence_Study.md`

**前置：** Round 2 Phase 3 Complete — Recommendation: **None**（`Round2_Strategy_Decision.md`）

---

## Research Question（Phase 1）

> Which Candidate provides the highest evidence value per minimum validation effort under the frozen Requirement Framework?

> 在冻结评价体系下，哪个 Candidate 能以最低验证成本获得最高决策信息量？

**非问题：** 哪个理论最好；选择 Strategy；实现完整 Builder；修改 RQ / ε_R / N。

```text
Evidence Gap Matrix
        ↓
Validation Cost Analysis
        ↓
Proposed Minimal Validation Target（≠ Strategy Selection）
        ↓
Strategy Selection Gate Condition
```

---

## 0. Freeze Constraints（不可回退）

| # | 原则 | Status |
|---|------|--------|
| 1 | **不修改 Requirement**（RQ-M1–M5 / RQ-Q*） | Frozen |
| 2 | **不修改 Observation Spec**（ε_R=1e-3 N，N=1，Noise Procedure） | Frozen |
| 3 | **不进入完整 Builder Implementation** | Frozen |
| 4 | **不修改 Contact / Activation / ADR017–021** | Frozen |
| 5 | **不得用实现结果反推 Requirement** | Frozen |

```text
Requirement → Observation → Evidence → Strategy → Builder
```

---

## 1. Round 2 闭环输入（只读）

```text
Architecture v1.1              ✓ Verified Baseline
Requirement Framework          ✓ Frozen
Observation Specification      ✓ Frozen
Phase 2 Candidate Evaluation   ✓ Complete
Phase 3 Strategy Decision      ✓ Recommendation: None
Phase 4 Builder Validation     Waiting
```

| Candidate | Decision | Evidence Level |
|-----------|----------|----------------|
| A | Not Selected | Engineering — M1 Fail |
| B | Not Proven | Architecture Only |
| C | Not Proven | Architecture Only |
| D | Not Proven | Architecture Only |

---

## 1.2 Candidate Evidence Gap Matrix（Phase 1 — Frozen）

| Candidate | Existing Evidence | Missing Mandatory Evidence | Validation Cost | Decision Value |
|-----------|-------------------|----------------------------|-----------------|----------------|
| **A** | VS-1.5a/b + VS-1.6 | M1 Fail 已确认；仅当 Coverage 本质假设变更后才需重评 | Low（已完成） | Medium（边界已建立） |
| **B** | Architecture only | M1、M5 工程证据；M2–M4 链验证 | Medium | **High** |
| **C** | Architecture only | M1；混合 Rep → Contact → Reaction 闭环 | High | High |
| **D** | Architecture only | M1；独立 Surface 路径闭环 | Highest | High |

**矩阵含义：** 描述证据缺口与获取成本，**不是**打分选优，**不是** Strategy Selection。

### 1.2.1 Candidate A — Negative Baseline（Frozen）

```text
A → Engineering Evidence Exists → RQ-M1 Fail
```

> 仅增加 DEM surface sphere Representation，在当前 BR2 几何下不足以形成物理接触。

| 定位 | 说明 |
|------|------|
| **是** | 已验证的 **Negative Baseline** |
| **不是** | 简单删除的“失败方案” |
| **下一轮角色** | 对照边界；**非** Minimal Validation 首选对象 |

### 1.2.2 验证价值原则（Frozen）

Phase 1 **不**问：哪个理论最好？  
Phase 1 **问：** 哪个验证结果最能减少 Strategy 不确定性？

| 若验证 | 可回答的决策问题 | 成本 |
|--------|------------------|------|
| **B** | FEM 外露边界是否足以闭合 BR2 接触缺口？Yes → 可直达 Strategy Selection Gate | Medium |
| **C** | 混合 Coverage 是否必要？须证明 FEM+DEM → 统一 Rep → Contact → Reaction | High |
| **D** | 是否需要独立几何层？可能影响长期架构；**不宜作第一验证对象** | Highest |

---

## 2. Candidate Validation Cost Analysis（Phase 1 — Frozen）

| Candidate | Minimal Probe Scope | 工程投入 | 信息增益 / 成本 |
|-----------|---------------------|----------|-----------------|
| A | 已完成；重跑不改变 M1 Fail 结论（同 Coverage） | — | 低（边界已知） |
| **B** | FEM exterior faces → Rep → Contact → RQ-M1 only | 单几何源提取 + 既有 Contact/Result 链 | **最高** |
| C | DEM+FEM 汇合规则 + 双源 Rep + RQ-M1 | 双源 + 统一视图审计 | 中（增益高但成本高） |
| D | Independent surface 层 + Rep + RQ-M1 | 新几何层 + 维护路径 | 低优先（成本最高） |

**Evidence value / effort 排序（本阶段）：** B ≫ C > D；A 已闭合为 Negative Baseline。

---

## 3. Proposed Minimal Validation Target（Phase 1 输出）

> **推荐下一轮最小验证对象：Candidate B**  
> （**不是** Strategy Selection；**不是** Recommendation = B）

```text
Minimal Validation Target = B

Scope:
  FEM exterior face → Boundary Representation
        ↓
  Contact（只读 Rep；既有路径）
        ↓
  BR2 Elastic；gap_tol=0
        ↓
  RQ-M1 only（ε_R=1e-3 N，N=1）

Out of scope:
  Full Builder productization
  Mode I / Quality 工程验证
  C / D 并行 probe
  修改 RQ / ε_R / N / Contact / Activation
```

**若 B 的 RQ-M1 Pass：** 可携带证据重开 Phase 3 Strategy Decision。  
**若 B 的 RQ-M1 Fail / Unknown：** Recommendation 可保持 None；再评估是否启动 C（更高成本）。

---

## 4. Strategy Selection Gate Condition（Phase 1 — Frozen）

| Condition | Action |
|-----------|--------|
| B Minimal Probe：RQ-M1 Pass，且 M2–M5 可审计为 Pass/Partial→可升级 | 重开 Phase 3；**可能** Recommendation = B |
| B Minimal Probe：RQ-M1 Fail | 记录为 B Engineering Evidence；Target 可转向 C（Round 2.1 后续）；Recommendation 默认仍 None |
| 仍无任何 Candidate Mandatory Proof | Recommendation 保持 **None** |
| 发现需改 RQ / ε_R / N | **终止**；重启 Requirement Review |

**区分（Frozen）：**

| 输出 | 含义 |
|------|------|
| Minimal Validation Target = B | 下一轮证据采集对象 |
| Strategy Recommendation = B | **未作出**；须 Gate 后重开 Phase 3 |

---

## 5. Round 2.1 Phase 1 Deliverables

| # | Output | Status |
|---|--------|--------|
| 1 | Evidence Gap Matrix（§1.2） | **Complete** |
| 2 | Candidate Validation Cost Analysis（§2） | **Complete** |
| 3 | Proposed Minimal Validation Target = **B**（§3） | **Complete** |
| 4 | Strategy Selection Gate Condition（§4） | **Complete** |

```text
Round 2.1 Phase 1 Complete

Output:
  1. Evidence Gap Matrix
  2. Candidate Validation Cost Analysis
  3. Proposed Minimal Validation Target = B
  4. Strategy Selection Gate Condition

NOT output:
  Strategy Selection / Recommendation = B/C/D
```

---

## 6. Round 2.1 阶段状态

| Phase | 名称 | Status |
|-------|------|--------|
| **0** | Framework / Freeze Constraints | **Frozen** |
| **1** | Evidence Gap Refinement | **Complete** |
| **2** | Minimal Validation Design（B probe 规格） | **Complete** — Spec Frozen |
| **3** | Probe Execution（若批准） | **Complete** — Evidence Proven |
| **4** | Strategy Selection Gate | **Accepted** — Candidate B Selected |

**当前：**

```text
Candidate B Minimal Probe
        ✓ Complete

Strategy Selection
        ✓ Accepted

Selected Strategy
        Candidate B

Builder Validation Plan
        Draft
        (Round2_Candidate_B_Builder_Validation_Plan.md)

Implementation
        Not Started

Architecture Freeze v1.2
        Pending
```

**Decision 文档：** `Round2_Strategy_Selection_Decision_R1.md`（**Accepted**；Recommendation = B）。  
**Builder Plan：** `Round2_Candidate_B_Builder_Validation_Plan.md`（**Draft**；待批准后实现）。

---

## 7. Related

| Document | Role |
|----------|------|
| `Round2_Strategy_Selection_Decision_R1.md` | Strategy Selection Decision（**Accepted** — B） |
| `Round2_Candidate_B_Builder_Validation_Plan.md` | Phase 4 Builder Validation Plan（Draft） |
| `Round2_Strategy_Decision.md` | R0=None；R1=Recommendation B |
| `Round2_Strategy_Selection_Review_B.md` | Strategy Selection Review Note（Complete） |
| `VS-1.4_Representation_Coverage_Study.md` §11 | Requirement / Matrix / Ledger |
| `BR2_ObservationSpec.md` §0d | ε_R / N Freeze Record |
| `Round2_Candidate_B_Evaluation.md` | B 架构评价（历史 Not Proven；已被 Probe 证据超越） |
| `Round2.1_Candidate_B_Minimal_Validation_Spec.md` | B Minimal Validation Spec（Frozen） |
| `Round2.1_Candidate_B_Probe_Evidence.md` | Phase 3 Probe Evidence（Proven） |

---

**End of Round 2.1 Targeted Validation Evidence Study**
