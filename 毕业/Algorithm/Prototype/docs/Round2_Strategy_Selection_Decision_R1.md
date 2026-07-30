# Round 2 — Strategy Selection Decision R1

**Type:** Strategy Selection Decision Record  
**Status:** **Accepted**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2_Strategy_Selection_Decision_R1.md`

**阶段定位：**

```text
Round 2.1 Phase 3 Probe Execution
        ✓ Complete

Strategy Selection Review
        ✓ Complete

Strategy Selection Decision
        ✓ Accepted

Selected Strategy
        Candidate B

Builder Validation
        Ready → Plan Draft
        (Round2_Candidate_B_Builder_Validation_Plan.md)

Architecture Freeze v1.2
        Pending
```

**核心问题（已决）：**

> 在冻结规则下选择 Coverage Strategy。B 是唯一达到 Mandatory Evidence Gate 的 Candidate；选择 B **不**表示 B 在所有替代方案中最优。

**禁止（仍有效）：** 修改 RQ / ε_R / N；因 t=0 overlap 新增 Mandatory Requirement；并行启动 C/D Builder；在 BR2 Physical PASS 前触发 v1.2。

**前置：**
- Review：`Round2_Strategy_Selection_Review_B.md`
- Evidence：`Round2.1_Candidate_B_Probe_Evidence.md`
- Archive：`Round2_Strategy_Decision.md`（R0 = None；R1 = B）

---

## 1. Decision Context

```text
Architecture v1.1                 ✓ Verified Baseline
Requirement Framework             ✓ Frozen
Observation Specification         ✓ Frozen

Round 2 R0 Decision               Recommendation = None
Round 2.1 B Probe                 Evidence Proven
Strategy Selection                Accepted → Candidate B
```

| Change | Before | After |
|--------|--------|-------|
| Mandatory Proof | No Candidate | Candidate B Proven |
| Strategy Review | Closed (None) | Reopened → Complete |
| Selection | None / Draft | **Accepted — Candidate B** |

---

## 2. Candidate Evidence Summary

| Candidate | Evidence Status | Strategy Status |
|-----------|-----------------|-----------------|
| **A** | Closed（M1 Fail） | Not Selected |
| **B** | Proven（M1–M5 Evidence Complete） | **Selected** |
| **C** | Not Proven | Not Selected（证据不足） |
| **D** | Not Proven | Not Selected（证据不足） |

---

## 3. Mandatory Gate Result（Step 1）

**问题：** 是否存在满足 Mandatory Requirements 的 Candidate？

```text
Mandatory Gate:
PASS

Eligible Strategy:
Candidate B only
```

| Candidate | Mandatory 状态 | 结论 |
|-----------|----------------|------|
| A | M1 Fail | Reject |
| B | M1–M5 PASS | Eligible |
| C | M1–M5 Unknown | Not Eligible |
| D | M1–M5 Unknown | Not Eligible |

---

## 4. Quality Trade-off Review（Step 2）

不重评 M1–M5。C/D 无工程证据，不得以“理论更完整 / 更优雅 / 未来可能更强”替代 Mandatory Proof。

### 4.1 Candidate B 当前优势

| 项 | 证据 |
|----|------|
| 物理接触闭环 | Round 2.1 Probe；RQ-M1 PASS |
| Rep 独立输入 | RQ-M2 PASS |
| Result / Assembly 链 | RQ-M3 PASS |
| Solver 边界 | RQ-M4 PASS |
| Representation 产出 | RQ-M5 PASS |
| 工程复杂度 | 相对 C/D 更可控（单源 FEM exterior） |

### 4.2 Candidate B 当前风险（Open Quality）

| Quality | Risk | Disposition |
|---------|------|-------------|
| Q1 Mode I | FEM 外露面动态更新未工程验证 | Open — 不阻塞 Selection |
| Q2 Complexity | Face extraction 成本高于 A | Accepted trade-off |
| Q3 Refresh | 网格变化后重提取 | Open — Mode I 后续 |
| Q4 Debugging | 初始干涉诊断需约定 | Builder condition |

#### Physical Geometry Observation（Non-RQ）

```text
Observation:
Initial representation geometry overlaps with plate at t=0.

Category:
Geometry Generation Quality Concern.

Not:
Requirement Failure.

Impact:
Builder Validation condition
(mitigation or acceptance criteria before v1.2).
Does not invalidate RQ-M1.
Does not block Strategy Selection.
```

---

## 5. Decision Outcome（Step 3）

```text
Case:
A

Status:
Accepted

Current Recommendation:
B

Formal Selection:
Accepted

Selected Coverage Strategy:
Candidate B
```

---

## 6. Accepted Decision

```text
Decision:
Accepted

Selected Coverage Strategy:
Candidate B

Reason:

Candidate B is the only strategy that has obtained
complete Mandatory Requirement evidence under the frozen
Requirement Framework and Observation Specification.

Candidates C and D remain technically possible but lack
engineering validation evidence.

Candidate A is not selected because its physical contact
requirement was not satisfied.

Selection of Candidate B does not imply superiority over
all alternatives; it represents the strategy supported by
current evidence.
```

**中文摘要：**

> 在冻结评价体系下，仅 Candidate B 取得完整 Mandatory 工程证据。A 因 M1 Fail 不选；C/D 无工程证据，不能以理论优势替代。选定 B 不表示其绝对最优，仅表示当前证据支持该策略进入 Builder Validation。

---

## 7. Conditions for Builder Validation

```text
Strategy:
Candidate B Selected

Builder Validation:
Ready to Start

Architecture Freeze v1.2:
Not Triggered
```

v1.2 仍须：

```text
Selected Strategy
        ↓
Builder Implementation
        ↓
BR2 Physical Validation PASS
        ↓
Architecture Freeze v1.2
```

| # | Condition | Type |
|---|-----------|------|
| 1 | 保持 gap_tol / ε_R / N / Activation / Contact law 冻结 | Mandatory process |
| 2 | t=0 overlap：在 Builder Validation 中定义 mitigation 或 acceptance 注记（非改 M1） | Quality gate |
| 3 | 不并行启动 C/D Builder | Scope |

---

## 8. Sync Pointers

| Document | Role |
|----------|------|
| `Round2_Strategy_Selection_Review_B.md` | Review input（Complete） |
| `Round2_Strategy_Decision.md` | R0=None；R1=Recommendation B |
| `ADR_INDEX.md` | Accepted — Candidate B；Next Builder |
| Builder / v1.2 | Plan Draft / Pending |
| Builder Plan | `Round2_Candidate_B_Builder_Validation_Plan.md` |

---

**End of Strategy Selection Decision R1（Accepted）**
