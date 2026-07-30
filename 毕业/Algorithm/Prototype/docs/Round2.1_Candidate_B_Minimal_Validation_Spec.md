# Round 2.1 — Candidate B Minimal Validation Specification

**类型：** Validation Design Spec（非 Implementation Plan）  
**状态：** **Frozen**（Specification Only）；Phase 3 Probe Execution **Complete**  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Round2.1_Candidate_B_Minimal_Validation_Spec.md`  
**Evidence：** `Round2.1_Candidate_B_Probe_Evidence.md`

**前置：**
- Round 2 Phase 3 — Recommendation: **None**（`Round2_Strategy_Decision.md`）
- Round 2.1 Phase 1 — Minimal Validation Target = **B**（`Round2.1_Targeted_Validation_Evidence_Study.md`）

---

## Principle（Frozen）

> **Minimal Validation does not establish Strategy Selection. It only determines whether Candidate B obtains sufficient evidence for later decision review.**

> **Minimal Validation 不产生 Strategy Selection 结论，仅用于判断 Candidate B 是否获得进入后续决策评审所需的证据。**

```text
Round 2.1 Phase 2
        → Validation Design Only
        → No Builder Implementation
        → No Strategy Selection
```

---

## 1. Validation Objective

> Evaluate whether Candidate B can satisfy frozen Mandatory Requirements, especially RQ-M1, under BR2 Physical Configuration.

| Item | Rule |
|------|------|
| Requirement Framework | **不修改** |
| Observation Spec（ε_R、N） | **不修改** |
| Validation object | **仅 Candidate B** |
| Output type | **Specification**，非 Implementation Plan |

---

## 2. Validation Scope（Frozen）

### Included

| # | Item |
|---|------|
| 1 | Candidate B Representation generation（FEM exterior faces → Boundary Representation） |
| 2 | Boundary Representation → Contact → Result → Assembly chain |
| 3 | BR2 Elastic physical configuration |
| 4 | RQ-M1 verification（primary）；RQ-M2–M5 audit as chain evidence |

### Excluded

| # | Item |
|---|------|
| 1 | Strategy Decision / Recommendation = B |
| 2 | Full Mode I extension |
| 3 | Candidate C/D comparison or parallel probe |
| 4 | Architecture modification（ADR017–021） |
| 5 | Contact law / Activation / kn / plate motion modification |
| 6 | Full Builder productization |

---

## 3. Validation Configuration（Frozen — 引用既有冻结项）

| Parameter | Value | Source |
|-----------|-------|--------|
| **Case** | BR2 Elastic | `BR2_CasePackage.md` / Acceptance |
| **Loading** | ADR015 / ADR016 frozen loading | ADR015, ADR016 |
| **Contact gap_tol** | **0**（physical config） | VS-1.6 / RQ-M1 |
| **Observation** | `BR2_ObservationSpec.md` §0d | Freeze Record |
| **ε_R** | **1×10⁻³ N** | §0d Layer 2 |
| **N** | **1** | §0d Layer 2 |
| **Artifact primary** | `reaction_validation.csv` | RQ-M1 |

**禁止为使 B 通过而调整：** `gap_tol`、`ε_R`、`N`、plate motion、kn、Activation。

---

## 4. Validation Chain（Frozen）

```text
Candidate B Representation
            ↓
Boundary Representation
            ↓
Contact
            ↓
Interaction Result
            ↓
Assembly
            ↓
Solver Reaction
```

| Chain step | Requirement |
|------------|-------------|
| Representation output | **RQ-M5** |
| Contact input independence | **RQ-M2** |
| Result path | **RQ-M3** |
| Solver boundary | **RQ-M4** |
| Physical transmission | **RQ-M1** |

---

## 5. Required Outputs（Frozen）

### 5.1 Representation

| File | Purpose |
|------|---------|
| `boundary_representation.csv` | Coverage 是否生成；条目数；几何范围 |
| `builder_statistics.csv` | Builder 统计（门禁 / 计数） |

### 5.2 Contact Chain

| File | Purpose |
|------|---------|
| `contact_validation.csv`（或等价） | 链上可观测性 |

**最少列：**

```text
step, candidate_count, active_contact, result_count, assembly_count, reaction
```

### 5.3 RQ-M1

| File | Purpose |
|------|---------|
| `reaction_validation.csv` | Physical contact Pass/Fail |

**Pass 检查（AND，引用 §0d）：**

```text
active_contact > 0
AND
|Reaction| > ε_R   (= 1×10⁻³ N)
AND
持续 ≥ N 步         (= 1)
```

---

## 6. Success / Fail / Incomplete Rules（Frozen）

### Pass → 可重开 Phase 3 Strategy Selection Review

须 **同时** 满足：

```text
RQ-M1 PASS
AND RQ-M2 PASS
AND RQ-M3 PASS
AND RQ-M4 PASS
AND RQ-M5 PASS
```

**注意：** Pass **不等于** Recommendation = B；仅满足 Strategy Selection Gate 的**进入条件**。

### Fail（RQ-M1）

> Candidate B 未满足 BR2 Physical Contact Requirement.

**不是：** Candidate B 错误 / 架构错误。

默认：Recommendation 保持 **None**；可评估是否启动 C（更高成本，Round 2.1 后续）。

### Incomplete / Not Proven

若 Representation 有、链未闭合、或缺证据产物 → **Not Proven**（非 Fail、非 Pass）。

---

## 7. Status Boundary（Updated after Phase 3）

```text
Round 2.1 Phase 3 Complete → Strategy Accepted

Candidate:            B
Validation Design:    Frozen
Probe Execution:      Complete
Evidence Status:      Proven (RQ-M1~M5 PASS)
Strategy Selection:   Accepted — Candidate B
Builder:              Ready to Start
Architecture v1.2:    Pending
```

| Item | Status |
|------|--------|
| Spec | **Frozen** |
| Probe Execution | **Complete** — `Result/BR2_Candidate_B_Probe/` |
| Evidence | **Proven** — `Round2.1_Candidate_B_Probe_Evidence.md` |
| Strategy Selection | **Accepted** — `Round2_Strategy_Selection_Decision_R1.md` |
| Builder Validation | **Ready to Start** |

---

## 8. Next Gate

| Gate | Action |
|------|--------|
| Probe Execution | **Complete** |
| Strategy Selection | **Accepted** — Candidate B |
| Builder Validation | **Ready to Start** |
| Architecture Freeze v1.2 | Pending |

**证据链：**

```text
Requirement → Observation → Evidence → Strategy Accepted → Builder → v1.2
```

---

## 9. Related

| Document | Role |
|----------|------|
| `Round2.1_Targeted_Validation_Evidence_Study.md` | Target = B；Gate |
| `Round2_Strategy_Selection_Decision_R1.md` | Accepted — Recommendation = B |
| `Round2_Strategy_Selection_Review_B.md` | Strategy Review（Complete） |
| `Round2_Strategy_Decision.md` | R0=None；R1=Recommendation B |
| `Round2_Candidate_B_Evaluation.md` | B 架构评价（历史） |
| `BR2_ObservationSpec.md` §0d | ε_R / N |
| `VS-1.4_Representation_Coverage_Study.md` §11 | RQ definitions |

---

**End of Candidate B Minimal Validation Specification**
