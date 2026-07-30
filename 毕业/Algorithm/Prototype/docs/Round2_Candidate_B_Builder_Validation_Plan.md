# Round 2 Phase 4 — Candidate B Builder Validation Plan

**Type:** Builder Validation Plan  
**Status:** **Approved**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2_Candidate_B_Builder_Validation_Plan.md`

**阶段定位：**

```text
Round 2 Phase 3 Strategy Selection
        ✓ Closed

Selected Strategy
        ✓ Candidate B

Round 2 Phase 4 Builder Validation Plan
        ✓ Approved

Phase 4
        Active

Implementation
        Allowed (B1 first)

Architecture Freeze v1.2
        Pending B1–B6 PASS
```

**决策依据：** `Round2_Strategy_Selection_Decision_R1.md`（Accepted — Recommendation = B）

---

## Phase 4 Entry Checklist

| Item | Status |
|------|--------|
| Strategy B Accepted | ✓ |
| Requirement Frozen（RQ-M1–M5） | ✓ |
| Observation Spec Frozen（ε_R、N） | ✓ |
| Builder Scope Defined（本 Plan） | ✓ |
| No Architecture Change（ADR017–021） | ✓ |

```text
Selection → Authorization → Implementation
```

---

## Principle

```text
Selected Strategy
        ≠
Validated Final Implementation
```

> 将已选择 Strategy B 转化为可重复工程实现，并验证其满足 v1.2 触发条件。

**不是：** 再次比较 A/B/C/D；证明 B 好。

```text
Phase 2: Candidate Evaluation
Phase 3: Strategy Selection
Phase 4: Selected Strategy Engineering Validation
```

---

## 1. Inputs（Frozen）

| Item | Value | Source |
|------|-------|--------|
| Selected Strategy | Candidate B（FEM exterior → Boundary Representation） | Decision R1 |
| Mandatory Requirements | RQ-M1–M5 | `VS-1.4` §11.4 |
| Observation | ε_R = 1×10⁻³ N；N = 1 | `BR2_ObservationSpec.md` §0d |
| Architecture | ADR017–021；Verified Baseline v1.1 | ADR_INDEX |
| Physical config | BR2 Elastic；gap_tol = 0 | RQ-M1 / VS-1.6 |
| Probe evidence | Proven（Minimal Probe） | `Round2.1_Candidate_B_Probe_Evidence.md` |

**Probe 与 Builder 区别：** Probe 证明 Mandatory Evidence Gate；Builder Validation 要求可重复工程实现 + BR2 Physical 验收（含 Layer1/2）。

---

## 2. Validation Objectives

| # | Objective |
|---|-----------|
| 1 | Candidate B Representation Builder 可独立、可重复产出 |
| 2 | Contact 仅经 Boundary Representation（单一路径） |
| 3 | Result → Assembly 闭环可观测 |
| 4 | BR2 Elastic 下 RQ-M1 满足（ε_R、N 冻结） |
| 5 | Layer 1 数值验收 PASS |
| 6 | Layer 2 物理一致性 PASS |
| 7 | t=0 overlap：记录 mitigation / acceptance（非改 M1） |

**v1.2 触发条件（本阶段目标终点）：**

```text
Selected Strategy (B)
        ↓
Builder Implementation
        ↓
BR2 Physical Validation PASS
        ↓
Architecture Freeze v1.2
```

---

## 3. Builder Validation Gates

| Gate | 内容 | 类型 | Primary Evidence |
|------|------|------|------------------|
| **B1** | Candidate B Representation Builder 输出 | Engineering | `boundary_representation.csv`；`builder_statistics.csv`；`builder_validation.csv`（G1–G3） |
| **B2** | Rep → Contact 单一路径 | Architecture | 代码审计 + chain CSV |
| **B3** | Contact → Result → Assembly 闭环 | Integration | `contact_validation.csv` / chain diagnostics |
| **B4** | RQ-M1 Physical Contact | Mandatory | `reaction_validation.csv` |
| **B5** | BR2 Layer 1 数值验收 | Validation | BR2 report / history |
| **B6** | BR2 Layer 2 物理一致性 | Validation | BR2 Layer2 判据 |

| Group | Gates |
|-------|-------|
| 架构/工程链 | B1–B3 |
| Requirement | B4 |
| BR2 物理闭环 | B5–B6 |

**Pass 规则：** B1–B6 **全部 PASS** → 允许启动 Architecture Freeze v1.2 评审。  
**Fail 规则：** 任一 Gate Fail → 不触发 v1.2；记录为 Builder Validation Fail（默认不回退改 RQ / ADR）。

---

## 4. Scope

### Included

| # | Item |
|---|------|
| 1 | Candidate B Builder 可重复路径（相对 Minimal Probe 产品化） |
| 2 | BR2 Elastic Physical Validation（完整加载段；B4–B6 阶段） |
| 3 | t=0 overlap Quality mitigation 或 acceptance 注记 |
| 4 | 输出：`Result/BR2_Candidate_B_Builder/`（不覆盖 Probe） |

### Excluded

| # | Item |
|---|------|
| 1 | Candidate C/D 实现或对比 |
| 2 | 修改 ADR017–021 |
| 3 | 修改 ε_R / N / gap_tol / Activation / Contact law / kn / plate motion |
| 4 | 将 t=0 overlap 升级为新 Mandatory（M6 等） |
| 5 | Mode I / 断裂扩展工程验证（Q1 仍 Open） |
| 6 | 宣布 Architecture Freeze v1.2（须 B1–B6 PASS 后另开） |

---

## 5. Quality Concern — t=0 Overlap（Non-RQ）

```text
Category:
    Quality Concern

Not:
    Requirement Failure

Handling:
    Builder Validation mitigation / documentation
```

验证期间记录（B4–B6 阶段）：

* 初始 overlap 数量
* 空间位置
* 是否影响 Reaction
* 是否影响稳定性

**禁止改变：** RQ-M1、ε_R、N。

---

## 6. Implementation Sequence（Approved）

| Step | Scope | Status |
|------|-------|--------|
| **1** | **B1 only** | **PASS** — `Result/BR2_Candidate_B_Builder/` |
| **2** | **B2–B3** | **PASS** — `Result/BR2_Candidate_B_Integration/` |
| **3** | **B4–B6** — 完整 BR2 Elastic Physical | **B4 PASS；B5 FAIL；B6 FAIL** — `Result/BR2_Candidate_B_Physical/`；见 `Round2_Candidate_B_Physical_Validation_Report.md` |
| 4 | overlap disposition | **Open** → Round 2.2 Mitigation Study Draft |
| 5 | v1.2 Freeze 评审 | **Not Triggered** |
| Round 2.2 | Study **Accepted / Frozen**；Impl Note **Draft**（M-B） | `Round2.2_Candidate_B_*` |

**B1 输出目录：** `Result/BR2_Candidate_B_Builder/`

---

## 7. Still Forbidden

* 不修改 ADR017–021
* 不修改 ε_R / N
* 不调整 gap_tol 让结果通过
* 不改变 Activation
* 不并行实现 C/D
* 不把 overlap 变成 Mandatory

---

## 8. Status & Next Gate

| Item | Status |
|------|--------|
| This Plan | **Approved** |
| Phase 4 | **Active** |
| Implementation | B1–B4 **PASS**；B5–B6 **FAIL**；v1.2 **Not Triggered** |
| Architecture Freeze v1.2 | **Not Triggered**（须 B1–B6 ALL PASS） |

---

## 9. Related

| Document | Role |
|----------|------|
| `Round2_Strategy_Selection_Decision_R1.md` | Accepted — B Selected |
| `Round2_Strategy_Decision.md` | R0=None；R1=B |
| `Round2.1_Candidate_B_Probe_Evidence.md` | Minimal Probe evidence |
| `BR2_ObservationSpec.md` §0d | ε_R / N |
| `VS-1.4_Representation_Coverage_Study.md` §11 | RQ-M1–M5 |
| ADR017–021 | Architecture baseline |
| `driver/driver_br2_builder.c` | VS-1.5a Candidate A reference |
| `driver/driver_br2_builder_b.c` | Phase 4 B1 Candidate B Builder |
| `driver/driver_br2_integration_b.c` | Phase 4 B2–B3 Candidate B Integration |

---

**End of Candidate B Builder Validation Plan（Approved）**
