# Round 2 — Phase 3 Strategy Decision

**类型：** Engineering Decision Record（Study）  
**状态：** **Accepted** — Recommendation: **B**  
**日期：** 2026-07-29（R1 Accepted）  
**路径：** `Prototype/docs/Round2_Strategy_Decision.md`

**引用：** `VS-1.4_Representation_Coverage_Study.md` §11；`Round2_Candidate_*_Evaluation.md`；`BR2_ObservationSpec.md` §0d；`Round2.1_Candidate_B_Probe_Evidence.md`；`Round2_Strategy_Selection_Review_B.md`；`Round2_Strategy_Selection_Decision_R1.md`

**阶段定位：**

```text
Round 2 Phase 3
Strategy Selection
        ✓ Accepted

Selected Strategy
        Candidate B

Builder Validation
        Ready to Start

Architecture Freeze v1.2
        Pending
```

**评价目标：** 基于已有证据，选择 Coverage Strategy 进入 Builder Validation。

**非目标：** 证明 B 绝对最优；在本文件内实现 Builder。

```text
Evidence → Requirement Satisfaction → Strategy Decision
```

---

## 0. Revision History

### R0 — 2026-07-28（Initial Phase 3 Close）

```text
Previous Decision:
Recommendation = None

Reason:
No Candidate had Mandatory Proof.
```

（全文见下文 §1–§5 存档；**不覆盖删除**。）

### R1 — 2026-07-29（Accepted after Round 2.1）

```text
Revision Trigger:
Round 2.1 Candidate B Minimal Probe.

New Evidence:
Candidate B Mandatory Requirements Proven
(RQ-M1~M5 PASS; Evidence Status = Proven).

Current State:
Strategy Selection Accepted.

Current Recommendation:
B

Decision Record:
Round2_Strategy_Selection_Decision_R1.md (Accepted)

Reason:
Candidate B Mandatory Proof Established.
Only Candidate with Mandatory Evidence Gate PASS;
C/D lack engineering evidence; A Not Selected (M1 Fail).
Selection does not imply absolute superiority.
```

| Item | Value |
|------|-------|
| Review note | `Round2_Strategy_Selection_Review_B.md` |
| Decision record | `Round2_Strategy_Selection_Decision_R1.md`（**Accepted**） |
| B Evidence | `Round2.1_Candidate_B_Probe_Evidence.md` |
| Formal Selection | **Accepted — Candidate B** |
| Builder | **Ready to Start** |
| Architecture Freeze v1.2 | **Pending** |

**R1 Decision Input：**

| Candidate | Mandatory Evidence | Status | Decision |
|-----------|--------------------|--------|----------|
| A | M1 Fail | Closed | Not Selected |
| B | M1–M5 PASS | Proven | **Selected** |
| C | — | Unknown | Not Selected（证据不足） |
| D | — | Unknown | Not Selected（证据不足） |

---

## 1. Decision Input（Frozen — R0 Archive）

### 1.1 Mandatory Requirement Matrix

| Candidate | M1 | M2–M4 | M5 | Status |
|-----------|----|-------|-----|--------|
| **A** | Fail（VS-1.6） | — | — | Closed / Not Selected |
| **B** | Unknown | Partial | Unknown | Not Proven |
| **C** | Unknown | Partial | Unknown | Not Proven |
| **D** | Unknown | Partial | Unknown | Not Proven |

**关键事实：**

* A 有工程证据，未满足 RQ-M1；
* B/C/D 无 M1 工程证据；
* **无 Candidate 达到 Mandatory Proof。**

### 1.2 Evidence Level

| Candidate | Evidence Level |
|-----------|----------------|
| **A** | Engineering Validation Available（VS-1.5a/1.5b/1.6） |
| **B** | Architecture Analysis Only |
| **C** | Architecture Analysis Only |
| **D** | Architecture Analysis Only |

**禁止：** 以架构直觉将 B/C/D 证据越级为 Pass。

### 1.3 Quality Trade-off（二级因素）

| Candidate | Quality Observation |
|-----------|---------------------|
| **A** | Low complexity；覆盖不足已由 VS-1.6 验证 |
| **B** | FEM boundary 方向清晰；物理闭环未验证 |
| **C** | Coverage 概念更完整；混合 Representation 复杂 |
| **D** | 解耦性最好；独立几何维护成本最高 |

**原则（Frozen）：** Quality Attribute **不得**抵消 Mandatory 未证明。

---

## 2. Decision Rules（引用 §11.2 / §11.6）

| Rule | Statement | Application |
|------|-----------|-------------|
| **1** | 无 Candidate 全部 Mandatory Pass → Recommendation: **None** | **成立** |
| **2** | 多个 Candidate Mandatory 全 Pass → 比较 Quality | **不适用** |
| **3** | 禁止为推进而提前选方案 | **满足** |

---

## 3. Recommendation

### 3.1 R0 Archive（unchanged）

```text
Strategy Decision:

Recommendation: None

Reason:

No Candidate has achieved complete Mandatory Requirement proof.
Candidate A has been experimentally evaluated and did not satisfy RQ-M1.
Candidates B/C/D remain feasible but unproven due to lack of engineering validation.

Therefore, current evidence is insufficient to select a single Coverage Strategy
for Builder implementation.

Next Gate:
Additional evidence acquisition or targeted validation shall be required
before Strategy Selection.
```

**中文（R0）：**

> 当前没有任何 Coverage Candidate 满足全部 Mandatory Requirement 证明条件。Candidate A 已完成工程验证，但未满足 RQ-M1；Candidate B/C/D 仅完成架构分析，尚无物理接触闭环证据。因此当前证据不足以选择单一 Coverage Strategy 进入 Builder 实现阶段。后续需补充验证证据后再进行 Strategy Selection。

**说明：** Recommendation: **None** 不是研究失败，而是有效结论：

> 当前证据不足以支持 Coverage Strategy 选择。

### 3.2 R1 Current（Accepted）

```text
Current Recommendation:
B

Formal Selection:
Accepted

Case:
A

Proven:
Candidate B Mandatory Evidence Complete.

Claimed:
Selected Coverage Strategy = Candidate B
(not absolute superiority over C/D)
```

正式 Decision：`Round2_Strategy_Selection_Decision_R1.md`（Accepted）。

---

## 4. Distinctions（Frozen）

| Statement | Meaning |
|-----------|---------|
| No Candidate Proven | 无 Mandatory Proof |
| No Candidate Feasible | **不成立** — B/C/D 未 Eliminated |
| Not Proven ≠ Fail | B/C/D 无工程反证 |
| Not Proven ≠ Select | 不得因“看起来更好”进入 Builder |

---

## 5. Next Gate

| Item | Status |
|------|--------|
| Phase 4 Builder Validation | **B4 PASS；B5/B6 FAIL** — v1.2 Not Triggered |
| Round 2.2 Geometry Mitigation | Study **Frozen**；Impl Note **Frozen**（M-B，k=1）；code **Not Started** |
| Architecture Freeze v1.2 | **Pending**（须 Builder Gates B1–B6 PASS） |
| Round 2.1 Probe | **Complete** — B Evidence Proven |
| Strategy Selection Review | **Complete** |
| Formal Strategy Decision | **Accepted** — `Round2_Strategy_Selection_Decision_R1.md` |
| Allowed next work | Approve Builder Validation Plan → Implementation；**不**改 RQ / ε_R / N；不并行 C/D Builder |

**里程碑：**

```text
Strategy Selection
        ✓ Accepted

Selected Strategy
        Candidate B

Builder Validation Plan
        Draft

Implementation
        Not Started

Architecture Freeze v1.2
        Pending
```

**证据链（保持）：**

```text
Requirement → Observation → Candidate Evidence → Strategy → Builder → v1.2
```

---

**End of Round 2 Phase 3 Strategy Decision**
