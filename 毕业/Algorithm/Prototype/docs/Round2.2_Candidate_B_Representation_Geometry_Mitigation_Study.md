# Round 2.2 — Candidate B Representation Geometry Mitigation Study

**Type:** Representation Geometry Mitigation Study（规格层）  
**Status:** **Accepted / Frozen**（状态已据 M-B / M-A1 证据更新）  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md`

**阶段定位：**

```text
Round 2 Phase 4
        ✓ B1–B4 PASS
        ✗ B5–B6 FAIL

Round 2.2 Geometry Mitigation Study
        ✓ Accepted / Frozen

H1 (Filtering hypothesis)
        Rejected          ← M-B

H2 (Geometry approximation hypothesis)
        Supported         ← M-A1

M-B
        Complete (Negative)

M-A1
        Complete (Negative but informative)

Strategy B
        Accepted

Architecture v1.2
        Pending

Blocking Issue
        Representation Geometry Quality
        （非 Coverage Strategy Validation）

Next Study
        M-C Framework ✓（Cov/Place/Scale + Shape）
        — Placement A artifact recorded; B/C theory only; Builder Held
```

**非目标：** Strategy Change；改 RQ / ε_R / N / gap_tol；改 ADR017–021；回退 Recommendation = None；α 参数扫描。  
**实现边界：** 代码修改仅在对应 Implementation Note 批准并“进入执行”后进行。

---

## Principle

```text
Strategy B
   ↓
Representation Quality Improvement
   ↓
重新进入 B5/B6
```

> Candidate B 已证明具备进入 BR2 物理验证的工程能力，但当前 Representation 几何质量不足以通过完整 Layer1/Layer2 验收。

**不是：** “B 失败” / Coverage Strategy 已否定。

```text
Strategy Selection:        Accepted (unchanged)
Coverage Strategy Validation: Complete (B Accepted)
Geometry Quality Validation: Incomplete  ← current blocking
v1.2 Trigger:              Pending
```

**核心层次（Frozen）：**

```text
B4 = 有接触
B5/B6 = 正确的接触（数值 + 物理一致性）

Strategy Acceptance  ≠  Geometry Quality Validation
```

---

## 1. Evidence（引用 Phase 4；不修改报告）

| Source | Result |
|--------|--------|
| `Round2_Candidate_B_Physical_Validation_Report.md` | Frozen understanding |
| B1–B3 | PASS |
| B4 RQ-M1 | PASS |
| B5 Layer1 | FAIL（residual；gap/u） |
| B6 Layer2 | FAIL（bal_ratio） |
| t=0 overlap observation | Quality Concern（Non-RQ） |

**分层含义：**

```text
Strategy B
   |
   +-- Representation existence          ✓
   +-- Architecture integration          ✓
   +-- Physical contact establishment    ✓
   +-- Full BR2 physical behavior        ✗
```

---

## 2. What Is Ruled Out

| Item | Status |
|------|--------|
| ADR017–021 架构 | 未否定 |
| Rep → Contact 链 | 已通过（B2） |
| Result / Assembly | 已通过（B3） |
| RQ-M1 定义 | 未失效（B4 PASS） |
| ε_R / N | **不得修改** |
| gap_tol | **不得修改** |
| Strategy Selection = B | **不回退** |

---

## 3. Primary Risk Focus

```text
Representation Geometry Quality
```

| # | Concern | Suspected effect |
|---|---------|------------------|
| 1 | **t=0 overlap** | 初始接触非物理；初始 Reaction 过大；后续平衡污染 |
| 2 | Boundary Rep vs 真实物理边界不一致 | B4=“有接触”；B5/B6=“正确的接触” |

---

## 4. Research Question

> Candidate B 的问题是 Coverage Strategy 本身不足，还是当前 Representation 生成质量不足？

| Answer path | Meaning |
|-------------|---------|
| Geometry quality insufficient | Mitigation → B5/B6 revalidation |
| Strategy itself insufficient | After mitigation FAIL → reassess Strategy B limitation（另开） |

---

## 5. Hypotheses（Evidence-Updated）

> Current failure is caused by Representation geometric approximation quality rather than Coverage Strategy insufficiency.

| Hypothesis | Statement | Status |
|------------|-----------|--------|
| **H1** | 内部 / 非板邻近 Rep 覆盖是主因 | **Rejected**（M-B：Rep 768→36，active set 不变） |
| **H2** | Geometry Approximation Scale 控制接触行为 | **Supported**（M-A1：α 改变 activation；但 α=0.5 越出可行区） |

| Geometry DOF | Verified | Conclusion |
|--------------|----------|------------|
| Coverage | ✓ | H1 Rejected（M-B） |
| Scale | ✓ | H2 Supported（M-A1；α=0.5 越出可行区） |
| Placement | In progress | H3 Draft（M-C Study；B/C 未冻） |
| Shape | Reserved | 未研究 |

**待证：** Placement Model（非裸 δ）；优先讨论 Surface-projected（B），不急冻 B/C。

> **研究性质演进说明（供追溯）：**
> M-C 阶段不再是"调 δ 求通过"，而是重新定义 Representation 的几何数学模型（Placement Model）。
> 文档命名保留 "Mitigation Study" 仅供追溯；实质研究层次已演进为：
> **Boundary Representation Placement Design（Representation Geometry Definition）**

---

## 6. Frozen Constraints（Must Not Change）

```text
RQ-M1–M5
ε_R = 1e-3 N
N = 1
gap_tol = 0
ADR017–021
Strategy = B
```

研究变量仅：

```text
Representation Geometry Quality
```

**Validation Rule：** 改进后仅允许比较：

```text
Before:
B5 FAIL
B6 FAIL

After:
B5 ?
B6 ?
```

不得修改门槛以求通过。

---

## 7. Study Scope — Representation Geometry Only

| Item | Question |
|------|----------|
| FEM surface extraction | 是否包含内部 / 非物理面？ |
| Rep sphere radius | 是否过大（相对板间隙 / 网格尺度）？ |
| Sphere center offset | 是否偏离真实外边界？ |
| Plate clearance | 初始是否应避免穿透（几何侧，非改 gap_tol）？ |
| Boundary entity filtering | 是否需要更严的外表面 / 走廊筛选？ |

### Included

* 诊断与规格化 mitigation 选项（仍为 Strategy B）
* 定义可测 before/after 观测（overlap 计数、位置、初始 R、稳定性）
* Implementation Note 冻结改动范围与验证输出

### Excluded

* 修改 ε_R / N / gap_tol / Activation / Contact law / kn / plate motion
* 新增 Mandatory Requirement（M6 等）
* Candidate C/D
* 直接宣布 v1.2
* Implementation Note 未批准即改 Builder / 重跑 B5–B6

---

## 8. Proposed Mitigation Options

| ID | Option | Status | Notes |
|----|--------|--------|-------|
| M-B | 仅保留板邻近外露面节点 | **Complete (Negative)** | H1 Rejected |
| M-A1 | 半径尺度 α=0.5 | **Complete (Negative but informative)** | H2 Supported；越出可行区；不作 Mitigation |
| M-A2 / α sweep | 继续扫描 α | **Not started** | 禁止：会变成 parameter sweep |
| **M-C** | Placement Model（A/B/C + M-C1≈B 近似） | **Framework Frozen；B/C 未选** | Builder Held；见 M-C Study |
| M-D | 文档化 acceptance + 受控初始 clearance | Deferred | 须不碰冻结 Contact 参数 |

**单变量顺序（更新）：** M-B → M-A1 → **M-C（Study）** → …  
禁止并行叠加；禁止在机制验证阶段扫 α。

### 8.1 Mitigation Evaluation Principle

> Mitigation options shall be evaluated by their effect on Representation geometric fidelity, while preserving the selected Coverage Strategy and frozen validation criteria.

> Mitigation 仅用于改善 Representation 几何保真度，不改变 Coverage Strategy，不改变冻结验证条件。

**禁止过程中出现：**

* 为通过 B5 调 gap_tol
* 为降低 Reaction 改 ε_R
* 为消除失败重新定义接触 / Activation
* 为找 Pass 而扫描 α

---

## 9. Revalidation Gate（After Mitigation）

仅当对应 Implementation Note 批准、mitigation 实现并文档化后：

1. 重跑 B4（须仍 PASS；不允许用改门槛换 PASS）
2. 重跑 B5 / B6（同一 Layer1/Layer2 定义）
3. 若 ALL PASS → 进入 Architecture Freeze v1.2 Trigger Review
4. 若仍 FAIL → 记录 Strategy B limitation reassessment（另开；不自动回退 Phase 3）

---

## 10. Status & Next Gate

```text
H1 (Filtering hypothesis)              Rejected
H2 (Geometry approximation hypothesis) Supported
M-B                                    Complete (Negative)
M-A1                                   Complete (Negative but informative)
Strategy B                             Accepted
Architecture v1.2                      Pending
Blocking Issue                         Representation Geometry Quality
                                       (Placement definition in progress)
Next Study                             M-C Framework (B/C not frozen; Builder Held)
```

| Item | Status |
|------|--------|
| This Study | **Accepted / Frozen**（状态已更新） |
| M-B Note / Probe | Complete（Negative） |
| M-A Note / M-A1 Probe | Complete（Negative but informative） |
| M-C Study | **Framework Frozen**（Placement A/B/C theory；B/C 未选） |
| M-C Implementation Note | **Framework Frozen；Builder Held** |
| Strategy Selection | **Accepted = B** |
| Coverage Strategy Validation | Complete |
| Geometry Quality Validation | Incomplete |
| v1.2 | **Pending** |

**Next Gate：**

| Gate | Action |
|------|--------|
| **Placement B/C review** | 理论基础继续梳理；不急冻 |
| **Hold Builder** | 不做 Node+δ 主线；不实现未选定 Placement |

---

## 11. Related

| Document | Role |
|----------|------|
| `Round2_Candidate_B_Physical_Validation_Report.md` | Phase 4 B4–B6 evidence（不修改） |
| `Round2_Candidate_B_Builder_Validation_Plan.md` | Phase 4 Plan |
| `Round2_Strategy_Selection_Decision_R1.md` | Strategy = B Accepted |
| `Round2.2_Candidate_B_Geometry_Mitigation_Implementation_Note.md` | M-B Note Frozen |
| `Round2.2_M_B_Revalidation_Report.md` | H1 Rejected |
| `Round2.2_Candidate_B_Geometry_MA_Implementation_Note.md` | M-A Note Frozen |
| `Round2.2_M_A_Revalidation_Report.md` | H2 Supported；α=0.5 越出可行区 |
| `Round2.2_Candidate_B_Geometry_MC_Study.md` | M-C Study Amended: Placement Model |
| `BR2_ObservationSpec.md` §0d | ε_R / N Frozen |
| ADR017–021 | Architecture baseline |

---

**End of Round 2.2 Representation Geometry Mitigation Study（Accepted / Frozen — status updated after M-C Placement Design reframe）**
