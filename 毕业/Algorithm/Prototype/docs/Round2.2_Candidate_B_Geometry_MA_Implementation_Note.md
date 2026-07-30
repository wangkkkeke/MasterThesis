# Round 2.2 — Candidate B Geometry Approximation Refinement (M-A) Implementation Note

**Type:** Implementation Note（单变量探针规格）  
**Status:** **Accepted / Frozen**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_Candidate_B_Geometry_MA_Implementation_Note.md`

**前置：**
- Study：`Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md`（Accepted / Frozen）
- M-B 结果：`Round2.2_M_B_Revalidation_Report.md`（H1 基本否定）

**阶段定位：**

```text
Round 2.2
M-B ✓  →  H1 excluded
      │
      ▼
M-A Implementation Note
        ✓ Accepted / Frozen
      │
      ▼
M-A1 Implementation
        Allowed
      │
      ▼
B4 → B5/B6 → v1.2 Review
```

---

## 1. Research Framing（Not “Reduce Radius”）

```text
Selected probe family:
    M-A — Geometry Approximation Refinement

First probe:
    M-A1 — radius scale α

Not framed as:
    Reduce Radius / find optimal α
```

**真正问题：**

```text
不是:  "有哪些 Rep"     （M-B 已处理；active set 不变）
而是:  "这些 Rep 长什么样"
```

> Representation 对真实外边界的近似过粗。

| Sub-option | Mechanism | This probe |
|------------|-----------|------------|
| **M-A1** radius scale | `R' = α * R0` | **Selected** |
| M-A2 surface projection | 节点投影到外表面 | Deferred |
| M-A3 clearance offset | 沿外法向偏移中心 | Deferred |
| M-A4 surface fitting | 拟合局部表面 | Deferred |

**单变量：** 仅 **M-A1**；禁止与 M-C/M-D 并行。

---

## 2. Why M-A Now（Evidence from M-B）

```text
Evidence:

Coverage filtering alone
does not affect the active contact set.
```

| Observation | Value |
|-------------|------:|
| Rep count | 768 → 36 |
| Active contact | 12 → 12 |
| t=0 Reaction | unchanged |
| B5/B6 | still FAIL |

→ **H1 否定；H2 聚焦板附近 Rep 几何近似。**

---

## 3. Frozen Constraints（Inherited）

| Item | Value |
|------|-------|
| Strategy | B |
| M-B filter | **Keep**（`Y_plate_near=RD-k*SPACING`, k=1） |
| RQ-M1–M5 / ε_R / N / gap_tol | Frozen |
| ADR017–021 / Contact / Activation / kn / plate motion | Frozen |

**Mitigation Evaluation Principle：** 仅改善 Representation 几何保真度；不改 Strategy；不改冻结验证条件。

---

## 4. α Definition & Freeze（Tightened）

### 4.1 Definition（Frozen）

```text
α represents the geometric approximation scale of the
Boundary Representation.
It is not a tuning parameter for contact convergence.
```

> α 表示 Boundary Representation 的几何近似尺度，不作为接触收敛或 BR2 验收的调参参数。

**禁止归因：** “把半径调小了所以过了验收”。  
**允许归因：** 几何近似质量变化改变了 penetration / failure mode。

### 4.2 First-Probe Freeze（Frozen）

| Parameter | Value | Status |
|-----------|-------|--------|
| `R0` | `0.5 * SPACING` | Frozen baseline |
| `α` | **0.5** | **Frozen for First Probe** |
| `R'` | `α * R0` = `0.25 * SPACING` | Derived |
| Purpose | **Hypothesis Verification** | Not optimization |

```text
α = 0.5
Status: Frozen for First Probe
Purpose: Hypothesis Verification
```

**不是：**

```text
Optimal α = 0.5
```

**研究目标：**

```text
Geometry Approximation
        ↓
Failure mode 是否改变？
```

**不是：**

```text
寻找最佳 α
```

---

## 5. Allowed / Forbidden

### Allowed

```text
Builder:
    Geometry approximation of FEM_NODE Rep entities
    (M-A1: radius scale α=0.5; keep M-B filter)

Output:
    boundary_representation.csv
    builder_statistics.csv
    geometry_before_after_ma.csv
    penetration + active-contact-identity diagnostics
```

### Forbidden

```text
Contact solver / Assembly / gap_tol / ε_R / N
plate motion / kn / Activation
Removing M-B filter
Combining M-A + M-C
“为了通过 B5/B6” 的门槛补丁
Searching α for best Layer1/2 score
```

---

## 6. Required Observables

### 6.1 Penetration

| Metric | Purpose |
|--------|---------|
| `max_penetration` | 峰值穿透 |
| `mean_penetration`（active only） | 平均穿透 |
| `penetration_histogram`（可选） | 分布 |
| `overlap_count` / active count | 继续保留 |
| `initial_reaction` | 继续保留 |

### 6.2 Active Contact Identity（新增，Frozen）

| Metric | Purpose |
|--------|---------|
| Active contact count | 数量是否变化 |
| Active contact IDs | **是否同一批节点** |
| ID set Jaccard / unchanged flag | 集合稳定性 |

**关键问题：**

* 数量没变，但是否还是同一批接触节点？
* 若集合变化而 B5/B6 仍失败 → 问题进一步收敛到局部几何近似质量。

---

## 7. Before / After Table（Fixed）

| Metric | Before M-A（= M-B baseline） | After M-A1 |
|--------|------------------------------|------------|
| Rep count | 36 | 记录 |
| Active contact count | 12 | 记录 |
| Active contact IDs | 记录 | 记录 |
| max_penetration | 记录 | 记录 |
| mean_penetration | 记录 | 记录 |
| initial reaction | ≈1.077e6 | 记录 |
| B4 | PASS | **必须 PASS** |
| B5 | FAIL | ? |
| B6 | FAIL | ? |

---

## 8. Validation Sequence

```text
M-A Note Frozen (α=0.5 First Probe)
        ↓
M-A1 Builder change
        ↓
Builder Regression (B1)
        ↓
B4 Revalidation
        ↓
B5/B6 Revalidation
        ↓
v1.2 Trigger Review (only if ALL PASS)
```

输出目录：

```text
Result/BR2_Candidate_B_Mitigation_MA/
```

---

## 9. Interpretation Rules

| Outcome | Meaning |
|---------|---------|
| penetration↓ 且 Reaction↓，B5/B6 改善 | 支持 H2（几何近似） |
| penetration↓ / ID 变化，B5/B6 仍 FAIL | 可能需 M-A2/M-A3；不否定 Strategy B |
| penetration 与 ID 几乎不变 | α=0.5 不足主导；记录后下一单变量 |
| B4 FAIL | **停止**；不改 ε_R/gap_tol 挽回 |

---

## 10. Status

| Item | Status |
|------|--------|
| This Note | **Accepted / Frozen** |
| α | **0.5 — Frozen for First Probe** |
| Active contact identity metrics | **Required** |
| Code | Allowed after this freeze |

---

## 11. Related

| Document | Role |
|----------|------|
| `Round2.2_M_B_Revalidation_Report.md` | H1 exclusion |
| `Round2.2_Candidate_B_Geometry_Mitigation_Implementation_Note.md` | M-B Frozen |
| `Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md` | Study Frozen |

---

**End of M-A Implementation Note（Accepted / Frozen — M-A1, α=0.5 First Probe）**
