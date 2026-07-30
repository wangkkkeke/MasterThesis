# Round 2.2 — Candidate B Geometry Mitigation Implementation Note

**Type:** Implementation Note（最小改动规格）  
**Status:** **Accepted / Frozen**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_Candidate_B_Geometry_Mitigation_Implementation_Note.md`

**前置：** `Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md`（Accepted / Frozen）

**阶段定位：**

```text
Architecture v1.1          ✓ Verified Baseline
Strategy B                 ✓ Accepted
Round 2.2 Study            ✓ Frozen

Implementation Note        ✓ Accepted / Frozen
        |
        ↓
Parameter Freeze           ✓ (this document §4)
        |
        ↓
Geometry Mitigation        Ready to Start (code)
        |
        ↓
Builder regression → B4 recheck → B5/B6 Revalidation
        Waiting code

Architecture Freeze v1.2   Pending
```

**本文件批准含义：** 允许按 §3–§4 做 **M-B 最小 Builder 过滤**；在明确发出“进入执行 / 开始改代码”前，**代码仍可不改**。  
**非含义：** 已完成 mitigation；已重跑 B5/B6；已触发 v1.2。

---

## 1. Selected Probe（Single Variable）

```text
Selected option:
    M-B — Plate-neighborhood exterior-node filtering

Not selected (this note):
    M-A, M-C, M-D
```

**Why M-B first：**

| 方案 | 主要改变 | 风险 |
|------|----------|------|
| M-A 缩小半径 | 几何尺度映射 | 可能掩盖真实覆盖问题 |
| **M-B** | 修正 Representation 来源 | 与 RQ-M2/M5 最直接相关 |
| M-C 法向投影 | 改变节点位置 | 引入几何修正假设 |
| M-D clearance | 改变初始构型 | 可能变成接触条件调整 |

```text
Evidence-driven Minimal Intervention

当前失败
 ↓
是否由 Boundary Representation 覆盖范围错误导致
```

**不是：** 先改几何尺度；找最佳 k；保证 B5/B6 PASS。

---

## 2. Frozen Constraints（Inherited）

| Item | Value |
|------|-------|
| Strategy | B |
| RQ-M1–M5 | Frozen |
| ε_R | 1×10⁻³ N |
| N | 1 |
| gap_tol | 0 |
| ADR017–021 | Frozen |
| Activation / Contact law / kn / plate motion | Unchanged |

**Mitigation Evaluation Principle：**

> Mitigation options shall be evaluated by their effect on Representation geometric fidelity, while preserving the selected Coverage Strategy and frozen validation criteria.

> Mitigation 仅用于改善 Representation 几何保真度，不改变 Coverage Strategy，不改变冻结验证条件。

---

## 3. Allowed / Forbidden（Frozen）

### Allowed

```text
Builder:
    FEM surface node selection
    Boundary Representation filtering

Output:
    boundary_representation.csv
    builder_statistics.csv
    geometry_mitigation_mb.csv (diagnostics)
```

### Forbidden

```text
Contact solver modification
Assembly modification
gap_tol modification
ε_R / N modification
plate motion modification
kn modification
Activation modification
```

否则 B5/B6 改善无法证明来自 Representation。

---

## 4. Parameter Freeze（M-B）

| Parameter | Meaning | Frozen Value |
|-----------|---------|--------------|
| `Y_plate_near` | Boundary Representation Coverage region selection criterion（板邻近覆盖区） | `RD - k * SPACING` |
| `k` | 邻近距离层级（层数/距离倍数） | **1** |

### 4.1 Definition rules（not contact tuning）

**`Y_plate_near`：**

```text
不是:
  “为了避免 overlap 设置”

而是:
  Boundary Representation Coverage region selection criterion

即:
  不是调整接触
  而是调整 Representation 输入集合
```

**Keep node `n` iff：**

```text
(1) n is on an exterior face of specimen FEM mesh
AND
(2) |node_y| >= Y_plate_near
AND
(3) node_x in plate corridor [-RD, RD]
```

**`k`：**

```text
第一轮目标不是找到最佳 k，
而是证明 filtering 是否改变 B5/B6 failure mode。

k = smallest value satisfying boundary coverage completeness
→ Frozen first probe: k = 1
```

| Also frozen this probe | Value |
|------------------------|-------|
| Corridor | `[-RD, RD]` |
| Rep radius | `0.5 * SPACING`（**不改**；留给 M-A） |

---

## 5. Change Scope（Code — when implementation starts）

### In Scope

| # | Change |
|---|--------|
| 1 | `boundary_builder_add_candidate_b_fem_exterior`（或等价过滤）：exterior-face 之后施加 §4 板邻近筛选 |
| 2 | 记录过滤前后计数 |
| 3 | 诊断 CSV（§6） |

### Out of Scope

| # | Forbidden |
|---|-----------|
| 1 | 改 gap_tol / ε_R / N / Contact / Activation / kn / plate motion |
| 2 | 同时实现 M-A / M-C / M-D |
| 3 | 改 ADR017–021 |
| 4 | 宣布 v1.2 |

---

## 6. Before / After 对照（Fixed）

| Metric | Before M-B | After M-B |
|--------|------------|-----------|
| Rep sphere count | 记录（Phase 4 / Builder：768） | 记录 |
| FEM_NODE count | 记录（同 Rep sphere） | 记录 |
| t=0 overlap count | 已知（Physical 观测） | 重新统计 |
| initial reaction | 已知（≈1.077e6 @ step0） | 重新统计 |
| B4 | PASS | **必须 PASS** |
| B5 | FAIL | ? |
| B6 | FAIL | ? |

**研究目标：**

```text
Geometry filtering
        ↓
Physical validation response
```

**不是：** 保证 PASS。

---

## 7. Validation Sequence（After code）

```text
Implementation Note Frozen
        ↓
M-B Builder modification
        ↓
Builder regression (B1 / G1–G3)
        ↓
B4 recheck   ← 必须（Representation 已变）
        ↓
B5/B6 rerun
        ↓
v1.2 Trigger Review (only if B4–B6 ALL PASS)
```

**B4 必须重跑：**

```text
Coverage improvement
≠
loss of contact capability
```

建议输出目录：

```text
Result/BR2_Candidate_B_Geometry_MB/
```

---

## 8. Success / Fail Interpretation

| Outcome | Interpretation |
|---------|----------------|
| Overlap↓ 且 B5/B6 改善 | 支持边界筛选 / 几何质量假设 |
| Overlap↓ 但 B5/B6 仍 FAIL | 可进入下一单变量 M-A；不自动否定 Strategy B |
| Overlap 几乎不变 | M-B 不足；记录后考虑下一单变量 |
| B4 变 FAIL | **停止**扩大过滤；不改 ε_R/gap_tol 挽回 |

---

## 9. Status

| Item | Status |
|------|--------|
| This Note | **Accepted / Frozen** |
| Parameters `Y_plate_near`, `k` | **Frozen**（k=1） |
| Code (M-B) | **Complete** |
| M-B Revalidation | **Complete** — B4 PASS；B5/B6 FAIL；overlap unchanged |
| Next single-variable | **M-A Note Draft** — Geometry Approximation Refinement（非仅缩半径） |
| v1.2 | **Not Triggered** |

**Next Gate：**

| Gate | Action |
|------|--------|
| **Enter Implementation** | 按本 Note 改 Builder（M-B only） |
| **Hold** | Note Frozen；仍不改代码 |

---

## 10. Related

| Document | Role |
|----------|------|
| `Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md` | Study Accepted / Frozen |
| `Round2_Candidate_B_Physical_Validation_Report.md` | Before baseline |
| `boundary/boundary_builder.c` | Intended touch point |

---

**End of Geometry Mitigation Implementation Note（Accepted / Frozen — M-B, k=1）**
