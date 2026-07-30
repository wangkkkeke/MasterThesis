# Round 2.2 — M-B Revalidation Report

**Type:** Geometry Mitigation Probe Result  
**Status:** Complete  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_M_B_Revalidation_Report.md`  
**产物：** `Prototype/Result/BR2_Candidate_B_Mitigation_MB/`

**Research question（OPEN）：**

> Boundary Representation Filtering can recover physical validation?

---

## 1. Implementation Summary

| Item | Value |
|------|-------|
| Option | **M-B** only（单变量） |
| `Y_plate_near` | `RD - k*SPACING` = 0.045 m |
| `k` | **1**（Frozen） |
| Rep radius | `0.5*SPACING`（未改） |
| gap_tol / ε_R / N | 未改 |
| ADR / Contact / Activation | 未改 |

---

## 2. Step 1 — Builder Regression

| Gate | Status |
|------|--------|
| B1 / G1–G3 | **PASS**（`proto_br2_builder_b`） |
| coverage_strategy | `Candidate_B_FEM_exterior_MB` |
| Candidate B identity | 保持 |

---

## 3. Step 2 — Geometry Before / After

| Metric | Before M-B | After M-B |
|--------|------------|-----------|
| Rep sphere count | 768 | **36** |
| FEM_NODE count | 768 | **36** |
| t=0 overlap active (max) | 12 | **12** |
| initial / max reaction | ≈1.077e6 | **≈1.077e6** |
| B4 | PASS | **PASS** |
| B5 | FAIL | **FAIL** |
| B6 | FAIL | **FAIL** |

```text
overlap ↓     NO (unchanged for active set)
initial R ↓   NO (unchanged)
Rep count ↓   YES (768 → 36)
```

**解读：** 过滤去掉了大量非板邻近节点，但**与板接触的高穿透节点集合基本仍在**，故 t=0 overlap / 初始 Reaction 未改善。

---

## 4. Step 3 — B4 Revalidation

| Criterion | Result |
|-----------|--------|
| active_contact > 0 | PASS |
| \|Reaction\| > ε_R | PASS |
| duration ≥ N | PASS |
| **B4** | **PASS** |

> 几何过滤没有破坏物理接触建立能力。

---

## 5. Step 4 — B5 / B6 Revalidation

| Gate | Before | After |
|------|--------|-------|
| B5 Layer1 | FAIL | **FAIL**（converged=0；residual=1；gap/u≈88） |
| B6 Layer2 | FAIL | **FAIL**（bal_ratio=0.000；tx/pfa=1.000） |
| ALL | FAIL | **FAIL** |

```text
Before: B5 FAIL, B6 FAIL
After:  B5 FAIL, B6 FAIL
```

v1.2：**Not Triggered**。

---

## 6. Interpretation（per Implementation Note §8）

| Outcome class | Matches? |
|---------------|----------|
| Overlap↓ 且 B5/B6 改善 | No |
| Overlap↓ 但 B5/B6 仍 FAIL | No（overlap 未降） |
| **Overlap 几乎不变** | **Yes** |
| B4 变 FAIL | No |

**结论：**

> M-B（k=1）不足以改变 B5/B6 failure mode。  
> 问题更可能来自**板邻近节点的球半径/位置几何近似**（M-A / M-C 候选），而非“整盘含过多内部节点”这一单一因素。

**Evidence（可引用）：**

```text
Coverage filtering alone
does not affect the active contact set.
```

> **仅改变 Coverage Filtering，不足以改变 Active Contact 集合。**

**Hypothesis update：**

| Hypothesis | Status |
|------------|--------|
| **H1** 大量内部 Rep → t=0 overlap → B5/B6 FAIL | **基本否定**（768→36；active 仍=12） |
| **H2** 板附近 Rep 自身几何 → t=0 overlap → B5/B6 FAIL | **仍成立 / 下一探针目标** |

**不自动否定 Strategy B。**  
**不回退 Phase 3 Recommendation。**  
**不改 ε_R / N / gap_tol。**

---

## 7. Recommended Next（Not executed here）

按单变量顺序：

```text
Round 2.2
M-B ✓
      │
      ├── H1 基本排除
      │
      ▼
M-A（Geometry Approximation Refinement）
      │
      ▼
B4 → B5/B6
```

**下一文档：** `Round2.2_Candidate_B_Geometry_MA_Implementation_Note.md`（Draft）  
**禁止：** M-A + M-C 同时改。

---

## 8. Artifacts

| File | Present |
|------|---------|
| `boundary_representation.csv` | Yes |
| `builder_statistics.csv` | Yes |
| `geometry_before_after.csv` | Yes |
| `curve/reaction_validation_b4.csv` | Yes |
| `curve/contact_validation_b4.csv` | Yes |
| `curve/reaction_validation.csv` | Yes |
| `report/physical_gates_b456.csv` | Yes |
| `report/report.txt` | Yes |

---

**End of M-B Revalidation Report**
