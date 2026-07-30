# Round 2 Phase 4 — Candidate B Physical Validation Report (B4–B6)

**Type:** Physical Validation Report  
**Status:** Complete  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2_Candidate_B_Physical_Validation_Report.md`  
**产物根目录：** `Prototype/Result/BR2_Candidate_B_Physical/`

**Binary：** `proto_br2_cand_b_physical`（`-DROUND21_CANDIDATE_B_PHYSICAL`）

---

## 1. Stage Context

```text
B1 Representation Builder     ✓ PASS
B2 Rep → Contact              ✓ PASS
B3 Contact → Result → Assembly ✓ PASS
B4–B6 Physical Validation     ← This report
Architecture Freeze v1.2      Pending (not triggered)
```

**Frozen inputs：** Strategy = B；RQ-M1–M5；ε_R=1e-3 N；N=1；gap_tol=0；ADR017–021.

**非目标：** 改 Requirement / Observation；并行 C/D；宣布 v1.2。

---

## 2. Gate Results

| Gate | Content | Status | Evidence |
|------|---------|--------|----------|
| **B4** | RQ-M1 Physical Contact | **PASS** | `curve/reaction_validation_b4.csv`；`physical_gates_b456.csv` |
| **B5** | BR2 Layer 1 Numerical | **FAIL** | `report/report.txt`；`report/BR2_Report.md` |
| **B6** | BR2 Layer 2 Physical | **FAIL** | same |

```text
B4_B5_B6_ALL = FAIL
```

---

## 3. B4 — RQ-M1 Detail

配置：BR2 Elastic；gap_tol=0；ε_R=1×10⁻³ N；N=1。

| Metric | Value |
|--------|-------|
| max_active | 12 |
| max_reaction | ≈1.077×10⁶ N |
| AND (active>0 ∧ \|R\|>ε_R ∧ ≥N) | Satisfied |

**结论：** Candidate B 在冻结物理配置下建立可观测传力接触。**B4 PASS。**

---

## 4. B5 — Layer 1 Detail

运行：converged step≈455000；t≈4.55×10⁻³。

| Observation | Value |
|-------------|-------|
| Layer1 | FAIL |
| residual (final) | 1.0 |
| gap/u | ≈86.4 |
| steps_end | 455000 |

**归因（按 Plan）：** 数值实现 / BR2 工程配置与 **Representation 初始几何质量**（t=0 overlap Quality Concern）相关；**不是** ADR017–021 架构否定。

**禁止处置：** 不改 ε_R / N / gap_tol / Activation；不改 Builder 定义以求通过。

---

## 5. B6 — Layer 2 Detail

| Metric | Value | Note |
|--------|------:|------|
| tx_ratio | 1.000 | PF/FF transmission samples OK |
| pfa_ratio | 1.000 | PF active OK |
| bal_ratio | 0.333 | Below TX_CONT_RATIO_MIN（0.80） |
| Layer2 | FAIL | Reaction balance continuity |

**归因：** Strategy / Physical consistency 局限（接触反应上下板不平衡持续）；与 t=0 overlap / Rep 半径编码相关的 Quality Concern 一致。

**不是：** Architecture v1.1 再证明失败。

---

## 6. Physical Geometry Observation（Non-RQ，延续）

```text
Observation:
Initial overlap at t=0; large initial reaction; late-time plate reaction imbalance.

Category:
Quality / Geometry Generation Concern

Not:
Requirement Failure (RQ-M1 remains PASS)
Architecture Failure (B1–B3 remain PASS)

Impact:
Blocks B5/B6 PASS and v1.2 trigger under frozen gates.
Requires mitigation or acceptance criteria BEFORE re-attempting B5/B6,
without changing RQ / ε_R / N / gap_tol.
```

---

## 7. Decision Path

### Current

```text
B1 ✓  B2 ✓  B3 ✓  B4 ✓
B5 ✗  B6 ✗

→ Architecture Freeze v1.2
        NOT Triggered
```

### Allowed next work（需另开批准）

| Option | Meaning |
|--------|---------|
| A | Representation geometry mitigation（仍为 Strategy B；文档化 acceptance）后重跑 B5–B6 |
| B | Hold Strategy B；记录 Physical Validation incomplete for v1.2 |
| C | 不回退 ADR；不引入 C/D 除非新开 Evidence 阶段 |

**本报告不选定 Option。**

---

## 8. Artifact Checklist

| File | Present |
|------|---------|
| `curve/reaction_validation_b4.csv` | Yes |
| `curve/reaction_validation.csv` | Yes |
| `report/physical_gates_b456.csv` | Yes |
| `report/report.txt` | Yes |
| `report/BR2_Report.md` | Yes |
| `boundary_representation.csv` | Yes |
| `builder_statistics.csv` | Yes |

---

## 9. Explicit Non-Claims

| Claim | Status |
|-------|--------|
| Architecture Freeze v1.2 | **Not triggered** |
| Recommendation = B revoked | **No**（Strategy Selection 仍 Accepted） |
| B1–B3 invalidated | **No** |
| RQ-M1 invalidated | **No**（B4 PASS） |
| Need to change ε_R / N / gap_tol | **Forbidden** |

---

**End of Candidate B Physical Validation Report**
