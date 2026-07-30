# Round 2.2 — M-A1 Revalidation Report

**Type:** Geometry Approximation Probe Result（单变量）  
**Status:** **Complete — Negative but informative**（结论 Frozen）  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_M_A_Revalidation_Report.md`  
**产物：** `Prototype/Result/BR2_Candidate_B_Mitigation_MA/`

**Research question：**

> Does Boundary Representation geometric approximation scale (α)
> change the current failure mode under frozen Strategy B?

**Frozen Conclusion（正式冻结）：**

```text
H2 (Geometry approximation hypothesis)     Supported
α = 0.5                                    Outside feasible geometric range
M-A1 classification                        Negative but informative
M-A1 as Mitigation                         Not accepted
α sweep / M-A2                             Not started (mechanism done)
Strategy B                                 Accepted (unchanged)
```

> **α=0.5 已证明 Geometry Approximation Scale 会直接控制 Contact Activation，因此 H2 得到支持；但 α=0.5 超出了当前几何可行区间（feasible geometric range），不能作为 Mitigation。**

**禁止误解表述：** “α=0.5 错误”；“Strategy B 存在问题”。

**Framing（Frozen）：**

```text
α = geometric approximation scale of Boundary Representation
α ≠ tuning parameter for contact / BR2 acceptance

α = 0.5
Status: Frozen for First Probe
Purpose: Hypothesis Verification
```

---

## 1. Implementation Summary

| Item | Value |
|------|-------|
| Option | **M-A1 only**（单变量） |
| α | **0.5**（First Probe，非 Optimal） |
| `R0` | `0.5 * SPACING` = 2.5e-3 m |
| `R'` | `α * R0` = **1.25e-3 m** |
| M-B filter | **Kept**（`Y_plate_near=0.045`, k=1） |
| Rep count | 36（unchanged vs M-B） |
| gap_tol / ε_R / N | 未改 |
| ADR / Contact / Activation / plate motion | 未改 |

---

## 2. Step 1 — Builder Regression

| Gate | Status |
|------|--------|
| B1 / G1–G3 | **PASS**（`proto_br2_builder_b_ma`） |
| spheres(Rep) | 36 |
| radius | 1.25e-3（α=0.5 confirmed） |
| Candidate B identity | 保持 |

---

## 3. Step 2 — Geometry Diagnostics

### 3.1 Summary Before / After

| Metric | Before M-A（= M-B） | After M-A1 |
|--------|--------------------|------------|
| Rep count | 36 | 36 |
| Active contact count | **12** | **0** |
| Active contact IDs | `{0,1,2,3,6,8,9,11,445,447,613,615}` | **∅** |
| max_penetration（t=0） | **8.123e-4** | **0** |
| mean_penetration（active） | **5.983e-4** | **0**（无 active） |
| initial reaction | ≈1.077e6 | **0** |
| t=0 clearance（geom） | overlap | ≈4.378e-4 |

```text
Penetration ↓     YES (8.12e-4 → 0)
Active set        12 → 0（identity 完全清空）
Initial Reaction  1.077e6 → 0
```

### 3.2 Active Contact Identity

- Before：12 个 FEM node Rep 与板形成初始穿透接触（IDs 见上）。
- After：全时程 `max_active=0`；`active_contact_identity.csv` 为空。
- 结论：**不是“同一批节点、穿透变小”**，而是 **接触集合被几何尺度直接取消**。

### 3.3 Why no contact under frozen plate motion

```text
ΔR = R0 - R' = 1.25e-3
MB t=0 max overlap ≈ 8.12e-4
→ MA t=0 min clearance ≈ 1.25e-3 - 8.12e-4 ≈ 4.38e-4

Plate ramp (frozen):
  each plate displaces disp_close = PLATE_GAP + 1e-5 = 1.1e-4
  total approach ≈ 2.2e-4  <  4.38e-4 clearance
→ residual gap after ramp ≈ 2.18e-4 > 0
→ mechanical contact never activates
```

证据文件：

- `geometry_before_after.csv`（Before/After per-Rep 字段）
- `geometry_t0_snapshot.csv`
- `geometry_ma_summary.csv`
- `geometry_before_MB_identity.csv`
- `active_contact_identity.csv`（After 为空）

---

## 4. Step 3 — B4 Revalidation

| Criterion | Result |
|-----------|--------|
| active_contact > 0 | **FAIL**（max_active=0） |
| \|Reaction\| > ε_R | **FAIL**（max_reaction=0） |
| duration ≥ N | N/A |
| **B4** | **FAIL** |

> α=0.5 在冻结板运动下 **破坏了接触建立能力**。按 Note：B4 FAIL → **停止**；不改 ε_R/gap_tol 挽回。

---

## 5. Step 4 — B5 / B6 Revalidation

| Gate | Before（M-B） | After（M-A1） |
|------|---------------|---------------|
| B5 Layer1 | FAIL | **FAIL**（converged=0；无有效加载路径） |
| B6 Layer2 | FAIL | **FAIL**（tx_ratio=0；无接触传力） |
| ALL | FAIL | **FAIL** |

---

## 6. Result Classification（Required）

| 结果类型 | 本探针判定 |
|----------|------------|
| Penetration ↓，B5/B6 PASS | — |
| Penetration ↓，B5/B6 改善但未 PASS | — |
| Penetration 基本不变，B5/B6 不变 | — |
| **B4 失败** | **✓ 归入此类** |

**分类标签：** **Negative but informative**（非“错误实验”）。

**含义：**

* 机制上：Geometry Approximation Scale → Contact Activation 链路被验证；
* 工程上：α=0.5 越出可行区，**不能作为 Mitigation**；
* 规程上：回退该尺度改动，保留证据；不进入 v1.2 Trigger Review。

**明确不做：** α 参数扫描（M-A2 / 0.6–0.9）。机制验证已完成；继续扫 α 会变成 parameter sweep。

---

## 7. H2 Conclusion（Frozen）

```text
H2 — Geometry approximation controls contact quality / activation
        Status: Supported
```

| Claim | Evidence |
|-------|----------|
| Scale 足以改变 failure mode | Yes：高穿透接触 → 无接触 |
| α=0.5 落在可行区并可作 Mitigation | **No**：B4 FAIL |
| Strategy B 因此失效 | **No**；Strategy 仍 Accepted |
| 应归因于“调参过验收” | **禁止** |

**机制链（已验证）：**

```text
radius (α)
    ↓
penetration
    ↓
active set
    ↓
contact activation
```

**可引用句：**

> α=0.5 has demonstrated that Geometry Approximation Scale directly
> controls Contact Activation; therefore H2 is Supported. However,
> α=0.5 lies outside the current feasible geometric range and must
> not be used as a Mitigation under the frozen Strategy B configuration.

**机制完成后的新问题（本报告不实施）：**

> 如何在 **保持接触建立** 的同时 **避免高穿透**？

下一候选研究：位置几何（M-C Study），而非继续调整半径。

---

## 8. Status

| Item | Status |
|------|--------|
| M-A1 Implementation | Complete |
| Classification | **Negative but informative** |
| H2 | **Supported** |
| B1 | PASS |
| B4 | FAIL（越出可行区） |
| B5 / B6 | FAIL |
| M-A1 as Mitigation | **Not accepted** |
| α sweep / M-A2 | **Not started** |
| Strategy B | **Accepted**（不变） |
| v1.2 Trigger | **Not Triggered** |
| Blocking Issue | Representation Geometry Quality |

---

## 9. Related

| Document | Role |
|----------|------|
| `Round2.2_Candidate_B_Geometry_MA_Implementation_Note.md` | M-A Note Frozen |
| `Round2.2_M_B_Revalidation_Report.md` | Before baseline / H1 Rejected |
| `Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md` | Round 2.2 Study |
| `Round2.2_Candidate_B_Geometry_MC_Study.md` | Next Study（草稿） |
| `Result/BR2_Candidate_B_Mitigation_MA/` | Raw outputs |

---

**End of M-A1 Revalidation Report（Frozen Conclusion: H2 Supported; α=0.5 outside feasible range）**
