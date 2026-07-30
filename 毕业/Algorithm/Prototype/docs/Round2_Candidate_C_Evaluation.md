# Round 2 — Candidate C Requirement Evaluation

**类型：** Engineering Study Note（过程记录）  
**状态：** Complete（Requirement Evaluation；**非** Builder）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Round2_Candidate_C_Evaluation.md`

**引用：** `VS-1.4_Representation_Coverage_Study.md` §11；`BR2_ObservationSpec.md` §0d；`Round2_Candidate_B_Evaluation.md`

**纪律：** 回答 *C 是否满足已冻结 Requirement？* **非** *C 好不好？*；**非** Hybrid Builder 实现。

```text
Requirement → Evidence → Status → Reason → Ledger
```

**评价原则（Frozen）：** Unknown 优于猜测。有证据 → Pass/Fail；有架构分析无工程证据 → Partial；无证据 → Unknown。

**禁止：** 将「覆盖范围更广」等价为 RQ-M1 Pass。

---

## 1. Candidate C 定义

| 字段 | 内容 |
|------|------|
| **ID** | C |
| **Strategy** | DEM + FEM mixed Coverage |
| **Covered Geometry** | 试样 DEM 外露球（或等价）**与** FEM 外露面组合 |
| **ADR019** | Decision 3 — 多种 Representation 实现汇入统一 Boundary Representation 视图 |
| **Builder** | **未实现**（本评价不含 Hybrid Builder / 代码） |

### Coverage 假设（架构层）

1. Builder 在同一 Boundary Representation 中汇入 DEM 外露几何与 FEM 外露面。
2. Contact **不知道** FEM/DEM 来源；仅消费统一 Representation 视图（ADR019 D3/D4）。
3. 混合覆盖在几何上可能比 A 或 B 更接近板–试件接触区（**假设**；未工程验证）。
4. **不得**因假设 (3) 将 M1 标为 Pass。

### 非研究对象（本评价边界）

* Hybrid Builder 实现；Sphere/Face 混合生成算法  
* Contact 修改；Activation / kn / gap_tol 调整  
* BR2 参数调优  

---

## 2. Mandatory Requirements

判据：`BR2_ObservationSpec.md` §0d（ε_R=1×10⁻³ N，N=1）；`gap_tol=0`。

### RQ-M1 — 首次物理接触可建立

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 Candidate C mixed Coverage Builder；无 BR2 Elastic `reaction_validation.csv`。 |
| **Status** | **Unknown** |
| **Reason** | Verification 要求 active>0、\|Reaction\|>ε_R、持续 ≥N 步。覆盖更广 **≠** 物理传力已建立。无工程产物 → Unknown（Not Proven）。 |

### RQ-M2 — Contact 仅消费 Representation

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR019 D3/D4：Contact 依赖统一接口，非后端类型。§4.1 C2 架构 Pass。无 C 混合 Rep 工程审计。 |
| **Status** | **Partial** |
| **Reason** | 架构要求：DEM+FEM 须在 Builder 阶段汇入**同一** Representation；Contact 不得回退扫 Mesh/Sphere，亦不得 `if (DEM) / if (FEM)` 双热路径。策略可相容，但混合实现存在回退扫描风险；**无**工程审计 → Partial（非 Pass）。 |

### RQ-M3 — Interaction Result → Assembly

| 字段 | 内容 |
|------|------|
| **Evidence** | §4.1 C3/C4 架构 Pass；VS-1.5b 仅 A。 |
| **Status** | **Partial** |
| **Reason** | 合法链：`DEM/FEM → 统一 Rep → Contact → Result → Assembly`。若出现双特殊路径绕过 Result，则违 M3。当前无 C 运行证据；架构上可保持单 Result 汇入口 → Partial。 |

### RQ-M4 — 不侵入 Solver DOF

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR017；§4.1 架构 Pass。 |
| **Status** | **Partial** |
| **Reason** | 混合 Coverage 不赋予 Contact/Builder 写 DOF 职责；无 C 模块边界审计。 |

### RQ-M5 — Representation 可独立产出

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 C Builder；无 `boundary_representation.csv`；G1/G2/G3 未执行。 |
| **Status** | **Unknown** |
| **Reason** | 混合产出在 ADR019 下概念可行，但无独立产出与门禁证据。 |

---

## 3. Quality Attributes（相对比较）

| RQ | Status | vs A / B | Reason |
|----|--------|----------|--------|
| **Q1** Mode I 更新 | **Partial** | Trade-off（更复杂） | 裂纹后 DEM 自由面与 FEM 裂纹邻域均需刷新；更新触发/数据源/多区域同步未文档化工程规则；仅架构分析 |
| **Q2** 实现复杂度 | **Analysis** | Trade-off（最高于 A/B） | §3：High；双几何来源 + 汇合规则 |
| **Q3** 刷新代价 | **Analysis** | Trade-off（更高） | 双侧重提取与协调成本高于 A/B |
| **Q4** 可观测性 | **Unknown** | — | 无 C Rep CSV；混合覆盖缺口诊断未定义 |

---

## 4. Candidate C Summary

| 类别 | 结果 |
|------|------|
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Mandatory Fail** | 无 |
| **Eliminated** | **No** |
| **Physical 可证** | **No**（M1 未验证；覆盖广度 ≠ M1 Pass） |
| **Quality** | Q1 Partial（多源同步）；Q2/Q3 Trade-off vs A/B；Q4 Unknown |

**结论：** Candidate C **未证明**满足 RQ-M1。架构上可与 ADR019 统一 Representation 相容（M2–M4 Partial），但混合路径对 M2（Contact 回退扫描）与 Q1（双侧更新）风险高于 B。

**Recommendation：** **None**（单 Candidate 评价不产出 Strategy 结论）。

---

## 5. Ledger 更新建议

| 字段 | 值 |
|------|-----|
| **Candidate** | C |
| **Phase** | Requirement Evaluation Complete |
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Quality** | Q1 Partial；Q2–Q3 Trade-off vs A/B；Q4 Unknown |
| **Status** | Completed |
| **Decision** | **Not Proven**（Pending Evidence；非 Eliminated） |

**下一步：** Candidate D Requirement Evaluation（**非** C Builder；**非** Strategy Decision）。

---

**End of Round 2 Candidate C Evaluation**
