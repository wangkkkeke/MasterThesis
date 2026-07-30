# Round 2 — Candidate D Requirement Evaluation

**类型：** Engineering Study Note（过程记录）  
**状态：** Complete（Requirement Evaluation；**非** Builder）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Round2_Candidate_D_Evaluation.md`

**引用：** `VS-1.4_Representation_Coverage_Study.md` §11；`BR2_ObservationSpec.md` §0d；`Round2_Candidate_B_Evaluation.md`；`Round2_Candidate_C_Evaluation.md`

**纪律：** 回答 *D 是否满足已冻结 Requirement？* **非** *D 是否是最终方案？*

```text
Requirement → Evidence → Status → Reason → Ledger
```

**评价原则（Frozen）：** Unknown 优于猜测。有证据 → Pass/Fail；有架构分析无工程证据 → Partial；无证据 → Unknown。

**禁止：** Independent Surface → 覆盖完整 → 必然接触。解耦 **≠** M1 Pass。

---

## 1. Candidate D 定义

| 字段 | 内容 |
|------|------|
| **ID** | D |
| **Strategy** | Independent geometric surface |
| **Covered Geometry** | 与 Particle/Element 解耦的解析或离散外表面 |
| **ADR019** | Decision 3 — Analytic patch / 独立离散面；Contact 依赖统一接口，非后端类型 |
| **Builder** | **未实现**（本评价不含 Independent Surface Builder / 数据结构） |

### Coverage 假设（架构层）

1. 外表面由独立几何层描述，不绑定 Particle/Element 生命周期。
2. 几何写入统一 Boundary Representation；Contact 仅读 Representation。
3. 解耦可降低 Coverage 与求解对象耦合（**架构假设**；未工程验证）。
4. **不得**因假设 (3) 将 M1 标为 Pass。

### 非研究对象（本评价边界）

* Independent Surface Builder 实现；Surface 数据结构细节  
* Contact 优化；BR2 参数 / Activation / kn / gap_tol  

---

## 2. Mandatory Requirements

判据：`BR2_ObservationSpec.md` §0d（ε_R=1×10⁻³ N，N=1）；`gap_tol=0`。

### RQ-M1 — 首次物理接触可建立

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 Independent Surface Builder；无 BR2 Elastic `reaction_validation.csv`。 |
| **Status** | **Unknown** |
| **Reason** | Verification 要求 active>0、\|Reaction\|>ε_R、持续 ≥N 步。几何解耦可改善 Coverage 表达，**不能**直接证明物理传力成立。无工程产物 → Unknown（Not Proven）。 |

### RQ-M2 — Contact 仅消费 Representation

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR019 D3/D4：Contact 依赖统一 Representation 视图。§4.1 C2 架构 Pass。无 D 工程审计。 |
| **Status** | **Partial** |
| **Reason** | 合法路径：`Independent Surface → Boundary Representation → Contact`。若 Contact 需特殊读取接口绕过统一 Rep，则违 M2。策略概念最接近「几何在 Representation」分离，但**无**工程审计 → Partial（非 Pass）。评价标准是 Contact 是否只依赖统一 Representation，**而非** Surface 如何生成。 |

### RQ-M3 — Interaction Result → Assembly

| 字段 | 内容 |
|------|------|
| **Evidence** | §4.1 C3/C4 架构 Pass；VS-1.5b 仅 A。 |
| **Status** | **Partial** |
| **Reason** | 合法链：`Rep → Contact → Result → Assembly → Solver`。若出现 `Surface → 直接力 → Solver` 绕过 Result，则违 M3 / Verified Baseline。架构上可保持单 Result 汇入口；无 D 运行证据 → Partial。 |

### RQ-M4 — 不侵入 Solver DOF

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR017；Verified Baseline；§4.1 架构 Pass。 |
| **Status** | **Partial** |
| **Reason** | 独立表面 Strategy 不赋予 Coverage 写 DOF 职责；若引入直接力路径则违 M4。无 D 模块边界审计 → Partial。 |

### RQ-M5 — Representation 可独立产出

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 D Builder；无 `boundary_representation.csv`；G1/G2/G3 未执行。 |
| **Status** | **Unknown** |
| **Reason** | 独立几何层在 ADR019 下概念可行，但无独立产出与门禁证据。 |

---

## 3. Quality Attributes（相对比较）

| RQ | Status | vs A/B/C | Reason |
|----|--------|----------|--------|
| **Q1** Mode I 更新 | **Partial** | Better（概念）/ Trade-off（责任） | 自由面更新可不依赖 Particle/Element 生命周期，概念清晰；拓扑更新责任转移到 Representation 层，规则未工程化 |
| **Q2** 实现复杂度 | **Analysis** | Trade-off（Highest） | §3：Highest；额外几何层维护 |
| **Q3** 刷新代价 | **Analysis** | Trade-off | 刷新范围可局部化（概念优势），但需维护独立几何层；无 profiling |
| **Q4** 可观测性 | **Unknown** | — | 无 D Rep CSV；独立表面诊断字段未定义 |

---

## 4. Candidate D Summary

| 类别 | 结果 |
|------|------|
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Mandatory Fail** | 无 |
| **Eliminated** | **No** |
| **Physical 可证** | **No**（解耦 ≠ M1 Pass） |
| **Quality** | Q1 Partial（概念 Better + 责任 Trade-off）；Q2 Highest；Q3 Trade-off；Q4 Unknown |

**结论：** Candidate D **未证明**满足 RQ-M1。架构上最接近 Representation 与求解对象解耦（M2–M4 Partial），但无工程证据；实现/维护成本最高（Q2）。

**Recommendation：** **None**（单 Candidate 评价不产出 Strategy 结论）。

---

## 5. Phase 2 横向观察（非 Strategy Decision）

| 观察 | 内容 |
|------|------|
| **No Candidate has Mandatory Proof** | A：M1 Fail（工程）；B/C/D：M1 Unknown（无工程） |
| **No Candidate Proven ≠ No Candidate Feasible** | B/C/D 均未 Eliminated；架构 Partial 不构成 Fail |
| **Strategy Decision** | **未进入**；待 Phase 3 Review |

---

## 6. Ledger 更新建议

| 字段 | 值 |
|------|-----|
| **Candidate** | D |
| **Phase** | Requirement Evaluation Complete |
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Quality** | Q1 Partial；Q2 Highest Trade-off；Q3 Trade-off；Q4 Unknown |
| **Status** | Completed |
| **Decision** | **Not Proven** |

**下一步：** Phase 2 Candidate Evaluation **Complete** → Phase 3 Strategy Decision Review（输入：§11.6 矩阵 + Quality Trade-off + Evidence Level；输出可为 Recommendation: None）。

---

**End of Round 2 Candidate D Evaluation**
