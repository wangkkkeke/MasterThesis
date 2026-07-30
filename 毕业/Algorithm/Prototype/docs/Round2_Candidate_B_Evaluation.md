# Round 2 — Candidate B Requirement Evaluation

**类型：** Engineering Study Note（过程记录）  
**状态：** Complete（Requirement Evaluation；**非** Builder）  
**日期：** 2026-07-28  
**路径：** `Prototype/docs/Round2_Candidate_B_Evaluation.md`

**引用：** `VS-1.4_Representation_Coverage_Study.md` §11；`BR2_ObservationSpec.md` §0d

**纪律：** 回答 *B 是否满足已冻结 Requirement？* **非** *B 好不好？*

```text
Requirement → Evidence → Status → Reason → Ledger
```

**评价原则（Frozen）：** Unknown 优于猜测。有证据 → Pass/Fail；有架构分析无工程证据 → Partial；无证据 → Unknown。

---

## 1. Candidate B 定义

| 字段 | 内容 |
|------|------|
| **ID** | B |
| **Strategy** | FEM exterior faces |
| **Covered Geometry** | Specimen FEM 外露面（Gmsh phys 1/3 等试件外露三角面） |
| **ADR019** | Decision 3 — **Surface facets** for FEM exterior |
| **Builder** | **未实现**（本评价不含 Builder / 代码） |

### Coverage 假设（架构层）

1. Builder 从 Specimen FEM 网格提取外露面（含顶面/底面等与加载板邻近区域）。
2. 外露面编码为 Boundary Representation 面元（与 ADR020 几何槽一致）。
3. Contact 仅读 Representation；不扫 Element 内部数组（ADR019 D4）。
4. 顶面外露面几何应比 Candidate A 的稀疏 FREE 球更接近真实试件外轮廓（**假设**；未工程验证）。

---

## 2. Mandatory Requirements

判据：`BR2_ObservationSpec.md` §0d（ε_R=1×10⁻³ N，N=1）；`gap_tol=0`。

### RQ-M1 — 首次物理接触可建立

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 Candidate B Target Builder / BR2 Elastic 运行记录。VS-1.3 仅覆盖 A 路径（`min_gap≈2.5–2.6 mm`）。 |
| **Status** | **Unknown** |
| **Reason** | 冻结 Verification 须 `reaction_validation.csv` 满足 AND 三项；B 无工程产物。架构上外露面**可能**缩小板–试件几何间隙，但**不得**由假设填 Pass。 |

### RQ-M2 — Contact 仅消费 Representation

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR019 D1/D3/D4；§4.1 C2 架构分析（B=Pass at Criterion 层）。无 B 专用 Contact 路径运行。VS-1.5b 仅验证 A 链。 |
| **Status** | **Partial** |
| **Reason** | Strategy 要求 Builder 写入 Rep、Contact 只读 Rep，与 ADR019 一致；**无** B Representation 接入 Contact 的工程审计。 |

### RQ-M3 — Interaction Result → Assembly

| 字段 | 内容 |
|------|------|
| **Evidence** | §4.1 C3/C4 架构 Pass；VS-1.5b 链仅 A。 |
| **Status** | **Partial** |
| **Reason** | 外露面作为 Boundary 实体可经 Result→Assembly（ADR017/020）；B 无 integration 运行证据。 |

### RQ-M4 — 不侵入 Solver DOF

| 字段 | 内容 |
|------|------|
| **Evidence** | ADR017 职责链；§4.1 架构 Pass。 |
| **Status** | **Partial** |
| **Reason** | Strategy 不赋予 Coverage 写 DOF 职责；无 B Builder 模块边界审计。 |

### RQ-M5 — Representation 可独立产出

| 字段 | 内容 |
|------|------|
| **Evidence** | 无 B Builder；无 `boundary_representation.csv`；G1/G2/G3 未执行。 |
| **Status** | **Unknown** |
| **Reason** | FEM 外露面提取在 ADR019 下可行，但**无**独立产出与门禁工程证据。 |

---

## 3. Quality Attributes（相对比较）

| RQ | Status | vs A | Reason |
|----|--------|------|--------|
| **Q1** Mode I 更新 | **Partial** | Trade-off | 裂纹后需重提取 FEM 外露面；与 A 同为 Partial，协调成本高于 A（单源球） |
| **Q2** 实现复杂度 | **Analysis** | Trade-off（更高） | §3：Medium vs A Low；需面提取与 phys 分组 |
| **Q3** 刷新代价 | **Analysis** | Trade-off（更高） | 拓扑变后全网格外表面重提取，代价高于 A 球集刷新 |
| **Q4** 可观测性 | **Unknown** | — | 无 B Rep CSV / 统计输出 |

---

## 4. Candidate B Summary

| 类别 | 结果 |
|------|------|
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Mandatory Fail** | 无（无工程 Fail 证据） |
| **Eliminated** | **No** |
| **Physical 可证** | **No**（M1 未验证） |
| **Quality** | Q1 Partial；Q2/Q3 Trade-off vs A；Q4 Unknown |

**结论（Requirement Evaluation）：** Candidate B **未证明**满足 RQ-M1；架构上与 ADR019/ADR017–021 **相容**（M2–M4 Partial）。**不得**因架构 Partial 推断 M1 Pass。

**Recommendation：** **None**（单 Candidate 评价不产出 Strategy 结论）。

---

## 5. Ledger 更新建议

| 字段 | 值 |
|------|-----|
| **Candidate** | B |
| **Phase** | Requirement Evaluation Complete |
| **Mandatory** | M1 Unknown；M2–M4 Partial；M5 Unknown |
| **Quality** | Q1 Partial；Q2–Q3 Trade-off vs A；Q4 Unknown |
| **Status** | Completed |
| **Decision** | **Not Proven**（M1 无工程证据；非 Eliminated） |

**下一步：** Candidate C Requirement Evaluation（**非** B Builder）。

---

**End of Round 2 Candidate B Evaluation**
