# Prototype ADR Index

**路径：** `Prototype/docs/ADR_INDEX.md`  
**更新日期：** 2026-08-06

---

## Prototype 分层栈（加载架构对齐）

```
Geometry (Gmsh)
        │
        ▼
Continuous Domain (ADR010)
        │
        ▼
Sphere Generation
        │
        ▼
Identity (ADR011)
        │
        ▼
Interaction (ADR012)
        │
        ▼
Solver (ADR005)
        │
        ▼
Default Loading (ADR015)  ← Architecture：怎么加载（选 Plate）
        │
        ▼
Loading Stack (ADR016)    ← Prototype loading baseline v1.0 Frozen（BR2 + reusable）
        │
        ▼
Contact Validation (ADR014)  ← Validation：BR1.5 证据
        │
        ▼
Interaction (ADR017 Proposed) → ADR018 → ADR019 → ADR020 → ADR021
```

**Architecture Freeze State（2026-07-28）：**

| Layer | ADRs / Artifact | Status |
|-------|-----------------|--------|
| Data | ADR010–012, `proto_soa.h` | **Frozen** |
| Loading | ADR015, ADR016 | **Frozen** |
| Interaction | ADR017–021 | **Proposed** |
| Legacy | `contact_plate.c`, … | Regression only; no extension |

### Architecture Freeze v1.1 — **Complete**（收尾节点 2026-07-28）

**Tag:** `Architecture Freeze v1.1`  
**Status:** **Complete** — Design Frozen + Engineering Evidence Chain Closed

#### 已冻结（Design）

| Item | 内容 |
|------|------|
| **ADR017–ADR021** | Architecture v1.1 原则；职责 / SoA / Boundary Rep / Result / Assembly |
| **VS-1.4** | Criterion 冻结；Candidate A–D 冻结；Recommendation: **None** |

#### 已验证（Engineering Evidence）

| 阶段 | 结论 | 状态 |
|------|------|------|
| VS-1.3 | Geometry Closure | **PASS** |
| VS-1.5a | Candidate A Builder | **PASS** |
| VS-1.5b | Architecture Integration | **PASS** |
| VS-1.6 | Candidate A Physical Validation | **FAIL（R2）** — 有效工程证据，非架构缺陷 |

**VS-1.6 说明：** 在 Architecture v1.1 不变、BR2 物理配置（`gap_tol=0`）不变条件下，**Candidate A Coverage 不足以建立物理接触链**（`min_gap≈2.52–2.60 mm`）。此为 Coverage Study 实验结果，非待修 Bug。

#### 验证层次（三层）

| 层次 | 状态 | 开放项 |
|------|------|--------|
| **Architecture**（ADR017–021） | Closed | 无 |
| **Integration**（VS-1.5a / VS-1.5b） | Closed | 无 |
| **Physical**（BR2） | Coverage Strategy Open | 有 |

> **架构已不是当前变量。** `reaction=0` / `active=0` 在 BR2 物理配置下应**先检查 Coverage**，而非回头修改 Contact / Result / Assembly / ADR017。

#### Verified Baseline Principle（冻结引用）

> **From this milestone onward, Architecture Freeze v1.1 shall be treated as a verified baseline. Subsequent investigations shall first assume the architecture correct unless new evidence explicitly contradicts the existing integration validation (VS-1.5b).**

> **任何新的失败，默认先解释为 Coverage Strategy 的问题；只有当新证据直接否定 VS-1.5b 的 Integration Validation 时，才重新讨论架构。**

> **Scope（Round 2 延伸）：** This principle applies to **Architecture**, **Requirement Framework**, and **Observation Specification**. Subsequent Candidate Evaluation and Builder Validation shall be conducted on top of the verified baseline and shall **not** reinterpret previously verified conclusions without new evidence.
>
> **适用范围：** 本原则适用于架构、Requirement Framework 与 Observation Specification。后续 Candidate Evaluation 与 Builder Validation 须建立在已验证基线之上，**不得**在无新证据时重新解释已验证结论。

#### Round 2 研究纪律（冻结）

每一轮 Coverage 研究遵循同一流程，**禁止**实现驱动（想到 Builder → 写代码 → 跑 BR2 → 事后解释）：

```text
Requirement  →  Evidence  →  Strategy  →  Implementation
```

**研究对象已改变：** VS-1.x 回答的是 *Architecture 是否正确？*（已关闭）。Round 2 回答的是 *在设计成立的前提下，应采用什么 Representation 覆盖策略？*

#### 唯一 Open

> Which Coverage Strategy can satisfy the BR2 physical contact requirement under frozen Architecture v1.1?

**不在讨论范围：** ADR017–021、Activation（VS-1.3）、Result/Assembly（VS-1.5b）、Candidate A（已评估）。

**下一轮对象：** Candidate **B / C / D** — 见 **Coverage Strategy Study Round 2**（先 Requirement Analysis，再 Candidate Evaluation；**非**立即 B/C/D Builder）。

#### 下一阶段路线（Round 2 起）

```text
Architecture Freeze v1.1
        ↓
Phase 1  Requirement Freeze          (§11.4/§11.5)
        ↓
Phase 2  Candidate Evaluation        (§11.6; B/C/D)
        ↓
Phase 3  Strategy Decision
        ↓
Phase 4  Builder Validation
        ↓
Architecture Freeze v1.2
```

* **Coverage Strategy Round 2**（Study）：Strategy Decision **Accepted — Candidate B Selected**（`Round2_Strategy_Selection_Decision_R1.md`）
* **Round 2 Phase 4**（Study）：**B1–B4 PASS**；**B5–B6 FAIL**；报告 `Round2_Candidate_B_Physical_Validation_Report.md`；**v1.2 Not Triggered**
* **Round 2.2**（Study）：M-B Complete — H1 否定（Coverage filtering 不改变 active set）；M-A Note **Draft**（Geometry Approximation Refinement）— `Round2.2_Candidate_B_Geometry_MA_Implementation_Note.md`；代码未开；v1.2 Not Triggered
* **Round 2.1**（Study）：Probe Complete — B Evidence Proven
* **禁止：** 并行 C/D Builder；改 RQ / ε_R / N；未 BR2 Physical PASS 即触发 v1.2；Plan 未批准即大规模改代码

#### Architecture v1.2 启动条件（Pending）

```text
Prerequisite (met):
  ✓ Architecture v1.1 Frozen
  ✓ Integration PASS (VS-1.5b)
  ✓ Candidate A evaluated (VS-1.6)

Trigger (partially met):
  ✓ Coverage Strategy selected (Candidate B)
        ↓
  Builder implementation          ← Ready to Start
        ↓
  BR2 Physical PASS (Reaction / Layer1–2)
```

后续工程标注：**Based on Architecture Freeze v1.1**。

**更新 2026-07-28：** v1.1 收尾；VS-1.6 证据归档；Open → Coverage Strategy Round 2（B/C/D）。

BR1.5：Phase 1→3 **PASS**；ADR014 **Accepted (Frozen)**。  
加载规范：ADR015 **Accepted (Frozen)** — 默认 **Rigid Plate Contact**；Wall = **Reference Only**。  
实现栈：ADR016 **BR2 Elastic Loading Architecture v1.0 (Frozen)** — 不再优化加载接口；下一刀观测（Probe / Stress / Fracture）。

---

## Prototype v0.2 — Architecture Freeze

**冻结点：** `FREEZE_v0.2_ARCHITECTURE.md`（2026-07-23）

```
Architecture Freeze v0.2
Generator = Global | Identity Frozen | Interaction Frozen | Solver = ADR005
Verified: ADR010 + ADR011 + ADR012
No further architecture modification before BR verification.
```

BR 恢复：**Single Variable** — 仅 Strip→Global；Identity/Bond/SYNC/Wall/dt/packing/kn 冻结。  
**Gate G0：PASS**（`GATE_G0_GeneratorRegression.md`）— 进入 BR1 前几何回归已过。  
L-001：Deferred。

---

## Prototype v0.1 Architecture Baseline

**冻结日期：** 2026-07-23

下列 ADR 构成 Prototype **v0.1 架构基线**（已被 **v0.2 Freeze** 吸收为已验证闭环）。后续 BR 验证、算法实现与 **ADR013 Identity Evolution** 均应在此分层之上演进，**不得再推翻**本基线的职责划分（Continuous Domain / Identity / Interaction Policy / Solver）。

| 基线层 | ADR | 状态 |
|--------|-----|------|
| Continuous Domain | ADR010 | **Accepted — migration PASS (L-001)** |
| Identity Initialization | ADR011 | **Accepted — conformance PASS（classify 零改动）** |
| Interaction Policy | ADR012 | **Accepted — conformance PASS（Bond/Solver/SYNC 零改动）** |
| Solver Workflow | ADR005 | Accepted |
| Identity Evolution | ADR013 | Reserved（未来） |
| Contact Loading Validation（BR1.5） | ADR014 | **Accepted (Frozen)** |
| **Default Loading Architecture** | **ADR015** | **Accepted (Frozen)** |
| **Prototype Loading Architecture（BR2 baseline）** | **ADR016** | **Accepted (Frozen) — v1.0** |
| **Interaction Architecture（Result-Based Coupling）** | **ADR017** | **Proposed — v1.0 (Review PASS)** |
| **SoA Compliance Rule** | **ADR018** | **Proposed — v1.0 (Review PASS)** |
| **Boundary Representation Design** | **ADR019** | **Proposed — v1.0 (Review PASS)** |
| **Interaction Result Data Design** | **ADR020** | **Proposed — v1.0 (Review PASS)** |
| **Interaction Assembly Design** | **ADR021** | **Proposed — v1.0** |

**说明：** Accepted = 架构冻结。具体代码迁移仍须单独下令，不因 Accepted 自动开工。  
**ADR017–021** 原则层闭环（ADR017–020 Review PASS）；**Target BR2 Vertical Slice** 为首个工程验证分支（见 `Target_BR2_Vertical_Slice_Design.md`）。晋升 Accepted 前需 VS-2 Gate PASS。

---

## Global Generator Baseline Tag（ADR010 迁移后）

```
Architecture Baseline
ADR010 PASS
ADR011 PASS (conformance; classify unchanged)
ADR012 PASS (conformance; Bond/Solver/SYNC unchanged)
Generator = Global   [FROZEN for all BR]
Identity = Legacy Host Search [FROZEN]
Interaction = Legacy (conforms to ADR012)
Solver = Legacy (ADR005)
Legacy Issue = L-001 (Deferred)
```

证据：
- `Result/SPHERE_VTK_AUDIT/ADR010_VERIFICATION.md`
- `Result/SPHERE_VTK_AUDIT/ADR011_identity_review.txt`
- `Result/SPHERE_VTK_AUDIT/ADR012_interaction_review.txt`
- `docs/FREEZE_GENERATOR_IDENTITY.md`
遗留：`docs/LEGACY_L001_DuplicateSpherePairs.md`

---

## 原则

> **ADR 编号不代表架构层级，仅代表决策时间。架构依赖关系以 Dependency Graph 为准。**

---

## 目录（按编号）

| ADR | 标题 | 状态 | 文件 |
|-----|------|------|------|
| ADR005 | Coupling Time Synchronization / Solver Workflow | Accepted | `ADR005_CouplingTimeSynchronization.md` |
| ADR009 | Global Sphere Embedding | **Superseded** | `ADR009_GlobalSphereEmbedding.md` |
| ADR010 | Continuous Domain | **Accepted — PASS w/ L-001** | `ADR010_ContinuousDomain.md` |
| ADR024 | Initial Geometry Construction（Particle Origin） | **Accepted — Frozen design** | `ADR024_Initial_Geometry_Construction.md` |
| ADR025 | Symbiotic Modeling Strategy（D3） | **Accepted — Frozen roadmap** | `ADR025_Symbiotic_Modeling_Strategy.md` |
| ADR026 | Geometry & Mesh Source Principle（Formal VERIF） | **Accepted — Frozen** | `ADR026_Geometry_Mesh_Source_Principle.md` |
| ADR027 | Capability Framework（可组合能力架构） | **Accepted — Frozen route** | `ADR027_Capability_Framework.md` |
| ADR011 | Sphere Identity Initialization | **Accepted — conformance PASS** | `ADR011_SphereIdentityInitialization.md` |
| ADR012 | Interaction Policy | **Accepted — conformance PASS** | `ADR012_InteractionPolicy.md` |
| ADR013 | Identity Evolution（Proxy→Free） | **Reserved** | （暂无正文） |
| ADR014 | Contact Loading Framework（BR1.5 Validation） | **Accepted (Frozen)** | `ADR014_ContactLoadingFramework.md` |
| ADR015 | Default Loading Architecture | **Accepted (Frozen)** | `ADR015_DefaultLoadingArchitecture.md` |
| ADR016 | Prototype Loading Architecture（BR2 Elastic Baseline）v1.0 | **Accepted (Frozen)** | `ADR016_LoadingArchitecture.md` |
| ADR017 | Interaction Architecture: Result-Based Coupling | **Proposed (Review PASS)** | `ADR017_Interaction_Architecture.md` |
| ADR018 | SoA Compliance Rule | **Proposed (Review PASS)** | `ADR018_SoA_Compliance_Rule.md` |
| ADR019 | Boundary Representation Design | **Proposed (Review PASS)** | `ADR019_Boundary_Representation_Design.md` |
| ADR020 | Interaction Result Data Design | **Proposed (Review PASS)** | `ADR020_Interaction_Result_Data_Design.md` |
| ADR021 | Interaction Assembly Design | **Proposed** | `ADR021_Interaction_Assembly_Design.md` |

---

## Dependency Graph（逻辑依赖）

```
ADR010 Continuous Domain
        │
        ▼
ADR024 Initial Geometry Construction（Accepted — Frozen design）
        │  Geometry Extractor → Generator → Clip/Freeze
        │  [chronological id after ADR023; parent is ADR010, not ADR023]
        │
        ├──────────────────────────────┐
        ▼                              ▼
ADR011 Identity                    **ADR026 Geometry & Mesh Source**
                                   （Formal VERIF = Gmsh only）
        │
        ▼
ADR012 Interaction Policy
        │
        ▼
ADR005 Solver Workflow
        │
        ├──► ADR013 Identity Evolution（Future）
        │
        ├──► ADR015 Default Loading Architecture（怎么加载；Frozen）
        │         │
        │         ▼
        │    ADR016 Loading Stack v1.0（Motion/Contact/Reaction/VTK；Frozen）
        │         │
        │         ▼
        └──► ADR014 Contact Loading Validation（BR1.5；证明能过；Frozen）
        │
        ▼
ADR017 Interaction Architecture（Proposed, Review PASS）
        │
        ├──► ADR018 SoA Compliance Rule（Proposed, Review PASS）
        ├──► ADR019 Boundary Representation（Proposed, Review PASS）
        ├──► ADR020 Interaction Result（Proposed, Review PASS）
        ├──► ADR021 Assembly（Proposed）
        └──► ADR022 Interaction Architecture Boundary（Accepted — Evidence Baseline, 2026-07-30）
                      │
                      └──► ADR023 Migration Gate 1 — Bond Force Emit（Accepted — G-MIG-1 Validated, 2026-07-30）
                      │
                      ▼
              Target BR2 Vertical Slice（Engineering Design Note, Draft）
```

**Evidence chain (parallel track, frozen 2026-07-30):** Phase 2A → C1 → C2 → C3 → **ADR022** → **ADR023** — see § Prototype v1 Interaction Architecture below.

**ADR024:** Number is chronological; **logical** edge is ADR010 → ADR024 → ADR011 (particle origin between domain and identity).

历史：

```
ADR009 Global Sphere Embedding  ──Superseded by──►  ADR010 + ADR011 + ADR012
```

---

## 演进影响面

| 变更意图 | 主要改动的 ADR |
|----------|----------------|
| 改 Mesh/Zone/全域生成 | ADR010 |
| 改 Proxy/Free 初始化判据或查询后端 | ADR011 |
| 改 PP/PF/FF/Wall 允许集 | ADR012 |
| 改 SYNC/Mapping 时序 | ADR005 |
| 运行时 Proxy→Free（断键驱动等） | ADR013（未来） |
| 默认加载方式 / Plate vs Wall | **ADR015**（架构）；验证证据见 **ADR014** |
| Motion 律 / Reaction 语义 / Plate VTK 显示栈 | **ADR016**（勿为观测需求改 Contact） |
| Interaction 职责 / Result-Based Coupling / Legacy Contact 边界 | **ADR017**（Proposed, Review PASS） |
| SoA / ID / 观测缓冲例外 | **ADR018**（Proposed, Review PASS） |
| ADR019 Boundary Representation 职责 | **ADR019**（Proposed, Review PASS；VS-1.3 PASS；Coverage: Open → VS-1.5a） |
| Interaction Result 数据边界 | **ADR020**（Proposed, Review PASS） |
| Assembly 映射设计 | **ADR021**（Proposed） |
| Interaction 证据边界 / Force vs State 分层 | **ADR022**（Accepted — Evidence Baseline） |
| Bond 力交换迁移门控 G-MIG-1 | **ADR023**（Accepted — G-MIG-1 Validated; M4a–M4f PASS） |
| **改初始几何 / 颗粒起源 / 默认 Model Builder** | **ADR024**（**Accepted**；逻辑 ADR010→ADR011；**Baseline-G0 已 promote**：`make br2`→`br2_g0_f`；`BR2_F`=`br2_f` LEGACY） |
| **改共生策略 / 预分区局部 DEM / D3 主路径** | **ADR025**（**Accepted — Frozen roadmap**；F/S/R/A WBS；`br2_strip` / `br2_dem`；不与 G0 混名） |
| **正式验证算例网格入口 / build_mesh 定级** | **ADR026**（V1 Overlay 冻结；**V2 Pre-partition** 见 `VERIF_Baseline_V2_Equivalent_Bridge.md` · 身份 `Bridge_VERIFIED`） |
| **改能力模块边界 / Neighbor·Builder·Law / 多 Interface 并行** | **ADR027**（**Accepted — Frozen route**；Capability Matrix；**禁止**实现互替当唯一演进） |
| Target BR2 垂直切片 | **Target_BR2** + **VS-1.4**；**Architecture Freeze v1.1 Complete**；Next: **Coverage Study Round 2** |
| 重复球去重（boundary_complete） | **L-001**；默认路径退役由 **ADR024** 决策；模块保留诊断用 |

基线约束：新增能力优先 **增补/修订单层 ADR**；禁止把 Region 再次写成 Mode，禁止把 Host 重新写成架构身份定律。

---

## Prototype v1 Interaction Architecture（2026-07-30 — FINAL FREEZE）

**Milestone name:** `Interaction Architecture Validation`  
**Status:** **COMPLETE (Frozen)**  
**Role:** Index / Progress freeze — ADR022/ADR023 结论不在此重写

### Evidence Chain (COMPLETE)

```text
Interaction Architecture Validation
Status: COMPLETE (Frozen)

Evidence Chain:
Phase 2A
→ C1
→ C2
→ C3
→ ADR022
→ ADR023 (G-MIG-1 Validated)
```

| Evidence | Document |
|----------|----------|
| Phase 2A | `Phase2A_Contact_Reorganization_Evidence.md` |
| C1 | `C1_Boundary_Capability_Evidence.md` |
| C2 | `C2_Mechanical_Endpoint_Evidence.md` |
| C3 | `C3_Bond_Result_Evidence.md`, `C3_*_Audit.md` |
| **ADR022** | `ADR022_Interaction_Architecture_Boundary.md` |
| **ADR023** | `ADR023_Migration_Gate_Bond_Force_Emit.md` |
| G-MIG-1 evidence | `G1_Bond_Result_Migration_Evidence.md` |

**Closure:** Architecture validated. Subsequent work starts a **new** phase; do not extend this evidence chain.

### Migration Status (Frozen)

```text
Migration Status
G-MIG-1
    VALIDATED
    (implemented, regression verified — M4a–M4f PASS)
G-MIG-2+
    NOT STARTED
Default Runtime
    proto_bond_emit_via_result = 0
```

> G-MIG-1 已完成验证，但默认运行行为保持 legacy 路径；启用新路径仍需显式配置。

### Kernel Engineering (NOT STARTED)

```text
Kernel Engineering
Status:
NOT STARTED
Evidence prerequisite:
Interaction Architecture Validation COMPLETE
Scope:
Implementation only
No architectural claims
```

```text
Architecture Validation          COMPLETE (this section)
        │
        ▼
Kernel Engineering               NOT STARTED
```

**ADR022 不替代 ADR017–021**。**不得**宣称 Kernel 完成。
