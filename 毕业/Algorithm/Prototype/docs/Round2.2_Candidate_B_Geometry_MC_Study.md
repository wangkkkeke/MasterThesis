# Round 2.2 — Candidate B Representation Placement (M-C) Study

**Type:** Representation Geometry Study（规格层）  
**Status:** **Accepted / Frozen — Framework Amended**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_Candidate_B_Geometry_MC_Study.md`

> **Objective:** Frame Candidate B Boundary Representation as a **geometric modeling policy** with independent degrees of freedom (Coverage / Placement / Scale; Shape reserved), and prepare Placement options A/B/C for later single-variable validation under frozen Strategy B — **without** freezing Placement B/C or implementing Builder yet.

**核心收获（可写论文）：**

> Representation Builder 已从“生成球的工具”提升为具有独立几何自由度的建模框架：Coverage、Placement、Scale（预留 Shape）。

**本文件边界：**

```text
Allowed now:
    Framework + Placement theory (A/B/C)
    Record Placement A geometric-artifact conclusion from Viz

Not yet:
    Freeze Placement B or C as selected Mitigation
    Builder / code
    Node+δ as primary research line
    Declaring v1.2
```

---

## 0. Boundary Representation DOF Hierarchy

```text
Boundary Representation
│
├── Coverage          Which boundary entities generate a Rep?
│      Round 2.1 ✓   (Strategy B selected; H1 rejected in M-B)
│
├── Placement         Where is the Rep center located?
│      Round 2.2 ←   (current study; A/B/C under investigation)
│
├── Scale             How large is the Rep?
│      Round 2.2 ✓   (H2 supported; α=0.5 outside feasible range)
│
└── Shape             What geometric primitive represents the Rep?
       Future         (Sphere → Capsule / Patch / Implicit; reserved)
```

**研究阶段对应：**

| Round | DOF | 结论 |
|-------|-----|------|
| Round 2.1 | Coverage | Strategy B 选定；H1 Rejected |
| Round 2.2 | Scale | H2 Supported；α=0.5 越出可行区 |
| Round 2.2 | Placement | **In progress**；A/B/C 理论阶段 |
| Future | Shape | 预留；硕士可不实现 |

> **论文定位：** 此层级图是 Boundary Representation 的算法设计框架，而非参数调整记录。每个 DOF 对应一类算法选择，而非一个可调数值。

---

## 1. Research Layer（What Round 2.2 Is Now）

```text
不是在验证 Contact 架构
不是在验证 Strategy B Acceptance
而是在验证：
  Candidate B Representation（几何代理）如何定义才足够准确
```

提升：

```text
旧: 怎么调 δ 才能过 B5/B6
新: Boundary Representation 应该如何定义（Placement Model）
```

---

## 2. Builder Geometry DOF Framework（Frozen as Framework）

Builder 实际承担三件独立的事：

```text
Builder
  ① Coverage   — 选择哪些 Boundary Entity
  ② Placement  — 如何放置 / 定义 Representation center
  ③ Scale      — 用什么尺寸表示（radius）
  ④ Shape      — 用什么几何形（预留；硕士可不实现）
```

| Geometry DOF | Status | Conclusion |
|--------------|--------|------------|
| **Coverage** | ✓ Verified | **H1 Rejected**（M-B） |
| **Scale** | ✓ Verified | **H2 Supported**（影响 Contact Activation；α=0.5 越出可行区） |
| **Placement** | In progress | **H3 Draft**（本 Study） |
| **Shape** | Reserved | 未研究（Sphere → Capsule / Patch / Implicit …） |

**单变量原则：** 一次只改一个 DOF；Scale 证据不外推 Placement。

```text
Principle:
  Geometry mitigation shall investigate one geometric degree of freedom
  at a time. Evidence from one DOF shall not be extrapolated to another
  without dedicated validation.
```

---

## 3. Evidence So Far

### 2.1 H1 / H2

| Probe | DOF | Result |
|-------|-----|--------|
| M-B | Coverage | Rejected as root cause |
| M-A1 | Scale | Supported; α=0.5 not Mitigation |

### 2.2 Visualization → Placement A artifact

```text
Active=12, max_pen≈8.12e-4
center_to_face≈-1.69e-3  （球心在板内侧）
```

> Penetration comes from **radius extending past the plate**, not from centers outside the plate.

**可写结论：**

> **Placement A（Node-centered）在当前曲面/圆盘外边界设定下天生存在几何误差（geometry artifact）；该穿透不是 Contact 算法本身造成的。**

产物：`Result/BR2_Candidate_B_Mitigation_MC/geometry_viz/`

---

## 4. Placement as Algorithm Design（Not Parameter Tuning）

**核心转变：**

```text
旧问题:  δ 应该是多少？          → 调参
新问题:  Representation 如何数学定义？ → 算法设计
```

Placement 的数学定义决定了 Rep 的几何语义；一旦定义明确，实现就是固定算法，不是可调旋钮。

---

## 5. Placement Options — Mathematical Definitions（Not Frozen as Selection）

**不急于冻结 B 或 C；先把数学定义写清。**

### 4.1 Placement A — Node-centered（Current）

**数学定义：**

```text
RepCenter(i)  =  FEM_Node(i)
```

```text
Boundary node
      ●  =  Rep center
```

| | |
|--|--|
| 优点 | Builder 最简单；一 Node 一 Rep；G2 易验；Contact 查询简单 |
| 缺点 | 曲面上半径必然伸出真实表面 → **结构性边界近似 artifact** |
| Status | **Baseline；artifact 已被 Viz 证明** |

**论文可写句：**

> Node-centered placement introduces a systematic boundary approximation artifact because the representation radius extends beyond the physical specimen surface.

这是**算法分析**，不是 Bug；是可以写进论文的结论。

### 4.2 Placement B — Surface-projected（Preferred candidate）

**数学定义：**

```text
RepCenter(i)  =  Projection( FEM_Node(i) → Exterior Surface )
```

```text
Node
   ●
  /
─/──────── Exterior Surface
○  ← RepCenter
```

| | |
|--|--|
| 思想 | Rep 属于 **Surface**，不属于 Node |
| 性质 | **Geometry mapping**，不是 +δ 调参 |
| 优点 | 几何定义明确；边界更准确；论文可解释 |
| 实现要求 | 需要外法向 / 投影算法（Builder 变化，但有几何依据） |
| Status | **Candidate — Not Frozen** |

### 4.3 Placement C — Face-centered（Candidate）

**数学定义：**

```text
RepCenter(f)  =  Centroid( Boundary_Face(f) )
              or  Incenter / Circumcenter（待选）
```

```text
△ boundary face
    Rep  ← face centroid
```

| | |
|--|--|
| 思想 | Contact 是 Plate ↔ Face；Rep 是 Face 的代理，而非 Node 的代理 |
| 优点 | 与接触对象层级一致；几何语义更完整 |
| 实现要求 | 需要 face-level builder（复杂度更高） |
| Status | **Candidate — Not Frozen** |

---

## 6. Placement Tree（Canonical）

```text
Placement Model
│
├── Placement A   Node-centered
│      Center = FEM_Node                  ← current; artifact recorded
│
├── Placement B   Surface-projected       ← preferred candidate; NOT frozen
│      Center = Projection(Node → Exterior Surface)
│
├── Placement C   Face-centered           ← candidate; NOT frozen
│      Center = Boundary-Face Centroid / Incenter / …
│
└── Approximation
       M-C1  = Translation approximation of Placement B
       （在 Placement A Builder 上的近似；不是新 Placement）
```

**明确：**

```text
M-C1  ≠  新的 Placement
M-C1  =  Placement B 的近似实现（Approximation under A）
```

裸 Node+δ 暂不做主线：Viz 显示球心未越界，问题在 Radius；裸平移缺乏几何定义，学术价值弱。

---

## 7. Builder Policy（Spec Only — No Code）

未来实现层的概念性结构（**仅规格**）：

```text
enum RepresentationPlacement {
    NODE_CENTER,       /* Placement A */
    SURFACE_PROJECTED, /* Placement B */
    FACE_CENTER,       /* Placement C */
    /* … */
};

Pipeline:
  Coverage selection
       ↓
  Placement policy → Rep Center
       ↓
  Scale policy     → Rep Radius
       ↓
  Shape policy     → Sphere (default) / future
       ↓
  Rep entity
```

论文叙事：改的是 **Policy（算法）**，不是临时补丁或自由参数。

---

## 8. Research Naming Note（演进说明）

文档名保留 "Geometry Mitigation" 供追溯；实质已演进为：

```text
Boundary Representation Placement Design
（Representation Geometry Definition）
```

论文中该节建议标题：

> **Boundary Representation Placement Models**

涵盖：Coverage / Placement / Scale / Shape（reserved）四个 DOF，从"生成球"工具提升到完整几何建模框架。

---

## 9. Hypothesis H3（Draft under Placement）

> **H3 (Draft): An alternative Representation Placement Model (relative to node-centered Placement A) may improve contact geometry while preserving contact activation under the frozen Strategy B configuration.**

评价用语：

```text
Evidence supports H3
Evidence partially supports H3
Evidence does not support H3
```

**不写：** Position dominates；δ 最优；“证明/证伪”过强措辞。

---

## 10. Frozen Constraints（Inherited）

```text
Strategy = B
RQ / ε_R / N / gap_tol / ADR / Contact / plate motion
不扫 α；不恢复 α=0.5 作 Mitigation
不急冻 Placement B/C
不实现裸 Node+δ 主线
Builder Held
```

---

## 11. Status & Next Gate

| Item | Status |
|------|--------|
| DOF Framework (Cov/Place/Scale + Shape) | **Framework Frozen** |
| Placement A artifact conclusion | **Recorded**（可写论文） |
| Placement B / C | **Theory drafted；Not Frozen as selection** |
| M-C1 | **Approximation of B only；Held** |
| Builder | **Held** |

```text
✓ Framework + A/B/C theory
        ↓
Review / choose Placement（优先讨论 B；不急冻）
        ↓
Revise Implementation Note（选定后再写实现配方）
        ↓
Enter Implementation（明确授权后）
```

---

## 12. Related

| Document | Role |
|----------|------|
| `Round2.2_Candidate_B_Representation_Geometry_Mitigation_Study.md` | Parent |
| `Round2.2_Candidate_B_Geometry_MC_Implementation_Note.md` | Note（与本框架对齐） |
| `Result/BR2_Candidate_B_Mitigation_MC/geometry_viz/` | Viz |
| M-B / M-A Reports | H1 / H2 |

---

**End of M-C Study（Framework Amended — Placement theory; B/C not frozen）**
