# Round 2.2 — Candidate B Representation Placement (M-C) Implementation Note

**Type:** Implementation Note（规格层）  
**Status:** **Accepted / Frozen（Framework）— Builder Held；B/C Not Selected**  
**日期：** 2026-07-29  
**路径：** `Prototype/docs/Round2.2_Candidate_B_Geometry_MC_Implementation_Note.md`

**前置：** Study `Round2.2_Candidate_B_Geometry_MC_Study.md`（Framework Amended）

---

## 0. What Is Frozen vs Open

```text
FROZEN (framework / method):
  - Builder Geometry DOF: Coverage | Placement | Scale | (Shape reserved)
  - H1 Rejected (Coverage); H2 Supported (Scale)
  - Placement A = current baseline; inherent geometric artifact (from Viz)
  - M-C1 = Approximation of Placement B (NOT a new Placement)
  - No Node+δ primary line
  - H3 vocabulary: supports / partially supports / does not support
  - Validation order once a Placement is chosen:
      Note recipe → Implementation → B1 → Diag → B4 → B5/B6 → H3

NOT FROZEN:
  - Selection of Placement B or C as Mitigation
  - Any δ numeric freeze
  - Builder / code

HELD:
  - Builder implementation
```

---

## 1. DOF Table（Canonical）

| Geometry DOF | Verified | Conclusion |
|--------------|----------|------------|
| Coverage | ✓ | H1 Rejected |
| Scale | ✓ | H2 Supported（Contact Activation） |
| Placement | In progress | H3 Draft |
| Shape | Reserved | Not studied |

---

## 2. Placement Tree（Canonical）

```text
Placement Model
├── A  Node-centered          (baseline; artifact proven)
├── B  Surface-projected      (recommended candidate; NOT frozen)
├── C  Face-centered          (candidate; NOT frozen)
└── Approximation
       M-C1 = Translation approximation of Placement B
```

**禁止叙事：** M-C1 是第四种 Placement。  
**正确叙事：** M-C1 仅是 B 在当前 Node-centered Builder 上的近似。

---

## 3. Why Not Node+δ Now

Viz：`center` 未越界；问题在 radius 伸出。

```text
Node → Node+δ   = 人为移动
Placement B     = Geometry mapping (Projection)
```

学术上优先 **重新定义 Placement**，而非调 δ。

---

## 4. Builder Policy（Spec Only）

未来代码形态（**现在不实现**）：

```text
RepresentationPlacement policy ∈ { NODE_CENTER, SURFACE_PROJECTED, FACE_CENTER, ... }

Coverage selection
        ↓
Placement policy → Rep center
        ↓
Scale policy     → Rep radius
        ↓
Shape policy     → Sphere (default) / future
        ↓
Rep entity
```

---

## 5. Placement A — Paper-Writable Finding

> Under Placement A (node-centered spheres), t=0 penetration of active contacts is a **geometry artifact** of the representation model (radius extending beyond the plate while centers remain inside), not evidence of Contact-solver failure.

---

## 6. Next Actions（No Code）

```text
1. Keep reviewing Placement B vs C theoretically
2. Do NOT freeze B/C until definition + validation recipe is ready
3. Do NOT implement M-C1/δ as primary Mitigation
4. When selecting B (likely): revise this Note with exact projection rule
5. Only then: Enter Implementation
```

---

## 7. Status

| Item | Status |
|------|--------|
| Framework (3 DOFs + Shape) | **Frozen** |
| Placement B/C selection | **Open** |
| M-C1 | **Held**（B 的近似，非主线） |
| Builder | **Held** |

---

## 8. Related

| Document | Role |
|----------|------|
| `Round2.2_Candidate_B_Geometry_MC_Study.md` | Study Framework |
| `Result/BR2_Candidate_B_Mitigation_MC/geometry_viz/` | Viz |
| M-B / M-A Reports | H1 / H2 |

---

**End of M-C Implementation Note（Framework Frozen; Placement B/C not selected; Builder Held）**
