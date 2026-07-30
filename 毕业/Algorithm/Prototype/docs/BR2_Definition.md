# BR2 Definition — Physical Behavior Consistency (Elastic Stage)

**Status:** **Accepted (Frozen)**  
**Date:** 2026-07-23  
**Path:** `Prototype/docs/BR2_Definition.md`  
**副本：** `Prototype/Result/BR2_ADR015/log/BR2_Definition.md`  
**Acceptance record:** `docs/BR2_Elastic_Acceptance.md`

Driver must implement this Definition; Definition does **not** chase the Driver.

---

## 1. Purpose

> **Extend verification from numerical consistency (BR1) to physical behavior consistency under the frozen ADR015 loading architecture.**

| Stage | Focus |
|-------|--------|
| **BR1 / ADR014 Phase 3** | Numerical gates（Residual、gap、Energy、Convergence） |
| **BR2（本定义）** | Physical behavior under the **same** geometry and ADR015 loading |

BR2 is **not** a new geometry and **not** a re-validation of Loading Architecture.

Related:

- ADR015 = how to load（Architecture）
- ADR014 = BR1.5 proved that loading works（Validation）
- ADR015 Framework Migration = existing BR1.5 flow can run via ADR015 entry（already PASS；not BR2）

Verification spine:

```text
ADR015 Loading Architecture
        │
        ▼
ADR014 Loading Validation
        │
        ▼
BR1 Numerical Consistency
        │
        ▼
BR2 Physical Consistency
```

---

## 2. Frozen Configuration

| Item | Frozen |
|------|--------|
| Geometry | Brazilian Disk — `gmsh/brazilian/disk_br15.msh` |
| Loading | ADR015 Rigid Plate Contact（default only；Wall = Reference Only） |
| Generator | Frozen（Global） |
| Identity | Frozen |
| Interaction | Frozen |
| Solver | Frozen |
| Time Mode | LAG |
| Contact / Plate / Load modules | **Do not modify** to “fix” BR2 physics |

Single variable for BR2 relative to BR1.5:

> **Acceptance content expands（Layer 2 physics）；configuration does not.**

---

## 3. Acceptance Gates

### Layer 1 — Numerical (Inherited)

Inherited **unchanged** from ADR014 Phase 3 / BR1-class:

* Converged  
* Residual \< 2%  
* gap_u / u_span \< 0.25  
* Energy OK  
* No NaN  
* No energy birth  

> **Inherited unchanged from ADR014 Phase 3.**

Layer 1 must all PASS before Layer 2 is meaningful.

---

### Layer 2 — Physical (BR2)

Elastic stage only. Current gates:

| Gate | Requirement |
|------|-------------|
| **Macroscopic equilibrium**（Reaction balance） | 宏观反力平衡：\|R_a − R_b\| / max 在容差内（巴西盘实例为 Top≈Bottom；名称不绑定“左右对称”，以便 Beam / Mode I 复用） |
| **Transmission continuity** | PF force \> tol **and** FF force \> 0，并在加载阶段**持续**成立（非单点峰值） |
| **PF active ratio** | 加载阶段大部分采样步 `n_pf_active > 0`（PF 持续活跃，避免“瞬间非零然后长期为 0”） |

Documented thresholds (implementation may refine numbers without changing gate *meaning*):

| Symbol | Suggested default |
|--------|-------------------|
| Reaction balance | \< 2%（与 Layer 1 residual 精神一致） |
| PF force tol | \> 1e−3（与 ADR014 Phase 2 同量级精神） |
| FF | \> 0 |
| PF active ratio | e.g. ≥ 80% of post-ramp samples with `n_pf_active > 0` |

```text
Elastic stage only.
Fracture-related gates are reserved for future BR2 fracture extension.
```

---

## 4. Out of Scope（Current BR2）

BR2 **does not** currently verify:

* Crack path / fracture location  
* Peak load  
* Brazilian tensile strength  
* Fracture angle  
* Post-peak force–displacement behavior  

Those belong to **BR2 Fracture**（`docs/BR2_Fracture_Definition.md`，Phase 1 Frozen）, not this elastic-stage definition.

Also out of scope:

* Changing mesh / Generator / Solver / ADR015 modules to chase Layer 2 PASS  
* Replacing Rigid Plate with Wall for the default path  

---

## 5. Success Criterion

> **BR2 passes if Layer 1 numerical gates remain satisfied while Layer 2 confirms physically continuous force transmission and macroscopic reaction balance under ADR015.**

In checklist form:

```text
BR2 Geometry Loaded:     YES  (disk_br15.msh)
BR2 Benchmark Loaded:    YES  (this definition + driver implementing Layer 1+2)
Layer 1 Numerical:       PASS
Layer 2 Physical:        PASS
ADR015 modules untouched: YES
```

---

## 6. Implementation Order（Frozen Process）

```text
BR2_Definition.md          ← Accepted (Frozen)
        │
        ▼
BR2_Driver                 ← not started
        │
        ▼
BR2_Physics_Gates          ← Layer 2 metrics in driver/report
        │
        ▼
BR2_Report
```

Do **not** reverse this order.

---

## 7. One-Sentence Freeze

> **Under the fully reused ADR015 default loading architecture, with geometry and solver frozen, BR2 verifies elastic-stage physical behavior consistency of the Brazilian disc: Layer 1 inherits ADR014 numerical gates; Layer 2 adds macroscopic reaction balance, sustained PF/FF transmission, and PF active continuity.**

---

## Appendix A — Current Elastic-stage Metrics

正文门禁含义不变；本附录仅记录**当前实现级指标**。换指标时优先改附录，不必改正文门禁名称。

| Metric | Current implementation |
|--------|-------------------------|
| Residual / Reaction balance | Top/Bottom plate reaction magnitudes；`\|R_top−R_bot\|/max` |
| PF continuity | PF force history（sum \|bond_fn\| over PF） |
| FF continuity | FF force history（sum \|bond_fn\| over FF） |
| PF active | `n_pf_active`（active PF bonds with \|Fn\| above numerical floor per sample） |
| PF active ratio | fraction of post-ramp samples with `n_pf_active > 0` |
| gap_u / u_span | PF pair displacement jump vs platen travel span（Layer 1） |
