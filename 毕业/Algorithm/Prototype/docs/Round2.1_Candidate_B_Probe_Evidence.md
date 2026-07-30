# Round 2.1 Phase 3 — Candidate B Minimal Probe Evidence

**类型：** Validation Execution Evidence（非 Strategy Decision）  
**状态：** Complete  
**日期：** 2026-07-28  
**输出根目录：** `Prototype/Result/BR2_Candidate_B_Probe/`

**前置：**
- Spec Frozen：`Round2.1_Candidate_B_Minimal_Validation_Spec.md`
- Probe Execution：Approved（用户确认）

---

## Principle（保持）

```text
B Probe PASS
      ≠
Recommendation = B
```

```text
Validation Execution
(not Builder Validation)
(not Strategy Selection)
```

---

## 1. Execution Summary

| Item | Value |
|------|-------|
| Binary | `proto_br2_cand_b_probe`（`-DROUND21_CANDIDATE_B_PROBE`） |
| Single variable | Coverage Representation = Candidate B（FEM exterior → Rep） |
| gap_tol / ε_R / N | 0 / 1×10⁻³ N / 1（未修改） |
| ADR017–021 / Contact law / Activation | 未修改 |
| steps_end | 0（RQ-M1 evidence-sufficient early stop） |
| BR2 Layer1/Layer2 | FAIL（超出本 Probe 范围；未跑满加载段） |

**观测备注（非参数调整）：**  
t=0 即出现 `active>0` 与 `|Reaction|≫ε_R`，源于 Candidate B 将 FEM 外露面节点编码为 `R=0.5*SPACING` 的 Rep 球，在 `gap_tol=0` 下与板面产生初始几何干涉。该结果在冻结判据下计为 RQ-M1 工程证据；**不是**完整 BR2 Elastic 验收 PASS。

---

## 2. Requirement Evidence Table

| Requirement | Status | Evidence |
|-------------|--------|----------|
| RQ-M1 Physical Contact | **PASS** | `curve/reaction_validation.csv`：step=0，`active=12`，`reaction=1.077e+06` > 1e-3，N=1；摘要 `# RQ-M1,PASS` |
| RQ-M2 Rep Input | **PASS** | Code audit：`interaction_contact.c` 仅读 `brep->sphere[]`（含 `geom_source`）；无 Particle/Element 外露扫描 |
| RQ-M3 Result→Assembly | **PASS** | `curve/contact_validation.csv`：`result_count=12`，`assembly_count=12`；`ENTITY_NODE` → `node_f*` |
| RQ-M4 Solver Isolation | **PASS** | Code audit：Rep/Contact/Builder 不写位移/速度 DOF；力经 Result→Assembly |
| RQ-M5 Representation Generation | **PASS** | `boundary_representation.csv`（`geom_source=1`，sphere_count=768）；`builder_statistics.csv`（`coverage_strategy=Candidate_B_FEM_exterior`） |

---

## 3. Artifact Checklist

| File | Present |
|------|---------|
| `boundary_representation.csv` | Yes |
| `builder_statistics.csv` | Yes |
| `curve/contact_validation.csv` | Yes |
| `curve/reaction_validation.csv` | Yes |

**builder_statistics（摘录）：**

```text
sphere_count=768
plane_count=2
coverage_strategy=Candidate_B_FEM_exterior
```

**reaction_validation（摘录）：**

```text
step=0 active=12 result=12 assembly=12 reaction=1.077e+06
# RQ-M1,PASS (eps_R=1e-3,N=1)
```

---

## 4. Verdict（Probe Only）

```text
Candidate B Evidence Status:
    Proven

RQ-M1~M5:
    ALL PASS

Strategy Recommendation:
    Not Available

Strategy Selection Review:
    May Re-open (gate satisfied; decision not made)
```

---

## 5. Explicit Non-Claims

| Claim | Status |
|-------|--------|
| Recommendation = B | **Not made** |
| BR2 Elastic Layer1/Layer2 PASS | **Not claimed**（early stop；report VERDICT FAIL） |
| Builder productization complete | **Not claimed** |
| Candidate C/D evaluated by this probe | **Not claimed** |

---

## 6. Next Gate

仅当本文件结论为 **Proven** 且 RQ-M1~M5 = PASS（已满足）时，允许：

> Re-open Round 2 Phase 3 — Strategy Selection Review

进入该 Review **之前**，Recommendation 保持：

```text
None / Not Available
```
