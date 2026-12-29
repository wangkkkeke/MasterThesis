# ADR027 Phase 2.5 — Generator Independence · 结果报告

**状态：** **PASS**（2026-08-08）  
**执行令：** 仅替换粒子几何输入；验证 Candidate→Builder 与 provenance 硬门；不修改 Interaction Law  

**驱动：** `driver/driver_adr027_phase25_generator_indep.c`  
**产物：** `Result/ADR027_Phase2.5/`（**未**覆盖 BR2_F）

---

## 1. 验证问题（收窄）

> 当 Sphere Geometry 从 SC 变为 RSA 时，  
> Neighbor → Candidate → Builder → Bond 是否仍自动工作且中间 backend 不变？

**未评价：** packing density 优劣、强度、裂纹、Soft Contact。

---

## 2. 控制变量

| 固定 | 取值 |
|------|------|
| 域 | 圆盘 RD=0.05，R=0.0025，spacing=0.005 |
| Neighbor | `candidate_search`（`neighbor_search_all_pairs`） |
| Builder | `legacy_default`（1:1） |
| bond_create | `default`（未改源） |
| 拓扑判据 | **相同：** `BOND_POLICY_DISTANCE`，`rcut=1.42*SPACING`（setup 几何独立验证用，**非**新 Law 产品） |
| Interaction force | **未调用** |

| 可变 | SC | RSA |
|------|----|-----|
| Generator | `sphere_generate_in_box` + 盘内裁剪 | `packing_generate_rsa_region` seed 固定 |

---

## 3. Provenance 硬门

| Case | generator | neighbor | builder | bond_create |
|------|-----------|----------|---------|-------------|
| SC | SC | candidate_search | legacy_default | default |
| RSA | RSA | candidate_search | legacy_default | default |

**mid_path_equal：** **PASS**（neighbor/builder/bond_create 字符串一致）

证据文件：

- `Result/ADR027_Phase2.5/SC/report/pipeline_provenance.csv`
- `Result/ADR027_Phase2.5/RSA/report/pipeline_provenance.csv`

---

## 4. 比较表

| Case | Nsphere | Candidate | Bond | Active | Overlap | Z | illegal | dup |
|------|---------|-----------|------|--------|---------|---|--------:|----:|
| SC | 276 | 1014 | 1014 | 1014 | 0 | 7.348 | 0 | 0 |
| RSA | 120 | 95 | 95 | 95 | 0 | 1.583 | 0 | 0 |

来源：`Result/ADR027_Phase2.5/compare_table.csv`

**说明（符合计划）：** 键数 **不必** 与 SC 相等；Nsphere 与邻接密度改变 → Nbond 改变，正常。

`Z = 2 N_bond / N_sphere` **仅诊断**（RSA 低 Z 不作为 FAIL）。

---

## 5. 硬门汇总

| 门 | 结果 |
|----|------|
| provenance mid-path equal | **PASS** |
| SC auto topology (cand=bond, no illegal/dup) | **PASS** |
| RSA auto topology | **PASS** |
| SC has bonds | **PASS** |
| RSA has bonds | **PASS** |
| 无人工 pair | **PASS**（仅 API 管线） |
| 未改 Builder / force | **PASS** |
| **Phase 2.5 overall** | **PASS** |

`Result/ADR027_Phase2.5/gates.csv`

---

## 6. 架构含义（可写）

在 Phase 2 解耦之上，已具备：

> **Geometry-independent particle interaction construction**  
> 粒子生成方式与相互作用拓扑建立链路解耦。

即：排列可变时，仍自动 Candidate → Builder → Bond，无需手写 pair、无需改 Builder。

回应老师：

> 颗粒怎么排列无关，程序应该自动判断哪些颗粒接触，然后自动生成键。  
（本 Phase 验证“自动拓扑”；**不**验证 packing 致密物理质量）

---

## 7. 明确未做

- Soft Contact / CAP-PP-C  
- Interaction Law 切换（Contact-only / C+B）  
- Projection Interface  
- 力学时间积分 / 巴西强度  
- 修改 `bond_force` / `bond_break`  

---

## 8. 建议下一 Phase

```text
Phase 2.5 PASS
      ↓
Phase 3 PP Interaction Law（再考虑 Soft Contact 等）
      ↓
Projection Interface
```

---

*End of Phase 2.5 result.*
