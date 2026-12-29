# ADR027 Phase 2 — Neighbor–Builder 解耦 · 完工报告

**开工令：** 2026-08-08 Phase 2 执行确认（Approved）  
**状态：** **Accepted — Architecture Refactor PASS, Physics Semantics Frozen**（2026-08-08）  
**红线：** 不改变 Bond-led 力学语义；无 PP-C / Soft Contact / Projection / 力核拆分  

**验收结论：** 已把 Neighbor（发现关系）与 Bond（建立关系）解耦；现有物理路径冻结等价。  
边界已立：Law / multi-Builder 仍待后 Phase；**不急做 Soft Contact**。

**下一步（建议序，未下执行令）：**  
Phase **2.5** 随机/致密布球验证（同 mesh/材料/driver，只换 Generator）→ 再 Phase 3 PP Law → 再 Projection。

---

## bond_create 审计（开工令 §4；文件未改）

| 检查 | 结论 |
|------|------|
| search | 无 |
| dedup | 无 |
| topology decision（删对/邻域） | 无搜索侧过滤 |
| physics decision（判据/破坏） | 无；`ft=0` 仅默认 |
| 实际职责 | 双 PROXY → INACTIVE；L0/rx0 几何 finalize；清 force/break 元数据 |

→ **只作 finalize；未重构。**

---

## A. 修改清单

| file | change | reason |
|------|--------|--------|
| `include/candidate_pair.h` | 新增 CandidatePair/List；`flags=CAND_SRC_*` | Neighbor 输出契约；无 kn/ks/active |
| `include/interaction_build.h` | 新增 Builder API + LEGACY_1TO1 注明 adapter | Builder 抽象入口，限制 Ph2 默认 |
| `bond/candidate_list.c` | 堆列表；**push 强制 id_a < id_b** | 候选规范化 / 排序比集合 |
| `bond/interaction_build_bonds.c` | Candidate→bond 草稿 1:1；INTERFACE 时 A=proxy B=free | Legacy Default Adapter |
| `bond/bond_search_neighbor.c` | 只写 Candidate 后调 Builder；兼容壳 | 解耦 search/建键 |
| `bond/bond_search_interface.c` | 同上；Candidate 无键参数 | 同 |
| `include/proto_api.h` | 注释说明兼容壳 | 无 API 破坏 |
| `Makefile` | 链接 candidate_list + interaction_build | 编译 |
| `tools/adr027_phase2_topo_check.c` | 合成 setup 硬门 | 回归 |
| `docs/ADR027_Phase2_Neighbor_Builder.md` | 本报告 | 开工令输出 |

**未改：** `bond_create.c` · `bond_force.c` · `bond_break.c` · proxy/mapping · contact_plate · generator/packing · driver 物理参数 · ADR027 正文。

---

## B. 新架构实际调用链

```text
Particle Geometry (unchanged Generator)
        │
        v
Neighbor Search          [CAP-N]
  neighbor_search_all_pairs / neighbor_search_interface_pairs
  — 只判邻域；不建 Bond；不设 kn/ks/ft/active
        │
        v
CandidateList            (id_a < id_b, dist, gap?, CAND_SRC_*)
        │
        v
Default Bond Builder     [CAP-Bld · Phase2 LEGACY ADAPTER]
  interaction_build_bonds_from_candidates(LEGACY_BOND_1TO1)
  — 1 Candidate → 1 bond 行草稿（非未来永久定义）
        │
        v
Bond Table (draft kn/ks)
        │
        v
bond_create()            [finalize only · 未改]
  L0, rest, PP inactive, ft=0
        │
        v
bond_compute_force()     [CAP-PP-B / 共核 PF · 未改]
  Bond-led；断后无 Contact 回填
```

兼容壳：

```text
bond_search_neighbor()  == Neighbor + Default Builder
bond_search_interface() == Interface Neighbor + Default Builder
```

长期目标（**非本 Phase**）：

```text
Candidate → Interaction Builder → Bond | Contact | Contact+Bond
```

---

## C. 回归结果

### Setup 硬门（必须）

| 项 | Before | After |
|----|--------|-------|
| **合成 2×2 SC** candidate / bond / active | 4 / 4 / 4（旧 search 等价） | **4 / 4 / 4 PASS** |
| sorted pairs | (0,1)(0,2)(1,3)(2,3) | **同集 PASS** |
| **BR2_Strip** bonds total | **199**（`BR2_Strip_Report.md`） | **n_cand=199 → n_bond=199 PASS** |
| strip proxy/free | 36/76 | 36/76 |
| strip ACTIVE@0 | （报告结构；VTK active=165） | **165 / 199**（create 后 PP inactive 同逻辑） |
| pair set hash | — | 算法等同 CONTACT gap；Strip 数一致 |

`n_cand == n_bond`（legacy 1:1）在 Adapter 路径上强制成立。

### Full run（可选增强）

| 项 | Before | After |
|----|--------|-------|
| first_break_step / id | 基线未在本批重跑 | **未跑满**（见未决） |
| broken count end | — | 未跑满 |
| steps_end | — | 未跑满 |
| bond_history 同步 | — | 未跑满 |

→ **Setup 门通过即 Phase2 收口；全 run 不阻塞本 Phase，列入未决补测。**

---

## D. 未解决问题（禁止混入 Phase 2 完工陈述）

* **CAP-PP-C 缺失** — 主循环无球–球 Soft Contact  
* **Bond-led 断后无 Contact 回填** — 故意；Phase3+ Law  
* **Projection Interface（CAP-PC-J）** — 未实现  
* **Builder 长期多交互类型** — 仅 Legacy 1:1 Adapter  
* **PP-B 与 PC-P/PF 共 `bond_compute_force`** — 未拆力核  
* **随机/致密 Generator 统一门面** — Phase4  
* **full BR2 first_break / history 数值对照** — 建议 Phase2.1 一次标准包  

---

## 与开工令逐条

| 令 | 状态 |
|----|------|
| 仅解耦 Neighbor↔建键 | ✓ |
| Candidate 非 Bond | ✓ + id_a < id_b |
| Neighbor 禁止写 Bond 参数 | ✓ |
| Builder = Legacy Default Adapter | ✓ 写清 |
| bond_create 先审计再保留 | ✓ |
| 回归 setup 硬门 | ✓ |
| 禁止 force/break/proxy/plate/gen/soft contact/PC-J | ✓ |

---

*Framework effect: 任意球排列均可走 Neighbor Discovery → Interaction Construction → 现有 Bond Physics；布球算法不再隐含建键。*
