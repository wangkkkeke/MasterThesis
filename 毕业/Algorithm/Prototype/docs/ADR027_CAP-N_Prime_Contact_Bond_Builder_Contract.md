# ADR027 — CAP-N′ / Contact Builder / Bond Builder Contract Freeze

**状态：** **Accepted — Contract Scaffold Implemented, Smoke PASS**（2026-08-12）  
**性质：** **架构契约** + **契约脚手架 / Capability Smoke**；证明接口分叉成立，**未**证明生产物理路径成立  
**前置：** PP Neighbor / Contact / Bond 判据审计（2026-08-12）· `docs/ADR027_PP_Neighbor_Gap_Diag_Result.md` · Phase C″  
**关系：** 扩展 `docs/ADR027_Capability_Framework.md` §2；**不**替代 Phase 2 Accepted 语义；**不**修改 Phase 3 Law 默认  

**不得声称：** CAP-N′ 已实现为产品能力 · 随机/致密 packing 可自动建 Contact/Bond · Contact force 已读 ContactTable · 断键回填已闭环 · 已接 BR2。

**证据等级：** Contract Scaffold / Capability Smoke PASS（非 Topology Builder Capability PASS；非产品能力 PASS）  
**脚手架证据：** `make adr027_cap_nprime_smoke` · `Result/ADR027_CAP-Nprime_Contract_Smoke/`

---

## 0. 一句话冻结

> 将 **几何邻接发现（CAP-N′）**、**交互拓扑建立（Contact / Bond Builder）**、**步内力学与断键状态（Law / State）** 三层契约拆开；使「任意排列 → 自动识别邻接 → Contact / Bond 可分别或同时建立」在架构上可表达；**遗留 CAP-N（gap_tol 前筛）与 BR2 默认路径保持不变**。

---

## 1. 背景与动机

### 1.1 审计结论（摘要）

| 观测 | 含义 |
|------|------|
| GEOM 合法 RSA：`min_λ≈1.001–1.006`，`bond=0` | 合法小间隙 **不是** 现行 Neighbor Candidate |
| 现行 `BOND_POLICY_CONTACT`：`gap ≤ gap_tol ≈ 1e−6·R` | Neighbor 判据 = Bond 建键前筛（遗留） |
| `pp_contact_compute_force` | O(N²) + `overlap>0`；**无** Contact 表；**与** Candidate **无契约** |
| Phase 2 Builder | 仅 `LEGACY_BOND_1TO1`；强制 `n_cand == n_bond` |
| Phase 3 Law | 力路径可切换；**拓扑**仍单通道 Bond |
| 断键后 | `BOND_BROKEN`；**无** Contact 回填策略 |

### 1.2 本 ADR 解决的问题

冻结 **CAP-N′**、**Contact Builder**、**Bond Builder** 的输入/输出/职责、三表关系、组合模式、小间隙语义、PP⊥PC 隔离、断键回填归属。

### 1.3 非范围（红线）

| 禁止 | 说明 |
|------|------|
| 改 `proto_bond_gap_tol` / packing / kn·ks | 不是本契约解法 |
| 改 BR2 / 产品 driver 默认 | 本阶段不接 |
| 实现 `.c` / SoA 字段 / `coupling_step` 挂接 | 后续 Phase 另开执行令 |
| 合并 PC Interface 与 PP Candidate 流 | 见 §7 |

---

## 2. 架构总图（冻结）

```text
Geometry (Generator output — unchanged)
        │
        ▼
┌───────────────────┐
│ CAP-N  (legacy)   │  gap ≤ gap_tol  ──→  BR2 默认；本 ADR 不修改
└───────────────────┘
        │
        ▼
┌───────────────────┐
│ CAP-N′ (new)      │  几何邻接发现 → CandidateList (CAND_SRC_GEOM)
└───────────────────┘
        │
        ├─[Contact Builder + policy_c]─→ ContactTable (PP-C 拓扑，可选)
        │
        └─[Bond Builder + policy_b]───→ BondTable (PP-B 拓扑，可选)
                    │
                    ▼
           finalize (contact_finalize / bond_create)
                    │
                    ▼
         coupling_step → pp_apply_interaction_law
                    │
                    ├─ Bond force   (读 BondTable + ACTIVE/BROKEN)
                    ├─ Contact force (读 ContactTable + overlap / policy)
                    └─ bond_break → PP_STATE_POLICY (Contact 回填，非 Neighbor)
```

---

## 3. CAP-N′ — Geometric Neighbor

### 3.1 能力编号

**CAP-N′** — Geometric Neighbor Discovery（与遗留 **CAP-N** 并存，默认 **OFF**）。

### 3.2 职责

| 允许 | 禁止 |
|------|------|
| 从粒子几何判定 PP 域内「几何邻接 / 近邻」 | 写 `bond_*` / `contact_*` / kn / ks / ft / active |
| 输出规范化 `CandidateList` | 调用 bond / contact 力核 |
| 记录 `dist`, `gap`, `lambda` | 混入 PC Interface（PROXY–FREE）判据 |
| 可选 `geom_rcut` 作搜索包络（性能） | 将 `geom_rcut` 单独当作物理邻接判据 |

### 3.3 输入（逻辑契约）

```text
IN:
  sphere_x/y/z[], sphere_radius[]
  sphere_motion_mode[]          # PP 域过滤（FREE–FREE 等）；不用于 PC
  neighbor_policy_geom          # CAP-N′ 专属枚举（§3.5）
  geom_rcut?                    # 可选；须与几何门组合
  geom_lambda_max?              # GEOM_LAMBDA 用
  geom_gap_max_R?               # GEOM_GAP_R 用（相对 R 的 k）
```

### 3.4 输出（逻辑契约）

```text
OUT: CandidateList
  pair: (id_a, id_b)  with id_a < id_b
  dist, gap, lambda     # lambda = dist / (Ri + Rj)
  flags = CAND_SRC_GEOM
  meta: neighbor_policy_geom_id   # 可追溯
```

**语义：** Candidate = **几何邻接提案**；**不等于**已建 Contact 或 Bond。

### 3.5 几何门策略（枚举 — 契约层）

| ID | 判据 | 用途 |
|----|------|------|
| `GEOM_TOUCH` | `gap ≤ ε_geom` | 近相切邻接；`ε_geom` 可远大于遗留 `gap_tol` |
| `GEOM_LAMBDA` | `λ ≤ λ_max` | 随机堆积邻接（Gap 诊断：λ≈1.005 起有对） |
| `GEOM_GAP_R` | `gap ≤ k·R` | 尺度化间隙门 |
| `GEOM_RCUT` | `dist ≤ rcut` | **仅搜索包络**；必须与上项之一 **组合** |

### 3.6 与遗留 CAP-N 的关系

| 项 | CAP-N（遗留） | CAP-N′（本 ADR） |
|----|---------------|------------------|
| 入口 | `neighbor_search_all_pairs` + `BOND_POLICY_CONTACT` | 新 API（名称实现时定） |
| 判据 | `gap ≤ proto_bond_gap_tol` | `GEOM_*` 显式策略 |
| 默认 | BR2 ON | **OFF** |
| flags | `CAND_SRC_CONTACT` | `CAND_SRC_GEOM` |
| 共存 | 保留；BR2 不改 | 可选并行研究 |

---

## 4. Candidate / ContactTable / BondTable 关系

### 4.1 三对象性质

| 对象 | 性质 | 生命周期 |
|------|------|----------|
| **CandidateList** | 几何邻接提案；无刚度、无 active | 建时一次（或显式 rebuild） |
| **ContactTable** | PP 接触交互拓扑；行 = 球对 + 接触参数草稿 | Contact Builder 写入；Law 步内读 |
| **BondTable** | PP 粘结拓扑；行 = 球对 + L0/kn/ks/ft/active | Bond Builder + `bond_create`；Law 步内读 |

建议 SoA 前缀（实现时遵守，4.0 前仅命名冻结）：

```text
/* Candidate: 已有 CandidateList */
pp_contact_*    /* Contact 表，独立于 bond_* */
bond_*          /* 现有 Bond 表；语义收窄为 PP-B 专用 */
```

### 4.2 不变量（新契约）

| # | 不变量 |
|---|--------|
| I1 | Candidate **不拥有** Contact / Bond 状态 |
| I2 | 同一 `(id_a, id_b)` 可在 Contact 与 Bond 表各有一行，**独立 active** |
| I3 | **打破** Phase 2 legacy 假设 `n_cand == n_bond`（全局不再成立） |
| I4 | Builder 对 Candidate 做 **子集选取**；Neighbor 不做二次物理门 |

### 4.3 数据流

```text
CAP-N′ → CandidateList (全集或几何门过滤后的 pair 集合)
              │
    ┌─────────┴─────────┐
    ▼                   ▼
policy_c 子集      policy_b 子集
    ▼                   ▼
ContactTable       BondTable
```

---

## 5. Contact Builder / Bond Builder

### 5.1 能力编号

| CAP | 名称 |
|-----|------|
| **CAP-Bld-C** | Contact Builder |
| **CAP-Bld-B** | Bond Builder |

### 5.2 共同输入

```text
CandidateList cands
BuildPolicyContact  policy_c
BuildPolicyBond     policy_b
Material/Law hints  # 仅草稿默认；非力积分
```

### 5.3 独立启用（冻结：是）

同一 Candidate 上，两 Builder **正交、可独立开关**：

| Contact Builder | Bond Builder | 产物 |
|-----------------|--------------|------|
| ON | OFF | `contact_num > 0`, `bond_num = 0` |
| OFF | ON | `bond_num > 0`, `contact_num = 0` |
| ON | ON | 双表非空；同 pair 可双行 |
| OFF | OFF | 仅 Candidate；无 PP 交互拓扑 |

### 5.4 Builder 二次门（与 CAP-N′ 分离）

Neighbor 负责「谁可能相邻」；Builder 负责「从 Candidate 中谁获得哪种交互拓扑」。

| Builder | 建立门（契约示例） | 说明 |
|---------|-------------------|------|
| **Contact** | `overlap > 0` **或** `gap ≤ gap_contact_build` | **建拓扑**门；可与步内 overlap 力门不同 |
| **Bond** | `gap ≤ gap_bond_build` **或** `λ ≤ λ_bond` | 可 **严于** CAP-N′（取 Candidate 子集） |

**冻结：** 合法小间隙 **可进 Candidate**（CAP-N′）；**不自动**进 Contact 或 Bond 表——各 Builder 自有子集策略。

### 5.5 BuildPolicy 枚举（契约占位）

```text
/* Contact Builder */
BUILD_CONTACT_FROM_CANDIDATE_ALL     /* 候选全建 Contact 行（草稿 inactive 由 policy 定） */
BUILD_CONTACT_OVERLAP_ONLY           /* 仅 overlap>0 建 Contact 行 */
BUILD_CONTACT_GAP_LE                   /* gap ≤ gap_contact_build */

/* Bond Builder */
BUILD_BOND_FROM_CANDIDATE_ALL        /* 候选全建 Bond 行 */
BUILD_BOND_TOUCH_ONLY                /* gap ≤ gap_bond_build（可 = 遗留 gap_tol 语义） */
BUILD_BOND_LAMBDA_LE                 /* λ ≤ λ_bond */

/* Legacy — 保留 */
BUILD_POLICY_LEGACY_BOND_1TO1        /* Phase 2：每 Candidate → 1 bond；CAP-N 路径专用 */
```

---

## 6. 三种拓扑组合与 Law 对齐

### 6.1 拓扑层（Builder 组合）

| 模式 | Contact Builder | Bond Builder |
|------|-----------------|--------------|
| **Contact-only** | ON | OFF |
| **Bond-only** | OFF | ON |
| **Contact+Bond** | ON | ON |

### 6.2 力层（Phase 3 Law — 已有，本 ADR 对齐）

| 拓扑模式 | 推荐 `proto_pp_interaction_law` | 契约 |
|----------|--------------------------------|------|
| Bond-only | `PP_LAW_BOND_LED` | 默认产品；BR2 不变 |
| Contact-only | `PP_LAW_CONTACT_ONLY` | **须**有 Contact 表或等价索引（现状缺口） |
| Contact+Bond | `PP_LAW_CONTACT_PLUS_BOND` | 力相加；表状态独立 |

### 6.3 Law 与 Builder 分离（冻结）

| 规则 | 内容 |
|------|------|
| L1 | 切换 Law **不得隐式**修改 Builder 输出 |
| L2 | 拓扑由 Builder **显式**建立；Law **只读**表施力 |
| L3 | Contact-only 拓扑 + `PP_LAW_BOND_LED` = **契约违规**（实现时应 gate） |

---

## 7. 合法小间隙：Candidate vs Contact vs Bond

```text
GEOM 合法 (overlap=0, λ≥1)
    │
    ├─ CAP-N′ (e.g. GEOM_LAMBDA)  →  可进 Candidate  ✅
    │
    ├─ Contact Builder            →  取决于 policy_c（可要求 overlap 或宽 gap）
    │
    └─ Bond Builder               →  取决于 policy_b（可保持严格相切）
```

| 问题 | 契约答案 |
|------|----------|
| 小间隙能否进 Candidate？ | **允许**（CAP-N′）；由 `GEOM_LAMBDA` / `GEOM_GAP_R` 等显式决定 |
| 与 Contact 的区别？ | Candidate = 邻接提案；Contact = 接触交互 **拓扑** + 步内 **力** 门 |
| 与 Bond 的区别？ | Bond 可有更严建立门；不必与 Candidate 1:1 |
| 能否靠调 `gap_tol` 解决？ | **禁止**作为本契约解法；`gap_tol` 属遗留 CAP-N，不是 CAP-N′ |

**证据锚点（只读）：** RSA_TOUCH `min_λ≈1.003` → BASELINE `n_cand=0`；`λ≤1.005` 诊断下 3–9 对。说明宽邻接是 **能力位** 问题，非参数微调。

---

## 8. PP Bond ⊥ PC Interface Attachment

### 8.1 隔离规则（冻结）

| # | 规则 |
|---|------|
| PC1 | `neighbor_search_interface_pairs` **不**并入 CAP-N′ Candidate 流 |
| PC2 | PC Projection / `pc_attach_*` **禁止**依赖 PP `bond_*` 存在 |
| PC3 | PP Bond 断键 **不**改变 PC Attachment `fail_mode` 或 valid 态 |
| PC4 | PC `PC_ATTACH_FAIL_NEVER` 与 PP `bond_check_break` **分表、分状态机** |

### 8.2 并行汇入（概念）

```text
┌─────────────────────┐     ┌──────────────────────────┐
│  PP: CAP-N′→C/B     │     │  PC: pc_attach_*         │
│  FREE–FREE 为主     │     │  PROXY–FREE / Projection │
└──────────┬──────────┘     └────────────┬─────────────┘
           │                             │
           └──────── coupling_step ──────┘
                         力链并行汇入 sphere_f / node_f
```

对齐：`docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md` §1、§5。

---

## 9. 断键后 Contact 回填 — Law / State Policy

### 9.1 归属（冻结）

**断键后 Contact 是否生效** 属于 **`PP_STATE_POLICY_*`（Law / State 层）**，**不属于** Neighbor / CAP-N′ / Builder 建时逻辑。

### 9.2 Bond 行状态

```text
BOND_ACTIVE ──bond_break──→ BOND_BROKEN   (吸收态，不回到 ACTIVE)
```

### 9.3 Contact 回填策略（枚举 — 契约层）

| Policy ID | 断键后行为 |
|-----------|------------|
| `PP_STATE_CONTACT_NEVER` | Contact 表不变；步内 Contact 力仅看 overlap（保守默认） |
| `PP_STATE_CONTACT_ON_BREAK_ENABLE` | 断键事件将该 pair 的 `contact_active` 置 ON（若行已存在） |
| `PP_STATE_CONTACT_ON_BREAK_CREATE` | 断键时若无 Contact 行，由 **State handler** 按策略补建 |
| `PP_STATE_CONTACT_ALWAYS_OVERLAP` | 每步仅 overlap 力；与 Bond 状态无关（≈现状 `pp_contact_compute_force`） |

### 9.4 状态机约束

| # | 约束 |
|---|------|
| S1 | CAP-N′ / Neighbor **不因**断键重跑 |
| S2 | Builder **不在**步内自动补行（除非 State handler 显式调用 `CONTACT_ON_BREAK_CREATE`） |
| S3 | 回填 = **运行时状态迁移**；不是重新发现邻接 |

### 9.5 PP 单 pair 状态图（契约）

```text
                    ┌─────────────┐
                    │  NoTopology │  仅几何
                    └──────┬──────┘
                           │ CAP-N′
                           ▼
                    ┌─────────────┐
                    │  CandOnly   │  小间隙可在此；≠ 已建 C/B
                    └──────┬──────┘
           ┌───────────────┼───────────────┐
           ▼               ▼               ▼
    ContactOnly        BondOnly       ContactBond
    (C-Builder)        (B-Builder)    (C+B)
           │               │               │
           ▼               ▼               ▼
    ContactForce      BondActive      BothActive
    (Law C)           (bond_create)   (双表 ACTIVE)
                           │               │
                           └───────┬───────┘
                                   │ bond_break
                                   ▼
                            BondBroken (+ optional Contact
                            per PP_STATE_POLICY_*)
```

---

## 10. 能力矩阵

| CAP | Phase 2–3 现状 | 本 ADR 冻结目标 | BR2 |
|-----|----------------|-----------------|-----|
| **CAP-N** | CONTACT + gap_tol 前筛 | **保留 legacy** | 继续用；不改 |
| **CAP-N′** | 未实现 | 几何邻接；`CAND_SRC_GEOM` | 不接；默认 OFF |
| **CAP-Bld-B** | `LEGACY_BOND_1TO1` only | 独立 Bond Builder 策略 | legacy 路径保留 |
| **CAP-Bld-C** | 无 Contact 表 | Contact Builder + `pp_contact_*` | 不接 |
| **CAP-PP-C** | O(N²) overlap；无表 | 读 ContactTable + Law（opt-in `consume_table`） | 默认仍 O(N²) |
| **CAP-PP-B** | bond 表 + Bond-led | 不变 | 默认 |
| **CAP-PP-State** | BROKEN；无回填 | `PP_STATE_POLICY_*` Capability PASS（默认 NEVER） | 产品默认 NEVER |
| **CAP-PC-J** | `pc_attach` 独立 | **保持独立** | 不变 |

---

## 11. 与 Phase 2 / Phase 3 Accepted 的关系

| 文档 | 关系 |
|------|------|
| `ADR027_Phase2_Neighbor_Builder.md` | **不推翻**；legacy 路径 = CAP-N + LEGACY_1TO1 |
| `ADR027_Phase3_PP_Interaction_Law.md` | Law 枚举 **保留**；本 ADR 补 **拓扑层** 缺口 |
| `ADR027_Capability_Framework.md` | 本 ADR 为 CAP-N′ / CAP-Bld-C / CAP-Bld-B / CAP-PP-State 的 normative 扩展 |
| `ADR027_PP_Neighbor_Gap_Diag_Result.md` | CAP-N′ 几何门的数据依据（只读） |

**回归纪律：** 凡使用 `bond_search_neighbor()` + `PP_LAW_BOND_LED` 的 driver，行为须与 Phase 2 Accepted **字节级等价**（直至显式执行令切换 CAP-N′）。

---

## 12. 后续实施门（非本 ADR 默认路径）

以下须 **另开执行令** 方可接入产品：

1. `coupling_step`：`pp_contact_compute_force` 读 `pp_contact_*` 表（非 O(N²) 全扫）
2. `bond_break.c` 调用 `pp_state_on_bond_break`
3. BR2 / 产品 driver **opt-in** 挂接 CAP-N′（默认保持 legacy CAP-N）
4. Phase C″ 几何上的契约矩阵回归（类似 Gap Diag）

### 12.1 已交付脚手架（2026-08-12）

| 文件 | 职责 |
|------|------|
| `include/pp_neighbor_geom.h` · `bond/neighbor_search_geom.c` | CAP-N′ 搜索 |
| `include/pp_contact_table.h` · `bond/pp_contact_table.c` | Contact 表 SoA |
| `include/pp_state_policy.h` · `interaction/pp_state_policy.c` | 断键 State stub |
| `bond/interaction_build_contacts.c` | Contact Builder |
| `bond/interaction_build_bonds.c` | Bond Builder 扩展策略 |
| `driver/driver_adr027_cap_nprime_contract_smoke.c` | 合成几何契约 smoke |

**Smoke PASS：** `SMALL_GAP` 下 `n_cand_geom=1` · `n_cand_legacy=0`；双 Builder 可独立产出不同 `n_contact`/`n_bond`。

**进阶证据（另节点）：** `docs/ADR027_CAP-N_Prime_Builder_Capability_Result.md` — Topology Builder Capability PASS。

---

## 13. 冻结检查清单

- [x] CAP-N′ 输入/输出/职责定义
- [x] Candidate / ContactTable / BondTable 关系与不变量
- [x] Contact / Bond Builder 可独立启用
- [x] Contact-only / Bond-only / Contact+Bond 组合
- [x] 合法小间隙与 Contact 语义区分
- [x] PP Bond ⊥ PC Attachment
- [x] 断键回填归属 Law/State，非 Neighbor
- [x] 能力矩阵与状态图
- [x] 不改默认、不接 BR2、不实现

---

*End of ADR027 CAP-N′ / Contact Builder / Bond Builder Contract Freeze.*
