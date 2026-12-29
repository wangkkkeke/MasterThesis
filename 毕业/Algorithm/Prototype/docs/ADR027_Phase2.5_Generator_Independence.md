# ADR027 Phase 2.5 — Generator Independence Verification

**状态：** **PASS**（Executed 2026-08-08）  
**结果报告：** `docs/ADR027_Phase2.5_Generator_Independence_Result.md`  
**产物目录：** `Result/ADR027_Phase2.5/`  

> 验证当 Sphere Geometry 改变时，  
> Neighbor → Candidate → Builder → Bond 链路是否仍然自动工作。

**不是：** 随机布球是否比规则更好 / packing density / Soft Contact 产品开发。

**目标（冻结，再收窄）：** 同上。  
**执行驱动：** `driver/driver_adr027_phase25_generator_indep.c`  
**PASSED：** provenance mid 一致；SC/RSA 自动拓扑；RSA 亦自动出键。  

---

# 以下保留计划原文（历史）

**原状态归档：** Planned → Ready for Execution（已执行）  

**状态（历史）：** **Planned → Ready for Execution（待下令）**  
**前置：** Phase 2 **Accepted**（Architecture Refactor PASS, Physics Semantics Frozen）  
**性质：** **验证** — 不是 RSA/Dense 产品开发，不是材料标定  
**禁止题外：** Soft Contact · PP Law 改造 · Projection · 改 force/break · 覆盖 `BR2_F`  

**目标（冻结，再收窄）：**

> **验证当 Sphere Geometry 改变时，  
> Neighbor → Candidate → Builder → Bond 链路是否仍然自动工作。**

**不是：**

> 随机布球是否比规则布球更好。

成功形态：

```text
Generator A  ──┐
               ├──► Neighbor → Candidate → Builder → Bond
Generator B  ──┘
```

中间三段 **backend 完全相同**。

---

## 0. 核心问题 / 非问题

| 是（验证） | 否（禁止混入） |
|------------|----------------|
| A 任意排列能否被 Neighbor 看到 | packing density 孰优 |
| Candidate→Builder 是否自动建键 | 峰值强度 / 裂纹路径 |
| 是否无须手写 pair / 无须改 Builder | 键数是否与 SC 相等 |
| 中间链路 provenance 是否一致 | Soft Contact 是否改善嵌入 |
| **A.** Generator 能否产生任意排列（本 Phase） | **B.** DEM packing 物理是否合理（后研） |

老师“更密 / 更小”中：**A ⊂ 本 Phase；B ∉ 本 Phase 成功条件。**

---

## 1. 控制变量

| 固定 | 可变 |
|------|------|
| 同一 mesh/域 | **仅**粒子坐标（Generator 类型） |
| 同一材料、gap_tol、rcut、默认 kn 草稿 | SC / RSA / Random / DenseRandom（允许选用，**不比优劣**） |
| 同一 Neighbor backend + Legacy Default Builder | — |
| `bond_create` / force / break | **禁止改** |
| driver 物理宏（验证驱动固定本 Phase 参数） | **禁止改 force** |

---

## 2. 路径追踪门（**硬门 · Pipeline Provenance**）

每个 case **必须**写出：

```text
generator_type
neighbor_backend
builder_backend
bond_create_backend
```

### 通过条件

| Case | 示例（中间三段必须跨 case 一致） |
|------|----------------------------------|
| SC | `generator=SC` · `neighbor=candidate_search` · `builder=legacy_default` · `bond_create=default` |
| RSA | `generator=RSA` · **同** neighbor/builder/bond_create |

### 必须 **FAIL**（禁止为跑通而）

- 直接绕开 Candidate 写 bond 表  
- packing 阶段生成 bond  
- 手动补 pair  
- RSA 路径偷偷走“未解耦旧支路”且不经 Candidate→Builder  
- 为 RSA 修改 Builder / force  

执行手段（实现时任选其一，须可读）：

- 固定日志标签：`[Provenance] generator=... neighbor=... builder=... bond_create=...`  
- 或 `report/pipeline_provenance.csv`  

**两路径中间 backend 字符串必须相等。**

---

## 3. 几何 / 拓扑报告字段

### 必填

```text
n_sphere
n_candidate
n_bond
n_active
min_lambda
overlap_pairs          # t≈0 pack verify
```

### 诊断（非 PASS 条件）

```text
coordination_number Z = 2 * N_bond / N_sphere
```

### 非法拓扑门（必须）

| 项 | 要求 |
|----|------|
| 自动生成键 | 是 |
| 非法 pair（越界 id） | 无 |
| 重复无向 pair | 无（Canonical `id_a < id_b`） |
| 人工 pair | 无 |
| 修改 Builder | 无 |

**键数允许随 Nsphere/排列变化** — **禁止**“SC 与 RSA 键数必须相等”。

---

## 4. 推荐执行顺序（已执行）

### Step 0 — 输出隔离

```text
Result/ADR027_Phase2.5/
    SC/
    RSA/
    compare_table.csv
    gates.csv
```

**禁止覆盖** BR2 基线结果目录。 **已遵守。**

### Step 1–3

SC / RSA 仅换 Generator；比较表与 provenance 见 **结果报告**。

---

## 5–9

见结果报告与历史检查清单。PASS 关闭 Phase 2.5。

*Soft Contact 仍禁止。*
