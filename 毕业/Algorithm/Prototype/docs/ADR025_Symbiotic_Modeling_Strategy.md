# ADR025 — Symbiotic Modeling Strategy（D3）

**类型：** Architecture Decision Record  
**状态：** **Accepted — Frozen roadmap**（2026-08-04）  
**范围：** 项目交付 D3「共生耦合」+ 论文预分区局部共生 + Prototype 演进  
**不替代：** ADR024（颗粒起源）、ADR016（加载）、ADR011（身份）  
**逻辑位置：** ADR024 / ADR011 之后的 **域划分与同部件共生** 策略层  

---

## 0. One-line freeze

> **D3 默认形态 = 远场纯 FEM + 局部 DEM 子域 + 界面 Proxy Layer；运动学 Mapping 后接 InterfaceBond；全盘 G0 仅作 Baseline 对照，不作共生交付主形态。**

---

## 1. Project anchors（normative）

| Source | Requirement |
|--------|-------------|
| 附件2 交付 | D3 共生代码 → 中国地质大学（武汉） |
| 附件4 定义 | 同部件分区 FEM/DEM；界面虚球；虚球运动由 FEM 决定；主要靠颗粒键协调 |
| 验收 2.6.2 | 同模型 FEM+DEM；可破碎；vs **纯 DEM** 偏差 ≤**20%**；巴西 / 滚刀（简易） |
| 验收 2.1.5 | 悬臂梁大位移；vs 商业件位移 ≤**10%** |

**三分耦合勿混：**

| 模式 | 交付倾向 | D3 是否主路径 |
|------|----------|----------------|
| 分区 | 南大 | 否（不同部件接触） |
| **共生** | **地大 D3** | **是** |
| 自适应 | 地大 D4 | 否（并行/另交付，见 ID **A0**） |

---

## 2. Work-item taxonomy（F / S / R / A）— frozen IDs

引用时只用 **编号**（如「S2 完成」= InterfaceBond）。

### F — Explicit FEM

| ID | Name | Criterion |
|----|------|-----------|
| **F0** | FEM kernel | 四面体显式、线弹、可积分 |
| **F1** | Cantilever acceptance | 大位移 > 2×截面；vs 商业 **≤10%** |

### S — Symbiotic（D3 core）

| ID | Name | Notes |
|----|------|--------|
| **S0** | Geometry / domain mask | FEM 远场 · DEM 子域 · Interface 区；**形状不锁死**（巴西默认条带仅为实例） |
| **S1** | **Proxy Layer（界面层，最小实现）** | 不写死「仅一层」；可 1+ 层 / 可变厚度；**S1 = 最小可运行 Proxy Layer** |
| **S2** | InterfaceBond | 虚球 ↔ 真实 DEM 键；可断 |
| **S2.5** | **Motion / force Mapping** | FEM Node → Proxy → DEM：**插值、力回传、运动**独立验收节点 |
| **S3** | **Local DEM subdomain** | 有厚度的 DEM 体；巴西算例默认 **条带** 实例；Mode I / 滚刀等可换 mask 形状 |
| **S4** | Fracture observables | first break / broken_ratio / 裂纹 VTK / P–u |
| **S5** | vs pure DEM ≤20% | 同硬件配置；峰值/破裂压力等 |
| **S6** | Brazilian symbiotic case | 主验收算例（地大） |
| **S7** | Cutter 2D indentation（optional） | 设计已冻：`B5_CUTTER_VERIFICATION_DESIGN.md`；Formal=BLOCKED（等 B4）；B5-E=ALLOWED（`B5E_*`，非正式 PASS）；不堵 D3 主线 |
| **S8** | MxSim I/O packaging | 产品栈；Prototype 报告可作算法备份 |

### R — Research increments（thesis, not project minimum）

| ID | Metrics |
|----|---------|
| **R1** | Local vs global efficiency: **CPU · Contact pairs · Bond count · Memory** |
| **R2** | Ghost force / energy / wave at interface |

### A — Adaptive (boundary)

| ID | Role |
|----|------|
| **A0** | FEM→DEM 在线转化；**不**占用 D3 默认路径 |

---

## 3. Default morphology（D3）

```text
Far field        pure FEM          (no spheres when fully enforced)
Interface zone   Proxy Layer       (kinematic from FEM; depth ≥ min implementation)
DEM subdomain    FREE + internal bonds   (thickness ≥ process zone; Brazilian default = strip)
Mapping          FEM Node → Proxy motion; force return DEM/Proxy → FEM nodes
Bond             InterfaceBond Proxy ↔ DEM  (+ DEM internal bonds)
```

**假完成（明确不算 D3 通过）：**

- 仅全盘 G0 出裂纹  
- 仅虚球、无 DEM 子域厚度  
- 有条带但无 Proxy Layer / 无 Mapping  
- 用自适应巴西顶替共生条目  

---

## 4. Geometry Mask vs no-sphere far field（two steps）

| Step | What | Why |
|------|------|-----|
| **阶段1** | **Geometry Mask** 可用（分区元数据；可见可视化 mask） | 依赖正确；邻居/Bond/输出暂可仍兼容全盘容器 |
| **阶段1.5** | **远场真正无球**（删除或禁止生成） | 降低对 G0 基础设施的一次性冲击 |

禁止将「Mask」与「立刻清空远场球」绑成单 commit 硬切。

**S0 措辞：** 支持远场无球（Mask 能力）→ 再执行无球；**不是**「阶段1 必须已经删光远场球」。

巴西：mask 实例 = 中部条带。  
Mode I / 圆孔 / 滚刀：换 mask 几何，**不**改 ADR025 主策略。

---

## 5. Phased execution（revised, frozen）

```text
阶段0   Semantics freeze（本 ADR + 基线命名）
  ↓
阶段1   F1 悬臂梁验收（显式 FEM 前置）
  ↓
阶段2   S0 Geometry Mask（+ 巴西条带实例定义）
  ↓
阶段2.5 S0 完成态阶段1.5：远场无球 enforcement
  ↓
阶段3   S1 Proxy Layer  +  S2.5 Mapping（插值/力回传/运动）
  ↓
阶段4   S2 InterfaceBond
  ↓
阶段5   S3 局部 DEM 子域体填充（重叠门仍 ADR024）
  ↓
阶段6   Loading → Elastic on symbiotic geometry
  ↓
阶段7   S4 + S6 巴西破碎观察
  ↓
阶段8   S5 vs br2_dem ≤20%
  ↓
阶段9   R1/R2 论文增量；S7/S8 按需
```

**闭环链（论文/报告叙述用）：**

```text
FEM (F1) → Mapping (S2.5) → InterfaceBond (S2) → DEM subdomain (S3) → Brazilian (S6/S4/S5)
```

---

## 6. Chapter mapping（thesis）

| WBS | Chapter role |
|-----|----------------|
| F1 | Ch2/Ch4 动力学精度 |
| S0–S2.5–S2–S3 | Ch3 方法（预分区局部共生） |
| S4–S6 | Ch5 巴西验证 + 附件 ≤20% 句 |
| R1 | Ch5.4 / 创新点3 效能（含 Memory） |
| R2 | 拉伸杆 / 界面稳定性（可选前置算例） |
| A0 | 附录 / 与 D4 边界说明 |

---

## 7. Prototype entrypoints（naming freeze）

| Target | Role | Result root (suggested) |
|--------|------|-------------------------|
| **`br2_g0`** / `br2`→`br2_g0_f` | **Baseline-G0** 全域 ADR024 对照 | `Result/BR2_G0*` |
| **`br2_strip`** | **D3 共生主线** | `Result/BR2_Strip*` |
| **`br2_dem`** | **纯 DEM** 对照（S5） | `Result/BR2_DEM*` |
| `br2_f` | Historical BC LEGACY | `Result/BR2_F` never overwrite |

**禁止** 新名 `br2_g0_strip`（G0 与 Strip 语义混叠）。  
G0 = 全域 baseline；Strip = 局部 D3。彻底分开。

---

## 8. Relation to ADR024

- 局部 DEM 子域内：仍 **Extractor → pack → Clip DELETE → freeze → overlap=0**。  
- 默认 **不开 BC**。  
- 不覆写 `Result/BR2_F` / 不强制 G0 与 D3 数值身份相同。  

---

## 9. Status

```text
ADR025     ACCEPTED — Frozen roadmap (2026-08-04)
Parent     Project D3 + KnowledgeSummary 预分区共生
Children   Drivers: br2_strip, br2_dem; interface modules; Brazilian case

Stage-1 F1 (2026-08-04 run):
  make adr025_f1 → Result/ADR025_F1/
  F1.1 Foundation  PASS  (Stage-1 close / S0 unblocked)
  F1.2 |u|>2h      FAIL  (peak~6.7e-3 < 2e-2; tet locking)
  F1.3 vs ref≤10%  PENDING (no commercial CSV yet)
  Project Accept A OPEN (parallel; not Stage-2 blocker)

Stage-2 S0 (2026-08-04 run):
  make adr025_s0 → Result/ADR025_S0/
  Geometry Mask API + Brazilian strip instance PASS
  DEM/FAR_FEM/INTERFACE zones present; sphere delete NOT done

Stage-2.5 (2026-08-04 run):
  make adr025_s25 → Result/ADR025_S25/
  Far-field no-sphere PASS: 282→112, FAR=0 OUT=0 DEM=112 overlap=0
  API: sphere_clip_to_mask(keep DEM|INTERFACE)

Stage-3 (2026-08-04 run):
  make adr025_s3 → Result/ADR025_S3/
  S1 Proxy Layer PASS (proxy=36 free=76; shell-orphan WARN=38)
  Map motion PASS (pos/vel err=0)
  Map force PASS (sum conservation ~1e-16)
  API: sphere_proxy_layer.c + existing proxy_update / force_mapping

Stage-4 (2026-08-04 run):
  make adr025_s4 → Result/ADR025_S4/
  InterfaceBond PASS: n_iface=106, IB1–IB5 all PASS, breaks=34
  Uses bond_search_interface + bond_force + bond_check_break

Next code  Stage 5–6 local DEM body densify / Loading–Elastic on strip (S3/S6)
```

---

## 10. One-line record

> **同一部件内：远场 FEM、局部 DEM 子域、Proxy Layer + Mapping + InterfaceBond；条带只是巴西默认 mask；先 Mask 后远场无球；F1 前置；全盘 G0 仅对照。**
