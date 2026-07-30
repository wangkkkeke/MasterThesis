# ADR010 — Continuous Domain

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted**（Prototype v0.1 Architecture Baseline）  
**迁移验证：** **PASS with inherited legacy issue L-001**（2026-07-23）  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/ADR010_ContinuousDomain.md`

**取代：** ADR009 中关于全域布球 / Mesh / Zone / 连续体定义的部分。  
**索引：** `ADR_INDEX.md`  
**遗留问题：** `LEGACY_L001_DuplicateSpherePairs.md`（Deferred；非 Global 引入）  
**验证记录：** `../Result/SPHERE_VTK_AUDIT/ADR010_VERIFICATION.md`

---

## 一句话决策

Input（Geometry / Material / Zone / Mesh）只定义**哪里存在连续体**；  
Sphere 覆盖整个几何域；**本 ADR 不定义 Proxy / Free 身份。**

---

## 职责边界

| 本 ADR 负责 | 本 ADR 不负责 |
|-------------|---------------|
| 几何域上全域生成 Sphere | `MOTION_PROXY` / `MOTION_FREE` |
| Zone/Mesh：何处有连续体 tet、何处无 | Bond / Wall / Contact 策略 |
| Continuous Domain 的输入表达 | Solver 时序（见 ADR005） |

**禁止：** `Region → Mode`（Region/Zone 是输入，不是运行时身份）。

---

## 决策细则

### 1. Sphere 生成域

- 生成域 = 试样几何（如巴西盘：`x²+y² ≤ (Rd−R)²`，平面/厚度约定不变）。
- 耦合主路径废除以 `SPH_X_HALF` 裁剪的 strip 生成作为唯一主生成器。
- Strip 生成器可保留为 **legacy / 回归对照**，不得称为 Continuous Domain 主路径。

### 2. Continuous Domain 的 Input 表达

Continuous Domain = 用户通过 Mesh/Zone 声明的**有连续体支撑的空间**。

Prototype v0.1 默认（与当前 Brazilian 耦合网格实践一致）：

- 连续体 Zone：导入 FEM tet（如 Physical `{1,3}`）。
- 离散空洞 Zone：不导入 tet（如 Physical `2` 跳过）→ **无连续体**。

可选另一 Input 路线（不锁死，需单独验收）：

- 离散 Zone 仍导入 tet 并带 DEM 标签——仅表示网格携带，**仍不在本 ADR 内规定 Sphere Mode**。

### 3. 与下游 ADR 的接口

- 向 **ADR011** 提供：几何上的球集合 + 连续体可用性查询所需的 Mesh/Zone 数据。
- 不向 Solver 直接输出身份。

---

## 明确非目标

- 不改 `kn` / packing / `dt` / wall 半角 / SYNC。
- 不把“扩大 `SPH_X_HALF`”等同于完成本 ADR。
- 实现须另行明确下令；本 Accepted 仅冻结架构职责，不自动授权改代码。

---

## 验收门禁（编码后）

1. 全域球覆盖试样几何 bbox（非仅 `|x|≤SPH_X_HALF`）。
2. Mesh/Zone 文档或日志能区分：连续体 Zone vs 无 tet 空洞。
3. 本阶段输出中**不出现**“因 Region 标签而设定的 Mode”。

---

## 迁移验证结论（2026-07-23）

**判定：PASS（Accepted with inherited legacy issue L-001）。**

证据：`Result/SPHERE_VTK_AUDIT/{strip_snapshot,global_audit,compare_strip_vs_global.txt}`。

| 项 | Strip | Global | 判定 |
|----|-------|--------|------|
| Total | 185 | 331 | 生成域扩大 |
| Proxy / Free | 80 / 105 | 226 / 105 | Free 不变 → Identity 未偷改 |
| Host hit / miss | 80 / 105 | 226 / 105 | 新增球落入连续体 |
| bbox_x | ±0.020 | ±0.045 | 覆盖接近 Rd=0.05 |
| components | 1 | 1 | 连通 |
| nn_mean | ~4.40e-3 | ~4.38e-3 | 排布策略未变 |
| dup_pairs | 4 | 4 | **L-001 Legacy**，非 Global 引入 |

职责已完成：Strip→Global 生成域迁移；Identity / Interaction / Solver / BR 未污染。
