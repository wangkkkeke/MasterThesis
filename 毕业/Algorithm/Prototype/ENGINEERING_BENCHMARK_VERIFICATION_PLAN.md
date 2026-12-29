# Engineering Benchmark Verification Plan

本文档回答一个问题：**Engineering Benchmark 阶段到底要证明什么？**

它不是 Brazilian / Mode I / Rock Cutter 各自的几何/材料/加载设计（那是
下一层，见"与 Brazilian 等具体算例的关系"一节），而是这三个算例**共同
必须回答**的四个通用问题（E1–E4），作为它们的统一底座。

**前置条件（已冻结，Engineering 阶段默认成立，不重新证明）：**

- Foundation（显式 FEM 核）：F0–F3 全部 PASS / FROZEN，见
  `PHASE0_EXPLICIT_FEM.md`。
- Prototype V2（共生耦合 + Bond Failure Engine）：P1–P4.2 全部
  PASS / FROZEN，见 `PROTOTYPE_V2_VERIFICATION_ROADMAP.md`。
- `docs/RegressionNotes.md`：记录了导致上述两条链路当前形态的关键设计
  决策与修复（RN-001–RN-007），Engineering 阶段如遇到看似"异常"的结果，
  先查此文档是否为已知现象（如 RN-003 SC 拓扑抗弯不足）。

Engineering Benchmark **不再验证**：Proxy 插值、Ghost Force、能量一致性、
单键断裂状态机——这些属于 Prototype V2 已闭环的职责。Engineering
Benchmark 验证的是：**在真实工程几何/加载下，已冻结的算法整体表现是否
物理合理、是否稳健**。

---

## 1. 冻结原则：先定义问题，再定义验收，再实现代码

以后所有 Engineering Benchmark（Brazilian / Mode I / Rock Cutter）一律
按以下顺序推进，不允许反过来（不允许"边写 Driver 边改验收标准"）：

```
Geometry
   ↓
Material
   ↓
Boundary
   ↓
Outputs
   ↓
Acceptance
   ↓
Coding
```

即：先把几何、材料、边界条件、需要观测的输出量、以及 PASS/FAIL 判据
全部写清楚并冻结，最后才动手写 Driver。这是 Prototype V2 阶段
（P1–P4.2）验证下来最重要的经验，也是本计划要延续的纪律。

**开发顺序（冻结）：**

```
① RegressionNotes.md                         已完成
        ↓
② Engineering Benchmark Verification Plan     本文档
        ↓
③ Brazilian Verification Design（E1–E4 具体化 + Geometry/Material/...）
        ↓
④ Brazilian Driver
        ↓
⑤ Brazilian Freeze
        ↓
⑥ Mode I
        ↓
⑦ Rock Cutter Verification Design  已冻结（`B5_CUTTER_VERIFICATION_DESIGN.md`；双轨）
        ↓
⑦b B5-E Exploratory（E0→E3）     **ALLOWED**（`Result/B5E_*`；非正式 PASS）
        ↓
⑧ Rock Cutter Formal Driver        **B4 `kn/ks/Ft` 锁定后**（`Result/B5_*`）
```

---

## 2. 四个通用问题（E1–E4）

### E1 Crack Initiation（裂纹起裂）

**回答：** 裂纹是否在理论预期的位置起裂。

**输出：**
- `first_break_id` / `first_break_step`
- `first_break_position`（坐标）

**判据（在③具体化时冻结）：** 实测起裂位置与理论预期位置（如
Brazilian 圆盘的加载直径中心线）之间的偏差在容差内。这一层直接复用
Prototype V2 P4.2 已验证的 Bond Failure Engine 能力（C0/C1：初始拓扑
正确、首断位置正确），Engineering 层只新增"理论预期位置是否符合工程
算例的物理预期"这一具体判据，不重新验证 Engine 本身是否会误判/漏判。

---

### E2 Crack Propagation（裂纹扩展）

**回答：** 裂纹路径是否物理合理。

**输出：**
- Crack path（按 P4.2 已验证的拓扑演化数据，扩展到具体几何坐标）
- VTK（`BondState` ACTIVE/BROKEN 着色，标准输出，延续 P4.2 的 C4 惯例）

**判据（在③具体化时冻结）：** 裂纹路径与解析解/经典实验/参考文献
（如 Brazilian 劈裂沿加载直径方向）的几何一致性，允许的偏差范围。
本层直接复用 P4.2 已验证的单调失效（C2）与拓扑演化（C3）能力，
Engineering 层只新增"路径几何是否符合工程算例预期"这一具体判据。

---

### E3 Structural Response（整体力学响应）

**回答：** 整体力—位移响应是否合理。

**输出：**
- Force-Displacement 曲线
- Peak Load（峰值荷载）

**判据（在③具体化时冻结）：** 与既有 Acceptance B 一致的三模型对照
（Pure DEM `B0` / Pure FEM `B1-Ref` / Symbiotic，误差 ≤ 20%，详见
`PHASE4_BENCHMARK.md` / `ACCEPTANCE_ROADMAP.md`），不在本文档重复展开
具体数值。

---

### E4 Engineering Robustness（工程稳健性）

**回答：** 结果不是"一次侥幸成功"，而是在参数扰动下保持稳定。

**扰动维度：**
- mesh（FEM 网格密度）
- particle size（DEM 颗粒尺寸/拓扑）
- `gap_tol`（Contact Bond 容差，见 RN-005）
- `dt`（时间步长）
- loading rate（加载速率）

**输出：** 上述每个维度做一次敏感性扫描，报告 E1–E3 的关键指标
（起裂位置、路径、峰值荷载）随参数变化的波动范围。

**判据（在③具体化时冻结）：** 关键指标在合理参数范围内的波动幅度
在容差内（例如峰值荷载波动 ≤ 某百分比），不要求逐参数精确复现，
只要求"定性结论不随参数扰动翻转"。

**说明：** E4 在 Brazilian 完成后可直接被 Rock Cutter 复用（同一套
敏感性扫描方法论，不需要重新设计）。

---

## 3. 与 Brazilian / Mode I / Rock Cutter 等具体算例的关系

E1–E4 是**通用问题模板**，三个算例各自在下一层（③ Verification
Design）把它们具体化：

| 算例 | E1 起裂 | E2 扩展 | E3 结构响应 | E4 稳健性 |
|------|---------|---------|--------------|-----------|
| **Brazilian** | 加载直径中心线附近起裂 | 沿加载直径方向劈裂 | 峰值荷载（间接拉伸强度） | mesh/particle/gap_tol/dt 扫描 |
| **Mode I** | 预制缺口尖端起裂 | 沿预制缺口方向扩展；重点关注 Interface 是否影响扩展路径 | 力-位移/SIF（后置，非本轮重点） | 复用 Brazilian 已验证的扫描方法论 |
| **Rock Cutter** | 刀尖下方 DEM mask 内 `first_break` | 破坏区向自由面扩展；同类剥落机制 | `F_peak`、`E_{F-δ}`（刀总反力） | 不进首轮 PASS；后置复用 Brazilian 扫描 |

三个算例分别回答的核心问题不同（与 Prototype V2 "每一层对应一个唯一
问题"的原则一致）：

- **Brazilian**：Failure Engine 在经典解析可对照算例上的表现是否正确。
- **Mode I**：共生算法（Interface）是否会影响裂纹传播路径——这是
  Engineering 阶段第一次真正检验"共生"本身对破坏行为的影响，而不只是
  检验 Failure Engine 的正确性。
- **Rock Cutter**：ADR025 能否把刀下局部破碎区嵌入 FEM 远场（二维压入最小模型；滚动 / 温度后置）。

---

## 4. 下一步

B5 设计已冻结（双轨）：**Formal Verification = BLOCKED**；**B5-E = ALLOWED**。  
主线仍是 **B4 材料标定**。正式 `Result/B5_*` 在 B4 `kn/ks/Ft` 锁定前禁止 PASS。  
探索探针走 `Result/B5E_*`，不得宣称正式验收。

---

*End ENGINEERING_BENCHMARK_VERIFICATION_PLAN.md*
