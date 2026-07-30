# Brazilian Verification Design

把 `ENGINEERING_BENCHMARK_VERIFICATION_PLAN.md` 中的通用问题 E1–E4
具体化为 Brazilian（巴西劈裂）算例。按冻结顺序：

```
Geometry → Material → Boundary → Outputs → Acceptance → Coding
```

本文档只做设计，**不写代码**。全部参数在编码前冻结；如实现中发现某
参数必须通过标定确定（例如弱带 `Ft`），标定过程与结果本身要写进
Driver 的 `report.txt`，冻结时一并记录（与 B2 标定 `kn→E` 的先例
一致）。

---

## 0. 三模型对照约定（复用既有约定，不重新定义）

沿用 `PHASE4_BENCHMARK.md` / `ACCEPTANCE_ROADMAP.md` 已冻结的
**Acceptance B** 框架：

| 模型 | 内容 | 作用 |
|------|------|------|
| **B0** Pure DEM Reference | 整盘用 Contact Bond DEM 填充 | 破坏行为对照底座 |
| **B1-Ref** Pure FEM Reference | 整盘用连续 FEM 填充（无断裂模型，`F4 Mohr-Coulomb` 后置） | 结构响应对照底座（仅到起裂前有效，见 E3 说明） |
| **Symbiotic** | FEM + DEM + InterfaceBond（本设计的主体） | 待验证对象 |

`Symbiotic vs B0` 误差 ≤ 20%（沿用既有 Acceptance B 判据）。
`B1-Ref` 因不含断裂模型，只在**起裂前**的力-位移响应阶段用于交叉核对
E3，不参与 E1/E2（起裂/裂纹路径）的判据。

---

## 1. Geometry（几何）

**总体原则：延续 Prototype V2"最小可验证系统"的风格**——第一版 Brazilian
用薄圆盘（准二维，单层厚度，类似 P4.2 的 `NZ=1` 处理方式），不做真三维
圆柱，避免几何/网格复杂度掩盖 Failure Engine 本身的验证信号。

- 圆盘直径 `D`，厚度 `t`（出平面方向仅 1 层，`t` 远小于 `D`，只用于把
  面力换算成体力/换算张拉强度公式，不建三维厚度方向的网格细节）。
- **Symbiotic 拓扑**（复用 P3.1/P3.2 已验证的 FEM–DEM–FEM 夹层模式，
  只是把"直杆夹层"换成"圆盘夹层"）：
  - 沿加载直径（竖直方向，理论劈裂方向）取一条宽度为 `w` 的**中央
    DEM 条带**（Contact Bond，`BOND_POLICY_CONTACT`），条带边界为两条
    与加载直径平行的弦；
  - 条带两侧的两块弓形区域为 **FEM**（Tet4，线弹性）；
  - 两条 FEM–DEM 交界弦上，FEM 单元的 Proxy 球与 DEM 条带最外层颗粒
    之间生成 `InterfaceBond`（`distance <= interface_rcut`，与 P1–P3
    完全一致，不做任何修改）。
  - 选择"竖直中央条带"而不是"整盘 DEM"，是因为：巴西劈裂裂纹的理论
    路径就在这条带内，让 Bond Failure Engine 只需要覆盖裂纹可能出现的
    区域，两侧承压区仍用 FEM（不需要断裂），复用度最高、风险最低。
- **B0（Pure DEM Reference）**：整盘用 Contact Bond DEM 填充（同样的
  颗粒尺寸/材料），不含 FEM/Interface。
- **B1-Ref（Pure FEM Reference）**：整盘用连续 FEM 填充，不含
  DEM/Interface/断裂。

**待编码阶段确定（不影响本设计冻结）：** 具体 `D`、`t`、`w`、颗粒/网格
尺寸的数值，将参照 B2 已冻结的 `spacing=0.005m` 量级，在 Driver 中给出
并写入 `report.txt`；本设计只冻结几何**拓扑**（中央 DEM 条带 + 两侧
FEM + 双 InterfaceBond 弦），不冻结具体尺寸。

---

## 2. Material（材料）

**默认复用 `PHASE4_BENCHMARK.md` 已冻结的参数集**（"Parameter freeze
(after B2)"一节），除非本算例明确需要偏离并在 Driver 报告中写明理由：

| 符号 | 值 | 备注 |
|------|-----|------|
| E | 60 GPa | 连续体（FEM 与 B0 的等效值一致） |
| ν | 0.20 | 连续体 |
| ρ | 2000 kg/m³ | |
| spacing | 0.005 m（量级参考） | DEM 颗粒间距 |
| kn | E × spacing（**FROZEN**，沿用 B2 标定） | Contact Bond / InterfaceBond 法向刚度 |
| kt | 0（deferred，沿用既有约定） | |

**新增（Brazilian 专属，需标定）：**

- 中央 DEM 条带内 Bond 的 `Ft`（拉断阈值）：不直接假设数值，需通过
  **标定**使其对应一个合理的等效抗拉强度 `σt`（岩石类材料典型
  量级，具体数值待标定时给出参考文献/量级依据），标定方法与 B2
  "kn → E"标定同构：先用简单模型（如单条 Bond 链的拉伸）反推
  `Ft(σt, spacing, ...)` 的换算关系，再在 Driver 中做一次核对性
  单调加载扫描确认触发行为符合预期（类比 P4.2 中"确保加载范围内能
  触发弱带断裂但不误触发强带"的做法，但这里没有"强带"，只有一个
  统一标定的 `Ft`）。
- `gap_tol`：不写死为 0，沿用 RN-005 约定，取 `1.0e-6 * R`。

---

## 3. Boundary（边界 / 加载）

**加载方式：** 经典巴西圆盘的对径压缩，简化为直接对圆盘上下两个小
接触区域的颗粒/节点施加运动学边界条件（不单独建模刚性压头与圆盘的
接触力学，与 Prototype V2 一贯的"运动学驱动优先"风格一致，避免引入
额外的接触算法复杂度）：

- **下方接触区**：`BC_FIXED`（固定参考点）。
- **上方接触区**：`BC_PRESCRIBED_DISPLACEMENT`，沿竖直方向（加载直径
  方向）缓慢斜升的位移，斜升速率满足准静态条件（复用 F2.5/F2.6/P3.1
  已验证的"动理学阻尼 + 相对动能/残余力组合收敛判据"方法论，不重新
  发明收敛判据）。
- 圆盘其余边界：自由（`BC_FREE`），不施加多余约束。
- 接触区范围（多大的弧/弦算作"接触区"）：留待编码阶段按颗粒/网格
  尺寸具体确定，本设计只冻结"运动学驱动、非接触力学模拟"这一原则。

---

## 4. Outputs（输出，对应 E1–E4）

| 检查项 | 输出量 | 数据来源 |
|--------|--------|----------|
| **E1** Crack Initiation | `first_break_id`、`first_break_step`、`first_break_position`（坐标） | 复用 P4.2 的 C0/C1 统计方式 |
| **E2** Crack Propagation | 逐步 `broken_count`/`new_breaks`/`largest_cluster`/`cluster_count`；裂纹路径坐标序列；VTK（`BondState` 着色） | 复用 P4.2 的 C2/C3/C4 统计与导出方式 |
| **E3** Structural Response | Force-Displacement 曲线（反力 vs 上压头位移）；`Peak Load` | 反力取上/下接触区节点+颗粒合力，方法同 P3.1 的牵引力统计 |
| **E4** Engineering Robustness | 对 mesh 密度、颗粒尺寸、`gap_tol`、`dt`、加载速率分别做敏感性扫描，报告 E1（起裂位置偏差）/E3（Peak Load 波动）随参数变化的范围 | 类比 F2.5 的参数扫描方法（`sweep.csv` + `report.txt`） |

统一输出目录（沿用既有约定）：

```
Result/B4/
    curve/    force_displacement.csv, crack_history.csv
    log/      report.txt, VERIFICATION_LOCKED.txt
    vtk/      crack_STEP_bonds.vtk（标准输出，同 P4.2 惯例）
```

`B0`、`B1-Ref` 各自独立跑一遍，输出到 `Result/B0/`、`Result/B1-Ref/`，
供 E3 对照使用。

---

## 5. Acceptance（判据）

| 检查项 | 判据 |
|--------|------|
| E1 | 实测 `first_break_position` 与理论预期（加载直径中心线附近）的偏差在容差内（具体容差待编码阶段结合几何尺寸给出，如"偏离中心线角度 ≤ 某阈值"） |
| E2 | 裂纹路径与加载直径方向的偏差角在容差内；`largest_cluster` 单调不增（复用 P4.2 C3 判据）；`heal_events=0`（复用 P4.2 C5 判据，网络级永不愈合） |
| E3 | `Symbiotic` 的 Peak Load（换算抗拉强度 `σt=2P/(πDt)`）与 `B0 Pure DEM Reference` 误差 ≤ 20%（沿用既有 Acceptance B 判据）；起裂前的力-位移响应与 `B1-Ref Pure FEM Reference` 交叉核对（无严格误差阈值，作为参考） |
| E4 | 扫描范围内，E1 起裂位置定性结论不翻转（始终在中央 DEM 条带内起裂）；E3 Peak Load 波动幅度在容差内（具体数值待编码阶段给出） |

**不作为本轮判据（明确排除，避免范围蔓延）：**
- 不要求裂纹形态与真实岩石实验照片的像素级吻合；
- 不引入 `F4 Mohr-Coulomb` 或其他更复杂本构；
- 不建立刚性压头-圆盘的接触力学模型；
- 不在本轮做真三维厚度方向网格细化研究（留给后续，如有需要）。

---

## 6. 下一步

本设计冻结后，进入 **④ Brazilian Driver** 编码阶段：先实现几何生成
（中央 DEM 条带 + 两侧 FEM + 双 InterfaceBond 弦），复用已冻结的
Contact Bond（RN-001/RN-005）、InterfaceBond（P1–P3 未改动）、Bond
Failure Engine（P4.1/P4.2 未改动）与运动学边界驱动（`boundary.h`，
G6-3 起沿用），只新增几何生成与 Brazilian 专属的输出/判据统计代码。

---

*End BRAZILIAN_VERIFICATION_DESIGN.md*
