# Regression Notes

工程变更日志（Engineering Change Log）。记录 Foundation / Prototype V2
开发过程中发现的关键现象、根因、修复方式及其影响范围，供论文、答辩、
后续开发（Brazilian / Mode I / Rock Cutter）快速追溯。

统一模板：

```text
RN-XXX
Title
Date
Affected Module
Observed Phenomenon
Root Cause
Resolution
Regression Scope
Status
```

`Status` 固定为 `FROZEN`（表示该条目描述的问题已解决且不再变动；如后续
在同一模块发现新问题，另开新的 RN 编号，不修改旧条目）。

---

## RN-001

**Title**
Contact Bond replaces Distance Bond（DEM 建键规则重构）

**Date**
2026-07（Prototype V2 早期设计阶段）

**Affected Module**
`bond/bond_search_neighbor.c`, `mesh/proto_soa.c`（`proto_bond_policy`）

**Observed Phenomenon**
原始 Prototype（Distance Neighbor Prototype）中，DEM 内部 Bond 按
`distance <= rcut` 的距离邻域搜索生成，`rcut` 同时承担"性能优化半径"
与"理论建键判据"两个职责，物理意义不清晰，且不符合 Bonded DEM 的常规
做法（键应在颗粒初始接触时生成，而非按任意搜索半径生成）。

**Root Cause**
建键判据与邻域搜索性能优化耦合在同一个参数（`rcut`）上。

**Resolution**
引入 `BondPolicy` 抽象：
- `BOND_POLICY_DISTANCE`（保留，兼容旧驱动/旧结果）：`distance <= rcut`；
- `BOND_POLICY_CONTACT`（新默认）：`surface_gap = distance-(Ri+Rj) <=
  gap_tol` —— **初始化接触建键**。
`rcut_search` 保留，但仅作为邻域搜索的性能优化半径，不再是理论判据。
`InterfaceBond`（FEM-DEM 耦合）不受影响，仍为 `distance <= interface_rcut`。

**Regression Scope**
所有使用 `bond_search_neighbor()` 生成 DEM 内部 Bond 的 Driver（B1R、
B2、B2+、B3、CBV、P4.1、P4.2）。已完成 V1/V2 建键策略对照验证（结果见
下方 RN-006 相关讨论），确认 Contact Bond 本身正确，性能下降来自拓扑
改变而非建键算法错误。

**Status**
FROZEN

---

## RN-002

**Title**
Interface force_mapping cleared before fem_step()（DEM→FEM 力反馈失效）

**Date**
2026-07（P3.2 开发阶段）

**Affected Module**
`coupling/force_mapping_proxy_to_tet.c`，P3.2 主循环
（`driver_p3_2_interface_dynamic_continuity.c`）

**Observed Phenomenon**
P3.2-C（动态界面连续性）初次运行时，4 探针到达顺序检测 FAIL：应力波
未能正确传播进入右侧 FEM 段。

**Root Cause**
主循环中 `clear_node_force()` 在 `fem_step()` 之前被调用，把
`force_mapping_proxy_to_tet()` 刚写入节点的界面力清零，导致 DEM→FEM
的力反馈在每一步都被抹掉，FEM 侧感受不到 DEM 侧的作用力。

**Resolution**
移除主循环中该处多余的 `clear_node_force()` 调用，确保力映射的结果能
保留到 `fem_step()` 使用之后。

**Regression Scope**
P3.2；任何未来修改 Solver Loop 中 `DEM → Interface Mapping → FEM` 执行
顺序的改动都应重跑 P3.2 复核。

**Status**
FROZEN

---

## RN-003

**Title**
SC six-neighbour lattice bending deficiency（简单立方拓扑抗弯不足）

**Date**
2026-07（Contact Bond V1/V2 对照阶段）

**Affected Module**
DEM Packing 拓扑（Simple Cubic），B1R Benchmark

**Observed Phenomenon**
将 B1R 由 Distance Bond 切换为 Contact Bond 后，悬臂梁弯曲响应显著
偏软/偏差增大，一度怀疑是 Contact Bond 建键逻辑本身有误。

**Root Cause**
排查确认 Contact Bond 逻辑正确；性能变化的真实原因是 Simple Cubic (SC)
六邻居拓扑本身缺乏对角键提供的抗弯刚度贡献 —— 从
`distance<=rcut`（包含对角邻居）切换到"仅初始接触"（对 SC 格点即
仅最近邻、无对角键）后，等效弯曲刚度下降，这是**拓扑问题**，不是
**建键算法问题**。

**Resolution**
不在 Prototype 阶段修补（不引入对角 Bond 等特殊处理）。结论固定为：
"Contact Bond 已验证正确；SC Contact Bond 是否适合作为工程 DEM 拓扑，
留待 Brazilian / Rock Cutter 阶段结合不同颗粒拓扑（SC/FCC/Random
Packing）统一评估"。B1R 的验收目标相应调整（见 RN-006）。

**Regression Scope**
B1R 及所有以 SC 规则格点为 Packing 的弯曲类 Benchmark；后续 Brazilian /
Rock Cutter 选择颗粒拓扑时需重新评估。

**Status**
FROZEN

---

## RN-004

**Title**
Residual criterion != reaction equilibrium（准静态收敛判据与反力平衡
不等价）

**Date**
2026-07（F2.5 / F2.6 阶段）

**Affected Module**
F2 系列驱动的动理学阻尼（Kinetic Damping）收敛判据

**Observed Phenomenon**
F2.5 参数扫描中，部分高长细比（L/H）工况反力误差异常大（远超单纯剪切
锁死可解释的范围），一度怀疑是求解器 Bug。

**Root Cause**
F2.5 使用的"动理学阻尼 + 较松收敛阈值"过早判定收敛：加载 ramp 相对
结构自振周期偏快，收敛判据（残余力）满足时系统实际尚未达到真正准静态
平衡，导致反力被在错误时刻采样。即：**残余力收敛 ≠ 反力已平衡**，
两者在欠采样/欠松弛条件下可以不同步。

**Resolution**
新增 F2.6（Quasi-static Convergence Audit）单独诊断：改进收敛判据为
相对动能 + 残余力范数组合判据，并在收敛后按结构第一阶周期 T1 的
2.5 倍继续自由衰减以验证反力不再漂移。确认反力误差主因是加载/收敛
参数设置不当，而非求解器错误；F2 的剪切锁死结论（98.7% 误差主因）
维持不变。

**Regression Scope**
F2.5、F2.6；后续所有依赖"动理学阻尼收敛"判定准静态平衡的
Driver（P3.1 等）沿用 F2.6 确认过的组合判据。

**Status**
FROZEN

---

## RN-005

**Title**
Contact gap tolerance introduced（`gap_tol` 由硬编码 0 改为数值容差）

**Date**
2026-07（Contact Bond 设计冻结阶段 / P4.2 实现阶段复现）

**Affected Module**
`mesh/proto_soa.c`（`proto_bond_gap_tol`），`bond/bond_search_neighbor.c`

**Observed Phenomenon**
设计阶段：`gap_tol` 理论上应为 0（"初始接触"即 `surface_gap<=0`），但
如果直接硬编码为 0.0，数值上属于脆弱的"恰好相等"判据。
P4.2 实现中实测复现：`gap_tol=0` 时，理论上恰好相切
（`distance==2R`）的球对因 `sqrt()` 计算引入的浮点round-off，
`surface_gap` 可能是一个略大于 0 的极小正数，导致该键被错误跳过，
产生了不该出现的网络断裂（P4.2 首次运行 `cluster_count=8`，而不是
预期的 1）。

**Root Cause**
理论判据 `surface_gap<=0` 在浮点数值实现下是脆弱的精确相等比较。

**Resolution**
`gap_tol` 不写死为 0，而是保留为可配置的数值参数
（`proto_bond_gap_tol`），理论默认值为 0，但实现/驱动可按需设置为
一个极小正容差（约定写法 `1.0e-6 * R`），吸收浮点误差而不改变"初始
接触建键"的理论含义。

**Regression Scope**
所有使用 `BOND_POLICY_CONTACT` 的 Driver（P4.2 等）；建议后续新增
Contact Bond 驱动时默认设置 `proto_bond_gap_tol = 1.0e-6 * R`，不要
依赖默认值 0.0。

**Status**
FROZEN

---

## RN-006

**Title**
B1R acceptance changed from tip accuracy to Interface Continuity
（B1R 验收目标调整）

**Date**
2026-07（Contact Bond V1/V2 对照 + Phase 3.5 审计阶段）

**Affected Module**
B1R Benchmark 验收标准定义（`PHASE4_BENCHMARK.md`）

**Observed Phenomenon**
在 Contact Bond 切换后，B1R（悬臂梁）梁端精度显著下降（见 RN-003：SC
拓扑抗弯不足所致），若仍以"梁端位移精度"为验收标准，B1R 会被
错误地判定为回归失败。

**Root Cause**
B1R 最初的验收目标（梁端精度对标解析解/Abaqus）隐含假设了 DEM 拓扑
足以提供正确的抗弯刚度，但这一假设在切换到 Contact Bond + SC 拓扑后
不再成立，而这属于"拓扑适用性"问题，不是"共生耦合正确性"问题。

**Resolution**
将 B1R 的主要验收目标由"梁端精度"调整为"**Interface Continuity
Verification**"（界面连续性验证），即验证 FEM-DEM 耦合在给定拓扑下
是否正确传递位移/力/能量，而不对具体拓扑下的整体结构精度设阈值。
SC Contact Bond 在梁弯曲中的适用性问题不冻结，留待 Brazilian / Rock
Cutter 阶段结合不同颗粒拓扑统一评估。

**Regression Scope**
B1R；`PHASE4_BENCHMARK.md` 中 B1R 定义；P3.1/P3.2 复用 B1R 拓扑但采用
独立的连续性判据（不依赖 B1R 的旧验收标准）。

**Status**
FROZEN

---

## RN-007

**Title**
Ghost Force verification separated from Interface Continuity
verification（Ghost Force 检查独立拆分）

**Date**
2026-07（P2 / P3.2 验证矩阵设计阶段）

**Affected Module**
`driver_p2_interface_coupling.c`, `driver_p3_2_interface_dynamic_continuity.c`

**Observed Phenomenon**
若只在"有载荷"的工况下检查界面连续性，无法排除"虚假力"
（Ghost Force：零位移或刚体运动下由插值/映射误差产生的非物理力）
对连续性指标的污染，二者的误差来源无法区分。

**Root Cause**
连续性误差和虚假力误差如果混在同一个 Case 里报告，出现偏差时无法
定位是"传递不连续"还是"存在虚假力"。

**Resolution**
在验证矩阵中将 Ghost Force 检查拆成独立的最小 Case（零位移、刚体
平移/旋转），与真正加载工况下的连续性检查（jump/traction/velocity/
wave arrival）分开报告、分开判据。P2 中对应 P2-A/P2-B（Ghost Force）
与 P2-1/P2-2（Action-Reaction/Energy）；P3.2 中对应 P3.2-A/B（Ghost
Force）与 P3.2-C（动态连续性）。

**Regression Scope**
P2、P3.2；后续任何新增 Interface 相关验证均建议延续"Ghost Force 与
连续性分开验证"的原则。

**Status**
FROZEN

---

## RN-008

**Title**
VTK sphere visualization is Point+radius, not real sphere geometry
（Sphere VTK 显示约定澄清）

**Date**
2026-07（BR0-2 阶段，ParaView 人工检查）

**Affected Module**
`vtk/vtk_write_detail.c`（`vtk_write_spheres`）；ParaView 使用规范

**Observed Phenomenon**
在 ParaView 中直接打开 `*_spheres.vtk`，颗粒显示为分离的点/小方块，
彼此之间似乎有明显缝隙，容易被误判为"Sphere Generator 生成的颗粒本身
留有间隙，未真正接触"。

**Root Cause**
`vtk_write_spheres` 导出的是 `VTK_VERTEX`（球心坐标）+ `radius` 标量
字段，本身不包含球体网格几何，需要在 ParaView 中手动应用
`Glyph -> Sphere`（`Scale Array = radius`，`Scale Factor = 1`）才能还原
真实球体大小与接触状态；默认渲染下的"缝隙"是显示问题，不是几何问题。
经核实（见 BR0-2 report 的 DEM Packing Summary），当前 SC 填充的
`spacing/(2R) = 1.0`，球球确为恰好接触，并无真实缝隙。
另外，落在 FEM/DEM 界面附近的 Proxy 球按设计几何上嵌入 FEM Tet 内部，
若 FEM 网格 Surface 以不透明方式渲染在上层，会遮挡该处球体 Glyph 的
部分外观，形成"个别球看起来不圆/没放大"的现象，同样是渲染遮挡问题，
不是生成器缺陷。

**Resolution**
- 约定：任何检查 `*_spheres.vtk` 是否"真的接触/真的是球"，必须先用
  `Glyph -> Sphere, Scale Array=radius, Scale Factor=1` 还原几何，不能
  凭默认点渲染判断。
- 约定：需要单独查看 Proxy 或 Free 颗粒时，用 `Threshold` 按
  `motion_mode`（0=Proxy, 1=Free）过滤，或将 FEM 网格切换为
  Wireframe/隐藏，避免不透明 Surface 遮挡界面附近的球体。
- BR0-2 起，report.txt 固定输出 `DEM Packing Summary` 区块
  （packing type / radius / spacing / spacing÷2R / gap_tol / neighbor
  count / 估计孔隙率 + 上述可视化说明），后续切换 FCC/Random Packing
  时仅替换其中的数值/类型字段，格式不变，便于横向比较。

**Regression Scope**
所有导出 `*_spheres.vtk` 并在 ParaView 中人工检查的 Driver/Benchmark
（BR0 起；此前 B1R/B2/B3 等的 spheres.vtk 采用同一约定，只是未在文档
中明确说明）。

**Status**
FROZEN

---

## RN-009

**Title**
ParaView Glyph Mode "Uniform Spatial Distribution" under-samples small
point sets（Glyph 采样模式导致的假性缺球）

**Date**
2026-07（BR0-2 阶段，ParaView 人工检查复核）

**Affected Module**
无 Prototype 代码改动；ParaView 使用规范（`docs/RegressionNotes.md`
RN-008 的后续，同属"VTK 可视化显示约定"）

**Observed Phenomenon**
BR0-2 人工检查时，对 `br0_2_import_spheres.vtk` 应用 `Glyph -> Sphere`
后，即便切换到正对 XY 平面的俯视图（非透视），DEM 条带里仍能看到明显
的空洞，一度怀疑 `gen_strip_spheres` 生成的颗粒阵列本身存在缺口。

**Root Cause**
将 `sphere_x/y` 逐点导出为 CSV（`Result/BR0_2/log/spheres_dump.csv`）
核对后确认：167 个候选点全部保留，构成单一连通、无缺口的"跑道形"
点阵，生成器没有问题。缺球是 ParaView `Glyph` 过滤器的 `Glyph Mode`
默认设置为 `Uniform Spatial Distribution`（均匀空间抽样）所致：该模式
对点集做随机/近似均匀重采样，对本来就只有几百个点的小数据集，会
"跳过"一部分真实存在的点，视觉上表现为空洞，但底层数据完整。

**Resolution**
- 约定：人工检查 `*_spheres.vtk` 的完整性时，`Glyph` 属性必须将
  `Glyph Mode` 显式设为 `All Points`（不要用默认的 `Uniform Spatial
  Distribution`），`Scale Array=radius`，`Scale Factor=1`。
- 如果切换 `Glyph Mode` 后仍怀疑缺点，优先导出 CSV/直接核对坐标数据
  （而不是继续在 ParaView 里反复调整渲染参数），数据与显示两个问题
  分开排查。

**Regression Scope**
所有需要在 ParaView 中人工核对颗粒数量/分布完整性的场合（BR0 起；
沿用 RN-008 同一批经验，一并作为团队 ParaView 使用规范）。

**Status**
FROZEN

---

## RN-010 Boundary Interaction Separation（BR1 加载压板不应共生耦合）

**Context**
BR1（Brazilian Static Elastic）v1~v3 都把加载压板建模为"另一块FEM区域"，
压板与试样之间：v1/v2 靠 InterfaceBond（Proxy in Platen <-> Free in Strip）
连接；v3 改为压板与两侧FEM Lobe共享网格节点（glue）、与DEM条带仍靠
InterfaceBond。三个版本运行后长时间松弛，反力（Reaction）都表现出随时间
逐渐衰减、趋向于0（v3 用指数拟合估计出的渐近值接近0），而不是稳定在一个
非零平台。

**Root Cause**
InterfaceBond（以及共享网格节点）表达的是"同一块材料的两种离散方式之间的
连续性"（如圆盘本体的 Lobe<->Strip 边界）。加载压板是外部加载工具，与试样
是两个不同的物体，现实中的相互作用是接触（可分离、只压不拉），不是材料
内部连续性。把压板通过Bond/共享节点连到试样上，等价于把"压板和试样焊死"，
系统因此存在一条几乎零刚度的松弛路径（压板可以几乎不受力地"漂"到目标
位移），导致Reaction持续衰减——这是模型本身的错误，不是参数或收敛判据的
问题。

**Resolution**
引入一个新的架构层 **Boundary Interaction**（介于 Symbiotic Material 与
Engineering Benchmark 之间），把"试样以外的加载/工具如何与试样发生力学
作用"独立出来：
- 新增公共基础设施模块 Wall Contact（Rigid Analytical Wall Contact,
  Penalty Method，见 `WALL_CONTACT_DESIGN.md`）：压板等加载工具建模为
  **解析刚体**（不分配Tet/Sphere/Proxy/Bond），用单边罚函数弹簧（只压不拉）
  与试样的FEM节点和DEM球发生接触力。
- InterfaceBond 收窄回它本来的职责：只用于试样内部的 FEM<->DEM 界面
  （如 Lobe<->Strip），完全退出加载边界。
- 总原则（写入 WALL_CONTACT_DESIGN.md，后续所有 Benchmark 遵守）：
  Contact 属于边界相互作用，InterfaceBond 属于材料内部相互作用，两者在
  实现和数据结构上必须保持完全独立，不允许混用。

**Regression Scope**
Brazilian（BR1起）及以后所有需要"加载工具接触试样"的 Engineering
Benchmark（Rock Cutter 的刀具、未来的压缩/滚子等），均使用 Wall Contact
（或其后续扩展），不允许再用 InterfaceBond 或共享网格节点表达加载边界。

**Status**
FROZEN

---

## RN-011 BR1 Wall Contact 数值发散（DT/阻尼需要随耦合方式重新标定）

**Context**
Wall Contact 架构（RN-010）落地后，`driver_br1_static_elastic.c` 第一次在
原 `DT=1e-7` 下整体发散（即使 `kn_wall=0`，Wall Contact 完全关闭也发散）——
说明发散与 Wall Contact 本身无关，是 Gmsh Delaunay 网格里部分小/低质量 Tet
本身的稳定时间步比预期更小。把 `DT` 降到 `1e-8`（缩小10倍）后，短期（前
~100000步，t<1ms）表现健康：`R_top`、`R_bot` 同步增长，两面墙同时接触
FEM 和 DEM（`contacts_bot` 从6升到17）。

但继续运行会在更晚的时间点（t≈1~2ms 附近）第二次发散：`SE_fem`/`ke_fem`
一起爬升到 ~1e5 量级（对于1e-5量级的微小压板位移，这是完全不合理的数值
发散，不是真实弹性响应），同时两面墙的接触点数持续下降（top: 28→16,
bottom: 17→5），最终 `R_bot` 塌缩到接近0。

**Root Cause（初步判断，未最终定案）**
`fem_damp=200`、`dem_damp=150` 是按旧的 `DT=1e-7`、旧的压板建模方式（v1~v3
的 InterfaceBond/glue）标定的。`DT` 缩小10倍后，同样的阻尼系数每单位物理
时间提供的相对阻尼效果也相应减弱（阻尼项 `-alpha*m*v` 每步按 `dt` 累积），
使某些高频模式变成欠阻尼，随时间振幅增长直至发散。Wall Contact 的罚函数
本身在设计上是稳定的（`gap_tol=0` 严格穿透判据 + 单边压缩），但发散会导致
局部穿透量本身失真增长，让危机进一步恶化。

**Status**
OPEN — BR1.2 Phase A 已确认发散前 DEM 与加载边界存在 ~0.6R 真实几何间隙（非 gap_tol 问题）。Boundary Completion 已冻结（`BOUNDARY_COMPLETION_DESIGN.md`，BR1.2C PASS），职责是恢复边界连续性与载荷入口，**不负责**修复动力学发散。

BR1.3（仅 Boundary Completion OFF→ON，其余参数冻结）用于判断能量爆炸是否与边界缺球有关。若 BR1.3 仍出现 KE 从 ~1e-3 增长到 ~1e4（五到六个数量级），则问题转移至显式动力学/积分流程，与 Boundary Completion 无关。

**RN-011 Investigation Plan** — 详见 `RN-011_ENERGY_AUDIT.md`（已冻结）。

**Status after BR1.3**
BR1.3（Boundary Completion ON，其余参数冻结）在 t≈2.1ms 附近复现与 BR1.1 相同的发散特征：`R_bot` 塌缩至 ~1e-8，`ke_tot` 从 ~1e-3 增长至 ~80（步 240000 时被中断，趋势与 BR1.1 一致）。Load Path 已改善（两面墙 `contacts_dem=15`，补点前为 0），但**不能**解释五数量级能量爆炸。

结论：发散与 Boundary Completion / 边界缺球**无关**，应进入 RN-011 Investigation Plan（Phase A 起）。

---

*End RegressionNotes.md*
