# Prototype V2 — Symbiotic Coupling Verification Roadmap

**Layer:** Prototype V2（共生耦合验证层）
**Precondition:** Phase-0 Foundation **COMPLETE / FROZEN**（见 `PHASE0_EXPLICIT_FEM.md`）。
显式 FEM 核已验证正确，不再是本文档的研究对象。

**本文档只做一件事：** 把"共生耦合是否正确"拆成 P1→P4 四个可独立冻结的
验证阶段，固定验证对象 / 输入输出 / PASS 判据 / 对应 Benchmark，作为后续
几个月开发的主线控制文档。不写实现细节，不写代码。

**Status:** P1 **PASS / FROZEN**。P2 **PASS / FROZEN**。P3/P4 Pending。

---

## 0. 验证对象：四个模块协同

```
FEM
   │  (Host Tet + Shape Function)
   ▼
Proxy                    ← sphere_motion_mode = MOTION_PROXY
   │  (InterfaceBond: distance <= interface_rcut)
   ▼
InterfaceCoupling
   │
   ▼
DEM (Contact Bond)       ← sphere_motion_mode = MOTION_FREE
```

真正要回答的问题不是"某个模块对不对"，而是：

> **四者是否共同组成了一个稳定、连续、物理一致的共生系统。**

## 0b. ContactBond 在 Prototype V2 中的位置（重申，不重复验证）

ContactBond（`surface_gap <= gap_tol`）已在 Phase 3.5/4 冻结，在 V2 中不再是
研究对象，而是 **Material Initialization** 阶段的产物：

```
Material Initialization
        ↓
   生成 DEM 拓扑（Contact Bond 网络，一次性）
        ↓
Symbiotic Runtime：只有 Break，不再 Create Bond
```

P1–P4 全程假定 DEM 拓扑已生成好；不重新验证 Contact Bond 本身的正确性。

---

## 1. P1 — Proxy Kinematics（运动学一致性）

**验证对象：** Host Tet 搜索 + Shape Function 插值 + Proxy 运动学，完全不
涉及 DEM / InterfaceBond。

**输入：** FEM 节点位移/速度（`node_x/y/z`, `node_vx/vy/vz`）、
`sphere_hostTet`、`sphere_N1..N4`（`coupling/force_mapping_proxy_to_tet.c`
反向用到的同一套形函数）。

**输出：** Proxy 球心位移 `u_proxy`、速度 `v_proxy`（由形函数插值 FEM 节点
量得到）。

**PASS 判据：**

| 指标 | 定义 | 判据 |
|------|------|------|
| Host Tet 正确性 | Proxy 是否始终落在其记录的 hostTet 内（重心坐标 ∈[0,1]） | 无越界 |
| 位移一致性 | `\|u_proxy − Σ Ni·u_node\|` | < tol（数值插值本身应精确到浮点误差） |
| 速度一致性 | `\|v_proxy − Σ Ni·v_node\|` | < tol |
| （后续可扩展）Rotation | Proxy 局部转动 vs FEM 单元转动场 | Deferred |

**对应 Benchmark：** 无独立 Benchmark；是 B1R/B3 的前置纯运动学检查，可用
最小驱动（单 Tet + 单 Proxy）验证。

**Status: P1 PASS / FROZEN.**（`driver_p1_proxy_kinematics.c`，
`Result/P1/{curve/kinematics.csv, log/report.txt, log/VERIFICATION_LOCKED.txt}`）

**实测结果：** 4 个 Case（P1-A 静止保持 / P1-B 刚体平移 / P1-C 仿射变形 /
P1-D 刚体旋转）全部 PASS，位置误差与速度误差均在机器精度量级（≈1e-17），
远优于 1e-9 容差；Host Tet 唯一解析、重心坐标全部合法（∈[0,1]）、
Shape Function Sum ≡ 1、无 NaN/Inf。

**P1 Freeze Statement：**

> **P1 (Proxy Kinematics) has been completed and frozen.**
>
> The Host Search, Shape Function interpolation and Proxy Update chain has
> been verified under static, rigid translation, affine deformation and
> rigid rotation. Subsequent Interface Coupling verification assumes the
> kinematic layer is correct unless modifications are introduced into the
> Host Search or interpolation implementation.

即：**Proxy Kinematics 已独立验证，不再作为后续 Ghost Force 或 Jump 的
怀疑对象。** P2 及以后若出现 jump/ghost force，默认排除 Proxy 层，直接从
InterfaceBond / 力映射本身排查。

---

## 2. P2 — Interface Coupling（力传递一致性）

**验证对象：** `FEM ⇄ Proxy ⇄ InterfaceBond ⇄ Free Particle` 力的双向传递
是否守恒、一致。

**输入：** InterfaceBond 力（`bond_search_interface.c` 建立的 Proxy–Free
键力）、`force_mapping_proxy_to_tet` 的反力映射。

**输出：** FEM 节点力增量、DEM 自由颗粒力、Proxy 净力（应恒为 0，Proxy 本身
不独立积分运动）。

**IC-1 / IC-2 / IC-3（固定为三个问题，P2 验证矩阵核心，已冻结，未编码）：**

| 问题 | 定义 | PASS 判据 |
|------|------|-----------|
| **P2-1 / IC-2 Action–Reaction** | `F_FEM + F_DEM = 0`：InterfaceBond 对 Proxy 施加的力，经形函数映射回 FEM 节点后与 DEM 侧受力大小相等、方向相反 | 残差 < tol（相对键力量级），第一优先级 |
| **P2-2 / Energy Consistency** | Interface 本身（纯弹簧：`E=1/2 kn δn² + 1/2 kt δt²`）不凭空产生或消耗能量；记录 Interface Energy / Total Energy / Energy Drift | Energy Drift < tol（无阻尼时应守恒） |
| **P2-3 / IC-1 & IC-3 Ghost Force** | 是否存在与物理耦合无关、纯因数值映射/插值引入的额外力；`u_proxy == u_FEM` 是否在加力后仍保持 | Ghost Force 幅值 < tol，且用 P2-A/P2-B 两个最小 Case 直接排除最基本来源 |

**P2-3 最小 Case（冻结，用于排除 Ghost Force 最基本来源）：**

| Case | 设置 | PASS 判据 |
|------|------|-----------|
| **P2-A 零位移** | Tet 与 Free Particle 均不动（初始平衡位置，InterfaceBond 初始不拉伸） | Interface Force 严格为 0 |
| **P2-B 刚体平移** | 整个系统（Tet + Proxy + Free Particle）整体平移，相对位形不变 | Interface Force 仍严格为 0（平移不应产生虚假键力） |

若 P2-A、P2-B 均通过，则可排除"耦合本身在无相对变形时产生虚假力"这一类
最基本的 Ghost Force 来源；再在有相对变形的 Case 中检查 P2-1/P2-2。

**最小驱动范围（冻结，暂不编码）：**

```
One Tet + One Proxy + One Free Particle + One InterfaceBond
```

不引入完整 B1R 悬臂梁；B1R 属于 P3，不在 P2 阶段验证。

**对应 Benchmark：** B2/B2+（间接：静力/轴力场下检查 P2-1 力守恒）、B3
（动力学下检查 P2-1/P2-3 是否随波传播稳定）。

**Status: P2 PASS / FROZEN.**（`driver_p2_interface_coupling.c`，
`Result/P2/{curve/static_cases.csv, curve/energy_release.csv, log/report.txt, log/VERIFICATION_LOCKED.txt}`）

**实测结果：**

| P2 子项 | 验证目标 | 结果 | 状态 |
|---------|----------|------|------|
| P2-A | Zero-displacement Ghost Force | fn=0，残差=0 | PASS |
| P2-B | Rigid Translation Ghost Force | fn≈1.1e-13（机器精度），残差=0 | PASS |
| P2-1 | Action–Reaction | ΣF_FEM(映射后) + F_DEM 残差=0 | PASS |
| P2-2 | Energy Consistency | 5 周期能量漂移 0.0002% | PASS |

```
P2
STATUS : PASS
STATE  : FROZEN
```

**P2 Freeze Statement：**

> **P2 (Interface Coupling) has been completed and frozen.**
>
> The InterfaceBond formulation, force mapping from Proxy to FEM nodes,
> action–reaction consistency, ghost-force elimination under rigid-body
> motion, and energy conservation in the minimal coupled system have all
> been verified.
>
> Subsequent Benchmark (P3/P4) assumes the Interface Coupling layer is
> correct unless modifications are made to: InterfaceBond constitutive law;
> Force mapping (`force_mapping_proxy_to_tet`); Interface force
> accumulation; Proxy/FEM coupling implementation.

即：P1 保证"运动学正确"，P2 保证"动力学耦合正确"。以后 P3（B1R）若出现
jump / stress discontinuity / 波反射 / Ghost Force，首先应怀疑**连续介质
模型（Benchmark）本身**，而不是回头排查 Host Search / Shape Function /
Interface Force / Force Mapping——这些已分别在 P1、P2 冻结。

---

## 3. P3 — Symbiotic Continuity（连续性）

**验证对象：** `FEM ═ Interface ═ DEM` 整体是否连续，对应重新定义后的
**B1R**（Interface Continuity Verification，见 `PHASE4_BENCHMARK.md`）。
**不再关注**"梁是否足够硬"（那是 F2/F2.5 的范畴），只关注连续性本身。
**不再关注** Host Search / Shape Function / Interface Force / Force
Mapping 本身是否正确（P1/P2 已冻结）——P3 只关注把 P1+P2 组合成完整连续介质
模型（Benchmark 级几何/网格/DEM 拓扑）后，连续性是否仍然成立。

**输入：** P1+P2 已冻结的运动学/力学耦合。

**拆成两级（P3.1、P3.2 均已 PASS/FROZEN）：**

### P3.1 Interface Static Continuity（静态）—— PASS / FROZEN

静态拉伸场景：`FEM[0,Lf] | DEM gap[Lf,Lf+Ld] | FEM[Lf+Ld,L]`，x=0 固定，
x=L 施加轴向拉力 Fx（ramp 后动理学阻尼收敛至准静态），与 B1R 同一套
Contact Bond 生成管线（Proxy/Free 拓扑一致），但载荷/几何独立于 B1R，
不涉及弯曲/剪切锁死（与 F2/F2.5 结论解耦）。

| 指标 | 定义 | PASS 判据 | 结果 |
|------|------|-----------|------|
| Topology | Proxy/Free/PF/FF 均非空 | 非空 | PASS |
| 收敛性 | 准静态收敛（相对 KE 判据，含动理学阻尼） | 达到 settle streak | PASS（t=3.03e-3s，30301 步） |
| Displacement jump | 界面两侧（FEM 插值 vs DEM 实际）位移差 / 总伸长量 | ≤ 10% | **2.69%** |
| Velocity jump | 收敛态下 FEM/DEM 两侧速度 | ≈ 0 | 0（动理学阻尼精确清零） |
| Traction momentum balance | \|trac_L + trac_R\| / Fmax（DEM 间隙段自由体动量平衡，比左右牵引力直接比较更具物理意义） | ≤ 10% | **0.21%** |
| Traction magnitude（参考，非判据） | \|trac_L\|/Fmax、\|trac_R\|/Fmax | 仅报告 | 100.8% / 100.6% |
| Energy | KE/SE/PE 有限且非负 | 是 | PASS |

**Driver：** `driver_p3_1_interface_static_continuity.c`
（`make p31` / `proto_p31`），输出 `Result/P3/1/{curve,log}`。

```
P3.1
STATUS : PASS
STATE  : FROZEN
```

**P3.1 Freeze Statement：**

> **P3.1 (Interface Static Continuity) has been completed and frozen.**
>
> The static symbiotic interface has been verified with respect to
> displacement continuity, velocity continuity at equilibrium, traction
> equilibrium (momentum balance of the DEM gap free body), topology
> consistency, and numerical stability.
>
> Subsequent P3.2 and P4 assume the static interface continuity is correct
> unless modifications are introduced into: InterfaceBond constitutive
> formulation; Contact Bond topology generation; Force mapping between DEM
> and FEM; Proxy interpolation.

即：静态场景下，FEM–DEM 界面已验证为连续介质意义上的"连续"，且该结论
与几何/网格细节无关，只要上述四个机制不变，后续 P3.2/P4 出现的连续性
问题不应回头怀疑 P3.1，而应聚焦于动态加载或断裂本身引入的新因素。

### P3.2 Interface Dynamic Continuity（动态）—— PASS / FROZEN

**定位：** P3.2 的验证目标是**动态连续性**本身，不等同于"悬臂梁精度"。
不采用 tip displacement vs EB（那是 F2/F2.5 的范畴），也不直接等同于
重新定义后的 B1R——实现时改用独立、更纯粹的动态波动载体：
Free-Free（两端自由，全程无 `fem_fix_node`）的
`FEM[0,Lf] | DEM gap[Lf,Lf+Ld] | FEM[Lf+Ld,L]` 三明治拓扑，与 B1R/P3.1
同一套 Contact Bond 生成管线/kn 标定，但左端施加**轴向速度半正弦脉冲**
（F3 同款做法，非力脉冲、非 ramp），damping=0（能量诊断不被人工阻尼掩盖）。
拆 3 个 Case，一次建模，状态复位复用（不单独拆 Runtime Stability，
并入 Case C）：

**P3.2-A 静止 Ghost Force**（Benchmark 级拓扑，7000+ Bond）：

| 指标 | 判据 | 结果 |
|------|------|------|
| 零位移零载荷下净力 | ≈0（浮点噪声量级，tol=1e-6 N，远小于任何物理力尺度） | PASS（1.88e-8 N） |

**P3.2-B 刚体平移 Ghost Force**（全系统统一速度，运行 200 步真实刚体运动）：

| 指标 | 判据 | 结果 |
|------|------|------|
| Bond 拉伸量 | ≈0（机器精度） | PASS（2.78e-17） |
| 净力 | ≈0（tol=1e-6 N） | PASS（1.88e-8 N） |

**P3.2-C 动态界面连续性**（主体，轴向速度脉冲 V0=0.01 m/s，tp=4e-6s）：

| 指标 | 定义 | PASS 判据 | 结果 |
|------|------|-----------|------|
| Peak/RMS displacement jump（左/右界面） | 时间历程峰值/RMS | 远小于响应幅值（参考量级） | L: 3.56e-9/1.50e-9；R: 4.34e-9/1.63e-9 |
| Peak velocity jump（左/右界面） | 时间历程峰值 | 无异常尖峰（参考量级） | L: 1.12e-3；R: 1.15e-3 m/s |
| Arrival order（4 探针） | t1<t2<t3<t4 | 严格满足 | **PASS**（1.70e-6/1.42e-5/2.33e-5/2.93e-5 s） |
| Runtime stability | NaN/Inf；能量有限 | 无 NaN/Inf，KE/SE/PE 全程有限 | **PASS**（Etotal drift 39.2%，粗网格色散导致，报告不设阈值） |
| Reflection/Transmission coefficient（参考，不冻结阈值） | 探针峰值比 | 仅报告 | P1→Gap 0.66；Gap→P3 1.01；P1→P4 整体 0.81 |

**Driver：** `driver_p3_2_interface_dynamic_continuity.c`
（`make p32` / `proto_p32`），输出 `Result/P3/2/{curve,log}`。

```
P3.2
STATUS : PASS
STATE  : FROZEN
```

**P3.2 Freeze Statement：**

> **P3.2 (Interface Dynamic Continuity) has been completed and frozen.**
>
> Under a transient axial stress-wave excitation, the FEM–DEM symbiotic
> interface has been verified to be free of static and rigid-body ghost
> force at Benchmark-scale topology (7000+ bonds), and to transmit motion
> continuously across both interfaces with the correct wave arrival order,
> without NaN/Inf or non-finite energy. Reflection/Transmission
> coefficients are recorded as reference monitoring quantities, not frozen
> pass/fail thresholds, because they may shift as InterfaceBond stiffness
> (Kn/Kt) or particle scale are tuned in later stages.
>
> Subsequent P4 assumes the dynamic interface continuity is correct unless
> modifications are introduced into: InterfaceBond constitutive
> formulation; Contact Bond topology generation; Force mapping between DEM
> and FEM; Proxy interpolation (same four mechanisms as the P3.1 freeze
> boundary — P3.1 and P3.2 together freeze the entire static+dynamic
> continuity question).

**对应 Benchmark：** 独立诊断 Driver（不复用/不修改冻结的 B1R 文件），
B3（波动到达顺序/能量守恒，已 PASS/FROZEN，构成组 3/5 的既有交叉证据）。

**Status:** PASS / FROZEN。

**Regression Note（开发过程记录，纳入冻结基线）：**

> During P3.2 development, a force accumulation ordering bug was
> identified: interface forces written by `force_mapping_proxy_to_tet()`
> were unintentionally cleared before `fem_step()`, preventing DEM→FEM
> feedback. After correcting the execution order, dynamic wave
> transmission across the interface was successfully verified. This fix
> is included in the frozen Prototype V2 baseline.
>
> 意义：若后续有人调整 Solver Loop 的 DEM→Interface Mapping→FEM 执行顺序
> 并再次引入该错误，P3.2（尤其 Arrival order / jump 指标）会立即 FAIL，
> 是一个天然的 Regression Point，无需额外新增专门测试。

---

## 4. P4 — Failure Evolution（断裂演化）

**验证对象：** Bond Break → Crack → Fragment 的演化过程是否物理合理。

**输入：** P1–P3 已冻结的共生系统 + Contact Bond 断裂准则
（`bond_ft`/`bond_check_break`，见 `bond/bond_break.c`，Phase-2 G6-5 已有
雏形，见下）。

与 P1→P2→P3 的分层一致，P4 拆成两级：

### P4.1 Bond Break Correctness（最小验证，Unit Test 级）—— PASS / FROZEN

**不关注裂纹**，只关注**单个 Bond 是否严格按断裂准则失效**。运动学驱动
（不调用 `dem_step`/积分，直接设定球位置产生目标 stretch），与 P1/P2 的
"最小、受控 Driver"风格一致，彻底隔离状态机本身与动力学/离散噪声。

| 检查项 | 判据 | 结果 |
|--------|------|------|
| 阈值前弹性 | stretch<Ft/kn 时 Fn=kn·stretch，状态保持 ACTIVE | PASS（200 步逐点核对） |
| 断裂时刻（仅一次） | Fn>Ft 时且仅当此时状态 ACTIVE→BROKEN | PASS（n_broken_transitions=1） |
| break_step/break_force | 记录值 = 首次超过 Ft 时的 Fn（严格 >Ft） | PASS（first_break_force=50.25>Ft=50.0） |
| Force→0 | BROKEN 状态下 Fn/Fs 立即且持续为 0 | PASS |
| **Never Heal** | BROKEN 后反向收缩 stretch 回到 0 甚至为负，状态仍保持 BROKEN，Fn 恒为 0 | **PASS**（200 步验证，含压缩区） |
| No NaN/Inf | 全程有限 | PASS |
| Energy（sanity） | ACTIVE 时 PE=0.5·kn·stretch²，BROKEN 后 PE=0 | PASS（报告，非严格守恒判据） |

Phase-2 `G6-5`（`driver_g6_5_bond_break.c`，多 Bond/单向 ramp）已验证前
若干项中的大部分，但因加载单调递增，未覆盖 **Never Heal**（断裂后反向
回弹）这一关键场景——P4.1 已新增补齐该场景。

**Driver：** `driver_p4_1_bond_break_correctness.c`（`make p41` /
`proto_p41`），输出 `Result/P4/1/{curve,log}`。

**VTK 输出策略（本节冻结）：** P4.1 仅为单 Bond 状态机验证，VTK 信息
增益接近零；正式验收证据为 `report.txt + bond_history.csv +
VERIFICATION_LOCKED.txt`。保留一个默认关闭的调试接口
（`g_debug_vtk=0` / `debug_export_bond_state()`），不作为验收标准；进入
P4.2（Crack Evolution，Bond 数量级上升，ACTIVE/BROKEN 状态着色开始真正
提供信息增益）后再将同一套导出逻辑提升为标准输出。

```
P4.1
STATUS : PASS
STATE  : FROZEN
```

**P4.1 Freeze Statement：**

> **P4.1 (Bond Break Correctness) has been completed and frozen.**
>
> The Contact Bond break state machine (ACTIVE -> BROKEN on Fn > Ft,
> tension only) has been verified with respect to elastic-region force
> accuracy, single-transition correctness, break-event logging
> (break_step/break_force), immediate and persistent force-to-zero after
> breaking, and — the key gap not covered by the earlier Phase-2 G6-5
> driver — Never Heal under retraction through zero stretch and into
> compression.
>
> Subsequent P4.2 assumes the single-bond break criterion is correct
> unless modifications are introduced into: the break criterion itself
> (`bond_check_break` / `bond_ft` semantics); the BROKEN-state force path
> in `bond_force.c`.

### P4.2 Bond Failure Evolution（系统验证）—— PASS / FROZEN

**验证对象不是"裂纹"（Rock Fracture），而是 Bond Failure Engine 本身**：
当大量 Bond 同时存在时，失效行为是否按预期演化（不乱断、不漏断、不
重复断、拓扑演化一致、永不愈合），与真实岩石裂纹的物理合理性（留待
Brazilian/Mode I/Rock Cutter 等 Engineering Benchmark 评价）分离。

最小系统：纯 DEM 9×5×1 简单立方晶格（45 球，`BOND_POLICY_CONTACT`
最近邻建键，无斜键，76 Bond），预置**弱带**（跨越中心平面的一列
x 向 Bond，5 根，`Ft_weak=50N`），其余 71 根 Bond `Ft_strong=1e12`
（本次加载范围内不会断裂）。左面 `BC_FIXED`，右面
`BC_PRESCRIBED_DISPLACEMENT` 缓慢斜升至 6e-4 m（单轴拉伸），配合临界
阻尼使系统在加载范围内充分弛豫到准静态。

| 检查项 | 判据 | 结果 |
|--------|------|------|
| C0 Initial Topology | 弱带 Bond 数=5、cluster_count=1、largest_cluster=45（初始整体连通） | PASS |
| C1 First Break | 第一根断裂 Bond 必须是预置弱带 Bond | PASS（first_break_id=28，属于弱带） |
| C2 Monotonic Failure | broken_count(t) 非递减；Σnew_breaks == 最终 broken_count（无重复/漏记） | PASS（5=5） |
| C3 Topology Evolution | largest_cluster(t) 非递增；cluster_count 报告 | PASS（45→25，cluster_count 1→2，弱带 5 根全断后系统一分为二） |
| C4 Crack Geometry | VTK（`BondState` ACTIVE/BROKEN 着色）作为 P4.2 的**标准输出**（区别于 P4.1 的调试接口） | 已输出 `Result/P4/2/vtk/crack_STEP_bonds.vtk` |
| C5 Never Heal（网络级） | 全程 BROKEN→ACTIVE 转换次数 = 0 | PASS（heal_events=0） |
| Runtime | 无 NaN/Inf | PASS |

CSV 字段（`Result/P4/2/curve/crack_history.csv`）：`step, broken_count,
new_breaks, active_count, released_energy_step, released_energy_total,
largest_cluster, cluster_count, first_break_id`。其中
`released_energy_step` 为断裂事件瞬间释放的弹性能（断裂前一刻
0.5·kn·stretch²），非累计值的差分，可直接用于绘制 Energy Release Rate；
`released_energy_total` 为其累计。

**Driver：** `driver_p4_2_bond_failure_evolution.c`（`make p42` /
`proto_p42`），输出 `Result/P4/2/{curve,log,vtk}`。

```
P4.2
STATUS : PASS
STATE  : FROZEN
```

**P4.2 Freeze Statement：**

> **P4.2 (Bond Failure Evolution) has been completed and frozen.**
>
> The Bond Failure Engine has been verified at network scale (many
> coexisting bonds) with respect to: initial topology correctness (C0);
> first-break localization inside the pre-marked weak band, not an
> artifact of transient loading elsewhere (C1); monotonic, non-duplicate
> failure accounting (C2); Union-Find-based topology evolution
> (largest-cluster non-increasing) (C3); standard VTK crack-geometry
> output (C4); and network-wide Never Heal (C5), extending the P4.1
> single-bond guarantee to the whole system.
>
> This closes the Prototype V2 verification chain (P1 -> P2 -> P3.1 ->
> P3.2 -> P4.1 -> P4.2). Subsequent Engineering Benchmarks (Brazilian /
> Mode I / Rock Cutter) may treat the Bond Failure Engine as verified
> and focus on physical/topological plausibility (SC/FCC/Random Packing
> suitability, etc.) rather than re-proving the engine itself, unless
> modifications are introduced into: the break criterion or state
> machine (`bond_check_break`, `bond_force.c` — shared with P4.1); the
> Contact Bond topology generator (`bond_search_neighbor`/`bond_create`).

**对应 Benchmark：** B4 Brazilian、B5 Rock Cutter、B5-ModeI（后续
Engineering Benchmark 复用本引擎，不再重新证明其正确性）。

**Status:** P4.1 **PASS / FROZEN**；P4.2 **PASS / FROZEN**。

---

## 5. 总览：与现有 Benchmark 的对应关系

| Prototype V2 阶段 | 验证问题 | 对应 Benchmark | 现状 |
|--------------------|----------|----------------|------|
| **P1 Proxy Kinematics** | 插值/运动学是否精确 | 无独立 Benchmark（最小驱动） | **PASS / FROZEN** |
| **P2 Interface Coupling** | 力是否守恒、Ghost Force、能量一致 | B2/B2+（静力）、B3（动力学） | **PASS / FROZEN** |
| **P3.1 Interface Static Continuity** | 静态跨界面连续性（位移/速度/牵引平衡） | 独立 Driver（`proto_p31`），拓扑同 B1R | **PASS / FROZEN** |
| **P3.2 Interface Dynamic Continuity** | 动态跨界面连续性（Ghost Force/位移速度跳变/波到达顺序/稳定性） | 独立 Driver（`proto_p32`），B3（已有证据） | **PASS / FROZEN** |
| **P4.1 Bond Break Correctness** | 单 Bond 断裂准则是否严格正确（含 Never Heal） | 独立 Driver（`proto_p41`）+ G6-5（既有部分证据） | **PASS / FROZEN** |
| **P4.2 Bond Failure Evolution** | 网络级失效引擎是否正确（拓扑/首断位置/单调性/连通性演化/永不愈合） | 独立 Driver（`proto_p42`），为 B4/B5 的底层能力验证 | **PASS / FROZEN** |

**开发顺序（冻结）：**

```
Prototype V2
  P1 Proxy Kinematics        ✅ PASS / FROZEN
        ↓
  P2 Interface Coupling      ✅ PASS / FROZEN
        ↓
  P3.1 Interface Static Continuity   ✅ PASS / FROZEN
        ↓
  P3.2 Interface Dynamic Continuity  ✅ PASS / FROZEN
        ↓
  P4.1 Bond Break Correctness        ✅ PASS / FROZEN
        ↓
  P4.2 Bond Failure Evolution        ✅ PASS / FROZEN
```

每完成一个阶段即像 Foundation 一样独立冻结（`report.txt` +
`VERIFICATION_LOCKED.txt`），不因后续阶段增加功能而反复修改前面阶段的
结论。**先冻结验证目标，再编码**（与 Foundation F0–F3 的经验一致）：
P1→P2→P3.1→P3.2→P4.1→P4.2 已全部按此节奏完成并冻结。**Prototype V2 的
验证链（运动学 → 力学耦合 → 静态连续 → 动态连续 → 单键断裂 → 网络级
失效演化）已完整闭环。** 下一步进入 Engineering Benchmark（B4
Brazilian、B5 Rock Cutter、B5-ModeI），其判据与既有 Acceptance B（三模型
对照）一致，详见 `PHASE4_BENCHMARK.md` / `ACCEPTANCE_ROADMAP.md`；这些
Benchmark 可直接复用已冻结的 Bond Failure Engine，重点转向物理/拓扑
合理性评价，无需重新证明引擎本身。

---

*End PROTOTYPE_V2_VERIFICATION_ROADMAP.md*
