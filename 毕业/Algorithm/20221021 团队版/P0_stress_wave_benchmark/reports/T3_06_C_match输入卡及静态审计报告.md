# T3 交付报告 06：Model C-match 耦合输入卡生成与静态审计报告

- **报告日期**：2026-12-07
- **算例状态**：**仅生成输入卡并完成全项静态审计，严格遵守 T3 阶段边界，尚未提交求解运行**。
- **输入卡路径**：[P0_C_match_coupled.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/P0_stress_wave_benchmark/formal_46000/P0_C_match_coupled.inp)
- **输入卡 SHA256**：`85af8a2d4d1662248922fb648b3cdc82ecda766b5cbac6b3d5d651aa5f551400`（文件大小 `1,690,973` 字节 = `1.613 MB`）
- **静态审计原始 JSON**：[static_audit_C_match.json](file:///d:/WK/毕业/Algorithm/20221021%20团队版/P0_stress_wave_benchmark/formal_46000/static_audit_C_match.json)（SHA256: `39fff3be3418c4cf7c1eb8047686679f5c279c444db43338a02c69c127c0d45a`）
- **证据等级定义**：`【已实测】`、`【理论预测】`、`【推断】`、`【未知】`。

---

## 一、模型几何与耦合界面拓扑静态审计 `【已实测】`

`Model C-match` 由上游 $0.200\text{ m}$ 连续体 FEM 杆段（$y \in [-0.200, 0.000]\text{ m}$）与下游 $0.200\text{ m}$ 标定后 HCP 离散元杆段（$y \in [-0.400, -0.200]\text{ m}$）在 $y = -0.200\text{ m}$（$s = 0.200\text{ m}$）处通过 FEM–DEM 界面粘结耦合而成。

### 1.1 上游连续体 FEM 网格审计

| 审计项目 | 审计结果 | 判定 |
| :--- | :---: | :---: |
| 节点总数 / 四面体单元总数 | `4,949` 节点 / `21,600` C3D4 单元 | **PASS** |
| 孤立节点数 / 连通分量数 | `0` 孤立节点 / `1` 单连通体 | **PASS** |
| 单元体积范围（最小 ~ 最大） | `1.3333333333333132e-09 ~ 1.3333333333333370e-09 m³`（完全均匀无畸变） | **PASS** |
| 外表面三角形数 / 内部共享面数 | `4,944` 外表面 / `40,728` 内部共享面 | **PASS** |
| 水密一致性（`watertight_conforming`） | `true` | **PASS** |
| 加载面节点集 `load` | `49` 节点，精确位于 $y = 0.000\text{ m}$ | **PASS** |
| 加载边界卡 `*FIX_BOUNDARY` | `load`: `101,0,-1,-2,-3,-4,-5,`（与 Model A/B 严格一致） | **PASS** |
| FEM 节点测站集合 `*MONITOR` | `load`、`M1a`、`M1`、`M1b`、`M2m`、`IfaceFEM`（共 6 站） | **PASS** |

### 1.2 下游离散元 DEM 晶格与耦合界面审计

| 审计项目 | 审计结果 | 判定 |
| :--- | :---: | :---: |
| 下游颗粒总数 / PP 粘结总数 | `10,436` 颗球 / `54,036` 根 PP 键 | **PASS** |
| 初始颗粒重叠数（`n_overlap`） | `0`（无任何初始穿透） | **PASS** |
| 最近邻间距比 $d_{\min}/(2r) \sim d_{\max}/(2r)$ | `0.99999999956 ~ 1.00000000081`（机器精度零间隙） | **PASS** |
| DEM 连通分量数 | `1`（单一完整晶格） | **PASS** |
| 耦合界面坐标与最小间隙 | 界面 $y = -0.200\text{ m}$，首层 `A` 面 `68` 颗球最小净隙 **`5.000 μm`** | **PASS** |
| 单颗球质量 $m_p$ / 下游 DEM 总质量 | `6.585366 mg` / `68.724878 g` | **PASS** |
| 内部周期线质量密度 $\lambda_{m,\text{int}}$ | **`0.345600000 kg/m`**（与上游 FEM 精确一致） | **PASS** |
| 内部有效体积填充率 $\phi_{\text{int}}$ / 名义盒填充率 $\phi_{\text{box}}$ | `0.635807` / `0.632172` | **PASS** |

---

## 二、同构性与防篡改核验 `【已实测】`

1. **颗粒几何逐球坐标零偏差**：
   - `P0_C_match_coupled.inp` 下游 `10,436` 颗球与 `P0_C_raw_coupled.inp` 的最大三维坐标差 **`max_coord_diff_vs_C_raw_m = 0.0 m`**；
   - 与 `P0_B_match_dem.inp` 下游同区段的 `10,436` 颗球最大三维坐标差 **`max_coord_diff_vs_B_match_downstream_m = 0.0 m`**。
2. **材料卡逐字节同构**：
   - `*MATERIAL_PARTICLE` 行与 `T3_05_B_match参数冻结卡.md` 逐字节完全相同（`material_particle_identical_to_B_match: true`）。
3. **求解控制与零阻尼核验**：
   - `CalulationType = 1`（CPU 多核求解器，已规避 `CalulationType=11` GPU 加载失效缺陷）；
   - `step = 46000`，$\Delta t = 3.0\times 10^{-9}\text{ s}$（总时长 $138.0\ \mu\text{s}$）；
   - `mon_freq = 5`，`vtk_freq = 50`，`out_stress_vtk_freq = 100000000`（防止海量单元应力 VTK 爆盘）；
   - `damp_node = 2,0,0.0,`，`damp_strain_rate = 0,0,-2,-3,-4,-5,-6,`，`zeta = 0.0`，`damp_local = 0.0`（全链路严格零阻尼）。

---

## 三、静态审计结论

- `P0_C_match_coupled.inp` 全部 `25` 项网格、晶格、界面间隙、质量线密度、材料冻结行及求解控制静态审计 **100% PASS** `【已实测】`。
- 该输入卡已处于**冻结待命状态**，等待用户审查全部 T3 报告并正式授权进入 T4 后，与 `P0_C_raw_coupled.inp` 一并投入求解。
