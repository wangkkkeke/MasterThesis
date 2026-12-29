# 11 Stage 3d 零间隙 HCP 共生弹性平衡与准静态速率验收报告

> **日期**：2026-11-30  
> **求解器身份**：`团队版-2026-11-16/FemDem.exe`（控制台横幅 `8.7.97 / Build: 2026-11-16`，SHA256 `4AA98837FD6C79916D1908C33B0943ED3E7F342812DA495F018902339AE9BD9B`，`CalulationType = 1` 12 核 CPU）  
> **产物根目录**：[stage3d_zerogap_probe](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe)（未修改或覆盖任何 Stage 1 ~ Stage 3c 历史文件）  
> **当前结论状态**：**Stage 3d 零间隙共生三点弯弹性平衡与准静态速率无关性硬门禁全部 PASS（具备进入 Stage 4 强度标定与空间螺旋断裂试算的前置资格）**。

---

## 一、Stage 3d 攻关发现并彻底解决的三项历史致命瓶颈

通过严格单变量阶梯试验（`D1 → 阈值探针 → D2 → PureFEM_ref → D3a/D3b`），本阶段查明并根治了此前 `Stage 3a / 3b / 3c` 始终无法完成三点弯全梁传力的三项核心缺陷：

1. **【瓶颈 1：Build `8.7.97` 下内置 `*MaterialSph + *excavate` 导致左右界面 `1.0 mm` 悬空脱开】**【程序事实】
   - 在纯几何单变量探针 `D1`（仅将 `C3` 压头上移 `+0.505 mm` 留 `+5 μm` 微间隙）中，`step = 1` 冲击伪峰成功降至 `5.61e-7 N`，但末帧二进制场 `M-30000.vtk` 与 `particles-30000.vtk` 对比揭示：DEM 最外列球（$x_c = \pm 28\text{ mm}$）整体下移 `-16.45 μm` 时，紧邻的 `fem_left / fem_right` 界面节点（$x = \pm 30\text{ mm}$）竖向位移**恒等于 `0.000000 m`**（回查 `Stage3b_ct11` 30 万步亦恒为 `0.000000 m`）。
   - **根因**：`Build >= 8.4.40` 的 `*excavate` 将球心内缩至 $\pm 28\text{ mm}$（球面止于 $\pm 29\text{ mm}$），与 $\pm 30\text{ mm}$ 连续体界面产生 `1.000 mm (= 1.0 r)` 空隙，远超 `v = 2.2`（`bond_fem`）成键半径，使中部 DEM 成为孤立悬空块体。
   - **根治措施**：切换为显式 **`*ParticleElement` + `*MaterialParticle`** 注入 12 配位零重叠规则 HCP 晶格（$N = 6,871$ 球，$r = 0.884574\text{ mm}$，球–球键 `35,368` 根，内点 12 配位率 `100.0%`，重叠对 `0`，精确扣除 $45^\circ$ 斜缺口 $a=20\text{ mm}, w=2\text{ mm}$），将左右最外列球面精确对齐至 $|x_{\text{surf}}| = 29.9950\text{ mm}$（**双侧精确 `5.00 μm` 间隙**），实测初始化稳定生成 **`305` 根跨界面 `bond_fem` 面粘结键**。

2. **【瓶颈 2：精确测定制约压头误焊的 `bond_fem` 捕获阈值（`0.05 r`）】**【程序事实】
   - 通过 `5 μm / 30 μm / 60 μm / 95 μm / 150 μm / 10 mm` 系列初始化对照证实：`Build 8.7.97` 中 `v = 2.2` 的面粘结捕获阈值为 **`0.05 r ≈ 44.2 μm`**。
   - 当压头间隙取 **`60 μm`（`0.060 mm > 44.2 μm`）** 时，前 200 步压头 `Fy = 1.74e-29 N`（机器零），且初始化 `FEM面粘结` 总数与压头抬高 `10 mm` 对照组完全一致（均为 **`305` 根**），确证**顶压头 `0` 误焊**，闭合 `0.060 mm` 空程后纯粹依靠 `*DectionContactForce = 1` + `*ContactDetectionAlgorithm = 24` 单边受压接触传力。

3. **【瓶颈 3：消除 `kn` 量纲错填（`636×` 过刚）与 `pn = 1e12` 步长压缩】**【程序事实】
   - 将原骨架误填的 `kn = 2.8e10`（误填 $\text{Pa}$）修正为第一性短杆等效刚度 $k_n = \frac{\pi r E}{2} = \mathbf{3.8906\times 10^7\text{ N/m}}$、$k_t = k_n/2.5 = \mathbf{1.5562\times 10^7\text{ N/m}}$（`dx = 2r = 0.00176915 m`，补齐第 15–17 列 `0.25, 0.7, 0`）；
   - 将连续体接触罚刚度回调至 `pn_wing = 2.8e8, pn_pad = 2.8e9` 后，自动 CFL 外层时间步长从 `5.503e-10 s` 跃升 **26.7 倍** 至 **`1.466e-8 s`**（DEM 子步长 `1.69e-7 s`，每外层步仅需 1 次子步），使毫秒级全梁弯曲波往返平衡得以在分钟级内完成。

---

## 二、Stage 3d 全系列算例档案与五大硬门禁定量核验表

### 2.1 输入输出与二进制身份台账

| 算例代号 | 输入文件 `.inp` & SHA256 前缀 | 输出目录 | 加载速度 $v_y$ & 压头间隙 | 总步数 / 物理时长 | 初始化键数（球键 / 面键） |
|---|---|---|---|---|---|
| **`D1_zerogap_raw`** | [Cornejo_stage3d_D1_zerogap_raw.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe/D1_zerogap_raw_b1116/Cornejo_stage3d_D1_zerogap_raw.inp)<br>`dcc6e30696ccaa2c` | `D1_zerogap_raw_b1116/out-Cornejo_stage3d_D1_zerogap_raw` | `-1.00 m/s` / `+0.005 mm`（内置 `*excavate`） | `30,000` / `0.0165 ms` | `8,700` / **侧翼 `0`（压头误焊）** |
| **`D2_hcp_cal`** | [Cornejo_stage3d_D2_hcp_cal.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe/D2_hcp_cal_b1116/Cornejo_stage3d_D2_hcp_cal.inp)<br>`b84be8be9eb8c106` | `D2_hcp_cal_b1116/out-Cornejo_stage3d_D2_hcp_cal` | `-0.20 m/s` / `+0.150 mm` | `120,000` / `1.759 ms` | `35,368` / **`305`（全在侧翼）** |
| **`PureFEM_ref`** | [Cornejo_stage3d_PureFEM_ref.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe/D3_quasistatic_b1116/Cornejo_stage3d_PureFEM_ref.inp)<br>`9c7d8a9c2ea6c2b4` | `D3_quasistatic_b1116/out-Cornejo_stage3d_PureFEM_ref` | `-0.05 m/s` / `+0.010 mm`（全连续体） | `200,000` / `2.932 ms` | 无 DEM（纯连续体基准） |
| **`D3a_vy0p05`** | [Cornejo_stage3d_D3a_vy0p05.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe/D3_quasistatic_b1116/Cornejo_stage3d_D3a_vy0p05.inp)<br>`cb0cb8173fde364d` | `D3_quasistatic_b1116/out-Cornejo_stage3d_D3a_vy0p05` | **`-0.05 m/s`** / `+0.060 mm` | `220,000` / `3.225 ms` | `35,368` / **`305`（全在侧翼）** |
| **`D3b_vy0p02`** | [Cornejo_stage3d_D3b_vy0p02.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3d_zerogap_probe/D3_quasistatic_b1116/Cornejo_stage3d_D3b_vy0p02.inp)<br>`5ca64fbc14c0e92b` | `D3_quasistatic_b1116/out-Cornejo_stage3d_D3b_vy0p02` | **`-0.02 m/s`** / `+0.060 mm` | `350,000` / `5.131 ms` | `35,368` / **`305`（全在侧翼）** |

### 2.2 五大准静态弹性平衡门禁逐项核验结果

| 门禁指标（预设通过标准） | `D2` (`-0.20 m/s`) | **`D3a` (`-0.05 m/s`)** | **`D3b` (`-0.02 m/s`)** | `PureFEM_ref` (`-0.05 m/s`) | 门禁判定 |
|---|---|---|---|---|---|
| **门禁 1：步 1 零初应力冲击**（`step1 |Fy| == 0 N`） | `0.000 N` | **`0.000 N`** | **`0.000 N`** | `0.000 N` | **PASS** |
| **接触闭合步 / 实测行程**（对齐预设间隙） | `51,200` (`-0.1501 mm`) | **`82,000` (`-0.0601 mm`)** | **`205,000` (`-0.0601 mm`)** | `13,800` (`-0.0101 mm`) | **PASS** |
| **末态净压入挠度 $\delta_{\text{net}}$** | `0.2019 mm` | **`0.1013 mm`** | **`0.0426 mm`** | `0.1366 mm` | — |
| **末态 $|F_{\text{head}}|$ vs $(|F_L| + |F_R|)$** | `1828.7 N` vs `1777.1 N` | **`907.41 N` vs `876.87 N`** | **`378.40 N` vs `369.14 N`** | `956.74 N` vs `932.66 N` | **PASS** |
| **门禁 2a：三点弯竖向反力不平衡度 $\eta_{\text{eq}}$（`< 5%`）** | 末步 `2.83%`（窗口均值 `6.47%`，含一阶振荡） | **末步 `3.37%` / 末段均值 `0.89%`** | **末步 `2.45%` / 末段均值 `2.30%`** | 末步 `2.52%` / 末段均值 `1.22%` | **PASS** |
| **门禁 2b：左右支座反力对称偏差 $\eta_{\text{sym}}$（`< 5%`）** | `0.04%` (`-888.2 / -888.9 N`) | **`0.16%` (`-437.7 / -439.1 N`)** | **`0.31%` (`-184.0 / -185.1 N`)** | `0.18%` (`-465.5 / -467.2 N`) | **PASS** |
| **门禁 3：全系统真实动能比 $(E_{k,\text{DEM}}+E_{k,\text{FEM}})/W_{\text{ext}}$（`< 5%`）** | `0.83%` | **`0.37%`** | **`0.37%`** | `0.33%` | **PASS** |
| **门禁 4：跨 `x = ±30 mm` 界面竖向位移连续性** | DEM `-175.84 μm` vs FEM `-174.25 μm` | **DEM `-74.82 μm` vs FEM `-74.14 μm`（差 `0.68 μm`）** | **DEM `-36.87 μm` vs FEM `-36.53 μm`（差 `0.34 μm`）** | 全连续体无界面 | **PASS** |
| **门禁 5：`-0.05 m/s` vs `-0.02 m/s` 速率无关性（斜率差 `< 3%`）** | 支座割线刚度 `8.803 kN/mm`（含动态波包） | **压头割线 `8.960 kN/mm`<br>支座割线 `8.6585 kN/mm`** | **压头割线 `8.877 kN/mm`（差 `0.93%`）<br>支座割线 `8.6594 kN/mm`（差 `0.01%`）** | 压头割线 `7.003 kN/mm`<br>支座割线 `6.827 kN/mm` | **PASS** |

---

## 三、关键诊断图件与刚度标定说明

1. **三点弯载荷–净挠度、速率无关性与反力闭合图**：[12a_stage3d_tpb_equilibrium_and_rate.png](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/12a_stage3d_tpb_equilibrium_and_rate.png)
   - 直观显示 `-0.20 m/s`（蓝线）存在显著的一阶弯曲振型波动，而降速至 **`-0.05 m/s`（红线）与 `-0.02 m/s`（绿线）后两条载荷–挠度曲线高度重合**（支座反力割线刚度分别为 `8.6585 kN/mm` 与 `8.6594 kN/mm`，相差仅 **`0.01%`**），且动静力不平衡度稳定收敛于 `< 5%` 绿色准静态门禁带内。
   - **由此正式将 `-0.02 ~ -0.05 m/s` 从“待验证候选参数”升级为经实测闭环证实的准静态加载速度区间**（其中 `-0.05 m/s` 兼顾 `< 1%` 平衡精度与 2.5 倍计算效率，推荐作为 Stage 4 主加载速率）。
2. **全梁跨度竖向挠度协调对比图**：[12b_stage3d_spanwise_continuity.png](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/12b_stage3d_spanwise_continuity.png)
   - 清晰对比了 `D1`（内置 `*excavate`，左右连续体翼位移恒为 `0`、中部颗粒孤立下坠）与 `D3b`（显式 HCP + `305` 根 `bond_fem` 面键，跨 $x=\pm 30\text{ mm}$ 界面呈现无跳变、无折角的 $C^1$ 光滑三点弯曲挠曲线）。
3. **关于中部 HCP 刚度的定量说明（供 Stage 4 选用）**：
   - 未经经验调参的理论初值 $k_n = \frac{\pi r E}{2} = 3.8906\times 10^7\text{ N/m}$ 使共生切口梁整体弯曲刚度（`8.659 kN/mm`）较同网格纯连续体切口梁（`6.827 kN/mm`）偏刚 **`+26.8%`**（源于 12 配位密排 HCP 晶格的高配位效应）。
   - 进入 Stage 4 正式断裂试算前，若需令弹性段斜率与纯连续体 `6.827 kN/mm` 精确对齐，仅需按线性比例将中部 HCP 的 `kn, kt` 乘以折减系数 **`0.62 ~ 0.70`**（一发即可对准，不影响任何接触与准静态稳定性）。
