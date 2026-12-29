# ParaView VTK 三维可视化实操手册（全论文 8 大核心算例通用与逐案指南）

> **适用软件**：ParaView 5.10 / 5.11 / 5.12（Windows 64-bit）  
> **适用求解器输出**：`FemDem.exe`（Build `8.7.97`）输出的四类标准 VTK 文件：
> - `*-M-*.vtk`：FEM 连续体四面体网格（含节点坐标、位移/应力/速度场）
> - `*-dem-particles-*.vtk`：DEM 显式球体中心点云（含 `radius`、`velocity`、`displacement` 等点数据）
> - `*-dem-bonds-*.vtk`：DEM 颗粒间平行粘结键线段（含单元/点属性 `broken`：`0` = 完好，`1` = 已断裂）
> - `*-fragment-*.vtk`（可选）：断裂块体编号（用于块体着色）

---

## 一、ParaView 通用黄金配置流程（所有算例 30 秒出论文级效果图）

### 1. 加载时序 VTK 组
1. 菜单 `File` → `Open...`，定位到目标算例的 `out-<CaseName>\` 文件夹；
2. ParaView 会自动将同前缀多时间步文件折叠为组（如 `M1_W60_v2p0_800us-M-..vtk`、`...-dem-particles-..vtk`、`...-dem-bonds-..vtk`）；
3. **按住 Ctrl 同时选中这 3 个文件组** → 点击 `OK` → 左侧 `Properties` 面板点击绿色 **`Apply`**。

### 2. 让 DEM 点云变成真实半径的三维球体（必做）
1. 在 `Pipeline Browser` 中选中 `*-dem-particles-..vtk`；
2. 点击顶部工具栏 **`Glyph`**（或 `Filters → Common → Glyph`）；
3. 在 `Properties` 中精确设置：
   - **Glyph Type**：`Sphere`（`Theta Resolution = 12`，`Phi Resolution = 12` 兼顾流畅与圆润）；
   - **Scale Array**：选择 `radius`（若仅需统一球径也可切到 `No scale array` 后设 `Scale Factor = 2 * r`）；
   - **Scale Factor**：**`2.0`**（重要！因为 ParaView 默认 `Sphere` 直径 = 1.0、半径 = 0.5，乘以 `radius` 后需 `Scale Factor = 2.0` 才等于真实直径 \(2r\)）；
   - **Glyph Mode**：选 **`All Points`**（**切记不要留默认的 `Uniform Spatial Distribution (Bounds Based)`，否则只显示 5,000 颗抽样球！**）；
4. 点击 **`Apply`**，并隐藏原始 `*-dem-particles-..vtk` 的眼睛图标。

### 3. 提取并高亮显示三维裂纹面（断裂粘结键，必做）
1. 在 `Pipeline Browser` 中选中 `*-dem-bonds-..vtk`；
2. 点击 **`Threshold`**（`Filters → Common → Threshold`）；
3. 设置：
   - **Scalars**：`broken`
   - **Lower Threshold**：`0.5`，**Upper Threshold**：`1.5`
   - 点击 **`Apply`**（并隐藏原始 `*-dem-bonds-..vtk`）；
4. 在 `Display` 中将 `Coloring` 设为 `Solid Color` → **亮红色 `#D32F2F`**（或亮橙红），`Line Width` 调至 **`3.0 ~ 4.0`**，即可清晰呈现三维空间裂纹带；
5. *进阶技巧*：为避免外部完好颗粒遮挡内部三维裂纹，可将 `Glyph`（颗粒）的 `Opacity` 设为 **`0.35 ~ 0.55`**，或对 `Glyph` 加一层 **`Clip`**（沿 \(Z = 0\) 中截面剖开），内部裂纹面一览无余！

### 4. FEM 连续体网格与论文排版配色规范
1. 选中 `*-M-..vtk`，`Representation` 选 `Surface With Edges`（细网格可改 `Surface` 以免线条发黑），`Edge Color` 选浅灰 `#666666`，`Line Width = 0.5`；
2. 白色背景设置：右侧 `Properties` 拉到底部 `Background` → 选 `Single color` → **纯白 `#FFFFFF`**；
3. 导出高清静态图：`File → Save Screenshot...` → 分辨率设为 `2400 × 1350`（300 DPI 级别），勾选 `Transparent Background`（可选）；
4. 导出动画：`File → Save Animation...` → 选 `.avi` / `.ogv` 或 `.png` 序列帧（帧率 `10 ~ 15 fps`）。

---

## 二、全论文 8 大核心算例 ParaView 逐案参数速查表

| 算例 | 打开目录 | 核心图层组合 | 推荐着色变量与色带（Colormap） | 推荐相机视角与剖切技巧 |
| :--- | :--- | :--- | :--- | :--- |
| **01. §4.1 P1 单轴拉压** | `P1_uniaxial_coordination_benchmark\formal_run\out-U3_TensMatch_T_slow\` | `M` + `dem-particles (Glyph 2×r)` | `displacement` 的 `Y` 分量（单位转为 \(\mu\mathrm{m}\)），`Cool to Warm`，范围 `[-30, 0] μm`（拉）或 `[0, +30] μm`（压） | 设为 `+X` 或斜 45° 轴测，将 \(Y\) 轴横向平放便于观察双界面连续渐变 |
| **02. §4.2 悬臂梁大变形** | `out-cantilever_quasistatic_C2\`（及 `_C1`, `_C3`） | `M` + `dem-particles (Glyph 2×r)` | 挠度分量（`displacement` 垂向分量），`Viridis` 或 `Turbo`，开启 `Surface With Edges` | 正视侧面（`+Z` 视图）清晰展示悬臂梁弯曲挠度曲线与跨界面连续性 |
| **03. §4.3 P0 弹性应力波** | `P0_stress_wave_benchmark\formal_46000\out-P0_C_match_coupled\` | `M` + `dem-particles (Glyph 2×r)` | FEM 网格选 **`V`** 的 `Y` 分量、DEM 颗粒选 **`velocity`** 的 `Y` 分量，`Turbo` 或 `Cool to Warm`，固定范围 **`[-0.014, +0.002] m/s`**（即 `[-14, +2] mm/s`）观察 `30 / 60 / 90 μs` 波包 | 侧视平放全杆，固定色带上限使波包峰值与双界面透射/微反射一目了然 |
| **03b. §4.4 基础沉降五面盒状共生** | `Ch4_4_4_5_V100_Bundle\out-S2_Sym_Match_ct11\`（及 `Ch4_4_4_5_V100_Bundle_v2\out-S0_PureFEM_v2_ct11\`） | `M` + `dem-particles (Glyph 2×r)` + 共同施加 `Clip (Z≤0)` | FEM 网格选 `U` 的 `Y` 分量、DEM 颗粒选 `displacement` 的 `Y` 分量，`Cool to Warm` 或 `Turbo`，色带锁死在 **`[-65, 0] μm`** | 斜 30° 轴测查看 `Z ≤ 0` 半剖面，直观展现三维 Boussinesq 半圆状沉降泡光滑穿过左/右/前/后/底 5 个耦合界面 |
| **03c. §4.5 Kirsch 圆孔应力集中（正式定稿）** | `Ch4_5_Kirsch_Hole_V100_Bundle\out-K2_Sym_Match_ct11\`（及 `out-K0_PureFEM_ct11`） | `M` + `dem-particles (Glyph 2×r)` | 径向/竖向位移 `U` 或环向应力场，`Cool to Warm` / `Turbo`，观察孔边 5:1 环向应力集中与四壁 25 μm 跨界面光滑过渡 | 正视 `+Z` 平面（查看圆孔周边应力集中与拱顶径向收敛） |
| **历史（已替代，不占 §4.5）. 跨双界面剪切** | `Ch4_5_PureShear_V100_Bundle_v2\out-SH1_Sym_Raw_ct11\` | `M` + `dem-particles (Glyph 2×r)` | 用末帧坐标减首帧坐标得到水平位移 `ux`，`Cool to Warm`，色带 **`[0, 30] μm`** | 相机沿 `+Z`，`Y` 轴向上，同时看到两道水平界面和顶面剪切 |
| **04. §5.1 巴西劈裂定版 `D_v3`** | `brazil共生-离散元-lsdyna对比\reports_D峰邻诊断输出准备_20261130\diag_V100_pack\wallpack_strip_prep\out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11\` | `M` + `dem-particles (Glyph 2×r)` + `dem-bonds (Threshold broken>0.5)` | **PPT 双高颜值方案**：①【蓝绿对称张开图】FEM 选 `U` 的 `X` 分量、DEM 选 `displacement` 的 `X` 分量，蓝→青→绿色带 `[-120, +120] μm`，直观展现左翼蓝/右翼绿对称劈裂；②【深蓝猩红断键图】FEM 与完好键网设深海军蓝，断键设亮猩红 `Line Width = 3.0` | 正视圆盘端面（`+Z` 视图），对比 `120k`（峰前）/`140k`（贯通）/`200k`（两翼对称张开） |
| **05. §5.2b Cornejo 斜界面** | `out-Cornejo_skew_v01_stage3b_fracture_ct11\` | `M`（半透明 `0.45`）+ `dem-particles (Opacity 0.45)` + `dem-bonds (broken>0.5)` | 重点突出三维空间螺旋裂纹面：将断键转为 `Tube` Filter（半径 `0.6 mm`）亮红渲染 | **双视角**：正视（`+Z`）看扩展高度，斜 35° 三维轴测看 I+III 空间螺旋扭转角 |
| **06. §5.2c SENDB 多角度** | `SENDB_multimode\formal_run\out-SENDB_b00\`（及 `_b20`, `_b30`, `_b459`） | `M`（淡蓝）+ `dem-particles (Opacity 0.55)` + `dem-bonds (broken>0.5, 亮红)` | FEM/DEM 浅灰蓝底色 + 亮红断键；可叠加 `Clip (Z=0)` 看切口尖端起裂角 \(\theta_0\) | 正视 `+Z` 平面（对标实验照片起裂角）+ 斜 30° 轴测（观察全厚三维裂纹面） |
| **07. §5.3–5.4 Mode-I 动态裂纹板** | `ModeI_layered_plate\stage1_full\out-M1_W60_v2p0_800us\`（及 `stage2_width\out-M1_W40/W80/FullDEM`） | `M` + `dem-particles` + `dem-bonds (broken>0.5, 亮红)` | FEM 用 `Solid Color`（浅蓝灰），DEM 用 `velocity` 幅值或浅暖灰，断键亮红 `Line Width = 3.0` | 正视 `+Z` 平面对比 `400 / 608 / 768 / 800 μs` 裂纹尖端位置 \(a(t)\) 与 `W40/W60/W80/FullDEM` 条带对比 |
| **08. §5.5 TBM 滚刀破岩** | `out-disc_cutter_roll_sym_iface2_e104_full_st158\` vs `..._dem_formal_full_st158\` | `M`（滚刀+远场岩体）+ `dem-particles` + `dem-bonds (broken>0.5)` | 滚刀金属深灰 `#546E7A`，远场 FEM 浅蓝，DEM 岩体按 `displacement` 幅值或 `velocity` 着色（`Plasma`），破碎区断键亮红 | 斜 35° 俯视三维轴测展示滚刀滚动碾压破岩槽 + 垂直滚道横截面 `Clip` 展示压碎核与侧向裂纹 |

---

## 三、常见问题排雷（FAQ）

1. **为什么加载 `dem-particles` 后球体太小或重叠成一团？**
   - 检查 `Glyph` 的 `Scale Array` 是否选了 `radius`、`Scale Factor` 是否为 `2.0`（若 `Glyph` 的 `Sphere` 半径被手动改成了 `1.0`，则 `Scale Factor` 应为 `1.0`）。
2. **为什么只显示了局部几千颗球，试件看起来像被“啃缺”了？**
   - `Glyph Mode` 默认是 `Uniform Spatial Distribution (Bounds Based)` 且上限 `5000` 颗，务必改为 **`All Points`**。
3. **如何只看某一个物理步的精确状态？**
   - 顶部时间控制条点击 `Time` 下拉框直接跳到目标步数（如 `15200` 步对应 Mode-I 的 `608 μs`），或勾选 `View → Animation View` 查看全部可用时间步。
4. **如何给刚体压头/支座单独上色？**
   - 在 `M` 网格上加 `Threshold` 按材料号/块体号（`material_id` 或 `ElementBlockIds`）拆分成岩体与钢压头，分别设色即可。
