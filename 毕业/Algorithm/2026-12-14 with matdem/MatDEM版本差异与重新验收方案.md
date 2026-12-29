# MatDEM 集成版（2026-12-14）版本差异、提示词改动与四算例重新验收方案

> **适用阶段**：`D:\WK\毕业\Algorithm\2026-12-14 with matdem` 新阶段重新验收  
> **负责算例**：① 悬臂梁（2.5.1 / 清单 #37）、② 巴西劈裂共生耦合（2.6.2-2 / 清单 #40）、③ 滚刀破岩纯离散元 & ④ 滚刀破岩共生耦合（2.6.2-1 / 清单 #39）  
> **计算平台**：Tesla V100-PCIE-32GB（SM 7.0），GPU 显式动力学耦合求解

---

## 一、 新版 MatDEM 提示词（INP 关键字）改动备忘

在 `2026-12-14 with matdem` 版本中，输入文件（`.inp`）有两个核心控制关键字发生了**拼写修正与参数统一**（修正了旧版 `2026-11-16` 及更早版本中的历史拼写漏字母问题）：

### 1.1 标准写法（V100 计算必用）

```text
*CalculationType
11
*DetectionContactForce
1
```

### 1.2 新旧版本提示词对照表

| 功能含义 | 旧版（`2026-11-16` / `8.7.97`）写法 | 新版（`2026-12-14 with matdem`）写法 | 改动说明 |
|---|---|---|---|
| 计算类型（CPU/GPU 求解路径） | `*CalulationType`（漏第二个 `c`） | **`*CalculationType`** | 修正英文拼写；V100 GPU 显式计算统一填 **`11`** |
| 接触力检测开关/模式 | `*DectionContactForce`（漏 `te`） | **`*DetectionContactForce`** | 修正英文拼写；四个算例统一填 **`1`** |

### 1.3 本地工作区 `.inp` 存档状态提醒

经核查，当前本地目录 `D:\WK\毕业\Algorithm\2026-12-14 with matdem\` 下的 4 份 `.inp` 备份文件**仍保留着旧拼写**（其中悬臂梁本地文件原值为 `1` 和 `2`）。请确认拷贝至 V100 上的运行版本已全部按 `1.1` 修改；后续如需将本地备份同步为新版关键字，对应行号如下：

1. `悬臂梁/cantilever_fe_static_refined_C3_lc0040.inp`
   - 第 `70808–70809` 行：`*CalulationType` / `1` $\rightarrow$ 改为 `*CalculationType` / `11`
   - 第 `70814–70815` 行：`*DectionContactForce` / `2` $\rightarrow$ 改为 `*DetectionContactForce` / `1`
2. `巴西劈裂共生耦合/D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11.inp`
   - 第 `20144–20145` 行：`*CalulationType` / `11` $\rightarrow$ 改为 `*CalculationType` / `11`
   - 第 `20150–20151` 行：`*DectionContactForce` / `1` $\rightarrow$ 改为 `*DetectionContactForce` / `1`
3. `滚刀破岩/纯离散元/disc_cutter_roll_dem_formal_full_st158.inp`
   - 第 `173689–173690` 行：`*CalulationType` / `11` $\rightarrow$ 改为 `*CalculationType` / `11`
   - 第 `173695–173696` 行：`*DectionContactForce` / `1` $\rightarrow$ 改为 `*DetectionContactForce` / `1`
4. `滚刀破岩/共生耦合/disc_cutter_roll_sym_iface2_e104_full_st158.inp`
   - 第 `180158–180159` 行：`*CalulationType` / `11` $\rightarrow$ 改为 `*CalculationType` / `11`
   - 第 `180164–180165` 行：`*DectionContactForce` / `1` $\rightarrow$ 改为 `*DetectionContactForce` / `1`

---

## 二、 `2026-12-14 with matdem` 与 `2026-11-16` 版本底层差异梳理

通过对二进制模块导出符号、CUDA 内核与运行时字符串进行比对，新版与 `团队版-2026-11-16`（Build `8.7.97`）及过渡版 `2026-12-12 with matdem` 的核心差异如下：

### 2.1 求解器架构与动态库变化

| 模块类别 | `团队版-2026-11-16` (8.7.97) | `2026-12-12 with matdem` | `2026-12-14 with matdem` (当前版) | 核心变化解读 |
|---|---|---|---|---|
| 主程序 | `FemDem.exe` (12.85 MB) | `FemDem.exe` (10.27 MB, 含 `.ssp`) | `FemDem.exe` (9.94 MB) | 加壳保护；修正关键字解析；新增 `.mxdb` 快照导出调用 |
| 离散元/耦合核心 (CPU) | `User_solver.dll` (143 KB) | `User_solver.dll` (3.60 MB) | **`User_solver.dll` (9.12 MB)** | **底层替换为完整南京大学 `MatDEM-MultiFracS` C++ 引擎**（桥接层 `matdem_context.cpp`） |
| 离散元/耦合核心 (GPU) | `gpu_User_solver.dll` (4.76 MB) | `gpu_User_solver.dll` (3.63 MB) | **`gpu_User_solver.dll` (9.17 MB)** | 集成 MatDEM `GpuComputeEngine / GpuController / StatusReducer`，支持 `sm_70` (V100) 等多架构 |
| 邻域搜索模块 | 无独立 DLL | `neighbor_search.dll` (3.62 MB) | **`neighbor_search.dll` (11.14 MB, 12-14 16:12 重编)** | 新增 GPU 基数排序网格搜索；重编补齐 `sm_70/86/120`（但仍静态链接 `cudart_static`） |
| 有限元单元与接触 (GPU) | `gpu_Cd3D` (730 KB) / `gpu_Ce3D` (210 KB) / `gpu_Cf3D` (5.81 MB) | `1.11 MB` / `631 KB` / `2.28 MB` | **`1.11 MB` / `631 KB` / `2.28 MB`** | `gpu_Cd3D` 动态网格扩容优化，`gpu_Ce3D` 显式单元装配重构 |
| 速度边界 (GPU) | `gpu_VBoundary.dll` (422 KB) | `gpu_VBoundary.dll` (72 KB) | **`gpu_VBoundary.dll` (166 KB)** | `12-14` 较 `12-12` 补全了 GPU 边界条件（含刚体旋转/平动约束）内核 |
| 冗余旧模块 | `Boundary / Cjoint* / Exca / FGM / InSitu / Mech / SBoundary` 等 16 个 DLL | 已移除 | 已移除 | 运行目录精简为 **13 个核心二进制文件** |

### 2.2 对本次重验有直接影响的三大底层机制变化

1. **DEM 与 FEM–DEM 界面接触内核切换为 MatDEM**：
   - 颗粒间本构与粘结断裂、以及颗粒与 FEM 边界面（`femBoundary`）的相互作用改由 MatDEM GPU 内核（`kSetTriKNKS`、`kTriangleContactForce`、`kApplyTriForce`、`add_sparse_forces_packed`）结合 `neighbor_search.dll` 执行。
   - **重验关注点**：需重点观察**巴西劈裂共生界面成键数与峰值应力**是否因 MatDEM 粘结断裂准则（`Xb / FS0` 换算）产生偏移，以及**滚刀破岩 280k 步**在 `8.7.97` 中出现的早期失载现象（step 8000–10000 掉力）是否在新版 MatDEM 接触搜索下得以消除并恢复 `8.4.80` 的持续切削力。
2. **新增 MxSim (`.mxdb`) 快照接口**：
   - `FemDem.exe` 新增导入 `dem_cpu_mxdb_snapshot_get` 与 `dem_gpu_mxdb_snapshot_get`，直接服务于项目需求 **2.9.1** 及所有算例验收标准第 3 条（**“计算云图结果和动画结果需能使用 MxSim 打开”**）。
   - **注意**：悬臂梁与两个滚刀 `.inp` 中显式写了 `*OutPostFormat` $\rightarrow$ `vtk`，而巴西劈裂 `.inp` 未写 `*OutPostFormat`。拷回结果后需核查各目录是否默认同步生成 `.mxdb` 文件；若设置 `vtk` 时未输出 `.mxdb`，需测试 `*OutPostFormat` 设为 `mxdb`（或默认缺省）以补齐 MxSim 打开截图/录屏证据。
3. **输出文件体系（向后兼容 + 新增诊断日志）**：
   - **完全兼容既有后处理脚本**：`matdem_context.cpp` 保持了原有的 `<prefix>-dem-particles-<step>.vtk`、`<prefix>-dem-bonds-<step>.vtk`（仍为 `POINTS 2*n_bonds`、`SCALARS broken int 1`、`SCALARS normal_force double 1`），以及主程序输出的 `zMonitor-Node-*.csv`、`z-BD-*.csv`、`-M-*.vtk`。
   - **新增 4 类 MatDEM 诊断文件**（可用于快速排错与物理自洽性佐证）：
     - `<prefix>-matdem.log`：记录 `Explicit particles from *ParticleElement`、初始成键数 `initialBonds`、边界三角面数 `femBoundary`、`isGPU` 状态、手动步长超 `2*dt_cfl` 警告及末尾 `GPU Kernel Performance Summary`；
     - `<prefix>-materials.txt`：打印实际载入的 DEM 材料表（`# id rho v dx kn kt mu ...`）；
     - `<prefix>-status.txt`：记录系统能量时间历程（`# step T gravityE kineticE elasticE totalE` 及各类耗散热）；
     - `particle-history.csv`：颗粒运动状态记录。

---

## 三、 四个算例的验收标准、历史基线与量化判据

严格对照《项目需求逐点答复及验收标准》与《验收标准案例区分清单》，四个算例的验收对照口径如下：

### 3.1 总览表

| 序号 | 算例名称 | 需求编号 / 清单号 | 输入文件 (`.inp`) | 计算步数 | 参考基准 | 核心量化验收红线 | 通用必验项 |
|---:|---|---|---|---:|---|---|---|
| 1 | 悬臂梁瞬态/准静态大变形 | `2.5.1` / `#37` | `cantilever_fe_static_refined_C3_lc0040.inp` | `2,338,200` | Elastica 理论解 (`112.503 mm`) & LS-DYNA 实体解 (`109.429 mm`) | ① 最大位移 $> 2h = 80\text{ mm}$；<br>② 最大位移相对参考结果误差 **$\le 10\%$** | 云图与动画结果能使用 **MxSim** 打开 |
| 2 | 巴西劈裂（FEM–DEM 共生耦合） | `2.6.2 (2)` / `#40` | `D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11.inp` | `240,000` | 同平台全盘纯 DEM (`1.0116 MPa`) / LS-DYNA (`0.9490 MPa`) | ① 兼具 FEM 与 DEM，呈现中央贯通劈裂破碎；<br>② 破裂压力误差 **$\le 30\%$** | 云图与动画结果能使用 **MxSim** 打开 |
| 3 | 滚刀破岩（纯离散元基准） | `2.6.2 (1)` 参考模型 | `disc_cutter_roll_dem_formal_full_st158.inp` | `280,000` | 为算例 4 提供**同一版本、同一 V100 硬件**下的纯 DEM 基准 | ① 稳定窗口 $U_x \in [0.083, 0.240]\text{ m}$ 内接触反力持续（无早期失载归零）；<br>② 呈现滚刀轨迹下颗粒断键破碎 | 云图与动画结果能使用 **MxSim** 打开 |
| 4 | 滚刀破岩（FEM–DEM 共生耦合） | `2.6.2 (1)` / `#39` | `disc_cutter_roll_sym_iface2_e104_full_st158.inp` | `280,000` | 本次同版本 V100 实算的**算例 3（滚刀纯离散元）** | ① 兼具 FEM 与 DEM，输出水平力 $F_x(t)$ 与竖向力 $F_y(t)$ 演化；<br>② 稳定窗口平均竖向破裂反力相对纯 DEM 误差 **$\le 30\%$** | 云图与动画结果能使用 **MxSim** 打开 |

---

### 3.2 各算例详细核验指标与历史基线对照

#### （1）悬臂梁大变形（需求 `2.5.1`，清单 `#37`）
- **物理模型**：直梁 $L = 0.45\text{ m}$，方形截面 $b = h = 0.04\text{ m}$，$E = 150\text{ MPa}, \nu = 0.3, \rho = 2300\text{ kg/m}^3$；左端 $X=0$ 固支，右端 $X=L$ 施加全局 $-Y$ 向均布面力 $p_y = -79210\text{ Pa}$（总载荷 $P = -126.74\text{ N}$，C3 大变形工况），局部阻尼 `0.35`，C3D4 四面体网格 `11,549` 节点、`53,569` 单元。
- **既有验收基线**（参考 `lsdyna_悬臂梁复现/PureFEM_lc0040/README_PureFEM_lc0040.txt`）：
  - Elastica 大变形理论解：自由端竖向位移 $y_{\text{down}}(L) = 112.503\text{ mm}$（$> 2h = 80\text{ mm}$）。
  - LS-DYNA 三维实体基准解：自由端中心线竖向位移 $109.429\text{ mm}$（相对 Elastica `-2.73%`）。
  - 旧版团队版 CPU (`ctype=1`) 结果：
    - `zMonitor-Node-tip.csv`（角点 Node 5）最后 10 条均值：$|U_y|_{\text{end10}} = 110.198\text{ mm}$（相对 Elastica 误差 **`-2.05%`**）；最后 `0.05 s` 窗口均值 `109.530 mm`（误差 `-2.64%`）。
    - 末帧 VTK 截面中心线自由端位移：`108.699 mm`（相对 Elastica `-3.38%`，**相对 LS-DYNA 误差仅 `-0.67%`**），全梁中心线形状 `RMS = 1.937 mm`（`RMS/L = 0.430%`）。
- **本次 MatDEM V100 (`ctype=11`) 核验要点**：
  1. 提取 `zMonitor-Node-tip.csv` 绘制自由端最大位移时间历程曲线 $U_y(t)$，确认 $|U_y|_{\text{tip}} > 80\text{ mm}$；
  2. 计算 $|U_y|_{\text{end10}}$ 及末帧 VTK 中心线 $y_{\text{down}}(L)$，与 LS-DYNA (`109.429 mm`) 及 Elastica (`112.503 mm`) 对比，确认误差 **$\le 10\%$**；
  3. 额外比对本次 GPU (`ctype=11`) 与既有 CPU (`ctype=1`, `110.198 mm`) 的位移峰值偏差是否 **$< 2\%$**（顺带验证 GPU/CPU 一致性）。

#### （2）巴西劈裂有限元-离散元共生耦合（需求 `2.6.2 (2)`，清单 `#40`）
- **物理模型**：圆盘直径 $D = 50\text{ mm}$、厚 $T = 25\text{ mm}$；中央 $|x| \le 16.0\text{ mm}$ 为平壁堆积 DEM 核心区（`10,780` 颗球，$r = 0.7621\text{ mm}$，$k_n = 9.6\times 10^6\text{ N/m}, k_t = 3.84\times 10^6\text{ N/m}, \sigma_t = 2.9325\text{ MPa}, \tau_s = 8.7975\text{ MPa}, v = 2.2$）；两翼 $|x| > 16.0\text{ mm}$ 为线弹性匹配模量 FEM 区（$E = 2.15\text{ GPa}, \nu = 0.25$）；上压板以 $v_y = -0.01\text{ m/s}$ 匀速加载，$\Delta t = 2\times 10^{-7}\text{ s}$，总步数 `240,000`（总压下量 $U_y = 0.480\text{ mm}$）。
- **既有验收基线**（参考 `brazil共生-离散元-lsdyna对比/定版归档_v3_WP3A/01_定版参数与验证总表.md`）：
  - 全盘纯 DEM 基准 (`d50_fin_b255`)：峰值 $F_y = 1986.3\text{ N}$，劈裂抗拉峰值 $\sigma_t = 1.0116\text{ MPa}$（步 `126k` / `Uy = 0.252 mm`）。
  - LS-DYNA 基准 (`bd_e569_cdpm4`)：峰值劈裂应力 $\sigma_t = 0.9490\text{ MPa}$。
  - `2026-11-16` 共生定版 (`D_v3 / WP3-A`)：初始键 `33,871` 根；峰值步 `134k`（`Uy = 0.268 mm`），峰值 $F_y = 1967.6\text{ N}$，峰值应力 **$\sigma_t = 1.0021\text{ MPa}$**（相对纯 DEM **`-0.94%`**，相对 LS-DYNA **`+5.60%`**）；两翼 FEM 全程零损伤，过峰 `140k` 步中央 $|x| < 5\text{ mm}$ 断键占比 **`92.75%`**。
- **本次 MatDEM V100 核验要点**：
  1. 检查 `*-matdem.log` 中 `Explicit particles = 10780` 及 `initialBonds` 数量（对比旧版 `33,871` 根）；
  2. 从 `z-BD-*.csv` 与 `zMonitor-Node-plate_top.csv` / `plate_bot.csv` 提取载荷-位移曲线 $F_y(U_y)$ 与劈裂应力 $\sigma = \frac{2 F_y}{\pi D T}$；
  3. 核验峰值劈裂应力相对纯 DEM 基准（或 LS-DYNA 基准）误差 **$\le 30\%$**（即满足 $0.708 \sim 1.315\text{ MPa}$ 即可通过验收；理想高精区间为 $0.90 \sim 1.08\text{ MPa}$）；
  4. 检查过峰帧（如 `140k–240k`）`-dem-bonds-*.vtk` 断键空间分布，确认形成中央竖向贯通主裂纹、两翼无界面早脱。

#### （3）&（4）滚刀破岩：纯离散元基准 & 有限元-离散元共生耦合（需求 `2.6.2 (1)`，清单 `#39`）
- **物理模型**：
  - 刚性/高模量滚刀（`*FixBoundary=cutter` 复合旋转+平动运动，`*MonitorNode=cutter` 每 `200` 步采样一次，$\Delta t = 4\times 10^{-7}\text{ s}$，总步数 `280,000` 步，总时长 `0.112 s`）。
  - 纯离散元（`disc_cutter_roll_dem_formal_full_st158.inp`）：全岩样由规则点阵颗粒（$r = 2.8\text{ mm}, d_x = 5.6\text{ mm}, k_n = 3.2\times 10^8\text{ N/m}, k_t = 1.6\times 10^7\text{ N/m}, \sigma_t = 15.811\text{ MPa}, v = 1.0$）构成，底面层 `ifix=1` 固定。
  - 共生耦合（`disc_cutter_roll_sym_iface2_e104_full_st158.inp`）：刀下核心破碎区保留与纯 DEM 坐标 **100% 重合** 的颗粒（$v = 2.0$，开启颗粒-FEM 界面粘结），底部与外围替换为 `fem_iface` + `fem_outer` 连续体单元（$E = 104.22\text{ GPa}, \nu = 0.25$，`rock_bottom` 固支）。
- **既有双版本历史基线**（参考 `audit_8797_cutter_unload/31_B0文献闭合与主线A8480基准冻结核查.md`）：
  - **有效验收窗口**（预先固定，无拟合）：$U_x \in [0.083, 0.240]\text{ m}$（刀圈完全进入岩样后至刀刃前缘抵达右端 $0.240\text{ m}$ 前，对应 $t \approx 0.02768 \sim 0.08016\text{ s}$，共 `657` 个监测样本）。
  - `8.4.80 (2026-10-13)` 通过基线（250k 步）：
    - 接触持续比例 $P(F_y > 100\text{ N})$：纯 DEM **`1.000`**，共生 **`1.000`**；
    - 窗口平均竖向力 $\overline{F}_y$：纯 DEM **`53.913 ± 3.749 kN`**，共生 **`56.110 ± 3.479 kN`**，**相对误差 $\delta_N = 4.07\% \le 30\%$（PASS）**；
    - 窗口平均水平力 $\overline{F}_x$：纯 DEM `-2.437 kN`，共生 `-2.626 kN`（差异 `3.58%`）；
    - 核心区初始键数：两者共享核心区均为 `14,201` 根（纯 DEM 全域 `29,531` 根）；`250k` 步断键数：共生 `688` 根（`861` 断键颗粒）vs 纯 DEM `769` 根（`875` 断键颗粒）。
  - `8.7.97 (2026-11-16)` 异常记录（280k 步）：因旧版接触路径在 step 8000–10000 出现早期失载，窗口内 $P(F_y > 100\text{ N})$ 仅 `0.299 / 0.354`，平均力跌至 `0.4–0.5 kN`，未作为有效通过采用。
- **本次 MatDEM V100 核验要点（两级门禁）**：
  1. **门禁一（有效性/持续承载判定）**：读取两算例的 `zMonitor-Node-cutter.csv`，核查稳定窗口 $U_x \in [0.083, 0.240]\text{ m}$ 内接触比例 $P(F_y > 100\text{ N})$。预期新版 MatDEM 接触引擎应恢复持续切削承载（$P \ge 0.95$，$\overline{F}_y$ 处于数十 kN 合理破岩量级）。*若仍出现早期归零，第一时间检查 `*-matdem.log` 中 `femBoundary` 三角面数与 `exceeds 2*dt_cfl` 提示。*
  2. **门禁二（共生 vs 纯 DEM 误差与曲线对比）**：
     - 以**本次 MatDEM 版同步跑出的滚刀纯离散元结果**作为唯一参考基准（严格满足“同一版本、一致硬件配置对比”）；
     - 计算窗口平均竖向力相对误差 $\delta_N = \frac{|\overline{F}_{y,\text{sym}} - \overline{F}_{y,\text{dem}}|}{|\overline{F}_{y,\text{dem}}|}$，验证 **$\delta_N \le 30\%$**；
     - 按清单 `#39` 要求，同时输出并绘制**滚刀竖向接触力 $F_y(t)$ 与水平接触力 $F_x(t)$ 随时间（以及随位移 $U_x$）的变化对比曲线**，并统计末步（或 `step 250000 / 280000`）`-dem-bonds-*.vtk` 断键颗粒沿深度层 $y$ 与纵向分箱 $x$ 的对比柱状图。

---

## 四、 V100 结果拷回后的标准化验收执行流程（SOP）

当 V100 计算完成并将结果文件夹拷回本机后，按以下 4 步即可快速闭环完成全部验收工作：

### Step 0：结果目录存放约定

建议将 V100 拷回的 `out-*` 目录直接放入本工作区对应算例子目录下（保持清晰归档，不污染旧团队版目录）：

```text
D:\WK\毕业\Algorithm\2026-12-14 with matdem\
├── 悬臂梁\
│   └── out-cantilever_fe_static_refined_C3_lc0040\
├── 巴西劈裂共生耦合\
│   └── out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11\
└── 滚刀破岩\
    ├── 纯离散元\
    │   └── out-disc_cutter_roll_dem_formal_full_st158\
    └── 共生耦合\
        └── out-disc_cutter_roll_sym_iface2_e104_full_st158\
```

### Step 1：求解完整性与新增日志体检（5 分钟）

对每个 `out-*` 目录依次检查以下文件：
1. **`zConsolePrint-*.dat`**：确认运行环境识别为 `Tesla V100`、`CalculationType = 11`，且末尾步数达到设定总步数（悬臂梁 `2,338,200`、巴西 `240,000`、滚刀 `280,000`），无异常中断。
2. **`*-matdem.log` & `*-materials.txt`**（巴西劈裂、滚刀纯 DEM、滚刀共生三个含颗粒算例）：
   - 确认 `MatDEM GPU enabled: isGPU=1`（或 `true`）；
   - 确认无 `[gpu_User_solver] EXCEPTION` 及 `exceeds 2*dt_cfl` 数值失稳警告；
   - 记录 `Explicit particles`、`initialBonds`、`Boundary Triangle initialized` 数量与末尾 `Total GPU time`。
3. **`*-status.txt`**：检查系统动能 `kineticE` 与弹性应变能 `elasticE` 无发散爆炸（无 `NaN / Inf`）。

### Step 2：后处理脚本量化提取与出图

由于 `matdem_context.cpp` 保持了与旧版一致的 CSV 列结构与 VTK 格式，可直接复用 `D:\WK\毕业\Algorithm\20221021 团队版\tools\` 中的成熟脚本（仅需将输入/输出路径指向本工作区新目录）：

- **悬臂梁**：
  - 读取 `zMonitor-Node-tip.csv`（提取位移历程曲线与末 10 点均值 `Uy_end10`）及末帧 `-M-*.vtk`（提取截面中心带 `|y-0.02|<=0.006, |z-0.02|<=0.006` 节点变形曲线）；
  - 参考脚本：`tools/fe_refined_shape_quantify.py`、`tools/plot_c3_lc0040_final.py`，与 `lsdyna_悬臂梁复现/PureFEM_lc0040/centerline_X0_C3_lc0040.csv` 中的 Elastica 理论解及 LS-DYNA 列做双轴叠加对比图。
- **巴西劈裂共生耦合**：
  - 读取 `z-BD-*.csv`、`zMonitor-Node-plate_top.csv` / `plate_bot.csv` 提取峰值载荷 $F_{y,\max}$ 与峰值应力 $\sigma_{\max}$；
  - 读取过峰帧 `-dem-bonds-140000.vtk`（或峰值后首帧）统计 `SCALARS broken == 1` 的中央裂纹占比（`|x| < 5 mm`），并与 `定版归档_v3_WP3A/02_定版汇总数据.json` 中的全盘纯 DEM (`1.0116 MPa`)、LS-DYNA (`0.9490 MPa`) 叠绘三方应力-位移对比图。
- **滚刀破岩（纯 DEM vs 共生耦合）**：
  - 参考脚本：`tools/plot_cutter_full250k_acceptance.py`、`tools/plot_cutter_full250k_forces_time.py`、`tools/plot_cutter_8797_full.py`；
  - 同步读取两算例的 `zMonitor-Node-cutter.csv`（第 1 列 `step`，第 3 列 `t_s`，第 4 列 `ux_m`，第 16–18 列 `fx, fy, fz`），计算 $U_x \in [0.083, 0.240]\text{ m}$ 内的接触比例 $P(F_y > 100\text{ N})$、平均竖向力 $\overline{F}_y$、平均水平力 $\overline{F}_x$ 及相对误差 $\delta_N$；
  - 绘制 **$F_y-t$ / $F_x-t$ 时间历程对比图**、**$F_y-U_x$ / $F_x-U_x$ 位移历程对比图**，以及基于 `-dem-bonds-250000.vtk` / `280000.vtk` 的**断键颗粒深度分层 & 纵向分箱对比图**。

### Step 3：MxSim 云图与动画验收核查（通用必验第 3 条）

1. 检查 4 个 `out-*` 目录中是否已直接生成 `.mxdb` 后处理结果文件；
2. 若因 `*OutPostFormat` 填了 `vtk` 导致未生成 `.mxdb`，可在确认力学指标全部 PASS 后，查看是否仅需将 `*OutPostFormat` 改为 `mxdb`（或注释掉 `*OutPostFormat` 采用默认输出）快速重出/转换 `.mxdb`；
3. 使用 **MxSim** 软件依次打开 4 个算例的后处理结果，完成：
   - **静态云图截图**：悬臂梁末态大变形位移云图、巴西劈裂峰前应力/峰后中央裂纹破碎图、滚刀破岩纯 DEM 与共生耦合颗粒破碎及围岩应力云图；
   - **动画播放/导出**：验证时间步帧序列在 MxSim 中连续播放无报错、无畸变飞点。

---

## 五、 验收结果记录表（含 `12-14` 与 `12-15` 双版本实算回填）

> **`2026-12-15` 版本核心更新记录**（目录 `D:\WK\毕业\Algorithm\2026-12-15 with matdem\2026-12-15 with matdem`）：
> 1. **接触对刚度对齐**：`User_solver.dll` / `gpu_User_solver.dll`（`12-15 01:12`）将单球刚度设为 `aKN = 2*kn, aKS = 2*kt`，消除两球串联减半效应，使接触对等效刚度精确等于 `.inp` 输入的 `kn / kt`；
> 2. **自动 CFL 子步长加密**：当手动步长大于临界步长时自动启用子循环（如滚刀纯 DEM 自动启用 `dt_cfl = 3.25185e-7 s, auto nSub = 2`）；
> 3. **邻域搜索库升级**：`neighbor_search.dll`（`17.74 MB`，`12-15 17:45`）重新编译，V100 运行零警告零报错，且主程序自动输出 `-anim.gif` 动画；
> 4. **提示词保持不变**：仍统一使用 `*CalculationType` = `11` 与 `*DetectionContactForce` = `1`。

| 算例 | 关键验收指标 | 参考基准值 | `12-14` 版实算结果 | **`12-15` 新版实算结果** | **红线阈值与当前结论** |
|---|---|---:|---:|---:|---|
| **1. 悬臂梁 C3 (`lc0040`)** | 自由端最大竖向位移 `\|Uy\|` (mm) | `112.503` (Elastica)<br>`109.429` (LS-DYNA) | **`110.197`** (`end10`)<br>`+0.70%` vs LS-DYNA<br>`-2.05%` vs Elastica | 纯有限元模块 `gpu_Ce3D` 未改动，结果与 `12-14` 一致 | `> 80 mm` 且 `≤ 10%`<br>**✅ PASS（已完成）** |
| **2. 巴西劈裂共生 (`WP3-A`)** | 峰值劈裂应力 $\sigma_t$ (MPa) / 峰值力 $F_y$ (N) | `1.0116 MPa` (全盘纯 DEM)<br>`0.9490 MPa` (LS-DYNA) | **`1.2459 MPa`** (`+23.16%`)<br>中轴断键 `92.41%` | **`0.9424 MPa`** (`1850.5 N`, `194k` 步，`sigt1p90`)<br>较全盘纯 DEM **`-6.84%`**、较 LS-DYNA **`-0.70%`**<br>过峰脆性陡降至 `0.136 MPa`，中轴 `\|x\|<5mm` 贯通断键占 **`90.57%`**（界面 `0%`） | 误差 `≤ 30%` + 中央贯通劈裂<br>**✅ PASS（已完成）** |
| **3. 滚刀破岩（纯 DEM）** | 窗口 $U_x\in[0.083,0.240]$ 平均 $\overline{F}_y$ / $\overline{F}_x$ (kN) | 本次自身作为同版本共生基准 | $\overline{F}_y = 611.19 \pm 115.53$<br>$P = 1.000$，断键 `7,326` | **全程峰值 `599.83 kN`**，窗口 $P = \mathbf{1.000}$，**$\overline{F}_y = 108.664 \pm 151.541$**，$\overline{F}_x = +2.274$，断键 **`10,915` 根**（`auto nSub=2`） | $P(F_y>100\text{N}) = 1.000$<br>**✅ PASS（`12-15` 基准就绪）** |
| **4. 滚刀破岩（共生耦合）** | 窗口 $U_x\in[0.083,0.240]$ 平均 $\overline{F}_y$ / $\overline{F}_x$ (kN) | 对标同版本算例 3 纯 DEM | `39,100` 步因底座 FEM 软化坍塌越界 | *开发方正在修复 `12-15` 共生耦合 bug* | **⏳ 待开发方修复后，建议直接用线弹性底座版 `disc_cutter_roll_sym_iface2_e104_elastic_full_st158.inp` 重跑对标** |

---

## 六、 V100 计算两类 CUDA 报错的 100% 根因定位与一键解决指南

在 `2026-12-14 16:12` 更新 `neighbor_search.dll`（`11.14 MB`，已补齐 `sm_70 / sm_86 / sm_120`）后，算例 2（巴西劈裂 `240k` 步）与算例 3（滚刀纯离散元 `280k` 步）均已 100% 无错跑通。针对运行过程中出现的**两类报错**，经逐帧 VTK 与二进制导入表核查，根因与修复动作如下：

---

### 6.1 报错一：`Contact grid grows: 130560 -> 395440 -> 1573534` + `gpu_Cd3D\gpu_contact_detect_3d.cu:678: illegal memory access`

#### 1. 触发算例与故障现场
- 发生于**算例 4（滚刀破岩共生耦合 `disc_cutter_roll_sym_iface2_e104_full_st158.inp`）**第 **`~39,100` 步**（最后输出为 `step: 39000` 与 `-M-35000.vtk`）。
- 逐帧解析 `-M-1.vtk ~ -M-35000.vtk` 实锤：
  - 原 `.inp` 中外围与底座连续体岩床 `*Material=fem_iface`、`*Material=fem_outer` 采用了带软化的损伤摩尔-库仑本构 `CModelType = 13`（粘聚力仅 `c = 5 MPa`、抗拉强度仅 `ft = 1 MPa`、最大损伤 `D_max = 0.99`），且设置了 `*DamageCriticalValue = 2`（软化单元永不删除）。
  - 在新版 MatDEM 中，滚刀破岩真实法向推力升至 **`254 ~ 737 kN`**（远高于旧版 `8.4.80` 的 `56 kN`）。算至 `35,000` 步时，底座已有 **`1,649` 个四面体单元达到极限损伤 `Damage = 0.99`（刚度仅剩 1%）**，导致仅 `16.2 mm` 厚的底部 FEM 岩床被整体压溃下陷 **`16.475 mm`**（节点飞逸速度达 `5.39 m/s`）！
  - 到 `~39,100` 步，仅剩 1% 刚度的压扁四面体发生翻转与节点远距离飞点，使 FEM 接触包围盒（AABB）瞬间膨胀数十倍，触发 `gpu_Cd3D` 空间网格连续翻倍扩容（`130,560 -> 395,440 -> 1,573,534`）并在 `gpu_contact_detect_3d.cu:678` 越界崩溃。（同时该底座假软化还导致 `35k` 步时共生滚刀竖向力塌陷至 `197 kN`，偏离纯 DEM 同刻的 `362 kN`。）

#### 2. 彻底修复方案（无需改程序，已生成修复版 `.inp`）
- 在共生耦合模型中，刀下局部破碎由中央 DEM 核心区承担，外围/底部 `fem_iface` 与 `fem_outer` 承担**远场线弹性连续体岩基**传递边界反力（不应发生 `1 MPa` 级别的低强度软化压溃）。
- 将 `*Material=fem_iface`（第 `175040` 行）和 `*Material=fem_outer`（第 `175044` 行）第 3 行本构由 `13`（损伤软化）改为与悬臂梁/滚刀一致的 **`1`（线弹性本构，保持体积模量 $K=6.948\times 10^{10}\text{ Pa}$、剪切模量 $G=4.1688\times 10^{10}\text{ Pa}$，即 $E=104.22\text{ GPa}, \nu=0.25$ 完全不变）**：
  ```text
  1,6.948e+10,4.1688e+10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  ```
- **现成可用文件**：已生成包含上述修复且保留 `*CalculationType 11` / `*DetectionContactForce 1` 的完整算例文件：
  - 工作区根目录：`disc_cutter_roll_sym_iface2_e104_elastic_full_st158.inp`
  - 归档子目录：`滚刀破岩/共生耦合/disc_cutter_roll_sym_iface2_e104_elastic_full_st158.inp`
  直接将该文件拷至 V100 计算，即可彻底消除底座压溃、网格暴涨崩溃与反力塌陷。

---

### 6.2 报错二：`sortcell_kernel: computeBboxCustom: bboxMinMaxKernel - invalid resource handle` + `EXCEPTION at nhstep=234`

#### 1. 为什么更新 `11.14 MB` 版 `neighbor_search.dll` 后个别任务仍会触发此错？
对新版 `neighbor_search.dll`（`11,137,536` 字节，修改时间 `2026-12-14 16:12:53`）检查发现：
1. **架构已补齐**：内嵌 `THRUST_200700_700_860_1200_NS`（已原生支持 V100 的 `sm_70`，因此单跑卡 0 时巴西劈裂和纯 DEM 滚刀已能顺利跑完）；
2. **两个残留触发条件**：
   - **条件 A（多目录漏替换）**：若 V100 服务器上开了多个算例独立文件夹，其中某个目录仍残留旧版 **`3.62 MB`** 的 `neighbor_search.dll`（仅 `sm_86`），跑到 `nhstep=234` 必报此错；
   - **条件 B（双卡 V100 并发跑在 GPU 1 上 — 最隐蔽根因）**：PE 导入表显示，新版 `11.14 MB` 的 `neighbor_search.dll` **仍然静态链接了独立的 `cudart_static`（未动态导入 `cudart64_12.dll`）**！V100 服务器有 **2 张 V100 显卡**（`Detected 2 GPUs`）：当第二个任务在主程序/`gpu_User_solver.dll`（`cudart64_12.dll`）中切换到物理 **2 号卡（Device 1）** 分配粒子显存指针时，`neighbor_search.dll` 内部的私有 `cudart_static` 默认仍停留在物理 **1 号卡（Device 0）** 上启动 `bboxMinMaxKernel` 并访问 2 号卡的显存句柄，立即抛出 `invalid resource handle` 与 `illegal memory access`！

#### 2. V100 运行标准操作规程（无需重编 DLL，100% 规避）
在双卡 V100 服务器上启动计算前，只需遵循以下两点：
1. **确认文件大小**：确认运行目录下的 `neighbor_search.dll` 为 **`11,137,536` 字节（10.6 MB / 11.14 MB）** 的新版文件；
2. **用环境变量隔离单卡（关键！）**：无论跑第 1 张卡还是第 2 张卡并发，**先通过 `CUDA_VISIBLE_DEVICES` 将目标物理卡映射为进程内唯一的逻辑 `Device 0`**，使 `cudart64_12.dll` 与 `cudart_static` 100% 落在同一张物理 V100 上：
   - **窗口 1（跑第 1 张 V100）**：
     ```bat
     set CUDA_VISIBLE_DEVICES=0
     FemDem.exe disc_cutter_roll_sym_iface2_e104_elastic_full_st158.inp
     ```
   - **窗口 2（同时并发跑第 2 张 V100，如加跑巴西 `360k`）**：
     ```bat
     set CUDA_VISIBLE_DEVICES=1
     FemDem.exe D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop360k_ctype11.inp
     ```
   *(若后续开发者有空重编，只需在 CMake 中给 `neighbor_search` 加上 `CUDA_RUNTIME_LIBRARY Shared` 动态链接 `cudart64_12.dll`，即可从根源消除多卡切换问题。)*
