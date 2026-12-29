# 02 Cornejo 接触诊断与加载几何证据复核

> **复核范围**：专题 B（`Cornejo_skew_G2` 接触诊断，本轮最高优先级）与专题 F（`Cornejo` 压头初始几何关系与加载速度建议复核）  
> **复核方式**：只读逐文件核验原始 `.inp`、可执行文件与控制台 SHA256、`zConsolePrint-*.dat`（UTF-8 BOM 逐块解析）、`zmhis.csv`、`zMonitor-Node-*.csv`、`z-contact.dat`、`z-time-step.dat` 及 `*-dem-particles-*.vtk` / `*-dem-bonds-*.vtk`，不启动任何求解器计算。  
> **证据标签约定**：`【事实】`（输入卡/代码/二进制/日志硬证据）、`【观察】`（计算输出数据实测现象）、`【推断】`（基于证据的力学或算法解释）、`【未知】`（现有文件与黑盒输出无法确认）、`【建议】`（后续技术方案建议）、`【需授权】`（未经用户批准严禁执行的计算或修改动作）。

---

## 一、第一阶段报告在 Cornejo 算例上的四项重大偏差纠错

在进入 Stage 3b / A1 / C2 / C3 接触证据链之前，本轮复核首先检出第一阶段报告（[00_工程接管总报告.md](file:///d:/WK/毕业/thesis_workspace_audit/00_工程接管总报告.md)、[03_论文算例总览.md](file:///d:/WK/毕业/thesis_workspace_audit/03_论文算例总览.md)、[04_算例状态与证据矩阵.md](file:///d:/WK/毕业/thesis_workspace_audit/04_算例状态与证据矩阵.md)、[05_关键技术问题与待办.md](file:///d:/WK/毕业/thesis_workspace_audit/05_关键技术问题与待办.md)、[08_后续研究建议.md](file:///d:/WK/毕业/thesis_workspace_audit/08_后续研究建议.md)）存在**四处必须立即纠正的事实性或定性偏差**：

1. **【纠错 B-1：G2 几何尺寸、颗粒堆积拓扑与材料参数误植】**
   - **第一阶段误写**（`04` 第 147–150 行、`00` 第 47 行、`08` 第 20/24 行）：将 `Cornejo_skew_G2` 写成“$L=240, S=200, h=40, t=40\text{ mm}, a_0=10\text{ mm}$；规则 HCP 球颗粒 $N=8,700$；PMMA $E=2800\text{ MPa}, \rho=1180\text{ kg/m}^3, v=2.0, k_n=4.40\times 10^6\text{ N/m}, \sigma_t=26.1\text{ MPa}, dt=1.0\times 10^{-7}\text{ s}$”。经溯源，这是将 G1 阶段早期 PMMA 候选表草稿与 G2 的**总键数 `8,700`** 混拼所致。
   - **原始文件核实【事实】**：直接核查 [Cornejo_skew_v01_stage3b_fracture.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/Cornejo_skew_v01_stage3b_fracture.inp)、[03_材料映射表.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/03_材料映射表.md) 与 [04_INP参数说明.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/04_INP参数说明.md)，G2 真实模型为：
     - **几何尺寸**：模型长 $L_{\text{model}}=240\text{ mm}$（$x\in[-0.120, +0.120]\text{ m}$，支座中心距 $240\text{ mm}$；注：G2 实施时将支座垫块置于 $x\in[\pm 0.117, \pm 0.123]\text{ m}$，与文献总长 $260\text{ mm}$ / 跨距 $240\text{ mm}$ 对齐，而非跨距 $200\text{ mm}$）、**梁高 $H=60\text{ mm}$（$y\in[0, 0.060]\text{ m}$）、梁厚 $B=10\text{ mm}$（$z\in[-0.005, +0.005]\text{ m}$）**、底面中心斜缺口深 $a=20\text{ mm}$、宽 $w=2\text{ mm}$、扭转角 $\gamma=45^\circ$【事实】。
     - **DEM 生成方式与规模**：并非外部 `*ParticleElement` HCP 晶格，而是采用团队版内置 **`*MaterialSph=dem_mid`（第 14609 行）+ `*excavate dem_mid`（第 14668 行）**，网格步距 `dx = 0.002 m`（球半径 $r = 1.0\text{ mm}$），在 `out-Cornejo_skew_v01_stage3b_fracture_ct11/*-dem-particles-1.vtk` 中实测生成 **3,276 个简单立方（Simple Cubic）规则球颗粒**，在 `*-dem-bonds-1.vtk` 中生成 **8,700 根颗粒–颗粒粘结键**【事实】。
     - **材料与时间步**：采用 Cornejo (2020) §6.3 数值算例高模量参数（连续体 $E=28\text{ GPa}=2.8\times 10^{10}\text{ Pa}, \nu=0.38, \rho=2400\text{ kg/m}^3$；DEM 档位 `v = 2.2`，`kn = 2.8e10, kt = 2.8e10, mu = 0.4, zeta = 0.3, sig_t = 40e6 Pa, cfl = 0.2, tau_s = 40e6 Pa`；`*DampNode 2,0,0.5`），`*TimeStepSize` 自动控制，[z-time-step.dat](file:///d:/WK/毕业/Algorithm/20221021%20团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11/z-time-step.dat) 实测外层步长为 **`dt = 5.50322e-10 s`**【事实】。

2. **【纠错 B-2：C2 / C3 接触搜索频率统计口径误写】**
   - **第一阶段误写**（`04` 第 156 行、`05` 第 13 行）：写成“每段 9 次接触搜索”。
   - **原始文件核实【观察】**：对 `C2` 与 `C3` 的 UTF-8 控制台日志逐块解析证实，全程共输出 **62 个步段块**（`step 1`、`500`、`1000` … `30000`），其中**仅有 9 个步段块（占比 `9/62 = 14.52%`）的接触搜索次数为 `1 次`，其余 53 个步段块均为 `0 次`，全程累计触发 9 次**（出现在块序号 `0, 1, 9, 17, 25, 32, 40, 48, 55`，即约每 `3,500 ~ 4,000` 步触发 1 次周期重搜索），绝非“每段 9 次”。

3. **【纠错 B-3：将 `Monitor Fy ≈ 40 kN` 与搜索非零直接拔高为“已证实持续接触传力”】**
   - **第一阶段过度推断**（`00` 第 47/94 行、`05` 第 16 行、`08` 第 15/20 行）：声称 `C2/C3` 已“突破接触失载瓶颈，恢复持续接触传力，距离正式破坏仅差临门一脚”。
   - **复核纠偏【推断 / 未知】**：如下文第三、四节严格证明，`C2/C3` 是在**保留 `0.500 mm` 初始球面嵌入、封死断键（`sig_t=tau_s=1e12`）、仅运行 `30,000` 步（物理时间仅 `16.51 μs`，应力波尚未传到左右支座，`support_L/R` 反力全程为 `0.0000 N`）且 `zmhis` 中 `Ecn=Ect=0`、无任何接触对明细输出**的条件下测得的压头节点监控合力。它证明了 `*DectionContactForce=1` 激活了周期接触搜索并显著改变了压头–顶层球相互作用，但**尚未直接证实接触对生成数量与法向接触力传递守恒，更未证实零间隙准静态可断键条件下的持续承载**。

4. **【纠错 B-4：Stage 3b 末态最大穿透深度 `0.662 mm` 伪影说明】**
   - 早期报告 [09_Stage3b早期断键与接触失载诊断.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/09_Stage3b早期断键与接触失载诊断.md) 曾按扩大投影区最高球面读出末态穿透 `-0.662 mm`；后续 [10_Stage3c压头DEM接触传力诊断.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/10_Stage3c压头DEM接触传力诊断.md) 及 [_stage3c_rect_intersect_summary.csv](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/_stage3c_rect_intersect_summary.csv) 已按压头真实矩形底面修正：因受冲击的 12 个球向下运动位移（`-0.331 mm`）大于压头下移量（`-0.165 mm`），Stage 3b 压头矩形内几何最大嵌入深度实测从步 1 的 **`0.500 mm` 降至步 300,000 的 `0.335 mm`**【观察】。

---

## 二、Stage 2b / Stage 3b / A1 / C2 / C3 真实目录与文件一一对应核验表

经全盘只读核查，`Stage3b`、`A1`、**`C2`、`C3` 四个阶段的真实目录、输入卡与输出产物全部客观存在**（其中 `C3` 不仅存在，且在 `团队版-2026-11-16/` 运行目录与 `Cornejo_skew_G2/stage3c_contact_probe/` 归档目录各有一份字节级完全一致的完整产物）【事实】：

| 阶段代号 | 真实输入卡 `.inp` 路径、大小 & SHA256 前缀 | 实际运行输出目录（及归档副本） | 求解器 Build & `FemDem.exe` SHA256 前缀 | 计算模式 & 执行起止时间（来自控制台首末块） | 控制台日志 SHA256 & 完结标志 | 输出文件清点（VTK / 非 VTK） | 对应工作区报告 |
|---|---|---|---|---|---|---|---|
| **Stage 2b**<br>（纯 FEM 弹性基准） | [Cornejo_skew_v01_stage2b_cont_check.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/Cornejo_skew_v01_stage2b_cont_check.inp)<br>`504,791 B` / `2e32d1444061501a` | [out-Cornejo_skew_v01_stage2b_cont_check](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/solver_sandbox/out-Cornejo_skew_v01_stage2b_cont_check) | `8.6.02` (`2026-11-02`)<br>`d2f215222cbad8cd` | `ctype=1` (CPU)<br>`2026-11-26 14:21:20` → `14:26:59` (`250,000` 步) | `a4126973dc565e43`<br>`all-完成!` | `77` VTK / `15` 非 VTK（含 `z-contact.dat`） | [05b_Stage2b_诊断报告.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/05b_Stage2b_诊断报告.md) |
| **Stage 3b (本地沙盒中断版)** | [Cornejo_skew_v01_stage3b_fracture.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/Cornejo_skew_v01_stage3b_fracture.inp)<br>`504,897 B` / `ca58b0a1a2efdc03` | [out-Cornejo_skew_v01_stage3b_fracture](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/solver_sandbox/out-Cornejo_skew_v01_stage3b_fracture) | `8.6.02` (`2026-11-02`)<br>`d2f215222cbad8cd` | `ctype=1` (CPU)<br>`2026-11-26 14:43:39` → `14:45:43`（停于 `76,600` 步） | `1a9b48716d01a956`<br>`未完成（中途停止）` | `47` VTK / `15` 非 VTK（**无** `z-contact.dat`） | [06_Stage3_探索性断裂报告.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/06_Stage3_探索性断裂报告.md) |
| **Stage 3b (V100 完整版)** | [07_Cornejo_skew_v01_stage3b_fracture_ctype11.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/scans/BPM_regular_feasibility/workbuddy_V100_inp_pack/07_Cornejo_skew_v01_stage3b_fracture_ctype11.inp)（仅改 `ctype=11`，余与上卡一致） | [out-Cornejo_skew_v01_stage3b_fracture_ct11](file:///d:/WK/毕业/Algorithm/20221021%20团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11) | `8.7.97` (`2026-11-16`)<br>远程 V100 同版横幅（本机同版 `4aa98837fd6c7991`） | `ctype=11` (GPU)<br>`2026-11-26 14:59:46` → `15:22:13` (`300,000` 步) | `d02fcf14d79fd184`<br>`all-完成!` | `187` VTK / `90` 非 VTK（含 `60` 个 `.sav`，**无** `z-contact.dat`） | [09_Stage3b早期断键与接触失载诊断.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/09_Stage3b早期断键与接触失载诊断.md) |
| **Stage 3c — A1**<br>（封断键基线探针） | [Cornejo_stage3c_probe_A1_nobreak.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/Cornejo_stage3c_probe_A1_nobreak.inp)<br>`504,914 B` / `54a4dd75c838c4ac` | 1. 完整运行：[2026-11-02.../out-Cornejo_stage3c_probe_A1_nobreak](file:///d:/WK/毕业/Algorithm/20221021%20团队版/2026-11-02-FemDem-团队版/out-Cornejo_stage3c_probe_A1_nobreak)<br>2. 同内容归档：[stage3c_contact_probe/out-Cornejo_stage3c_probe_A1_nobreak](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/out-Cornejo_stage3c_probe_A1_nobreak)<br>3. 沙盒短试（`3,700` 步中断）：`solver_sandbox/out-Cornejo_stage3c_probe_A1_nobreak` | `8.6.02` (`2026-11-02`)<br>`d2f215222cbad8cd` | `ctype=1` (CPU)<br>`2026-11-26 22:49:50` → `22:52:22` (`30,000` 步) | `7fe20bfcfb1e84b7`<br>`all-完成!` | `97` VTK / `26` 非 VTK（**无** `z-contact.dat`） | [10_Stage3c压头DEM接触传力诊断.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/10_Stage3c压头DEM接触传力诊断.md) |
| **Stage 3c — C2**<br>（单改 `Dection=1`） | [Cornejo_stage3c_C2_Dection_v1.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/C2_Dection_v1_b1116/Cornejo_stage3c_C2_Dection_v1.inp)<br>`504,904 B` / `2fd260a9bf80075f` | 1. 原始运行：[团队版-2026-11-16/out-Cornejo_stage3c_C2_Dection_v1](file:///d:/WK/毕业/Algorithm/20221021%20团队版/团队版-2026-11-16/out-Cornejo_stage3c_C2_Dection_v1)<br>2. 同内容归档：[C2_Dection_v1_b1116/out-Cornejo_stage3c_C2_Dection_v1](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/C2_Dection_v1_b1116/out-Cornejo_stage3c_C2_Dection_v1) | `8.7.97` (`2026-11-16`)<br>`4aa98837fd6c7991`<br>（由 `run_C2.bat` 调用，`EXITCODE=0`） | `ctype=1` (CPU)<br>`2026-11-26 23:32:11` → `23:35:02` (`30,000` 步) | `3fcd9673dbbd5dd1`<br>`all-完成!` | `97` VTK / `27` 非 VTK（**新增 `z-contact.dat`**） | [Stage3c_build_C2_prep.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/Stage3c_build_C2_prep.md) |
| **Stage 3c — C3**<br>（`Dection=1` + `alg=24`） | [Cornejo_stage3c_C3_Dection_v1_alg24.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/C3_Dection_v1_alg24_b1116/Cornejo_stage3c_C3_Dection_v1_alg24.inp)<br>`504,959 B` / `c5d00c855c05a301` | 1. 原始运行：[团队版-2026-11-16/out-Cornejo_stage3c_C3_Dection_v1_alg24](file:///d:/WK/毕业/Algorithm/20221021%20团队版/团队版-2026-11-16/out-Cornejo_stage3c_C3_Dection_v1_alg24)<br>2. 同内容归档：[C3_Dection_v1_alg24_b1116/out-Cornejo_stage3c_C3_Dection_v1_alg24](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage3c_contact_probe/C3_Dection_v1_alg24_b1116/out-Cornejo_stage3c_C3_Dection_v1_alg24) | `8.7.97` (`2026-11-16`)<br>`4aa98837fd6c7991`<br>（由 `run_C3.bat` 调用，`EXITCODE=0`） | `ctype=1` (CPU)<br>`2026-11-26 23:37:37` → `23:40:15` (`30,000` 步) | `889a5ac6c58ea904`<br>`all-完成!` | `97` VTK / `27` 非 VTK（**含 `z-contact.dat`**） | [Stage3c_build_C2_prep.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/Stage3c_build_C2_prep.md) |

> **附注（意外重要发现）【观察】**：上表中本地 `8.6.02` CPU 跑至 `76,600` 步的 `Stage3b_local` 与远程 `8.7.97` GPU 跑至 `300,000` 步的 `Stage3b_ct11` 输入物理卡片完全一致，但在 `8.6.02` CPU 的第 `70,000` 步 VTK 中 `broken_bonds = 0`、`load_head Fy = -1,069.5 N`（峰值 `-8,452.9 N`），而在 `8.7.97` GPU 的第 `10,000` 步 VTK 中即已发生 `broken_bonds = 488` 且 `load_head Fy` 永久跌至 `0.0000 N`！这再次证明 **`8.6.02 (CPU)` 与 `8.7.97 (GPU)` 在内置 `*MaterialSph` 键强度/刚度或压头作用力上存在显著跨版本/跨设备差异**（注意：`A1` 跑在 `8.6.02` 上，而 `C2/C3` 跑在 `8.7.97` 上——因此 `A1` 与 `C2` 之间除 `DectionContactForce` 外还隔着一次 `8.6.02 → 8.7.97` 的求解器切换！【事实】）。

---

## 三、各阶段接触输入卡参数与核心输出数据逐项核对【事实 + 观察】

### 3.1 输入卡接触与材料控制字段精确对照

| 参数卡片（附 INP 行号） | Stage 2b（纯连续体） | Stage 3b (`ct11`) | A1 探针 | C2 探针 | C3 探针 |
|---|---|---|---|---|---|
| `*CalulationType` (`L14563`) | `1` (CPU) | `11` (GPU) | `1` (CPU) | `1` (CPU) | `1` (CPU) |
| `*DectionContactForce` (`L14569`) | `1` | **`2`** | **`2`** | **`1`** | **`1`** |
| `*ContactDetectionAlgorithm` | `24` (`L14571`) | **缺省（未写此卡）** | **缺省（未写此卡）** | **缺省（未写此卡）** | **`24`（`L14571` 新增）** |
| `*FullContact` (`L14571/14573`) | `1` | `1` | `1` | `1` | `1` |
| `*MaterialSph=dem_mid` | 无（全连续体） | `v=2.2, sig_t=40e6, tau_s=40e6` | `v=2.2, sig_t=1e12, tau_s=1e12` | `v=2.2, sig_t=1e12, tau_s=1e12` | `v=2.2, sig_t=1e12, tau_s=1e12` |
| `*Velocity load_head` (`vy`) | `-0.2 m/s` | `-1.0 m/s` | `-1.0 m/s` | `-1.0 m/s` | `-1.0 m/s` |
| `*step` 总步数 / `dt` | `250,000` / `2.0e-7 s` | `300,000` / `5.503e-10 s` | `30,000` / `5.503e-10 s` | `30,000` / `5.503e-10 s` | `30,000` / `5.503e-10 s` |

### 3.2 控制台、监测反力、能量与几何穿透定量对照

| 核验指标 | Stage 2b（纯连续体, 250k 步） | Stage 3b V100（`Dection=2`, 300k 步） | A1（`Dection=2`, 封断键, 30k 步, `8.6.02`） | C2（`Dection=1`, 无 `alg`, 30k 步, `8.7.97`） | C3（`Dection=1` + `alg=24`, 30k 步, `8.7.97`） |
|---|---|---|---|---|---|
| 控制台非零接触搜索段数 / 总段数 | `103 / 251` (**41.04%**) | **`0 / 302` (0.00%)** | **`0 / 62` (0.00%)** | **`9 / 62` (14.52%)** | **`9 / 62` (14.52%)** |
| 接触搜索累计次数 & 最大频率 | `103 次` (`47.62 Hz`) | `0 次` (`0 Hz`) | `0 次` (`0 Hz`) | `9 次` (`62.50 Hz`) | `9 次` (`125.00 Hz`) |
| `z-contact.dat` 是否生成及内容 | 生成（`181 B`，容量上限 `1,97 / 1,197523`） | **未生成** | **未生成** | 生成（`181 B`，仅静态上限 `1,212 / 1,508482`） | 生成（`181 B`，与 C2 完全相同） |
| `load_head` 监控 `Fy` 极值 / 末步值 | `-3,062.8 N` / `-3,060.6 N` | `+6,871.5 N` (step 500) → **`0.0000 N` (step ≥9,000)** | `+7,373.9 N` (step 200) → **`+2,711.7 N` (末步)** | `+56,086.6 N` (step 150) → **`+40,058.6 N` (末步)** | `+56,086.6 N` (step 150) → **`+40,058.6 N` (末步)** |
| `support_L` / `support_R` 监控 `Fy` | `1,531.6 N` / `1,532.9 N`（平衡闭合） | 末段最大约 `-1.36 N / +1.28 N` | **`0.0000 N` / `0.0000 N`（全程 601 行全零）** | **`0.0000 N` / `0.0000 N`（全程 601 行全零）** | **`0.0000 N` / `0.0000 N`（全程 601 行全零）** |
| `zmhis.csv` 中 `Ecn` / `Ect` | **`0.0` / `0.0`** | **`0.0` / `0.0`** | **`0.0` / `0.0`** | **`0.0` / `0.0`** | **`0.0` / `0.0`** |
| `zmhis.csv` 中 `Es` 最大值 / 末值 | `14.573 J` / `14.573 J` | `5.869e-4 J` / `1.043e-4 J` | `9.299e-32 J`（机器零） | `3.588e-32 J`（机器零） | `3.588e-32 J`（机器零） |
| `zmhis.csv` 中 `Ek` 最大值 / 末值 | `2.655e-4 J` / `1.662e-4 J` | `1.594e-3 J` / `2.708e-7 J` | `1.201e-26 J` | `1.201e-26 J` | `1.201e-26 J` |
| 压头矩形内重叠球数（初 → 末） | 不适用（无 DEM） | `12 → 12` | `12 → 12` | `12 → 12` | `12 → 12` |
| 压头矩形内真实最大球面穿透 $\delta_{\max}$ | 不适用 | `0.500 mm → 0.335 mm`（球被撞飞下移更快） | `0.500 mm → 0.517 mm`（压头继续压入） | `0.500 mm → 0.483 mm`（顶层球随压头下推） | `0.500 mm → 0.483 mm`（与 C2 逐位一致） |
| DEM–DEM 断键数 `broken_bonds` | 不适用 | 步 10,000 即断 **`488 / 8,700`**，后恒定 `488` | `0 / 8,700`（人工封死） | `0 / 8,700`（人工封死） | `0 / 8,700`（人工封死） |

> **关键核验发现【事实 + 观察】**：在 Build `8.7.97` CPU 模式下，`C2`（无 `*ContactDetectionAlgorithm`）与 `C3`（显式加 `*ContactDetectionAlgorithm = 24`）的 `zMonitor-Node-load_head.csv`、`zmhis.csv`、颗粒位移场和重叠深度**精确到小数点后全部数位完全一致**（仅控制台搜索计时频率因墙钟波动分别为 `62.5 Hz` 与 `125.0 Hz`），说明在 Build `8.7.97` 中当 `*DectionContactForce = 1` 时，缺省接触搜索算法与显式指定 `24` 在该几何下等价【推断】。

---

## 四、五个接触相关物理概念的严格解耦与 `zmhis` / `Monitor Fy` 口径核查

遵照复核铁律，严禁用前一项概念自动充当后一项概念的证明：

### 4.1 五概念逐层核验

1. **概念 ①：几何重叠候选（Geometric Overlap Candidates）——【已证实】**
   - 由输入网格与步 1 VTK 坐标直接算得：压头矩形底面 $y=0.0585\text{ m}$ 与顶层 12 个球（球心 $y_c=0.0580\text{ m}, r=0.0010\text{ m}$，球顶 $y=0.0590\text{ m}$）在初始时刻即客观存在 `0.500 mm` 几何重叠【事实】。但这只是欧氏空间坐标关系，完全不代表求解器建立了接触对或传递了接触力（例如 Stage 3b 在步 9,000 后仍有 12 个球重叠 `0.335~0.494 mm`，反力却恒为 `0.0000 N`！【观察】）。
2. **概念 ②：接触搜索活动（Contact Search Activity）——【已证实】**
   - 由 `zConsolePrint-*.dat` 的 `接触搜索频率` 字段直接记录：`DectionContactForce=2` 时（Stage 3a/3b/A1）搜索次数严格为 `0`；改为 `DectionContactForce=1` 后（Stage 2b/C2/C3），搜索器被激活（`C2/C3` 在 62 个输出段中有 9 段各执行 1 次搜索，并写出 `z-contact.dat` 缓冲区头）【事实】。但搜索器运行仅说明空间包围盒/邻域重检程序被调用，不等同于筛出了有效压头–球接触对。
3. **概念 ③：接触对实际生成（Actual Contact-Pair Generation）——【未直接证实 / 未知】**
   - 经逐字节检查 `C2/C3` 生成的 [z-contact.dat](file:///d:/WK/毕业/Algorithm/20221021%20团队版/团队版-2026-11-16/out-Cornejo_stage3c_C2_Dection_v1/z-contact.dat)（`181 B`），其全文仅为两对静态容量参数：
     ```text
     *MaxContactNumber1Elem
     1,212
     *MaxContactNumberTotal
     1,508482
     ```
     工作区既无接触对列表文件，VTK 中也仅导出 `dem-bonds`（`8,700` 根球–球键）而不导出 `pad–DEM` 接触对或 `bond_fem` 单元【事实】。因此“生成了多少个压头–颗粒接触对”在黑盒输出中属于 **`【未知】`**。
4. **概念 ④：接触力实际传递（Actual Contact-Force Transmission）——【仅间接运动学部分支持，直接接触力与全梁静力平衡未证实】**
   - **为什么不能用 `Monitor Fy` 直接等同于 DEM 接触对法向力 $\sum F_{n,\text{pair}}$**：
     - 首先，`*MonitorNode` 统计的是受位移/速度约束的连续体压头节点集（`load_head` 48 个节点）的内部节点残差/约束反力，包含压头自身单元惯性力、阻尼力、初始预嵌入锁死力或潜在的 `v=2.2` 界面耦合项。最直接的反证是：**在接触搜索次数为 `0` 的 `A1`（`Dection=2`）中，`load_head` 的 `Monitor Fy` 依然非零且末步维持在 `+2,711.7 N`（峰值 `+7,373.9 N`）**【观察】！若将 `Monitor Fy > 0` 直接当作“正常接触搜索与接触对传力”的充要证据，就会得出 `A1` 也在正常接触搜索的荒谬结论。
     - 其次，在 `C2/C3` 的 `30,000` 步（$t_{\text{end}} = 30000 \times 5.50322\times 10^{-10}\text{ s} = 1.651\times 10^{-5}\text{ s}$）内，连续体纵波波速 $c_L \approx \sqrt{E(1-\nu)/[\rho(1+\nu)(1-2\nu)]} \approx 4,660\text{ m/s}$，从跨中经 DEM 区（$30\text{ mm}$）再传至左右支座（$x=\pm 120\text{ mm}$）所需最短波程时间超过 $2.6\times 10^{-5}\text{ s}$，弯曲波更慢——因此在 `30,000` 步内**应力波根本尚未传抵左右支座，`support_L` 与 `support_R` 的 `Monitor Fy` 全程 601 行严格为 `0.0000 N`**【观察 + 推断】！这意味着目前**没有任何全梁静力/准静态三点弯反力闭合证据（$|F_{\text{head}} + F_L + F_R| \approx 0$）**来证明这 `40.06 kN` 已经正常通过 `DEM → 左右 FEM 翼 → 左右支座` 完成结构传力。
     - 不过对比 `A1` 与 `C2/C3` 的颗粒运动学（`A1` 最大穿透由 `0.500 mm` 增至 `0.517 mm`，而 `C2/C3` 顶层 12 球被推着加速下移使穿透减至 `0.483 mm`，`Fy` 高出一个量级达 `40.06 kN`），可以合理推断 `Dection=1` 确实在压头与顶层球之间激活了高刚度排斥作用【推断】——但这仍混杂着 `0.500 mm` 初始嵌入的罚刚度锁死（理论单球嵌入刚度 $k_n \delta_0 = 2.8\times 10^{10}\times 5\times 10^{-4}$ 量级），必须在**消除初始嵌入（零间隙起步）**后通过支座反力闭合予以最终证实。
5. **概念 ⑤：压头持续承载（Sustained Indenter Load-Bearing）——【Stage 3b 证伪；C2/C3 尚未在正式可断键与准静态行程下验证】**
   - Stage 3b (`ct11`) 在步 `9,000` 后 `Fy = 0.0000 N` 直至步 `300,000`，已确凿证伪其持续承载【观察】。
   - `C2/C3` 仅推进了 `0.0165 mm`（占真实三点弯破坏挠度的极小零头），且人为将 `sig_t, tau_s` 设为 `1e12 Pa` 禁止断键，并带着 `0.500 mm` 初始过盈。当恢复真实强度（`40 MPa` 或标定值）并改为零间隙相切加载时，压头能否在起裂前后持续平滑承载仍属 **`待验证`**【未知】。

### 4.2 `zmhis.csv` 中 `Ecn=0`、`Ect=0`、`Es≈0` 的真实含义核查

- **`Ecn = 0.0`、`Ect = 0.0`【事实 + 观察】**：不仅在 `Stage 3b / A1 / C2 / C3` 中恒为 `0`，**甚至在已通过三点弯静力平衡核验（`F_head = -3060.6 N`, `F_L + F_R = +3064.5 N`）的纯连续体 `Stage 2b` 中，`zmhis.csv` 的 `Ecn` 与 `Ect` 也全程严格等于 `0.0`**！这确凿证明：团队版 `zmhis.csv` 的 `Ecn / Ect` 字段在当前压头–连续体及压头–内置 DEM 接触分支下**根本未汇总该接触势能/耗散能**【事实】。既不能因为 `Ecn=0` 断言无接触力，也绝不能用 `zmhis` 验证接触能量守恒。
- **`C2/C3` 中 `Es = 3.59e-32 J`（机器零）【事实 + 观察】**：前序审计（`REPORT_BCC_phaseopt5_P1_zmhis_Ek_scope.md`）已证实 `zmhis.csv` 的 `Es` 与 `Ek` 仅统计连续体 FEM 单元/节点场。在 `A1/C2/C3` 中，`dem_mid`（$x\in[-30, +30]\text{ mm}$）已被 `*excavate` 挖除为离散球，压头 `load_head` 全节点受强制速度约束（无相对变形，`Es=0`），而在短短 `16.51 μs` 内变形波尚未穿过 `30 mm` 宽的 DEM 区传到 `x = ±30 mm` 以外的 `fem_left / fem_right` 连续体翼——因此左右连续体翼尚未产生应变，`Es` 自然为机器零 `3.59e-32 J`【推断】！

---

## 五、专题 F：压头与颗粒初始几何关系及加载速度建议复核

### 5.1 压头–颗粒初始三维几何关系精确复算【事实】

直接解析 [Cornejo_skew_v01_stage3b_fracture.inp](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/Cornejo_skew_v01_stage3b_fracture.inp) 节点集 `load_head`、`fem_left`、`fem_right`、`dem_mid` 与步 1 颗粒文件 [Cornejo_skew_v01_stage3b_fracture_ct11-dem-particles-1.vtk](file:///d:/WK/毕业/Algorithm/20221021%20团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11/Cornejo_skew_v01_stage3b_fracture_ct11-dem-particles-1.vtk)（3,276 个球）及 `*-dem-bonds-1.vtk`（8,700 根键），全部几何量核实如下：

1. **压头底面精确位置**：
   - `load_head` 共 `48` 个节点，包围盒为 $x \in [-0.003000, +0.003000]\text{ m}$（宽 $6.0\text{ mm}$），$y \in [0.058500, 0.064500]\text{ m}$（高 $6.0\text{ mm}$），$z \in [-0.005000, +0.005000]\text{ m}$（全梁厚 $10.0\text{ mm}$）。
   - **压头底面平面高度**：**$y_{\text{head,bot}} = 0.058500\text{ m} = 58.500\text{ mm}$**（底面含 14 个节点）【事实】。
2. **DEM 球心坐标范围与球半径**：
   - 球总数 $N = 3,276$，**全部球半径均一为 $r = 0.001000\text{ m} = 1.000\text{ mm}$**（简单立方晶格间距 $dx = 2.000\text{ mm}$）【事实】。
   - 全域球心包围盒：$x_c \in [-0.028000, +0.028000]\text{ m}$，$y_c \in [0.002000, 0.058000]\text{ m}$（顶层球心 $y_c = 58.000\text{ mm}$，球顶面最高点 $y_{\text{surf,max}} = y_c + r = 59.000\text{ mm}$，较连续体梁顶面 $y=60.000\text{ mm}$ 低 $1.000\text{ mm}$），$z_c \in \{-0.003, -0.001, +0.001, +0.003\}\text{ m}$（沿厚度共 4 层）【事实】。
3. **初始重叠球清单与真实球面重叠深度**：
   - 与有限矩形压头底面发生真实三维球面重叠（球面到矩形底面最短欧氏距离 $< r$）的颗粒**共计 12 个**（排列为 $3\text{ 列}(x) \times 4\text{ 层}(z)$ 矩阵）：
     - $x_c \in \{-0.002000, 0.000000, +0.002000\}\text{ m}$；
     - $y_c = 0.058000\text{ m}$；
     - $z_c \in \{-0.003000, -0.001000, +0.001000, +0.003000\}\text{ m}$；
     - 对应颗粒下标 `pid` 为：`803, 804, 805`（$z=-3\text{ mm}$）、`1622, 1623, 1624`（$z=-1\text{ mm}$）、`2441, 2442, 2443`（$z=+1\text{ mm}$）、`3260, 3261, 3262`（$z=+3\text{ mm}$）【事实】。
   - **真实球面重叠深度**：
     $$\delta_0 = (y_c + r) - y_{\text{head,bot}} = (58.000 + 1.000) - 58.500 = \mathbf{0.500\text{ mm}} \quad (= 0.50\,r)$$
     （注：旧报告中出现的 `1.5 mm` 是压头底面 `58.5 mm` 相对未开挖连续体名义梁顶 `60.0 mm` 的几何差，并非真实球面重叠深度；真实球面初始嵌入严格为 **`0.500 mm`**【事实】。）
4. **重叠区域是否位于压头水平投影内**：
   - **100% 严格位于压头矩形水平投影内部**【事实】：12 个球的水平赤道投影范围为 $x \in [-0.0030, +0.0030]\text{ m} \subseteq [-0.0030, +0.0030]\text{ m}$、$z \in [-0.0040, +0.0040]\text{ m} \subseteq [-0.0050, +0.0050]\text{ m}$；且外侧邻列球心位于 $x_c = \pm 0.0040\text{ m}$，距压头底边棱线（$x=\pm 0.0030\text{ m}, y=0.0585\text{ m}$）欧氏距离为 $\sqrt{1.0^2 + 0.5^2} = 1.118\text{ mm} > r = 1.000\text{ mm}$，**无任何压头侧棱擦边重叠球**。
5. **该 12 个颗粒属于内部 DEM 颗粒还是边界颗粒**：
   - **相对左右 `FEM–DEM` 耦合界面（$x = \pm 0.030\text{ m}$）**：它们距离左右连续体耦合界面达 **`28.0 ~ 30.0 mm`（隔开 14~15 层球）**，**完全不属于 `FEM–DEM` 耦合界面边界球**，不参与侧向 `bond_fem` 界面粘结【事实】；
   - **相对 DEM 子域自身几何边界**：12 个球**全部属于 DEM 域上自由表面顶层边界球**（缺失 $+y$ 向邻居）；其中位于 $z_c = \pm 0.003\text{ m}$ 的 6 个球（`pid = 803..805, 3260..3262`）同时位于前后侧面表层（`dem_bond_deg = 4`），位于 $z_c = \pm 0.001\text{ m}$ 的中间 6 个球仅位于顶面表层（`dem_bond_deg = 5`，而内部满配位简单立方球为 `6`）【事实】。

### 5.2 加载速度 `-0.02 ~ -0.05 m/s` 的降级定性与准静态判定准则

- **降级处理【建议 / 需授权】**：第一阶段报告（`05` 第 17 行、`08` 第 23 行）提到的 `-0.02 ~ -0.05 m/s` **仅作为待验证的候选加载速度区间记录，严禁标记为已验证或正式准静态参数**。原因在于当前 `dt = 5.503e-10 s` 极小（源于高模量 `kn = 2.8e10` + `cfl = 0.2`），若在 `-0.02 m/s` 下加载 `0.2 mm` 挠度需约 `1.82e7` 步，其计算可行性与动力学惯性效应均未经任何实算核验【事实】。
- **将来判断 Cornejo 算例达到“准静态加载”必须具备的六项证据（本轮仅列准则，不执行计算）【建议】**：
  1. **零初始过盈起步证据**：步 1 时压头底面与顶层球顶面 $y=59.000\text{ mm}$ 满足 $\delta_0 \le 0$（相切或微正间隙），消除步 `0~1000` 的初始过盈冲击伪峰；
  2. **全梁三点弯动静力平衡闭合证据**：在弹性段及起裂前（远大于横梁弯曲波渡越时间后），左支座反力 $F_L$、右支座反力 $F_R$ 与顶压头反力 $F_{\text{head}}$ 满足准静态平衡残差 $|F_{\text{head}} + F_L + F_R| / |F_{\text{head}}| < 5\%$，且左右支座对称性偏差 $|F_L - F_R| / (F_L + F_R) < 5\%$；
  3. **全系统真实动能比判据**：由颗粒 VTK 逐球计算的真实离散动能 $E_{k,\text{DEM}} = \sum \frac{1}{2} m_i |\mathbf{v}_i|^2$ 加上连续体动能 $E_{k,\text{FEM}}$，在起裂前弹性段与外力功 $W_{\text{ext}} = \int F_{\text{head}}\,\mathrm{d}u$ 之比持续满足 $E_{k,\text{tot}} / W_{\text{ext}} < 1\%\text{–}5\%$（严禁仅看 `zmhis Ek`）；
  4. **无压头下方局部冲击早断证据**：在梁底斜缺口尖端发生首根受拉起裂前，压头正下方顶层 12 个球及其邻近压区不发生冲击压溃断键；
  5. **弹性刚度一致性证据**：起裂前光滑 $F_{\text{head}}\text{–}u_y$ 斜率与同几何 Stage 2b 连续体三点弯弹性刚度偏差在合理标定容差内，无高频大幅振荡或零力脱空窗；
  6. **速率无关性抽检证据**：至少完成两档候选加载速度（如 $v_0$ 与 $v_0/2$，或余弦平滑斜坡加载 vs 恒速加载）短程/全程对比，确认弹性斜率、起裂荷载与空间裂纹扭转角对加载速率不敏感。

---

## 六、Cornejo 接触诊断最终核验结论表

| 编号 | 待核验命题 | 复核结论分级 | 证据等级与原始文件依据 |
|---|---|---|---|
| **B-01** | `Stage3b`、`A1`、`C2`、`C3` 四个阶段的真实目录、INP、控制台日志、CSV 与 VTK 均客观存在且一一对应 | **已证实** | `【事实】` 见第二节总表；`C2` 与 `C3` 均在 `团队版-2026-11-16/` 与 `Cornejo_skew_G2/stage3c_contact_probe/` 下各存有一份完整一致产物，并非第一阶段凭空捏造 |
| **B-02** | `Cornejo_skew_G2` 模型为 $H=40, t=40\text{ mm}$、8,700 个 HCP 球、PMMA $E=2.8\text{ GPa}, k_n=4.4\times 10^6\text{ N/m}$ | **与已有报告冲突（第一阶段写错）** | `【事实】` 真实 G2 INP 为 $H=60\text{ mm}, B=10\text{ mm}, a=20\text{ mm}$，内置 `*MaterialSph` 规则简单立方 **3,276 球 + 8,700 键**，$E=28\text{ GPa}, k_n=2.8\times 10^{10}, dt=5.503\times 10^{-10}\text{ s}$ |
| **B-03** | 压头底面初始位于 $y=58.5\text{ mm}$，与压头水平投影内的 12 个顶层球（$y_c=58.0\text{ mm}, r=1.0\text{ mm}$）存在真实球面嵌入 `0.500 mm` | **已证实** | `【事实】` INP `load_head` 节点集 + `particles-1.vtk` 坐标复算（12 球距左右 `FEM–DEM` 界面 `28~30 mm`，属 DEM 顶面表层球） |
| **B-04** | `*DectionContactForce = 2`（Stage 3b、A1）导致控制台接触搜索次数全程为 `0` 且不生成 `z-contact.dat`；改为 `1`（C2、C3）后激活接触搜索并写出 `z-contact.dat` | **已证实（但须修正搜索频次表述）** | `【事实 + 观察】` `C2/C3` 在 62 个输出段中有 **9 段非零（`9/62 = 14.52%`），每段 1 次、累计 9 次**；第一阶段报告写成“每段 9 次”系表述错误 |
| **B-05** | Build `8.7.97` 下 `C2`（仅 `Dection=1`）与 `C3`（`Dection=1` + `alg=24`）在前 `30,000` 步内产生的监控反力、能量与颗粒位移完全一致 | **已证实** | `【观察】` 两目录 `zMonitor-Node-load_head.csv`、`zmhis.csv` 与 `_stage3c_rect_intersect_summary.csv` 数值完全相同 |
| **B-06** | Stage 3b (`ct11`) 在前 `10,000` 步断键 `488` 根后压头监控 `Fy` 自步 `9,000` 起永久归零，丧失持续承载 | **已证实** | `【观察】` `out-Cornejo_skew_v01_stage3b_fracture_ct11` 的 `zMonitor-Node-load_head.csv` 与 `bonds-*.vtk`（但本地 `8.6.02` CPU 跑至 76.6k 步时 `broken=0, Fy=-1069.5 N`，存在版本/设备差异） |
| **B-07** | `C2/C3` 中真实生成了压头–颗粒接触对，且 `Monitor Fy ≈ 40.06 kN` 直接证明了接触对法向力传递与三点弯持续承载已彻底解决 | **未证实（仅部分间接支持，第一阶段结论过头）** | `【未知 / 推断】` ① `z-contact.dat` 仅含容量上限无接触对明细；② `zmhis Ecn=Ect=0`；③ `30,000` 步（`16.51 μs`）波未传到支座，`support_L/R = 0 N`；④ 仍含 `0.5 mm` 初始过盈且封死断键；⑤ `A1` 与 `C2` 之间同时跨了 `8.6.02 → 8.7.97` 版本 |
| **B-08** | `-0.02 ~ -0.05 m/s` 是 Cornejo G2 正式可用的准静态加载速度 | **未证实（降级为待验证候选参数）** | `【建议 / 需授权】` 尚未做零间隙起步、支座反力平衡、全系统动能比与速率无关性验证，未获授权前严禁开算 |
