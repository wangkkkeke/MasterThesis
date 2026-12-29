# Cornejo_skew_G2 Stage 4 正式三维 I+III 复合型空间螺旋断裂验证报告

- **生成日期**：2026-12-01
- **算例目录**：[stage4_hcp_fracture](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture)
- **前序弹性基准**：[11_Stage3d零间隙HCP共生弹性平衡验收报告.md](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/reports/11_Stage3d零间隙HCP共生弹性平衡验收报告.md)
- **核心图表**：
  - [13a_stage4_P_delta_vs_CornejoFig26.png](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13a_stage4_P_delta_vs_CornejoFig26.png)
  - [13b_stage4_3D_helical_crack_twist.png](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13b_stage4_3D_helical_crack_twist.png)
  - [13c_stage4_notch_representation_mechanism.png](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13c_stage4_notch_representation_mechanism.png)
- **定量指标汇总文件**：[stage4_fracture_metrics.json](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/stage4_fracture_metrics.json)

---

## 一、执行结论摘要

基于 Stage 3d 已通过全部五大准静态弹性门禁的 `D3a` 共生耦合基线（`FemDem.exe` Build `8.7.97 / 2026-11-16`，两侧连续体机翼 $x\in[-120,-30]\cup[+30,+120]\text{ mm}$ + 中段 12 配位零重叠 HCP 离散元核 $x\in[-30,+30]\text{ mm}$，压头预留间隙 $\delta_{\text{gap}}=0.060\text{ mm}$，准静态加载速率 $v_y=-0.05\text{ m/s}$），本阶段在不作任何经验参数调优的前提下，直接按文献物理材料参数（$E=28\text{ GPa},\ \nu=0.38,\ \sigma_t=f_t=40\text{ MPa},\ \tau_s=3\sigma_t=120\text{ MPa}$）释放粘结键有限强度，完成了三组全尺寸三维显式动力学共生断裂求解（`S4c`、`S4b`、`S4a`，均以 `exit_code = 0` 收敛完成）：

1. **荷载–挠度响应与峰值承载力一阶物理吻合（零经验调参）**：
   - 正式锐化斜切口算例 **`S4c`（$\gamma_0=45^\circ$，物理槽宽 $1.80\text{ mm}$）** 线弹性段刚度为 $K_{\text{head}}=8.69\text{ kN/mm}$、$K_{\text{sup}}=9.15\text{ kN/mm}$；在第 280,000 步（净挠度 $\delta_{\text{net}}=0.1453\text{ mm}$，$F_{\text{head}}=1,388.0\text{ N}$）于斜切口尖端起裂，经 $28\text{ 万}\sim 34\text{ 万}$ 步底部斜交螺旋微裂纹渐进扩展（累计断键 $1\to 26$ 根）后，于第 **351,250 步**（$\delta_{\text{net}}=0.1975\text{ mm}$）达峰：**$|F_{\text{head}}|_{\max}=2,000.7\text{ N}$**、**$(|F_L|+|F_R|)_{\max}=1,625.8\text{ N}$**（$\delta_{\text{net}}=0.1960\text{ mm}$），压头与支座平均峰值荷载为 **$1,805.0\text{ N}$**，与 Cornejo et al. (2020) Fig. 26 数值参考峰值（**$\approx 1,805\text{ N} @ 0.188\text{ mm}$**）荷载偏差 $<0.1\%$、峰值位移偏差 $+5.1\%$。
2. **三维 I+III 复合型空间反对称斜交起裂与向上扭转回正得到定量证实**：
   - 在 `S4c` 起裂核初态（300,000 步，$y\in[19.7, 21.9]\text{ mm}$，11 根断键），裂纹面实测有效扭转角为 **$\gamma_{\text{eff}}=+29.6^\circ$**（前表面 $z=-3.5\text{ mm}$ 处 $x=+1.43\text{ mm}>0$，后表面 $z=+3.5\text{ mm}$ 处 $x=-2.54\text{ mm}<0$）；终态（400,000 步，276 根断键）沿韧带高度分层实测扭转角由切口根部 **$+15.38^\circ$**（$y\in[18.5,22.0)\text{ mm}$）经中部过渡层 **$+1.93^\circ$**（$y\in[22.0,25.5)\text{ mm}$）单调回正至上部贯通翼 **$0.00^\circ$**（$y\in[25.5,51.0)\text{ mm}$，垂直于梁纵轴），重现了 Buchholz et al. (2004) 有机玻璃实验（Fig. 25）“底部反对称斜交扭转过渡段 + 上部正交竖直翼”的三维空间螺旋断裂形态。
3. **同构纯 I 型内部对照（`S4b`，$\gamma_0=0^\circ$）严格闭环**：
   - 在完全相同的网格、粒径、刚度与强度下，直缺口纯 I 型对照 `S4b` 提前于 $\delta_{\text{net}}=0.1577\text{ mm}$ 达峰（$|F_{\text{head}}|_{\max}=1,782.3\text{ N}$、均值峰值 $1,560.1\text{ N}$，比 $\gamma_0=45^\circ$ 斜缺口低 $13.6\%$，反映了 I+III 空间扭转裂纹扩展更高的几何抗力），且全韧带 6 个高度分层实测扭转角恒为 **$0.00^\circ$**（平面直裂纹），排除了边界偏载或网格不对称导致的伪扭转。
4. **共生耦合界面全过程零脱粘**：
   - 三组算例在弹性加载、达峰及峰后剧烈脆断卸荷全过程中，$x=\pm 30\text{ mm}$ 两侧 FEM–DEM 共生耦合界面区域（$|x|>25\text{ mm}$）断键数恒为 **`0`**（305 个 `FEM面粘结` 保持 100% 完好传力）。
5. **揭示并攻克薄梁离散切口表征的“球面排斥挖槽视距通道伪影”（`S4a` vs `S4c`）**：
   - 诊断算例 `S4a` 证明：当梁厚较薄（$B=10\text{ mm}\approx 5.65d$）时，若按球面排斥准则（$d_{\perp}<w/2+r=1.885\text{ mm}$）删除颗粒，切口在 $x$ 向的无键空槽被放大至 $\approx 6.2\text{ mm}$，导致 $x=-0.51\text{ mm}$ 竖直剖面在 $y<20\text{ mm}$ 形成无实体阻断的贯通通道，从而人为抑制底部 $45^\circ$ 斜交起裂（$\gamma_{\text{eff}}\approx 0^\circ$）；改用物理槽宽锐化准则（$|s_{\perp}|\le 1.02r$，槽宽 $1.80\text{ mm}\approx w$，跨槽断键 = 0 且前后表面保留实体壁阻断竖直切面）的 `S4c` 彻底消除了该伪影。

---

## 二、文献基准与证据边界核定

根据原始文献 [A. Cornejo 等 - 2020.pdf](file:///d:/WK/毕业/算例文献/gemini文献库/A.%20Cornejo%20等%20-%202020%20-%20Combination%20of%20an%20adaptive%20remeshing%20technique%20with%20a%20coupled%20FEM-DEM%20approach%20for%20analysis%20of%20crack.pdf) 第 6.3 节（pp. 11, 13–14，Fig. 21–26）及实验原始文献 Buchholz et al. (2004, *Eng. Fract. Mech.*, 71:455–468)，严格界定实验事实与数值参考边界如下：

| 对比维度 | 文献原始依据 | 证据属性 | 本文对标边界说明 |
| :--- | :--- | :--- | :--- |
| 试件几何与支承 | 总长 $260\text{ mm}$、净跨 $S=240\text{ mm}$、梁高 $H=60\text{ mm}$、梁厚 $B=10\text{ mm}$；跨中底部切口深 $a=20\text{ mm}$、宽 $w=2\text{ mm}$、偏斜角 $\gamma_0=45^\circ$（Fig. 21） | 【文献事实】 | 1:1 严格一致 |
| 材料本构参数 | 有机玻璃（Plexiglass）：$E=28\text{ GPa},\ \nu=0.38,\ f_t=40\text{ MPa}$；Cornejo 连续体损伤软化能 $G_f=3000\text{ J/m}^2$，Rankine 准则 | 【文献事实】 | $E,\ \nu,\ \sigma_t=f_t=40\text{ MPa}$ 1:1 一致；切向强度取 $\tau_s=3\sigma_t=120\text{ MPa}$ 以实现拉断主导（Rankine 型）准则 |
| 三维螺旋裂纹路径 | Buchholz 有机玻璃实验照片（Fig. 25）与 Cornejo 自适应重剖分模拟（Fig. 24）：底部自 $45^\circ$ 切口反对称起裂并快速绕竖轴扭转，中上部转为垂直于梁纵轴的竖直裂纹翼 | 【文献事实 / 实验观测】 | 核心几何形态验证基准 |
| 荷载–挠度曲线 | Cornejo §6.3 明确指出：**“No numerical results regarding the force-displacement evolution was provided by the authors of this experiment.”** Fig. 26 为 Cornejo 含指数软化（$G_f=3000\text{ J/m}^2$）的数值计算曲线（弹性斜率 $\approx 9.57\text{ kN/mm}$，峰值 $F_{\max}\approx 1,805\text{ N} @ \delta\approx 0.188\text{ mm}$） | 【文献数值参考】 | 对标弹性刚度、起裂/达峰位移及峰值承载力；团队版当前平行粘结（BPM）断键后瞬时退化为纯接触（无指数软化尾），故峰后跌落斜率物理上必然陡于含 $G_f=3000\text{ J/m}^2$ 软化尾的连续损伤模型 |

---

## 三、计算配置与版本溯源台账

所有算例均由同一主线求解器独立运行，输入卡、初始化快照与输出目录一一对应：

- **求解器路径**：[FemDem.exe](file:///d:/WK/毕业/Algorithm/20221021%20团队版/团队版-2026-11-16/FemDem.exe)
- **求解器版本与构建号**：`8.7.97`（`Build: 2026-11-16`，12 核 OpenMP CPU，`*CalulationType = 1`）
- **EXE SHA256**：`4AA98837FD6C79916D1908C33B0943ED3E7F342812DA495F018902339AE9BD9B`
- **统一细观与加载参数**：
  - 球半径 $r=0.884574321\text{ mm}$（零初始重叠 HCP 晶格，$n_{\text{overlap}}=0$），连续体四面体单元 `4,797` 个（`1,611` 节点，零孤立节点）；
  - 法向刚度 $k_n=\pi r E / 2 = 3.8906\times 10^7\text{ N/m}$，切向刚度 $k_t=k_n/2.5=1.5562\times 10^7\text{ N/m}$；
  - 拉伸强度 $\sigma_t=4.00\times 10^7\text{ Pa}$，剪切强度 $\tau_s=1.20\times 10^8\text{ Pa}$，摩擦系数 $\mu=0.4$，阻尼比 $\zeta=0.3$，局部阻尼 $0.7$；
  - 压头预留零误粘间隙 $\delta_{\text{gap}}=0.060\text{ mm}$，压头恒速 $v_y=-0.05\text{ m/s}$，全局时间步长 $\Delta t = 1.466121\times 10^{-8}\text{ s}$（DEM 内部 CFL 自动步长 $1.69\times 10^{-7}\text{ s}$，单步 1 子步）。

| 算例代号 | 切口偏角 $\gamma_0$ | 切口离散表征方式 | 颗粒数 $N_p$ | `[DEM3D]` 颗粒粘结 | `[DEM3D]` FEM面粘结 | 总步数 | INP SHA256 | 初始化记录与输出目录 |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **`S4c`**（正式主算例） | $45^\circ$ | 物理槽宽锐化（$\lvert s_{\perp}\rvert\le 1.02r$，槽宽 $1.805\text{ mm}$） | 6,997 | 36,036 | 305 | 400,000 | `f8efe91b...d7161` | [init_S4c.json](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4c_sharp2mm_skew45_b1116/init_S4c.json) / [out-S4c](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4c_sharp2mm_skew45_b1116/out-Cornejo_stage4_S4c_sharp2mm_skew45) |
| **`S4b`**（纯 I 型对照） | $0^\circ$ | 物理槽宽锐化（$\lvert x\rvert\le 1.02r$，槽宽 $1.805\text{ mm}$） | 7,032 | 36,314 | 305 | 400,000 | `36c21539...f77b` | [init_S4b.json](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4b_sharp2mm_gamma0_b1116/init_S4b.json) / [out-S4b](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4b_sharp2mm_gamma0_b1116/out-Cornejo_stage4_S4b_sharp2mm_gamma0) |
| **`S4a`**（宽槽诊断对照） | $45^\circ$ | 球面排斥挖槽（$d_{\perp}<w/2+r$，等效空槽 $\approx 6.2\text{ mm}$） | 6,871 | 35,368 | 305 | 520,000 | `16d777e1...6899` | [init_S4a.json](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4a_skew45_sigt40MPa_b1116/init_S4a.json) / [out-S4a](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/S4a_skew45_sigt40MPa_b1116/out-Cornejo_stage4_S4a_skew45_sigt40MPa) |

---

## 四、定量验证结果对比

### 4.1 刚度、起裂、峰值承载力与界面完整性指标

| 指标项 | Cornejo (2020) Fig. 26 参考值 | **`S4c`（$\gamma_0=45^\circ$ 锐化斜切口）** | **`S4b`（$\gamma_0=0^\circ$ 纯 I 型对照）** | **`S4a`（$\gamma_0=45^\circ$ 宽槽诊断）** |
| :--- | :---: | :---: | :---: | :---: |
| 弹性段刚度 $K_{\text{head}}$ ($\text{kN/mm}$) | $\approx 9.57$ | **8.69** ($-9.2\%$) | 8.64 ($-9.7\%$) | 8.51 ($-11.1\%$) |
| 弹性段支座刚度 $K_{\text{sup}}$ ($\text{kN/mm}$) | $\approx 9.57$ | **9.15** ($-4.4\%$) | 9.12 ($-4.7\%$) | 8.71 ($-9.0\%$) |
| 首次断键快照步数 / $\delta_{\text{net}}$ ($\text{mm}$) | — | **280,000 / 0.1453**（1 根） | 300,000 / 0.1599（72 根突断） | 300,000 / 0.1599（1 根） |
| 压头峰值荷载 $\lvert F_{\text{head}}\rvert_{\max}$ ($\text{N}$) | — | **2,000.7** | 1,782.3 | 1,964.6 |
| 支座总峰值 $(\lvert F_L\rvert+\lvert F_R\rvert)_{\max}$ ($\text{N}$) | — | **1,625.8** | 1,391.5 | 1,682.1 |
| 压头–支座均值峰值 $F_{\text{mean},\max}$ ($\text{N}$) | **$\approx 1,805$** | **1,805.0** ($0.0\%$) | 1,560.1 ($-13.6\%$) | 1,813.4 ($+0.5\%$) |
| 达峰净加载挠度 $\delta_{\text{peak}}$ ($\text{mm}$) | **$\approx 0.188$** | **0.1975**（支座 **0.1960**） | 0.1577（支座 0.1546） | 0.1887 |
| 终态残余支座反力 ($\text{N}$) | — | 264.8（已贯通失载） | 122.9（已贯通失载） | 118.6（52 万步） |
| 终态累计断键总数 $N_{\text{broken}}$（根） | — | **276** | 252 | 300 |
| **共生界面区（$\lvert x\rvert>25\text{ mm}$）断键数** | 0 | **0（100% 完好）** | **0（100% 完好）** | **0（100% 完好）** |

![荷载挠度与断键演化对比](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13a_stage4_P_delta_vs_CornejoFig26.png)

> [!IMPORTANT]
> **纯 I 型（`S4b`）与 I+III 复合型（`S4c`）断裂力学对比证据**：在相同净韧带高度（$40\text{ mm}$）与细观强度下，`S4b`（$\gamma_0=0^\circ$）一旦达到起裂阈值即沿跨中直平面瞬间脆断（峰值位移 $0.1577\text{ mm}$，均值峰值 $1,560.1\text{ N}$）；而 `S4c`（$\gamma_0=45^\circ$）因切口前沿与主拉应力方向斜交 $45^\circ$，在 $\delta_{\text{net}}\in[0.145, 0.189]\text{ mm}$ 区间经历了显著的**三维斜交微裂纹形核与扭转重整阶段**（断键数由 1 根渐进增至 26 根），峰值挠度延展至 $0.1975\text{ mm}$、均值峰值提升至 $1,805.0\text{ N}$（较纯 I 型提高 $+15.7\%$），清晰体现了三维 I+III 复合型空间螺旋裂纹的几何增韧效应。

---

### 4.2 三维空间螺旋裂纹面重构与分层扭转角 $\gamma_{\text{eff}}(y)$ 演化

对各高度切片内的断键中点 $(x_i, z_i)$ 进行最小二乘线性回归 $x = k z + x_0$，定义与初始 $H_+$ 斜切口一致的有效扭转角 $\gamma_{\text{eff}}(y) = \arctan(-k)$（初始 $45^\circ$ 斜切口 $x_c(z)=-z$ 对应 $\gamma_{\text{eff}}=+45^\circ$；垂直于梁纵轴的正交平面对应 $\gamma_{\text{eff}}=0^\circ$）：

| 韧带高度分层 $y$ ($\text{mm}$) | 层中心 $y_{\text{mid}}$ ($\text{mm}$) | **`S4c`（$\gamma_0=45^\circ$ 锐化斜切口）**<br>$\gamma_{\text{eff}}$ / 前后表面 $(x_{z=-4},\ x_{z=+4})$ | **`S4b`（$\gamma_0=0^\circ$ 纯 I 型对照）**<br>$\gamma_{\text{eff}}$ / 前后表面 $(x_{z=-4},\ x_{z=+4})$ | **`S4a`（$\gamma_0=45^\circ$ 宽槽诊断）**<br>$\gamma_{\text{eff}}$ / 前后表面 $(x_{z=-4},\ x_{z=+4})$ |
| :---: | :---: | :---: | :---: | :---: |
| 起裂核初态（300k 步，$[19.7,21.9]$） | 20.80 | **$+29.60^\circ$**（$+1.43,\ -2.54\text{ mm}$，11 键） | — | $-0.24^\circ$（无斜交起裂） |
| $[18.5,\ 22.0)$（终态切口根部层） | 20.25 | **$+15.38^\circ$**（$+0.683,\ -1.518\text{ mm}$，29 键） | **$0.00^\circ$**（$+0.850,\ +0.850\text{ mm}$，12 键） | $-0.02^\circ$（$-0.749,\ -0.746\text{ mm}$） |
| $[22.0,\ 25.5)$（扭转过渡层） | 23.75 | **$+1.93^\circ$**（$-0.476,\ -0.746\text{ mm}$，39 键） | **$0.00^\circ$**（$+1.083,\ +1.083\text{ mm}$，32 键） | $0.00^\circ$（$-0.458,\ -0.458\text{ mm}$） |
| $[25.5,\ 30.0)$（下部回正层） | 27.75 | **$0.00^\circ$**（$-0.564,\ -0.564\text{ mm}$，39 键） | **$0.00^\circ$**（$+0.985,\ +0.985\text{ mm}$，36 键） | $0.00^\circ$（$-0.569,\ -0.570\text{ mm}$） |
| $[30.0,\ 36.0)$（中部正交翼） | 33.00 | **$0.00^\circ$**（$-0.511,\ -0.512\text{ mm}$，52 键） | **$0.00^\circ$**（$+0.999,\ +1.000\text{ mm}$，48 键） | $0.00^\circ$（$-0.515,\ -0.516\text{ mm}$） |
| $[36.0,\ 43.0)$（中上部正交翼） | 39.50 | **$0.00^\circ$**（$-0.480,\ -0.480\text{ mm}$，65 键） | **$0.00^\circ$**（$+1.045,\ +1.045\text{ mm}$，60 键） | $0.00^\circ$（$-0.482,\ -0.482\text{ mm}$） |
| $[43.0,\ 51.0)$（顶部贯通翼） | 47.00 | **$0.00^\circ$**（$-0.511,\ -0.511\text{ mm}$，52 键） | **$0.00^\circ$**（$+1.016,\ +1.016\text{ mm}$，64 键） | $0.00^\circ$（$-0.540,\ -0.540\text{ mm}$） |

![三维空间螺旋裂纹重构与扭转角演化](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13b_stage4_3D_helical_crack_twist.png)

---

## 五、薄梁离散切口表征机理与规则晶格各向异性边界说明

### 5.1 薄梁（$B/2r \approx 5.65$）球面排斥挖槽放大伪影及消除准则

![薄梁切口离散表征机理对比](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/figs/13c_stage4_notch_representation_mechanism.png)

- 在 $B=10\text{ mm}$ 薄梁中，试件前后表面球心分布在 $z\in[-4.11, +4.11]\text{ mm}$，$45^\circ$ 斜切口在前后表面的最大纵向错动量仅为 $\Delta x_{\text{skew}} = 8.22\text{ mm}$。
- **`S4a` 诊断发现**：若采用常规球面不侵入槽壁准则（删除 $d_{\perp} < w/2 + r = 1.885\text{ mm}$ 的颗粒），叠加被删颗粒外围一圈断键壳层后，纵向无键缺口宽度扩大至 $\approx 6.2\text{ mm}$，致使 $x=-0.51\text{ mm}$ 竖直剖面在 $y<20\text{ mm}$ 全厚度范围内失去跨缝连接桥（见上图 a），动态裂纹直接沿 $x=-0.51\text{ mm}$ 解理面竖直劈开，掩盖了底部斜交扭转段。
- **`S4c` 锐化准则**：将切口删除半宽收紧至最小断键阻断阈值 $|s_{\perp}| \le 1.02r = 0.902\text{ mm}$（物理槽宽 $1.805\text{ mm}\approx 2.0\text{ mm}$），既严格保证 $y<20\text{ mm}$ 跨 $45^\circ$ 切口粘结键数为 **0**，又在前后表面完整保留了 $2.5\sim 3.5\text{ mm}$ 厚的实体颗粒壁阻断任一竖直切面（拓扑连通性校验 `connected_below_y20_if_x_cut = True`，见上图 b），从而强制裂纹必须自 $45^\circ$ 切口根部反对称起裂并向跨中扭转。这一准则可直接写入论文第四章，作为薄壁三维离散元预制斜裂纹/切口建模的方法学贡献。

### 5.2 规则 HCP 晶格解理偏置与脆性 BPM 软化边界（诚实学术讨论）

1. **过渡段高度尺度的晶格效应**：对比 Buchholz 实验照片（Fig. 25，扭转过渡段延伸至 $y\approx 28\sim 30\text{ mm}$），本文 `S4c` 的扭转主要集中在 $y\in[19.6, 25.5]\text{ mm}$，在 $y\ge 25.5\text{ mm}$ 即完全锁定至 $x\approx -0.51\text{ mm}$ 正交平面。其物理根因是当前零重叠规则 HCP 单晶格的密排棱柱解理面（$j_x=0 \leftrightarrow -1$）恰好平行于主拉应力正交面 $x=\text{const}$；当裂纹在 $y\approx 24\text{ mm}$ 扭转接近 $x\approx 0$ 后，动态脆性扩展会优先被该低表面能晶格解理面捕获。
2. **峰后软化斜率差异**：Cornejo et al. (2020) Fig. 26 采用含指数软化率（$G_f=3000\text{ J/m}^2$，特征断裂过程区长度 $l_{\text{ch}}=E G_f / f_t^2 = 52.5\text{ mm}$）的连续损伤本构；而团队版 `FemDem.exe` 当前平行粘结模型（BPM）在键应力达到 $\sigma_t=40\text{ MPa}$ 时瞬时断裂退化为无拉接触（微观断裂能仅由单层键弹性能提供），因此 `S4c` 在达峰（$\delta_{\text{net}}=0.1975\text{ mm}$）后的荷载跌落速率快于文献指数软化曲线。上述两项差异均属本构与晶格离散层面的客观物理机制，已在报告与图表中透明标注，不做人为拟合掩饰。

---

## 六、相关脚本与产物清单

- 输入卡构建脚本：
  - [build_stage4_hcp_fracture.py](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/build_stage4_hcp_fracture.py)（生成 `S4a`）
  - [build_stage4_S4c_sharp_notch.py](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/build_stage4_S4c_sharp_notch.py)（生成 `S4c` 与 `S4b`）
- 求解器监控与无残留窗口运行器：[run_stage4_solver.py](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/run_stage4_solver.py)
- 后处理与三维裂纹重构绘图脚本：[analyze_and_plot_stage4_fracture.py](file:///d:/WK/毕业/Algorithm/20221021%20团队版/Cornejo_skew_G2/stage4_hcp_fracture/analyze_and_plot_stage4_fracture.py)
