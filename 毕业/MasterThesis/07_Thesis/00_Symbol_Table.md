# 主要符号表

本表汇总全论文（第 2 章至第 5 章）使用的核心数学、物理与力学符号。全篇严格消除了球颗粒半径 $r_p$ 与极坐标径向距离 $r$ 的一符多义；数学公式中时间步长统一记为 $\Delta t$（程序输入关键字中的 `dt` 保持原始拼写）。

| 符号 | 物理与力学含义 | 国际/常用单位 | 首次定义或主用章节 |
| :--- | :--- | :---: | :--- |
| $\Omega,\ \Omega_{\mathrm{FEM}},\ \Omega_{\mathrm{DEM}}$ | 计算总域、远场连续体子域与局部离散体子域 | — | 第 2 章 §2.3、第 3 章 §3.1 |
| $\Gamma_{\mathrm{I}}$ | 跨连续–非连续（FEM–DEM）共生耦合界面 | — | 第 3 章 §3.1 |
| $E,\ E_{\mathrm{FEM}},\ E_{\mathrm{DEM}}$ | 杨氏模量、连续体模量与离散核宏观等效模量 | $\mathrm{GPa}$ 或 $\mathrm{MPa}$ | 第 2 章 §2.1、第 3 章 §3.3 |
| $E_{\mathrm{DEM}}^{(C)},\ E_{\mathrm{DEM}}^{(T)}$ | 零间隙 HCP 离散核受压与受拉等效体相模量 | $\mathrm{GPa}$ | 第 3 章 §3.3、第 4 章 §4.1 |
| $\nu,\ \nu_{\mathrm{eff}}$ | 连续体泊松比与离散核宏观等效泊松比 | — | 第 2 章 §2.1、第 4 章 §4.1 |
| $G$ | 剪切模量，$G = E / [2(1+\nu)]$ | $\mathrm{GPa}$ | 第 2 章 §2.1 |
| $\rho,\ \rho_1$ | 连续体宏观质量密度 | $\mathrm{kg/m^3}$ | 第 2 章 §2.1、第 4 章 §4.3 |
| $\rho_p,\ \rho_{\mathrm{eff}}$ | 离散颗粒实体密度与离散核内部周期等效宏观密度 | $\mathrm{kg/m^3}$ | 第 2 章 §2.2、第 3 章 §3.3 |
| $\phi_{\mathrm{HCP}},\ \phi_{\mathrm{eff}},\ \phi_{\mathrm{int}}$ | 无限域 HCP 理论填充率（`0.74048`）及有限域内部周期有效填充率 | — | 第 2 章 §2.2、第 3 章 §3.3、第 4 章 §4.3 |
| $r_p,\ d_p$ | 球体颗粒半径与颗粒直径（$d_p = 2r_p$） | $\mathrm{mm}$ | 第 2 章 §2.2、第 3 章 §3.1 |
| $\Delta h_{\mathrm{HCP}},\ c_{\mathrm{HCP}}$ | HCP 晶格相邻密排层间距与完整单胞高度 | $\mathrm{mm}$ | 第 3 章 §3.1 |
| $\delta_{\mathrm{gap}},\ \delta_{\mathrm{search}}$ | 耦合界面首层球面相对连续体面片的初始净间隙与建键检索上限 | $\mu\mathrm{m}$ | 第 3 章 §3.2 |
| $k_n,\ k_t$ | 颗粒间法向与切向接触/粘结刚度 | $\mathrm{N/m}$ | 第 2 章 §2.2、第 3 章 §3.3 |
| $k_n^{\mathrm{I}},\ k_t^{\mathrm{I}}$ | 跨界面面–球粘结（`bond_fem`）等效法向与切向刚度 | $\mathrm{N/m}$ | 第 3 章 §3.2 |
| $\sigma_t,\ \tau_s$ | 抗拉强度与抗剪粘结强度 | $\mathrm{MPa}$ | 第 2 章 §2.2、第 5 章 §5.2 |
| $\boldsymbol{\sigma},\ \boldsymbol{\varepsilon}$ | Cauchy 应力张量与应变张量 | $\mathrm{MPa}$, — | 第 2 章 §2.1 |
| $\mathbf{M},\ \mathbf{M}_L$ | 有限元一致质量矩阵与行和集总对角质量矩阵 | $\mathrm{kg}$ | 第 2 章 §2.1 |
| $\mathbf{u},\ \dot{\mathbf{u}},\ \ddot{\mathbf{u}}$ | 位移、速度与加速度矢量 | $\mathrm{m}$, $\mathrm{m/s}$, $\mathrm{m/s^2}$ | 第 2 章 §2.1 |
| $\Delta t$ | 显式动力学统一时间步长 | $\mathrm{s}$ 或 $\mathrm{ns}$ | 第 2 章 §2.1、第 3 章 §3.4 |
| $\Delta t_{\mathrm{cr}}^{\mathrm{FEM}},\ \Delta t_{\mathrm{cr}}^{\mathrm{DEM}},\ \Delta t_{\mathrm{cr}}^{\mathrm{I}}$ | 连续体子域、离散子域与耦合界面的临界稳定步长 | $\mathrm{s}$ | 第 2 章 §2.1–2.4、第 3 章 §3.4 |
| $\delta_{\mathrm{eq}}$ | 准静态两端支反力相对不平衡率（静力闭合误差） | $\%$ | 第 3 章 §3.2、第 4 章 §4.1 |
| $c,\ c_0,\ c_1,\ c_2$ | 纵向弹性杆波波速（一维理论值、连续体值与离散体长波值） | $\mathrm{m/s}$ | 第 2 章 §2.4、第 4 章 §4.3 |
| $Z,\ Z_1,\ Z_2$ | 纵向广义波阻抗，$Z = \rho c$ | $\mathrm{MPa\cdot s/m}$ | 第 2 章 §2.4、第 4 章 §4.3 |
| $R_v,\ T_v,\ R_E,\ T_E$ | 跨界面速度反射/透射系数与声能通量反射/透射率 | $\%$ | 第 2 章 §2.4、第 4 章 §4.3 |
| $W_{\mathrm{ext}},\ W_{\mathrm{in}},\ E_k,\ E_s$ | 外力累计输入功、系统总动能与总弹性应变能 | $\mathrm{J}$ 或 $\mu\mathrm{J}$ | 第 2 章 §2.4、第 4 章 §4.3 |
| $EI,\ \alpha,\ k,\ K(k),\ E(k)$ | 梁截面抗弯刚度、无量纲载荷参数、椭圆模数及第一/二类完全椭圆积分 | $\mathrm{N\cdot m^2}$, — | 第 4 章 §4.2 |
| $K_\infty,\ K_{\mathrm{th}}$ | Boussinesq 半空间刚度与 Fox 修正有限厚度地基理论刚度 | $\mathrm{GN/m}$ | 第 4 章 §4.4 |
| $(r,\ \theta),\ a,\ K_0$ | 极坐标径向距离与极角、圆孔半径及远场侧压系数 | $\mathrm{mm}$, $^\circ$, $\mathrm{mm}$, — | 第 4 章 §4.5 |
| $\sigma_r,\ \sigma_\theta,\ \tau_{r\theta},\ u_r$ | 极坐标径向正应力、环向正应力、面内剪应力与径向位移 | $\mathrm{MPa}$, $\mu\mathrm{m}$ | 第 4 章 §4.5 |
| $\gamma_0,\ \gamma_{\mathrm{eff}}$ | 预制底面斜切口偏斜角与空间裂纹面有效扭转角 | $^\circ$ | 第 5 章 §5.2.2 |
| $\beta,\ \theta_{\mathrm{def}},\ L_c$ | SENDB 面内预制切口倾角、宏观扩展偏转角与扩展路径长 | $^\circ$, $\mathrm{mm}$ | 第 5 章 §5.2.3 |
| $W_{\mathrm{DEM}},\ v_{\mathrm{imp}},\ v_{c,\mathrm{avg}}$ | 局部离散条带宽度、冲击压头速度与平均裂纹扩展速度 | $\mathrm{mm}$, $\mathrm{m/s}$ | 第 5 章 §5.3 |
| $N_p,\ N_b,\ \eta_p,\ \eta_b$ | 离散颗粒总数、平行粘结总数及其相对全域纯 DEM 的削减率 | —, $\%$ | 第 5 章 §5.4–5.5 |
| $T_{\mathrm{wall}},\ t_{\mathrm{step}},\ S_{\mathrm{wall}}$ | 端到端挂钟总耗时、单步耗时及相对全域纯 DEM 的挂钟加速比 | $\mathrm{s}$, $\mathrm{ms/step}$, — | 第 5 章 §5.4 |
