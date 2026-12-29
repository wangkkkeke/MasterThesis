LS-DYNA 对比包：纯 DEM 滚刀破岩（cutter_full_250k 中的纯离散元侧）
生成目录：handoff_lsdyna_pure_dem_full250k
请勿与共生 FEM–DEM 混淆。

一、本次参考结果（FemDem）
求解器：8.4.80，Build 2026-10-13，CalulationType 11，Tesla V100
实际输入文件名：disc_cutter_roll_dem_formal_100k_st158.inp
完成外层步：250000（console all-完成）
结束位移：Ux = 0.299094 m；机械时间 t = 0.100 s
主参考：窗口 Ux = 0.083–0.240 m 内平均竖向力 Fy = 53.913 kN
窗口样本：n = 657，接触比例 = 1
同窗 Fx 均值 = -2.437 kN（强制运动约束反力，不是主判据）
同窗 Fy 范围 = 46.544–63.397 kN；时间序列样本标准差 = 3.749 kN（不是重复试验标准误）
相对误差定义：|Fy_bar_LSDYNA - Fy_bar_DEM| / |Fy_bar_DEM|
建议通过线：相对误差 ≤ 30%（仅对窗口平均 Fy）
说明：刀圈尚未完全切出试样；Ux > 0.240 m 的下降段不要并进均值。

二、试样与颗粒
试样包围盒：x ∈ [0, 0.24] m，y ∈ [0, 0.075] m，z ∈ [-0.055, 0.055] m
点阵：规则简单立方，d = 5.6 mm，r = 2.8 mm
颗粒数：10374 = 42 × 13 × 19
x 中心：0.0052 … 0.2348 m，步长 0.0056 m
y 中心：0.005 … 0.0722 m，步长 0.0056 m；顶面恰好 0.075 m
z 中心：-0.0504 … 0.0504 m，步长 0.0056 m
边界：仅底面颗粒层 ifix = 1（y = 0.005 m）；四周未固定
颗粒中心表：01_data/particle_lattice_centers.csv

三、滚刀运动（必须一致）
刀圈半径 R = 0.216 m
初始运动中心：(-0.04136895172, 0.28699442388, 0) m
平动速度：vx = +3 m/s，vy = vz = 0
角速度：omega = -13.888889 rad/s（绕 z，纯滚动关系 omega = -vx/R）
贯入深度：约 4.006 mm（试样顶面 y = 0.075 相对刀缘）
接触半宽（几何）：约 41.4 mm
边界卡：*FixBoundary=cutter 行
4,-13.888889,-0.04136895172,0.28699442388,0,3,-1,3,
刀具材料（连续体网格）：rho = 7800，E = 2e9 Pa，nu = 0.3
坐标系：x 沿推进，y 向上，z 横向；Fy 向上为正的监测分量

四、DEM 材料与粘结
*MaterialParticle：
3,2300,1.0,-3,0.0056,3.2e8,-6,1.6e7,0.577,-9,0.2,1.5811e7,0.2,-13,...
含义：
rho = 2300 kg/m3
v = 1.0（仅颗粒–颗粒粘结，无 FEM 面键）
d = 0.0056 m
kn = 3.2e8 N/m
kt = 1.6e7 N/m
mu = 0.577
zeta = 0.2
sig_t = 1.5811e7 Pa
cfl = 0.2
tau_s = sig_t（列 -13）
粘结法向刚度：k_bond = kn * pi * d / 4
抗拉极限：Ft,c = sig_t * A，A = pi * d^2 / 4
刀–颗粒接触使用同一 kn、kt、mu（罚接触路径）
节点阻尼卡：*DampNode 2,0,0.25,（不是节点 2）

五、时间积分
外层 TimeStepSize 中物理 dt = 4e-7 s（第 8 列）
DEM 子步：内部 CFL 自动；本算例约 3.25e-7 s
监测频率：每 200 外层步
本参考跑到 250000 步；另有完整切出输入 disc_cutter_roll_dem_formal_full_st158.inp（*step 280000），未作为本包参考均值

六、请 LS-DYNA 侧对齐的建模约定
1. 使用粘结球颗粒 DEM，或声明并量化与粘结 DEM 的等效关系；不要用无标定的连续体直接对 53.913 kN。
2. 刀为刚体或近似刚体，强制同样的 vx 与 omega，不要改成恒定推力加载。
3. 试样尺寸、点阵间距、底面固定与四周自由保持一致。
4. 输出刀上合力 Fx、Fy、Fz 与位移 Ux 或机械时间 t；符号约定与本包一致。
5. 主对比只用窗口平均 Fy；同时提交完整 Fy(Ux) 或 Fy(t) 曲线。
6. 峰值、Fz、沟槽深度为辅助信息。
7. 若时间步或接触刚度必须改，请在报告中单列，并说明是否仍声称参数等价。

七、本包文件
00_readme.txt（本文件）
01_data/dem_monitor_force.csv
01_data/dem_window_summary.csv
01_data/particle_lattice_centers.csv
01_data/dem_health.txt
01_data/zMonitor-Node-cutter_raw.csv
01_data/zConsolePrint-*.dat
02_figures/dem_forces_Ux.*
02_figures/dem_forces_time.*
03_source/disc_cutter_roll_dem_formal_100k_st158.inp（实际计算输入的副本）
03_source/disc_cutter_roll_dem_formal_full_st158.inp（280000 步完整切出输入，可选）
index.html
