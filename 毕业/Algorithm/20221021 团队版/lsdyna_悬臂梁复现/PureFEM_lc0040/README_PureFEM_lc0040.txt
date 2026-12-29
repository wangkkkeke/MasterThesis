Pure FEM C3D4 lc0040 悬臂梁结果（供 LS-DYNA 对比）
============================================================

0. 本目录文件
  tip_summary_PureFEM_lc0040.csv     C1/C3 末端位移汇总（lc0040）
  centerline_X0_C*_lc0040.csv        推荐：按变形前 X0 对齐（0~0.45 m，步长 5 mm），Elastica 与 FE 并列
  centerline_arc_C*_lc0040.csv       按 s/L=0..1 对齐（101 点），形状 RMS 按此表计算
  shape_C*_lc0040.csv                原始中心带节点（|y-0.02|,|z-0.02|<=6 mm）变形数据
  elastica_C*.csv                    Elastica 曲线 s_m,x_m,y_down_m,theta_deg
  mesh_convergence_C1_C3.csv         三级网格（lc0060/0048/0040）全部指标
  mesh_convergence_fit_C1_C3.csv     三点拟合 e = e0 + C h^p
  fig_C*_shape_levels_vs_elastica.png / fig_C*_tip_error_vs_h.png
  *.inp, SOURCE_INP.txt              输入文件与来源

1. 单位与参数
  推荐 mm-tonne-s-N-MPa：L=450 mm, b=h=40 mm, E=150 MPa, nu=0.3, rho=2.3e-9 t/mm^3,
    I=2.133333e5 mm^4, EI=3.2e7 N*mm^2, A=1600 mm^2
  或 m-kg-s-N-Pa：L=0.45, b=h=0.04, E=1.5e8, nu=0.3, rho=2300, EI=32 N*m^2
  载荷（X=L 端面均布面力，-Y 方向，方向固定不随动）：
    C1 py=-14853 Pa (-0.014853 MPa), P=23.77 N
    C3 py=-79210 Pa (-0.079210 MPa), P=126.74 N

2. 几何 / 边界 / 网格
  直梁 X:0..L, Y:0..h, Z:0..b；中心线 Y=h/2, Z=b/2
  X=0 端面：全部节点 Ux=Uy=Uz=0
  X=L 端面：118 个 CPS3 面单元上施加 -Y 面力（MultiFracS *SForceBoundary）
  网格：gmsh lc=0.004 m，C3D4 线性四面体，11549 节点，53569 单元，
    实测边长中位数 h=5.028 mm（截面高度方向约 8 个单元尺度，40/h）
  材料：线弹性 CModelType=1（增量弹性），TotalOrIncrementMethod=1；已验证与全量线弹性等价
  求解：显式动力，*DampNode 2,0,0.35（局部阻尼），自动步长 dt=2.8847e-07 s，2338200 步，T=0.6745 s
  tip 监测点：节点 5 = (0.45, 0, 0.04)，即 X=L 端面的一个角点（不是截面形心）

3. Elastica 基准（Euler-Bernoulli，不含剪切）
  C1: y_down=22.505 mm, theta_L=4.300 deg, xL=0.44932 m
  C3: y_down=112.503 mm, theta_L=21.768 deg, xL=0.43275 m
  注：三维实体相对 Euler 梁有剪切柔化，小变形一阶估算约 +0.6%，故实体连续体极限应略大于 Elastica。

4. lc0040 结果
  e_tip = (|Uy| - y_Elastica) / y_Elastica * 100%
  end10 = tip 监测最后 10 条记录均值（1000 步）；window = 最后 0.05 s 均值
  [C1] Uy_end10=21.778 mm  e_end10=-3.231%  ptp=0.0014 mm
        Uy_window=21.664 mm  e_window=-3.735%  ptp=0.169 mm
        Vy_end10_max=5.36e-03 m/s  Vy_window_max=6.87e-03 m/s  drift/L=3.43e-06
        Shape RMS=0.436 mm  RMS/L=0.097%  Max=0.881 mm  (vtk t=0.6295 s)
  [C3] Uy_end10=110.198 mm  e_end10=-2.049%  ptp=0.0020 mm
        Uy_window=109.530 mm  e_window=-2.642%  ptp=1.777 mm
        Vy_end10_max=7.72e-03 m/s  Vy_window_max=5.39e-02 m/s  drift/L=4.60e-06
        Shape RMS=1.937 mm  RMS/L=0.430%  Max=3.838 mm  (vtk t=0.6295 s)
  验收：tip 10% 门槛 2/2 PASS；drift 2/2 PASS；velocity(|Vy|<1e-3) 2/2 FAIL
  不要写成“完全准静态”：末段仍有残余振荡（C3 最后 0.05 s 的 Uy 峰峰值约 1.8 mm）。

5. 网格收敛（三级 lc0060/0048/0040，h=边长中位数）
  C1: e_end10 = -6.325% -> -4.313% -> -3.231%   RMS/L = 0.186% -> 0.128% -> 0.097%
      fit(end10): e0=+0.686%  p=1.61  (p=2 时 e0=-0.346%)
      fit(window_0.05s): e0=+0.737%  p=1.54  (p=2 时 e0=-0.633%)
  C3: e_end10 = -5.245% -> -3.112% -> -2.049%   RMS/L = 0.767% -> 0.548% -> 0.430%
      fit(end10): e0=+0.907%  p=2.03  (p=2 时 e0=+0.966%)
      fit(window_0.05s): e0=+0.341%  p=1.83  (p=2 时 e0=-0.007%)
  结论：零网格尺度误差约 0~+1%，落在 Elastica 附近；e0 精确值受末段残余振荡影响，只宜给区间。

6. 与 LS-DYNA 对比建议
  - 主比较：centerline_X0_C*_lc0040.csv，LS-DYNA 按变形前 X0 取中心线 (Y=h/2, Z=b/2) 节点位移对齐。
  - 形状 RMS：用 centerline_arc 表的 s/L 网格，与 Elastica 同口径。
  - tip：建议同时输出 LS-DYNA 的中心点和角点 (0.45,0,0.04) 的 Uy；本结果 tip 为角点。
  - 符号：本目录 y_down 为向下为正，uy_up = -y_down。
  - LS-DYNA 若用隐式静力或动力松弛，应与本结果的 lc0040 离散误差（约 -2%~-3%）和 Elastica 分开比较；
    LS-DYNA 实体单元类型（如 ELFORM 10/13/16、全积分六面体）不同，离散偏刚程度也会不同。
  - 形状数据取自 t≈0.6295 s 的 vtk，tip 数据取自 T≈0.6745 s 末段；两者时刻不同，处于残余振荡中。
