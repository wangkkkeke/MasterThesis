# 悬臂梁大变形：LS-DYNA 复现与逐点对比

本文件供另一台电脑用 LS-DYNA 复现，并与 Elastica、Pure FEM refined、分区 FEM–DEM 逐点比较。  
本机悬臂梁验证已冻结。参数与位移结果不再改。

对比用的逐点表在同目录：

| 文件 | 用途 |
|---|---|
| `centerline_X0_C*.csv` / `centerline_arc_C*.csv` | 分区中心线 |
| **`PureFEM/`** | **Pure FEM refined 专用复现包**（Elastica + refined 逐点表） |

大变形主工况是 **C3**。C1、C2 一并给出。Pure FEM 请打开 `PureFEM/PureFEM_LS-DYNA复现.md`。

## 1. 单位

LS-DYNA 无量纲，整份关键字必须同一套单位。不要混用。

### 推荐：mm–tonne–s–N–MPa

| 量 | 数值 |
|---|---|
| L | 450 mm |
| b = h | 40 mm |
| E | 150 MPa |
| nu | 0.3 |
| rho | 2.3e-9 tonne/mm^3 |
| I | 2.133333e5 mm^4 |
| EI | 3.2e7 N·mm^2 |
| 端面面积 | 1600 mm^2 |

面力与总力（Y 向下为负；下表 py 为全局 Y 向面力）：

| 工况 | py | 总力 P |
|---|---:|---:|
| C1 | -0.014853 MPa | -23.77 N |
| C2 | -0.045501 MPa | -72.80 N |
| C3 | -0.079210 MPa | -126.74 N |

### 备选：m–kg–s–N–Pa

L=0.45 m，b=h=0.04 m，E=1.5e8 Pa，rho=2300 kg/m^3，A=1.6e-3 m^2，EI=32.0 N·m^2。  
C3 的 py = -79210 Pa，P = -126.74 N。

## 2. 几何、边界、载荷

直梁，轴线沿 X，从固支端 X=0 到自由端 X=L。截面占 Y=0..h、Z=0..b。中心线是 Y=h/2、Z=b/2。

- X=0 的整个端面：三个平动自由度固定。实体单元不要再去约束转角。
- X=L 的整个端面：均匀的**全局 -Y 向面力**，不是法向压力。端面外法线是 +X，法向压力会把力加到梁轴方向。
- 合力 P 通过截面形心，无附加端部弯矩。
- 重力关闭。
- 三档分开算，每档载荷保持常数，直到静力平衡。

LS-DYNA 不要用 `*LOAD_SEGMENT` 的法向压力去代替这个载荷。应使用全局 Y 向面力，或按节点从属面积把总力 P 分到自由端端面节点，方向为全局 -Y。

本项目数值解是显式动力学加阻尼后的准静态，不是隐式静力，也不是同一条时间历程。LS-DYNA 用隐式静力或动态松弛即可。对比的是**最终平衡形状**，不要去对 2.36 s 的显式过程。

## 3. 材料和两种模型

连续体：

```text
*MAT_ELASTIC
E = 150 MPa（或 1.5e8 Pa）
nu = 0.3
rho 见上
```

建议在 LS-DYNA 里做两个模型，分开对比：

1. **实体单元**，尺寸与上面相同。这最接近本项目的三维连续体。nu=0.3，且 L/h=11.25，会包含剪切和泊松效应，和 Elastica 不会完全重合。
2. **梁单元**（Euler–Bernoulli，只保留弯曲刚度 EI=32 N·m^2，忽略剪切和轴向伸长）。这最接近 Elastica。

本项目分区 FEM–DEM 不是纯梁，也不是全梁同一种实体：

- 0≤X≤0.15 m 与 0.30≤X≤0.45 m：四面体连续体
- 0.15<X<0.30 m：开挖后的粘结颗粒，dx=0.01 m，kn=7.52e6 N/m，kt=3.76e6 N/m

LS-DYNA 不需要重做这套 DEM。用它的实体或梁结果，去对第 4 节的 Elastica 和第 5 节的分区中心线。

## 4. Elastica

转角从水平轴量起，y 向下为正。

```text
EI * d2(theta)/ds2 = -P * cos(theta)
theta(0) = 0
弯矩(s=L) = 0
x(s) = ∫ cos(theta) ds
y_down(s) = ∫ sin(theta) ds
```

| 工况 | P (N) | xL (m) | y_down (m) | y_down (mm) | theta_L (deg) |
|---|---:|---:|---:|---:|---:|
| C1 | 23.77 | 0.449324 | 0.022505 | 22.505 | 4.300 |
| C2 | 72.80 | 0.443878 | 0.067499 | 67.499 | 12.951 |
| C3 | 126.74 | 0.432747 | 0.112503 | 112.503 | 21.768 |

若 LS-DYNA 的 Y 向上为正：

```text
uy_up = - y_down
```

自由端目标（Y 向上）：C1 为 -22.505 mm，C2 为 -67.499 mm，C3 为 -112.503 mm。

## 5. 已冻结的数值解（与 Elastica 并列）

统一验收：|e_tip|≤10%。Pure FEM 与 Partitioned 地位相同，不是旁证关系。

末端值来自监测点最后 10 点平均。

### 5.1 Partitioned FEM–DEM

| 工况 | Elastica y_down | 分区 y_down | 误差 | 准静态（含速度） |
|---|---:|---:|---:|---|
| C1 | 22.505 mm | 23.793 mm | +5.725% | PASS |
| C2 | 67.499 mm | 71.270 mm | +5.587% | PASS |
| C3 | 112.503 mm | 117.288 mm | +4.253% | PASS |

### 5.2 Pure FEM refined（lc=0.006）

| 工况 | Elastica y_down | FE refined | 误差 | 位移 | drift | velocity |
|---|---:|---:|---:|---|---|---|
| C1 | 22.505 mm | 21.081 mm | -6.325% | PASS | PASS | FAIL |
| C2 | 67.499 mm | 63.775 mm | -5.517% | PASS | PASS | FAIL |
| C3 | 112.503 mm | 106.601 mm | -5.245% | PASS | PASS | FAIL |

不要写成“Pure FEM refined 已完全准静态”。细网格 1.5e6 步约 0.67 s，参考准静态窗口约 2.4 s；漂移已极小，速度门槛未闭合。

LS-DYNA 复现 Pure FEM 请用子目录 `PureFEM/`（仅 refined，不含粗网格）。

### 5.3 形状与逐点表

分区：`centerline_X0_C*.csv`、`centerline_arc_C*.csv`  
Pure FEM refined：`PureFEM/centerline_X0_C*_refined.csv`、`PureFEM/centerline_arc_C*_refined.csv`

固支 Fy = UNVERIFIED；Es = UNAVAILABLE。不参与 LS-DYNA 验收。


## 6. 逐点表怎么和 LS-DYNA 拟合

### 6.1 主表：`centerline_X0_*.csv`

每一行是梁轴上一个初始位置 X0，从 0 到 L，步长 L/90。

用 LS-DYNA 变形前、靠近截面中心（Y=h/2，Z=b/2）的节点，按初始 X 对齐到 X0。不要用变形后的 x 去对齐。

列说明：

| 列 | 含义 |
|---|---|
| X0_m | 变形前轴线坐标 |
| x_elastica_m | Elastica 变形后的 x |
| y_down_elastica_m | Elastica 向下位移，即相对初始轴线的 y |
| ux_elastica_m | x_elastica - X0 |
| uy_down_elastica_m | 同 y_down |
| uy_up_elastica_m | LS-DYNA 常用的 Y 向上位移，= -y_down |
| x_partitioned_m / y_down_partitioned_m | 分区模型中心线 |
| ux_partitioned_m / uy_down_partitioned_m / uy_up_partitioned_m | 分区位移 |
| dx_m / dy_down_m | 分区减去 Elastica |

分区中心线的取法：截面中心 (y,z)=(0.02,0.02) m，半径 0.006 m；中区以外用 FEM 节点，中区用颗粒；按初始 x 分箱平均后再插值到 X0。这张表在原始 x 上插值，大变形时不是严格的弧长一一对应。

### 6.2 正式形状表：`centerline_arc_*.csv`

s/L 从 0 到 1，步长 0.01。Elastica 用真实弧长。分区曲线用变形后折线弧长归一化，使 s/L=1 落在自由端。本项目报告里的 RMS 和最大偏差来自这张表。

弧长表里的 ux 是相对于 s（不是每个颗粒的原始 x0）的差值，只用于两条曲线互比。和 LS-DYNA 节点逐个拟合时，优先用 6.1 的 X0 表。

### 6.3 建议对比量

对每个工况、每个 X0：

```text
e_y = uy_up,LS-DYNA - uy_up,参考
```

参考先用 Elastica，再单独用分区列。不要把两条参考混成一个误差。

自由端单独报：

```text
e_tip = (|uy_LS-DYNA| - y_down,参考) / y_down,参考
```

C3 的分区参考是 117.288 mm，Elastica 参考是 112.503 mm。

Y 的符号必须先统一。若 LS-DYNA 自由端 uy 为负，取绝对值再和 y_down 比。

## 7. C3 自由端验收数（mm，向下为正）

| 来源 | y | 相对 Elastica |
|---|---:|---:|
| Elastica | 112.503 | — |
| Pure FEM refined | 106.601 | −5.245% |
| Partitioned FEM–DEM | 117.288 | +4.253% |

两者位移验收均 PASS。LS-DYNA 实体结果预期落在 Elastica 附近；梁单元应更靠近 Elastica。不要为了贴某一种数值解去改 EI 或载荷。
