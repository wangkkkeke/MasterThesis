# Pure FEM：LS-DYNA 复现与逐点对比

本目录只服务 **Pure FEM refined** 与 Elastica / LS-DYNA 的对比。  
分区 FEM–DEM 见上一级 `LS-DYNA复现与逐点对比.md`。悬臂梁本机结果已冻结，不要改参数去贴曲线。

正式精度门槛（与分区相同）：

```text
|e_tip| = (|Uy| - yL_Ela) / yL_Ela * 100%
|e_tip| <= 10%  =>  PASS
```

---

## 0. 本目录文件

| 文件 | 用途 |
|---|---|
| `tip_summary_PureFEM.csv` | C1–C3 末端位移总表 |
| `elastica_C*.csv` | 解析解中心线 `x_m,y_down_m` |
| `centerline_X0_C*_refined.csv` | **推荐**：按变形前 X0 对齐 |
| `centerline_arc_C*_refined.csv` | 按 s/L 对齐（形状误差正式表） |
| `shape_C*_refined.csv` | 原始中心线采样 |
| `shape_error_C*_refined.csv` | 弧长误差明细 |
| `SOURCE_INP.txt` | 本机对应 inp 文件名 |

ParaView：解析 `elastica_C3.csv` 的 `x_m,y_down_m`；数值 `shape_C3_refined.csv` 的 `x_num_m,y_num_down_m`。

---

## 1. 单位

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
| A | 1600 mm^2 |

| 工况 | py | P |
|---|---:|---:|
| C1 | −0.014853 MPa | −23.77 N |
| C2 | −0.045501 MPa | −72.80 N |
| C3 | −0.079210 MPa | −126.74 N |

### 备选：m–kg–s–N–Pa

L=0.45，b=h=0.04，E=1.5e8，rho=2300，A=1.6e-3，EI=32。  
C1/C2/C3：py = −14853 / −45501 / −79210 Pa。

---

## 2. 几何、边界、载荷（LS-DYNA 建模）

- 直梁，X 从 0 到 L；截面 Y=0..h，Z=0..b；中心线 Y=h/2，Z=b/2
- X=0 端面：三向平动固定
- X=L 端面：全局 **−Y 面力**（不是法向压力）
- 合力过形心；无重力；三档分算；比最终平衡形状，不对比显式时间历程

建议两套 LS-DYNA 模型：

1. 实体单元（最接近本项目 Pure FEM refined）
2. 梁单元、EI=32 N·m²（最接近 Elastica）

仓库无独立 `cantilever.geo`。本机 refined 网格：lc=0.006 m，4056 节点，16530 四面体。LS-DYNA 可按尺寸自建，用变形前坐标与下表对齐，不必强求节点号一致。

---

## 3. Elastica

y 向下为正：

```text
EI * theta'' = -P * cos(theta)
theta(0)=0,  theta'(L)=0
x=∫cosθ ds,  y_down=∫sinθ ds
uy_up = -y_down
```

| 工况 | P (N) | y_down (mm) | theta_L (deg) | xL (m) |
|---|---:|---:|---:|---:|
| C1 | 23.77 | 22.505 | 4.300 | 0.44932 |
| C2 | 72.80 | 67.499 | 12.951 | 0.44388 |
| C3 | 126.74 | 112.503 | 21.768 | 0.43275 |

---

## 4. 本机 Pure FEM refined 冻结结果

### 4.1 末端位移（官方 tip = tip 监测最后 10 点平均）

| 工况 | Elastica | refined | 误差 | 位移 | drift | velocity |
|---|---:|---:|---:|---|---|---|
| C1 | 22.505 | 21.081 | −6.325% | PASS | PASS | FAIL |
| C2 | 67.499 | 63.775 | −5.517% | PASS | PASS | FAIL |
| C3 | 112.503 | 106.601 | −5.245% | PASS | PASS | FAIL |

```text
Pure FEM refined 位移 = 3/3 PASS
Pure FEM refined drift = 3/3 PASS
Pure FEM refined velocity = 3/3 FAIL
```

**不要写：Pure FEM refined 已完全准静态。**

统一措辞：位移已稳定；细网格显式临界步长更小，当前约 0.67 s 计算窗内 |Vy| 未降至 1e-3 m/s；位移精度验证通过，严格速度准静态未闭合。

与分区对照（同门槛）：Partitioned C1/C2/C3 = +5.725% / +5.587% / +4.253%，位移与准静态均 PASS。

### 4.2 形状（归一化弧长）

| 工况 | RMS dy | max \|dy\| |
|---|---:|---:|
| C1 | 0.835 mm | 1.706 mm |
| C2 | 2.508 mm | 5.102 mm |
| C3 | 3.436 mm | 6.964 mm |

Reaction=UNVERIFIED；Energy=UNAVAILABLE。

---

## 5. 与 LS-DYNA 逐点拟合

### 主表：`centerline_X0_*_refined.csv`

按变形前 X0 对齐。列：

- `X0_m`
- Elastica：`x_elastica_m`，`y_down_elastica_m`，`uy_up_elastica_m`
- FE：`x_fe_refined_m`，`y_down_fe_refined_m`，`uy_up_fe_refined_m`
- 差：`dx_m`，`dy_down_m`

### 形状正式表：`centerline_arc_*_refined.csv`

按 s/L=0..1 对齐。报告 RMS/Max 用此表逻辑。

自由端：

```text
e_tip = (|uy_LS-DYNA| - y_down,ref) / y_down,ref
```

C3 参考：Elastica 112.503 mm；refined FE 106.601 mm。先统一 Y 符号。

---

## 6. C3 速查（mm，向下）

| 来源 | y | 相对 Elastica |
|---|---:|---:|
| Elastica | 112.503 | — |
| Pure FEM refined | 106.601 | −5.245% PASS |

LS-DYNA 实体预期靠近 Elastica（可有剪切/泊松偏差）；梁单元应更近 Elastica。不要为贴本机 FE 而改 EI 或载荷。
