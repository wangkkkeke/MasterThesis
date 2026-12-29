# 04 INP 参数说明 — Cornejo G2 v01

- **工作目录：** `Algorithm/.../Cornejo_skew_G2/v01_baseline/`  
- **版本：** v01_baseline（保留；后续改动升 v02）  
- **状态：** 探索性建模；**非**论文正式算例冻结

## 1. 文件清单

| 文件 | 用途 |
|---|---|
| `cornejo_skew_v01.geo` | 几何源（归档；实际网格以 Python OCC 为准） |
| `build_cornejo_g2.py` | 几何/网格/Stage1/INP 生成 |
| `cornejo_skew_v01.msh` | Gmsh msh2 |
| `partition_meta_v01.json` | 分区 bbox / 界面 / 缺口端点 |
| `cornejo_stage2_elastic_skeleton.inp` | Stage2 关键词骨架 |
| `cornejo_stage3_fracture_skeleton.inp` | Stage3 关键词骨架 |
| `Cornejo_skew_v01_stage2_elastic.inp` | Stage2 完整 INP |
| `Cornejo_skew_v01_stage3_fracture.inp` | Stage3 完整 INP |

## 2. 几何与分区

| 参数 | 值 | 标签 |
|---|---|---|
| \(L_{\mathrm{model}}\) | 0.240 m | 【图读】Fig.21；≠已确认实物总长 |
| \(H,B,a,w,\gamma\) | 0.060 / 0.010 / 0.020 / 0.002 / 45° | 【原文/图读】 |
| 手性 | H+：\(x_c(z)=-z\) | 【工程假设】G1 |
| DEM 半宽 | 0.030 m（总宽 60 mm） | 【工程假设】有缓冲基准包络；**未**冻为论文参数 |
| 界面 | \(x=\pm0.030\) m | 避开预期主裂纹面外侧 |
| 垫块 | 半宽 3 mm，高 6 mm，全厚，独立 C3D4 | 【工程假设】扁平垫；辊 R 未知 |
| 对称 | **无** \(z=0\) 的 \(u_z=0\) | 禁止抑制 Mode III |

三量区分：中心线投影 **0.010** ≠ 开口 **0.002** ≠ 俯视外包络 **0.012**【图读】。

## 3. 边界与接触

| 部件 | FixBoundary | 说明 |
|---|---|---|
| support_L | \(u_x=u_y=u_z=0\) | 定位端 |
| support_R | \(u_y=u_z=0\)（\(u_x\) 自由） | 允许纵向滑动 |
| load_head | \(u_x=u_z=0\)，\(v_y=-0.005\) m/s | 位移/速度控制【数值假设】 |
| 试件 | **无**完整支承线锁 \(u_z\) | 接触由垫块承担 |

## 4. 求解控制（摘要）

| 项 | Stage2 | Stage3 |
|---|---|---|
| 本构 | 全 FEM 线弹性 | FEM 翼弹性 + DEM excavate |
| `*step` | 80000 | 200000 |
| 输出 | VTK / Monitor / zmhis | 同左 + DEM 粒子 |
| 阻尼 | 0.7 | 0.5 |
| 接触 | FullContact + alg 24 | FullContact；DectionContactForce=2 |

## 5. 禁止声明

- 不把本 INP 标为 Cornejo 正式验证 PASS。  
- 不把 \(\rho\)、垫块尺寸、加载速率、DEM 宽度写成原文参数。  
- 不把 \(G_f\) 填入无语义字段。  
- 不修改求解器源码 / DLL。
