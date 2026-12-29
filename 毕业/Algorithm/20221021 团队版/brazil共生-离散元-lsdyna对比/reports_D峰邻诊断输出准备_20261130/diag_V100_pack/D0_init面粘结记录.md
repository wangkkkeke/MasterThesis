# D0 早停结果：面粘结 init（用户控制台摘录）

**算例：** `D_diag_D0_initface_ctype11.inp`  
**机器：** Tesla V100-PCIE-32GB / ctype=11 / Build 2026-11-16  
**输出目录：** `diag_V100_pack/out-D_diag_D0_initface_ctype11/`  
**说明：** `zConsolePrint-*.dat` 环缓冲未保留 init 行；以下为用户粘贴的实时控制台（已证实摘录）。

## 关键行

```
[gpu_dem3] 初始化完成: FEM四面体 10519, DEM填充区域四面体 0, 显式颗粒 6626, 材料数 1, 颗粒总数 6626, 粘结 20759, FEM面粘结 67
[gpu_dem3] 接触参数: kn=9.6e+06 kt=3.84e+06 mu=0.577 zeta=0.3 cfl=0.2 (mat0 bonded=1)
[gpu_dem3] 子步长: dtdem=2e-07 s < 内部CFL 2.67e-07 s, 采用 dtdem
```

## 定量

| 量 | 值 | 分级 |
|---|---:|---|
| 显式颗粒 | 6626 | 已证实（与正式 D 一致） |
| DEM–DEM 粘结 | 20759 | 已证实（与 dem-bonds VTK LINES 一致；broken=0 @ step1） |
| **FEM 面粘结** | **67** | **已证实（本几何+v=2.2 init）** |
| FEM 四面体 | 10519 | 已证实 |
| kn/kt/μ/ζ | 9.6e6 / 3.84e6 / 0.577 / 0.3 | 已证实（与 INP 一致） |
| dtdem | 2e-7 s（&lt; 内部 CFL 2.67e-7） | 已证实 |

## 边界

- 67 仅为**初始化总数**，无左右分解、无峰程 broken 时程。  
- 不能据此判定界面是否先于 DEM 内键破坏。  
- D1（orf=20000，step=300000）仍待 V100 跑完。

## 同目录核对

- dem-bonds-1：LINES=20759，broken=0  
- BD 末行 step=2000，Uy≈4e-6 m，Fy≈64.2 N（早停，未入峰）
