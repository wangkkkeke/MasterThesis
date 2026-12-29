# 17 GPU 接触力缓冲区与节点映射关系

只读。源码未取到，本文件不给出映射。

## 符号里能看到的范围

`团队版-2026-11-16\gpu_User_solver.dll` 中有符号：

`k_dem3_scatter_to_multifracs(const double*, const double*, const double*, double*, double*, double*, int)`

`k_dem3_couple_surface` 的参数表里同样出现三个 `double*`。这只说明调用约定里有三块双精度缓冲和一个 `int`。它不说明长度、索引、写入对象，也不说明哪一块对应刀节点。

## 不能填写的表

| 问题 | 状态 |
|---|---|
| 每个数组的长度 | 未知 |
| 元素索引对应颗粒、面片、四面体还是节点 | 未知 |
| 写入的目标对象 | 未知 |
| 是否存在刀具表面节点的力增量 | 未知 |
| 散射前与散射后是否同一块内存 | 未知 |
| 三块缓冲与 `*MonitorNode=cutter` 的 `Fx/Fy/Fz` 如何相加 | 未知 |

不把这三块缓冲命名为 DEM 侧、FEM 侧或刀具侧。不用整块缓冲的合力代替滚刀节点力。

## 和刀面识别有关的缺口

INP 里已有 `*ELSET=cutter`、`*NSET=cutter` 和 `*FixBoundary=cutter`。这只是输入集合。GPU 表面数组 `DemGpuSurface3D` 的面片编号如何对应这些单元和节点，源码不在，无法写筛选条件。因此现在不能规定“只统计滚刀外表面”。

`k_dem3_scatter_to_multifracs` 之后到 `zMonitor-Node-cutter.csv` 之间的宿主节点力数组在 `FemDem.exe` 中。该 EXE 加壳，读不出函数名。这段映射同样未知。

## 停止点

在拿到与目标 DLL 对应的 `dem_gpu_mfs_3d.cu`，并读到这三块缓冲的分配、下标和写回之前，不设计散射诊断，也不设计节点追踪。
