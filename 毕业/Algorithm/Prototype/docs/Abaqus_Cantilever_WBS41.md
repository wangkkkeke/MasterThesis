# Abaqus Reference Setup — Cantilever (WBS-4.1)

用于生成图4-2 右侧参考模型，以及梁端位移 CSV（与 Prototype `cantilever_wbs41.csv` 对照）。

## 1. 几何与网格

- 实体：长方体 L×W×H = 1.0 × 0.01 × 0.01 m  
- 单元：C3D4（4 节点线性四面体）或先切分六面体再转四面体  
- 目标：单元数约 **237**（与 Prototype 240 同量级；对比时记录实际 Ne）  
- 建议：沿长度约 12 段，截面 **2×2**（与 Prototype `nx=12,ny=2,nz=2` 一致）

## 2. 材料

- Density = 2000  
- Elastic: E = 6.0e10, nu = 0.20  

## 3. 分析步

- Dynamic, Explicit  
- time period = 0.002（或与 Prototype 一致）  
- 固定时间增量：建议 max = 1e-7（与 Prototype Δt 一致）

## 4. 边界与载荷

- 面 x=0：ENCASTRE  
- 自由端（x=L）节点集 `TIP`：集中力总和 Fz = -80 N  
- 幅值：*Amplitude, name=RAMP，0→1 对应 0→tramp=0.001 s，之后保持 1  

## 5. 输出

历史输出（TIP 集合平均或代表节点）：

- U1, U2, U3  
- V1, V2, V3  

导出 CSV 列建议与 Prototype 对齐：

```text
time, tip_Ux, tip_Uy, tip_Uz, tip_Vx, tip_Vy, tip_Vz
```

保存为：`Prototype/output/abaqus_cantilever_tip.csv`（本地跑完后放入，供 WBS-4.2 绘图）。

## 6. 图4-2

- 左：Prototype `cantilever_wbs41_final.vtk`（ParaView）  
- 右：Abaqus Viewer 同视角网格/变形图  
- 合成一张「图4-2：悬臂梁三维有限元模型图」
