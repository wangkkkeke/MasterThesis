# HCP Stage 1 短算报告

标记：**[观测]** / **[推断]** / **[未知]**

求解器：`2026-11-02-FemDem-团队版/FemDem.exe`，Build 2026-11-02。  
输入未改：`HCP_stage1_short.inp`。材料卡、颗粒坐标、阻尼、时间步、捕获距离都没有动。

**结论：100000 步没有算完。日志里的「FEM面粘结 0」不能当作界面没有连接。** 原因是本机 CUDA 驱动与求解器不匹配，初始化在建键之前失败。

---

## 1. 执行前核对

| 项 | 结果 |
|---|---|
| bonds VTK 能否代表 FEM–DEM | **不能。** 既有 2026-11-02 的 `*-dem-bonds-*.vtk` 是 `DEM3D bonds`，单元量是 `broken` 和 `normal_force`，端点是颗粒中心。FEM–DEM 在标准输出里另计为 `FEM面粘结`，DEM–DEM 另计为 `颗粒粘结`。 |
| 输入时间步 | `*TimeStepSize` 请求 **1.20e−8 s**。同卡末尾估计临界步 **6.47e−8 s**。本轮没有改。 |
| `dx=0.001` m | 关键词说明：显式 `*ParticleElement` 的半径以颗粒行的 `r` 为准，`dx` 可忽略；`dx` 只在自适应转化时作参考直径。本输入没有 `*AdaptConvertCriterion`。未改材料卡。 |
| `v=2.2` | 落在文档区间 `(1.5, 2.5]`，对应颗粒–颗粒粘结加颗粒–FEM 面粘结（位移弹簧）。同一 Build 在可用 GPU 上会打印 `FEM面粘结` 这一栏。本机这次没有执行到有效建键。 |

输入与短算文件一致：`*step 100000`，`DampNode=0.35`，顶板速度 −0.05 m/s，`*MaterialParticle` 仍是 `3,2500,2.2,-3,0.001,5e+07,...`。

---

## 2. 运行结果

[观测] 进程在初始化阶段退出。标准输出与 `zConsolePrint` 均为：

```text
[ERROR] CUDA driver (version 0.0) is older than the CUDA runtime (version 12.8).
cudaMemGetInfo failed: CUDA driver version is insufficient for CUDA runtime version
[gpu_dem3] contact store alloc failed
```

随后 stderr 在 `gpu_mech_average_velocity_stress.cu` 报同样的 CUDA 错误。没有 `step: 1000` 一类的推进记录。

[观测] 失败前打印过：

```text
[gpu_dem3] 初始化完成: FEM四面体 13598, 显式颗粒 32289, 材料数 1, 粘结 0, FEM面粘结 0
[gpu_dem3] 接触参数: kn=1e+06 kt=5e+05 mu=0.3 zeta=0.1 cfl=1.42e-312 (mat0 bonded=0)
[gpu_dem3] 子步长: 内部 CFL 自动计算=0 s (cfl=1.42e-312, dtdem=6.47e-08)
```

[观测] 颗粒数 32289 与几何文件一致。`z-damp.dat` 写出 `DampNode=0.35`。`z-time-step.dat` 只是回显输入卡，请求步长仍是 1.20e−8 s。  
[观测] 接触参数 `kn=1e6, kt=5e5, mu=0.3, zeta=0.1` 与材料卡 `kn=kt=5e7, mu=0.4, zeta=0.8` 不一致，且 `cfl` 为非法小量。这与 CUDA 分配失败同时出现。  
[推断] `粘结 0` / `FEM面粘结 0` 是 GPU 存储没有建成时的打印，不是本构型的界面计数。

输出目录 `out-HCP_stage1_short/` 只有初始散文件：`*-dem-particles-1.vtk`、材料与接触信息、`z-damp.dat`、`z-time-step.dat`。没有 bonds VTK，没有顶板 Monitor，没有 `z-BD`，没有能量历史。

---

## 3. 计划中的检查项

| 检查 | 状态 |
|---|---|
| FEM–DEM 数量与左右分布 | **未取得有效计数** |
| DEM–DEM 完好键 / 断键 | 无 bonds VTK |
| 界面相对位移 | 无加载后的颗粒与 FEM 位移 |
| 最大颗粒速度 | 无有效时步 |
| 顶板反力–位移 | 无 Monitor |
| 能量 | 无 |
| 实际计算时间、实际时间步、压入量 | 计算未进入时间推进；压入量为 0 |

---

## 4. 判断

不进入「界面连接为零 → 改胞内平移」这条分支。零是失败初始化的打印。也不进入下一阶段加载。

要重跑的条件是：在驱动满足 CUDA 12.8 的机器上，用**同一份** `HCP_stage1_short.inp` 再启动。历史 `phaseopt` 控制台显示当时机器是 Tesla V100，与本次 12 核、驱动版本 0.0 不是同一环境。

重跑后只认同时满足下面两条的界面数：

1. 日志没有 CUDA 错误；
2. 打印的 `kn/kt/mu/zeta` 与材料卡一致，且出现正常的 `step` 推进。

那时再把 `FEM面粘结` 与 bonds VTK 的 `broken` 分开记录。

---

## 5. 补充：计算类型改为 1 之后的本机初始化

按后续要求，只把 `*CalulationType` 从 11 改为 **1**。材料、颗粒、阻尼、时间步未改。失败的 GPU 输出目录改名为 `out-HCP_stage1_short_gpu_fail`。

[观测] 本机再次启动后控制台为 `ctype: 1`，没有 CUDA 错误。初始化行：

```text
[DEM3D] 初始化完成: FEM四面体 13598, 显式颗粒 32289, 颗粒粘结 182560, FEM面粘结 0
[DEM3D] 接触参数: kn=5e+07 kt=5e+07 mu=0.4 zeta=0.8 cfl=0.2 (mat0 bonded=1)
```

[观测] 接触参数与材料卡一致。因此这次的 **FEM面粘结 0** 是有效计数，不再是 CUDA 失败时的空打印。  
[观测] `*-dem-bonds-1.vtk` 有 182560 条键，`broken=0`，端点全部落在颗粒中心上。这是 DEM–DEM 键，与「颗粒粘结 182560」一致，里面没有 FEM–DEM 连接。  
[观测] Monitor 的 `t/step = 1.20e-8 s`，实际时间步等于输入请求值。顶板速度 −0.05 m/s。读到约 step 2400 时 `|Uy|≈0.0014 mm`，`Fy` 仍是 10⁻²⁹ N 量级。这个压入量还没有形成压板接触，不能单独解释为传力失败。

已停止继续加载。原因是界面连接为零，而不是计算类型或 CUDA。

下一步只改胞内平移，不改半径和材料。在已选的 c 轴沿 Y、绕 c 轴 0°、`fy=1/3`、`fz=0` 上，沿 x 的分数平移：

| fx | 最小表面间隙 | 间隙 ≤0.25 mm 的颗粒 | 内部 CN=12 | 重叠 | 左/右 |
|---:|---:|---:|---:|---:|---|
| 0.667（当前） | 0.318 mm | 0 | 是 | 0 | 对称 |
| **0.462** | **0.025 mm** | **1653** | 是 | 0 | 1653/1653 |
| 0.385 | 0.038 mm | 1653 | 是 | 0 | 1653/1653 |
| 0.923 | 0.063 mm | 1653 | 是 | 0 | 1653/1653 |

优先改用 `fx=0.462`。0.25 mm 仍只是历史经验尺度，改完后还要用同一次 `ctype=1` 初始化里的 `FEM面粘结` 计数验收。
