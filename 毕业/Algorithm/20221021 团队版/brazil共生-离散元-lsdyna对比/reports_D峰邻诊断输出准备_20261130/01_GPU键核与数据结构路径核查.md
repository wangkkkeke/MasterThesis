# 01 GPU 键核与数据结构路径核查

**模式：** 研究 / 只读  
**基准：** `out-D_d50pack_symbiotic_v2p2_ctype11`  
**二进制：** `团队版-2026-11-16/gpu_User_solver.dll`（工作区**无**配对 `.cu` 源码）

证据分级：已证实 / 文档支持 / 推断 / 未知。

## 1. 符号层（已证实：DLL 内存在）

| 符号 / 类型 | 含义（名称层） | 分级 |
|---|---|---|
| `DemGpuBonds3D` | DEM–DEM 键容器 | 已证实（符号） |
| `k_dem3_bond` | DEM–DEM 键力/更新核 | 已证实（符号） |
| `k_dem3_bond_gather` | DEM–DEM 键收集 | 已证实（符号） |
| `DemGpuFemBonds3D` | FEM–DEM 面粘结容器 | 已证实（符号） |
| `k_dem3_fembond` | 面粘结力核 | 已证实（符号） |
| `k_dem3_fembond_break_converted` | 面粘结破坏/转化相关核 | 已证实（符号） |
| `k_dem3_couple_surface` | 颗粒–表面耦合（参数含 `DemGpuFemBonds3D` + 接触求解器） | 已证实（符号） |
| `DemGpuSurface3D` / `k_dem3_surf_*` | FEM 表面提取与配对 | 已证实（符号） |
| `%s/%s-dem-bonds-%lld.vtk` | dem-bonds 文件名模板 | 已证实（字符串） |

**禁止推断：** 上述符号**不能**推出存在独立面粘结强度/刚度 INP 参数。

## 2. 实际调用 / 导出路径（部分已证实，部分未知）

| 路径 | 状态 | 分级 |
|---|---|---|
| DEM–DEM 键 → `*-dem-bonds-<STEP>.vtk` | 正式 D 有输出；标题 `DEM3D bonds`；单元数=控制台“颗粒粘结”量级一致（本 D：20759） | 已证实 |
| DEM–DEM 键力场 | VTK 仅见 `broken` + `normal_force` | 已证实 |
| FEM–DEM 面粘结 → 独立 VTK | 本 D 与多份历史报告均**无** `*-fembond*` / 面键 VTK | 已证实（缺失） |
| 面粘结计数 → 控制台 init 行 | 他算例有 `[DEM3D] 初始化完成: … 颗粒粘结 …, FEM面粘结 N`；本 D 长跑环缓冲未保留 | 文档支持 + 本算例缺失 |
| `k_dem3_fembond*` 逐步调用顺序 / 与 `sig_t` 绑定 | 无源码 | 未知 |
| `couple_surface` 是否每步更新面键并写盘 | 无源码；盘上无面键文件 | 推断：计算可能发生，但**未导出场** |

## 3. 与 INP 输出关键词的关系（已证实）

团队版 INP 侧与“选输出物理量”相关的关键词极少，黑箱审计结论（S8 readiness）可复用：

- `*OutResultFileFrequency`：控制结果帧间隔（旁证控制 dem-particles / dem-bonds 步距）  
- `*OutContinuumStresFileFrequency` / `*OutRestoreFileFrequency` / `*MonitorNode` 等  

**已证实：** 调 `*OutResultFileFrequency` **只加密已有字段帧数，不增加新标量、不生成面粘结 VTK**。  
**未知：** 是否存在未文档化的隐藏开关写出 `FemBonds`（当前输入全集与正式 D 均未体现）。

## 4. 小结

- GPU 内 DEM–DEM 与 FEM–DEM 为**两套结构/内核**（符号已证实）。  
- 磁盘上对诊断可用的键场，当前只有 **DEM–DEM dem-bonds VTK**。  
- 面粘结破坏先后、面键坐标：**现有导出路径未闭合**；不得用 dem-bonds 代替。
