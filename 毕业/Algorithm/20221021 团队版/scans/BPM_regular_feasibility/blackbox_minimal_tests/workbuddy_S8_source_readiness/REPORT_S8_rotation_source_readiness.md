# S8 转动机制证据补齐：源码与诊断构建就绪度核查（只读）

**报告编号**：REPORT_S8_rotation_source_readiness
**日期**：2026-11-12
**工作目录**：`D:/WK/毕业/Algorithm/20221021 团队版/scans/BPM_regular_feasibility/blackbox_minimal_tests`
**输出目录**：`workbuddy_S8_source_readiness/`（本轮新建，独立）
**任务性质**：P0 源码/构建产物定位 → P1 静态定位（条件执行）→ P2 诊断能力确认 → P3 报告
**边界**：全程只读。未修改任何 INP / VTK / 源码 / DLL / 配置；未启动 `FemDem.exe`；未运行任何算例；未改 `ifix`、`mu`、`zeta`、`kn`、`kt` 或任何材料参数；未创建 S9；未覆盖 `workbuddy_S8_analysis/`（14 项）与 `workbuddy_S8_rotation_audit/`（7 项）。

---

## 0. 一句话结论

**当前 S8 运行的 `User_solver.dll` 对应的源码树 `D:\MultiFracS-cursor\fem_dem_only\` 在本机不存在，且全盘 123 个 PDB 中没有与之配对的调试符号文件。因此本轮无法确认 DEM 颗粒转动自由度是否实际参与动力学积分，也无法从源码确认 S8 重建切向合力的物理来源。** 但本机确实存在**其它版本/其它项目**的可读 C/CUDA 源码（含一套独立 FEM–DEM 原型，它明确实现了 `I=0.4mR²`、角速度积分与转动耦合切向弹簧），这些只能作为旁证，不能写成当前程序实际定义。要在物理参数不变的前提下新增角速度/转矩/键切向力输出，**必须拿到 `fem_dem_only` 源码并重编译 DLL**；仅改 INP 配置无法增加输出字段。

---

## 1. [观测] 已找到的文件、路径和证据

### 1.1 当前运行二进制的身份指纹（P0-1）

运行目录：`D:/WK/毕业/Algorithm/20221021 团队版/2026-11-02-FemDem-团队版/`，共 21 个 `.dll`/`.exe`。

| 项 | 值 | 来源 |
|---|---|---|
| `User_solver.dll` 大小 | 121,344 B | PE 解析 |
| SHA256（前 16） | `942b6364dc6f9825` | `source_readiness_inventory.json` |
| PE `TimeDateStamp` | 2026-11-01T20:06:29Z | COFF 头 |
| 文件 mtime | 2026-11-02 04:06:28（本地） | 文件系统 |
| CodeView GUID / Age | `DBAA9618-4BDB-43DD-8335-21BF91EF3F84` / **16** | PE Debug Directory RSDS |
| PDB 路径 | `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\User_solver.pdb` | 同上 |
| 导出函数（5 个） | `dem_cpu_checkpoint_read`、`dem_cpu_checkpoint_write`、`dem_cpu_mxdb_snapshot_get`、`user_solver`、`user_to_multifracs` | PE Export Table |
| 硬编码 VTK 写场（12 条） | `SCALARS radius/mass/speed/mat/kn/kt/friction double|int`、`SCALARS broken int`、`SCALARS normal_force double`、`VECTORS velocity/displacement double`、`LOOKUP_TABLE default` | DLL 字符串 |
| 材料日志格式串 | `: kn=%.3g kt=%.3g mu=%.3g zeta=%.3g cfl=%.3g (mat0 bonded=%d)` | DLL 字符串 |

**同一构建树证据**：该目录 21 个二进制中，除 5 个系统运行库（`msvcp140.dll`、`vcruntime140.dll`、`vcruntime140_1.dll`、`cudart64_12.dll`、`libomp140.x86_64.dll`）外，其余 **16 个** 的 CodeView PDB 路径全部指向 `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\<同名>.pdb`（含 `FemDem.exe`、`gpu_User_solver.dll`、`Mech.dll` 等）。这是一个**高度一致的构建树标识**，不是单个文件的偶然路径。

### 1.2 PDB 路径追踪结果（P0-3，决定性）

| 检查 | 结果 |
|---|---|
| `D:\MultiFracS-cursor\` 是否存在 | **不存在** |
| `D:\MultiFracS-cursor\fem_dem_only\` | **不存在** |
| `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\User_solver.pdb` | **不存在** |
| 全盘（D:/ 深度 8，C:/Users 深度 8）名为 `*fem_dem_only*` / `*MultiFracS-cursor*` / `*dem3*` 的**目录** | **0 个** |
| `C:/MultiFracS-cursor`、`C:/Users/multifracs/MultiFracS-cursor`、`D:/fem_dem_only`、`D:/MultiFracS` | 均不存在 |
| `D:/CursorData/*.txt` 路径记录 | 只有 `D:\gpucontact`、`D:\接触检测和接触力计算`、`D:\典型案例`、`D:\WK算例`；**无 cursor 源码路径** |
| 全盘 PDB **实体文件** | 123 个 |
| 其中 GUID 字节级匹配当前 DLL `DBAA9618-...` 的 | **0 个** |

结论：**当前 DLL 无配对 PDB**，既不能做符号级调试，也不能从 PDB 反查源文件路径/行号。123 个 PDB 全部属于旧 MultiFracS VS 模板工程（`vc143.pdb`、`VBoundary.pdb`…）或论文区 InterfaceBond 工程（`User_solver.pdb`，GUID `6E1B5F4D-...`）。

### 1.3 全盘源码/构建产物盘点（P0-1/2）

扫描范围：`D:/` 深度 8（跳过系统目录），访问 **512,652** 个文件、**未截断**；`C:/Users/multifracs` 另做 PDB 检索。

| 类别 | 数量 | 归属 |
|---|---:|---|
| `.c/.h/.cpp/.hpp/.cu/.cuh/.cc` 源码文件 | **723** | 见下 |
| 含 `fem_dem`/`dem3` 字样的**路径** | 1 | 仅 `Algorithm/Prototype/driver/driver_rn011_phase_d3_fem_dem_interface.c`（另一项目） |
| 构建产物（pdb/sln/vcxproj/ilk/exp/idb/obj/tlog） | 528 | 343 `.tlog`、112 `.pdb`、44 `.exp`、27 `.obj`、19 `.ilk`、9 `.vcxproj`、9 `.sln`、6 `.idb` —— **全部**属 `D:/MultiFracS-User Developement*/dll_generate_template*/x64/{Debug,Release}` 旧 VS 模板工程 |
| CMakeLists.txt | 3 | **全部**在 `D:/MxdbReaderCore/`（无关项目） |
| 构建日志 | 48 | 全部为 `*.Build.CppClean.log`（旧模板） |
| git 仓库 | 2 | `D:/MxdbReaderCore/.git`；`D:/WK/.git`（仅 **5** 次提交，最后 2026-07-30 "Freeze Prototype v1 Interaction Architecture baseline and backup sources"） |
| zip 归档 | 36 | **全部**为算例结果收集包：`n_code=0`、`n_pdb=0`、无构建产物 |
| 其它归档 | 1 | `D:/离散元软件myDEM代码和教学视频(1).rar`，RAR5，99,609,540 B |

`D:/WK/.git` 的 tracked 文件中含 `Prototype/**.c` 与 `MasterThesis/02_MultiFracS/User_solver/**.c`，**不含** `fem_dem_only`、`dem3` 或 `User_solver.dll` 对应源码。

### 1.4 候选源码版本清单（P0-4）

| # | 路径 | 源码数 | 时间范围 | 构建体系 | 与当前 DLL 特征串命中 | 判定 |
|---|---|---:|---|---|---:|---|
| A | `D:/MultiFracS-User Developement/` | 62 | 2025-09-04 | VS 模板 `Cjoint*/Ce*` | **0** | 旧 MultiFracS 用户 DLL 模板，不同项目 |
| B | `D:/MultiFracS-User Developement-cpu/` | 47 | 2023-12-19 ~ 2026-11-12 | VS 模板 | **0** | 同上 |
| C | `D:/User_solver/` | 8 | 2025-12-18 | VS 模板 | **0** | `User_postprocess.c:91` 只有注释掉的 `SCALARS p` |
| D | `D:/gpucontact/` | 9 (`.cu`) | 2025-09-02 | GPU 接触实验 | **0** | 无 DEM3D / VTK 写场 |
| E | `D:/code/`、`C:/Users/multifracs/source/repos` | 0 | — | — | 0 | 空 |
| F | `D:/WK/毕业/MasterThesis/02_MultiFracS/User_solver/` | 26 | 2025-12-18 ~ 2026-08-14 | **VS 工程**（`.sln` + `.vcxproj` + 配对 PDB + DLL） | **0** | **InterfaceBond 项目**：GUID `6E1B5F4D-...`，PDB 指向自身目录，VTK 字段为 `point_role/radius float/sphere_marker/sphere_radius_vis/node_force/sphere_force` —— 与当前 DLL 12 字段完全不同 |
| G | `D:/WK/毕业/MasterThesis/02_MultiFracS/Source/` | 多个快照 | 2025-11-13 / 2025-12-14 / 2026-05-08 / 科研专业版 2026-6-15 / `-cpu` | `MultiFracS.exe` 体系 | 0 | 旧发布版；`版本说明.md` 明确"当前开发使用 2026-05-08"，与 `FemDem.exe` 体系不同 |
| H | `D:/WK/毕业/Algorithm/Prototype/` | **411** | 2026-07-20 ~ 2026-10-09 | **gcc + Makefile**（`CC=gcc`, `-std=c99 -O0 -g`） | 5（均为通用 `VECTORS velocity double` / `SCALARS Broken int 1`，非当前 DLL 独有串） | **独立 FEM–DEM 原型**，见 §1.5 |

补充说明：上一轮报告标为 [未知] 的 `inp数据格式文件5.8.md` **本轮已找到**，位于 `D:/WK/毕业/MasterThesis/02_MultiFracS/inp数据格式文件5.8.md`（51,232 B，mtime 2026-02-04，作者严成增，2025-01-01 版）。它是 **MultiFracS 5.8 通用输入手册**，不是 `fem_dem_only` 专用文档。

### 1.5 独立原型 Prototype 的可读源码（重要旁证，但非当前 DLL）

`D:/WK/毕业/Algorithm/Prototype/` 是一套完整的 C 语言 FEM–DEM 显式动力学原型（`Makefile` 编译出 `proto_*.exe`，与 `FemDem.exe` 无关）。它**明确实现了**与 S8 黑箱反推定性一致的转动耦合模型：

| P1 逻辑 | 文件 : 行 : 函数 | 实际代码/注释 |
|---|---|---|
| 角速度更新 | `dem/dem_solver.c:11` `dem_step()`，`:45–52` | `sphere_wx[s] += (sphere_tx[s]/I)*proto_dt`；注释 `:9` "PARALLEL_MIN: also integrate omega when sphere_inertia > 0" |
| 转动惯量 | `driver/driver_bond_pb_bend_calib.c:473`（另 10+ 处 driver 同式） | `sphere_inertia[i] = 0.4 * mass * R_SPH * R_SPH`（即 `I=(2/5)mR²`），由 **driver 显式赋值**，非求解器自动推导 |
| 切向力 / 转动耦合 | `bond/bond_force_parallel.c:25` `bond_compute_force_parallel()` | `:10–13` 本构注释 `Fs = -pb_ks*A*us (us includes omega x r at contact)`；`:103–108` 用 `cross(w, r)` 构造接触点相对速度；`:115–127` `Fs_* = -pb_ks*A*bond_us*` |
| 力矩与角加速度 | 同上 `:155–167`（弯矩 `Mb`、扭矩 `Mt`）、`:181–198`（`r×F` 写回 `sphere_tx/ty/tz`） | 再回到 `dem_solver.c:48–50` 积分 `ω` |
| `ifix` 分支 | **不存在** | 该原型用 `sphere_motion_mode[s] != MOTION_FREE`（`dem_solver.c:19`），无 `ifix` 概念 |
| 断裂判据 | `bond/bond_break.c:27` `bond_check_break()` | `:13–14` "Fn = kn*stretch; if ACTIVE and Fn > Ft and stretch > 0 => BROKEN" |
| VTK 写场生成 | `vtk/vtk_write_detail.c:1115` `vtk_write_bonds()`；`:1173` `SCALARS bond_fn`、`:1178` `SCALARS bond_fs` | **输出键切向力标量 `bond_fs`**；字段全集 60+ 个，与当前 DLL 的 12 个字段不重合 |

> **严格限定**：以上路径/函数名/行号是 **Prototype 这一独立程序的源码直接证据**。它 ≠ 当前运行的 `FemDem.exe` / `User_solver.dll`。当前 DLL 的源码不可得，故 **P1 对"当前 DLL"的七类静态定位无法完成**；本报告不把 Prototype 的任何公式写成当前程序的实际定义，也不依据 DLL 符号字符串推断执行流程（见 §2.3）。

### 1.6 GPU 侧符号（仅作存在性记录，不推断执行流程）

`gpu_User_solver.dll`（2,677,760 B，GUID `B0F13CA3-3CD9-44B5-B37C-66D40FA8D41F` / Age=38）含 **17 个** `k_dem3_*` CUDA kernel 符号，例如 `k_dem3_integrate(DemGpuParticles3D, double)`、`k_dem3_bond(DemGpuParticles3D, DemGpuBonds3D, double)`、`k_dem3_forces_pp(...)`、`k_dem3_clear_force`、`k_dem3_stats`。

对该 DLL 逐关键字精确检索：`angular` / `omega` / `rotat` / `inertia` / `torque` / `spin` / `rolling` / `gyro` / `shear` / `tangent` / `ifix` / `tau_s` / `sig_t` 命中数**全部为 0**。上一轮已确认 `ROLL` 字样是 `.text` 段机器码字节，非滚动自由度证据。

---

## 2. [推断] 对源码可用性及诊断能力的判断

### 2.1 当前 DLL 与候选源码的版本对应可信度

| 对应关系 | 可信度 | 依据 |
|---|---|---|
| 当前 DLL ↔ `D:\MultiFracS-cursor\fem_dem_only\` 构建树 | **身份标识：高**；**内容：不可验证（源码实体不可得）** | 16 个同目录二进制共用该 PDB 路径；GUID/Age 序列连续（见下）；但源码与 PDB 实体均不存在 |
| 当前 DLL ↔ 历史 6 套 FemDem 版本 DLL | **同一构建树的连续迭代：高** | `User_solver.dll` GUID 演进：`F2F1081E`(09-10, Age22) → `F2F1081E`(09-18, Age35) → `CCBFF9EE`(10-02, Age39) → **`DBAA9618`**(10-13 Age6 → 10-22 Age12 → 10-30 Age13 → **11-02 Age16**)。当前与 10-13/10-22/10-30 同 GUID、Age 递增，属同 PDB 系列增量链接；且 **7 套版本的 12 条 VTK 写场格式串逐字完全一致** |
| 当前 DLL ↔ A–G（旧 MultiFracS / InterfaceBond 源码） | **否定（可信度高）** | 特征串命中 0；PDB 路径/GUID 不同；VTK 字段集不同；构建体系不同（VS 模板 / `MultiFracS.exe` vs MSVC+CMake `fem_dem_only`）；时间早 2–14 个月 |
| 当前 DLL ↔ H（Prototype） | **否定（可信度高）** | gcc/Makefile vs MSVC+CMake；产物 `proto_*.exe` vs `FemDem.exe`；VTK 字段集 60+ vs 12；5 处命中均为通用 `VECTORS velocity double` 等，非独有串。**但物理概念同源**：Prototype 明确实现了 S8 反推的"自由转动实心球 + 接触点 `ω×r` 切向弹簧" |

> 因此：`I=(2/5)mR²`、`5/7`、`3/7`、`9/49`、`7k/m` 等在本报告中仍属 **[推断]**；Prototype 源码证明"该模型在团队另一套程序中被实现过"，**不构成**当前 DLL 实现该模型的证据。

### 2.2 能否在物理参数不变的情况下增加诊断输出

**结论：可以（作为工程改造），但必须先拿到 `fem_dem_only` 源码并重编译 DLL；仅改 INP 配置无法做到。**

支持证据：

1. **写场硬编码**：当前 `User_solver.dll` 内 12 条 VTK 格式串为 `fprintf` 常量文本；7 套历史版本逐字一致，说明字段集是编译期固定的，不是运行期配置。
2. **INP 输出关键字全集**（全团队版所有 `.inp`，去重）仅 6 个：`*MonitorNode`、`*MonitorContactForce`、`*OutContinuumStresFileFrequency`、`*OutPostFormat`、`*OutRestoreFileFrequency`、`*OutResultFileFrequency`。另有 `*DectionContactForce`（接触计算开关，0/1/2）、`*SForceBoundary`（边界载荷）、`*OutChartType`（仅 1=Tecplot / 2=ParaView）、`*OutNodeInfoData`（节点信息文件间隔）——**均非"选择输出物理量"的字段开关**。
3. `*MonitorContactForce=plate_top`（`brazil_vstrip_ledge_fn.inp:29396`）绑定 **FEM 单元集**，且全盘 **0 个** `zMonitor-contact-force*` 产物；手册 5.8 的 `*MonitorNode/MonitorElem/MonitorJoint` 输出 FEM 节点/单元的合力与功，**未定义** DEM 颗粒角速度、转矩或键切向力。
4. **"只增加输出、不改物理"的可行性旁证确实存在**：论文区 InterfaceBond 工程的 `User_postprocess.c:52–98` 有 VTK 写场模板、`ibond_provider.c:262` 写 `bond_force_log.txt`，其编译产物 DLL 含 `VECTORS node_force`、`VECTORS sphere_force`；Prototype 的 `vtk_write_detail.c:1178` 输出 `SCALARS bond_fs`。说明"在 DLL 里追加写场/日志而不改本构"是团队已实践过的路径。
5. **构建环境部分具备**：`D:/Program Files/Microsoft Visual Studio/2022/Professional/.../cmake.exe` 存在（13,132,376 B，2025-09-02）；但全盘 3 个 `CMakeLists.txt` **全部**在 `D:/MxdbReaderCore`，**无** `fem_dem_only` 的 CMake 工程；`C:/Program Files/NVIDIA GPU Computing Toolkit` 默认路径未检出（GPU 侧重编译链 [未知]）。

**边界澄清**：任务要求的"物理参数不变"指 `ifix`/`mu`/`zeta`/`kn`/`kt`/`sig_t`/`tau_s` 等 INP 值不变 —— 这一点可以做到；但"不修改 DLL"做不到。二者不可混同。另需注意：新增写场会改变 I/O 与内存布局，重编译后应以 S3/S8 原算例做回归一致性校验，才能声称"物理计算不变"。

### 2.3 P2 诊断 DLL / 调试版本排查结论

| 检查项 | 结果 |
|---|---|
| 其它已编译 `User_solver.dll` | **9 个不同构建**（7 套 FemDem 版本 + 论文区 Release + 备份 dll） |
| 其中含角速度/转矩/键切向力诊断字段 | **0 个**。7 套 FemDem 版本 VTK 写场完全一致（12 条），`diag_strings` 为空 |
| Debug 构建 | 全盘 Debug 目录下的 DLL 均为旧 MultiFracS 模板（`VBoundary.dll`、`FGM.dll`、`Ce2D.dll`）；**无 `fem_dem_only` 的 Debug 版** |
| 能输出"逐粒子力分量"的已编译产物 | 论文区 InterfaceBond DLL 有 `VECTORS node_force` / `sphere_force` + `bond_force_log.txt`，但属**另一项目/另一 GUID**，且无角速度/转矩 |
| 能输出"键切向力"的产物 | Prototype 的 `proto_*.exe` 输出 `SCALARS bond_fs`，但**不是 FemDem 求解器**，不能加载 S8 的 INP |
| 是否必须改 DLL 并重编译 | **是**。依据 §2.2 的 1–3 条；且当前 DLL 连配对 PDB 都没有，无法符号级旁路 |

---

## 3. [未知] 仍无法确认的机制

1. **当前 DLL 是否实际积分 DEM 颗粒转动方程**（`ω` 状态数组是否存在、是否被 `k_dem3_integrate` 更新）—— 源码与 PDB 均不可得；GPU kernel 符号名不提供内部实现信息，按任务要求**不据符号串推断执行流程**。
2. **转动惯量是否由 `m`、`r` 自动计算，是否取 `I=(2/5)mR²`** —— 输入无 `I` 列；文档只对 2D RBD 说自动算 `Iz`；Prototype 是 driver 显式赋 `0.4*m*R²`，不能外推。
3. **`ifix=0/1/2` 的实际分支** —— 文档（`FemDem_关键词输入格式.md` §3.1，`*ParticleElement` 第 9 列）给出 `0 自由 / 1 固定平动+转动 / 2 规定速度且转动锁死`，但**实现源码不可得**，无法确认分支条件与是否另设转动约束标志。
4. **S8 重建切向合力（峰值 1.93900×10⁻² N）的物理来源** —— 键剪切力 / DEM–DEM 接触切向力 / 弯曲约束反力 / 键内阻尼 / 转动动能汇，仍不可区分。
5. **`tau_s` 的使用位置与剪切失效条件**、`sig_t`/`tau_s` 混合判据、`k_dem3_bond` 内部计算 —— 均需源码。
6. **`kn`/`kt` 在显式颗粒上的实际定义**（文档 `πr/2` 适用于"转化颗粒按父单元映射"，量纲 Pa×m；与 `kt[N/m]×πr/2[m]` 数值巧合无关）。
7. **`D:/离散元软件myDEM代码和教学视频(1).rar`（RAR5, 96 MB）内容** —— 本机无 `7z`/`unrar`/`bsdtar`，RAR5 文件名区经压缩，字节串扫描得到的仅是压缩数据噪声，**不得据此断言"无源码"**。需外部工具或人工确认。
8. **`fem_dem_only` 源码树是否存于另一台机器 / 云端 / 外部备份 / 未挂载盘** —— 本机全盘检索已排除，但外部来源无法排除。
9. **CUDA Toolkit / nvcc 与 `cudart64_12` 匹配的构建链是否可用** —— 默认路径未检出，可能在自定义位置；GPU 侧重编译可行性未验证。
10. **断裂耗散机制、切向阻尼、滚动阻力** —— 无源码、无输出字段，维持上一轮 [未知]。

---

## 4. 与既有报告的差异 / 本轮新增事实

| 项 | 上一轮结论 | 本轮更新 |
|---|---|---|
| "全项目无 `.c/.h/.cpp/.cu` 源码" | 在 `blackbox_minimal_tests` + 团队版目录内成立 | **放宽到 D:/ 全盘后不成立**：共 **723** 个源码文件，分属 7 个候选源码根；但**无一**与当前 DLL 对应 |
| "PDB 指向的源码树本机不存在" | 成立 | 仍成立，且补充：16 个二进制共用该 PDB 根；**123 个 PDB 实体中 0 个 GUID 匹配** |
| "`inp数据格式文件5.8.md` 不可得" | [未知] | **已找到**：`MasterThesis/02_MultiFracS/`；但为通用 5.8 手册，不含 DEM 颗粒角速度/转矩输出开关 |
| "源码不可得" | 结论 | **结论不变，但证据强度提升**：从"本工作区没找到"升级为"全盘 + git + 36 zip + PE 指纹 + PDB 配对 + 特征串交叉检索"的系统性负结果 |
| 诊断输出能力 | "须改 DLL 重编译" | **补充可行性旁证**：InterfaceBond 工程与 Prototype 均已实践"新增 VTK 写场/日志而不改本构"；确认 `*MonitorContactForce` 绑定 FEM 单元集且全盘无产物 |

---

## 5. 推荐的下一步（按优先级）及前置条件

> 以下**全部未执行**，等待用户授权。本轮严格止于静态盘点与报告。

### 优先级 1｜恢复 `fem_dem_only` 源码与配套 PDB（唯一能真正闭合机制问题的路径）

- **动作**：向源码持有方索取 `D:\MultiFracS-cursor\fem_dem_only\` 源码树（含 CMake 工程、`User_solver` 与 `gpu_User_solver` 的 `.c/.cu/.h`），以及 `build\bin\Release\` 下的 PDB；至少需 `User_solver.pdb`（GUID `DBAA9618-4BDB-43DD-8335-21BF91EF3F84`, Age=16）与 `gpu_User_solver.pdb`（GUID `B0F13CA3-...`, Age=38）。
- **前置条件**：确认该树是否在另一台开发机 / git 远端 / 备份盘；本机全盘（含 `D:/WK/.git` 5 次提交、36 个 zip）已排除。若只有 PDB 而无源码，可做符号级定位但无法读本构实现。
- **交付判据**：能用 GUID+Age 与当前 DLL 配对成功，并在源码中定位 §1.5 表中对应当前 DLL 的七类逻辑（文件/函数/行号）。

### 优先级 2｜在物理参数不变前提下新增"只读诊断写场"并重编译为**新文件名**的 DLL

- **动作**：仅追加输出，不改任何力学计算；建议最小字段集：逐粒子 `ω=(ωx,ωy,ωz)`、`T=(Tx,Ty,Tz)`、`I`、逐键 `F_n`/`F_t`（或切向力矢量）、`contact_force` 分量；写进 Bond/Particle VTK 或独立 CSV。
- **前置条件**：优先级 1 的源码 + 匹配的 MSVC/CMake 工程；若走 GPU 路径还需确认 CUDA Toolkit/nvcc 与 `cudart64_12` 版本匹配；**原 DLL、原 INP、原 VTK 一律不覆盖**，新 DLL 用新文件名。
- **回归要求**：用 S3（拉伸断裂）与 S8（切向）原 INP 复算，比对 `Fn` 峰值、`broken` 首断步与 `v_rel_y` 曲线，确认"仅增加输出未改物理"。
- **可复用模板**：`MasterThesis/02_MultiFracS/User_solver/User_postprocess.c:52–98`（VTK 写场）、`InterfaceBond/ibond_provider.c:262`（`bond_force_log.txt`）、`Prototype/vtk/vtk_write_detail.c:1115/1173/1178`（`bond_fn`/`bond_fs`）—— 仅为写法参考，**不是当前 DLL 源码**。

### 优先级 3｜若源码确实无法获得，退化为黑箱对照（需另行授权，本轮禁止）

- 单因素改动 `ifix`（0→1/2）观察横向响应是否消失 —— 可间接判定转动自由度是否参与，但会改变物理参数并需**新建算例**；
- 或 `mu`/`zeta` 单因素对照区分摩擦/阻尼贡献；
- 或延长窗口至 ≥1939 步检验保守振荡（上一轮推断模型下峰值不变，故优先级低）。
- **前置条件**：用户明确授权新建算例、启动 `FemDem.exe`；本轮停止条件明确禁止，故**未做**。

### 不建议的路径

- 仅改 INP 输出关键字（已证伪，§2.2）；
- 用 Prototype 或 InterfaceBond 的 DLL 替代当前 DLL 跑 S8（体系不同、结果不可比，且违反"不替换 DLL"）；
- 依据 GPU kernel 符号名推断转动机制（任务明确禁止）。

---

## 6. 本轮产物清单（`workbuddy_S8_source_readiness/`，全部新增）

| 文件 | 内容 |
|---|---|
| `REPORT_S8_rotation_source_readiness.md` | 本报告 |
| `_source_readiness_scan.py` | PE/COFF 指纹、全盘构建产物、36 个 zip 归档、候选源码根特征串交叉检索（可复现） |
| `_dll_version_matrix.py` | 9 个 `User_solver.dll` 的 GUID/Age/SHA256/VTK 写场矩阵 |
| `_pdb_pairing_check.py` | 123 个 PDB 的 GUID 字节级配对核验 + InterfaceBond 源码线索 |
| `_p1_static_localization.py` | 七类逻辑在可读源码中的静态定位（含版本警示） |
| `_archive_and_source_roots.py` | RAR5 归档只读扫描 + 全盘 723 个源码文件清单 |
| `source_readiness_inventory.json` | 全盘盘点原始数据 |
| `dll_version_matrix.json` | 版本矩阵 |
| `pdb_pairing_check.json` | PDB 配对结果 |
| `p1_static_localization.json` | P1 静态定位结果 |
| `archive_and_source_roots.json` | 归档与源码根结果 |

---

## 7. 边界核验

- 未修改任何 INP / VTK / 源码 / DLL / 配置：本轮所有 `Read`/`Grep`/`find`/`git ls-tree` 及 5 个 Python 脚本均为只读；脚本仅向 `workbuddy_S8_source_readiness/` 写新文件。
- 未启动 `FemDem.exe`，未运行任何算例，未创建 S9，未改 `ifix`/`mu`/`zeta`/`kn`/`kt`/`sig_t`/`tau_s`。
- 未覆盖 `workbuddy_S8_analysis/`（14 项）与 `workbuddy_S8_rotation_audit/`（7 项）。
- 访问范围：`D:/` 全盘（深度 8）、`C:/Users/multifracs`（PDB 检索）、上层论文区与团队版目录；**只读**。

**本轮到此停止，等待下一步授权。**
