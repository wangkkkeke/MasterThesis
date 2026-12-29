# S8 后续：RAR5 归档补查与实际 DLL 身份确认

**模式**：研究 / 只读  
**输出目录**：`workbuddy_S8_archive_binary_check/`（本轮新建，独立）  
**边界**：未改 INP/VTK/源码/DLL/PDB/历史报告；未启动 FemDem；未开算；未建 S9。复用 `workbuddy_S8_source_readiness/` 既有盘点，**未**重做全盘 50 万文件扫描。

---

## 0. 结论摘要

| 问题 | 结论 | 标签 |
|---|---|---|
| RAR5 内是否有 MultiFracS/`fem_dem_only` 源码、PDB、工程？ | **否**。内容为 MATLAB 教学包 myDEM（`.m`/`.mlapp` + 2 个 `.mp4`） | [观测] |
| 是否有文件能与当前 `User_solver.dll`（GUID `DBAA9618`/Age16）精确配对？ | **否**。归档内无 PDB/无同名 DLL/无对应源码 | [观测] |
| S8 实际使用的 DLL 能否被**唯一**确认？ | **不能唯一到运行时加载证明**；工作目录内候选可精确鉴定，但日志未记录 Load 路径 | [观测]+[未知] |
| 源码可得性结论是否需修正？ | **无需上修**：“当前运行 DLL 对应 `fem_dem_only` 源码不可得”仍成立；RAR5 闭合为“非该源码” | [观测] |
| 下一步应索取 | 见 §5 | — |

---

## 1. P0-A：RAR5 归档

### 1.1 身份 [观测]

| 项 | 值 |
|---|---|
| 绝对路径 | `D:\离散元软件myDEM代码和教学视频(1).rar` |
| 大小 | 99,609,540 B（≈95 MiB） |
| 修改时间 | 2026-08-13T16:18:36+08:00 |
| SHA256 | `CF46F0B5DCAB19442C882BAD91BD0993AA204C367E09E764F989BBAC7E94E6D9` |
| 格式 | RAR5（7-Zip 19.00 可列出/解压） |

本机：`C:\Program Files\7-Zip\7z.exe` 可用（PATH 中无 `7z`，故前轮曾记“无工具”——本轮已纠正）。

### 1.2 内部清单 [观测]

7-Zip `l` / `l -slt`（完整列表见 `rar5_list.txt`、`rar5_list_slt.txt`）：

| 成员 | 未压缩大小 | 类型 |
|---|---:|---|
| `…\8.1软件的代码结构.mp4` | 99,407,845 | 视频 |
| `…\8.2构建ball类的窗口程序1.mp4` | 85,472,919 | 视频 |
| `…\myDEM.mlapp` | 33,964 | MATLAB App |
| `…\ball.m` | 2,333 | MATLAB 类 |
| `…\fs.m` | 4,916 | MATLAB 类 |
| `…\main.m` | 1,070 | MATLAB 脚本 |
| 文件夹 1 个 | 0 | — |

**未发现**：`.c/.h/.cpp/.cu`、`.pdb`、`.sln/.vcxproj`、`CMakeLists.txt`、`fem_dem_only`、`User_solver`、`gpu_User_solver`、`dem3`、构建日志、Git 元数据。

### 1.3 解压检查 [观测]

- 解压至：`workbuddy_S8_archive_binary_check/rar5_extract_tmp/`（未覆盖原 RAR、未覆盖既有源码树）。
- **未执行**任何 `.m`/`.mlapp`/视频。
- 抽读 `ball.m` / `fs.m` / `main.m`：教学用双球运动/显示框架（`classdef ball`、重力、简单 `move()`），**不是** MultiFracS DEM 求解器源码。
- 扩展名统计：`.mp4`×2、`.m`×3、`.mlapp`×1。

### 1.4 与当前 DLL/PDB 配对 [观测]

| 比对项 | 结果 |
|---|---|
| 归档内 PDB | 无 |
| CodeView GUID `DBAA9618-…` / Age 16 | 无可比对象 |
| `User_solver.dll` / `gpu_User_solver.dll` 二进制 | 无 |

→ RAR5 **不能**提供与当前运行 DLL 的精确配对源码或符号。

---

## 2. P0-B：S8 实际 DLL 身份

### 2.1 S8 运行上下文 [观测]

| 项 | 值 | 来源 |
|---|---|---|
| 工作目录 | `…\2026-11-02-FemDem-团队版\` | 本会话开算记录 / `RUN_IDENTITY.txt` |
| INP | `case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1.inp` | 同上 |
| ctype | **1**（CPU） | INP + 控制台 |
| `FemDem.exe` SHA1 | `831FD031E6FFC141E3E62EAF8372A03AA09502DF` | `RUN_IDENTITY` 与现文件一致 |
| `RUN_IDENTITY` 所记 `dll_sha1` | `405238C6956811B494F92B16AEA778D71560CD6A` | 归档身份文件 |
| 控制台 | MultiFracS CPU 12 核；`[DEM3D] 初始化…`；**无** GPU kernel 加载行 | 运行捕获 |

### 2.2 工作目录内相关 DLL（本轮重算完整哈希）[观测]

| 文件 | SHA256（完整） | SHA1 | CodeView GUID | Age | PDB 路径串 |
|---|---|---|---|---:|---|
| `User_solver.dll` | `942b6364dc6f9825af1f32ff1ea1e05939dc919ec519cfc42b114faa5e5d2b5f` | `CD39E514…` | **`DBAA9618-4BDB-43DD-8335-21BF91EF3F84`** | **16** | `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\User_solver.pdb` |
| `gpu_User_solver.dll` | `dfcbf62a031887959f210e12accf566145a500264091b1aaf5cc5bbcef750c1d` | **`405238C6956811B494F92B16AEA778D71560CD6A`** | `B0F13CA3-3CD9-44B5-B37C-66D40FA8D41F` | 38 | `…\gpu_User_solver.pdb` |
| `FemDem.exe` | `d2f215222cbad8cdcd04ba9d7b22e2eb3cf4bf5933d6d9acfd4dd0829eb58060` | `831FD031…` | （本轮未作为 DEM 本构 DLL 比对目标） | — | — |

与 `workbuddy_S8_source_readiness/dll_version_matrix.json` 中同路径 `User_solver` 的 SHA256 / GUID / Age **逐字一致**（文件未被替换）。

### 2.3 身份分层（按任务要求）[观测]/[推断]/[未知]

| 层级 | 对象 | 判定 |
|---|---|---|
| **能证明是 S8 实际加载的 DLL** | — | **[未知]**：无 LoadLibrary 绝对路径、无模块清单、无依赖walker 日志；`RUN_IDENTITY.dll_sha1` 记的是 **gpu** DLL，与 ctype=1 不一致，属于本会话归档习惯，**不能**当作加载证明 |
| **S8 目录附近、同次运行环境中的 DLL** | `2026-11-02-FemDem-团队版\User_solver.dll` / `gpu_User_solver.dll` | **[观测]** 存在且哈希/GUID 如上；EXE SHA1 与 S8 身份文件一致 |
| **同一版本系列** | GUID `DBAA9618`、Age 递增的历史 `User_solver.dll`（见既有版本矩阵） | **[观测]** 同构建树系列；**不是**“S8 唯一加载对象”的充分条件 |

### 2.4 合理推断（不得升格为唯一确认）[推断]

- ctype=1 + CPU 控制台 → DEM 用户求解器**通常**对应 `User_solver.dll`（目标 GUID/Age16 / SHA256 `942b6364…`）。
- `RUN_IDENTITY` 中的 gpu SHA1 与同目录 `gpu_User_solver.dll` **精确相等**，说明归档时误把“旁路拷贝的 GPU DLL 指纹”写入身份文件，**不能**反证“S8 用了 GPU 求解器”。

---

## 3. 对五个交付问题的直接回答

1. **RAR5 内部是否有源码、PDB、工程文件？**  
   - 有教学用 MATLAB 源（`.m`/`.mlapp`），**无** C/C++/CUDA、**无** PDB、**无** VS/CMake 工程、**无** `fem_dem_only`。 [观测]

2. **是否有任何文件能与当前 DLL 精确配对？**  
   - RAR5：**不能**。 [观测]  
   - 本机配对 PDB（GUID `DBAA9618`/Age16）：既有盘点仍为 **0**，本轮未重扫全盘 PDB，结论不改。 [观测]/复用

3. **S8 实际使用的 DLL 能否被唯一确认？**  
   - **不能**在“运行时加载证明”意义上唯一确认。 [未知]  
   - 可唯一确认的是：S8 所用 EXE 目录中的 `User_solver.dll` **就是**目标指纹（SHA256 `942b6364…` + GUID/Age16）。 [观测]

4. **源码可得性结论是否需要修正？**  
   - **不需要上修为“已可得”**。RAR5 已闭合为无关教学包；`fem_dem_only` 仍缺失。 [观测]

5. **下一步应索取哪些团队构建材料？**  
   见下节。

---

## 4. 源码可得性（是否修正）

前轮结论“当前运行 `User_solver.dll` 对应源码树 `D:\MultiFracS-cursor\fem_dem_only\` 不可得”：

- **维持**。[观测]
- **修正点仅限**：96 MB RAR5 不再是“内容未知”，而是**已核实为 myDEM 教学材料**，排除为 MultiFracS 源码来源。 [观测]

---

## 5. 建议索取的团队构建材料（未执行）

1. `D:\MultiFracS-cursor\fem_dem_only\` 完整源码树（含 CMake/VS 工程）。  
2. 配对 PDB：  
   - `User_solver.pdb` — GUID `DBAA9618-4BDB-43DD-8335-21BF91EF3F84`，**Age=16**  
   - （若需 GPU 路径）`gpu_User_solver.pdb` — GUID `B0F13CA3-3CD9-44B5-B37C-66D40FA8D41F`，Age=38  
3. 与 SHA256 `942b6364dc6f9825af1f32ff1ea1e05939dc919ec519cfc42b114faa5e5d2b5f` 对应的构建日志 / Git commit / 版本标签。  
4. （可选）ctype=1 时模块加载说明或带绝对路径的启动日志模板，以便以后身份归档不再依赖推断。

---

## 6. 本轮产物

| 文件 | 说明 |
|---|---|
| `REPORT_S8_archive_binary_check.md` | 本报告 |
| `rar5_identity.txt` | 路径/大小/mtime/SHA256 |
| `rar5_list.txt` / `rar5_list_slt.txt` | 7-Zip 列表 |
| `rar5_extract_tmp/` | 解压检查（含 `.m`/`.mlapp`；mp4 曾解出后已从临时目录删除以省空间，原 RAR 未动） |
| `s8_dll_identity.json` | S8 相关 EXE/DLL 完整 SHA1/SHA256 + GUID/Age |

---

## 7. 停止

本轮仅完成 P0-A / P0-B。等待审查；不自动进入下一项任务。
