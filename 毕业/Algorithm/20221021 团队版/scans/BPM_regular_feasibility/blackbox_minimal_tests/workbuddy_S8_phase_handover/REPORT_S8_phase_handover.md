# S8 阶段性收口报告

**模式**：研究 / 只读整理  
**输出**：`workbuddy_S8_phase_handover/`  
**边界**：未全盘搜索、未查 RAR5、未启动求解器、未改任何既有报告/脚本/物理参数。

配套：`S8_EVIDENCE_STATUS.md`、`TEAM_SOURCE_REQUEST_CHECKLIST.md`。

---

## 0. 阶段状态一句话

S8 黑箱与后处理证据已足够支撑“剪切路径下键完整、横向力可重建、VTK 缺切向/转动诊断场、法向断键与 `sig_t·πr²` 相容”的**观测级**结论；机制层（转动是否积分、切向本构细节）卡在 **`fem_dem_only` 源码与配对 PDB 不可得**。RAR5 与旁路源码树均已排除为当前 DLL 来源。下一闸门是向团队索取与指纹精确匹配的源码快照。

---

## 1. 固定当前二进制身份

### 1.1 CPU 候选 DLL（工作目录）[观测]

| 项 | 值 |
|---|---|
| S8 工作目录 | `D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版\` |
| 候选文件 | `User_solver.dll`（ctype=1 CPU 候选） |
| 大小 | 121,344 B |
| **SHA256** | `942b6364dc6f9825af1f32ff1ea1e05939dc919ec519cfc42b114faa5e5d2b5f` |
| SHA1 | `CD39E514DC6CFABCC05543A6628D396E1D2EB507` |
| **GUID** | `DBAA9618-4BDB-43DD-8335-21BF91EF3F84` |
| **Age** | **16** |
| **PDB 路径字符串** | `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\User_solver.pdb` |
| PE TimeDateStamp | 2026-11-01T20:06:29Z |

同目录 EXE：`FemDem.exe` SHA1 `831FD031E6FFC141E3E62EAF8372A03AA09502DF`（与 S8 `RUN_IDENTITY` 一致）。

### 1.2 三层身份必须分开写

| 层级 | 含义 | 当前状态 |
|---|---|---|
| **工作目录候选 DLL** | 开算时 cwd 内的 `User_solver.dll` | **身份已精确固定**（上表）[观测] |
| **S8 进程实际加载 DLL** | LoadLibrary 真正映射的模块 | **[未知]**：无绝对路径加载日志；不得用文件名/mtime/目录邻近推定 |
| **缺少的运行时证明** | 模块列表、依赖 walker、或官方 ctype=1 加载说明 | **尚缺** |

补充 [观测]：S8 `RUN_IDENTITY.dll_sha1` = `405238C6956811B494F92B16AEA778D71560CD6A`，等于同目录 **`gpu_User_solver.dll`**，与 ctype=1 矛盾 → 视为归档误记，**不是**加载证明。

[推断]（弱）：ctype=1 + CPU 控制台 → 实际 DEM 本构**更可能**是 `User_solver.dll`；在获得运行时证明前保持候选地位。

---

## 2. 固定源码可得性结论

| 陈述 | 标签 |
|---|---|
| RAR5（`D:\离散元软件myDEM代码和教学视频(1).rar`）已确认为 **myDEM MATLAB 教学材料**，非 MultiFracS/`fem_dem_only` | [观测] |
| 论文区 `MasterThesis/02_MultiFracS/User_solver`（InterfaceBond 等）属**其他版本**（不同 GUID/VTK 字段） | [观测] |
| `Algorithm/Prototype` 为**独立** gcc/Makefile FEM–DEM 原型，≠ 当前 DLL | [观测] |
| 当前 `User_solver.dll` **无**本机配对 PDB（GUID/Age 匹配数 = 0） | [观测] |
| 本机**没有**可证明与当前 DLL 对应的 `fem_dem_only` 源码树 | [观测] |

**禁止**：将 Prototype / 论文区 / 旧 VS 模板中的转动公式、切向弹簧或写场代码，写成当前 `User_solver.dll` 的实际定义。

**诊断边界 [观测]**：VTK 12 字段硬编码于 DLL；不改 DLL / 不重编译，无法增加 ω、转矩、剪切力输出。

---

## 3. 团队索取清单（摘要）

优先级与验收细节见 `TEAM_SOURCE_REQUEST_CHECKLIST.md`。

| 优先级 | 材料 | 验证焦点 |
|---|---|---|
| P0 | `fem_dem_only` 源码快照（对应该构建） | 可定位 DEM/键/VTK；非旁路工程 |
| P0 | CPU `User_solver.pdb` | GUID `DBAA9618-…` + Age **16** |
| P0 | Git commit / 版本标签 | 对齐 Build 2026-11-02 |
| P0 | 构建日志 + CMake/VS 工程 | 可追溯同 SHA256 或同 GUID/Age |
| P2 可选 | GPU DLL/PDB/源码 | GUID `B0F13CA3-…` / Age 38 |
| P3 可选 | ctype=1 加载路径日志模板 | 闭合进程级身份 [未知] |

---

## 4. 源码到位后的定位目标

拿到**指纹匹配**的源码 + PDB 后，只读定位（不改本构、不加参）：

| # | 目标 | 要回答的问题 |
|---|---|---|
| 1 | 三维颗粒**转动积分** | 是否更新 ω；时间积分形式；`ifix` 如何门控 |
| 2 | **惯量**来源 | 解析 / 输入 / 常数；是否与 `2/5 mr²` 一致 |
| 3 | 键**切向滑移** | 增量定义；是否含相对转动耦合 |
| 4 | 键**切向力** | 本构与存储；为何未进 VTK |
| 5 | **法向/切向断裂** | 与 `sig_t`/`tau_s`、面积（如 `πr²`）的关系；是否解释 S3–S7 / S8 |
| 6 | **诊断写场**位置 | 在何处 `fprintf` VTK；最小侵入增加 ω/T/Fn/Ft 的挂点 |

定位完成前，转动–切向耦合假说保持 **[推断/候选]**，不升格为已证机制。

---

## 5. 已完成工作索引（不覆盖）

| 目录 | 核心产出 |
|---|---|
| `workbuddy_S8_analysis/` | 剪切横向力重建、逐步 CSV/图 |
| `workbuddy_S8_rotation_audit/` | 转动假说审计、输出硬编码边界 |
| `workbuddy_S8_source_readiness/` | 版本矩阵、PDB 配对失败、源码根盘点 |
| `workbuddy_S8_archive_binary_check/` | RAR5 闭合、DLL 身份补证 |
| `workbuddy_S8_phase_handover/` | 本收口三件套 |

---

## 6. 停止

阶段性收口完成。等待审查；不自动索取以外的扫描或开算。
