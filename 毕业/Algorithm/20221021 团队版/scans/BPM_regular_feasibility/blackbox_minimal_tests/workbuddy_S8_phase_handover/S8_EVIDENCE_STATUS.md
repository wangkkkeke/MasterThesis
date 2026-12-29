# S8 证据状态表（阶段性冻结）

标记：**[观测]** / **[推断]** / **[未知]**  
整理依据：`workbuddy_S8_analysis/`、`workbuddy_S8_rotation_audit/`、`workbuddy_S8_source_readiness/`、`workbuddy_S8_archive_binary_check/`  
本文件只读汇总，未做新扫描、未开算。

---

## A. 二进制身份

| 证据项 | 状态 | 标签 | 说明 |
|---|---|---|---|
| S8 工作目录 | 已固定 | [观测] | `…\2026-11-02-FemDem-团队版\` |
| S8 ctype | 1（CPU） | [观测] | INP + 控制台 |
| `FemDem.exe` SHA1 | 已对齐 | [观测] | `831FD031E6FFC141E3E62EAF8372A03AA09502DF` |
| 工作目录 `User_solver.dll` SHA256 | 已固定 | [观测] | `942b6364dc6f9825af1f32ff1ea1e05939dc919ec519cfc42b114faa5e5d2b5f` |
| 同上 GUID / Age | 已固定 | [观测] | `DBAA9618-4BDB-43DD-8335-21BF91EF3F84` / **16** |
| 同上 PDB 路径串 | 已固定 | [观测] | `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\User_solver.pdb` |
| 进程实际加载的 DLL | **未证明** | [未知] | 无 LoadLibrary / 模块清单日志 |
| `RUN_IDENTITY.dll_sha1` | 记为 gpu | [观测] | `405238C6…` = 同目录 `gpu_User_solver.dll`；与 ctype=1 不一致，属归档习惯 |
| ctype=1 → 通常用 `User_solver` | 候选推断 | [推断] | 不得升格为唯一加载证明 |

---

## B. 源码 / PDB 可得性

| 证据项 | 状态 | 标签 |
|---|---|---|
| `D:\MultiFracS-cursor\fem_dem_only\` | 本机不存在 | [观测] |
| GUID/Age 配对 PDB（DBAA9618/16） | 全盘匹配数 = 0 | [观测] |
| RAR5 96 MB | myDEM 教学包，非 MultiFracS 源码 | [观测] |
| 论文区 `MasterThesis/.../User_solver` | 其他版本（GUID `6E1B5F4D…`） | [观测] |
| `Algorithm/Prototype` | 独立 gcc/Makefile 工程 | [观测] |
| 旧 VS 模板 / User Developement* | 与当前 VTK 字段集/GUID 不一致 | [观测] |
| 把旁证源码写成当前 DLL 实现 | **禁止** | 规则 |

**冻结结论**：当前 DLL 对应源码**不可得**；仅改 INP **无法**新增角速度/转矩/剪切力 VTK 字段。

---

## C. S8 物理/数值（黑箱层）

| 证据项 | 状态 | 标签 |
|---|---|---|
| 初始化 1 条 DEM–DEM 键 | 成立 | [观测] |
| 1000 步 `broken=0` | 成立 | [观测] |
| bond VTK 仅 `broken` + `normal_force` | 成立 | [观测] |
| 横向合力峰值 ≈1.939e−2 N（~61.7%·τ_sπr²） | 后处理重建 | [观测]+[推断力定义] |
| Fn 与 ma 法向闭合 | 高 | [观测] |
| `ifix=0` 文档含义：自由（含转动许可） | 文档 | [观测] |
| 转动是否实际积分 | **未证实** | [未知] |
| “滚动–切向弹簧”机制 | 数值相容候选，非已证 | [推断] |
| S3–S7 法向断键 ≈ `sig_t·πr²` | 系列黑箱 | [观测]/[推断判据形式] |

---

## D. 诊断能力边界

| 项 | 状态 | 标签 |
|---|---|---|
| VTK 写场硬编码在 DLL | 是（12 字段固定） | [观测] |
| 不改 DLL 能否加 ω/T/Ft 输出 | 否 | [观测] |
| Debug/`fem_dem_only` 诊断构建 | 本机无 | [观测] |

---

## E. 四轮目录角色（不互相覆盖）

| 目录 | 角色 |
|---|---|
| `workbuddy_S8_analysis/` | 剪切力逐步重建 |
| `workbuddy_S8_rotation_audit/` | 转动假说数值审计 + 输出边界 |
| `workbuddy_S8_source_readiness/` | 源码/PDB/版本矩阵就绪度 |
| `workbuddy_S8_archive_binary_check/` | RAR5 闭合 + DLL 身份补证 |
| `workbuddy_S8_phase_handover/` | 本轮收口与索取清单 |
