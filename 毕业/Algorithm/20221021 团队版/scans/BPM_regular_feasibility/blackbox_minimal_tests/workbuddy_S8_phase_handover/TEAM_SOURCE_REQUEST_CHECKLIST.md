# 团队源码 / 构建材料索取清单（S8 阶段）

面向持有 `fem_dem_only` 构建树的同事。  
目标二进制（CPU）：`User_solver.dll`  
完整指纹见同目录 `REPORT_S8_phase_handover.md` §1。

收到材料后，请用本表勾选验收；**不得**用其他 GUID/Age 的 PDB 或论文区 InterfaceBond 源码顶替。

---

## P0（必须）

### 1. 当前 `fem_dem_only` 源码快照

| 项 | 内容 |
|---|---|
| 需要什么 | 与 **2026-11-02** 团队版构建对应的完整源码树（建议打包为 zip/tar，含目录结构） |
| 期望路径线索 | `D:\MultiFracS-cursor\fem_dem_only\`（或等价根） |
| 至少应含 | `User_solver` 相关 `.c/.h/.cpp/.cu`、公共 DEM/`dem3` 头文件、CMake 或 VS 工程 |
| 验证什么 | ① 树内可定位 VTK 写场字符串（`SCALARS broken` / `normal_force` 等）；② 可定位 `user_solver` / DEM 积分与键力例程；③ **不是** Prototype、**不是** InterfaceBond（GUID `6E1B5F4D…`） |

### 2. 配对 CPU PDB

| 项 | 内容 |
|---|---|
| 文件 | `User_solver.pdb` |
| 必须匹配 | CodeView GUID = `DBAA9618-4BDB-43DD-8335-21BF91EF3F84` |
| 必须匹配 | Age = **16** |
| 期望路径串 | `…\fem_dem_only\build\bin\Release\User_solver.pdb` |
| 验证什么 | PDB GUID/Age 与工作目录 `User_solver.dll`（SHA256 `942b6364dc6f9825af1f32ff1ea1e05939dc919ec519cfc42b114faa5e5d2b5f`）**字节级一致**；可用符号定位源文件/行号 |

### 3. Git commit / 版本标签

| 项 | 内容 |
|---|---|
| 需要什么 | 生成上述 DLL 的 commit hash、tag、或内部版本号 |
| 验证什么 | 与 Build `2026-11-02` / PE TimeDateStamp `2026-11-01T20:06:29Z` 可追溯对齐 |

### 4. 构建日志与工程配置

| 项 | 内容 |
|---|---|
| 需要什么 | Release 构建日志；`CMakeLists.txt` 或 `.sln/.vcxproj`；编译选项（/O、CUDA 开关等） |
| 验证什么 | 确认产物名为 `User_solver.dll`；确认未混入其他分支；可复现同 GUID/Age 或至少同 SHA256 |

---

## P1（强烈建议，源码到位后立即用于定位）

源码可读后，请协助或允许只读定位下列逻辑（详见 handover 报告 §4）：

1. 三维颗粒**转动积分**（角速度更新、是否跳过 `ifix≠0`）  
2. **惯量**来源（解析式 / 查表 / 常数；是否 `2/5 m r²`）  
3. 键**切向滑移**增量定义  
4. 键**切向力**（及是否写入内部量但未 VTK 输出）  
5. **法向 / 切向断裂**准则（与 `sig_t`、`tau_s`、面积形式）  
6. **诊断写场**调用点（便于后续只加输出、不改本构）

---

## P2（可选：GPU 平行材料）

仅当需要 ctype=11 或 GPU 路径对照时索取：

| 项 | 指纹 |
|---|---|
| `gpu_User_solver.dll` SHA256 | `dfcbf62a031887959f210e12accf566145a500264091b1aaf5cc5bbcef750c1d` |
| GUID / Age | `B0F13CA3-3CD9-44B5-B37C-66D40FA8D41F` / **38** |
| PDB | `gpu_User_solver.pdb`（同上 GUID/Age） |
| 源码 | 同树内 GPU/`k_dem3_*` 对应 `.cu` |

S8 本身为 ctype=1，**CPU 材料优先**。

---

## P3（可选：运行时身份增强）

| 项 | 用途 |
|---|---|
| ctype=1 模块加载说明，或带 DLL 绝对路径的启动日志模板 | 消除“工作目录候选 vs 进程实际加载”的 [未知] |

---

## 验收红线

- 拒绝：仅提供论文区 InterfaceBond、旧 VS 模板、Prototype、myDEM 教学包。  
- 拒绝：PDB GUID/Age 不匹配却声称“同一版本”。  
- 收到后第一步：SHA256 + GUID/Age 校验，再开始源码阅读。
