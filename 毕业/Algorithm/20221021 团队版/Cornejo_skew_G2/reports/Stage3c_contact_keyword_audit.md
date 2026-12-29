# Stage3c 接触检测关键字识别核验

- **模式：** 只读审计（不改源码；不改 Stage3b/A1；不建新算例；不启动计算）
- **日期：** 2026-11-26
- **程序版本（A1 实际）：** MultiFracS Build **2026-11-02**，版本串 **8.6.02**（`zConsolePrint` 头）
- **程序版本（Stage3b ct11）：** Build **2026-11-16**，版本串 **8.7.97**（V100）
- **证据等级：** 【程序事实】【手册】【未知】【旁注·不得单独定论】

---

## 1. 结论摘要

| 问题 | 结论 |
|---|---|
| Stage3b/A1 写的关键字是什么？ | **`*DectionContactForce`（缺字母 c）**，下一行取值 **`2`**。【程序事实·INP】 |
| 手册 5.8 正式名是什么？ | **`*DetectionContactForce`**，允许值 **仅 0/1**；**未写默认值**；**未记载取值 2**。【手册】 |
| 能否声称“解析器已正确识别取值 2”？ | **不能。** 二进制扫不出明文关键字；控制台**无**关键字回显、**无**非法取值警告、**无**“已识别/已跳过”日志。【未知】 |
| 仓库惯例拼写？ | 团队 INP 普遍写 **`Dection...`（0 处 `Detection...`）**；取值以 **1** 为主（≈285），**2** 亦常见（≈91）。【程序事实·仓库统计】 |
| A1/Stage3b 相对 Stage2b 的运行旁证？ | Stage2b（`Dection=1` + `alg=24`）有 **非零接触搜索频率**、有 **`z-contact.dat`**、Ecn>0；A1/Stage3b（`Dection=2`、无 alg）**接触搜索频率恒 0**、**无 z-contact\***、Ecn=0。此为运行差异旁证，**不足以单独证明**“2 被识别为关/平直面禁对”。【程序事实·OUT 对比】 |

---

## 2. P0：输入关键字与解析证据

### 2.1 Stage3b / A1 实际 INP【程序事实】

| 算例 | 文件 | 行号（约） | 完整语法 |
|---|---|---:|---|
| Stage3b | `Cornejo_skew_G2/v01_baseline/Cornejo_skew_v01_stage3b_fracture.inp` | 14649–14652 | `*DectionContactForce` / `2` / `*FullContact` / `1` |
| A1 | `stage3c_contact_probe/Cornejo_stage3c_probe_A1_nobreak.inp` | 14652–14655 | 同上 |
| 二者共同点 | — | — | **无** `*ContactDetectionAlgorithm`；**无** `*DetectionContactForce`（手册拼写） |

上下文（A1，与 Stage3b 同结构）：

```text
*NumTHMpStep
0,0,1
*DectionContactForce
2
*FullContact
1
*MaxCellNum
0,50000000,-2,-3,-4,-5,-6,
```

### 2.2 手册 5.8【手册】

来源：`MasterThesis/02_MultiFracS/inp数据格式文件5.8.md` §(33)

| 项 | 手册记载 |
|---|---|
| 关键字 | `*DetectionContactForce`（**Detection**，含 c） |
| 示例值 | `1` |
| 允许值 | **0**：不进行接触判断和接触力计算；**1**：进行接触判断和接触力计算 |
| 默认值 | **未写**（对比：`*FullContact` 明确默认 0；本关键字无“默认值=”句） |
| 取值 2 | **未记载** |
| 团队拼写 `Dection...` | **手册未出现** |

同节相邻：`*MaxNumPossibleContact`、`*SetSearchRange`、`*FullContact`（默认 0）、`*SetDllToContactForce`（默认 1）。  
**手册无** `*ContactDetectionAlgorithm`。

### 2.3 计算日志回显【程序事实·OUT】

检索对象：

- A1：`out-Cornejo_stage3c_probe_A1_nobreak/zConsolePrint-...dat`
- Stage3b ct11：`out-Cornejo_skew_v01_stage3b_fracture_ct11/zConsolePrint-...dat`
- 对照 Stage2b：`out-Cornejo_skew_v01_stage2b_elastic/zConsolePrint-...dat`

| 日志现象 | A1 | Stage3b | Stage2b |
|---|---|---|---|
| “未知关键字 / 非法取值 / 跳过 / 默认值替代”字样 | **无** | **无** | **无** |
| `Dection` / `Detection` / `FullContact` 明文回显 | **无** | **无** | **无** |
| 接触检测开关显式回显 | **无** | **无** | **无** |
| `接触搜索频率` | **恒 0**；`本段: 0 次` | **恒 0** | **非零**（step1 约 47.6 次/秒，其后约 0.11–0.15） |
| `z-contact.dat` / `z-contact-search_range.dat` | **不存在** | **不存在** | **存在**（最大接触数配置） |

**判定：** 现有日志**不能**证明解析器接受了取值 2，也**不能**证明因非法取值而回退默认；只能记为 **无回显 → 识别状态【未知】**。

### 2.4 二进制关键字【程序事实 / 未知】

对 `2026-11-02-FemDem-团队版/FemDem.exe` 与 `Cf3D.dll` 做 ASCII 明文扫描：

`DetectionContactForce` / `DectionContactForce` / `ContactDetectionAlgorithm` / `FullContact` / `MonitorContactForce` / `MaxNumPossibleContact` / `接触搜索` → **全部 NOT_FOUND**。

与既有结论一致：关键字表混淆/加密，**不可**从二进制读出取值映射。源码用户目录亦无解析实现可引用。→ 取值 2 语义仍标 **【未知】**。

### 2.5 仓库已知用法对照【程序事实】

团队版 `*.inp` 抽样统计（排除 out/archive）：

| 项 | 统计 |
|---|---|
| `*DetectionContactForce`（手册拼写） | **0** |
| `*DectionContactForce` 取值 0 / 1 / 2 | 8 / **285** / **91** |
| 含 `*ContactDetectionAlgorithm` 的 INP | **284** |

典型“接触曾激活”对照（本仓库 Cornejo Stage2b、SENDB planA、巴西 stadium 接触验收）：

| 算例 | 拼写 | 取值 | Algorithm | FullContact | 程序侧接触旁证 |
|---|---|---:|---|---|---|
| Cornejo Stage2b | Dection | **1** | **24** | 1 | 搜索频率>0；`z-contact.dat`；Ecn>0 |
| SENDB planA seat | Dection | **1** | **24** | 1 | 既有交接记载接触通道可用 |
| brazil_stadium_contact | Dection | **1** | **24** | （文件头旁注） | 旁注写“值为 2 时平直面不建接触对”【旁注·不得单独定论】 |
| Cornejo Stage3b / A1 | Dection | **2** | **未写** | 1 | 搜索频率=0；无 `z-contact*`；Ecn=0 |

说明：仓库存在大量 `Dection=2` 算例（含 cantilever / symbiotic 等），但**本轮未逐一核对其 OUT 是否出现非零接触搜索**；不得用“INP 里写过 2”反证“2 已被手册语义正确识别”。

stadium 文件头旁注原文级别：

> `值为 2 时平直面不建接触对`

该句**不是**手册 5.8 正文，**禁止**单独作为程序语义结论。

### 2.6 “接触搜索频率=0”含义【程序事实 / 未知】

控制台格式（A1/Stage2b 相同）：

```text
接触搜索频率:    <float> 次/秒  本段: <int> 次
```

| 解释候选 | 证据 | 等级 |
|---|---|---|
| 运行时统计（本段窗口内接触搜索次数 / 墙钟） | 与“速度: … 次/秒”并列打印；Stage2b 同字段可为非零 | 【程序事实·版式】 |
| 用户 INP 直接输入项 | 手册与 Stage3b/A1 INP **无**同名关键字 | 【手册 + INP】→ **不是输入设置** |
| 等于“接触已关闭”的充分证明 | 无源码定义；仅与 Ecn/`z-contact` 缺失相关 | 【未知】；可作**弱旁证** |

**区分结论：**

1. **不是**输入设置回显。  
2. **是**控制台运行时统计字段（单位：次/秒 + 本段次数）。  
3. A1/Stage3b 上该统计恒 0，与 Stage2b 对比强烈，但仍**不能**单独等价于“关键字 2 解析失败”或“平直面禁对已生效”。

---

## 3. P1：最小单因素对照设计（**仅方案，本轮不执行**）

目标：优先检验关键字识别/取值，**一次只动一个因素**；保持 A1 非破坏键强、原几何、原粒子、原接触本构；独立目录 + 短程窗口；**暂不**加 `ContactDetectionAlgorithm=24`。

| 对照支 | 唯一变更 | 保持不变 | 停止条件 | 判读要点 |
|---|---|---|---|---|
| **C1（拼写）** | `*DectionContactForce` → 手册拼写 `*DetectionContactForce`；取值仍 **2** | 几何/粒子/键强/FullContact=1/无 alg/本构 | 若程序拒绝取值 2 或报错退出 → **立即停止该支** | 日志是否出现未知关键字/非法值；是否出现 `z-contact*`；接触搜索频率是否仍 0 |
| **C2（取值）** | 保持团队拼写 `*DectionContactForce`；取值 **2→1**（手册明确允许） | 同上（仍无 alg） | 正常跑完短程 | 相对 A1：搜索频率、`z-contact*`、Ecn 是否转正；仍 **未直接观测接触对** 则不得用 Fy 冒充 Fn |

共同约束（获授权后）：

- 独立目录（建议：`stage3c_contact_probe/C1_spell_Detection_v2/`、`.../C2_Dection_v1/`）
- `sig_t=tau_s=1e12`；短程 2e4–5e4 步
- **不**改 Stage3b/A1 原文件
- **不**一次叠加 alg=24（留给后续多因素对照）

预期逻辑（假设，非结论）：

- 若 C1 被拒而 C2 可跑 → 团队拼写 `Dection` 是实际被接受的 token，手册拼写可能不被该构建识别（或相反，以实测为准）。  
- 若仅 C2 使搜索频率/`z-contact`/Ecn 转正 → **取值 2 相对 1** 是当前配置下的关键因子（仍不证明平直面旁注）。  
- 若 C2 仍全 0 → 问题可能不在 2 vs 1，而在缺 alg / 对象类型 / 平垫–球检测范围等，需另授权下一因子。

---

## 4. P2：输出能力审查（垫块–DEM 接触对 / Fn）

| 候选通道 | 手册/仓库证据 | Stage2b | Stage3b / A1 | 可否当垫块–球 Fn |
|---|---|---|---|---|
| 接触对清单 CSV / 接触点时序 | 手册 5.8 **未**给出专用输出关键字 | **无** | **无** | — |
| 垫块–DEM 法向力时序 | **无**现成产物 | **无** | **无** | — |
| `z-contact.dat` | 手册：最大可能接触数配置 | 有 | **无** | **否**（配置，非 Fn） |
| `z-contact-search_range.dat` | 搜索范围诊断 | 有 | **无** | **否** |
| 控制台接触搜索频率 | 运行统计 | 非零 | 0 | **否**（非 Fn） |
| `zmhis Ecn/Ect` | 能量列；手册未定义细节 | >0（Stage2b） | **0** | **禁止替代 Fn** |
| `Es` | 应变能 | >0（Stage2b） | ≈0 | **禁止替代 Fn** |
| `zMonitor-Node-load_head Fy` | NSET 节点力求和 | 非零 | A1 末态≈2712 N | **禁止替代 Fn** |
| DEM–DEM `dem-bonds normal_force` | 粘结力 | 有 | 有 | **禁止**当作垫块–球 Fn |
| `*MonitorContactForce` | 既有审查：绑定 FEM 单元集，多算例无产物 | 本系列未启用/无产物 | 同左 | **非**现成垫块–DEM Fn 通道 |

**P2 结论：** 当前程序版本与现有 OUT 下，**仍不存在**已证实的“FEM 垫块–DEM 球接触对数量 / 接触点 / 法向力时序”直接通道。  
涉及接触是否建立时，必须继续标记：**未直接观测接触对**；不得用 Monitor Fy、Ecn/Ect、Es、bond normal_force 替代。

---

## 5. 已知 / 未知清单

### 已知【程序事实或手册】

1. Stage3b/A1 使用 `*DectionContactForce` + `2` + `*FullContact 1`，无 alg。  
2. 手册正式名为 `*DetectionContactForce`，仅 0/1，无默认值句，无取值 2。  
3. 团队仓库实际拼写几乎全是 `Dection`；手册拼写在团队 `*.inp` 中未出现。  
4. A1/Stage3b 日志无关键字解析回显；接触搜索频率恒 0；无 `z-contact*`；Ecn=0。  
5. Stage2b（`Dection=1`+`alg=24`）同程序族下接触搜索非零且有 `z-contact.dat`。  
6. 无垫块–DEM 接触对/Fn 直接输出通道（就现有 OUT 与手册可见部分）。

### 未知（不得声称已证实）

1. 解析器是否识别 `Dection` 与/或 `Detection`。  
2. 取值 **2** 的程序语义（开/关/平直面特例/别义/忽略）。  
3. 未写 `ContactDetectionAlgorithm` 时的默认算法（手册无该关键字）。  
4. “接触搜索频率=0”的源码级精确定义。  
5. stadium 旁注“值为 2 时平直面不建接触对”是否对应当前构建行为。

---

## 6. 边界与下一动作

本轮已完成：只读审计 + 本报告。  
**未做：** 改源码、改 Stage3b/A1、创建 C1/C2、启动计算、正式断裂。

若继续，需你明确授权后再建独立目录执行 **C1 →（若需）C2** 的最小单因素短程非破坏对照。
