# InterfaceBond 阶段性汇报

> 汇报用途：第一次阶段性组会 / 导师沟通  
> 日期：2026-07-02  
> 存放：`03_Development/Review/`（开发过程 Review 文档，见 `WorkspaceOverview.md`）

---

## 一、本阶段在做什么

在 MultiFracS 的 `User_solver.dll` 中实现 **InterfaceBond 界面键耦合**，不修改主程序闭源代码。

当前重点：**打通 User_solver 框架、参数读取与界面识别入口**；完整建键（identify → pair → bond）待团队提供 FEM-DEM 共生算例。

---

## 二、已完成工作

### 2.1 开发框架（Issue001–002）

| 项 | 状态 |
|----|------|
| `User_solver` 工程编译通过（VS2022，Release x64） | 完成 |
| `Cpuuser.h` 扩展 InterfaceBond 字段 | 完成 |
| `User_create / preprocess / solve / postprocess` 骨架 | 完成 |
| `ibond_init.c` 界面配对识别逻辑 | 已编写 |

### 2.2 三阶段验证（控制变量实验）

#### 阶段一：参数链 — 已完成

| 项目 | 内容 |
|------|------|
| 现象 | `ibond_rcut` 一直为 0 |
| 根因 | 主程序传入 `minimal_coupling.user`，但 `*InterfaceBond` 在 `.inp` 中；运行目录无 `.user` 文件 |
| 修复 | `preprocess_cpuuser` 先读 `.user`，打不开则回退同名 `.inp`，并打印明确日志 |
| 验证（6.4.80） | `ibond_rcut = 0.02`；见 `user_preprocess_done.txt` |

#### 阶段二：正式 identify 逻辑 — 已完成

| 项目 | 内容 |
|------|------|
| 改动 | `User_solve.c` 从诊断 probe 恢复为调用 `ibond_identify` |
| 验证 | 首次 `user_solver` 打印 `ibond_rcut=0.020000`；`ibond_identify` 正常进入 |

#### 阶段三：建键全流程 — 阻塞（算例限制，非代码错误）

| 项目 | 内容 |
|------|------|
| 现象 | `ibond_identify` 因 `nsph=0` 退出，`nibond=0` |
| 原因 | 当前 `minimal_coupling` 为纯 FEM 柱 + 节理扩展节点 |
| 说明 | `ndn-nfn=234` 来自 165 个节理单元，**不是 DEM 球体** |
| 文档 | 官方 inp 5.8 未写明 SPH/共生颗粒生成关键字；仓库内无团队 FEM-DEM 共生算例 |

### 2.3 多版本对比实验

| 目录 | exe 版本 | User_solver 接口 | 结论 |
|------|----------|------------------|------|
| `Source/2026-05-08` | 7.4.37 | `user_solver` 有调用，但 `nfn=0`、`CPUCORE` 无效；`Create/preprocess` 不调 | 暂不可用 |
| `Source/2025-11-13` | 6.4.29 | 核心计数与 FEM 坐标可读；`njelem` 等部分字段异常 | 可参考，不宜作主版本 |
| `Source/2025-12-14` | 6.4.80 | `Create/preprocess/user_solver` 均正常，`CPUCORE` 完整 | **建议主开发版本** |

补充：`CalulationType=2/3/5` 试探后仍无 `nsph`，且 **不调用** User_solver；仅 `CalulationType=1` 会进入用户求解器路径。

### 2.4 关键代码改动摘要

| 文件 | 改动 |
|------|------|
| `User_preprocess.c` | `.user` 不存在时回退读 `.inp`；日志与 `user_preprocess_done.txt` |
| `User_solve.c` | 恢复 `ibond_identify` 首次调用逻辑 |
| `ibond_init.c` | 2D 兼容（`d1dncz` 可为 NULL）；状态文件 `ibond_identify_status.txt` |
| `04_VerificationCases/00_MinimalFEMDEM/提醒.txt` | 三阶段状态与阻塞说明 |

---

## 三、InterfaceBond 排查路线图

用于说明：通过控制变量实验逐层定位，而非盲目改代码。

```mermaid
flowchart TD
    A[InterfaceBond 不工作 / nibond=0] --> B{User_solver.dll 已加载?}
    B -->|否| B1[同目录放置 DLL 并重新编译]
    B -->|是| C{user_solver 被调用?}

    C -->|否| C1[检查 CalulationType]
    C1 --> C1a["仅 type=1 会调 User_solver<br/>type=2/3/5 实测不调"]
    C -->|是| D{CPUCORE 数据是否正常?}

    D --> E{exe 版本}
    E -->|7.4.37| E1["nfn=0 ndn=0 nsph=0<br/>指针异常/静态对象"]
    E1 --> E1x[暂不可用，待团队 ABI 说明]
    E -->|6.4.29| E2["nfn/坐标可读<br/>njelem 字段偏移异常"]
    E -->|6.4.80| E3["接口完整 — 主开发版本"]

    E3 --> F{Create / preprocess 执行?}
    E2 --> F
    F -->|否| F1[7.4.37 实测不调 preprocess]
    F -->|是| G{*InterfaceBond 读入?}

    G --> H["主程序传入 minimal_coupling.user"]
    H --> I{.user 存在?}
    I -->|否| J["回退读 minimal_coupling.inp<br/>ibond_rcut=0.02"]
    I -->|是| K[读 .user 内 *InterfaceBond]
    J --> L{ibond_rcut > 0?}
    K --> L

    L -->|否| L1[检查 inp 中 *InterfaceBond 行]
    L -->|是| M{ibond_identify 进入?}

    M -->|否| M1["nfn<=0 时跳过<br/>或 mesh 未加载"]
    M -->|是| N{为何退出 / nibond=0?}

    N --> O{nsph > 0?}
    O -->|否| P1["纯 FEM 算例<br/>无 SPH/代理颗粒"]
    P1 --> P2["ndn-nfn 多为节理节点<br/>不是 DEM 球"]
    O -->|是| Q{ndem = ndn-nfn > 0?}
    Q -->|否| Q1[缺 DEM 区 inp 建模]
    Q -->|是| R{rcut 内有几何配对?}
    R -->|否| R1[调 rcut 或检查界面位置]
    R -->|是| S["nibond>0 建键成功"]
```

### 实验结论对照

| 排查节点 | 算例 / 条件 | 结果 |
|----------|-------------|------|
| User_solver 调用 | minimal_coupling @ 6.4.80 | 是 |
| CPUCORE 有效性 | 7.4.37 vs 6.4.80 | 假数据 / 正常 |
| preprocess | 6.4.80 vs 7.4.37 | 是 / 否 |
| *InterfaceBond 读入 | 修复前 vs 修复后 | rcut=0 / rcut=0.02 |
| ibond_identify | 阶段二后 | 进入，因 nsph=0 退出 |
| 建键 nibond>0 | minimal_coupling | 未到达 |

---

## 四、现阶段结论（一句话）

> User_solver 在 **6.4.80** 上参数链与 identify 入口已打通；**7.4.37** 存在 CPUCORE 接口异常；完整 InterfaceBond 建键被「缺少 FEM-DEM 共生 inp 建模规范」阻塞，需团队提供算例或关键字说明。

---

## 五、未完成 / 下一阶段

| 项 | 说明 |
|----|------|
| `nsph>0` 的 FEM-DEM 共生算例 | 需团队提供或指导 inp 格式 |
| identify → pair → bond 全流程 | 算例到位后可快速验证 |
| Issue005 弹簧力计算 | 建键通过后继续 |
| 7.4.37 兼容性 | 待团队 ABI / 头文件说明 |

### 关于「能否自建最小 FEM-DEM 共生算例」

**目前不能可靠自建**，原因：

1. inp 5.8 官方文档未写 SPH/共生颗粒/DEM 球体生成关键字（`*InterfaceBond` 亦未列入）。
2. 工作区内无可运行的团队 FEM-DEM 共生 `.inp` 参考。
3. `minimal_coupling` 的 `ndn=300` = 66 FEM 节点 + 节理扩展，非 DEM。
4. `CalulationType=2/3/5` 试探无效，且不调 User_solver。

**现阶段可做：** 纯 FEM 上验证参数链与 identify 入口（已完成）。  
**解锁阶段三需：** 团队最小共生算例，或 DEM/SPH inp 建模说明。

---

## 六、需向老师确认的问题

### 6.1 最优先（决定能否继续推进）

1. **开发版本用哪个？**  
   实测 6.4.80 接口正常，7.4.37 `CPUCORE` 无效。论文开发是否暂用 6.4.80？7.4.37 是否有配套 `Cpucore.h` 或接口变更说明？

2. **能否提供最小 FEM-DEM 共生算例？**  
   需要 `nsph>0`、真实 DEM 颗粒、含 `*InterfaceBond` 的可运行 `.inp`。这是阶段三的唯一硬阻塞。

3. **DEM/SPH 颗粒的 inp 如何写？**  
   - DEM 球体用什么单元类型？  
   - `nsph`（FEM 侧代理/SPH）由哪条关键字生成？  
   - `CalulationType` 应设多少？（实测仅 type=1 调 User_solver）

4. **`*InterfaceBond` 由谁解析？**  
   目前仅在 User_solver 的 preprocess 中读取。主程序是否也识别？`.user` 与 `.inp` 的分工是什么？

### 6.2 次优先（影响算法设计）

5. **代理颗粒数据结构（ADR001）**  
   FEM 侧是真实 Particle 对象，还是每步由 FEM 节点插值的代理点？`i1sphfnid` 语义是否如上理解？

6. **界面力写入方式**  
   InterfaceBond 力是否写入 `d1dnfx/fy/fz`？FEM 侧与 DEM 侧各作用于哪些节点？

7. **`ndn - nfn` 的含义**  
   纯 FEM 算例中多出的节点是否全是节理扩展？真正 DEM 节点如何从 inp 区分？

### 6.3 计划安排

8. 是否有 InterfaceBond 内部文档或师兄算例（inp + 预期 `nibond`）？  
9. 中期前希望看到什么里程碑：参数链通过即可，还是必须有一条 `nibond>0` 的算例？  
10. 7.4.37 是否为后续正式版，是否需要并行适配？

---

## 七、汇报建议结构（5–8 分钟）

1. **目标**：在 MultiFracS 上实现 InterfaceBond，不改主程序  
2. **已完成**：框架编译、三阶段验证、多版本对比、问题定位到 `nsph=0`  
3. **关键发现**：6.4.80 可用 / 7.4.37 接口异常；参数读取 bug 已修  
4. **当前阻塞**：缺 FEM-DEM 共生 inp，无法自建最小算例  
5. **请老师支持**：共生算例 + inp 建模说明 + 版本建议  
6. **下一步**：拿到算例后验证 `nibond>0`，再进入弹簧力计算（Issue005）

---

## 八、可展示的证据文件

| 路径 | 说明 |
|------|------|
| `02_MultiFracS/Source/2025-12-14/user_preprocess_done.txt` | `ibond_rcut=2e-2`，`source_file=minimal_coupling.inp` |
| `02_MultiFracS/Source/2025-12-14/ibond_identify_status.txt` | `nsph=0`，`ndem_hint=234` |
| 控制台日志 | preprocess 回退、identify 因 nsph=0 退出 |
| `04_VerificationCases/00_MinimalFEMDEM/Input/minimal_coupling.inp` | 含 `*InterfaceBond`，纯 FEM |
| `02_MultiFracS/User_solver/bin/Release/User_solver.dll` | 当前诊断/正式混合版 DLL |

---

## 九、相关文档索引

| 文档 | 路径 |
|------|------|
| Issue001 框架编译 | `03_Development/Issues/Issue001_UserSolver框架编译.md` |
| Issue003 界面识别 | `03_Development/Issues/Issue003_界面颗粒识别.md` |
| 代理颗粒 ADR | `03_Development/Design/ADR001_ProxyParticle.md` |
| 最小算例说明 | `04_VerificationCases/00_MinimalFEMDEM/提醒.txt` |
| 开发历史 | `03_Development/DevelopmentHistory.md` |

---

*文档版本：v1.0 | 2026-07-02*
