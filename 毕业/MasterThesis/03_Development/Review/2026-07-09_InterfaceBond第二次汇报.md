# InterfaceBond 第二次阶段性汇报

> 汇报时间：2026-07-09（组会）  
> 汇报人：王可  
> 存放：`03_Development/Review/`  
> 对照：第一次汇报见 `2026-07-02_InterfaceBond阶段性汇报.md`

---

## 一、与第一次汇报的区别（一句话）

| | 第一次（7/2） | 第二次（7/9） |
|---|--------------|--------------|
| 主题 | **能不能跑起来** | **算法对不对、能不能写进论文** |
| 状态 | 框架打通，被 `nsph=0` 阻塞 | 软件验证 M2–M5 完成；物理 Benchmark 两套跑通 |
| 结论 | 缺共生算例，请团队支持 | 模块核心逻辑已自洽；待真实 DEM inp 做端到端 |

---

## 二、工作区组织原则（现阶段怎么管代码和文档）

按 `WorkspaceOverview.md` 的数据流，当前工作集中在三层：

```
03_Development/          → 写代码、记设计、留 Review
04_VerificationCases/    → 放算例 inp、输出、Benchmark 规格
03_Development/Verification/ → 归档「测过了什么、结论是什么」
```

**两条验证线，不混用：**

| 类型 | 目录 | 作用 | 切换方式 |
|------|------|------|----------|
| 软件验证 | `00_MinimalFEMDEM` + `verify_case` 1–23 | 测模块功能（建键、删键、面力分配等） | `ibond_verify_case.txt` |
| 物理验证 | `Benchmark01` / `Benchmark02_TetSphere` | 测力学是否正确（手算对比） | `verify_case=0`，`*Benchmark1/2` |

**开发版本：** MultiFracS **6.4.80**（`Source/2025-12-14`），`User_solver.dll` 独立编译，不改主程序。

---

## 三、本阶段完成工作（7/2 → 7/9）

### 3.1 InterfaceBond 模块里程碑

| 阶段 | 内容 | 状态 |
|------|------|------|
| M1 | 参数链、User_solver 接入 | 已完成（上次汇报） |
| M2 | 单键力学 \(F_n=K_n\Delta u_n\)，Case A/B/C/D | 已完成 |
| M3 | Bond 管理（多键、删键、重识别），Case E–H | 已完成 |
| M4 | 界面表示 R2（面质心 + 形函数分配），Case I–K | 已完成 |
| M5 | 真实 DEM 数据源（Case L–O 编码） | 编码完成；`nsph=0` 时 BLOCKED |

归档：`03_Development/Verification/InterfaceBond_Level0~2_Verification.md`

### 3.2 物理 Benchmark

**Benchmark-1（CPS3 三角，Level-1 单节点锚点）**

- 目录：`04_VerificationCases/Benchmark01/`
- 六项 Test（初始化、法向加载、超 rcut、反向加载、相对运动 4a/4b）**全部通过**
- 归档：`InterfaceBond_Benchmark1_Verification.md`

**Benchmark-2（C3D4 四面体 + 球，Level-2 面质心）**

- 目录：`04_VerificationCases/Benchmark02_TetSphere/`
- 同样六项 Test **全部通过**
- 额外验证：面力经 \(N_i=1/3\) 分配到界面节点 2/3/4，\(\sum F_{node}=F_{face}\)
- VTK 可视化：四面体、球、键连线、力箭头
- 归档：`InterfaceBond_Benchmark2_Verification.md`

### 3.3 关键工程问题（本周已解决）

| 问题 | 处理 |
|------|------|
| 无真实 DEM 时如何测力学 | `*Benchmark1/2` 元数据合成颗粒（meta 模式） |
| Test4 相对运动等价定义不严 | 4b 改为锚点 −1 mm，与 4a 同 \(\Delta u_n\) |
| Benchmark2 VTK ParaView 闪退 | 四面体节点索引重复减 1 导致 -1，已修复 |
| Test0/2 无 log 文件 | 统一输出到 `output/`，补充 identify 日志 |

代码已提交：`main` @ `71513d8`

---

## 四、现阶段总结（按目录看成果）

| 目录 | 本阶段产出 |
|------|-----------|
| `02_MultiFracS/User_solver/InterfaceBond/` | 完整模块（识别、建键、算力、分配、Benchmark 调度、VTK） |
| `03_Development/Design/` | Level0–3 设计文档 |
| `03_Development/Verification/` | Level0–2 + Benchmark1/2 验证报告（5 份） |
| `04_VerificationCases/Benchmark01/` | 7 个 inp + 规格 + 实测输出 |
| `04_VerificationCases/Benchmark02_TetSphere/` | 7 个 inp + 规格 + VTK/日志 |


---

## 五、核心结论

1. **InterfaceBond 核心算法链已打通**：单键力学 → 多键管理 → 面质心表示 → 形函数分配，均有自动化验证用例支撑。  
2. **两套物理 Benchmark 可在无真实 DEM 条件下完成力学自洽验证**，结果与手算一致。  
3. **剩余缺口是真实 FEM-DEM 共生 inp**（`nsph>0`）：用于 M5 端到端和后续算例 1/2，不是算法公式问题。

---

## 六、下一步计划

| 优先级 | 任务 |
|--------|------|
| P0 | 向团队索取/共建最小 FEM-DEM 共生 inp，跑通 M5 Case O 全流程 |
| P1 | 开始第 3 章 §3.2 InterfaceBond 力学模型正文（素材已齐） |
| P2 | Benchmark VTK 进 ParaView 截图，整理进 `06_Results/` |
| P3 | 悬臂梁算例 1a 建模（阶段 2，依赖 InterfaceBond 端到端） |

---

## 七、仍需确认的事项（比上次少）

1. 能否提供带 `nsph>0` 的最小共生 `.inp`？（解锁 M5 端到端）  
2. 论文开发是否继续以 **6.4.80** 为准？  


---

## 八、汇报
1. **回顾**：上次停在「框架通、无 DEM」→ 本周完成算法与物理验证  
2. **展示**：Benchmark-1/2 测试结果表（六项全绿）  
3. **演示**：ParaView 打开 `benchmark2_test1.vtk`（四面体 + 球 + 力箭头）  
4. **说明**：软件验证 vs 物理验证两套体系  
5. **请求**：真实共生 inp + 版本确认  
6. **计划**：第 3 章写作 + M5 端到端

---

## 九、可展示文件

| 文件 | 说明 |
|------|------|
| `04_VerificationCases/Benchmark01/README.md` | Benchmark-1 规格 |
| `04_VerificationCases/Benchmark02_TetSphere/output/benchmark2_test1.vtk` | 3D 可视化 |
| `03_Development/Verification/InterfaceBond_Benchmark2_Verification.md` | 物理验证归档 |
| `03_Development/Verification/InterfaceBond_Level1_Verification.md` | Bond 管理验证 |
| `00_Project/ProjectRoadmap.md` | 全文进度与里程碑 |

---

*文档版本：v1.0 | 2026-07-09*
