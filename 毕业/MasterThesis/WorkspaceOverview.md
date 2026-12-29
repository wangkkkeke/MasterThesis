# WorkspaceOverview.md — 工作区认知地图

> 课题：显式动力学有限元-离散元共生耦合方法及验证研究  
> 研究者：王可  
> 实现：**Prototype Solver**（自研）  
> MultiFracS：Reference only（D010）  
> 更新：2026-09-06

---

## 一、项目基本信息

| 项目 | 内容 |
|---|---|
| 论文题目 | 显式动力学有限元-离散元共生耦合方法及验证研究 |
| 研究目标 | 验证「共生思想」本身，而非某平台接口 |
| 实现载体 | Prototype（Pure FEM / 策略A Proxy / 策略B 条带 / 纯 DEM） |
| 架构 | Architecture Freeze v1-rev3 + D010 |
| 课题来源 | 面向迈曦显式动力学的有限元离散元自适应耦合算法研发（联合协议） |
| 预计答辩 | 2027年4月-5月 |
| 缺口清单 | `00_Project/GapChecklist_2026-09-06.md` |

---

## 二、目录职责

| 目录 | 状态 | 说明 |
|---|---|---|
| `00_Project` | 现行 | 规划、WBS、Roadmap |
| `01_KnowledgeBase` | 现行 | 文献、开题、聊天记录 |
| `02_MultiFracS` | **参考** | 源码/INP 经验；不参与当前编译运行 |
| `03_Development/Prototype` | **现行开发** | FEM / DEM / Constraint / Packing / Bond |
| `03_Development/Archive` | 历史 | InterfaceBond 等迁移说明 |
| `03_Development/Design` | 现行 | Architecture Freeze 等 |
| `04_VerificationCases` | 过渡 | 旧 MultiFracS Benchmark 保留；新算例跟 Prototype |
| `05_Research` | 现行 | 理论；InterfaceBond 表述逐步改为 BPM |
| `06_Results` / `07_Thesis` | 现行 | 结果与正文 |
| `08_AIWorkspace` | 现行 | 决策 D010、CursorRules（待对齐 Prototype） |

---

## 三、开发主线（D010 + Canonical Alignment）

**实现：** `毕业/Algorithm/Prototype`  
**论文：** 本仓库  
**对齐：** `00_Project/Canonical_Alignment.md`

```
Phase 0  Freeze + Case01–03 … Done
Phase 1  Pure FEM 悬臂 vs Abaqus … PASS
Phase 2–4  Packing / Mapping / BPM 断裂 … 可用
Phase 5  拉伸有包装；策略A巴西 PASS；策略B/S5 另线；Mode-I/效能未做
```

---

## 四、AI 读取顺序（强制）

1. `00_Project/Canonical_Alignment.md`  
2. `08_AIWorkspace/Decisions/决策记录.md` → **D010**  
3. `毕业/Algorithm/AlgorithmSpecification_v1.0.md`  
4. `03_Development/Design/Architecture_Freeze_v1.md`  
5. 再读算例 / 编码任务（编码只在 Algorithm）  

**禁止**默认去找 CPUCORE / User_solver；**禁止**在 MasterThesis 新建平行 C 原型。
