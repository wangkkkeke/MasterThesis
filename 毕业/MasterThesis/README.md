# 显式动力学 FEM–DEM 共生耦合（硕士论文工作区）

**题目：** 显式动力学有限元-离散元共生耦合方法及验证研究  
**实现载体：** 自研 **Prototype Solver**（C）  
**决策依据：** D010（`08_AIWorkspace/Decisions/决策记录.md`）  
**架构冻结：** `03_Development/Design/Architecture_Freeze_v1.md`（v1-rev3）

---

本项目研究显式动力学 FEM–DEM 共生耦合机制，采用自研 Prototype 验证核心算法。  
**MultiFracS 仅作为早期理论验证和工程参考平台，不作为当前实现依赖。**

---

## 当前物理图景（冻结）

1. 模拟前 **全域布球**  
2. `point-in-tet` / 区域 → **CONSTRAINED**（固结球） / **FREE**（自由球）  
3. 开裂区四面体可 **inactive**  
4. 球–球 **BPM Bond** 传力；固结球力回传 FEM 节点  
5. 工作拆分：显式 FEM + DEM；耦合 = 插值 + 力回传  

---

## 快速导航

| 需求 | 入口 |
|------|------|
| **与 Algorithm 对齐** | `00_Project/Canonical_Alignment.md` |
| **当前缺口（2026-09）** | `00_Project/GapChecklist_2026-09-06.md` |
| **路线图** | `00_Project/ProjectRoadmap.md` |
| **实现源码（Canonical）** | `毕业/Algorithm/Prototype/` |
| 架构决策 D010 | `08_AIWorkspace/Decisions/决策记录.md` |
| 架构冻结 | `03_Development/Design/Architecture_Freeze_v1.md` |
| Prototype 设计摘要 | `03_Development/Prototype/Design/` |
| 论文 WBS / 算例命名 | `00_Project/开题工作/论文WBS工作分解表.md` |
| 路线图 | `00_Project/ProjectRoadmap.md` |
| 缺口清单 | `00_Project/GapChecklist_2026-09-06.md` |
| 历史 MultiFracS 参考 | `02_MultiFracS/`（Runtime dependency: **NO**） |
| InterfaceBond 历史实现 | `03_Development/Archive/` |
| 文献 | `01_KnowledgeBase/` |
| 论文写作 | `00_Project/` + `07_Thesis/` |

---

## 目录结构

```
MasterThesis/
├── 00_Project/           # 规划、WBS、进度
├── 01_KnowledgeBase/     # 文献与外部知识
├── 02_MultiFracS/        # 参考平台（非运行依赖）
├── 03_Development/
│   ├── Design/           # 架构冻结等
│   ├── Prototype/        # ★ 当前实现与设计
│   ├── Archive/          # 历史 InterfaceBond / MultiFracS 耦合实现
│   ├── Issues/           # 历史 Issue（多数已冻结）
│   └── Verification/     # 历史验证报告
├── 04_VerificationCases/ # 验证算例（逐步迁至 Prototype）
├── 05_Research/          # 理论与公式
├── 06_Results/           # 结果
├── 07_Thesis/            # 论文正文
├── 08_AIWorkspace/       # AI 规范与决策
└── 09_Log/               # 日志
```
