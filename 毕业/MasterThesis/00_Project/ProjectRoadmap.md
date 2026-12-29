# ProjectRoadmap.md — 论文完成路线图

> 课题：显式动力学有限元-离散元共生耦合方法及验证研究  
> 更新：2026-09-06 | 版本：v2.1（相对 v2.0 刷新算法状态；D010 仍有效）  
> 实现：Prototype Solver（MultiFracS = Reference only）  
> 缺口清单：`00_Project/GapChecklist_2026-09-06.md`

---

## 一、总体逻辑

```
开题（已完成）+ 文献
        ↓
D010 + Architecture Freeze + Canonical Alignment
        ↓
实现：毕业/Algorithm/Prototype
论文：MasterThesis（WBS / 章节 / 图表）
        ↓
结果入库 → 正文 → 答辩（2027-04~05）
```

源码只在 Algorithm；MasterThesis 不平行写求解器。  
对齐：`00_Project/Canonical_Alignment.md`。

---

## 二、时间轴（修订）

```
2026-07  Architecture + Prototype v0.1；D010
2026-08  悬臂 Acceptance A PASS；拉伸杆包装；策略 B 条带推进
2026-09  策略 A 巴西 A1–A8 PASS；策略 B / S5≤20%（另线收尾中）
2026-10  论文成章：策略 B 巴西 + 效能；Mode-I 启动
2026-11~12 Mode-I + 敏感性；第3–5章正文
2027-01  效能收口 + 第5章
2027-02~03 全文 / 查重
2027-04~05 答辩
```

---

## 三、开发 Phase（代码在 Algorithm）

| Phase | 内容 | 对应论文 | Algorithm 状态（2026-09-06） |
|-------|------|----------|------------------------------|
| 0 | Freeze / D010 / Alignment | Ch3 架构 | **Done** |
| 1 | Pure FEM + 悬臂 | §4.2 | **PASS**（小变形 + 大位移>2H vs Abaqus ≤10%） |
| 2 | 布球 / 分类 / Mask | §3.2 | **可用**（条带 + 策略 A 全盘） |
| 3 | Mapping / Proxy / PF | §3.3 | **可用**（策略 A Proxy；策略 B Projection/条带） |
| 4 | BPM 键与断裂 | §3.4 | **可用**（断键 / Crack VTK / 贯通门） |
| 5a | 拉伸杆 | §4.3 | **有结果包装**（`Result/Ch43_*` 等） |
| 5b | 巴西策略 A | 方法并列章 | **A1–A8 PASS**（`BR2_IRAZU_*`） |
| 5c | 巴西策略 B（D3） | §5.2 主叙事 | **条带断裂已有**；**S5≤20% 正式对照另线收尾** |
| 5d | Mode-I | §5.3 | **未做** |
| 5e | 效能 R1 | §5.4 | **未系统做** |

术语：Proxy ≡ CONSTRAINED。  
策略：A = 全盘布球+FEM 区 Proxy；B = 条带共生（D3 默认）。

---

## 四、历史路线（已终止实现）

旧：InterfaceBond 模块 → MultiFracS Benchmark。  
见 `03_Development/Archive/README.md`。

---

## 五、里程碑

| ID | 含义 | 状态 |
|----|------|------|
| M0 | D010 + Freeze + v0.1 Case01–03 | **完成** |
| M1 | Pure FEM 悬臂 vs Abaqus | **完成** |
| M2 | 布球 / 分类 / 论文图 | 算法有；**论文图待绘** |
| M3 | 拉伸杆共生连续响应 | **算法/包装基本有；正文待写** |
| M4a | 巴西策略 A 贯通+峰后 | **完成（验收树）** |
| M4b | 巴西策略 B + vs 纯 DEM ≤20% | **另线进行中** |
| M5 | Mode-I + 效能 | **未完成** |

旧「InterfaceBond Level M1–M5」作废。
