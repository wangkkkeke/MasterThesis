# Acceptance Roadmap（控制文档 · 唯一优先级来源）

**Status:** LOCKED（2026-07-16）  
**Source of truth:** 联合协议附件2验收标准（显式 FEM 2.5.1 + 共生耦合 2.6.2）  
**Rule:** 不推翻 Prototype；重排 Benchmark 优先级。Prototype（G/S）原则上不再新增功能。

**Gate（门禁）：** 任何开发前必须能回答：

> 它属于哪一层？服务 Acceptance A 还是 B？

答不出 → 不做。

---

## 1. Layers

```
Foundation          → FEM Solver 可信吗？
        │
        ▼
Prototype           → 共生算法能跑吗？（已 FROZEN）
        │
        ▼
Benchmark           → 与已有方法一致吗？（三模型对照）
        │
        ▼
Acceptance
   ├── A  Explicit FEM
   └── B  Symbiotic DEM / Fracture
```

| Layer | Question | Status |
|-------|----------|--------|
| **Foundation** | FEM Solver 可信吗？ | **COMPLETED / FROZEN**：F0/F1/F2/F2.5/F2.6/F3 全部 PASS |
| **Prototype** | 共生算法能跑吗？ | G1–G6 / S1–S5 **FROZEN**；**Prototype V2 COMPLETED / FROZEN**：P1/P2/P3.1/P3.2/P4.1/P4.2 全部 PASS（运动学→力学耦合→静态连续→动态连续→单键断裂→网络级失效演化闭环，见 `PROTOTYPE_V2_VERIFICATION_ROADMAP.md`），原则上不加功能；下一步 Engineering Benchmark（B4 Brazilian/B5 Rock Cutter）复用该引擎 |
| **Benchmark** | 与已有方法一致吗？ | 验收级算例做 **三模型对照** |
| **Acceptance** | A / B 硬指标 | 大变形悬臂对标 + 巴西/滚刀 + MxSim |

---

## 2. Acceptance targets（附件硬指标）

### Acceptance A — 显式动力学有限元（2.5.1）

- 显式单元 + 显式积分 + 线弹性验证；多单元类型可拆为 Tet
- 悬臂瞬态、横向冲击、三维实体
- **最大位移 > 截面尺寸 × 2**；相对商业软件（Abaqus Explicit / LS-Dyna 等）**峰值误差 ≤ 10%**
- **顺序不跳步：** F0 → F1 → F2（Baseline vs EB，Foundation 内部）→ Acceptance A（vs Abaqus Explicit，验收阶段，≤10%）→ 再冲位移 > 2H

### Acceptance B — FEM–DEM 共生耦合（2.6.2）

- 同一部件 FEM+DEM；界面虚拟颗粒（Proxy）由 FEM 带动
- 能体现破碎；共生 vs **纯 DEM**，同硬件，偏差 ≤ 20%
- 云图/动画 **MxSim** 可读
- 主算例：**巴西劈裂**、**滚刀破岩（简易）**

---

## 3. Foundation route（Phase-0）

```
Foundation
✔ F0
✔ F1
✔ F2
✔ F2.5
✔ F2.6
✔ F3

Status:
COMPLETED
FROZEN
```

**后续验证活动将默认显式 FEM 核已验证通过，除非对 FEM Solver 本身
（`fem_step` / 内力组装 / 质量矩阵 / 中心差分）引入修改。** 也就是说，
后续 InterfaceBond / DEM / ContactBond / Proxy / Symbiotic Runtime 的
任何调整，**不需要**重新跑 F0–F3。

| ID | Mission | Status |
|----|---------|--------|
| **F0** | Explicit Kernel | PASS / FROZEN（见 `PHASE0_EXPLICIT_FEM.md`） |
| **F1** | Single Tet Elastic vs analytic | PASS / FROZEN |
| **F2** | Pure FEM Cantilever (F2.1 Dynamic + F2.2 vs EB) | **PASS / FROZEN**（Abaqus 对标见下） |
| **F2.5** | Capability Audit（L/H × mesh，剪切锁死能力边界，诊断非 Benchmark） | **PASS / FROZEN** |
| **F2.6** | Convergence Audit（settle 判据 vs 全局平衡，收敛判据边界，诊断非 Benchmark） | **PASS / FROZEN** |
| **F3** | Pure FEM Stress Wave（Free-Free 杆 + 速度脉冲；波速/顺序/能量/波形） | **PASS / FROZEN** |
| **F4** | Mohr–Coulomb（接口可接则后置） | Planned |
| **Large Deflection** | 位移 > 2H 验收悬臂 + Abaqus ≤10% | **PASS**（T10 vs C3D10M，peak err 1.47%；见 `Result/F2_LargeDef/report/`） |

详见：`PHASE0_EXPLICIT_FEM.md`

---

## 4. Prototype（冻结）

| Block | Status |
|-------|--------|
| G1–G6 DEM Engine | FROZEN |
| S1–S5 Symbiotic Runtime | FROZEN |

Claim：共生算法能跑。  
**暂停：** 一切新 Prototype 功能（非回归修复）。

详见：`PHASE1_SOLVER_CORE_FROZEN.md` · `PHASE3_SYMBIOTIC.md`

---

## 5. Benchmark 重定义

### 5.1 Method Verification（旧系列 · 非验收终局）

证明「方法能连续 / 能标定 / 能传波」，**不是**附件最终验收算例。

| Legacy ID | Alias | Mission | Status |
|-----------|-------|---------|--------|
| B2 / B2+ | MV-Tension | kn 标定 + 剖面 | PASS / FROZEN；§4.3 成章包装见 `Result/Ch43_TensionRod/` |
| B1 / B1R | MV-Cantilever | 界面连续性（旧 B1 ≠ 下文 B1-Ref） | PASS / FROZEN |
| B3 / B3+ | MV-Wave | 界面传波（+ 波速） | B3 PASS；B3+ 低优先；§4.3 包装含 B3 波图 |

论文/答辩表述：统称 **Method Verification**。

### 5.2 Acceptance Benchmarks（论文主算例 / 验收）

每个验收级算例默认三套，再 Compare：

```
Pure FEM
Pure DEM
Symbiotic
        → Compare（尤其 Symbiotic vs Pure DEM ≤ 20%）
```

| ID | Name | Role | Priority |
|----|------|------|----------|
| **B0** | Pure DEM Reference | 对照底座（纯 DEM） | 随 B4/B5 建 |
| **B1-Ref** | Pure FEM Reference | 对照底座（纯 FEM）；**勿与旧 B1 悬臂混淆** | 随 B4/B5 建 |
| **B4** | Brazilian | 岩石压溃；三模型对照 | **最高（Acceptance B）** |
| **B5** | Rock Cutter | 二维压入。设计：`B5_CUTTER_VERIFICATION_DESIGN.md`。Formal=BLOCKED（等 B4）；B5-E=ALLOWED（`B5E_*`，非正式 PASS） | **高（Acceptance B）· Design FROZEN · Formal BLOCKED · Exploratory ALLOWED** |

> Naming lock: 文档与 Result 目录用 `B1-Ref` / `B0`；旧悬臂继续叫 `B1R`（Method Verification）。

旧 PHASE4 中的 Mode-I（原 B5）改为后置，**不占用**验收 B5 编号。

详见：`PHASE4_BENCHMARK.md`

---

## 6. Current backlog（优先级）

| Priority | Work | Do now? |
|----------|------|---------|
| 5 | F2 Pure FEM Cantilever + Abaqus | **DONE / PASS**（小变形 C3D4，peak err 1.29%） |
| 5 | Large deflection（>2H）+ Abaqus | **DONE / PASS**（T10，peak err 1.47%；`Result/F2_LargeDef/`） |
| 5 | F2.5 / F2.6 / F3 | **全部 DONE**（Foundation COMPLETED / FROZEN） |
| 5 | B4 Brazilian（B0 / B1-Ref / Symbiotic 三模型） | Yes（Acceptance B 主缺口） |
| 4 | B5 Formal（等 B4）；B5-E 探针另线（非正式） | Formal **BLOCKED**；Exploratory **ALLOWED** |
| 2 | F4 Mohr–Coulomb | Later（有接口可接） |
| 2 | MxSim 输出 | 与 B4/B5 **同步** |
| 1 | 新 Prototype 功能 | **暂停** |

---

## 7. Milestone one-liner

> Acceptance A（显式 FEM：小变形 + 大变形 >2H vs Abaqus）**已 PASS 可收口**。Prototype 已证明共生想法可行；距离附件验收，主缺口是 **B：巴西三模型 ≤20% + 滚刀 + MxSim 输出**。

### Status note（2026-09-06）

- 策略 A 巴西验收树 A1–A8：**PASS**（论文并列方法；非 D3 默认形态）。  
- 策略 B / S5 ≤20%：正式同参对照 **另线收尾中**（勿用早期小模型 `BR2_DEM` S5 顶今用）。  
- 论文侧缺口总表：`MasterThesis/00_Project/GapChecklist_2026-09-06.md`。

---

*End ACCEPTANCE_ROADMAP — do not add features outside this map without revising this file first.*
