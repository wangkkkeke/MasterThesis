# RN011（Energy Audit）最终结论

**状态：** CLOSED — Phase 1 完成（2026-07-22）  
**范围：** 显式 FEM–DEM 共生耦合中的**能量一致性**（Energy Consistency）  
**详细日志：** `RN-011_ENERGY_AUDIT.md`  
**时间层规格：** `CouplingAlgorithm_v2.md` / `docs/ADR005_CouplingTimeSynchronization.md`

---

## 一句话结论

BR1 五个数量级的能量爆炸，**不是**材料参数、Wall Contact、Packing、InterfaceBond 力公式或 FEM 内核问题，而是 **Proxy→FEM 一拍滞后** 在离散时间层上造成的**数值造能**；采用 **同步力传递（Synchronous Coupling）** 可消除 Energy Birth。

---

## 排除项（已证伪）

| 候选原因 | 阶段 | 结论 |
|----------|------|------|
| Wall Contact 单位/实现 | RN011-E, F′ | 记账闭合；非主因 |
| Packing / 几何 | RN011-B, D | 非五数量级差来源 |
| Mapping 数学（\(F_i=N_i F_p\)） | RN011-H, J1 | 空间映射 PASS；`P_map ≡ P_proxy` |
| FEM Solver | RN011-I | 纯 FEM 稳定 |
| Bond 力公式 / AR | RN011-F, H | 调用序列无双重积分 |
| 阻尼 / kn / dt 调参 | 全程约束 | 禁止作为主修复路径 |

---

## 确认项（根因）

**机制：** Bond 在步 \(n\) 产生 \(F^n\)，LAG 路径下 FEM 在步 \(n+1\) 以 \(v^{n+1}\) 消费 → 离散意义下 \(W = F^n \cdot v^{n+1}\Delta t\) 引入人工能量。

**证据链：**

```
RN011-E   → Wall 做功路径定位
RN011-F′  → 排除 Wall 本身
RN011-H   → 排除 Mapping 数学错误
RN011-I   → 排除 FEM Solver
RN011-J   → 定位一拍滞后（Fⁿ·vⁿ⁺¹ 符号翻转）
RN011-K   → 同步消费实验：因果成立
```

| 实验 | LAG (K0) | SYNC (K1) |
|------|----------|-----------|
| J3 最小模型 max E | ~5.46×10⁷ EXPLODE | ~3.15×10⁻³ BOUNDED |
| BR1.3 SYNC max ke_tot | — | ~0.41（无 Energy Birth） |

---

## 解决方案（已冻结设计）

**策略：** 同步时间层力传递 — Bond\(^n\) → Map\(^n\) → FEM 同层消费（见 `CouplingAlgorithm_v2.md`）。

**实现：** `coupling_step()` + `COUPLING_TIME_LAG` / `COUPLING_TIME_SYNC` 开关；库默认暂为 LAG，验证算例显式启用 SYNC。

**论文表述（建议）：**

> 针对显式动力学 FEM–DEM 共生耦合中 Proxy 反力映射存在时间层错位的问题，提出同步时间层力传递策略，避免耦合界面人工能量积累。

不写“修 bug”；写**算法改进**。

---

## RN011 完成定义

以下目标**已全部达成**：

1. 定位第一份异常能量的产生层（Time Layer）
2. 排除参数/Wall/Packing/Mapping/FEM/Bond 作为主因
3. 提出并实验验证 SYNC 策略（J3 + BR1 Energy Birth）
4. 冻结 `CouplingAlgorithm_v2` 与 ADR005

---

## 明确不在 RN011 范围内

RN011 **不负责**、后续文档**不再讨论**：

- Reaction 平衡（\(R_\mathrm{top} \approx R_\mathrm{bot}\)）
- 界面位移/速度/应力连续性
- Brazilian 应力场（\(\sigma_{xx}, \sigma_{yy}, \sigma_1, \sigma_3\)）
- 裂纹起裂与扩展

上述问题归入 **BR2 Load Path Verification** 及之后阶段（见 `BR2_LoadPathVerification.md`）。

---

## 项目阶段位置

```
P0  架构                         √ Frozen
P1  Proxy                        √ Frozen
P2  Bond                         √ Frozen
P3  Mapping                      √ Frozen
P4  Coupling Time Synchronization √ Frozen  ← RN011 收口
────────────────────────────────────────────
P5  Brazilian Verification
      ├── BR2  Load Path          ← 当前
      ├── BR3  Mechanical
      ├── BR4  Benchmark
      └── BR5  Fracture
```

### 项目管理冻结原则（P4 之后）

> **P4 以后任何问题，默认不是算法问题，而是验证问题。**

任何人提出「是不是 Proxy / Bond / Mapping 有问题？」时，第一反应不是改代码，而是：

> **请先证明是哪一级 Load Path 丢失。**

BR2-A 驱动**只能观察，不能修复**；发现掉载 → 报告层级 → 结束，禁止边审计边改求解器。

---

## 引用说明

组会、答辩、论文 Method/Validation 可直接引用本页结论；细节实验数据见 `RN011_K_report.md` 与各 `Result/RN011_*` 输出。**无需再回头展开 Energy Birth 讨论。**
