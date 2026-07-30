# ADR014 — Contact Loading Framework

**类型：** Architecture Decision Record（Prototype 文档集）  
**状态：** **Accepted (Frozen)** — 2026-07-23  
**日期：** 2026-07-23  
**路径：** `Prototype/docs/ADR014_ContactLoadingFramework.md`

**别名 / 算例代号：** BR1.5（Rigid Plate 为当前实例，非框架全部）

```text
Status: Accepted (Frozen)

Scope:
  Rigid Plate Contact replaces Analytical Wall as the default loading
  framework for Brazilian verification in Prototype.

Evidence:
  Phase 1 / 1.5 PASS (geometry + BodyType)
  Phase 2 PASS (Transmission Chain)
  Phase 3 PASS (BR1-class)

Supersedes:
  Analytical Wall loading for verification purposes
  (retained only as Legacy / Reference Baseline).
```

---

## 工程结论（因果链）

在 **Generator / Identity / Interaction / Solver 全部冻结** 的前提下，仅替换加载模型：

```
Analytical Wall
      │
      ▼
Balance FAIL / Jump FAIL / Convergence FAIL
      │
      ▼  Replace ONLY Loading
Rigid Plate Contact
      │
      ▼
Balance PASS / Jump PASS / Convergence PASS
```

论文可用表述：

> Under an identical computational framework, replacing the analytical wall loading with rigid-body contact loading eliminates the major quasi-static verification failures observed in the Brazilian benchmark.

---

## 验证闭环

```
Phase 1   Geometry / Contact Coverage   → 有没有接触
Phase 2   Transmission Chain            → 有没有传力
Phase 3   BR1-class Static Quality      → 传力质量是否正确
```

---

## 基线命名（统一写法）

| 名称 | 角色 | 说明 |
|------|------|------|
| **BR1-Wall** | Legacy / **Reference Baseline** | 历史解析墙路径；记录 FAIL，不作正确性标准 |
| **BR1.5 Contact** | **Validation Baseline** | 默认巴西验证加载；Phase 2+3 PASS |

禁止再把 BR1-Wall 表述为 “Prototype Correctness Baseline”。

---

## FEM Map 统计规范（永久）

禁止仅用 `sum|fy|` 判断 Mapping 成败（巴西盘界面以横向张力为主，PF→Proxy 常以 **Fx** 为主）。

**必须输出：**

```
FEM map:  sum|Fx|  sum|Fy|  sum|Fz|  sum|F|
```

可选：`peak|Fy|`、`peak|F|`。Phase 2 曾见 `sum|fy|≪sum|F|`，属口径问题，非映射失效。

---

## 一句话目标

> **BR1.5 不是一个新的验证算例，而是 Prototype 从「解析边界加载」迁移到「统一接触加载框架」的建模决策。**

将边界加载由 Analytical Wall 升级为统一 **Contact Loading Framework**，为后续 Brazilian、Rolling Cutter 等全部验证算例提供一致的加载机制。

重点不是「巴西盘怎么压」，而是：**以后所有加载都走 Contact。**

---

## 目的

| 不是 | 是 |
|------|-----|
| 仅为巴西劈裂换加载方式 | 建立可复用的 Rigid Body → Contact → Specimen 框架 |
| 继续调 Wall 的 kn / 半角 / 阻尼 | 在 Freeze v0.2 架构上更换 **Input 加载几何与接触路径** |

---

## 适用范围

**当前实例：** Brazilian（上下刚板）

**以后共用同一框架：**

```
Brazilian → Compression → Rolling Cutter → Impact
```

统一形态：

```
Rigid Body
    ↓
Contact
    ↓
Specimen
```

---

## 冻结与唯一变化（相对 Freeze v0.2）

### 不允许变化

```
Generator
Identity
Interaction
SYNC
Bond
Mapping
Proxy / Free
```

全部冻结（ADR010–012、ADR005 不变）。

### 唯一变化（Input / 边界建模）

```
Upper Plate
   Disk
Lower Plate
```

代替：

```
Analytical Wall (Top / Bottom)
```

---

## 求解流程（SYNC 不改）

```
Rigid Plate
    ↓
Contact Detection
    ↓
Contact Force
    ↓
FEM Node
    ↓
Proxy
    ↓
Free
    ↓
Proxy
    ↓
FEM
    ↓
Rigid Plate
```

**ADR005 SYNC / Mapping 时序完全不改。**

---

## 为什么值得升级

1. **更符合验收：** 滚刀破岩本质是 Rigid Contact，不是解析 Wall。  
2. **路径统一：** Brazilian = Plate→Rock；Rolling = Cutter→Rock。  
3. **更真实：** 工业显式软件巴西劈裂常用刚板，而非解析墙。  
4. **避开 Wall 特有问题：** 当前 Momentum / Reaction / Jump 等多与 Analytical Wall↔Specimen 路径相关；统一 Contact 后左右对称路径更清晰。

---

## 本决策明确不讨论

下列全部 **以后再定**（不在 ADR014 锁定）：

```
Plate Material
Plate Mesh Density
Penalty 参数
摩擦
Plate Thickness
具体接触算法细节
```

现在只决定：**加载框架升级。**

---

## 与 BR1(Wall) 的关系

| 项 | 处置 |
|----|------|
| BR1 Analytical Wall + Global | **Legacy Baseline**（Generator 验证使命已完成） |
| 不再大量投入 | 接触角 / 阻尼 / 罚刚度调参 |
| BR1.5 / ADR014 | Contact Framework 的首个落地实例（刚板） |

---

## 后续路线

```
BR1（Legacy Wall）+ Global  ✓ Generator Freeze
        │
        ▼
BR1.5 / ADR014（Contact Loading Framework）
        │
        ▼
BR2（Elastic Verification）
        │
        ▼
BR3（Brazilian Failure）
        │
        ▼
Rolling Cutter
```

---

## 状态机

```
Proposed → Accepted（2026-07-23）
Accepted →（单独“进入执行模式”）→ 按下述实施顺序落地
```

**当前：Accepted。实现须另行下令；禁止借实现之机大改 Solver。**

---

## 冻结约束（Accepted 附加）

### Freeze A — 仅替换加载对象，不改变受载路径

> ADR014 的实现目标是**替换加载实体（Wall → Rigid Contact Body）**，而不是改变试样内部受力路径。

要求：

- Contact → FEM 的入口保持一致（或明确记录新的统一入口）。
- FEM → Proxy → Free → Proxy → FEM 的内部传递链保持不变。
- 不允许为了适配刚板而修改 Mapping、Bond 或 SYNC。

一句话：

> **Plate replaces Wall; internal coupling pipeline remains unchanged.**

### Freeze B — 几何与接触分离

ADR014 **只负责**：

- 刚板几何；
- 刚板与试样建立接触。

ADR014 **不负责**（留给后续验证任务）：

- Plate 材料标定；
- Contact 参数优化；
- 摩擦模型；
- Penalty 调参；
- 动态阻尼。

避免 ADR014 演变成“万能接触 ADR”。

---

## Accepted 后实施顺序

```
Phase 1（PASS）
  disk_br15.geo / .msh
        │
        ▼
Phase 1.5（PASS）
  BodyType + specimen Global packing（无 Contact）
        │
        ▼
Phase 2（PASS，冻结）
  Plate–Specimen Contact + Transmission Chain
  Geometry Probe = auxiliary；formal gate = PF / DEM internal / balance / drift
        │
        ▼
Phase 3（PASS）
  Contact 加载下 BR1 类收敛 / 位移连续性 / residual ≪ 2%
  FEM map：应用 |F| 或分量统计，不宜仅 |fy|
```

原则：**不要一上来写 Contact。** 先几何，再 BodyType，再 Contact，再传力链，再收敛。

---

## Phase 2 冻结结论

> **Conclusion:** The Phase 2 benchmark successfully verifies the existence of a continuous force-transmission path under rigid-plate contact loading. External loads are transferred from the rigid plate through contact interactions into both FEM and DEM regions, transmitted across the PF interface, propagated within the DEM domain, and mapped back to the FEM domain while maintaining global reaction equilibrium. Therefore, the prototype satisfies the Phase 2 transmission-chain acceptance criteria and is ready to proceed to Phase 3 convergence verification.

实测摘要（`Result/BR1_5/phase2_contact_check.txt`）：

| Item | Result | Gate |
|------|--------|------|
| Geometry Probe | FEM/DEM both hit, geom_warn=0 | auxiliary |
| Plate / Contact | Fp = Fc ≈ 5.41e8 | PASS |
| PF force | peak ≈ 12.7 > 1e-3 | PASS |
| DEM internal (FF) | peak ≈ 1.1e4 | PASS |
| Balance residual | ≈ 0.01% ≪ 5% | PASS |
| FEM map \|proxy fy\| | ~1.6e-5 (nonzero) | 口径遗留；见「FEM Map 统计规范」 |

论文表述建议：Geometry Probe 只证明刚板同时接触 FEM 与 DEM；共生正确性由 Transmission Chain（PF、DEM 内力、全局反力平衡）建立。

---

## Phase 3 冻结结论

> Under rigid-plate contact loading, the BR1-class quasi-static gates that failed with analytical walls (convergence, reaction balance, interface displacement continuity) are satisfied without changing Generator / Identity / Interaction / Solver.

| Gate | BR1-Wall (Reference) | BR1.5 Contact (Validation) |
|------|----------------------|----------------------------|
| Converged | FAIL | PASS |
| Balance | FAIL | PASS（residual ≈ 0.0068%） |
| Interface continuity | FAIL | PASS（gap_u/u_span ≈ 0） |
| VERDICT | FAIL | **PASS** |

证据：`Result/BR1_5/phase3_br1_check.txt`、`BR1.5_Phase3_Report.md`。

---

## 冻结后建议工作

0. **`dt × h` 小规模扫描：已完成** — 见 `Result/BR1_5/scan/SCAN_dt_h_Report.md`  
1. **ADR015 — Default Loading Architecture：已冻结** — `docs/ADR015_DefaultLoadingArchitecture.md`  
2. BR2 迁移（复用 ADR015 默认加载入口）

---

## 设计原则（必须遵守）

> **Rigid Body participates in contact only, not in symbiotic coupling.**

刚体仅参与 Contact Framework，**不参与** Sphere、Bond、Identity、Mapping。

一句话配套：

> **Plate replaces Wall; internal coupling pipeline remains unchanged.**（Freeze A）

---

## Gmsh 五体建模（Phase 1 冻结形式）

```
Physical 1  RightFEM
Physical 2  DEM Strip   （geo 名 DEMVoid，同义）
Physical 3  LeftFEM
Physical 4  Bottom Plate
Physical 5  Top Plate
```

```
        Physical 5 Top Plate     ← Tet，No Sphere
              （微小间隙）
        Specimen 1/2/3
              （微小间隙）
        Physical 4 Bottom Plate  ← Tet，No Sphere
```

### Sphere 只属于试样

```
Specimen
 ├── Global Sphere
 ├── Proxy
 └── Free

Rigid Plate
 ├── Tet
 └── No Sphere   ← 永远禁止给板布球
```

给板布球会引入 PP/PF/FF、Plate-Sphere Contact 等，**污染架构，禁止。**

### BodyType 独立于 Physical ID（Freeze C）

导入后立刻映射，求解器**禁止** `if (physical==4)`：

```
Physical 1,2,3 → BODY_SPECIMEN
Physical 4,5   → BODY_RIGID
（将来 Physical 6 = Cutter 等 → 仍是 BODY_RIGID）
```

### ContactBody（Contact 层抽象）

Contact **不关心 Physical**，只关心 ContactBody：

```
TopPlate / BottomPlate / Cutter / Hammer  →  RigidBody
Specimen                                 →  DeformableBody

RigidBody → Contact → DeformableBody
```

Contact Solver 统一写上述路径；滚刀/压头/落锤全部是 `RigidBody`，框架不改。

### 有 Tet ≠ FEM 求解

板划 Tet 仅用于导入、接触搜索、RigidBody 接口。

### Prototype 分层（干净栈）

```
Geometry (Gmsh)
        │
        ▼
Continuous Domain (ADR010)
        │
        ▼
Sphere Generation
        │
        ▼
Identity (ADR011)
        │
        ▼
Interaction (ADR012)
        │
        ▼
Solver (ADR005)
        │
        ▼
Contact Framework (ADR014)
```

Generator / Identity / Bond 与 Contact **不得混责**。

---

## 相关

- `FREEZE_v0.2_ARCHITECTURE.md`
- `GATE_G0_GeneratorRegression.md`
- `Result/BR1_5/phase1_geometry_check.txt`（Phase 1 PASS）
- `Result/BR1_5/phase15_bodytype_check.txt`（Phase 1.5 PASS）
- `Result/BR1_5/phase2_contact_check.txt`（Phase 2 Transmission Chain PASS）
- `Result/BR1_5/BR1.5_Phase2_Report.md`
- `Result/BR1_5/phase3_br1_check.txt`（Phase 3 BR1-class PASS）
- `Result/BR1_5/BR1.5_Phase3_Report.md`
- `Result/BR1_5/scan/SCAN_dt_h_Report.md`
- `docs/ADR015_DefaultLoadingArchitecture.md`（默认加载架构；与本 ADR 分工）
- `Result/BR1_3_global/log/COMPARE_Strip_vs_Global.txt`
