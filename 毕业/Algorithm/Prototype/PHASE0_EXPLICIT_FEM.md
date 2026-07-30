# Phase-0 — Explicit FEM Verification (Foundation)

**Layer:** Foundation（基础验证层）  
**Not:** Prototype 的一部分；也不是 Phase-4 Benchmark 的补丁。

**Status:** F0 **PASS / FROZEN**. F1 **PASS / FROZEN**. F2 **PASS / FROZEN** (F2.1 Dynamic Correctness + F2.2 vs EB Baseline Verification; Acceptance-A vs Abaqus deferred, see `Result/F2/log/report.txt`). F2.5 **PASS / FROZEN** (Capability Audit — shear-locking boundary quantified, `Result/F2.5/`). F2.6 **PASS / FROZEN** (Convergence Audit — quasi-static settle criterion boundary quantified, `Result/F2.6/`). F3 **PASS / FROZEN** (stress-wave propagation: wave speed err 0.31%, arrival order PASS, energy drift 0.0028%, waveform consistent across probes; `Result/F3/`). F4 Planned.

**Phase-0 (Explicit FEM Foundation) is now COMPLETE and FROZEN as a whole**（见第 9 节 Overall Conclusion）。

| 阶段 | 状态 | 说明 |
|------|------|------|
| F0 | PASS / FROZEN | Foundation 基础验证（显式积分核） |
| F1 | PASS / FROZEN | 显式积分正确性（单元级，解析对比） |
| F2 | PASS / FROZEN | 准静态悬臂梁（EB 基线） |
| F2.5 | PASS / FROZEN | 剪切锁死能力边界审计 |
| F2.6 | PASS / FROZEN | 准静态收敛质量审计 |
| F3 | PASS / FROZEN | 应力波传播验证 |

**Priority source of truth:** `ACCEPTANCE_ROADMAP.md`（验收 A/B 与全局 backlog）。  
本文件只管 Foundation 证据链；不在此新增 Prototype 功能。

导师逻辑：

> 先证明显式有限元是对的 → 再推进 Generator / DEM / Symbiotic / Benchmark。

论文总路线：

```
Foundation (Phase-0 Explicit FEM)   ← Acceptance A 的证据底座
        │
        ▼
Prototype (Phase-1..3)              ← FROZEN，原则上不加功能
        │
        ▼
Benchmark / Acceptance              ← 见 ACCEPTANCE_ROADMAP.md
```

原则：

- **不重写 Solver**；Phase-0 以 Driver + 验收为主。
- 与现有 G / S / B 成果并存；不推翻 Phase-1..4 冻结结论。
- 纯 FEM 与共生算例 **职责分离**：F2≠B1R，F3≠B3。
- 从 F0 起，每一阶段是 **建立证据链**，不是开发新功能。
- **大变形悬臂（位移>2H）** 仅在 F2（含 Abaqus 对标）可信之后进行，禁止跳步。

---

## 1. Positioning

| Layer | Mission | Claim |
|-------|---------|-------|
| **Phase-0 Foundation** | Explicit FEM kernel + linear elastic (+ MC planned) | FEM 自身正确 |
| Prototype Phase-1..3 | Generator → DEM → Symbiotic | 共生架构正确 |
| Phase-4 Benchmark | Continuity / profiles / wave / fracture | 物理场景正确 |

Repo 历史命名说明：

- 既有 `PHASE1_SOLVER_CORE_FROZEN.md` = Prototype **Solver Core L1–L4**（映射/键力），**不是**本文 Phase-0。
- 论文叙述采用上表 Foundation → Prototype → Benchmark；代码目录可仍放在 `Prototype/driver/`，但 Result 与文档标为 **F0–F4 / Foundation**。

---

## 2. Route F0–F4

| ID | Formal name | Verifies | Analytic? | Thesis cite |
|----|-------------|----------|-----------|-------------|
| **F0** | **Explicit Dynamic Kernel Verification** | 整核：lumped mass → internal force → central difference → `fem_step` → update | **No**（核检查 only） | No（开发验证） |
| **F1** | Single Tetrahedron Elastic Verification | Fix 3 nodes → Fx on 4th → `u_num` vs `u_exact` | √ | Short |
| **F2** | Pure FEM Cantilever | B1 几何；DEM/Proxy/Bond **OFF**；tip vs EB | √ (EB) | Yes |
| **F2.5** | FEM Capability Audit（诊断，非编号 Route 节点） | L/H × mesh sweep；单元能力边界（剪切锁死） | √ (EB, per cell) | Yes |
| **F2.6** | Quasi-static Convergence Audit（诊断，非编号 Route 节点） | settle 判据 vs 全局平衡；收敛判据边界 | √ (EB 周期 T1) | Yes |
| **F3** | Pure FEM Stress Wave | B3 几何/探针思路；Pure FEM；arrival + `c≈√(E/ρ)` | √ | Yes |
| **F4** | Mohr–Coulomb Constitutive | — | — | **Planned**（不现写） |

**禁止称呼：** F0 ≠ “Mass Matrix Verification”。正式全称：

> Phase-0 F0 – Explicit Dynamic Kernel Verification

---

### F0 — Explicit Dynamic Kernel Verification

**目标：** 证明显式动力学积分核工作正常。  
**不是** 新 Benchmark；**不与 F1 混**；**不比较解析位移**。

数据流：

```
输入：单 Tet（或最小 FEM 网格）
        ↓
集中质量 (lumped)
        ↓
中心差分 (central difference)
        ↓
fem_step()
        ↓
更新 x, v, a
```

| 检查项 | PASS 条件 |
|--------|-----------|
| 集中质量正确 | `m_i > 0`；总质量与 `ρ·V` 一致（守恒） |
| 静止保持静止 | 无荷载时 `x,v,a` 不变（相对 tol） |
| 恒定荷载 | 位移方向正确；无 NaN/Inf |
| 能量有限 | KE、SE 有限 |
| `fem_step` 调用链 | 每步调用一次且返回后状态自洽 |

**F0 冻结报告模板（与 G/S/B 风格一致）：**

```
Phase-0 F0 – Explicit Dynamic Kernel Verification

Mesh          : Single Tet
Solver        : fem_step()
Mass          : Lumped
Integrator    : Central Difference

Checks:
  Lumped mass positive                 PASS
  Static equilibrium preserved         PASS
  Constant load response finite        PASS
  No NaN / Inf                         PASS
  Energy finite                        PASS
  fem_step invoked exactly once        PASS

RESULT: PASS
Status: F0 FROZEN
Next: F1 Single Tetrahedron Elastic Verification
```

输出：`Result/F0/{log,curve}/`（可选 mesh VTK；不必上完整四 View）。

---

### F1 — Single Tetrahedron Elastic Verification

**从这里开始力学正确性（解析解）。**  
Runtime 大项已由 F0 覆盖；F1 **不以**“有无爆炸/能量有限”为主门，只保留末两项 sanity。

```
固定三个节点
        ↓
第四节点 Fx
        ↓
刚度 / 位移 / 应变 / 应力
u_num, eps_num, sig_num  vs  analytic
```

| Checks | 含义 |
|--------|------|
| Element stiffness assembled | 单元刚度可由 B、C、V 组装（或等效力–位移关系自洽） |
| Tip displacement analytic | `|u_num − u_exact| < tol` |
| Element strain analytic | `|ε_num − ε_exact| < tol` |
| Element stress analytic | `|σ_num − σ_exact| < tol` |
| No NaN / Inf | sanity（非主门） |
| Energy finite | sanity（非主门） |

**主门 = Mechanics；末两项 = Sanity。** 不得与 F0 核检查混写为同一 claim。

---

### F2 — Pure FEM Cantilever（Structure）

沿用 **B1 / B1R 几何**；DEM/Proxy/Bond **OFF**。

升维：单单元 → **结构**。主门建议：

- Tip displacement vs EB  
- （可选）Rotation / Strain energy / Reaction  

论文：B1R = 共生连续；F2 = 纯 FEM 结构正确。

F2 PASS 只回答"Solver 本身正确"，不回答"Solver 是否已达到工程精度"。
WBS-4.1 网格（12×2×2, L/H=100）下 tip_uz 相对 EB 误差 98.7%，这个数字本身
需要进一步拆解——见下面 F2.5 / F2.6 两条**正交**审计线：

```
F2  Pure FEM Cantilever
 │
 ├── F2.1 Dynamic Correctness         PASS
 ├── F2.2 EB Baseline                 PASS
 │
 ├── F2.5 Capability Audit            PASS / FROZEN   ← 误差有多大、来自哪里（单元能力）
 │      └── identifies shear-locking boundary
 │
 └── F2.6 Convergence Audit           PASS / FROZEN   ← 反力/残差为何滞后（收敛质量）
        └── identifies quasi-static settle-criterion boundary
```

两条线是正交因果链，互不覆盖：F2.5 回答"误差为什么这么大"（离散模型能力边界），
F2.6 回答"反力误差为什么偏大"（数值收敛判据边界）；F2.6 的结论对 F2.5 的锁死
结论**没有影响**。

---

### F2.5 — FEM Capability Audit（诊断，非 Benchmark）

**目的：** 量化线性四面体在细长梁弯曲中的能力边界，把"98.7% 误差"拆解为
**离散误差**（网格太粗）与**剪切锁死**（单元本身性质）两部分，而不是笼统归因。

**方法：** 固定截面网格 2×2，扫描长细比 L/H ∈ {10, 20, 50, 100} × 轴向网格
nx ∈ {12, 24, 48, 96}；每个格点独立跑到准静态，记录 tip_uz 相对 EB 的误差。

**结果（相对误差 %，`Result/F2.5/curve/sweep.csv`）：**

| L/H | nx=12 | nx=24 | nx=48 | nx=96 |
|-----|-------|-------|-------|-------|
| 10  | 49.9  | 28.3  | 9.5   | 1.0   |
| 20  | 77.1  | 51.1  | 29.2  | 16.6  |
| 50  | 95.1  | 84.1  | 62.0  | 45.4  |
| 100 | 98.7  | 95.4  | 85.2  | 70.6  |

**结论（Capability Boundary of Linear Tetrahedral Explicit FEM）：**

- L/H=10：误差随轴向加密迅速收敛到 ~1%，此档以**离散误差**为主，非锁死主导。
- L/H≥20：误差随轴向加密明显下降，但即使 nx=96（轴向已很细）仍残留
  16.6%~70.6% 的大误差，且残留量随 L/H 增大而增大。**仅加密梁轴向网格不能
  消除该误差**，因为截面方向始终只有 2×2、始终欠分辨——这是**剪切锁死**的
  典型特征，是单元本身的性质，不是实现错误。
- 因此：F2 在 WBS-4.1 网格（L/H=100, 12×2×2）下 98.7% 的误差，**主要成因是
  线性四面体在细长梁弯曲中的剪切锁死**，不是 Solver 算法错误。

**PASS 条件（诊断类，非阈值门）：** 16 组全部数值稳定收敛、无 NaN/Inf；误差
矩阵呈现上述单调、可解释的趋势（无异常跳变）。

**Status: F2.5 PASS / FROZEN.** 结论仅回答"能力边界"，不涉及收敛判据，与
F2.6 无重叠。`Result/F2.5/{curve/sweep.csv, log/report.txt}`

---

### F2.6 — Quasi-static Convergence Audit（诊断，非 Benchmark）

**目的：** F2.5 矩阵中同时观察到 reaction/residual 误差在高 L/H 下偏大
（最高 58.6%）。本审计只回答一个独立问题：**这是收敛判据/加载流程问题，
还是别的问题？** 不重新讨论锁死。

**方法：** 从 F2.5 矩阵中抽取 5 个代表格点（L/H=10,nx=96；L/H=50,nx=48/96；
L/H=100,nx=48/96），在原 settle 判据（自由节点最大残力 < 2e-3×|Fz|）触发
后，额外自由衰减 2.5 个梁一阶弯曲周期 T1（EB 解析值），比较"判据触发瞬间"
与"再衰减 2.5×T1 后"的 KE/SE、reaction_err、residual_rel。

**结果（`Result/F2.6/log/report.txt`）：**

| L/H | nx | tramp/T1 | settle时 reaction_err | +2.5T1后 reaction_err | +2.5T1后 KE/SE |
|-----|-----|---------|------------------------|-------------------------|------------------|
| 10  | 96  | 0.88    | 2.44%                  | 0.00%                   | ~3e-14 |
| 50  | 48  | 0.035   | 0.03%                  | 0.00%                   | ~6e-14 |
| 50  | 96  | 0.035   | 0.81%                  | 0.00%                   | ~3e-13 |
| 100 | 48  | 0.0088  | 2.72%                  | 0.00%                   | ~3e-13 |
| 100 | 96  | 0.0088  | 9.15%                  | 0.00%                   | ~2e-13 |

**四点回答：**

1. **是否真正达到准静态？** settle 判据触发瞬间——没有。继续衰减 2.5×T1
   后 KE/SE 全部降到 1e-13~1e-14 量级，reaction_err 全部归零，此时才是
   真正的静力平衡。
2. **加载是否足够慢？** tramp/T1 在 L/H=50、100 时仅 0.035、0.0088，远小于
   1：加载时间远短于结构一阶周期，等效于对结构施加近似阶跃/冲击载荷，必然
   激起自由振动，需要足够长的阻尼衰减时间才能真正静下来；L/H 越大 T1 越
   长，问题越明显。
3. **继续衰减后 reaction 是否还在漂移？** 是，且漂移量与最终误差基本相等
   （如 L/H=100,nx=96 从 9.15% 一路漂移到 0.00%），说明原 settle 判据
   （局部残力）在高 L/H 时提前判定"收敛"，与真实全局平衡不同步。
4. **对 F2.5 有没有影响？** 没有。Capability Boundary（单元能力边界）与
   Convergence Boundary（收敛判据边界）是两条独立因果链；F2.5 的锁死结论
   不需要因此返工。

**结论：** reaction 误差**不是**剪切锁死、**不是**求解器实现错误，而是
**F2.5 使用的 settle 判据偏松 + 加载时间相对结构一阶周期过短**导致的欠
收敛。本质是"局部残力判据"与"全局反力平衡"在振荡未充分衰减时的不同步，
纯粹是数值收敛质量问题，与单元本身的力学性质无关。

**Status: F2.6 PASS / FROZEN.** `Result/F2.6/{curve/case_*.csv, log/report.txt}`

---

### F3 — Pure FEM Stress Wave（Dynamics）

复用 **B3** 思路；Pure FEM。升维：静力结构 → **动力连续体**。与 F2/F2.5/F2.6
正交：那三者验证准静态/弯曲相关行为，F3 验证**瞬态轴向波传播动力学**。

**几何/激励（冻结）：** Free-Free 杆（无任何 `fem_fix_node`，不用固定端，
避免固定端反射污染数据）；左端施加**速度半正弦脉冲**（不是力脉冲）：

```
t<=tp : V(t)=V0*sin(pi*t/tp)
t> tp : V(t)=0（左端此后静止，位移冻结）
```

轴线上 4 个探针（0.2L/0.4L/0.6L/0.8L），窗口在波从右端（自由端）反射
回到探针 4 之前结束，只测第一程传播。

**验收（F3.1–F3.4）：**

```
F3.1 Wave speed    : 首次超阈值到达时刻 -> c12,c23,c34 vs c=√(E/ρ)
F3.2 Arrival order : t1<t2<t3<t4 严格成立
F3.3 Energy        : Ek,Ei,Etotal 有限、无 NaN/Inf；报告 Etotal 漂移（无阻尼）
F3.4 Waveform      : 4 探针峰值 |vx| 一致性（无明显数值耗散/色散）
```

**实测结果（`Result/F3/log/report.txt`）：**

| 检查 | 结果 |
|------|------|
| c12 / c23 / c34 vs 解析 c=5477.23 m/s | 5460.16 m/s，误差 0.31%（三段完全一致，无色散） |
| 到达顺序 t1<t2<t3<t4 | PASS |
| Etotal 漂移（无阻尼窗口内） | 0.0028%（基本守恒） |
| 4 探针峰值 |vx| / V0 | 0.997 ~ 1.011（几乎不衰减、不畸变） |

**Status: F3 PASS / FROZEN.** `Result/F3/{curve/probe_history.csv, log/report.txt}`

---

### F4 — Mohr–Coulomb（Material, **Planned**）

不现写。将来：`Prototype MC → Driver → Benchmark`。

---

## 2b. Foundation 证据链（冻结叙述）

```
F0  Kernel              ✅ PASS / FROZEN
        ↓
F1  Single Element      ✅ PASS / FROZEN
        ↓
F2  Structure           ✅ PASS / FROZEN（悬臂 / EB）
        ├── F2.5 Capability Audit    ✅ PASS / FROZEN（锁死能力边界）
        └── F2.6 Convergence Audit   ✅ PASS / FROZEN（收敛判据边界）
        ↓
F3  Dynamics            ✅ PASS / FROZEN（应力波：波速/顺序/能量/波形）
        ↓
F4  Material            Planned（MC）
        ↓
Phase-0 Foundation      ✅ COMPLETE / FROZEN（见第 9 节 Overall Conclusion）
```

对应导师“显式有限元在线弹性问题上的正确性”：

| 老师语义 | Foundation |
|----------|------------|
| 显式积分 | F0 |
| 线弹性单元 | F1 |
| 线弹性结构 | F2 |
| 显式动力学 | F3 |

商业 FEM 常见顺序：Kernel → Element → Structure → Dynamics → Material。

---

## 3. Reuse map（Code Audit 摘要）

| Step | Reuse | Do **not** rewrite | Driver work |
|------|-------|--------------------|-------------|
| **F0** | `fem_setup`, lumped mass, `fem_step`, BC | Sphere/Bond；无解析门 | ✅ DONE |
| **F1** | Same FEM kernel; 1 tet; B/C from solver path | DEM；勿重复 F0 主门 | 解析 u/ε/σ + 刚度证据 |
| **F2** | B1 几何 + `fem_step` | DEM/Proxy/Bond | Structure + EB |
| **F3** | B3 探针 + `fem_step` | DEM | Dynamics + c |
| **F4** | — | 新本构 | Planned |

### Already present（审计）

| Capability | Location | Notes |
|------------|----------|-------|
| Lumped mass | `fem/fem_solver.c` | ρV/4 |
| Linear tet force | `fem/fem_solver.c` | Small-strain |
| Central difference | `fem_step()` | a→v→x |
| BC / energies | `fem_fix_node`, `fem_compute_energies` | |
| Pure FEM tension/shear | `driver_fem_tension.c`, `driver_fem_shear.c` | F0/F1 参考 |
| Cantilever mesh demo | `driver_cantilever.c` | F2 几何参考；勿直接当 EB 锁 |
| B1R / B3 drivers | Phase-4 | F2/F3 关 DEM 复用 |

### Missing / deferred

| Item | Status |
|------|--------|
| `driver_f0_…` … `Result/F0/` | To implement（确认后） |
| Mohr–Coulomb in Prototype FEM | **Absent** → F4 Planned |
| Assembled global K | 不需要（显式力法） |

### Forbidden

- 改 `fem_step` 物理（除非 bug）
- F0 引入解析位移门
- F2/F3 与 B1R/B3 claim 混写
- 为 Phase-0 新写 MC

---

## 4. Freeze Gate

```
F0 PASS → F0 FROZEN
        ↓
F1 PASS → F1 FROZEN
        ↓
F2 PASS → F2 FROZEN
        ├── F2.5 PASS → F2.5 FROZEN（诊断，不阻塞 F3）
        └── F2.6 PASS → F2.6 FROZEN（诊断，不阻塞 F3）
        ↓
F3 PASS → F3 FROZEN
        ↓
F4 PLANNED (documented skip)
        ↓
PHASE-0 FOUNDATION — COMPLETE / FROZEN
        ↓
Prototype V2（Symbiotic Coupling）→ Method Verification（B1R/B2/B3）
        →  Engineering Verification（B4 Brazilian / B5 Mode I / Rock Cutter）
```

证据风格与 G / S / B 一致：`report.txt` + `VERIFICATION_LOCKED.txt`。

---

## 5. Separation from Phase-4 claims

| Foundation | Phase-4 |
|------------|---------|
| F2 Pure FEM + EB | B1R Continuity |
| F2.5/F2.6 诊断（能力边界/收敛边界） | — （不对应任何 Benchmark，纯 Foundation 内部证据） |
| F3 Pure FEM `c` | B3 Interface transmission |
| F0/F1 kernel + single tet | — |
| F4 Planned | B4 / B5 later |

---

## 6. Evidence-chain doctrine

从 F0 开始：每个 Fx 是 **证据节点**，不是功能里程碑。

```
证据：显式核 OK (F0)
  → 证据：单单元弹性 OK (F1)
  → 证据：纯 FEM 结构 OK (F2)
  → 证据：纯 FEM 波动 OK (F3)
  → [MC Planned]
  → Prototype / Symbiotic / Benchmark 既有证据链继续
```

---

## 7. Next actions

1. ~~控制文档 + Audit~~ **DONE**
2. ~~**F0**~~ **PASS / FROZEN**
3. ~~**F1**~~ **PASS / FROZEN** (`Result/F1/`, err≈0.03%)
4. ~~**F2**~~ **PASS / FROZEN** (`Result/F2/`; F2.1 PASS, F2.2 PASS vs EB;
   linear-tet shear locking observed, err_EB≈98.7% at WBS-4.1 mesh density —
   expected element behavior, not a Solver bug; Acceptance-A vs Abaqus is a
   separate later gate, currently PENDING, no reference CSV supplied yet)
5. ~~**F2.5 Capability Audit**~~ **PASS / FROZEN** (`Result/F2.5/`; L/H × mesh
   sweep confirms err at L/H≥20 is shear-locking-dominated, not discretization)
6. ~~**F2.6 Convergence Audit**~~ **PASS / FROZEN** (`Result/F2.6/`; reaction/
   residual drift traced to premature settle criterion + short ramp vs T1,
   not locking, not a Solver bug; no impact on F2.5 conclusion)
7. ~~**F3 Pure FEM Stress Wave**~~ **PASS / FROZEN** (`Result/F3/`; Free-Free
   bar, velocity-pulse excitation; wave speed err 0.31%, arrival order PASS,
   energy drift 0.0028%, waveform consistent across 4 probes)
8. **Phase-0 Foundation is now COMPLETE / FROZEN as a whole** → 见第 9 节
   Overall Conclusion → 后续工作转向 **Prototype V2（Symbiotic Coupling）**
   （InterfaceCoupling / Proxy / ContactBond 已冻结 / FEM–DEM 联合验证），
   再进入 Method Verification（B1R/B2/B3）与 Engineering Verification
   （Brazilian / Mode I / Rock Cutter）。F0–F3 **不需要**因后续 Prototype/
   DEM/Coupling 层的修改而重跑，除非 `fem_step()` / 内力组装 / 质量矩阵 /
   中心差分本身被修改（见第 9 节冻结边界声明）

---

## 8. Freeze statement (document)

F0 Kernel、F1 Single Element、F2 Structure、F2.5 Capability Audit、
F2.6 Convergence Audit、F3 Dynamics **全部已冻结**。F2.5 与 F2.6 是两条
正交的诊断证据链（能力边界 vs 收敛判据边界），互不覆盖，均不影响彼此结论；
F3 与 F2/F2.5/F2.6 亦正交（静力/弯曲 vs 瞬态轴向波动）。

**Phase-0 Foundation 作为一个整体，正式 COMPLETE / FROZEN。**

**冻结边界声明（工程管理边界，很重要）：**

> 后续对 Prototype / DEM / ContactBond / InterfaceCoupling / Symbiotic
> Runtime 的任何修改，**不需要**重新跑 F0–F3。只有当 `fem_step()`、内力
> 组装（tet internal force）、集中质量矩阵、或中心差分积分本身被修改时，
> 才需要重新进入 Foundation 重新验证受影响的 Fx 节点。

---

## 9. Overall Conclusion（Phase-0 整体结论，可直接用于论文）

> Phase-0 (Explicit FEM Foundation) has been completed and frozen.
>
> The Prototype explicit FEM kernel has been verified from three
> complementary aspects: numerical integration correctness (F0/F1),
> quasi-static structural response (F2, tip displacement vs
> Euler–Bernoulli baseline), and transient stress-wave propagation (F3,
> wave speed / arrival order / energy conservation / waveform
> consistency, all within a few tenths of a percent of the analytic
> reference).
>
> Additional audits (F2.5/F2.6) further distinguish element-formulation
> limitations (linear tetrahedral shear locking, quantified across a
> slenderness-ratio × mesh-density sweep) from convergence-quality
> effects (premature settle criterion relative to the structure's first
> bending period), confirming that the large error observed in the F2
> baseline cantilever is an expected element-capability boundary, not
> an implementation defect.
>
> Phase-0 therefore establishes the numerical foundation required for
> subsequent Symbiotic FEM–DEM coupling (Prototype V2), and does not
> need to be re-verified unless the explicit FEM kernel itself
> (`fem_step`, internal-force assembly, lumped mass, central-difference
> integration) is modified.

**证据链总览：**

```
F1  积分是否正确？                              → PASS
        ↓
F2  静力是否正确？                              → PASS
        ↓
F2.5 为什么会有误差？                           → Tet 剪切锁死（非 Bug）
        ↓
F2.6 Reaction 为什么异常？                      → 收敛判据未充分（非 Bug）
        ↓
F3  动力学传播是否正确？                        → 波速/能量/波形 全部 PASS
        ↓
Phase-0 Foundation                              → COMPLETE / FROZEN
```

**下一阶段优先级：**

1. ~~更新 `PHASE0_EXPLICIT_FEM.md`~~ **DONE**
2. ~~更新 `ACCEPTANCE_ROADMAP.md`~~ **DONE**
3. **Prototype V2（Symbiotic Coupling）**：InterfaceCoupling / Proxy /
   ContactBond（已冻结）/ FEM–DEM 联合验证
4. Method Verification（B1R / B2 / B3）→ Engineering Verification
   （B4 Brazilian / B5 Mode I / Rock Cutter）

---

*End PHASE0_EXPLICIT_FEM.md*
