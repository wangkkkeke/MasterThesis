# Prototype Phase-1 Complete

**Status:** Frozen  
**Date:** 2026-07-14  
**Canonical:** `毕业/Algorithm/Prototype/PHASE1_SOLVER_CORE_FROZEN.md`

---

## Statement

**Prototype Phase-1 Complete**

Solver Core (Mapping–Bond–Force Return–Multi-Bond Accumulation) has been verified and frozen. Subsequent work focuses on particle generation, neighborhood construction, and automatic bond creation.

---

## Scope Frozen (do not reopen unless regression)

| ID | Content | Evidence |
|----|---------|----------|
| L1 | One Tet ↔ One Particle CONSTRAINED mapping | `Result/L1/` |
| L2 | Multi Tet ↔ Multi Particle CONSTRAINED field | `Result/L2/` |
| L3 | Single CONSTRAINED ↔ Single FREE (bond + return) | `Result/L3/` |
| L4 | One CONSTRAINED ↔ Multiple FREE (multi-bond sum) | `Result/L4/` |

Verified capabilities:

- Mapping Forward (Tet → CONSTRAINED)
- Bond Force \(F_n = k_n \Delta L\)
- Action–Reaction
- Force Return \(\sum F_{\mathrm{node}} = F_p\)
- Multi-bond accumulation on Proxy (no overwrite)
- VTK / CSV / log Result layout

## Out of Phase-1

- Random Packing
- Automatic neighbor / bond generation pipelines as production features
- DEM-region auto fill / one-to-many *generation* (L4 only tested hand-placed multi-FREE)
- Transition layer
- Fracture benchmarks

## Debugging Rule After Freeze

If later stages fail (e.g. Random Packing looks wrong):

1. **Assume Solver Core is correct** unless a regression test on L1–L4 fails.
2. Investigate **Packing / Neighbor / Bond Generator** first.

---

## Phase-2 — Full Route

```
Phase-1 (Frozen)          Phase-2 Generator              Phase-2 Integration
────────────────          ─────────────────              ───────────────────
L1 Mapping                G1 Structured Generator        G5 Tet Region → DEM
L2 Constrained            G2 Automatic Bond              G6 Dynamic DEM Evolution
L3 Bond                   G3 DEM Solver Integration      G7 Full FEM–DEM Prototype
L4 Multi-Bond             V1 Mechanical Verification
                          G4 Packing Generator (G4-1..4)
```

---

## Phase-2 Status

| ID | Topic | Status |
|----|--------|--------|
| **Phase-1** | L1–L4 Solver Core | **Frozen** |
| G1 | Structured Particle Generation | PASS |
| G2 | Brute-force Neighbor + Automatic Bond Generation | PASS |
| G3 | Integrated DEM Solver (Generator–Solver Integration) | PASS |
| V1 | Mechanical behaviour suite | PASS |
| **G4** | **Particle Packing Generator**（G4-1..4；Generator 段结束） | **FROZEN** |
| G4-1 | Uniform Random Sampling | PASS |
| G4-2 | RSA Reject Overlap | **PASS / Frozen** |
| G4-3 | Generic Region API（`PackingRegionFn`） | **PASS** |
| G4-4 | Packing Statistics | **PASS / G4 Frozen** |
| **G5** | **Tet Region Integration**（Tet → DEM 自动填充） | **PASS / FROZEN** |
| G5-1 | `TetRegion::inside()` | **PASS** |
| G5-2 | Inactive Tet Region | **PASS** |
| G5-3 | Host Search（host_id + N1..N4） | **PASS** |
| G5-4 | DEM Region Automatic Filling | **PASS / Generator Frozen** |
| **G6** | **Dynamic DEM Evolution** | **PASS / FROZEN** |
| G6-1 | Generator → Solver Integration | **PASS** |
| G6-2 | Dynamic Time Loop（Structured SC + VTK 动画） | **PASS** |
| G6-3 | Boundary-Controlled Dynamic DEM | **PASS** |
| G6-4 | Wave Propagation | **PASS / FROZEN** |
| G6-5 | Bond Break（Elastic→Fracture） | **PASS / FROZEN** |
| G6-6 | Fragment Motion | **CANCELLED** |
| **Phase-3** | **Symbiotic Coupling** | See `PHASE3_SYMBIOTIC.md` |
| **G7** | *(superseded by Phase-3 S1–S5)* | — |
| — | Cell Linked List / FCC / Hex / Poisson / Import | Deferred |

### G4 — Particle Packing Generator（到此结束）

**G4 = Particle Packing Generator**（不是 “Random Packing” 本征）。

- 统一接口：`PackingGenerator → Particle List`；Solver 不知道 packing 算法种类。
- Random 只是第一种实现；G4 完成后 **不再扩展随机算法**。

| Step | Verifies |
|------|----------|
| G4-1 | Uniform sampler（可重叠） |
| G4-2 | RSA reject overlap |
| G4-3 | Generic Region API（`inside()`；Cylinder = 首实现） |
| G4-4 | Statistics：N / φ / NN histogram / RSA acceptance |

Seed：`seed≠0` 固定可复现（论文）；`seed=0` 运行时随机。

### G5 — Tet Region Integration（论文核心生成能力）

**不再研究随机算法。** 把 Packing 接到 FEM 数据。

| Step | Content |
|------|---------|
| G5-1 | `TetRegion::inside()` — 基于 `point_in_tet` 的 Region 实现 |
| G5-2 | Inactive Tet Region — 从 mesh 提取 DEM 分区 |
| G5-3 | Host Search — `host_id` / Point-in-Tet 赋值 |
| G5-4 | **DEM Region Automatic Filling** — 论文所需：Inactive Tet → FREE particles |

输入：Tet Mesh + Inactive Tet List → 输出：FREE Particle List。  
Packing Generator **不改**；仅新增 `RegionTet::inside()`。

### G6 — Dynamic DEM Evolution（四步，不一步做完）

Generator（G1–G5）已冻结。与 L3/G3 不同：此处 FREE 来自 **G5 真实自动生成**，非手摆。

| Step | Mission |
|------|---------|
| **G6-1** | **Generator → Solver Integration** — G5 粒子首次驱动冻结 Solver |
| **G6-2** | **Dynamic Time Loop** — Structured SC，100+ 步 + `step_*.vtk` / `simulation.pvd` |
| **G6-3** | **Boundary-Controlled Dynamic DEM** — FIXED / PRESCRIBED_DISPLACEMENT（ux=0.1 mm） |
| **G6-4** | **Wave Propagation** — 边界脉冲 + 层间到达延迟 + `wave_speed.csv`（FROZEN） |
| **G6-5** | **Bond Break** — `Fn=kn*(L-L0)>Ft` → ACTIVE→BROKEN + 事件记录 |
| G6-6 | Fragment Motion |

**G6-2 验收：** Structured SC 连续积分；NaN=0；无外载时能量近似守恒；`energy.csv` / `displacement.csv`；ParaView 动画。Solver 不改，后续仅换 RSA 输入。

**G6-3 验收：** 边界位移到位；首键拉长；层间 ΣFx 传播；无振荡爆炸；能量有限；内力 AR；`bond_probe.csv` / `layer_force.csv`。BC 抽象可复用。

**G6-4 验收：** 右端脉冲；右→左 Arrival（禁止 L0..L4 误序）；`wave_speed.csv`：c_theory vs c_measured；键不断；论文关键帧 step001/040/080/120。**FROZEN。**

**G6-5 验收（事件）：** 首断达 Ft；ACTIVE→BROKEN；之后 Fn=0；其余 ACTIVE；能量有限；裂纹沿加载方向；`break_events.csv` + VTK BondState。

### G7 — Full FEM–DEM Prototype（Symbiotic Solver）

FEM → CONSTRAINED → FREE → Auto Packing → Bond → Mapping → Explicit Solver。

不再是独立 DEM Solver，而是 **Symbiotic Solver** — 论文最终验证阶段。

---

Solver Core (L1–L4) remains frozen unless regression. One new core capability per step.

---

*End Phase-1 freeze record*
