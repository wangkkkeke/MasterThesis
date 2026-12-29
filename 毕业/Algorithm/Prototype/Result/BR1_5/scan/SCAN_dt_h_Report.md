# BR1.5 dt × h Convergence Scan (ADR014 stability)

**日期：** 2026-07-23  
**原则：** 一次只改一个变量；Mesh / Global / LAG / Plate Contact / Bond·Identity·Solver 全部冻结  
**产物：** `Result/BR1_5/scan/SUMMARY.csv`，各 case 目录 `check.txt` / `history.csv` / `row.csv`

## 结论（先看）

| 问题 | 答案 |
|------|------|
| Baseline PASS 对 `dt` 是否敏感？ | **0.5×～1.0× 不敏感；1.5× 越界**（界面 `gap_u` FAIL） |
| Baseline PASS 对 `SPACING` 是否敏感？ | **5.0→4.0 mm 不敏感**（H-1 PASS） |
| DT-3（2×）？ | **未执行**（DT-2 已 FAIL，按冻结规则停止） |

> ADR014 的 Phase 3 PASS 在合理 `dt`（≤1× baseline）与略细颗粒下可复现；**1.5× dt 是已标定的稳定性上界**，不是偶然噪声。

---

## 汇总表

| Case | dt× | SPACING | Conv | Residual | gap/u | PF | FF | Energy | steps_end | max_ke_tot | Verdict |
|------|-----|---------|------|---------:|------:|---:|---:|--------|----------:|-----------:|---------|
| DT-0 | 1.0 | 5.0 mm | PASS | 0.0068% | 0.00002 | ✓ | ✓ | PASS | 455000 | 2.05e-6 | **PASS** |
| DT-1 | 0.5 | 5.0 mm | PASS | 0.0068% | 0.00002 | ✓ | ✓ | PASS | 910000 | 2.05e-6 | **PASS** |
| DT-2 | 1.5 | 5.0 mm | PASS* | 0.0068% | **81.6** | ✓ | ✓ | PASS | 303303 | **2.83e2** | **FAIL** |
| H-0 | 1.0 | 5.0 mm | PASS | 0.0068% | 0.00002 | ✓ | ✓ | PASS | 455000 | 2.05e-6 | **PASS** |
| H-1 | 1.0 | 4.0 mm | PASS | 0.0068% | 0.00002 | ✓ | ✓ | PASS | 455000 | 1.28e-6 | **PASS** |

\* DT-2 能量比门禁仍“收敛”，但界面位移连续性崩溃；`max_ke_tot` 相对 baseline 跃升约 8 个数量级 → 趋势观察也指向不稳定。

附录：DT-3（2.0×）**未跑**。

---

## Topology（h 扫描）

| Case | spheres | proxy | free | PF | FF |
|------|--------:|------:|-----:|---:|---:|
| H-0 / DT-* | 311 | 206 | 105 | 38 | 176 |
| H-1 (4 mm) | 461 | 286 | 175 | 46 | 306 |

Mesh 仍为 `disk_br15.msh`（冻结）；仅 Generator spacing 变细。

---

## 解读

1. **dt：** 物理时间收敛点一致（`t≈4.55e-3`）；DT-0/DT-1 反力、残差、PF/FF、gap 几乎重合。  
2. **稳定性边界：** `dt = 1.5×10⁻⁸` 时 residual 仍好，但 `gap_u/u_span` 爆炸 → 默认验证应保持 **`dt ≤ 1.0×10⁻⁸`**。  
3. **FAIL 机制：** 失稳首先表现为**界面运动连续性失效**（伴 `max_ke` 飙升），而非整体反力平衡破坏——显式动力学时间步失稳的典型特征。  
4. **h：** 4 mm 加细后门禁全部 PASS，残差与 gap 与 baseline 同量级；说明 PASS 非单一颗粒尺寸巧合。不必再做更细 h（本扫描目标是鲁棒性，非收敛阶）。  

---

## Numerical Stability Window

> The parameter sweep indicates that the current Prototype exhibits a stable operating window around the baseline explicit time step (`dt = 1e−8 s`). Reducing the time step to `0.5×` preserves all BR1-class acceptance gates, whereas increasing it to `1.5×` causes interface displacement continuity to fail despite maintaining global reaction equilibrium. Spatial refinement from 5 mm to 4 mm preserves all acceptance gates.
>
> In this Prototype, the explicit time-step size primarily affects interface kinematic continuity rather than global reaction balance.

默认验证工作点：**`dt = 1e−8 s`，`SPACING = 5 mm`**（稳定窗口内；上界勿超过 `1.5× dt`）。

---

## 下一步（未开工）

1. ~~ADR015~~ → **已冻结**（`docs/ADR015_DefaultLoadingArchitecture.md`）  
2. BR2 迁移（复用 ADR015 默认 Rigid Plate Contact）
