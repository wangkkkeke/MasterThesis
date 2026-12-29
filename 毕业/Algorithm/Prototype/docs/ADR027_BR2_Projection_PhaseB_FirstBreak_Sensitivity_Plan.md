# ADR027 — Phase B：DEM 内首裂位置归因（参数敏感性验证）

**状态：** **COMPLETE — Partial Support**（2026-08-12）  
**结果：** `docs/ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity.md`  
**数据：** `Result/BR2_Projection_PhaseB/summary.csv`

**定位：** 老师假设的**参数敏感性验证**，**不是**优化、**不是**调参追 Proxy 峰值。

---

## 0. 问题

Phase A：Projection 基线 **M1 PASS**（DEM 内、iface=0），**M2 FAIL**（首裂 r/Rd≈0.71，偏加载端非盘心）。

Phase B 问：**首裂偏外**是否与 **加载速度** 或 **kn/ks** 有系统性关系？  
**不预设**老师说法一定成立。

---

## 1. 冻结不变量（全 Phase B）

* Projection + PC **NEVER**
* 域内 **Bond-led**
* **同一**几何、布球、Bond 拓扑
* **同一**时间步、材料、边界条件（除本实验显式改变的单变量）
* **不调**参数去追 Proxy 峰值
* 每档独立 OUT，不覆盖 Phase A 基线

---

## 2. 执行顺序

```text
Projection 基线（Phase A，已完成）
      │
      ├── B2：加载速度敏感性  ← 先做
      │
      ├── B1：kn/ks 敏感性
      │
      └── M3：Hondros 弹性验证（并行，不阻塞 B2/B1）
```

---

## 3. B2 — 加载速度（优先）

**变量：** T_RAMP（或等效加载速率）  
**档位：** Slow · Baseline · Fast（相对 Phase A 基线）

**观察：**
1. `first_break` 的 (r/Rd)
2. 首裂颗粒/键坐标
3. 最大颗粒速度
4. P–δ
5. 裂纹是否由界面/加载端向盘心偏移

**判读：** 仅当首裂位置随加载速度**明显**变化，才支持「加载过快导致首裂外漂」。

OUT 建议：`Result/BR2_Projection_PhaseB_B2_ramp_{slow|base|fast}/`

---

## 4. B1 — kn/ks

**变量：** 接触/键刚度 kn（及 ks 若启用）  
**档位：** Small · Baseline · Large

**观察：**
1. penetration / overlap
2. `first_break` (r/Rd)
3. 首裂是否贴近界面
4. 裂纹扩展方向
5. P–δ

**注意：** kn/ks 改变后须区分：
* **接触嵌入改善**（penetration/overlap 变化）
* **整体刚度/强度改变**（peak、σ_t,eq 等）

二者分开记录，避免混成一个「优化结论」。

OUT 建议：`Result/BR2_Projection_PhaseB_B1_kn_{small|base|large}/`

---

## 5. M3 — Hondros 弹性验证（并行）

**不阻塞** B2/B1。  
**目的：** 这套 Projection 模型是否处于**正确弹性状态**（独立证据）。

内容：直径应力探针 + Hondros 参考 + P–δ/`σ_t,eq` 对比图。  
**不**把 M3 未完成当作 B2/B1 的前置条件。

OUT 建议：`Result/BR2_Projection_PhaseB_M3_elastic/` 或并入基线 postprocess 树。

---

## 6. 验收逻辑（三选一，不预设）

| 结果 | 含义 |
|------|------|
| **支持** | 速度或刚度变化**系统性**改变首裂位置 |
| **部分支持** | 只影响 penetration/峰值，首裂位置基本不变 |
| **不支持** | 与两参数无明显关系 → 继续查颗粒排列、Bond 拓扑、界面传力 |

每档输出统一表：`first_break.csv` · `metrics.csv` · M1/M2 硬量 · r/Rd · max_v · penetration 摘要。

---

## 7. 实施检查清单

1. [x] 冻结 B2 三档 T_RAMP（8e-4 / 5e-4 / 1.25e-4）
2. [x] 驱动 phase_b + 单变量 ramp
3. [x] B2 slow/base/fast → summary.csv
4. [x] 冻结 B1 三档 kn（0.25 / 1.0 / 4.0）
5. [x] B1 small/base/large
6. [x] M3：P–δ/σ_t,eq 已记录；Hondros 场探针仍 INCOMPLETE
7. [x] 结论：**部分支持** — 见结果文档

---

*Phase B complete. Partial support.*
