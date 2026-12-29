# ADR027 — Projection BR2 Baseline Physical Acceptance

**状态：** Phase A **COMPLETE** — M1 PASS / M2 FAIL / M3 INCOMPLETE（2026-08-12）· Phase B **NOT ordered**  
**结果：** `docs/ADR027_BR2_Projection_Baseline_Physical_Acceptance.md`  
**数据：** `Result/BR2_Projection_Baseline_A/`  

**主验收路径：** Projection + NEVER（Proxy 仅对照，不作裂纹验收对象）  
**纪律：** 不调参凑 Proxy 峰；不删 Proxy；Phase B 须另令。

---

## 两阶段

### Phase A — Baseline（已完成）

固定：正式盘/条带几何 · Projection+NEVER · Bond-led · 当前 kn/ks · 当前加载速度。

硬观察：`iface=0`；首裂 DEM。  
**M2 FAIL：** 首裂 r/Rd≈0.71（加载端附近），非盘心；走廊 frac=1.0。

### Phase B — DEM 内首裂位置归因（另令，计划已冻结）

**不是优化**；是老师假设的参数敏感性验证。  
计划：`docs/ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity_Plan.md`

顺序：B2 加载速度 → B1 kn/ks；M3 Hondros 并行不阻塞。  
可能结论：支持 / 部分支持 / 不支持（不预设老师一定对）。

---

## 三层门

| 层 | Phase A |
|----|---------|
| M1 架构门 | **PASS** |
| M2 裂纹门 | **FAIL** |
| M3 力学门 | **INCOMPLETE** |

---

## 实施检查清单

1. [x] 冻结本计划  
2. [x] 基线驱动 + first_break/r/走廊/`sigma_t_eq`  
3. [x] 重跑 OUT=`Result/BR2_Projection_Baseline_A/`  
4. [x] M1/M2/M3 初检报告  
5. [x] ProgressTracker；Phase B 仅记录  

---

*Phase A complete. No Phase B until ordered.*
