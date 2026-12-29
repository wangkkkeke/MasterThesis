# ADR027 — Phase B：DEM 内首裂位置归因（执行结果）

**状态：** **COMPLETE — 部分支持（Partial Support）**（2026-08-12）  
**计划：** `docs/ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity_Plan.md`  
**汇总：** `Result/BR2_Projection_PhaseB/summary.csv`  
**定位：** 老师假设的参数敏感性验证，**非**优化。

---

## 0. 冻结档位

| 实验 | slow/small | baseline | fast/large |
|------|------------|----------|------------|
| **B2** T_RAMP | 8.0e-4 | 5.0e-4 | 1.25e-4 |
| **B1** kn_scale | 0.25 | 1.0 | 4.0 |

其余：Projection+NEVER · Bond-led · 同几何/布球/键拓扑 · kn_scale 仅缩放 bond+plate（PC k_pc 不变）。

---

## 1. 汇总表

| sweep | label | r/Rd | (x,y) | max_v | max_pen | peak | M1 | M2 |
|-------|-------|-----:|-------|------:|--------:|-----:|:--:|:--:|
| B2 | slow | **0.710** | (-0.01, 0.034) | 3.03 | 7.0e-5 | 1.16e5 | PASS | FAIL |
| B2 | baseline | **0.710** | (0.01, 0.034) | 4.78 | 9.4e-5 | 1.40e5 | PASS | FAIL |
| B2 | fast | **0.842** | (-0.01, **-0.041**) | **17.9** | 1.8e-4 | 2.05e5 | PASS | FAIL |
| B1 | small | **0.615** | (-0.01, 0.029) | 4.49 | 1.8e-4 | 8.64e4 | PASS | FAIL |
| B1 | baseline | **0.710** | (0.01, 0.034) | 4.78 | 9.4e-5 | 1.40e5 | PASS | FAIL |
| B1 | large | **0.842** | (-0.01, **-0.041**) | 4.97 | **3.8e-5** | 2.03e5 | PASS | FAIL |

**全档：** iface_breaks=0 · M1=PASS · **M2 全 FAIL**（无盘心萌生）。

---

## 2. B2 加载速度 — 判读

| 对比 | r/Rd 变化 | 结论 |
|------|-----------|------|
| slow → baseline | 0.710 → 0.710（同侧加载端） | **不支持**「更慢就更靠中心」 |
| baseline → fast | 0.710 → 0.842；y 从 +0.034 → **-0.041**（换到对侧加载端） | **部分支持**「过快改变首裂位置」 |
| max_v | 4.8 → **17.9**（fast） | 动力学/接触异常信号 |

**B2 小结：** 仅 **fast** 档显著改变首裂位置（更外、对侧）；slow 无效。不是单调「越慢越靠中心」。

---

## 3. B1 kn/ks — 判读

| 对比 | r/Rd | max_pen | peak | 效应分离 |
|------|-----:|--------:|-----:|----------|
| small vs baseline | 0.615 vs 0.710（略向中心） | ↑ | ↓ | 刚度↓：峰载↓、略靠中心，但仍在 M2 外 |
| large vs baseline | 0.842 vs 0.710（更外、对侧） | **↓** | ↑ | 嵌入↓ 但首裂**更偏**，非单纯嵌入问题 |

**B1 小结：** kn 改变**峰值与位置**，但 **large 减嵌入却更外漂** → 不能单用「嵌入导致外漂」解释；**small 仅 modest 向中心**，未达 M2。

---

## 4. 总判读（三选一）

> **部分支持**

* **支持成分：** fast 加载、large kn 系统性改变首裂位置（0.71→0.84，可换侧）；small kn 略向中心（0.62）。  
* **不支持成分：** slow 加载无效；无任何档位 M2 PASS；large kn 减嵌入却更外 → 根因不单是 penetration。  
* **残余：** 颗粒排列 / Bond 拓扑 / 条带几何 / 界面传力仍可能是主因。

---

## 5. M3（并行，仍 INCOMPLETE）

* 各档 `force_displacement.csv` + `sigma_t_eq` 已记录。  
* 直径 Hondros 应力探针**未**在本阶段硬门 → M3 仍 INCOMPLETE。  
* 见 Phase A OUT；Phase B 未阻塞 M3。

---

## 6. 产出

- `driver/driver_br2_projection_phase_b.c` · `make br2_proj_phase_b`  
- `Result/BR2_Projection_PhaseB_B2_ramp_{slow,baseline,fast}/`  
- `Result/BR2_Projection_PhaseB_B1_kn_{small,baseline,large}/`  
- `Result/BR2_Projection_PhaseB/summary.csv`

**纪律确认：** 未追 Proxy 峰值；未改产品默认。

---

## 7. 下一问（未执行）

首裂偏外若与速度/刚度仅部分相关，下一层查：**条带内最弱 Bond 拓扑位置**、**加载端 stress concentration**、或 **Interface load-transfer**（与 Attribution STOP 记录一致）。

*Phase B complete. Partial support. No default switch.*
