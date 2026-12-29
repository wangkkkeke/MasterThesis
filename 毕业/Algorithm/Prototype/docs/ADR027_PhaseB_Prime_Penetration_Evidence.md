# ADR027 — Phase B′：Penetration(t) 直接证据

**状态：** **COMPLETE**（2026-08-12）  
**方法：** δ_ij = R_i + R_j − d_ij；每 2000 步采样 `curve/penetration_time.csv`  
**汇总：** `Result/BR2_Projection_PhaseB_Prime/penetration_summary.csv`  
**纪律：** 沿老师「嵌入」问题；**不**提升 M2/中心首裂为主线。

---

## 1. 指标定义

| 量 | 定义 |
|----|------|
| max_delta_ss | max_ij max(0, R_i+R_j−d_ij) 球–球几何重叠 |
| mean_delta_ss | 正 δ 的均值 |
| overlap_pairs | δ>0 的球对数 |
| pen_plate_dem | 板–球 penalty 嵌入（与 δ_ss 分开） |
| min_lambda | d/(R_i+R_j) 最小值 |

初态：所有 case **overlap_pairs=0**（SC 初始无几何重叠）。

---

## 2. 汇总（运行期峰值）

| sweep | label | max_δ_ss | pen_plate | max_v | r/Rd |
|-------|-------|----------|-----------|-------|------|
| B2 | slow | 6.5e-5 | 7.0e-5 | 3.0 | 0.710 |
| B2 | baseline | 8.6e-5 | 9.4e-5 | 4.8 | 0.710 |
| B2 | **fast** | **3.8e-4** | **1.8e-4** | **17.9** | 0.842 |
| B1 | **small** | **1.5e-4** | **1.8e-4** | 4.5 | 0.615 |
| B1 | baseline | 8.6e-5 | 9.4e-5 | 4.8 | 0.710 |
| B1 | large | 2.3e-4 | **3.8e-5** | 5.0 | 0.842 |

---

## 3. 老师问题 — 直接回答

### 加载太快是否导致嵌入？

**支持（球–球 + 板–球）。**

- fast：step 8000 即 **overlap_pairs=24**，max_δ_ss 最终 **~4.5× baseline**
- slow：加载段几乎 **δ=0**，直至 step 52000 后才缓慢上升
- 见 `B2_ramp_fast/curve/penetration_time.csv` vs `slow/`

### kn 太小是否导致嵌入？

**板–球：部分支持**（small kn → pen_plate↑）  
**球–球：反向** — small kn 运行期 max_δ_ss **高于** baseline（软弹簧 → 动力学过载更易几何重叠）

须区分 **pen_plate** 与 **δ_ss**，不能混为一个「嵌入」。

### 嵌入是否导致首裂位置异常？

**不能确立因果。**

| 观测 | 含义 |
|------|------|
| large kn | pen_plate **最低**，但 max_δ_ss **高于** baseline，r/Rd **更外** |
| small kn | δ_ss **最高**，r/Rd **略靠中心** |
| fast | δ_ss **最高**，r/Rd **最外** |

→ 首裂位置与 **δ_ss、pen_plate 均非单调**；动力学 + 条带拓扑更可能主导。

### 布球问题？

**本阶段未验** → Phase C。

---

## 4. 判读（三态）

| 假设 | 判读 |
|------|------|
| 加载过快 → 嵌入↑ | **支持**（δ_ss 与 pen_plate 均显著） |
| kn↓ → 板嵌入↑ | **部分支持** |
| kn↑ → 球–球嵌入↓ | **不支持**（large 运行期 δ_ss > baseline） |
| 嵌入 → 首裂外漂 | **不支持**（large kn 反例） |

---

## 5. 优化方向（给老师，非本阶段执行）

1. **加载：** 避免 fast 档同等 ramp（动力学嵌入主因之一）  
2. **刚度：** 单独调板 kn vs 键 kn；勿指望「加大 kn」同时降 δ_ss  
3. **布球：** Phase C — SC/RSA/Dense/更小 R，目标压低 **加载过程中的** max_δ_ss  

---

## 6. 产出

- 驱动已增：`curve/penetration_time.csv` + sensitivity 扩展字段  
- 六档 OUT 已重跑  
- `Result/BR2_Projection_PhaseB_Prime/penetration_summary.csv`

*Phase B′ complete. Next: Phase C packing diagnosis.*
