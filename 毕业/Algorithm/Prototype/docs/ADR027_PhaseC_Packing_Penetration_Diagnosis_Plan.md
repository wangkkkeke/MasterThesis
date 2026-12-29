# ADR027 — Phase C：Particle Packing + Penetration Diagnosis

**状态：** **COMPLETE**（2026-08-12）  
**结果：** `docs/ADR027_PhaseC_Packing_Penetration_Result.md` · `Result/BR2_Projection_PhaseC/summary.csv`  
**前置：** Phase A/B 已完成；Phase B 解读见 `ADR027_PhaseB_Interpretation_Teacher_Questions.md`  
**纪律：** 不提升「中心首裂」为主线；不擅自转 M3 应力场；不调 kn 追 Proxy 峰。

**只答老师问题：**

> 颗粒怎么布，才能紧密、合理，并且在动力加载过程中不发生明显非物理嵌入？

---

## 0. 验证树（与老师表述对齐）

```text
                  DEM 几何质量
                       │
          ┌────────────┼────────────┐
          ↓            ↓            ↓
       加载速度       刚度参数       布球
     (Phase B′)     (Phase B′)    (Phase C)
          │            │            │
       slow/fast     kn/ks      SC/RSA/Dense/更小R
          │            │            │
          └────────────┼────────────┘
                       ↓
                球–球实际接触状态
                       ↓
                  penetration δ(t)
                       ↓
                Bond / Contact (P3 Law)
                       ↓
                  首裂位置（观测，非硬门）
```

---

## 1. 嵌入指标（必须量化，不能只看 VTK）

**球–球几何嵌入：**

δ_ij = R_i + R_j − d_ij  
· δ ≤ 0：无几何重叠  
· δ > 0：球心距小于两半径之和

**每步/每采样记录：**

| 量 | 含义 |
|----|------|
| max_penetration | max_ij max(0, δ_ij) |
| mean_penetration | 正 δ 的均值（或全对均值） |
| overlap_pairs | δ>0 的对数 |
| min_lambda | 现有 packing 指标 |
| max_pen_plate_dem | 板–球 penalty 嵌入（与 δ 分开） |

输出：**penetration(t)** 曲线 + 首断时刻快照。

---

## 2. Phase B′ — 补全已有 B2/B1（后处理 + 必要时重跑带 δ 日志）

**固定：** 与 Phase B 相同 OUT 身份；只补 penetration(t) 与并列表。

| 实验 | 直接回答 |
|------|----------|
| B2 slow/base/fast | fast 的 δ(t) 是否显著高于 baseline？→ 验「速度→嵌入」 |
| B1 kn small/base/large | kn↑ 是否单调降 δ？δ 变化与 r/Rd 是否同向？→ 验「嵌入→首裂」因果 |

**判读三态（不预设老师对）：** 支持 / 部分支持 / 不支持。

已知预警：**large kn 嵌入↓但首裂更外** → 即使 B′ 完成，「嵌入=首裂主因」也可能仍不成立。

---

## 3. Phase C — 布球对照（主工作量）

**变量：** 仅 Generator / 粒径（在 mask 允许范围内）  
**固定：** mesh · 材料 · loading（baseline T_RAMP/kn）· Bond-led · Projection · NEVER

| Case | Generator | 说明 |
|------|-----------|------|
| C0 | SC | 当前 baseline（Phase A 同） |
| C1 | RSA / Random | P2.5 已有库，未验物理 |
| C2 | Dense Random | 更高目标孔隙率/更密堆积（若 packing API 支持） |
| C3 | 更小 R（可选） | 同 strip 内更多球，计算量允许时 |

**每 case 输出：**

* min_lambda(t)、overlap_pairs(t)、max/mean penetration(t)  
* n_sphere、Z  
* first_break（r/Rd, x, y）— **观测，不作 PASS 硬门**  
* VTK（关键帧即可）  
* iface_breaks=0、M1 仍记录

OUT 建议：`Result/BR2_Projection_PhaseC_pack_{SC,RSA,...}/`

**与 P2.5 边界：** P2.5 PASS = 拓扑/auto-bond 独立；Phase C = **哪种 packing 嵌入更小、更稳**。

---

## 4. 实施检查清单（另令执行）

**Phase B′（先，轻量）**  
1. [ ] 实现/脚本：从粒子坐标算 δ_ij，导出 penetration(t)  
2. [ ] 对 B2/B1 已有 6 个 OUT 补曲线与汇总表  
3. [ ] 更新 Phase B 解读：速度/kn 对 **δ** 的直接证据  

**Phase C（后）**  
4. [ ] 驱动：单变量 packing（SC/RSA/…），其余冻结  
5. [ ] 跑 C0–C2（+C3 若可）  
6. [ ] 汇总：packing vs max δ vs 首裂位置（并列，不优化 M2）  
7. [ ] 结论：支持/部分/不支持「布球是嵌入主因」  

**明确不做（除非另令）**  
* M3 Hondros 场硬门  
* 以 M2 为中心的首裂优化扫描  
* 调 kn 追 Proxy 峰值  

---

## 5. 优化方向（仅作诊断结果后的选项，非本阶段目标）

若 Phase C 显示 SC 初始 overlap 大、RSA 更密且 δ(t) 低 → **优先改布球/粒径**  
若 δ 主要在 fast 加载段飙升 → **优先改 ramp**  
若 δ 随 kn 降但首裂仍外 → **嵌入不是首裂唯一原因**，继续查条带拓扑/最弱键位置  

---

*Plan frozen. Teacher question first. Packing + penetration, not M2-centric.*
