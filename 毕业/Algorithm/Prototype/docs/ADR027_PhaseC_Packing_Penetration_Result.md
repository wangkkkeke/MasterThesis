# ADR027 — Phase C：布球 + Penetration 诊断结果

**状态：** COMPLETE（2026-08-12）  
**固定：** baseline T_RAMP/kn · Projection+NEVER · Bond-led · strip mesh  
**汇总：** `Result/BR2_Projection_PhaseC/summary.csv`

---

## 1. Case 定义

| Case | pack | 说明 |
|------|------|------|
| C0 | SC | Phase A/B 同 lattice |
| C1 | RSA | box RSA n_target=200 → geometry+mask clip |
| C2 | DENSE | RSA n_target=360 |
| C3 | SMALL | SC，spacing×0.75（R×0.75） |

---

## 2. 汇总

| label | n | Z | init_ov | max_δ_ss | pen_plate | r/Rd | peak | M1 | iface |
|-------|---|-----|---------|----------|-----------|------|------|-----|-------|
| C0 SC | 112 | 3.55 | 0 | 8.6e-5 | 9.4e-5 | 0.710 | 1.40e5 | PASS | 0 |
| C1 RSA | 60 | 0.37 | **11** | **2.17e-3** | 8.3e-6 | 0.774 | 5.93e4 | PASS | 0 |
| C2 DENSE | 92 | 1.09 | **50** | **2.17e-3** | 1.4e-5 | 0.811 | 6.24e4 | FAIL | 2 |
| C3 SMALL | 199 | 3.67 | 0 | 2.5e-4 | 5.4e-5 | 0.747 | 8.11e4 | FAIL | 20 |

初态 min_λ：C0/C3 = 1.0；C1/C2 ≈ 0.566（几何重叠）。

---

## 3. 老师问题 — 判读

### 布球是否嵌入主因？

**部分支持。**

- **SC（C0）** 唯一同时满足：初态 overlap=0、运行期 max_δ_ss 最低、M1 PASS、与 Phase B baseline 一致。
- **RSA/DENSE（C1/C2）** 全 box RSA 再 strip 裁剪后 **初态即重叠**（11/50 对），运行期 δ_ss ≈ **25× SC**；键数极少（Z≈0.37–1.1），峰值荷载偏低 — **非物理初态 + 稀疏键网**，不宜作为 strip 主 packing。
- **更小 R（C3）** 初态无重叠，但加载期 δ 约为 SC 的 3×；首裂后 iface 级联（iface=20）— **更密不等于更稳**。

### 与 Phase B′ 对照

| 因素 | Phase B′ | Phase C |
|------|----------|---------|
| 加载速度 | fast → δ↑ | 固定 baseline |
| kn | 与 δ_ss 解耦 | 固定 |
| **布球** | 未变 | **SC 明显优于 RSA/DENSE 初态与 δ(t)** |

---

## 4. 结论（三态）

| 命题 | 判读 |
|------|------|
| 「布球方式影响嵌入」 | **支持**（SC vs RSA/DENSE δ 差一个量级） |
| 「换 RSA 即可更紧密合理」 | **不支持**（strip 裁剪破坏 RSA 无重叠性） |
| 「更小 R 自动减嵌入」 | **不支持**（C3 δ↑、iface 恶化） |

**诊断建议（非本阶段实施）：** strip 内应用 **region-aware RSA** 或 clip 后 **overlap 修复/重采样**；主线 packing 暂维持 **SC**。

---

## 5. 产物

- 驱动：`driver/driver_br2_projection_phase_c.c` · `make br2_proj_phase_c`
- 脚本：`tools/run_phase_c.ps1`
- OUT：`Result/BR2_Projection_PhaseC_pack_{SC,RSA,DENSE,SMALL_R}/`

*Phase C complete. Packing diagnosis closed; M2 not promoted as optimization target.*
