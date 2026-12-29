# ADR027 — Phase B 解读（沿老师问题，非 M2 主线）

**状态：** 已完成 · **部分支持** · **未解决老师全部问题**（2026-08-12）  
**数据：** `Result/BR2_Projection_PhaseB/summary.csv`  
**纪律：** **不**把「中心首裂 M2」提升为新研究主线；**不**因 M2 FAIL 擅自转应力场/Hondros。

---

## 1. 老师问题 vs Phase B 能说明什么

| 老师问题 | Phase B/B′ 能说明 | 尚未证明 |
|----------|------------------|----------|
| 加载太快是否导致**嵌入**？ | **B′ 支持**：fast max_δ_ss ~4.5× baseline；step 8k 即 overlap_pairs=24 | slow 不能靠减速消嵌入 |
| kn 太小是否导致**嵌入**？ | **板–球部分支持**（small→pen_plate↑）；**球–球 small kn 反而 δ_ss↑** | 统一「嵌入」指标 |
| 嵌入是否导致裂纹位置异常？ | **不能确认**：large kn pen_plate↓但 δ_ss↑、r/Rd 更外 | 因果链 |
| 布球是否太疏/排列不好？ | **Phase C：部分支持** — SC δ 最低；RSA/DENSE 初态重叠 | region-aware packing |
| 颗粒是否应更紧密/更小？ | **未系统验证** | — |
| 接触后是否自动建键？ | **架构已 PASS**（P2/P2.5 Neighbor→Builder→Bond） | 与物理嵌入无关 |
| 接触 vs 粘结是否应分开？ | **P3 已具备** Bond-led / Contact Law | — |

**结论：** Phase B 是**首裂位置 + 单点 max_pen** 的敏感性快照，**不是**嵌入诊断闭环。

---

## 2. 已冻结事实（不夸大）

* B2 fast：r/Rd 0.71→0.84，首裂可换侧；max_v 显著↑ → **加载动力学有影响**  
* B2 slow：与 baseline 同 r/Rd → **更慢不能解释/embed 不能靠减速 alone 解决**  
* B1 small：r/Rd 0.62（略靠中心），peak↓  
* B1 large：嵌入↓，r/Rd 0.84（更外）→ **「嵌入=首裂外漂主因」不成立**  
* 全档 M1 PASS（DEM 内、iface=0）

---

## 3. Phase B′（已完成）

见 `docs/ADR027_PhaseB_Prime_Penetration_Evidence.md` · 各档 `curve/penetration_time.csv`

---

## 4. 下一主线（不是 M3）

**Phase C — Particle Packing + Penetration Diagnosis**

只答老师：**颗粒怎么布才紧密、合理，动力加载下无非物理嵌入？**

与 P2.5 边界：P2.5 = 换 SC→RSA **程序仍能建键**；**≠** RSA/Dense **更适合本物理问题**。

---

*Phase B reinterpreted. M2 not promoted. Next: Phase C plan.*
