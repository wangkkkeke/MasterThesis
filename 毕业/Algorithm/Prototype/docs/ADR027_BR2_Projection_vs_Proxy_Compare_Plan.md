# ADR027 — BR2 Projection vs Proxy 对照验证（计划）

**状态：** **PASS — Conditional Agreement / Mechanism Non-equivalence**（2026-08-10）  
**结果：** `docs/ADR027_BR2_Projection_vs_Proxy_Compare.md`  
**数据：** `Result/BR2_Projection_vs_Proxy/`  

**结论冻结：** 有条件一致；破坏机制不等价；`Projection ≠ Proxy replacement`；默认仍 Proxy。  
**本对照节点可停。** 禁止为凑 `peak_load` 调 Projection 刚度。

---

## DoD

* [x] 两侧算例身份与参数表并列  
* [x] first_break / crack 归属分列（Proxy PF vs Projection DEM/NEVER）  
* [x] 峰值与曲线差异表 + 机制注释  
* [x] 明确结论：Conditional Agreement / Mechanism Non-equivalence  
* [x] 产品默认仍为 Proxy  
* [x] 两层结论写入：DEM≈一致；全局峰载/破坏机制≠一致  

---

## 峰值归因（已收口 / STOP）

**状态：** **Attribution Closed / STOP — no parameter tuning, no default switch.**  
**报告：** `docs/ADR027_Peak_Load_Delta_Attribution.md`

统一口径：

* A → A′：**+5.3%**（≈21% of Δ）— PF 可断/不可断  
* A′ → B：**+19.2%**（≈79% of Δ）— Interface law / Interface definition  
* A → B：**+25.4%** — 总差异  
* `peak_dem`≈一致；初载同位移 **+2.6%**；差在 `peak_fem`  
* **Projection ≠ Proxy replacement**；不调 kn；不删 Proxy；不改默认  

> **Projection 已解决“破坏必须发生在 DEM 内部”的架构目标，但它并非 Proxy 的力学等价替代；两者的主要差异来自 FEM–DEM 界面传力定义，而非 PF 是否断裂。**

下一问（**仅记录，暂不进入执行**）：Interface load-transfer / `peak_fem` attribution。

---

*Compare + attribution STOP. Default Proxy.*
