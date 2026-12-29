# ADR027 — BR2 Projection vs Proxy Compare

**状态：** **PASS — Conditional Agreement / Mechanism Non-equivalence**（2026-08-10）  
**冻结名：** BR2 Projection vs Proxy — Conditional Agreement / Mechanism Non-equivalence  
**计划：** `docs/ADR027_BR2_Projection_vs_Proxy_Compare_Plan.md`  
**路径 A：** `Result/BR2_Strip_F/`（Proxy，产品默认）  
**路径 B：** `Result/BR2_Projection_PA/`（Projection，实验 Accepted）  

**核心冻结句（与归因文档统一）：**

> **Projection 已解决“破坏必须发生在 DEM 内部”的架构目标，但它并非 Proxy 的力学等价替代；两者的主要差异来自 FEM–DEM 界面传力定义，而非 PF 是否断裂。**

```text
Projection ≠ Proxy replacement
```

**默认继续保持 Proxy。** 对照节点可停。  
峰值归因已另令收口：`docs/ADR027_Peak_Load_Delta_Attribution.md`  
（**Attribution Closed / STOP — no parameter tuning, no default switch.**）

---

## 0. 两层结论（冻结）

> **整体 / DEM 响应具有一定一致性，但破坏机制不等价。**

| 层面 | Proxy | Projection | 判断 |
|------|------:|-----------:|------|
| pack / bonds / loading window | 112 / 199 / 同 | 同 | **可比** |
| `peak_dem` | 5.62e4 | 5.59e4 | **≈一致**（有价值） |
| `peak_load` | 1.11e5 | 1.40e5 | **≠一致（+25.4%）** |
| first break | PF 界面 | DEM 内部 | **明确不同** |
| fracture | 36 PF / 0 FF | 0 iface / 34 DEM | **明确不同** |

```text
DEM loading level       ≈ 一致
Global peak load        ≠ 一致
Fracture mechanism      ≠ 一致
Fracture location       ≠ 一致
```

---

## 1. 机制分叉（不是“Projection 做错了”）

```text
Proxy:       FREE ──PF(可断)── PROXY  →  界面先断（36 PF）
Projection:  FREE ──PC NEVER── FEM    →  界面不断；DEM 内 PP 断（34 DEM）
```

**36 PF / 0 FF** 与 **0 iface / 34 DEM** 是 `PF 可断` vs `PC NEVER` 的**设计性分叉**，非随机噪声。

对老师问题「为何总在交界面破坏」的一半回答：

> 破坏位置不只取决于布球/GMM，也直接取决于 FEM–DEM **界面力学关系定义**。  
> Projection + NEVER 可实现：远场 FEM 连续 + 局部 DEM 承担破坏 + 界面不先坏。  
> 当前 Proxy 配置下做不到同一叙事（PF 成为最弱路径）。

---

## 2. peak_load 差异与三路径归因（冻结，无歧义）

总差异：**B 相对 A = +25.4%**。拆分见归因文档；此处只保留同一口径：

| 分段 | 变化 | 占总差 Δ | 归因 |
|------|-----:|---------:|------|
| A → A′ | **+5.3%** | **≈21%** | PF 可断/不可断（破坏机制） |
| A′ → B | **+19.2%** | **≈79%** | Interface law / Interface definition |
| A → B | **+25.4%** | 100% | 总差异 |

> **+25% 的峰值荷载差异主要由 FEM–DEM 界面定义差异造成，而不是由 PF 界面是否断裂造成。**

辅助事实（冻结）：`peak_dem` 三路径≈一致；初载同位移仅 **+2.6%**；主要差异在 **`peak_fem`**。

**禁止：** 调 `kn` 凑峰值；删除 Proxy；改 BR2 默认。

详情：`docs/ADR027_Peak_Load_Delta_Attribution.md`  
下一问（**仅记录，暂不执行**）：Interface load-transfer / `peak_fem` attribution。

---

## 3. 结论三选一（冻结）

| 选项 | 判定 |
|------|------|
| 可接受一致（等价） | 否 |
| **有条件一致 / 机制不等价** | **是** |
| 不可比或不可接受 | 否（同窗可比；差异可机制解释） |

产品默认：**仍为 Proxy。**

---

## 4. 路线（STOP）

```text
P2–P5.2 … PASS
BR2 Projection PA … PASS
BR2 vs Proxy … Conditional Agreement / Mechanism Non-equivalence
Peak-load attribution … Attribution Closed / STOP
  A→A′ +5.3%（≈21% of Δ）  PF fracture
  A′→B +19.2%（≈79% of Δ） Interface law
```

---

## 5. 产出

`Result/BR2_Projection_vs_Proxy/compare_metrics.csv` · `gates.csv`  
归因：`Result/BR2_Peak_Load_Delta_Attribution/` · `Result/BR2_Strip_F_PFimmortal/`

---

*Frozen. Projection ≠ Proxy replacement. No kn retune. Default Proxy. Attribution Closed / STOP.*
