# ADR027 — Peak-load Delta Attribution

**状态：** **Attribution Closed / STOP — no parameter tuning, no default switch.**（2026-08-10）  
**问题：** Projection vs Proxy 的 `peak_load` 差异来自 **破坏机制**（PF 可断）还是 **Interface law / Interface definition**？  
**纪律：** 不调 `kn` 凑峰值；不删除 Proxy；不修改 BR2 默认路径。

**核心冻结句（全文档统一）：**

> **Projection 已解决“破坏必须发生在 DEM 内部”的架构目标，但它并非 Proxy 的力学等价替代；两者的主要差异来自 FEM–DEM 界面传力定义，而非 PF 是否断裂。**

```text
Projection ≠ Proxy replacement
```

---

## 0. 三路径归因（冻结）

| 路径 | Interface | PF 是否可断 | `peak_load` | 相对 Proxy |
|------|-----------|----------:|------------:|-----------:|
| **A Proxy** | Proxy + PF | 是 | 1.114e5 | — |
| **A′ PF-immortal** | Proxy + PF | 否 | 1.172e5 | +5.3% |
| **B Projection** | PC + NEVER | 否 | 1.397e5 | +25.4% |

```text
Proxy → PF-immortal
        +5.3%
        ↓
PF 可断造成的峰值差异

PF-immortal → Projection
        +19.2%
        ↓
Interface law / interface definition
造成的主要差异
```

| 分段 | 相对变化 | 占总差 Δ | 归因 |
|------|---------:|---------:|------|
| A → A′ | **+5.3%** | **≈21% of Δ** | PF 可断 / 不可断（破坏机制） |
| A′ → B | **+19.2%** | **≈79% of Δ** | Interface law / Interface definition |
| A → B | **+25.4%** | 100% of Δ | 总差异 |

> **+25% 的峰值荷载差异主要由 FEM–DEM 界面定义差异造成，而不是由 PF 界面是否断裂造成。**

OUT：A=`Result/BR2_Strip_F/` · A′=`Result/BR2_Strip_F_PFimmortal/` · B=`Result/BR2_Projection_PA/`

---

## 1. 冻结事实清单

* A → A′：`+5.3%`，对应 PF 可断/不可断的破坏机制影响。  
* A′ → B：`+19.2%`，是剩余主要差异，归因于 Interface law / Interface definition。  
* 总差异：B 相对 A 为 `+25.4%`。  
* `peak_dem` 三路径近似一致（≈5.6e4）。  
* 初载同位移差异仅 `+2.6%`（disp≈1.6e-3）。  
* 主要差异集中于 `peak_fem`（A 5.76e4 → A′ 6.13e4 → B 8.39e4）。  
* **Projection ≠ Proxy replacement**。  
* **不调 `kn` 凑峰值、不删除 Proxy、不修改 BR2 默认路径。**

辅助证据链：

```text
DEM 内部响应
    ↓
基本一致（peak_dem）
FEM / DEM Interface load transfer
    ↓
不同（peak_fem）
Global peak_load
    ↓
出现明显差异（+25.4%）
```

因此**不再问**「Projection 的 DEM 是否太硬」，而记下一问（**暂不进入执行**）：

> **Interface load-transfer / `peak_fem` attribution**  
> Proxy 壳+PF 与 PC Projection+NEVER 对 FEM 侧载荷传递的等效边界条件有何不同？

---

## 2. 方法（记录）

1. 同位移曲线切片（未改参）。  
2. 控制算例 A′：与 Strip_F 同几何/载荷/kn，仅 PF `bond_ft`=STRONG；FF 仍 Ft=50。  
3. 拆分：`Δ_mech = peak(A′)−peak(A)`；`Δ_iface = peak(B)−peak(A′)`。

---

## 3. 同位移切片

| step | disp | A | A′ | B | B/A−1 | 备注 |
|-----:|-----:|--:|---:|--:|------:|------|
| 32000 | 1.6e-3 | 6.40e3 | 6.40e3 | 6.57e3 | **+2.6%** | 初载；A 已 2×PF |
| 36000 | 1.8e-3 | 3.94e4 | 4.18e4 | 4.90e4 | +24% | A=36 PF；A′=32 FF |
| 50000 | 2.5e-3 | 1.10e5 | 1.16e5 | 1.39e5 | +26% | ramp 末端 |

---

## 4. 断裂普查（A′ 控制有效）

| | A | A′ | B |
|--|--:|--:|--:|
| pf / iface | 36 | **0** | 0 |
| ff / DEM | 0 | **38** | 34 |
| first_break | PF @~31967 | FF @32170 | DEM @32813 |

---

## 5. STOP

```text
P4/P5 → Projection capability
     → BR2 Projection PA（DEM 内 first-break）
     → Projection vs Proxy（Conditional Agreement）
     → +25% peak-load attribution
           A→A′：PF fracture ≈21% of Δ（+5.3%）
           A′→B：Interface-law ≈79% of Δ（+19.2%）
     → Attribution Closed / STOP
```

*Attribution Closed / STOP — no parameter tuning, no default switch.*
