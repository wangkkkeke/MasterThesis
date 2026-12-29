# ADR027 — BR2 Projection Integration / Physical Acceptance

**状态：** **Accepted — PASS**（2026-08-10）  
**计划：** `docs/ADR027_BR2_Projection_Integration_Plan.md`  
**驱动：** `driver/driver_br2_projection_pa.c`  
**输出：** `Result/BR2_Projection_PA/`  
**身份：** 独立验收算例（**不是**默认 `BR2_Strip_F` 产品路径）

**冻结结论：**

> Projection coupling 在独立 BR2 物理验收算例上通过，证明了  
>「远场 FEM–局部 DEM + 不可断 PC Interface + DEM 内部破坏」机制链**可工作**；  
> **尚未**证明与现有 BR2_Strip Proxy 路径物理等价；**未**切换产品默认。

**禁止写成：**「BR2 已验证完成，Projection 可以替代 Proxy。」

---

## 0. 形态

```text
远场 FEM
   │
   │  PC Projection / NEVER
   ↓
DEM 条带
   │
   ├── PP Bond-led
   │
   └── fracture → 裂纹在 DEM 内部（iface=0）
```

---

## 1. 八门证据链

| # | 物理问题 | 证据 | 结果 |
|---|----------|------|------|
| 1 | FEM 远场无球 | `n_proxy=0` | **PASS** |
| 2 | 板加载 DEM | plate–DEM contact | **PASS** |
| 3 | FEM–DEM 传力 | PC force | **PASS** |
| 4 | 界面不自断 | NEVER | **PASS** |
| 5 | DEM 内可破坏 | Bond-led | **PASS** |
| 6 | **破坏位置正确** | bond 178 @ 32813，DEM | **PASS** |
| 7 | **裂纹不进界面** | iface=0，34/0 | **PASS** |
| 8 | 传力量级 | reaction（松门槛） | **PASS** |
| | **Overall** | | **Accepted PASS** |

---

## 2. 关键量

| 量 | 值 |
|----|-----|
| n_sphere / n_attach / bonds | 112 / 36 / 199 |
| first_break | id=178，step=32813，DEM |
| dem_breaks / iface_breaks | 34 / 0 |
| peak_load / peak_pc_rms | ~1.40e5 / ~6.02e3 |
| imbalance_at_peak | ~0.385 |

---

## 3. 与产品默认的边界

```text
BR2_Projection_PA     ✅ Accepted PASS（实验路径）
BR2_Strip / 默认       Proxy 路径 ⏳ 未切换
```

---

## 4. 下一阶段（克制，另令）

从「能不能工作」转为「与 Proxy 路径是否可接受一致」。  
见 `docs/ADR027_BR2_Projection_vs_Proxy_Compare_Plan.md`。  
**不**删 Proxy、**不**改默认。

---

*Accepted PASS. Experimental path only. Default Proxy unchanged.*
