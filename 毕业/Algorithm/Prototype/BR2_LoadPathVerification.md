# BR2 — Load Path Verification（验收规范 · FROZEN）

**状态：** Design Frozen（2026-07-22）  
**前置：** RN011 Energy Consistency **CLOSED**（`RN011_Summary.md`）  
**原则：** 不讨论 Energy Birth；只审计载荷是否沿物理路径正确传递。  
**纪律：** BR2-A **只能观察，不能修复**。

---

## 0. 项目阶段与冻结原则

```
P0  架构                         √ Frozen
P1  Proxy                        √ Frozen
P2  Bond                         √ Frozen
P3  Mapping                      √ Frozen
P4  Coupling Time Synchronization √ Frozen
────────────────────────────────────────────
P5  Brazilian Verification
      ├── BR2  Load Path          ← 当前
      ├── BR3  Mechanical
      ├── BR4  Benchmark
      └── BR5  Fracture
```

**P4 之后：** 默认不是算法问题，而是验证问题。  
**Load Path 疑问：** 先定位掉载层级，再讨论改代码。

### 路线图

```
RN011  Energy Consistency          √ CLOSED
  ↓
BR2    Load Path Verification
  ↓
BR3    Mechanical Verification
  ↓
BR4    Brazilian Benchmark
  ↓
BR5    Fracture Verification
```

| 子项 | 名称 | 核心问题 |
|------|------|----------|
| **BR2-A** | Interface Integrity Audit | 分区界面力链是否断？（非 DEM 承力占比） |
| **BR2-B** | Interface Continuity | \(u\)、traction、FEM→PF→DEM 应力连续 |
| **BR2-C** | Stress Field | 中心拉应力、\(\sigma_{yy}\)、经典 Brazilian 应力场 |
| **BR2-D** | Failure Pattern | 中心贯裂纹（仅 BR2-C PASS 后） |

**η 为诊断量，非 BR2-A PASS 主指标。**  
**Reaction Equilibrium 是 Layer 4 的最终指标，不是第一诊断。**

---

## 1. BR2-A — Interface Integrity Audit

**验收问题：** FEM–DEM 分区界面的力传递是否完整？（**接口有没有断**）  
**非验收问题：** DEM 是否承担大部分墙力 / η 是否接近 50%。

物理路径：

```
Wall → FEM 主体 → PF 界面 → DEM 裂纹区
```

DEM 的价值是**开裂与非连续**，不是整盘主承载。

### 1.1 载荷链路

```
Wall
  ├── Wall → FEM
  └── Wall → DEM
        ↓
Proxy
        ↓
Bond (PF / FF)
        ↓
Mapping
        ↓
Reaction (R_top / R_bot)
```

### 1.2 四层守恒（强制顺序）

> **每一级必须守恒通过后，才进入下一级诊断。**

#### Layer 1 — Wall 输入

```
Wall → F_wall
```

检查：墙输出（`reaction_fem + reaction_dem`）在 Ramp 平台期是否稳定。  
**L1 不守恒 / 不稳定 → 停止，不查下层。**

#### Layer 2 — Wall → FEM + DEM

```
F_wall ≈ F_fem + F_dem
```

检查：墙总输出与 FEM/DEM 分流之和的相对误差。

#### Layer 3 — Interface

检查：

- PF Bond 力（不是 Bond 数量）
- **Proxy ↔ Free 作用反作用**（PF 通道 `|F_proxy| ≈ |F_free|` 来自 Bond 记账）
- Mapping 力 vs Proxy 反力

**若 Interface 开始掉载 → 不查 Reaction。**

#### Layer 4 — Reaction（最终验收）

```
R_top ≈ R_bottom
```

仅当 L1–L3 通过时，Reaction 不平衡才有归因意义。

---

### 1.3 CSV（列名永久冻结，禁止改名）

路径：`Result/BR2_A/curve/load_path.csv`

**所有 BR2 子阶段共用此列名（BR2-A 首版）：**

```csv
step,wall,fem,dem,proxy,free,interface,reaction_top,reaction_bot,residual
```

| 列 | 定义 |
|----|------|
| `step` | 步号 |
| `wall` | 本步两墙输出力模长和：`R_top + R_bot`（= 墙施加总量） |
| `fem` | 两墙 `reaction_fem` 之和 |
| `dem` | 两墙 `reaction_dem` 之和 |
| `proxy` | Bond 后 Proxy 球 `|sphere_f|` 之和（mapping 前） |
| `free` | Bond+DEM 墙后 Free 球 `|sphere_f|` 之和 |
| `interface` | 活跃 PF Bond 的 \(\sum|F_n|\) |
| `reaction_top` | Top 墙 `reaction_fem + reaction_dem` |
| `reaction_bot` | Bottom 墙 `reaction_fem + reaction_dem` |
| `residual` | L4：\(\|R_\mathrm{top}-R_\mathrm{bot}\|/\max(R_\mathrm{top},R_\mathrm{bot},\epsilon)\) |

`time` 写入 `report.txt` / `sankey.txt`，不进 CSV（保持 10 列冻结）。

---

### 1.4 ASCII Sankey（必交付物）

路径：`Result/BR2_A/log/sankey.txt`（Ramp 平台期至少 3 个快照）

```text
Wall                         100.0 N
 │
 ├── FEM                      63.0 N  (63.0 %)
 │      └── Interface         18.0 N  (PF bond channel)
 │              └── Mapping   17.8 N
 │
 └── DEM                      37.0 N  (37.0 %)

Residual (L4 balance)          0.8 %
First FAIL layer: L3 | L4 | NONE
```

---

### 1.5 Report

路径：`Result/BR2_A/log/report.txt`

必含：BR1.3+SYNC 配置、四层 PASS/FAIL、`verdict_layer`、与 RN011 边界声明。

---

### 1.6 通过标准（Target / Expected）

阈值分两级，避免不同模型尺寸反复改规范：

| 层级 | 量 | Expected | Target |
|------|-----|----------|--------|
| L1 | 平台期 `wall` 漂移 | < 0.5% | < 1% |
| L2 | \(\|wall-(fem+dem)\|/wall\) | < 0.5% | < 1% |
| L3 | Interface 掉载（相对 PF 通道） | < 0.5% | < 1% |
| L3 | Proxy↔Free PF 反作用残差 | < 0.5% | < 1% |
| L4 | `residual`（Reaction 平衡） | < 5% | < 10% |

**PASS：** 平台期 ≥3 快照全部满足 **Target**。  
**WARN：** 满足 Target 但未达 Expected。  
**FAIL：** 任一快照超 Target → 记录 `verdict_layer`，**不得启动 BR2-B**。

修订阈值须在本文件版本化记录，禁止口头更改。

---

## 2–4. BR2-B / C / D（摘要）

| 阶段 | 前置 | 核心 |
|------|------|------|
| BR2-B | BR2-A PASS | 位移/速度 jump、traction |
| BR2-C | BR2-B PASS | 应力场 vs 经典 Brazilian |
| BR2-D | BR2-C PASS | 裂纹、峰值荷载 |

---

## 5. 实现约束

1. BR2-A 使用 **BR1.3 + `coupling_step` SYNC**；不改 P4 冻结参数。
2. **只观测，不修复**；禁止边审计边改 solver。
3. Energy 量可记录，不参与 BR2 PASS/FAIL。

---

## 6. 实现入口

```
make br2_a
proto_br2_a.exe
```

输出：`Result/BR2_A/`  
驱动：`driver/driver_br2_a_load_path_audit.c`
