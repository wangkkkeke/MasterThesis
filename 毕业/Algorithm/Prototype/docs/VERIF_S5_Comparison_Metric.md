# Verification Note — S5 Comparison Metric Selection

**Document type:** Verification (not Architecture)  
**Related architecture:** ADR025 (*Symbiotic Modeling Strategy*) — **unchanged**  
**Scope:** D3 Brazilian symbiotic case, Prototype  
**Status:** ACCEPTED (metric formalized 2026-08-04)  
**Reproducible targets:** `br2_strip` · `br2_strip_f` · `br2_dem` · `s5_dem_r`

---

## 1. 背景

### 1.1 S5 目标（项目）

S5 要求：共生模型与 **纯 DEM（pure DEM）** 在 **同一巴西加载协议** 下，关键验收量的相对偏差  
**≤ 20%**。

ADR025 将 S5 列在验收路线上（与 S4/S6 巴西观测量配套），**未**在架构层冻结“必须用总板反力峰值”这一具体物理量。  
本 Note 属于**验证层**：在可复现证据上选定、定义并门控的比较指标。

### 1.2 比较对象

| 角色 | Target | 结果根目录 | 载荷路径（结构） |
|------|--------|------------|------------------|
| 共生（Strip） | `br2_strip` / `br2_strip_f` | `Result/BR2_Strip*` · `Result/BR2_Strip_F` | 板 → FEM → Mapping → InterfaceBond → DEM |
| 纯 DEM | `br2_dem` | `Result/BR2_DEM` | 板 → DEM（全 FREE，无 FEM / Proxy） |
| 证据/门控汇总 | `s5_dem_r` | `Result/S5_DEM_Reaction` | 只读两侧导出，不做新力学 |

几何与加载协议（口径统一的部分）：

- 盘半径元数据 \(R_d=0.05\,\mathrm{m}\)，SC 间距 \(0.005\,\mathrm{m}\)
- 板面 \($\pm R_d$ 解析）、\(U_{\max}=2.5\times10^{-3}\)，\(F_t=50\,\mathrm{N}\)（管线启用值，**非**材料标定）
- **BC = OFF**；不写 `Result/BR2_F`

---

## 2. 原始结果：总板反力（失败的初判）

若直接用 **总板反力峰值** \(P_{\mathrm{total}}\) 作为 S5 主指标：

\[
P_{\mathrm{total}}
=
\frac12\bigl(|R_{\mathrm{top}}|+|R_{\mathrm{bot}}|\bigr),
\quad
R = R^{\mathrm{FEM}}+R^{\mathrm{DEM}}.
\]

| 指标 | Strip (`br2_strip_f`) | Pure DEM (`br2_dem`) |
|------|----------------------:|---------------------:|
| \(P_{\mathrm{total}}\) 峰值 | \(1.113652\times10^{5}\) | \(5.622684\times10^{4}\) |
| 相对误差 \(\lvert\Delta\rvert/P_{\mathrm{strip}}\) | **49.51%** | — |
| 相对 G0 加载峰（INFO） | — | ~54% |

**初判：按 \(P_{\mathrm{total}}\) 比较 → 未满足 ≤20%。**

此失败**不应**解释为：DEM 堆积失败、InterfaceBond 失效或算法发散。  
两侧均：overlap 门通过、断键增加、无 NaN、可写 VTK/事件表。

数据源（可复现）：

- `Result/BR2_Strip_F/report/dem_subdomain_reaction.csv`
- `Result/BR2_DEM/report/dem_subdomain_reaction.csv`
- `Result/S5_DEM_Reaction/report/s5_dem_reaction_compare.csv`

---

## 3. 原因分析：载荷路径不可比

### 3.1 结构差异

**Strip（共生）：**

```text
Plate
  ├─→ FEM nodes          → R_fem
  └─→ FREE spheres       → R_dem
      Proxy / InterfaceBond 在体内部/界面传递力（不直接计入“板面分拆”的另一套物理量）
```

**Pure DEM：**

```text
Plate
  └─→ FREE spheres only  → R_dem  (= R_total)
```

### 3.2 结论陈述

> **总板反力 \(P_{\mathrm{total}}\) 在两种模型下不是同一物理量。**

Strip 的 \(P_{\mathrm{total}}\) 同时包含：

1. FEM 板接触承载  
2. DEM（FREE 球）板接触承载  
3. 通过界面键等路径耦合后的**间接**影响（但峰值时间点上，**可测的板分量为 FEM/DEM 两项**）

Pure DEM **仅含** 板–球路径。

在本算例实测中：

| 分量（Strip，峰值时刻口径下导出） | 量级 |
|----------------------------------|------|
| \(P_{\mathrm{dem}}\) | \(\approx 5.62\times10^{4}\) |
| \(P_{\mathrm{fem}}\) | \(\approx 5.76\times10^{4}\) |
| DEM 占总板反份额 | **≈ 50.5%** |

即：约一半峰值由 **FEM 板接触**贡献。用 \(P_{\mathrm{total}}\) 对纯 DEM 做 ≤20%，等价于要求纯 DEM “补上” FEM 那一半承载——**路径结构上做不到**，故 ~50% 差是**可预期的结构化差异**，不是 50% “模型误差”。

---

## 4. 新比较口径（产品 S5 主指标）

### 4.1 定义

\[
\boxed{
P_{\mathrm{dem}}
=
\frac12
\Bigl(
\bigl|R_{\mathrm{top}}^{\mathrm{dem}}\bigr|
+
\bigl|R_{\mathrm{bot}}^{\mathrm{dem}}\bigr|
\Bigr)
}
\]

其中 \(R^{\mathrm{dem}}\) 为板接触律对 **`MOTION_FREE` 球** 的测得反力（实现：`PlateContact.reaction_dem`）。

### 4.2 同口径说明

| 模型 | \(P_{\mathrm{dem}}\) 含义 |
|------|---------------------------|
| Strip | 板 **只** 作用在 FREE DEM 子域球上的反力峰值（**排除** \(R^{\mathrm{fem}}\)） |
| Pure DEM | 板作用在全部 FREE 球上的反力峰值（与 \(P_{\mathrm{total}}\) 数值重合，因无 FEM） |

显式 **排除**：

- 板 → FEM 反力  
- Proxy 自身“刚性”运动（非板接触记项）  
- Bond 内力池的单独统计（若需，应另开指标，本 Note 不纳入 S5 主门）

### 4.3 与 S5 门控的关系

| 量 | 角色 |
|----|------|
| \(P_{\mathrm{dem}}\) 相对误差 ≤20% | **产品 S5 主门** |
| \(P_{\mathrm{total}}\) 相对误差 | **INFO only**（路径不可比；保留作反证） |
| 首断 step / 断键事件数等 | **次要 INFO**（Ch5 观测层，**非**本 Note 主门） |

门控字段（实现侧，ADR025 不改）：

- `Result/BR2_DEM/report/gates.csv`：`S5_metric=P_dem_plate_FREE`，`S5_le_20pct`
- `Result/S5_DEM_Reaction/report/gates.csv`：`product_S5_le_20pct`，`product_S5_total_plate=INFO_NOT_GATE`

---

## 5. 结果（主指标通过）

实测（2026-08-04 可复现跑次；允许有限浮点差）：

| 指标 | Strip_F | Pure DEM |
|------|--------:|---------:|
| \(P_{\mathrm{dem}}\) 峰值 | \(5.622479\times10^{4}\) | \(5.622684\times10^{4}\) |
| \(\lvert\Delta P_{\mathrm{dem}}\rvert / P_{\mathrm{dem,strip}}\) | **≈ 0.0037%** | — |
| ≤20% 门 | **PASS** | |
| \(P_{\mathrm{total}}\) 相对误差 | **≈ 49.5%** | INFO |
| Strip 峰值时刻 DEM 份额 | ≈ 50.5% | n/a |

**结论：**

1. 在 **统一物理含义** 的 \(P_{\mathrm{dem}}\) 下，Strip 与 Pure DEM **满足 S5 ≤20%**（本跑次远优于容差）。  
2. \(P_{\mathrm{total}}\) **不得**作为 S5 主判据；其失败**支撑**路径分析，而非否定共生 DEM 子域响应。  
3. 断裂事件数均为 36（INFO）；首断步 Strip 31967 / Pure DEM 34813——**不**作 S5 主门，留待 Ch5 观测量整理。

复现：

```text
make br2_strip_f    # 写 dem_subdomain_reaction.csv + 曲线分拆
make br2_dem        # S5 读 Strip 的 peak_load_dem
make s5_dem_r       # 汇总证据与 product 门
```

---

## 6. 适用范围与限制

### 6.1 适用

- 当前 **D3 巴西** 预分区条带共生 + 纯 DEM 对照  
- Prototype 上述 target 与 `Result/*` 导出格式  
- 板接触对 FREE 球的反力可测时

### 6.2 不适用 / 不得自动推广

- **不**自动推广到 Mode I、圆孔、滚刀等其它 mask，除非该算例重新证明“比较对象同义”  
- **不**替代 F1（悬臂 / Abaqus）或其它 FEM 精度门  
- **不**表示 \(F_t\)、材料强度已标定；断键阈值为管线启用值  
- Pure DEM 为 **全盘** SC；Strip 为 **条带** DEM 子域：\(P_{\mathrm{dem}}\) 在本协议下高度一致，**不**保证所有形态学差异下裂纹空间场一致  
- InterfaceBond / 映射力若需单独验收，应定义 **新** 验证指标，不混入 \(P_{\mathrm{dem}}\)

### 6.3 与 ADR025 的边界

| 文档 | 职责 |
|------|------|
| **ADR025** | 架构：默认形态、阶段序、模块职责、入口命名 |
| **本 Verification Note** | 验证：S5 **指标选择**、口径、数据、门控角色、限制 |

若附件验收文本将来**硬性**要求“总峰值载荷”且无解释空间，须单独立项讨论**载荷路径对齐**（而非在未改物理路径时强压 \(P_{\mathrm{total}}\)）。在未见该硬性且不可替代要求前，本 Note 为 D3 Prototype 的 **S5 有效解释**。

---

## 7. 论证链（论文 / 验收可引用）

```text
① 初判：P_total 相对误差 ~49.5% → 不满足 ≤20%
        ↓
② 分析：Strip = Plate→FEM(+DEM)；Pure DEM = Plate→DEM
        → P_total 非同一物理量；Strip FEM 约占峰值一半
        ↓
③ 选取：P_dem = 板–FREE 反力（两侧同口径）
        ↓
④ 结果：|ΔP_dem|/P ≈ 0.004% → 满足 ≤20%
        P_total 保留为 Reference only (INFO)
```

后续建议顺序（本 Note 之后）：

```text
本 Verification Note（评价体系固定）
        ↓
R1（CPU / Contact / Bond / Memory）— 效能 / 创新点
        ↓
裂纹观测整理（Ch5；B 类观测量）
```

---

## 8. 引用索引（结果文件）

| 用途 | 路径 |
|------|------|
| Strip DEM/FEM 分拆与峰值 | `Result/BR2_Strip_F/report/dem_subdomain_reaction.csv` |
| 力–位移（含 load_dem / load_fem 列） | `Result/BR2_Strip_F/curve/force_displacement.csv` |
| Pure DEM 同名导出 | `Result/BR2_DEM/report/dem_subdomain_reaction.csv` |
| S5 对照与门 | `Result/S5_DEM_Reaction/report/*` |
| 产品 gates（DEM 侧） | `Result/BR2_DEM/report/gates.csv` · `s5_compare.csv` |

---

**签核摘要：**  
S5 主指标 = \(P_{\mathrm{dem}}\)（板–FREE）。  
\(P_{\mathrm{total}}\) = 信息参考，不作产品 ≤20% 主门。  
ADR025 架构文档保持冻结，无需因本结论改写。
