# 标定入口架构审计 + 最小执行方案

**日期：** 2026-08-26  
**性质：** 只读审计 + 设计（未改代码、未跑算例）  
**对照合同：** PureDEM + DISTANCE + SPACING=0.004 + 独立矩形试样 + 可靠 P–u  
**前置：** `Calibration_Baseline_Lock_20260826`（Execution = NOT READY）

---

## 1. 结论（先读）

**没有**现成 driver 同时满足合同五项。

**最接近者：** `driver/driver_br2_bpm_cal.c`（Make：`cal_elastic_ucs` / `cal_tension_scan`）。

**缺口类型（按优先级）：**
1. **建键策略** — 实际 `CONTACT`，锁要求 `DISTANCE`（主缺口）  
2. **SPACING 符号/离散对齐** — 无 `SPACING` 宏；仅有 `CAL_KN=2.4e8` 与 `E·0.004` 数值等价  
3. **入口/Makefile** — 无唯一 `br2_bpm_cal` phony；另有 disk/fulldisk 假 cal 分流  
4. **力通道** — 对本驱动 **已够用**（非缺口）  
5. **整个 driver** — **不必从零重写**；应以本文件为骨架做最小派生

---

## 2. 候选对照表

| 合同项 | `driver_br2_bpm_cal.c` | `driver_br2_fracture.c` PureDEM（BPM_PACK） | Bond_PB SC 族 | G0 / 非 BPM fracture |
|--------|------------------------|---------------------------------------------|---------------|----------------------|
| PureDEM（无 FEM 材料体） | **是** | 是（dem_only；盘几何） | 是（梁） | 否（FEM+Proxy） |
| DISTANCE | **否** → `CONTACT` | **否** → `bpm_n0_install_bonds` 强制 `CONTACT`（main 里先写 DISTANCE 会被覆盖） | **是** | **是** |
| SPACING=0.004 | **否**（无宏；kn 数值≈2.4e8） | **是** | 否（多为 0.005） | **是** |
| 独立矩形试样 | **是** W=0.05 H=0.10 | **否** 巴西盘/走廊 | 梁盒，非材料标定条 | **否** 盘 |
| 可靠 P–u | **是** `grip_reaction`→`sigma_eps.csv` | **否** load/mapx 分裂（archived） | 端力/截面，非 σt 标定包 | 板反力（耦合） |
| Elastic E,ν 槽 | **有**（UCS 压，immortal Ft） | 无独立材料槽 | 微观 EA/EI 比 | 弹性 BR2≠材料 E |
| Direct tension Ft→σt | **有** | 无（巴西间接） | 无 | 无 |
| 独立程度 | 中（~600 行专用） | 低（8000+ 宏丛林） | 中（力学探针） | 低 |

**排序（贴近合同）：**  
`bpm_cal` ≫ Bond_PB（仅 DISTANCE）> PureDEM fracture（仅 SPACING+PureDEM）≫ 耦合 BR2。

---

## 3. 缺口究竟是什么

### 3.1 对 `bpm_cal`（最近邻）

| 缺口 | 是否缺 | 说明 |
|------|--------|------|
| 仅入口/Makefile | **部分缺** | 缺唯一 phony；`cal_elastic_disk` / `fulldisk_FtSTAR` 误挂 fracture 源 |
| 建键策略 | **主缺** | `install_cs_bonds`：`proto_bond_policy=CONTACT` + 相对间隙判据；未走 `bond_search_neighbor[DISTANCE]` |
| 力通道 | **不缺** | `F_avg`/`uy`/`sigma_eps`/`E_nu_fit`/`tension_summary` 自洽 |
| 整个 driver | **不缺** | 已有 pack、grip BC、UCS 弹性、直拉、破断统计 |

### 3.2 重要澄清：PureDEM 巴西也不是 DISTANCE

`driver_br2_fracture.c` 在 `main` 设 `DISTANCE`，但 `BR2_BPM_PACK` 路径随后调用 `bpm_n0_install_bonds()`，**再次设为 CONTACT** 并用 gap 相对容差建 FF 键。  
→ 不能把 “PureDEM + SPACING=0.004” 误认为已满足锁的 DISTANCE。

---

## 4. 最小改动方案（设计；未实施）

目标：得到**真正独立**的 calibration driver，最小试验：

1. **Elastic：** E、ν  
2. **Direct tension：** Ft → σt  
3. UCS 全强度 / shear：**后续**，本阶段不进范围

### 4.1 推荐策略（最小）

```text
基座复用: driver_br2_bpm_cal.c
动作:     派生新文件（禁止原地改产品/诊断宏丛林）
名称例:   driver_calib_rect_v0.c + Make: calib_elastic / calib_tension
```

**必改（相对 bpm_cal）：**

| # | 改动 | 目的 |
|---|------|------|
| 1 | 建键改为 `DISTANCE` + `bond_search_neighbor()`（或等价 rcut 判据），删除/旁路 CONTACT gap 手写双循环 | 满足锁 B |
| 2 | 引入并冻结报告用 `SPACING=0.004`；`kn` 初值可仍 `CALIBRATABLE`（工作点可= E·SPACING 或现 CAL_KN，须在表头声明） | 满足离散基线 |
| 3 | 单一 Make 入口：`calib_elastic`、`calib_tension`；**禁止**链到 `BR2_BPM_N0_SRC` | 入口唯一 |
| 4 | OUT 前缀新目录（如 `Result/CALIB_rect_*`），不覆盖 archived `BR2_BPM_CAL_*` | archived 纪律 |
| 5 | 报告头强制：`bond_policy=DISTANCE, SPACING=0.004, Ft*=..., kn/ks=CALIBRATABLE` | 账本 |

**多分散粒径 vs DISTANCE 风险（设计约束）：**  
现 bpm_cal 用 `R∈[0.0016,0.0024]`。全局单一 `rcut` 的 DISTANCE 对多分散不自然。最小两选一（实施前需再拍板）：

- **M1（更贴 SPACING 锁）：** 标定用 **均匀 R=SPACING/2=0.002** 矩形填充（SC 或等径随机），`rcut = SPACING * 1.05`（或 1.42，须固定一种）  
- **M2（更贴现 packing）：** 保留 PSD，但 DISTANCE 定义为 `dist ≤ α(Ri+Rj)`（α≥1）——语义近 CONTACT，须在锁中**显式批准**为 “DISTANCE 标定变体”，否则仍 CONFLICT

**建议默认设计倾向：M1**（与 SPACING=0.004 同义最干净）。

### 4.2 非最小 / 不推荐

- 在 `driver_br2_fracture.c` 上长出矩形标定（宏爆炸、P–u 不净）  
- 用 Bond_PB 悬臂当 Ft→σt（试验定义错）  
- 只改 Makefile 指向现 bpm_cal 并宣称 READY（policy 仍 CONFLICT）

---

## 5. 可复用 vs 须重做

### 可复用（库/模块，不改物理模型内核）

| 模块 | 路径/符号 |
|------|-----------|
| SoA / init / dem_step | `proto_soa`, `dem_solver`, `sphere_clear_force` |
| 键力 / 破断 | `bond_force`, `bond_break`, `bond_create` |
| DISTANCE 邻域搜索 | `bond_search_neighbor`（DISTANCE 分支） |
| 矩形致密堆积（若选 M2） | `sphere_pack_rect_dense` |
| bpm_cal 试验编排 | grip 标记、驱动、`grip_reaction`、σ–ε 采样、E/ν 拟合、直拉 Ppeak/valid 逻辑 |
| Make 链接集合骨架 | `BR2_BPM_CAL_SRC` 中除 driver 外的对象列表 |

### 必须重新实现 / 派生重写（driver 层）

| 项 | 原因 |
|----|------|
| 建键安装函数 | CONTACT 手写 → DISTANCE+rcut 合同 |
| 粒径/SPACING 几何策略 | M1 均匀格 vs 现 PSD |
| Make 唯一入口与 OUT 命名 | 消除假 cal |
| 报告头与 Lock 字段 | 基线锁合规 |
| （可选）弹性模式命名 | 现为 UCS 压缩测 E,ν；可保留算法，改报告名 `elastic_uniaxial` 以免与“UCS 强度”混淆 |

### 本阶段不要实现

| 项 | 原因 |
|----|------|
| 巴西盘验证驱动 | 链末端；P–u 未统一 |
| UCS 峰值强度 / shear | 用户规定后续 |
| c / φ | 能力未开 |
| 改 `proto_types.h` 产品默认 CONTACT | 锁明确不解冻 |

---

## 6. 最小试验合同（派生 driver 必须支持）

### T1 Elastic（E、ν）

- Ft immortal  
- 单轴（现实现为压缩 grip）  
- 读数：仅 `sigma_eps.csv` → `E_nu_fit.csv`  
- 输出：`E_model`, `nu_model`；kn/ks 表头为 CALIBRATABLE 工作点  

### T2 Direct tension（Ft → σt）

- 标距区 Ft = Ft\* 候选；grip immortal  
- 读数：`sigma_eps.csv` + `tension_summary.csv`  
- 输出：`Ppeak`, `sigma_t_macro`, `valid`, `Ft_micro`  

### 不做（v0）

- UCS 强度、剪切盒、巴西  

---

## 7. 工作量量级（设计估计，非排期承诺）

| 方案 | 相对 bpm_cal | 风险 |
|------|--------------|------|
| 派生 + M1（均匀 R + DISTANCE） | **小**（driver 级几十～百行量级逻辑变更 + Make） | 拓扑相对现 archived CAL 不可比（预期） |
| 派生 + M2（PSD + α(Ri+Rj)） | **小** | 与锁 DISTANCE 语义需书面批准 |
| 改造 fracture PureDEM | **大** | P–u、几何、宏耦合 |

---

## 8. 一句话

**最近邻是 `driver_br2_bpm_cal.c`；缺的不是整个驱动也不是力通道，而是建键策略（CONTACT→DISTANCE）加 SPACING/入口对齐；最小路径是派生独立 calib driver（复用 grip 试验与 DEM 核），先交付 Elastic + Direct tension。**
