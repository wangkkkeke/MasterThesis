# B5 Cutter Verification Design — 二维压入最小可验证模型

**Status:** **Design FROZEN**（2026-08-26；双轨身份 2026-08-27 修订）  
**Formal Verification:** **BLOCKED** by B4 material calibration  
**Exploratory (B5-E):** **ALLOWED**（工程探针；非正式验收）  
**Path:** `Prototype/B5_CUTTER_VERIFICATION_DESIGN.md`  
**ADR025 ID:** S7  
**Acceptance:** Acceptance B（2.6.2），编号 B5（仅 Formal）  

对照：`BRAZILIAN_VERIFICATION_DESIGN.md`  
顺序：Geometry → Material → Boundary → Outputs → Acceptance → Coding  

本文档冻结设计层拓扑与验收定义。正式 Verification 的毫米绝对值须等 B4 `kn / ks / Ft` 锁定后回写第 1.2 节。  
**本修订回合仍不写 Driver / 不加凸圆弧 / 不建 Gmsh**；仅冻结双轨身份。

---

## 0. 状态与硬门

```text
B5 Design                 = FROZEN
B5 Formal Verification    = BLOCKED   （等 B4 kn / ks / Ft）
B5 Exploratory (B5-E)     = ALLOWED
```

### 0.1 结果身份隔离（规范性）

| 根目录 / 身份 | 用途 | 可否宣称正式 PASS |
|---------------|------|-------------------|
| `Result/B5E_*` | 工程探针与开发调试 | **否** |
| `Result/B5_*` | B4 材料锁定后的正式 Verification | 仅 Formal 门通过后 |

- B5-E **不得产生 / 宣称正式 PASS**
- 文献参数只作探索材料与现象参考，**不替代** MultiFracS 的 `kn / ks / Ft` 标定
- 正式论文 / 验收叙述只引用 `B5_*`，不引用 `B5E_*` 数值当 Acceptance B

### 0.2 双硬门

**Formal：**

> B4 `kn / ks / Ft` 未锁定 → 禁止正式 B5 Verification 编码收尾、禁止写正式绝对值进第 1.2 节、禁止 `Result/B5_*` PASS。

**Exploratory：**

> 允许并行开发探针，回答 Contact / 压入 / mask / 断键 / 剥落 / Proxy / VTK 等工程问题；材料可用文献量级演示参数，但必须在报告中标注 `exploratory, not MultiFracS calibrated`。

本文件设计层（几何比例、mask、凸圆弧接触定义、输出与正式验收门）不再改。B4 锁定后只允许：一次性写入正式绝对尺度并回写第 1.2 节。

验证问题（Formal 唯一）：

> ADR025 能否把刀下局部破碎区正确嵌入 FEM 远场。

形态：

```text
FEM 远场 → Proxy / InterfaceBond → DEM 口袋 → 刚体凸圆弧刀接触
```

### 0.3 Exploratory 阶梯（B5-E）

```text
E0  只验证凸圆弧 Contact
 ↓
E1  文献量级材料 + Pure DEM 单刀压入
 ↓
E2  文献量级材料 + FEM–DEM 共生单刀压入
 ↓
E3  SYM vs Pure DEM 观察性比较（非 ≤20% 正式门）
 ↓
E3-FEMCONTACT  刀误碰 FEM 顶面根因审计（当前）
 ↓
（FEM top contact RESOLVED 后）再考虑升格 / 正式 B5
```

E0–E3 输出只进 `Result/B5E_*`。

### 0.4 B5-E 运行状态（2026-08-27，E3-FIX 后）

```text
E0                 = exploratory_ok
E1-PACK            = exploratory_ok
E1-PureDEM (SC)    = exploratory_ok
E2-SYM             = exploratory_ok  （DEM-only cutter gate ON；ParaView gate PASSED）
E3-Compare         = exploratory_compare_ok
E3-FEMCONTACT      = exploratory_root_cause_confirmed
E3-FIX             = DEM-only gate applied; F_fem(cutter)≈0 verified
B5 Formal          = BLOCKED（仍等 B4；且 Formal 未开跑）

Finding (locked):
  Cutter → DEM contact     = VERIFIED
  Cutter → FEM top contact = RESOLVED（E2: wall.apply_fem = NULL）
  Prior F_peak≈3.26e5      = spurious Cutter→FEM path（非耦合本质）
  Post-fix: F_total ≈ F_dem ≈ 1.25e3  （vs PureDEM ≈ 1.28e3）
```

硬约束：刀只允许打到 DEM 口袋，**禁止**打到 FEM 表面 — E2 现已用 `wall.apply_fem = NULL` 落实。  
本问题不通过改 `kn/Ft/packing/gap_tol` 解决。正式 ≤20% 门仍未启用。

### 0.5 E2 ParaView 观感门禁（LOCKED 2026-08-27，PASSED）

**定位：** 验证刀具接触 → 局部 DEM 破坏 → FEM 远场承载的共生闭环。  
**形态：** 三维颗粒表示下的**二维压入破岩**（不是 3D 滚刀；真滚刀 = 贯入 + 滚动，属下一阶段）。  
**对照文件：** `Result/B5E_E2_sym_indent/log/vtk_paraview.txt`

过程清单：

```text
① 刀具完整压入
 ↓
② 刀尖接触 DEM
 ↓
③ first_break 附近出现第一批断键
 ↓
④ Crack / BondBroken 区持续扩大
 ↓
⑤ 刀下形成局部破碎区
 ↓
⑥ 颗粒发生明显位移和重排
 ↓
⑦ 最大贯入结束
```

**必须有：** 球体无明显互穿；刀具始终清楚可见；裂纹/断键连续增长；颗粒运动可见；VTK 足够密（约每 100 step，全过程约 56 帧，覆盖 first_break）。  

**不要求：** 碎屑飞出；大块抛射；冲击观感；温度；真滚动刀运动。  

**不在本门禁改：** 为飞溅而改阻尼 / 加载卸载 / 自由空间（属另一套动力学展示档）。

状态：`E2 ParaView gate = PASSED`（人工过检 2026-08-27）。

### 0.6 与 B6 的边界

三维滚刀（贯入 + 滚动）**不**在 B5 内升维实现。  
另见：`B6_DISC_CUTTER_DESIGN.md`（**Design FROZEN**；下一步 B6-E0；不编码直至明确授权）。

---

## 1. Geometry

准二维平面应变：矩形岩块挤出一层，`NZ = 1`。正式网格只走 Gmsh（ADR026）。Driver 不建网。

### 1.1 比例冻结（当前有效）

特征尺寸 `L_c = R_c`（刀尖半径）。

| 量 | 冻结值 |
|----|--------|
| 岩块宽 `W` | `8 L_c` |
| 岩块高 `H` | `8 L_c` |
| 厚度 `t` | `SPACING`（当前标定锁 0.004 m，随 B4 终锁） |
| DEM mask | 顶面居中矩形口袋；半宽 `3 L_c`，深度 `3 L_c` |
| 最大贯入 `δ_max` | `≤ 0.3 × mask depth` |
| 粒子下限 | `R_c / SPACING ≥ 6`；mask 内每个方向 ≥ 8 个球 |

Mask 外保持 FEM。禁止 DEM 覆盖整块岩块。

### 1.2 绝对值（正式空，待 B4；探索另账）

**Formal：** B4 `kn / ks / Ft` 锁定后一次性填写下表，不得分多次改拓扑。

| 量 | 值 | 备注 |
|----|----|------|
| `SPACING` | _TBD_ | 抄 B4 终锁 |
| `R_c` | _TBD_ | `L_c` |
| `W`, `H`, `t` | _TBD_ | 由比例算出 |
| mask 半宽 / 深度 | _TBD_ | `3 L_c` |
| `δ_max` | _TBD_ | `≤ 0.3 × mask depth` |
| `v` | _TBD_ | 准静态 / 低速 |

**Exploratory：** 可自选满足第 1.1 比例与粒子下限的临时毫米数；只记入 `B5E_*` 报告，**不回写**本表冒充 Formal。

### 1.3 三模型同一外轮廓

| 模型 | 结构 |
|------|------|
| **Pure FEM**（B1-Ref） | 全岩块 FEM |
| **Pure DEM**（B0） | 全岩块 DEM |
| **Symbiotic** | FEM 远场 + DEM mask + Proxy / InterfaceBond |

### 1.4 网格来源

- Formal：`Prototype/gmsh/cutter/block_b5.geo` → `block_b5.msh`（B4 后正式尺度）
- Exploratory：可用简化 / 临时网格，结果只进 `B5E_*`；不得冒充正式 Verification 网格
- Physical 1 = 整块试样
- Physical 6 = 刚体刀（可有 Tet，**禁止布球**）
- DEM mask **不**写入 `.geo` 作为标定自由度（ADR026）；由 Driver Clip / Mask 控制

---

## 2. Material

**Formal：** 完全复用 B4 最终锁定的 `E, ν, ρ, SPACING, kn, ks, Ft, gap_tol, bond_policy`。正式 B5 **不重新标定**。

**Exploratory：** 可用文献量级演示参数做探针；报告须标注 `exploratory, not MultiFracS calibrated`。文献微参不得直接写成已标定 `kn / ks / Ft`。

B4 未锁时：Formal 开工否决；B5-E 不否决。

---

## 3. Boundary / 刀具 / 接触

### 3.1 刀具

- 刚体凸圆弧 / 圆盘刀尖，单一简化轮廓
- 初始与岩块顶面中点相切
- **不参与** FEM–DEM 共生，只作刚体接触体
- 无滚动：仅竖向位移 `-y`
- 无温度
- 刀–岩 **不建 Bond**

### 3.2 接触（不得复用凹圆弧）

现有 `PLATE_GEOM_ARC` 是巴西凹圆弧（`pen = d - R`），**不能**当刀尖。

B5 在现有 Rigid Plate Contact / 罚函数框架上 **单独增加凸圆弧**：

```text
pen = R_c - d
```

反力为测量值，不是 BC。`F` 定义为 **刀总反力**（FEM 接触 + DEM 接触之和）。三模型同一 `F` 定义。

共生硬约束：刀只允许打到 DEM 口袋，**禁止**打到 FEM 表面。mask 半宽 `3 L_c` 服务此约束。

### 3.3 加载

- 刀具竖直向下恒速压入
- 准静态 / 低速
- `u = min(v t, δ_max)`，到达后停止
- 编码时复用 `PlateMotionLaw` RAMP：`v = δ_max / T`
- 滚动关闭

### 3.4 岩块约束

- 底面固定
- 两侧 `u_x = 0`（平面应变）
- 顶面除刀具接触外自由

三模型同一套边界。

---

## 4. Interface（ADR025，不改策略）

```text
Far field     pure FEM
Interface     Proxy Layer + Mapping + InterfaceBond
DEM pocket    FREE + internal bonds（顶面自由；左 / 右 / 底为界面）
```

- 不在线 FEM→DEM 转化（非 A0）
- Identity / SYNC / Bond 核冻结，B5 不改

---

## 5. Outputs

目录：

```text
Result/B5_SYM/   Result/B5_DEM/   Result/B5_FEM/     # Formal only
Result/B5E_*/                                           # Exploratory only
    curve/    force_penetration.csv, broken_ratio.csv
    events/   bond_break.csv
    vtk/      BondState
    log/      report.txt   # B5E 须含 exploratory, not MultiFracS calibrated
```

只冻结 6 个核心量：

| # | 量 | 定义 |
|---|----|------|
| 1 | `F–δ` | 刀总反力 vs 贯入深度（主定量） |
| 2 | `F_peak` | 曲线最大 `\|F\|` |
| 3 | `δ_first` | 首次断键时的贯入深度 |
| 4 | `W_damage`, `D_damage` | 相对初始刀尖接触点，破损键包围盒的宽 / 深 |
| 5 | 断键 / 损伤演化 | `broken_ratio` vs `δ`；VTK `BondState` |
| 6 | 刀附近 DEM 运动与破碎形态 | ParaView 主展示 |

`first_break` 另记：`step`、坐标、距刀尖距离、抗拉 / 抗剪。

---

## 6. 起裂 / 剥落（沿用现有 Bond，不新造岩石准则）

### 6.1 起裂

> 第一个满足断键条件的 DEM bond 出现时，记录为 `first_break`。

机制要求：首裂必须在刀尖下方的 **DEM mask 内**。

### 6.2 剥落

单个断键 **不**叫剥落。

> 刀尖附近形成与主体岩块明显脱离的连续破坏区，并出现颗粒 / 破碎块向自由表面方向运动。

操作定义：破损键连通簇触到自由表面，且簇内颗粒平均 `v_y > 0`。

报告：`D_damage`、`W_damage`、`n_detached`、断键数随 `δ` 增长。  
`n_detached` **不进入** ≤20% 门。

---

## 7. Acceptance

`REF = Pure DEM`。比较对象必须同义：相同几何、材料、刀具、贯入速度、最大贯入、边界、输出定义。

### 7.1 一级（必须）

峰值压入力：

```text
|F_peak^SYM - F_peak^REF| / F_peak^REF  ≤ 20%
```

力–贯入曲线（公共 `δ` 网格）：

```text
E_{F-δ} = RMS(F_SYM - F_REF) / F_peak^REF  ≤ 20%
```

### 7.2 二级（机制必须正确）

- `first_break` 位于 DEM mask 内
- 破坏从刀尖附近开始
- 破坏区向自由表面 / 周边扩展
- 与 Pure DEM **同类型**的局部破碎 / 剥落机制

### 7.3 三级（形态允许离散）

`W_damage`、`D_damage` 相对 Pure DEM 误差 ≤ 20%。  
**不要求**每一根裂纹重合。

### 7.4 最终 PASS

**SYM vs Pure DEM：**

> `F_peak ≤20%` + `E_{F-δ} ≤20%` + `W_damage ≤20%` + `D_damage ≤20%` + DEM 区域内正确起裂 / 剥落机制

Pure FEM 是连续介质基线，**不参与**断裂 ≤20%。用于展示：没有局部 DEM 时，压入力和破坏机制相对引入 DEM 口袋后如何变化。

E4 敏感性扫描 **不进首轮 PASS**。

---

## 8. Out of Scope

- 滚动、温度、复杂刀具运动学
- 自适应转化、新本构、Cutter–Rock Bond
- 改 Identity / SYNC / Bond 核
- 用 FEM 裂纹与 DEM 逐条对齐
- 比能等后置工程指标作为本轮 Formal 硬门
- 把文献微参直接写成 MultiFracS 已标定 `kn / ks / Ft`
- 把 `B5E_*` 结果写入正式 Acceptance B / 论文主表
- B4 未锁时启动正式 `Result/B5_*` Verification 与正式 PASS

---

## 9. 编码顺序

### 9.1 文档 / 身份（已覆盖）

1–7 为本文档与交叉引用。  
本修订：双轨身份与结果隔离。

### 9.2 Exploratory（ALLOWED；另令启动，输出 `B5E_*`）

E0. 凸圆弧 Contact 单测（不改罚函数框架）  
E1. 文献量级材料 + Pure DEM 单刀压入  
E2. 文献量级材料 + FEM–DEM 共生单刀压入  
E3. SYM vs Pure DEM 观察性对照（机制 / 形态；**非**正式 ≤20% PASS）  
E3-FEMCONTACT. 刀误碰 FEM 顶面根因审计（`Cutter→FEM top = UNRESOLVED`）

### 9.3 Formal（BLOCKED until B4；输出 `B5_*`）

8. B4 锁定后回写第 1.2 节正式绝对值  
9. `gmsh/cutter/block_b5.geo` + msh（正式尺度）  
10. `contact_plate` 凸圆弧（若 E0 已实现则复用，不重造）  
11. Physical 6 刚体刀，禁止布球  
12. mask clip + 远场无球 + Proxy / InterfaceBond  
13. `driver_b5_cutter` 三 MODE：`SYM` / `PUREDEM` / `PUREFEM`  
14. 6 个输出通道与 VTK  
15. 先 Pure DEM，再 SYM，再 Pure FEM（正式材料）  
16. 一级 / 二级 / 三级对照报告，判定正式 PASS / FAIL  

禁止改：Identity / SYNC / Bond 核；禁止用 B5-E 参数冒充 B4 终锁。

---

*End B5_CUTTER_VERIFICATION_DESIGN.md*
