# B6 Disc-Cutter Design — 三维滚刀破岩（探索草案）

**Status:** **Design FROZEN**（2026-08-27；三处编码前钉死点已锁定；不编码）  
**Formal Verification:** **NOT OPEN**（第一阶段不定义 ≤20% 门）  
**Exploratory (B6-E):** **ALLOWED**（工程探针；非正式验收）  
**Path:** `Prototype/B6_DISC_CUTTER_DESIGN.md`  
**对照：** `B5_CUTTER_VERIFICATION_DESIGN.md`（二维压入共生；**不**把 B5 验收门硬套到 B6）  

本文件只冻结设计层：几何、刀具、运动学、DEM/FEM 架构、输出、阶梯与身份隔离。  
**本修订回合不写 Driver / 不改 B5 / 不加 3D 滚刀接触实现。**  
**不再扩展总体架构；下一步仅在明确授权后从 B6-E0 编码。**

---

## 0. 状态与硬门

```text
B5 (2D indent)            = CLOSED（机制 + E2 ParaView 观感）
B6 Design                 = FROZEN（本文；2026-08-27 E2-R3D 升级钉死）
B6 Formal Verification    = NOT OPEN
B6 Exploratory (B6-E)     = ALLOWED
Coding                    = FORBIDDEN until explicit “进入执行 / 编码”命令
Next                      = B6-E2-R3D ParaView 观感验收（破岩可读性）
B6-E0                     = PASS（Result/B6E_E0_disc_kinematics）
B6-E1                     = PASS（Result/B6E_E1_puredem_roll；E1-FIX packing）
B6-E2                     = exploratory_ok / SUPERSEDED as display target
                            （Result/B6E_E2_sym_roll = strip_2p5D 工程探针；保留作对照）
B6-E2-R3D                 = exploratory_ok（Result/B6E_E2_R3D_sym_roll；真 3D pocket + Gmsh FAR）
B6-E3                     = IN PROGRESS（Matched PureDEM ↔ SYM-R3D 观察对照）
B6-E3 PureDEM             = Result/B6E_E3_puredem_roll/
B6-E3 compare             = Result/B6E_E3_compare/（非 Formal ≤20%）
```

### 0.5 B6-E2-R3D 升级钉死（2026-08-27）

**根因：** 现 E2 是能跑的 **2.5D 工程探针**（`NZ=2` + xy 条带），不是可展示真实 3D 滚刀破岩的模型。

**三个问题 → 同一升级：**

| 问题 | 升级要求 |
|------|----------|
| Crack 看不出连续破坏带 | 断键空间聚类 → `Broken` / `Damage`/`break_step` / `ClusterID` / 到刀尖距离 |
| 岩屑脱离无法判断 | Particle：`Detached`/`ClusterID`/`Displacement`/`Velocity`/`BondBrokenCount`；ParaView 可 `Detached==1` |
| FEM 粗、与 DEM 视觉糊在一起 | Gmsh 3D tet + Physical Groups；**FEM 只覆盖 FAR**；真 3D DEM pocket；Interface 在二者边界 |

**Geometry / Mesh / DEM / Interface（R3D）：**

```text
3D 岩块
+ 真正三维 DEM pocket（非 NZ=2 薄层、非 xy 条带冒充）
+ FEM far field（Gmsh 3D Delaunay tet，算法固定；Physical Groups 明确）
+ Proxy / InterfaceBond 在 DEM–FEM 三维界面
+ 3D 随机多分散致密 packing（需扩/接 3D poly API；禁止继续 SC）
```

**禁止：** 在现 `B6E_E2_sym_roll` 2.5D 驱动上继续打补丁当展示终态。  
**允许：** 保留 2.5D E2 结果目录作历史探针对照。

**ParaView（R3D 最低）：**

```text
View A  整体：FEM FAR + DEM pocket + Interface + Cutter
View B  刀下：Cutter + FREE + Crack/BrokenCluster + Detached
View C  岩屑：Cutter + Detached==1 + Crack
```

目标动画句：

> 刀滚过去 → 裂纹从刀下出现 → 破坏区扩展 → 岩屑与母岩分离 → 刀后留下沟槽。

（飞走仍不强制。）

**E3：** 暂停，直至 R3D SYM 与 3D PureDEM 同维可比。

### 0.1 与 B5 的分工（规范性）

| 编号 | 问题 | 形态 |
|------|------|------|
| B5 | 凸圆弧接触 + 局部 DEM 破坏 + FEM 远场能否共生 | 三维颗粒表示下的**二维压入** |
| B6 | 共生模型能否表现**真实滚刀破岩过程** | **三维圆盘：贯入 + 滚动** |

禁止：把现有 B5/E2 直接改成 3D 滚刀。  
允许：B6 复用 B5 已验证的接触/Proxy/InterfaceBond/VTK **思想**，在独立 Driver / 结果根下重建。

### 0.2 结果身份隔离

| 根目录 / 身份 | 用途 | 可否宣称正式 PASS |
|---------------|------|-------------------|
| `Result/B6E_*` | 3D 滚刀工程探针 | **否** |
| `Result/B6_*` | 未来正式 Verification（门未开） | 仅 Formal 门通过后 |

- B6-E 报告必须标注 `exploratory, not MultiFracS calibrated`
- 文献 / 演示 `kn / ks / Ft` **不替代** B4 终锁
- 正式论文 / Acceptance 叙述不得把 `B6E_*` 数值当 Formal PASS

### 0.3 第一阶段硬声明

> **B6 第一阶段不追 ≤20% 验收，也不直接照搬 B5 的二维验收门。**  
> 先把真正的 **3D 滚动运动学 + 破岩全过程**跑出来，再根据结果定义正式 Verification。

第一阶段成功判据（探索，非正式）：

```text
滚刀向前滚 → 刀下压碎 → 3D 裂纹向两侧/下方扩展
→ 破碎块形成 → 岩屑从刀下脱离（可观测，不要求电影级飞溅）
```

### 0.4 编码前钉死三点（LOCKED；不改总体架构）

#### 0.4.1 `R_roll` 的几何意义（方案 A）

公式保留：

```text
V = ω * R_roll
```

**首阶段 A 方案锁定：**

> `R_roll = R_d`（固定有效滚动半径 = 刀盘外半径）。  
> 先验证纯滚动运动学；**禁止**第一版引入 `R_roll(t)`（贯入导致的瞬时有效半径）。

后续若要做深贯入修正，另开对照 case，不得混进 E0/E1 默认路径。

#### 0.4.2 B6-E0 = 仅刀具运动学

E0 **不需要 Bond、不需要岩石破坏**。只检查：

```text
刀具平移轨迹
刀具旋转角度
V / ω / R_roll（且 R_roll = R_d）
无滑移（方案 A 强制）
无异常穿透（刀–占位几何）
位姿 VTK 正确
```

E1 异常时先排除“刀不会滚”。

#### 0.4.3 岩屑脱离是 B6 主动画重点（相对 B5）

| | B5 | B6 |
|--|----|----|
| 够用 | 局部压入 → 破碎区形成 | — |
| 必须能讲清 | — | **滚动 → 连续破碎 → 岩屑形成 → 岩屑脱离** |

ParaView **主动画**固定为：

```text
Cutter + 3D FREE Particle + Crack/BrokenBond
（必要时 Interface；FEM Mesh 弱显或不铺满画面）
```

理想一眼可见：刀具轨迹后方留下**破碎坑 / 沟槽**与可分辨脱离岩屑。

#### 0.4.4 方案 A / B 保留，但不永久二选一

- **B6-E0 / E1 默认 A**（先证明“实现了滚刀”）  
- A 跑通后用 **B** 对照：给定 `V` + 自由 `ω`，比较 slip ratio / `ω`  
- 不在设计层现在永久冻结只留一种

---

## 1. 必须钉死的六项（本草案核心）

### 1.1 三维岩体几何

形态：三维长方体岩块（有厚度 / 纵深），非 `NZ=1` 挤出平面。

比例冻结（特征尺寸 `L_c = R_d` = 刀盘外半径）：

| 量 | 冻结意图 | 草案比例（探索） |
|----|----------|------------------|
| 岩块长 `L`（滚动方向） | 容纳至少一段完整滚迹 | `≥ 8 L_c` |
| 岩块宽 `W`（刀轴方向） | 容纳刀宽 + 两侧破碎 | `≥ 4 L_c` |
| 岩块高 `H`（贯入法向） | 远场深度 | `≥ 4 L_c` |
| DEM pocket | 刀下局部三维口袋 | 顶面居中；滚动向半长 `≥ 3 L_c`；轴半宽 `≥ 1.5 L_c`；深 `≥ 2 L_c` |
| 自由表面 | 顶面为切削面 | 顶面除刀迹外自由 |

绝对值（米）：第一阶段 **TBD**（探索尺度可与 B5-E 同量级演示，但**不得**写入 Formal 表）。  
Gmsh / 正式网格路径：沿用 ADR026 思想；探索阶段允许 Driver 内建规则网格探针。

### 1.2 圆盘滚刀几何

| 量 | 冻结 |
|----|------|
| 形体 | 三维圆盘 / 盘形滚刀（有厚度），非 2D 圆弧线 |
| 外半径 `R_d` | 特征尺寸 `L_c` |
| 刀宽 `w_c` | 探索草案：`0.1 ~ 0.2 L_c` 量级（绝对值 TBD） |
| 刀尖 / 刀刃轮廓 | 凸形刃（尖角或小圆弧刃）；接触判据为**凸体外表面**相对 DEM |
| 刚体 | **是** |
| Bond | **刀–岩不建 Bond**；刀本体无 DEM Bond |
| FEM | 刀可不参与 FEM–DEM 共生（刚体接触体）；可视化可用表面网格 |

禁止：复用巴西凹圆弧 `pen = d - R` 当刀刃。  
允许：在现有 Rigid Contact / 罚函数框架上扩展 **3D 凸盘接触**（实现属编码阶段）。

### 1.3 运动学（贯入 + 平移 + 自转；滚而不滑）

刀具至少三自由度耦合为滚刀律：

```text
贯入：  法向位移 p(t) 或常值贯入深度 p（第一阶段可先常贯入再滚）
平移：  沿滚动方向速度 V(t)
自转：  绕刀轴角速度 ω(t)
```

**滚而不滑（硬约束，方案 A）：**

```text
V = ω * R_roll
R_roll = R_d     # 首阶段固定；禁止首版 R_roll(t)
```

几何意义：接触点处刀缘线速度与平移速度同向同幅，等价于沿滚动方向的纯滚。  
禁止：只给 `ω`、平移速度为 0 的“原地旋转”。  
禁止：只平移不自转的“犁切冒充滚动”（除非单开对照 case，且报告标明 `slip_allowed`）。

第一阶段运动学实现允许二选一（须在报告标明；**不永久只留一种**）：

| 方案 | 定义 | 何时用 |
|------|------|--------|
| **A 强制滚而不滑** | 同时规定 `V` 与 `ω`，`R_roll=R_d`，`V=ω·R_d` | **E0/E1 默认** |
| **B Labra 式** | **平移给定**；绕轴 **自由转动** + 真实转动惯量 | A 跑通后的对照；比较 slip / `ω` |

第一阶段推荐加载序列（探索）：

```text
Phase A  纯贯入到目标 p（可短；E0 可跳过或极短）
Phase B  保持 p，施加滚动段（默认方案 A：V=ω·R_d）
```

测量力：法向 `Fn`、滚动向 `Fr`、侧向 `Fs`（记录；第一阶段不作 ≤20% 门；E0 可无岩石反力）。

### 1.4 DEM / FEM 架构

```text
Far field     三维纯 FEM
Interface     Proxy Layer + Mapping + InterfaceBond（策略同 ADR025，维数升到 3D）
DEM pocket    三维 FREE + 内部 Bond（顶面自由；侧 / 底为界面）
Cutter        刚体圆盘 → 只接触 DEM pocket（禁止打 FEM 外表面）
```

硬约束：

- 不在线 FEM→DEM 转化（非 A0）
- Identity / SYNC / Bond **核策略**不改；B6 只升维与换刀具运动学
- 刀只打 DEM 口袋，**禁止** Cutter→FEM 顶面误接触成为主传力路径（B5 E3-FIX 教训继承）

### 1.5 输出与 ParaView

目录（探索）：

```text
Result/B6E_*/ 
    curve/   Fn_Fr_Fs vs s (or t), broken_ratio, tip_path
    events/  bond_break.csv
    vtk/     Cutter, Particle, Bond, Crack, Mesh(FEM), Interface
    log/     report.txt, vtk_paraview.txt
```

VTK / 动画最低目标（探索观感，非正式门）：

**E0（仅运动学）：**

```text
平移轨迹 · 旋转角 · V/ω/R_d · 无滑移 · 无异常穿透 · 位姿 VTK
（无 Bond / 无破坏要求）
```

**E1+（破岩主动画）：**

```text
① 滚刀位姿清楚（圆盘可见）
② 贯入接触 DEM
③ 满足滚而不滑的向前滚动（R_roll=R_d）
④ first_break / 裂纹在刀下 3D 区出现
⑤ BondBroken / Crack 区向两侧与下方扩展
⑥ 刀迹后方形成连续破碎坑 / 沟槽
⑦ 可见岩屑形成并与主体脱离（比 B5 更重视；不强制电影飞溅）
```

**主动画通道（E1+）：** `Cutter` + `3D FREE Particle` + `Crack/BrokenBond`；Interface 必要时；**FEM 不铺满画面**（弱显/可关）。  
帧密度：全过程须连续可读（禁止十几帧跳步；具体 `VTK_EVERY` 编码时按总步数定）。

### 1.6 Pure DEM → 3D SYM 阶梯

```text
B5     二维压入共生机制                 CLOSED
  ↓
B6-E0  3D 刀具 + 纯滚运动学（方案 A）   PASS
  ↓
B6-E1  3D PureDEM 滚刀破岩              PASS
  ↓
B6-E2  2.5D SYM 工程探针                exploratory_ok（保留；非展示终态）
  ↓
B6-E2-R3D  真 3D SYM                    下一目标（Gmsh FAR + 3D pocket + 破岩 VTK）
  ↓
B6-E3  SYM / PureDEM 观察对照           PAUSED（待 R3D）
  ↓
Formal B6                               以后另定义
```

原则：

> B6 展示级目标 = **真 3D pocket + Gmsh FEM FAR + 可读破坏/岩屑 VTK**。  
> 2.5D E2 只证明耦合链可跑，**不**当作滚刀破岩终态。

---

## 2. Material（第一阶段）

- 探索：文献 / 演示量级 `kn / ks / Ft` 允许  
- 报告：`exploratory, not MultiFracS calibrated`  
- Formal 绝对值：等 B4 锁定后再单次回写；本草案不填 Formal 表  

---

## 3. 破坏与岩屑（探索定义）

### 3.1 起裂

第一个满足断键条件的 DEM bond → `first_break`。  
机制要求：首裂落在 **3D DEM pocket 内**、刀下接触邻域。

### 3.2 破碎 / 岩屑脱离（探索；B6 比 B5 更重视）

单个断键 ≠ 岩屑脱离。  

B5 够用：局部压入 → 破碎区形成。  
B6 必须能讲清：**滚动 → 连续破碎 → 岩屑形成 → 岩屑脱离**（刀迹后沟槽可见）。

探索操作定义：破损键连通簇触及自由表面或刀后自由区，且簇相对母岩有可分辨分离位移。  
`n_detached` 记录；E1 观感成功需要“能看见脱离”，但**不**进 ≤20% 硬门。

---

## 4. Acceptance（第一阶段：明确不开）

| 层级 | 状态 |
|------|------|
| ≤20% `F_peak` / 曲线 RMS | **不开** |
| 照搬 B5 二维 `W_damage/D_damage` 门 | **禁止硬套** |
| 探索成功 | 运动学正确 + 破岩全过程可在 ParaView 讲述 |
| Formal | 机制稳定后**另文**定义；可参考但不复制 B5 门 |

---

## 5. Out of Scope（本草案）

- 修改或升格现有 B5/E2 Driver 为滚刀  
- 温度、多刀盘整机、刀间距 `s` 双沟槽完整切削阵（可列后续）  
- 自适应 FEM→DEM、新岩石本构、Cutter–Rock Bond  
- 改 Identity / SYNC / Bond 核语义  
- 第一阶段正式 `Result/B6_*` PASS  
- 为“电影飞溅”单独改材料而不先保证滚而不滑  

---

## 6. 编码顺序（冻结意图）

1. 本文档 FROZEN（含 §0.4 / §0.5）  
2. B6-E0：PASS  
3. B6-E1：PASS（E1-FIX packing）  
4. B6-E2：2.5D 探针 exploratory_ok（**停止补丁**）  
5. **B6-E2-R3D：下一编码目标**（须明确授权）  
   - Gmsh 3D tet + Physical Groups（FEM 仅 FAR）  
   - 真 3D DEM pocket + 3D 随机（多）分散致密  
   - Proxy/InterfaceBond 三维界面  
   - VTK：BrokenCluster / Detached / View A–C  
6. B6-E3：R3D 通过后再开  
7. Formal：另开  

**进入 R3D 编码须明确命令；默认禁止。**

---

## 7. 一句话冻结

> **B6 展示级下一目标 = E2-R3D：真 3D DEM pocket + Gmsh FEM FAR + BrokenCluster/Detached VTK；2.5D E2 停补丁；E3 暂停。**
---

## 8. 优先文献（2026-08-27；本地 PDF）

**本地目录：** `Algorithm/滚刀破岩/`  
**抽取缓存（非交付物）：** `Prototype/Result/_b6_lit_extract/`  

**阅读顺序（B6 第一阶段）：** Labra 2017 → Xue 2021 → Zhang 2023。

| 优先级 | 文献 | 本地文件 | 对 B6 的主要价值 |
|--------|------|----------|------------------|
| ① | Labra, Rojek & Oñate, 2017. *Discrete/Finite Element Modelling of Rock Cutting with a TBM Disc Cutter.* Rock Mech Rock Eng. | `s00603-016-1133-7.pdf` | **FEM–DEM hybrid + 刚体圆盘**；平移给定 + 轴自由转 + 惯量；输出 \(F_n/F_r/F_s\)；LCM；刀下 DEM / 远场 FEM |
| ② | Xue et al., 2021. *Rock fragmentation induced by a TBM disc-cutter considering the effects of joints: A numerical simulation by DEM.* Comput Geotech. | `1-s2.0-S0266352X21002287-main.pdf` | **3D DEM + TBM disc**；切削力 / 破碎体积 / 比能；节理影响（B6-E 后期可选项，首阶段可不建节理） |
| ③ | Zhang et al., 2023. *Rock fragmentation using the disc tool assisted by the prefabricated kerf…* Eng Fract Mech. | `1-s2.0-S0013794423001170-main.pdf` | 滚动 / 旋转滚动 / 贯入文献脉络；裂纹与切削力；预切槽为增强手段（首阶段可不做） |
| ④ | Sun et al., 2023. *Optimization of rock cutting process parameters with disc cutter…* J Cleaner Prod. | `1-s2.0-S0959652623003189-main.pdf` | 贯入 / 转速等参数；比能与破碎体积；**Hertz–Mindlin with bonding**（断键后接触仍在） |
| ⑤ | Liang et al., 2025. *Numerical Simulation Analysis… TBM 3D Disc Cutters… DEM.* Appl Sci. | `applsci-15-00038-v2.pdf` | 3D DEM 动画与参数；文中例：转速 2 r/min、变贯入、滚动力 / 比能 |
| ⑥ | Jiang et al., 2023. *…undercutting disc cutter with advanced slotting.* Sci Rep. | `s41598-023-37576-1.pdf` | 压密区 → 微观拉/剪裂纹 → 主破碎块；3D DEM 破坏过程叙述 |
| ⑦ | Liu et al., 2025. *…TBM disc cutter under coupled static-dynamic loading.* | `1-s2.0-S1365160925002254-main.pdf` | FDEM + 静动耦合；**首阶段非必需**（偏参数/冲击） |

**研究定位（可写进报告）：**

> Labra 2017 已证明 “FEM/DEM + disc cutter” 方向可行；B6 是在 MultiFracS **ADR025 共生架构**下重新实现并验证，而不是从零发明滚刀 DEM。

**文献使用边界：**

- 文献微参 / 几何绝对值 **不**自动写入 Formal 表；探索可引用量级。  
- 不把任一论文的验收指标直接当作 B6 Formal ≤20% 门。  
- 首阶段以 Labra 的架构与运动学对照为主；Xue/Zhang 作 3D 破碎与滚动过程对照。
