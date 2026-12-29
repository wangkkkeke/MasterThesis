# 10 Stage3c 压头—DEM 接触传力诊断

- **模式：** 执行（P0/P1/P2 完成；P3 已做分支判定）
- **对象：** V100 Stage3b ct11 OUT + Stage3c probe A1 OUT
- **边界：** 未改 Stage3b 原始 INP/OUT；未改源码；探针独立目录
- **附图：** `figs/10_*.png`，`figs/10b_*.png`，`figs/11_stage3c_probe_A1_Fy_intersect.png`
- **数据表：** `_stage3c_gap_timeseries.csv`，`_stage3c_rect_intersect_*.csv`，`_stage3c_probe_A1_*.csv`

---

## 1. 压头真实底面几何【程序事实】

来源：`Cornejo_skew_v01_stage3b_fracture.inp` 中 `NSET=load_head`（48 节点）。

| 项 | 值 |
|---|---|
| 垫块包围盒 | x∈[−0.003,0.003], y∈[**0.0585**,0.0645], z∈[−0.005,0.005] m |
| **底面**（接触面代理） | y = **0.0585**（14 个底面节点）；平面，法向 −y |
| 投影矩形（xz） | x∈[−3,3] mm，z∈[−5,5] mm（全厚贯通） |
| 相对试件名义顶面 y=0.060 | 底面低 1.5 mm（`v01b_overlap`【工程假设】） |
| Monitor 对象 | 整块 `load_head` NSET，非“仅底面节点” |

---

## 2. P0：有限矩形最短距离相交【程序事实】

判据（球心到有限矩形底面）：

\[
d=\sqrt{d_x^2+d_y^2+d_z^2},\quad
d_x=\max(x_{\min}-x_c,0,x_c-x_{\max}),\quad
d_z=\max(z_{\min}-z_c,0,z_c-z_{\max}),\quad
d_y=|y_c-y_{\mathrm{head}}|
\]

命中：\(d<r\)；穿透量：\(r-d\)。脚本：`v01_baseline/diag_stage3c_rect_intersect.py`。

| 量 | step1 | step10000 | step300000 |
|---|---:|---:|---:|
| 真相交 `n_hit` | **12** | **12** | **12** |
| 投影内部 `n_interior` | **12** | **12** | **12** |
| 投影外边缘 `n_edge` | **0** | **0** | **0** |
| 旧口径 `n_old_cand`（`n_can_touch + g<0`） | 20 | 12 | 12 |
| `pen_max` | 0.500 mm | 0.494 mm | 0.335 mm |

要点：

1. **不得**用旧 `n_can_touch + g<0` 宣称“全部候选球均与有限底面相交”。step1 旧口径 20 → 真相交 **12**（8 粒为旧口径过计）。
2. 全程命中均为投影**内部**；边缘相交为 0。
3. 粒子清单见 `_stage3c_rect_intersect_particles.csv`（含 pid、坐标、r、d、pen、region）。

---

## 3. P1：接触设置只读核验【程序事实 / 未知】

### 3.1 手册 5.8（`inp数据格式文件5.8.md`）

| 关键字 | 手册正文 |
|---|---|
| `*DetectionContactForce`（拼写 Detection） | **仅 0/1**：0 关接触判断与接触力；1 开 |
| `*FullContact` | 默认 **0**；1=一开始所有实体单元均做接触判断 |
| `*ContactDetectionAlgorithm` | **手册 5.8 无此关键字** |
| `*SetDllToContactForce` | 1/2/3，默认 1（与 Detection 取值 2 无关） |

### 3.2 源码路径检索（只读，未改）

| 检索范围 | `DectionContactForce` / `DetectionContactForce` / `ContactDetectionAlgorithm` |
|---|---|
| `MasterThesis/.../Source/MultiFracS 科研专业版 2026-6-15` | **无匹配**（用户开发钩子目录，无输入解析实现） |
| `MasterThesis/.../Source/2026-05-08` | **仅样例 INP** 出现关键字，无解析/映射源码 |
| 团队版 `FemDem.exe` / 接触 DLL | 关键字表混淆/加密，**扫不出**明文取值分支 |

### 3.3 重点问题回答

| 问题 | 回答 | 证据等级 |
|---|---|---|
| 取值 **2** 在当前程序中代表什么？ | **未知**。手册仅 0/1；无源码取值映射。stadium 旁注称“2=平直面不建对”，但 symbiotic 平板算例亦用 2 | 手册缺项 + 源码不可见 |
| 取值 2 是否影响平直 FEM 面–DEM 球检测？ | **无法由源码证实或证伪**；仅存在旁注与先例冲突 | 【未知】 |
| 未设 `ContactDetectionAlgorithm` 是否有默认？ | 手册无该关键字 → **无手册默认值可引**；Stage3b 未写，实际用何算法【未知】 | 手册缺项 |
| 是否存在垫块–DEM 接触对数量或 Fn 时序通道？ | Stage3b OUT：**无**接触对清单、**无**垫块–球 Fn CSV；`MonitorContactForce` 非现成压头–DEM Fn；Ecn/Monitor Fy **不得**替代 | 【程序事实·OUT】 |

**不得**仅以手册旁注替代源码路径证据。本轮结论：取值 2 语义与平垫影响仍标【未知】。

---

## 4. P2：第一支短程非破坏探针（已完成）

独立目录：`Cornejo_skew_G2/stage3c_contact_probe/`  
OUT：`stage3c_contact_probe/out-Cornejo_stage3c_probe_A1_nobreak/`（亦存于 `2026-11-02-FemDem-团队版/` 同名）

| 项 | 取值 |
|---|---|
| INP | `Cornejo_stage3c_probe_A1_nobreak.inp` |
| 接触 | `FullContact=1`，`DectionContactForce=2`，**无** `ContactDetectionAlgorithm` |
| 键强 | `sig_t=tau_s=1e12`（仅此改动） |
| 步数 | 30000 完成；`CalulationType=1` |
| 启动要点 | 须在已授权的 `2026-11-02-FemDem-团队版` 目录、**不重定向 stdout** 启动 |

### 4.1 探针结果一览

| 检查项 | 结果 |
|---|---|
| DEM broken | **全程 0**（16 帧 bonds VTK） |
| `damage_volume` | **全程 0** |
| 有限矩形相交 | **恒 12 / 全内部 / 边缘 0** |
| `pen_max` | 0.500→0.484 mm（随压头下移略减） |
| 接触对清单 / 垫块–球 Fn | **无文件 → 标记：未直接观测接触对** |
| 控制台「接触搜索频率」 | 全程 **0** |
| `Ecn/Ect` | **全程 0**（不得当作 Fn） |
| `Es` | ≈0（机零） |
| Monitor Fy | maxabs≈7374 N（step≈950）；末态≈2712 N（**持续非零**） |

**一致性：** 几何相交持续，但 Ecn=0、Es≈0、无接触对输出；Monitor Fy 持续非零。**不得**用 Fy/Ecn 宣称已测到垫块–DEM 法向力。Fy 更像速度约束反力/Monitor 口径贡献，而非已证实的接触传力。

---

## 5. 接触对 / 法向力通道（Stage3b 与探针 A1 相同缺口）

| 通道 | 是否存在 | 可否当接触对 Fn |
|---|---|---|
| 接触对清单 CSV | **无** | — |
| 垫块–球法向力时序 | **无** | — |
| `zmhis Ecn/Ect` | 有，**0** | **不能**等同 Fn |
| `zMonitor-Node-load_head Fy` | 有，探针中持续 kN 级 | **禁止**当作接触对 Fn |
| `dem-bonds normal_force` | 有 | 仅 DEM–DEM 粘结 |

---

## 6. P3 结果分支（探针后）

| 分支 | 判定 |
|---|---|
| **A** 有几何相交，未建/未维持有效接触 | **主判成立**：相交 12 持续；**未直接观测接触对**；Ecn=0；接触搜索频率 0；Es≈0 |
| **B** 有对但 Fn≈0 | **无法验证**（无对/Fn 通道） |
| **C** 有持续 Fn 但 Monitor Fy≈0 | **不适用**（无 Fn；且 Fy 反而不为 0） |
| **D** Fn 先有后消 | **不适用**（无 Fn 时序）；Stage3b 早期失载另案 |

优先排查（按授权 A 路径）：接触组/对象类型、平垫–球检测范围、以及 `DectionContactForce=2` 对照支（另授权后再改关键词）。

---

## 7. 下一动作

1. 在接触确认前，**不做** Stage3c 正式断裂试算。
2. 若继续：另授权对照支（如 `DectionContactForce=1` + `ContactDetectionAlgorithm=24`），仍保持非破坏键强与短程窗口。
3. 同步查是否有可开的接触对/Fn 输出关键字（手册旁注不足，需程序产物）。

---

## 8. 仍不能解释

1. `DectionContactForce=2` 权威语义（手册仅 0/1；无源码分支）。
2. 探针中 Monitor Fy 持续 kN 而 Ecn/Es 仍为 0 的精确力构成（约束反力 vs 未输出的接触）。
3. 无接触对清单时，无法在源码级区分“算法未建对”与“建了对但不写盘”。
