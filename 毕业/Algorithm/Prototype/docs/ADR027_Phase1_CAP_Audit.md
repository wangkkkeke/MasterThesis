# ADR027 Phase 1 — CAP 现状审计报告

**类型：** Architecture Audit（只读；无代码变更）  
**对应：** ADR027 §7 Phase 1 + §10 检查项 3–5  
**日期：** 2026-08-08  
**状态：** Phase 1 **Complete**（评审用交付物）  
**范围：** 当前 `Prototype/` 源码实际结构，**不是**目标态，**不是**实现计划  
**禁止已遵守：** 未改代码 · 未新增模块 · 未改默认行为 · 未进入 Phase 2  

---

## 0. 一句话结论

> **当前生产主路径是：规则/局部 SC 布球 →（可选 mask/clip）→ 邻域+建键合一的 Bond 拓扑写入 → 同 SoA 上 PP 弹簧力 + Proxy 映射做 PC 传递；球–球 Contact 在主耦合循环中基本不存在；断键后无接触替位。Projection Interface（CAP-PC-J）完全缺失。**

---

## 1. CAP 现状矩阵

| CAP | 名称 | 状态 | 主落点 | 主路径是否启用 | 备注 |
|-----|------|------|--------|----------------|------|
| **CAP-G** | Particle Generation | **半有** | `sphere_generate*` · `sphere_pack_clip` · `packing/*` · mask/clip | **生产默认 SC** | RSA/Random/Uniform **库存在**；默认巴西/条带/C0 **不用** |
| **CAP-N** | Neighbor Search | **半有**（与 Bld 粘合） | `bond_search_neighbor` · `bond_search_interface` | 是 | **不产出独立 Candidate 表**；直接写 `bond_*` |
| **CAP-Bld** | Interaction Builder | **弱/嵌入式** | `bond_create` + driver `set_bond_*` + search 内建 | 是 | 无独立 Builder 模块；建键与搜索粘连 |
| **CAP-PP-C** | PP Contact | **弱 / 主路径缺失** | `contact_plate` / `interaction_contact` = **板**；球–球仅少数 driver 局部分支 | BR2 主循环 **无** | 嵌入：断键/欠刚度后 **无排斥** |
| **CAP-PP-B** | PP Bond | **有**（主力学） | `bond_force` · `bond_break` · history | 是 | **接近 B：Bond-led** |
| **CAP-PC-P** | Proxy Interface | **有** | mask proxy · host·N_i · `proxy_update` · `force_mapping` · 同一 `bond_*` 当 PF | 共生默认 | **InterfaceBond 与 PP Bond 共用 SoA/力核** |
| **CAP-PC-J** | Projection Interface | **无** | — | 否 | **明确缺失**（勿与 BC 投影补球混淆） |
| **CAP-L** | Loading | **有** | ADR016 `PlateContact` + ramp/vel | BR2 是 | 速度 = U_MAX/T_RAMP/dt 派生 |
| **CAP-V** | Validation Hooks | **有** | pack_verify · bond CSV · plate max_pen · gates | 广泛 | 可支撑 ADR027 回归的子集见 §6 |

**状态语义：**  
- **有** = 可在主流 driver 闭环；  
- **半有** = 代码存在但契约不符合 ADR027 分层或未默认启用；  
- **弱/缺失** = 架构位空或仅诊断/旁路。

---

## 2. 分 CAP 详细审计

### 2.1 CAP-G — Particle Generator

#### 2.1.1 路径清单

| 路径 | 文件 | 几何行为 | 生产主路径？ |
|------|------|----------|--------------|
| `sphere_generate` | `sphere/sphere_generate.c` | **仅转发** `sphere_generate_regular` | API 遗留入口 |
| `sphere_generate_regular` | `sphere_generate_regular.c` | 网格 AABB 上 **SC 规则格** | 旧全局路径 |
| `sphere_generate_structured_box` | same | 给定 AABB 的 SC（nx/ny/nz） | 部分旧驱动 |
| `sphere_generate_in_box` | `sphere_pack_clip.c` | **SC only**（`PACK_SCHEME_SC`；scheme≠SC 直接 fail） | **BR2_G0 / strip / C0 默认** |
| Clip geometry | `sphere_clip_to_geometry` | **只删不移** | G0 常用 |
| Clip mask | `sphere_clip_to_mask` + `geometry_mask_*` | 按 zone 保留 DEM/IFACE | 条带/P1/C0 |
| `packing_generate` / RSA / Uniform | `packing/*` + `packing.h` | 随机/RSA/区域 RSA | **旁路驱动**（G4*、RSA、DenseRandom 等），**非**当前 `driver_br2_fracture` 默认 |
| Boundary Completion | `dem_boundary_completion.c` | 边界补球（投影扫描**边界种子**） | G0 后 **默认 OFF** 时不在主链 |

#### 2.1.2 规则 vs 随机/致密

| 类型 | 现状 |
|------|------|
| 规则布球 | **默认主流**：SC + spacing≥2R 防初始重叠 |
| 随机/RSA | **存在**（`PACKING_UNIFORM_RANDOM` / `PACKING_RSA` / `rsa_region`） |
| 致密 | **无通用“dense packing”引擎**；`driver_br2_dense_random` 内 **driver 私有**：RSA 种子 + 软推挤 + 收缩，**不是**共享 Generator 模块 |

#### 2.1.3 Generator 是否只负责几何？

**大体是，但有轻度身份副作用：**

- 写入：坐标、半径、质量、速度/力清零、`MOTION_UNSET`、`host` 无效。  
- **不建键**。  
- `structured_box` 注释写明可预标 `REGION_DEM`/`MOTION_FREE`（身份预涂）——与纯“坐标机”略混。  
- clip/mask **删除**粒子 → 改变集合，仍属几何筛选。

**默认未实现 CAP-G 多 backend 统一门面**（`sphere_generate` 注释写 random/FCC reserved）。

---

### 2.2 CAP-N — Neighbor Search

| 函数 | 实际行为 |
|------|----------|
| `bond_search_neighbor` | O(N²)。若 `bond_num` 已有合法对则 **保留并返回**。策略：`proto_bond_policy` **CONTACT**（默认，`gap=|c_i−c_j|−(R_i+R_j) ≤ gap_tol`）或 **DISTANCE**（`dist≤rcut`）。**直接填充 `bond_sphereA/B`、默认 kn/ks、`bond_active` 草稿** |
| `bond_search_interface` | O(N²)；只保留 **PROXY–FREE**；同样 **直接写入 bond 表** |

#### 回答审计问：

| 问题 | 结论 |
|------|------|
| 是否只产生 Candidate Pair？ | **否**。无独立 Candidate 容器；写的是 **bond 槽** |
| 是否隐含建 Bond？ | **是（拓扑写入）**。最终 ACTIVE 还要 `bond_create`，但 **搜索已创建 bond 记录** |
| 规则拓扑假设？ | 搜索本身是 **全对任意坐标**（支持任意排列）；**不**读取格子索引。但 **生产装球默认 SC** 会使键图**偏向**立方近邻（注释见 `proto_types.h` Phase 3.5）—— **拓扑弱化是装球+判据组合，不是搜索硬编码格子** |

**命名与 ADR027：** 函数名 `bond_search_*` 已把 **N 与 Bld 黏在同一写路径**。

---

### 2.3 CAP-Bld — Interaction Builder

| 组件 | 职责 |
|------|------|
| `bond_create` | 对 **已有 bond 行**：PP 双 PROXY → `INACTIVE`；否则 `ACTIVE`；设 `L0`、休息向量 `rx0..`、清 fn/fs、**`ft=0`（默认不破）**、break 元数据 |
| driver（如 `driver_br2_fracture`） | `set_bond_kn_all`；`set_bond_ft_fracture`（按 PF/FF 设 Ft）；可能关 break（L2B） |
| `bond_search_*` | **事实上的 Builder 前半**：写 pair + 默认 kn/ks |

#### Contact / Bond / Interface 是否混合？

| 层次 | 现状 |
|------|------|
| 拓扑类型 | FF/PF/PP 由 **球 motion 模式** + 搜索策略区分；**同一 `bond_*` 数组** |
| Interface | `bond_search_interface` **或** 全对 search 后由 create 灭活 PP 留下 PF/FF（条带注释） |
| Contact（球–球） | **不在 Builder 创建 Contact 实体** |
| Plate Contact | **另一族**（Loading），非 `bond_*` |

**结论：** 没有独立 Interaction Builder 模块；**建键策略 = search 判据 + create 规则 + driver Ft/kn**。

---

### 2.4 CAP-PP-C — Particle–Particle Contact

| 问 | 答 |
|----|-----|
| 独立 `contact_*`？ | **有**，但主指 **板–体 / 墙**：`contact_plate.c`、`contact_wall.c`；`interaction_contact.c` = 板类 **Rep 接触** 重组（Phase2A），**非**球–球 |
| 球–球接触力在哪？ | **耦合主循环 `coupling_step` 无球–球接触**。唯一完整局部实现：`driver_br2_dense_random.c` 内 **`apply_soft_contacts`（静态函数，不入库）** 用于 pre-settle |
| Kn/Ks · 摩擦 · overlap | **板**：`PlateContact.kn`、穿透罚力 Fy。**球–球 bond**：`bond_kn`/`bond_ks` 是 **拉伸/剪切键**，**不是** Hertz 接触。**摩擦**（球–球）：主路径 **未见**。**overlap 静态诊断**：`particle_pack_verify`（t=0 门），运行期无系统化 anti-overlap 力 |
| 运行时嵌入力路 | 见 **§5** |

**Law 类型判断（据调用关系，非名字）：** 生产 DEM 内部 = **几乎只有 Bond 力** → 见下节。

---

### 2.5 CAP-PP-B — Particle–Particle Bond

| 函数 | 职责 |
|------|------|
| `bond_compute_force` | 对 ACTIVE：`Fn=kn*(L−L0)`；`ks>0` 时剪切弹簧；**直接 `sphere_f ±=`**（或 G-MIG-1 emit 替代） |
| `bond_emit_force_via_result` | 可选力路 → Result → Assembly（默认 **关**） |
| `bond_check_break` | `Fn>Ft` 且拉伸 → `BROKEN`（永不回 ACTIVE）；无后继 Contact |
| driver history | `bond_history.csv`、`events/bond_break.csv`、first_break 观测 |

#### Bond 与 Contact 关系（主路径）

```text
setup:  search → create → set kn/ft
step:   clear F → proxy_update → bond_force [only PP mech between spheres]
         → plate_contact (LOADING, not PP)
         → map → fem/dem
         → optional bond_check_break
BROKEN: skip force  ⇒  无 Contact 回填
```

**最接近：**

| 实现型 | 匹配度 |
|--------|--------|
| A Contact+Bond 叠用 | **否**（无叠用球–球 Contact） |
| **B Bond-led** | **是（主路径）**；但 **断后无自动退化 Contact**（B 的“退化”半条缺失） |
| C 其他 | 旁路 dense_random settle 阶段短暂 soft contact **仅初始化** |

`ks==0` 时为轴向键；`ks>0` 见桥接/BTD 驱动——仍属 **Bond Law**，不是 PP Contact。

---

### 2.6 CAP-PC-P — Proxy Interface

| 子能力 | 实现 |
|--------|------|
| Proxy 如何“生成” | **不是独立生成器**。同批球经 `sphere_find_host_tet` 后 **`sphere_apply_proxy_layer_from_mask`**（INTERFACE zone 或 DEM 壳层且 host 合法）置 `MOTION_PROXY`；失败则 FREE + `proxy_no_host++` |
| FEM→球 | `proxy_update`：`x,v,a = Σ N_i · node_*`（**体积 tet 形函数**，点在单元内） |
| 球→FEM | `force_mapping_proxy_to_tet`：proxy 上 `sphere_f` 按 N_i 分到四节点 |
| Interface Bond | 拓扑：`bond_search_interface` **或** full search + create 保留 PF；力：**同一 `bond_compute_force`** |
| 与 PP Bond 混淆？ | **有（SoA + 力核共用）**。区分靠 A/B 角色与 motion_mode，**无独立 Interface 实体类型** |

调用链（LAG 默认，`coupling_step`）：

```text
plates… → fem → clear node F → map(proxy→node) → clear sphere F
→ proxy_update → bond_force → damp → plate_dem → dem(FREE only)
```

---

### 2.7 CAP-PC-J — Projection Interface

| 项 | 结论 |
|----|------|
| 球心→四面体面最近点 + 面积坐标钉死 + 不可断键 | **无** |
| 易混淆模块 | `dem_boundary_completion`「投影」= **补球几何**，**不是**面锚点 Interface |
| `shape_function_tet` | 仅 **body 形函数**（Proxy / 映射），**非**面绑定 PC-J |

**标记：CAP-PC-J = 缺失。未实现。与 CAP-PC-P 并列空位，非替代关系。**

---

### 2.8 CAP-L — Loading

| 主题 | 代码事实 |
|------|----------|
| BR2 板接触 | `contact_plate.c`：`plate_contact_apply_to_fem/dem` 罚力；`driver_br2_fracture` 组 `CouplingWallOps` 挂进 `coupling_step` |
| 位移律 | `plate_motion.c`：RAMP / VELOCITY / SMOOTH / SIN；BR2 默认 **RAMP** |
| 加载“速度”进入 | **多数非直接指定 v**：`U_MAX`（或 `disp_close`）+ `T_RAMP` + `proto_dt`；等效 `v_eff ≈ |U_MAX|/T_RAMP` 于 ramp 段。可选 `plate_motion_init_velocity` **存在**但 BR2 默认不走 |
| 板刚度 | `kn_plate = E * SPACING`（fracture driver） |
| 板与球/节点带 | `x_lo/x_hi`、`face_y0`、`gap_tol`；P1/P2 调整 face_y / 带宽 / botfixed seat |

**嵌入诊断应查（见 §5）：** `U_MAX,T_RAMP,DT,proto_time`、`PlateContact.kn`、`max_pen_*`、颗粒速度量级（VTK/history）、**是否已断键导致无 PP 力**。

---

### 2.9 CAP-V — Validation

| 诊断 | 位置 | 可用于 ADR027？ |
|------|------|-----------------|
| `overlap_pairs` / `min_dist` / `min_lambda` | `particle_pack_verify` · pack CSV · gates | **是** CAP-G t=0 · CAP-V |
| Proxy/Free census / `proxy_no_host` | ProxyLayer 日志 · 部分 report | **是** CAP-PC-P |
| FF/PF/PP bond 计数 · broken | driver census · `bond_history` | **是** CAP-PP-B · 界面 vs 内部 |
| `first_break_*` · `bond_break.csv` | fracture drivers | **是** 破坏区位（CAP-V） |
| plate `max_pen_fem/dem` · reaction | PlateContact | **是** CAP-L / 板嵌入 |
| `contact_diagnostics.csv` 等 | BR2 elastic / Target 路径 | 板接触链 |
| energy KE/SE · residual | 多 driver 日志 | 动力学过冲线索 |
| 运行期球–球 overlap 时间序列 | **弱**（无标准 history） | **不足以**单独验收 CAP-PP-C |

---

## 3. 模块调用 / 职责关系

### 3.1 生产主链路（巴西断裂 / 条带类，示意）

```text
[Geometry] mesh_import / geometry_extract
     → packing_box
[CAP-G]  sphere_generate_in_box (SC)
     → clip_geometry / clip_mask
[CAP-V]  particle_pack_verify
[PC prep] find_host_tet
[PC-P]   apply_proxy_layer_from_mask
[N+Bld]  bond_search_neighbor  ──writes──► bond SoA rows
[Bld]    bond_create           ──finalizes──► ACTIVE/INACTIVE, L0
[driver] set kn / ft
loop coupling_step:
  [L]    plate advance + apply fem/dem
  [FEM]  fem_step
  [PC-P] force_mapping_proxy_to_tet
  [PC-P] proxy_update
  [PP-B] bond_compute_force   (★ 球间仅此)
  [DEM]  dem_step (FREE)
  [PP-B] bond_check_break (可选)
```

### 3.2 旁路对比

| 链路 | 差异 |
|------|------|
| RSA packing drivers | CAP-G 用 RSA，仍常接 search+create **Bond** |
| DenseRandom | settle 期 **私有 soft PP-C**；其后可 CONTACT 建键 |
| ADR025 S4 | `bond_search_interface` only（PF 拓扑）+ 同 force |
| G-MIG-1 | force 经 Result；**力学类型不变** |
| A1 Pure FEM | 无 DEM 或不走球键主链 |

---

## 4. 职责混淆清单

（审计强制表；**建议拆分**仅为后续 Phase 入口，**本阶段不改**。）

| # | 符号 | 当前职责 | 调用者（代表） | 输入 | 输出/副作用 | 名义 CAP | 跨 CAP？ | 混淆？ | 后续是否建议拆分 |
|---|------|----------|----------------|------|-------------|----------|----------|--------|------------------|
| 1 | `bond_search_neighbor` | 邻域判据 **+** 创建 bond 行 + 默认 kn/ks | 几乎所有 BR2/C0/strip drivers | 全球坐标, policy, gap_tol, rcut | `bond_num`, A/B, kn/ks draft | N+Bld | **是** | **是** | Phase2：Candidate \| Builder |
| 2 | `bond_search_interface` | 角色过滤 **+** 写 PF 键表 | S4、部分旧 S* | motion_mode + rcut | bond 表 | N+Bld **兼** PC 拓扑 | **是** | **是**（名字 Bond 实为 PC 选择器） | Bld 策略：PC vs PP |
| 3 | `bond_create` | ACTIVE 规则 + L0/rest；**ft 默认 0** | 紧随 search | bond 行 + motion | active, L0, rx0 | Bld 主体 | 弱（吃 motion→PC 规则） | 中 | 与 search 脱钩后保留 finalize |
| 4 | `bond_compute_force` | PP **与** PF 弹簧（同核） | coupling / 单测 | ACTIVE bonds | `sphere_f` 或 emit | PP-B **兼** PC-P 力 | **是** | **是** | Law 分族或 tagged force |
| 5 | `bond_check_break` | 拉伸破坏 **无 Contact 回填** | fracture drivers | fn, ft | BROKEN + event 字段 | PP-B | 否 | 与“B 全貌”差半步 | 文档化 / 断后 Law 另议 |
| 6 | `bond_emit_force_via_result` | 发射路径 | MIG 门 / flag | bond 力 | Result→assembly | PP-B 通路 | 否 | 低 | 保持 gate |
| 7 | `contact_plate` / `plate_motion` | **加载**罚接触 + 位移律 | BR2 coupling wall ops | face, kn, ramp | node_fy/sphere_fy, reaction | **L**（非 PP-C） | 命名易误为 PP-C | **中** | 文档：属 Loading |
| 8 | `interaction_contact` | 板/Rep 发现→罚→Result | Target/B 等 | BoundaryPlane/Rep | InteractionResult | L 族重组 | 否 | 名称 Contact 广 | 勿当 PP-C |
| 9 | `contact_wall` | wall–球 | 旧 wall 路径 | wall geom | sphere_f | L 参考 | — | — | 历史 |
| 10 | `sphere_generate` | 仅 regular | 旧入口 | global params | 球 | G | 否 | API 未统一多 backend | Phase4 门面 |
| 11 | `sphere_generate_in_box` | **SC 专用** | BR2_G0 主 | box, spacing | 球 | G | 否 | scheme 枚举假宽 | Phase4 扩 backend |
| 12 | `packing_generate*` | Random/RSA | 旁路/G4 | region, seed | 球 | G | 否 | **与主路径割裂** | 并入门面 |
| 13 | `apply_soft_contacts`（dense_random 静态） | 球–球软排斥 | **仅该 driver** | kn,R | sphere_f | PP-C **私有** | 是 | **孤立实现** | 是否提升为 PP-C 待 Phase3 |
| 14 | `sphere_apply_proxy_layer_from_mask` | 身份：PROXY/FREE | C0/strip/S3 | mask, host | motion_mode | PC-P | 否 | 与 G 分清 | 保持 |
| 15 | `proxy_update` | FEM 运动学跟随 | coupling | host,N_i | 球 x,v,a | PC-P | 否 | 清晰 | — |
| 16 | `force_mapping_proxy_to_tet` | proxy 力→节点 | coupling | sphere_f proxy | node_f | PC-P | 否 | 清晰 | — |
| 17 | `sphere_find_host_tet` | 嵌套/体内 host | 建代理前 | 点 in tet | host,N | PC-P 准备 / Identity | 弱 | 低 | — |
| 18 | `dem_boundary_completion` | 边界 **补球**「投影」 | BC=ON 路径 | boundary | 新球 | G 边界（非 PC-J） | 名称冲突 | **高（与 PC-J 一词）** | 文档别名，勿当 PC-J |
| 19 | driver `set_bond_kn`/`ft` | 材料/角色建键后策略 | BR2/C0… | 常量 | kn,ft | Bld 尾 **+** Law 参数 | **是** | 中 | 配置表化（后） |
| 20 | `dem_step` | **仅 FREE** 积分；**无力** | coupling | f,m,dt | x,v | DEM solver | 否 | 清晰 | — |

---

## 5. 嵌入问题 — 力路诊断（挂靠 CAP）

导师关心：球–球 **运行期嵌入**；查加载速度与刚度。

### 5.1 主路径力路（事实）

```text
球–球重叠时：
  若 bond ACTIVE：仅 bond 弹簧 (kn,ks)  — CAP-PP-B
  若 bond BROKEN / 从不存在 pair：
      ★ 无球–球接触惩罚  — CAP-PP-C 空
      → 可继续叠穿  — 动力学允许 dem_step 累计

球–板：
  plate penalty kn_plate * pen  — CAP-L

Proxy 壳层：
  随 FEM 动；不提供球–球接触

t=0 重叠：
  默认 SC spacing≥2R + pack_verify → 通常 0
  （DenseRandom settle 故意制造再压紧 — 旁路）
```

### 5.2 挂靠表（按 ADR027 要求）

| 现象/参数 | 挂靠 CAP | 代码/观测入口 |
|-----------|----------|----------------|
| 加载速度（等效） | **CAP-L** | `U_MAX`/`disp_close`，`T_RAMP`，`proto_dt`，`plate_motion` 模式；可选 `v` 律 |
| 板刚度 Kn | **CAP-L** | `PlateContact.kn`（常 `E*SPACING`） |
| Bond Kn/Ks | **CAP-PP-B**（**不要**标成 PP-C） | `bond_kn`/`bond_ks`；driver set |
| bond 断裂阈值 Ft | **CAP-PP-B** | `bond_ft` |
| **颗粒间重叠检测（静态）** | **CAP-PP-C 位空 · CAP-V** | `particle_pack_verify` |
| **颗粒间重叠阻力（动态）** | **CAP-PP-C 主路径缺失** | 无；仅 DenseRandom 静函数参考 |
| 颗粒排列 | **CAP-G** | SC vs packing RSA |
| 邻居发现 | **CAP-N**（与 Bld 粘） | `bond_search_neighbor` |
| 自动建键 | **CAP-Bld**（粘） | search gap 判据 + create |
| 速度 15 m/s 级 | **CAP-L 过快** 与/或 **CAP-PP-B 过软/断后无力** + **阻尼** | 需查 step 状态与 history |

### 5.3 不要误诊

- **勿**把 `bond_kn` 直接等同「接触 Kn」。  
- **勿**在未开 dense soft contact 时假设 A 型 BPM 已运行。  
- 板 `max_pen` 大 = **加载接触**问题；球–球叠穿 = **PP 力路问题**（主因常见为 **断后无 contact** 或 **键弱+时间步/驱动过快**）。

---

## 6. 哪些 CAP-V 项可直接服务 ADR027 验收

| 证据 | 用途 |
|------|------|
| pack `overlap_zero` | CAP-G 初始几何门 |
| proxy_no_host / FF·PF 计数 | CAP-PC-P 完整性 |
| first_break type FF vs PF | 共生「内部 vs 界面」**现象**（V） |
| bond_history broken 曲线 | PP-B 演化 |
| plate reaction + max_pen | CAP-L |
| **缺：runtime min_lambda 时间序列** | CAP-PP-C 验收缺口 |

---

## 7. ADR027 文本 vs 代码 冲突清单（**不改 ADR027**）

| # | ADR027 期望 | 代码事实 | 性质 |
|---|-------------|----------|------|
| C1 | Neighbor **只**出 Candidate | search **写 bond** | **结构冲突** → Phase2 议题 |
| C2 | Builder 独立 | 逻辑散落在 search+create+driver | 半冲突 |
| C3 | Contact \| Bond \| C+B **可表达** | 主路径 **仅 Bond**；C 与 C+B **不可用**（缺 PP-C 核） | **能力缺口**（非否定 ADR027） |
| C4 | PP 与 PC Interaction 分族 | **同一 bond_force / bond SoA** | 职责混淆 |
| C5 | 多 Generator 门面 | 生产 SC 孤岛；packing 旁路 | 半有 |
| C6 | CAP-PC-J 并列 | **完全无** | 缺口（已预见） |
| C7 | `contact` 语义 | 仓库 “contact” 主指 **板/Rep** | **命名冲突** |
| C8 | Boundary Completion「投影」 | 易被误读为 PC-J | 文档/词冲突，非实现 PC-J |
| C9 | ADR025「远场 pure FEM no sphere when fully enforced」 | G0 仍可全盘有球；strip 为局部 | 策略级，非 ADR027 直接冲突 |

**本阶段不对 ADR027 做任何修正。**

---

## 8. Phase 2 前必须确认的事项

进入 Phase 2（Neighbor ↔ Builder 切开）前，建议书面确认：

1. **默认行为冻结：** Phase2 默认策略是否必须 **键数 + 力短程回归** 与今日 `CONTACT gap_tol + create` **字节级门**一致？  
2. **Candidate 是否持久化 SoA？** 仅堆内存临时表，还是 proto_soa 新数组？（只定方向，本 Phase 不实现）  
3. **`bond_search_interface` 归为 N 还是 Bld 策略入口？**  
4. **PP-C 是否立刻上生产主循环？** Phase2 只拆契约 vs 提前引入 soft contact（后者更像 Phase3，**默认不进 Phase2**）。  
5. **BROKEN 后行为：** 维持「无力」还是登记「未来退化 Contact」—— **不在 Phase2 做**，但不要与 Phase2 契约打架。  
6. **PC 力是否继续共用 `bond_compute_force`？** Phase2 是否只拆 **拓扑构建**、力核 Phase3/5。  
7. **回归包集合：** 至少指定 1 个（建议 `Result/BR2_G0` 或 strip 小包 + bond 数门）；勿动默认宏。  
8. **dense_random / packing 是否纳入回归？** 默认 **否**（旁路）。  

---

## 9. Phase 1 检查清单勾选（相对 ADR027 §10）

| # | 项 | 状态 |
|---|-----|------|
| 3 | CAP 现状矩阵 | **本文件 §1–2** |
| 4 | 模块职责混淆清单 | **§4** |
| 5 | 嵌入诊断挂靠 L/PP | **§5** |

代码：未修改。

---

## 10. 附录 — 关键文件索引

| 主题 | 路径 |
|------|------|
| 邻域/建键 | `bond/bond_search_neighbor.c`, `bond_search_interface.c`, `bond_create.c` |
| Bond 力/断 | `bond/bond_force.c`, `bond_break.c`, `bond_result_emit.c` |
| 耦合时序 | `coupling/coupling_step.c` |
| 映射 | `sphere/sphere_proxy_update.c`, `coupling/force_mapping_proxy_to_tet.c` |
| 代理层 | `sphere/sphere_proxy_layer.c` |
| 装球 | `sphere/sphere_pack_clip.c`, `sphere_generate*.c`, `packing/*` |
| 加载 | `contact/contact_plate.c`, `contact/plate_motion.c` |
| 板 Rep 接触 | `interaction/interaction_contact.c` |
| DEM 积分 | `dem/dem_solver.c` |
| BR2 主编排 | `driver/driver_br2_fracture.c` |
| 旁路 soft PP-C | `driver/driver_br2_dense_random.c` |
| 策略枚举注释 | `include/proto_types.h` |

---

*End of ADR027 Phase 1 Audit. No code changes. Not Phase 2.*
