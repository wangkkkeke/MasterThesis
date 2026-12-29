# FemDem 颗粒/转化相关关键字输入格式

整理自团队版软件说明（`*MaterialSph` / `*MaterialParticle` / `*ParticleElement` / 损伤转化判据）。  
用途：预分区共生与 FEM→DEM 自适应转化的 inp 填写参考。

---

## 1. `*MaterialSph=elemSetName`

共 **40 列**。第 1 列 `itype` 选择模块（见 `include/user_solver_type.h`）：

| itype | 模块 |
|------:|------|
| 0 | SPH |
| 1 | FVM |
| 2 | MPM |
| 3 | DEM |
| 4 | RBD |

占位列 `-3/-6/-9/-13…-39` 保持历史格式对齐，按符号行填写即可。

### 1.1 DEM（itype=3）— 符号行

```text
itype(模块类型=3),rho0(颗粒密度ρ),v(粘结与替换形态档位),-3,dx(颗粒直径d,半径r=0.5·d; >0规则点阵,<0半径扩大法取|dx|,=0自动估直径; 自适应转化时亦作参考直径),kn(法向刚度N/m),-6,kt(切向刚度N/m),mu(库仑摩擦系数),-9,zeta(法向黏性阻尼比0..1),sig_t(粘结抗拉强度Pa),cfl(CFL时间步系数),tau_s(粘结抗剪强度Pa,<=0则取sig_t),-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
```

### 1.2 DEM 示例行

```text
3,2500,2.0,-3,0.02,1.0e6,-6,5.0e5,0.3,-9,0.1,1.0e6,0.2,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
```

说明：

- `m[13]` 填正值为独立抗剪 `tau_s`；`<=0` 或占位 `-13` 则 `tau_s=sig_t`。

### 1.3 `v` 档位（粘结与替换形态）

代码按阈值叠加置位；填写时按**互不重叠区间选一档**，推荐取区间中点：

| v 区间 | 含义 | 推荐填值 |
|--------|------|----------|
| `v ≤ 0.5` | 无粘结；femtodem 情形 A | — |
| `0.5 < v ≤ 1.5` | 仅颗粒–颗粒粘结 (bonded)；情形 A | — |
| `1.5 < v ≤ 2.5` | +颗粒–FEM 面粘结 (`bond_fem`)，法向=位移弹簧；情形 A | **2.0** |
| `2.5 < v ≤ 3.5` | +面粘结法向改增量式；情形 A | **3.0** |
| `v > 3.5` | +面粘结增量式；femtodem **情形 B** | **4.0** |

### 1.4 替换形态（情形 A / B）

**情形 A（`v ≤ 3.5`）**

- 2D：每三角形 → 1 圆盘（半径=内切圆 `r=A/s`，盘心=内心）
- 3D：每四面体 → 1 球（半径=内切球 `r=3V/S`，球心=内心）
- 质量 `ρA/ρV`，速度取质心速度

**情形 B（`v > 3.5`）**

- 2D：每三角形 → 3 圆盘（内部互键）
- 3D：每四面体 → 4 球（内部互键）

是否转化由 `*DamageCriticalValue` 与单元损伤 `d1edamage` 决定；本表只决定**粘结组合与替换形态**。

### 1.5 转化颗粒接触映射

转化颗粒接触按父单元映射：

- `μ = d1efr`（`*Material=` 接触内摩擦角正切）
- `kn = pn·πr/2`，`kt` 同理由 `pt`（`pn/pt` 量纲 Pa）
- `pn ≤ 0` 时退回本表 `kn/kt/μ`
- 阻尼比仍用本表 `zeta`（alpha）
- 分区填充 / 显式颗粒 `kn=0` 仍读本表

---

## 2. `*MaterialParticle`

列格式与 `*MaterialSph` **完全相同（40 列）**，但：

- **无** `=elemSetName`
- **不绑定** SPH/DEM 区域
- 供 `*ParticleElement` 引用，并可作为 FEM→DEM 转化颗粒物性源
- 通常取 DEM（`itype=3`）

材料编号 `matid` 按文件中 `*MaterialSph` / `*MaterialParticle` 出现顺序从 **0** 起，由 `*ParticleElement` 第 5 列引用。

### 2.1 DEM（itype=3）— 符号行

```text
itype(模块类型=3),rho0(颗粒密度ρ),v(粘结与替换形态档位),-3,dx(转化颗粒参考直径d),kn(法向刚度N/m),-6,kt(切向刚度N/m),mu(库仑摩擦系数),-9,zeta(法向黏性阻尼比0..1),sig_t(粘结抗拉强度Pa),cfl(CFL时间步系数),tau_s(粘结抗剪强度Pa,<=0则取sig_t),-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
```

### 2.2 DEM 示例行

```text
3,2500,2.0,-3,0.02,1.0e6,-6,5.0e5,0.3,-9,0.1,1.0e6,0.2,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
```

说明：

- `v` 档位含义同 `*MaterialSph` DEM
- 示例 `v=2.0 ∈ (1.5, 2.5]`：位移弹簧 + 情形 A  
  （增量式 + 情形 A 填 `3.0`；情形 B 填 `4.0`）
- 纯显式颗粒时 `dx` 可忽略（半径由 `*ParticleElement` 给出）
- 自适应转化时 `dx` 作转化颗粒参考直径

---

## 3. `*ParticleElement`

显式颗粒定义（实体单元–颗粒离散元共生耦合）。每行 **10 列**：

```text
x,y,z,r,matid,vx,vy,vz,ifix,-9
```

| 列 | 含义 |
|----|------|
| `x,y,z` | 中心坐标 |
| `r` | 半径 |
| `matid` | 材料编号（见 `*MaterialParticle` / `*MaterialSph`） |
| `vx,vy,vz` | 初速度 |
| `ifix` | 固定/加载标志 |
| `-9` | 末列占位 |

### 3.1 `ifix`

| 值 | 含义 |
|---:|------|
| 0 | 自由 |
| 1 | 固定平动 + 转动 |
| 2 | 规定速度加载：平动各向按输入 `vx/vy/vz` 常值速度运动；某分量为 0 时等效锁死该向；转动锁死；用于顶层加载板颗粒（2D/3D 均支持） |

说明：

- 2D 算例 `z/vz` 可填 0
- 颗粒**不**通过区域填充生成，而由本关键字**逐颗初始化**
- 须同时定义至少一条 `*MaterialParticle` 或 `*MaterialSph`（第 1 列=`3`）作为颗粒物性
- 颗粒与 FEM 相互作用：仅边界实体单元（`i1ebeflag==1`）参与接触
- `v > 1.5` 的材料在初始化时于邻近边界面建立平行粘结  
  - 法向：`1.5 < v ≤ 2.5` 位移弹簧（默认）；`v > 2.5` 增量式  
  - 断裂后退化为罚接触
- 远场固定种子颗粒（如 `ifix=1`、坐标置于试样外）可用于仅激活 DEM / femtodem、初始不填充试样内部；转化出的颗粒物性仍取自对应 `matid`

### 3.2 启用 RBD（itype=4，仅 2D）时对本关键字字段的复用

当 `*MaterialSph` 第 1 列填 `4`（RBD）时：

| 原 DEM 字段 | RBD 含义 |
|-------------|----------|
| `rho0` | 刚体密度 ρ (kg/m³) |
| `v` | 固定标志 `fixed`（`>0.5` 固定刚体，否则自由刚体） |
| `dx` | 刚体出平面厚度 `t` (m，缺省 1.0；用于由三角网格自动算 `m` / `Iz`) |
| `kapa`（kn） | 接触法向罚刚度 `kn` (N/m) |
| `gamma`（kt） | 接触切向刚度 `kt` (N/m) |
| `cs0`（mu） | 库仑摩擦系数 μ |
| `alpha`（zeta） | 法向黏性阻尼比 ζ (0..1) |
| `eps`（cfl） | CFL 时间步系数 (0 < eps < 1) |

耦合要点：

- MultiFracS 求解可变形与破碎区域（FEM / FDEM 三角形）
- 刚体动力学求解刚体区域（`*MaterialSph` 三角形并集，按连通性自动分组，自动算 `m/Iz/质心`）
- 二者通过三角形之间的接触力双向耦合（罚法向力 `Fn=kn·δ−cn·c_crit·vn` 且 `Fn≥0`，与法向力耦合的 tanh 正则化库仑摩擦）
- 接触检测：顶点–多边形双向（刚体边界顶点落入 FEM 三角形 + FEM 离散节点落入刚体内部 + 刚体–刚体）
- 可变形区域受到的刚体反力按重心权重分配到 FEM 离散节点
- 子步长按刚体临界步长 `cfl·2·√(m_min/kn_max)` 自动计算；`dtdem>0` 时与之取小作为上限

---

## 4. `*DamageCriticalValue`

```text
*DamageCriticalValue
1
```

- 取值范围 `[0,1]`，默认 `1`
- 当实体单元规范损伤 `d1edamage`（由本构写入，如 HJC / JH-2 / RHT 的 `d1ebs11` 同步，或 `CModelType=13/14` mohrd/dpd）**≥** 该临界值时：
  1. **损伤开挖**：该实体单元在力学上失效 / 后处理可不显示
  2. **FEM→DEM 自适应转化**（femtodem，`*AdaptConvertCriterion=0` 默认）：若已启用 DEM 模块，该单元就地守恒映射为 DEM 颗粒（单盘/单球或集合体，由 `*MaterialSph` / `*MaterialParticle` 的 `v` 列 `>3.5` 控制），原单元标记 `TEEXCA`
- 转化颗粒接触：`μ=d1efr`；`kn=pn·πr/2`、`kt` 同理由 `pt`；`pn≤0` 时退回 `*MaterialSph` 的 `kn/kt/μ`；阻尼比仍用 DEM `alpha`
- 巴西劈裂自适应算例常用 **0.75**（见 `model/brazil_adaptive_2D.inp`）

---

## 5. `*AdaptConvertCriterion`

```text
*AdaptConvertCriterion
0
```

FEM→DEM 自适应转化触发判据：

| 值 | 含义 |
|---:|------|
| 0 | 损伤 `D ≥ *DamageCriticalValue`（默认，原 MohrD 路径） |
| 1 | 等效塑性应变 `κ ≥ *PlasticStrainCriticalValue`（Zhou et al. 2022 FEM–MPM 转化判据移植到 DEM；配套 `CModelType=15` 指数软化 DP，见 `model/ucs_zhou_femtodem_2D.inp`） |

---

## 6. `*PlasticStrainCriticalValue`

```text
*PlasticStrainCriticalValue
0.15
```

- 等效塑性应变转化阈值 `κ_crit`，默认 `0.15`（与 Zhou2022 双轴算例一致）
- **仅当** `*AdaptConvertCriterion=1` 时由 femtodem 使用
- `κ` 取自单元状态 `d1ebs22`（`cpucore->d1ekappa`）

---

## 7. 与共生 / 自适应两条路径的对应（备忘）

| 路径 | 典型用法 | 关键关键字 |
|------|----------|------------|
| **预分区共生** | 如 `cantilever.inp`：`fem \| dem \| fem` + `*excavate dem_mid` | `*MaterialSph=dem_*`（`v≈2.0`），开挖中区 |
| **自适应转化** | 如 `brazil_adaptive.inp` | `*AdaptConvertCriterion` + `*DamageCriticalValue` + `*MaterialParticle` / `*MaterialSph` |

巴西主攻预分区共生时：优先学悬臂三分区 + `MaterialSph` + `excavate`；`brazil_adaptive` 作几何/压板参考，不要与共生路径混用。
