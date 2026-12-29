# G1 Mesh-guided Packing — 只读设计规格（Design Spec）

**状态：** SPEC ONLY（2026-08-27）  
**性质：** 只读设计；**不改** packing 代码；**不生成**新球；**不跑** Brazilian / fracture  
**前置：** ADR027 Phase 2.5 Generator Independence（PASS）  
**下一决策点：** 本规格确认后，再单独决定是否进入 G1 原型实现  

---

## 0. 一句话定位

> **G1 = 用原始 FEM 四面体提供 DEM 的几何/尺度先验（seed field），经 jitter → overlap 检验 → relax 得到无重叠 DEM 球；Contact / Bond 仍由现有独立 Builder 生成。**

**不是** `Tet → sphere` 一对一转换。  
**不是** 用 FEM Tet 边/面拓扑直接生成 DEM Bond 拓扑。

---

## 1. Generator 三分法（冻结）

| ID | 名称 | 定义 | 本阶段 |
|----|------|------|--------|
| **G0** | Independent Random-Dense | 现有 `sphere_pack_random_dense`：几何挖空后独立填球 | **基线，冻结不动** |
| **G1** | Mesh-guided Packing | Tet → size/seed field → candidate → jitter/relax → spheres | **本规格对象** |
| **G2** | Literal Tet-to-Sphere | centroid + \(R_{eq}(V_T)\) 直接成球 | **禁止作为正式方法** |

### 1.1 ADR027 对齐

```text
Generator (G0 | G1 | …)
        ↓
Neighbor → Candidate → Builder → Bond
```

- 可变：**仅** sphere 几何生成器  
- 固定：Neighbor / Candidate / Builder / Bond Law / Contact Law / FEM–DEM Interface 后端  
- **禁止：** `Tet connectivity → Bond connectivity` 直映  

### 1.2 与现流程的几何断层（问题陈述）

```text
G0 现状:
  Gmsh Tet → 删 DEM 区 Tet → 独立 random packing → spheres
  ⇒ FEM 原离散与 DEM packing 无共享尺度/边界先验（二次生成断层）
```

G1 目标：关闭“几何/尺度先验断层”，**不**关闭“拓扑独立性”。

---

## 2. 范围与非范围

### 2.1 本规格覆盖（只读）

1. Tet 选择谓词与 DEM-region 判定  
2. candidate center / radius 规则  
3. jitter 范围  
4. overlap / containment 判据  
5. relax 规则  
6. boundary-Tet / loading-arc 近壁球处理  
7. `g_radial`、ArcCoverage、φ、Z、gap、Nparticle 门禁  
8. 随机性保持指标  
9. G0/G1 公平对照固定项  
10. 可证/不可证边界（packing vs fracture）  

### 2.2 明确不做（本规格阶段）

- 改 `sphere_pack_random_dense.c` / Builder / MC-Bond / M1 map  
- 生成任何新 packing 产物  
- 跑 Brazilian、调 `ft/c/φ`、宣称裂纹改善  
- 实现 G2  

---

## 3. 符号与输入假设

| 符号 | 含义 |
|------|------|
| \(\mathcal{M}\) | 原始 Gmsh 四面体网格（**删除 DEM 区之前**的完整模型） |
| \(T_i\) | 四面体单元；质心 \(c_i\)；体积 \(V_i\) |
| \(\Omega_{\mathrm{DEM}}\) | DEM 子域（Full-disk / band / ellipse 等，与现 BR2 谓词一致） |
| \(\Omega_{\mathrm{FEM}}\) | 保留 FEM 求解的子域 |
| \(\Gamma_{\mathrm{arc}}\) | 加载弧（Plate / `PUREDEM_PLATE_X_HALF` 对应圆周弧） |
| \(R_d\) | 试件圆盘半径（现 BR2：`Rd=0.05`） |
| \(h_{\mathrm{tet}}\) | 局部网格尺度；可用 \(V_i^{1/3}\) 代理 |

**输入要求（实现前必须可获取）：**

- 删除 DEM 区 Tet **之前**的 tet 列表、节点坐标、tet 连通  
- 每个 tet 的 region/tag（或可由质心谓词判定）  
- 边界 face 集合（尤其 \(\partial\Omega\cap\Gamma_{\mathrm{arc}}\)）  

若仓库当前流水线在填球前已丢弃这些 Tet，G1 原型须增加 **“预删除快照”** 只读导出；本规格不规定实现方式。

---

## 4. Tet 选择谓词与 DEM-region 判定

### 4.1 DEM tet 集合

\[
\mathcal{T}_{\mathrm{DEM}}
=
\{
T_i\in\mathcal{M}
:\
\mathrm{centroid}(T_i)\in\Omega_{\mathrm{DEM}}
\}
\]

- **主谓词：** 质心 ∈ \(\Omega_{\mathrm{DEM}}\)（与现 `puredem_in_dem` / Full-disk / band 逻辑对齐）  
- **禁止：** 用“删空后的空洞 bbox 再猜”代替 \(\mathcal{T}_{\mathrm{DEM}}\)  

### 4.2 FEM tet 集合

\[
\mathcal{T}_{\mathrm{FEM}}=\mathcal{M}\setminus\mathcal{T}_{\mathrm{DEM}}
\]

（或质心 ∈ \(\Omega_{\mathrm{FEM}}\)；边界歧义时 **centroid 规则优先**，并记录争议 tet 数）

### 4.3 Interface tet / face（记录，不建 Bond）

- **Interface face：** 一端邻接 \(\mathcal{T}_{\mathrm{DEM}}\)、一端邻接 \(\mathcal{T}_{\mathrm{FEM}}\) 的面  
- **Boundary-DEM face：** DEM 侧落在外边界 / 加载弧上的面  
- 用途：**仅**引导近壁 candidate 与审计；**禁止**写成 Bond pair 列表  

### 4.4 与 G0 的域一致性门

G0/G1 对照时必须共用同一 \(\Omega_{\mathrm{DEM}}\) 定义（同一 Full-disk / 同一 `BAND_HALF` / 同一椭圆谓词）。  
**唯一变量：** Generator = G0 vs G1。

---

## 5. Candidate center / radius 规则

对每个 \(T_i\in\mathcal{T}_{\mathrm{DEM}}\) 生成 **至多一个** candidate（允许后续删选，但禁止一 Tet 多球作为 v1 默认）。

### 5.1 等效半径（尺度先验）

\[
\boxed{
R_i^{\mathrm{eq}}
=
\left(\frac{3V_i}{4\pi}\right)^{1/3}
}
\]

可选裁剪（实现前锁一种）：

\[
R_i
=
\mathrm{clip}\bigl(R_i^{\mathrm{eq}},\, R_{\min},\, R_{\max}\bigr)
\]

建议默认与现 Rbase 对齐：`Rmin=0.0016`，`Rmax=0.0024`（对照时与 G0 相同）。

**禁止：** 全体球统一半径而忽略 \(V_i\)（那会丢掉网格尺度先验）。  
**禁止：** \(R_i\) 大到必然穿出多个邻接 Tet 且不经 overlap 处理（G2 行为）。

### 5.2 Candidate 中心

\[
x_i^{0}=c_i=\mathrm{centroid}(T_i)
\]

再施加 jitter（§6）得 \(x_i\)。

### 5.3 明确禁止（反 G2）

| 禁止项 | 原因 |
|--------|------|
| 跳过 jitter/overlap/relax，centroid+Req 直接入库 | =G2，重叠/空洞/晶格各向异性 |
| Tet 边/面 → Bond 边 | 破坏 Generator Independence |
| 要求最终球完全落在原 Tet 内 | 过约束，破坏致密 packing |

Tet 只提供 **seed + size field**，不拥有最终球的专属所有权。

---

## 6. Jitter 范围

### 6.1 位移扰动

\[
x_i = x_i^{0} + \delta x_i,\quad
\delta x_i\sim\mathrm{Uniform}(B(0,\eta\, R_i))
\quad\text{或}\quad
\mathrm{Uniform}\bigl([-\eta R_i,\eta R_i]^2\bigr)\ \text{(2D 工作面)}
\]

| 参数 | 建议冻结值（v1） | 含义 |
|------|------------------|------|
| \(\eta\) | **0.25** | 相对粒径扰动幅度 |
| seed | 与 G0 对照共用 `BPM_PACK_SEED` 族 | 可复现 |

### 6.2 半径扰动（可选，默认关）

\[
R_i \leftarrow R_i\cdot(1+\varepsilon_i),\quad
\varepsilon_i\sim\mathrm{Uniform}[-\varepsilon_R,\varepsilon_R]
\]

建议 v1：\(\varepsilon_R=0\)（先只扰动中心，隔离变量）。

### 6.3 Jitter 目的（验收语义）

- 打断 Tet 网格方向性 → 降低晶格伪各向异性  
- **不**替代 relax；jitter 后仍必须 overlap check + relax  

---

## 7. Overlap / containment 判据

### 7.1 球–球重叠（硬）

对任意 pair \((i,j)\)：

\[
d_{ij} \ge (R_i+R_j)(1-\epsilon_{\mathrm{ov}})
\]

建议 \(\epsilon_{\mathrm{ov}}=0\)（真无重叠）或与现 packing `ov_tol` 对齐（实现前与 G0 审计同一数值）。

### 7.2 域包含（硬）

\[
B(x_i,R_i)\subset\Omega_{\mathrm{DEM}}
\quad\text{（或中心 + 径向近壁 gap 规则，见 §9）}
\]

Full-disk：球不得穿出圆盘外边界超过容差 \(\epsilon_{\partial}\)。

### 7.3 Tet 包含（软，非门禁）

- **不要求** \(B(x_i,R_i)\subset T_i\)  
- 可记录 `frac_outside_own_tet` 作诊断，**不得**作 FAIL 条件  

### 7.4 Candidate 删除规则

若 jitter 后无法在有限次重采样内满足 §7.1–7.2：删除该 candidate（允许 \(N_{\mathrm{cand}}<|\mathcal{T}_{\mathrm{DEM}}|\)），后续由 void/relax 补（§8），**禁止**强制塞入重叠球。

---

## 8. Relax 规则

### 8.1 角色

```text
Tet seed field
  → candidate (+jitter)
  → overlap resolution
  → local relaxation / light jam
  → packing audit
  → Neighbor → Candidate → Builder → Bond
```

Tet **不是**最终 packing。

### 8.2 v1 Relax 算法约束（规格级）

允许复用现有 G0 后端思想（不必新发明力律）：

1. **Overlap push：** 沿中心连线分离，步长有上限  
2. **Boundary push：** 圆盘/弧边界法向推回  
3. **Optional light harden：** 与 G0 同类的短程斥力 / 有限 iter（参数与 G0 对照时对齐或明确列表差异）  
4. **停止准则：** 最大重叠 \(<\epsilon_{\mathrm{ov}}\) 且迭代 < `ITER_MAX`  

### 8.3 禁止在 Relax 中做的事

- 按 Tet 邻接表加“拓扑弹簧”把球拉回原质心（会重建网格各向异性）  
- 用 FEM 刚度/位移更新球心  
- 在 Relax 阶段创建 Bond  

### 8.4 Void 与补球（可选）

若 relax 后 φ 或 `r_void_max` 不达标：允许在 \(\Omega_{\mathrm{DEM}}\) 内 **无 Tet 绑定** 的 void insert（与 G0 void 逻辑同类）。  
补球 **不**要求对应某个 Tet（避免变相 G2 加密）。

---

## 9. Boundary-Tet / Loading-arc 近壁处理

### 9.1 动机（与现状对齐）

已知痛点倾向：随机 packing 近壁径向退缩 → 加载弧少数球承载 → 局部极值。  
G1 可用 **boundary Tet faces** 显式知道圆周几何。

### 9.2 Boundary candidate 子集

\[
\mathcal{T}_{\partial}
=
\{
T_i\in\mathcal{T}_{\mathrm{DEM}}
:\
T_i\text{ 有 face 落在外边界或 }\Gamma_{\mathrm{arc}}
\}
\]

### 9.3 近壁放置规则（v1）

对 \(T_i\in\mathcal{T}_{\partial}\)：

1. 取边界 face 外法向 \(\mathbf{n}\)（指向域外）与 face 形心 \(f_i\)  
2. 建议初始中心：

\[
x_i^{0}
=
f_i - (R_i+g_{\mathrm{target}})\,\mathbf{n}
\]

（若与 centroid 冲突：boundary 规则优先于 centroid，并记 `n_boundary_override`）

3. \(g_{\mathrm{target}}\)：目标径向间隙（对照实验可扫，规格默认与审计门禁一致，见 §10）  
4. 仍须 jitter（可缩小：\(\eta_{\partial}=0.10\)）+ overlap + relax  

### 9.4 Loading-arc 覆盖

- Arc 上统计：落在 Plate 角宽内、且径向 gap ≤ 阈值的球数 / 角向分箱占用率 → **ArcCoverage**  
- **禁止**为提高 ArcCoverage 而把球钉死在 Plate 接触点（失去随机性）

---

## 10. 门禁指标（Packing-only）

以下门禁用于 **G1 原型是否可接受为 Generator**；**全部是 packing 指标**。

| ID | 指标 | 定义（规格） | 建议门槛（与 G0 对照时取同阈值或显式列表） |
|----|------|--------------|---------------------------------------------|
| P1 | \(N_{\mathrm{particle}}\) | DEM FREE 球数 | ≥ 目标下界（Full-disk Rbase 量级与 G0 同阶，偏差报告） |
| P2 | φ | 真面积分数 \(\sum\pi R_i^2/|\Omega_{\mathrm{DEM}}|\) | 目标 ≈ 0.84；硬门不低于现 G0 审计所用 `phi_min` |
| P3 | Z | 近接触配位（须固定 DISTANCE 定义，如 \(d\le\alpha(R_i+R_j)\)） | 与 G0 同一定义；报告 mean Z |
| P4 | gap | `min_gap_rel` 等 | 无初始穿透；与 G0 `ov_tol` 一致 |
| P5 | `r_void_max` | 最大空洞尺度 | ≤ 现 G0 jam_audit 同类阈值 |
| P6 | \(g_{\mathrm{radial}}\) | 近壁球到圆周的径向间隙分布 | mean/ max 相对 G0 **下降**为 G1 成功信号之一 |
| P7 | ArcCoverage | 加载弧角向分箱非空率 / 接触候选数 | ≥ G0 或显著改善；阈值实现前与 Plate 角宽对齐 |
| P8 | 极区近壁 | polar 带 gap 异常 | 无系统性“退缩环” |

**硬 FAIL（任一）：** 初始重叠；φ 崩塌；Z 定义不一致却拿来对比；Bond 拓扑来自 Tet 边表。

---

## 11. 随机性保持指标

G1 必须证明：**尊重 Tet 尺度先验 ≠ 复制 Tet 晶格。**

| ID | 指标 | 方法 | 期望 |
|----|------|------|------|
| R1 | 取向直方图 | 接触/键方向角直方 | 近似平坦（与 G0 同类审计） |
| R2 | 对径相关 / 结构因子（可选） | \(g(r)\) 或简单 bin | 无强晶格峰相对 G2/无 jitter 对照 |
| R3 | seed 敏感性 | 同网格、两 seed | φ/Z 稳定；球坐标不完全重合 |
| R4 | jitter 消融 | \(\eta=0\) vs \(\eta=0.25\) | \(\eta=0\) 允许作负对照（预期各向异性↑），**不作为正式 G1** |

若 R1/R2 显示强网格各向异性：判定 **G1 失败（晶格污染）**，即使 \(g_{\mathrm{radial}}\) 改善。

---

## 12. G0 / G1 公平对照 — 固定项

对照实验（未来实现时）必须固定：

| 固定 | 内容 |
|------|------|
| 几何 | 同一 Gmsh 模型、同一 \(R_d\)、同一 \(\Omega_{\mathrm{DEM}}\) |
| 粒径窗 | 同一 `Rmin/Rmax`（Rbase） |
| seed 协议 | 同一 `BPM_PACK_SEED` 集合（建议现 Brazilian 5 seed） |
| 后端 | 同一 Neighbor / Candidate / Builder / `rcut` 或 \(d\le\alpha(R_i+R_j)\) |
| 材料 | 同一 `kn*/ks*`；若跑力学，同一 Ft 或同一 MC 临时组（**本规格阶段不跑**） |
| 加载 | 同一 M1 / Plate 弧 / 速率（仅当进入力学对照） |
| 审计定义 | 同一 φ、Z、gap、void、ArcCoverage 公式 |

**唯一变量：** `generator = G0 | G1`。

输出标签建议：

```text
Result/..._pack_G0_...
Result/..._pack_G1_...
```

禁止覆盖 G0 基线目录。

---

## 13. 可证明 / 不可证明（红线）

### 13.1 本规格 / 未来 packing 原型 **只能**证明

- DEM 区与原 FEM 几何/尺度先验更一致  
- \(g_{\mathrm{radial}}\) / ArcCoverage / φ / Z / void 等 **packing** 改善或持平  
- Generator Independence：换 G1 后 Builder 仍自动出键  
- 相对 G0，近壁退缩是否缓解  

### 13.2 **不能**直接证明（禁止在报告中宣称）

- Brazilian 首裂 \(|Y|/R_d\) 改善  
- Scenario I 中心起裂  
- MC-Bond 比 CS 更正确  
- `cBond*/φBond*/ftBond*` 已标定  
- “共生耦合已验证成功”  

### 13.3 因果链（冻结叙述）

```text
G1 packing 改善
    ≠
fracture / first-break 改善
```

若未来要连到裂纹，必须另开：

```text
Packing gate PASS(G0 vs G1)
  → 同材料、同加载的 fracture 对照
  → 再谈 Y / zone
```

且 exploratory MC Brazilian 已表明：**仅换断键律不足以中心起裂**；G1 也不得被写成“必然救活 Brazilian”。

---

## 14. 与标定主线的关系

```text
当前并行（勿混写进同一结论）：

A. 材料: 正式 ft/c/φ 标定 → 再 MC Brazilian
B. 几何: G1 只读规格 →（可选）packing 原型 →（可选）力学对照
```

- G1 **不阻塞** 材料标定，也不被材料标定替代  
- G1 **不修改** G0；G0 保持 random-dense 基线  

---

## 15. 实施检查清单（仅当进入“G1 原型实现”时执行）

> 本文件阶段：**不执行**下列实现项。确认规格后另下「进入执行模式」再动手。

1. 导出/快照删除前 \(\mathcal{M}\) 与 \(\mathcal{T}_{\mathrm{DEM}}\)  
2. 实现 candidate：\(R^{eq}(V)\) + centroid + jitter（禁止入库 G2）  
3. overlap / 域包含过滤  
4. relax（无 Tet 拓扑弹簧）  
5. boundary-Tet 近壁规则 + `g_radial` / ArcCoverage 审计  
6. φ/Z/gap/void/N 门禁报告  
7. 随机性指标 R1–R3  
8. 与 G0 五 seed 公平对照（只比 packing）  
9. 接入现有 Neighbor→Builder（验证自动出键）  
10. 报告声明：packing-only；不宣称 fracture  

---

## 16. 规格验收（本文完成标准）

本文视为完成，当且仅当：

- [x] G0 冻结为基线、G2 禁止、G1 定义清晰  
- [x] 覆盖用户要求的 10 类条款（§4–§13）  
- [x] 禁止 Tet→Bond 直映与一对一 Tet→sphere  
- [x] 明确 packing vs fracture 证明边界  
- [x] **未改**任何 packing 代码、**未**生成球、**未**跑 Brazilian  

**下一步（需另一次明确下令）：** 是否进入 G1 原型实现（仍建议先 packing-only）。
