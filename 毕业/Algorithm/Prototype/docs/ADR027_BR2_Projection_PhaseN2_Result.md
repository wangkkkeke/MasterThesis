# ADR027 — Phase N2: C1–C4 FEM→DEM Internal Transmission Design & Selection

**状态：** COMPLETE（只读架构设计 / 方案选择）  
**日期：** 2026-08-13  
**前置：** Phase N — N-FLIP@IFACE→DEEP  
**冻结：** Projection · NEVER · CAP-N′ · Bond-led · G1 架构事实  
**红线：** 不实现 · 不改 kn/packing/strip/gap/速率/默认 · 不做 immortal/峰值拟合 · 不宣称 M2 · **不 Proxy 化**  
**OUT：** `Result/BR2_Projection_PhaseN2/` · 本文  

---

## 0. 一句话

> **选定 C2（界面力/动量通道）为 Phase O 最小原型主路径；C4 为长期共生目标框；C1 仅可作诊断探针；C3 暂缓；凡对 deep FREE 施 FEM 位移/速度约束一律判 Proxy 并排除。**

---

## 1. 冻结问题与证据

### 1.1 断点（Phase N）

```text
FEM → 36 Attach →★FLIP→ hop1 → deep FREE → 盘心水平 Bond
```

| 事实 | 值 |
|------|----|
| within_ATTACH 水平键 | **0** |
| ATTACH→hop1 | n=35；FEM du=+7.39e−7（35/0 分离）；DEM du=−7.10e−8；FLIP=12/35 |
| n_proxy | 0 |
| deep 内部 u 映射 | 无（N1） |

### 1.2 不接受的终局

- 「盘心无拉伸运动学」作为最终解释  
- 「继续调首裂 / kn / immortal」代替传力机制  
- 「给全部 DEM 规定 FEM 位移」换皮 Proxy  

### 1.3 老师原意（规范）

```text
FEM端 ── Projection/Interface ── DEM裂纹区（独立动力学）── Projection/Interface ── FEM端
              ↑ 传入（力/动量）                         ↑ 传出反力
```

中间区域：**球体独立计算开裂**；两端：**连续体控制**。

---

## 2. Proxy 化判定（硬红线）

### 2.1 判定为 Proxy（禁止进入实现）

任一成立即 **REJECT**：

1. 对 **deep FREE**（hop≥1，或非 attach 集）逐步施加  
   `x = Σ N_i x_node` 或 `v = Σ N_i v_node`；  
2. 对 deep FREE 施加刚度大到实质 Dirichlet 的位移/速度罚约束；  
3. 使 deep 球失去 `m a = ΣF` 的独立积分地位。

### 2.2 仍算 DEM 独立（允许设计）

同时满足：

1. 球位由 DEM 时间积分更新；  
2. FEM 只通过 **力/力矩（及既有 A–B 弹簧）** 进入 DEM；  
3. Mapping 只更新界面锚点 **B**（面材料点），**不**覆写 deep 球坐标；  
4. 断键/接触仍由 Bond-led / 接触律决定。

### 2.3 C1 的 Proxy 边界（专项）

| 仍算独立 | 已退化 Proxy |
|----------|--------------|
| 仅扩大 **PC Attach 冠**：更多球挂 A–B 弹簧，球仍 FREE 积分 | Attach 冠厚到 deep 几乎全被挂上，且弹簧刚度使球轨迹≈面映射 |
| Attach 集合仍是「界面壳」，深部无 u/v 约束 | 对 hop≥1 写位移/速度约束「帮助传拉伸」 |

**结论：** C1 有诊断价值，但**不能**靠「越挂越多」假装解决 ATTACH→hop1 力传递；扩冠有 **Proxy 壳增厚**风险。

---

## 3. C1–C4 契约设计

### 3.1 C1 — 扩大 Attach 冠

**意图：** 验证「attach 覆盖不足」是否主因。  

**机制草图：** 放宽 `along < half_width−R` 跳过规则，让更多近界面球进入 PC Attach；deep 仍 FREE+Bond。  

**对准断点？** 弱。断点在 **ATTACH→hop1 力传递**，且 within_ATTACH 水平键=0；单纯扩冠不自动生成壳内水平通道，也不保证 hop1 相对伸长。  

| 项 | 判定 |
|----|------|
| DEM 独立 | 条件满足时可 YES |
| Proxy 风险 | **高**（冠变厚易滑向准 Proxy） |
| 力/动量/能量 | 仍靠既有 A–B 弹簧；无新守恒陈述 |
| 最小改动 | 中（几何分类阈值） |
| 本阶段角色 | **诊断探针 only**，不选为产品主路径 |

**排除为 Phase O 主实现：** 是（保留为可选 A/B 对照，另令）。

---

### 3.2 C2 — 界面力/动量通道（优先）

**意图：** 在 **不规定 DEM 位移** 的前提下，把 FEM 侧宏观拉伸以 **力** 送入 attach（必要时定义清晰的界面层），再经 Bond 传入 hop1/deep。  

**对准断点？** **强** — 直接打在 ATTACH→hop1。  

**机制草图（契约级，非实现）：**

```text
FEM 面 / 近界面应力或反力
        │  化成界面节点等效力 / 面牵引力积分
        ▼
PC Interface Force Channel（新家族或扩展 pc_attach 交互）
        │  F → attach 球（+ 等反向 → FEM 面节点）
        │  球仍 FREE：m a = F_bond + F_contact + F_pc_spring + F_channel
        ▼
ATTACH → hop1 Bond 网络传递相对运动
        ▼
deep FREE 独立积分 / 开裂
```

**允许：**

- 对 **attach 集** 增加来自 FEM 的 **力**（含既有 A–B）；  
- 动量：DEM 球受力与 FEM 节点受力成对，界面合力矩可审计；  
- 能量：通道功率 = `F·v_attach` 与 FEM 虚功对账（验收项，O 阶段再测）。  

**禁止：**

- 对 hop≥1 / deep 写 u 或 v 约束；  
- 用「超大罚刚度」把 attach 轨迹钉死成 Mapping（attach 钉死 = 局部 Proxy，亦禁）。  

| 项 | 判定 |
|----|------|
| DEM 独立 | **YES**（若严守只加力） |
| Proxy 风险 | 中（须防罚刚度钉死） |
| 对准 N-FLIP | **最佳** |
| 最小改动 | **相对最小且对准断点** |
| 本阶段角色 | **Phase O 主候选** |

---

### 3.3 C3 — 连续体应变 → DEM 体力

**意图：** 用 FEM 应变估计生成 soft body force，驱动内部拉伸趋势。  

**对准断点？** 间接（可作用于 deep，但跳过「界面如何正确加载」）。  

**风险：**

- 若体力由 `(u_FEM − u_DEM)` 大刚度反馈 → **软 Proxy**；  
- 能量注入路径与 Bond 耗散对账难；  
- 物理解释弱于「界面牵引力传入」。  

| 项 | 判定 |
|----|------|
| DEM 独立 | 仅当体力 **残差/应变驱动且软**、无位移约束 |
| Proxy 风险 | **高** |
| 守恒要求 | **最高**（暂缓） |
| 本阶段角色 | **暂缓**；不进 Phase O |

---

### 3.4 C4 — 双向 FEM–DEM 条带路径（长期目标）

**意图：** 完整

```text
FEM → Interface → DEM 裂纹区 → Interface → FEM
```

宏观变形穿过条带，两端连续体，中间独立开裂。  

**对准断点？** 是最终形态，但 **复杂度最高**。  

**与 C2 关系：** C2 应设计成 **C4 的可验证第一步**（先打通一侧 Interface→DEM 力传入与反力传出），而不是另起一套位移映射。  

| 项 | 判定 |
|----|------|
| DEM 独立 | YES（目标态） |
| 最小改动 | **否**（不适合现在整包实现） |
| 本阶段角色 | **长期架构框**；约束 C2 不得破坏双向路径 |

---

## 4. 对照总表

| 候选 | 对准 ATTACH→hop1 | DEM独立 | Proxy风险 | 守恒难度 | 最小改动 | 裁决 |
|------|------------------|---------|-----------|----------|----------|------|
| C1 扩 attach 冠 | 弱 | 条件 YES | 高 | 低 | 中 | **诊断探针；非 O 主路径** |
| C2 界面力通道 | **强** | **YES** | 中（可控） | 中 | **相对最优** | **O 主候选** |
| C3 应变体力 | 间接 | 条件苛刻 | 高 | 高 | 中 | **暂缓** |
| C4 双向条带 | 最终 | YES | 低（若正做） | 高 | 低（改动大） | **长期目标框** |
| X 全球 u 映射 | — | NO | 必 Proxy | — | — | **永久拒绝** |

---

## 5. 方案选择（冻结）

### 5.1 选定

> **Phase O 最小原型目标 = C2（Interface Force / Momentum Channel）**  
> 在 C4 目标框下验证：FEM 拉伸以力进入 attach，经 Bond 传到 hop1，而不对 deep 规定位移。

### 5.2 不选 C1 作主路径的原因

- 断点不在「attach 个数不够」单独可解释；  
- within_ATTACH=0 说明缺的是 **壳→内 水平传力机制**，不是冠厚度 alone；  
- 扩冠易滑向更厚 Proxy 壳。

### 5.3 Phase O 验收问题（预告，不实施）

只读设计层先锁问法（实现另令）：

1. ATTACH→hop1：FEM du 与 DEM du 同号分离比例是否显著↑、FLIP 是否↓？  
2. 盘心水平键：是否出现 **分离** 与 **拉伸 fn**（相对 N1 基线）？  
3. deep FREE：是否仍 **无** FEM u/v 约束（Proxy 门禁）？  
4. 界面：DEM→FEM 反力是否仍闭合可审计？  

**不做：** kn 扫 · packing · immortal · 峰值拟合 · 宣称 M2。

---

## 6. 总判

| 因子 | 值 |
|------|----|
| Proxy 红线 | **冻结**（deep FREE 禁 u/v 约束） |
| 主选 | **C2** |
| 长期框 | **C4** |
| C1 | 可选诊断探针（另令） |
| C3 | 暂缓 |
| X 全球映射 | 拒绝 |
| 本 Phase 实现 | **无** |

> **先把「怎么传力而不变成 Proxy」在 C2 契约上说清楚；再另令 Phase O 做最小原型。**

---

## 7. 明确不做

- 不实现 C1–C4  
- 不改产品默认 / kn / packing / strip / gap_tol / 速率  
- 不做 immortal / P–δ 峰值拟合 / 宣称 M2  
- 不切回 Proxy  

---

*Phase N2 design & selection only. No code.*
