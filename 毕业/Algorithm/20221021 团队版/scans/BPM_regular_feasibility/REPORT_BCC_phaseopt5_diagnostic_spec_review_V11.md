# phaseopt5 逐步力诊断规格 V1.1 审查

标记：**[观测]** / **[推断]** / **[未知]**

只读审查；未改源码/INP；未编译；未开算。  
审查对象：`SPEC_phaseopt5_stepwise_force_diagnosis.md`（下称原规格）。  
目标构建：MultiFracS **8.6.02 / Build 2026-11-02**（ctype=11，dem3 GPU 路径）。

---

## 0. 源码可用性（先决）

| 资料 | 状态 |
|---|---|
| 工作区内 8.6.02 C/CUDA 源码树 | **不存在** |
| PDB 嵌入路径 `D:\MultiFracS-cursor\fem_dem_only\build\bin\Release\*.pdb` | **本机不存在** |
| 同路径源码树 | **不存在** |
| 仓库候选二进制 | `FemDem.exe` / `gpu_User_solver.dll`（SHA1 已记；**非**公证的实际运行路径） |
| 旧 `CallGraph.md` | 存在，但**不得**证明当前 dem3 逐步顺序 |

- [观测] **当前无法做带文件/函数/行号的源码级积分器证明。**  
- [观测] 下文凡涉及“实际更新公式 / 断键是否入本步积分 / 阻尼是否改速度”，一律标 **[未知]**，停止猜测实现细节。  
- 二进制符号名（如 `k_dem3_integrate`）**只能**说明存在对应内核，**不能**单独证明调用次序或公式。

---

## 1. 原规格保留项

下列方向仍然成立，建议保留：

1. 研究对象固定为 21 高速颗粒、73 相关 DEM–DEM 键，并覆盖邻居；重点窗 7.25M–7.30M。  
2. 必须输出**积分器实际使用**的合力/更新量，禁止事后旁路拼凑。  
3. 力分项应力求**互斥**；重构失败先查定义与时序。  
4. 7.25M–7.30M **逐步**同步断键与运动学；禁止仅用 10–100 步间隔判先后。  
5. 以动量闭合为核心，不以曲线相似为成功标准。  
6. 启动时强制记录 exe/DLL 路径与 SHA1、Build、INP 哈希。  
7. `zmhis Ek` 与 VTK DEM 动能分列；整窗等效力 / dump `Fn` 不作冲量是否足够的判据。  
8. 未授权前不改码、不开算。

---

## 2. 必须修改项

### 2.1 删除或降级“预设恒等式”

原规格直接写：

\[
F_{\mathrm{res}}=F_{\mathrm{contact}}+F_{\mathrm{bond}}+F_{\mathrm{FEMDEM}}+F_{\mathrm{damp}}+F_{\mathrm{other}},\quad
m a = F_{\mathrm{res}}
\]

**必须改为：**

- 先记录实现中真实存在的量：`F_integrator`（或等价命名）、`v_before`/`v_after`、`a_recorded`（若有）、一切**直接速度修正/冲量/约束投影**。  
- 互斥已知物理力之和记为 \(\sum F_{\mathrm{known}}\)。  
- 定义残差（**不是**物理力项）：

\[
\mathbf R_F = \mathbf F_{\mathrm{integrator}} - \sum \mathbf F_{\mathrm{known}}
\]

不得把 `R_F` 命名为 `F_other` 来“凑平”恒等式。

### 2.2 力重构与动量重构必须拆成两个验收

原规格把 \(\Delta p=\sum\int F_k\,dt\) 且默认 \(J\approx F\cdot dt\) 写在一起，**不够**。

必须分开：

| 验收 | 内容 | 通过标准 |
|---|---|---|
| **A. 力重构** | \(F_{\mathrm{integrator}}\) vs \(\sum F_{\mathrm{known}}\) | \(\|R_F\|\) 在容差内；失败则查分项定义/漏项 |
| **B. 动量重构** | \(m(v_{\mathrm{after}}-v_{\mathrm{before}})\) vs 本步**实际离散冲量贡献**之和 | 残差在容差内；失败则查直接速度修正、约束、算法冲量、时间层 |

### 2.3 离散冲量不得默认等于 \(F\cdot dt\)

建议规格改为：

\[
\Delta\mathbf p
=
\sum \mathbf J_{\mathrm{force}}
+\mathbf J_{\mathrm{damping}}
+\mathbf J_{\mathrm{constraint}}
+\mathbf J_{\mathrm{algorithmic}}
+\mathbf J_{\mathrm{unresolved}}
\]

各 \(J\) 必须：

- 从实际更新过程提取，或  
- 按**已证实**的离散更新公式计算；  

**禁止**在未证实前一律写 \(J=F\Delta t\)。  
`J_unresolved` 仅为核算残差，不是物理源。

### 2.4 `F_other` 必须拆分；约束不得伪装成力

审查后建议分列（能输出则输出，不能则标缺失）：

| 符号 | 含义 |
|---|---|
| `F_gravity` | 重力（若显式进力累加） |
| `F_external` | 其他显式外力 |
| `F_constraint` | **仅当**约束以力形式进入合力 |
| `F_algorithmic` | 数值修正中可表示为力的部分（若有） |
| 直接速度修正 / 冲量更新 / 投影 | **单独字段**，不换算假力 |
| `R_F` / `J_unresolved` | 残差，禁止回填恒等式 |

### 2.5 断键字段必须能回答“本步是否用了断键前/后的力”

在 `broken, break_step, Fn, Ft` 之外，**必须增加**：

| 字段 | 目的 |
|---|---|
| `broken_before` / `broken_after` | 本步前后状态 |
| `break_evaluation_step` | 判据发生的步/子步 |
| `Fn_before_break` / `Ft_before_break` | 断裂前最后有效力 |
| `Fn_used_by_integrator` / `Ft_used_by_integrator` | **本步速度更新实际采用**的键力 |

未弄清时序前，不得假定“断键后力不再进本步积分”或相反。

### 2.6 必须增加时间层 / stage / 动态邻居

诊断记录至少含：`step, time, dt, substep, stage, particle_id`。

建议 stage（实现侧按真实阶段裁剪，名称可映射）：

1. 力计算前  
2. DEM–DEM 力计算后  
3. FEM–DEM 力计算后  
4. 断键判据前 / 后  
5. 力汇总完成后  
6. 速度更新后  

邻居：**窗口内动态更新** DEM–DEM 接触与 FEM–DEM 对象；禁止仅冻结 7.25M 邻居名单。  
固定 73 键仍作核心追踪集，但接触/耦合邻居必须可增减。

### 2.7 采样表述修正

原规格“建议逐步”保留为窗口内默认；但验收文案应写清：  
若实现上存在子步/多阶段，则 **stage 级记录优先于“每宏观 step 一行”**。

---

## 3. 当前积分器实际更新公式

**[未知] — 无 8.6.02 对应源码，不能给出带行号的公式。**

仅可记录的**非证明性**旁证（不得升格为执行顺序）：

| 证据类型 | 内容 | 能证明什么 |
|---|---|---|
| 二进制符号 | `k_dem3_clear_force`, `forces_pp`, `bond`, `fembond`/`couple*`, `integrate`, `scatter_to_multifracs`, `avg_impulse`, `fembond_break_converted` 等 | 存在这些内核 |
| 旧 CallGraph | 半步速度更新 + 其后 DampNode 等 | **不能**证明 dem3 路径 |
| phaseopt5 运行现象 | 730e4 后高速粒速度冻结；`Edamp` 记账为 0 | 不能单独证明阻尼公式 |

规格 V1.1 在获得源码前，应把“更新公式”一节固定为：

> 待研发提供 `k_dem3_integrate` 及宿主调用链源码后填写；填写前禁止在规格中写死 \(v\leftarrow v+F/m\cdot dt\) 或半步/全步假定。

---

## 4. 各力项是否互斥

| 关系 | 审查结论 |
|---|---|
| contact vs bond | **设计上应互斥**；实现是否互斥 **[未知]**（需源码：断键后是否立即转接触、是否同对双计） |
| FEMDEM vs DEM–DEM | **设计上应分开**；面粘结与接触是否同通道 **[未知]** |
| damp | 可能是力累加，也可能是速度修正；**未证实前不得只放在 \(F_{\mathrm{damp}}\)** |
| gravity / external | 应从原 `F_other` 拆出 |
| constraint / algorithmic | 可能非法向力通道；需单独字段 |
| `R_F` | **不是**物理力，不参与“互斥物理分项”表 |

- [观测] 原规格的互斥**意图**正确。  
- [未知] 当前构建是否在实现上保证互斥。  
- 验收 A 的意义正在于：**用数据检验互斥是否成立**，而不是先验宣布成立。

---

## 5. 断键是否参与当前步积分

**[未知]**

规格必须把该问题列为**首要时序未知数**，用 `broken_before/after`、`Fn/Ft_used_by_integrator` 与 stage 记录来回答，而不是预设答案。

可选结局（仅作验收分支，不作先验）：

| 观测模式 | 含义 |
|---|---|
| 断键后本步仍用断键前键力 | 断键判据在力用后或力被缓存 |
| 断键后本步键力已为 0 | 断键在积分前生效 |
| 同一步内 stage 间键力跳变 | 需 stage 级日志才能解释 |

旧 CallGraph / 符号名均**不能**选定上表哪一行。

---

## 6. 离散冲量提取方式（规格应如何写）

在源码确认前，规格应规定**提取优先级**：

1. **优先**：直接记录更新前后速度，定义  
   \(\Delta p^{\mathrm{obs}}=m(v_{\mathrm{after}}-v_{\mathrm{before}})\)。  
2. **其次**：从实现中导出的显式冲量累加器（若有 `avg_impulse` 类、约束冲量缓冲等）——仅当源码证明其定义后启用。  
3. **再次**：若且仅若源码证明本步为纯 \(v+=F/m\cdot dt\) 且无额外速度修正，才允许 \(J_F=F\cdot dt\)。  
4. **禁止**：用整窗 \(0.003\,\mathrm s\) 平均力回推逐步冲量。

`k_dem3_avg_impulse` 符号的存在 **[观测]**，但其输入/输出/是否入账 **[未知]**，不得在 V1.1 中默认当作冲量真值源。

---

## 7. 建议的逐步诊断字段与 stage（V1.1 草案）

### 7.1 公共头

`step, time, dt, substep, stage, particle_id`  
外加运行身份块（exe/DLL SHA1 等）。

### 7.2 颗粒（21 + 动态邻居）

| 组 | 字段 |
|---|---|
| 运动学 | x,y,z, v_before, v_after, mass |
| 积分器 | F_integrator, a_recorded（若有） |
| 已知力（互斥尝试） | F_contact, F_bond, F_FEMDEM, F_gravity, F_external, F_damp_forceform |
| 非法向力通道 | velocity_correction, constraint_impulse, algorithmic_impulse |
| 残差 | R_F, J_unresolved（分步） |

### 7.3 键（73 + 本步新涉及键）

`bond_id, i, j, broken_before, broken_after, break_evaluation_step, Fn, Ft, Fn_before_break, Ft_before_break, Fn_used_by_integrator, Ft_used_by_integrator`

### 7.4 接触 / FEM–DEM（动态）

每步活动对：id、端点、state、Fn、Ft；允许集合随搜索更新。

### 7.5 stage

至少覆盖：力前 → DEM–DEM 后 → FEM–DEM 后 → 断键判据前/后 → 力汇总后 → 速度更新后。  
具体阶段名以源码函数边界为准，上表为逻辑最小集。

---

## 8. 力重构与动量重构验收（V1.1 应写入的条文）

**验收 A — 力重构**

\[
\mathbf R_F = \mathbf F_{\mathrm{integrator}}-\sum \mathbf F_{\mathrm{known}}
\]

- 通过：\(\|R_F\| \le \varepsilon_F\)  
- 失败：扩大 `F_known` 覆盖或修正互斥定义；**禁止**把 `R_F` 改名为物理力。

**验收 B — 动量重构**

\[
\mathbf R_p = m(v_{\mathrm{after}}-v_{\mathrm{before}})
-\Big(\sum J_{\mathrm{force}}+J_{\mathrm{damping}}+J_{\mathrm{constraint}}+J_{\mathrm{algorithmic}}\Big)
\]

- 通过：\(\|R_p\| \le \varepsilon_p\)；此时再比较各 \(J\) 占比。  
- 失败：优先查未输出通道与直接速度修正；**禁止**直接归因断键能释。

两验收独立：可以 A 过 B 不过，或相反；均属有效诊断信息。

---

## 9. 当前无法确认的问题（清单）

1. dem3 速度更新的精确离散公式（显式欧拉 / 半步 / 其他）。  
2. `F_integrator` 在代码中的数组名与清零/累加位置。  
3. 阻尼（zeta、DampNode 等）是进合力还是改速度。  
4. 断键判据相对 `bond` 力计算与 `integrate` 的先后。  
5. 断键当步是否仍使用断键前键力。  
6. DEM–DEM 接触与键是否可能双计。  
7. FEM–DEM 面粘结与接触的力通道划分。  
8. 约束/固定是否以投影或冲量形式出现在 dem3 颗粒上。  
9. `k_dem3_avg_impulse` / `scatter_to_multifracs` 的精确语义。  
10. 诊断输出应挂钩的宿主循环位置（CPU 侧 vs GPU kernel 边界）。  
11. 实际运行 exe 绝对路径是否等于仓库候选 SHA1。

---

## 10. 需要研发团队提供的资料

在继续“源码级规格填空”之前，请提供下列之一套完整材料（缺一则相应条目保持 [未知]）：

1. **与 Build 2026-11-02 / SHA1 对应的源码快照**（至少含 dem3：`integrate`、力清零与累加、bond、forces_pp、fembond/couple、断键、阻尼相关、scatter）。  
2. 或同构建的 **PDB + 可对照源码**（当前嵌入路径本机不可用）。  
3. 宿主端 **单步调用顺序列表**（函数名级即可，需与上述源码一致）。  
4. 书面说明：速度更新公式；阻尼与约束的施加方式；断键与本步积分的时序。  
5. （可选）已有内部诊断开关文档：能否按颗粒/键 ID 过滤逐步 dump。

**未收到上述材料前：**

- 可修订规格文案（本审查给出的 V1.1 修改项）；  
- **不可**填写“实际更新公式”为确定结论；  
- **不可**授权改码/开算（仍待用户另授）。

---

## 11. 对原规格的一句话总评

原规格正确抓住了“互斥分项 + 逐步 + 动量闭合”方向，但 **V1.0 把尚未证实的力恒等式与 \(F\cdot dt\) 冲量默认写死了**。  
V1.1 必须改为：**先记录真实积分器更新与离散 \(\Delta p\)，再分别做力重构与动量重构；残差不得冒充物理力；断键时序与动态邻居必须可观测。**  
在 8.6.02 源码到位前，一切实现公式保持 **[未知]**。

---

本审查结束。等待用户审阅与另行授权。
