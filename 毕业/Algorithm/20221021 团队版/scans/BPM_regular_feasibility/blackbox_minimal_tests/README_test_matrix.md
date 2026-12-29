# phaseopt5 黑箱最小测试 — 第一批 INP 草案矩阵

**性质：测试草案，不是正式验证算例。未授权前不得开算。**

目录：`scans/BPM_regular_feasibility/blackbox_minimal_tests/`  
依据：`REPORT_BCC_phaseopt5_blackbox_minimal_tests_feasibility.md`

---

## 1. 文件清单

| 文件 | 说明 |
|---|---|
| `case01_free_flight.inp` | Case 1 主草案（orf=100） |
| `case01_free_flight_orf100.inp` | Case 1，与主草案同内容（orf=100） |
| `case01_free_flight_orf10.inp` | Case 1，仅 orf=10 |
| `case01_free_flight_orf1.inp` | Case 1，仅 orf=1 |
| `case03_two_particle_contact.inp` | Case 3 主草案（orf=100） |
| `case04A_two_particle_bond_break.inp` | Case 4A 主草案（orf=100） |
| `case04A_two_particle_bond_break_orf100.inp` | Case 4A，orf=100 |
| `case04A_two_particle_bond_break_orf10.inp` | Case 4A，orf=10 |
| `case04A_two_particle_bond_break_orf1.inp` | Case 4A，orf=1 |
| `case04B_prescribed_velocity_break.inp` | Case 4B（ifix=2 语义已确认） |
| `_gen_drafts.py` | 草案生成脚本（可复现） |
| `REPORT_BCC_blackbox_minimal_tests_static_review.md` | 静态审查 |

orf = `*OutResultFileFrequency`。

---

## 2. 共用参数（草案）

| 项 | 值 | 依据 |
|---|---|---|
| r | 0.001 m | 自选最小尺度 |
| ρ | 2500 | 与 phaseopt5 MaterialParticle 同量级 |
| dt | 1e-7 s | `*TimeStepSize` 第 8 列；格式仿 phaseopt5 |
| kn/kt | 1e6 | 低于 phaseopt5，便于观察；**需运行后重标定** |
| zeta | 0.0 | 尽量关接触黏性 |
| MaterialParticle.v（模式） | Case1/3: **0.0**；Case4: **1.0** | 关键词文档档位；**不是**颗粒速度 |
| 颗粒速度 | `ParticleElement` 的 vx,vy,vz | 同上 |
| g | 0,0,0 | `*GravitAcc` |
| DampNode | **未写卡** | 手册：默认关闭 |
| DampStrainRate | `0,0,...` | 手册：默认开启，此处显式关闭（仿 dem_rucs） |
| DampContact | **未写卡** | 手册：默认关闭 |
| CalulationType | **1**（本机） | 用户指定；已全部改为 1，不用 11/GPU |
| FEM | 远场固定 scaffold 立方体 | 既有算例均含 `*NODE/*ELEMENT`；纯无网格 DEM **未证实** |

---

## 3. Case 摘要与理论验收

### Case 1 — 自由飞行

- 1 粒；ifix=0；v_mode=0；v0=(1,0,0)；远离 scaffold。
- 理论：v(t)=v0；x(t)=x0+v0*t（无力、无阻尼、无约束时）。
- 输出关注：particles VTK 的 position / velocity / mass / displacement / STEP。
- nstep=10000 → t=0.001 s；位移约 1 mm。

### Case 3 — 两粒普通接触

- 2 粒；v_mode=0（无键）；中心距 3r（间隙 r）；相向 ±0.5 m/s。
- 验收：总动量；碰前碰后速度；碰后自由段是否回到 Case1 行为。
- **无接触力场**；只能做运动学/动量。

### Case 4A — 自由拉伸断键

- 2 粒均自由；v_mode=1.0（仅 PP 键）；初始相切（中心距 2r）；相背 ±0.05 m/s。
- sig_t=tau_s=1e5 Pa。
- 关注：broken、normal_force、速度、总动量。
- **不得**先验假定断键瞬间动能必增。
- 断键时刻公式依赖实现面积定义 → **运行后可能需调 v_sep / sig_t / kn**。

### Case 4B — 单端规定速度拉伸

- ifix=2 语义：关键词文档 §3.1（已确认，故建草案）。
- 粒1：ifix=2，vx=0.05；粒2：自由。
- **外部约束反力存在**；**不能**在不计约束冲量时用两粒总动量守恒验收。
- 用途：受控断裂响应，非完整动量闭合。

---

## 4. 输出频率变体

仅 Case 1 / Case 4A 准备 orf=100 / 10 / 1。  
除 `*OutResultFileFrequency`（及头注释中的数字）外，**其余输入一致**（已静态核对）。

### 手册 GPU 警告（证实）

`inp数据格式文件5.8.md`：`*OutResultFileFrequency` —  
“对于GPU 计算，该参数取值不能太小，否则会显著影响计算速度并输出 Copy_GPUdata2CPU”。

orf=1 / 10 仅作诊断草案，**不预设**可接受性能。

### 不预设绑定（运行核查项）

- dem-particles / dem-bonds 是否**一定**由该卡控制：旁证强，手册未写死文件名 → **运行后核对 STEP 间隔**。
- 同 step 对比变体时，必须用 **相同力学步号**，禁止用“第 k 个输出帧”直接对齐。

### 预期帧数与数据量（粗估）

| 算例 | nstep | orf | 预期结果帧约数 | 粗估量级 |
|---|---:|---:|---:|---|
| Case1 | 10000 | 100 | ~101 | 小（1 粒） |
| Case1 | 10000 | 10 | ~1001 | 中 |
| Case1 | 10000 | 1 | ~10001 | 大；GPU 警告高风险 |
| Case4A | 20000 | 100 | ~201 | 小（2 粒 + 可能 1 键） |
| Case4A | 20000 | 10 | ~2001 | 中 |
| Case4A | 20000 | 1 | ~20001 | 很大；GPU 警告高风险 |

单帧体积依赖求解器实际写出内容；上表仅量级。另有 continuum/restore（本草案 restore/continuum 频率已拉大）。

---

## 5. 暂不建正式 INP

- **Case 2**：`GravitAcc` 是否作用于 DEM，需 Case 1 无重力/有重力对照后确认。
- **Case 5**：未断键双粒弹性振动 + 分别改 zeta / DampNode；另行设计。
- **Case 6 / 7**：后置。

---

## 6. 推荐试算顺序（待另授）

1. Case1 orf=100  
2. Case1 orf=10（若 100 通过）  
3. Case3  
4. Case4A orf=100 → 10 →（谨慎）1  
5. Case4B（动量闭合不适用）  
6. Case1 orf=1 仅在确需逐步分辨率且可接受 GPU 代价时

---

## 7. MaterialParticle.v 与颗粒速度（防混淆）

| 符号 | 位置 | 含义 |
|---|---|---|
| MaterialParticle 第 3 列 `v` | 材料卡 | 粘结/面粘结**模式档位** |
| ParticleElement `vx,vy,vz` | 颗粒行 | **初始平动速度** |

Case1/3：`v_mode=0.0`（≤0.5，无 PP 键）。  
Case4：`v_mode=1.0`（0.5\<v≤1.5，仅 PP 键）。
