# Project State Audit — 全状态复盘

**日期：** 2026-08-26  
**模式：** 研究/审计（只读；未改代码/参数/ADR/冻结文档；未重跑长算例）  
**审计根：** `d:\WK\毕业\Algorithm`（主工程在 `Prototype/`）  
**目的：** 为下一阶段 DEM 材料标定建立唯一可信基线账本  

**配套文件：**
- `frozen_baseline.md` — 冻结基线表
- `calibration_readiness.md` — 标定前置条件判断

---

## 一句话总判

截至 2026-08-26：**架构与观测管线多处已证明并可冻结引用；巴西盘“盘心拉伸萌生 + 宏观强度标定”未证明；DEM 材料参数多数为诊断/工作点，非宏观标定终值；当前尚不具备按 E/ν → tensile → compression/shear → Brazilian 完整材料标定链开工的充分条件。**

---

## A. 当前架构基线

### FEM
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 网格来源原则 | ADR026：正式验证须 Gmsh | `docs/ADR026_Geometry_Mesh_Source_Principle.md` |
| BR2 几何 | `gmsh/brazilian/disk_br15.msh`，Rd≈0.05 | `BR2_Definition.md`；`Result/BR2/` |
| 悬臂 | V1 Overlay 与 V2 gap mesh **两本账**并存 | `VERIF_Cantilever_*` vs 磁盘 `Result/C0_*` |
| 求解/时序 | ADR005 SYNC/Mapping 架构冻结 | FREEZE v0.2；ADR005 |
| 纯 FEM 能力 | F1/F2 等基础门有 PASS | `Result/F1/`、`Result/F2/` |

### DEM
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 模型定位 | 以 **BPM（Bonded Particle）** 为主传力；非标准摩擦堆积 DEM | `Project_DEM_Status_Diagnosis.md`；`pp_contact_force.c`（No friction） |
| 生产/产品默认形态 | ADR025 D3：**远场 FEM + 局部 DEM 条带 + Proxy 界面** | ADR025；ProgressTracker |
| 对照路径 | PureDEM（`br2_dem` / L3XBC_PUREDEM）= S5 对照，非交付主路径 | ProgressTracker；driver 注释 |
| 布球 | 产品默认仍偏 **SC/规则晶格**；RSA/dense 为研究线 | CasePackage；Phase C packing 结果 |
| 球–球 Contact | 能力存在（PP Law / CAP 链）；**产品默认多为 NEVER / Bond-led** | ADR027 Phase3/4；Capability Chain Closed |

### InterfaceBond
| 项 | 当前状态 | 证据 |
|----|----------|------|
| PF/FF/PP 分类 | ADR012 策略层冻结；PF/FF active，PP 在 v0.2 曾写 inactive | FREEZE v0.2 vs ADR027 能力扩展（张力） |
| 力交换 | G-MIG-1 已验证；**默认仍 legacy emit**（`proto_bond_emit_via_result=0`） | ADR023；ADR_INDEX |
| C2 端点 | M1/M2/M3a PASS；M3b/c FAIL → verdict **marginal** | `C2_Mechanical_Endpoint_Evidence.md` |

### Projection
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 定位 | 实验/论文策略线；**≠ 产品默认替换 Proxy** | `ADR027_BR2_Projection_vs_Proxy_Compare.md` |
| 基线物理验收 | **M1 PASS / M2 FAIL / M3 INCOMPLETE** | `ADR027_BR2_Projection_Baseline_Physical_Acceptance.md` |
| 能力链 | P4–P5 CLOSED（概念证据）；产品集成 Pending | ProgressTracker；Capability Chain Closed |

### Proxy
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 产品默认 | **仍为 Proxy** | Compare 文档；ProgressTracker「default Proxy」 |
| Identity | Host Tet Search 冻结；`sphere_classify` 禁止为“更架构”而改 | FREEZE_GENERATOR_IDENTITY |
| 策略 A | 全盘 Proxy 验收树：A1 PASS；A2–A6 未开 | `ADR027_BR2_StrategyA_Acceptance.md` |

### Contact
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 板接触加载 | ADR015/016 Frozen；默认 Rigid Plate | BR2_Definition；ADR016 |
| 球–球 soft contact | 能力 PASS；默认未进产品 BR2 | PP State / CAP 链 |
| Round2 Coverage | Candidate B Selected；物理 PASS 未触发 v1.2 | Round2_Strategy_* |

### Packing
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 架构原则 | ADR004 倾向 random | 根 ADR004 |
| 生产实际 | SC / Global regular 为主 | Diagnosis；CasePackage |
| RSA | 几何可 PASS；固定 gap_tol 下常 **CONTACT 建键=0** | Phase C Density / RA |
| BPM_Packed | packing+census A/B/B.1 PASS；Stage C 悬臂 FAIL | `Bond_PB_BPM_Packed/report/` |

### Fracture
| 项 | 当前状态 | 证据 |
|----|----------|------|
| 定义 | Layer3 = **观测**，非 Fracture Validation PASS | `BR2_Fracture_Definition.md` |
| 管线 | Phase2/3 Observation COMPLETE（多 run） | `BR2_F`、BPM Layer3 族 |
| 物理验收 | 峰载/裂纹角/实验强度 **未作硬 PASS** | 定义 Out of Scope；各报告脚注 |

---

## B. 所有冻结项

| # | 冻结内容 | 依据/文档 | 代码是否仍一致 | 下一阶段是否允许修改 |
|---|----------|-----------|----------------|----------------------|
| 1 | Generator = Global | FREEZE_GENERATOR；FREEZE v0.2；ADR010 | 基本一致（主路径 Global）；Strip=Legacy | **否**（架构层） |
| 2 | Identity = Host Tet / classify 不改 | FREEZE_GENERATOR；ADR011 | 一致（未发现推翻 classify 的冻结声明） | **否** |
| 3 | Interaction 策略层（v0.2: PP inactive; PF/FF） | FREEZE v0.2；ADR012 | **部分漂移**：ADR027 已引入 PP Contact 能力；产品默认仍常 NEVER | 能力可扩；**产品默认切换需显式决策** |
| 4 | Solver ADR005 | FREEZE v0.2 | 未发现推翻证据 | **否** |
| 5 | Architecture Freeze v1.1（ADR017–021 原则 + VS 证据） | ADR_INDEX；VS-1.* | 原则层 Closed | **否**（无新否证） |
| 6 | ADR015/016 加载栈 | BR2_Definition；ADR016 | 板加载主路径一致 | **否**（勿为观测改 Contact） |
| 7 | BR2 Elastic Definition + Acceptance PASS | `BR2_Definition.md`；`Result/BR2/` | 弹性基线 Result 仍在；**当前 fracture driver SPACING 已与旧 Case 不一致**（见 CONFLICT） | 定义 **否**；参数工作点见下 |
| 8 | BR2 Fracture Definition（观测非验证） | `BR2_Fracture_Definition.md` | 报告仍按此分类 | **否**（定义） |
| 9 | ObservationSpec / ε_R 等 | `BR2_ObservationSpec.md` | UNKNOWN（未逐条对照实现） | 原则上 **否** |
| 10 | ADR022/023 Interaction 证据链 COMPLETE | ADR022/023；ProgressTracker M11 | G-MIG-1 默认 OFF 与文档一致 | **否**（勿扩该链） |
| 11 | ADR024/025/026/027 路线冻结 | 各 ADR | 路线一致；实现多路径并存 | 路线 **否**；阶段实现按令 |
| 12 | Round2 Candidate B（Coverage） | Round2_Strategy_* | 选定 B；≠ ADR027 策略 B | **否**（名称勿混） |
| 13 | Projection vs Proxy：条件一致、默认 Proxy | Compare + ProgressTracker | 产品默认仍 Proxy | **禁止** kn 凑峰 / 删 Proxy / 改默认 |
| 14 | Projection Baseline：M1/M2/M3 结论 | Baseline Physical Acceptance | 结论归档 | 基线参照 **否**；后续新 run 另记 |
| 15 | Strategy A/B 论文并列；A 验收树顺序 | Two_Strategies；StrategyA_Acceptance | A1 已执行；A2+未开 | 树顺序 **否**；A3 标定是树内步骤 |
| 16 | C2 Mechanical Endpoint marginal | C2_Evidence | 证据冻结 | **禁止**为追 M3 改离散 |
| 17 | Cantilever V1 Overlay：C0_VERIFIED≈5.9%；BAND_HALF=0.0125；kn_scale=1 | VERIF_Cantilever | **磁盘 `Result/C0` 已被 V2 gap 重跑覆盖** → tip_rel≈43.5，C0_VERIFIED=NO | V1 文档冻结 **否改写**；磁盘 Result **不得当作 V1 冻结证据** |
| 18 | C2A Failure Mode PASS（FF 先断） | VERIF；`Result/C2_*` | 文档称 PASS；未在本审计重跑 | 失败模式门 **否**（非材料强度） |
| 19 | P4 closed claim：NOT params calibrated | ProgressTracker | 声明有效 | **是**（标定本身未冻结为“已完成”） |
| 20 | BPM_Packed：geom + B.1 scales | `geom_freeze.txt`；`stageB1_calib.txt` | Stage C 仍 FAIL | packing/A/B.1 几何与尺度 **可引用**；**不得**宣称端力悬臂已过 |
| 21 | CasePackage 工作点 kn=E·sp, ks=0, R=sp/2 | BR2_CasePackage（文档层） | **SPACING：文档/旧 BR2_F=0.005；当前 `driver_br2_fracture.c`=0.004** | 配方形式可保留；**数值分辨率 CONFLICT** |
| 22 | Ft=50（管线）/ Ft=500（PureDEM 诊断） | 多报告 “not calibration” | 代码按宏分支：默认 50；L3PP_PHYS=500 | **数值非材料冻结**；语义冻结为“非标定” |

---

## C. BR2 状态

### 定义
- **弹性 BR2**（Accepted Frozen）：同几何+ADR015 下 Layer1 数值 + Layer2 反力/传力连续性。  
- **断裂 BR2**：Layer3 **观测**；峰载/裂纹角/实验强度 **非硬 PASS**。

### 几何
- 巴西盘 `disk_br15.msh`，Rd≈0.05。  
- 历史弹性基线：`spheres=311, proxy=206, free=105, bonds=566`（`Result/BR2`）。  
- 后续 G0/BPM/Projection/Strip/PureDEM：**几何与球数已多版本分叉**，不可混引。

### 加载
- ADR015 Rigid Plate + ADR016 位移控制。  
- 振幅：弹性/旧 F 常见 U_MAX=5e-4；G0/BPM 常见 3e-3；Projection 基线 2.5e-3。

### 材料目标
- 连续体假设常见：E=60 GPa，ν=0.20，ρ=2000。  
- CAL 族曾写目标 σ_t≈6.9e6、E≈6.8–6.9e10；**未闭合**。  
- kn 配方：`kn=E·SPACING`；ks 巴西主线多为 0。

### 当前最佳结果（分层，无单一“全 PASS”）
| 层级 | Run | 说明 |
|------|-----|------|
| 弹性硬 PASS | `Result/BR2/` | VERDICT=PASS（2026-07-23/24） |
| Projection 架构 | PA / Product_Trial / PhaseS 等 | M1 类：DEM 内断、iface=0；**未宣称 M2** |
| 断裂观测管线 | `BR2_F` 及 BPM Layer3 COMPLETE 族 | Observation Complete ≠ Validation PASS |
| 研究前沿（非硬 PASS） | `BR2_BPM_L3XBC_PUREDEM_Rbase_band035_m1_brk_*`；fulldisk 对照 | 覆盖更好；首裂仍非盘心 |

### 已 PASS
- BR2 Elastic（`Result/BR2`）  
- Projection 架构子集（M1）  
- Projection vs Proxy 研究关闭门（条件一致）  
- 大量 BPM Layer3 **观测** COMPLETE  
- Strategy A：**A1 几何** PASS  

### 已 FAIL（关键，含后续是否修正）
| 失败 | 后续 |
|------|------|
| 早期 BR2_A / Target / NoBC 传力 | 被 ADR015 真 BR2 替代 |
| Proxy Strip_F：PF 界面先裂（裂纹叙事） | Projection NEVER 修正**机制**；产品默认仍 Proxy |
| Projection M2 中心萌生 | Phase B/C 归因；**未修正到 PASS** |
| Phase C packing 多案破坏架构 | 识别问题；未一次修好 |
| AF/AR 大量 overall FAIL（T1 no_Proxy 等） | 未收敛为 M2 PASS |
| BPM 早期 L3A/ARC/SYM | 后续 XBC/PUREDEM 改进观测链路，**未改中心萌生** |
| band035_m0 部分 seed L3_all FAIL | m1 覆盖改善；**首裂区位共识未变** |
| CAL：E_model≪目标；断点仍靠板 | **未闭合** |

### first break / crack location
| 路径 | 共识 |
|------|------|
| Proxy Strip | PF interface 先裂 |
| Projection 基线 | DEM 内，但 r/Rd≈0.71（加载端邻域） |
| PureDEM band035 / fulldisk | \|y\|/Rd 多在 ~0.67–0.93（polar/mid）；**core 首裂≈0** |
| 例：fulldisk_m1_brk_s20260823u | first_break ≈ (-0.00127, 0.0429) — 近极区 |

### 当前主要矛盾
**传力/架构/观测可验收，巴西“盘心拉伸萌生 + 宏观强度”不可验收。**  
证据：Elastic PASS 不覆盖裂纹；M1 PASS+M2 FAIL；Phase B 显示慢载/大 kn 不解决中心萌生；band035 多种子 near_center=0；CAL E 与强度未闭合。

---

## D. Cantilever 状态

### 几何
- 梁 L=1，截面常见 W=H=0.01；共生条带 `BAND_HALF=0.0125`（V1 冻结）。  
- 网格：V1 Overlay vs V2 gap（ADR026）——**必须分本记账**。

### FEM baseline
- Pure FEM 同网格为 C0-L1 主尺子；EB 仅趋势。  
- F1/F2/ADR025_F1 有基础 PASS 记录。

### 当前 Symbiotic baseline（两本账）
| 账本 | tip 相对 Pure FEM | 状态 |
|------|-------------------|------|
| **V1 Overlay 文档冻结** | e_tip≈**5.9%** | `C0_VERIFIED=YES`（历史标定） |
| **磁盘当前 `Result/C0_Cantilever_Strip`** | tip_rel≈**43.5** | L1 FAIL；`C0_VERIFIED=NO`（V2 gap 重跑覆盖） |

### 位移误差
- V1 冻结叙事：≈5.9%。  
- 磁盘当前：≈4350% 量级相对误差（rel=43.5），**不可当作冻结成功证据**。

### PASS/FAIL
| 项 | 状态 |
|----|------|
| C0-L0 框架 | PASS（两本均可） |
| C0-L1 / C0_VERIFIED | 文档 YES / 磁盘 NO |
| C2A FF 先断 | 文档 PASS |
| Bond_PB_BPM_Packed Stage C | **FAIL**（tip≈0，err_EB≈1，QS FAIL） |
| Bond_PB SC 端力悬臂 | 相对 EB 仍大幅偏刚（另一极端） |

### 当前主要矛盾
1. **V1 冻结成功 vs V2 磁盘失败** 同名 Result 易误用。  
2. **BPM_Packed：微观刚度比已标定，端力悬臂动力学/传力未通**（非简单再乘 kn）。  
3. 线性 tet 相对 EB 锁死，EB 不可作硬验收。

---

## E. DEM 材料参数状态

对每个参数给出五层：文档规定 / 代码默认 / 当前主 driver 运行值 / 历史实验值 / 宏观标定？ + 标签。

### kn
| 层 | 值 |
|----|-----|
| 文档规定 | 配方 `kn=E·sp`（CasePackage；Projection 基线） |
| 代码默认 | interaction draft 可出现 1e3；bond_create 不内置材料 kn |
| 主 driver | `driver_br2_fracture.c`：`kn=E*SPACING`，**SPACING=0.004 → kn=2.4e8** |
| 历史实验 | 旧 BR2_F/Bond_PB 常 sp=0.005 → kn=3e8；CAL 固定 2.4e8 |
| 宏观标定 | **否**（配方冻结；幅值未对实验峰值标定） |
| **标签** | **[FROZEN]** 配方；幅值 **[CALIBRATABLE]**；相对文档 sp **[CONFLICT]** |

### ks
| 层 | 值 |
|----|-----|
| 文档规定 | 巴西/Projection：**ks=0**；Strategy A A3 才计划开 ks |
| 代码默认 | draft 常 0 |
| 主 driver BR2 | **ks=0** |
| Bond_PB | `ks=kn/(2(1+ν))` 或 PB 公式 |
| 历史 | 桥接扫描低 ks/kn |
| 宏观标定 | **否** |
| **标签** | BR2 **[FROZEN]=0**；标定线 **[CALIBRATABLE]** |

### Ft
| 层 | 值 |
|----|-----|
| 文档规定 | 管线启用；**非材料标定**；Projection 固定参常 50 |
| 代码默认 | bond_create→0（不破） |
| 主 driver | 默认 `FT_BREAK=50`；`BR2_BPM_L3PP_PHYS`→**500**；弹性 immortal→1e12 |
| 历史 | 50 / 500 / 5e3 / 100–2000 扫描 |
| 宏观标定 | **否**（报告反复 not calibration） |
| **标签** | **[UNVERIFIED]**（材料）；档位 50↔500 **[CONFLICT]** |

### cohesion (c)
| 层 | 值 |
|----|-----|
| 文档/代码/driver/历史 | **无 Mohr–Coulomb 黏聚参数实现/冻结值** |
| 宏观标定 | 无 |
| **标签** | **[UNVERIFIED]** / 能力 **[FROZEN]=未启用**（UNKNOWN 是否计划引入） |

### friction angle (φ)
| 层 | 值 |
|----|-----|
| 文档/代码 | PP Contact：**No friction**；堆积 O’Hern frictionless |
| 运行值 | 全线无摩擦角参数 |
| 宏观标定 | 无 |
| **标签** | **[FROZEN]=无摩擦**（当前能力边界）；材料 φ **[UNVERIFIED]** |

### particle size
| 层 | 值 |
|----|-----|
| 文档（旧诊断） | R=0.0025（sp=0.005） |
| 代码占位 | `proto_sphere_radius` 可被 driver 覆盖 |
| 主 driver BR2 | **R=0.5*SPACING=0.002**（sp=0.004） |
| Bond_PB / 悬臂 | 常 R=0.0025；BPM_Packed R=0.0008 |
| PureDEM 随机 | R∈[0.0016,0.0024] 等 |
| 宏观标定 | **否**（分辨率） |
| **标签** | **[CALIBRATABLE]**；文档↔代码 **[CONFLICT]** |

### packing density
| 层 | 值 |
|----|-----|
| 文档原则 | ADR004 random |
| 生产 | SC λ≈1 |
| BPM PureDEM | φ_target 常见 **0.84** |
| BPM_Packed | 目标 0.50（census）；早期 S1-2≈0.29 |
| 宏观标定 | 几何门，非 E/Ft 标定 |
| **标签** | **[CALIBRATABLE]**；原则 vs 生产 **[CONFLICT]** |

### bond topology
| 层 | 值 |
|----|-----|
| 文档/头文件 | CONTACT = DEFAULT (frozen) |
| soa 注释 | DISTANCE=default V1 或 CONTACT=V2（表述张力） |
| 主 driver | 非 BPM 段常强制 **DISTANCE** + rcut=1.42·sp；BPM pack **CONTACT** |
| 历史诊断文 | 曾写 BR2_F=CONTACT（相对当前源码 **过期**） |
| 宏观标定 | 否（拓扑策略） |
| **标签** | **[CONFLICT]** |

### contact parameters
| 层 | 值 |
|----|-----|
| 板 kn | `kn_plate=E·sp` |
| PP contact kn | 能力默认常回落 1e3；L3PP 可设 =kn_bond |
| gap_tol | CONTACT 路径数值容差；DISTANCE 下常闲置 |
| 摩擦 | 无 |
| 宏观标定 | **否** |
| **标签** | 板接触架构 **[FROZEN]**；PP contact 数值 **[UNVERIFIED]** |

---

## F. 已经证明的东西（有实验/验收依据）

1. **BR2 弹性物理一致性**可在冻结加载架构下 PASS（`Result/BR2`）。  
2. **加载架构 ADR015/016** 可作为默认板加载基线。  
3. **Global Generator / Identity / 早期 Interaction 符合性**（ADR010–012 + Freeze v0.2）。  
4. **Architecture Freeze v1.1** 集成证据 Closed；Coverage 不足曾导致物理接触失败（VS-1.6），属策略问题非“架构未定义”。  
5. **Interaction 证据链** Phase2A→C3→ADR022→G-MIG-1 Validated。  
6. **断裂观测管线**可记录 first_break / VTK / broken ratio（Layer3 Observation）。  
7. **Projection 可将首裂移出 PF 界面进入 DEM 内部**（M1）；与 Proxy **机制不等价**。  
8. **Capability 链**（Neighbor→Builder→Law→State→PC）概念 PASS；**≠** 产品物理 PASS。  
9. **Strategy A A1**：y-mid SC 全盘对称几何 PASS。  
10. **Cantilever V1 Overlay** 在历史标定下可将 tip 误差压到 ~6%（文档冻结）；**C2A** 可实现 FF 先断。  
11. **BPM_Packed**：随机堆积 + CONTACT + PARALLEL_MIN 下，**微观 EA/GA/EI 比**可用 s_n/s_s/s_b 标到 [0.8,1.2]（B.1 PASS）。  
12. **Phase B 归因**：单纯调 kn / 加载速率 **不能**把 Projection 首裂送到盘心（有 gates 证据）。

---

## G. 尚未证明的东西

### 架构正确
- 产品默认 Proxy 与论文策略 B Projection **长期并存的终局形态**未冻结为单一产品架构。  
- FREEZE v0.2「PP inactive」与 ADR027 PP Contact 能力扩展的最终产品语义未统一。  
- AF/AR 阶段「Projection_no_Proxy」高频失败是否否定某些产品约束：**未结论**。

### 机制存在
- 巴西盘心拉伸主导萌生机制：**未在任何主线 run 上验收通过**。  
- 断裂后球–球接触重生/碎块相互作用：产品路径基本未证明。  
- RSA packing → CONTACT 键网在固定 gap_tol 下稳定建键：能力层有旁路证据，产品路径未闭合。

### 数值稳定
- 长时程/多种子下 PureDEM 峰力与 P–u 通道一致性：部分 run `force_displacement.load≈0`、力在 mapx ledger —— **未证明标定可用的宏观力通道已统一**。  
- BPM_Packed Stage C QS（质量放大）下端力传根：FAIL。

### 物理正确
- Hondros 场（M3 / Strategy A A5）：INCOMPLETE / 未开。  
- 裂纹路径、峰载、巴西抗拉强度匹配实验：未证明。  
- Proxy 场与连续体边界端点等价：C2 M3b/c FAIL。

### 宏观参数正确
- kn/ks 作为弹性匹配终值：Strategy A A3 **未开**；Projection 禁止 kn 凑峰。  
- Ft / c / φ：无材料级闭环。  
- packing density / 粒径作为材料无关分辨率：未完成与宏观量解耦证明。

---

## H. 当前最大问题

**不要给方案；只列根因候选与证据。**

### 根因候选 1 — 加载端/极区应力与配位主导首裂（非单纯 Ft）
- 证据：Projection M2 FAIL（r/Rd≈0.71）；Phase B 慢载无效、大 kn 更外漂；PureDEM band/fulldisk 多种子 near_center≈0；fulldisk 例 y≈0.043。

### 根因候选 2 — 宏观弹性/强度标定链未建立，却用诊断 Ft 解释断裂
- 证据：全报告 “not calibration”；CAL E_model≪目标；A3 未开；P4 claim 明文 NOT params calibrated。

### 根因候选 3 — packing/拓扑与 CONTACT 判据量级错配
- 证据：RSA min_λ≳1 + gap_tol~1e−6·R → 建键 0；SC 面接触则键网存在但各向异性/偏刚；ADR004 random vs 生产 SC。

### 根因候选 4 — 界面定义分裂（Proxy PF vs Projection ATTACH）导致“修裂纹叙事”与“产品默认”脱节
- 证据：Compare 条件一致/机制不等价；产品 default Proxy；Strip_F PF 先裂。

### 根因候选 5 — BPM 微观刚度标定成功 ≠ 端力动力学传力成功
- 证据：B.1 PASS vs Stage C tip≈0、react_err=1、力困 tip 层（xforce 诊断）。

### 根因候选 6 — 文档冻结与代码/Result 漂移造成“假基线”
- 证据：SPACING 0.005↔0.004；bond_policy CONTACT↔DISTANCE；C0 文档 5.9% vs 磁盘 43.5；Diagnosis 文过期描述。

**当前最大问题（账本表述）：**  
在架构/观测多门已绿的情况下，**仍缺少一条“宏观参数正确 → 盘心萌生可复现”的证据链**；同时存在多处 **冻结文档与现行代码/Result 不一致**，若不先钉死基线，下一阶段标定会被误判为“调参问题”。

---

## I. DEM 标定前置条件（详见 `calibration_readiness.md`）

**结论：尚不具备开始完整链 `E/ν → tensile → compression/shear → Brazilian` 的充分条件。**

可局部具备的仅是：连续体 E/ν **假设已写死**；BPM_Packed 有微观刚度比标定器；Strategy A 树把 A3 放在 A2 之后。  
阻塞：A2 未开；力通道/中心萌生未闭合；参数 CONFLICT 未清理；c/φ 能力未定义。

---

## J. 冻结基线表

见同目录 `frozen_baseline.md`。

---

## 审计方法备注

- Result 目录约 535 个实验文件夹；BR2* 约 387 个。本报告对关键失败→修正链做了抽样与族级汇总，**不声称穷尽每一个 seed 的数值**。  
- 对未打开的单次 CSV 细项标为 UNKNOWN，不以记忆补全。  
- 本审计不产生修改方案；任何“下一阶段动作”仅出现在 readiness 的条件判断中。
