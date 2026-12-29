# Frozen Baseline — 截至 2026-08-26

**用途：** 下一阶段 DEM 材料标定前的唯一引用基线表。  
**规则：** 表中“是否冻结=是”表示**不得在未显式解冻决策前改写声明**；不等于“数值已宏观标定”。

---

## 主表

| 项目 | 当前值/状态 | 来源 | 是否冻结 | 下一阶段是否允许修改 |
|------|-------------|------|----------|----------------------|
| 产品主路径 | Strip + 局部 DEM + **Proxy**（ADR025/D3） | ADR025；ProgressTracker；Projection vs Proxy | 是（产品默认） | **否**（改默认需显式决策） |
| 论文方法表述 | 策略 A（全盘 Proxy）与策略 B（Projection）并列 | ADR027_BR2_Two_Strategies | 是 | 否（表述） |
| Projection 定位 | 实验线；M1 PASS / M2 FAIL / M3 INCOMPLETE | Baseline Physical Acceptance | 是（结论归档） | 新实验可另档；**不得覆写**本基线结论 |
| PureDEM 定位 | S5 对照，非交付主路径 | ProgressTracker；driver | 是（角色） | 否（角色） |
| Generator | Global | FREEZE_GENERATOR；v0.2 | 是 | 否 |
| Identity / classify | Host Tet；classify 不改 | FREEZE_GENERATOR；ADR011 | 是 | 否 |
| Loading | ADR015 Plate + ADR016 v1.0 | BR2_Definition；ADR016 | 是 | 否 |
| Solver / SYNC | ADR005 | FREEZE v0.2 | 是 | 否 |
| BR2 Elastic 验收 | **PASS**（`Result/BR2`） | BR2_Report.md；BR2_Elastic_Acceptance | 是 | 否（结论） |
| BR2 Fracture 定义 | Layer3=观测，非 Validation PASS | BR2_Fracture_Definition | 是 | 否（定义） |
| Architecture v1.1 | Complete / verified baseline | ADR_INDEX | 是 | 否（无新否证） |
| Interaction 证据链 | COMPLETE；G-MIG-1 Validated；emit 默认 OFF | ADR022/023 | 是 | 否（该链） |
| Round2 Coverage | Candidate **B** Selected | Round2_Strategy_* | 是 | 否（选定） |
| Capability 链 | Capability PASS；Product Integration Pending；**NOT calibrated** | ProgressTracker；Capability Chain Closed | 是（claim） | 产品集成另开；**不得**宣称已标定 |
| Strategy A 验收树 | A1 PASS；A2–A6 未开；顺序固定 | StrategyA_Acceptance | 是（树） | A2+按树推进；**不得跳序** |
| C2 Endpoint | marginal；M3b/c FAIL | C2_Evidence | 是 | 否（为追 PASS 改离散） |
| Cantilever V1 Overlay | e_tip≈5.9%；C0_VERIFIED=YES；BAND_HALF=0.0125；kn_scale=1 | VERIF_Cantilever；Calib_C0 | 是（V1 叙事） | **否改写 V1**；V2 另本 |
| 磁盘 `Result/C0` | tip_rel≈43.5；C0_VERIFIED=NO | C0_Report.md（2026 磁盘态） | **否**（非 V1 冻结证据） | 可重跑；**不得覆盖 V1 声明** |
| C2A | FF 先断 PASS | VERIF；C2 Result | 是（失败模式） | 否（当材料强度） |
| E | 60 GPa（算例假设） | CasePackage；drivers | 是（假设） | 材料标定阶段可评估，但需显式 |
| ν | 0.20 | 同上 | 是（假设） | 同上 |
| ρ | 2000 kg/m³ | 同上 | 是（假设） | 通常否 |
| kn 配方 | `kn = E · spacing` | CasePackage；fracture driver | 是（配方） | 幅值标定 **可**；配方改需决策 |
| SPACING（BR2 fracture 源码） | **0.004**（→R=0.002，kn=2.4e8） | `driver_br2_fracture.c` | **冲突中** | 必须先消解冲突再标定 |
| SPACING（旧文档/BR2_F/Bond_PB） | 0.005（→R=0.0025，kn=3e8） | Diagnosis；Bond_PB | 历史 | 勿与 0.004 混用 |
| ks（BR2 主线） | 0 | CasePackage；Projection 基线 | 是（当前主线） | Strategy A A3 **允许**在树内打开 |
| Ft（管线默认） | 50 | FT_BREAK `#else` | 语义冻结=非标定 | 数值 **可标定**；勿当材料终值 |
| Ft（PureDEM/L3PP） | 500 | FT_BREAK L3PP_PHYS | 诊断冻结 | 数值可改；须换档记账 |
| bond_policy 库声明 | CONTACT = DEFAULT frozen | `proto_types.h` | 声明冻结 | 与 driver **冲突**，先审计 |
| bond_policy（br2_fracture 非 BPM） | DISTANCE + rcut=1.42·sp | `driver_br2_fracture.c` | **冲突中** | 标定前必须钉死单一基线 |
| friction / cohesion | 未启用（frictionless） | pp_contact_force；packing 注释 | 是（能力边界） | 引入属新能力，非静默改参 |
| BPM_Packed B.1 scales | s_n=2.84, s_s=1.21, s_b=0.50 | stageB1_calib.txt | 是（该几何上的微观比） | 换 packing 需重标；**≠** 宏观材料 |
| BPM_Packed Stage C | QS FAIL；tip≈0 | stageC_cantilever.txt | 结论归档 | 未解决；允许研究，**不得当 PASS 基线** |
| first_break 共识 | 非盘心（端/极区）；Proxy 路径可 PF 先裂 | Baseline_A；PUREDEM reports；Strip_F | 是（观察共识） | 新证据可更新账本，**不得假装已 PASS** |
| 巴西物理验收 | **未通过** | StrategyA；M2/M3；Fracture Def | 是（否定性冻结） | 仅当 A5+A6 或等价门通过后解冻声称 |

---

## 文档冻结但代码/Result 后来被修改（必须显式）

| 冲突 | 文档冻结侧 | 现行代码/磁盘 | 影响 |
|------|------------|---------------|------|
| SPACING | 0.005（Diagnosis/Case 叙事） | fracture driver **0.004** | kn、R、质量、拓扑尺度全变 |
| bond_policy | CONTACT DEFAULT frozen；旧文 BR2_F=CONTACT | 非 BPM 路径强制 **DISTANCE** | 键拓扑不可混引历史 N_bond |
| Cantilever C0 | V1 e≈5.9% VERIFIED | 磁盘 C0 tip_rel≈43.5 NO | 同名 Result 不可作冻结证据 |
| Ft | Projection/管线 50 | PureDEM 500 | 断裂阈值不可跨档对比 |
| PP inactive (v0.2) | PP inactive | ADR027 PP 能力存在 | 能力≠产品默认，记账须分层 |

---

## 使用纪律（标定前）

1. 引用悬臂弹性成功时，必须写 **V1 Overlay 历史冻结**，并注明磁盘 C0 可能为 V2 重跑。  
2. 引用 BR2 球数/键数时，必须写明 **哪一次 OUT 目录 + SPACING + policy**。  
3. 引用 Ft 时，必须写明 **50 或 500 或其它**，并附 “not calibration”。  
4. 不得用 Capability PASS / Layer3 Observation Complete 代替材料标定 PASS。
