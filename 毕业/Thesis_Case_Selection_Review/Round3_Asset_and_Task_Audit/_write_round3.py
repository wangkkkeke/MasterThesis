# -*- coding: utf-8 -*-
"""Generate Round3 read-only audit deliverables. Does not touch INP/source/OUT."""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CARDS = ROOT / "02_候选算例验证任务卡"
CARDS.mkdir(parents=True, exist_ok=True)


def w(path: Path, body: str) -> None:
    path.write_text(body.strip() + "\n", encoding="utf-8")
    print("wrote", path.relative_to(ROOT), path.stat().st_size)


# =============================================================================
w(
    ROOT / "01_双线程序资产索引.md",
    r"""
# 01 双线程序资产索引（Round 3）

> 只读核查。路径相对 `D:\WK\毕业\`，除非另行标明。  
> 标签：【程序事实】【技术判断】【待核实】【原文事实】  
> 状态：`已有证据` / `已有模型、待验证` / `需修改后验证` / `暂不可验证`  
> **严禁**把“有 INP”写成“已验证”。MultiFracS 不列第二程序线。

---

## 0. 模型类型缩写

| 代号 | 含义 |
|---|---|
| PFEM | 纯 FEM |
| PDEM | 纯 DEM |
| SYM | FEM–DEM 预分区共生 |
| ADAPT | 含 femtodem / 自适应转换意图 |
| CAL | 通道标定 / 就位 / smoke，非正式验收 |
| EXP | 探索探针，设计上禁止当正式 PASS |

---

## 1. Li2023 悬臂（结构响应）

### 1.1 FEM–DEM（团队版）

| 项 | 内容 | 标签 |
|---|---|---|
| 代表 INP | `Algorithm/20221021 团队版/cantilever_quasistatic_C1.inp`（另有 C2/C3、`*_uncal`、`lsdyna_悬臂梁复现/` 副本） | 【程序事实】 |
| 纯 FEM 对照 | `cantilever_fe_quasistatic_C1.inp` 等大量 `cantilever_fe_*` | 【程序事实】 |
| 模型类型 | **SYM 意图**：Volume1/2/3 + `*Material=fem_left/dem_mid/fem_right` + `*MaterialSph=dem_mid`；**文件内未见** `*ParticleElement` 显式块 | 【程序事实】 |
| 几何 | 团队梁约 **450×40×40 mm** 量级（SENDB 适配文对照），**≠** Li2023 的 20×2×2 mm | 【程序事实】/【原文事实】 |
| 材料（INP 摘录） | 连续体行含 ρ≈2300、E≈1.5e8 量级等；`MaterialSph` 另给 kn 等 | 【程序事实】读入 |
| 加载/监测 | `*SForceBoundary=load`；`*MonitorNode=tip/fix`；`*DampNode` | 【程序事实】 |
| OUT | `out-cantilever_quasistatic_C1/`、`C2/`、`C3/` 及 `*_uncal`；另有大量 `out-cantilever_fe_*` | 【程序事实】 |
| 是否通过 Li2023 目标 | **否**（几何/材料/解析误差门均未按 Li 锁定） | 【技术判断】 |
| 状态 | **需修改后验证**（重建 Li 几何与宏观参后才可对标） | |

### 1.2 Prototype

| 项 | 内容 | 标签 |
|---|---|---|
| 规范 | `Algorithm/Prototype/docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md` | 【程序事实】 |
| 参数表 | `docs/Table4-1_Cantilever_Parameters.md` | 【程序事实】 |
| Result | `Result/C0_Cantilever_Strip/`、`C1_Cantilever_Field/`、`C2_Cantilever_Strip_F/`；另 `Bond_PB_Cantilever_DEM` | 【程序事实】 |
| 模型类型 | SYM Overlay **V1**（文档冻结 e_tip≈5.9%，`C0_VERIFIED=YES`）；V2 gap 磁盘**不得**当 V1 证据 | 【程序事实】state_audit / VERIF |
| 与 Li2023 | 验证的是**本程序共生悬臂**，非 Li 原文几何；可借“结构响应”问题类 | 【技术判断】 |
| 状态 | 对本程序结构链：**已有证据**；对 **Li2023 复现表**：**需修改后验证** | |

---

## 2. Yahya 弹性界面

| 线 | 资产 | 状态 |
|---|---|---|
| FEM–DEM | **未找到** Yahya 几何（0.06×0.01×0.01 m 半 FEM/半 DEM）专用 INP | **暂不可验证**（无模型）【程序事实】检索 |
| Prototype | 无 Yahya 专用驱动；最近似能力：`PHASE4` **B2/B2+** 单轴拉伸标定（非界面两侧位移 0.0039% 门） | **暂不可验证**（对 Yahya 指标）【程序事实】 |

缺：同几何拉伸界面模型、界面两侧位移/反力专用通道约定。

---

## 3. Itasca wave（B 级自跑基准）

| 线 | 资产 | 状态 |
|---|---|---|
| FEM–DEM | **未找到** wave / 应力波跨界面正式 INP（文件名检索无命中） | **暂不可验证**【程序事实】 |
| Prototype | **非 Itasca 几何**：`Result/B3/`（`VERIFICATION_LOCKED.txt`：**PASS/FROZEN**，界面波透射能力门）；`Result/Case_W_Wave/`（`driver_case_w_wave_t10_bpm.c`，wavefront 备注，**非** Itasca B 级验收）；纯 FEM 波 `Result/F3/` PASS | 能力：**已有证据**；Itasca B 级复现：**需修改后验证**（新建几何+冻结三测点） |

文献/手册参数仍见 Round2 `参数卡_Ch4_Itasca_wave.md`。【原文事实】

---

## 4. Itasca settle

| 线 | 资产 | 状态 |
|---|---|---|
| FEM–DEM | `dem_rbts_v0_settle.inp` + `out-dem_rbts_v0_settle/` | **PDEM 沉降/就位**，**不是** PFC–FLAC 耦合沉降 → **暂不可验证**（对 Itasca settle 任务）【程序事实】 |
| Prototype | 未见 Itasca settle 对标驱动 | **暂不可验证** |

---

## 5. Labra 切口梁 / 3D TPB

| 线 | 资产 | 状态 |
|---|---|---|
| FEM–DEM | `2026-11-02-FemDem-团队版/SENDB_beta0_channel_cal_gap0.inp` + `out-SENDB_beta0_channel_cal_gap0/`；`SENDB_beta0_planA_seat.inp`；交接报告 `SENDB_handover_2026-11-12/` | **CAL/就位**，**非正式断裂验收**；无 Labra/Galvez 几何正式 INP | **已有模型、待验证**（通道）/ **暂不可验证**（Labra CMOD）【程序事实】`15_SENDB` |
| Prototype | **未找到** TPB/切口梁正式 Result；Mode I 在 PHASE4 为 deferred | **暂不可验证**【程序事实】检索 |

---

## 6. Cornejo dog-bone 预分区简化

| 线 | 资产 | 状态 |
|---|---|---|
| FEM–DEM | **未找到** dog-bone / 变截面拉伸 INP | **暂不可验证** |
| Prototype | **未找到** dog-bone 驱动/Result | **暂不可验证** |

---

## 7. 巴西劈裂（分线归档）

### 7.1 FEM–DEM（团队版）

| 类 | 路径 | 类型 | 状态 |
|---|---|---|---|
| SYM BCC 主链 | `TRIAL_B1_BCC_phaseopt5.inp`；OUT `out-TRIAL_B1_BCC_phaseopt5/`（及 phaseopt1–4） | SYM：`fem_left` + `*ParticleElement` + `*IFlagTestBD` + Monitor 压板 | **已有模型、待验证**（峰载语义/论文归档口径未在本轮闭合） |
| SYM 早期 | `brazil_symbiotic.inp`；`out-brazil_symbiotic*` 多套 | SYM / 含 smoke | 历史资产；选用须点名 OUT |
| 条带弧 | `6brazil_vstrip_arc_lscirc_r050.inp` + `out-6brazil_*_peak.csv` 等 | 条带类 | 有 peak csv，**不等于** S5 门 |
| ADAPT | `brazil_adaptive.inp` / `_opt.inp` | ADAPT 意图 | 非本轮主证据 |
| PFEM | `brazil_fe.inp` | PFEM | 对照 |

### 7.2 Prototype

| 项 | 路径 | 状态 |
|---|---|---|
| 冻结 OUT | `Algorithm/Prototype/Result/S5_IRAZU51_L/` | **已有证据** |
| 指标 | `report/s5_compare.csv`：`S5_relative_error≈5.0585e-02`，`S5_le_20pct=PASS`，`status=PROMOTED` | 【程序事实】 |
| 规范 | `docs/VERIF_S5_Irazu51_PackSoft_Equivalence.md`；`VERIF_S5_Comparison_Metric.md` | 【程序事实】 |
| Strip 正式断裂链 | `Result/BR2_D3_STRIP_FRAC_IRAZU51_L/`（S5 对照用 Strip 峰；贯通/峰后另册） | 【程序事实】 |
| PureDEM | `Result/BR2_IRAZU_PUREDEM/` 等 | 【程序事实】 |

**禁止**用 Prototype 5.06% 填团队版表。

---

## 8. 滚刀破岩

| 类 | 代表路径 | 类型 | 状态 |
|---|---|---|---|
| PFEM 刀+岩 | `disc_cutter_roll.inp`（无 ParticleElement） | PFEM | 非正式共生验证 |
| PDEM 正式族 | `disc_cutter_roll_dem_formal_100k_st158.inp`；`out-disc_cutter_roll_dem_formal_100k_st158/`；`*_health.txt` | **PDEM** + 刀 Monitor | **已有证据**（纯 DEM 切削力窗，非正式 FEM–DEM 论文门） |
| SYM 族 | `disc_cutter_roll_sym_iface2_e104_100k_st158.inp` 等；`out-disc_cutter_roll_sym*`；health 定义 `Fn=Fy`，`CC_not_primary` | **SYM**（ParticleElement / MaterialSph + FEM 基础） | **已有模型、待验证**（工程力窗有；对标 Labra/CSM 实验与论文验收门未闭合） |
| Prototype Formal | `B5_CUTTER_VERIFICATION_DESIGN.md`：**Formal BLOCKED** | 设计冻结 | **暂不可验证**（正式） |
| Prototype EXP | `Result/B5E_E0_*` … `B5E_E3_*`；`B5E_E2_sym_indent` | EXP 压入，非滚动 LCM | **已有证据（探索）**；**不得**当正式 PASS |

详见 `04_滚刀破岩专项审查.md`。

---

## 9. Labra/Galvez 混合型断裂

| 线 | 资产 | 状态 |
|---|---|---|
| 文献 | Labra 2012 §5.2.3 Fig.5.9；Galvez 实验包络；材料 E=30 GPa, ν=0.2, σc=60, σt=3 MPa；重叠 14 mm | 【原文事实】Round2 摘录 |
| FEM–DEM / Prototype | **无**对应正式 INP/Result | **暂不可验证** |

SENDB β=0 通道**不能**冒充 Galvez 混合型。

---

## 10. 文献对照（不进冻结）

| 算例 | 双线资产 | 状态 |
|---|---|---|
| Yahya Kalthoff | 无本地模型 | 文献对照；**暂不可验证** |

---

## 11. 索引总览（双列状态）

| 候选 | FEM–DEM | Prototype |
|---|---|---|
| Li2023 悬臂 | 需修改后验证 | 需修改后验证（本程序悬臂已有证据≠Li 复现） |
| Yahya 界面 | 暂不可验证 | 暂不可验证 |
| Itasca wave | 暂不可验证 | 需修改后验证（B3 能力已有≠Itasca） |
| Itasca settle | 暂不可验证 | 暂不可验证 |
| Labra TPB | 暂不可验证（SENDB=CAL） | 暂不可验证 |
| Cornejo dog-bone | 暂不可验证 | 暂不可验证 |
| 巴西 | 已有模型、待验证 | **已有证据**（S5） |
| 滚刀 | SYM/PDEM 已有模型、待验证 | Formal 暂不可验证；EXP 已有 |
| Galvez 混合型 | 暂不可验证 | 暂不可验证 |
""",
)

# ---- task cards ----
cards = {
    "TC_Ch4_Li2023.md": r"""
# 验证任务卡｜Ch4 Li2023 悬臂

## 1. 研究目的与物理问题
验证 FEM–DEM 预分区共生模型在**准静态/低频结构响应**上的整体正确性（端挠度、变形路径）。

## 2. 原文身份与参数
见 Round2 `参数卡_Ch4_Li2023.md`：L=20 mm，B=H=2 mm，DEM 中部 6 mm；ρ/E/ν；P0=1 N；端挠度误差 0.55% 等。【原文事实】

## 3. FEM–DEM 实现方式
现有：`cantilever_quasistatic_C*.inp`（Volume 三分区 + MaterialSph）。  
**需**按 Li 几何/材料重建；现模型尺寸与材料**不是** Li。【程序事实】

## 4. Prototype 实现方式
现有：C0/C1/C2 Overlay 共生悬臂链（VERIF 文档）。  
对 Li：新建或改参到 Li 宏观几何，或明确只做“问题类对照”不进 Li 复现表。【程序事实】/【技术判断】

## 5. 共有宏观验收指标
端挠度相对解析解/纯 FEM 误差；反力；变形分布。

## 6. 独有指标
- FEM–DEM：Monitor tip vs fix 力平衡；MaterialSph/分区界面力。  
- Prototype：Proxy/PF-FF 连续性；相对 Pure FEM Overlay 的 e_tip。

## 7. 参照
Li 解析挠度；可选纯 FEM。

## 8. 已有证据
团队版与 Prototype 均有**非 Li 几何**悬臂可运行证据；Prototype V1 e_tip≈5.9% 文档冻结。【程序事实】

## 9. 未解决问题
Li 专用模型缺失；若加界面专项，与 Yahya 是否重叠。

## 10. 不能声称
复现 Li 的 LM 算法；用现有 450 mm 梁数字充当 Li 0.55% 误差。
""",
    "TC_Ch4_Yahya_interface.md": r"""
# 验证任务卡｜Ch4 Yahya 弹性界面（替换项）

## 1. 目的
局部界面位移连续性与反力传递。

## 2. 原文
Round2 `参数卡_Ch4_Yahya2024_interface.md`。【原文事实】

## 3–4. 双线实现
**均无**专用模型。【程序事实】

## 5–6. 指标
共有：界面两侧位移相对误差、反力偏差。独有：各线耦合机制证据。

## 7. 参照
Yahya Table1–2；纯 FEM/DEM 反力。

## 8–10. 证据/缺口/禁称
无运行证据。不能声称复现 Lagrange 边–边。升格条件见 `10_双线适用性矩阵.md`。
""",
    "TC_Ch4_Itasca_wave.md": r"""
# 验证任务卡｜Ch4 Itasca wave（B 级）

## 1. 目的
动态信息跨 FEM–DEM 界面的到时、幅值、相位与虚假反射。

## 2. 原文/手册
Round2 `参数卡_Ch4_Itasca_wave.md`：ρ=2700，E=75e9，ν=0.25，wfreq/wpeak 等。【原文事实】

## 3. FEM–DEM
**无** wave INP → 新建柱/梁预分区 + 自定三测点。【程序事实】

## 4. Prototype
B3：**界面波透射能力 PASS**（非 Itasca 几何）。Case_W_Wave：有 VTK/Uz_xt，**非正式 Itasca B 级门**。F3：纯 FEM 波速 PASS。【程序事实】

## 5. 共有指标
到时；入射/反射/透射幅值；相位；界面两侧速度。测点规则见本目录上级 `00`/`05` 与下文 P3。

## 6. 独有
各线界面实现下的反射特征。

## 7. 参照
解析杆波速；纯连续解；手册仅 B 级参考。

## 8. 已有证据
Prototype 波**能力**已有；Itasca 几何自跑**尚未**。

## 9–10. 缺口/禁称
团队版无模型。禁止称“手册 A 级复现”；禁止用 B3 数字填 Itasca 表。
""",
    "TC_Ch4_Itasca_settle.md": r"""
# 验证任务卡｜Ch4 Itasca settle

## 1–2. 目的/原文
重力沉降耦合；Round2 settle 卡；几何未齐。【原文事实】/【待核实】

## 3–4. 双线
团队 `dem_rbts_v0_settle*`=PDEM 就位，**非**本任务。Prototype 无对标资产。【程序事实】

## 5–10. 状态
**暂不可验证**。不建议进第四章主链（互补增量弱）。
""",
    "TC_Ch5_Labra_TPB.md": r"""
# 验证任务卡｜Ch5 Labra 切口梁 / 3D TPB

## 1. 目的
弯曲断裂、CMOD、峰后软化（预分区共生破坏）。

## 2. 原文
Labra 2012：混合型 Fig.5.9；3D TPB E=20 GPa, ν=0.2, σt=2.4 MPa，v=2 mm/s。【原文事实】Round2 Labra 卡

## 3. FEM–DEM
SENDB β=0：**CAL/就位**，非 Labra/CMOD 验收。【程序事实】

## 4. Prototype
无 TPB Result。【程序事实】

## 5–6. 指标
共有：P–δ、峰载、裂纹路径、目标 CMOD。独有：各线断键/界面。

## 7. 参照
Labra 图；Galvez 包络（混合型另卡）。

## 8–10. 证据/禁称
无正式断裂证据。不能把 SENDB 通道标定写成三点弯验证通过。
""",
    "TC_Ch5_Cornejo_dogbone.md": r"""
# 验证任务卡｜Ch5 Cornejo dog-bone 预分区简化

## 1. 目的
变截面拉伸局部化；指标对标、机制≠原文自适应。

## 2. 原文
E=35 GPa, ν=0.2, ft=1.5 MPa, Gf=30 J/m²；厚 0.2 m；腰宽【待核实】。【原文事实】

## 3–4. 双线
均无模型 → **暂不可验证**。【程序事实】

## 5–6. 指标
P–δ、峰载≈Area×ft、裂纹在颈缩区；敏感性见 P3。

## 7–10. 禁称
自适应转换、自动识别裂纹、预分区≡自适应。无证据前不升格。
""",
    "TC_Ch5_Brazil.md": r"""
# 验证任务卡｜Ch5 巴西劈裂（分线）

## 1. 目的
间接拉伸 + 条带共生破坏；与第五章其他机制互补（不堆第二个 BTS 文献）。

## 2. 几何材料
Prototype S5：Rd=0.0255 m, t=0.026 m, E=15 GPa, ν=0.24, ft=1.5 MPa（IRAZU）。【程序事实】VERIF_S5  
团队版：TRIAL_B1 等自有材料行（如历史 E=8e9 量级出现于审查文）——**不得混表**。【程序事实】/【技术判断】

## 3. FEM–DEM
`TRIAL_B1_BCC_phaseopt5.inp` + `out-TRIAL_B1_BCC_phaseopt5/`；Monitor/`IFlagTestBD`。【程序事实】  
状态：**已有模型、待验证**（归档峰载与破坏模式口径）。

## 4. Prototype
`Result/S5_IRAZU51_L/`；相对误差 ≈5.06% PASS。【程序事实】  
状态：**已有证据**。

## 5. 共有宏观指标
峰载；劈裂模式（须分线各自报告）。

## 6. 独有
团队：BD Fy vs Monitor 语义。Prototype：Strip vs PureDEM 对等软化门。

## 7–10. 禁称
一线结果填另一线；“已验证巴西”不区分程序线。
""",
    "TC_Ch5_Cutter.md": r"""
# 验证任务卡｜Ch5 滚刀破岩

## 1. 目的
工程切削破坏；FN/FR（及 CC 若定义）与破碎形貌。

## 2. 文献
Labra LCM/滚刀参数表 Round2 **未齐** → 停止猜参。【待核实】/【原文事实】缺表

## 3. FEM–DEM
- PDEM：`disc_cutter_roll_dem_formal_*` + health（Fn=Fy 等）→ 纯 DEM 切削证据。  
- SYM：`disc_cutter_roll_sym_iface2_e104_100k_st158.inp` + OUT/health → **已有模型、待验证**。  
- `disc_cutter_roll.inp`=PFEM，非共生验证。【程序事实】

## 4. Prototype
Formal B5 **BLOCKED**；`B5E_*` 压入探索 ≠ 滚动 LCM 正式验收。【程序事实】

## 5–6. 指标
共有目标（若升格）：FN、FR 时程/均值；破碎区。独有：SYM 界面；Prototype Proxy 口袋。

## 7–10. 禁称
纯 DEM 正式模型 ≠ FEM–DEM 共生滚刀已验证；B5E ≠ Formal PASS；CC 在团队 health 中标明非主结果。
""",
    "TC_Ch5_Galvez_mixed.md": r"""
# 验证任务卡｜Ch5 Labra/Galvez 混合型断裂（新增核查）

## 1. 目的
混合型缺口弯；Load–CMOD vs 实验包络。

## 2. 原文身份（不猜参）
- 载体：Labra 2012 论文 §5.2.3，几何取 Galvez et al. 实验【原文事实】  
- Fig.5.9 标注 (mm)：150 / 37.5 / 295 / 10 / 70 / 225 / 75 等；E=30 GPa, ν=0.20, σc=60 MPa, σt=3 MPa  
- FEM 网格约 20 mm；颗粒 0.7 mm；重叠 14 mm；罚函数耦合  
- 验证：Load–CMOD vs Galvez 包络 + Cervera 数值  
- type1 / type2 两种工况【原文事实】摘录  
- 完整 Galvez 原文 DOI/页码、缺口深精确值：【待核实】未在本轮打开 Galvez 原件

## 3–4. 双线
无 INP/Result。【程序事实】

## 5–10. 状态
**暂不可验证**。SENDB≠Galvez。参数未齐处不补二手。
""",
}

for name, body in cards.items():
    w(CARDS / name, body)

w(
    ROOT / "03_S1_S2宏观参数共用表.md",
    r"""
# 03 S1/S2 宏观参数共用表（草稿，不定案、不开算）

> S1：同几何 + 同宏观 E/ν/ρ + **分线** DEM 微参。  
> S2：同几何宏观，界面实现分写。  
> **禁止**一线峰载/标定填另一线。

---

## A. Li2023（建议 S1）

| 字段 | 共用值（文献） | FEM–DEM 微参 | Prototype 微参 | 标签 |
|---|---|---|---|---|
| 几何 | L=20, B=H=2 mm；DEM 中 6 mm | 团队网格/球径自定 | Overlay/条带自定 | 【原文事实】/【技术判断】 |
| ρ | 1e-3 g/mm³（单材料） | — | — | 【原文事实】 |
| E, ν | 1e3 MPa, 0.2 | kn/kt/… 分线标定 | kn/ks/Ft 分线 | 【原文事实】 |
| 加载 | P0=1 N, t0=1 ms | 时间步/阻尼分线 | 分线 | 【原文事实】 |
| 宏观标定目标 | 端挠度误差（对解析） | 自报 | 自报 | 【技术判断】 |
| 容差（讨论） | 论文自定，如 ≤5% 结构门 | 不得抄另一线 | 不得抄另一线 | 【技术判断】 |
| 独立指标 | — | Monitor 力平衡 | PF/FF 连续性 | |

**现状：** 两线均尚未建成该共用几何 → 表为**目标草稿**。【程序事实】

---

## B. Itasca wave（建议 S1 + B 级测点）

| 字段 | 共用值 | 分线 | 标签 |
|---|---|---|---|
| 宏观 | ρ=2700, E=75e9, ν=0.25 | DEM 微参分线 | 【原文事实】wave_cpl |
| 波源 | wfreq=1, wpeak=1（或等价脉冲定义书面冻结） | 施加方式可分线 | 【原文事实】 |
| 几何 | 【待核实】手册包络；可先归一化柱长 L，截面自洽 | 网格/球径分线 | 【待核实】 |
| 测点 | 见 `05` P3 归一化规则（开算前冻结） | 插值实现分线 | 【技术判断】 |
| 标定目标 | 到时 vs √(E/ρ) 量级；幅值衰减有界 | 自报 | 【技术判断】 |
| 禁止 | 用 Prototype B3 PASS 行填本表数值 | — | 【技术判断】 |

---

## C. Labra TPB / 切口（建议 S1）

| 字段 | 3D TPB（Labra） | 混合型 Galvez（另卡） | 标签 |
|---|---|---|---|
| E, ν, σt | 20 GPa, 0.2, 2.4 MPa | 30 GPa, 0.2, σt=3, σc=60 | 【原文事实】 |
| 加载 | 中顶 2 mm/s | Fig.5.9 P–K | 【原文事实】 |
| 几何 | Fig.5.28【待核实】精确跨距 | Fig.5.9 mm 标注 | 【待核实】/【原文事实】 |
| DEM 微参 | 分线 | 分线 | |
| 宏观目标 | P–δ、CMOD | Load–CMOD vs 包络 | |
| 现状 | 两线无正式模型 | 无模型 | 【程序事实】 |

---

## D. 巴西（不对齐为同一 S1 表）

| 线 | 几何/材料权威 | 峰载证据 |
|---|---|---|
| Prototype | VERIF_S5 IRAZU51 | 5.06% PASS |
| FEM–DEM | TRIAL_B1 自有 INP | 待归档 |

→ **两套独立表**，仅共享“巴西问题类型”叙述。
""",
)

w(
    ROOT / "04_滚刀破岩专项审查.md",
    r"""
# 04 滚刀破岩专项审查

## 1. 结论先行

| 命题 | 判定 | 标签 |
|---|---|---|
| 团队版是否有纯 DEM 滚刀正式模型 | **是**（`disc_cutter_roll_dem_formal_*` + OUT/health） | 【程序事实】 |
| 团队版是否有 FEM–DEM 共生滚刀模型 | **是**（`disc_cutter_roll_sym_*` + ParticleElement/MaterialSph + OUT） | 【程序事实】 |
| 共生滚刀是否已通过论文级验证门 | **否**（有工程力窗/health，无闭合实验对标验收声明） | 【技术判断】 |
| Prototype 是否有正式滚动切削验收 | **否**（B5 Formal BLOCKED） | 【程序事实】 |
| Prototype 是否有切削相关探索 | **是**（B5E 压入/接触，≠滚动 LCM） | 【程序事实】 |

**纯 DEM 正式模型 ≠ FEM–DEM 共生滚刀已验证。**

---

## 2. 团队版资产分层

### 2.1 PFEM
- `Algorithm/20221021 团队版/disc_cutter_roll.inp`：C3D4 岩+刀，**无** ParticleElement → PFEM。【程序事实】

### 2.2 PDEM（代表性）
- INP：`disc_cutter_roll_dem_formal_100k_st158.inp`  
- OUT：`out-disc_cutter_roll_dem_formal_100k_st158/`  
- 旁路：`*_health.txt` / `*_groove.csv`  
- 类型：PDEM + `*MonitorNode=cutter`【程序事实】

### 2.3 SYM（代表性）
- INP：`disc_cutter_roll_sym_iface2_e104_100k_st158.inp`（注释写明 FEM 基础替换下部晶格等）  
- OUT：`out-disc_cutter_roll_sym_iface2_e104_100k_st158/`（及同族）  
- health：`disc_cutter_roll_sym_iface2_e104_100k_st158_health.txt`  
  - **Fn = Fy**；Fx=运动约束力；**CC 非主结果**（`CC_not_primary`）  
  - 给出 Fn_avg/peak、接触窗 Ux 等【程序事实】

### 2.4 生成脚本
- `disc_cutter_roll.inp` 头注释：`disc_cutter_roll.geo / make_inp.py`。【程序事实】  
- 完整 `make_inp.py` 路径以仓库内检索为准；本轮未逐一核验脚本是否仍可复现全部 sym 变体。【待核实】

---

## 3. FN / FR / CC

| 量 | 团队版现有证据 | 待验证 |
|---|---|---|
| **FN** | health 将 **Fn≡Fy**；给出 avg/peak 与接触窗 | 与试验/文献法向力定义是否一致；坐标系是否论文可用 |
| **FR** | health 主表用 **Fx** 作约束/滚动相关力，**未**在摘录中命名为 FR | 是否将 Fx 定义为滚动力 FR；符号与窗口规则 |
| **CC** | 明确 **CC_not_primary**；给出附带比值 | 若论文需要比能耗 CC，须另定定义与验收，现状不足 |

---

## 4. Prototype

| 项 | 内容 |
|---|---|
| 设计 | `B5_CUTTER_VERIFICATION_DESIGN.md`：Formal=BLOCKED（等 B4 kn/ks/Ft） |
| 探索 | `Result/B5E_E0_*` … `E3_*`；E2=`B5E_E2_sym_indent`（共生**压入**） |
| 能力 | 凸圆弧接触、DEM 口袋、Proxy；**非**已验收滚动破岩 |
| FN/FR/CC | Formal 未开；探索结果**禁止**写正式 PASS |

---

## 5. 与 Labra 文献
Round2 滚刀参数卡：**刀几何/岩性表未齐** → 本轮不猜参。团队版模型是**自有工程切削资产**，升格论文算例前须补文献对标或改为“程序工程算例”叙事。【技术判断】
""",
)

w(
    ROOT / "05_未解决问题与证据缺口.md",
    r"""
# 05 未解决问题与证据缺口 + P3 专项书面规则

---

## P3-1 Itasca wave：三监测点归一化规则（不开算）

设耦合柱/梁沿轴向 \(x\in[0,L]\)，界面名义位置 \(x=x_I\)（FEM 区 \(x<x_I\)，DEM 区 \(x>x_I\)；若相反则映射对调）。

| 点 | 归一化坐标（开算前冻结） | 提取量 |
|---|---|---|
| M1 入射 | \(x/L = x_I/L - 0.25\)（夹在 \([0.05, x_I/L-0.05]\)） | \(u\) 或 \(v\) 时程；到时 \(t_{arr}\)；峰幅 |
| M2 界面近场 | FEM 侧 \(x/L = x_I/L - 0.02\) **且** DEM 侧 \(x/L = x_I/L + 0.02\)（成对） | 两侧速度/位移连续性；反射特征 |
| M3 透射 | \(x/L = x_I/L + 0.25\)（夹在 \([x_I/L+0.05, 0.95]\)） | 透射到时、峰幅、相对 M1 相位差 |

**规则：** 坐标写入任务卡后不得事后改点“优化”曲线；截面取轴心线。  
**指标：** \(t_{arr}\)、\(A_{inc}/A_{ref}/A_{tr}\)、\(\Delta\phi\)、界面跳跃。  
**现状：** 团队无模型；Prototype 须新建 Itasca 几何或书面降为“自有波基准非 Itasca”。【技术判断】

---

## P3-2 Cornejo：DEM 分区窄/基准/宽

试件长度方向 \(L_x\)，颈缩中心 \(x_c\)。DEM 区半宽 \(w\)：

| 方案 | 定义（开算前冻结） | 评价值 |
|---|---|---|
| 窄 | \(w = 0.5\,w_0\) | 峰载、峰后、裂纹是否贴界面 |
| 基准 | \(w = w_0\)（取颈缩段特征半长，图读后填数）【待核实】 | 同上 |
| 宽 | \(w = 1.5\,w_0\) | 同上 |

**敏感性门槛（讨论）：** 峰载相对基准变化过大或裂纹系统贴界面偏转 → 不宜作稳定破坏验证。【技术判断】  
**现状：** \(w_0\) 与精确腰宽未图读闭合；两线无模型。【待核实】/【程序事实】

---

## P3-3 巴西路径清单（分线）

### Prototype（已有证据）
- 规范：`Algorithm/Prototype/docs/VERIF_S5_Irazu51_PackSoft_Equivalence.md`  
- 冻结 OUT：`Algorithm/Prototype/Result/S5_IRAZU51_L/`  
- 报告：`.../report/s5_compare.csv`（含 5.06% PASS）  
- Strip：`Result/BR2_D3_STRIP_FRAC_IRAZU51_L/`  
- Driver 名见 VERIF 文：`driver_br2_d3_strip_fracture.c` / `driver_br2_irazu_puredem.c`

### FEM–DEM（已有模型、待验证）
- INP：`Algorithm/20221021 团队版/TRIAL_B1_BCC_phaseopt5.inp`  
- OUT：`Algorithm/20221021 团队版/out-TRIAL_B1_BCC_phaseopt5/`  
- 历史：`brazil_symbiotic.inp`；`out-brazil_symbiotic*`  
- 条带：`6brazil_vstrip_arc_lscirc_r050.inp`；`out-6brazil_*_peak.csv`

---

## P3-4 滚刀缺口
见 `04_滚刀破岩专项审查.md`。核心决策：论文用 **SYM 团队滚刀** 还是等 Prototype B5 Formal；CC 是否放弃。

---

## P3-5 Galvez/Labra 混合型
原文摘录已入任务卡；**缺**本地模型与 Galvez 原件精读。不补猜参。

---

## 其他高优先级缺口
1. Yahya 界面：无双线模型。  
2. Li2023：无双线 Li 几何模型。  
3. Itasca wave：团队无模型；Prototype 非 Itasca 几何。  
4. Labra TPB：SENDB≠正式 TPB。  
5. Cornejo：无模型 + 几何图读。  
6. 输出语义：团队 Monitor/BD Fy 源码级闭合仍依历史审查为有条件。【程序事实】`15_SENDB`
""",
)

w(
    ROOT / "00_Round3总审查报告.md",
    r"""
# 00 Round3 总审查报告：双线程序资产与验证任务核查

**模式：** 研究 / 只读审查  
**日期：** 2026-11-18  
**依据：** Round2 参数卡 + `10_双线适用性矩阵.md`  
**边界：** 未改 INP/源码/OUT；未启动计算；未改 Round2 参数卡；**不定案**章节组合。

证据标签：【原文事实】【程序事实】【技术判断】【待核实】

---

## 1. 一句话结论

文献参数已压缩到候选清单，但**多数候选在两条程序线上仍缺少“目标几何的正式验证证据”**；当前真正形成论文级闭环的主要是 **Prototype 巴西 S5**，以及若干**能力型/工程型**资产（团队悬臂与滚刀 SYM/PDEM、Prototype 悬臂 V1 与 B3 波）。下一步应由研究人员决定：哪些走“改建对标文献”，哪些降为“程序自有基准”。

---

## 2. 双线状态总表

| 候选 | FEM–DEM 状态 | Prototype 状态 | 建议角色（讨论，不定案） |
|---|---|---|---|
| Li2023 悬臂 | 需修改后验证 | 需修改后验证（自有悬臂=已有证据） | 第四章结构优先；先建 S1 几何 |
| Yahya 界面 | 暂不可验证 | 暂不可验证 | 替换项；无模型前不升格 |
| Itasca wave | 暂不可验证 | 需修改后验证（B3 能力≠Itasca） | B 级自跑；先冻结三测点 |
| Itasca settle | 暂不可验证 | 暂不可验证 | 保持次优先/可撤 |
| Labra TPB | 暂不可验证（SENDB=CAL） | 暂不可验证 | 第五章弯曲优先意向；缺正式模型 |
| Cornejo dog-bone | 暂不可验证 | 暂不可验证 | 有条件简化；无模型+敏感性未落地 |
| 巴西 | 已有模型、待验证 | **已有证据** | 分线归档进第五章 |
| 滚刀 | SYM/PDEM 已有模型、待验证 | Formal 暂不可验证；EXP 已有 | 须决策叙事：工程算例 vs 等 B5 |
| Galvez 混合型 | 暂不可验证 | 暂不可验证 | 文献候选；不猜参 |
| Yahya Kalthoff | — | — | 对照，不进冻结 |

---

## 3. 关键程序事实（防误判）

1. **有 INP ≠ 已验证。** 例：SENDB 完整 30 万步仍是通道标定。【程序事实】  
2. **`disc_cutter_roll_dem_*` ≠ 共生验证**；共生看 `*_sym_*`。【程序事实】  
3. **Prototype S5 5.06% 不得填团队巴西表。**【技术判断】  
4. **Prototype B3 波 PASS 不得填 Itasca wave 表。**【技术判断】  
5. **B5E 探索不得当 B5 Formal。**【程序事实】  
6. MultiFracS **不是**第二程序线。【原文事实】D010  

---

## 4. 交付索引

| 文件 | 内容 |
|---|---|
| `01_双线程序资产索引.md` | P0 路径与类型、OUT、缺口 |
| `02_候选算例验证任务卡/` | P1 各候选任务卡 |
| `03_S1_S2宏观参数共用表.md` | P2 Li/wave/Labra 草稿 |
| `04_滚刀破岩专项审查.md` | P3 滚刀 FN/FR/CC |
| `05_未解决问题与证据缺口.md` | P3 测点/分区/巴西路径/缺口 |

---

## 5. 下一轮需要用户/研究人员决策的事项

1. **Li2023：** 两线是否投入改建到文献几何，还是第四章只用“自有悬臂结构响应”叙事？  
2. **Itasca wave：** 坚持 B 级 Itasca 宏观参新建，还是改称 Prototype B3/Case_W 自有波基准？  
3. **Yahya：** 是否立项建界面拉伸模型，或确认 Li 做界面专项后永久降级？  
4. **第五章弯曲：** 优先 Labra/Galvez 新建，还是先把 SENDB 从 CAL 推到正式断裂门？  
5. **滚刀：** 论文采用团队 SYM health 作为工程算例，还是等待 Prototype B5 Formal？CC 是否写入验收？  
6. **Cornejo：** 是否值得先图读几何再建模，或第五章用巴西+弯曲+滚刀即可？  
7. **团队巴西：** 指定哪一个 OUT 作为 FEM–DEM 线归档峰载，并完成与 Monitor 语义说明。  

**本轮不代替上述决策，不定案第四、第五章最终组合。**
""",
)

print("Round3 complete")
