# -*- coding: utf-8 -*-
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def w(name: str, body: str) -> None:
    p = ROOT / name
    p.write_text(body.strip() + "\n", encoding="utf-8")
    print("wrote", name, p.stat().st_size)


w(
    "01_Li2023双线悬臂实施评估.md",
    r"""
# 01 Li2023 悬臂梁双线实施评估

> 研究决策：值得投入改建文献几何。  
> 例外：保留 FEM–DEM 与 Prototype **两条独立验证路线**。  
> 标签：【原文事实】【程序事实】【技术判断】【待核实】

---

## 统一评估表

| 维度 | FEM–DEM | Prototype |
|---|---|---|
| 原文依据 | Li2023：L=20 mm，B=H=2 mm，DEM 中 6 mm；ρ/E/ν；P0；端挠度 0.55% 等（Round2 参数卡）【原文事实】 | 同左 |
| FEM–DEM 几何 | 已有三分区流程，但现梁 **0.45×0.04×0.04 m**（INP 头注释 `cantilever.geo`），**≠** Li【程序事实】`cantilever_quasistatic_C1.inp` L1–2 | 现有 C0 等为自有几何/Overlay，**不得**当 Li 证据【程序事实】VERIF_Cantilever |
| FEM 网格 | 可复用三分区+Gmsh 习惯；需按 mm 级重建 | 需独立建网格/驱动几何 |
| DEM 区域 | `*MaterialSph=dem_mid` + 中区开挖/映射惯例【程序事实】`FemDem_关键词输入格式.md` §7 | CONSTRAINED/FREE 条带 |
| 耦合机制 | 预分区 MaterialSph 传力可表达结构响应；≠ Li 的 LM【技术判断】 | 固结球回传；≠ LM |
| 参数 | 现 INP E≈1.5e8 等 ≠ Li；须改宏观参并重标 DEM 微参【程序事实】 | Table4-1 等为自有参，非 Li |
| INP | 现有流程可生成；**目标 INP 尚未存在** | 需新驱动/配置 |
| 后处理 | `*MonitorNode=tip/fix` 可用；位移场 VTK【程序事实】 | tip/history/VTK |
| 验证依据 | 解析端挠度；可选纯 FEM【原文事实】 | 同宏观指标；证据边界独立 |
| 工作量 | **中**：改 geo/网格尺度 + 材料 + 标定微参 | **中–高**：独立建模，禁止抄 V1 5.9% |
| 主要风险 | mm 级颗粒/网格过细导致 dt 成本；微参标定偏离宏观 E | 与 FEM–DEM 数字不可交叉填表 |
| Prototype 触发 | 本算例**不因** FEM–DEM 失败才开 Prototype；决策要求双线并行 | — |

---

## A. FEM–DEM 路线

### 已有资产（可复用“流程”，不可复用“Li 结果”）
| 资产 | 路径 | 类型 | 说明 |
|---|---|---|---|
| SYM 悬臂 INP | `Algorithm/20221021 团队版/cantilever_quasistatic_C1.inp`（C2/C3） | 预分区 SYM | L=0.45 m；Monitor tip |
| 纯 FE 对照 | `cantilever_fe_quasistatic_C*.inp` | PFEM | 标定柔度比用 |
| OUT | `out-cantilever_quasistatic_C1/` 等 | 已算 | **非** Li 验证 |
| geo 源 | INP 写 `cantilever.geo` | — | 本轮在 `geo/` **未找到** 该文件【程序事实】检索 → 可能丢失或他处；改建时可能需**重建 geo** |

### 与 Li2023 差异（必须改建）
| 项 | 现团队模型 | Li2023 |
|---|---|---|
| 尺度 | 0.45 m 级 | 20 mm |
| 截面 | 40×40 mm | 2×2 mm |
| DEM 段 | 三等分中段约 0.15 m | 中部 6 mm |
| 材料 | E≈1.5e8 量级等 | E=1e3 MPa 等 |
| 指标门 | 未按 0.55% 锁定 | 解析挠度误差 |

### 需重建/修改清单
1. 新建 Li 尺度 `*.geo`（现 geo **未找到**）与网格。  
2. 三分区 ELSET + MaterialSph 中区。  
3. 宏观 ρ/E/ν；端部荷载式与固支。  
4. DEM kn/kt 按宏观柔度重标定（可参考现 C1 标定方法，数值不可照搬）。  
5. Monitor tip 挠度；可选界面两侧位移专项。  
6. 纯 FE 对照同几何。

### 状态标签
**可改建**（流程可复用）→ 目标几何上属 **需新建** geo/INP；完成后进入 **已有模型，待验证**。  
当前对 Li：**无已有证据**。

---

## B. Prototype 路线

### 已有资产
- `docs/VERIF_Cantilever_Symbiotic_C0_C1_C2.md`；`Result/C0_Cantilever_Strip/` 等。  
- V1 Overlay e_tip≈5.9%：**自有验证**，**禁止**写入 Li2023 复现表。【程序事实】

### 需重建
独立 Li 几何（或论文明确“问题类同构、几何不同”则不叫 Li 复现——但本轮决策是**改建文献几何**，故应新建 Li 尺度模型）。

### 与 FEM–DEM 证据边界
| | FEM–DEM | Prototype |
|---|---|---|
| 可共享 | 物理问题、宏观 E/ν/ρ、解析挠度公式、误差定义 | 同左 |
| 不可共享 | 峰/端点数值、微参、界面力细节 | 同左 |
| 各证 | 团队 MaterialSph 分区实现 | 固结球/Proxy 共生实现 |

### 状态
**需新建** Li 目标模型；现有 V1=**已有证据**但仅对自有悬臂。

---

## 主要风险与工作量依据
- 工作量中：流程熟悉，但尺度差两个数量级，geo 源文件缺失加重前置。  
- 风险：显式 dt 与颗粒数；双线微参不同导致“同宏观不同挠度”需在论文中解释为机制差异而非错误。
""",
)

w(
    "02_Itasca_wave实施评估.md",
    r"""
# 02 Itasca wave 实施评估（B 级自跑基准）

> 定位：基于官方模型关键参数的自跑基准；**不声称** Ball–Zone 严格复现。  
> Prototype B3 PASS **不得**代替本算例。

---

## 统一评估表

| 维度 | 核查结论 |
|---|---|
| 原文依据 | 手册 LIT-02 / `wave_cpl.dat`：脉冲 \(\dot U(t)=A/2(1-\cos(2\pi ft))\)；ρ=2700，emod=75e9，ν=0.25，wfreq/wpeak；Ball–Zone **重叠耦合**描述【原文事实】`Round2_ParameterCards/_extract/Itasca_wave.txt`；PDF：`算例文献/gemini文献库/manuals_pdf/LIT-02_Wave_Propagation_PFC_FLAC3D.pdf` |
| `wave.prj` | 本轮在 `D:\WK\毕业` 下 **未找到** `wave.prj`【程序事实】检索 → 几何细节主要靠 dat 公式反推（B 级） |
| FEM–DEM 几何 | **无**现成 wave INP【程序事实】Round3；需新建一维杆式/柱式预分区（或有限重叠带） |
| FEM 网格 | 可新建；长度尺度由 λ=cp/wfreq 等公式可估【原文事实】dat |
| DEM 区域 | 手册为球粘结左侧+区右侧重叠；团队版用 MaterialSph/ParticleElement 表达“一侧 DEM”属 **机制近似**【技术判断】 |
| 耦合机制 | 目标物理：波跨界面。团队版 **非** Ball–Zone；B 级只验收动态指标 |
| 参数 | 宏观齐；监测点坐标须自定（Round3 `05` 归一化规则） |
| INP | 需新建；现流程可生成杆/梁分区 |
| 后处理 | `*MonitorNode` 多点速度/位移；VTK；`zmhis` 能量（Ek 口径须遵守历史审查）【程序事实】/【技术判断】 |
| 验证依据 | 解析 cp；入射/透射到时与幅值；界面反射识别；手册 Fig.1 仅参考 |
| 工作量 | **中–高**（新建模+动态测点约定+假反射诊断） |
| 主要风险 | 预分区界面反射过强；无应力点历史则相位/幅值弱；与 Ball–Zone 重叠长度不可比 |
| Prototype 触发 | 若 FEM–DEM **无法**稳定输出多点速度时程，或界面波被数值噪声淹没且无法改进测点/阻尼 → 再评估 Prototype 自有波柱（仍非 Itasca 复现） |

---

## FEM–DEM 优先路径

1. 从 LIT-02 / dat 固定宏观与脉冲定义（书面冻结）。  
2. 建 FEM|DEM 柱，界面 \(x_I\)；布置 M1/M2/M3（见 Round3 `05`）。  
3. 提取 \(t_{arr}\)、幅值、相位；检查界面两侧速度跳跃与能量异常。  
4. 论文表述：**B 级自跑基准**，机制≠ Ball–Zone。

### 状态
**需新建**。能力上：动态 Monitor **有条件可用**（巴西/悬臂有先例），但 **wave 专项未找到**【程序事实】。  
**无已有证据**（对 Itasca 目标）。

### Prototype 角色
- `Result/B3/` PASS：仅证明 Prototype **能做界面波透射**【程序事实】`VERIFICATION_LOCKED.txt`。  
- `Case_W_Wave`：探索布局，非正式 Itasca 门。  
- 仅当 FEM–DEM 输出/稳定性明确失败时，用 Prototype 做**同宏观 B 级自跑**补充，仍不得填 Ball–Zone 复现。
""",
)

w(
    "03_Cornejo_dogbone实施评估.md",
    r"""
# 03 Cornejo dog-bone 变截面拉伸实施评估

> FEM–DEM **预分区简化**优先；机制 **≠** 原文自适应 FE→DE。

---

## 统一评估表

| 维度 | 结论 |
|---|---|
| 原文依据 | Cornejo 2020 §6.2；E=35 GPa, ν=0.2, ft=1.5 MPa, Gf=30 J/m², φ=32°；厚度 **0.2 m**；左固支右位移；峰载期望 Area×ft；裂纹在颈缩【原文事实】PDF/`Cornejo2020` 摘录 |
| 平面几何 | Fig.16「units in m」——**关键长宽/腰宽仅在图中**；本轮文本提取 **无**闭合数值【原文事实】/【待核实】须读图 |
| 密度 ρ | 本例段落 **未给** 数值【原文事实】→ **原文信息不足**（ρ） |
| FEM–DEM 几何 | **无** dog-bone geo/INP【程序事实】Round3 → **需新建** |
| FEM 网格 | 可建；颈缩区加密 |
| DEM 区域 | 预置颈缩 DEM 口袋；须覆盖预期破坏带 |
| 耦合机制 | 预分区可做拉伸局部化；**不能**声称自适应识别裂纹【技术判断】 |
| 参数 | 强度/模量齐；ρ 缺；DEM 粘结须标定 |
| INP | 现流程可生成，目标文件不存在 |
| 后处理 | 端 Monitor 力–位移；VTK 断键/裂纹；峰载 |
| 验证依据 | 名义 Rmax=Area×ft；原文 Fig.18 曲线（读图）；**无**独立实验表【原文事实】 |
| 工作量 | **中–高**（读图+ρ处理+新建+敏感性） |
| 主要风险 | 预置 DEM 使“破坏位置”不独立；ρ 缺失；分区敏感 |
| Prototype 触发 | 仅当 FEM–DEM **无法**输出可靠 P–δ/峰载或颗粒填充变截面失败；否则不必转 Prototype |

---

## 预分区 vs 原文（必须写入论文）

| | 原文 | 本方案 |
|---|---|---|
| 机制 | 损伤达阈 → 擦除 FE → 生成 DE + 重划分 | 开始前固定 DEM 区 |
| 可验证 | 峰载、路径形态（指标对标） | 同左宏观指标 |
| 不可声称 | — | 复现自适应转换 / 自动找裂纹 |

## 敏感性（窄/基准/宽）
沿用 Round3：\(w=0.5w_0,w_0,1.5w_0\)；评峰载、峰后、是否贴界面开裂。\(w_0\) 待 Fig.16 读图后冻结。【待核实】

## 状态
**需新建** + **原文信息不足**（ρ、平面尺寸读图）。  
FEM–DEM 预分区 **可表达目标物理过程（有条件）**；不因自由度转向 Prototype。
""",
)

w(
    "04_Labra_TPB实施评估.md",
    r"""
# 04 Labra TPB 三点弯曲实施评估

---

## 统一评估表

| 维度 | 结论 |
|---|---|
| 原文依据 | Labra 2012 §5.3.4；E=20 GPa, ν=0.2, σt=2.4 MPa；v=2 mm/s 跨中；Fig.5.28 标注 **450 / 100 / 50 / 50 / 5** 等（mm 量级图注）；对照 Load–δ 与实验/文献曲线 Fig.5.32【原文事实】PDF p.144–146 |
| CMOD | 本 3D TPB 例主曲线为 **Load–Displacement**；CMOD 主要在 Galvez 混合型例【原文事实】 |
| FEM–DEM 几何 | **无** Labra TPB 专用 geo/INP【程序事实】 |
| 可复用雏形 | SENDB 三点弯接触布局经验（压头+两支座）可迁移，**几何不同**【程序事实】`16_SENDB…` |
| FEM 网格 | 需新建缺口梁 |
| DEM 区域 | 原文 DEM 仅在断裂区且 **DEM 数目随时间增加**（自适应耦合，Fig.5.30/5.33）【原文事实】→ 团队 **预分区**可对标峰载/路径，机制≠自适应 |
| 耦合机制 | 预分区可表达弯曲断裂；跨界面裂纹能力团队侧 **未证实**【程序事实】`15_SENDB` |
| 参数 | E/ν/σt/加载速度齐；精确缺口深依赖 Fig.5.28 读图确认【待核实】细节 |
| INP | 需新建 |
| 后处理 | Monitor 跨中力/位移；CMOD **需额外定义张口测点**（非现成关键字）【技术判断】 |
| 验证依据 | Fig.5.32 实验+数值曲线；弹性段与极限强度；峰后原文承认 DEM 偏脆【原文事实】 |
| 理论对照 | Timoshenko/LEFM **不能**默认提供完整 P–δ；弹性刚度可量级对照；断裂韧度需额外假定【技术判断】 |
| 工作量 | **高**（新几何+三接触+DEM 带宽+准静态） |
| 主要风险 | 夹具接触简化；Monitor≠Pcr 语义；自适应原文 vs 预分区 |
| Prototype 触发 | FEM–DEM 三接触/CMOD 后处理长期无法闭合，或显式成本不可接受时再评 |

---

## 状态区分（强制）

| 层级 | 是否成立 |
|---|---|
| 正式几何与参数已具备 | **部分**：材料与加载速度齐；几何图注可读但未矢量闭合 |
| 仅有模型雏形 | SENDB/悬臂接触经验 ≠ Labra 模型 |
| 仅有通道标定 | 不适用本条（见 SENDB 专卡） |
| 已完成正式验证 | **否** |

**状态标签：需新建**（Labra 目标）；研究价值高（弯曲断裂维）。
""",
)

w(
    "05_SENDB实施评估.md",
    r"""
# 05 SENDB 单边缺口弯曲实施评估

> 与 Labra TPB **并列保留**，本轮不二选一。

---

## 统一评估表

| 维度 | 结论 |
|---|---|
| 原文依据 | 孙欣等 2017 SENDB：L=180, W=90, B=72 mm；a/W=0.4；d/W=0.5；β；E=3.9 GPa, ν=0.261；β=0 的 Pcr 表值；Y 为读图【程序事实】汇总于 `16_SENDB_beta0_geometry_boundary_design.md` |
| FEM–DEM 几何 | **已有** `sendb_beta0_gap0.geo/.msh`；`SENDB_beta0_channel_cal_gap0.inp`【程序事实】 |
| FEM 网格 | 已有 msh；正式断裂网格是否最终版【待核实】 |
| DEM 区域 | 设计草案有条带意图；**宽度不冻结**【程序事实】`16` |
| 耦合机制 | 预分区；跨界面裂纹未证 |
| 参数 | 主体齐；压头/支座**半径未知**【程序事实】`16` |
| INP | CAL/就位 INP 存在；**正式断裂验收 INP 未宣称达到**【程序事实】 |
| 后处理 | Monitor Fy **不能**直接当 Pcr；P–δ 可获；CMOD **未在 CAL 中证实**【程序事实】CHANNEL_DIAGNOSTIC |
| 验证依据 | Table1 Pcr；路径 A 用读图 Y；非完整 LEFM 解析曲线 |
| 工作量 | **中**：资产最多；卡在标定与正式断裂门 |
| 主要风险 | 把 CAL/就位写成正式 PASS；夹具半径；Monitor 语义 |
| Prototype 触发 | 非必须；仅当团队版三点弯接触/力通道无法达到可归档验收时 |

---

## 已有资产与缺口

| 资产 | 路径 | 定性 |
|---|---|---|
| geo/msh | `…/sendb_beta0_model/sendb_beta0_gap0.geo/.msh` | 几何资产 |
| CAL INP/OUT | `SENDB_beta0_channel_cal_gap0.inp`；`out-SENDB_beta0_channel_cal_gap0/` | **通道标定** |
| 就位 | `SENDB_beta0_planA_seat.*`；handover 报告 | **就位/短算** |
| 设计文 | `16_…md`；`15_…md`；`CHANNEL_DIAGNOSTIC_P0.txt` | 只读审查 |

### CAL → 正式验证还缺
1. 力通道标定闭合（Monitor vs 接触总力）。  
2. 压头/支座几何假设书面冻结。  
3. DEM 带宽敏感性（不拆成多算例充数）。  
4. 准静态速率论证。  
5. 峰载 vs Table1；破坏模式；可选 CMOD 测点定义。  
6. **另行授权**正式计算（当前审查文写明未授权）。

## 与 Labra TPB 比较（不决策）

| | SENDB | Labra TPB |
|---|---|---|
| 本地资产 | geo/INP/CAL 最多 | 几乎从零 |
| 文献几何闭合 | 主体闭合；夹具半径缺 | 图注可读；材料齐 |
| 验证曲线 | 有 Pcr 表 | 有 Load–δ 实验曲线图 |
| 物理 | 岩石 SENDB / β 混合潜力 | 混凝土类缺口弯 |
| 到正式验证距离 | 中（标定链） | 高（新建） |

## 状态
**已有模型，待验证**（CAL/就位存在）；正式断裂：**尚未开始**【程序事实】`16` §0。  
**禁止**将 CAL/就位 PASS 写成正式断裂验证 PASS。
""",
)

w(
    "06_Galvez混合型断裂实施评估.md",
    r"""
# 06 Galvez 混合型断裂实施评估

> 本轮：原文与机制可实现性；参数不足则暂缓，不拼接二手参。

---

## 文献身份

| 项 | 内容 | 标签 |
|---|---|---|
| 转引 | Labra 2012 以 Galvez et al. [53] 为实验包络来源 | 【原文事实】 |
| 书目 | J. Gálvez, M. Elices, G. Guinea, J. Planas, *Mixed mode fracture of concrete under proportional and nonproportional loading*, International Journal of Fracture, **94**:267–284, **1998** | 【原文事实】Labra References p.205 |
| DOI | 本轮 **未打开** Galvez 原 PDF 核验 DOI | 【待核实】 |
| Labra 采用几何 | Fig.5.9：mm 标注 150/37.5/295/10/70/225/75 等；E=30 GPa, ν=0.20, σc=60, σt=3 MPa；重叠 14 mm；Load–CMOD vs 实验包络；type1/type2 | 【原文事实】 |

---

## 统一评估表

| 维度 | 结论 |
|---|---|
| 原文依据 | 经 Labra 转引 + 图注：**可用作建模主输入**；Galvez 原文全表/DOI **待直接核验**【待核实】 |
| 混合模态 | 缺口弯 + 非对称支撑/加载（type1/2）；I+II 型混凝土混合断裂【原文事实】Labra 叙述 |
| FEM–DEM 几何 | **无**本地 INP【程序事实】 |
| DEM 区域 | Labra 用固定重叠 DEM/FEM；团队可预分区条带近似 |
| 耦合机制 | 预分区可尝试混合路径；**不保证**复现实验曲率；Labra 亦用罚函数重叠【原文事实】 |
| 参数 | Labra 侧材料与图注几何较全；Galvez 原文加载比例细节【待核实】 |
| 验证依据 | Load–CMOD 实验包络（Labra 转引图）；裂纹形态 |
| 工作量 | **高** |
| 主要风险 | 未读 Galvez 原件；2D Labra 例 vs 团队 3D 习惯；CMOD 提取 |
| Prototype 触发 | 无特殊机制必须 Prototype；FEM–DEM 预分区即可尝试 |

---

## 状态
**需新建**；若坚持打开 Galvez 原 PDF 前冻结全部加载细节 → 部分 **原文信息不足**。  
**不**用其他混凝土混合型文献拼参。可暂缓形成计算方案，保留候选。
""",
)

w(
    "07_六项候选横向比较.md",
    r"""
# 07 六项候选横向比较（不定案）

| 候选 | 研究价值 | FEM–DEM 状态 | 实施成本 | 验证依据强度 | 主要风险 | Prototype |
|---|---|---|---|---|---|---|
| Li2023 | 高（结构基线） | 可改建流程 / 需新建 Li 几何 | 中 | 高（解析挠度） | 尺度/geo 缺失 | **双线都要** |
| Itasca wave | 高（动态界面） | 需新建 | 中–高 | 中（B 级+解析 cp） | 反射/输出；非 Ball–Zone | 仅当 FEM–DEM 输出失败 |
| Cornejo dog-bone | 中–高（直接拉伸） | 需新建；ρ/读图不足 | 中–高 | 中（Area×ft） | 预置破坏区；ρ | 通常不必 |
| Labra TPB | 高（弯曲断裂） | 需新建 | 高 | 中–高（实验曲线图） | 接触；自适应原文 | 通常不必 |
| SENDB | 高（岩石缺口弯） | 已有模型，待验证 | 中 | 高（Pcr 表） | CAL≠正式；Monitor | 通常不必 |
| Galvez 混合型 | 高（混合路径） | 需新建；原件待核 | 高 | 中（转引包络） | 未读原件；CMOD | 通常不必 |

## 物理互补性（讨论）
- 连续体：Li（静）+ wave（动）  
- 断裂：SENDB/Labra（弯）+ Cornejo（拉）+ Galvez（混合）  
- 巴西/滚刀本轮不评，但已覆盖间接拉伸与切削维。

## 证据缺口共性
新建模者缺 geo；动态/断裂缺测点约定；禁止用自有基准冒充文献几何。
""",
)

w(
    "08_需要用户决策的问题.md",
    r"""
# 08 需要用户决策的问题

> 仅列研究决策；可从文件查明的不转交。

1. **Li2023 双线时间表**  
   FEM–DEM 与 Prototype 是否并行开工，还是先完成 FEM–DEM Li 几何再建 Prototype？

2. **Itasca wave 表述承诺**  
   在 `wave.prj` 仍未找到的前提下，是否接受 **仅 dat/LIT-02 驱动的 B 级自跑**（几何由公式反推），并固定三监测点规则？

3. **Cornejo 是否值得读图投入**  
   Fig.16 平面尺寸与 ρ 缺失：是否安排人工读图 + ρ 取值规则（例如取同文他例或显式标注假定），还是暂缓 dog-bone？

4. **第五章弯曲主攻顺序**  
   SENDB（资产最多、距正式验证中等）与 Labra TPB（文献曲线清晰、需新建）——本阶段人力优先哪条？（**不要求二选一淘汰**）

5. **Galvez 是否立刻获取原文 PDF**  
   仅靠 Labra 转引推进建模，还是必须先核验 Gálvez 1998 IJF 94:267–284 原文后再动工？

6. **SENDB 正式计算授权**  
   在 Monitor 语义与夹具半径假设书面冻结后，是否授权从 CAL 进入正式断裂验证计算？（本轮只读，不能代授权）
""",
)

w(
    "00_Round4总评估报告.md",
    r"""
# 00 Round4 总评估报告：FEM–DEM 优先的实施评估

**模式：** 研究 / 只读核查  
**策略：** FEM–DEM 第一优先级；Prototype 仅在明确限制或（Li2023）决策要求时启用。  
**范围：** 六项候选；巴西/滚刀本轮不评。  
**不定案**章节组合。

---

## 1. 总体判断

六项均有研究价值，但**无一**在 FEM–DEM 上已有“目标文献几何 + 目标指标”的正式验证证据。  
相对最接近可推进的是：**Li2023（流程可改建）** 与 **SENDB（geo/INP/CAL 已在）**；  
**Itasca wave / Cornejo / Labra TPB / Galvez** 均需新建，其中 Cornejo 与 Galvez 仍有原文信息缺口。

---

## 2. 六项速览

| 候选 | 价值 | FEM–DEM 标签 | Prototype |
|---|---|---|---|
| Li2023 | 结构基线 | 可改建→需新建 Li 几何 | 独立新建（禁 V1 顶替） |
| Itasca wave | 动态界面 | 需新建（B 级） | 仅触发条件满足时 |
| Cornejo | 直接拉伸 | 需新建；ρ/读图不足 | 通常不必 |
| Labra TPB | 弯曲断裂 | 需新建 | 通常不必 |
| SENDB | 岩石缺口弯 | 已有模型，待验证 | 通常不必 |
| Galvez | 混合断裂 | 需新建；原件待核 | 通常不必 |

---

## 3. 关键证据边界（防误写）

- 团队悬臂 0.45 m ≠ Li 20 mm（`cantilever_quasistatic_C1.inp`）。  
- `cantilever.geo`：**未找到**（INP 有引用）。  
- `wave.prj`：**未找到**；有 LIT-02 + wave_cpl.dat 摘录。  
- SENDB CAL/就位 ≠ 正式断裂 PASS。  
- Labra 3D TPB 原文含 **自适应 DEM 增殖**；预分区只做指标对标。  
- Cornejo 预分区 ≠ 自适应转换。  
- Prototype B3 ≠ Itasca wave。

---

## 4. 交付索引

`01`–`06` 分项；`07` 横向；`08` 决策问题。

---

## 5. 下一步（仍只读直至用户决策/授权）

按 `08` 决策后，优先起草 **FEM–DEM 实施任务书**（geo 参数、分区、Monitor 约定），再谈开算。
""",
)

print("round4 done")
