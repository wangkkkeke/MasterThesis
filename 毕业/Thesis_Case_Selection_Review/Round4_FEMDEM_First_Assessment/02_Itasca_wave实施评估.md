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
