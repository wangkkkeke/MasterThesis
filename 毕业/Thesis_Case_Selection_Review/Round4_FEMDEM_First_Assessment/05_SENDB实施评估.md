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
