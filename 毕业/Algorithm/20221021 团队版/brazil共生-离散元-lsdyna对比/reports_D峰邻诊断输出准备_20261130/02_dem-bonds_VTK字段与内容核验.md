# 02 dem-bonds VTK 字段与内容核验

**样本：** 正式 D  
`D_d50pack_symbiotic_v2p2_ctype11-dem-bonds-1.vtk`  
`D_d50pack_symbiotic_v2p2_ctype11-dem-bonds-100000.vtk`

## 1. 文件结构（已证实）

| 项 | 值 |
|---|---|
| 标题 | `DEM3D bonds` |
| 拓扑 | `POLYDATA`：`POINTS` + `LINES`（每线 2 点） |
| Step=1 POINTS | 41518（= 20759×2，每键两端各一点） |
| LINES / CELL_DATA | 20759 |
| FIELD | `TimeValue`, `STEP` |
| SCALARS | **仅** `broken` (int)、`normal_force` (double) |

无：`shear_force`、`tau`、`failure_mode`、`bond_type`、`face`/`fem` 标记。

## 2. 导出的是哪类键？

| 判定 | 分级 | 依据 |
|---|---|---|
| **只有 DEM–DEM** | 已证实 | 端点落在颗粒中心；条数与“颗粒粘结”一致；历史报告明确 dem-bonds ≠ FEM面粘结（如 `REPORT_HCP_stage1_short_run.md`） |
| **不含 FEM–DEM 面粘结** | 已证实 | 无面键文件；面键为独立 `DemGpuFemBonds3D`；多份报告写明“无面粘结 VTK” |
| 可把 dem-bonds 当界面场 | **禁止** | 与任务约束一致 |

本 D：初始 `broken=0`；峰前 100000 断 1099；跨峰至 200000 断 4141（既有审计）。

## 3. 字段定义边界

| 字段 | 已证实 | 未知 / 推断 |
|---|---|---|
| `broken` | 0/1 整型；1=该 DEM–DEM 键已断 | 破坏瞬间的拉伸/剪切判据未知 |
| `normal_force` | 每键一个标量；完好键可非零，断键样本中常为 0 | **符号约定**（拉/压何为正）未在本目录闭环；不能单凭符号断言“拉伸主导” |
| 线几何 | 两端点坐标随构型更新 | — |

## 4. 可否“扩展”面粘结坐标与破坏状态？

| 途径 | 结论 | 分级 |
|---|---|---|
| 仅改 INP 关键词 | **不能**。现有输出关键词不增加 dem-bonds 字段，也不写出面键 VTK | 已证实（关键词全集审计） |
| 仅改 `*OutResultFileFrequency` | 只增加 **同字段** 帧数 | 已证实 |
| 扩展面粘结 VTK / 剪切模式 | 需改求解器写出逻辑（源码/DLL） | 文档支持“当前无此输出”；实现需求见 `03` |

## 5. 对三个核心目标的贡献

1. DEM vs 面粘结先后：**dem-bonds 单独无法回答**（缺面键场）。  
2. 拉伸/剪切模式：**当前字段无法闭合**（无模式枚举/剪切力）。  
3. 载荷分担：dem-bonds **不提供** FEM 翼反力分解。
