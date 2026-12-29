# 真实高法向力端点图跨算例口径复核

## 口径与限制

- 目标键：`(13927,15262)`
- 共同位移：Uy = 0.875 mm（按 BD 实际 Uy 选 VTK，容差 0.02 mm；**不插值**）
- `d=2r=0.000992841` m；局部范围：键中点到 **init mid_ref** 距离 ≤ 4d
- **空间筛选**用中点距离；**图连通**只用真实 bond 端点粒子 ID，中点距离不代替键连接
- 仅完整键 `broken==0`；`|Fn|` ≠ 失效模式 / 压板接触力
- 本报告只追加本文件；未改输入、未重算

### 各算例共同 Uy 帧（观测）

| case | vtk_step | Uy_mm | Fy | target_|Fn| |
|---|---:|---:|---:|---:|
| strip_05 | 350000 | 0.8750 | 891 | 0.352398 |
| strip_15 | 350000 | 0.8750 | 847.6 | 0.35015 |
| xin135_05 | 350000 | 0.8750 | 602.1 | 0.180165 |
| xin135_15 | 350000 | 0.8750 | 628 | 0.179753 |

## 任务一：阈值定义（观测）

### 1. 全域共同绝对阈值

- `common_abs_median_of_4_targets` = median(四组目标 `|Fn|`) = **0.265158**
- `common_abs_mean_of_4_targets` = mean(四组目标 `|Fn|`) = **0.265617**

说明：这是跨组可直接比的**同一绝对力阈值**；不是物理本征临界值。

### 2. 四组合并 pooled percentile 阈值

- 合并对象：四组在 Uy=0.875 mm 的全部完整键 `|Fn|`，N=353140
- `pooled_all_intact_p90` = **0.302352**
- `pooled_all_intact_p95` = **0.407497**
- 另给局部池（四组 4d 完整键合并，N=4252）：p90=**0.448504**，p95=**0.580801**

### 3. 各组 target-relative（原口径复核）

| case | target_|Fn| | 1.0·target | 0.8·target |
|---|---:|---:|---:|
| strip_05 | 0.352398 | 0.352398 | 0.281919 |
| strip_15 | 0.35015 | 0.35015 | 0.28012 |
| xin135_05 | 0.180165 | 0.180165 | 0.144132 |
| xin135_15 | 0.179753 | 0.179753 | 0.143803 |

**观测**：target-relative 阈值随各组目标 `|Fn|` 变化，因此此前 strip（分量 289–321）与 xin135（12）的 `ge_0p8` 规模**不可直接比**。

## 任务二：全域 vs 局部 4d 端点图（观测）

| case | thr | thr_value | scope | target_in | target_comp_edges | hi_adj(i,j) | max_comp_edges | n_edges |
|---|---|---:|---|---:|---:|---|---:|---:|
| strip_05 | common_abs_median_of_4_targets | 0.2652 | global_intact | 1 | 27383 | (4,4) | 27383 | 29534 |
| strip_15 | common_abs_median_of_4_targets | 0.2652 | global_intact | 1 | 27388 | (4,4) | 27388 | 29540 |
| xin135_05 | common_abs_median_of_4_targets | 0.2652 | global_intact | 0 | 0 | (None,None) | 20657 | 23270 |
| xin135_15 | common_abs_median_of_4_targets | 0.2652 | global_intact | 0 | 0 | (None,None) | 20684 | 23293 |
| strip_05 | common_abs_median_of_4_targets | 0.2652 | local_4d_midref | 1 | 610 | (4,4) | 610 | 612 |
| strip_15 | common_abs_median_of_4_targets | 0.2652 | local_4d_midref | 1 | 609 | (4,4) | 609 | 611 |
| xin135_05 | common_abs_median_of_4_targets | 0.2652 | local_4d_midref | 0 | 0 | (None,None) | 485 | 499 |
| xin135_15 | common_abs_median_of_4_targets | 0.2652 | local_4d_midref | 0 | 0 | (None,None) | 484 | 500 |

| strip_05 | common_abs_mean_of_4_targets | 0.2656 | global_intact | 1 | 27311 | (4,4) | 27311 | 29472 |
| strip_15 | common_abs_mean_of_4_targets | 0.2656 | global_intact | 1 | 27310 | (4,4) | 27310 | 29462 |
| xin135_05 | common_abs_mean_of_4_targets | 0.2656 | global_intact | 0 | 0 | (None,None) | 20603 | 23221 |
| xin135_15 | common_abs_mean_of_4_targets | 0.2656 | global_intact | 0 | 0 | (None,None) | 20612 | 23238 |
| strip_05 | common_abs_mean_of_4_targets | 0.2656 | local_4d_midref | 1 | 610 | (4,4) | 610 | 612 |
| strip_15 | common_abs_mean_of_4_targets | 0.2656 | local_4d_midref | 1 | 608 | (4,4) | 608 | 610 |
| xin135_05 | common_abs_mean_of_4_targets | 0.2656 | local_4d_midref | 0 | 0 | (None,None) | 482 | 498 |
| xin135_15 | common_abs_mean_of_4_targets | 0.2656 | local_4d_midref | 0 | 0 | (None,None) | 484 | 499 |

| strip_05 | pooled_all_intact_p90 | 0.3024 | global_intact | 1 | 76 | (2,3) | 2009 | 11835 |
| strip_15 | pooled_all_intact_p90 | 0.3024 | global_intact | 1 | 2084 | (2,3) | 2084 | 11837 |
| xin135_05 | pooled_all_intact_p90 | 0.3024 | global_intact | 0 | 0 | (None,None) | 209 | 5819 |
| xin135_15 | pooled_all_intact_p90 | 0.3024 | global_intact | 0 | 0 | (None,None) | 206 | 5823 |
| strip_05 | pooled_all_intact_p90 | 0.3024 | local_4d_midref | 1 | 66 | (2,3) | 66 | 269 |
| strip_15 | pooled_all_intact_p90 | 0.3024 | local_4d_midref | 1 | 69 | (2,3) | 69 | 270 |
| xin135_05 | pooled_all_intact_p90 | 0.3024 | local_4d_midref | 0 | 0 | (None,None) | 55 | 192 |
| xin135_15 | pooled_all_intact_p90 | 0.3024 | local_4d_midref | 0 | 0 | (None,None) | 55 | 191 |

| strip_05 | pooled_all_intact_p95 | 0.4075 | global_intact | 0 | 0 | (None,None) | 139 | 6115 |
| strip_15 | pooled_all_intact_p95 | 0.4075 | global_intact | 0 | 0 | (None,None) | 139 | 6106 |
| xin135_05 | pooled_all_intact_p95 | 0.4075 | global_intact | 0 | 0 | (None,None) | 32 | 2721 |
| xin135_15 | pooled_all_intact_p95 | 0.4075 | global_intact | 0 | 0 | (None,None) | 37 | 2715 |
| strip_05 | pooled_all_intact_p95 | 0.4075 | local_4d_midref | 0 | 0 | (None,None) | 24 | 160 |
| strip_15 | pooled_all_intact_p95 | 0.4075 | local_4d_midref | 0 | 0 | (None,None) | 24 | 160 |
| xin135_05 | pooled_all_intact_p95 | 0.4075 | local_4d_midref | 0 | 0 | (None,None) | 16 | 107 |
| xin135_15 | pooled_all_intact_p95 | 0.4075 | local_4d_midref | 0 | 0 | (None,None) | 16 | 106 |

| strip_05 | pooled_4d_intact_p90 | 0.4485 | global_intact | 0 | 0 | (None,None) | 62 | 4728 |
| strip_15 | pooled_4d_intact_p90 | 0.4485 | global_intact | 0 | 0 | (None,None) | 56 | 4717 |
| xin135_05 | pooled_4d_intact_p90 | 0.4485 | global_intact | 0 | 0 | (None,None) | 16 | 2018 |
| xin135_15 | pooled_4d_intact_p90 | 0.4485 | global_intact | 0 | 0 | (None,None) | 15 | 2025 |
| strip_05 | pooled_4d_intact_p90 | 0.4485 | local_4d_midref | 0 | 0 | (None,None) | 13 | 129 |
| strip_15 | pooled_4d_intact_p90 | 0.4485 | local_4d_midref | 0 | 0 | (None,None) | 13 | 127 |
| xin135_05 | pooled_4d_intact_p90 | 0.4485 | local_4d_midref | 0 | 0 | (None,None) | 10 | 85 |
| xin135_15 | pooled_4d_intact_p90 | 0.4485 | local_4d_midref | 0 | 0 | (None,None) | 10 | 85 |

| strip_05 | pooled_4d_intact_p95 | 0.5808 | global_intact | 0 | 0 | (None,None) | 9 | 1971 |
| strip_15 | pooled_4d_intact_p95 | 0.5808 | global_intact | 0 | 0 | (None,None) | 9 | 1971 |
| xin135_05 | pooled_4d_intact_p95 | 0.5808 | global_intact | 0 | 0 | (None,None) | 7 | 793 |
| xin135_15 | pooled_4d_intact_p95 | 0.5808 | global_intact | 0 | 0 | (None,None) | 7 | 793 |
| strip_05 | pooled_4d_intact_p95 | 0.5808 | local_4d_midref | 0 | 0 | (None,None) | 4 | 68 |
| strip_15 | pooled_4d_intact_p95 | 0.5808 | local_4d_midref | 0 | 0 | (None,None) | 4 | 67 |
| xin135_05 | pooled_4d_intact_p95 | 0.5808 | local_4d_midref | 0 | 0 | (None,None) | 4 | 39 |
| xin135_15 | pooled_4d_intact_p95 | 0.5808 | local_4d_midref | 0 | 0 | (None,None) | 4 | 39 |

| strip_05 | target_rel_1p0 | 0.3524 | global_intact | 1 | 14 | (2,3) | 245 | 8653 |
| strip_15 | target_rel_1p0 | 0.3502 | global_intact | 1 | 14 | (2,3) | 247 | 8755 |
| xin135_05 | target_rel_1p0 | 0.1802 | global_intact | 1 | 32242 | (5,4) | 32242 | 33971 |
| xin135_15 | target_rel_1p0 | 0.1798 | global_intact | 1 | 32349 | (5,4) | 32349 | 34049 |
| strip_05 | target_rel_1p0 | 0.3524 | local_4d_midref | 1 | 14 | (2,3) | 32 | 216 |
| strip_15 | target_rel_1p0 | 0.3502 | local_4d_midref | 1 | 14 | (2,3) | 32 | 220 |
| xin135_05 | target_rel_1p0 | 0.1802 | local_4d_midref | 1 | 653 | (5,4) | 653 | 655 |
| xin135_15 | target_rel_1p0 | 0.1798 | local_4d_midref | 1 | 655 | (5,4) | 655 | 657 |

| strip_05 | target_rel_0p8 | 0.2819 | global_intact | 1 | 3401 | (3,4) | 3585 | 14040 |
| strip_15 | target_rel_0p8 | 0.2801 | global_intact | 1 | 3957 | (3,4) | 4250 | 14701 |
| xin135_05 | target_rel_0p8 | 0.1441 | global_intact | 1 | 38644 | (5,4) | 38644 | 40205 |
| xin135_15 | target_rel_0p8 | 0.1438 | global_intact | 1 | 38717 | (5,4) | 38717 | 40265 |
| strip_05 | target_rel_0p8 | 0.2819 | local_4d_midref | 1 | 289 | (3,4) | 289 | 341 |
| strip_15 | target_rel_0p8 | 0.2801 | local_4d_midref | 1 | 321 | (3,4) | 321 | 372 |
| xin135_05 | target_rel_0p8 | 0.1441 | local_4d_midref | 1 | 728 | (5,4) | 728 | 729 |
| xin135_15 | target_rel_0p8 | 0.1438 | local_4d_midref | 1 | 731 | (5,4) | 731 | 732 |

### 共同绝对阈值下 strip vs xin135（局部 4d）

| thr | strip_05 comp/in/adj | strip_15 | xin135_05 | xin135_15 |
|---|---|---|---|---|
| common_abs_median_of_4_targets | in=1 e=610 adj=(4,4) max=610 | in=1 e=609 adj=(4,4) max=609 | in=0 e=0 adj=(None,None) max=485 | in=0 e=0 adj=(None,None) max=484 |
| common_abs_mean_of_4_targets | in=1 e=610 adj=(4,4) max=610 | in=1 e=608 adj=(4,4) max=608 | in=0 e=0 adj=(None,None) max=482 | in=0 e=0 adj=(None,None) max=484 |
| pooled_all_intact_p90 | in=1 e=66 adj=(2,3) max=66 | in=1 e=69 adj=(2,3) max=69 | in=0 e=0 adj=(None,None) max=55 | in=0 e=0 adj=(None,None) max=55 |
| pooled_all_intact_p95 | in=0 e=0 adj=(None,None) max=24 | in=0 e=0 adj=(None,None) max=24 | in=0 e=0 adj=(None,None) max=16 | in=0 e=0 adj=(None,None) max=16 |
| pooled_4d_intact_p90 | in=0 e=0 adj=(None,None) max=13 | in=0 e=0 adj=(None,None) max=13 | in=0 e=0 adj=(None,None) max=10 | in=0 e=0 adj=(None,None) max=10 |
| pooled_4d_intact_p95 | in=0 e=0 adj=(None,None) max=4 | in=0 e=0 adj=(None,None) max=4 | in=0 e=0 adj=(None,None) max=4 | in=0 e=0 adj=(None,None) max=4 |

### target-relative 复核（局部 4d）

| case | thr | thr_value | in | comp_e | adj | max_e |
|---|---|---:|---:|---:|---|---:|
| strip_05 | target_rel_1p0 | 0.3524 | 1 | 14 | (2,3) | 32 |
| strip_15 | target_rel_1p0 | 0.3502 | 1 | 14 | (2,3) | 32 |
| xin135_05 | target_rel_1p0 | 0.1802 | 1 | 653 | (5,4) | 653 |
| xin135_15 | target_rel_1p0 | 0.1798 | 1 | 655 | (5,4) | 655 |
| strip_05 | target_rel_0p8 | 0.2819 | 1 | 289 | (3,4) | 289 |
| strip_15 | target_rel_0p8 | 0.2801 | 1 | 321 | (3,4) | 321 |
| xin135_05 | target_rel_0p8 | 0.1441 | 1 | 728 | (5,4) | 728 |
| xin135_15 | target_rel_0p8 | 0.1438 | 1 | 731 | (5,4) | 731 |

## 跨组可比性结论

### 观测

- 共同 Uy=0.875 mm 下四组目标 `|Fn|`：strip≈0.3524/0.3502，xin135≈0.1802/0.1798 （xin135 目标力显著低于 strip）。
- `target_rel_0p8` 局部 4d：strip_05 分量边数=289，xin135_05=728 —— 与先前末断前口径同类不可比膨胀。
- `common_abs_median_of_4_targets`（0.2652）局部 4d：strip_05 in=1 comp_e=610；xin135_05 in=0 comp_e=0。
- `pooled_all_intact_p90`（0.3024）局部 4d：strip_05 in=1 comp_e=66 adj=(2,3)；xin135_05 in=0 comp_e=0 adj=(None,None)。

### 推断

- 先前末断前口径里 strip `ge_0p8`≫xin135，**不能**在共同 Uy=0.875 mm 上直接复述：此处 target-relative 反而使 xin135 分量更大（0.8·target 阈值更低 → 入选边更多）。分量规模差主要来自**阈值定义**，不是可直接比较的结构证据。
- 在**同一绝对/pooled 阈值**下：strip 目标仍入局部图且位于较大高载连通块；xin135 目标因 `|Fn|` 低于该共同阈值而**未入图**。这只说明共同 Uy 时 xin135 目标相对更弱，**不得**把“未入 p90/共同绝对图”解释为“不在任何真实力链中”（target-relative 图中它仍入图）。
- 端点图结论仅关于 `|Fn|` 连通；不能证明接触传力路径或拉伸/剪切失效。

### 未知 / 数据缺口

- strip 首断在 Uy=1.0 mm，共同比较停在 0.875 mm；xin135 末断前 1.0 mm 不在本共同口径内，**不得**与 strip 的 0.875 mm 图混比作“同等断前”。
- 无 Ft、失效标志、压板接触力；本复核不补齐。

## 任务三：fabric 口径复核（观测）

- **方向来源**：local_fabric_tensor.csv 中键方向来自该 VTK 帧粒子参考坐标 R = current_points - displacement（即 ref 构型），不是当前变形后坐标 P。目标键对照方向 target_dir_* 来自 init 帧 R0。
- **公式**：`F_ij = (1/N) sum_{b=1..N} n_i^{(b)} n_j^{(b)}，n 为单位方向`
- **特征值归一化**：λ_k_norm = λ_k / tr(F)；对单位 n 有 tr(F)=1，故 λ_norm = λ
- **beta**：`beta = sqrt(1.5 * sum_k (λ_k_norm - 1/3)^2)`
- **无向键轴**：外积 n⊗n = (-n)⊗(-n)，故 F 对 n↔-n 自然不变；代码未显式折叠符号，但数学上已等价处理无向键轴。

**观测**：`local_fabric_tensor.csv` 使用的是参考构型键方向（R=P−disp），不是当前构型方向；`target_dir_*` 列为 init 参考方向对照，不参与 F 的求和。

**推断**：在位移尚小的预断阶段，ref 与 current 方向差异通常有限，但严格说该表未给出 current-orientation fabric；若需变形后织构，要用当前坐标重算（现有报告未做）。

## 输出

- 本文件：`REPORT_endpoint_graph_comparability.md`
- 未新增 CSV/图（按任务“仅追加新报告”）
