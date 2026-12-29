# 悬臂梁大变形瞬态/准静态响应算例 —— 新版（2026-12-14）验收报告

- **项目需求编号**：`2.5.1`（显式动力学有限元法）/ 验收案例清单 `#37`
- **求解器版本**：`D:\WK\毕业\Algorithm\2026-12-14 with matdem\FemDem.exe`
- **计算硬件**：`Tesla V100-PCIE-32GB (SM 7.0)` + `20` CPU 核心
- **输入文件**：`cantilever_fe_static_refined_C3_lc0040.inp`（`*CalculationType = 11`、`*DetectionContactForce = 1`）
- **输出目录**：`out-cantilever_fe_static_refined_C3_lc0040\`
- **总计算步数 / 耗时**：`2,338,200` 步（$\Delta t = 2.8847 \times 10^{-7}\text{ s}$，总机械时间 $T = 0.674494\text{ s}$），实算耗时 `2324.742 s`（约 `38.7 min`）

---

## 一、 验收标准逐条核查结论

| 验收条款（需求 `2.5.1` & `2.9.1`） | 验收要求 | 我们的实测结果（MatDEM 集成版，`ctype=11`） | 判定 |
|---|---|---|---|
| **1. 三维实体大变形条件** | 方形截面梁一端固定、另一端横向加载，三维实体单元建模；**最大位移超过梁截面尺寸的 2 倍**（$2h = 80.0\text{ mm}$） | C3D4 四面体 `11,549` 节点 / `53,569` 单元；<br>• 瞬态响应首峰位移 **`168.459 mm`**（$4.21 h$）；<br>• 准静态稳态自由端位移 **`110.197 mm`**（**$2.75 h > 80.0\text{ mm}$**） | **PASS** |
| **2. 最大位移计算精度** | 对比最大位移时间历程与参考结果（商业软件 LS-DYNA 或 Elastica 理论解），**最大误差不超过 10%** | • 相对 **LS-DYNA** (`109.429 mm`)：稳态 `end10` 误差 **`+0.70%`**，末帧中心线误差 **`-0.67%`**；<br>• 相对 **Elastica 理论解** (`112.503 mm`)：稳态 `end10` 误差 **`-2.05%`**，末帧中心线误差 **`-3.38%`**（均远小于 `10%`） | **PASS** |
| **3. 输出规范与可视化文件** | 生成日志、报错、动画、二进制云图与历程文本文件，云图与动画无异常且支持后处理打开 | • `.err`：`状态: 无错误，警告数: 0`；<br>• `.log` / `-output-index.csv` / `-frames.csv` 完整；<br>• 自动生成动画 `cantilever_fe_static_refined_C3_lc0040-anim.gif`（`35 KB`）及 `8` 帧二进制 `-M-*.vtk` 云图 | **PASS** |

---

## 二、 核心量化数据对比表

| 指标项 | Elastica 理论解 | LS-DYNA | **我们** | 相对 LS-DYNA 误差 | 相对 Elastica 误差 |
|---|---:|---:|---:|---:|---:|
| 瞬态首峰位移 $v_{\max}$ (mm) | — | — | **`168.459`** (`t = 0.0593 s`) | — | — |
| 末 10 点稳态均值 $v_{\text{end10}}$ (mm) | `112.503` | `109.429` | **`110.197`** (`ptp = 0.0019 mm`) | **`+0.70%`** | **`-2.05%`** |
| 末 `0.05 s` 窗口均值 $v_{\text{win}}$ (mm) | `112.503` | `109.429` | **`109.529`** (`ptp = 1.777 mm`) | **`+0.09%`** | **`-2.64%`** |
| 末帧 VTK (`t = 0.6295 s`) 中心线末端 (mm) | `112.503` | `109.429` | **`108.699`** | **`-0.67%`** | **`-3.38%`** |
| 全梁中心线形状 `RMS` / `RMS/L` | — | — | **`1.937 mm` / `0.430%`** | — | `Max = 3.838 mm` |

---

## 三、 验收图表与数据归档

本目录（`D:\WK\毕业\Algorithm\2026-12-14 with matdem\悬臂梁\`）已生成仅包含 **“Elastica 理论解 / 我们 / LS-DYNA”** 三方对比的正式图表：

1. **中心线大变形响应与相对误差（双纵轴定版图）**：`fig_c3_lc0040_final_dualaxis_theory_ours_lsdyna.png` / `.pdf`
   ![悬臂梁大变形响应与相对误差（双纵轴）](./fig_c3_lc0040_final_dualaxis_theory_ours_lsdyna.png)
2. **中心线大变形响应与相对误差（上下分栏定版图）**：`fig_c3_lc0040_final_stacked_theory_ours_lsdyna.png` / `.pdf`（同 `fig2_cantilever_centerline_matdem.png`）
3. **自由端最大位移时间历程对比图**：`fig1_cantilever_tip_history_matdem.png` / `.pdf`
   ![自由端最大位移时间历程曲线](./fig1_cantilever_tip_history_matdem.png)
4. **逐点对比数据表（91 点，$X_0 = 0 \sim 450\text{ mm}$）**：`centerline_X0_C3_lc0040_matdem.csv`
5. **量化指标 JSON 汇总**：`cantilever_matdem_summary.json`
