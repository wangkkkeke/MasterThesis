# 21 修正 Bilgin 模型参数及公式核对

只读。本机无 Tumac & Balci (2015) PDF。下式来自可核对的二级文献对 Bilgin (1977) / Roxborough & Phillips (1975) 的转述，以及 Tumac–Balci 摘要。凡未能与 2015 原文逐式对照者，标为 D。

## 1. 引用链

1. Roxborough, F.F., Phillips, H.R., 1975. Rock excavation by disc cutter. Int. J. Rock Mech. Min. Sci. Geomech. Abstr. 12, 361–366.
2. Bilgin, N., 1977. Investigations into the mechanical cutting characteristics of some medium and high strength rocks. PhD thesis, University of Newcastle upon Tyne.
3. Tumac, D., Balci, C., 2015. Investigations into the cutting characteristics of CCS type disc cutters... Tunnelling and Underground Space Technology 45, 84–98. DOI 10.1016/j.tust.2014.09.009.
4. 二级转述：Zhabin et al., 2017. Mining of Mineral Deposits 11(3), 50–（文中给出 Bilgin 修正的显式指数式）。

## 2. Roxborough 基础式（锐利 V 刀）

仓库脚本 `tools/check_cutter_theory.py` 使用：

`FN = 4 σc p tan(β/2) √(D p − p²)`

二级文献 OCR 常见写法接近：

`FN = 4 σc tan(β/2) √(D p − p²)`

`FR = 4 σc p² tan(β/2)`（OCR 不完整，系数位置需原文确认）

这里：

| 符号 | 含义 | 常用单位 |
|---|---|---|
| `FN` | 法向力 | N 或 kN，须与 `σc`、长度单位一致 |
| `FR` | 滚动力 | 同上 |
| `σc` | 单轴抗压强度 | Pa 与 m，或 MPa 与 mm，不可混用 |
| `p` | 贯入深度 | 与 `D` 同单位 |
| `D` | 刀径 | 与 `p` 同单位 |
| `β` | V 刀刃角（夹角） | deg，公式中转 rad |

类别 D：`FN` 中是否显式含乘子 `p`，以及 `FR` 的准确式，必须以 Roxborough 1975 或 Tumac 2015 原文为准。在闭合前，不允许给出正式预测力。

## 3. Bilgin 刃部钝化修正

Zhabin et al. (2017) 转述 Bilgin / Phillips 修正为：

`FN' = FN · exp(0.0354 · (r/p) + 0.6554)`

`FR' = FR · exp(0.060 · (r/p) + 0.383)`

| 符号 | 含义 |
|---|---|
| `FN`, `FR` | 锐利刀 Roxborough 力 |
| `FN'`, `FR'` | 钝化修正后的力 |
| `r` | 刃口圆弧半径 |
| `p` | 贯入 |
| `0.0354`, `0.6554`, `0.060`, `0.383` | 经验系数 A、B 类常数 |

单位要求：`r` 与 `p` 必须同单位。历史试验常用 mm。若 `r/p` 无量纲，系数才有意义。

类别 D：Tumac 2015 是否原样采用这两式、有无改写，本机未见 PDF，不能当作已与 2015 原文逐字核对。

## 4. Tumac–Balci 对 CCS 的代换

摘要可核对的内容：

- 对象：CCS 滚刀的法向力、滚动力。
- 思路：V 刀预钝化形成的刃口轮廓接近 CCS 刀尖；用刃口半径，或半刃宽（与刃角有关）作为几何参数。
- 试验刀：作者数据含 `D=330 mm, tip=12 mm` 与 `D=432 mm, tip=18 mm`；并含 relieved 与 unrelieved。
- 结论口径：法向力预测较可靠、略偏高；滚动力离散更大。

因此 CCS 路径的模型参数意图是：

`r → r_edge` 或 `r → T_tip / 2`

当前几何若走该代换：`T_tip=17 mm` → `r_model=8.5 mm`。这是模型输入，不是网格实测圆角。

类别 D：半刃宽与刃角的具体函数、是否仍需独立输入 `β`、unrelieved 分支是否另有系数，原文未打开前不能定。

## 5. 适用条件与验证范围（摘要级）

已证实（摘要）：

- 含 unrelieved（非交互）与 relieved（交互）全尺寸线切割数据；
- 岩石为作者先前试验的三类岩样，另加文献数据；
- 刀径与刃宽覆盖 330/12 与 432/18 等。

未证实（缺 PDF）：

- 贯入、UCS 的数值范围表；
- 当前 `p≈4 mm`、`σc` 未知是否落在回归域内；
- 单刀无邻槽是否应只用 unrelieved 子集标定的式子。

当前算例是单刀、无邻槽，属性上属于 unrelieved。这只说明“不该用必须含间距 `s` 的 CSM 主式”，不自动证明 Tumac 公式可直接给出正式力。

## 6. 参数闭合表

| 参数 | 分类 | 现状 |
|---|---|---|
| `D=432 mm` | A / B | 已知，网格可精确提取 |
| `p≈4.006 mm` | A | 已知 |
| `T_tip=17 mm` | B | 网格可提取 |
| `r_model=T_tip/2=8.5 mm` | D | 仅在接受 Tumac 代换时成立；不是实测圆弧 |
| 实测刀尖圆角 | B 尝试后仍不确定 | 拟合约 3.5 mm，噪声大，不能当正式输入 |
| 刃角 `β` | D | CCS 路径是否必需、如何定义，待原文 |
| `σc`（正式） | C | 需要与当前规则 SC 且 `sig_t=15.811 MPa` 一致的 UCS |
| 随机堆积 `σc≈46.1 MPa` | 敏感性参考 | 不得作正式分母 |
| Bilgin 指数系数 | D | 见二级文献；待 2015 PDF 核对 |
| unrelieved 适用 | A（工况）+ D（公式分支） | 工况是 unrelieved；公式分支待原文 |

## 7. 是否具备计算正式预测值

| 量 | 是否具备全部条件 |
|---|---|
| `FN_pred` | 否 |
| `FR_pred` | 否 |
| `CC_pred = FR_pred/FN_pred` | 否 |

缺项至少包括：正式 SC UCS（C），以及 Tumac 2015 公式块与 `β`/`r` 代换的原文确认（D）。

本轮不输出单一正式预测值。敏感性试算若以后授权，必须并排给出假设清单，不得写入验收分母。

## 8. 几何 `CC` 复核

`CC_geom = tan(φ/2)`，`φ=arccos(1−p/R)`。  
`p=4.006 mm`，`R=216 mm` → `CC_geom≈0.09675`。  
标记为几何参考，不是数值模拟验证，也不是 Tumac 模型输出。
