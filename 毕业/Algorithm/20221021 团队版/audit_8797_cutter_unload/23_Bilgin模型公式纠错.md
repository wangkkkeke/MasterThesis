# 23 Bilgin 模型公式纠错

只读修订。不计算正式 `FN_pred`，不改验收判据。

本文件取代 `21` 第 3 节的指数写法。`21` 其余关于原文未取到、参数分类的说明仍有效。

## 1. 统一公式

单位约定：`p`、`D`、`r` 用 mm；`σc` 用 MPa（即 `N/mm²`）。因 `sqrt(D*p^3 - p^4)` 与 `p^2` 量纲均为 `mm²`，下式直接算出的力单位为 **N**，不是 kN。换算为 kN 必须在脚本中显式写：

```text
F_kN = F_N / 1000
```

锐利刀 Roxborough：

```text
FN_ROX = 4 * sigma_c * tan(phi/2) * sqrt(D * p^3 - p^4)
FR_ROX = 4 * sigma_c * p^2 * tan(phi/2)
```

Bilgin 钝化修正：

```text
A = 0.0354 + 0.6554 / p
B = 0.060  + 0.383  / p

FN_BIL = FN_ROX * exp(A * r)
FR_BIL = FR_ROX * exp(B * r)
```

等价展开（必须用这一组，不能用 `21` 的旧式）：

```text
FN_BIL = FN_ROX * exp( r * (0.0354 + 0.6554/p) )
FR_BIL = FR_ROX * exp( r * (0.060  + 0.383/p) )
```

也即：

```text
exp(0.0354*r + 0.6554*r/p)
exp(0.060*r  + 0.383*r/p)
```

## 2. 对 `21` 第 3 节的纠错

`21` 曾写：

```text
FN' = FN * exp(0.0354*(r/p) + 0.6554)
FR' = FR * exp(0.060*(r/p) + 0.383)
```

该式把常数项放在 `r/p` 之外，与上节统一式不等价。

数值对照（仅说明差别，不是预测力）：`p=4.006 mm`，`r=8.5 mm` 时，旧指数自变量约 `0.731`，正确自变量约 `1.692`，`exp` 比值约 `2.61`。旧写法会系统偏低。

旧写法可能来自二级文献 OCR 对括号的误读。在 Tumac 2015 / Bilgin 1977 原文核验完成前，计算准备一律采用本文件第 1 节。

## 3. 两种 `FN_ROX` 写法的代数等价

常见另一写法：

```text
FN_ROX = 4 * sigma_c * p * tan(phi/2) * sqrt(D*p - p^2)
```

证明：

```text
sqrt(D*p^3 - p^4) = sqrt( p^3 (D - p) ) = p^(3/2) * sqrt(D - p)

p * sqrt(D*p - p^2) = p * sqrt( p(D - p) ) = p^(3/2) * sqrt(D - p)
```

故两式对 `p>0`、`D>p` 恒等。随机数值抽查相对差为 0。仓库 `tools/check_cutter_theory.py` 用的是第二种；与第 1 节第一种等价，可并存，不必改脚本逻辑。

## 4. 符号与 `CC` 三口径区分

此处 `phi` 是 Roxborough 刃角（刀刃夹角），进入 `tan(phi/2)`。它不是接触弧角 `φ_contact = arccos(1 - p/R)`。

按 Roxborough 锐利刀式，力比满足：

```text
CC_ROX = FR_ROX / FN_ROX = sqrt(p / (D - p))
```

在 `D=432 mm`、`p=4.006 mm` 下，`CC_ROX ≈ 0.09675`，与接触弧几何参考 `CC_geom = tan(φ_contact/2) ≈ 0.09675` 一致。加入 Bilgin 钝化修正后，由于 `A ≠ B`，力比变为：

```text
CC_BIL = CC_ROX * exp((B - A) * r)
```

后续必须严格分开三项，不得混用，也不得以 `0.09675` 冒充数值验证结果：

| 指标 | 物理意义 |
|---|---|
| `CC_geom` | 几何接触角 / 锐利刀参考（≈0.09675） |
| `CC_BIL` | 刃部修正后的模型预测 |
| `CC_sim` | 数值模拟稳定切削力比 |

CCS 路径下该刃角是否仍要单独输入、如何由半刀尖宽确定，标为未知，见 `24`。

## 5. 本轮不做的事

不代入 `σc`、不输出正式 `FN_pred` / `FR_pred` / `CC_pred`。  
随机堆积 `σc≈46.1 MPa` 与 SC `sig_t=5 MPa` 的 `78.5 MPa` 都不进入正式分母。
