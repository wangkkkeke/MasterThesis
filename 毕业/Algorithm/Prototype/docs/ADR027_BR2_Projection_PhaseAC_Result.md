# ADR027 — Phase AC: ATTACH Three-Term Force Closure

**状态：** COMPLETE（只诊断，无产品修改）
**日期：** 2026-08-13
**数据源：** `Result/BR2_Projection_PhaseAB_AB0/` 首裂（= AA/Z1）
**红线：** 不调 kn/ks、不改拓扑/packing/strip/loading/Proxy；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAC/report/`

---

## 0. 因果句

> ATTACH BOUNDARY_STATE is jointly set by C2 and ATTACH spring (near-equal inward on load-end 17/111). Bond then transmits that compression to hop1. C2-alone cannot fix this; next modify spring+C2 as one boundary state.

## 1. AC1 三项闭合

对每个 ATTACH：`Fout_C2 + Fout_spring + Fout_Bond_h1 = residual`。

| | 值 |
|---|---|
| n_attach | 36 |
| closure | 36/36，max_err≈3e-7 |
| sum C2 | +37.5 |
| sum spring | -14.7 |
| sum Bond→ATTACH | +214.5 |
| sum iface | +22.7 |

AC1=**PASS**

## 2. AC2 内向偏置来源

内向分量（仅负部）：

| | sum |
|---|---|
| C2 neg parts | -190.9 |
| spring neg parts | -185.3 |
| spring share | **0.493** |

同号放大（amplify_in）14；spring 抵消 C2（cancel）仅 10。

**不是 A（spring 抵消 C2）**；两端同号内向放大。

## 3. 分组

| group | n | C2 | spring | iface | fout_h1 |
|---|---|---|---|---|---|
| dominant 17/111 | 2 | -182.1 | -181.4 | -363.5 | **-191.9** |
| 其余 inward iface | 14 | -8.7 | -3.9 | -12.6 | -4.0 |
| outward iface | 20 | +228.3 | +170.5 | +398.9 | -18.5 |

hop1 净内向 ≈90% 来自 inward-ATTACH（几乎全是 17/111）。outward-ATTACH 上仍有几何受压（n_out_but_comp=10），幅值次要（-18.5）。

## 4. AC3 / AC4

- AC3：inward ATTACH ↔ Bond compression：**PASS**（主导 2/2 全压，hop1 内向）
- AC4：322/51 由 spring **放大/共触发**：**PASS**（spring≈C2≈-181，非可忽略）

## 5. AC5 主导来源

```
branch = C_MIXED_SPRING_AND_C2_ON_LOAD_ENDS
primary = ATTACH_SPRING_AND_C2_JOINT
```

> **ATTACH 边界净力状态主要由加载端 ATTACH 上的 C2 + ATTACH spring 共同内向决定；下一步应只修改这一联合 BOUNDARY_STATE，而不是再单改 C2，也不是改 packing/Bond 拓扑。**

## 6. 结论

overall=**AC_PRIMARY_SPRING_C2_JOINT**。诊断完成。不进 M2。无治疗试验。

*Phase AC attach force closure. No M2.*
