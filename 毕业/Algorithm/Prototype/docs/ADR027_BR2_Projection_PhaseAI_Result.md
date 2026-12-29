# ADR027 — Phase AI: ATTACH→hop1 局部力—位移传递闭合

**状态：** COMPLETE（只读）
**日期：** 2026-08-13
**数据：** AD0 first_break step=32011；u2 / ad_bond_mech / hop01 / hop_layer / Particle+Bond VTK
**红线：** 不改 packing / Bond topology / kn/ks / gap_tol / strip / loading / Projection / Proxy / C2 form / ATTACH spring；不改求解路径；不判 M2；不做治疗
**OUT：** `Result/BR2_Projection_PhaseAI/report/`
**工具：** `tools/phase_ai_attach_hop1_transfer.py`

---

## 0. 因果句

> hop1 `ux_out` 变负由 `cross_0_1` 的 **oblique_down × compression** 贡献造成（Fout_sum≈−246）。ATTACH 上 C2+spring 仍使 hop0 `ux_out>0`；hop1 上 within_1≈0、cross_1_2 与 resid 为外向，不能翻转符号。F→a→v→u 在 hop1 均值层保持内向闭合。

## 1. ATTACH 四通道（n=36）

| 通道 | Fout | Fr | Ft |
|---|---|---|---|
| C2 | **+37.5** | +16.5 | +0.99 |
| ATTACH spring | **−14.7** | −2351（竖向主导） | +0.51 |
| cross_0_1 Bond | **+214.5**（作用在 ATTACH，与 hop1 反号） | +420 | −0.13 |
| other Bond | ~0 | +6.2 | ~0 |
| sphere total | +165.5 | — | — |

ATTACH `ux_out_mean=+4.89e-9`（外向，与 AH 一致）。

闭合：34/36 与 `fx_total` 一致。另 2 球（id 0/94，y0=−0.04 加载端）残差 ~36 N，属板接触/阻尼，不在四通道内，不改变 hop1 判据。

## 2. hop1 F→a→v→u

| 量 | 值 |
|---|---|
| Newton `m·ax = Fx` | **38/38** |
| a_out 与 ux_out 同号 | **38/38** |
| SUM Fout c01 / within_1 / cross_1_2 / resid / total | **−214.5 / ~0 / +57.7 / +71.7 / −85.1** |
| SUM a_out, vx_out, ux_out | 全负 |
| ux_out neg/pos | 14 / 6 |
| hop_layer 首次加载 hop1 | step=32000，`ux_out_mean=−1.96e-9` 已负 |

均值链：**Fout<0 → a_out<0 → vx_out<0 → ux_out<0**。

## 3. cross_0_1 分组（力作用在 hop1）

| 组 | n | du_n_mean | fn_sum | Fout | Fr | Fy |
|---|---|---|---|---|---|---|
| **oblique_down × compression** | 24 | −4.89e-8 | −348 | **−246.3** | −289 | −246 |
| oblique_down × tension | 10 | +4.07e-9 | +11.9 | +8.4 | −6.7 | +8.4 |
| oblique_up × compression | 26 | −9.24e-9 | −70.9 | −50.1 | −59.1 | +50.1 |
| oblique_up × tension | 8 | +4.41e-8 | +104 | +73.6 | −60.3 | −73.6 |
| oblique_down × zero | 2 | — | 0 | 0 | 0 | 0 |

最负组 = **oblique_down × compression**。水平 Fout 与竖向 Fy 同量级内向/下压。

## 4. 结论

verdict=**AI_HOP1_UX_NEG_BY_C01_DOWN_COMPRESS**

hop1_ux_neg_source=**cross_0_1 / oblique_down×compression**

> ATTACH→hop1 符号翻转的力学来源 = 斜向下压缩键把内向水平力打到 hop1；不是 C2、不是 spring、不是 hop1 内部 within_1 / hop2 键。

STOP：改 packing / kn / C2 form / spring / 删 down 键 / 判 M2。
OPEN（另令）：在冻结红线下处理 ATTACH→hop1 连续运动传递（与 AH/AG 同层），不做中心键或 Boundary clamp 治疗。

*Phase AI transfer closure. No M2. No cure.*
