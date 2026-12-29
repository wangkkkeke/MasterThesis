# ADR027 — Strategy A Acceptance Tree (Global Proxy)

**状态（2026-09-05）：** A1–A8 **PASS**（A5 全盘 FEM；A6 断裂；A7 连通贯通；A8 同贯通定义 + 贯通后损伤峰后）  
**论文地位：** 与策略 B 并列，不做重要性排序  
**产品默认：** ADR025/D3 仍为策略 B 条带；本树只服务策略 A 的巴西验收  
**B：** P5 冻结，不删；不用 A 的结果替 B 背书

---

## 0. 验收树（冻结 + 扩展）

```text
A — Global Proxy
│
├─ A1 颗粒几何 … PASS
├─ A2 PF interface … PASS
├─ A3 elastic calibration … PASS
├─ A4 quasi-static … PASS
├─ A5 Hondros（全盘 FEM，不挖空）… PASS
├─ A6 fracture smoke（首断/扩展）… PASS
├─ A7 crack through-going（贯通展示）… PASS
└─ A8 post-peak（损伤代理 + 峰后回落）… PASS
```

表述约定：

- **A6** = 断裂烟测（首断位置/扩展），不要求峰后。  
- **A7** = 同设置加长至裂纹贯通（断键连通分量同时触及 ±0.85 Rd），不要求峰后。  
- **A8** = 与 A7 同贯通判据与极区 ft 渐变；**连通贯通后**才施加条带损伤 `d` 折减 FEM `E`、板罚刚度 `kn`、PF 界面刚度，再验峰后回落。

几何（A7/A8）：`gmsh/brazilian/disk_irazu51_strip.msh`  
- Physical 1/3 = Left/Right FEM；Physical 2 = DEMVoid（导入跳过）  
- 条带界面为竖直直面（`x = ±0.25 Rd`），避免形心挖空锯齿。

图件目录：`Result/BR2_IRAZU_FIGS/`

---

## 1. A1 做法与结果

（原 A1 节保留要点）

**OUT：** `Result/BR2_G0_A1/` — **PASS**（对称、particle-first gap、VTK step0）。

---

## 2. A2–A5 摘要

| 阶段 | OUT | 要点 |
|------|-----|------|
| A2 | `Result/BR2_IRAZU_A2_STRIP/` | PF 传力、不提前材料破坏 |
| A3 | `Result/BR2_IRAZU_A3_DUAL/` | kn/ks 双本构 |
| A4 | `Result/BR2_IRAZU_A4_QS/` | 准静态 KE/IE、速率 |
| A5 | `Result/BR2_IRAZU_A5_HONDROS/` | 全盘 FEM；Hondros 场门；**不挖空** |

A5 不换条带直面网：中心加载直径需要连续 FEM 应力场。

---

## 3. A6 fracture smoke

**驱动：** `proto_br2_irazu_a6`  
**OUT：** `Result/BR2_IRAZU_A6_FRACTURE/`  
**门：** first_break、中心起源、裂纹扩展；记录 P–δ。  
早期版本用形心挖空；后续 A7/A8 改为 strip 预切网格。

---

## 4. A7 crack through-going

**驱动：** `proto_br2_irazu_a7`（`driver_br2_irazu_a7_postpeak.c`）  
**OUT：** `Result/BR2_IRAZU_A7_THROUGH/`  
**网格：** `BR2_IRAZU_MSH_STRIP_PATH`；FEM ids `{1,3}`；无形心挖空。  
**贯通门：** 断键 FF 连通（共点 + 中点距≤4R）同时触及 ±0.85 Rd；`y_ext/Rd≥0.50` 后极区 ft **渐变**放松（约 2000 步）。  
**VTK：** step0；开裂后每 500 步；极区放松后每 10 步；贯通后再写约 500 步（无 pvd）。

| 门 | 结果 |
|----|------|
| first_break | PASS（step 13156，\|y\|/Rd≈0.051） |
| center_origin | PASS |
| crack_expand | PASS（y_ext/Rd≈0.969） |
| through（连通 ±0.85 Rd） | PASS（comp y/Rd≈[-0.953,0.969]，step 32501） |
| **OVERALL** | **PASS** |

曲线：`curve/pd_hist.csv`  
图：`Result/BR2_IRAZU_FIGS/fig_a7_P_delta.png`，`fig_a7_sigma_t_delta.png`

---

## 5. A8 post-peak（损伤代理）

**驱动：** `proto_br2_irazu_a8`（`driver_br2_irazu_a8_fem_damage.c`）  
**OUT：** `Result/BR2_IRAZU_A8_FEM_DAMAGE/`  

文献依据（摘要）：

- Irazu/FDEM 巴西：峰后由内聚/裂纹过程区实现连续→不连续（Oliveira et al.；Tatone & Grasselli 标定流程）。  
- 板–试样接触区可出现 mode II 软化。  
- Strategy A 远场无 CZM → 用条带断键比例与 `y_ext/Rd` 取大作为 `d`，缩放 `E`、`kn`、PF `kn`。  
- **实施：** 贯通前 `d` 不作用于刚度（避免裂纹未贯先软死）；贯通后门与 A7 相同，再开损伤做峰后。

| 门 | 结果 |
|----|------|
| first_break / center / expand | PASS |
| through（连通 ±0.85 Rd） | PASS（step 32501，y/Rd≈[-0.970,0.970]） |
| post_peak（P≤0.8 P_peak） | PASS（soft_ratio≈0.143，step 32942） |
| **OVERALL** | **PASS** |

关键量：`P_peak≈5.44 kN`，`disp_peak≈0.054 mm`，`P_end≈0.78 kN`，`d_end≈0.970`。  
图：`fig_a8_P_delta_postpeak.png`，`fig_a8_sigma_t_delta.png`，`fig_a8_damage_Eeff.png`，`fig_a7_a8_P_delta_overlay.png`

---

## 6. 论文可用图清单

| 文件 | 内容 |
|------|------|
| `fig_a7_P_delta.png` | A7 贯通 P–δ |
| `fig_a7_sigma_t_delta.png` | A7 σt–δ |
| `fig_a8_P_delta_postpeak.png` | A8 峰后 P–δ（标峰值与软停） |
| `fig_a8_sigma_t_delta.png` | A8 σt–δ |
| `fig_a8_damage_Eeff.png` | A8 损伤与 E_eff |
| `fig_a7_a8_P_delta_overlay.png` | A7/A8 对照 |
| `Result/BR2_IRAZU_STRIP_MESH_PREVIEW/strip_mesh_particles_preview.png` | 直面 FEM + FREE/PROXY 预览 |

ParaView（少帧）：

- A7：`Result/BR2_IRAZU_A7_THROUGH/vtk/`（前疏后密：500→10 步）  
- A8：`Result/BR2_IRAZU_A8_FEM_DAMAGE/vtk/`（同前疏后密；贯通后至 soft）

---

## 7. 未做 / 勿混用

- A5 未接 strip 网（Hondros 仍要中心 FEM）。  
- A8 损伤代理 ≠ 完整 CZM；论文中应写明 surrogate。  
- 不用 A 的峰后结果替策略 B 背书。
