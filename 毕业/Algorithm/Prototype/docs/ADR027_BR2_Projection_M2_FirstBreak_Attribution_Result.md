# ADR027 — BR2 Projection M2 First-Break Attribution

**状态：** COMPLETE（观测归因）  
**日期：** 2026-08-13  
**固定：** Product Trial 全部条件（不调参、不改默认、不重做上游能力验证）  
**对象：** 首裂 r/Rd≈0.71 偏移  
**证据：** Baseline A / Phase B + Product Trial VTK/events 局部观测  
**OUT：** `Result/BR2_Projection_M2_Attribution/`  
**工具：** `tools/m2_first_break_attribution.py`

---

## 0. 一句话

> 首裂是 DEM 内 FF 键（非 PF）；r/Rd≈0.71 主因更符合 **加载端邻域传力/萌生 + 端区配位偏弱**，与 Phase B「减速 alone 无效、嵌入≠外漂」一致。**不作 M2 PASS，不下令改 kn/`gap_tol`。**

## 1. 冻结事实（Product Trial）

| 项 | 值 |
|----|----|
| first_break | bond 178, step 32813, r/Rd=0.710 |
| 位置 | (mx,my)=(0.0100,0.0341), y_band=**top_mid** |
| bond_type | 0=FF（报告枚举）；n_proxy=0 |
| iface_breaks | 0 |
| Z(a,b) / Z_mean | 4,3 / 3.55 |
| 端区 Z_top / Z_bot / Z_center | 3.17 / 3.25 / 3.67 |
| first_nonzero_load_step | 32000（故 Bond_030000 不可作力归因） |
| load@fb sample | 6571.5, cd=4 |

## 2. Phase B 先验（不重跑）

| 证据 | 对「为何 0.71」的含义 |
|------|----------------------|
| slow 与 baseline 同 r/Rd=0.71 | **速度 alone 不是 baseline 主因** |
| fast → 0.84 换侧 | 过快可加重/改变外漂，属条件项 |
| large kn 减嵌入却更外 | **嵌入≠外漂主因** |
| small kn → 0.62 仍 FAIL M2 | 刚度微调不够到盘心 |
| 全档 M2 FAIL · iface=0 | 问题在 DEM 内萌生几何，非界面先裂 |

## 3. 新增局部观测

### 3.1 Bond 网络配位（rest）

| y_band | Z_mean | Z_min |
|--------|-------:|------:|
| bot_load | 3.25 | 2 |
| bot_mid | 3.67 | 3 |
| center | 3.67 | 3 |
| top_mid | 3.67 | 3 |
| top_load | 3.17 | 2 |

端区 `top_load`/`bot_load` Z 低于 `center` → 网络边缘偏弱。

### 3.2 断键级联（events）

前 8 次断键：endish=8, center=0, mean r/Rd=0.570。
模式：先在加载端邻域（~0.71）萌生，再向内对称扩展 — **外端萌生而非盘心萌生**。

### 3.3 存活键拉伸利用率（Bond_step_032813，首键已剔除）

| endish util_max | 0.994 |
| center util_max | 0.100 |
| top surviving tensile | util=0.994, band=top_mid, r/Rd=0.710 |

首裂键已达 Ft 并移除；邻近存活键仍见高拉伸利用率，与端路径一致。

### 3.4 速度 / 粒子力（同帧，含断后运动）

| y_band | v_mean | f_mean |
|--------|-------:|-------:|
| bot_load | 2.496 | 1267.6 |
| bot_mid | 0.621 | 328.1 |
| center | 0.046 | 25.5 |
| top_mid | 0.204 | 107.5 |
| top_load | 0.549 | 280.3 |

端区 |v|、|f| 高于盘心；但 Phase B slow 同 r/Rd → **不能把 baseline 偏移单归因于速度**。本帧速度含断后动力学，仅作辅证。

## 4. 归因表

| 因子 | 判读 |
|------|------|
| end_nucleation_force_path | SUPPORT |
| velocity_alone_baseline | WEAK_vs_PhaseB_slow_same_rRd |
| velocity_band_at_fb_frame | PARTIAL_end_gt_center |
| coordination_end_vs_center | SUPPORT |
| PF_or_Proxy_first_break | REJECTED_n_proxy0_FF_only |
| embedding_sole_cause | REJECTED_by_PhaseB_large_kn |
| CAPN_chain_causes_iface_first | REJECTED_iface0_DEM_FF |
| surviving_tensile_endish_vs_center | SUPPORT_or_PARTIAL |

## 5. 结论

1. **排除：** PF/Proxy 先断；CAP-N′ 链导致界面先裂；「嵌入=外漂」单一说；「减速 alone 即可中心萌生」。
2. **主归因：** 巴西条带 + 端板加载下，**加载端邻域 DEM-FF 键先达 Ft**；端区配位低于盘心，强化外端萌生 → 观测 r/Rd≈0.71（与 Baseline A / Product Trial 一致）。
3. **条件项：** 过快加载可进一步外漂/换侧（Phase B fast）；baseline 下速度非充分条件。
4. **明确不做：** 改 kn/`gap_tol`/默认；宣称 M2 PASS；重开上游能力验证。
5. **若要 M2：** 需另开物理验收令（packing/拓扑/加载路径），非本 Attribution 范围。

---

*Attribution only. Product Trial conditions frozen.*
