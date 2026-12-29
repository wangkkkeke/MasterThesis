# Stage3 探索性断裂报告 — Cornejo G2 v01 Stage3b ct11

**状态：探索性现象；不得标为正式验证 PASS；不得冻结为论文正式算例。**

## 1. 运行摘要

- OUT: `Algorithm/20221021 团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11`
- CalulationType=11（V100）；step 300000 完成
- t_end=1.650966e-04 s, Uy_head=-1.650966e-04 m
- Fy_head end/maxabs = 1.232e-07 / 9856.477 N（峰值在 t≈3.302e-07 s）
- zmhis: Ek_end=1.404e-03, Es_end=3.410e-30, Ecn_end=-0.000e+00, damage_volume max=0.000e+00
- DEM 粒子=3276；粘结=8700；末态 broken=488
- 断键历史: 1:0, 10000:488, 50000:488, 100000:488, 200000:488, 300000:488

## 2. 断键输出核查

- 有 `*-dem-bonds-*.vtk`：字段 `broken` + `normal_force` → **存在逐键断裂状态**。
- fragment CSV 末帧 5 个 fragment；不得直接等同裂纹面。
- FEM damage_volume 全程 0（翼区线弹性，符合设定）。

## 3. 探索性观察

- 断键中点多在 |x|≤0.01 m；近尖端邻域约 83 条；近顶偏多。
- 粒子未穿出 DEM 包络（|x|>0.031 计数=0）。
- 断键在 ≤10000 步达到 488 后冻结 → **未**见持续韧带扭转扩展。
- 压头力冲击峰值后迅速近 0 → 失载；**不能**当作准静态 F–δ。

### 现象分级

| 项 | 本轮结论 |
|---|---|
| 已通过的模型检查 | Stage1；Stage2b 接触+弹性 TPB（条件通过） |
| 探索性现象 | 开挖成功；dem-bonds broken 可用；早期 488 断键；粒子留在 DEM 内 |
| 尚未证明 | 尖端主导起裂、斜向扭转、Fig.25 裂纹面重建 |
| 尚未达到正式验证 | Gf 未映射；非准静态；力史异常；非 PASS |

## 4. 图
- figs/06_stage3b_ct11_Fy.png
- figs/07_stage3b_ct11_dem_bonds.png

## 5. 材料声明
- E,ν 已用；sig_t←ft 仅量级候选；Gf 未写入；不声称 Cornejo 全材料。

