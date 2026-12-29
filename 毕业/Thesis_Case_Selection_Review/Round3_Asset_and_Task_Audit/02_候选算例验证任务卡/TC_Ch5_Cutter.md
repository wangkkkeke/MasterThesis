# 验证任务卡｜Ch5 滚刀破岩

## 1. 目的
工程切削破坏；FN/FR（及 CC 若定义）与破碎形貌。

## 2. 文献
Labra LCM/滚刀参数表 Round2 **未齐** → 停止猜参。【待核实】/【原文事实】缺表

## 3. FEM–DEM
- PDEM：`disc_cutter_roll_dem_formal_*` + health（Fn=Fy 等）→ 纯 DEM 切削证据。  
- SYM：`disc_cutter_roll_sym_iface2_e104_100k_st158.inp` + OUT/health → **已有模型、待验证**。  
- `disc_cutter_roll.inp`=PFEM，非共生验证。【程序事实】

## 4. Prototype
Formal B5 **BLOCKED**；`B5E_*` 压入探索 ≠ 滚动 LCM 正式验收。【程序事实】

## 5–6. 指标
共有目标（若升格）：FN、FR 时程/均值；破碎区。独有：SYM 界面；Prototype Proxy 口袋。

## 7–10. 禁称
纯 DEM 正式模型 ≠ FEM–DEM 共生滚刀已验证；B5E ≠ Formal PASS；CC 在团队 health 中标明非主结果。
