# 验证任务卡｜Ch5 巴西劈裂（分线）

## 1. 目的
间接拉伸 + 条带共生破坏；与第五章其他机制互补（不堆第二个 BTS 文献）。

## 2. 几何材料
Prototype S5：Rd=0.0255 m, t=0.026 m, E=15 GPa, ν=0.24, ft=1.5 MPa（IRAZU）。【程序事实】VERIF_S5  
团队版：TRIAL_B1 等自有材料行（如历史 E=8e9 量级出现于审查文）——**不得混表**。【程序事实】/【技术判断】

## 3. FEM–DEM
`TRIAL_B1_BCC_phaseopt5.inp` + `out-TRIAL_B1_BCC_phaseopt5/`；Monitor/`IFlagTestBD`。【程序事实】  
状态：**已有模型、待验证**（归档峰载与破坏模式口径）。

## 4. Prototype
`Result/S5_IRAZU51_L/`；相对误差 ≈5.06% PASS。【程序事实】  
状态：**已有证据**。

## 5. 共有宏观指标
峰载；劈裂模式（须分线各自报告）。

## 6. 独有
团队：BD Fy vs Monitor 语义。Prototype：Strip vs PureDEM 对等软化门。

## 7–10. 禁称
一线结果填另一线；“已验证巴西”不区分程序线。
