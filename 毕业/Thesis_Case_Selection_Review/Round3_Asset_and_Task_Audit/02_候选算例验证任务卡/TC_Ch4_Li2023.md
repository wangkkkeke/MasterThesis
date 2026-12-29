# 验证任务卡｜Ch4 Li2023 悬臂

## 1. 研究目的与物理问题
验证 FEM–DEM 预分区共生模型在**准静态/低频结构响应**上的整体正确性（端挠度、变形路径）。

## 2. 原文身份与参数
见 Round2 `参数卡_Ch4_Li2023.md`：L=20 mm，B=H=2 mm，DEM 中部 6 mm；ρ/E/ν；P0=1 N；端挠度误差 0.55% 等。【原文事实】

## 3. FEM–DEM 实现方式
现有：`cantilever_quasistatic_C*.inp`（Volume 三分区 + MaterialSph）。  
**需**按 Li 几何/材料重建；现模型尺寸与材料**不是** Li。【程序事实】

## 4. Prototype 实现方式
现有：C0/C1/C2 Overlay 共生悬臂链（VERIF 文档）。  
对 Li：新建或改参到 Li 宏观几何，或明确只做“问题类对照”不进 Li 复现表。【程序事实】/【技术判断】

## 5. 共有宏观验收指标
端挠度相对解析解/纯 FEM 误差；反力；变形分布。

## 6. 独有指标
- FEM–DEM：Monitor tip vs fix 力平衡；MaterialSph/分区界面力。  
- Prototype：Proxy/PF-FF 连续性；相对 Pure FEM Overlay 的 e_tip。

## 7. 参照
Li 解析挠度；可选纯 FEM。

## 8. 已有证据
团队版与 Prototype 均有**非 Li 几何**悬臂可运行证据；Prototype V1 e_tip≈5.9% 文档冻结。【程序事实】

## 9. 未解决问题
Li 专用模型缺失；若加界面专项，与 Yahya 是否重叠。

## 10. 不能声称
复现 Li 的 LM 算法；用现有 450 mm 梁数字充当 Li 0.55% 误差。
