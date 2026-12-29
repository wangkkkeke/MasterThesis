# HCP-P1 加载试算验收

冻结几何：θ=25°, fx=0.417, fy=1/3, fz=0。板–DEM 间隙约 0.684 mm。
Fy 不作界面传力唯一判据；对照 BCC-05b 早峰可能来自压板–FEM。

## P1_V100_07

- 目录：`D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility\out-07_HCP_P1_loading_probe_th25_ctype11`
- 结束步：1600000 / 1600000（达到：True）
- \|Uy\|_end=0.9600 mm；Fy_end=2.58494e-26；\|Fy\|_max=540.279
- 力起始：step=1140200.0，Uy=-0.68412；峰值：step=1140600.0，Uy=-0.68436，Fy=540.2793
- DEM几何接触步：1140200.0，当时 Fy=382.4121
- DEM断键：0 → 129 / n=185038
- 近面 L/R=86/57；mean uy=-0.3852/-0.3319 mm；比=1.160528359310005
- 图：`FIG_P1_V100_07/`

## P1_local_ctype1

- 目录：`D:\WK\毕业\Algorithm\20221021 团队版\scans\BPM_regular_feasibility\workbuddy_HCP_calib_P1_loading_probe\out-HCP_calib_P1_th25`
- 结束步：1100000 / 1600000（达到：False）
- \|Uy\|_end=0.6956 mm；Fy_end=16.0115；\|Fy\|_max=245.435
- 力起始：step=1140200.0，Uy=-0.68412；峰值：step=1140400.0，Uy=-0.6842400000000001，Fy=245.4355
- DEM几何接触步：1140200.0，当时 Fy=240.782
- DEM断键：0 → 0 / n=185038
- 近面 L/R=86/57；mean uy=1.303e-10/-4.103e-10 mm；比=3.1475137758346863
- 图：`FIG_P1_local_ctype1/`

## 判定（主结果：P1_V100_07）

- 板力可分辨：是
- 近面运动超噪声：是
- 左右 uy 同量级：是（比≈1.16）
- **P1 通过**

[观测] HCP 力起始/峰值都在 **\|Uy\|≈0.684 mm（DEM 几何接触）**，与 BCC-tw20 在 0.14 mm 的早峰不同。  
[推断] HCP 当前骨架下板力更贴近 DEM 接触段；BCC 早峰更像压板–FEM。后续仍建议 P2 同时看断键与裂纹，不只拟合峰值。

本机 ctype=1 未跑满且峰值更低（245 N vs V100 540 N）；**后续以 V100 / 8.7.97 为准**。

### 下一步

1. **进入 HCP-P2**：V100 批量跑 `workbuddy_V100_inp_pack/03_HCP_P2_sigt_*.inp`。
2. 验收：峰值 Fy–sig_t 趋势 + DEM 断键 + 裂纹路径；核对左右近面响应。
3. 本机未完成的 ctype=1 P1 可停，不必续跑。