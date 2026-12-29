# B 线静态核验报告（未做正式破坏计算）

## 交付清单

1. D50×T25 几何：见 `GEOM_ALIGN_B_vs_d50.md`、`B_D50T25_symbiotic.geo`
2. 压板与加载对照：同上
3. 材料差异：`PARAM_DIFF_B_vs_d50.md`
4. HCP 堆积：`B_build_summary.json`、`B_orientation_scan.csv`、`B_HCP_ParticleElement.txt`
5. 左右面粘结：几何代理 + 求解器 init 见 `FACEBOND_INIT.md`（face=171，L/R 代理~84/87）
6. 拓扑否定检查：本节

## HCP 堆积统计（入选）

| 量 | 值 |
|---|---|
| N | 30836 |
| r | 0.4964202676 mm |
| 重叠对 | 0 |
| 最大连通分量占比 | 1.0 |
| 左右界面最小间隙 | 0.00437 / 0.00456 mm |
| 近窗 L/R | 1595 / 1649 |
| 板–粒顶间隙 | 0.184 mm |

## 拓扑否定检查（相对 d50 纯 DEM）

| 检查 | 结果 |
|---|---|
| INP 含 ELSET fem_left | 是（4280 tet） |
| INP 含 ELSET fem_right | 是（4208 tet） |
| INP 含 plate_top/bot | 是 |
| INP 含 dem_strip 连续体 | **否**（刻意省略，由颗粒占据） |
| INP 含 d50 式 disk ELSET | **否** |
| 是否“只替换 d50 颗粒” | **否**（新建 geo/msh/共生骨架） |

## 关键词路径

| 关键词 | 本 INP | 说明 |
|---|---|---|
| AdaptConvertPressureLimit | 未写 | 仅 fem_dem_only 生效；不作控制项 |
| AdaptConvertCriterion | 0 | 与参考类似，关闭转化 |
| CalulationType | 1 | 静态/init；非正式 GPU 长算 |
| *step | 1 | 禁止当作破坏计算 |

## 门禁

本报告通过静态文件核验。正式劈裂破坏计算未启动。
面粘结求解器计数若需，仅允许 ctype=1 的 init/极短步，不得加载至破坏。

## 文件

- `B_HCP_D50T25_symbiotic_static.inp`
- `B_D50T25_continuum_mesh.inp`
- `B_D50T25_symbiotic.msh`
- `build_B_D50T25.py`
