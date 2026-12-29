# Brazil 边界矩阵 — 完整圆盘 GEO 检查报告（未生成 inp）

## 1. 完整圆盘外轮廓

- 外半径 `Rd=0.0255` m（直径 51 mm），厚度 `t=0.026` m
- 已取消 `ypl=24.75 mm` 冠部截平；南北极点 `(0,±Rd)` 进入 DEM 边界圆弧
- 外轮廓：整圆 `x^2+y^2=Rd^2`（再挤出 z∈[0,t]）

## 2. DEM / FEM 分区

- **DEM**：圆盘 ∩ `|x|≤xin=0.00975`，顶/底为过极点的圆弧（不再接平直冠）
- 界面处 `|x|=xin` 的圆坐标 `ytop=±0.0235624` m
- **FEM right / left**：两侧扇区，外弧仍为试样圆
- **组成检查**：DEM ∪ FEM_left ∪ FEM_right = 完整圆盘；分区原则未改，仅补回原截平挖去的冠部给 DEM
- **未擅自改** `xin` 或左右 FEM 逻辑

## 3. 顶底加载板几何

| 算例 | 文件 | 边界类型 | 要点 |
|---|---|---|---|
| B0 | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B0_baseline_reference\B0_fulldisk_flat_pw12.geo` | 平压板 | pw=12 mm（半宽），接触 y=±Rd，板厚 10 mm |
| B1 | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B1_flat_DEM_only\B1_fulldisk_flat_pw975.geo` | 平压板 | pw=9.75 mm，接触 y=±Rd，板厚 10 mm |
| B2 | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B2_flat_cushion\B2_fulldisk_flat_cushion.geo` | 平压板+cushion | pw=12 mm；垫层厚 hc=0.0005 m（几何暂定）；垫层为独立实体 `cushion_top/bot` |
| B3 | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B3_curved_jaw\B3_fulldisk_curved_jaw_pw12.geo` | curved jaw | 圆心=试样圆心；接触弧半径 Rj=Rd（与试样圆弧匹配）；法向板厚→外弧 Ro=Rd+plate_h；投影半宽 pw=12 mm（α≈28.07°）；凹面朝向试样 |

**关于旧 B2/B3 截图**：先前外侧圆心凹面曾出现实体填错/观感像旋转 180°。本轮 B3 改为与试样同心的匹配凹面，凹口朝向试样；B2 改为 cushion，不再用那套曲面。

## 4. 颗粒填充范围及缺失区域

- 母版 strip_05 颗粒数 `26746`，半径≈`0.0004964` m
- 中心坐标范围 x∈[-0.00925,0.00925]，y∈[-0.0249998,0.0249997]，z∈[0.0005,0.0255]
- 计及半径后表面 y≈[-0.0254962,0.0254961] （接近 ±Rd）
- 相对旧截平冠 `ypl`：条带内 y>ypl 的颗粒 `197`，y<-ypl `203`
- 圆心投影落在圆盘外的中心数 `0`

**结论**：
- 原 strip_05 的 DEM 堆积目标已是「圆盘∩竖条」，不是截平试样的完整填充；冠部附近已有颗粒，**不能**把截平连续体当成颗粒域的上界。
- 恢复完整圆盘连续体后，DEM 几何与现有堆积目标一致；**原则上可继续共用同一套 ParticleElement 坐标与 bond 网络**（B0–B3 边界对照的前提）。
- 仍建议在网格阶段做一次冠部孔隙/越界检查（中心是否穿出新 DEM 面、极点附近是否空洞）；若需补颗粒，必须一次性生成「完整圆条带」母版颗粒，再复制到所有 Bi，禁止各算例分别布球。
- 本轮**不**重布球、不改 ParticleElement、不写 inp。

## 5. B0–B3 唯一允许变化的几何项

| 项 | 是否可变 |
|---|---|
| 试样外圆 / 厚度 / xin 分区 | 否（四算例同一套） |
| DEM 颗粒坐标与 bond | 否（后续共用一套） |
| 加载板半宽 pw、接触轮廓 | 是（B0/B1/B3） |
| 是否插入 cushion 实体 | 是（仅 B2） |
| 材料 / 接触 / 步长 | 本轮不涉及 |

## 6. 未做

- 未生成 inp，未求解
- 未覆盖 `geo/brazil_vstrip.geo` 与正式结果
- B2 垫层材料参数未写入（仅几何厚度暂定 0.5 mm）
- 旧目录中截平试样 geo / 错误朝向曲面 geo 视为作废，以本报告文件名为准
