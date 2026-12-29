# Brazil 加载边界对照矩阵（strip_05 母版，仅新输入，未求解）

## 1. 母版定位

- 最新 strip_05 母版：`D:\WK\毕业\Algorithm\20221021 团队版\scans\sigt_scan_from12\sigt_05MPa\12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp`
- B0 副本：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B0_baseline_reference\12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp`
- ParticleElement MD5：`2cd4ea25c4225a23011dcc282e5b8680`

### 与历史 `6brazil_vstrip_arc_lscirc_r050.inp` 对照

- 历史文件：`D:\WK\毕业\Algorithm\20221021 团队版\6brazil_vstrip_arc_lscirc_r050.inp`
- ParticleElement MD5 一致：True
- 忽略 `//` 注释后正文是否一致：False
- **ParticleElement 完全一致**（MD5 相同）。
- 忽略注释后正文另有 2 处控制差异（故不能把 6brazil 当最新母版）：
  1. 顶板加载速度：母版 `2,-0.05,...`；历史 `2,-0.1,...`
  2. 总步数：母版 `*step 12000000`；历史 `*step 16000000`
- 另：母版多 SIGT_SCAN 注释行；材料卡本就含 `sig_t=5e6`。

### 已提取并保存（B0/extracts）

- `ParticleElement_block.txt`
- `MaterialParticle_preview.txt` / `Contact_preview.txt` 等
- `plate_nodes.csv`（加载板节点）
- `extract_meta.json`

## 2. 几何与控制锁定

- Rs=0.0255 m；母版压板半宽 ±0.012 m；接触面 y=±0.0255 m；板厚=0.009999999999999998 m
- 连续体顶/底间隙 g0_top=0.00075 m，g0_bot=0.00075 m
- B2：Rj=Rs+g0=0.02625 m（g0 取母版连续体顶面初始间隙）
- 压板材料：ρ=7800.0 kg/m³（`*Material=plate_top/bot` 第2列）；顶板速度行 `['2,-0.05,-1,-2,-3,-4,-5,']`；`*step 12000000`；输出频率 `200`；阻尼 `2,0,0.35,`
- 锁定项：ParticleElement byte-identical (md5)；no re-packing / no DEM coord change；FEM–DEM partition unchanged；DEM/FEM materials & contact unchanged；velocity / timestep / damping / controls unchanged；only plate_top/plate_bot node XYZ modified

## 3. 算例一览

| ID | 路径 | 类型 | x半宽 |
|---|---|---|---:|
| B0 | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B0_baseline_reference\12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp` | flat baseline | 0.012 |
| B1_flat_DEM_only | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B1_flat_DEM_only\strip05_B1_flat_DEM_only.inp` | flat | 0.00975 |
| B2_curved_same_span | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B2_curved_same_span\strip05_B2_curved_same_span.inp` | curved | 0.012 |
| B3_flat_full_width | `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B3_flat_full_width\strip05_B3_flat_full_width.inp` | flat | 0.0255 |

## 4. 建模质量检查

### B0_baseline_reference

- **plate_top**：节点 650，单元 2298；x∈[-0.012,0.012]，y∈[0.0255,0.0355]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.012, 0.012)；y 范围 (0.0255, 0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.0030000000000000027/0.0011635828918558982 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.0026824413420839036 （穿透点数 0）
  - 板体积 6.24e-06 m³，质量 0.048672 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- **plate_bot**：节点 651，单元 2330；x∈[-0.012,0.012]，y∈[-0.0355,-0.0255]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.012, 0.012)；y 范围 (-0.0255, -0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.0030000000000000027/0.0011636563728787436 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.0026824413420839036 （穿透点数 0）
  - 板体积 6.24e-06 m³，质量 0.048672 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- 上下对称（AABB/接触面）：contact_y_sum=0.0，extrema_sum=0.0，x_span_diff=0.0，aabb_x_asym=0.0，aabb_z_asym=0.052

### B1_flat_DEM_only

- **plate_top**：节点 650，单元 2298；x∈[-0.00975,0.00975]，y∈[0.0255,0.0355]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.00975, 0.00975)；y 范围 (0.0255, 0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.0019375828913924878/0.0007567497975390901 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.0018004120848019445 （穿透点数 0）
  - 板体积 5.07e-06 m³，质量 0.039546 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- **plate_bot**：节点 651，单元 2330；x∈[-0.00975,0.00975]，y∈[-0.0355,-0.0255]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.00975, 0.00975)；y 范围 (-0.0255, -0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.0019375828913924878/0.0007567979699986705 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.0018004120848019445 （穿透点数 0）
  - 板体积 5.07e-06 m³，质量 0.039546 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- 上下对称（AABB/接触面）：contact_y_sum=0.0，extrema_sum=0.0，x_span_diff=0.0，aabb_x_asym=0.0，aabb_z_asym=0.052

#### 相对母版变化字段（B1_flat_DEM_only）

- 变更压板节点数：1301；非压板节点变更：0
- Δx∈[-0.0022500000000000003,0.0022500000000000003]，Δy∈[0.0,0.0]，Δz∈[0.0,0.0]
- ParticleElement MD5 一致：True

### B2_curved_same_span

- **plate_top**：节点 650，单元 2298；x∈[-0.012,0.012]，y∈[0.0255,0.0384034]，z∈[0,0.026]
  - 接触面节点 21；接触 x 范围 (-0.00145878353507, 0.00141148570518)；y 范围 (0.025499999999999995, 0.025540565618506587)
  - 对试样圆竖向间隙 min/max/mean = -3.469446951953614e-18/8.232627251471628e-05/3.622303203918471e-05 （穿透点数 0）
  - 径向间隙 min/max = -3.469446951953614e-18/8.219188254657978e-05 （穿透点数 0）
  - 板体积 6.24e-06 m³，质量 0.048672 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- **plate_bot**：节点 651，单元 2330；x∈[-0.012,0.012]，y∈[-0.0384034,-0.0255]，z∈[0,0.026]
  - 接触面节点 21；接触 x 范围 (-0.00141525637009, 0.00144004574041)；y 范围 (-0.025539529415412484, -0.025499999999999995)
  - 对试样圆竖向间隙 min/max/mean = -3.469446951953614e-18/8.022329239477585e-05/3.6142796901673706e-05 （穿透点数 0）
  - 径向间隙 min/max = -3.469446951953614e-18/8.009567017278757e-05 （穿透点数 0）
  - 板体积 6.24e-06 m³，质量 0.048672 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- 上下对称（AABB/接触面）：contact_y_sum=3.9534312400169025e-08，extrema_sum=0.0，x_span_diff=1.4967129749999652e-05，aabb_x_asym=0.0，aabb_z_asym=0.052

#### 相对母版变化字段（B2_curved_same_span）

- 变更压板节点数：1293；非压板节点变更：0
- Δx∈[0.0,0.0]，Δy∈[-0.0029034263755899313,0.0029034263755899313]，Δz∈[0.0,0.0]
- ParticleElement MD5 一致：True

### B3_flat_full_width

- **plate_top**：节点 650，单元 2298；x∈[-0.0255,0.0255]，y∈[0.0255,0.0355]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.025500000000000002, 0.025500000000000002)；y 范围 (0.0255, 0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.013066432702698473/0.004359704433400699 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.010562445840513923 （穿透点数 0）
  - 板体积 1.326e-05 m³，质量 0.103428 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- **plate_bot**：节点 651，单元 2330；x∈[-0.0255,0.0255]，y∈[-0.0355,-0.0255]，z∈[0,0.026]
  - 接触面节点 157；接触 x 范围 (-0.025500000000000002, 0.025500000000000002)；y 范围 (-0.0255, -0.0255)
  - 对试样圆竖向间隙 min/max/mean = 0.0/0.013066432694707999/0.004360134580434993 （穿透点数 0）
  - 径向间隙 min/max = 0.0/0.010562445840513923 （穿透点数 0）
  - 板体积 1.326e-05 m³，质量 0.103428 kg （ρ=7800.0）；坏单元 0
  - 初始穿透：False
- 上下对称（AABB/接触面）：contact_y_sum=0.0，extrema_sum=0.0，x_span_diff=0.0，aabb_x_asym=0.0，aabb_z_asym=0.052

#### 相对母版变化字段（B3_flat_full_width）

- 变更压板节点数：1301；非压板节点变更：0
- Δx∈[-0.013500000000000002,0.013500000000000002]，Δy∈[0.0,0.0]，Δz∈[0.0,0.0]
- ParticleElement MD5 一致：True

## 5. 未做

- 未启动求解
- 未覆盖正式 inp / VTK / 结果目录 / 原始脚本
- 旧目录 `strip05/`、`xin135_05/` 若仍存在，仅作旁路备份，本报告以本层 B0–B3 为准

## 6. 详细 JSON

- `D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\check_summary.json`
