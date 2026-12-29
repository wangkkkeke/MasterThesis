# Brazil_boundary_matrix 第二轮审查报告（未求解、未重布球）

## 哈希

- DEM ParticleElement MD5：`0b9f5e5b6c48aece44906639f0e0d225`
- positions.npy MD5：`eaf268f7adc01026a5c58fe8215ed4bf`
- 各 Bi PE MD5：`{'B0': '0b9f5e5b6c48aece44906639f0e0d225', 'B1': '0b9f5e5b6c48aece44906639f0e0d225', 'B2': '0b9f5e5b6c48aece44906639f0e0d225', 'B3': '0b9f5e5b6c48aece44906639f0e0d225'}`

## 任务1：配位与重叠

- 候选接触对 n=`64942`（判据 `d <= 2r * 1.005`）
- **candidate coordination number** mean=`4.852393` （= 2×pairs/N = `4.852393`，一致：True）
- 此前报告的 mean coordination **即由候选接触对统计**，现正式命名为 **candidate coordination number**，不是求解器落盘 bond 配位。
- max overlap = `4.869631e-07` m（相对 2r：`4.904746e-04`）
- max_overlap=4.870e-07 m exceeds *setAccuracy=1e-15 and continuum 1e-12 placeholders; no separate DEM overlap-tolerance keyword found in inp. Capture distance for FEM face-bond ~0.25–0.30 mm (empirical, see 巴西劈裂现状记录) >> overlap.

### 求解器 bond 初始化条件（据输入说明/实测记录，非本轮求解）

- MaterialParticle v=`2.2`：1.5 < v <= 2.5 => DEM–DEM bonded + particle–FEM face bond (bond_fem), normal=displacement spring
- DEM–DEM：solver initializes particle–particle bonds at startup from proximity; no *Bond list in inp
- DEM–FEM：v=2.2 enables automatic FEM face parallel bonds on nearby continuum faces at init; empirical capture distance ~0.25–0.30 mm (not a keyword). After break, documented to degrade to penalty contact.
- FullContact=`1`；ContactDetectionAlgorithm=24

### 分区 candidate CN

- **loading_ends_|y|>=Rd-6r**：n=2637，mean=4.670458854759196，rattler=0.0018960940462646946，hist={'0': 5, '1': 32, '2': 111, '3': 319, '4': 660, '5': 806, '6': 515, '7': 170, '8': 16, '9': 3}
- **interior_not_boundary_not_loadend**：n=17361，mean=5.197108461494153，rattler=0.001094407004204827，hist={'0': 19, '1': 119, '2': 405, '3': 1301, '4': 3310, '5': 4918, '6': 4301, '7': 2256, '8': 628, '9': 97, '10': 7}
- **boundary_skin_3r**：n=8889，mean=4.161772977837777，rattler=0.003824952188097649，hist={'0': 34, '1': 251, '2': 833, '3': 1711, '4': 2379, '5': 2124, '6': 1145, '7': 362, '8': 46, '9': 4}
- **all**：n=26767，mean=4.852392871819778，rattler=0.002017409496768409，hist={'0': 54, '1': 372, '2': 1248, '3': 3048, '4': 5780, '5': 7220, '6': 5577, '7': 2671, '8': 687, '9': 103, '10': 7}

## 任务2：FEM 试样网格一致性

- **B0** specimen_fem_hash=`99629daef450ab11f58806177f837ce6` counts={'fem_left': 4927, 'fem_right': 4895} plates/cushion={'plate_bot': 2341, 'plate_top': 2279}
- **B1** specimen_fem_hash=`f10101849d7fd36fce6c74cfb6c6fde2` counts={'fem_left': 4927, 'fem_right': 4895} plates/cushion={'plate_bot': 1872, 'plate_top': 1904}
  - same_as_B0=False；Δfem_right=0 Δfem_left=0
- **B2** specimen_fem_hash=`732be657c78f4665cd9ac7d4b348c215` counts={'fem_left': 4927, 'fem_right': 4886} plates/cushion={'plate_bot': 2293, 'plate_top': 2252, 'cushion_bot': 830, 'cushion_top': 823}
  - same_as_B0=False；Δfem_right=-9 Δfem_left=0
- **B3** specimen_fem_hash=`8ac7839d0066ad4f30a48c238391ebe6` counts={'fem_left': 4927, 'fem_right': 4886} plates/cushion={'plate_bot': 2790, 'plate_top': 2800}
  - same_as_B0=False；Δfem_right=-9 Δfem_left=0

**解释**：Each Bi was Gmsh-meshed independently from a full geo (specimen+plates). Specimen CAD is the same, but tet discretization of fem_left/right can differ when global mesh context changes (plates/cushion/jaw). B2/B3 fem_right count drop of 9 vs B0 is a remesh artifact, not an intentional partition change. Specimen FEM mesh is NOT byte-identical across Bi — unexpected for a strict matrix; fix by freezing a specimen-only mesh (recommended next), not by changing xin/partition.

**本轮处理**：已报告非预期试样 FEM 网格漂移；**未**改 xin/分区；未强行覆盖原 INP。建议下一轮用「试样单次网格冻结 + 仅重网格边界实体」修订（需你确认后再做）。

## 任务3：B2 cushion

- 厚度 ≈ `0.0005000000000000004` m
- 材料：`{'itype': '11', 'rho': 1200.0, 'E': 400000000.0, 'nu': 0.35}`
- 单元体积 top/bot=`3.120000000000003e-07`/`3.120000000000003e-07` m³；质量 top/bot=`0.00037440000000000037`/`0.00037440000000000037` kg
- 连接行为：NOT ordinary contact-only. With v=2.2, solver auto-creates particle–FEM face bonds (bond_fem) on continuum faces within capture distance at initialization; FullContact=1 enables contact detection. After bond break → penalty contact (per docs).
- 颗粒–垫层间隙 `6.397684243486523e-09`；颗粒–板间隙 `0.0005000063976842439`
- 捕获 0.30 mm 内可能贴垫层的颗粒数 `229`；贴板 `0`
- 直接对原加载板：UNLIKELY for polar particles: plate_ymin - y_surf ≈ hc=0.5mm > capture~0.25–0.30mm; cushion intervenes. Do NOT assume interface network equals B0. Actual bond endpoints require a solver init dump.
- cannot_assume_same_interface_network=`True`

## 任务4：B3 curved jaw

- ±16.7059 mm is OUTER face half-width after radial thickness offset, NOT the contact projection. Contact arc ends remain at x=±pw=±12 mm.
- 设计接触半宽 pw=`0.012`；接触节点 x 范围 `(-0.012, 0.012)`
- 全部压板节点 x 范围 `(-0.0167058823529, 0.0167058823529)`（含外弧）
- 投影带 |x|≤12 内局部间隙：`{'n_particles': 13397, 'gap_min': 1.2454670281214497e-10, 'gap_max': 0.02497564424500342, 'gap_mean': 0.0117082654646696, 'gap_p50': 0.011513145813062464, 'frac_gap_lt_0p05mm': 0.04023288795999104}`
- 分箱：`[{'x_lo': -0.012, 'x_hi': -0.008, 'n': 987, 'gap_min': 2.6980337549574462e-05, 'gap_max': 0.023584619161785163, 'gap_mean': 0.010702716732016476}, {'x_lo': -0.008, 'x_hi': -0.004, 'n': 2810, 'gap_min': 6.569959804334641e-06, 'gap_max': 0.024664308116450127, 'gap_mean': 0.011750896906457236}, {'x_lo': -0.004, 'x_hi': 0.0, 'n': 2936, 'gap_min': 1.2454670281214497e-10, 'gap_max': 0.024900462647507955, 'gap_mean': 0.012080139181410073}, {'x_lo': 0.0, 'x_hi': 0.004, 'n': 2915, 'gap_min': 5.790748280193325e-09, 'gap_max': 0.02497564424500342, 'gap_mean': 0.01200656254758114}, {'x_lo': 0.004, 'x_hi': 0.008, 'n': 2758, 'gap_min': 6.469389213094312e-06, 'gap_max': 0.02457440143156478, 'gap_mean': 0.01170585500312372}, {'x_lo': 0.008, 'x_hi': 0.012, 'n': 991, 'gap_min': 2.6971961337465128e-05, 'gap_max': 0.02367392745940861, 'gap_mean': 0.01061641185378336}]`

- **近表面子集**（|x|<=12 且 Rd-rho<=3r）间隙：n=980, min=1.245e-10, max=1.102e-03, mean=4.100e-04, p50=3.010e-05, frac<0.05mm=0.5500
- 说明：投影带内全部颗粒的 gap_mean~11.7mm 含内部球，**不能**代表接触面间隙；以上近表面子集才用于接触评估。
- 共形评估：Rj=Rd concentric => geometric jaw coincides with specimen circle under the span; local gaps mostly near 0 at rim particles (min=1.2454670281214497e-10). This is wide conformal contact by design, not a narrow platen patch.

### 候选 B3b（不覆盖原 B3）

- geo：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B3b_curved_jaw_pw12_vertical\B3b_curved_pw12_vertical.geo`
- inp：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B3b_curved_jaw_pw12_vertical\B3b_fulldisk_matrix.inp`
- 整板 x 范围：`(-0.012, 0.012)`（竖壁，足迹对齐 ±12 mm）
- PE md5：`0b9f5e5b6c48aece44906639f0e0d225`

## 任务5：变化字段清单

- **B1**：['plate half-width pw 12→9.75; plate mesh']
- **B2**：['cushion_top/bot entities+Material; plate y shifted by hc; plate/cushion mesh; FEM remesh drift']
- **B3**：['plate shape curved concentric; plate mesh; FEM remesh drift; outer x±16.7 (radial walls)']
- **B3b_candidate**：['new: vertical side walls; footprint |x|<=12; does not replace B3']
- **forbidden_unchanged**：['ParticleElement coords/radii', 'xin', 'MaterialParticle / FEM rock / plate materials (except B2 cushion add)', 'timestep/damping/velocity/FullContact']

## 未做

- 未重布球、未改材料参数、未启动计算、未覆盖原 B0–B3 INP
