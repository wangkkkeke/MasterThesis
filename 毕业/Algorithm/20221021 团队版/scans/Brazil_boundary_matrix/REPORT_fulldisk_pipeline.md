# 完整圆试样 — DEM 核 / 网格 / INP 流水线报告（未求解）

## 1. 完整圆试样与 DEM/FEM 分区

- Rd=0.0255 m，t=0.026 m；xin（母版）=0.00975 m
- DEM：Disk∩|x|≤xin；FEM：左右扇区；连续体 inp **省略 dem_strip 实体**（与母版一致，颗粒占据该区）
- 分区示意：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\DEM_kernel_fulldisk\pack_xy.png`

## 2. 三维颗粒填充

- 中面切片：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\DEM_kernel_fulldisk\pack_midz.png`
- 北极局部：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\DEM_kernel_fulldisk\pack_pole_top.png`
- 南极局部：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\DEM_kernel_fulldisk\pack_pole_bot.png`

## 3. 堆积指标

- N=26767，r=0.0004964202676 m（沿用母版）
- phi_domain=0.606805（目标 0.6068，圆条带球心域体积口径）
- 孔隙率=0.393195
- 配位数 mean all/interior/boundary=4.8524/5.195771339075959/4.161772977837777
- rattler 比例=0.0020
- 最大重叠=4.87e-07 m（相对 2r：0.0004905）
- 最近邻 min/2r=0.999509525380687
- 越界计数 out_x/disk/z=0/0/0
- 极点邻近颗粒数 N/S=244/234

## 4. DEM–DEM bond endpoint 一致性

- 共用 PE md5：`0b9f5e5b6c48aece44906639f0e0d225`；各 Bi 是否一致：True
- 候选接触对（d≤2r×1.005）：64942
- DEM-DEM bonds are solver-initialized (MaterialParticle v + FullContact). candidate pairs here use d<=2r*1.005; identical PE across Bi => same init input, not a guarantee of dumped bond CSV without a run.
- FEM–DEM interface bonds: particles near |x|~xin against fem_left/right; same PE + same FEM partition for all Bi.
- B2：FullContact=1 => particle–cushion FEM bonds expected for B2; plate may lose direct particle bonds. No solver dump this round.
- **未启动求解**：无 VTK/CSV bond 端点清单；不能仅凭坐标断言求解器落盘 bond 字节级相同。

## 5. B0–B3 间隙 / 穿透 / 网格

### B0
- inp：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B0_baseline_reference\B0_fulldisk_matrix.inp`
- elsets：{'fem_right': 4895, 'fem_left': 4927, 'plate_bot': 2341, 'plate_top': 2279}
- gap：`{'case': 'B0', 'kind': 'flat', 'particle_y_surf_max': 0.025499993602315755, 'plate_contact_y_min': 0.0255, 'plate_contact_x_span': [-0.012, 0.012], 'gap_particle_to_plate': 6.397684243486523e-09, 'penetrate': False}`
- PE md5：0b9f5e5b6c48aece44906639f0e0d225
### B1
- inp：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B1_flat_DEM_only\B1_fulldisk_matrix.inp`
- elsets：{'fem_right': 4895, 'fem_left': 4927, 'plate_bot': 1872, 'plate_top': 1904}
- gap：`{'case': 'B1', 'kind': 'flat', 'particle_y_surf_max': 0.025499993602315755, 'plate_contact_y_min': 0.0255, 'plate_contact_x_span': [-0.00975, 0.00975], 'gap_particle_to_plate': 6.397684243486523e-09, 'penetrate': False}`
- PE md5：0b9f5e5b6c48aece44906639f0e0d225
### B2
- inp：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B2_flat_cushion\B2_fulldisk_matrix.inp`
- elsets：{'fem_right': 4886, 'fem_left': 4927, 'plate_bot': 2293, 'plate_top': 2252, 'cushion_bot': 830, 'cushion_top': 823}
- gap：`{'case': 'B2', 'kind': 'cushion', 'particle_y_surf_max': 0.025499993602315755, 'cushion_y_min': 0.0255, 'plate_y_min': 0.026, 'gap_particle_to_cushion': 6.397684243486523e-09, 'penetrate_cushion': False, 'penetrate_plate': False}`
- PE md5：0b9f5e5b6c48aece44906639f0e0d225
### B3
- inp：`D:\WK\毕业\Algorithm\20221021 团队版\scans\Brazil_boundary_matrix\B3_curved_jaw\B3_fulldisk_matrix.inp`
- elsets：{'fem_right': 4886, 'fem_left': 4927, 'plate_bot': 2790, 'plate_top': 2800}
- gap：`{'case': 'B3', 'kind': 'curved', 'particle_y_surf_max': 0.025499993602315755, 'plate_contact_y_at_pole': 0.0255, 'plate_contact_x_span': (-0.01670588235294117, 0.01670588235294117), 'gap_particle_to_jaw_min': 1.2454670281214497e-10, 'gap_particle_to_jaw_mean': 0.0117082654646696, 'radial_clearance_min': -3.469446951953614e-18, 'penetrate': False}`
- PE md5：0b9f5e5b6c48aece44906639f0e0d225

## 6. 相对 B0 的差异清单

| 算例 | 相对 B0 唯一几何/实体差异 |
|---|---|
| B0 | 基准：平压板 pw=12 mm |
| B1 | 平压板 pw=9.75 mm |
| B2 | 插入 cushion_top/bot + 对应 Material；板外移 hc |
| B3 | 压板改为同心凹面 Rj=Rd |

共用：完整圆试样、xin 分区、DEM 核、材料（除 B2 cushion）、加载/步长/阻尼/FullContact 控制。

## 7. 未做

- 未启动计算
- 未覆盖正式旧算例目录
