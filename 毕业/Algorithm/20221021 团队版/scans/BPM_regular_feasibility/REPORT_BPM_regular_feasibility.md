# 规则 BPM 核可行性（BCC/FCC，只生成候选核）

范围：外部 Python 生成 `*ParticleElement`；不混用 `*MaterialSph` 正 dx 填充；不建 R0–R3；不改随机核；不求解。

## 0. 建键判据（源码）

- **[未知]** 工作区无 MultiFracS C/C++ 源码，`DEM–DEM` 初始化距离/邻域判据未能从源码确认。
- **[观测]** `inp`/`*MaterialParticle` 说明：v=2.2∈(1.5,2.5] → DEM–DEM 粘结 + DEM–FEM 面粘结（位移弹簧）；不给出数值距离阈值。
- **[约定]** 本报告 DEM–DEM **几何候选**边：d ≤ 2r×1.005（分析惯例，≠真实 bond）。
- **[经验/未证实]** DEM–FEM 面粘结捕获距离先前审计约 0.30 mm；**非**关键字，不得当作源码判据。

## 1. 共同几何与晶格

- Rd=0.0255, xin=0.00975, t=0.026, r=0.0004964202676 m
- 球心：x²+y²≤(Rd−r)²，|x|≤xin−r，z∈[r,t−r]
- 取向：identity (crystal axes // xyz)；原点平移：[0.0, 0.0, 0.0]
- BCC：a=4r/√3（NN 相切）；FCC：a=2√2 r（NN 相切）

## 2. 密实度

- V_center_domain ≈ 2.260332e-05 m³
- V_dem_body（条带实体）≈ 2.521238e-05 m³

| 核 | N | phi_center | phi_dem_body | 理想无限晶格 phi |
|---|---:|---:|---:|---:|
| random | 26767 | 0.606827 | 0.544030 | — |
| BCC | 30910 | 0.700751 | 0.628235 | 0.6801747615878316 |
| FCC | 33732 | 0.764728 | 0.685591 | 0.7404804896930609 |

理想参考：SC≈0.5236，BCC≈0.6802，FCC≈0.7405（无限相切晶格）。
**为何与随机核不同**：相切 BCC/FCC 的无限密实度本身高于本随机核；裁剪到条带后仍接近其理想值量级，未强行压到随机核 phi。

**密实度匹配（仅理论，未改粒径、未生成膨胀核）**：
- To match random phi_dem_body without changing r, expand lattice constant; NN gap opens and may fall outside geometric contact tolerance 2r*1.005.
- 目标随机 phi_dem_body=0.544030；BCC 理想相切 phi=0.6802 → 线性放大 s≈1.0773，NN 间隙≈76.7 μm；膨胀后仍落在 2r×1.005 内？**False**
- FCC 理想相切 phi=0.7405 → s≈1.1082，NN 间隙≈107.5 μm；膨胀后仍落在容差内？**False**
- 结论：若强行用放大晶格追齐随机密实度，几何候选近邻网络会**断开**；故本轮保持相切晶格并报告更高 phi。

## 3. 连通 / 配位 / 界面（几何候选）

| 核 | 边数 | CN̄ 全/内/边 | rattler | 最大连通占比 | 分量数 | iface emp | 顶/底带 |
|---|---:|---|---:|---:|---:|---:|---|
| random | 64942 | 4.85/5.14/4.06 | 0.0020 | 0.9979 | 56 | 1715 | 2801/2761 |
| BCC | 115928 | 7.50/8.00/5.83 | 0.0000 | 1.0000 | 1 | 1804 | 2816/2684 |
| FCC | 191902 | 11.38/12.00/9.46 | 0.0000 | 1.0000 | 1 | 2376 | 2880/3150 |

### Fabric（候选边方向）

- random: eig=[0.338, 0.3313, 0.3307], anisotropy=0.0072
- BCC: eig=[0.3334, 0.3333, 0.3333], anisotropy=0.0001
- FCC: eig=[0.3356, 0.3329, 0.3316], anisotropy=0.0040

### 重叠 / NN

- random: max_overlap=4.869558142550634e-07, n_overlap_pairs=54746, nn_mean=0.0009928469768137394, nn_min=0.000992353579385745
- BCC: max_overlap=4.5049597732771396e-13, n_overlap_pairs=0, nn_mean=0.0009928405347519726, nn_min=0.000992840534749504
- FCC: max_overlap=1.0861689152263931e-13, n_overlap_pairs=0, nn_mean=0.0009928405350913855, nn_min=0.0009928405350913831

## 4. 结论（仅几何网络）

- BCC：**几何网络可行**
- FCC：**几何网络可行**

不得外推为：真实求解器 bond 网络已可行，或材料已校准。

## 5. 文件

- `BCC_ParticleElement.txt`
- `BCC_connectivity.png`
- `BCC_fabric.png`
- `BCC_interface.png`
- `BPM_regular_feasibility.json`
- `FCC_ParticleElement.txt`
- `FCC_connectivity.png`
- `FCC_fabric.png`
- `FCC_interface.png`
- `REPORT_BPM_regular_feasibility.md`
- `pack_BCC.xyz`
- `pack_FCC.xyz`

本轮未修改正式 INP，未启动求解，未建立 R0–R3。
