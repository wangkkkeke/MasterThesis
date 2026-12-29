# Stage3a 记录 — 无接触（已中止，保留版本）

- **INP：** `Cornejo_skew_v01_stage3_fracture.inp`（gap_head=0，与 Stage2 同网格）  
- **现象：** `*excavate dem_mid` 成功（3276 粒、8700 粘结），但压头 Monitor Fy≈0、Ecn=0。  
- **原因【技术判断】：** 规则点阵颗粒半径 \(r=dx/2=1\,\mathrm{mm}\)，开挖后有效接触面低于名义顶面；压头在 gap=0 下行程不足以建立 FEM 垫块–DEM 球接触（类比巴西算例负 gap）。  
- **处置：** 中止；归档 `archive_out/out-stage3a_nocontact/`。  
- **后续：** Stage3b 采用压头下压重叠 1.5 mm（`v01b_overlap`）再算。  
- **不**将 Stage3a 标为断裂结果或 PASS。
