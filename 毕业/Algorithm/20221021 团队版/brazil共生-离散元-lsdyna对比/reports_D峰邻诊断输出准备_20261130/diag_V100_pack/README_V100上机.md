# D0 + D1 诊断包（仅 V100 上机，本地不跑）

基准物理：正式 `D_d50pack_symbiotic_v2p2_ctype11`  
求解器：`团队版-2026-11-16` / ctype=11  

**禁止：** 覆盖 `out-D_d50pack_symbiotic_v2p2_ctype11`；改材料/几何/v/vy/dt。

## 文件

| 文件 | 用途 | 相对正式仅改 |
|---|---|---|
| `D_diag_D0_initface_ctype11.inp` | 抓 init `FEM面粘结` | Monitor=2000；Console=100；orf=20000；`*step 2000` |
| `D_diag_D1_peak_orf20k_ctype11.inp` | 峰邻加密 VTK | Monitor=2000；orf=20000；`*step 300000` |

材料行未改（含 v=2.2、sig_t、kn/kt）。

## V100 操作

1. 两份 inp 拷到 V100 工作目录（建议独立子目录，如 `diag_D_peak_D0D1/`）。  
2. 用与正式 D 相同的 `FemDem.exe`（8.7.97 / 2026-11-16）。  
3. **先跑 D0**：控制台重定向到文件，确认出现  
   `[DEM3D] 初始化完成: … 颗粒粘结 …, FEM面粘结 …`  
   早停即可，不必等满。  
4. **再跑 D1**：独立输出目录；预期 dem-bonds 步号含 100000 / 120000 / 140000 / … / 200000 / 300000。  
5. 结果拷回本机后放入独立目录，**不要**写入正式 `out-D_...`。

## 拷回后请保留

- D0：控制台全文（至少含 init 面粘结行）  
- D1：`z-BD-*.csv`、`zMonitor-Node-plate_*.csv`、`*-dem-bonds-{100000,120000,140000,160000,180000,200000,300000}.vtk`（有则全留）
