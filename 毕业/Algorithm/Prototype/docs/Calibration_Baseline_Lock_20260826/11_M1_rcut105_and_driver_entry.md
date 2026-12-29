# M1 rcut 锁定补充（2026-08-26）

**决策：** M1 继续；**`rcut = 1.05 × SPACING` only**（不用 1.42）。

**定位：** M1 = 第一代干净离散标定基线，**不是**随机致密等价模型。  
标出的 kn/Ft 仅证明“在该离散基准上的涌现”；**不得**直接宣布为最终 BR2 材料参数。

**试样：** `W=0.048, H=0.100`（12×25 整数对齐）  
**明文：** `Calibration specimen ≠ BR2 specimen`

**分层：** M1 → E/ν 与 Ft 映射 → M2 随机 packing 迁移性 → BR2

**实现入口（独立 driver）：**
- 源码：`driver/driver_calib_m1_rect.c`
- `make calib_m1_elastic` → `Result/CALIB_M1_elastic/`
- `make calib_m1_tension` → `Result/CALIB_M1_tension_Ft*/`（T2 骨架；首轮不调 Ft）
