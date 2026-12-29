# V100 INP 包（HCP 标定 / HCP–BCC 对照）

几何冻结：HCP θ=25°, fx=0.417, fy=1/3, fz=0（Stage 1）。
FEM 条带/压板/监视器与 HCP 标定基准同一骨架。BCC 仅替换 `*ParticleElement` 为 `BCC_phaseopt`。

## 上机顺序

1. `01_HCP_gpu_smoke_ctype11.inp` — CUDA 冒烟（已通过）
2. ~~`02_BCC_init_smoke_ctype11.inp`~~ — 旧 phaseopt，界面单侧，**作废作基准**
2b. **新 BCC 冒烟（先跑）：**
   - `02b_BCC_iface_smoke_tw20_fx0_fy025_fz08_ctype11.inp`（主选，g≈0.020/0.020）
   - `02b_BCC_iface_smoke_tw30_fx0p60_fy0p25_fz0p40_ctype11.inp`（捕获窗，g≈0.023/0.025）
3. 等本机 P1 通过后：`03_HCP_P2_sigt_*.inp` 强度扫描
4. P2 选定后改 `04_HCP_P3_...` 的 sig 再跑破坏模式
5. `05_BCC_layer1_...` 同微观参数长跑
6. `06_BCC_layer2_...` 再标定到同一宏观强度

## 边界

- 压板–颗粒间隙约 0.684 mm；接触约 1.14e6 步（vy=-0.05, dt=1.2e-8）
- 本包一律 `ctype=11`；本机 P1 仍为 `ctype=1`
- 不回扫 θ/fx/fy；不把旧 BCC 长跑直接当第二层对照


## BCC-tw20 冻结长跑（替换旧 05/06）

- `05_BCC_tw20_layer1_same_micro_long_ctype11.inp` — 层-1 同微观参数（8e6）
- `05b_BCC_tw20_P1_loading_probe_ctype11.inp` — 加载探针（1.6e6）
- `06_BCC_tw20_layer2_recalib_TEMPLATE_sigt5e6.inp` — 层-2 模板（标定后改 sig）
- 旧 phaseopt 版 `05_BCC_layer1_...` / `06_BCC_layer2_...` 作废
