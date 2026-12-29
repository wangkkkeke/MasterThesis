# B 线上 V100（ctype=11）

规则：预计超过约 10 分钟的计算，一律 V100、`*CalulationType 11`；本机不做长算。

- 本机已终止 ctype=1 长算进程。
- 几何/压板/颗粒/材料未改；仅计算类型改为 **11**，`*step 20000000`。
- INP：
  - `B_HCP_D50T25_symbiotic_run.inp`（本目录）
  - `workbuddy_V100_inp_pack/08_B_HCP_D50T25_symbiotic_run_ctype11.inp`

拷到 V100 后用 FemDem 团队版（2026-11-02 / 现行 V100 包）跑。完成后回传 `out-*` 再按 `STAGED_CHECKLIST.md` 分阶段验收。
