# Stage2 诊断报告 — stage2b

STATUS: 接触/弹性诊断；**非**正式验证 PASS；**非**断裂结果

- OUT: `out-Cornejo_skew_v01_stage2b_elastic`
- steps end = 250000, t_mech end = 1.375805e-04 s
- load_head Uy end = -1.375805e-04 m, Vy = -1.000000e+00 m/s
- load_head Fy end/maxabs = 4317.6890 / 9326.6420 N
- support_L Fy end/maxabs = 0.0000 / 102.4850 N (Monitor 语义参考 SENDB：固定垫块 Monitor 可能恒 0，**不得**直接当接触反力)
- support_R Fy end/maxabs = 0.0000 / 156.2338 N
- support_L/R Uy end = 0.000e+00 / 0.000e+00 m (期望≈0)
- zmhis: Ek_end=1.880e-01, Es_end=1.635e-01, Ecn_end=2.694e-03, damage_volume max=0.000e+00

## VTK 位移抽样（末帧）
- 跨中底部平均 Uy = -8.658061e-05 m
- 跨中顶部平均 Uy = -1.291097e-04 m
- 近支座底部平均 Uy = 5.313418e-06 m

## 检查表
- PASS: 压头按规定速度运动
- PASS: 支座垫块 Uy 近似锁死
- PASS: 接触法向能 Ecn 增长（接触激活）
- PASS: 应变能 Es 增长（弹性储存）
- PASS: 无损伤（弹性诊断期望）
- PASS: 动能未失控爆炸（Ek 有限）
- PASS: 压头 Monitor Fy 非恒零（加载端接触）
- PASS: 三点弯形态：跨中下挠大于近支座
- PASS: 跨中顶部向下运动

## Verdict: Stage2 诊断 **条件通过**（可进入 Stage3 探索性断裂）

仍属探索性通道；未证明准静态、未标定 Gf、未冻结为论文正式算例。

显式稳定时间步见 OUT `z-time-step.dat`（本模型约 dt≈5.5e-10 s）。
- 图: `05_stage2b_monitor_energy.png`
