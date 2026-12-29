# Case 1 自由飞行试算结果

**状态：通过（匀速保持）**

## 运行身份

| 项 | 值 |
|---|---|
| exe | `2026-11-02-FemDem-团队版\FemDem.exe` |
| SHA1 | `831FD031E6FFC141E3E62EAF8372A03AA09502DF` |
| INP | `case01_free_flight.inp`（ctype=**1**） |
| 输出 | `blackbox_minimal_tests/out-case01_free_flight/`（自 exe 旁拷贝） |

## 关键结果

| 检查 | 结果 |
|---|---|
| 实际 deltM（`z-time-step.dat`） | **1.00e-07**（与 INP 一致） |
| dem-particles VTK | 101 帧；STEP=1,100,200,…,10000 |
| STEP 间隔 | 100（首段 1→100 为 99）；**与 orf=100 一致** |
| dem-bonds | **无** |
| mass | 1.04719755e-05（与 4/3 π r³ ρ 一致） |
| 全帧 \|v−v0\| | **0**（v 恒为 (1,0,0)） |
| 全帧 \|x−(x0+v0·TimeValue)\| | ≤ ~2e−16 m（数值噪声） |
| vy, vz | 全程 0 |

末帧：step=10000，t≈0.001 s，x=0.001 m，与 x=v0·t 一致。

`z-damp.dat`：`DampNode` 记为 `0,1,0`（关闭）；`DampStrainRate`/`DampContact` 为 0。

## 结论

在本机 ctype=1、无重力、无 DampNode、单 DEM、远离 scaffold 条件下，**积分器对自由颗粒保持匀速直线**。  
后续碰撞/断键异常若出现，不宜先归因于“无力状态下的速度漂移”。

未启动 Case 4A-pre / Case 3（等待确认后继续）。
