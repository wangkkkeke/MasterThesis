# Case 4A-S1 结果：sig_t=1e4 Pa，nstep=1000，orf=1

**窗口结论：1000 步内未观察到断键（broken 全程为 0）。相对基线 short（sig_t=1e5）本窗动力学指标一致，十倍降 sig_t 未改变本窗断裂行为。**

## 运行前核查（已执行）

| 项 | 结果 |
|---|---|
| INP 路径（测试） | `scans/BPM_regular_feasibility/blackbox_minimal_tests/case04A_two_particle_bond_break_sigT1e4_orf1.inp` |
| INP SHA1 | `3032E25D86DB95E54EC0FCE581027C8B02FEADAD` |
| EXE | `2026-11-02-FemDem-团队版\FemDem.exe` SHA1 `831FD031E6FFC141E3E62EAF8372A03AA09502DF` |
| GPU DLL | `gpu_User_solver.dll` SHA1 `405238C6956811B494F92B16AEA778D71560CD6A`（ctype=1 本机 CPU，未用 GPU） |
| 相对基线差异 | 仅 `sig_t`：1e5 → 1e4；`tau_s` 仍 1e5；其余未改 |
| 输入文件 | 未修改 |
| stdout | 未重定向（Wait 无 redirect） |
| 历史输出覆盖 | 开跑前 `out-case04A_two_particle_bond_break_sigT1e4_orf1` 不存在 |

## 运行身份

| 项 | 值 |
|---|---|
| Build | MultiFracS 8.6.02 Build 2026-11-02 |
| ctype | 1 |
| nstep / orf | 1000 / 1 |
| 墙钟 | ~99 s（控制台 step1→1000 段约 86.5 s） |
| exit | 0 |
| 归档 | `blackbox_minimal_tests/out-case04A_two_particle_bond_break_sigT1e4_orf1/` |
| 归档内容 | dem-particles×1000、dem-bonds×1000、`z-time-step.dat`、`zConsolePrint.dat`、`RUN_IDENTITY.txt`、`result_summary.json` |

## 逐步提取（VTK 按 STEP 对齐，共 1000 帧，STEP 1…1000）

| 检查 | 结果 |
|---|---|
| 初始键数量 | **1** |
| 初始 broken | **0**（首帧未断；非“初始化即断”） |
| 首次 broken=1 | **无**（本窗未观察到） |
| 断前最后完整帧 | step=1000（全程完整） |
| n−2 / n−1 / 断帧 / n+1 / n+2 | 不适用（无断帧） |

相对伸长定义：δ = dist − dist₀，dist₀(step1)=0.00200001 m（与基线 short 相同）。

| 量 | 本窗 |
|---|---|
| 初始 Fn | 1.57079633e−5 |
| 初始 v_rel | ≈ +0.100 m/s |
| 最大 δ | step **905**，δ≈**5.7535×10⁻⁶ m** |
| 最大 \|Fn\| | step **907**，Fn≈**0.009069** |
| v_rel 变号 | step **907**（拉回开始） |
| 末帧 | broken=0，Fn≈0.008951，δ≈5.677e−6，v_rel≈−0.016 |
| 总动量 px | 全程 **0**（\|px\|_max=0） |
| DEM 动能 | 初 ≈2.62e−8 → 末 ≈6.82e−10；极值区间内连续变化，无断键相关突变 |
| 断后自由分离 / 速度异常突变 | 不适用（未断） |

与基线 `out-case04A_two_particle_bond_break_orf1_short` 对照：n、d0、max_δ、max_Fn、变号步、初/末 Fn、broken 序列 **数值一致**。

## 结论（按授权问题逐条）

1. **sig_t 降低十倍是否改变断裂行为？**  
   在本 1000 步窗口内：**否**。仍全程 unbroken，拉伸—回弹形态与基线 short 一致。

2. **首次断键发生在哪个输出步？**  
   **本窗口未观察到断裂。**

3. **断裂前最后有效 Fn 和 delta？**  
   无断键帧；全程最后完整帧（step=1000）Fn≈0.008951，δ≈5.677×10⁻⁶ m。窗内峰值 Fn≈0.009069（step907），峰值 δ≈5.754×10⁻⁶ m（step905）。

4. **断裂后动量是否守恒？**  
   无断后阶段可评。键完整阶段 px 全程为 0。

5. **是否发生明显动能变化？**  
   有弹簧约束下的 KE 交换（初高末低），**未出现断键时刻的异常速度/动能突变**（因未断）。不把 KE 跳变当作通过标准。

6. **对断裂判据能支持什么、仍不能支持什么？**  
   - **能支持**：本构建下，仅将 `sig_t` 从 1e5 降到 1e4，在 T≈1e−4 s、orf=1 窗口内**不足以触发**可观测断键；断键对 `sig_t` 在该量级不敏感，或判据并非简单 `σ_t·A` 与当前 VTK `normal_force`/`δ` 直接对应。  
   - **仍不能支持**：真实断键公式、临界 Fn/δ、面积假设；亦不能据此断言“降 sig_t 永远无效”——仅本窗口未观察到断裂。  
   - 不得把本负结果写成“断键实现故障”。

## 停止

仅运行了授权的一个 INP。未改其他材料参数、未再降 sig_t、未改 v_sep、未延长 nstep、未跑其他变体。等待进一步授权。
