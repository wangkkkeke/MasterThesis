# Case 4A-pre 键初始化检查结果

**状态：成键确认通过**

## 运行身份

| 项 | 值 |
|---|---|
| exe | `2026-11-02-FemDem-团队版\FemDem.exe` |
| INP | `case04A_pre_bond_init_check.inp`（ctype=1） |
| 输出 | `blackbox_minimal_tests/out-case04A_pre_bond_init_check/` |

## 关键结果

| 检查 | 结果 |
|---|---|
| 粒子数 | 2，全程静止，v=0 |
| 中心距 | **0.002 = 2r**（step 1 与 step 10） |
| dem-bonds VTK | 有；STEP=1…10（orf=1 与粒子 VTK 一致） |
| 键条数 | **恰好 1** |
| 端点 | 连接两粒中心（键长 0.002） |
| broken | 全程 **0** |
| normal_force | 全程 **0**（无拉伸、无相对运动） |

## 结论

在本机构建、ctype=1、`MaterialParticle.v=1.0`、两粒精确相切且速度为零的条件下：

- **会生成 1 条完整 PP 键**；
- 静置 10 步不断、无力。

因此 Case 4A 拉伸案的“先成键再拉断”前提成立。  
未启动 Case 4A 拉伸或 Case 3（等待确认）。
