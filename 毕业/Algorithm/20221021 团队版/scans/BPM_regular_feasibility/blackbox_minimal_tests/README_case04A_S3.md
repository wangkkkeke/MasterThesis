# Case 4A-S3：v_sep×4（相对 S1）单因素草案说明

草稿黑箱试算，非正式验收算例。

## 目的

承接 S2（sig_t=1e4，v_sep=0.20，1000 步未断）。本轮**保持 S2 材料与几何不变**，仅将初始相对拉伸速度再提高一倍至 0.40 m/s。

## 文件

| 文件 | 说明 |
|---|---|
| `case04A_two_particle_bond_break_sigT1e4_vsep4x_orf1.inp` | S3 草案 |
| 基线 | `case04A_two_particle_bond_break_sigT1e4_vsep2x_orf1.inp`（S2，不覆盖） |

预期输出目录：`out-case04A_two_particle_bond_break_sigT1e4_vsep4x_orf1`。

## 唯一力学变量

| 粒子 | S2 vx | S3 vx |
|---|---|---|
| 左（x=−0.001） | −0.10 m/s | **−0.20 m/s** |
| 右（x=+0.001） | +0.10 m/s | **+0.20 m/s** |
| v_rel | 0.20 m/s | **0.40 m/s** |

相对 S1（v_rel=0.10）为 4 倍；相对 S2 为 2 倍。方向：相互远离。ifix=0。

## 沿用 S2（未改）

r=0.001，中心距=2r，MaterialParticle.v=1.0，kn=kt=1e6，sig_t=1e4，tau_s=1e5，zeta/cfl，阻尼与时间步，nstep=1000，orf=1，ctype=1。

## 条件性对照预期（非硬性验收）

若线性响应延续：相对 S2，δ_max≈2×，Fn_max≈2×，初始相对 KE≈4×；峰值步可能仍近 step905。

## 运行后（待授权）

断键则提 n−2…n+2；未断则只报最大 Fn/δ 及相对 S2 差异，不自动改参。

## 授权边界

本轮仅新建草案与静态审查；**未开算**。
