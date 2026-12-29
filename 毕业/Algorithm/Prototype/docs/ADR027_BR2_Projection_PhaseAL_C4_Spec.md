# ADR027 — Phase AL: C4 内部传力路径最小诊断规格

**状态：** SPEC FROZEN；AL1 已跑（见 `docs/ADR027_BR2_Projection_PhaseAL_Result.md`）
**日期：** 2026-08-13
**前置：** AK_NETWORK_CARRIES_BR_TENSION；N2 长期框 = C4
**红线：** packing / Bond topology / kn/ks / strip / loading / Proxy=0 / CAP-N′ / C2 form=T0 / ATTACH spring 冻结
**禁止：** hop1 x/v 写入（AK1 诊断不得产品化）· AJ 跳过压缩键 · kn 扫描 · 判 M2

---

## 0. 要回答的唯一问题

> 用 **力/等效应变通道**（不规定 hop1 位移）把界面 FEM 水平伸长送进 hop1 后，Bond 网络是否像 AK1 一样把拉伸传到 hop2/盘心？

若是：C4 方向成立，下一实现做通道而不是改 Bond。
若 hop1 仍内向：通道幅值/形式不够，仍不是网络问题。

## 1. 传什么量

界面 FEM 无条带内节点。与 AK1 同一外推：

```text
eps = |uBx_iface / x_iface|
u_target(hop1) = eps * x0_hop1     # 巴西水平伸长，外向
```

`uBx_iface` 取该 hop1 最近界面附着点 B 的 FEM 水平位移（与 C2 同源 `pc_attach_bx - B0`，按 y 最近匹配；禁止 nearest 到条带外远场节点当应变）。

通道力（只加在 hop1，与 C2 同构、不写 x/v）：

```text
Fx = k_c4 * u_target
Fy = 0
Fz = 0
```

`k_c4` 诊断默认 = 现有 `k_ch`（C2 的 k）。本规格不扫 k。

反力：等大反向加到对应界面三角节点（权重 w，与 C2 `apply_one` 相同），保证 DEM→FEM 可审计。不加到 ATTACH 球上（避免与 C2/spring 在 ATTACH 对消）。

## 2. 作用层

| 层 | AL0 (AD0) | AL1 (C4.0) | AK1（对照，已完成） |
|---|---|---|---|
| FEM | 原样 | 原样 + hop1 反力 | 原样 |
| ATTACH | C2 + spring | 同左，不改 | 同左 |
| hop1 | 仅 Bond | **+C4 力，仍 FREE** | x 被规定（非产品） |
| hop2 / center | FREE + Bond | 同左 | 同左 |

Proxy 门：`sphere_motion_mode[hop1]=FREE`；零 x/v 覆盖。

## 3. 对照门（first_break，不判 M2）

相对 AD0 / AK1：

| 门 | 通过 |
|---|---|
| P0 | Proxy=0，hop1 无 x/v 写 |
| P1 | hop1 `ux_out` > 0 |
| P2 | hop2 `ux_out` > 0 |
| P3 | 盘心水平键 sep≥app 且 `fn_mean>0`（AK1：9/9，fn=+2.09） |

不把门设成 `c01_net>0`（AK1 亦未过；竖向斜向压缩可并存）。

裁决：

- P0–P3 全过 → `AL_C4_FORCE_PATH_WORKS`（C4 可进产品原型）
- P0+P1 过、P2/P3 不过 → `AL_HOP1_OUT_DEEP_FAIL`（与 AK 矛盾，需查实现）
- P1 不过 → `AL_FORCE_NOT_ENOUGH`（改通道形式/作用点，仍不改 Bond/kn）

## 4. 明确不做

删/跳过 down-comp · immortal · 调 kn/packing/strip/gap/loading · C2 form 扫描 · 扩 attach 冠当治疗 · hop1 位移绑定产品化 · 宣称 M2。

---

实施检查清单:

1. 诊断开关默认 0：`proto_c4_hop1_force_enable`
2. hop BFS 后标记 hop1；每步用界面 B 的 `uBx` 外推 `eps`、`u_target=eps*x0`
3. 对 hop1 加 `Fx=k_ch*u_target`，反力按最近 attach 面权重回 FEM 节点
4. 禁止写 hop1/hop2/center 的 x/v
5. 复用 AD0 driver 跑 AL0=AD0 基线对照、AL1=C4.0
6. 导出与 AK1 同口径 gates：hop1/hop2 ux_out、center horiz sep/fn、proxy_gate
7. 写 ADR 裁决；不改产品默认

*Phase AL spec frozen. AL1 ran; see PhaseAL_Result.md. Default off.*
