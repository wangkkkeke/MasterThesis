# ADR027 — Phase AB: Boundary Load State Minimal Correction

**状态：** COMPLETE
**日期：** 2026-08-13
**配置：** 固定 Z1 CAP-N′ oblique 最小拓扑；仅改 C2 form
**红线：** 不改 packing / Bond 拓扑 / kn/ks / gap_tol / strip / loading / Proxy；不判 M2
**OUT：** `Result/BR2_Projection_PhaseAB_AB0/` `..._AB1/` `..._AB2/` `..._Compare/`

---

## 0. 因果句

> Clamping or redistributing C2 alone cannot flip cross_0_1 from NET_IN. AB1 raises F_interface but leaves compression-dominated hop1; AB2 flips bond counts toward tension and raises center sep, yet |compression| still dominates net.

## 1. 设计

| case | C2 form | 意图 |
|---|---|---|
| AB0 | T0 | AA/Z1 基线 |
| AB1 | T3 clamp | 局部 C2 内向置零 |
| AB2 | T1 redistribute | 总外向力守恒，等额外向 |

T3 为诊断 form（`enable` 默认仍 0）。不改产品默认路径。

## 2. 硬门结果（first_break）

| | AB0 | AB1 | AB2 |
|---|---|---|---|
| F_interface | +22.7 | +104.2 | +20.5 |
| c01_net | -214.5 | -205.2 | -229.1 |
| comp/ten | 50/18 | 50/18 | 18/50 |
| fout in/out | 50/18 | 50/18 | 18/50 |
| hop1 ux_out | ~0- | ~0- | ~0- |
| center sep/app | 8/10 | 8/10 | 14/5 |
| AB1-1 iface≥0 | PASS | PASS | PASS |
| AB1-2 c01≥0 | FAIL | FAIL | FAIL |
| AB1-3 hop1 ux | FAIL | FAIL | FAIL |
| AB1-4 no cancel | FAIL | FAIL | FAIL |

## 3. 解读

1. **AB1**：去掉 C2 局部内向后，iface 变大，c01 仅略改善（−214→−205），仍压缩主导。说明 AA 的“边界 primary”不能被 **仅 C2 clamp** 治愈；ATTACH spring 内向与网络几何响应仍在。
2. **AB2**：总外向再分配改变了键计数（拉伸多数），盘心 sep 升至 14，但少数受压键幅值更大（sum_comp≈−317），c01 更差。是**分布**问题有运动学迹象，但不足以翻净力。
3. **不是**全局 C2 反号；**也不是**“clamp 一下就通”。

## 4. 结论

overall=**AB_PARTIAL_KINEMATIC_HINT**。外向运动学链未恢复。不进 BR2 M2。不调 packing/kn。

OPEN（另令）：若继续修正边界，需把 **ATTACH spring 与 C2 一并**纳入载荷状态契约，或回到 AA3 的混合来源设计下一最小试验；本 Phase 已证明 **C2-form-only 不够**。

*Phase AB boundary load-state. No M2.*
