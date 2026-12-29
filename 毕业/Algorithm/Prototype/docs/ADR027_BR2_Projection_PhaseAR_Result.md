# ADR027 — Phase AR: 水平传力机制链

**状态：** AR8 诊断完成；未改拓扑 / kn / C4  
**红线：** 不判 M2；first_break 仅观察  
**OUT：** `Result/BR2_Projection_PhaseAR_*`

---

## AR7（冻结）

> **AR7：多层水平拓扑已建立，但水平变形在 hop1 层发生自锁，hop1→hop2 为主要传递瓶颈。**

| 项 | 值 |
|----|----|
| drop_layer | 1 |
| η(0→1) | 0.75 |
| η(1→2) | 0.015 |
| self_lock | 1 |
| ux1 / ux2 / center | 3.32e-9 / 5.10e-11 / 0 |
| G0-A 拓扑 | C01-H=486, w1H=202, C12=638, max_hop=5 |

---

## AR8（只诊不改）

克隆 AR6M/AR7。L1=层内水平力向**向内** C12 重分配；L2=η(1→2) 明显高于 0.015。

| 门 | 结果 |
|----|------|
| L1 | FAIL |
| L2 | FAIL |
| 判决 | `AR8_C12_NOT_INWARD` |

四问：

1. w1H 来源：`W1H_FROM_RELATIVE_STRETCH`（202 条全是同侧邻键，无左右跨条）
2. 对称平衡：`SYM_BY_C12`（斜向 C12-O / W1-O 的 |Fx| 远大于 w1H）
3. C12-H 为何不向内加力：`C12H_LATERAL_NOT_INWARD`（322 条 C12-H **全部同排横向**，inward=0；|du_n| 约为 w1H 的 1/7.5）
4. 竖/斜锁层：`VO_LOCK_NO`（不是竖键把层锁死；缺的是向内水平跨层）

---

## AR9-G（冻结）

分岔 **B_geometry**：`wide=keep=active`，近水平 inward≤30° = 0；≤45° inward = 68。不是 CAP-N′。

## AR10-G（step0 层错位扫描）

唯一变量：奇数 y-bin 横向错位 `0.25/0.5/0.75·sp`。三档均 `AR10G_STILL_NO_INWARD30_HAS45`，`inH=0`，overlap=0。

硬几何事实（`rcut=1.42·sp`、邻行 `dy≈sp`）：
- 邻行可达的最小倾角 ≈ **44.8°**（`dx_max≈1.01·sp`）
- 要 ≤30° 需 `dx≈1.73·sp`、`λ≈2.0`，**超出冻结 rcut**
- 故仅靠行错位、不改 λ/密度，**不可能**自然产生 `C12 inward ≤30°`

## 下一步（未执行）

须另开：要么放宽邻接尺度（λ/rcut，破冻），要么改层间 |dy|（非纯 x-错位），要么接受 ≤45° 作为临时传力定义。仍不加密、不改 kn/C4。
