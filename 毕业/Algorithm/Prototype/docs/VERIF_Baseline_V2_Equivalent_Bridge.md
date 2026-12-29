# Verification Framework — Baseline V2 (Pre-partition Equivalent Bridge)

**Document type:** Verification + research phase lock  
**Status:** V1 closed · V2 law-building · **thesis framing frozen (restrained)**  
**Not:** Overlay V1 claim; never `C0_VERIFIED` from V2; do not mix with V1 e≈5.9%.

---

## 0. V2 overall research question (formal)

> **在真预分区 FEM–DEM 共生模型中，桥接区如何通过有限剪切刚度建立等效弯曲承载能力，以及这一有限剪切刚度最优区间是否具有跨离散尺度的稳定性。**

| 半句 | 焦点 |
|------|------|
| 桥接区如何通过有限剪切刚度建立等效弯曲 | **机理 Mechanism**（主语：Bridge） |
| 有限剪切刚度最优区间是否跨离散尺度稳定 | **稳定性 Universality**（finite optimal shear region） |

→ 论文定位：**机理 / 稳定性研究**，不是单纯参数调优。

English sketch: *how the pre-partition bridge establishes equivalent flexural capacity via finite shear stiffness, and whether this finite optimal shear-stiffness region is stable across discrete length scales.*

---

## 1. Three-layer claims (thesis restraint)

### Layer A — 现象层 **Phenomenology (done)**

**可写（observation 基础）：**  
**观察到**一个 **低 ks/kn 最优区间**，在**当前模型和桥拓扑（T2）**下可**显著改善**桥接区的等效弯曲响应（相对 ks=0 的超软失配）。  
该结论的适用范围限定为：**当前桥拓扑（T2）及当前离散键模型**；拓扑或 bond 本构变更后须重新界定。  
具体网格最优点（如 0.02 或 0.01）仅是 **Observation**，非定律常数。  
说明：最优 e 约 0.11–0.24 量级（已达既定 VERIFY 线，尚未与纯 FEM 基本一致），故用“显著改善”而不用暗示“几乎完全恢复”的表述。

### Layer B — 稳定性层 **Stability / Universality (in progress)**

**研究问题（U1 正式表述）：**  
> 在保持桥拓扑和材料参数不变的条件下，改变 DEM 离散尺度后，Bridge 是否仍存在一个低 ks/kn 的最优区间，并保持相近的等效弯曲响应？

| 可写强度 | 允许措辞 | 禁止措辞 |
|----------|----------|----------|
| **Strong evidence** | U1 设计已冻结；计算已完成；比较逻辑一致；**不得把 0.02 当预设答案** | — |
| **Observation** | 在**当前可行**离散尺度内，best 落在 **低剪区间（约 10⁻² 数量级）**，非高 ks 区 | “最佳 ks=0.01/0.02 是普适常数” |
| **Not yet conclusion** | — | “低 ks/kn 区间**具有普适性**” |

**稳健结论（当前）：**  
> U1 **初步支持**该低剪切刚度最优区间具有**一定稳定性**；跨更宽参数空间（Gap / kn_scale / 桥长等）的**普适性仍待验证**。

### Layer C — 机理层 **Mechanism (next formal Q)**

> **为什么有限而非无限的剪切刚度能够改善桥接区的等效弯曲响应？**

对象是 **finite optimal shear-stiffness region**，**不是** 某一个数值 ks=0.02。  
最优点变成 0.015 或 0.03，主线仍成立。

---

## 2. Baselines & evidence chain (compact)

| Epoch | Role in proof |
|-------|----------------|
| V1 Overlay | 流程与 Overlay 冻结基线（e≈5.9%）；**非当前 Q** |
| V2 Architecture | 建立真预分区；architecture PASS |
| EBC | **排除**：单纯 kn 标定即可等效弯曲 |
| Load path | **排除**：Interface 不传力为主因 |
| BTD-A | **排除**：单纯拓扑增厚/连通为主因 |
| BTD-B | **发现**：有限 ks 相关机制；e(ks) 现象层 |
| U1 SPACING | **检验**：低剪最优区间 vs 离散尺度的稳定性（一维） |

---

## 3. U1 design freeze (unchanged intent)

| 项 | 冻结 |
|----|------|
| 外推 | SPACING ∈ {0.004, 0.005, 0.006}, R=SPACING/2 |
| 固定 | T2, gap, kn_scale=2, topology, load, BC |
| ks 网格 | {0, 0.01, 0.02, 0.03, 0.04} |
| OUT | `Result/BridgeTopology_Design/TrackB_Universality_SP/` |
| 驱动 | `proto_btd_b univ_sp` |
| 输出 | best ks, best e, **Δe=e(0)−e(best)**, Bridge_VERIFIED |

**L1 位置:** best 是否在扫描带 / **O(10⁻²)**  
**L2 效果:** best e 是否 VERIFY-class  
**Δe:** 小剪带来的弯曲响应**改善幅度**（与“最优点是否恰为 0.02”正交）

**进机理层条件:**  
> 若 U1 表明不同**可行** SPACING 下均观察到低 ks/kn 最优区间且验证效果相近 → 研究 **为何有限剪切刚度能改善桥接区等效弯曲**。

---

## 4. U1 campaign record (facts vs wording)

| SPACING | e(0) | e(best) | Δe | best (grid) | L1 O(10⁻²) | VERIFY | Note |
|--------:|-----:|--------:|---:|------------:|:----------:|:------:|------|
| 0.004 | ~43.9 | ~0.112 | ~43.7 | 0.01 | Y | Y | feasible |
| 0.005 | ~43.5 | ~0.149 | ~43.3 | 0.01 | Y | Y | feasible |
| 0.006 | — | — | — | — | — | — | pack INFEASIBLE (T2/R) |

**Fact:** 设计冻结 · 已算完 · 同逻辑比较 · 0.02 非预设。  
**Observation:** 可行尺度上 best 在 **低剪 O(10⁻²)**，Δe 量级稳定。  
**Not conclusion:** “普适性已证”。  
**Paper-safe:** 见 §1 Layer B 稳健句。

---

## 5. Research mainline (locked — falsify-driven)

```text
V2 Architecture
      ↓  (true gap; tet_in_gap=0)
EBC
（排除 kn 单独主导）
      ↓
BTD-A
（排除单纯拓扑增厚 / 连通）
      ↓
BTD-B
（发现有限 ks / e(ks) 机制现象）
      ↓
U1 (SPACING)
（检验低剪最优区间的尺度稳定性）
      ↓
Mechanism
（解释 finite optimal shear-stiffness region）
      ↓
Scale Law
（可选：ks=f(E,R,spacing,geometry)）
```

每一步不仅给出**做了什么**，也固定**排除了什么**（证伪式推进）。

编号表：

1. V1 Overlay — 架构与验证链；~5.9%（闭合）  
2. V2 Architecture — 真预分区  
3. EBC — 排除 kn  
4. BTD-A — 排除单纯增厚  
5. BTD-B — 发现有限 ks；现象层  
6. U1 — 稳定性（SPACING）；可扩展 Gap / kn / 桥长  
7. Mechanism — 有限最优剪刚区间  
8. Scale Law — 尺度律（后）  

---

## 6. Explicit non-goals

- 证明或预设 ks/kn=0.02 为常数  
- 称 U1（仅 SPACING）已完成全空间普适性  
- 混用 V1 e≈5.9% 为 V2 Bridge 声明  
- 将 e≈0.11–0.24 写成“与纯 FEM 已基本一致 / 已完全恢复”  
- T3–T5 / kn×100 作为当前主线  

---

## 7. Drivers & artifacts

| Item | Path |
|------|------|
| EBC | `driver/driver_equiv_bridge_calib.c` |
| BTD A | `driver/driver_bridge_topology_design.c` |
| BTD B | `driver/driver_bridge_shear_ks.c` · fine/coarse/**univ_sp** |

---

## 8. Change log

| Date | Note |
|------|------|
| 2026-08-05 | V2 dual baseline; EBC; BTD A/B; bond_ks; fine e(ks) |
| 2026-08-05 | U1 design + campaign (SPACING) |
| 2026-08-05 | Thesis framing: Mechanism + Universality; 3-layer claims |
| 2026-08-05 | **Wording tighten:** §0 Bridge-subject Q; Layer A scope T2+model; “观察到/显著改善”; mainline falsify-driven |
