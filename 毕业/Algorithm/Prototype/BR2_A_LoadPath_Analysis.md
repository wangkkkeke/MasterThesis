# BR2-A Load Path Analysis（归因闭环 · OBSERVE ONLY）

**日期：** 2026-07-22（A.1 更新）  
**数据：** `Result/BR2_A/`、`Result/BR2_A1/`  
**纪律：** 只归因，不改 solver / rcut / kn / 阻尼 / Wall。

---

## 项目状态（当前）

```
P4  Time Synchronization     PASS
BR2-A  Interface Integrity   CLOSED（接口未断，见下）
BR2-A.1  PF Force Audit       CLOSED
BR2-B  Interface Continuity  ← CURRENT
BR3  Stress Field            WAIT
BR4  Brazilian Benchmark     WAIT
BR5  Crack                    WAIT
```

---

## BR2-A / A.1 正确定位（2026-07-22 修订）

### BR2-A 回答什么

**不是：** DEM 是否成为主要载荷通道 / 是否承担 50% 墙力。  
**而是：** FEM–DEM **分区界面**的力传递是否完整 — **「接口有没有断」**。

### BR2-A 关闭条件（已满足）

| 检查项 | 结果 |
|--------|------|
| PF 存在 | PASS（N_PF=38） |
| PF 作用反作用闭合 | PASS（error=0） |
| Mapping 守恒 | PASS（RN011 + SYNC） |

**BR2-A 可关闭。** 不沿 η 方向优化。

### η=7.5% 的重新解释

**不宜再说：**「DEM 没形成有效反力闭环」。

**应说：** 当前预分区中，**DEM 裂纹带在盘心附近**，**PF 界面在 DEM/FEM 分区侧弦**（x=±12.5 mm）。宏观压缩由**外围 FEM 主体**承担；DEM 承担**裂纹区附近的局部扰动传递**，不是整盘主承载梁。

### 物理路径（正确）

```
墙力
  ↓
FEM 主体（远场连续区）
  ↓
PF 界面（侧弦连接）
  ↓
DEM 裂纹敏感区
```

**不是：** 墙力 → DEM → FEM 横向主传力。

### 与导师「全域布球 + Proxy/Free」一致的目标

- **FEM 区**：远场连续、高效  
- **DEM 区**：开裂、断键、碎裂、非连续位移  
- **PF**：保证分区**连接**与应力传递连续，**不是**主承载路径  

巴西劈裂经典路径是**盘心拉应力 → 中心贯裂纹**（σ_yy / σ_xx 在直径方向），不是 FEM↔DEM↔FEM 横向分担墙力。

因此 **PF=38、η≈7.5% 未必是缺陷** — 侧弦 PF 本就不是让 DEM 承担大部分加载力。

### BR2-A.1 技术结论（保留）

| 问题 | 答案 |
|------|------|
| PF 网络存在？ | YES |
| PF 力学守恒？ | PASS |
| η | ~7.5%（**诊断量**，非 PASS/FAIL 主指标） |
| Bond / Mapping | 排除算法修改 |

BR2-A 首轮 L3「proxy/free 力模长差 ~57%」来自整球 `sphere_f` 汇总，不是 PF Bond 错误。

`pf_spatial`：PF 在 **x≈±12.5 mm 侧弦**，y 方向两条竖链。

### 已排除

- 改 Bond / Mapping / Time Sync

### 真问题（BR2-B 及以后）

1. **中心 DEM 区是否接收到正确拉应力？**（u_y、PF Fn 分布、中心 σ_yy）  
2. **FEM→PF→DEM 应力是否连续？**（界面 jump / traction）  
3. **是否出现经典巴西劈裂应力场与裂纹形态？**（BR3/BR4/BR5）

---

## BR2-B 方向（不追 η）

检查：

- \(u_\mathrm{FEM}(\mathrm{interface})\)、\(u_\mathrm{proxy}\)、\(u_\mathrm{free}\)  
- \(\sigma_\mathrm{FEM} \rightarrow F_\mathrm{PF}/A \rightarrow \sigma_\mathrm{DEM}\) 是否跳跃  

**目标模型：** 远场 FEM + 裂纹区 DEM + 共生界面应力连续，**不是** FEM-DEM 混合承载圆盘。

---

## BR2-A 首轮（历史记录）

| 量 | 平台期末近似值 |
|----|----------------|
| Wall 总输出 | ~5×10⁴ N |
| Wall→FEM | **100%** |
| Wall→DEM | **0%** |
| Interface (PF) / Wall | ~22–46% |
| Proxy \|F\| (bond) | ~1.3e4–3.2e4 |
| Free \|F\| (bond) | ~2.8e4–1.2e5 |
| L3 PF proxy/free 不平衡 | **~33–57%** |
| R_top / R_bot | ~4.9e4 / ~6.2e2 |
| L4 residual | **~99%** |

Sankey 形态：

```
Wall
 |
 | 100%
 v
FEM
 |
 | ?
 v
Proxy  --PF不平衡~57%-->  Free DEM
```

---

## 第一判断：L1 不是根因

报告 `verdict_layer=L1`（平台期墙力漂移 > Target）是**表现层**。

因果：

```
下游 Load Path 不闭合
  → 上压板持续推进、FEM 单独吸变形
  → Wall reaction 漂移
  → L1 表观 FAIL
```

因此：

| 误读 | 正确读法 |
|------|----------|
| Wall Contact FAIL | 下游传力链不闭合 → Wall 表现异常 |

与 RN011 经验一致：表面症状 ≠ 第一故障层。

---

## 第二判断：真正 blocker 在 L3

| 层级 | 状态 | 含义 |
|------|------|------|
| L1 Wall 漂移 | 表观 FAIL | 结果，非根因 |
| L2 F_wall≈F_fem+F_dem | 守恒（L12≈0） | 记账闭合；分流却是 100%/0% |
| **L3 Proxy↔Free** | **BLOCKER** | PF 通道未形成有效力偶 |
| L4 R_top≈R_bot | 后置 FAIL | 最终结果，暂不单独归因 |

L2 “守恒但 DEM=0”说明：墙力全部打在 FEM 节点上；DEM 条带**没有**从墙直接接载。  
巴西劈裂期望路径仍可通过 **PF Interface** 把 FEM 载荷传入 DEM——这一步在 L3 已显示失衡。

老师目标链路：

```
FEM-controlled Proxy
        |
   InterfaceBond (PF)
        |
   Free DEM network
```

当前缺的是这条链的**有效闭合**，不是 Time Sync。

---

## 当前模块状态

| 模块 | 状态 |
|------|------|
| Time Sync (P4) | PASS |
| Energy Birth | PASS |
| FEM solver | PASS（RN011-I） |
| Wall Contact | 待确认（非首因） |
| **PF topology / 传力** | **BLOCKER** |
| Reaction balance | 后置 |

---

## 下一步：BR2-B Interface Continuity

**不追提高 η。**

1. 位移：\(u_\mathrm{FEM}\)、\(u_\mathrm{proxy}\)、\(u_\mathrm{free}\)，界面 \(\Delta u\)  
2. 应力：\(\sigma_\mathrm{FEM} \rightarrow F_\mathrm{PF}/A \rightarrow\) DEM bond 应力，是否跳跃  
3. 空间：`pf_spatial_step*.csv` — PF 是否支撑中心裂纹路径所需的应力传递  

纪律不变：**只观测，不修复**。

---

## 边界

- RN011 / Energy Birth：不再讨论  
- 本文件不授权任何求解器修改  
- CSV 十列冻结名不变；A.1 另开 `Result/BR2_A1/` 专用列
