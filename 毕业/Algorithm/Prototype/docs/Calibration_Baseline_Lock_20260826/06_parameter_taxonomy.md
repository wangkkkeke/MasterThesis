# 06 — 参数分类与 kn/ks

**锁定日期：** 2026-08-26  
**状态：** LOCKED

---

## kn / ks

| 参数 | 标签 | 说明 |
|------|------|------|
| **kn** | **CALIBRATABLE** | 待标定（或按锁流程“固定 kn 观宏观 E”的试验设计变量）；**不是**已验收材料终值 |
| **ks** | **CALIBRATABLE** | 巴西主线历史工作点常为 0；打开/取值属标定，非冻结成功 |

工作点备忘（非终值）：
- 若用配方：`kn = E_cont · SPACING`，`SPACING=0.004`，`E_cont=60e9` → `2.4e8`  
- `ks = 0`（历史主线）  
二者均可被标定流程改写；改写后必须新 OUT，不得覆盖 archived。

---

## 材料参数（标定对象）

| 参数 | 标签 | 备注 |
|------|------|------|
| 宏观 E（emergent） | CALIBRATABLE | 由 DEM 涌现；对比目标 ≠ 已锁 |
| 宏观 ν（emergent） | CALIBRATABLE | 同上 |
| **Ft\*** | CALIBRATABLE | 唯一材料键强符号；见 `03_Ft_semantics.md` |
| cohesion c | UNVERIFIED / 未启用 | 无实现则不进本阶段 |
| friction φ | FROZEN=无摩擦（能力边界） | 引入属新能力 |
| 拉伸强度 σ_t（宏观） | CALIBRATABLE | 由试验定义映射，非 Ft 本身 |
| 抗压 / 剪切强度 | UNVERIFIED | 链未就绪 |

连续体**输入假设**（算例对比用，≠ DEM 已标定）：
- E_cont=60 GPa，ν=0.20（多 driver）  
- LDB 对比带 E∈[68,69] GPa，ν_target=0.26（仅 `bpm_cal` 报告对比）

---

## 数值 / 离散参数（非材料）

| 参数 | 角色 | 本锁 |
|------|------|------|
| **SPACING** | 分辨率 | **LOCKED=0.004**（离散基线） |
| R / PSD | 粒径离散 | Rbase 等；换档须新账本 |
| phi_target / packing | 几何离散 | 非材料强度 |
| bond_policy | 拓扑离散 | 标定路径 LOCKED=DISTANCE（执行闸住） |
| gap_tol / rcut | 数值拓扑 | 非材料 |
| dt, damp, QS_MASS_FAC | 积分/准静态数值 | 非材料 |
| U_MAX / V_LOAD / T_RAMP | 加载数值窗 | 非材料 |
| BAND_HALF | 共生几何离散 | 非材料（C0 历史冻结另本） |
| Ft=1e12 | immortal 开关 | 数值 |
| seed | 可重复性 | 非材料 |

---

## 禁止混淆

1. 把 SPACING/BAND 调到“好看”写成材料标定成功。  
2. 把 Ft=50/500 写成 Ft\*。  
3. 把 kn=E·sp 配方写成“E 已标定”。
