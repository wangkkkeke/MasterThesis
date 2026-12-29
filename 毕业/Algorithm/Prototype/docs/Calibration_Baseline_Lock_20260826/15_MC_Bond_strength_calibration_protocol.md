# MC-Bond 强度标定协议（冻结）

**日期：** 2026-08-26  
**状态：** **FROZEN**（只读协议；本文件冻结前不得赋 Bond `c/φ`，不得跑 MC Brazilian）  
**材料带：** Lac du Bonnet（LDB）**实验室峰值带**（非损伤/现场折减带）

---

## 0. 冻结声明

1. 标定目标取 **实验室峰值** UCS / 峰值摩擦包络，作为一致 benchmark。  
2. **不**引入 Martin 损伤折减 / 现场强度作为本轮 `c,φ` 目标（避免本构、尺度、损伤状态混叠）。  
3. 连续体 `(c_ref, φ_ref)` **仅作宏观参考包络**，**禁止**直接写入 MC-Bond SoA。  
4. CS-BPM 已冻结的弹性与直拉结果保持不变；MC 与 CS 的对照仅允许差在断键准则。

---

## 1. 宏观目标（同源 LDB 实验室峰值带）

| 宏观量 | 冻结值 | 用途 |
|--------|--------|------|
| E | **69 GPa** | 已由 `(kn*, ks*)` 对齐 |
| ν | **0.26**（模型约 0.25 可接受） | 已对齐 |
| Direct tensile `σt` | **6.9 MPa** | 锚定 `ft*` |
| Brazilian BTS | **8.8–9.3 MPa** | **仅独立验证参考**，不反标 `ft*` / `Ft*` |
| **UCS** | **220 MPa** | 锚定压缩强度；反演 `(cBond*, φBond*)` 的主目标之一 |
| 连续 MC 参考 `c_ref` | **~30 MPa** | 宏观包络对照，**≠** `cBond*` |
| 连续 MC 参考 `φ_ref` | **~59°** | 宏观包络对照，**≠** `φBond*` |

一致性备注（连续体峰值）：  
`UCS ≈ 2 c_ref cos φ_ref / (1 − sin φ_ref)` 在 `(30 MPa, 59°)` 下约 **216 MPa**，与 **UCS_target=220 MPa** 同带。

硬约束：

```text
(cBond*, φBond*)  ≠  (30 MPa, 59°)
```

后两者只是参考包络，Emergent Bond 参数必须由同拓扑仿真反演。

---

## 2. 微观 / 已冻结弹性与路径边界

| 项 | 值 / 状态 |
|----|-----------|
| `kn*` | `4.3e8 N/m` |
| `ks*` | `1.29e8 N/m`（`rk*=0.30`） |
| 力律 | CS（`bond_force.c` 不改） |
| CS `Ft*` | `184.4 N`（力阈值；**仅 CS 路径**） |
| MC `ft` | **Pa**（应力阈值；与 `184.4 N` 脱钩） |
| MC `ft*` 粗估 | ~`2.4e7 Pa`（直拉粗插值；**未正式冻结**，UCS/`c,φ` 完成后可重锁） |
| `cBond*, φBond*` | **未定** |
| MC Brazilian | **禁止**，直至 `(ft*, cBond*, φBond*)` 冻结 |

---

## 3. 标定主线（冻结顺序）

```text
E, ν
  ↓
kn*, ks*                    [已冻结]
  ↓
Direct Tension (MC, shear OFF 可先)
  ↓
ft*                         [待正式冻结；目标 σt=6.9 MPa]
  ↓
UCS breaking + shear/triaxial matrix
  ↓
cBond*, φBond*              [反演；禁止直接赋 30/59]
  ↓
MC-Bond Brazilian
  ↓
同条件 CS-BPM 对照
```

---

## 4. UCS 破坏试验要求（相对当前 immortal 弹性 UCS）

当前 `BR2_BPM_CAL_UCS_ELASTIC`：**immortal**，只测 E,ν — **不满足**本协议。

必须新增（或派生）**会破坏的压缩路径**，最小要求：

| 项 | 要求 |
|----|------|
| 几何 | 与直拉同源矩形 Rbase packing / 同 grip 纪律（或明确记录的 UCS 几何变体） |
| 弹性 | 沿用 `kn*, ks*`；MC 断键律开启 |
| 强度 | `ft*` 已注入；`c,φ` 为扫描未知量 |
| 停机 | 真实峰后 / cascade；**禁止** safety_censor 当作 UCS 标定点 |
| 输出 | `P–ε` / `σ–ε`、`σc,peak`、first-break 位置、`n_broken`、valid 标志 |
| 目标 | `σc,peak → UCS_target = 220 MPa`（多 seed 均值或协议规定的聚合） |

---

## 5. 反演 `(cBond*, φBond*)` 的最小实验矩阵

原则：至少 **两个独立宏观强度约束**（拉伸已用 `ft*`；压缩+剪切分离 `c` 与 `φ`）。

### 5.1 推荐最小矩阵（优先）

| ID | 试验 | 控制量 | 观测 | 作用 |
|----|------|--------|------|------|
| T0 | Direct Tension | `ft` 扫描；`c` 极大 / shear OFF | `σt` | 锁定 / 复核 `ft*` → 6.9 MPa |
| C0 | Uniaxial compression（破坏） | 固定 `ft*`；扫描 `(c,φ)` 或先扫 `c`（φ 固定试探） | `UCS=σc,peak` | 主约束 → 220 MPa |
| S0 | Direct shear **或** 低围压三轴（二选一，协议实施时选定并冻结） | 固定 `ft*`；与 C0 正交的 `(c,φ)` 点 | 峰值剪应力或 `(σ3, σ1,peak)` | 分离 `φBond*` |

**不得**用 Brazilian BTS 反标 `c,φ`。

### 5.2 扫描纪律

1. `ft*`：仅由 Direct Tension；valid=post_peak/cascade。  
2. `cBond*, φBond*`：在 `ft*` 冻结后联合反演；接受判据为  
   - `|UCS_model − 220 MPa|` 在协议容差内（实施时写死容差，建议初值 ±10% 再收紧）；  
   - 剪切/三轴点相对参考包络方向合理（不要求 Bond 等于 30/59）。  
3. 任一标定点若 end-effect / censor / 无峰后 → **作废**，不得插值冻结。  
4. 多 seed：与弹性/直拉同一 seed 集（`20260819–23`），报告 mean/CV。

### 5.3 明确禁止

- 直接 `cBond=30e6`, `φBond=59`。  
- 用 Scenario I/II 或 Brazilian 起裂位置反拧 `c/φ`。  
- 在 `(ft*,cBond*,φBond*)` 未冻结前跑 MC Brazilian。  
- 把损伤折减 UCS（~100–120 MPa 现场量级）混入本协议目标。

---

## 6. CS vs MC 对照前置条件（Brazilian 门禁）

仅当下列全部满足才允许 Full-disk + M1 Brazilian（MC）：

```text
[x] kn*, ks* 冻结
[x] E, ν 回归：CS ≡ MC（弹性）
[x] ft* 冻结（Pa；σt≈6.9 MPa）
[x] UCS 破坏路径实现并通过 valid 协议
[x] cBond*, φBond* 由 C0+S0 反演并冻结
[x] 同 Rbase / Full-disk / M1 / packing / loading（合同见 CALIB_LOCK）
[x] 唯一差分：CS Fn>Ft  vs  MC (σn>ft)∨(τ>c−σn tanφ)
```

**注（2026-09-01）：** 协议门已开；过程 smoke 可跑。  
**盘心拉伸萌生 / LDB 巴西物理验收另线**，不在本材料标定收尾范围内；  
禁止用 BTS 回拧 `ft*/c*/φ*`。

---

## 7. 当前状态快照（2026-09-01 材料标定收尾）

权威数字与池定义见：`Prototype/Result/CALIB_LOCK/`。

```text
CS-BPM
  E/ν ✅   DTS (Ft*=184.4 N) ✅   Brazilian → Scenario II（独立验证）

MC-Bond
  Elastic ✅（kn*=4.3e8, ks*=1.29e8, rk=0.30）
  Bond MC 实现 ✅
  Direct-tension ✅  ft*=2.4e7 Pa（σt pool mean≈6.52 MPa）
  UCS breaking ✅   c*=2.8e8 Pa（UCS pool mean≈222.9 MPa）
  S0 pathway ✅     φ*=30 deg（gate pool {20,23,29}）
  Seed pools ✅     T0/C0={20,23,29,37}; S0={20,23,29}; drop 21/22
  CV Tier B ✅      见 CALIB_seed_pool/CV_POLICY.txt
  M2 geometry ✅    F<=0.015；arr23→24；见 M2_GEOMETRY_LOCK.txt
  Brazilian gate ✅ OPEN（过程）；物理盘心 ⏳ 另线
  材料标定主线     ✅ CLOSED（本收尾）
```

冻结参数表：`Result/CALIB_LOCK/STRENGTH_LOCK.txt`  
关闭说明：`Result/CALIB_LOCK/CALIB_TRACK_CLOSEOUT.txt`

---

## 8. 变更规则

对本文件任一冻结数字或矩阵 ID 的修改，须显式“解冻 → 修订 → 再冻结”，并记录日期与理由。  
静默改 `UCS_target` / 参考包络 / 试验矩阵视为违约。
