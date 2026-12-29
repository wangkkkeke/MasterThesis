# M2 随机致密 — 可辨识性设计与小规模核查

**日期：** 2026-08-26  
**性质：** 只读设计 + 探针（`driver_calib_m2_ident_probe.c`）  
**不是：** M2 calibration driver / T2 / Ft 标定

---

## 阶段状态（更新）

| 阶段 | 状态 |
|------|------|
| M1 拓扑可行性 | PASS |
| M1 `kn → E` | PASS |
| M1 `ks → ν` | **结构性 FAIL / 不可辨识** |
| M1 作为完整 E–ν 基线 | **否**（仅作 E 探针） |
| M2 packing 达到 φ≈0.84 | **FAIL（本探针）** |
| M2 DISTANCE 取向近似各向同性 | **PASS（本探针）** |
| M2 上 `ks` 进入单轴能量 | **YES（稀疏网烟测）** |
| M2 上 `ν` 随 `ks` 变化 | **YES（弱，烟测）** |
| 完整 E–ν 标定 | **未开始** |
| Ft 标定 | **暂缓** |
| Brazilian | **暂缓** |
| 派生正式 M2 calib driver | **NO-GO（先修 packing）** |

---

## 设计问题（本核查要回答的）

> 在现有随机致密 packing 下，`bond_search_neighbor(DISTANCE)` 能否同时产生正常的法向与切向受力网络？

探针几何（与 M1 标定试样对齐，**≠ BR2**）：`W=0.048, H=0.100`，`φ_target=0.84`，`R∈[0.0016,0.0024]`，seed=`20260819`。

DISTANCE 两案：
- **A：** `rcut = 1.05 × SPACING`（锁数值）
- **B：** `rcut = 1.05 × 2R_mean`（粒径尺度）

---

## 实测摘要（`Result/CALIB_M2_ident_probe/`）

### Packing

| 量 | 值 | 判读 |
|----|-----|------|
| N | 995 | — |
| φ_jammed | **0.247** | **远低于 0.84 → packing 未达目标** |
| R_mean | 1.08e-3 | 相对目标 PSD 偏低（缩放后） |

### 拓扑

| case | rcut | Nbond | Z_mean | Z 判读 | 取向 |
|------|------|------:|-------:|--------|------|
| A DISTANCE | 4.2e-3 | 4894 | **9.84** | 过配位（rcut 相对粒径过大） | 近似平坦（非 SC 峰） |
| B DISTANCE | 2.28e-3 | 1268 | **2.55** | 欠配位（&lt; iso≈4） | 近似平坦 |

取向直方图见 `orient_*.csv`：0–90° 各箱大致均匀，**不是** M1 正交 SC 的 0°/90° 双峰。

### ks 烟测（在 **B** 网上，非标定）

| ks | E_model | ν_model | Es | sum_us |
|----|--------:|--------:|---:|-------:|
| 0 | 无物理（负/病态） | ≈0 | 0 | 1.6e-3 |
| 0.5 kn | ~9.7e9 | **-0.013** | **>0** | 2.6e-4 |

- `ks_enters_energy = YES`
- `nu_responds_to_ks = YES`（有变化，但网太稀，E 不可信）

---

## 结论

1. **机制层面：** 随机拓扑 + DISTANCE 下，切向自由度**可以**被单轴加载激发；这与 M1 正交 SC 的结构性 ν≡0 不同。  
2. **工程层面：** 当前复用的 `sphere_generate_rect_random_dense` 在本试样尺寸上 **未达到 φ≈0.84**，B 网 Z≈2.55 不可作 E–ν 标定。  
3. **因此：暂不派生正式 M2 calibration driver。**  
4. **下一步（需另令）候选：** 先修/验证 packing 至 φ≈0.84 且 Z~4（CONTACT 参考或 DISTANCE rcut 标定），再重复本探针；通过后才开 M2 `kn+ks` 联合映射。

---

## 入口

```text
make calib_m2_ident_probe
→ proto_calib_m2_ident_probe.exe
→ Result/CALIB_M2_ident_probe/
```

**禁止：** 用本探针的 E/ν/Ft 数字写入材料终值；禁止因 ν 有微小响应就开 T2。
