# ADR027 — Phase AA: C2→ATTACH→Bond→hop1 Force Path Diagnosis

**状态：** COMPLETE（只诊断，无产品修改）
**日期：** 2026-08-13
**红线：** 不改 packing / Bond 拓扑 / kn/ks / gap_tol / strip / loading / Proxy；不判 M2；无治疗试验
**OUT：** `Result/BR2_Projection_PhaseAA_AA1/` `..._AA2/` `..._AA3/`

---

## 0. 因果句

> Bond force contract is correct. Global interface force is net outward, but hop1 is net inward. Compression is MIXED: magnitude is dominated by two load-end ATTACH with inward C2+spring; residual compression remains on outward-iface ATTACH via 45deg geometry.

## 1. AA1 单键契约（不跑 BR2）

`fn = kn*(L-L0)`。拉力：ATTACH 受力指向 hop1，hop1 受力指向 ATTACH（fout_h1>0）。压力相反。

| case | 契约 | 结果 |
|---|---|---|
| H_STRETCH | tension, fout_h1>0 | PASS |
| H_COMPRESS | compression, fout_h1<0 | PASS |
| O_STRETCH | tension, fout_h1>0 | PASS |
| O_ATT_OUT | tension, fout_h1>0 | PASS |
| O_BR_VERT | compression, fout_h1<0（无 C2） | PASS |

overall=**PASS**（5/5）。Bond 符号不是根因。

## 2. AA2 力账（只读 Z1 首裂）

```
F_c2_fout              = +3.75e+01
F_spring_fout          = -1.47e+01
F_interface            = +2.27e+01   净外向
F_bond_tension_on_hop1 = +8.20e+01   n=18
F_bond_compression     = -2.96e+02   n=50
F_hop1_net             = -2.14e+02
```

逐键账：`aa2_bond_ledger.csv`（C2 / spring / iface / fn / fout_h1 / frad_h1）。

## 3. AA3 来源判定

| 通道 | n_comp | fout_h1 | 占压缩 |fout| |
|---|---|---|---|
| iface_out（网络几何） | 24 | -85.6 | 0.29 |
| iface_in（边界载荷） | 26 | -210.9 | 0.71 |

主导两根：bond 51（ATTACH 17）、bond 322（ATTACH 111）。iface≈-181（内向），fout_h1≈-96×2。去掉后 c01_net 仍约 -22（仍净内向）。

AA1 O_BR_VERT：无任何界面力，45° 键在巴西竖向运动学下仍受压。

verdict=**MIXED_BOUNDARY_AND_NETWORK**
primary=**BOUNDARY_LOAD_STATE**

不是全局 C2 反号。是：两端 ATTACH 局部内向界面力主导幅值；斜向几何在其余 ATTACH 上继续产压。

## 4. 结论

overall=**DIAG_MIXED_IFACE_OK_GLOBAL**。未改产品路径。不判 M2。无治疗试验。

*Phase AA diagnosis only. No M2.*
