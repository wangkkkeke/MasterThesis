# -*- coding: utf-8 -*-
"""
定版归档脚本：以 WP3-A (x=±16.0mm, wallpack N=10780, E=2.15GPa, sig_t=2.9325MPa)
作为最终定版 D_v3，输出：
1. 共生/D_v3_xin16_E2p15G_sigt2p9325_wallpack_ctype11.inp（不覆盖任何旧文件）
2. 定版归档_v3_WP3A/（定版INP副本、SHA-256审计JSON、定版总表MD、两张高清定版图）
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比")
PREP_DIR = Path(__file__).resolve().parent
SYMB_DIR = BASE_DIR / "共生"
FINAL_DIR = BASE_DIR / "定版归档_v3_WP3A"
FIG_DIR = FINAL_DIR / "figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)

WP3A_INP = PREP_DIR / "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11.inp"
WP3A_OUT = PREP_DIR / "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"
WP3A_PREFIX = "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"

FINAL_NAME = "D_v3_xin16_E2p15G_sigt2p9325_wallpack_ctype11.inp"
FINAL_INP_SYMB = SYMB_DIR / FINAL_NAME
FINAL_INP_ARCH = FINAL_DIR / FINAL_NAME

# 1. 写入定版 INP（与 WP3-A 逐字节一致，仅更新文件副本位置，不改任何旧文件）
shutil.copy2(WP3A_INP, FINAL_INP_SYMB)
shutil.copy2(WP3A_INP, FINAL_INP_ARCH)

sha_wp3a = hashlib.sha256(WP3A_INP.read_bytes()).hexdigest()
sha_symb = hashlib.sha256(FINAL_INP_SYMB.read_bytes()).hexdigest()
sha_arch = hashlib.sha256(FINAL_INP_ARCH.read_bytes()).hexdigest()
assert sha_wp3a == sha_symb == sha_arch

# 2. 读取已验收 JSON 与各曲线
wp3_json = json.loads((PREP_DIR / "12_WP3A_WP3B_V100对比验收.json").read_text(encoding="utf-8"))
wp2_json = json.loads((PREP_DIR / "09_WP2A_WP2B_V100对比验收.json").read_text(encoding="utf-8"))


def load_bd(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        next(rdr)
        for r in rdr:
            if r and r[0].strip():
                rows.append([float(x) for x in r])
    return np.asarray(rows, dtype=float)


arr_d50 = load_bd(BASE_DIR / "z-BD-d50_fin_b255.csv")
arr_old_d = load_bd(SYMB_DIR / "out-D_d50pack_symbiotic_v2p2_ctype11" / "z-BD-D_d50pack_symbiotic_v2p2_ctype11.csv")
arr_v3 = load_bd(WP3A_OUT / f"z-BD-{WP3A_PREFIX}.csv")

ls_rows = []
with (BASE_DIR / "bd_e569_cdpm4_curve.csv").open("r", encoding="utf-8", errors="replace") as f:
    rdr = csv.reader(f)
    next(rdr)
    for r in rdr:
        if r and r[0].strip():
            ls_rows.append([float(x) for x in r])
arr_ls = np.asarray(ls_rows, dtype=float)
ls_uy, ls_sig = arr_ls[:, 2], arr_ls[:, -1]

# 3. 定版图 1：三方正式应力-位移曲线对比（含旧基准 D）
fig, ax = plt.subplots(figsize=(8.6, 5.2))
m_v3 = arr_v3[:, 1] * 1e3 <= 0.48
m_d50 = arr_d50[:, 1] * 1e3 <= 0.48
m_old = arr_old_d[:, 1] * 1e3 <= 0.48
m_ls = ls_uy <= 0.48

ax.axhspan(0.949, 1.0116, color="#2ca02c", alpha=0.08, label="Target band (0.949–1.012 MPa)")
ax.plot(arr_old_d[m_old, 1] * 1e3, arr_old_d[m_old, 3] / 1e6, color="#8c8c8c", ls="--", lw=1.3,
        label="Baseline D (x=±9.75, E=8G, cut): 0.785 MPa @ 0.252 mm")
ax.plot(ls_uy[m_ls], ls_sig[m_ls], color="#1f1f1f", ls="-.", lw=1.6,
        label="LS-DYNA (CDPM4): 0.949 MPa")
ax.plot(arr_d50[m_d50, 1] * 1e3, arr_d50[m_d50, 3] / 1e6, color="#2ca02c", ls=":", lw=2.1,
        label="Full-disc DEM (d50_fin_b255): 1.012 MPa @ 0.252 mm")
ax.plot(arr_v3[m_v3, 1] * 1e3, arr_v3[m_v3, 3] / 1e6, color="#d62728", ls="-", lw=2.5,
        label="Symbiotic Final v3 (WP3-A, x=±16, E=2.15G): 1.002 MPa @ 0.268 mm")

# 标注峰值点
ax.scatter([0.268], [1.0021], color="#d62728", s=45, zorder=5)
ax.annotate("Final v3: 1.002 MPa\n(-0.94% vs Full DEM\n +5.60% vs LS-DYNA)",
            xy=(0.268, 1.0021), xytext=(0.305, 0.89),
            arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1),
            fontsize=8.5, color="#b71c1c",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#d62728", alpha=0.9))

ax.set_xlabel("Loading platen displacement Uy (mm)", fontsize=10.5)
ax.set_ylabel("Brazilian splitting stress sigma (MPa)", fontsize=10.5)
ax.set_title("3D Brazilian Disc Final Comparison: Symbiotic v3 vs Full DEM vs LS-DYNA", fontsize=11)
ax.set_xlim(0, 0.48)
ax.set_ylim(0, 1.12)
ax.grid(True, alpha=0.25)
ax.legend(fontsize=8.3, loc="lower right")
fig.tight_layout()
fig1_path = FIG_DIR / "fig1_sigma_Uy_final_3way.png"
fig.savefig(fig1_path, dpi=200)
plt.close(fig)

# 4. 定版图 2：两翼耦合能量/对称位移 + 140k 贯通断键分布
def parse_dem_bonds_vtk(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not lines[i].startswith("POINTS"):
        i += 1
    npts = int(lines[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in lines[i].split())
        i += 1
    pts = np.asarray(coords, dtype=float).reshape(npts, 3)
    while not lines[i].startswith("LINES"):
        i += 1
    nlines = int(lines[i].split()[1])
    i += 1
    conn = []
    while len(conn) < nlines:
        p = [int(x) for x in lines[i].split()]
        conn.append((p[1], p[2]))
        i += 1
    conn = np.asarray(conn, dtype=np.int64)
    while not lines[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines:
        broken.extend(int(float(x)) for x in lines[i].split())
        i += 1
    broken = np.asarray(broken[:nlines], dtype=np.int8)
    mid = 0.5 * (pts[conn[:, 0]] + pts[conn[:, 1]])
    return {"mid": mid, "broken": broken}


vtk_140 = parse_dem_bonds_vtk(WP3A_OUT / f"{WP3A_PREFIX}-dem-bonds-140000.vtk")
wings_v3 = wp3_json["wings_M_vtk"]["WP3A"]
steps_w = sorted(int(k) for k in wings_v3.keys())
ux_l = [wings_v3[str(s)]["Ux_L_mean_um"] for s in steps_w]
ux_r = [wings_v3[str(s)]["Ux_R_mean_um"] for s in steps_w]
uy_l = [wings_v3[str(s)]["Uy_L_mean_um"] for s in steps_w]
uy_r = [wings_v3[str(s)]["Uy_R_mean_um"] for s in steps_w]

fig = plt.figure(figsize=(11.5, 4.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 1.0])

ax1 = fig.add_subplot(gs[0, 0])
m = arr_v3[:, 0] <= 240000
ax1.plot(arr_v3[m, 0] / 1e3, arr_v3[m, 5] * 1e6, color="#1565c0", lw=2.0, label="FEM Wings Es (uJ)")
ax1.plot(arr_v3[m, 0] / 1e3, arr_v3[m, 4] * 1e6, color="#ef6c00", lw=1.6, ls="--", label="FEM Wings Ek (uJ)")
ax1.axvline(134, color="#d62728", ls=":", lw=1.1, label="Peak (134k)")
ax1.set_xlabel("Step (x1000)")
ax1.set_ylabel("Energy (uJ)")
ax1.set_title("(a) FEM Wings Coupling Energy (Damage=0)")
ax1.grid(True, alpha=0.25)
ax1.legend(fontsize=8)

ax2 = fig.add_subplot(gs[0, 1])
st_k = [s / 1e3 for s in steps_w]
ax2.plot(st_k, ux_l, "o-", color="#1565c0", lw=1.8, ms=4, label="Ux Left wing")
ax2.plot(st_k, ux_r, "s-", color="#d62728", lw=1.8, ms=4, label="Ux Right wing")
ax2.plot(st_k, uy_l, "^--", color="#2e7d32", lw=1.3, ms=4, alpha=0.8, label="Uy Left wing")
ax2.plot(st_k, uy_r, "v--", color="#6a1b9a", lw=1.3, ms=4, alpha=0.8, label="Uy Right wing")
ax2.axvline(134, color="#d62728", ls=":", lw=1.1)
ax2.axhline(0, color="k", lw=0.5, alpha=0.4)
ax2.set_xlabel("Step (x1000)")
ax2.set_ylabel("Mean Wing Displacement (um)")
ax2.set_title("(b) Symmetric Wing Displacement")
ax2.grid(True, alpha=0.25)
ax2.legend(fontsize=7.8, loc="lower left")

ax3 = fig.add_subplot(gs[0, 2])
mid = vtk_140["mid"]
brk = vtk_140["broken"] == 1
ax3.scatter(mid[:, 0] * 1e3, mid[:, 1] * 1e3, s=0.8, c="#d8d8d8", alpha=0.25, linewidths=0)
ax3.scatter(mid[brk, 0] * 1e3, mid[brk, 1] * 1e3, s=5, c="#c62828", alpha=0.8, linewidths=0)
ax3.axvline(-16.0, color="#1565c0", lw=1.0, ls="--")
ax3.axvline(16.0, color="#1565c0", lw=1.0, ls="--")
ax3.axvline(0.0, color="k", lw=0.4, alpha=0.4)
ax3.set_aspect("equal", adjustable="box")
ax3.set_xlim(-26, 26)
ax3.set_ylim(-26, 26)
ax3.set_xlabel("x (mm)")
ax3.set_ylabel("y (mm)")
ax3.set_title("(c) Central Split @ 140k (|x|<5mm: 92.8%)")

fig.tight_layout()
fig2_path = FIG_DIR / "fig2_wings_coupling_and_crack_final.png"
fig.savefig(fig2_path, dpi=200)
plt.close(fig)

# 5. 写入定版汇总 JSON
final_json = {
    "final_version": "D_v3 (WP3-A)",
    "inp_files": {
        "symb_dir": str(FINAL_INP_SYMB),
        "archive_dir": str(FINAL_INP_ARCH),
        "source_wp3a": str(WP3A_INP),
        "sha256": sha_wp3a,
    },
    "v100_verified_out": str(WP3A_OUT),
    "console": wp3_json["console"]["WP3A"],
    "model_spec": {
        "geometry": "3D Brazilian disc D=50mm, T=25mm, DEM core |x|<=16.0mm, FEM wings |x|>16.0mm",
        "packing": {"method": "wallpack", "N_particles": 10780, "r_p_m": 0.0007621092733, "n_dem_bonds": 33871, "coord_mean": 6.284, "n_overlaps": 0, "n_fem_penetrations": 0},
        "fem_wings_material": {"E_Pa": 2.15e9, "nu": 0.25, "K_Pa": 1.4333333e9, "G_Pa": 8.6e8, "pn_ps_Pa": 2.0e9, "ft_c_Pa": 1.0e7},
        "dem_particle_material": {"rho": 2300, "kn": 9.6e6, "kt": 3.84e6, "mu": 0.5773502692, "sig_t_Pa": 2.9325e6, "sig_c_Pa": 8.7975e6},
        "controls": {"ctype": 11, "dt_s": 2e-7, "v_top_m_s": -0.01, "orf": 20000, "step": 240000},
    },
    "comparison": {
        "Formal_D": wp3_json["bd_summary"]["Formal_D"],
        "WP2B": wp3_json["bd_summary"]["WP2B"],
        "Final_v3_WP3A": wp3_json["bd_summary"]["WP3A"],
        "Full_DEM_d50_fin_b255": wp3_json["bd_summary"]["d50_fin_b255"],
        "LS_DYNA_peak_sigma_MPa": 0.949,
    },
    "final_v3_wings_M_vtk": wp3_json["wings_M_vtk"]["WP3A"],
    "final_v3_bonds_vtk": wp3_json["bonds_vtk"]["WP3A"],
}
(FINAL_DIR / "02_定版汇总数据.json").write_text(json.dumps(final_json, indent=2, ensure_ascii=False), encoding="utf-8")

# 6. 写入定版参数与验证总表 MD
md = f"""# 3D 巴西圆盘 FEM–DEM 共生模型定版归档（`D_v3 / WP3-A`）

## 1. 定版文件与校验

- **正式定版 INP**：
  - `共生/{FINAL_NAME}`
  - `定版归档_v3_WP3A/{FINAL_NAME}`
  - 源验证 INP：`reports_D峰邻诊断输出准备_20261130/diag_V100_pack/wallpack_strip_prep/{WP3A_INP.name}`
  - **SHA-256**：`{sha_wp3a}`（三处逐字节一致）
- **V100 实算验证输出**：`reports_D峰邻诊断输出准备_20261130/diag_V100_pack/wallpack_strip_prep/out-{WP3A_PREFIX}/`
- **求解器与环境**：MultiFracS 8.7.97 (`Build 2026-11-16`)，`Tesla V100-PCIE-32GB (SM 7.0)`，`ctype=11`，完成 `240,000` 步（`Uy = 0.480 mm`）。
- **历史保护**：正式基准 `D_d50pack_symbiotic_v2p2_ctype11.inp` 及所有历史 `out-*` 目录均未改动。

## 2. 定版模型核心参数

| 类别 | 参数 | 定版值（`D_v3`） | 较旧基准 D 的核心改进 |
|---|---|---|---|
| 几何分区 | DEM/FEM 界面位置 | **`x = ±16.0 mm`**（避开压头边缘 `±15 mm`） | 原 `±9.75 mm` 位于压头高剪弯区，导致界面早脱 |
| 颗粒堆积 | 方法 / 数量 / 键数 | 平壁堆积 `N = 10,780`、`33,871` 键、0 重叠、0 FEM 穿透 | 原切条堆积界面存在捕捉间隙，两翼 `40k` 即脱离 |
| 两翼 FEM | `E / nu / K / G / pn,ps / ft,c` | `2.15 GPa / 0.25 / 1.4333 GPa / 0.86 GPa / 2.0 GPa / 10 MPa` | 与 DEM 等效模量对齐，消除 `8 GPa` 刚度失配与角部假损伤 |
| DEM 颗粒 | `kn / kt / sig_t / sig_c` | `9.6e6 / 3.84e6 / 2.9325 MPa / 8.7975 MPa`（`sig_t +15%`） | 在无界面早脱前提下直接将劈裂峰标定至目标带 |
| 加载控制 | `ctype / dt / v_top / orf / step` | `11 / 2e-7 s / -0.01 m/s / 20000 / 240000` | 与全盘纯 DEM `d50_fin_b255`（`240k / 0.48 mm`）严格对齐 |

## 3. 最终三方对比验收结果

| 方案 | 峰值 σ (MPa) | 峰值 Fy (N) | 峰值步 / Uy (mm) | 相对旧基准 D | 相对 LS-DYNA (0.949) | 相对纯 DEM (1.0116) | 峰前斜率 (N/mm) | 两翼损伤 | 140k 中央断键 `|x|<5mm` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 旧正式基准 D (`±9.75, E=8G, cut`) | 0.7848 | 1541.0 | 126k / 0.252 | 0.00% | -17.30% | -22.42% | 4374 | 0（但 40k 早脱） | — |
| 过程基线 WP2-B (`±16, E=2.15G, sig_t=2.55`) | 0.8344 | 1638.4 | 122k / 0.244 | +6.32% | -12.07% | -17.52% | 5895 | 0 | 88.4% |
| **共生定版 `D_v3` (WP3-A)** | **1.0021** | **1967.6** | **134k / 0.268** | **+27.69%** | **+5.60%** | **-0.94%** | **6943** | **0** | **92.8%** |
| 全盘纯 DEM `d50_fin_b255` | 1.0116 | 1986.3 | 126k / 0.252 | +28.90% | +6.60% | 0.00% | 8406 | — | — |
| LS-DYNA (`bd_e569_cdpm4`) | 0.9490 | — | — | +20.92% | 0.00% | -6.19% | — | — | — |

## 4. 关键物理自洽证据

1. **零界面早脱、零两翼损伤**：全程 `Damage_max = 0.000`；峰前 `120k` 左右翼竖向位移差 `< 0.7 um`（`Uy_L=-92.40 um, Uy_R=-93.10 um`），峰值弹性应变能 `Es = 312.3 uJ`，动能 `maxEk = 26.2 uJ`。
2. **对称中央直裂纹劈裂**：峰前 `120k` 断键左 `48.8%` / 右 `51.2%`（中位 `x=+0.033 mm`）；`134k` 过峰贯通后（`140k`）中央 `|x|<5 mm` 断键占比 **`92.75%`**（均值 `x=-0.088 mm`），两翼对称张开（`140k`: `Ux_L=-63.6 um, Ux_R=+54.9 um`；`240k`: `Ux_L=-184.7 um, Ux_R=+167.7 um`）。
3. **单因素演进链完备**：WP1（平壁堆积）→ WP2-A（`±9.75` 降 `E=2.15G` 仍早脱）→ WP2-B（外移 `±16 mm` 彻底消除早脱并恢复对称劈裂）→ WP3-B（否定 `E=4.0G`）→ **WP3-A / `D_v3`**（`sig_t +15%` 精准命中 `0.949–1.012 MPa` 目标带）。

## 5. 定版图件

- `figs/fig1_sigma_Uy_final_3way.png`：共生定版 `D_v3` vs 全盘纯 DEM vs LS-DYNA（含旧基准 D）应力-位移曲线对比。
- `figs/fig2_wings_coupling_and_crack_final.png`：两翼耦合能量（`Es/Ek`）、左右翼对称位移曲线与 `140k` 中央贯通断键分布。
"""
(FINAL_DIR / "01_定版参数与验证总表.md").write_text(md, encoding="utf-8")

print("FINALIZED OK")
print("SYMB_INP:", FINAL_INP_SYMB)
print("ARCH_INP:", FINAL_INP_ARCH)
print("SHA256  :", sha_wp3a)
print("FIG1    :", fig1_path)
print("FIG2    :", fig2_path)
