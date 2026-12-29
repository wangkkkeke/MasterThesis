"""3D Brazilian Disc FEM-DEM Symbiotic Coupling (MatDEM 2026-12-14 GPU ctype=11) acceptance script.

Strictly compares "我们" (new MatDEM result) against:
  1. 全盘纯 DEM (d50_fin_b255)
  2. LS-DYNA (CDPM4)
No legacy team-version curves are plotted.
"""
from __future__ import annotations

import csv
import json
import struct
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parents[1]
OUT_DIR = WS / "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"
INP_PATH = WS / "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11.inp"
ACC_DIR = Path(__file__).resolve().parent

# Frozen benchmark 1: Full-disc Pure DEM (d50_fin_b255, step 0..240k, Uy_mm, sigma_MPa)
PURE_DEM_UY_MM = [
    0.000002, 0.004, 0.008, 0.012, 0.016, 0.020, 0.024, 0.028, 0.032, 0.036,
    0.040, 0.044, 0.048, 0.052, 0.056, 0.060, 0.064, 0.068, 0.072, 0.076,
    0.080, 0.084, 0.088, 0.092, 0.096, 0.100, 0.104, 0.108, 0.112, 0.116,
    0.120, 0.124, 0.128, 0.132, 0.136, 0.140, 0.144, 0.148, 0.152, 0.156,
    0.160, 0.164, 0.168, 0.172, 0.176, 0.180, 0.184, 0.188, 0.192, 0.196,
    0.200, 0.204, 0.208, 0.212, 0.216, 0.220, 0.224, 0.228, 0.232, 0.236,
    0.240, 0.244, 0.248, 0.252, 0.256, 0.260, 0.264, 0.268, 0.272, 0.276,
    0.280, 0.284, 0.288, 0.292, 0.296, 0.300, 0.304, 0.308, 0.312, 0.316,
    0.320, 0.324, 0.328, 0.332, 0.336, 0.340, 0.344, 0.348, 0.352, 0.356,
    0.360, 0.364, 0.368, 0.372, 0.376, 0.380, 0.384, 0.388, 0.392, 0.396,
    0.400, 0.404, 0.408, 0.412, 0.416, 0.420, 0.424, 0.428, 0.432, 0.436,
    0.440, 0.444, 0.448, 0.452, 0.456, 0.460, 0.464, 0.468, 0.472, 0.476,
    0.480,
]
PURE_DEM_SIGMA_MPA = [
    0.000000, 0.003285, 0.014665, 0.023943, 0.035790, 0.050884, 0.069110, 0.085592, 0.093360, 0.098809,
    0.106903, 0.119896, 0.137980, 0.156131, 0.170938, 0.182105, 0.205761, 0.227381, 0.253952, 0.279877,
    0.304661, 0.336846, 0.352883, 0.377447, 0.389397, 0.415641, 0.429868, 0.447319, 0.464405, 0.452714,
    0.468146, 0.478424, 0.487585, 0.510572, 0.530346, 0.547321, 0.552790, 0.576072, 0.555999, 0.597321,
    0.617009, 0.646219, 0.669154, 0.692466, 0.712602, 0.735740, 0.735839, 0.767664, 0.781544, 0.798683,
    0.819876, 0.824195, 0.848457, 0.865507, 0.887594, 0.904622, 0.923177, 0.946301, 0.959878, 0.964955,
    0.990669, 1.001495, 1.009612, 1.011621, 0.939473, 0.254746, 0.227149, 0.239702, 0.231681, 0.230889,
    0.237964, 0.240664, 0.239684, 0.236419, 0.236013, 0.224847, 0.224420, 0.230763, 0.236703, 0.237240,
    0.214095, 0.216541, 0.218313, 0.230746, 0.243957, 0.239771, 0.248793, 0.244208, 0.252699, 0.269600,
    0.276509, 0.289732, 0.286931, 0.295602, 0.307618, 0.319203, 0.327480, 0.315885, 0.288752, 0.289174,
    0.284149, 0.283093, 0.271952, 0.237099, 0.230640, 0.219290, 0.226697, 0.241853, 0.250789, 0.257438,
    0.264917, 0.273615, 0.273394, 0.277043, 0.292377, 0.290220, 0.295292, 0.303021, 0.308187, 0.318334,
    0.279963,
]
PURE_DEM_PEAK_MPA = 1.011621
PURE_DEM_PEAK_FY_N = 1986.314

# Frozen benchmark 2: LS-DYNA (CDPM4, bd_e569_cdpm4_curve.csv)
LSDYNA_UY_MM = [
    0.000000, 0.004000, 0.007999, 0.011999, 0.015998, 0.020000, 0.024000, 0.027999, 0.031999, 0.035998,
    0.040000, 0.044000, 0.047999, 0.051999, 0.055998, 0.060000, 0.064000, 0.067999, 0.071999, 0.075998,
    0.080000, 0.084000, 0.087999, 0.091999, 0.095998, 0.100000, 0.104000, 0.107999, 0.111999, 0.115998,
    0.120000, 0.124000, 0.127999,
]
LSDYNA_SIGMA_MPA = [
    0.000000, 0.011377, 0.041475, 0.080807, 0.122514, 0.165697, 0.211075, 0.257985, 0.305737, 0.353788,
    0.401781, 0.449782, 0.498062, 0.545970, 0.593055, 0.639813, 0.681555, 0.722859, 0.766908, 0.808930,
    0.848253, 0.879793, 0.917140, 0.949042, 0.591623, 0.053461, 0.023201, 0.002170, 0.030965, 0.001475,
    0.026008, 0.015296, 0.021316,
]
LSDYNA_PEAK_MPA = 0.949042


def _setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "font.size": 9.0,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.5,
            "legend.fontsize": 8.2,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_bd_csv(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8-sig") as fp:
        reader = csv.reader(fp)
        next(reader)
        for r in reader:
            if len(r) >= 4 and r[0].strip():
                rows.append([float(x.strip()) for x in r[:8] if x.strip() != ""])
    return np.asarray(rows, dtype=float)


def read_status_txt(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 6:
            rows.append([float(v) for v in parts[:6]])
    return np.asarray(rows, dtype=float)


def read_bonds_vtk(path: Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts = []
    flags = []
    mode = ""
    npts = 0
    for line in lines:
        if line.startswith("POINTS "):
            npts = int(line.split()[1])
            mode = "pts"
            continue
        if line.startswith("SCALARS broken"):
            mode = "lookup"
            continue
        if mode == "lookup":
            mode = "flags"
            continue
        if mode == "pts":
            if line[:1].isalpha():
                mode = ""
                continue
            parts = line.split()
            if len(parts) >= 3:
                pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
                if len(pts) >= npts:
                    mode = ""
            continue
        if mode == "flags":
            t = line.strip()
            if not t:
                continue
            if t[0].isalpha():
                break
            flags.append(int(float(t)))
            if len(flags) >= npts // 2:
                break
    coords = np.asarray(pts, dtype=float)
    mids = 0.5 * (coords[0::2] + coords[1::2])
    return mids, np.asarray(flags, dtype=int)


def read_fem_m_vtk(path: Path) -> tuple[np.ndarray, np.ndarray, float]:
    raw = path.read_bytes()
    i = raw.find(b"POINTS ")
    le = raw.find(b"\n", i)
    npts = int(raw[i:le].split()[1])
    pstart = le + 1
    pts = np.frombuffer(raw, dtype=">f4", count=npts * 3, offset=pstart).reshape(npts, 3).astype(float)

    um = raw.find(b"VECTORS U float", pstart)
    ustart = raw.find(b"\n", um) + 1
    u = np.frombuffer(raw, dtype=">f4", count=npts * 3, offset=ustart).reshape(npts, 3).astype(float)

    dm = raw.find(b"SCALARS Damage float", ustart)
    dmax = 0.0
    if dm != -1:
        lt = raw.find(b"LOOKUP_TABLE", dm)
        dstart = raw.find(b"\n", lt) + 1
        ci = raw.find(b"CELL_DATA ", ustart)
        cle = raw.find(b"\n", ci)
        ncells = int(raw[ci:cle].split()[1])
        dmg = np.frombuffer(raw, dtype=">f4", count=ncells, offset=dstart).astype(float)
        dmax = float(np.max(dmg)) if len(dmg) else 0.0
    return pts, u, dmax


def main() -> None:
    _setup_style()
    bd_csv = next(OUT_DIR.glob("z-BD-*.csv"))
    bd = read_bd_csv(bd_csv)
    steps = bd[:, 0]
    uy_mm = bd[:, 1] * 1000.0
    fy_n = bd[:, 2]
    sigma_mpa = bd[:, 3] / 1e6

    peak_idx = int(np.argmax(sigma_mpa))
    peak_step = int(steps[peak_idx])
    peak_uy_mm = float(uy_mm[peak_idx])
    peak_fy_n = float(fy_n[peak_idx])
    peak_sigma_mpa = float(sigma_mpa[peak_idx])

    err_vs_dem_pct = (peak_sigma_mpa - PURE_DEM_PEAK_MPA) / PURE_DEM_PEAK_MPA * 100.0
    err_vs_ls_pct = (peak_sigma_mpa - LSDYNA_PEAK_MPA) / LSDYNA_PEAK_MPA * 100.0

    # Pre-peak linear slope (0.05..0.35 mm)
    mask_lin = (uy_mm >= 0.05) & (uy_mm <= 0.35)
    slope_n_per_mm = float(np.polyfit(uy_mm[mask_lin], fy_n[mask_lin], 1)[0])

    # FEM wing displacements & damage across all -M-*.vtk snapshots
    m_vtks = sorted(OUT_DIR.glob("*-M-*.vtk"), key=lambda p: int(p.stem.split("-M-")[-1]))
    pts0, _, _ = read_fem_m_vtk(m_vtks[0])
    # Exclude rigid loading platens (|y| > 0.02505 m); discs wings are |x| >= 0.016 m and r <= 0.0251 m
    r_xy = np.hypot(pts0[:, 0], pts0[:, 1])
    left_wing = (pts0[:, 0] < -0.0159) & (r_xy <= 0.0252)
    right_wing = (pts0[:, 0] > 0.0159) & (r_xy <= 0.0252)

    wing_steps, ux_l_um, ux_r_um, uy_l_um, uy_r_um = [], [], [], [], []
    damage_max_all = 0.0
    for mv in m_vtks:
        st = int(mv.stem.split("-M-")[-1])
        _, u, dmax = read_fem_m_vtk(mv)
        damage_max_all = max(damage_max_all, dmax)
        wing_steps.append(st / 1000.0)
        ux_l_um.append(float(np.mean(u[left_wing, 0]) * 1e6))
        ux_r_um.append(float(np.mean(u[right_wing, 0]) * 1e6))
        uy_l_um.append(float(np.mean(u[left_wing, 1]) * 1e6))
        uy_r_um.append(float(np.mean(u[right_wing, 1]) * 1e6))

    # Bonds at final frame (240,000) and progressive frames
    bond_vtks = sorted(OUT_DIR.glob("*-dem-bonds-*.vtk"), key=lambda p: int(p.stem.split("-dem-bonds-")[-1]))
    bond_progression = []
    for bv in bond_vtks:
        bst = int(bv.stem.split("-dem-bonds-")[-1])
        mids_b, flg_b = read_bonds_vtk(bv)
        brk_mids = mids_b[flg_b == 1]
        n_brk = int(len(brk_mids))
        c5 = float(np.mean(np.abs(brk_mids[:, 0]) < 0.005) * 100.0) if n_brk > 0 else 0.0
        bond_progression.append({"step": bst, "broken": n_brk, "central_5mm_pct": round(c5, 2)})

    mids_240, flg_240 = read_bonds_vtk(bond_vtks[-1])
    intact_240 = mids_240[flg_240 == 0] * 1000.0
    broken_240 = mids_240[flg_240 == 1] * 1000.0
    n_total_bonds = int(len(flg_240))
    n_broken_240 = int(len(broken_240))
    central_5mm_pct = float(np.mean(np.abs(broken_240[:, 0]) < 5.0) * 100.0) if n_broken_240 else 0.0
    central_8mm_pct = float(np.mean(np.abs(broken_240[:, 0]) < 8.0) * 100.0) if n_broken_240 else 0.0
    iface_14p5_pct = float(np.mean(np.abs(broken_240[:, 0]) > 14.5) * 100.0) if n_broken_240 else 0.0

    # Status energy history
    status_file = next(OUT_DIR.glob("*-status.txt"))
    st_arr = read_status_txt(status_file)

    # Figure 1: 3-way Splitting Stress vs Platen Displacement (ONLY 我们, 全盘纯 DEM, LS-DYNA)
    fig1, ax1 = plt.subplots(figsize=(7.2, 4.3), constrained_layout=True)
    band_lo = PURE_DEM_PEAK_MPA * 0.70
    band_hi = PURE_DEM_PEAK_MPA * 1.30
    ax1.axhspan(band_lo, band_hi, color="#009E73", alpha=0.09, label=f"纯 DEM ±30% 验收区间 ({band_lo:.3f}–{band_hi:.3f} MPa)")
    ax1.plot(LSDYNA_UY_MM, LSDYNA_SIGMA_MPA, color="#222222", ls="-.", lw=1.7, label=f"LS-DYNA (CDPM4): 峰值 {LSDYNA_PEAK_MPA:.3f} MPa")
    ax1.plot(PURE_DEM_UY_MM, PURE_DEM_SIGMA_MPA, color="#2CA02C", ls=":", lw=2.2, label=f"全盘纯 DEM: 峰值 {PURE_DEM_PEAK_MPA:.3f} MPa @ 0.252 mm")
    ax1.plot(uy_mm, sigma_mpa, color="#0072B2", ls="-", lw=2.3, label=f"我们 (FEM–DEM 共生耦合): 峰值 {peak_sigma_mpa:.3f} MPa @ {peak_uy_mm:.3f} mm")
    ax1.scatter([peak_uy_mm], [peak_sigma_mpa], color="#0072B2", s=38, zorder=5)
    ax1.annotate(
        f"我们: {peak_sigma_mpa:.3f} MPa ({peak_fy_n:.1f} N)\n较全盘纯 DEM {err_vs_dem_pct:+.2f}% (≤30%)",
        xy=(peak_uy_mm, peak_sigma_mpa),
        xytext=(0.285, 1.155),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.0),
        fontsize=8.3,
        color="#0072B2",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#0072B2", lw=0.8),
    )
    ax1.set_xlabel("加载压板竖向位移 Uy (mm)")
    ax1.set_ylabel("巴西劈裂抗拉应力 σ (MPa)")
    ax1.set_title("三维巴西圆盘劈裂应力-位移对比曲线（共生耦合 vs 全盘纯 DEM vs LS-DYNA）")
    ax1.set_xlim(0.0, 0.49)
    ax1.set_ylim(0.0, 1.38)
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.93)
    for ext in ("png", "pdf"):
        fig1.savefig(ACC_DIR / f"fig1_brazil_sigma_Uy_matdem.{ext}", bbox_inches="tight")
    plt.close(fig1)

    # Figure 2: DEM Energy, Wing Symmetry, and Central Split Broken Bonds at 240k
    fig2, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(11.2, 3.8), constrained_layout=True)

    # (a) DEM elastic & kinetic energy (skip row 0 pre-step initialization; T / 2e-7 = step)
    st_valid = st_arr[1:]
    st_steps_k = st_valid[:, 1] / 2e-7 / 1000.0
    ax_a.plot(st_steps_k, st_valid[:, 4], color="#0072B2", lw=1.8, label="DEM 弹性应变能 Es (J)")
    ax_a.plot(st_steps_k, st_valid[:, 3] * 1e4, color="#D55E00", ls="--", lw=1.4, label="DEM 动能 Ek × 10⁴ (J)")
    ax_a.set_xlabel("计算步数 (×10³)")
    ax_a.set_ylabel("能量 (J)")
    ax_a.set_title(f"(a) 系统能量演化 (两翼 FEM 损伤={damage_max_all:.3f})")
    ax_a.grid(True, ls=":", alpha=0.45)
    ax_a.legend(loc="upper left", frameon=True, fontsize=7.6)

    # (b) Left/Right FEM wing mean displacements
    ax_b.axhline(0.0, color="0.5", lw=0.7)
    ax_b.plot(wing_steps, ux_l_um, "o-", color="#0072B2", ms=3.5, lw=1.5, label="左翼平均 Ux (μm)")
    ax_b.plot(wing_steps, ux_r_um, "s-", color="#D55E00", ms=3.5, lw=1.5, label="右翼平均 Ux (μm)")
    ax_b.plot(wing_steps, uy_l_um, "^--", color="#2CA02C", ms=3.5, lw=1.2, label="左翼平均 Uy (μm)")
    ax_b.plot(wing_steps, uy_r_um, "v--", color="#9467BD", ms=3.5, lw=1.2, label="右翼平均 Uy (μm)")
    ax_b.set_xlabel("计算步数 (×10³)")
    ax_b.set_ylabel("两翼平均位移 (μm)")
    ax_b.set_title("(b) 左右 FEM 翼对称变形与横向张开")
    ax_b.grid(True, ls=":", alpha=0.45)
    ax_b.legend(loc="lower left", frameon=True, fontsize=7.4)

    # (c) Central split broken bonds projection
    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    ax_c.plot(25.0 * np.cos(theta), 25.0 * np.sin(theta), color="0.35", lw=1.0, label="圆盘轮廓 (D=50 mm)")
    ax_c.axvline(-16.0, color="#0072B2", ls="--", lw=1.0, label="FEM–DEM 界面 (x=±16 mm)")
    ax_c.axvline(16.0, color="#0072B2", ls="--", lw=1.0)
    ax_c.scatter(intact_240[::4, 0], intact_240[::4, 1], s=0.8, color="0.86", alpha=0.5, rasterized=True)
    ax_c.scatter(broken_240[:, 0], broken_240[:, 1], s=5.0, color="#D62728", alpha=0.85, label=f"断键 ({n_broken_240} 根)")
    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlim(-27, 27)
    ax_c.set_ylim(-27, 27)
    ax_c.set_xlabel("x (mm)")
    ax_c.set_ylabel("y (mm)")
    ax_c.set_title(f"(c) 240k 步中轴劈裂断键 (|x|<5mm 占 {central_5mm_pct:.1f}%)")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=7.0)

    for ext in ("png", "pdf"):
        fig2.savefig(ACC_DIR / f"fig2_brazil_wings_and_crack_matdem.{ext}", bbox_inches="tight")
    plt.close(fig2)

    summary = {
        "case": "巴西劈裂有限元-离散元共生耦合 (2.6.2-2 / 清单 #40)",
        "solver": "MatDEM-MultiFracS 2026-12-14 (GPU CalculationType=11, DetectionContactForce=1)",
        "steps_completed": int(steps[-1]),
        "particles": 10780,
        "initial_bonds": n_total_bonds,
        "broken_bonds_240k": n_broken_240,
        "peak_step": peak_step,
        "peak_Uy_mm": round(peak_uy_mm, 4),
        "peak_Fy_N": round(peak_fy_n, 3),
        "peak_sigma_MPa": round(peak_sigma_mpa, 6),
        "ref_pure_DEM_sigma_MPa": PURE_DEM_PEAK_MPA,
        "ref_LSDYNA_sigma_MPa": LSDYNA_PEAK_MPA,
        "err_vs_pure_DEM_pct": round(err_vs_dem_pct, 2),
        "err_vs_LSDYNA_pct": round(err_vs_ls_pct, 2),
        "prepeak_slope_N_per_mm": round(slope_n_per_mm, 1),
        "fem_wing_damage_max": damage_max_all,
        "central_crack_abs_x_lt_5mm_pct": round(central_5mm_pct, 2),
        "central_crack_abs_x_lt_8mm_pct": round(central_8mm_pct, 2),
        "interface_abs_x_gt_14p5mm_pct": round(iface_14p5_pct, 2),
        "wing_Ux_240k_um": {"left": round(ux_l_um[-1], 2), "right": round(ux_r_um[-1], 2)},
        "wing_Uy_240k_um": {"left": round(uy_l_um[-1], 2), "right": round(uy_r_um[-1], 2)},
        "bond_progression": bond_progression,
        "pass_vs_pure_DEM_30pct_gate": abs(err_vs_dem_pct) <= 30.0,
    }
    (ACC_DIR / "brazil_matdem_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
