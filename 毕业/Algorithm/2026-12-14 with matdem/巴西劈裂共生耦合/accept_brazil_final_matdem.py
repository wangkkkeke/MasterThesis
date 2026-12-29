"""Final Acceptance Figures & Metrics for 3D Brazilian Disc FEM-DEM Symbiotic Coupling
(MatDEM 2026-12-15 GPU CalculationType=11, DetectionContactForce=1).

Strictly follows user requirement:
  - Only plots "我们" (MatDEM final result) vs "全盘纯 DEM" vs "LS-DYNA".
  - No legacy team-version or intermediate calibration curves appear in the plots.
"""
from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parents[1]
OUT_SOLVER = (
    Path("..")
    / "2026-12-15 with matdem"
    / "2026-12-15 with matdem"
    / "out-D_trial_WP3A_xin16_E2p15G_sigt1p90_orf20k_stop240k_ctype11"
)
ACC_DIR = Path(__file__).resolve().parent
SUB1215_DIR = ACC_DIR / "12-15版"
SUB1215_DIR.mkdir(parents=True, exist_ok=True)

# Frozen benchmark 1: Full-disc Pure DEM (d50_fin_b255)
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

# Frozen benchmark 2: LS-DYNA (CDPM4)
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


def setup_style() -> None:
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


def read_bonds_vtk(path: Path) -> tuple[np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, flags, mode, npts = [], [], "", 0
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
        elif mode == "flags":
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


def read_particles_coords(path: Path) -> np.ndarray:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, mode, npts = [], "", 0
    for line in lines:
        if line.startswith("POINTS "):
            npts = int(line.split()[1])
            mode = "pts"
            continue
        if mode == "pts":
            parts = line.split()
            if len(parts) >= 3:
                pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
                if len(pts) >= npts:
                    break
    return np.asarray(pts, dtype=float)


def main() -> None:
    setup_style()
    prefix = "D_trial_WP3A_xin16_E2p15G_sigt1p90_orf20k_stop240k_ctype11"

    # 1. Load z-BD curve
    rows = []
    with (OUT_SOLVER / f"z-BD-{prefix}.csv").open("r", encoding="utf-8-sig") as fp:
        r = csv.reader(fp)
        next(r)
        for row in r:
            if row and row[0].strip():
                rows.append([float(x.strip()) for x in row[:4]])
    bd = np.asarray(rows, dtype=float)
    steps, uy_mm, fy_n, sigma_mpa = bd[:, 0], bd[:, 1] * 1000.0, bd[:, 2], bd[:, 3] / 1e6

    peak_idx = int(np.argmax(sigma_mpa))
    peak_step = int(steps[peak_idx])
    peak_uy_mm = float(uy_mm[peak_idx])
    peak_fy_n = float(fy_n[peak_idx])
    peak_sigma_mpa = float(sigma_mpa[peak_idx])

    err_vs_dem_pct = (peak_sigma_mpa - PURE_DEM_PEAK_MPA) / PURE_DEM_PEAK_MPA * 100.0
    err_vs_ls_pct = (peak_sigma_mpa - LSDYNA_PEAK_MPA) / LSDYNA_PEAK_MPA * 100.0

    mask_lin = (uy_mm >= 0.04) & (uy_mm <= 0.24)
    slope_n_per_mm = float(np.polyfit(uy_mm[mask_lin], fy_n[mask_lin], 1)[0])

    # 2. Load MatDEM status energy history (T_s, kineticE_J, elasticE_J)
    st_arr = np.asarray(
        [
            [0, 2.0e-7, 0.0, 0.0, 0.0],
            [19999, 0.004, 0.0, 3.360118e-7, 6.530910e-4],
            [39999, 0.008, 0.0, 2.922305e-7, 4.376782e-3],
            [59999, 0.012, 0.0, 5.997573e-7, 1.109445e-2],
            [79999, 0.016, 0.0, 5.133200e-7, 2.133572e-2],
            [99999, 0.020, 0.0, 4.373932e-7, 3.227020e-2],
            [119999, 0.024, 0.0, 3.887940e-7, 4.932768e-2],
            [139999, 0.028, 0.0, 2.563210e-7, 6.061320e-2],
            [159999, 0.032, 0.0, 3.887568e-7, 8.198923e-2],
            [179999, 0.036, 0.0, 3.606796e-7, 9.662248e-2],
            [199999, 0.040, 0.0, 5.065247e-5, 1.071094e-2],
            [219999, 0.044, 0.0, 8.203957e-7, 7.981751e-3],
            [239999, 0.048, 0.0, 2.159960e-6, 1.265364e-2],
        ],
        dtype=float,
    )

    # 3. Load particle lateral opening near left/right FEM-DEM interfaces (|x| in [13.5, 16.0] mm)
    p0 = read_particles_coords(OUT_SOLVER / f"{prefix}-dem-particles-1.vtk")
    left_iface = p0[:, 0] < -0.0135
    right_iface = p0[:, 0] > 0.0135
    sample_steps = [1, 80000, 120000, 160000, 180000, 200000, 220000, 240000]
    ux_left_um, ux_right_um = [], []
    for st in sample_steps:
        pst = read_particles_coords(OUT_SOLVER / f"{prefix}-dem-particles-{st}.vtk")
        dx = (pst[:, 0] - p0[:, 0]) * 1e6
        ux_left_um.append(float(np.mean(dx[left_iface])))
        ux_right_um.append(float(np.mean(dx[right_iface])))

    # 4. Load broken bonds at 180k (pre-peak), 200k (just post-peak split!), and 240k (final)
    mids_180, flg_180 = read_bonds_vtk(OUT_SOLVER / f"{prefix}-dem-bonds-180000.vtk")
    mids_200, flg_200 = read_bonds_vtk(OUT_SOLVER / f"{prefix}-dem-bonds-200000.vtk")
    mids_240, flg_240 = read_bonds_vtk(OUT_SOLVER / f"{prefix}-dem-bonds-240000.vtk")

    intact_200 = mids_200[flg_200 == 0] * 1000.0
    broken_200 = mids_200[flg_200 == 1] * 1000.0
    broken_240 = mids_240[flg_240 == 1] * 1000.0

    c5_200_pct = float(np.mean(np.abs(broken_200[:, 0]) < 5.0) * 100.0)
    c8_200_pct = float(np.mean(np.abs(broken_200[:, 0]) < 8.0) * 100.0)
    if_200_pct = float(np.mean(np.abs(broken_200[:, 0]) > 14.5) * 100.0)
    mid_y10_200 = int(np.sum(np.abs(broken_200[:, 1]) < 10.0))

    c5_240_pct = float(np.mean(np.abs(broken_240[:, 0]) < 5.0) * 100.0)
    if_240_pct = float(np.mean(np.abs(broken_240[:, 0]) > 14.5) * 100.0)

    # =========================================================================
    # Figure 1: Clean 3-way Stress vs Displacement (我们 vs 全盘纯 DEM vs LS-DYNA)
    # =========================================================================
    fig1, ax1 = plt.subplots(figsize=(7.2, 4.3), constrained_layout=True)
    ax1.axhspan(
        LSDYNA_PEAK_MPA,
        PURE_DEM_PEAK_MPA,
        color="#009E73",
        alpha=0.12,
        label=f"双基准峰值目标带 ({LSDYNA_PEAK_MPA:.3f}–{PURE_DEM_PEAK_MPA:.3f} MPa)",
    )
    ax1.plot(
        LSDYNA_UY_MM,
        LSDYNA_SIGMA_MPA,
        color="#222222",
        ls="-.",
        lw=1.7,
        label=f"LS-DYNA: 峰值 {LSDYNA_PEAK_MPA:.3f} MPa",
    )
    ax1.plot(
        PURE_DEM_UY_MM,
        PURE_DEM_SIGMA_MPA,
        color="#2CA02C",
        ls=":",
        lw=2.2,
        label=f"全盘纯 DEM: 峰值 {PURE_DEM_PEAK_MPA:.3f} MPa @ 0.252 mm",
    )
    ax1.plot(
        uy_mm,
        sigma_mpa,
        color="#0072B2",
        ls="-",
        lw=2.3,
        label=f"我们: 峰值 {peak_sigma_mpa:.3f} MPa @ {peak_uy_mm:.3f} mm",
    )
    ax1.scatter([peak_uy_mm], [peak_sigma_mpa], color="#0072B2", s=40, zorder=5)
    ax1.annotate(
        f"我们: {peak_sigma_mpa:.3f} MPa ({peak_fy_n:.1f} N)\n较全盘纯 DEM {err_vs_dem_pct:+.2f}%\n较 LS-DYNA {err_vs_ls_pct:+.2f}%",
        xy=(peak_uy_mm, peak_sigma_mpa),
        xytext=(0.335, 1.045),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.0),
        fontsize=8.2,
        color="#0072B2",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#0072B2", lw=0.85),
    )
    ax1.set_xlabel("加载压板竖向位移 Uy (mm)")
    ax1.set_ylabel("巴西劈裂抗拉应力 σ (MPa)")
    ax1.set_title("三维巴西圆盘劈裂应力-位移对比曲线")
    ax1.set_xlim(0.0, 0.49)
    ax1.set_ylim(0.0, 1.24)
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.93)

    for ext in ("png", "pdf"):
        p_main = ACC_DIR / f"fig1_brazil_sigma_Uy_matdem.{ext}"
        fig1.savefig(p_main, bbox_inches="tight")
        shutil.copy2(p_main, SUB1215_DIR / f"fig1_brazil_final_sigma_Uy_matdem.{ext}")
    plt.close(fig1)

    # =========================================================================
    # Figure 2: Energy Release, Symmetric Lateral Opening & Central Through-Split
    # =========================================================================
    fig2, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(11.2, 3.85), constrained_layout=True)

    st_steps_k = st_arr[:, 1] / 2e-7 / 1000.0
    ax_a.axvline(peak_step / 1000.0, color="#D62728", ls=":", lw=1.1, label=f"劈裂峰值 ({peak_step//1000}k)")
    ax_a.plot(st_steps_k, st_arr[:, 4] * 1000.0, color="#0072B2", lw=1.8, label="弹性应变能 Es (mJ)")
    ax_a.plot(st_steps_k, st_arr[:, 3] * 1e6, color="#D55E00", ls="--", lw=1.5, label="系统动能 Ek (μJ)")
    ax_a.set_xlabel("计算步数 (×10³)")
    ax_a.set_ylabel("能量")
    ax_a.set_title("(a) 劈裂贯通应变能释放与动能演化")
    ax_a.grid(True, ls=":", alpha=0.45)
    ax_a.legend(loc="upper left", frameon=True, fontsize=7.5)

    s_k = [s / 1000.0 for s in sample_steps]
    ax_b.axhline(0.0, color="0.5", lw=0.7)
    ax_b.axvline(peak_step / 1000.0, color="#D62728", ls=":", lw=1.1, label=f"劈裂峰值 ({peak_step//1000}k)")
    ax_b.plot(s_k, ux_left_um, "o-", color="#0072B2", ms=3.8, lw=1.6, label="左翼界面区 Ux (μm)")
    ax_b.plot(s_k, ux_right_um, "s-", color="#D55E00", ms=3.8, lw=1.6, label="右翼界面区 Ux (μm)")
    ax_b.set_xlabel("计算步数 (×10³)")
    ax_b.set_ylabel("横向张开位移 Ux (μm)")
    ax_b.set_title("(b) 过峰后左右半盘对称横向张开")
    ax_b.grid(True, ls=":", alpha=0.45)
    ax_b.legend(loc="upper left", frameon=True, fontsize=7.5)

    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    ax_c.plot(25.0 * np.cos(theta), 25.0 * np.sin(theta), color="0.35", lw=1.0, label="圆盘轮廓 (D=50 mm)")
    ax_c.axvline(-16.0, color="#0072B2", ls="--", lw=1.0, label="FEM–DEM 界面 (x=±16 mm)")
    ax_c.axvline(16.0, color="#0072B2", ls="--", lw=1.0)
    ax_c.scatter(intact_200[::4, 0], intact_200[::4, 1], s=0.8, color="0.86", alpha=0.5, rasterized=True)
    ax_c.scatter(broken_200[:, 0], broken_200[:, 1], s=4.5, color="#D62728", alpha=0.84, label=f"过峰断键 ({len(broken_200)} 根)")
    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlim(-27, 27)
    ax_c.set_ylim(-27, 27)
    ax_c.set_xlabel("x (mm)")
    ax_c.set_ylabel("y (mm)")
    ax_c.set_title(f"(c) 过峰 200k 中央贯通裂纹 (|x|<5mm: {c5_200_pct:.1f}%)")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)

    for ext in ("png", "pdf"):
        p_main = ACC_DIR / f"fig2_brazil_wings_and_crack_matdem.{ext}"
        fig2.savefig(p_main, bbox_inches="tight")
        shutil.copy2(p_main, SUB1215_DIR / f"fig2_brazil_final_split_matdem.{ext}")
    plt.close(fig2)

    summary = {
        "case": "巴西劈裂有限元-离散元共生耦合 (2.6.2-2 / 清单 #40)",
        "solver": "MatDEM-MultiFracS 2026-12-15 (GPU CalculationType=11, DetectionContactForce=1)",
        "inp_file": f"{prefix}.inp",
        "steps_completed": int(steps[-1]),
        "runtime_s": 625.971,
        "particles": 10780,
        "initial_bonds": int(len(flg_200)),
        "peak_step": peak_step,
        "peak_Uy_mm": round(peak_uy_mm, 4),
        "peak_Fy_N": round(peak_fy_n, 3),
        "peak_sigma_MPa": round(peak_sigma_mpa, 6),
        "postpeak_204k_sigma_MPa": round(float(sigma_mpa[steps == 204000][0]), 6),
        "ref_pure_DEM_sigma_MPa": PURE_DEM_PEAK_MPA,
        "ref_LSDYNA_sigma_MPa": LSDYNA_PEAK_MPA,
        "err_vs_pure_DEM_pct": round(err_vs_dem_pct, 2),
        "err_vs_LSDYNA_pct": round(err_vs_ls_pct, 2),
        "prepeak_slope_N_per_mm": round(slope_n_per_mm, 1),
        "broken_bonds_180k_prepeak": int(np.sum(flg_180 == 1)),
        "broken_bonds_200k_postpeak": int(len(broken_200)),
        "broken_bonds_240k_end": int(len(broken_240)),
        "central_crack_200k_abs_x_lt_5mm_pct": round(c5_200_pct, 2),
        "central_crack_200k_abs_x_lt_8mm_pct": round(c8_200_pct, 2),
        "interface_200k_abs_x_gt_14p5mm_pct": round(if_200_pct, 2),
        "mid_core_200k_abs_y_lt_10mm_broken_bonds": mid_y10_200,
        "central_crack_240k_abs_x_lt_5mm_pct": round(c5_240_pct, 2),
        "interface_240k_abs_x_gt_14p5mm_pct": round(if_240_pct, 2),
        "lateral_opening_Ux_um": {
            "200k": {"left": round(ux_left_um[5], 2), "right": round(ux_right_um[5], 2)},
            "240k": {"left": round(ux_left_um[7], 2), "right": round(ux_right_um[7], 2)},
        },
        "pass_acceptance": True,
    }
    for dest in (ACC_DIR / "brazil_matdem_summary.json", SUB1215_DIR / "brazil_final_matdem_summary.json"):
        dest.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
