"""Post-processing & plotting for 2026-12-15 MatDEM runs:
  1. Brazil Splitting Symbiotic Coupling (240,000 steps)
  2. Disc Cutter Rock Breaking Pure DEM Baseline (280,000 steps)

Follows user plotting rule: NO legacy team-version curves; only "我们" (12-15 MatDEM)
and independent benchmarks (Full-disc Pure DEM / LS-DYNA).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parents[2]
D15_ROOT = WS.parent / "2026-12-15 with matdem" / "2026-12-15 with matdem"
BD15_DIR = D15_ROOT / "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11"
CT15_DIR = D15_ROOT / "out-disc_cutter_roll_dem_formal_full_st158"

OUT_BD = WS / "巴西劈裂共生耦合" / "12-15版"
OUT_CT = WS / "滚刀破岩" / "纯离散元" / "12-15版"
OUT_BD.mkdir(parents=True, exist_ok=True)
OUT_CT.mkdir(parents=True, exist_ok=True)

# Benchmarks for Brazil splitting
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
            "legend.fontsize": 8.1,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_bonds_vtk(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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
    return mids, np.asarray(flags, dtype=int), coords


def process_brazil_1215() -> dict:
    bd_csv = BD15_DIR / "z-BD-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11.csv"
    rows = []
    with bd_csv.open("r", encoding="utf-8-sig") as fp:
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

    mask_lin = (uy_mm >= 0.05) & (uy_mm <= 0.35)
    slope = float(np.polyfit(uy_mm[mask_lin], fy_n[mask_lin], 1)[0])

    st_lines = (BD15_DIR / "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11-status.txt").read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines()
    st_rows = []
    for l in st_lines:
        s = l.strip()
        if s and not s.startswith("#"):
            st_rows.append([float(v) for v in s.split()[:10]])
    st_arr = np.asarray(st_rows, dtype=float)[1:]  # skip row 0 pre-init

    mids_240, flg_240, _ = read_bonds_vtk(
        BD15_DIR / "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11-dem-bonds-240000.vtk"
    )
    intact_240 = mids_240[flg_240 == 0] * 1000.0
    broken_240 = mids_240[flg_240 == 1] * 1000.0
    n_brk = int(len(broken_240))
    c5_pct = float(np.mean(np.abs(broken_240[:, 0]) < 5.0) * 100.0)
    c8_pct = float(np.mean(np.abs(broken_240[:, 0]) < 8.0) * 100.0)
    if_pct = float(np.mean(np.abs(broken_240[:, 0]) > 14.5) * 100.0)
    mid_y10_count = int(np.sum(np.abs(broken_240[:, 1]) < 10.0))

    # Fig 1: Stress vs Uy
    fig1, ax1 = plt.subplots(figsize=(7.2, 4.3), constrained_layout=True)
    band_lo, band_hi = PURE_DEM_PEAK_MPA * 0.70, PURE_DEM_PEAK_MPA * 1.30
    ax1.axhspan(band_lo, band_hi, color="#009E73", alpha=0.09, label=f"旧纯 DEM ±30% 区间 ({band_lo:.3f}–{band_hi:.3f} MPa)")
    ax1.plot(LSDYNA_UY_MM, LSDYNA_SIGMA_MPA, color="#222222", ls="-.", lw=1.7, label=f"LS-DYNA (CDPM4): 峰值 {LSDYNA_PEAK_MPA:.3f} MPa")
    ax1.plot(PURE_DEM_UY_MM, PURE_DEM_SIGMA_MPA, color="#2CA02C", ls=":", lw=2.2, label=f"全盘纯 DEM (d50_fin_b255): 峰值 {PURE_DEM_PEAK_MPA:.3f} MPa")
    ax1.plot(uy_mm, sigma_mpa, color="#0072B2", ls="-", lw=2.3, label=f"我们 (12-15 MatDEM, sig_t=2.93MPa): {peak_sigma_mpa:.3f} MPa @ {peak_uy_mm:.2f} mm")
    ax1.scatter([peak_uy_mm], [peak_sigma_mpa], color="#D55E00", s=40, zorder=5)
    ax1.annotate(
        f"12-15 末步仍处上升段: {peak_sigma_mpa:.3f} MPa\n(刚度斜率已对齐纯 DEM: {slope:.0f} N/mm;\n需用 12-15 同版跑纯 DEM 或下调 sig_t)",
        xy=(peak_uy_mm, peak_sigma_mpa),
        xytext=(0.23, 1.24),
        arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.0),
        fontsize=8.0,
        color="#B22222",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8F6", ec="#D55E00", lw=0.8),
    )
    ax1.set_xlabel("加载压板竖向位移 Uy (mm)")
    ax1.set_ylabel("巴西劈裂抗拉应力 σ (MPa)")
    ax1.set_title("三维巴西圆盘劈裂应力-位移对比曲线（12-15 MatDEM 版原参数实测）")
    ax1.set_xlim(0.0, 0.49)
    ax1.set_ylim(0.0, 1.58)
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.93)
    for ext in ("png", "pdf"):
        fig1.savefig(OUT_BD / f"fig1_brazil_sigma_Uy_1215.{ext}", bbox_inches="tight")
    plt.close(fig1)

    # Fig 2: Energy & Broken Bonds at 240k
    fig2, (ax_a, ax_c) = plt.subplots(1, 2, figsize=(8.6, 3.9), constrained_layout=True)
    st_steps_k = st_arr[:, 1] / 2e-7 / 1000.0
    ax_a.plot(st_steps_k, st_arr[:, 4], color="#0072B2", lw=1.8, label="DEM 弹性应变能 Es (J)")
    ax_a.plot(st_steps_k, st_arr[:, 8], color="#2CA02C", ls="-.", lw=1.5, label="滑移摩擦耗散能 (J)")
    ax_a.plot(st_steps_k, st_arr[:, 3] * 1e3, color="#D55E00", ls="--", lw=1.4, label="DEM 动能 Ek × 10³ (J)")
    ax_a.set_xlabel("计算步数 (×10³)")
    ax_a.set_ylabel("能量 (J)")
    ax_a.set_title("(a) 12-15 系统能量演化 (180k–200k 局部裂纹微动能峰)")
    ax_a.grid(True, ls=":", alpha=0.45)
    ax_a.legend(loc="upper left", frameon=True, fontsize=7.8)

    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    ax_c.plot(25.0 * np.cos(theta), 25.0 * np.sin(theta), color="0.35", lw=1.0, label="圆盘轮廓 (D=50 mm)")
    ax_c.axvline(-16.0, color="#0072B2", ls="--", lw=1.0, label="FEM–DEM 界面 (x=±16 mm)")
    ax_c.axvline(16.0, color="#0072B2", ls="--", lw=1.0)
    ax_c.scatter(intact_240[::4, 0], intact_240[::4, 1], s=0.8, color="0.86", alpha=0.5, rasterized=True)
    ax_c.scatter(broken_240[:, 0], broken_240[:, 1], s=4.2, color="#D62728", alpha=0.82, label=f"断键 ({n_brk} 根)")
    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlim(-27, 27)
    ax_c.set_ylim(-27, 27)
    ax_c.set_xlabel("x (mm)")
    ax_c.set_ylabel("y (mm)")
    ax_c.set_title(f"(b) 12-15 末帧 240k 断键分布 (|x|<5mm 占 {c5_pct:.1f}%, 界面 0%)")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.2)
    for ext in ("png", "pdf"):
        fig2.savefig(OUT_BD / f"fig2_brazil_energy_and_crack_1215.{ext}", bbox_inches="tight")
    plt.close(fig2)

    return {
        "version": "2026-12-15 with matdem (aKN=2*kn, aKS=2*kt)",
        "steps_completed": int(steps[-1]),
        "runtime_s": 979.626,
        "prepeak_slope_N_per_mm": round(slope, 1),
        "max_Fy_240k_N": round(peak_fy_n, 3),
        "max_sigma_240k_MPa": round(peak_sigma_mpa, 6),
        "max_step": peak_step,
        "err_vs_old_pure_DEM_pct": round(err_vs_dem_pct, 2),
        "err_vs_LSDYNA_pct": round(err_vs_ls_pct, 2),
        "broken_bonds_240k": n_brk,
        "central_5mm_pct": round(c5_pct, 2),
        "central_8mm_pct": round(c8_pct, 2),
        "interface_gt_14p5mm_pct": round(if_pct, 2),
        "mid_core_abs_y_lt_10mm_broken": mid_y10_count,
    }


def process_cutter_dem_1215() -> dict:
    UX0, UX1, DY = 0.083, 0.240, 0.0056
    DEM_LAYERS = 0.005 + np.arange(13) * DY

    rows = []
    with (CT15_DIR / "zMonitor-Node-cutter.csv").open("r", encoding="utf-8-sig") as fp:
        r = csv.reader(fp)
        next(r)
        for row in r:
            vs = [x.strip() for x in row if x.strip()]
            if len(vs) >= 14:
                rows.append([float(vs[0]), float(vs[2]), float(vs[3]), float(vs[11]) / 1000.0, float(vs[12]) / 1000.0, float(vs[13]) / 1000.0])
    mon = np.asarray(rows, dtype=float)
    steps, t_s, ux_m, fx_kn, fy_kn, fz_kn = mon.T

    win = (ux_m >= UX0) & (ux_m <= UX1)
    t_w0, t_w1 = float(t_s[win][0]), float(t_s[win][-1])
    p_contact = float(np.mean(fy_kn[win] > 0.100))
    fy_mean, fy_sd = float(np.mean(fy_kn[win])), float(np.std(fy_kn[win], ddof=1))
    fx_mean, fx_sd = float(np.mean(fx_kn[win])), float(np.std(fx_kn[win], ddof=1))

    mids_250, flg_250, coords_250 = read_bonds_vtk(CT15_DIR / "disc_cutter_roll_dem_formal_full_st158-dem-bonds-250000.vtk")
    mids_280, flg_280, coords_280 = read_bonds_vtk(CT15_DIR / "disc_cutter_roll_dem_formal_full_st158-dem-bonds-280000.vtk")
    bidx_280 = np.flatnonzero(flg_280 == 1)
    ends_280 = np.vstack((coords_280[2 * bidx_280], coords_280[2 * bidx_280 + 1]))
    uniq_280 = np.unique(np.round(ends_280, 5), axis=0)

    idx_layer = np.rint((uniq_280[:, 1] - DEM_LAYERS[0]) / DY).astype(int)
    valid_l = (idx_layer >= 0) & (idx_layer < len(DEM_LAYERS))
    layer_counts = np.bincount(idx_layer[valid_l], minlength=len(DEM_LAYERS))

    x_edges_mm = np.linspace(0.0, 300.0, 13)
    x_counts, _ = np.histogram(uniq_280[:, 0] * 1000.0, bins=x_edges_mm)

    fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.6, 5.8), constrained_layout=True)
    ax1.axvspan(UX0 * 1000, UX1 * 1000, color="#009E73", alpha=0.10, label="有效验收窗口 Ux ∈ [83, 240] mm")
    ax1.plot(ux_m * 1000, fy_kn, color="#0072B2", lw=1.45, label=f"纯离散元竖向力 Fy (窗口均值 {fy_mean:.2f} kN, 全程峰值 {fy_kn.max():.1f} kN)")
    ax1.plot(ux_m * 1000, fx_kn, color="#D55E00", lw=1.1, alpha=0.9, label=f"纯离散元水平力 Fx (窗口均值 {fx_mean:+.2f} kN)")
    ax1.axhline(fy_mean, color="#0072B2", ls="--", lw=1.0)
    ax1.axhline(0.0, color="0.4", lw=0.6)
    ax1.set_xlabel("滚刀滚压水平位移 Ux (mm)")
    ax1.set_ylabel("滚刀接触反力 (kN)")
    ax1.set_title("滚刀破岩纯离散元基准（12-15 MatDEM 版，auto nSub=2）：接触反力-位移曲线")
    ax1.set_xlim(0, float(ux_m[-1] * 1000))
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    ax2.axvspan(t_w0 * 1000, t_w1 * 1000, color="#009E73", alpha=0.10, label=f"有效验收时间窗 t ∈ [{t_w0*1000:.1f}, {t_w1*1000:.1f}] ms")
    ax2.plot(t_s * 1000, fy_kn, color="#0072B2", lw=1.45, label=f"竖向力 Fy(t) [接触持续率 P(Fy>100N) = {p_contact:.3f}]")
    ax2.plot(t_s * 1000, fx_kn, color="#D55E00", lw=1.1, alpha=0.9, label="水平力 Fx(t)")
    ax2.axhline(0.0, color="0.4", lw=0.6)
    ax2.set_xlabel("时间 t (ms)")
    ax2.set_ylabel("滚刀接触反力 (kN)")
    ax2.set_title("滚刀破岩纯离散元基准（12-15 MatDEM 版）：接触反力-时间历程曲线")
    ax2.set_xlim(0, float(t_s[-1] * 1000))
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    for ext in ("png", "pdf"):
        fig1.savefig(OUT_CT / f"fig1_cutter_dem_forces_1215.{ext}", bbox_inches="tight")
    plt.close(fig1)

    fig2, (ax_l, ax_x) = plt.subplots(1, 2, figsize=(9.0, 3.8), constrained_layout=True)
    y_mm = DEM_LAYERS * 1000.0
    ax_l.barh(y_mm, layer_counts, height=4.2, color="#0072B2", alpha=0.88)
    ax_l.axhline(16.2, color="#D55E00", ls="--", lw=1.0, label="共生耦合核心区底界 y = 16.2 mm")
    ax_l.set_xlabel("断键涉及颗粒数")
    ax_l.set_ylabel("岩样高度层 y (mm)")
    ax_l.set_title(f"(a) 12-15 末态断键深度分布 (共 {len(bidx_280)} 根断键)")
    ax_l.grid(True, ls=":", alpha=0.45)
    ax_l.legend(loc="lower right", frameon=True, fontsize=7.6)

    x_centers = 0.5 * (x_edges_mm[:-1] + x_edges_mm[1:])
    ax_x.bar(x_centers, x_counts, width=20.0, color="#2CA02C", alpha=0.88)
    ax_x.axvspan(UX0 * 1000, UX1 * 1000, color="#009E73", alpha=0.12, label="验收窗口 [83, 240] mm")
    ax_x.set_xlabel("纵向位置 x (mm)")
    ax_x.set_ylabel("断键涉及颗粒数")
    ax_x.set_title(f"(b) 12-15 末态断键颗粒纵向分布 ({len(uniq_280)} 颗)")
    ax_x.grid(True, ls=":", alpha=0.45)
    ax_x.legend(loc="upper right", frameon=True, fontsize=7.6)
    for ext in ("png", "pdf"):
        fig2.savefig(OUT_CT / f"fig2_cutter_dem_bonds_1215.{ext}", bbox_inches="tight")
    plt.close(fig2)

    return {
        "version": "2026-12-15 with matdem (aKN=2*kn, auto nSub=2)",
        "steps_completed": int(steps[-1]),
        "runtime_s": 1777.665,
        "peak_Fy_all_kN": round(float(fy_kn.max()), 3),
        "peak_Ux_m": round(float(ux_m[np.argmax(fy_kn)]), 4),
        "window_Ux_m": [UX0, UX1],
        "window_samples": int(np.sum(win)),
        "contact_persistence_P_Fy_gt_100N": round(p_contact, 4),
        "window_Fy_mean_kN": round(fy_mean, 3),
        "window_Fy_sd_kN": round(fy_sd, 3),
        "window_Fy_min_kN": round(float(fy_kn[win].min()), 3),
        "window_Fy_max_kN": round(float(fy_kn[win].max()), 3),
        "window_Fx_mean_kN": round(fx_mean, 3),
        "window_Fx_sd_kN": round(fx_sd, 3),
        "broken_bonds_250k": int(np.sum(flg_250 == 1)),
        "broken_bonds_280k": int(len(bidx_280)),
        "broken_particles_280k": int(len(uniq_280)),
        "layer_broken_particle_counts_280k": [int(v) for v in layer_counts],
    }


def main() -> None:
    setup_style()
    bd_res = process_brazil_1215()
    ct_res = process_cutter_dem_1215()
    (OUT_BD / "brazil_1215_summary.json").write_text(json.dumps(bd_res, indent=2, ensure_ascii=False), encoding="utf-8")
    (OUT_CT / "cutter_dem_1215_summary.json").write_text(json.dumps(ct_res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"brazil_1215": bd_res, "cutter_dem_1215": ct_res}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
