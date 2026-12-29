# -*- coding: utf-8 -*-
"""
Full Quantitative Acceptance, Visualization, Origin Excel & GIF Generator for
Chapter 4.5 Classic Kirsch (1898) Circular Hole Stress Concentration Benchmark (K0 / K1 / K2).
"""
import csv
import json
import math
import sys
from pathlib import Path
import numpy as np
import pyvista as pv
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
BUNDLE = BASE / "Ch4_5_Kirsch_Hole_V100_Bundle"
sys.path.insert(0, str(BUNDLE))
import build_kirsch_benchmark as bkir

ARCH_DIR = BASE / "Thesis_Figures_Archive" / "09_Ch4_5_Kirsch_Hole"
SINGLE_DIR = ARCH_DIR / "single"
ARCH_DIR.mkdir(parents=True, exist_ok=True)
SINGLE_DIR.mkdir(parents=True, exist_ok=True)

HTML_ASSETS = BASE / "Thesis_Master_Package" / "reports_html" / "assets"
GIF_OUT = BASE / "Thesis_Master_Package" / "gifs" / "10_Ch4_5_Kirsch_Hole.gif"
ORIGIN_XLSX = BASE / "Thesis_Origin_Data" / "Origin_Ch4_5_Kirsch_Hole.xlsx"
OUT_JSON = BUNDLE / "kirsch_acceptance_summary.json"

CASES = [
    ("K0_PureFEM_ct11", "pure_fem", "K0 纯 FEM (O-grid)"),
    ("K1_Sym_Raw_ct11", "sym_raw", "K1 原始共生 (未标定)"),
    ("K2_Sym_Match_ct11", "sym_match", "K2 标定共生 (P1压缩标定)"),
]


def read_monitor_force(csv_path: Path, axis: str = "y"):
    """Read zMonitor-Node-*.csv: returns (steps, time_ms, force_kN_abs)."""
    steps, times, forces = [], [], []
    target_col = "fy(n)" if axis.lower() == "y" else "fx(n)"
    with csv_path.open("r", encoding="utf-8-sig", errors="ignore") as f:
        reader = csv.reader(f)
        header = [h.strip().lower() for h in next(reader)]
        t_idx = header.index("t_mech(s)") if "t_mech(s)" in header else 2
        f_idx = header.index(target_col) if target_col in header else (16 if axis.lower() == "y" else 15)
        for row in reader:
            if len(row) <= f_idx:
                continue
            try:
                st = int(float(row[0]))
                t_ms = float(row[t_idx]) * 1e3
                fv = abs(float(row[f_idx])) / 1e3
                steps.append(st); times.append(t_ms); forces.append(fv)
            except ValueError:
                continue
    return np.array(steps), np.array(times), np.array(forces), header


def extract_clean_fem(vtk_path: Path):
    m = pv.read(str(vtk_path))
    tet_ids = np.where(m.celltypes == 10)[0]
    return m.extract_cells(tet_ids)


def extract_radial_profiles(case_name: str, is_pure_fem: bool):
    out_dir = BUNDLE / f"out-{case_name}"
    fem = extract_clean_fem(out_dir / f"{case_name}-M-25000.vtk")
    pts_f = np.asarray(fem.points)
    u_f = np.asarray(fem.point_data["U"])
    # Initial coordinates = deformed - U (or use Coor if present)
    if "Coor" in fem.point_data:
        c_f = np.asarray(fem.point_data["Coor"])
    else:
        c_f = pts_f - u_f

    # Cell centers and stresses
    cc = np.asarray(fem.cell_centers().points)
    sig = np.asarray(fem.cell_data["sigma"])  # [sxx, syy, szz, sxy, syz, sxz] in Pa

    # Combine FEM + DEM points for radial displacement extraction
    if is_pure_fem:
        c_all, u_all = c_f, u_f
        n_brk = 0
        n_bonds = 0
    else:
        dem = pv.read(str(out_dir / f"{case_name}-dem-particles-25000.vtk"))
        pts_d = np.asarray(dem.points)
        u_d = np.asarray(dem.point_data["displacement"])
        c_d = pts_d - u_d
        c_all = np.vstack([c_f, c_d])
        u_all = np.vstack([u_f, u_d])
        bonds = pv.read(str(out_dir / f"{case_name}-dem-bonds-25000.vtk"))
        n_bonds = int(bonds.n_cells)
        n_brk = int(np.sum(np.asarray(bonds.cell_data["broken"]) > 0))

    # Springline (theta = 0 / 180 deg, |y| < 2.2 mm): r = |x|, u_r = sign(x) * ux (inward < 0)
    ms = np.abs(c_all[:, 1]) < 0.0022
    r_s = np.abs(c_all[ms, 0]) * 1e3
    ur_s = (np.sign(c_all[ms, 0]) * u_all[ms, 0]) * 1e6  # um

    # Crown (theta = 90 / 270 deg, |x| < 2.2 mm): r = |y|, u_r = sign(y) * uy (inward < 0)
    mc = np.abs(c_all[:, 0]) < 0.0022
    r_c = np.abs(c_all[mc, 1]) * 1e3
    ur_c = (np.sign(c_all[mc, 1]) * u_all[mc, 1]) * 1e6  # um

    # Bin profiles cleanly
    def bin_profile(r_arr, v_arr, edges):
        rb, vb = [], []
        for r0, r1 in zip(edges[:-1], edges[1:]):
            m = (r_arr >= r0) & (r_arr < r1)
            if np.any(m):
                rb.append(float(np.mean(r_arr[m])))
                vb.append(float(np.mean(v_arr[m])))
        return np.array(rb), np.array(vb)

    r_edges = np.array([15, 18, 22, 26, 30, 35, 39.5, 40.5, 48, 58, 70, 86, 104, 121], dtype=np.float64)
    rs_b, urs_b = bin_profile(r_s, ur_s, r_edges)
    rc_b, urc_b = bin_profile(r_c, ur_c, r_edges)

    # FEM Stress profiles along springline (|y| < 6 mm -> sig_theta = syy, sig_r = sxx)
    # and crown (|x| < 6 mm -> sig_theta = sxx, sig_r = syy)
    # Use polar stress transformation for all cells near springline (|sin(theta)| < 0.15) & crown (|cos(theta)| < 0.15)
    r_cc = np.hypot(cc[:, 0], cc[:, 1]) * 1e3
    th_cc = np.arctan2(cc[:, 1], cc[:, 0])
    ct, st = np.cos(th_cc), np.sin(th_cc)
    sxx, syy, sxy = sig[:, 0], sig[:, 4], sig[:, 1]
    sig_r = (sxx * ct**2 + syy * st**2 + 2 * sxy * st * ct) / 1e6     # MPa
    sig_t = (sxx * st**2 + syy * ct**2 - 2 * sxy * st * ct) / 1e6     # MPa

    m_ss = np.abs(np.sin(th_cc)) < 0.22
    m_sc = np.abs(np.cos(th_cc)) < 0.22
    s_edges = np.array([15, 19, 24, 30, 39.5, 49, 62, 78, 98, 121], dtype=np.float64)
    rs_sig, st_spr = bin_profile(r_cc[m_ss], sig_t[m_ss], s_edges)
    _, sr_spr = bin_profile(r_cc[m_ss], sig_r[m_ss], s_edges)
    rc_sig, st_crn = bin_profile(r_cc[m_sc], sig_t[m_sc], s_edges)
    _, sr_crn = bin_profile(r_cc[m_sc], sig_r[m_sc], s_edges)

    return {
        "n_bonds": n_bonds, "n_broken": n_brk,
        "rs": rs_b, "urs": urs_b, "rc": rc_b, "urc": urc_b,
        "rs_sig": rs_sig, "st_spr": st_spr, "sr_spr": sr_spr,
        "rc_sig": rc_sig, "st_crn": st_crn, "sr_crn": sr_crn,
    }


def build_geometry_schematic():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=300, gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.patch.set_facecolor("white")

    # Panel (a): Full plate X-Y view
    ax1.add_patch(patches.Rectangle((-120, -120), 240, 240, fc="#d6eaf8", ec="#1b4f72", lw=1.8))
    ax1.add_patch(patches.Rectangle((-40, -40), 80, 80, fc="#fdebd0", ec="#c0392b", lw=2.0, ls="--"))
    ax1.add_patch(patches.Circle((0, 0), 15, fc="white", ec="#17202a", lw=1.8))

    # Biaxial compression arrows
    for xv in (-90, -45, 0, 45, 90):
        ax1.annotate("", xy=(xv, 121), xytext=(xv, 145), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.6))
        ax1.annotate("", xy=(xv, -121), xytext=(xv, -145), arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.6))
    for yv in (-90, -45, 0, 45, 90):
        ax1.annotate("", xy=(121, yv), xytext=(143, yv), arrowprops=dict(arrowstyle="->", color="#2874a6", lw=1.4))
        ax1.annotate("", xy=(-121, yv), xytext=(-143, yv), arrowprops=dict(arrowstyle="->", color="#2874a6", lw=1.4))

    ax1.text(0, 152, "$\\sigma_y^\\infty = -20.0$ MPa（$u_y = 75.0\\,\\mu$m）", ha="center", va="bottom",
             fontsize=9.2, fontweight="bold", color="#c0392b")
    ax1.text(146, 0, "$\\sigma_x^\\infty = -10.0$ MPa\n($K_0 = 0.5$)\n$u_x = 21.4\\,\\mu$m", ha="left", va="center",
             fontsize=8.5, fontweight="bold", color="#1b4f72")
    ax1.text(0, 82, "远场 FEM 连续体区（C3D4，2,600 单元）", ha="center", va="center",
             fontsize=8.8, fontweight="bold", color="#154360")
    ax1.text(0, -28, "局部 HCP DEM 核\n5,016 球 (r=1.25 mm)", ha="center", va="center",
             fontsize=8.0, fontweight="bold", color="#7e5109",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#f5b041", alpha=0.92))
    ax1.annotate("圆孔 a = 15 mm\n起拱线 $\\sigma_\\theta = -50$ MPa\n拱顶 $\\sigma_\\theta = -10$ MPa",
                 xy=(15, 0), xytext=(52, -78), fontsize=8.0, fontweight="bold", color="#17202a",
                 arrowprops=dict(arrowstyle="->", color="#17202a", lw=1.1),
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#85929e", alpha=0.93))
    ax1.annotate("四面共生界面\nx, y = ±40 mm\n（净隙 25 μm）",
                 xy=(-40, 22), xytext=(-115, 45), fontsize=7.9, fontweight="bold", color="#c0392b",
                 arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1),
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#e6b0aa", alpha=0.93))

    ax1.set_xlim(-160, 205)
    ax1.set_ylim(-160, 175)
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title("(a) Kirsch 圆孔板局部共生耦合几何与载荷示意（240×240×10.70 mm³）", fontsize=10.3, fontweight="bold")

    # Panel (b): Zoomed theoretical circumferential stress polar distribution at r = a
    th = np.linspace(0, 2 * math.pi, 360)
    scf = (1.0 + 0.5) + 2.0 * (1.0 - 0.5) * np.cos(2.0 * th)  # |sigma_theta(a,theta)| / p = 1.5 + 1.0*cos(2theta)
    r_plot = 15.0 + 18.0 * scf
    ax2.add_patch(patches.Circle((0, 0), 15.0, fc="#f8f9f9", ec="#17202a", lw=1.8))
    ax2.plot(r_plot * np.cos(th), r_plot * np.sin(th), color="#c0392b", lw=2.3, label="$|\\sigma_\\theta(a,\\theta)| / p$（Kirsch 1898）")
    ax2.fill(r_plot * np.cos(th), r_plot * np.sin(th), color="#f5b7b1", alpha=0.35)
    ax2.axhline(0, color="#7f8c8d", ls=":", lw=0.9)
    ax2.axvline(0, color="#7f8c8d", ls=":", lw=0.9)
    ax2.annotate("起拱线 $\\theta=0^\\circ$\n$|\\sigma_\\theta|=2.5p=50$ MPa", xy=(60, 0), xytext=(22, -45),
                 fontsize=8.3, fontweight="bold", color="#922b21",
                 arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.1))
    ax2.annotate("拱顶 $\\theta=90^\\circ$\n$|\\sigma_\\theta|=0.5p=10$ MPa\n（全域受压，5:1 梯度）", xy=(0, 24), xytext=(-58, 42),
                 fontsize=8.3, fontweight="bold", color="#1a5276",
                 arrowprops=dict(arrowstyle="->", color="#1a5276", lw=1.1))
    ax2.set_xlim(-68, 68)
    ax2.set_ylim(-68, 68)
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.legend(loc="lower left", fontsize=8.3, framealpha=0.92)
    ax2.set_title("(b) 孔边环向压应力集中分布（$K_0 = 0.5$，全域受压无拉压混杂）", fontsize=10.3, fontweight="bold")

    fig.suptitle("第四章 §4.5 Kirsch（1898）经典圆孔应力集中跨共生界面基准模型示意图", fontsize=12.2, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    for p in (ARCH_DIR / "combo_kirsch_geometry.png", SINGLE_DIR / "geom_kirsch_hole.png"):
        fig.savefig(p, dpi=300)
        print(f"[SAVED] Geometry -> {p}")
    plt.close(fig)


def render_vtk_comparison_and_gif():
    pv.OFF_SCREEN = True
    # 1) Static side-by-side 3D VTK comparison: K0_PureFEM vs K2_Sym_Match (|U| in um)
    m0 = extract_clean_fem(BUNDLE / "out-K0_PureFEM_ct11" / "K0_PureFEM_ct11-M-25000.vtk")
    m2 = extract_clean_fem(BUNDLE / "out-K2_Sym_Match_ct11" / "K2_Sym_Match_ct11-M-25000.vtk")
    p2 = pv.read(str(BUNDLE / "out-K2_Sym_Match_ct11" / "K2_Sym_Match_ct11-dem-particles-25000.vtk"))

    m0.point_data["U_um"] = np.linalg.norm(np.asarray(m0.point_data["U"]), axis=1) * 1e6
    m2.point_data["U_um"] = np.linalg.norm(np.asarray(m2.point_data["U"]), axis=1) * 1e6
    p2.point_data["U_um"] = np.linalg.norm(np.asarray(p2.point_data["displacement"]), axis=1) * 1e6

    clim = [0.0, 80.0]
    cam = [(0.0, 0.0, 0.44), (0.0, 0.0, 0.005), (0.0, 1.0, 0.0)]

    pl = pv.Plotter(off_screen=True, shape=(1, 2), window_size=(1500, 720))
    pl.set_background("white")

    pl.subplot(0, 0)
    pl.add_mesh(m0, scalars="U_um", cmap="turbo", clim=clim, show_edges=True, edge_color="#5d6d7e", line_width=0.35,
                scalar_bar_args={"title": "|U| (um)", "vertical": False, "position_x": 0.2, "width": 0.6})
    pl.add_text("K0 Pure FEM (O-grid Circular Hole)", font_size=11, color="black")
    pl.camera_position = cam

    pl.subplot(0, 1)
    pl.add_mesh(m2, scalars="U_um", cmap="turbo", clim=clim, show_edges=True, edge_color="#5d6d7e", line_width=0.35,
                scalar_bar_args={"title": "|U| (um)", "vertical": False, "position_x": 0.2, "width": 0.6})
    pl.add_mesh(p2, scalars="U_um", cmap="turbo", clim=clim, render_points_as_spheres=True, point_size=7.5,
                show_scalar_bar=False)
    pl.add_text("K2 Calibrated Symbiotic (5,016 HCP + 4-Wall Interface)", font_size=11, color="black")
    pl.camera_position = cam

    out_vtk_img = ARCH_DIR / "combo_kirsch_vtk_field.png"
    pl.screenshot(str(out_vtk_img))
    pl.close()
    print(f"[SAVED] VTK Comparison -> {out_vtk_img}")

    # 2) Loading Evolution GIF (10 frames step 2500..25000)
    frames = []
    cam_gif = [(0.05, -0.07, 0.41), (0.0, 0.0, 0.005), (0.0, 1.0, 0.0)]
    for st in range(2500, 27500, 2500):
        mf = extract_clean_fem(BUNDLE / "out-K2_Sym_Match_ct11" / f"K2_Sym_Match_ct11-M-{st}.vtk")
        pd = pv.read(str(BUNDLE / "out-K2_Sym_Match_ct11" / f"K2_Sym_Match_ct11-dem-particles-{st}.vtk"))
        mf.point_data["U_um"] = np.linalg.norm(np.asarray(mf.point_data["U"]), axis=1) * 1e6
        pd.point_data["U_um"] = np.linalg.norm(np.asarray(pd.point_data["displacement"]), axis=1) * 1e6
        pg = pv.Plotter(off_screen=True, window_size=(960, 720))
        pg.set_background("white")
        pg.add_mesh(mf, scalars="U_um", cmap="turbo", clim=clim, show_edges=True, edge_color="#7f8c8d", line_width=0.3,
                    scalar_bar_args={"title": "|U| (um)"})
        pg.add_mesh(pd, scalars="U_um", cmap="turbo", clim=clim, render_points_as_spheres=True, point_size=7.0,
                    show_scalar_bar=False)
        pg.add_text(f"Kirsch (1898) K2 Symbiotic | step {st} (t={st*0.1:.0f} us)", font_size=12, color="black")
        pg.camera_position = cam_gif
        frames.append(Image.fromarray(pg.screenshot(return_img=True)))
        pg.close()
    frames[0].save(str(GIF_OUT), save_all=True, append_images=frames[1:], duration=450, loop=0)
    print(f"[SAVED] GIF ({len(frames)} frames) -> {GIF_OUT}")


def main():
    bkir.verify_kirsch_formulas()
    build_geometry_schematic()

    results = {}
    print("=== Ch4.5 Kirsch (1898) Quantitative Acceptance Summary ===")
    for cname, mode, label in CASES:
        out_dir = BUNDLE / f"out-{cname}"
        st_yp, t_yp, fy_p, hdr = read_monitor_force(out_dir / "zMonitor-Node-y_pos.csv", axis="y")
        _, _, fy_n, _ = read_monitor_force(out_dir / "zMonitor-Node-y_neg.csv", axis="y")
        _, _, fx_p, _ = read_monitor_force(out_dir / "zMonitor-Node-x_pos.csv", axis="x")
        _, _, fx_n, _ = read_monitor_force(out_dir / "zMonitor-Node-x_neg.csv", axis="x")

        # Average last 5 monitor samples for final quasi-static force
        fy_end = float(0.5 * (np.mean(fy_p[-5:]) + np.mean(fy_n[-5:])))
        fx_end = float(0.5 * (np.mean(fx_p[-5:]) + np.mean(fx_n[-5:])))
        eq_y_pct = abs(float(np.mean(fy_p[-5:]) - np.mean(fy_n[-5:]))) / max(fy_end, 1e-6) * 100.0
        eq_x_pct = abs(float(np.mean(fx_p[-5:]) - np.mean(fx_n[-5:]))) / max(fx_end, 1e-6) * 100.0

        prof = extract_radial_profiles(cname, is_pure_fem=(mode == "pure_fem"))
        results[cname] = {
            "mode": mode, "label": label,
            "Fy_end_kN": round(fy_end, 3), "Fx_end_kN": round(fx_end, 3),
            "K0_eff": round(fx_end / max(fy_end, 1e-6), 4),
            "eq_y_pct": round(eq_y_pct, 3), "eq_x_pct": round(eq_x_pct, 3),
            "n_bonds": prof["n_bonds"], "n_broken": prof["n_broken"],
            "t_ms": t_yp, "Fy_hist": 0.5 * (fy_p + fy_n), "Fx_hist": 0.5 * (fx_p + fx_n),
            "prof": prof,
        }
        print(
            f"{cname}: Fy={fy_end:6.3f} kN (eq {eq_y_pct:.3f}%), Fx={fx_end:6.3f} kN (eq {eq_x_pct:.3f}%), "
            f"K0_eff={fx_end/fy_end:.4f}, broken={prof['n_broken']}/{prof['n_bonds']}, "
            f"ur_spr(r~16.5)={prof['urs'][0]:6.2f} um, ur_crn(r~16.5)={prof['urc'][0]:6.2f} um"
        )

    # Analytical curves
    r_dense_mm = np.linspace(15.0, 120.0, 200)
    r_dense_m = r_dense_mm * 1e-3
    sr_s_an, st_s_an, _, ur_s_an, _ = bkir.kirsch_analytical_plane_stress(r_dense_m, 0.0)
    sr_c_an, st_c_an, _, ur_c_an, _ = bkir.kirsch_analytical_plane_stress(r_dense_m, math.pi / 2.0)

    # Print error of K0 & K2 vs Kirsch analytical at hole rim (r=16.5 mm) and interface (r=40 mm)
    k0_fy = results["K0_PureFEM_ct11"]["Fy_end_kN"]
    k2_fy = results["K2_Sym_Match_ct11"]["Fy_end_kN"]
    k1_fy = results["K1_Sym_Raw_ct11"]["Fy_end_kN"]
    print(f"--- Cross-case Fy vs K0_PureFEM: K1_Raw={(k1_fy-k0_fy)/k0_fy*100:+.2f}%, K2_Match={(k2_fy-k0_fy)/k0_fy*100:+.2f}% ---")

    # Save JSON summary (serializable)
    json_out = {}
    for cname, r in results.items():
        json_out[cname] = {
            k: v for k, v in r.items() if k not in ("t_ms", "Fy_hist", "Fx_hist", "prof")
        }
        json_out[cname]["ur_springline_um_at_rmin"] = round(float(r["prof"]["urs"][0]), 3)
        json_out[cname]["ur_crown_um_at_rmin"] = round(float(r["prof"]["urc"][0]), 3)
        json_out[cname]["sig_theta_springline_MPa_at_rmin"] = round(float(r["prof"]["st_spr"][0]), 2)
        json_out[cname]["sig_theta_crown_MPa_at_rmin"] = round(float(r["prof"]["st_crn"][0]), 2)
    OUT_JSON.write_text(json.dumps(json_out, indent=2, ensure_ascii=False), encoding="utf-8")

    # --- 4-Panel Publication-Grade Quantitative Figure ---
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=300)
    fig.patch.set_facecolor("white")
    ax1, ax2, ax3, ax4 = axes.flat

    styles = {
        "K0_PureFEM_ct11": ("#2c3e50", "o", "-"),
        "K1_Sym_Raw_ct11": ("#e67e22", "s", "--"),
        "K2_Sym_Match_ct11": ("#c0392b", "^", "-"),
    }

    # (a) Springline radial displacement u_r(r, theta=0)
    ax1.axvspan(15, 40, color="#fef5e7", alpha=0.8, label="近孔 HCP DEM 核 [15, 40] mm")
    ax1.axvline(40, color="#b7950b", ls=":", lw=1.2)
    ax1.plot(r_dense_mm, ur_s_an * 1e6, color="#1f77b4", lw=2.3, label="Kirsch (1898) 精确解析解")
    for cname, _, lbl in CASES:
        c, mk, ls = styles[cname]
        p = results[cname]["prof"]
        ax1.plot(p["rs"], p["urs"], f"{ls}{mk}", color=c, lw=1.7, ms=5.0, mfc="white" if cname == "K0_PureFEM_ct11" else c, label=lbl)
    ax1.set_xlabel("径向距离 $r$ (mm)（圆孔边 15 mm → 共生界面 40 mm → 外边界 120 mm）", fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("起拱线径向位移 $u_r(r, 0^\\circ)$ (μm)", fontsize=9.8, fontweight="bold")
    ax1.set_title("(a) 起拱线（$\\theta=0^\\circ$）跨界面径向位移分布对标", fontsize=10.6, fontweight="bold")
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

    # (b) Crown radial displacement u_r(r, theta=90)
    ax2.axvspan(15, 40, color="#fef5e7", alpha=0.8)
    ax2.axvline(40, color="#b7950b", ls=":", lw=1.2)
    ax2.plot(r_dense_mm, ur_c_an * 1e6, color="#1f77b4", lw=2.3, label="Kirsch (1898) 精确解析解")
    for cname, _, lbl in CASES:
        c, mk, ls = styles[cname]
        p = results[cname]["prof"]
        ax2.plot(p["rc"], p["urc"], f"{ls}{mk}", color=c, lw=1.7, ms=5.0, mfc="white" if cname == "K0_PureFEM_ct11" else c, label=lbl)
    ax2.set_xlabel("径向距离 $r$ (mm)", fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("拱顶径向位移 $u_r(r, 90^\\circ)$ (μm)", fontsize=9.8, fontweight="bold")
    ax2.set_title("(b) 拱顶（$\\theta=90^\\circ$）跨界面径向收敛位移分布对标", fontsize=10.6, fontweight="bold")
    ax2.grid(True, ls="--", alpha=0.35)
    ax2.legend(loc="lower left", fontsize=7.8, framealpha=0.92)

    # (c) Hoop stress sigma_theta(r) along Springline & Crown vs Kirsch (1898)
    ax3.axvspan(15, 40, color="#fef5e7", alpha=0.65)
    ax3.axvline(40, color="#b7950b", ls=":", lw=1.2)
    ax3.plot(r_dense_mm, -st_s_an / 1e6, color="#c0392b", lw=2.2, label="Kirsch 解析解：起拱线 $|\\sigma_\\theta|$ (孔边 50 MPa)")
    ax3.plot(r_dense_mm, -st_c_an / 1e6, color="#1f77b4", lw=2.2, label="Kirsch 解析解：拱顶 $|\\sigma_\\theta|$ (孔边 10 MPa)")
    p0 = results["K0_PureFEM_ct11"]["prof"]
    p2 = results["K2_Sym_Match_ct11"]["prof"]
    ax3.plot(p0["rs_sig"], -p0["st_spr"], "o", color="#c0392b", mfc="white", ms=5.5, mew=1.4, label="K0 纯 FEM：起拱线 $|\\sigma_\\theta|$")
    ax3.plot(p0["rc_sig"], -p0["st_crn"], "s", color="#1f77b4", mfc="white", ms=5.5, mew=1.4, label="K0 纯 FEM：拱顶 $|\\sigma_\\theta|$")
    ax3.plot(p2["rs_sig"], -p2["st_spr"], "^", color="#922b21", ms=6.0, label="K2 标定共生外区 FEM：起拱线 $|\\sigma_\\theta|$")
    ax3.plot(p2["rc_sig"], -p2["st_crn"], "D", color="#154360", ms=5.2, label="K2 标定共生外区 FEM：拱顶 $|\\sigma_\\theta|$")
    ax3.set_xlabel("径向距离 $r$ (mm)（外区 FEM 起点 $r = 40$ mm）", fontsize=9.5, fontweight="bold")
    ax3.set_ylabel("环向压应力幅值 $|\\sigma_\\theta|$ (MPa)", fontsize=9.8, fontweight="bold")
    ax3.set_title("(c) 起拱线与拱顶环向应力集中及外区 FEM 跨界面吻合度", fontsize=10.6, fontweight="bold")
    ax3.set_ylim(0, 56)
    ax3.grid(True, ls="--", alpha=0.35)
    ax3.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    # (d) Far-field reaction force history Fy(t) & Fx(t)
    for cname, _, lbl in CASES:
        c, _, ls = styles[cname]
        r = results[cname]
        ax4.plot(r["t_ms"], r["Fy_hist"], color=c, ls=ls, lw=2.0, label=f"{lbl}: $F_y$={r['Fy_end_kN']:.2f} kN")
        ax4.plot(r["t_ms"], r["Fx_hist"], color=c, ls=":", lw=1.5, alpha=0.8)
    ax4.text(1.5, 42, "上方三条：$F_y$（竖向主压）\n下方三条：$F_x$（侧向 $K_0=0.5$）", fontsize=8.2,
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bdc3c7", alpha=0.92))
    ax4.set_xlabel("加载时间 $t$ (ms)", fontsize=9.5, fontweight="bold")
    ax4.set_ylabel("远场边界总反力 $F_y / F_x$ (kN)", fontsize=9.8, fontweight="bold")
    ax4.set_title("(d) 远场双向边界反力加载历程与宏观刚度标定验证", fontsize=10.6, fontweight="bold")
    ax4.grid(True, ls="--", alpha=0.35)
    ax4.legend(loc="upper left", fontsize=7.8, framealpha=0.92)

    fig.suptitle("第四章 §4.5 Kirsch（1898）圆孔应力集中基准（$K_0 = 0.5$）解析解、纯 FEM 与局部共生定量对标",
                 fontsize=12.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    for out_p in (ARCH_DIR / "curve_Kirsch_summary.png", HTML_ASSETS / "curve_Kirsch_summary.png"):
        out_p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_p, dpi=300)
        print(f"[SAVED] Quantitative Figure -> {out_p}")
    plt.close(fig)

    # --- Save Origin 3-row Header Excel ---
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    header_fill = PatternFill("solid", fgColor="DCE6F1")
    bold = Font(bold=True, name="Microsoft YaHei", size=10)

    def add_sheet(title, h1, h2, h3, cols_data):
        ws = wb.create_sheet(title)
        ws.append(h1); ws.append(h2); ws.append(h3)
        n_max = max(len(c) for c in cols_data)
        for i in range(n_max):
            ws.append([float(c[i]) if i < len(c) else None for c in cols_data])
        for ci in range(1, len(h1) + 1):
            ws.cell(1, ci).font = bold
            ws.cell(1, ci).fill = header_fill
            ws.cell(1, ci).alignment = Alignment(horizontal="center")

    add_sheet(
        "Springline_ur",
        ["r_Kirsch", "ur_Kirsch", "r_K0", "ur_K0", "r_K1", "ur_K1", "r_K2", "ur_K2"],
        ["mm", "um", "mm", "um", "mm", "um", "mm", "um"],
        ["Kirsch半径", "Kirsch起拱线ur", "纯FEM", "纯FEM起拱线ur", "原始共生", "原始共生ur", "标定共生", "标定共生ur"],
        [r_dense_mm, ur_s_an * 1e6,
         results["K0_PureFEM_ct11"]["prof"]["rs"], results["K0_PureFEM_ct11"]["prof"]["urs"],
         results["K1_Sym_Raw_ct11"]["prof"]["rs"], results["K1_Sym_Raw_ct11"]["prof"]["urs"],
         results["K2_Sym_Match_ct11"]["prof"]["rs"], results["K2_Sym_Match_ct11"]["prof"]["urs"]],
    )
    add_sheet(
        "Crown_ur",
        ["r_Kirsch", "ur_Kirsch", "r_K0", "ur_K0", "r_K1", "ur_K1", "r_K2", "ur_K2"],
        ["mm", "um", "mm", "um", "mm", "um", "mm", "um"],
        ["Kirsch半径", "Kirsch拱顶ur", "纯FEM", "纯FEM拱顶ur", "原始共生", "原始共生ur", "标定共生", "标定共生ur"],
        [r_dense_mm, ur_c_an * 1e6,
         results["K0_PureFEM_ct11"]["prof"]["rc"], results["K0_PureFEM_ct11"]["prof"]["urc"],
         results["K1_Sym_Raw_ct11"]["prof"]["rc"], results["K1_Sym_Raw_ct11"]["prof"]["urc"],
         results["K2_Sym_Match_ct11"]["prof"]["rc"], results["K2_Sym_Match_ct11"]["prof"]["urc"]],
    )
    add_sheet(
        "Reaction_History",
        ["Time", "Fy_K0", "Fx_K0", "Fy_K1", "Fx_K1", "Fy_K2", "Fx_K2"],
        ["ms", "kN", "kN", "kN", "kN", "kN", "kN"],
        ["加载时间", "纯FEM竖向反力", "纯FEM侧向反力", "原始共生Fy", "原始共生Fx", "标定共生Fy", "标定共生Fx"],
        [results["K0_PureFEM_ct11"]["t_ms"],
         results["K0_PureFEM_ct11"]["Fy_hist"], results["K0_PureFEM_ct11"]["Fx_hist"],
         results["K1_Sym_Raw_ct11"]["Fy_hist"], results["K1_Sym_Raw_ct11"]["Fx_hist"],
         results["K2_Sym_Match_ct11"]["Fy_hist"], results["K2_Sym_Match_ct11"]["Fx_hist"]],
    )
    wb.save(ORIGIN_XLSX)
    print(f"[SAVED] Origin Excel -> {ORIGIN_XLSX}")

    render_vtk_comparison_and_gif()


if __name__ == "__main__":
    main()
