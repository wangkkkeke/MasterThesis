# -*- coding: utf-8 -*-
"""
Extract quantitative 3D mixed-mode (I+III) crack propagation metrics for Ch5.2c SENDB
(beta = 0, 20, 30, 45.9 deg) from existing formal_run VTKs:
  (a) Crack lateral trajectory x_crack(y) & lateral spread along beam height
  (b) 3D crack plane twist angle gamma(y) = atan(dx/dz) along beam height
  (c) Cumulative broken bonds N_brk(u_y) & initiation threshold displacement
  (d) Crack front height progression y_tip(u_y) across loading displacement
Updates Origin_Ch5_2c_SENDB.xlsx with new sheets and saves 300-DPI 4-panel figure.
"""
import json
import math
from pathlib import Path
import numpy as np
import pyvista as pv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
SENDB_DIR = BASE / "SENDB_multimode" / "formal_run"
ORIGIN_XLSX = BASE / "Thesis_Origin_Data" / "Origin_Ch5_2c_SENDB.xlsx"
ARCH_FIG = BASE / "Thesis_Figures_Archive" / "07_Ch5_2c_SENDB_MixedMode" / "curve_SENDB_crack_propagation.png"
HTML_FIG = BASE / "Thesis_Master_Package" / "reports_html" / "assets" / "curve_SENDB_crack_propagation.png"
OUT_JSON = SENDB_DIR / "sendb_crack_propagation_metrics.json"

CASES = [
    ("SENDB_b00", 0.0, "#1f77b4", "o"),
    ("SENDB_b20", 20.0, "#27ae60", "s"),
    ("SENDB_b30", 30.0, "#e67e22", "^"),
    ("SENDB_b459", 45.9, "#c0392b", "D"),
]
DT_S = 3.0e-7
V_LOAD = 0.25  # m/s
STEPS = list(range(1000, 16000, 1000))


def broken_bond_midpoints_mm(vtk_path: Path):
    m = pv.read(str(vtk_path))
    brk = np.asarray(m.cell_data["broken"])
    idx = np.where(brk > 0)[0]
    if len(idx) == 0:
        return np.zeros((0, 3), dtype=np.float64)
    # Each line cell has 2 vertices: connectivity is [2, p0, p1, 2, p2, p3, ...]
    cells = m.lines.reshape(-1, 3)
    p0 = m.points[cells[idx, 1]]
    p1 = m.points[cells[idx, 2]]
    mids = 0.5 * (p0 + p1) * 1e3  # mm
    return mids


def main():
    all_metrics = {}
    y_bins = np.arange(36.0, 88.0, 4.0)  # 4 mm slices from notch tip (36 mm) to top (84 mm)
    y_centers = 0.5 * (y_bins[:-1] + y_bins[1:])

    for cname, beta, col, mk in CASES:
        out_dir = SENDB_DIR / f"out-{cname}"
        # 1) Time evolution across steps 1000..15000
        u_list, n_list, ytip_list, xspan_list = [], [], [], []
        for st in STEPS:
            uy_mm = st * DT_S * V_LOAD * 1e3
            mids = broken_bond_midpoints_mm(out_dir / f"{cname}-dem-bonds-{st}.vtk")
            n_brk = int(len(mids))
            # Filter main crack zone (y >= 35 mm, above/at notch tip)
            mids_up = mids[mids[:, 1] >= 35.0] if n_brk > 0 else mids
            if len(mids_up) >= 5:
                y_tip = float(np.percentile(mids_up[:, 1], 95))
                x_sp = float(np.percentile(mids_up[:, 0], 95) - np.percentile(mids_up[:, 0], 5))
            elif len(mids_up) > 0:
                y_tip = float(mids_up[:, 1].max())
                x_sp = float(mids_up[:, 0].max() - mids_up[:, 0].min())
            else:
                y_tip = 36.0
                x_sp = 0.0
            u_list.append(round(uy_mm, 4))
            n_list.append(n_brk)
            ytip_list.append(round(y_tip, 2))
            xspan_list.append(round(x_sp, 2))

        # Initiation threshold displacement (first step with >= 10 broken bonds)
        u_init = next((u for u, n in zip(u_list, n_list) if n >= 10), u_list[-1])

        # 2) Final frame (step 15000) spatial trajectory & 3D twist angle gamma(y)
        mids_final = broken_bond_midpoints_mm(out_dir / f"{cname}-dem-bonds-15000.vtk")
        # Separate upper/lower propagation slices along y
        slice_y, slice_x_mean, slice_x_std, slice_x_p90, slice_gamma_deg, slice_cnt = [], [], [], [], [], []
        for y0, y1 in zip(y_bins[:-1], y_bins[1:]):
            mask = (mids_final[:, 1] >= y0) & (mids_final[:, 1] < y1)
            pts = mids_final[mask]
            if len(pts) >= 8:
                xm = float(np.mean(pts[:, 0]))
                xs = float(np.std(pts[:, 0]))
                xp90 = float(np.percentile(pts[:, 0], 90) - np.percentile(pts[:, 0], 10))
                # Fit x = a * z + b to extract 3D crack twist angle gamma = atan(|a|) in deg
                z_c = pts[:, 2] - np.mean(pts[:, 2])
                x_c = pts[:, 0] - xm
                if np.sum(z_c**2) > 1.0:
                    slope = float(np.sum(z_c * x_c) / np.sum(z_c**2))
                    gamma = math.degrees(math.atan(slope))
                else:
                    gamma = 0.0
                slice_y.append(round(0.5 * (y0 + y1), 1))
                slice_x_mean.append(round(xm, 3))
                slice_x_std.append(round(xs, 3))
                slice_x_p90.append(round(xp90, 3))
                slice_gamma_deg.append(round(gamma, 2))
                slice_cnt.append(int(len(pts)))

        # Compute near-tip lateral spread / deflection angle theta_0 (at front surface z > +20 mm vs back z < -20 mm)
        # Also compute twist angle near notch (y in [36, 48]) vs near top (y in [72, 84])
        g_low = [abs(g) for y, g in zip(slice_y, slice_gamma_deg) if 36 <= y <= 48]
        g_top = [abs(g) for y, g in zip(slice_y, slice_gamma_deg) if 72 <= y <= 84]
        gamma_init = float(np.mean(g_low)) if g_low else 0.0
        gamma_top = float(np.mean(g_top)) if g_top else 0.0

        # Compute in-plane I-II crack path length L_c and global deflection angle relative to pre-notch axis
        y_arr_sl = np.array(slice_y, dtype=np.float64)
        x_arr_sl = np.array(slice_x_mean, dtype=np.float64)
        path_len = float(np.sum(np.hypot(np.diff(x_arr_sl), np.diff(y_arr_sl)))) if len(y_arr_sl) >= 2 else 0.0
        # Global propagation angle from vertical Y-axis (positive toward left / -X back to top indenter)
        dx_tot = x_arr_sl[0] - x_arr_sl[-1] if len(x_arr_sl) >= 2 else 0.0
        dy_tot = y_arr_sl[-1] - y_arr_sl[0] if len(y_arr_sl) >= 2 else 1.0
        alpha_vert = math.degrees(math.atan2(dx_tot, dy_tot))
        # Total deflection angle theta_def relative to pre-notch direction (+beta from vertical)
        theta_def = beta + alpha_vert

        # Effective lateral projected width at y = 40 mm vs y = 76 mm
        w_max = max(slice_x_p90) if slice_x_p90 else 0.0
        x_peak_offset = float(np.percentile(mids_final[:, 0], 95))

        all_metrics[cname] = {
            "beta_deg": beta,
            "u_init_mm": u_init,
            "n_broken_final": int(len(mids_final)),
            "x_start_mm": round(float(x_arr_sl[0]), 2),
            "x_end_mm": round(float(x_arr_sl[-1]), 2),
            "path_len_mm": round(path_len, 2),
            "alpha_vert_deg": round(alpha_vert, 2),
            "theta_def_deg": round(theta_def, 2),
            "gamma_init_deg": round(gamma_init, 2),
            "gamma_top_deg": round(gamma_top, 2),
            "max_lateral_band_p10_p90_mm": round(w_max, 2),
            "x_p95_mm": round(x_peak_offset, 2),
            "history": {"u_y_mm": u_list, "n_broken": n_list, "y_tip_mm": ytip_list, "x_span_mm": xspan_list},
            "slices": {
                "y_mm": slice_y, "x_mean_mm": slice_x_mean, "x_std_mm": slice_x_std,
                "x_band_mm": slice_x_p90, "gamma_deg": slice_gamma_deg, "count": slice_cnt,
            },
        }
        print(
            f"{cname} (beta={beta:4.1f} deg): N_brk={len(mids_final):4d}, u_init={u_init:.3f} mm, "
            f"x_start={x_arr_sl[0]:5.2f} -> x_end={x_arr_sl[-1]:4.2f} mm, "
            f"L_c={path_len:5.2f} mm, alpha_vert={alpha_vert:5.2f} deg, theta_def={theta_def:5.2f} deg"
        )

    OUT_JSON.write_text(json.dumps(all_metrics, indent=2, ensure_ascii=False), encoding="utf-8")

    # --- Plot 4-Panel Publication-Grade Figure ---
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=300)
    fig.patch.set_facecolor("white")
    ax1, ax2, ax3, ax4 = axes.flat

    for cname, beta, col, mk in CASES:
        m = all_metrics[cname]
        lbl = f"$\\beta = {beta:.1f}^\\circ$" if beta % 1 else f"$\\beta = {int(beta)}^\\circ$"
        sl = m["slices"]
        hs = m["history"]

        # (a) Crack lateral center trajectory x_mean(y)
        y_arr = np.array(sl["y_mm"])
        xm_arr = np.array(sl["x_mean_mm"])
        ax1.plot(xm_arr, y_arr, f"-{mk}", color=col, lw=2.0, ms=4.8,
                 label=f"{lbl} ($x$: {m['x_start_mm']:.1f}→{m['x_end_mm']:.1f} mm)")

        # (c) Cumulative broken bonds N_brk vs indenter displacement u_y
        ax3.plot(hs["u_y_mm"], hs["n_broken"], f"-{mk}", color=col, lw=2.0, ms=4.5,
                 label=f"{lbl} (终态 {m['n_broken_final']} 键)")

        # (d) Crack tip height y_tip(u_y) vs indenter displacement u_y
        ax4.plot(hs["u_y_mm"], hs["y_tip_mm"], f"-{mk}", color=col, lw=2.0, ms=4.5,
                 label=f"{lbl} (起裂 $u_y\\approx${m['u_init_mm']:.2f} mm)")

    # (b) In-plane I-II deflection angle theta_def(beta) & path length L_c(beta) vs beta
    betas = np.array([all_metrics[c]["beta_deg"] for c, _, _, _ in CASES])
    thetas = np.array([all_metrics[c]["theta_def_deg"] for c, _, _, _ in CASES])
    l_paths = np.array([all_metrics[c]["path_len_mm"] for c, _, _, _ in CASES])
    l1 = ax2.plot(betas, thetas, "-o", color="#c0392b", lw=2.2, ms=6.5, label="相对切口偏转角 $\\theta_{\\mathrm{def}}(\\beta)$")
    ax2.axhline(70.5, color="#7f8c8d", ls="--", lw=1.2, label="MTS 准则纯 II 型极限 ($70.5^\\circ$)")
    for b, th in zip(betas, thetas):
        ax2.annotate(f"{th:.1f}°", xy=(b, th), xytext=(b - 1.5, th + 3.5), fontsize=8.3, fontweight="bold", color="#922b21")
    ax2_r = ax2.twinx()
    l2 = ax2_r.plot(betas, l_paths, "--s", color="#1f77b4", lw=1.8, ms=5.8, label="裂纹扩展路径长度 $L_c(\\beta)$")
    ax2_r.set_ylabel("裂纹扩展路径长度 $L_c$ (mm)", fontsize=10, fontweight="bold", color="#1f77b4")
    ax2_r.tick_params(axis="y", labelcolor="#1f77b4")
    ax2_r.set_ylim(40, 56)

    ax1.axvline(0.0, color="#7f8c8d", ls=":", lw=1.1)
    ax1.axhline(36.0, color="#922b21", ls="--", lw=1.0, alpha=0.7)
    ax1.text(-2.2, 37.0, "预制切口尖端 y = 36 mm", fontsize=8.0, color="#922b21")
    ax1.set_xlabel("裂纹面沿梁长向质心偏移 $x_{\\mathrm{crack}}$ (mm)", fontsize=10, fontweight="bold")
    ax1.set_ylabel("沿梁高坐标 $y$ (mm)", fontsize=10, fontweight="bold")
    ax1.set_title("(a) 不同倾角 $\\beta$ 下 I–II 复合翼裂纹扩展轨迹 $x_{\\mathrm{crack}}(y)$", fontsize=10.8, fontweight="bold")
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    ax2.set_xlabel("预制切口倾角 $\\beta$ (°)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("相对切口轴线偏转角 $\\theta_{\\mathrm{def}}$ (°)", fontsize=10, fontweight="bold", color="#c0392b")
    ax2.tick_params(axis="y", labelcolor="#c0392b")
    ax2.set_title("(b) 复合裂纹偏转角 $\\theta_{\\mathrm{def}}$（对标 MTS 准则）与路径长度 $L_c$", fontsize=10.8, fontweight="bold")
    ax2.set_xlim(-3, 51)
    ax2.set_ylim(-6, 80)
    ax2.grid(True, ls="--", alpha=0.35)
    h1, lab1 = ax2.get_legend_handles_labels()
    h2, lab2 = ax2_r.get_legend_handles_labels()
    ax2.legend(h1 + h2, lab1 + lab2, loc="upper left", fontsize=7.9, framealpha=0.92)

    ax3.set_xlabel("加载压头竖向位移 $u_y$ (mm)", fontsize=10, fontweight="bold")
    ax3.set_ylabel("累积断裂粘结键数 $N_{\\mathrm{brk}}$（表征有效断裂面积）", fontsize=10, fontweight="bold")
    ax3.set_title("(c) 多角度累积断键演化与断裂耗散随 $\\beta$ 单调增长", fontsize=10.8, fontweight="bold")
    ax3.grid(True, ls="--", alpha=0.35)
    ax3.legend(loc="upper left", fontsize=8.2, framealpha=0.92)

    ax4.axhline(36.0, color="#922b21", ls="--", lw=1.0, alpha=0.7)
    ax4.axhline(83.3, color="#2c3e50", ls=":", lw=1.0, alpha=0.7)
    ax4.text(0.55, 84.3, "贯通终态 y ≈ 83.3 mm", fontsize=8.0, color="#2c3e50")
    ax4.set_xlabel("加载压头竖向位移 $u_y$ (mm)", fontsize=10, fontweight="bold")
    ax4.set_ylabel("裂纹前沿高度 $y_{\\mathrm{tip}}$ (mm)", fontsize=10, fontweight="bold")
    ax4.set_title("(d) 裂纹前沿高度扩展历程与复合度起裂滞后效应", fontsize=10.8, fontweight="bold")
    ax4.set_ylim(32, 90)
    ax4.grid(True, ls="--", alpha=0.35)
    ax4.legend(loc="lower right", fontsize=8.2, framealpha=0.92)

    fig.suptitle("全尺寸 SENDB 砂岩多角度（$\\beta = 0^\\circ / 20^\\circ / 30^\\circ / 45.9^\\circ$）I–II 复合裂纹扩展轨迹与偏转定量分析",
                 fontsize=12.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    for out_p in (ARCH_FIG, HTML_FIG):
        out_p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_p, dpi=300)
        print(f"[SAVED] Figure -> {out_p}")
    plt.close(fig)

    # --- Append Crack Propagation Sheets to Origin_Ch5_2c_SENDB.xlsx ---
    if ORIGIN_XLSX.exists():
        wb = openpyxl.load_workbook(ORIGIN_XLSX)
        for sname in ("Crack_Evolution_Time", "Crack_Twist_Height"):
            if sname in wb.sheetnames:
                del wb[sname]
        header_fill = PatternFill("solid", fgColor="DCE6F1")
        bold = Font(bold=True, name="Microsoft YaHei", size=10)

        # Sheet 1: Time evolution
        ws1 = wb.create_sheet("Crack_Evolution_Time")
        r1 = ["Displacement uy"]
        r2 = ["mm"]
        r3 = ["压头位移"]
        for cname, beta, _, _ in CASES:
            tag = f"b{beta:g}"
            r1.extend([f"N_brk_{tag}", f"y_tip_{tag}"])
            r2.extend(["-", "mm"])
            r3.extend([f"β={beta}°断键数", f"β={beta}°裂纹前沿高度"])
        ws1.append(r1); ws1.append(r2); ws1.append(r3)
        for i in range(len(STEPS)):
            row = [all_metrics["SENDB_b00"]["history"]["u_y_mm"][i]]
            for cname, _, _, _ in CASES:
                row.append(all_metrics[cname]["history"]["n_broken"][i])
                row.append(all_metrics[cname]["history"]["y_tip_mm"][i])
            ws1.append(row)

        # Sheet 2: Twist & trajectory vs height
        ws2 = wb.create_sheet("Crack_Twist_Height")
        r1 = ["Height y"]
        r2 = ["mm"]
        r3 = ["梁高切片"]
        for cname, beta, _, _ in CASES:
            tag = f"b{beta:g}"
            r1.extend([f"x_crack_{tag}", f"gamma_abs_{tag}"])
            r2.extend(["mm", "deg"])
            r3.extend([f"β={beta}°裂纹质心x", f"β={beta}°空间扭转角"])
        ws2.append(r1); ws2.append(r2); ws2.append(r3)
        y_ref = all_metrics["SENDB_b00"]["slices"]["y_mm"]
        for yv in y_ref:
            row = [yv]
            for cname, _, _, _ in CASES:
                sl = all_metrics[cname]["slices"]
                if yv in sl["y_mm"]:
                    idx = sl["y_mm"].index(yv)
                    row.extend([sl["x_mean_mm"][idx], abs(sl["gamma_deg"][idx])])
                else:
                    row.extend([None, None])
            ws2.append(row)

        for ws in (ws1, ws2):
            for c_idx in range(1, ws.max_column + 1):
                ws.cell(1, c_idx).font = bold
                ws.cell(1, c_idx).fill = header_fill
                ws.cell(1, c_idx).alignment = Alignment(horizontal="center")

        wb.save(ORIGIN_XLSX)
        print(f"[UPDATED] Origin Excel with crack propagation sheets -> {ORIGIN_XLSX}")


if __name__ == "__main__":
    main()
