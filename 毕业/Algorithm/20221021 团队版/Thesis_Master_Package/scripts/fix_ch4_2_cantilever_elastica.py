# -*- coding: utf-8 -*-
"""
Fix Ch4.2 Cantilever Origin_Ch4_2_Cantilever.xlsx column bug & regenerate publication-grade
Small-Deformation Euler-Bernoulli vs. Large-Deformation Elastica vs. Pure FEM vs. FEM-DEM Symbiotic figure.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
SRC = BASE / "lsdyna_悬臂梁复现"
ORIGIN_XLSX = BASE / "Thesis_Origin_Data" / "Origin_Ch4_2_Cantilever.xlsx"
ORIGIN_CSV_DIR = BASE / "Thesis_Origin_Data" / "csv"
HTML_FIG = BASE / "Thesis_Master_Package" / "reports_html" / "assets" / "curve_Cantilever_summary.png"
ARCH_FIG = BASE / "Thesis_Figures_Archive" / "01_Ch4_2_Cantilever" / "curve_cantilever_elastica_vs_eb.png"

L_M = 0.450
EI = 32.0  # N*m^2 (E=150 MPa, I=2.1333e-7 m^4)
LOADS_N = {"C1": 23.765, "C2": 72.802, "C3": 126.736}


def read_csv_cols(path: Path):
    with path.open("r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows], dtype=np.float64) for k in rows[0].keys()}


def eb_small_deflection_mm(x_m, P_N):
    return (P_N * x_m**2 * (3.0 * L_M - x_m) / (6.0 * EI)) * 1e3


def main():
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    header_fill = PatternFill("solid", fgColor="DCE6F1")
    bold = Font(bold=True, name="Microsoft YaHei", size=10)

    data_all = {}
    print("=== Ch4.2 Cantilever Quantitative Verification (EB Small-Def vs Elastica Large-Def vs PureFEM vs Symbiotic) ===")
    for cname in ("C1", "C2", "C3"):
        P = LOADS_N[cname]
        el = read_csv_cols(SRC / "PureFEM" / f"elastica_{cname}.csv")
        pf = read_csv_cols(SRC / "PureFEM" / f"centerline_X0_{cname}_refined.csv")
        sy = read_csv_cols(SRC / f"centerline_X0_{cname}.csv")

        x_eb = np.linspace(0.0, L_M, 91)
        w_eb = eb_small_deflection_mm(x_eb, P)

        x_el, w_el = el["x_m"] * 1e3, el["y_down_m"] * 1e3
        x_pf, w_pf = pf["x_fe_refined_m"] * 1e3, pf["y_down_fe_refined_m"] * 1e3
        x_sy, w_sy = sy["x_partitioned_m"] * 1e3, sy["y_down_partitioned_m"] * 1e3

        data_all[cname] = {
            "P": P,
            "x_eb": x_eb * 1e3, "w_eb": w_eb,
            "x_el": x_el, "w_el": w_el,
            "x_pf": x_pf, "w_pf": w_pf,
            "x_sy": x_sy, "w_sy": w_sy,
        }

        print(
            f"{cname} (P={P:7.3f} N): "
            f"EB_tip={w_eb[-1]:7.3f} mm (dx=0.00) | "
            f"Elastica_tip={w_el[-1]:7.3f} mm (x={x_el[-1]:6.2f}) | "
            f"PureFEM_tip={w_pf[-1]:7.3f} mm (x={x_pf[-1]:6.2f}, vs El={(w_pf[-1]-w_el[-1])/w_el[-1]*100:+.2f}%) | "
            f"Sym_tip={w_sy[-1]:7.3f} mm (x={x_sy[-1]:6.2f}, vs El={(w_sy[-1]-w_el[-1])/w_el[-1]*100:+.2f}%, vs PF={(w_sy[-1]-w_pf[-1])/w_pf[-1]*100:+.2f}%)"
        )

        # Write Origin 3-row header sheet
        ws = wb.create_sheet(title=f"Cantilever_{cname}")
        row1 = [
            "EB SmallDef X0", "EB SmallDef w",
            "Elastica X_def", "Elastica w",
            "PureFEM X_def", "PureFEM w",
            "Symbiotic X_def", "Symbiotic w",
        ]
        row2 = ["mm"] * 8
        row3 = [
            f"{cname} 小变形EB", f"{cname} 小变形EB挠度",
            f"{cname} 大变形Elastica", f"{cname} Elastica挠度",
            f"{cname} 纯FEM", f"{cname} 纯FEM挠度",
            f"{cname} FEM-DEM共生", f"{cname} 共生挠度",
        ]
        ws.append(row1); ws.append(row2); ws.append(row3)
        for r_idx in (1, 2, 3):
            for c_idx in range(1, 9):
                cell = ws.cell(row=r_idx, column=c_idx)
                cell.alignment = Alignment(horizontal="center")
                if r_idx == 1:
                    cell.font = bold
                    cell.fill = header_fill

        n_max = max(len(x_eb), len(x_el), len(x_pf), len(x_sy))
        csv_rows = [row1, row2, row3]
        for i in range(n_max):
            r = [
                float(x_eb[i] * 1e3) if i < len(x_eb) else None,
                float(w_eb[i]) if i < len(w_eb) else None,
                float(x_el[i]) if i < len(x_el) else None,
                float(w_el[i]) if i < len(w_el) else None,
                float(x_pf[i]) if i < len(x_pf) else None,
                float(w_pf[i]) if i < len(w_pf) else None,
                float(x_sy[i]) if i < len(x_sy) else None,
                float(w_sy[i]) if i < len(w_sy) else None,
            ]
            ws.append(r)
            csv_rows.append(["" if v is None else f"{v:.6f}" for v in r])

        ORIGIN_CSV_DIR.mkdir(parents=True, exist_ok=True)
        with (ORIGIN_CSV_DIR / f"Cantilever_{cname}.csv").open("w", newline="", encoding="utf-8-sig") as f:
            csv.writer(f).writerows(csv_rows)

    wb.save(ORIGIN_XLSX)
    print(f"[SAVED] Fixed Origin Excel -> {ORIGIN_XLSX}")

    # --- Plot 2-Panel Publication-Grade Figure ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=300, gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.patch.set_facecolor("white")

    colors = {"C1": "#1f77b4", "C2": "#e67e22", "C3": "#c0392b"}

    # Panel (a): Deformed centerline profiles (x_def vs w_down)
    ax1.axvspan(150, 300, color="#fef5e7", alpha=0.85, zorder=0, label="中段 DEM 颗粒区 [150, 300] mm")
    ax1.axvline(150, color="#b7950b", ls=":", lw=1.1, zorder=1)
    ax1.axvline(300, color="#b7950b", ls=":", lw=1.1, zorder=1)

    for cname in ("C1", "C2", "C3"):
        d = data_all[cname]
        c = colors[cname]
        # Small-def EB (only label once or per case)
        ax1.plot(d["x_eb"], d["w_eb"], color=c, ls=":", lw=1.2, alpha=0.55,
                 label=f"{cname} 小变形 Euler-Bernoulli" if cname == "C3" else None)
        ax1.plot(d["x_el"], d["w_el"], color=c, ls="-", lw=2.2, label=f"{cname} 大变形 Elastica 解析解")
        ax1.plot(d["x_pf"][::5], d["w_pf"][::5], "o", color=c, mfc="white", ms=4.5, mew=1.2,
                 label=f"{cname} 纯 FEM (精细)" if cname == "C3" else None)
        ax1.plot(d["x_sy"], d["w_sy"], color=c, ls="--", lw=1.8,
                 label=f"{cname} FEM–DEM 共生" if cname == "C3" else None)

    ax1.annotate("C3 小变形解高估\n(无轴向缩短, x=450)", xy=(450, data_all["C3"]["w_eb"][-1]),
                 xytext=(315, 119), fontsize=8.0, color="#7b241c",
                 arrowprops=dict(arrowstyle="->", color="#7b241c", lw=1.0),
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#e6b0aa", alpha=0.92))
    ax1.annotate("C3 大变形轴向缩短\n(Elastica / FEM / 共生高度吻合)",
                 xy=(data_all["C3"]["x_el"][-1], data_all["C3"]["w_el"][-1]),
                 xytext=(240, 96), fontsize=8.0, color="#1a5276",
                 arrowprops=dict(arrowstyle="->", color="#1a5276", lw=1.0),
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#a9cce3", alpha=0.92))

    ax1.set_xlabel("变形后沿梁轴向坐标 $x_{\\mathrm{def}}$ (mm)", fontsize=10.5, fontweight="bold")
    ax1.set_ylabel("梁轴线向下挠度 $w$ (mm)", fontsize=10.5, fontweight="bold")
    ax1.set_title("(a) 三档载荷中心线挠度曲线（含轴向缩短与跨界面连续性）", fontsize=11, fontweight="bold")
    ax1.set_xlim(-5, 465)
    ax1.set_ylim(-4, 134)
    ax1.grid(True, ls="--", alpha=0.35)
    ax1.legend(loc="upper left", fontsize=7.8, ncol=1, framealpha=0.93)

    # Panel (b): Nonlinear Load vs Tip Deflection P - w_tip
    P_dense = np.linspace(0.0, 140.0, 60)
    w_eb_dense = (P_dense * L_M**3 / (3.0 * EI)) * 1e3
    # Solve Elastica shooting numerically for smooth curve P_dense
    def elastica_tip_w(P_val):
        if P_val < 1e-9:
            return 0.0
        # Bisection on tip angle theta_L in (0, pi/2)
        lo, hi = 0.0, 1.45
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            # Integrate dtheta/ds = sqrt(2*P/EI * (sin(mid) - sin(theta))) -> L = int_0^mid dtheta / sqrt(...)
            th = np.linspace(0.0, mid, 400)
            # Use sin substitution sin(th/2)... simpler: trapezoid with midpoint avoiding singularity
            th_m = 0.5 * (th[:-1] + th[1:])
            dth = th[1:] - th[:-1]
            denom = np.sqrt(np.maximum(2.0 * P_val / EI * (np.sin(mid) - np.sin(th_m)), 1e-18))
            L_calc = np.sum(dth / denom)
            if L_calc < L_M:
                lo = mid
            else:
                hi = mid
        th_L = 0.5 * (lo + hi)
        th = np.linspace(0.0, th_L, 400)
        th_m = 0.5 * (th[:-1] + th[1:])
        dth = th[1:] - th[:-1]
        denom = np.sqrt(np.maximum(2.0 * P_val / EI * (np.sin(th_L) - np.sin(th_m)), 1e-18))
        return float(np.sum(np.sin(th_m) * dth / denom) * 1e3)

    w_el_dense = np.array([elastica_tip_w(p) for p in P_dense])
    ax2.plot(w_eb_dense, P_dense, color="#7f8c8d", ls=":", lw=1.8, label="小变形 Euler–Bernoulli 线性解")
    ax2.plot(w_el_dense, P_dense, color="#1f77b4", ls="-", lw=2.3, label="大变形 Elastica 精确解析解")

    Ps = [data_all[c]["P"] for c in ("C1", "C2", "C3")]
    w_pf_tips = [data_all[c]["w_pf"][-1] for c in ("C1", "C2", "C3")]
    w_sy_tips = [data_all[c]["w_sy"][-1] for c in ("C1", "C2", "C3")]
    ax2.scatter(w_pf_tips, Ps, s=58, facecolors="white", edgecolors="#2c3e50", linewidths=1.6, zorder=5, label="纯 FEM 实测值")
    ax2.scatter(w_sy_tips, Ps, s=52, marker="^", color="#c0392b", zorder=6, label="FEM–DEM 共生实测值")

    for cname, wp, ws_v, pv in zip(("C1", "C2", "C3"), w_pf_tips, w_sy_tips, Ps):
        we = data_all[cname]["w_el"][-1]
        err_sy = (ws_v - we) / we * 100.0
        ax2.annotate(f"{cname}: {ws_v:.1f} mm\n(相对Elastica {err_sy:+.2f}%)",
                     xy=(ws_v, pv), xytext=(ws_v - 42 if cname == "C3" else ws_v + 6, pv - 10 if cname != "C3" else pv - 14),
                     fontsize=7.8, color="#922b21", fontweight="bold",
                     arrowprops=dict(arrowstyle="->", color="#922b21", lw=0.9))

    ax2.set_xlabel("自由端向下挠度 $w_{\\mathrm{tip}}$ (mm)", fontsize=10.5, fontweight="bold")
    ax2.set_ylabel("端面等效集中载荷 $P$ (N)", fontsize=10.5, fontweight="bold")
    ax2.set_title("(b) 荷载–自由端挠度几何非线性硬化曲线", fontsize=11, fontweight="bold")
    ax2.set_xlim(-3, 138)
    ax2.set_ylim(-3, 145)
    ax2.grid(True, ls="--", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.93)

    fig.suptitle("悬臂梁三档载荷（C1 / C2 / C3）小变形线性解、大变形 Elastica 精确解与 FEM–DEM 共生对标",
                 fontsize=12.5, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    for out_p in (HTML_FIG, ARCH_FIG):
        out_p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_p, dpi=300)
        print(f"[SAVED] Figure -> {out_p}")
    plt.close(fig)


if __name__ == "__main__":
    main()
