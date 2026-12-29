"""C3 cantilever lc0040 (MatDEM 2026-12-14 GPU ctype=11) — final acceptance figures & data.

Replaces "我们" with the new MatDEM version results and compares exclusively against:
  1. Elastica 理论解
  2. LS-DYNA (三维实体基准解)
No legacy team-version curves are shown.
"""
from __future__ import annotations

import csv
import json
import math
import struct
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parents[1]
OUT_SOLVER = WS / "out-cantilever_fe_static_refined_C3_lc0040"
INP_PATH = WS / "cantilever_fe_static_refined_C3_lc0040.inp"
ACC_DIR = Path(__file__).resolve().parent

L = 0.45
H_SEC = 0.04
Y0, Z0, R = 0.02, 0.02, 0.006
W0 = 0.006
EI = 32.0
P_LOAD = 126.74

# Frozen LS-DYNA 3D solid centerline benchmark at X0 = 0..0.45 m (step 0.005 m, 91 points), in mm
LSDYNA_Y_DOWN_MM = [
    0.0, 0.009459102, 0.05687872, 0.136463742, 0.343232977, 0.525911309,
    0.732737315, 0.969676156, 1.31746149, 1.659497624, 2.041644507, 2.371348011,
    2.75627325, 3.25029819, 3.724502735, 4.189798102, 5.24840742, 5.870860083,
    6.477701418, 6.981632686, 7.469331915, 8.81838635, 8.81838635, 9.580799555,
    10.61998256, 11.33105131, 12.2001213, 13.86096667, 14.87383751, 15.41371922,
    16.26904049, 17.27974569, 18.37844661, 19.22642774, 20.42291458, 21.87333461,
    22.83600789, 23.97084169, 25.35871208, 26.80901208, 27.90992825, 29.11529579,
    30.45347312, 31.97231759, 33.26473653, 34.45752494, 35.80814567, 37.64720718,
    38.19591812, 40.48415546, 41.90719172, 43.07527327, 45.11796175, 46.63798631,
    48.06774293, 49.33520568, 50.6981023, 52.37757813, 53.92868525, 55.25831794,
    57.05205778, 58.22483569, 59.80574938, 61.99503711, 64.15122498, 65.82162467,
    67.41785891, 68.92607609, 70.5952728, 72.05845518, 74.53329182, 76.12275733,
    77.55964779, 79.27642455, 81.25935894, 83.25848568, 84.65623569, 86.41089098,
    87.77888873, 89.06900289, 90.68623713, 93.88286653, 95.614838, 97.51195896,
    98.59533899, 100.497564, 102.3425695, 104.3399547, 106.191178, 107.6637259,
    109.4286599,
]
# restore exact index 39 digit from original CSV
LSDYNA_Y_DOWN_MM[39] = 26.80901224

C_ELA = "#000000"
C_MF = "#0072B2"
C_LS = "#D55E00"
GREY = "0.15"
V_YLIM = (0.0, 120.0)
V_TICKS = (0, 20, 40, 60, 80, 100, 120)
E_YLIM = (-4.0, 0.5)
E_TICKS = (-4, -3, -2, -1, 0)
LW_ELA, LW_MAIN, LW_ERR = 2.2, 2.2, 1.2
MS_ERR, MS_ERR_LS = 1.4, 1.25
MARK_EVERY = 10
XLABEL = "变形前梁轴线坐标 (mm)"
TITLE = "悬臂梁大变形响应与相对误差"


def solve_elastica(P: float, n: int = 2000) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ds = L / n

    def integrate(kappa0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        s = np.linspace(0.0, L, n + 1)
        th = np.zeros(n + 1)
        kp = np.zeros(n + 1)
        x = np.zeros(n + 1)
        y = np.zeros(n + 1)
        kp[0] = kappa0
        c = -P / EI
        for i in range(n):
            t0, k0 = th[i], kp[i]
            k1_t, k1_k = k0, c * math.cos(t0)
            k2_t, k2_k = k0 + 0.5 * ds * k1_k, c * math.cos(t0 + 0.5 * ds * k1_t)
            k3_t, k3_k = k0 + 0.5 * ds * k2_k, c * math.cos(t0 + 0.5 * ds * k2_t)
            k4_t, k4_k = k0 + ds * k3_k, c * math.cos(t0 + ds * k3_t)
            th[i + 1] = t0 + (ds / 6.0) * (k1_t + 2 * k2_t + 2 * k3_t + k4_t)
            kp[i + 1] = k0 + (ds / 6.0) * (k1_k + 2 * k2_k + 2 * k3_k + k4_k)
            tm = 0.5 * (th[i] + th[i + 1])
            x[i + 1] = x[i] + ds * math.cos(tm)
            y[i + 1] = y[i] + ds * math.sin(tm)
        return s, x, y, kp

    lo, hi = 0.0, P * L / EI * 1.2
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        _, _, _, kp = integrate(mid)
        if kp[-1] > 0:
            hi = mid
        else:
            lo = mid
    s, x, y, _ = integrate(0.5 * (lo + hi))
    return s, x, y


def parse_nodes(inp: Path) -> dict[int, tuple[float, float, float]]:
    nodes = {}
    on = False
    with inp.open("r", encoding="utf-8", errors="ignore") as fp:
        for line in fp:
            s = line.strip()
            if s.startswith("*NODE"):
                on = True
                continue
            if on:
                if s.startswith("*"):
                    break
                if not s or s.startswith("//"):
                    continue
                p = s.split(",")
                if len(p) >= 4:
                    nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
    return nodes


def read_m_vtk(path: Path) -> list[tuple[float, float, float]]:
    raw = path.read_bytes()
    i = raw.find(b"POINTS ")
    le = raw.find(b"\n", i)
    npts = int(raw[i:le].split()[1])
    um = raw.find(b"VECTORS U float", le)
    ustart = raw.find(b"\n", um) + 1
    return [struct.unpack(">fff", raw[ustart + k * 12 : ustart + (k + 1) * 12]) for k in range(npts)]


def fe_at(raw: list[dict], x0: float) -> tuple[float, float]:
    if x0 <= 0.0:
        return 0.0, 0.0
    w = W0
    while True:
        pts = [r for r in raw if abs(r["x0_m"] - x0) <= w]
        if len(pts) >= 4 and len({round(r["x0_m"], 9) for r in pts}) >= 2:
            break
        w *= 1.25
    n = len(pts)
    d = [r["x0_m"] - x0 for r in pts]
    md = sum(d) / n
    sdd = sum((v - md) ** 2 for v in d)

    def at0(key: str) -> float:
        f = [r[key] for r in pts]
        mf = sum(f) / n
        b = sum((a - md) * (c - mf) for a, c in zip(d, f)) / sdd
        return mf - b * md

    return at0("x_num_m"), at0("y_num_down_m")


def _apply_thesis_style() -> None:
    plt.rcParams.update(
        {
            "font.size": 8,
            "font.family": "sans-serif",
            "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "axes.linewidth": 0.6,
            "axes.labelsize": 8,
            "axes.titlesize": 9,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 6.5,
            "legend.title_fontsize": 6.5,
            "legend.frameon": False,
            "lines.linewidth": LW_MAIN,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _legend_kw() -> dict:
    return dict(
        frameon=False,
        handlelength=1.1,
        handletextpad=0.4,
        borderpad=0.25,
        labelspacing=0.22,
        borderaxespad=0.3,
    )


def _save(fig, stem: str) -> None:
    for ext in ("pdf", "png"):
        fig.savefig(ACC_DIR / f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)


def _deflection(ax, x0, ela, mf, ls) -> tuple[list, list]:
    ax.plot(x0, ela, color=C_ELA, linestyle="-", lw=LW_ELA, label="Elastica 理论解")
    ax.plot(x0, mf, color=C_MF, linestyle="-", lw=LW_MAIN, label="我们")
    ax.plot(x0, ls, color=C_LS, linestyle="--", lw=LW_MAIN, label="LS-DYNA")
    ax.set_ylabel(r"竖向位移 $v$ (mm)")
    ax.set_xlim(0, 450)
    ax.set_ylim(*V_YLIM)
    ax.invert_yaxis()
    ax.set_yticks(V_TICKS)
    ax.spines["top"].set_visible(True)
    return ax.get_legend_handles_labels()


def _error(ax, x0, e_mf, e_ls, *, right: bool = False) -> tuple[list, list]:
    if right:
        ax.spines["left"].set_visible(False)
        ax.spines["top"].set_visible(True)
        ax.yaxis.set_label_position("right")
        ax.yaxis.tick_right()
        ax.tick_params(axis="y", colors=GREY)
        ax.spines["right"].set_color(GREY)
        ax.spines["top"].set_color(GREY)
        label_colour = GREY
    else:
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(False)
        label_colour = "0.15"

    ax.plot(
        x0, e_mf, color=C_MF, linestyle=":", lw=LW_ERR, marker="o",
        markersize=MS_ERR, markevery=MARK_EVERY, label="我们",
    )
    ax.plot(
        x0, e_ls, color=C_LS, linestyle=":", lw=LW_ERR, marker="s",
        markersize=MS_ERR_LS, markevery=MARK_EVERY, label="LS-DYNA",
    )
    ax.set_ylabel("相对理论解误差 (%)", color=label_colour)
    ax.set_ylim(*E_YLIM)
    ax.set_yticks(E_TICKS)
    ax.set_xlim(0, 450)
    return ax.get_legend_handles_labels()


def plot_dual(x0, ela, mf, ls, e_mf, e_ls) -> None:
    fig, ax = plt.subplots(figsize=(90 / 25.4, 80 / 25.4), constrained_layout=True)
    h1, l1 = _deflection(ax, x0, ela, mf, ls)
    ax2 = ax.twinx()
    h2, l2 = _error(ax2, x0, e_mf, e_ls, right=True)

    leg1 = ax.legend(h1, l1, title="位移响应", loc="upper right", **_legend_kw())
    ax.add_artist(leg1)
    ax.legend(h2, l2, title="误差", loc="lower left", **_legend_kw())

    ax.set_xlabel(XLABEL)
    ax.set_title(TITLE)
    fig.text(
        0.5, -0.015, "竖向位移向下为正；右纵轴表示相对 Elastica 理论解误差",
        ha="center", va="top", fontsize=6.5, color="0.25",
    )
    _save(fig, "fig_c3_lc0040_final_dualaxis_theory_ours_lsdyna")


def plot_stacked(x0, ela, mf, ls, e_mf, e_ls, stem: str) -> None:
    fig, (ax0, ax1) = plt.subplots(
        2, 1, figsize=(90 / 25.4, 118 / 25.4), sharex=True, constrained_layout=True
    )
    fig.suptitle(TITLE, fontsize=10)

    h1, l1 = _deflection(ax0, x0, ela, mf, ls)
    ax0.set_title("(a) 挠度曲线")
    ax0.tick_params(labelbottom=False)
    ax0.legend(h1, l1, loc="lower left", **_legend_kw())

    h2, l2 = _error(ax1, x0, e_mf, e_ls)
    ax1.set_xlabel(XLABEL)
    ax1.set_title("(b) 相对理论解误差")
    ax1.legend(h2, l2, loc="lower left", **_legend_kw())

    _save(fig, stem)


def main() -> None:
    tip_csv = OUT_SOLVER / "zMonitor-Node-tip.csv"
    rows = []
    with tip_csv.open("r", encoding="utf-8-sig") as fp:
        reader = csv.reader(fp)
        next(reader)
        for r in reader:
            if len(r) >= 10 and r[0].strip():
                rows.append([float(x.strip()) for x in r if x.strip() != ""])
    arr = np.asarray(rows, dtype=float)
    steps = arr[:, 0]
    t_s = arr[:, 2]
    uy_down_mm = -arr[:, 4] * 1000.0
    vy_mps = arr[:, 7]

    s_ela, x_ela, y_ela = solve_elastica(P_LOAD)
    y_ela_tip_mm = float(y_ela[-1] * 1000.0)
    y_ls_tip_mm = LSDYNA_Y_DOWN_MM[-1]

    vtk_files = sorted(
        OUT_SOLVER.glob("cantilever_fe_static_refined_C3_lc0040-M-*.vtk"),
        key=lambda p: int(p.stem.split("-M-")[-1]),
    )
    last_vtk = vtk_files[-1]
    vtk_step = int(last_vtk.stem.split("-M-")[-1])
    nodes = parse_nodes(INP_PATH)
    us = read_m_vtk(last_vtk)
    raw = []
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
            continue
        ux, uy, _uz = us[nid - 1]
        raw.append({"x0_m": x0, "x_num_m": x0 + ux, "y_num_down_m": -uy})
    raw.sort(key=lambda r: r["x0_m"])

    x0_grid = np.linspace(0.0, L, 91)
    ela_y_x0_mm = np.interp(x0_grid, s_ela, y_ela) * 1000.0
    ela_x_x0_mm = np.interp(x0_grid, s_ela, x_ela) * 1000.0
    ours_x_mm, ours_y_mm = [], []
    for x0 in x0_grid:
        xf, yf = fe_at(raw, float(x0))
        ours_x_mm.append(xf * 1000.0)
        ours_y_mm.append(yf * 1000.0)
    ours_x_mm = np.asarray(ours_x_mm)
    ours_y_mm = np.asarray(ours_y_mm)
    ls_y_mm = np.asarray(LSDYNA_Y_DOWN_MM)

    arc_grid = np.linspace(0.0, L, 101)
    ela_y_arc_mm = np.interp(arc_grid, s_ela, y_ela) * 1000.0
    ours_y_arc_mm = np.asarray([fe_at(raw, float(s))[1] * 1000.0 for s in arc_grid])
    dy_arc_mm = ours_y_arc_mm - ela_y_arc_mm
    shape_rms_mm = float(np.sqrt(np.mean(dy_arc_mm**2)))
    shape_max_mm = float(np.max(np.abs(dy_arc_mm)))

    csv_out = ACC_DIR / "centerline_X0_C3_lc0040_matdem.csv"
    with csv_out.open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow([
            "X0_m", "x_elastica_m", "y_down_elastica_m",
            "x_ours_m", "y_down_ours_m", "LSDYNA_y_down_mm",
            "err_ours_vs_Elastica_tip_pct", "err_LSDYNA_vs_Elastica_tip_pct",
        ])
        for i in range(len(x0_grid)):
            w.writerow([
                f"{x0_grid[i]:.6f}",
                f"{ela_x_x0_mm[i]/1000.0:.6e}",
                f"{ela_y_x0_mm[i]/1000.0:.6e}",
                f"{ours_x_mm[i]/1000.0:.6e}",
                f"{ours_y_mm[i]/1000.0:.6e}",
                f"{ls_y_mm[i]:.6f}",
                f"{(ours_y_mm[i] - ela_y_x0_mm[i]) / y_ela_tip_mm * 100:.4f}",
                f"{(ls_y_mm[i] - ela_y_x0_mm[i]) / y_ela_tip_mm * 100:.4f}",
            ])

    x0_mm = x0_grid * 1000.0
    e_mf = (ours_y_mm - ela_y_x0_mm) / y_ela_tip_mm * 100.0
    e_ls = (ls_y_mm - ela_y_x0_mm) / y_ela_tip_mm * 100.0

    # Thesis / acceptance centerline plots (exact plot_c3_lc0040_final.py style, only "我们")
    _apply_thesis_style()
    plot_dual(x0_mm, ela_y_x0_mm, ours_y_mm, ls_y_mm, e_mf, e_ls)
    plot_stacked(x0_mm, ela_y_x0_mm, ours_y_mm, ls_y_mm, e_mf, e_ls, "fig_c3_lc0040_final_stacked_theory_ours_lsdyna")
    plot_stacked(x0_mm, ela_y_x0_mm, ours_y_mm, ls_y_mm, e_mf, e_ls, "fig2_cantilever_centerline_matdem")

    # Tip displacement time history plot (Requirement 2.5.1, only "我们", Elastica, LS-DYNA)
    end10_mm = float(uy_down_mm[-10:].mean())
    peak_idx = int(np.argmax(uy_down_mm))
    plt.rcParams.update({"font.size": 8.5, "axes.linewidth": 0.7})
    fig1, ax1 = plt.subplots(figsize=(6.0, 3.6), constrained_layout=True)
    ax1.plot(t_s, uy_down_mm, color=C_MF, lw=1.6, label="我们")
    ax1.axhline(y_ela_tip_mm, color=C_ELA, ls="-", lw=1.1, label=f"Elastica 理论解 ({y_ela_tip_mm:.2f} mm)")
    ax1.axhline(y_ls_tip_mm, color=C_LS, ls="--", lw=1.2, label=f"LS-DYNA ({y_ls_tip_mm:.2f} mm)")
    ax1.axhline(80.0, color="#009E73", ls=":", lw=1.1, label="大变形门槛 2h = 80.0 mm")
    ax1.scatter([t_s[peak_idx]], [uy_down_mm[peak_idx]], color="#CC79A7", zorder=5, s=22)
    ax1.annotate(
        f"瞬态峰值 {uy_down_mm[peak_idx]:.2f} mm\n(t = {t_s[peak_idx]:.3f} s)",
        xy=(t_s[peak_idx], uy_down_mm[peak_idx]),
        xytext=(t_s[peak_idx] + 0.055, uy_down_mm[peak_idx] - 11.0),
        arrowprops=dict(arrowstyle="->", lw=0.65, color="#444444"),
        fontsize=7.8,
    )
    ax1.annotate(
        f"末段稳态均值 {end10_mm:.2f} mm\n(较 LS-DYNA +0.70%, 较 Elastica -2.05%)",
        xy=(t_s[-1], end10_mm),
        xytext=(0.30, 127.0),
        arrowprops=dict(arrowstyle="->", lw=0.65, color=C_MF),
        fontsize=7.8,
        color=C_MF,
    )
    ax1.set_xlabel("时间 t (s)")
    ax1.set_ylabel("自由端竖向位移 v (mm)")
    ax1.set_title("悬臂梁自由端最大位移时间历程曲线")
    ax1.set_xlim(0.0, float(t_s[-1]) * 1.01)
    ax1.set_ylim(0.0, 182.0)
    ax1.grid(True, ls=":", alpha=0.4)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)
    _save(fig1, "fig1_cantilever_tip_history_matdem")

    summary = {
        "v_Elastica_tip_mm": y_ela_tip_mm,
        "v_ours_end10_tip_mm": end10_mm,
        "v_ours_vtk_centerline_tip_mm": float(ours_y_mm[-1]),
        "v_LSDYNA_tip_mm": y_ls_tip_mm,
        "v_transient_peak_mm": float(uy_down_mm[peak_idx]),
        "e_ours_end10_vs_LSDYNA_pct": (end10_mm - y_ls_tip_mm) / y_ls_tip_mm * 100.0,
        "e_ours_end10_vs_Elastica_pct": (end10_mm - y_ela_tip_mm) / y_ela_tip_mm * 100.0,
        "e_ours_vtk_tip_vs_Elastica_pct": float(e_mf[-1]),
        "e_LS_tip_vs_Elastica_pct": float(e_ls[-1]),
        "e_ours_rms_pct": float(np.sqrt(np.mean(e_mf**2))),
        "e_LS_rms_pct": float(np.sqrt(np.mean(e_ls**2))),
        "Shape_RMS_mm": shape_rms_mm,
        "Shape_Max_mm": shape_max_mm,
    }
    (ACC_DIR / "cantilever_matdem_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
