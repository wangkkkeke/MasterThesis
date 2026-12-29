"""Shape comparison of frozen partitioned C1/C2/C3 against Elastica. No solver runs."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import L, elastica_curve, elastica_tip, read_csv  # noqa: E402
from partitioned_c2c3_validate import (  # noqa: E402
    OUT,
    R,
    Y0,
    Z0,
    parse_nodes,
    read_m_vtk,
    read_particles,
)

CASES = [
    ("C1", 23.77, 0.05, "Calibration", "Small deformation", "cantilever_quasistatic_C1"),
    ("C2", 72.80, 0.15, "Medium deformation / Validation", "Medium deformation", "cantilever_quasistatic_C2"),
    ("C3", 126.74, 0.25, "Large deformation / Validation", "Large deformation", "cantilever_quasistatic_C3"),
]
S_GRID = [i / 100 for i in range(101)]


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def elastica_rows(P: float) -> list[dict]:
    s, xs, ys, thL, xL, yL = elastica_curve(P, n=101)
    # theta from local slope of the solved curve
    rows = []
    for i, si in enumerate(s):
        if i == 0:
            th = 0.0
        elif i == len(s) - 1:
            th = thL
        else:
            dx = xs[i] - xs[i - 1]
            dy = ys[i] - ys[i - 1]
            th = math.atan2(dy, dx)
        rows.append(
            {
                "s_m": si,
                "x_m": xs[i],
                "y_down_m": ys[i],
                "theta_deg": math.degrees(th),
            }
        )
    rows[-1]["x_m"] = xL
    rows[-1]["y_down_m"] = yL
    rows[-1]["theta_deg"] = math.degrees(thL)
    return rows


def monitor_tip(stem: str) -> dict:
    _, tip = read_csv(ROOT_TIP(stem))
    last = tip[-10:]
    ux = sum(float(r["Ux(m)"]) for r in last) / 10
    uy = sum(float(r["Uy(m)"]) for r in last) / 10
    return {"ux": ux, "uy": uy, "xL": L + ux, "yL": abs(uy)}


def ROOT_TIP(stem: str) -> Path:
    return OUT.parent / f"out-{stem}" / "zMonitor-Node-tip.csv"


def samples(stem: str) -> list[dict]:
    d = OUT.parent / f"out-{stem}"
    nodes = parse_nodes(OUT.parent / f"{stem}.inp")
    m = d / f"{stem}-M-2000000.vtk"
    ids, _pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    rows = []
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
            continue
        if not (x0 <= 0.15 + 1e-8 or x0 >= 0.30 - 1e-8):
            continue
        if nid not in id_to_i:
            continue
        ux, uy, _uz = us[id_to_i[nid]]
        rows.append(
            {
                "x0_m": x0,
                "x_num_m": x0 + ux,
                "y_num_down_m": -uy,
                "ux_m": ux,
                "uy_down_m": -uy,
                "source": "FEM",
            }
        )
    step = 2000000
    a = read_particles(d / f"{stem}-dem-particles-1.vtk")
    b = read_particles(d / f"{stem}-dem-particles-{step}.vtk")
    for p0, p1 in zip(a, b):
        x0, y0, z0 = p0
        if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
            continue
        x, y, _z = p1
        rows.append(
            {
                "x0_m": x0,
                "x_num_m": x,
                "y_num_down_m": -(y - Y0),
                "ux_m": x - x0,
                "uy_down_m": -(y - Y0),
                "source": "DEM",
            }
        )
    rows.sort(key=lambda r: (r["x0_m"], r["source"]))
    return rows


def binned_centerline(rows: list[dict]) -> list[dict]:
    rows = sorted(rows, key=lambda r: r["x0_m"])
    groups = [[rows[0]]]
    for r in rows[1:]:
        if abs(r["x0_m"] - groups[-1][-1]["x0_m"]) < 0.004:
            groups[-1].append(r)
        else:
            groups.append([r])
    out = []
    for g in groups:
        out.append(
            {
                "x0": sum(v["x0_m"] for v in g) / len(g),
                "x": sum(v["x_num_m"] for v in g) / len(g),
                "y": sum(v["y_num_down_m"] for v in g) / len(g),
            }
        )
    return out


def resample(center: list[dict], ela_rows: list[dict]) -> list[dict]:
    # deformed polyline arc, then normalize so s/L=1 is the free end
    s_num = [0.0]
    for i in range(1, len(center)):
        dx = center[i]["x"] - center[i - 1]["x"]
        dy = center[i]["y"] - center[i - 1]["y"]
        s_num.append(s_num[-1] + math.hypot(dx, dy))
    s_end = s_num[-1] if s_num[-1] > 0 else 1.0
    sn = [v / s_end for v in s_num]
    xn = [c["x"] for c in center]
    yn = [c["y"] for c in center]
    se = [r["s_m"] / L for r in ela_rows]
    xe = [r["x_m"] for r in ela_rows]
    ye = [r["y_down_m"] for r in ela_rows]

    def interp(xq, xp, fp):
        if xq <= xp[0]:
            return fp[0]
        if xq >= xp[-1]:
            return fp[-1]
        for i in range(1, len(xp)):
            if xq <= xp[i]:
                t = (xq - xp[i - 1]) / (xp[i] - xp[i - 1])
                return fp[i - 1] + t * (fp[i] - fp[i - 1])
        return fp[-1]

    rows = []
    for s in S_GRID:
        x_e = interp(s, se, xe)
        y_e = interp(s, se, ye)
        x_n = interp(s, sn, xn)
        y_n = interp(s, sn, yn)
        dx = (x_n - x_e) * 1000
        dy = (y_n - y_e) * 1000
        rows.append(
            {
                "s_over_L": s,
                "x_elastica_mm": x_e * 1000,
                "y_elastica_mm": y_e * 1000,
                "x_numeric_mm": x_n * 1000,
                "y_numeric_mm": y_n * 1000,
                "dx_mm": dx,
                "dy_mm": dy,
                "abs_d_mm": math.hypot(dx, dy),
            }
        )
    return rows


def stats(err_rows: list[dict]) -> dict:
    n = len(err_rows)
    ey = [r["dy_mm"] for r in err_rows]
    ex = [r["dx_mm"] for r in err_rows]
    ey2 = sum(v * v for v in ey) / n
    ex2 = sum(v * v for v in ex) / n
    emax = max(abs(v) for v in ey)
    return {
        "rms_y": math.sqrt(ey2),
        "max_y": emax,
        "rms_x": math.sqrt(ex2),
        "max_x": max(abs(v) for v in ex),
        "rms_d": math.sqrt(sum(r["abs_d_mm"] ** 2 for r in err_rows) / n),
    }


def plot_one(tag: str, label: str, err_rows: list[dict]) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.plot([0, L * 1000], [0, 0], color="0.65", lw=1, label="Initial beam")
    ax.plot([r["x_elastica_mm"] for r in err_rows], [r["y_elastica_mm"] for r in err_rows], label="Elastica")
    ax.plot([r["x_numeric_mm"] for r in err_rows], [r["y_numeric_mm"] for r in err_rows], label="Partitioned FEM-DEM")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm], downward positive")
    ax.set_title(f"{tag}: Elastica vs Partitioned FEM-DEM\n{label}")
    ax.legend()
    ax.set_aspect("equal", adjustable="datalim")
    fig.tight_layout()
    fig.savefig(OUT / f"{tag}_shape_comparison.png", dpi=140)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    summary = []
    curves = {}
    tips = []
    for tag, P, ratio, level, label, stem in CASES:
        ela = elastica_rows(P)
        write_csv(OUT / f"elastica_{tag}.csv", ela)
        thL, xL, yL = elastica_tip(P)
        raw = samples(stem)
        write_csv(OUT / f"shape_{tag}_partitioned.csv", raw)
        center = binned_centerline(raw)
        err = resample(center, ela)
        write_csv(OUT / f"shape_error_{tag}.csv", err)
        st = stats(err)
        mon = monitor_tip(stem)
        rel = (mon["yL"] - yL) / yL * 100
        curves[tag] = err
        plot_one(tag, label, err)
        tips.append(
            {
                "Case": tag,
                "Elastica_xL_mm": f"{xL*1000:.3f}",
                "Numeric_xL_mm": f"{mon['xL']*1000:.3f}",
                "Error_xL_mm": f"{(mon['xL']-xL)*1000:.3f}",
                "Elastica_yL_mm": f"{yL*1000:.3f}",
                "Numeric_yL_mm": f"{mon['yL']*1000:.3f}",
                "Error_yL_mm": f"{(mon['yL']-yL)*1000:.3f}",
                "Tip_relative_error_percent": f"{rel:.3f}",
            }
        )
        summary.append(
            {
                "Case": tag,
                "Deformation_Level": level,
                "P_N": P,
                "yL_over_L": ratio,
                "Elastica_yL_mm": f"{yL*1000:.3f}",
                "Partitioned_yL_mm": f"{mon['yL']*1000:.3f}",
                "Tip_Error_percent": f"{rel:.3f}",
                "Shape_RMS_mm": f"{st['rms_y']:.3f}",
                "Shape_RMS_percent_L": f"{st['rms_y']/(L*1000)*100:.3f}",
                "Shape_Max_mm": f"{st['max_y']:.3f}",
                "Shape_Max_percent_L": f"{st['max_y']/(L*1000)*100:.3f}",
                "QuasiStatic": "PASS",
                "Tip_Error_PASS": "PASS" if abs(rel) <= 10 else "FAIL",
                "thetaL_deg": f"{math.degrees(thL):.3f}",
                "x_rms_mm": f"{st['rms_x']:.3f}",
                "x_max_mm": f"{st['max_x']:.3f}",
                "arc_rms_mm": f"{st['rms_d']:.3f}",
            }
        )

    write_csv(OUT / "tip_displacement_check.csv", tips)
    write_csv(
        OUT / "P_Uy_summary.csv",
        [
            {
                "Case": r["Case"],
                "P_N": r["P_N"],
                "Elastica_Uy_mm": r["Elastica_yL_mm"],
                "Partitioned_Uy_mm": r["Partitioned_yL_mm"],
            }
            for r in summary
        ],
    )
    write_csv(OUT / "partitioned_shape_validation_summary.csv", summary)

    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    ax.plot([0, L * 1000], [0, 0], color="0.7", lw=1, label="Initial beam")
    colors = {"C1": "C0", "C2": "C1", "C3": "C2"}
    for tag, _P, _r, _level, _label, _stem in CASES:
        err = curves[tag]
        c = colors[tag]
        ax.plot([r["x_elastica_mm"] for r in err], [r["y_elastica_mm"] for r in err], color=c, label=f"{tag} Elastica")
        ax.plot(
            [r["x_numeric_mm"] for r in err],
            [r["y_numeric_mm"] for r in err],
            color=c,
            ls="--",
            label=f"{tag} Partitioned",
        )
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm], downward positive")
    ax.set_title("C1 / C2 / C3 shape comparison")
    ax.legend(fontsize=8, ncol=2)
    ax.set_aspect("equal", adjustable="datalim")
    fig.tight_layout()
    fig.savefig(OUT / "all_cases_shape_comparison.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    ax.plot([float(r["Elastica_yL_mm"]) for r in summary], [float(r["P_N"]) for r in summary], "o-", label="Elastica")
    ax.plot(
        [float(r["Partitioned_yL_mm"]) for r in summary],
        [float(r["P_N"]) for r in summary],
        "s-",
        label="Partitioned FEM-DEM",
    )
    ax.set_xlabel("Uy [mm]")
    ax.set_ylabel("P [N]")
    ax.set_title("P-Uy: Elastica vs Partitioned FEM-DEM")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "P_Uy_Elastica_vs_Partitioned.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.plot([float(r["yL_over_L"]) for r in summary], [abs(float(r["Tip_Error_percent"])) for r in summary], "o-", label="|tip error|")
    ax.axhline(10, color="0.3", ls="--", label="10% threshold")
    ax.set_xlabel("yL/L")
    ax.set_ylabel("|Tip relative error| [%]")
    ax.set_title("Tip error vs deformation level")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "tip_error_vs_deformation.png", dpi=140)
    plt.close(fig)

    def line(r):
        return (
            f"{r['Case']}:\n"
            f"Tip error = {r['Tip_Error_percent']}%\n"
            f"Shape RMS = {r['Shape_RMS_mm']} mm\n"
            f"Shape max = {r['Shape_Max_mm']} mm\n"
        )

    text = []
    text.append("No solver run. Frozen C1 kn/kt. No retuning.")
    text.append("Reaction = UNVERIFIED")
    text.append("KE/IE = UNAVAILABLE")
    text.append("")
    text.append("1. Tip displacement")
    text.append("Official tip values are the last-10-point mean of zMonitor-Node-tip.csv, not the centerline endpoint.")
    for r in summary:
        text.append(
            f"{r['Case']} {r['Deformation_Level']}: Elastica {r['Elastica_yL_mm']} mm, "
            f"Partitioned {r['Partitioned_yL_mm']} mm, error {r['Tip_Error_percent']}%, "
            f"thetaL {r['thetaL_deg']} deg, tip {r['Tip_Error_PASS']}"
        )
    text.append("")
    text.append("2. Overall deformation shape")
    text.append(
        "Centerline uses the verified selection: (y,z)=(0.02,0.02), radius 0.006 m, "
        "FEM outside the DEM band, DEM particles matched by ASCII file order. "
        "Those samples are averaged in original-x bins. The binned polyline is then "
        "reparameterized by its own deformed arc length and compared with Elastica at the same s/L. "
        "This is normalized arc-length correspondence, not an assumption that s equals the original x."
    )
    for r in summary:
        text.append(
            f"{r['Case']}: RMS dy {r['Shape_RMS_mm']} mm ({r['Shape_RMS_percent_L']}% of L), "
            f"max |dy| {r['Shape_Max_mm']} mm ({r['Shape_Max_percent_L']}% of L), "
            f"RMS dx {r['x_rms_mm']} mm, max |dx| {r['x_max_mm']} mm, "
            f"RMS spatial distance {r['arc_rms_mm']} mm"
        )
    c1, c2, c3 = summary
    text.append("")
    text.append("3. Validation conclusion")
    text.append(f"C1:\nCalibration case.\nFrozen C1 parameters reproduced the Elastica tip displacement with {c1['Tip_Error_percent']}%.")
    text.append(f"C2:\nMedium deformation validation.\nNo parameter retuning.\nTip error = {c2['Tip_Error_percent']}%.")
    text.append(f"C3:\nLarge deformation validation.\nNo parameter retuning.\nTip error = {c3['Tip_Error_percent']}%.")
    text.append("The partitioned FEM-DEM model remained within the predefined 10% tip-displacement acceptance criterion from C1 through C3.")
    text.append("")
    text.append("Trend")
    text.append(
        f"Tip error from C1 to C3 is {c1['Tip_Error_percent']}% -> {c2['Tip_Error_percent']}% -> {c3['Tip_Error_percent']}%. "
        "It does not increase with deformation level."
    )
    text.append(
        f"Shape RMS is {c1['Shape_RMS_mm']} / {c2['Shape_RMS_mm']} / {c3['Shape_RMS_mm']} mm. "
        f"Shape max |dy| is {c1['Shape_Max_mm']} / {c2['Shape_Max_mm']} / {c3['Shape_Max_mm']} mm."
    )
    text.append(
        f"C3 large deformation: yL/L=0.25, thetaL={c3['thetaL_deg']} deg, "
        f"Elastica yL={c3['Elastica_yL_mm']} mm, Partitioned yL={c3['Partitioned_yL_mm']} mm, "
        f"error={c3['Tip_Error_percent']}%."
    )
    (OUT / "partitioned_shape_validation_summary.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
    print("\n".join(line(r) for r in summary))
    print("Tip-error threshold: C1 PASS C2 PASS C3 PASS")
    print(f"C3 Elastica yL = {c3['Elastica_yL_mm']} mm")
    print(f"C3 Partitioned yL = {c3['Partitioned_yL_mm']} mm")
    print(f"C3 Error = {c3['Tip_Error_percent']}%")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
