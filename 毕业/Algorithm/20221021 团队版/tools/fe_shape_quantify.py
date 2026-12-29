"""Pure-FE C1/C2/C3 centerline vs Elastica. No solver runs."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import L, elastica_curve, elastica_tip, read_csv  # noqa: E402
from partitioned_c2c3_validate import R, Y0, Z0, parse_nodes, read_m_vtk  # noqa: E402
from partitioned_shape_quantify import (  # noqa: E402
    S_GRID,
    binned_centerline,
    elastica_rows,
    resample,
    stats,
    write_csv,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-cantilever_fe_validation"
LS = ROOT / "lsdyna_悬臂梁复现"

CASES = [
    ("C1", 23.77, 0.05, "cantilever_fe_quasistatic_C1"),
    ("C2", 72.80, 0.15, "cantilever_fe_quasistatic_C2"),
    ("C3", 126.74, 0.25, "cantilever_fe_quasistatic_C3"),
]


def latest_m_vtk(stem: str) -> Path:
    d = ROOT / f"out-{stem}"
    cands = list(d.glob(f"{stem}-M-*.vtk"))
    if not cands:
        raise FileNotFoundError(d)
    return max(cands, key=lambda p: int(p.stem.split("-M-")[-1]))


def monitor_tip(stem: str) -> dict:
    path = ROOT / f"out-{stem}" / "zMonitor-Node-tip.csv"
    _, tip = read_csv(path)
    last = tip[-10:]
    ux = sum(float(r["Ux(m)"]) for r in last) / 10
    uy = sum(float(r["Uy(m)"]) for r in last) / 10
    return {"ux": ux, "uy": uy, "xL": L + ux, "yL": abs(uy)}


def samples_fe(stem: str) -> tuple[list[dict], int]:
    """Full-beam FEM centerline; no DEM mid-band skip."""
    m = latest_m_vtk(stem)
    step = int(m.stem.split("-M-")[-1])
    nodes = parse_nodes(ROOT / f"{stem}.inp")
    ids, _pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    rows = []
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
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
    rows.sort(key=lambda r: r["x0_m"])
    return rows, step


def interp(xq, xp, fp):
    if xq <= xp[0]:
        return fp[0]
    if xq >= xp[-1]:
        return fp[-1]
    for i in range(1, len(xp)):
        if xq <= xp[i]:
            t = (xq - xp[i - 1]) / (xp[i] - xp[i - 1] or 1.0)
            return fp[i - 1] + t * (fp[i] - fp[i - 1])
    return fp[-1]


def write_lsdyna_tables(tag: str, P: float, center: list[dict], err: list[dict]) -> None:
    LS.mkdir(exist_ok=True)
    s, xs, ys, _thL, _xL, _yL = elastica_curve(P, n=101)
    arc_rows = []
    for r in err:
        sl = float(r["s_over_L"])
        sm = sl * L
        xe = float(r["x_elastica_mm"]) / 1000
        ye = float(r["y_elastica_mm"]) / 1000
        xn = float(r["x_numeric_mm"]) / 1000
        yn = float(r["y_numeric_mm"]) / 1000
        arc_rows.append(
            {
                "s_over_L": f"{sl:.2f}",
                "s_m": f"{sm:.6f}",
                "x_elastica_m": f"{xe:.6e}",
                "y_down_elastica_m": f"{ye:.6e}",
                "ux_elastica_m": f"{xe - sm:.6e}",
                "uy_down_elastica_m": f"{ye:.6e}",
                "uy_up_elastica_m": f"{-ye:.6e}",
                "x_fe_m": f"{xn:.6e}",
                "y_down_fe_m": f"{yn:.6e}",
                "ux_fe_m": f"{xn - sm:.6e}",
                "uy_down_fe_m": f"{yn:.6e}",
                "uy_up_fe_m": f"{-yn:.6e}",
                "dx_m": f"{xn - xe:.6e}",
                "dy_down_m": f"{yn - ye:.6e}",
            }
        )
    write_csv(LS / f"centerline_arc_{tag}_fe.csv", arc_rows)

    bx = [c["x0"] for c in center]
    bxn = [c["x"] for c in center]
    byn = [c["y"] for c in center]
    xgrid = [i * L / 90 for i in range(91)]
    mat = []
    for X in xgrid:
        xe = interp(X, s, xs)
        ye = interp(X, s, ys)
        xn = interp(X, bx, bxn)
        yn = interp(X, bx, byn)
        mat.append(
            {
                "X0_m": f"{X:.6f}",
                "x_elastica_m": f"{xe:.6e}",
                "y_down_elastica_m": f"{ye:.6e}",
                "ux_elastica_m": f"{xe - X:.6e}",
                "uy_down_elastica_m": f"{ye:.6e}",
                "uy_up_elastica_m": f"{-ye:.6e}",
                "x_fe_m": f"{xn:.6e}",
                "y_down_fe_m": f"{yn:.6e}",
                "ux_fe_m": f"{xn - X:.6e}",
                "uy_down_fe_m": f"{yn:.6e}",
                "uy_up_fe_m": f"{-yn:.6e}",
                "dx_m": f"{xn - xe:.6e}",
                "dy_down_m": f"{yn - ye:.6e}",
            }
        )
    write_csv(LS / f"centerline_X0_{tag}_fe.csv", mat)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    summary = []
    for tag, P, ratio, stem in CASES:
        ela = elastica_rows(P)
        thL, xL, yL = elastica_tip(P)
        raw, step = samples_fe(stem)
        write_csv(OUT / f"shape_{tag}_fe.csv", raw)
        center = binned_centerline(raw)
        err = resample(center, ela)
        write_csv(OUT / f"shape_error_{tag}_fe.csv", err)
        write_lsdyna_tables(tag, P, center, err)
        st = stats(err)
        mon = monitor_tip(stem)
        rel = (mon["yL"] - yL) / yL * 100
        summary.append(
            {
                "Case": tag,
                "vtk_step": step,
                "P_N": P,
                "yL_over_L": ratio,
                "Elastica_yL_mm": f"{yL * 1000:.3f}",
                "FE_yL_mm": f"{mon['yL'] * 1000:.3f}",
                "Tip_Error_percent": f"{rel:.3f}",
                "Shape_RMS_mm": f"{st['rms_y']:.3f}",
                "Shape_RMS_percent_L": f"{st['rms_y'] / (L * 1000) * 100:.3f}",
                "Shape_Max_mm": f"{st['max_y']:.3f}",
                "Shape_Max_percent_L": f"{st['max_y'] / (L * 1000) * 100:.3f}",
                "n_center_samples": len(raw),
                "n_bins": len(center),
                "thetaL_deg": f"{math.degrees(thL):.3f}",
            }
        )
        print(
            f"{tag} step={step} samples={len(raw)} bins={len(center)} "
            f"tip FE={mon['yL']*1000:.3f} mm Ela={yL*1000:.3f} mm err={rel:.3f}% "
            f"RMS={st['rms_y']:.3f} max={st['max_y']:.3f}"
        )

    write_csv(OUT / "fe_shape_validation_summary.csv", summary)
    lines = [
        "Pure FE centerline vs Elastica. No solver run.",
        "Selection: (y,z)=(0.02,0.02), radius 0.006 m, full beam (no DEM skip).",
        "Official tip = last-10 mean of zMonitor-Node-tip.csv.",
        "",
    ]
    for r in summary:
        lines.append(
            f"{r['Case']}: vtk step {r['vtk_step']}, Elastica {r['Elastica_yL_mm']} mm, "
            f"FE {r['FE_yL_mm']} mm, tip err {r['Tip_Error_percent']}%, "
            f"RMS dy {r['Shape_RMS_mm']} mm ({r['Shape_RMS_percent_L']}% L), "
            f"max |dy| {r['Shape_Max_mm']} mm ({r['Shape_Max_percent_L']}% L)"
        )
    (OUT / "fe_shape_validation_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", OUT)
    print("wrote", LS)


if __name__ == "__main__":
    main()
