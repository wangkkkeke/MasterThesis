"""Postprocess L/h=50 4-layer Pure FE vs Elastica. Run after solver finishes."""
from __future__ import annotations

import csv
import math
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy.integrate import IntegrationWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cantilever_elastica_compare as ec  # noqa: E402
from mesh_quality_refined import parse_mesh, tet_quality  # noqa: E402
from partitioned_c2c3_validate import read_m_vtk  # noqa: E402
from partitioned_shape_quantify import binned_centerline, write_csv  # noqa: E402
import partitioned_shape_quantify as psq  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
STEM = "cantilever_fe_Lh50_4layer"
OUT_RUN = ROOT / f"out-{STEM}"
OUT = ROOT / "out-slender_Lh50_benchmark"
L = 0.5
EI = 0.125
P = 0.401002
Y0, Z0, RC = 0.005, 0.005, 0.0025  # section center for h=b=0.01
Y_ELA = 0.125000


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


def tip_metrics():
    path = OUT_RUN / "zMonitor-Node-tip.csv"
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    last10 = rows[-10:]
    old10 = rows[-20:-10]
    uy = sum(abs(g(r, "Uy(m)")) for r in last10) / 10
    ux = sum(g(r, "Ux(m)") for r in last10) / 10
    vy = [abs(g(r, "Vy(m/s)")) for r in last10]
    uy_old = sum(abs(g(r, "Uy(m)")) for r in old10) / 10
    drift = abs(uy_old - uy) / L
    return {
        "Uy": uy,
        "Ux": ux,
        "max_Vy": max(vy),
        "mean_Vy": sum(vy) / 10,
        "drift": drift,
        "vel_pass": all(v < 1e-3 for v in vy),
        "drift_pass": drift < 1e-4,
        "step": int(g(rows[-1], "ncmstep")),
        "t": g(rows[-1], "t_mech(s)"),
        "n_rows": len(rows),
    }


def latest_vtk():
    cands = list(OUT_RUN.glob(f"{STEM}-M-*.vtk"))
    if not cands:
        raise FileNotFoundError("no M-vtk")
    return max(cands, key=lambda p: int(p.stem.split("-M-")[-1]))


def samples_fe():
    from partitioned_c2c3_validate import read_m_vtk

    m = latest_vtk()
    nodes = parse_mesh(ROOT / f"{STEM}.inp")[0]
    ids, _pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    rows = []
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > RC or abs(z0 - Z0) > RC:
            continue
        if nid not in id_to_i:
            continue
        ux, uy, _ = us[id_to_i[nid]]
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
    return rows, int(m.stem.split("-M-")[-1])


def elastica_rows():
    warnings.filterwarnings("ignore", category=IntegrationWarning)
    ec.L = L
    ec.EI = EI
    s, xs, ys, thL, xL, yL = ec.elastica_curve(P, n=101)
    rows = []
    for i, si in enumerate(s):
        if i == 0:
            th = 0.0
        elif i == len(s) - 1:
            th = thL
        else:
            th = math.atan2(ys[i] - ys[i - 1], xs[i] - xs[i - 1])
        rows.append({"s_m": si, "x_m": xs[i], "y_down_m": ys[i], "theta_deg": math.degrees(th)})
    rows[-1]["x_m"] = xL
    rows[-1]["y_down_m"] = yL
    rows[-1]["theta_deg"] = math.degrees(thL)
    return rows, thL, xL, yL


def binned_centerline_lh50(rows: list[dict], bin_dx: float = 0.0015) -> list[dict]:
    """Bin by absolute original-x bins (not chain-merge)."""
    buckets: dict[int, list] = {}
    for r in rows:
        k = int(round(r["x0_m"] / bin_dx))
        buckets.setdefault(k, []).append(r)
    out = []
    for k in sorted(buckets):
        g = buckets[k]
        out.append(
            {
                "x0": sum(v["x0_m"] for v in g) / len(g),
                "x": sum(v["x_num_m"] for v in g) / len(g),
                "y": sum(v["y_num_down_m"] for v in g) / len(g),
            }
        )
    return out


def main():
    if not (OUT_RUN / "zMonitor-Node-tip.csv").is_file():
        raise SystemExit(f"missing tip monitor under {OUT_RUN}")
    tip = tip_metrics()
    err = (tip["Uy"] - Y_ELA) / Y_ELA * 100
    tip_pass = abs(err) < 1.0

    ela, thL, xL, yL = elastica_rows()
    raw, vtk_step = samples_fe()
    write_csv(OUT / "shape_Lh50_4layer_FE.csv", raw)
    center = binned_centerline_lh50(raw)
    ec.L = L
    psq.L = L
    # also patch cantilever L used inside resample via S_GRID and ela s/L
    err_rows = psq.resample(center, ela)
    write_csv(OUT / "shape_error_Lh50_4layer.csv", err_rows)
    st = psq.stats(err_rows)

    lines = [
        "Lh50 4-layer Pure FE vs Elastica",
        f"step={tip['step']} t={tip['t']:.6f} s vtk_step={vtk_step}",
        f"Uy={tip['Uy']*1000:.6f} mm  Elastica={Y_ELA*1000:.3f} mm",
        f"e_tip={err:.4f}%  tip_PASS={tip_pass}  (|e|<1%)",
        f"Ux={tip['Ux']:.6e} m  xL_num={L+tip['Ux']:.6f}  xL_ela={xL:.6f}",
        f"DRIFT={('PASS' if tip['drift_pass'] else 'FAIL')}  drift/L={tip['drift']:.6e}",
        f"VELOCITY={('PASS' if tip['vel_pass'] else 'FAIL')}  max|Vy|={tip['max_Vy']:.6e}",
        f"Shape RMS dy={st['rms_y']:.4f} mm  max|dy|={st['max_y']:.4f} mm",
        f"center samples={len(raw)} bins={len(center)}",
    ]
    text = "\n".join(lines) + "\n"
    (OUT / "Lh50_4layer_validation_summary.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
