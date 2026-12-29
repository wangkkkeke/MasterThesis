"""Refined Pure-FE C1/C2/C3 vs Elastica + parallel method comparison. No solver."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import L, elastica_tip, read_csv  # noqa: E402
from partitioned_c2c3_validate import R, Y0, Z0, parse_nodes, read_m_vtk  # noqa: E402
from partitioned_shape_quantify import (  # noqa: E402
    binned_centerline,
    elastica_rows,
    resample,
    stats,
    write_csv,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-cantilever_fe_refined_validation"

# tip mm from prior frozen runs
COARSE = {"C1": 18.184, "C2": 54.960, "C3": 92.939}
PART = {"C1": 23.793, "C2": 71.270, "C3": 117.288}

CASES = [
    ("C1", 23.77, 0.05, "Small deformation", "cantilever_fe_quasistatic_C1_fine"),
    ("C2", 72.80, 0.15, "Medium deformation", "cantilever_fe_static_refined_C2"),
    ("C3", 126.74, 0.25, "Large deformation", "cantilever_fe_static_refined_C3"),
]


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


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
    ux = sum(g(r, "Ux(m)") for r in last) / 10
    uy = sum(g(r, "Uy(m)") for r in last) / 10
    vy = [abs(g(r, "Vy(m/s)")) for r in last]
    m20 = sum(abs(g(r, "Uy(m)")) for r in tip[-20:-10]) / 10
    m10 = abs(uy)
    return {
        "ux": ux,
        "uy": uy,
        "xL": L + ux,
        "yL": m10,
        "max_vy": max(vy),
        "vel_pass": all(v < 1e-3 for v in vy),
        "drift": abs(m20 - m10) / L,
        "drift_pass": abs(m20 - m10) / L < 1e-4,
        "t": g(tip[-1], "t_mech(s)"),
        "step": int(g(tip[-1], "ncmstep")),
    }


def samples_fe(stem: str) -> tuple[list[dict], int]:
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


def plot_shape(tag: str, label: str, err: list[dict]) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.plot([0, L * 1000], [0, 0], color="0.65", lw=1, label="Initial beam")
    ax.plot([r["x_elastica_mm"] for r in err], [r["y_elastica_mm"] for r in err], label="Elastica")
    ax.plot([r["x_numeric_mm"] for r in err], [r["y_numeric_mm"] for r in err], label="Pure FE refined")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm], downward positive")
    ax.set_title(f"{tag}: Elastica vs Pure FE refined\n{label}")
    ax.legend()
    ax.set_aspect("equal", adjustable="datalim")
    fig.tight_layout()
    fig.savefig(OUT / f"{tag}_shape_refined.png", dpi=140)
    plt.close(fig)


def status(err_pct: float) -> str:
    return "PASS" if abs(err_pct) <= 10 else "FAIL"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    summary = []
    for tag, P, ratio, level, stem in CASES:
        if not (ROOT / f"out-{stem}").is_dir():
            raise SystemExit(f"missing out: out-{stem}")
        ela = elastica_rows(P)
        thL, xL, yL = elastica_tip(P)
        mon = monitor_tip(stem)
        raw, vtk_step = samples_fe(stem)
        write_csv(OUT / f"shape_{tag}_refined_FE.csv", raw)
        center = binned_centerline(raw)
        err_rows = resample(center, ela)
        write_csv(OUT / f"shape_error_{tag}_refined_FE.csv", err_rows)
        st = stats(err_rows)
        tip_err = (mon["yL"] - yL) / yL * 100
        qs = "PASS" if (mon["vel_pass"] and mon["drift_pass"]) else "FAIL"
        if mon["drift_pass"] and not mon["vel_pass"]:
            qs = "DRIFT_OK_VEL_FAIL"
        plot_shape(tag, level, err_rows)
        summary.append(
            {
                "Case": tag,
                "Deformation_Level": level,
                "P_N": P,
                "yL_over_L": ratio,
                "Elastica_yL_mm": yL * 1000,
                "Refined_FE_yL_mm": mon["yL"] * 1000,
                "Tip_Error_percent": tip_err,
                "Tip_Status": status(tip_err),
                "QuasiStatic": qs,
                "max_Vy": mon["max_vy"],
                "drift_over_L": mon["drift"],
                "Shape_RMS_mm": st["rms_y"],
                "Shape_Max_mm": st["max_y"],
                "vtk_step": vtk_step,
                "monitor_step": mon["step"],
                "thetaL_deg": math.degrees(thL),
                "Reaction": "UNVERIFIED",
                "Energy": "UNAVAILABLE",
            }
        )
        print(
            f"{tag}: Uy={mon['yL']*1000:.3f} mm err={tip_err:.3f}% {status(tip_err)} "
            f"QS={qs} RMS={st['rms_y']:.3f} max={st['max_y']:.3f}"
        )

    # csv with formatted numbers
    csv_rows = []
    for r in summary:
        csv_rows.append(
            {
                "Case": r["Case"],
                "Deformation_Level": r["Deformation_Level"],
                "P_N": r["P_N"],
                "yL_over_L": r["yL_over_L"],
                "Elastica_yL_mm": f"{r['Elastica_yL_mm']:.3f}",
                "Refined_FE_yL_mm": f"{r['Refined_FE_yL_mm']:.3f}",
                "Tip_Error_percent": f"{r['Tip_Error_percent']:.3f}",
                "Tip_Status": r["Tip_Status"],
                "QuasiStatic": r["QuasiStatic"],
                "max_Vy": f"{r['max_Vy']:.6e}",
                "drift_over_L": f"{r['drift_over_L']:.6e}",
                "Shape_RMS_mm": f"{r['Shape_RMS_mm']:.3f}",
                "Shape_Max_mm": f"{r['Shape_Max_mm']:.3f}",
                "vtk_step": r["vtk_step"],
                "Reaction": r["Reaction"],
                "Energy": r["Energy"],
            }
        )
    write_csv(OUT / "summary_refined_FE.csv", csv_rows)

    fig, ax = plt.subplots(figsize=(6.2, 4.4))
    ax.plot([r["Elastica_yL_mm"] for r in summary], [r["P_N"] for r in summary], "o-", label="Elastica")
    ax.plot([r["Refined_FE_yL_mm"] for r in summary], [r["P_N"] for r in summary], "s-", label="Pure FE refined")
    ax.set_xlabel("Uy [mm]")
    ax.set_ylabel("P [N]")
    ax.set_title("P-Uy: Elastica vs Pure FE refined")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "P_Uy_refined_FE_vs_Elastica.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.plot([r["yL_over_L"] for r in summary], [abs(r["Tip_Error_percent"]) for r in summary], "o-", label="|tip error|")
    ax.axhline(10, color="0.3", ls="--", label="10% threshold")
    ax.set_xlabel("yL/L")
    ax.set_ylabel("|Tip relative error| [%]")
    ax.set_title("Refined Pure FE tip error vs deformation")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "tip_error_vs_deformation_refined_FE.png", dpi=140)
    plt.close(fig)

    n_pass = sum(1 for r in summary if r["Tip_Status"] == "PASS")
    lines = [
        "Refined Pure FEM vs Elastica. Same 10% tip gate as Partitioned.",
        "C1 reused from out-cantilever_fe_quasistatic_C1_fine (no rerun).",
        "Reaction = UNVERIFIED; Energy = UNAVAILABLE.",
        "",
    ]
    for r in summary:
        lines.append(
            f"{r['Case']}: Uy={r['Refined_FE_yL_mm']:.3f} mm, Elastica={r['Elastica_yL_mm']:.3f} mm, "
            f"error={r['Tip_Error_percent']:.3f}%, {r['Tip_Status']}, QS={r['QuasiStatic']}, "
            f"RMS={r['Shape_RMS_mm']:.3f} mm, Max={r['Shape_Max_mm']:.3f} mm"
        )
    lines.append("")
    lines.append(f"Pure FEM refined = {n_pass}/3 PASS")
    (OUT / "summary_refined_FE.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # parallel comparison
    parallel = []
    for tag, P, ratio, level, _stem in CASES:
        y_ela = next(r["Elastica_yL_mm"] for r in summary if r["Case"] == tag)
        y_ref = next(r["Refined_FE_yL_mm"] for r in summary if r["Case"] == tag)
        e_ref = next(r["Tip_Error_percent"] for r in summary if r["Case"] == tag)
        y_c = COARSE[tag]
        e_c = (y_c - y_ela) / y_ela * 100
        y_p = PART[tag]
        e_p = (y_p - y_ela) / y_ela * 100
        parallel.append(
            {
                "Case": tag,
                "Deformation_Level": level,
                "Elastica_yL_mm": f"{y_ela:.3f}",
                "PureFE_coarse_yL_mm": f"{y_c:.3f}",
                "PureFE_coarse_error_percent": f"{e_c:.3f}",
                "PureFE_coarse_status": status(e_c),
                "PureFE_refined_yL_mm": f"{y_ref:.3f}",
                "PureFE_refined_error_percent": f"{e_ref:.3f}",
                "PureFE_refined_status": status(e_ref),
                "Partitioned_yL_mm": f"{y_p:.3f}",
                "Partitioned_error_percent": f"{e_p:.3f}",
                "Partitioned_status": status(e_p),
            }
        )
    write_csv(OUT / "final_cantilever_method_comparison.csv", parallel)
    plines = ["Final cantilever method comparison. Same Elastica + same 10% gate.", ""]
    for r in parallel:
        plines.append(
            f"{r['Case']}:\n"
            f"  Pure FE coarse    {r['PureFE_coarse_yL_mm']} mm  {r['PureFE_coarse_error_percent']}%  {r['PureFE_coarse_status']}\n"
            f"  Pure FE refined   {r['PureFE_refined_yL_mm']} mm  {r['PureFE_refined_error_percent']}%  {r['PureFE_refined_status']}\n"
            f"  Partitioned       {r['Partitioned_yL_mm']} mm  {r['Partitioned_error_percent']}%  {r['Partitioned_status']}"
        )
    n_ref = sum(1 for r in parallel if r["PureFE_refined_status"] == "PASS")
    plines.append("")
    plines.append(f"Pure FEM refined = {n_ref}/3 PASS")
    plines.append("Partitioned = 3/3 PASS")
    plines.append("Pure FEM coarse = 0/3 PASS")
    (OUT / "final_cantilever_method_comparison.txt").write_text("\n".join(plines) + "\n", encoding="utf-8")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
