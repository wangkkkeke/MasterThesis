#!/usr/bin/env python3
"""
Round 2.2 M-C — Geometry Visualization (pre-Builder gate)

Inputs (read-only):
  Result/BR2_Candidate_B_Mitigation_MB/boundary_representation.csv
  Result/BR2_Candidate_B_Physical/boundary_representation.csv  (optional full exterior)

Outputs:
  Result/BR2_Candidate_B_Mitigation_MC/geometry_viz/

Does NOT modify Builder / contact / ADR.
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parents[1]
MB_CSV = ROOT / "Result" / "BR2_Candidate_B_Mitigation_MB" / "boundary_representation.csv"
PHYS_CSV = ROOT / "Result" / "BR2_Candidate_B_Physical" / "boundary_representation.csv"
OUT = ROOT / "Result" / "BR2_Candidate_B_Mitigation_MC" / "geometry_viz"

# M-B t=0 active node IDs (geometry-computed / report baseline)
ACTIVE_IDS = {0, 1, 2, 3, 6, 8, 9, 11, 445, 447, 613, 615}

# Current first probe value (illustration only; NOT a theoretical freeze)
DELTA_PROBE = 4.0e-4
RD = 0.050


def load_rep(path: Path):
    planes = []
    spheres = []
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            if r["entity_type"] == "plane":
                planes.append(
                    {
                        "boundary_id": int(r["boundary_id"]),
                        "normal_sign": int(float(r["normal_sign"])),
                        "face_y": float(r["face_y"]),
                        "x_lo": float(r["x_lo"]),
                        "x_hi": float(r["x_hi"]),
                    }
                )
            elif r["entity_type"] == "sphere":
                spheres.append(
                    {
                        "rep_id": int(r["boundary_id"]),
                        "node_id": int(r["sphere_id"]),
                        "cx": float(r["cx"]),
                        "cy": float(r["cy"]),
                        "cz": float(r["cz"]),
                        "radius": float(r["radius"]),
                        "geom_source": int(float(r["geom_source"])) if r["geom_source"] else 1,
                    }
                )
    return planes, spheres


def plate_faces(planes):
    top = next(p for p in planes if p["normal_sign"] < 0)
    bot = next(p for p in planes if p["normal_sign"] > 0)
    return top, bot


def penetration(cy, R, top_y, bot_y):
    """Same sign convention as contact: positive = overlap."""
    pen_t = (cy + R) - top_y
    pen_b = bot_y - (cy - R)
    # distance from center to nearer plate face (signed: >0 means center beyond face toward exterior)
    dist_t = cy - top_y  # usually negative (center below top face)
    dist_b = bot_y - cy  # usually negative (center above bottom face)
    # clearance of sphere surface to plate (negative = penetration)
    clear_t = top_y - (cy + R)
    clear_b = (cy - R) - bot_y
    active_t = pen_t > 0.0
    active_b = pen_b > 0.0
    if active_t and (not active_b or pen_t >= pen_b):
        return pen_t, "top", clear_t, dist_t, True
    if active_b:
        return pen_b, "bot", clear_b, dist_b, True
    # inactive: report clearance to nearer plate
    if abs(clear_t) <= abs(clear_b):
        return 0.0, "top", clear_t, dist_t, False
    return 0.0, "bot", clear_b, dist_b, False


def write_diagnostics(path: Path, spheres, top, bot):
    rows = []
    for s in spheres:
        pen, side, clearance, dist_center, active = penetration(
            s["cy"], s["radius"], top["face_y"], bot["face_y"]
        )
        # plate-normal inward unit (toward midplane)
        n_in_y = -1.0 if s["cy"] >= 0.0 else 1.0
        rows.append(
            {
                "Rep_ID": s["rep_id"],
                "Node_ID": s["node_id"],
                "cx": s["cx"],
                "cy": s["cy"],
                "cz": s["cz"],
                "Radius": s["radius"],
                "plate_side": side,
                "face_y": top["face_y"] if side == "top" else bot["face_y"],
                "center_to_face": dist_center,
                "surface_clearance": clearance,
                "penetration": pen if active else 0.0,
                "Active_Contact": "Yes" if (s["node_id"] in ACTIVE_IDS or active) else "No",
                "Active_by_geometry": "Yes" if active else "No",
                "Active_by_MB_baseline_ID": "Yes" if s["node_id"] in ACTIVE_IDS else "No",
                "proposed_offset_dy_probe": n_in_y * DELTA_PROBE,
                "cx_after_probe": s["cx"],
                "cy_after_probe": s["cy"] + n_in_y * DELTA_PROBE,
            }
        )
    fields = list(rows[0].keys())
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def write_vtk_spheres(path: Path, rows, top, bot):
    """Legacy VTK polydata: sphere centers as vertices + plate line points."""
    n = len(rows)
    with path.open("w") as f:
        f.write("# vtk DataFile Version 3.0\n")
        f.write("M-C geometry viz Rep centers\n")
        f.write("ASCII\n")
        f.write("DATASET POLYDATA\n")
        f.write(f"POINTS {n + 4} float\n")
        for r in rows:
            f.write(f"{r['cx']:.16e} {r['cy']:.16e} {r['cz']:.16e}\n")
        # plate corners (x_lo/x_hi at face)
        f.write(f"{top['x_lo']:.16e} {top['face_y']:.16e} 0\n")
        f.write(f"{top['x_hi']:.16e} {top['face_y']:.16e} 0\n")
        f.write(f"{bot['x_lo']:.16e} {bot['face_y']:.16e} 0\n")
        f.write(f"{bot['x_hi']:.16e} {bot['face_y']:.16e} 0\n")
        f.write(f"VERTICES {n} {2 * n}\n")
        for i in range(n):
            f.write(f"1 {i}\n")
        f.write("LINES 2 6\n")
        f.write(f"2 {n} {n + 1}\n")
        f.write(f"2 {n + 2} {n + 3}\n")
        f.write(f"POINT_DATA {n + 4}\n")
        f.write("SCALARS penetration float 1\nLOOKUP_TABLE default\n")
        for r in rows:
            f.write(f"{r['penetration']:.16e}\n")
        f.write("0 0 0 0\n")
        f.write("SCALARS active int 1\nLOOKUP_TABLE default\n")
        for r in rows:
            f.write(f"{1 if r['Active_by_geometry'] == 'Yes' else 0}\n")
        f.write("0 0 0 0\n")
        f.write("SCALARS radius float 1\nLOOKUP_TABLE default\n")
        for r in rows:
            f.write(f"{r['Radius']:.16e}\n")
        f.write("0 0 0 0\n")


def plot_overview(rows, top, bot, phys_xy, out_png: Path):
    fig, ax = plt.subplots(figsize=(8.5, 8.5))
    # disk outline
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=1.0, label="specimen R=RD")
    # full exterior FEM-node cloud (Physical Candidate B, if available)
    if phys_xy is not None and len(phys_xy):
        ax.scatter(
            phys_xy[:, 0],
            phys_xy[:, 1],
            s=4,
            c="#bbbbbb",
            alpha=0.35,
            label="FEM exterior nodes (pre-MB Rep)",
            zorder=1,
        )
    # plates
    ax.plot(
        [top["x_lo"], top["x_hi"]],
        [top["face_y"], top["face_y"]],
        "k-",
        lw=2.0,
        label="plate top face",
    )
    ax.plot(
        [bot["x_lo"], bot["x_hi"]],
        [bot["face_y"], bot["face_y"]],
        "k-",
        lw=2.0,
        label="plate bot face",
    )

    for r in rows:
        active = r["Active_by_geometry"] == "Yes"
        color = "#c0392b" if active else "#2980b9"
        circ = Circle(
            (r["cx"], r["cy"]),
            r["Radius"],
            fill=False,
            ec=color,
            lw=1.2 if active else 0.7,
            alpha=0.9,
            zorder=3,
        )
        ax.add_patch(circ)
        ax.plot(r["cx"], r["cy"], "o", color=color, ms=3.5, zorder=4)
        # proposed M-C1 probe arrow (illustration)
        dy = r["proposed_offset_dy_probe"]
        ax.annotate(
            "",
            xy=(r["cx"], r["cy"] + dy),
            xytext=(r["cx"], r["cy"]),
            arrowprops=dict(arrowstyle="->", color="#27ae60", lw=0.8),
            zorder=5,
        )

    ax.set_aspect("equal")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(
        "M-C Geometry Viz (M-B Rep)\n"
        "red=active-by-geometry; blue=inactive; green arrow=δ probe illustration"
    )
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def plot_plate_zoom(rows, top, bot, out_png: Path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5))
    for ax, side, face in (
        (axes[0], "top", top),
        (axes[1], "bot", bot),
    ):
        if side == "top":
            subset = [r for r in rows if r["cy"] > 0.0]
        else:
            subset = [r for r in rows if r["cy"] < 0.0]
        pens = [r["penetration"] for r in subset]
        vmax = max(pens) if pens and max(pens) > 0 else 1e-4
        for r in subset:
            active = r["Active_by_geometry"] == "Yes"
            pen = r["penetration"]
            # color by penetration for active; grey inactive
            if active:
                cval = pen / vmax
                color = plt.cm.Reds(0.35 + 0.65 * cval)
            else:
                color = "#7f8c8d"
            circ = Circle(
                (r["cx"], r["cy"]),
                r["Radius"],
                fill=True,
                fc=color,
                ec="k",
                lw=0.4,
                alpha=0.55,
            )
            ax.add_patch(circ)
            ax.plot(r["cx"], r["cy"], "k.", ms=2)
            ax.annotate(
                str(r["Node_ID"]),
                (r["cx"], r["cy"]),
                fontsize=6,
                ha="center",
                va="bottom",
            )
            dy = r["proposed_offset_dy_probe"]
            ax.annotate(
                "",
                xy=(r["cx"], r["cy"] + dy),
                xytext=(r["cx"], r["cy"]),
                arrowprops=dict(arrowstyle="->", color="#27ae60", lw=0.9),
            )
        ax.axhline(face["face_y"], color="k", lw=2.0)
        ax.set_aspect("equal")
        ax.set_title(f"{side} plate neighborhood (color~pen)")
        ax.set_xlabel("x [m]")
        ax.set_ylabel("y [m]")
        ax.grid(True, alpha=0.25)
        # zoom window
        ys = [r["cy"] for r in subset] + [face["face_y"]]
        xs = [r["cx"] for r in subset]
        if xs:
            ax.set_xlim(min(xs) - 0.01, max(xs) + 0.01)
            ax.set_ylim(min(ys) - 0.008, max(ys) + 0.008)
    fig.suptitle("Plate zoom — Active IDs labeled; green=proposed Center Translation probe")
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def plot_pen_bars(rows, out_png: Path):
    active = [r for r in rows if r["Active_by_geometry"] == "Yes"]
    active.sort(key=lambda r: -r["penetration"])
    fig, ax = plt.subplots(figsize=(8, 4))
    ids = [str(r["Node_ID"]) for r in active]
    pens = [r["penetration"] for r in active]
    ax.bar(ids, pens, color="#c0392b")
    ax.axhline(DELTA_PROBE, color="#27ae60", ls="--", label=f"δ probe={DELTA_PROBE:.1e}")
    ax.axhline(1.25e-3, color="#8e44ad", ls=":", label="M-A1 ΔR=1.25e-3 (kill scale)")
    ax.set_xlabel("Node_ID (active)")
    ax.set_ylabel("t=0 penetration [m]")
    ax.set_title("Active-contact penetration vs probe δ / M-A1 scale")
    ax.legend(fontsize=8)
    ax.grid(True, axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    planes, spheres = load_rep(MB_CSV)
    top, bot = plate_faces(planes)
    # attach plate extents onto dicts used in vtk
    top = dict(top)
    bot = dict(bot)

    phys_xy = None
    if PHYS_CSV.exists():
        _, phys_sph = load_rep(PHYS_CSV)
        phys_xy = np.array([[s["cx"], s["cy"]] for s in phys_sph], dtype=float)

    rows = write_diagnostics(OUT / "geometry_viz_diagnostics.csv", spheres, top, bot)
    write_vtk_spheres(OUT / "rep_centers.vtk", rows, top, bot)
    plot_overview(rows, top, bot, phys_xy, OUT / "geometry_overview.png")
    plot_plate_zoom(rows, top, bot, OUT / "geometry_plate_zoom.png")
    plot_pen_bars(rows, OUT / "geometry_penetration_bars.png")

    n_act = sum(1 for r in rows if r["Active_by_geometry"] == "Yes")
    max_pen = max((r["penetration"] for r in rows), default=0.0)
    summary = OUT / "geometry_viz_summary.txt"
    with summary.open("w", encoding="utf-8") as f:
        f.write("Round 2.2 M-C Geometry Visualization (pre-Builder)\n")
        f.write(f"source_MB={MB_CSV}\n")
        f.write(f"rep_count={len(rows)}\n")
        f.write(f"active_by_geometry={n_act}\n")
        f.write(f"max_penetration={max_pen:.8e}\n")
        f.write(f"plate_top_face_y={top['face_y']:.16e}\n")
        f.write(f"plate_bot_face_y={bot['face_y']:.16e}\n")
        f.write(f"delta_probe_illustration={DELTA_PROBE:.8e} (NOT theory freeze)\n")
        f.write("question: Are Rep centers outside the true contact surface relative to plates?\n")
        f.write("see PNGs + diagnostics CSV; review before M-C1 Builder.\n")
    print(f"[M-C Viz] wrote {OUT}")
    print(f"[M-C Viz] active_by_geometry={n_act} max_pen={max_pen:.6e}")


if __name__ == "__main__":
    main()
