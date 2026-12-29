# -*- coding: utf-8 -*-
"""P0: finite-rectangle bottom intersection with spheres (Stage3b frames)."""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\out-Cornejo_skew_v01_stage3b_fracture_ct11")
ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figs"
REP = ROOT / "reports"

Y0 = 0.0585
XMIN, XMAX = -0.003, 0.003
ZMIN, ZMAX = -0.005, 0.005


def parse_particles(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.array(vals).reshape(n, 3)
    i = next(i for i, l in enumerate(text) if l.startswith("SCALARS radius"))
    i += 2
    rad = []
    while len(rad) < n:
        rad.extend(float(x) for x in text[i].split())
        i += 1
    rad = np.array(rad[:n])
    j = next(j for j, l in enumerate(text) if l.startswith("VECTORS displacement"))
    j += 1
    dvals = []
    while len(dvals) < n * 3:
        dvals.extend(float(x) for x in text[j].split())
        j += 1
    disp = np.array(dvals).reshape(n, 3)
    return pts + disp, rad


def dist_to_rect_face(xc, yc, zc, y_head):
    """Shortest distance from point to finite rectangle in plane y=y_head."""
    dx = np.maximum(np.maximum(XMIN - xc, 0.0), xc - XMAX)
    dz = np.maximum(np.maximum(ZMIN - zc, 0.0), zc - ZMAX)
    dy = np.abs(yc - y_head)
    return np.sqrt(dx * dx + dy * dy + dz * dz), dx, dy, dz


def load_head_uy():
    rows = list(csv.DictReader((OUT / "zMonitor-Node-load_head.csv").open(encoding="utf-8")))

    def g(r, k):
        for kk, vv in r.items():
            if kk.strip() == k:
                return float(vv)
        raise KeyError(k)

    return (
        np.array([int(g(r, "nhcstep")) for r in rows]),
        np.array([g(r, "Uy(m)") for r in rows]),
        np.array([g(r, "Fy(N)") for r in rows]),
        np.array([g(r, "t_mech(s)") for r in rows]),
    )


def main():
    FIG.mkdir(exist_ok=True)
    REP.mkdir(exist_ok=True)
    step_m, uy_m, fy_m, t_m = load_head_uy()
    files = sorted(
        OUT.glob("*dem-particles-*.vtk"),
        key=lambda p: int(re.search(r"particles-(\d+)", p.name).group(1)),
    )
    summary = []
    detail_rows = []
    for f in files:
        s = int(re.search(r"particles-(\d+)", f.name).group(1))
        cur, rad = parse_particles(f)
        i = int(np.argmin(np.abs(step_m - s)))
        y_head = Y0 + uy_m[i]
        d, dx, dy, dz = dist_to_rect_face(cur[:, 0], cur[:, 1], cur[:, 2], y_head)
        pen = rad - d
        hit = d < rad  # geometric intersection with finite rectangle
        # interior of projection: center xz inside rectangle (dx=dz=0)
        interior = (dx == 0) & (dz == 0) & hit
        edge = hit & ~interior
        # old criterion for comparison
        gap_old = y_head - (cur[:, 1] + rad)
        dist_xz = np.sqrt(
            np.maximum(np.maximum(XMIN - cur[:, 0], 0), cur[:, 0] - XMAX) ** 2
            + np.maximum(np.maximum(ZMIN - cur[:, 2], 0), cur[:, 2] - ZMAX) ** 2
        )
        old_cand = (dist_xz <= rad) & (gap_old < 0)

        summary.append(
            {
                "step": s,
                "t": float(t_m[i]),
                "Fy": float(fy_m[i]),
                "y_head": float(y_head),
                "n_hit": int(hit.sum()),
                "n_interior": int(interior.sum()),
                "n_edge": int(edge.sum()),
                "n_old_cand": int(old_cand.sum()),
                "pen_max": float(pen[hit].max()) if hit.any() else 0.0,
                "pen_mean": float(pen[hit].mean()) if hit.any() else 0.0,
                "d_min": float(d.min()),
            }
        )
        ids = np.where(hit)[0]
        for pid in ids:
            detail_rows.append(
                {
                    "step": s,
                    "pid": int(pid),
                    "xc": float(cur[pid, 0]),
                    "yc": float(cur[pid, 1]),
                    "zc": float(cur[pid, 2]),
                    "r": float(rad[pid]),
                    "d": float(d[pid]),
                    "pen": float(pen[pid]),
                    "dx": float(dx[pid]),
                    "dy": float(dy[pid]),
                    "dz": float(dz[pid]),
                    "region": "interior" if interior[pid] else "edge",
                    "in_old_cand": bool(old_cand[pid]),
                }
            )

    with (REP / "_stage3c_rect_intersect_summary.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    with (REP / "_stage3c_rect_intersect_particles.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(detail_rows[0].keys()))
        w.writeheader()
        w.writerows(detail_rows)

    print("step n_hit n_int n_edge n_old pen_max Fy")
    for r in summary:
        print(
            f"{r['step']:6d} {r['n_hit']:4d} {r['n_interior']:4d} {r['n_edge']:4d} "
            f"{r['n_old_cand']:4d} {r['pen_max']:.4e} {r['Fy']:.3e}"
        )
    # disagreement count
    # compare last frame
    print("total detail rows", len(detail_rows))
    only_old = sum(1 for r in detail_rows if r["step"] == 1 and not True)
    # recompute disagreement on step1
    s1 = [r for r in detail_rows if r["step"] == 1]
    print("step1 hit particles", len(s1), "edge", sum(1 for r in s1 if r["region"] == "edge"))

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        steps = [r["step"] for r in summary]
        fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
        ax[0].plot(steps, [r["n_hit"] for r in summary], "o-", label="d<r hit")
        ax[0].plot(steps, [r["n_interior"] for r in summary], "s--", label="interior")
        ax[0].plot(steps, [r["n_edge"] for r in summary], "^:", label="edge")
        ax[0].plot(steps, [r["n_old_cand"] for r in summary], "x-", label="old cand", alpha=0.7)
        ax[0].legend(fontsize=7)
        ax[0].set_ylabel("count")
        ax[0].set_title("Finite-rectangle sphere intersection (P0)")
        ax[1].plot(steps, [r["pen_max"] * 1000 for r in summary], "o-")
        ax[1].set_ylabel("max pen [mm]")
        ax[2].plot(steps, [abs(r["Fy"]) for r in summary], "o-")
        ax[2].set_yscale("symlog", linthresh=1e-2)
        ax[2].set_ylabel("|Fy|")
        ax[2].set_xlabel("step")
        fig.tight_layout()
        fig.savefig(FIG / "10b_rect_intersect_timeseries.png", dpi=140)
        plt.close(fig)
    except Exception as e:
        print("plot", e)


if __name__ == "__main__":
    main()
