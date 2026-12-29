# -*- coding: utf-8 -*-
"""Read-only: per-frame signed gap between DEM spheres and load_head bottom plane."""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\out-Cornejo_skew_v01_stage3b_fracture_ct11")
ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figs"
REP = ROOT / "reports"

# load_head bottom from Stage3b INP mesh
Y0 = 0.0585
XMIN, XMAX = -0.003, 0.003
ZMIN, ZMAX = -0.005, 0.005
# footprint with small margin for particle centers that can still touch bottom face
MARGIN = 0.0  # strict: center xy in footprint; also report expanded by r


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
    # optional displacement
    disp = None
    try:
        j = next(j for j, l in enumerate(text) if l.startswith("VECTORS displacement"))
        j += 1
        dvals = []
        while len(dvals) < n * 3:
            dvals.extend(float(x) for x in text[j].split())
            j += 1
        disp = np.array(dvals).reshape(n, 3)
    except StopIteration:
        pass
    return pts, rad, disp


def load_head_uy():
    rows = list(csv.DictReader((OUT / "zMonitor-Node-load_head.csv").open(encoding="utf-8")))

    def g(r, k):
        for kk, vv in r.items():
            if kk.strip() == k:
                return float(vv)
        raise KeyError(k)

    step = np.array([int(g(r, "nhcstep")) for r in rows])
    uy = np.array([g(r, "Uy(m)") for r in rows])
    fy = np.array([g(r, "Fy(N)") for r in rows])
    t = np.array([g(r, "t_mech(s)") for r in rows])
    return step, uy, fy, t


def main():
    FIG.mkdir(exist_ok=True)
    step_m, uy_m, fy_m, t_m = load_head_uy()

    files = sorted(
        OUT.glob("*dem-particles-*.vtk"),
        key=lambda p: int(re.search(r"particles-(\d+)", p.name).group(1)),
    )
    rows = []
    for f in files:
        s = int(re.search(r"particles-(\d+)", f.name).group(1))
        pts, rad, disp = parse_particles(f)
        # head bottom y at this step
        i = int(np.argmin(np.abs(step_m - s)))
        y_head = Y0 + uy_m[i]
        fy = fy_m[i]
        t = t_m[i]

        # global highest particle (by sphere top)
        tops = pts[:, 1] + rad
        ig = int(np.argmax(tops))

        # strict footprint: center in rectangle
        in_fp = (
            (pts[:, 0] >= XMIN)
            & (pts[:, 0] <= XMAX)
            & (pts[:, 2] >= ZMIN)
            & (pts[:, 2] <= ZMAX)
        )
        # expanded: center within r of rectangle (can touch face)
        # distance to rectangle in xz
        dx = np.maximum(np.maximum(XMIN - pts[:, 0], 0), pts[:, 0] - XMAX)
        dz = np.maximum(np.maximum(ZMIN - pts[:, 2], 0), pts[:, 2] - ZMAX)
        dist_xz = np.sqrt(dx * dx + dz * dz)
        can_touch = dist_xz <= rad + 1e-15

        # signed gap to flat bottom plane: g = y_head - (y_c + r)
        # g<0 => geometric overlap/penetration into plane from below
        gap = y_head - (pts[:, 1] + rad)
        cand = can_touch & (gap < 0)  # overlapping candidates that can touch footprint

        def stats(mask):
            if not np.any(mask):
                return 0, np.nan, np.nan, np.nan
            g = gap[mask]
            return int(mask.sum()), float(g.min()), float(g.mean()), float((-g[g < 0]).max() if np.any(g < 0) else 0.0)

        n_fp, gmin_fp, gmean_fp, omax_fp = stats(in_fp)
        n_ct, gmin_ct, gmean_ct, omax_ct = stats(can_touch)
        n_ov, gmin_ov, gmean_ov, omax_ov = stats(cand)

        rows.append(
            {
                "step": s,
                "t": t,
                "Fy": fy,
                "y_head": y_head,
                "n_in_fp": int(in_fp.sum()),
                "n_can_touch": int(can_touch.sum()),
                "n_overlap_cand": n_ov,
                "gap_min_fp": gmin_fp,
                "gap_mean_fp": gmean_fp,
                "overlap_max_cand": omax_ov,
                "gap_min_cand": gmin_ov,
                "global_top_id": ig,
                "global_top_y": float(pts[ig, 1]),
                "global_top_r": float(rad[ig]),
                "global_top_surf": float(tops[ig]),
                "global_top_in_fp": bool(in_fp[ig]),
                "global_top_can_touch": bool(can_touch[ig]),
                "global_top_gap": float(gap[ig]),
                "r_unique": sorted(set(np.round(rad, 12)))[:5],
            }
        )

    # print summary table
    print("step t Fy y_head n_fp n_touch n_ovlap gapmin_fp omax_cand gtop_in_fp gtop_gap")
    for r in rows:
        print(
            f"{r['step']:6d} {r['t']:.3e} {r['Fy']:.3e} {r['y_head']:.6f} "
            f"{r['n_in_fp']:3d} {r['n_can_touch']:3d} {r['n_overlap_cand']:3d} "
            f"{r['gap_min_fp']:.4e} {r['overlap_max_cand']:.4e} "
            f"{r['global_top_in_fp']} {r['global_top_gap']:.4e}"
        )

    # save csv
    out_csv = ROOT / "reports" / "_stage3c_gap_timeseries.csv"
    keys = list(rows[0].keys())
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            rr = dict(r)
            rr["r_unique"] = str(rr["r_unique"])
            w.writerow(rr)
    print("wrote", out_csv)

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        steps = [r["step"] for r in rows]
        fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True)
        ax[0].plot(steps, [r["n_overlap_cand"] for r in rows], "o-", label="n overlap cand")
        ax[0].plot(steps, [r["n_in_fp"] for r in rows], "s--", label="n in footprint")
        ax[0].set_ylabel("count")
        ax[0].legend(fontsize=7)
        ax[0].set_title("Stage3b geometric head-DEM overlap candidates")
        ax[1].plot(steps, [r["overlap_max_cand"] * 1000 for r in rows], "o-")
        ax[1].set_ylabel("max overlap [mm]")
        ax[2].plot(steps, [abs(r["Fy"]) for r in rows], "o-")
        ax[2].set_ylabel("|Fy_head| [N]")
        ax[2].set_xlabel("step")
        ax[2].set_yscale("symlog", linthresh=1e-2)
        fig.tight_layout()
        fig.savefig(FIG / "10_head_dem_gap_timeseries.png", dpi=140)
        plt.close(fig)
    except Exception as e:
        print("plot err", e)

    return rows


if __name__ == "__main__":
    main()
