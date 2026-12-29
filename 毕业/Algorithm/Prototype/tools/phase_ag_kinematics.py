# -*- coding: utf-8 -*-
"""Phase AG: kinematic source of up/down oblique ATTACH→hop1 bonds.

Read-only on AD0 first_break (step 32011). No code/param/topology change.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0"
REP = SRC / "report"
VTK = SRC / "vtk"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAG" / "report"
OUT.mkdir(parents=True, exist_ok=True)

STEP = 32011


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def read_vtk_points(path: Path) -> list[tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts = []
    i = 0
    while i < len(lines):
        if lines[i].startswith("POINTS"):
            n = int(lines[i].split()[1])
            i += 1
            vals = []
            while len(vals) < 3 * n and i < len(lines):
                vals.extend(lines[i].split())
                i += 1
            for k in range(n):
                pts.append((float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2])))
            return pts
        i += 1
    raise RuntimeError(f"no POINTS in {path}")


def read_vtk_displacement(path: Path) -> list[tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("VECTORS displacement"):
            # next lines until enough triples; n from POINT_DATA
            # find POINT_DATA n above
            n = None
            for j in range(i, -1, -1):
                if lines[j].startswith("POINT_DATA"):
                    n = int(lines[j].split()[1])
                    break
            if n is None:
                raise RuntimeError("POINT_DATA missing")
            i += 1
            vals = []
            while len(vals) < 3 * n and i < len(lines):
                if lines[i].startswith("VECTORS") or lines[i].startswith("SCALARS"):
                    break
                vals.extend(lines[i].split())
                i += 1
            out = []
            for k in range(n):
                out.append((float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2])))
            return out
        i += 1
    raise RuntimeError(f"no displacement in {path}")


def nearest_disp(nodes0, udisp, x, y):
    best = 1e300
    ux = uy = 0.0
    for (px, py, _), (dux, duy, _) in zip(nodes0, udisp):
        d2 = (px - x) ** 2 + (py - y) ** 2
        if d2 < best:
            best = d2
            ux, uy = dux, duy
    return ux, uy, math.sqrt(best)


def geom_bin(ny0: float, ang: float) -> str:
    if abs(ang) < 5.0:
        return "horiz"
    if abs(abs(ang) - 90.0) < 5.0:
        return "vert"
    if ny0 > 1e-12:
        return "oblique_up"
    if ny0 < -1e-12:
        return "oblique_down"
    return "oblique"


def main():
    p0 = read_vtk_points(VTK / "Particle_step_000000.vtk")
    p1 = read_vtk_points(VTK / f"Particle_step_{STEP:06d}.vtk")
    assert len(p0) == len(p1) == 112

    dem_u = []
    for i in range(112):
        dem_u.append((p1[i][0] - p0[i][0], p1[i][1] - p0[i][1]))

    nodes0 = read_vtk_points(VTK / "Mesh_step_000000.vtk")
    # Mesh POINTS at step may be deformed; use step0 points + displacement field at break
    udisp = read_vtk_displacement(VTK / f"Mesh_step_{STEP:06d}.vtk")
    assert len(nodes0) == len(udisp)

    with (REP / "ad_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        bonds = list(csv.DictReader(fp))

    rows = []
    for r in bonds:
        aid = int(r["attach"])
        hid = int(r["hop1"])
        x0a, y0a = p0[aid][0], p0[aid][1]
        x0h, y0h = p0[hid][0], p0[hid][1]
        xa, ya = p1[aid][0], p1[aid][1]
        xh, yh = p1[hid][0], p1[hid][1]
        ux_a, uy_a = dem_u[aid]
        ux_h, uy_h = dem_u[hid]

        dx0 = x0h - x0a
        dy0 = y0h - y0a
        L0 = math.hypot(dx0, dy0)
        nx0 = dx0 / L0 if L0 > 0 else 0.0
        ny0 = dy0 / L0 if L0 > 0 else 0.0
        L = math.hypot(xh - xa, yh - ya)
        dL = L - L0

        # relative displacement hop1 - attach
        dux = ux_h - ux_a
        duy = uy_h - uy_a
        du_axial = dux * nx0 + duy * ny0  # >0 means ends separate along bond
        # radial/tangential at hop1 rest
        rh = math.hypot(x0h, y0h)
        if rh < 1e-15:
            erx, ery = 1.0, 0.0
        else:
            erx, ery = x0h / rh, y0h / rh
        etx, ety = -ery, erx
        du_rad = dux * erx + duy * ery
        du_tan = dux * etx + duy * ety

        # who causes compression? project each end motion onto bond axis (from A to H)
        # motion of A along +n increases L; motion of H along +n increases L
        # dL ≈ (u_h - u_a)·n = du_axial
        # contribution of attach motion: -u_a·n (attach moving along +n shortens)
        # contribution of hop1 motion:  +u_h·n
        cont_att = -(ux_a * nx0 + uy_a * ny0)
        cont_h1 = ux_h * nx0 + uy_h * ny0

        # Brazilian expected: uy * sign(y) < 0 (toward midplane)
        br_a = uy_a * (1.0 if y0a >= 0 else -1.0)  # negative => toward midplane
        br_h = uy_h * (1.0 if y0h >= 0 else -1.0)

        fem_ux_a, fem_uy_a, d_a = nearest_disp(nodes0, udisp, x0a, y0a)
        fem_ux_h, fem_uy_h, d_h = nearest_disp(nodes0, udisp, x0h, y0h)
        fem_br_a = fem_uy_a * (1.0 if y0a >= 0 else -1.0)
        fem_br_h = fem_uy_h * (1.0 if y0h >= 0 else -1.0)

        # DEM vs FEM uy mismatch (sign of toward-midplane)
        mis_a = 0
        if abs(br_a) > 1e-16 and abs(fem_br_a) > 1e-16 and br_a * fem_br_a < 0:
            mis_a = 1
        mis_h = 0
        if abs(br_h) > 1e-16 and abs(fem_br_h) > 1e-16 and br_h * fem_br_h < 0:
            mis_h = 1

        ang = f(r.get("ang_x_deg"))
        gbin = geom_bin(ny0, ang)
        mode = r.get("mode", "")
        fn = f(r.get("fn"))
        fout_h1 = f(r.get("fout_h1"))

        # source label for compression
        if dL < -1e-16:
            if cont_att < cont_h1:
                # more negative cont_att means attach contributes more to shortening
                src = "attach_dominated" if cont_att < 0 else "hop1_dominated"
            else:
                src = "hop1_dominated" if cont_h1 < 0 else "attach_dominated"
            # clearer: larger |negative contribution|
            if cont_att <= cont_h1:
                src = "attach_shorten" if cont_att < 0 else "mixed"
            else:
                src = "hop1_shorten" if cont_h1 < 0 else "mixed"
            if cont_att < 0 and cont_h1 < 0:
                src = "both_shorten"
            elif cont_att < 0 and cont_h1 >= 0:
                src = "attach_shorten"
            elif cont_h1 < 0 and cont_att >= 0:
                src = "hop1_shorten"
            else:
                src = "unclear"
        elif dL > 1e-16:
            src = "elongation"
        else:
            src = "zero"

        rows.append({
            "bond": r["bond"],
            "attach": aid,
            "hop1": hid,
            "geom_bin": gbin,
            "mode": mode,
            "ang_x_deg": ang,
            "nx0": nx0,
            "ny0": ny0,
            "L0": L0,
            "L": L,
            "dL": dL,
            "fn": fn,
            "fout_h1": fout_h1,
            "ux_att": ux_a,
            "uy_att": uy_a,
            "ux_h1": ux_h,
            "uy_h1": uy_h,
            "dux": dux,
            "duy": duy,
            "du_axial": du_axial,
            "du_rad": du_rad,
            "du_tan": du_tan,
            "cont_att_axial": cont_att,
            "cont_h1_axial": cont_h1,
            "dL_source": src,
            "br_uy_att": br_a,
            "br_uy_h1": br_h,
            "fem_ux_att": fem_ux_a,
            "fem_uy_att": fem_uy_a,
            "fem_ux_h1": fem_ux_h,
            "fem_uy_h1": fem_uy_h,
            "fem_br_uy_att": fem_br_a,
            "fem_br_uy_h1": fem_br_h,
            "dem_fem_uy_mis_att": mis_a,
            "dem_fem_uy_mis_h1": mis_h,
            "fem_node_dist_att": d_a,
            "fem_node_dist_h1": d_h,
            "y0_att": y0a,
            "y0_h1": y0h,
        })

    fields = list(rows[0].keys())
    with (OUT / "ag_bond_kinematics.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    # group stats
    groups = defaultdict(lambda: defaultdict(float))
    group_n = defaultdict(int)
    src_count = defaultdict(lambda: defaultdict(int))
    mis_count = defaultdict(lambda: {"att": 0, "h1": 0, "n": 0})

    for r in rows:
        k = f"{r['geom_bin']}|{r['mode']}"
        group_n[k] += 1
        for key in ("dL", "du_axial", "du_rad", "du_tan", "fn", "fout_h1",
                    "ux_att", "uy_att", "ux_h1", "uy_h1",
                    "cont_att_axial", "cont_h1_axial",
                    "br_uy_att", "br_uy_h1",
                    "fem_br_uy_att", "fem_br_uy_h1"):
            groups[k][key] += r[key]
        src_count[k][r["dL_source"]] += 1
        mis_count[k]["n"] += 1
        mis_count[k]["att"] += r["dem_fem_uy_mis_att"]
        mis_count[k]["h1"] += r["dem_fem_uy_mis_h1"]

    with (OUT / "ag_group_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow([
            "group", "n", "mean_dL", "mean_du_axial", "mean_du_rad", "mean_du_tan",
            "mean_fn", "mean_fout_h1",
            "mean_uy_att", "mean_uy_h1", "mean_br_uy_att", "mean_br_uy_h1",
            "mean_fem_br_uy_att", "mean_fem_br_uy_h1",
            "mean_cont_att", "mean_cont_h1",
            "n_mis_att", "n_mis_h1", "src_hist",
        ])
        for k in sorted(group_n.keys()):
            n = group_n[k]
            g = groups[k]
            hist = ";".join(f"{s}:{c}" for s, c in sorted(src_count[k].items()))
            w.writerow([
                k, n,
                g["dL"] / n, g["du_axial"] / n, g["du_rad"] / n, g["du_tan"] / n,
                g["fn"] / n, g["fout_h1"] / n,
                g["uy_att"] / n, g["uy_h1"] / n, g["br_uy_att"] / n, g["br_uy_h1"] / n,
                g["fem_br_uy_att"] / n, g["fem_br_uy_h1"] / n,
                g["cont_att_axial"] / n, g["cont_h1_axial"] / n,
                mis_count[k]["att"], mis_count[k]["h1"], hist,
            ])

    # AG1 focus: down compression
    down_comp = [r for r in rows if r["geom_bin"] == "oblique_down" and r["mode"] == "compression"]
    up_ten = [r for r in rows if r["geom_bin"] == "oblique_up" and r["mode"] == "tension"]
    up_comp = [r for r in rows if r["geom_bin"] == "oblique_up" and r["mode"] == "compression"]
    down_ten = [r for r in rows if r["geom_bin"] == "oblique_down" and r["mode"] == "tension"]

    def mean(lst, key):
        return sum(r[key] for r in lst) / len(lst) if lst else 0.0

    def frac_src(lst, name):
        return sum(1 for r in lst if r["dL_source"] == name) / len(lst) if lst else 0.0

    n_mis_dc_a = sum(r["dem_fem_uy_mis_att"] for r in down_comp)
    n_mis_dc_h = sum(r["dem_fem_uy_mis_h1"] for r in down_comp)
    n_mis_ut_a = sum(r["dem_fem_uy_mis_att"] for r in up_ten)
    n_mis_ut_h = sum(r["dem_fem_uy_mis_h1"] for r in up_ten)

    # Consistency with Brazilian FEM: both ends br_uy < 0 (toward midplane)
    dem_br_ok_dc = sum(1 for r in down_comp if r["br_uy_att"] < 0 and r["br_uy_h1"] < 0)
    fem_br_ok_dc = sum(1 for r in down_comp if r["fem_br_uy_att"] < 0 and r["fem_br_uy_h1"] < 0)

    # Verdict logic
    # If DEM uy matches FEM toward-midplane AND cont shows vertical approach → REAL_BR_KINEMATICS
    # If DEM uy mismatches FEM → DEM_FREE_MISMATCH
    mis_rate_dc = (n_mis_dc_a + n_mis_dc_h) / max(1, 2 * len(down_comp))
    mis_rate_ut = (n_mis_ut_a + n_mis_ut_h) / max(1, 2 * len(up_ten))

    dL_dc = mean(down_comp, "dL")
    dL_ut = mean(up_ten, "dL")
    dua_dc = mean(down_comp, "du_axial")
    dua_ut = mean(up_ten, "du_axial")

    if mis_rate_dc > 0.3:
        verdict = "DEM_FREE_KINEMATIC_MISMATCH"
        detail = (
            "DEM uy at down-compression ATTACH/hop1 often disagrees with FEM "
            "toward-midplane field; FREE DEM motion not carrying Brazilian uy."
        )
    elif dL_dc < 0 and dL_ut > 0 and dua_dc < 0 and dua_ut > 0 and mis_rate_dc < 0.15:
        # check if vertical BR explains: cont from uy
        verdict = "REAL_BR_VERTICAL_SELECTIVITY"
        detail = (
            "down-oblique systematically shortens and up-oblique elongates; "
            "DEM uy matches FEM midplane-ward field — direction selectivity "
            "from Brazilian vertical kinematics on oblique geometry."
        )
    elif dL_dc < 0 and dL_ut > 0:
        verdict = "MIXED_BR_AND_DEM_RESPONSE"
        detail = (
            "down compress / up tension ΔL asymmetry exists, but DEM–FEM "
            "uy agreement is only partial; both BR geometry and DEM response contribute."
        )
    else:
        verdict = "UNCLEAR"
        detail = "ΔL asymmetry not cleanly split by up/down groups."

    # refine with attach vs hop1 source on down_comp
    frac_att = frac_src(down_comp, "attach_shorten")
    frac_h1 = frac_src(down_comp, "hop1_shorten")
    frac_both = frac_src(down_comp, "both_shorten")

    with (OUT / "ag_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "value"])
        w.writerow(["source", "AD0_step_32011"])
        w.writerow(["n_down_comp", len(down_comp)])
        w.writerow(["n_up_ten", len(up_ten)])
        w.writerow(["n_up_comp", len(up_comp)])
        w.writerow(["n_down_ten", len(down_ten)])
        w.writerow(["down_comp_mean_dL", dL_dc])
        w.writerow(["up_ten_mean_dL", dL_ut])
        w.writerow(["down_comp_mean_du_axial", dua_dc])
        w.writerow(["up_ten_mean_du_axial", dua_ut])
        w.writerow(["down_comp_mean_uy_att", mean(down_comp, "uy_att")])
        w.writerow(["down_comp_mean_uy_h1", mean(down_comp, "uy_h1")])
        w.writerow(["up_ten_mean_uy_att", mean(up_ten, "uy_att")])
        w.writerow(["up_ten_mean_uy_h1", mean(up_ten, "uy_h1")])
        w.writerow(["down_comp_mean_br_uy_att", mean(down_comp, "br_uy_att")])
        w.writerow(["down_comp_mean_fem_br_uy_att", mean(down_comp, "fem_br_uy_att")])
        w.writerow(["down_comp_frac_attach_shorten", frac_att])
        w.writerow(["down_comp_frac_hop1_shorten", frac_h1])
        w.writerow(["down_comp_frac_both_shorten", frac_both])
        w.writerow(["mis_rate_down_comp", mis_rate_dc])
        w.writerow(["mis_rate_up_ten", mis_rate_ut])
        w.writerow(["dem_br_ok_down_comp", dem_br_ok_dc])
        w.writerow(["fem_br_ok_down_comp", fem_br_ok_dc])
        w.writerow(["verdict", verdict])

    lines = [
        f"verdict={verdict}",
        f"detail={detail}",
        f"down_comp n={len(down_comp)} mean_dL={dL_dc:.4e} mean_du_axial={dua_dc:.4e}",
        f"up_ten   n={len(up_ten)} mean_dL={dL_ut:.4e} mean_du_axial={dua_ut:.4e}",
        f"up_comp  n={len(up_comp)} mean_dL={mean(up_comp,'dL'):.4e}",
        f"down_ten n={len(down_ten)} mean_dL={mean(down_ten,'dL'):.4e}",
        f"down_comp uy_att/h1={mean(down_comp,'uy_att'):.4e}/{mean(down_comp,'uy_h1'):.4e}",
        f"down_comp br_uy DEM/FEM att="
        f"{mean(down_comp,'br_uy_att'):.4e}/{mean(down_comp,'fem_br_uy_att'):.4e}",
        f"down_comp dL source: attach={frac_att:.2f} hop1={frac_h1:.2f} both={frac_both:.2f}",
        f"DEM–FEM uy mismatch rate: down_comp={mis_rate_dc:.2f} up_ten={mis_rate_ut:.2f}",
        f"down_comp both-ends midplane-ward: DEM={dem_br_ok_dc}/{len(down_comp)} "
        f"FEM={fem_br_ok_dc}/{len(down_comp)}",
        "no code/param/topology/packing change; M2 not judged",
    ]
    text = "\n".join(lines) + "\n"
    (OUT / "ag_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
