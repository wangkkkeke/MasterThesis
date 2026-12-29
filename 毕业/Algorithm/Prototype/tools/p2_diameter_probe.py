#!/usr/bin/env python3
"""
P2 geometric diameter stress probes from stress VTK (FEM cell Voigt).

Important geometry fact:
  disc center (0,0) lies in DEM void → no FEM tet; pure 'center probe' is
  either VOID or nearest FEM on either band side.

Outputs under Result/BR2_G0_P2_Compare/:
  diameter_profile_a{10,20,25}.csv
  center_probe_summary.csv
  diameter_profile_a20.png (if matplotlib)
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "Result"
OUT = ROOT / "BR2_G0_P2_Compare"
RD = 0.050
BAND_HALF = 0.0125
SPACING = 0.005
THICKNESS = 0.005
# FEM-side probes near DEM band (not DEM void x=0)
X_PROBE_L = -(BAND_HALF + SPACING)  # -0.0175
X_PROBE_R = +(BAND_HALF + SPACING)  # +0.0175
Z_MID = 0.5 * THICKNESS
Y_BINS = 41
# tol for binning tet centroids onto diameter stations
X_TOL = 0.75 * SPACING  # 0.00375
Y_TOL = 0.6 * SPACING
Z_TOL = THICKNESS  # full thickness layer allowed

CASES = {
    10: ("BR2_G0_P2_a10", math.radians(10)),
    20: ("BR2_G0_P2_a20", math.radians(20)),
    25: ("BR2_G0_P2_a25", math.radians(25)),
}

# elastic VTK frames from p2_closure (or defaults)
DEFAULT_STEPS = {10: 54000, 20: 66000, 25: 66000}


def parse_stress_vtk(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0

    def want(prefix):
        nonlocal i
        while i < len(text) and not text[i].startswith(prefix):
            i += 1
        if i >= len(text):
            raise RuntimeError(f"{path}: missing {prefix}")
        return text[i]

    want("POINTS")
    n_pts = int(text[i].split()[1])
    i += 1
    pts = []
    while len(pts) < n_pts:
        parts = text[i].split()
        for k in range(0, len(parts), 3):
            if len(pts) >= n_pts:
                break
            pts.append((float(parts[k]), float(parts[k + 1]), float(parts[k + 2])))
        i += 1

    want("CELLS")
    n_cells = int(text[i].split()[1])
    i += 1
    cells = []
    for _ in range(n_cells):
        a = list(map(int, text[i].split()))
        # 4 n1 n2 n3 n4
        cells.append(tuple(a[1:5]))
        i += 1

    # skip CELL_TYPES
    want("CELL_TYPES")
    i += 1 + n_cells

    def read_scalar(name):
        nonlocal i
        while i < len(text) and not (
            text[i].startswith("SCALARS") and name in text[i]
        ):
            i += 1
        if i >= len(text):
            raise RuntimeError(f"missing scalar {name}")
        i += 1  # SCALARS
        if text[i].startswith("LOOKUP"):
            i += 1
        vals = []
        while len(vals) < n_cells:
            parts = text[i].split()
            for p in parts:
                vals.append(float(p) if name.startswith("sigma") else int(float(p)))
                if len(vals) >= n_cells:
                    break
            i += 1
        return vals

    # physical_id optional
    sxx = read_scalar("sigma_xx")
    syy = read_scalar("sigma_yy")
    # sxy optional
    return pts, cells, sxx, syy


def tet_centroids(pts, cells, sxx, syy):
    out = []
    for t, (n1, n2, n3, n4) in enumerate(cells):
        x = 0.25 * (pts[n1][0] + pts[n2][0] + pts[n3][0] + pts[n4][0])
        y = 0.25 * (pts[n1][1] + pts[n2][1] + pts[n3][1] + pts[n4][1])
        z = 0.25 * (pts[n1][2] + pts[n2][2] + pts[n3][2] + pts[n4][2])
        out.append((x, y, z, sxx[t], syy[t]))
    return out


def hondros_on_diameter(P, y, alpha):
    """Match driver_br2_fracture.c finite-arc Hondros on loading diameter."""
    R = RD
    tck = THICKNESS
    lim_xx = P / (math.pi * R * tck)
    lim_yy = -3.0 * P / (math.pi * R * tck)
    if alpha < 1e-8:
        return lim_xx, lim_yy
    eta = y / R
    eta2 = eta * eta
    eta4 = eta2 * eta2
    if abs(1.0 - eta2) < 1e-10 or abs(eta) > 0.999:
        return lim_xx, lim_yy
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    if abs(denom) < 1e-30:
        return lim_xx, lim_yy
    term = (1.0 - eta2) * s2a / denom
    at = math.atan(((1.0 + eta2) / (1.0 - eta2)) * math.tan(alpha))
    pref = P / (math.pi * R * tck * alpha)
    sxx = pref * (term + at)
    syy = -pref * (term - at)
    return sxx, syy


def load_P_at_step(case_dir: Path, step: int) -> float:
    p = case_dir / "monitor" / "CenterStress.csv"
    if not p.exists():
        return 0.0
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    # nearest step
    best = min(rows, key=lambda r: abs(int(r["step"]) - step))
    return float(best["P"])


def load_elastic_step(case_dir: Path, alpha: int) -> int:
    sum_path = OUT / "p2_closure_summary.csv"
    if sum_path.exists():
        for r in csv.DictReader(open(sum_path, encoding="utf-8")):
            if int(r["alpha_deg"]) == alpha and r.get("elastic_step"):
                return int(float(r["elastic_step"]))
    return DEFAULT_STEPS[alpha]


def sample_station(cents, xq, yq, zq, x_tol, y_tol, z_tol):
    sx = sy = 0.0
    n = 0
    for x, y, z, sxx, syy in cents:
        if abs(x - xq) > x_tol:
            continue
        if abs(y - yq) > y_tol:
            continue
        if abs(z - zq) > z_tol:
            continue
        sx += sxx
        sy += syy
        n += 1
    if n == 0:
        return None
    return sx / n, sy / n, n


def nearest_tet(cents, xq, yq, zq):
    best = None
    best_d = 1e99
    for x, y, z, sxx, syy in cents:
        d = (x - xq) ** 2 + (y - yq) ** 2 + (z - zq) ** 2
        if d < best_d:
            best_d = d
            best = (x, y, z, sxx, syy, math.sqrt(d))
    return best


def diameter_profile(cents, xq, P, alpha_rad):
    rows = []
    for i in range(Y_BINS):
        y = -0.95 * RD + (1.90 * RD) * (i / (Y_BINS - 1))
        samp = sample_station(cents, xq, y, Z_MID, X_TOL, Y_TOL, Z_TOL)
        sxx_a, syy_a = hondros_on_diameter(P, y, alpha_rad)
        if samp is None:
            rows.append(
                {
                    "y": f"{y:.8e}",
                    "y_over_R": f"{y / RD:.8e}",
                    "sigma_xx_fem": "",
                    "sigma_yy_fem": "",
                    "sigma_xx_hondros": f"{sxx_a:.8e}",
                    "sigma_yy_hondros": f"{syy_a:.8e}",
                    "n_tet": 0,
                    "x_probe": f"{xq:.8e}",
                    "status": "NO_FEM",
                }
            )
        else:
            sxx_f, syy_f, n = samp
            rows.append(
                {
                    "y": f"{y:.8e}",
                    "y_over_R": f"{y / RD:.8e}",
                    "sigma_xx_fem": f"{sxx_f:.8e}",
                    "sigma_yy_fem": f"{syy_f:.8e}",
                    "sigma_xx_hondros": f"{sxx_a:.8e}",
                    "sigma_yy_hondros": f"{syy_a:.8e}",
                    "n_tet": n,
                    "x_probe": f"{xq:.8e}",
                    "status": "OK",
                }
            )
    return rows


def center_probe_report(cents, P, alpha_rad, alpha_deg, case_name, step):
    """Geometric center (0,0) is DEM void — diagnose nearest FEM."""
    sxx_a, syy_a = hondros_on_diameter(P, 0.0, alpha_rad)
    # void check: any tet within small ball around (0,0,Z_MID)?
    near0 = sample_station(cents, 0.0, 0.0, Z_MID, 0.5 * SPACING, 0.5 * SPACING, Z_TOL)
    left = sample_station(
        cents, X_PROBE_L, 0.0, Z_MID, X_TOL, Y_TOL, Z_TOL
    )
    right = sample_station(
        cents, X_PROBE_R, 0.0, Z_MID, X_TOL, Y_TOL, Z_TOL
    )
    nearest = nearest_tet(cents, 0.0, 0.0, Z_MID)

    def pack(side, samp):
        if not samp:
            return {
                f"{side}_sxx": "",
                f"{side}_syy": "",
                f"{side}_n": 0,
                f"{side}_status": "NO_FEM",
            }
        sxx, syy, n = samp
        return {
            f"{side}_sxx": f"{sxx:.8e}",
            f"{side}_syy": f"{syy:.8e}",
            f"{side}_n": n,
            f"{side}_status": "OK",
            f"{side}_sxx_sign": "tension+" if sxx > 0 else "compression-",
        }

    rec = {
        "alpha_deg": alpha_deg,
        "case": case_name,
        "step": step,
        "P": f"{P:.8e}",
        "geo_center": "(0,0)",
        "geo_center_status": "DEM_VOID" if near0 is None else "HAS_FEM",
        "hondros_center_sxx": f"{sxx_a:.8e}",
        "hondros_center_syy": f"{syy_a:.8e}",
        "hondros_sxx_sign": "tension+" if sxx_a > 0 else "compression-",
        "x_probe_L": f"{X_PROBE_L:.8e}",
        "x_probe_R": f"{X_PROBE_R:.8e}",
    }
    rec.update(pack("bandL_y0", left))
    rec.update(pack("bandR_y0", right))
    if nearest:
        rec.update(
            {
                "nearest_tet_x": f"{nearest[0]:.8e}",
                "nearest_tet_y": f"{nearest[1]:.8e}",
                "nearest_tet_z": f"{nearest[2]:.8e}",
                "nearest_tet_sxx": f"{nearest[3]:.8e}",
                "nearest_tet_syy": f"{nearest[4]:.8e}",
                "nearest_tet_dist": f"{nearest[5]:.8e}",
                "nearest_sxx_sign": (
                    "tension+" if nearest[3] > 0 else "compression-"
                ),
            }
        )
    # dual-side center proxy: average of L/R at y=0 if both exist
    if left and right:
        sxx = 0.5 * (left[0] + right[0])
        syy = 0.5 * (left[1] + right[1])
        rec["midplane_LR_avg_sxx"] = f"{sxx:.8e}"
        rec["midplane_LR_avg_syy"] = f"{syy:.8e}"
        rec["midplane_LR_avg_sxx_sign"] = (
            "tension+" if sxx > 0 else "compression-"
        )
        rec["sign_vs_hondros_sxx"] = (
            "SAME" if (sxx > 0) == (sxx_a > 0) else "OPPOSITE"
        )
    return rec


def write_csv(path: Path, rows):
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    centers = []
    for alpha, (cname, alpha_rad) in CASES.items():
        case = ROOT / cname
        step = load_elastic_step(case, alpha)
        vtk = case / "vtk" / f"stress_step_{step:06d}.vtk"
        if not vtk.exists():
            # fallback nearest stress file
            candidates = sorted(case.glob("vtk/stress_step_*.vtk"))
            if not candidates:
                print("SKIP no stress vtk", case)
                continue
            # pick closest step number
            def step_of(p):
                return int(p.stem.split("_")[-1])

            vtk = min(candidates, key=lambda p: abs(step_of(p) - step))
            step = step_of(vtk)
        print("parse", vtk)
        pts, cells, sxx, syy = parse_stress_vtk(vtk)
        cents = tet_centroids(pts, cells, sxx, syy)
        P = load_P_at_step(case, step)

        # profiles: left-band, right-band, and void centerline (likely NO_FEM)
        for side, xq in (("bandL", X_PROBE_L), ("bandR", X_PROBE_R), ("centerline", 0.0)):
            rows = diameter_profile(cents, xq, P, alpha_rad)
            for r in rows:
                r["alpha_deg"] = alpha
                r["side"] = side
                r["step"] = step
                r["P"] = f"{P:.8e}"
            write_csv(OUT / f"diameter_profile_a{alpha}_{side}.csv", rows)

        # combined for plotting: use band-side average when both OK
        comb = []
        Lrows = diameter_profile(cents, X_PROBE_L, P, alpha_rad)
        Rrows = diameter_profile(cents, X_PROBE_R, P, alpha_rad)
        for L, R in zip(Lrows, Rrows):
            y = float(L["y"])
            sxx_a = float(L["sigma_xx_hondros"])
            syy_a = float(L["sigma_yy_hondros"])
            if L["status"] == "OK" and R["status"] == "OK":
                sxx_f = 0.5 * (float(L["sigma_xx_fem"]) + float(R["sigma_xx_fem"]))
                syy_f = 0.5 * (float(L["sigma_yy_fem"]) + float(R["sigma_yy_fem"]))
                st = "LR_AVG"
                n = int(L["n_tet"]) + int(R["n_tet"])
            elif L["status"] == "OK":
                sxx_f, syy_f, st, n = float(L["sigma_xx_fem"]), float(L["sigma_yy_fem"]), "L_ONLY", int(L["n_tet"])
            elif R["status"] == "OK":
                sxx_f, syy_f, st, n = float(R["sigma_xx_fem"]), float(R["sigma_yy_fem"]), "R_ONLY", int(R["n_tet"])
            else:
                sxx_f, syy_f, st, n = float("nan"), float("nan"), "NO_FEM", 0
            comb.append(
                {
                    "alpha_deg": alpha,
                    "step": step,
                    "P": f"{P:.8e}",
                    "y": f"{y:.8e}",
                    "y_over_R": f"{y / RD:.8e}",
                    "sigma_xx_fem_LRproxy": f"{sxx_f:.8e}" if n else "",
                    "sigma_yy_fem_LRproxy": f"{syy_f:.8e}" if n else "",
                    "sigma_xx_hondros": f"{sxx_a:.8e}",
                    "sigma_yy_hondros": f"{syy_a:.8e}",
                    "n_tet": n,
                    "status": st,
                    "sxx_sign_fem": (
                        ""
                        if not n
                        else ("tension+" if sxx_f > 0 else "compression-")
                    ),
                    "sxx_sign_hondros": "tension+" if sxx_a > 0 else "compression-",
                    "sxx_sign_match": (
                        ""
                        if not n
                        else ("SAME" if (sxx_f > 0) == (sxx_a > 0) else "OPPOSITE")
                    ),
                }
            )
        write_csv(OUT / f"diameter_profile_a{alpha}_LRproxy.csv", comb)

        centers.append(
            center_probe_report(cents, P, alpha_rad, alpha, cname, step)
        )
        print(
            f"a{alpha} step={step} P={P:.3e} geo_center=DEM_VOID "
            f"LR_avg_sxx={centers[-1].get('midplane_LR_avg_sxx')} "
            f"vs Hondros {centers[-1].get('hondros_center_sxx')} "
            f"sign={centers[-1].get('sign_vs_hondros_sxx')}"
        )

    write_csv(OUT / "center_probe_summary.csv", centers)

    # plot a20
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for alpha in (10, 20, 25):
            p = OUT / f"diameter_profile_a{alpha}_LRproxy.csv"
            if not p.exists():
                continue
            rows = list(csv.DictReader(open(p, encoding="utf-8")))
            ys, fxx, hxx = [], [], []
            for r in rows:
                if r["status"] == "NO_FEM":
                    continue
                ys.append(float(r["y_over_R"]))
                fxx.append(float(r["sigma_xx_fem_LRproxy"]))
                hxx.append(float(r["sigma_xx_hondros"]))
            fig, ax = plt.subplots(figsize=(5.5, 4.2))
            ax.plot(fxx, ys, "o-", ms=3, label="FEM LR-proxy")
            ax.plot(hxx, ys, "--", label="Hondros diameter")
            ax.axhline(0.0, color="k", lw=0.6, alpha=0.4)
            ax.axvline(0.0, color="k", lw=0.6, alpha=0.4)
            ax.set_xlabel("sigma_xx")
            ax.set_ylabel("y / R")
            ax.set_title(f"P2 a{alpha} diameter σxx (LR-proxy vs Hondros)")
            ax.legend(fontsize=8)
            ax.grid(True, alpha=0.3)
            fig.tight_layout()
            fig.savefig(OUT / f"diameter_sxx_a{alpha}.png", dpi=140)
            plt.close(fig)
        print("plots OK")
    except Exception as e:
        print("plot skip", e)

    # short readme notes
    with open(OUT / "probe_definition.txt", "w", encoding="utf-8") as f:
        f.write(
            "Geometric center (0,0) of BR2 disc lies in DEM void (Physical 2).\n"
            "Therefore a pure FEM 'center Hondros point' does not exist in-mesh.\n"
            "Center probes:\n"
            "  geo_center_status = DEM_VOID | HAS_FEM\n"
            "  bandL/R_y0: FEM box average at x=±(BAND_HALF+SPACING), y=0\n"
            "  midplane_LR_avg: 0.5*(L+R) at y=0  (midplane proxy for center)\n"
            "  nearest_tet_*: closest FEM tet centroid to (0,0)\n"
            "Diameter profile:\n"
            "  y in [-0.95R, 0.95R], stations=41\n"
            "  sides: centerline(x=0), bandL, bandR, LRproxy=avg(L,R)\n"
            "Hondros: finite-arc formula on loading diameter (same as driver).\n"
        )
    print("OUT", OUT)


if __name__ == "__main__":
    main()
