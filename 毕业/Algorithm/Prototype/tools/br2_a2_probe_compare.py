#!/usr/bin/env python3
"""
BR2 Physical Validation — A2 postprocess (ADR016 untouched).

Compare on the same probe path:
  - Line-load family: Hondros diameter formula with small arc α_line
  - Uniform-arc family: same formula with α = THETA_C (default 25°)

Does NOT claim penalty contact equals either distribution (see A4).

Usage (from Prototype/):
  python tools/br2_a2_probe_compare.py
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RD = 0.050
THICKNESS = 0.005
THETA_C_DEG = 25.0
ALPHA_UNIFORM = math.radians(THETA_C_DEG)
# Near-line reference in the same Hondros family (not a separate BVP).
ALPHA_LINE = math.radians(0.5)


def hondros_diameter(P: float, y: float, alpha: float) -> tuple[float, float]:
    """Hondros stresses on loading diameter (x=0), finite arc half-angle alpha.

    Same structure as driver_br2_elastic.c::hondros_on_diameter, but without
    collapsing all y to center values when alpha is small.
    """
    R = RD
    tck = THICKNESS
    lim_xx = P / (math.pi * R * tck)  # = 2P/(pi D t)
    lim_yy = -3.0 * P / (math.pi * R * tck)  # = -6P/(pi D t)
    if alpha < 1.0e-12:
        return lim_xx, lim_yy
    eta = y / R
    eta2 = eta * eta
    eta4 = eta2 * eta2
    if abs(1.0 - eta2) < 1.0e-10 or abs(eta) > 0.999:
        return lim_xx, lim_yy
    s2a = math.sin(2.0 * alpha)
    c2a = math.cos(2.0 * alpha)
    denom = 1.0 - 2.0 * eta2 * c2a + eta4
    if abs(denom) < 1.0e-30:
        return lim_xx, lim_yy
    term = (1.0 - eta2) * s2a / denom
    # clamp atan argument region
    tan_a = math.tan(alpha)
    arg = ((1.0 + eta2) / (1.0 - eta2)) * tan_a
    at = math.atan(arg)
    pref = P / (math.pi * R * tck * alpha)
    sxx = pref * (term + at)
    syy = -pref * (term - at)
    return sxx, syy


def line_center(P: float) -> tuple[float, float]:
    """Classical line-load center stresses (A1 baseline formulas)."""
    D = 2.0 * RD
    sxx = 2.0 * P / (math.pi * D * THICKNESS)
    syy = -6.0 * P / (math.pi * D * THICKNESS)
    return sxx, syy


def read_p(center_csv: Path) -> float:
    rows = list(csv.DictReader(center_csv.open(newline="")))
    if not rows:
        raise SystemExit(f"empty {center_csv}")
    return float(rows[-1]["P"])


def enrich_probe(src: Path, dst: Path, P: float) -> None:
    rows = list(csv.DictReader(src.open(newline="")))
    if not rows:
        raise SystemExit(f"empty {src}")
    fieldnames = [
        "distance",
        "y_over_R",
        "sigma_xx",
        "sigma_yy",
        "sigma_xx_line",
        "sigma_yy_line",
        "sigma_xx_uniform",
        "sigma_yy_uniform",
        "sigma_xx_line_center",
        "sigma_yy_line_center",
        "n_tet",
        "x_probe",
        "z_probe",
        "P",
        "alpha_line_deg",
        "alpha_uniform_deg",
        "note",
    ]
    note = (
        "A2.1: FEM + Hondros-family line(alpha=0.5deg) + uniform(alpha=25deg); "
        "line_center=classic 2P/(piDt),-6P/(piDt) (constant markers). "
        "Prefer A1 x=0 probes for quantitative plots."
    )
    sxx_c, syy_c = line_center(P)
    out = []
    for r in rows:
        y = float(r["distance"])
        sxx_l, syy_l = hondros_diameter(P, y, ALPHA_LINE)
        sxx_u, syy_u = hondros_diameter(P, y, ALPHA_UNIFORM)
        out.append(
            {
                "distance": r["distance"],
                "y_over_R": r["y_over_R"],
                "sigma_xx": r["sigma_xx"],
                "sigma_yy": r["sigma_yy"],
                "sigma_xx_line": f"{sxx_l:.8e}",
                "sigma_yy_line": f"{syy_l:.8e}",
                "sigma_xx_uniform": f"{sxx_u:.8e}",
                "sigma_yy_uniform": f"{syy_u:.8e}",
                "sigma_xx_line_center": f"{sxx_c:.8e}",
                "sigma_yy_line_center": f"{syy_c:.8e}",
                "n_tet": r.get("n_tet", ""),
                "x_probe": r.get("x_probe", ""),
                "z_probe": r.get("z_probe", ""),
                "P": f"{P:.8e}",
                "alpha_line_deg": "0.5",
                "alpha_uniform_deg": f"{THETA_C_DEG}",
                "note": note,
            }
        )
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(out)
    print(f"[A2] wrote {dst}")


def write_a1_diameter_analytic(P: float, dst: Path) -> None:
    """A1 has no probe CSV yet; write analytic-only diameter table + center markers."""
    fieldnames = [
        "distance",
        "y_over_R",
        "sigma_xx_line",
        "sigma_yy_line",
        "sigma_xx_uniform",
        "sigma_yy_uniform",
        "sigma_xx_line_center",
        "sigma_yy_line_center",
        "P",
        "alpha_line_deg",
        "alpha_uniform_deg",
        "note",
    ]
    sxx_c, syy_c = line_center(P)
    note = (
        "A2 analytic-only for A1 (no FEM probe file in archive). "
        "line=alpha=0.5deg Hondros family; uniform=alpha=25deg; "
        "line_center=classic 2P/(piDt), -6P/(piDt)."
    )
    rows = []
    n = 41
    for i in range(n):
        y = -0.95 * RD + (1.90 * RD) * (i / (n - 1))
        sxx_l, syy_l = hondros_diameter(P, y, ALPHA_LINE)
        sxx_u, syy_u = hondros_diameter(P, y, ALPHA_UNIFORM)
        rows.append(
            {
                "distance": f"{y:.8e}",
                "y_over_R": f"{y / RD:.8e}",
                "sigma_xx_line": f"{sxx_l:.8e}",
                "sigma_yy_line": f"{syy_l:.8e}",
                "sigma_xx_uniform": f"{sxx_u:.8e}",
                "sigma_yy_uniform": f"{syy_u:.8e}",
                "sigma_xx_line_center": f"{sxx_c:.8e}",
                "sigma_yy_line_center": f"{syy_c:.8e}",
                "P": f"{P:.8e}",
                "alpha_line_deg": "0.5",
                "alpha_uniform_deg": f"{THETA_C_DEG}",
                "note": note,
            }
        )
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"[A2] wrote {dst}")


def summarize(path: Path) -> None:
    rows = list(csv.DictReader(path.open(newline="")))
    mid = [r for r in rows if abs(float(r["y_over_R"])) < 0.05]
    if not mid:
        return
    r = mid[len(mid) // 2]

    def f(k):
        return float(r[k]) if k in r and r[k] != "" else float("nan")

    print(
        f"  mid y/R={float(r['y_over_R']):.3f}: "
        f"line_xx={f('sigma_xx_line'):.3e} "
        f"unif_xx={f('sigma_xx_uniform'):.3e} "
        f"ratio_u/l={f('sigma_xx_uniform')/(abs(f('sigma_xx_line'))+1e-30):.3f}"
    )
    if "sigma_xx" in r and r["sigma_xx"] != "":
        print(
            f"           FEM_xx={f('sigma_xx'):.3e} "
            f"(magnitude compare primary on A1 after probe re-run)"
        )


def main() -> None:
    os.chdir(ROOT)
    # BR2 symbiotic probes (corridor; qualitative / relative only)
    p_br2 = read_p(ROOT / "Result/BR2/monitor/CenterStress.csv")
    print(f"[A2] BR2 P={p_br2:.6e}")
    for name in ("probe_mid", "probe_surface"):
        src = ROOT / f"Result/BR2/monitor/{name}.csv"
        dst = ROOT / f"Result/BR2/monitor/{name}_A2.csv"
        if src.is_file():
            enrich_probe(src, dst, p_br2)
            summarize(dst)

    # A1: prefer real FEM diameter probes (A2.1); else analytic-only table
    p_a1 = read_p(ROOT / "Result/BR2_A1/monitor/CenterStress.csv")
    print(f"[A2] A1 P={p_a1:.6e}")
    a1_has_fem_probe = False
    for name in ("probe_mid", "probe_surface"):
        src = ROOT / f"Result/BR2_A1/monitor/{name}.csv"
        dst = ROOT / f"Result/BR2_A1/monitor/{name}_A2.csv"
        if src.is_file():
            enrich_probe(src, dst, p_a1)
            summarize(dst)
            a1_has_fem_probe = True
    if not a1_has_fem_probe:
        write_a1_diameter_analytic(
            p_a1, ROOT / "Result/BR2_A1/monitor/diameter_A2_analytic.csv"
        )
        print("[A2] WARN: A1 probe_*.csv missing — analytic-only table written (A2.1 pending)")
    else:
        sxx_c, syy_c = line_center(p_a1)
        sxx_u0, _ = hondros_diameter(p_a1, 0.0, ALPHA_UNIFORM)
        sxx_l0, _ = hondros_diameter(p_a1, 0.0, ALPHA_LINE)
        print(
            f"  A1 center markers: classic_line xx={sxx_c:.3e} | "
            f"alpha0.5 xx={sxx_l0:.3e} | alpha25 xx={sxx_u0:.3e}"
        )

    readme = ROOT / "Result/BR2/monitor/A2_README.txt"
    # keep existing README if present; refresh short pointer
    print("[A2] done. Prefer Result/BR2_A1/monitor/probe_*_A2.csv for A2.1 plots.")


if __name__ == "__main__":
    main()
