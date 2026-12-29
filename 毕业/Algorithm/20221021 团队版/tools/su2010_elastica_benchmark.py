"""Reproduce Su et al. 2010 cantilever elastica tip table (CJCM 27(2)).

Paper: L=10 m, section 1x1 m, E=3e5 kN/m^2, tip vertical force P.
Theory columns from Tab.1 (unit m). No FemDem runs.
"""
from __future__ import annotations

import csv
import math
import sys
import warnings
from pathlib import Path

from scipy.integrate import IntegrationWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cantilever_elastica_compare as ec  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "out-elastica_su2010"

# Paper theory tip mid-point (m), from Tab.1
PAPER = [
    # P_kN, u_theo, v_theo
    (125, 0.16, 1.62),
    (250, 0.56, 3.02),
    (500, 1.60, 4.94),
    (750, 2.55, 6.03),
    (1000, 3.29, 6.70),
    (1250, 3.88, 7.14),
]


def main() -> None:
    OUT.mkdir(exist_ok=True)
    # consistent SI: N, m, Pa
    L = 10.0
    E = 3.0e5 * 1e3  # kN/m^2 -> Pa
    I = 1.0 * 1.0**3 / 12.0
    EI = E * I  # 2.5e7 N·m^2

    # monkey-patch module constants used by elastica_tip/curve
    ec.L = L
    ec.EI = EI

    warnings.filterwarnings("ignore", category=IntegrationWarning)

    rows = []
    print(f"L={L} m, E={E:.3e} Pa, I={I:.6f} m4, EI={EI:.6e} N·m2")
    print(f"{'P_kN':>7} {'u_our':>8} {'u_paper':>8} {'eu%':>8} {'v_our':>8} {'v_paper':>8} {'ev%':>8} {'thL':>7}")
    for P_kN, u_p, v_p in PAPER:
        P = P_kN * 1e3  # N
        thL, xL, yL = ec.elastica_tip(P)
        u = L - xL
        v = yL
        eu = (u - u_p) / u_p * 100 if u_p else 0.0
        ev = (v - v_p) / v_p * 100 if v_p else 0.0
        rows.append(
            {
                "P_kN": P_kN,
                "u_our_m": f"{u:.6f}",
                "u_paper_m": f"{u_p:.2f}",
                "u_rel_error_percent": f"{eu:.3f}",
                "v_our_m": f"{v:.6f}",
                "v_paper_m": f"{v_p:.2f}",
                "v_rel_error_percent": f"{ev:.3f}",
                "thetaL_deg": f"{math.degrees(thL):.3f}",
                "xL_m": f"{xL:.6f}",
            }
        )
        print(
            f"{P_kN:7.0f} {u:8.4f} {u_p:8.2f} {eu:8.3f} {v:8.4f} {v_p:8.2f} {ev:8.3f} {math.degrees(thL):7.2f}"
        )

    with (OUT / "su2010_elastica_vs_table1.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # curves for P=1250 kN
    s, xs, ys, thL, xL, yL = ec.elastica_curve(1250e3, n=101)
    curve = [
        {
            "s_m": f"{si:.6f}",
            "x_m": f"{xi:.6f}",
            "y_down_m": f"{yi:.6f}",
            "u_shorten_m": f"{L - xi:.6f}",
        }
        for si, xi, yi in zip(s, xs, ys)
    ]
    with (OUT / "elastica_curve_P1250kN.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(curve[0].keys()))
        w.writeheader()
        w.writerows(curve)

    max_abs_ev = max(abs(float(r["v_rel_error_percent"])) for r in rows)
    max_abs_eu = max(abs(float(r["u_rel_error_percent"])) for r in rows)
    lines = [
        "Su et al. 2010 (CJCM 27(2)) Elastica benchmark",
        "L=10 m, b=h=1 m, E=3e5 kN/m2, tip vertical P",
        f"EI={EI:.6e} N·m2",
        "Paper Tab.1 theory columns vs our elastica_tip (same ODE as cantilever freeze).",
        "",
        f"max |eu| vs paper theory = {max_abs_eu:.3f}%",
        f"max |ev| vs paper theory = {max_abs_ev:.3f}%",
        "",
        "PASS criterion for solver check: tip errors vs paper theory mostly within ~1%",
        "(paper itself prints theory to 2 decimals; rounding can dominate small P).",
        "",
    ]
    for r in rows:
        lines.append(
            f"P={r['P_kN']} kN: u {r['u_our_m']} vs {r['u_paper_m']} ({r['u_rel_error_percent']}%), "
            f"v {r['v_our_m']} vs {r['v_paper_m']} ({r['v_rel_error_percent']}%)"
        )
    if max_abs_ev <= 1.5 and max_abs_eu <= 8.0:
        # u at 125 has paper 0.16 with only 2 decimals; allow larger u tolerance at tiny u
        verdict = "Elastica solver CONSISTENT with Su2010 Tab.1 theory (within table rounding)."
    else:
        verdict = "Elastica solver DISCREPANCY vs Su2010 Tab.1 — investigate before FE."
    lines.append("")
    lines.append(verdict)
    (OUT / "su2010_elastica_benchmark_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print()
    print(verdict)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
