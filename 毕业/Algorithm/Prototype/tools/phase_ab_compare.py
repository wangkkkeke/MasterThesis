# -*- coding: utf-8 -*-
"""Phase AB: compare AB0/AB1/AB2 gates and kinematics."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Result" / "BR2_Projection_PhaseAB_Compare"
OUT.mkdir(parents=True, exist_ok=True)


def kv(path: Path) -> dict:
    d = {}
    if not path.exists():
        return d
    with path.open(encoding="utf-8", newline="") as fp:
        for row in csv.reader(fp):
            if len(row) >= 2 and row[0] != "metric":
                d[row[0]] = row[1]
    return d


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def main():
    cases = ["AB0", "AB1", "AB2"]
    rows = []
    for c in cases:
        g = kv(ROOT / "Result" / f"BR2_Projection_PhaseAB_{c}" / "report" / "ab_gates.csv")
        rows.append({
            "case": c,
            "load_form": g.get("load_form", ""),
            "F_interface": f(g.get("F_interface")),
            "c01_net": f(g.get("c01_net")),
            "n_comp": int(f(g.get("n_comp"))),
            "n_ten": int(f(g.get("n_ten"))),
            "n_fout_in": int(f(g.get("n_fout_in"))),
            "n_fout_out": int(f(g.get("n_fout_out"))),
            "sum_fout_comp": f(g.get("sum_fout_comp")),
            "sum_fout_ten": f(g.get("sum_fout_ten")),
            "hop1_ux": f(g.get("hop1_ux_out_mean")),
            "hop2_ux": f(g.get("hop2_ux_out_mean")),
            "center_sep": int(f(g.get("center_sep"))),
            "center_app": int(f(g.get("center_app"))),
            "center_fn_mean": f(g.get("center_fn_mean")),
            "AB1_1": int(f(g.get("AB1_1_iface_ge0"))),
            "AB1_2": int(f(g.get("AB1_2_c01_ge0"))),
            "AB1_3": int(f(g.get("AB1_3_hop1_ux_out"))),
            "AB1_4": int(f(g.get("AB1_4_not_comp_cancel"))),
            "AB1_pass": int(f(g.get("AB1_pass"))),
        })

    fields = list(rows[0].keys())
    with (OUT / "ab_compare.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    base = rows[0]
    lines = [
        "Phase AB compare (same Z1 CAP-N' topology; C2 form only)",
        f"AB0 T0: iface={base['F_interface']:.3e} c01={base['c01_net']:.3e} "
        f"comp/ten={base['n_comp']}/{base['n_ten']} center sep/app="
        f"{base['center_sep']}/{base['center_app']}",
    ]
    for r in rows[1:]:
        lines.append(
            f"{r['case']}: iface={r['F_interface']:.3e} c01={r['c01_net']:.3e} "
            f"comp/ten={r['n_comp']}/{r['n_ten']} "
            f"center sep/app={r['center_sep']}/{r['center_app']} "
            f"gates={r['AB1_1']}{r['AB1_2']}{r['AB1_3']}{r['AB1_4']} "
            f"pass={r['AB1_pass']}"
        )
    ab1 = rows[1]
    ab2 = rows[2]
    if ab1["AB1_pass"]:
        verdict = "AB1_PASS"
        detail = "C2 outward clamp flips kinematics chain"
    elif ab2["c01_net"] >= 0 and ab2["center_sep"] > ab2["center_app"]:
        verdict = "AB2_PASS_AB1_FAIL"
        detail = "distribution (T1) recovers c01; clamp alone not enough"
    elif ab1["c01_net"] > base["c01_net"] and ab1["F_interface"] > base["F_interface"]:
        verdict = "AB_PARTIAL_C2_INSUFFICIENT"
        detail = (
            "clamp raises iface and slightly improves c01 but still NET_IN; "
            "C2-only boundary fix insufficient (spring+network remain)"
        )
    else:
        verdict = "AB_FAIL_C2_FORM"
        detail = "neither clamp nor redistribute flips c01 to non-negative"

    # refine
    if ab1["c01_net"] < 0 and ab2["c01_net"] < 0:
        if ab2["center_sep"] > base["center_sep"] and ab2["n_ten"] > ab2["n_comp"]:
            verdict = "AB_PARTIAL_KINEMATIC_HINT"
            detail = (
                "AB1/AB2 c01 still NET_IN. AB2 flips bond-count to tension-majority "
                "and raises center sep, but magnitude still compression-dominated. "
                "C2 form alone cannot clear +22.7 -> -214 breakpoint."
            )
        else:
            verdict = "AB_FAIL_C2_FORM"
            detail = "C2 clamp/redistribute do not restore outward chain"

    lines.append(f"verdict={verdict}")
    lines.append(f"detail={detail}")
    lines.append("no packing/kn/topology/Proxy/M2")
    text = "\n".join(lines) + "\n"
    (OUT / "ab_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
