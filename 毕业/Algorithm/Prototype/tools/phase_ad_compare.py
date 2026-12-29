# -*- coding: utf-8 -*-
"""Phase AD compare AD0/AD1/AD2."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Result" / "BR2_Projection_PhaseAD_Compare"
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
    rows = []
    for c in ("AD0", "AD1", "AD2"):
        g = kv(ROOT / "Result" / f"BR2_Projection_PhaseAD_{c}" / "report" / "ad_gates.csv")
        rows.append({
            "case": c,
            "joint_mode": g.get("load_form", ""),
            "F_interface": f(g.get("F_interface")),
            "c01_net": f(g.get("c01_net")),
            "n_comp": int(f(g.get("n_comp"))),
            "n_ten": int(f(g.get("n_ten"))),
            "hop1_ux": f(g.get("hop1_ux_out_mean")),
            "hop2_ux": f(g.get("hop2_ux_out_mean")),
            "center_ux": f(g.get("center_ux_out_mean")),
            "center_sep": int(f(g.get("center_sep"))),
            "center_app": int(f(g.get("center_app"))),
            "AD_1": int(f(g.get("AD_1_iface_gt0"))),
            "AD_2": int(f(g.get("AD_2_c01_gt0"))),
            "AD_3": int(f(g.get("AD_3_hop1_ux_out"))),
            "AD_4": int(f(g.get("AD_4_hop2_ux_out"))),
            "AD_5": int(f(g.get("AD_5_center_ux_out"))),
            "AD_pass": int(f(g.get("AD_pass"))),
        })

    with (OUT / "ad_compare.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    ad0, ad1, ad2 = rows
    lines = [
        "Phase AD compare (joint C2+spring BOUNDARY_STATE; topology frozen)",
        f"AD0: iface={ad0['F_interface']:.3e} c01={ad0['c01_net']:.3e} "
        f"comp/ten={ad0['n_comp']}/{ad0['n_ten']} sep/app={ad0['center_sep']}/{ad0['center_app']}",
        f"AD1: iface={ad1['F_interface']:.3e} c01={ad1['c01_net']:.3e} "
        f"comp/ten={ad1['n_comp']}/{ad1['n_ten']} sep/app={ad1['center_sep']}/{ad1['center_app']} "
        f"pass={ad1['AD_pass']}",
        f"AD2: iface={ad2['F_interface']:.3e} c01={ad2['c01_net']:.3e} "
        f"comp/ten={ad2['n_comp']}/{ad2['n_ten']} sep/app={ad2['center_sep']}/{ad2['center_app']} "
        f"uxc={ad2['center_ux']:.3e} pass={ad2['AD_pass']}",
    ]
    if ad2["AD_2"] and ad2["AD_pass"]:
        verdict = "AD_PASS"
        detail = "joint BOUNDARY_STATE restores c01>0 and outward chain"
    elif ad2["c01_net"] > ad0["c01_net"] and ad2["c01_net"] < 0:
        verdict = "AD_PARTIAL_IMPROVE_STILL_NET_IN"
        detail = (
            "joint clamp/redistribute raises iface and improves c01 "
            f"({ad0['c01_net']:.1f}->{ad2['c01_net']:.1f}) and center sep, "
            "but c01_net still < 0. BOUNDARY_STATE alone does not clear the breakpoint."
        )
    else:
        verdict = "AD_FAIL"
        detail = "joint BOUNDARY_STATE does not improve c01"

    lines.append(f"verdict={verdict}")
    lines.append(f"detail={detail}")
    lines.append("no packing/kn/topology/Proxy/M2")
    text = "\n".join(lines) + "\n"
    (OUT / "ad_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
