# -*- coding: utf-8 -*-
"""Phase AK-1: hop1 FEM-consistent horizontal kinematics gate (read compare)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AD0 = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0" / "report"
AK1 = ROOT / "Result" / "BR2_Projection_PhaseAK_AK1" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAK" / "report"
OUT.mkdir(parents=True, exist_ok=True)


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def kv(path: Path) -> dict:
    d = {}
    if not path.exists():
        return d
    with path.open(encoding="utf-8", newline="") as fp:
        for row in csv.reader(fp):
            if len(row) >= 2:
                d[row[0]] = row[1]
    return d


def main():
    a0 = kv(AD0 / "ad_gates.csv")
    a1 = kv(AK1 / "ad_gates.csv")
    m1 = kv(AK1 / "metrics.csv")
    lines = ["# Phase AK-1 hop1 ideal kinematics"]
    lines.append("")
    if not a1:
        lines.append("AK1 NOT RUN")
        (OUT / "ak_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("\n".join(lines))
        return
    ux1_0, ux1_1 = f(a0.get("hop1_ux_out_mean")), f(a1.get("hop1_ux_out_mean"))
    ux2_0, ux2_1 = f(a0.get("hop2_ux_out_mean")), f(a1.get("hop2_ux_out_mean"))
    c01_0, c01_1 = f(a0.get("c01_net")), f(a1.get("c01_net"))
    sep0, sep1 = int(float(a0.get("center_sep", 0))), int(float(a1.get("center_sep", 0)))
    app0, app1 = int(float(a0.get("center_app", 0))), int(float(a1.get("center_app", 0)))
    du0, du1 = f(a0.get("center_du_mean")), f(a1.get("center_du_mean"))
    fn0, fn1 = f(a0.get("center_fn_mean")), f(a1.get("center_fn_mean"))
    g_h1 = int(float(a1.get("AD_3_hop1_ux_out", 0)))
    g_h2 = int(float(a1.get("AD_4_hop2_ux_out", 0)))
    g_c = int(float(a1.get("AD_5_center_ux_out", 0)))
    center_ten = (sep1 > app1) or (du1 > 0 and fn1 > 0)
    lines.append("## Compare AD0 vs AK1 (first_break)")
    lines.append(f"- hop1 ux_out  AD0={ux1_0:.6e}  AK1={ux1_1:.6e}")
    lines.append(f"- hop2 ux_out  AD0={ux2_0:.6e}  AK1={ux2_1:.6e}")
    lines.append(f"- c01_net      AD0={c01_0:.6e}  AK1={c01_1:.6e}")
    lines.append(f"- center sep/app AD0={sep0}/{app0}  AK1={sep1}/{app1} du={du1:.6e} fn={fn1:.6e}")
    lines.append(f"- gates hop1/hop2/center_ux={g_h1}/{g_h2}/{g_c} n_driven={m1.get('ak1_n_hop1','?')}")
    hop2_ok = ux2_1 > 0
    if g_h1 and hop2_ok and center_ten:
        verdict = "AK_NETWORK_CARRIES_BR_TENSION"
    elif g_h1 and hop2_ok:
        verdict = "AK_HOP2_FOLLOWS_CENTER_WEAK"
    elif g_h1 and not hop2_ok:
        verdict = "AK_NETWORK_BLOCKS_AFTER_HOP1"
    else:
        verdict = "AK_HOP1_DRIVE_FAILED"
    lines.append("")
    lines.append(f"## Verdict: {verdict}")
    lines.append("- hop1 prescribed (diagnostic, not Proxy product)")
    lines.append("- M2 not judged")
    (OUT / "ak_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (OUT / "ak_compare.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "AD0", "AK1"])
        w.writerow(["hop1_ux_out", ux1_0, ux1_1])
        w.writerow(["hop2_ux_out", ux2_0, ux2_1])
        w.writerow(["c01_net", c01_0, c01_1])
        w.writerow(["center_sep", sep0, sep1])
        w.writerow(["center_app", app0, app1])
        w.writerow(["center_du", du0, du1])
        w.writerow(["center_fn", fn0, fn1])
        w.writerow(["verdict", "AD0_IN", verdict])
    print("\n".join(lines))
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
