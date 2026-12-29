# -*- coding: utf-8 -*-
"""Phase AL1: C4 hop1 force path vs AD0/AK1."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AD0 = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0" / "report"
AK1 = ROOT / "Result" / "BR2_Projection_PhaseAK_AK1" / "report"
AL1 = ROOT / "Result" / "BR2_Projection_PhaseAL_AL1" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAL" / "report"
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
    a0, ak, al = kv(AD0 / "ad_gates.csv"), kv(AK1 / "ad_gates.csv"), kv(AL1 / "ad_gates.csv")
    m = kv(AL1 / "metrics.csv")
    lines = ["# Phase AL1 C4 hop1 force path"]
    if not al:
        lines.append("AL1 NOT RUN")
        (OUT / "al_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("\n".join(lines))
        return
    ux1 = f(al.get("hop1_ux_out_mean"))
    ux2 = f(al.get("hop2_ux_out_mean"))
    sep, app = int(float(al.get("center_sep", 0))), int(float(al.get("center_app", 0)))
    fn = f(al.get("center_fn_mean"))
    du = f(al.get("center_du_mean"))
    proxy = int(float(m.get("force_channel_proxy_gate", 1)))
    p0 = proxy == 0
    p1 = ux1 > 0
    p2 = ux2 > 0
    p3 = (sep >= app) and (fn > 0)
    if p0 and p1 and p2 and p3:
        verdict = "AL_C4_FORCE_PATH_WORKS"
    elif p0 and p1 and not (p2 and p3):
        verdict = "AL_HOP1_OUT_DEEP_FAIL"
    elif not p1:
        verdict = "AL_FORCE_NOT_ENOUGH"
    else:
        verdict = "AL_P0_FAIL"
    lines.append("")
    lines.append("## first_break")
    lines.append(
        f"- hop1 ux  AD0={f(a0.get('hop1_ux_out_mean')):.6e}  "
        f"AK1={f(ak.get('hop1_ux_out_mean')):.6e}  AL1={ux1:.6e}"
    )
    lines.append(
        f"- hop2 ux  AD0={f(a0.get('hop2_ux_out_mean')):.6e}  "
        f"AK1={f(ak.get('hop2_ux_out_mean')):.6e}  AL1={ux2:.6e}"
    )
    lines.append(
        f"- center sep/app AD0={a0.get('center_sep')}/{a0.get('center_app')}  "
        f"AK1={ak.get('center_sep')}/{ak.get('center_app')}  AL1={sep}/{app} fn={fn:.6e} du={du:.6e}"
    )
    lines.append(f"- P0 proxy={proxy} P1={int(p1)} P2={int(p2)} P3={int(p3)} c4_n={m.get('c4_hop1_n','?')}")
    lines.append("")
    lines.append(f"## Verdict: {verdict}")
    lines.append("- hop1 FREE; no x/v write; M2 not judged")
    (OUT / "al_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (OUT / "al_compare.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "AD0", "AK1", "AL1"])
        w.writerow(["hop1_ux_out", f(a0.get("hop1_ux_out_mean")), f(ak.get("hop1_ux_out_mean")), ux1])
        w.writerow(["hop2_ux_out", f(a0.get("hop2_ux_out_mean")), f(ak.get("hop2_ux_out_mean")), ux2])
        w.writerow(["center_sep", a0.get("center_sep"), ak.get("center_sep"), sep])
        w.writerow(["center_app", a0.get("center_app"), ak.get("center_app"), app])
        w.writerow(["center_fn", f(a0.get("center_fn_mean")), f(ak.get("center_fn_mean")), fn])
        w.writerow(["verdict", "AD0_IN", ak and "AK_KIN", verdict])
    print("\n".join(lines))
    print("Wrote", OUT)


if __name__ == "__main__":
    main()
