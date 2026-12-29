# -*- coding: utf-8 -*-
"""Phase AJ: minimal C01 force-transmission counterfactual.

AJ0: read-only ledger (AD0/AI) — remove down-comp Fout, no solver.
AJ1: compare after run (same topology, skip apply of C01 down-oblique compression).
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AD0 = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0" / "report"
AI = ROOT / "Result" / "BR2_Projection_PhaseAI" / "report"
AJ1 = ROOT / "Result" / "BR2_Projection_PhaseAJ_AJ1" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAJ" / "report"
OUT.mkdir(parents=True, exist_ok=True)


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def read_kv(path: Path) -> dict:
    d = {}
    if not path.exists():
        return d
    with path.open(encoding="utf-8", newline="") as fp:
        for row in csv.reader(fp):
            if len(row) >= 2:
                d[row[0]] = row[1]
    return d


def aj0():
    groups = list(csv.DictReader((AI / "ai_group_summary.csv").open(encoding="utf-8")))
    h1 = list(csv.DictReader((AI / "ai_hop1_favu.csv").open(encoding="utf-8")))
    gates = read_kv(AD0 / "ad_gates.csv")
    u2 = read_kv(AD0 / "u_summary.csv")

    by = {r["group"]: r for r in groups}
    down_comp = f(by.get("oblique_downxcompression", {}).get("Fout_sum"))
    c01_net = f(gates.get("c01_net"))
    hop1_ux = f(gates.get("hop1_ux_out_mean"))
    hop1_fout = sum(f(r["total_Fout"]) for r in h1)
    c01_fout = sum(f(r["c01_Fout"]) for r in h1)

    aj0_c01 = c01_net - down_comp  # down_comp is negative; subtracting it raises net
    aj0_h1 = hop1_fout - down_comp

    rows = [
        ("AD0_c01_net", c01_net),
        ("AD0_hop1_Fout", hop1_fout),
        ("AD0_c01_Fout_on_hop1", c01_fout),
        ("AD0_hop1_ux_out_mean", hop1_ux),
        ("down_comp_Fout", down_comp),
        ("AJ0_c01_net_if_remove_down_comp", aj0_c01),
        ("AJ0_hop1_Fout_if_remove_down_comp", aj0_h1),
        ("AJ0_c01_flip", 1 if aj0_c01 > 0 else 0),
        ("AJ0_hop1_Fout_flip", 1 if aj0_h1 > 0 else 0),
        ("note", "ledger only; kinematics not re-solved"),
    ]
    with (OUT / "aj0_ledger.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "value"])
        w.writerows(rows)
    return {
        "c01_net": c01_net,
        "hop1_fout": hop1_fout,
        "down_comp": down_comp,
        "aj0_c01": aj0_c01,
        "aj0_h1": aj0_h1,
        "hop1_ux": hop1_ux,
        "sum_iface": f(u2.get("sum_iface_fout")),
    }


def aj1_compare(aj0d):
    g1 = read_kv(AJ1 / "ad_gates.csv")
    m1 = read_kv(AJ1 / "metrics.csv")
    have = bool(g1)
    lines = []
    lines.append("# Phase AJ C01 force-transmission counterfactual")
    lines.append("")
    lines.append("## AJ0 ledger (AD0/AI, no solver)")
    lines.append(f"- AD0 c01_net={aj0d['c01_net']:.6e} hop1_Fout={aj0d['hop1_fout']:.6e} ux_out={aj0d['hop1_ux']:.6e}")
    lines.append(f"- remove down-comp Fout={aj0d['down_comp']:.6e}")
    lines.append(
        f"- AJ0 c01_net={aj0d['aj0_c01']:.6e} ({'FLIP+' if aj0d['aj0_c01']>0 else 'still-'})  "
        f"hop1_Fout={aj0d['aj0_h1']:.6e} ({'FLIP+' if aj0d['aj0_h1']>0 else 'still-'})"
    )
    lines.append("")
    if not have:
        lines.append("## AJ1 solver")
        lines.append("- NOT RUN YET")
        (OUT / "aj_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("\n".join(lines))
        return
    c01 = f(g1.get("c01_net"))
    ux1 = f(g1.get("hop1_ux_out_mean"))
    ux2 = f(g1.get("hop2_ux_out_mean"))
    ad2 = int(float(g1.get("AD_2_c01_gt0", 0)))
    ad3 = int(float(g1.get("AD_3_hop1_ux_out", 0)))
    ad4 = int(float(g1.get("AD_4_hop2_ux_out", 0)))
    nmark = m1.get("aj_c01_down_mark", "?")
    applied = 0.0
    n_skip = 0
    mech = AJ1 / "ad_bond_mech.csv"
    if mech.exists():
        for r in csv.DictReader(mech.open(encoding="utf-8")):
            ny0 = f(r.get("ny0"))
            fn = f(r.get("fn"))
            fout = f(r.get("fout_h1"))
            if ny0 < 0 and fn < 0:
                n_skip += 1
                continue
            applied += fout
    lines.append("## AJ1 solver (topology kept; skip apply if C01 down and fn<0)")
    lines.append(f"- n_mark={nmark} n_skip_at_fb={n_skip} first_break_step={m1.get('first_break_step','?')}")
    lines.append(f"- AJ1 stored-fn c01_net={c01:.6e} (dump includes unapplied compression)")
    lines.append(f"- AJ1 applied c01_net={applied:.6e} (down-comp fout zeroed)")
    lines.append(f"- AJ1 hop1_ux_out={ux1:.6e} hop2_ux_out={ux2:.6e}")
    lines.append(f"- gates AD_2_c01_gt0={ad2} AD_3_hop1_ux_out={ad3} AD_4_hop2_ux_out={ad4}")
    hop1_flip = ux1 > 0
    c01_flip = c01 > 0
    applied_flip = applied > 0
    if hop1_flip:
        verdict = "AJ_HOP1_UX_FLIP_BY_ZERO_DOWN_COMP_TRANSMIT"
    elif c01_flip:
        verdict = "AJ_C01_FLIP_UX_NOT"
    else:
        verdict = "AJ_NO_FLIP_OTHER_PATH_FILLS"
    lines.append("")
    lines.append(f"## Verdict: {verdict}")
    lines.append(f"- hop1_ux_flip={int(hop1_flip)} stored_c01_flip={int(c01_flip)} applied_c01_flip={int(applied_flip)}")
    lines.append("- M2 not judged")
    (OUT / "aj_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (OUT / "aj_compare.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "AD0", "AJ0_ledger", "AJ1"])
        w.writerow(["c01_net_stored_fn", aj0d["c01_net"], aj0d["aj0_c01"], c01])
        w.writerow(["c01_net_applied", aj0d["c01_net"], aj0d["aj0_c01"], applied])
        w.writerow(["hop1_ux_out", aj0d["hop1_ux"], "", ux1])
        w.writerow(["hop2_ux_out", f(g1.get("hop2_ux_out_mean")), "", ux2])
        w.writerow(["hop1_Fout", aj0d["hop1_fout"], aj0d["aj0_h1"], ""])
        w.writerow(["c01_gt0_stored", int(aj0d["c01_net"] > 0), int(aj0d["aj0_c01"] > 0), ad2])
        w.writerow(["hop1_ux_gt0", int(aj0d["hop1_ux"] > 0), "", ad3])
        w.writerow(["hop2_ux_gt0", "", "", ad4])
        w.writerow(["verdict", "AD0_IN", "LEDGER_FLIP" if aj0d["aj0_c01"] > 0 else "LEDGER_NO", verdict])
    print("\n".join(lines))


def main():
    d = aj0()
    aj1_compare(d)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
