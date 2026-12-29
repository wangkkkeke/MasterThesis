# -*- coding: utf-8 -*-
"""Phase AF: read-only ATTACH Boundary-Bond closure + 70-bond decomposition.

Frozen source: Phase AD0 / Z1 first_break (same CAP-N' topology as AE).
No code/param/topology/packing/loading change. M2 not judged.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAF" / "report"
OUT.mkdir(parents=True, exist_ok=True)


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def geom_bin(nx0: float, ny0: float, ang: float) -> str:
    """Direction bins relative to ATTACH->hop1 rest vector."""
    # nx0 here from dump is (x_h - x_a)/L0 in u3, but ad_bond_mech has
    # nx0,ny0 as hop1-attach oriented in z dump: check ad_bond_mech header
    # ad: nx0,ny0 from attach to hop1 in dump_z (sh-sa)
    if abs(ang) < 5.0:
        return "horiz"
    if abs(abs(ang) - 90.0) < 5.0:
        return "vert"
    # oblique: split by ny0 sign (hop1 above/below attach)
    if ny0 > 1e-12:
        return "oblique_up"
    if ny0 < -1e-12:
        return "oblique_down"
    return "oblique"


def main():
    with (SRC / "u2_attach_ledger.csv").open(encoding="utf-8", newline="") as fp:
        atts = list(csv.DictReader(fp))
    with (SRC / "ad_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        bonds = list(csv.DictReader(fp))

    # --- per-bond enrichment ---
    bond_rows = []
    by_att = defaultdict(list)
    for r in bonds:
        nx0 = f(r.get("nx0"))
        ny0 = f(r.get("ny0"))
        ang = f(r.get("ang_x_deg"))
        mode = r.get("mode", "")
        fout_h = f(r.get("fout_h1"))
        fout_a = f(r.get("fout_att"))
        fn = f(r.get("fn"))
        gbin = geom_bin(nx0, ny0, ang)
        row = {
            "bond": r["bond"],
            "attach": r["attach"],
            "hop1": r["hop1"],
            "class": r.get("class"),
            "geom_bin": gbin,
            "ang_x_deg": ang,
            "nx0": nx0,
            "ny0": ny0,
            "mode": mode,
            "fn": fn,
            "eng": f(r.get("eng")),
            "fout_att": fout_a,
            "fout_h1": fout_h,
            "frad_h1": f(r.get("frad_h1")),
            "ftan_h1": f(r.get("ftan_h1")),
            "contrib_to_c01_net": f(r.get("contrib_to_c01_net")),
        }
        bond_rows.append(row)
        by_att[r["attach"]].append(row)

    with (OUT / "af_bond_decomp.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(bond_rows[0].keys()))
        w.writeheader()
        w.writerows(bond_rows)

    # --- geom x mode aggregates ---
    gm = defaultdict(lambda: {"n": 0, "fout_h1": 0.0, "fn": 0.0, "frad": 0.0})
    for r in bond_rows:
        k = f"{r['geom_bin']}|{r['mode']}"
        gm[k]["n"] += 1
        gm[k]["fout_h1"] += r["fout_h1"]
        gm[k]["fn"] += r["fn"]
        gm[k]["frad"] += r["frad_h1"]

    with (OUT / "af_geom_mode.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["geom_bin_mode", "n", "sum_fout_h1", "sum_fn", "sum_frad_h1"])
        for k in sorted(gm.keys()):
            d = gm[k]
            w.writerow([k, d["n"], d["fout_h1"], d["fn"], d["frad"]])

    # --- per-ATTACH closure + local bond competition ---
    att_rows = []
    max_err = 0.0
    n_close_ok = 0
    n_mixed = 0  # same ATTACH has both tension and compression hop1 bonds
    n_comp_only = 0
    n_ten_only = 0
    sum_c2 = sum_spr = sum_bond = sum_iface = 0.0
    sum_fout_h1 = 0.0

    for a in atts:
        sid = a["sphere"]
        c2 = f(a["c2_fout"])
        spr = f(a["spring_fout"])
        bond = f(a["bond_h1_fout"])
        other = f(a["bond_other_fout"])
        iface = f(a["iface_fout"])
        resid = f(a["residual_fout"])  # = iface + bond_h1
        three = c2 + spr + bond
        err = abs(three - resid)
        if err > max_err:
            max_err = err
        if err < 1e-6 * max(1.0, abs(resid)) or err < 1e-6:
            n_close_ok += 1

        blist = by_att.get(sid, [])
        n_comp = sum(1 for b in blist if b["mode"] == "compression")
        n_ten = sum(1 for b in blist if b["mode"] == "tension")
        n_zero = sum(1 for b in blist if b["mode"] == "zero")
        fout_h_net = sum(b["fout_h1"] for b in blist)
        fout_h_comp = sum(b["fout_h1"] for b in blist if b["mode"] == "compression")
        fout_h_ten = sum(b["fout_h1"] for b in blist if b["mode"] == "tension")
        # local competition: tension and compression both present
        mixed = int(n_comp > 0 and n_ten > 0)
        if mixed:
            n_mixed += 1
        elif n_comp > 0 and n_ten == 0:
            n_comp_only += 1
        elif n_ten > 0 and n_comp == 0:
            n_ten_only += 1

        # geom mix on this attach
        bins = defaultdict(int)
        for b in blist:
            bins[b["geom_bin"]] += 1
        geom_mix = ";".join(f"{k}:{v}" for k, v in sorted(bins.items()))

        # does boundary outward coexist with hop1 inward?
        iface_out = iface > 1e-12
        hop1_in = fout_h_net < -1e-12
        conflict = int(iface_out and hop1_in)

        att_rows.append({
            "sphere": sid,
            "r0": a["r0"],
            "y0": a["y0"],
            "n_hop1": a["n_hop1"],
            "Fout_C2": c2,
            "Fout_spring": spr,
            "Fout_Bond_h1": bond,
            "Fout_Bond_other": other,
            "Fout_iface": iface,
            "Fout_three": three,
            "Fout_residual": resid,
            "closure_err": err,
            "n_comp": n_comp,
            "n_ten": n_ten,
            "n_zero": n_zero,
            "mixed_ten_comp": mixed,
            "fout_h1_net": fout_h_net,
            "fout_h1_comp": fout_h_comp,
            "fout_h1_ten": fout_h_ten,
            "iface_out_hop1_in": conflict,
            "geom_mix": geom_mix,
        })
        sum_c2 += c2
        sum_spr += spr
        sum_bond += bond
        sum_iface += iface
        sum_fout_h1 += fout_h_net

    with (OUT / "af_attach_closure.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(att_rows[0].keys()))
        w.writeheader()
        w.writerows(att_rows)

    # --- top contributors ---
    ranked = sorted(bond_rows, key=lambda r: r["fout_h1"])
    with (OUT / "af_bond_rank_inward.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(ranked[0].keys()))
        w.writeheader()
        w.writerows(ranked)

    top5 = ranked[:5]
    # up vs down oblique compression
    fout_up_comp = gm.get("oblique_up|compression", {}).get("fout_h1", 0.0)
    fout_dn_comp = gm.get("oblique_down|compression", {}).get("fout_h1", 0.0)
    fout_up_ten = gm.get("oblique_up|tension", {}).get("fout_h1", 0.0)
    fout_dn_ten = gm.get("oblique_down|tension", {}).get("fout_h1", 0.0)
    n_up_comp = gm.get("oblique_up|compression", {}).get("n", 0)
    n_dn_comp = gm.get("oblique_down|compression", {}).get("n", 0)
    n_up_ten = gm.get("oblique_up|tension", {}).get("n", 0)
    n_dn_ten = gm.get("oblique_down|tension", {}).get("n", 0)

    n_conflict = sum(1 for r in att_rows if r["iface_out_hop1_in"])
    # ATTACH with n_hop1>=2 and mixed
    n_multi = sum(1 for r in att_rows if int(f(r["n_hop1"])) >= 2)
    n_multi_mixed = sum(
        1 for r in att_rows if int(f(r["n_hop1"])) >= 2 and r["mixed_ten_comp"]
    )

    # Verdict
    # AE said single-bond OK; AF asks if multi-bond local competition dominates
    if n_multi_mixed >= 0.5 * max(1, n_multi) and abs(fout_up_comp) + abs(fout_dn_comp) > abs(
        fout_up_ten
    ) + abs(fout_dn_ten):
        verdict = "MULTI_BOND_COMPETITION_COMPRESS_DOMINANT"
        detail = (
            "Many ATTACH with >=2 hop1 bonds carry mixed tension+compression; "
            "oblique compression fout dominates. Local multi-bond balance, "
            "not single-bond ref geom (AE PASS), drives NET_IN."
        )
    elif abs(fout_dn_comp) > 1.5 * abs(fout_up_comp) or abs(fout_up_comp) > 1.5 * abs(
        fout_dn_comp
    ):
        verdict = "GEOM_DIRECTION_ASYMMETRY"
        detail = "One oblique direction (up/down) dominates compression magnitude."
    else:
        verdict = "MIXED_MULTI_BOND_AND_BOUNDARY"
        detail = "Both local bond competition and boundary state contribute."

    with (OUT / "af_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "value"])
        w.writerow(["source", "PhaseAD_AD0_first_break"])
        w.writerow(["ae_ref", "AE_PASS_REF_GEOM_OK"])
        w.writerow(["n_attach", len(att_rows)])
        w.writerow(["n_bonds", len(bond_rows)])
        w.writerow(["closure_ok", f"{n_close_ok}/{len(att_rows)}"])
        w.writerow(["max_closure_err", max_err])
        w.writerow(["sum_C2", sum_c2])
        w.writerow(["sum_spring", sum_spr])
        w.writerow(["sum_Bond_h1_on_att", sum_bond])
        w.writerow(["sum_iface", sum_iface])
        w.writerow(["sum_fout_h1", sum_fout_h1])
        w.writerow(["n_attach_mixed_ten_comp", n_mixed])
        w.writerow(["n_attach_comp_only", n_comp_only])
        w.writerow(["n_attach_ten_only", n_ten_only])
        w.writerow(["n_attach_multi_hop1", n_multi])
        w.writerow(["n_multi_mixed", n_multi_mixed])
        w.writerow(["n_iface_out_hop1_in", n_conflict])
        w.writerow(["oblique_up_comp_n", n_up_comp])
        w.writerow(["oblique_up_comp_fout", fout_up_comp])
        w.writerow(["oblique_down_comp_n", n_dn_comp])
        w.writerow(["oblique_down_comp_fout", fout_dn_comp])
        w.writerow(["oblique_up_ten_n", n_up_ten])
        w.writerow(["oblique_up_ten_fout", fout_up_ten])
        w.writerow(["oblique_down_ten_n", n_dn_ten])
        w.writerow(["oblique_down_ten_fout", fout_dn_ten])
        w.writerow(["verdict", verdict])

    lines = [
        f"verdict={verdict}",
        f"detail={detail}",
        f"closure={n_close_ok}/{len(att_rows)} max_err={max_err:.3e}",
        f"sum C2/spring/Bond/iface/fout_h1 = "
        f"{sum_c2:.4e}/{sum_spr:.4e}/{sum_bond:.4e}/{sum_iface:.4e}/{sum_fout_h1:.4e}",
        f"ATTACH mixed ten+comp={n_mixed} comp_only={n_comp_only} ten_only={n_ten_only}",
        f"multi-hop1 ATTACH={n_multi} of which mixed={n_multi_mixed}",
        f"iface_out & hop1_in ATTACH={n_conflict}",
        f"oblique_up  comp n/fout={n_up_comp}/{fout_up_comp:.4e} "
        f"ten n/fout={n_up_ten}/{fout_up_ten:.4e}",
        f"oblique_down comp n/fout={n_dn_comp}/{fout_dn_comp:.4e} "
        f"ten n/fout={n_dn_ten}/{fout_dn_ten:.4e}",
        "top5 inward bonds:",
    ]
    for r in top5:
        lines.append(
            f"  bond={r['bond']} att={r['attach']} {r['geom_bin']}/{r['mode']} "
            f"fout_h1={r['fout_h1']:.4e} fn={r['fn']:.4e}"
        )
    lines.append("no code/param/topology/packing/loading change; M2 not judged")
    text = "\n".join(lines) + "\n"
    (OUT / "af_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
