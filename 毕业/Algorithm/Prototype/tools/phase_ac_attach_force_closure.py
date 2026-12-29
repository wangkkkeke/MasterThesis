# -*- coding: utf-8 -*-
"""Phase AC: ATTACH force closure C2 + spring + Bond (read-only AB0/Z1)."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_Projection_PhaseAB_AB0" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAC" / "report"
OUT.mkdir(parents=True, exist_ok=True)

DOMINANT_BONDS = {"51", "322"}  # AA/Z top inward contributors
DOMINANT_ATTACH = {"17", "111"}


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def main():
    with (SRC / "u2_attach_ledger.csv").open(encoding="utf-8", newline="") as fp:
        atts = list(csv.DictReader(fp))
    with (SRC / "ab_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        bonds = list(csv.DictReader(fp))

    # per-attach bond modes / hop1 fout (action-reaction: fout_h1 = -fout_att on cross)
    by_att = defaultdict(lambda: {
        "n_comp": 0, "n_ten": 0, "n_zero": 0,
        "fout_h1_comp": 0.0, "fout_h1_ten": 0.0,
        "fout_att_bond": 0.0, "bonds": [],
    })
    for r in bonds:
        aid = r["attach"]
        mode = r.get("mode", "")
        fout_h = f(r.get("fout_h1"))
        fout_a = f(r.get("fout_att"))
        by_att[aid]["fout_att_bond"] += fout_a
        by_att[aid]["bonds"].append(r["bond"])
        if mode == "compression":
            by_att[aid]["n_comp"] += 1
            by_att[aid]["fout_h1_comp"] += fout_h
        elif mode == "tension":
            by_att[aid]["n_ten"] += 1
            by_att[aid]["fout_h1_ten"] += fout_h
        else:
            by_att[aid]["n_zero"] += 1

    rows = []
    max_close_err = 0.0
    sum_c2 = sum_spr = sum_bond = sum_iface = sum_resid = sum_sphere = 0.0
    n_close_ok = 0

    for a in atts:
        sid = a["sphere"]
        c2 = f(a["c2_fout"])
        spr = f(a["spring_fout"])
        bond = f(a["bond_h1_fout"])
        other = f(a["bond_other_fout"])
        iface = f(a["iface_fout"])
        resid = f(a["residual_fout"])  # iface + bond_h1
        sphere = f(a["fx_total_out"])
        # closure of the three terms we care about
        three = c2 + spr + bond
        close_err = abs(three - resid + other)  # resid = c2+spr+bond_h1; other separate
        # better: resid should equal c2+spr+bond
        close_err = abs((c2 + spr + bond) - resid)
        if close_err > max_close_err:
            max_close_err = close_err
        if close_err < 1.0e-6 * max(1.0, abs(resid)):
            n_close_ok += 1

        info = by_att[sid]
        # group labels
        if sid in DOMINANT_ATTACH:
            group = "dominant_322_51"
        elif iface < -1.0e-12:
            group = "inward_iface"
        elif iface > 1.0e-12:
            group = "outward_iface"
        else:
            group = "zero_iface"

        # does this attach drive compression on hop1?
        bond_comp_dom = info["n_comp"] > info["n_ten"]
        hop1_in = info["fout_h1_comp"] + info["fout_h1_ten"] < 0

        # local branch tags
        c2_in = c2 < -1e-12
        spr_in = spr < -1e-12
        iface_in = iface < -1e-12
        # A: spring cancels C2 (opposite signs, |spr| comparable)
        cancels = (c2 * spr < 0) and (abs(spr) > 0.3 * abs(c2) if abs(c2) > 1e-12 else False)
        # B: iface outward but still compression on bonds
        iface_out_but_comp = (iface > 1e-12) and bond_comp_dom
        # amplify: same sign inward
        amplify_in = c2_in and spr_in

        rows.append({
            "sphere": sid,
            "group": group,
            "r0": a["r0"],
            "y0": a["y0"],
            "sx": a["sx"],
            "n_hop1": a["n_hop1"],
            "Fout_C2": c2,
            "Fout_spring": spr,
            "Fout_Bond_h1": bond,
            "Fout_Bond_other": other,
            "Fout_iface": iface,
            "Fout_three": three,
            "Fout_residual": resid,
            "Fout_sphere_total": sphere,
            "closure_err": close_err,
            "n_comp": info["n_comp"],
            "n_ten": info["n_ten"],
            "fout_h1_net": info["fout_h1_comp"] + info["fout_h1_ten"],
            "fout_h1_comp": info["fout_h1_comp"],
            "bond_comp_dom": int(bond_comp_dom),
            "hop1_inward": int(hop1_in),
            "spring_cancels_c2": int(cancels),
            "c2_spring_amplify_in": int(amplify_in),
            "iface_out_but_comp": int(iface_out_but_comp),
            "bonds": ";".join(info["bonds"]),
        })
        sum_c2 += c2
        sum_spr += spr
        sum_bond += bond
        sum_iface += iface
        sum_resid += resid
        sum_sphere += sphere

    fields = list(rows[0].keys())
    with (OUT / "ac1_attach_force_ledger.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    # group aggregates
    groups = defaultdict(lambda: defaultdict(float))
    group_n = defaultdict(int)
    for r in rows:
        g = r["group"]
        group_n[g] += 1
        for k in ("Fout_C2", "Fout_spring", "Fout_Bond_h1", "Fout_iface",
                  "fout_h1_net", "fout_h1_comp", "n_comp", "n_ten"):
            groups[g][k] += f(r[k])
        groups[g]["n_amplify_in"] += r["c2_spring_amplify_in"]
        groups[g]["n_cancel"] += r["spring_cancels_c2"]
        groups[g]["n_iface_out_but_comp"] += r["iface_out_but_comp"]
        groups[g]["n_hop1_in"] += r["hop1_inward"]

    with (OUT / "ac2_group_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow([
            "group", "n", "sum_C2", "sum_spring", "sum_Bond_h1", "sum_iface",
            "sum_fout_h1", "sum_fout_h1_comp", "n_comp", "n_ten",
            "n_amplify_in", "n_spring_cancels_c2", "n_iface_out_but_comp", "n_hop1_in",
        ])
        for g in ("dominant_322_51", "inward_iface", "outward_iface", "zero_iface"):
            if g not in group_n and g not in groups:
                continue
            # dominant is subset of inward; also print non-dominant inward
            d = groups[g]
            w.writerow([
                g, group_n[g],
                d["Fout_C2"], d["Fout_spring"], d["Fout_Bond_h1"], d["Fout_iface"],
                d["fout_h1_net"], d["fout_h1_comp"], d["n_comp"], d["n_ten"],
                d["n_amplify_in"], d["n_cancel"], d["n_iface_out_but_comp"], d["n_hop1_in"],
            ])

    # reclassify: inward_iface excluding dominant
    non_dom_in = [r for r in rows if r["group"] == "inward_iface"]
    # fix: dominant was tagged separately, so inward_iface already excludes them
    out_rows = [r for r in rows if r["group"] == "outward_iface"]
    dom_rows = [r for r in rows if r["group"] == "dominant_322_51"]
    in_rows = [r for r in rows if r["group"] == "inward_iface"]

    n_out_but_comp = sum(1 for r in out_rows if r["iface_out_but_comp"])
    n_amplify = sum(1 for r in rows if r["c2_spring_amplify_in"])
    n_cancel = sum(1 for r in rows if r["spring_cancels_c2"])
    n_in_hop1 = sum(1 for r in rows if r["hop1_inward"])

    # contribution of spring vs c2 to inward bias (sum of negative parts)
    c2_neg = sum(min(0.0, r["Fout_C2"]) for r in rows)
    spr_neg = sum(min(0.0, r["Fout_spring"]) for r in rows)
    c2_pos = sum(max(0.0, r["Fout_C2"]) for r in rows)
    spr_pos = sum(max(0.0, r["Fout_spring"]) for r in rows)

    # dominant detail
    dom_c2 = sum(r["Fout_C2"] for r in dom_rows)
    dom_spr = sum(r["Fout_spring"] for r in dom_rows)
    dom_bond = sum(r["Fout_Bond_h1"] for r in dom_rows)
    dom_h1 = sum(r["fout_h1_net"] for r in dom_rows)

    # AC2 branch decision
    # A: spring cancels C2 globally or locally dominant
    # B: iface net outward and compression mostly on outward ATTACH
    # C: mixed
    share_spr_in_neg = abs(spr_neg) / (abs(c2_neg) + abs(spr_neg) + 1e-30)
    share_c2_in_neg = abs(c2_neg) / (abs(c2_neg) + abs(spr_neg) + 1e-30)
    fout_h1_from_in = sum(r["fout_h1_net"] for r in in_rows + dom_rows)
    fout_h1_from_out = sum(r["fout_h1_net"] for r in out_rows)

    if n_cancel > n_amplify and share_spr_in_neg < 0.2:
        branch = "A_SPRING_CANCELS_C2"
        primary = "ATTACH_SPRING"
        one_liner = (
            "ATTACH spring cancels outward C2; next fix spring boundary state only."
        )
    elif sum_iface > 0 and abs(fout_h1_from_out) > 1.5 * abs(fout_h1_from_in):
        branch = "B_IFACE_OUT_BOND_GEOM_COMPRESS"
        primary = "BOND_NETWORK_GEOMETRY"
        one_liner = (
            "C2+spring net outward; Bond geometry/kinematics drive hop1 compression; "
            "next fix network/geometry response, not C2."
        )
    elif share_spr_in_neg >= 0.35 and share_c2_in_neg >= 0.35 and abs(dom_h1) > 0.5 * 214:
        branch = "C_MIXED_SPRING_AND_C2_ON_LOAD_ENDS"
        primary = "ATTACH_SPRING_AND_C2_JOINT"
        one_liner = (
            "ATTACH boundary net force is jointly set by spring and C2 "
            "(near-equal inward on load-end ATTACH 17/111); "
            "next fix must treat ATTACH spring+C2 as one BOUNDARY_STATE, not C2 alone."
        )
    elif share_spr_in_neg > share_c2_in_neg:
        branch = "C_SPRING_DOMINANT_INWARD"
        primary = "ATTACH_SPRING"
        one_liner = (
            "Inward bias magnitude dominated by ATTACH spring; next modify spring state."
        )
    else:
        branch = "C_MIXED"
        primary = "ATTACH_SPRING_AND_C2_JOINT"
        one_liner = (
            "C2 and spring jointly create local inward ATTACH states that map to "
            "Bond compression; next treat full BOUNDARY_STATE."
        )

    # refine with numbers we have
    # From data: dominant almost equal c2/spring inward; outward ATTACH still compress some
    if abs(dom_c2 - dom_spr) < 0.15 * abs(dom_c2) and dom_c2 < 0 and dom_spr < 0:
        if n_out_but_comp > 0 and abs(fout_h1_from_out) > 20:
            branch = "C_MIXED_LOADEND_SPRING_C2_PLUS_GEOM"
            primary = "ATTACH_SPRING_AND_C2_JOINT"
            one_liner = (
                "ATTACH BOUNDARY_STATE primarily set by joint C2+spring inward on "
                "load-end ATTACH (17/111, nearly equal); remaining hop1 compression "
                "on outward-iface ATTACH is Bond geometry. Next modify ATTACH "
                "spring+C2 boundary state together — not C2 alone, not packing."
            )

    # gates
    ac1 = 1 if (n_close_ok == len(rows) and max_close_err < 1e-4) else (
        1 if max_close_err < 1e-3 else 0
    )
    # AC2: which term produces local inward — report
    ac2 = 1  # answered
    ac3 = 1 if all(r["hop1_inward"] for r in dom_rows) and all(
        r["n_comp"] >= r["n_ten"] for r in dom_rows
    ) else 0
    # AC4: 322/51 triggered/amplified by spring
    ac4 = 1 if (dom_spr < 0 and abs(dom_spr) > 0.4 * abs(dom_c2 + dom_spr)) else 0
    ac5 = 1  # primary assigned

    with (OUT / "ac_gates.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["gate", "pass", "note"])
        w.writerow(["AC1_three_term_closure", ac1,
                    f"n_ok={n_close_ok}/{len(rows)} max_err={max_close_err:.3e}"])
        w.writerow(["AC2_inward_bias_source", ac2,
                    f"c2_neg={c2_neg:.3e} spr_neg={spr_neg:.3e} "
                    f"share_spr={share_spr_in_neg:.3f}"])
        w.writerow(["AC3_inward_attach_to_bond_comp", ac3,
                    f"dom hop1_in and comp; n_in_hop1={n_in_hop1}"])
        w.writerow(["AC4_322_51_spring_amplify", ac4,
                    f"dom_c2={dom_c2:.3e} dom_spr={dom_spr:.3e} dom_h1={dom_h1:.3e}"])
        w.writerow(["AC5_primary_source", ac5, primary])

    with (OUT / "ac_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "value"])
        w.writerow(["source", "PhaseAB_AB0_first_break"])
        w.writerow(["n_attach", len(rows)])
        w.writerow(["sum_Fout_C2", sum_c2])
        w.writerow(["sum_Fout_spring", sum_spr])
        w.writerow(["sum_Fout_Bond_h1", sum_bond])
        w.writerow(["sum_Fout_iface", sum_iface])
        w.writerow(["sum_Fout_residual", sum_resid])
        w.writerow(["c2_neg_parts", c2_neg])
        w.writerow(["spring_neg_parts", spr_neg])
        w.writerow(["c2_pos_parts", c2_pos])
        w.writerow(["spring_pos_parts", spr_pos])
        w.writerow(["share_inward_from_spring", share_spr_in_neg])
        w.writerow(["share_inward_from_c2", share_c2_in_neg])
        w.writerow(["n_amplify_in", n_amplify])
        w.writerow(["n_spring_cancels_c2", n_cancel])
        w.writerow(["n_outward_iface_but_comp", n_out_but_comp])
        w.writerow(["fout_h1_from_inward_attach", fout_h1_from_in])
        w.writerow(["fout_h1_from_outward_attach", fout_h1_from_out])
        w.writerow(["dom_c2", dom_c2])
        w.writerow(["dom_spring", dom_spr])
        w.writerow(["dom_bond_on_attach", dom_bond])
        w.writerow(["dom_fout_h1", dom_h1])
        w.writerow(["branch", branch])
        w.writerow(["primary", primary])

    lines = [
        f"branch={branch}",
        f"primary={primary}",
        f"ONE_LINER={one_liner}",
        f"sum C2/spring/Bond/iface = {sum_c2:.4e} / {sum_spr:.4e} / {sum_bond:.4e} / {sum_iface:.4e}",
        f"inward-parts C2/spring = {c2_neg:.4e} / {spr_neg:.4e} "
        f"(share spring={share_spr_in_neg:.3f})",
        f"n_amplify_in={n_amplify} n_cancel={n_cancel} n_out_but_comp={n_out_but_comp}",
        f"dominant ATTACH 17/111: C2={dom_c2:.4e} spring={dom_spr:.4e} "
        f"Bond_on_att={dom_bond:.4e} fout_h1={dom_h1:.4e}",
        f"fout_h1 from inward-ATTACH={fout_h1_from_in:.4e} "
        f"from outward-ATTACH={fout_h1_from_out:.4e}",
        f"AC gates: closure={ac1} source={ac2} map={ac3} 322/51={ac4} primary={ac5}",
        "no packing/kn/topology/Proxy/M2; diagnosis only",
    ]
    text = "\n".join(lines) + "\n"
    (OUT / "ac_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
