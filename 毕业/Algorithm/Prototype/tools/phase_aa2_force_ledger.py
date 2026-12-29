# -*- coding: utf-8 -*-
"""Phase AA2: interface → ATTACH → bond → hop1 force ledger (from Z1 dumps)."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
Z1 = ROOT / "Result" / "BR2_Projection_PhaseZ_Z1" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAA_AA2" / "report"
OUT.mkdir(parents=True, exist_ok=True)


def kv(path: Path) -> dict:
    d = {}
    if not path.exists():
        return d
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                d[row[0]] = row[1]
    return d


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def main():
    u = kv(Z1 / "u_summary.csv")
    z = kv(Z1 / "z_mech_summary.csv")
    fm = kv(Z1 / "force_matrix_summary.csv")

    rows = []
    with (Z1 / "z_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        rows = list(csv.DictReader(fp))

    att_rows = []
    with (Z1 / "u2_attach_ledger.csv").open(encoding="utf-8", newline="") as fp:
        att_rows = list(csv.DictReader(fp))

    F_iface = f(u.get("sum_iface_fout"))
    F_c2 = f(u.get("sum_c2_fout"))
    F_spring = f(u.get("sum_spring_fout"))
    F_bond_on_att = f(u.get("sum_bond_h1_fout_on_attach"))
    F_bond_on_h1 = f(u.get("sum_bond_h1_fout_on_hop1"))
    F_hop1_net = f(z.get("c01_fout_net"), F_bond_on_h1)

    sum_ten = 0.0
    sum_comp = 0.0
    n_ten = n_comp = n_zero = 0
    for r in rows:
        mode = r.get("mode", "")
        fout = f(r.get("fout_h1"))
        if mode == "tension":
            sum_ten += fout
            n_ten += 1
        elif mode == "compression":
            sum_comp += fout
            n_comp += 1
        else:
            n_zero += 1

    # attach-level: how many have outward iface but inward bond_h1 on hop1 side
    n_iface_out = 0
    n_iface_in = 0
    n_bond_push_att_out = 0
    sum_att_iface = 0.0
    sum_att_bond = 0.0
    for a in att_rows:
        iface = f(a.get("iface_fout"))
        bh = f(a.get("bond_h1_fout"))
        sum_att_iface += iface
        sum_att_bond += bh
        if iface > 0:
            n_iface_out += 1
        elif iface < 0:
            n_iface_in += 1
        if bh > 0:
            n_bond_push_att_out += 1

    # Verdict tree
    iface_outward = F_iface > 0.0
    hop1_inward = F_hop1_net < 0.0
    bond_comp_dominates = abs(sum_comp) > abs(sum_ten)

    if iface_outward and hop1_inward and bond_comp_dominates:
        verdict = "BOND_NETWORK_MAPS_LOAD_TO_COMPRESSION"
        detail = (
            "Interface net outward; hop1 net inward; "
            "compression bonds dominate fout. Not a C2 sign flip."
        )
    elif (not iface_outward) and hop1_inward:
        verdict = "INTERFACE_DIRECTION_WRONG"
        detail = "Interface net not outward; check C2/spring sign first."
    elif iface_outward and hop1_inward:
        verdict = "MIXED_INTERFACE_AND_NETWORK"
        detail = "Interface outward but hop1 inward; both contribute."
    else:
        verdict = "UNEXPECTED"
        detail = "Does not match Z1 NET_IN baseline."

    with (OUT / "aa2_force_ledger.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["quantity", "value", "note"])
        w.writerow(["source", "PhaseZ_Z1_first_break", "reuse dumps"])
        w.writerow(["F_c2_fout", F_c2, "sum C2 outward on ATTACH"])
        w.writerow(["F_spring_fout", F_spring, "sum attach-spring outward"])
        w.writerow(["F_interface", F_iface, "C2+spring on ATTACH"])
        w.writerow(["F_bond_tension_on_hop1", sum_ten, "sum fout_h1 tension"])
        w.writerow(["F_bond_compression_on_hop1", sum_comp, "sum fout_h1 compression"])
        w.writerow(["F_hop1_net", F_hop1_net, "c01_fout_net"])
        w.writerow(["F_bond_on_attach", F_bond_on_att, "action-reaction"])
        w.writerow(["n_cross_0_1", len(rows), ""])
        w.writerow(["n_tension", n_ten, ""])
        w.writerow(["n_compression", n_comp, ""])
        w.writerow(["n_zero", n_zero, ""])
        w.writerow(["n_attach_iface_out", n_iface_out, ""])
        w.writerow(["n_attach_iface_in", n_iface_in, ""])
        w.writerow(["force_matrix_c01_net", f(fm.get("cross_0_1_Fx_out_net")), "cross-check"])

    with (OUT / "aa2_verdict.txt").open("w", encoding="utf-8") as fp:
        lines = [
            f"verdict={verdict}",
            f"detail={detail}",
            f"F_interface={F_iface:.6e}  (outward if >0)",
            f"F_c2={F_c2:.6e}  F_spring={F_spring:.6e}",
            f"F_bond_tension_on_hop1={sum_ten:.6e}  (n={n_ten})",
            f"F_bond_compression_on_hop1={sum_comp:.6e}  (n={n_comp})",
            f"F_hop1_net={F_hop1_net:.6e}",
            f"iface_outward={iface_outward} hop1_inward={hop1_inward} "
            f"bond_comp_dominates={bond_comp_dominates}",
            "branch: (1) Interface wrong direction? NO"
            if iface_outward
            else "branch: (1) Interface wrong direction? YES",
            "branch: (2) Bond network maps load to compression? YES"
            if bond_comp_dominates and hop1_inward
            else "branch: (2) Bond network maps load to compression? NO",
            "branch: (3) Both? "
            + ("partial: iface OK, network converts"
               if iface_outward and hop1_inward
               else "see numbers"),
        ]
        fp.write("\n".join(lines) + "\n")
        print("\n".join(lines))


if __name__ == "__main__":
    main()
