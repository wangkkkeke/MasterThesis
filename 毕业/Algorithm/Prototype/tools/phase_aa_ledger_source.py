# -*- coding: utf-8 -*-
"""Phase AA2/AA3: read-only ledger + source of compression (Z1 first_break)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
Z1 = ROOT / "Result" / "BR2_Projection_PhaseZ_Z1" / "report"
OUT2 = ROOT / "Result" / "BR2_Projection_PhaseAA_AA2" / "report"
OUT3 = ROOT / "Result" / "BR2_Projection_PhaseAA_AA3" / "report"
OUT2.mkdir(parents=True, exist_ok=True)
OUT3.mkdir(parents=True, exist_ok=True)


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
            if len(row) >= 2 and row[0] != "metric":
                d[row[0]] = row[1]
    return d


def main():
    u = kv(Z1 / "u_summary.csv")
    z = kv(Z1 / "z_mech_summary.csv")
    fm = kv(Z1 / "force_matrix_summary.csv")

    with (Z1 / "z_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        bonds = list(csv.DictReader(fp))
    with (Z1 / "u2_attach_ledger.csv").open(encoding="utf-8", newline="") as fp:
        atts = {r["sphere"]: r for r in csv.DictReader(fp)}

    joined = []
    n_comp_iface_out = n_comp_iface_in = 0
    n_ten_iface_out = n_ten_iface_in = 0
    fout_comp_iface_out = fout_comp_iface_in = 0.0
    fout_ten_iface_out = fout_ten_iface_in = 0.0
    n_comp_ny_pos = n_comp_ny_neg = 0
    fout_comp_ny_pos = fout_comp_ny_neg = 0.0

    for r in bonds:
        aid = r.get("attach", "")
        a = atts.get(aid, {})
        iface = f(a.get("iface_fout"))
        c2 = f(a.get("c2_fout"))
        spr = f(a.get("spring_fout"))
        mode = r.get("mode", "")
        fout_h = f(r.get("fout_h1"))
        ny0 = f(r.get("ny0"))
        iface_sign = 1 if iface > 1e-12 else (-1 if iface < -1e-12 else 0)

        row = {
            "bond": r.get("bond"),
            "attach": aid,
            "hop1": r.get("hop1"),
            "class": r.get("class"),
            "ang_x_deg": r.get("ang_x_deg"),
            "ny0": r.get("ny0"),
            "mode": mode,
            "fn": r.get("fn"),
            "eng": r.get("eng"),
            "c2_fout": c2,
            "spring_fout": spr,
            "iface_fout": iface,
            "iface_sign": iface_sign,
            "fx_att": r.get("fx_att"),
            "fy_att": r.get("fy_att"),
            "fx_h1": r.get("fx_h1"),
            "fy_h1": r.get("fy_h1"),
            "fout_att": r.get("fout_att"),
            "fout_h1": fout_h,
            "frad_h1": r.get("frad_h1"),
            "ftan_h1": r.get("ftan_h1"),
            "contrib_to_c01_net": r.get("contrib_to_c01_net"),
        }
        joined.append(row)

        if mode == "compression":
            if iface_sign > 0:
                n_comp_iface_out += 1
                fout_comp_iface_out += fout_h
            elif iface_sign < 0:
                n_comp_iface_in += 1
                fout_comp_iface_in += fout_h
            if ny0 > 0:
                n_comp_ny_pos += 1
                fout_comp_ny_pos += fout_h
            elif ny0 < 0:
                n_comp_ny_neg += 1
                fout_comp_ny_neg += fout_h
        elif mode == "tension":
            if iface_sign > 0:
                n_ten_iface_out += 1
                fout_ten_iface_out += fout_h
            elif iface_sign < 0:
                n_ten_iface_in += 1
                fout_ten_iface_in += fout_h

    F_c2 = f(u.get("sum_c2_fout"))
    F_spr = f(u.get("sum_spring_fout"))
    F_iface = f(u.get("sum_iface_fout"))
    F_hop1 = f(z.get("c01_fout_net"))
    F_ten = sum(f(r["fout_h1"]) for r in joined if r["mode"] == "tension")
    F_comp = sum(f(r["fout_h1"]) for r in joined if r["mode"] == "compression")
    F_frad = sum(f(r["frad_h1"]) for r in joined)

    fields = list(joined[0].keys()) if joined else []
    with (OUT2 / "aa2_bond_ledger.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        w.writerows(joined)

    with (OUT2 / "aa2_force_ledger.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["quantity", "value", "note"])
        w.writerow(["source", "PhaseZ_Z1_first_break", "read-only reuse"])
        w.writerow(["F_c2_fout", F_c2, "sum C2 outward on ATTACH"])
        w.writerow(["F_spring_fout", F_spr, "sum attach-spring outward"])
        w.writerow(["F_interface", F_iface, "C2+spring on ATTACH"])
        w.writerow(["F_bond_tension_on_hop1", F_ten, "sum fout_h1 tension"])
        w.writerow(["F_bond_compression_on_hop1", F_comp, "sum fout_h1 compression"])
        w.writerow(["F_hop1_net", F_hop1, "c01_fout_net"])
        w.writerow(["F_hop1_frad_net", F_frad, "sum frad_h1"])
        w.writerow(["n_cross_0_1", len(joined), ""])
        w.writerow(["n_tension", sum(1 for r in joined if r["mode"] == "tension"), ""])
        w.writerow(["n_compression", sum(1 for r in joined if r["mode"] == "compression"), ""])
        w.writerow(["n_zero", sum(1 for r in joined if r["mode"] == "zero"), ""])
        w.writerow(["force_matrix_c01_net", f(fm.get("cross_0_1_Fx_out_net")), "cross-check"])
        w.writerow(["closure_iface_minus_hop1_sign", F_iface, "iface>0 while hop1<0"])

    # AA3: source split
    mag_boundary = abs(fout_comp_iface_in)
    mag_network = abs(fout_comp_iface_out)
    mag_comp = mag_boundary + mag_network
    share_b = mag_boundary / mag_comp if mag_comp > 0 else 0.0
    share_n = mag_network / mag_comp if mag_comp > 0 else 0.0

    ranked = sorted(joined, key=lambda r: f(r["fout_h1"]))
    top2 = [r for r in ranked[:2]]
    fout_top2 = sum(f(r["fout_h1"]) for r in top2)
    net_wo_top2 = F_hop1 - fout_top2

    # MIXED if both channels > 20% of compression |fout|; else the larger.
    if share_b >= 0.20 and share_n >= 0.20:
        source = "MIXED_BOUNDARY_AND_NETWORK"
        primary = "BOUNDARY_LOAD_STATE" if share_b >= share_n else "NETWORK_GEOMETRIC_RESPONSE"
        why = (
            "end ATTACH (inward C2+spring) dominate |fout|; "
            "outward-iface ATTACH still compress (geometry)"
        )
    elif share_b > share_n:
        source = "BOUNDARY_LOAD_STATE"
        primary = source
        why = "compression |fout| mostly on ATTACH with inward iface"
    else:
        source = "NETWORK_GEOMETRIC_RESPONSE"
        primary = source
        why = "compression |fout| mostly on ATTACH with outward iface"

    with (OUT3 / "aa3_source_split.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["metric", "value"])
        w.writerow(["source_verdict", source])
        w.writerow(["n_comp_iface_out", n_comp_iface_out])
        w.writerow(["n_comp_iface_in", n_comp_iface_in])
        w.writerow(["fout_comp_iface_out", fout_comp_iface_out])
        w.writerow(["fout_comp_iface_in", fout_comp_iface_in])
        w.writerow(["n_ten_iface_out", n_ten_iface_out])
        w.writerow(["n_ten_iface_in", n_ten_iface_in])
        w.writerow(["fout_ten_iface_out", fout_ten_iface_out])
        w.writerow(["fout_ten_iface_in", fout_ten_iface_in])
        w.writerow(["n_comp_ny0_pos", n_comp_ny_pos])
        w.writerow(["n_comp_ny0_neg", n_comp_ny_neg])
        w.writerow(["fout_comp_ny0_pos", fout_comp_ny_pos])
        w.writerow(["fout_comp_ny0_neg", fout_comp_ny_neg])
        w.writerow(["F_interface", F_iface])
        w.writerow(["F_hop1_net", F_hop1])
        w.writerow(["share_comp_boundary", share_b])
        w.writerow(["share_comp_network", share_n])
        w.writerow(["primary", primary])
        w.writerow(["top2_bonds", ",".join(r["bond"] for r in top2)])
        w.writerow(["fout_top2", fout_top2])
        w.writerow(["c01_net_without_top2", net_wo_top2])
        w.writerow(["aa1_obr_vert", "compression_without_any_C2"])

    lines = [
        f"verdict={source}",
        f"primary={primary}",
        f"why={why}",
        f"F_interface={F_iface:.6e} (outward if >0)",
        f"F_hop1_net={F_hop1:.6e}",
        f"share_comp_boundary={share_b:.3f} share_comp_network={share_n:.3f}",
        f"comp on iface_out: n={n_comp_iface_out} fout={fout_comp_iface_out:.4e}",
        f"comp on iface_in:  n={n_comp_iface_in} fout={fout_comp_iface_in:.4e}",
        f"top2 bonds={','.join(r['bond'] for r in top2)} fout={fout_top2:.4e}",
        f"c01_net without top2={net_wo_top2:.4e}",
        f"comp ny0>0: n={n_comp_ny_pos} fout={fout_comp_ny_pos:.4e}",
        f"comp ny0<0: n={n_comp_ny_neg} fout={fout_comp_ny_neg:.4e}",
        "AA1: fn=kn*(L-L0); tension => hop1 toward ATTACH (fout_h1>0); "
        "O_BR_VERT compresses 45deg with no C2",
        "no product change, no packing/kn/topology/Proxy, M2 not judged",
    ]
    text = "\n".join(lines) + "\n"
    (OUT3 / "aa3_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
