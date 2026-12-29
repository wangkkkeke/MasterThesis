#!/usr/bin/env python3
"""Extra first-break geometry + nearH vs coreV evolution (read-only)."""
import csv
import math

from puredem_prebreak_strata_kinematics import (
    CASES,
    ROOT,
    analyze_case,
    list_bond_steps,
    load_ff_bonds,
)


def first_break_orient(label, dirname):
    base = ROOT / "Result" / dirname
    brk = next(
        csv.DictReader(
            open(base / "monitor" / "ff_break_at_time.csv", newline="", encoding="utf-8")
        )
    )
    bid = int(float(brk["bond"]))
    step = int(float(brk["step"]))
    bx, by = float(brk["x"]), float(brk["y"])
    snap_r = None
    with open(base / "monitor" / "ff_bond_snap.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == "first_break_pre" and int(float(r["bond"])) == bid:
                snap_r = float(r["fn_over_ft"])
                bx, by = float(r["x"]), float(r["y"])
                break
    avail = [s for s in list_bond_steps(base / "vtk") if s < step]
    if not avail:
        avail = [s for s in list_bond_steps(base / "vtk") if s <= step]
    geom_step = max(avail) if avail else 0
    bonds = load_ff_bonds(base / "vtk" / f"Bond_step_{geom_step:06d}.vtk")
    hit = sorted(bonds, key=lambda b: (b["mx"] - bx) ** 2 + (b["my"] - by) ** 2)[:1]
    b = hit[0]
    dist = math.hypot(b["mx"] - bx, b["my"] - by)
    ratio_xy = abs(b["nx"]) / max(abs(b["ny"]), 1e-18)
    return dict(
        label=label,
        bid=bid,
        geom_step=geom_step,
        dist=dist,
        ogr=b["ogr"],
        ratio_xy=ratio_xy,
        db=b["db"],
        yf=b["yf"],
        snap_ratio=snap_r,
        dL=b["dL"],
    )


def main():
    print("=== first-break: snap Fn/Ft + pre-break VTK orientation ===")
    for label, d in CASES:
        info = first_break_orient(label, d)
        print(
            f"{info['label']}: bond={info['bid']} geom_step={info['geom_step']} "
            f"dist={info['dist']:.3e} ogr={info['ogr']} "
            f"abs_nx_over_ny={info['ratio_xy']:.3f} db/Rd={info['db']:.3f} "
            f"y/Rd={info['yf']:.3f} snap_Fn/Ft={info['snap_ratio']:.4f} "
            f"vtk_dL={info['dL']:.3e}"
        )

    print()
    print("=== evolution max Fn/Ft: nearH(db<0.10,H) vs coreV(db40p,V) ===")
    for label, d in CASES:
        c = analyze_case(label, d)
        if c.get("missing"):
            continue
        for s in c["stages"]:
            mx_nearH = 0.0
            mx_coreV = 0.0
            for (db, og), st in s["cross"].items():
                if st is None or st["N_ten"] == 0:
                    continue
                if og == "H" and db in ("db00_05", "db05_10"):
                    mx_nearH = max(mx_nearH, st["max_r"])
                if og == "V" and db == "db40p":
                    mx_coreV = max(mx_coreV, st["max_r"])
            print(
                f"{label} f={s['frac']:.2f} s={s['step']}: "
                f"nearH_max={mx_nearH:.3f} coreV_max={mx_coreV:.3f}"
            )


if __name__ == "__main__":
    main()
