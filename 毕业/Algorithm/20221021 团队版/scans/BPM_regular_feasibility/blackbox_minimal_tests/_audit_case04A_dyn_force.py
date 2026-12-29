# -*- coding: utf-8 -*-
"""Dynamics inverse force audit for Case4A short. Read-only."""
from __future__ import annotations

from pathlib import Path
import math
import json
import csv

ROOT = Path(__file__).resolve().parent
OUTDIR = ROOT / "out-case04A_two_particle_bond_break_orf1_short"
R0 = 0.001
KN_IN = 1.0e6
K_REF = KN_IN * math.pi * R0 / 2.0  # 1570.796...


def parse_particles(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"pts": [], "vel": [], "mass": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("TimeValue"):
            meta["t"] = float(lines[i + 1])
            i += 2
            continue
        if L.startswith("STEP"):
            meta["step"] = int(lines[i + 1])
            i += 2
            continue
        if L.startswith("POINTS"):
            n = int(L.split()[1])
            i += 1
            for _ in range(n):
                meta["pts"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        if L.startswith("SCALARS mass"):
            i += 2
            for _ in range(len(meta["pts"])):
                meta["mass"].append(float(lines[i].strip()))
                i += 1
            continue
        if L.startswith("VECTORS velocity"):
            i += 1
            for _ in range(len(meta["pts"])):
                meta["vel"].append([float(x) for x in lines[i].split()])
                i += 1
            continue
        i += 1
    return meta


def parse_bonds(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    meta = {"broken": [], "fn": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("STEP"):
            meta["step"] = int(lines[i + 1])
            i += 2
            continue
        if L.startswith("SCALARS broken"):
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i][0].isalpha():
                meta["broken"].extend(int(float(x)) for x in lines[i].split())
                i += 1
            continue
        if L.startswith("SCALARS normal_force"):
            i += 2
            while i < len(lines) and lines[i].strip() and not lines[i][0].isalpha():
                meta["fn"].extend(float(x) for x in lines[i].split())
                i += 1
            continue
        i += 1
    return meta


def fit_slope(xs, ys):
    n = len(xs)
    if n < 2:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0:
        return None
    a = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    b = my - a * mx
    a0 = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (a * x + b)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return dict(slope=a, intercept=b, slope_through0=a0, r2=r2, n=n)


def main() -> None:
    parts = {int(p.stem.split("-")[-1]): p for p in OUTDIR.glob("*dem-particles-*.vtk")}
    bonds = {int(p.stem.split("-")[-1]): p for p in OUTDIR.glob("*dem-bonds-*.vtk")}
    steps = sorted(set(parts) & set(bonds))

    base = []
    for s in steps:
        p = parse_particles(parts[s])
        b = parse_bonds(bonds[s])
        x1, x2 = p["pts"]
        v1, v2 = p["vel"]
        m1, m2 = p["mass"]
        dx = [x2[k] - x1[k] for k in range(3)]
        d = math.sqrt(sum(a * a for a in dx))
        nhat = [a / d for a in dx]
        dv = [v2[k] - v1[k] for k in range(3)]
        vrel_n = sum(dv[k] * nhat[k] for k in range(3))
        delta = d - 2 * R0
        # axial velocity of each particle along n (from 1 to 2)
        v1n = sum(v1[k] * nhat[k] for k in range(3))
        v2n = sum(v2[k] * nhat[k] for k in range(3))
        base.append(
            dict(
                step=s,
                t=p["t"],
                m1=m1,
                m2=m2,
                delta=delta,
                nhat=nhat,
                v1n=v1n,
                v2n=v2n,
                vrel_n=vrel_n,
                fn=b["fn"][0],
                broken=b["broken"][0],
                v1=v1,
                v2=v2,
            )
        )

    # central difference acceleration on velocity along bond axis
    # a_i = (v_{i+1}-v_{i-1}) / (t_{i+1}-t_{i-1})
    rows = []
    for i, r in enumerate(base):
        if i == 0 or i == len(base) - 1:
            continue
        dt = base[i + 1]["t"] - base[i - 1]["t"]
        if dt <= 0:
            continue
        a1n = (base[i + 1]["v1n"] - base[i - 1]["v1n"]) / dt
        a2n = (base[i + 1]["v2n"] - base[i - 1]["v2n"]) / dt
        # Force on particle from ma; bond tension: particle1 should be pulled +n if stretched
        # F1_dyn_n = m1*a1n ; expected ≈ +Fn if Fn is tension on particle1 from bond toward particle2? 
        # Convention check: if stretch, restoring force pulls 1 toward 2 (+n) and 2 toward 1 (-n)
        F1 = r["m1"] * a1n
        F2 = r["m2"] * a2n
        # For equal mass isolated pair, F1 ≈ -F2; bond tension magnitude proxy
        F_pair = 0.5 * (F1 - F2)  # if F1=+T, F2=-T => F_pair=T
        Fn = r["fn"]
        rows.append(
            dict(
                step=r["step"],
                t=r["t"],
                delta=r["delta"],
                vrel_n=r["vrel_n"],
                fn=Fn,
                a1n=a1n,
                a2n=a2n,
                F1=F1,
                F2=F2,
                F_pair=F_pair,
                F1_plus_F2=F1 + F2,
                res_F1_minus_Fn=F1 - Fn,
                res_F2_plus_Fn=F2 + Fn,
                res_Fpair_minus_Fn=F_pair - Fn,
                rel_err_Fpair=(F_pair - Fn) / Fn if abs(Fn) > 1e-12 else float("nan"),
                broken=r["broken"],
            )
        )

    # stats excluding very small Fn near start
    core = [r for r in rows if abs(r["fn"]) > 1e-4]
    def rms(vals):
        return math.sqrt(sum(v * v for v in vals) / len(vals)) if vals else float("nan")

    stats = {
        "n_dyn_frames": len(rows),
        "n_core_fn_gt_1e-4": len(core),
        "rms_F1_minus_Fn": rms([r["res_F1_minus_Fn"] for r in core]),
        "rms_F2_plus_Fn": rms([r["res_F2_plus_Fn"] for r in core]),
        "rms_Fpair_minus_Fn": rms([r["res_Fpair_minus_Fn"] for r in core]),
        "rms_F1_plus_F2": rms([r["F1_plus_F2"] for r in core]),
        "max_abs_F1_plus_F2": max(abs(r["F1_plus_F2"]) for r in core),
        "mean_rel_err_Fpair": sum(r["rel_err_Fpair"] for r in core) / len(core),
        "max_abs_rel_err_Fpair": max(abs(r["rel_err_Fpair"]) for r in core),
        "median_abs_rel_err_Fpair": sorted(abs(r["rel_err_Fpair"]) for r in core)[len(core) // 2],
    }

    # correlation F_pair vs Fn
    def corr(xs, ys):
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
        return num / den if den else float("nan")

    stats["corr_Fpair_Fn"] = corr([r["F_pair"] for r in core], [r["fn"] for r in core])
    stats["corr_F1_Fn"] = corr([r["F1"] for r in core], [r["fn"] for r in core])

    # fit F_pair vs delta on loading (until max delta)
    imax = max(range(len(rows)), key=lambda i: rows[i]["delta"])
    load = [r for r in rows[: imax + 1] if r["delta"] > 1e-12]
    unload = [r for r in rows[imax:] if r["delta"] > 1e-12]
    fit_Fpair_load = fit_slope([r["delta"] for r in load], [r["F_pair"] for r in load])
    fit_Fn_load = fit_slope([r["delta"] for r in load], [r["fn"] for r in load])
    fit_Fpair_all = fit_slope(
        [r["delta"] for r in rows if r["delta"] > 1e-12],
        [r["F_pair"] for r in rows if r["delta"] > 1e-12],
    )

    # markers
    peak = rows[imax]
    # sample table every 100 dyn steps approx
    samples = rows[0::100]

    # write CSV
    csv_path = ROOT / "case04A_dyn_force_series.csv"
    fields = [
        "step",
        "t",
        "delta",
        "vrel_n",
        "fn",
        "a1n",
        "a2n",
        "F1",
        "F2",
        "F_pair",
        "F1_plus_F2",
        "res_Fpair_minus_Fn",
        "rel_err_Fpair",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fields})

    summary = {
        "k_ref_kn_pi_r_over_2": K_REF,
        "stats": stats,
        "fit_Fpair_load": fit_Fpair_load,
        "fit_Fn_load": fit_Fn_load,
        "fit_Fpair_all": fit_Fpair_all,
        "peak_delta_frame": {
            "step": peak["step"],
            "delta": peak["delta"],
            "fn": peak["fn"],
            "F1": peak["F1"],
            "F2": peak["F2"],
            "F_pair": peak["F_pair"],
            "rel_err": peak["rel_err_Fpair"],
        },
        "samples": [
            {
                "step": r["step"],
                "delta": r["delta"],
                "fn": r["fn"],
                "F_pair": r["F_pair"],
                "F1": r["F1"],
                "F2": r["F2"],
                "rel_err": r["rel_err_Fpair"],
            }
            for r in samples
        ],
        "first_dyn": rows[0],
        "last_dyn": rows[-1],
    }
    (ROOT / "case04A_dyn_force_audit_summary.json").write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
