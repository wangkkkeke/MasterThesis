# -*- coding: utf-8 -*-
"""Read-only Fn-delta audit for Case4A short. Does not run solver."""
from __future__ import annotations

from pathlib import Path
import math
import json
import csv

ROOT = Path(__file__).resolve().parent
OUTDIR = ROOT / "out-case04A_two_particle_bond_break_orf1_short"
R0 = 0.001
KN_IN = 1.0e6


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
        if L.startswith("TimeValue"):
            meta["t"] = float(lines[i + 1])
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
    """Least-squares slope through origin and free intercept; return (slope_free, intercept, slope_through_0, r2)."""
    n = len(xs)
    if n < 2:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0:
        return None
    a = num / den
    b = my - a * mx
    # through origin
    a0 = sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (a * x + b)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return dict(slope=a, intercept=b, slope_through0=a0, r2=r2, n=n)


def main() -> None:
    parts = {
        int(p.stem.split("-")[-1]): p
        for p in OUTDIR.glob("*dem-particles-*.vtk")
    }
    bonds = {
        int(p.stem.split("-")[-1]): p
        for p in OUTDIR.glob("*dem-bonds-*.vtk")
    }
    steps = sorted(set(parts) & set(bonds))
    only_p = sorted(set(parts) - set(bonds))
    only_b = sorted(set(bonds) - set(parts))
    print("aligned_steps", len(steps), "only_p", only_p[:5], "only_b", only_b[:5])

    rows = []
    for s in steps:
        p = parse_particles(parts[s])
        b = parse_bonds(bonds[s])
        assert p["step"] == s and b["step"] == s
        x1, x2 = p["pts"]
        v1, v2 = p["vel"]
        m1, m2 = p["mass"]
        dx = [x2[k] - x1[k] for k in range(3)]
        d = math.sqrt(sum(a * a for a in dx))
        nhat = [a / d for a in dx]
        dv = [v2[k] - v1[k] for k in range(3)]
        vrel_n = sum(dv[k] * nhat[k] for k in range(3))
        delta = d - 2 * R0
        px = m1 * v1[0] + m2 * v2[0]
        py = m1 * v1[1] + m2 * v2[1]
        pz = m1 * v1[2] + m2 * v2[2]
        ke = 0.5 * m1 * sum(a * a for a in v1) + 0.5 * m2 * sum(a * a for a in v2)
        # relative KE in CM frame (equal mass): 0.25*m*|v2-v1|^2 = 1/2 * mu * |dv|^2, mu=m/2
        mu = 1.0 / (1.0 / m1 + 1.0 / m2)
        ke_rel = 0.5 * mu * sum(a * a for a in dv)
        fn = b["fn"][0]
        br = b["broken"][0]
        ratio = fn / delta if abs(delta) > 1e-18 else float("nan")
        rows.append(
            dict(
                step=s,
                t=p["t"],
                d=d,
                delta=delta,
                nx=nhat[0],
                ny=nhat[1],
                nz=nhat[2],
                vrel_n=vrel_n,
                fn=fn,
                broken=br,
                v1x=v1[0],
                v2x=v2[0],
                px=px,
                py=py,
                pz=pz,
                ke=ke,
                ke_rel=ke_rel,
                fn_over_delta=ratio,
            )
        )

    # markers
    imax_d = max(rows, key=lambda r: r["delta"])
    imax_fn = max(rows, key=lambda r: abs(r["fn"]))
    # first zero-crossing of vrel_n (from + to -)
    zero = None
    for i in range(1, len(rows)):
        if rows[i - 1]["vrel_n"] > 0 and rows[i]["vrel_n"] <= 0:
            zero = rows[i]
            break

    # loading: from start until max delta (inclusive), unloading after
    i_peak = rows.index(imax_d)
    load = rows[: i_peak + 1]
    unload = rows[i_peak:]

    # filter positive delta for slope
    load_f = [r for r in load if r["delta"] > 1e-12]
    unload_f = [r for r in unload if r["delta"] > 1e-12]
    fit_L = fit_slope([r["delta"] for r in load_f], [r["fn"] for r in load_f])
    fit_U = fit_slope([r["delta"] for r in unload_f], [r["fn"] for r in unload_f])

    # hysteresis: at same delta bins compare Fn load vs unload (simple nearest)
    # sample mid elongations
    hyst = []
    for target in [1e-6, 2e-6, 3e-6, 4e-6, 5e-6]:
        L = min(load_f, key=lambda r: abs(r["delta"] - target)) if load_f else None
        U = min(unload_f, key=lambda r: abs(r["delta"] - target)) if unload_f else None
        if L and U:
            hyst.append(
                dict(
                    target=target,
                    dL=L["delta"],
                    fnL=L["fn"],
                    dU=U["delta"],
                    fnU=U["fn"],
                    dfn=L["fn"] - U["fn"],
                )
            )

    # lag between max delta and max fn
    lag_steps = imax_fn["step"] - imax_d["step"]

    # ratios summary
    ratios = [r["fn_over_delta"] for r in rows if r["delta"] > 1e-7]
    ratio_mean = sum(ratios) / len(ratios)
    ratio_min = min(ratios)
    ratio_max = max(ratios)

    # momentum
    dpx = max(abs(r["px"] - rows[0]["px"]) for r in rows)

    # write CSV series
    csv_path = ROOT / "case04A_fn_delta_series.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "step",
                "t",
                "d",
                "delta",
                "vrel_n",
                "fn",
                "broken",
                "px",
                "ke",
                "ke_rel",
                "fn_over_delta",
                "v1x",
                "v2x",
            ],
        )
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in w.fieldnames})

    summary = {
        "n_aligned": len(steps),
        "only_particle_steps": only_p,
        "only_bond_steps": only_b,
        "first": rows[0],
        "last": rows[-1],
        "max_delta": imax_d,
        "max_abs_fn": imax_fn,
        "vrel_zero_cross": zero,
        "lag_maxFn_minus_maxDelta_steps": lag_steps,
        "fit_load": fit_L,
        "fit_unload": fit_U,
        "hysteresis_samples": hyst,
        "fn_over_delta_mean": ratio_mean,
        "fn_over_delta_min": ratio_min,
        "fn_over_delta_max": ratio_max,
        "fn_over_delta_over_kn_mean": ratio_mean / KN_IN,
        "dpx_max": dpx,
        "ke_first": rows[0]["ke"],
        "ke_at_max_delta": imax_d["ke"],
        "ke_rel_at_max_delta": imax_d["ke_rel"],
        "ke_last": rows[-1]["ke"],
        "vrel_n_at_max_delta": imax_d["vrel_n"],
    }
    (ROOT / "case04A_fn_delta_audit_summary.json").write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
