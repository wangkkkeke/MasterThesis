#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read-only audit: Phase-1 UCS vs Phase-2 kn-scan elastic protocol."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.stdout.reconfigure(encoding="utf-8")

H0, W0, TH = 0.10, 0.05, 0.005
A = W0 * TH
V_LOAD = 2.0e-2
FIT_LO_DEF, FIT_HI_DEF = 5.0e-5, 2.0e-4  # 0.1–0.4 * EPS_A_MAX
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]
KNS = [
    ("P1_baseline", None, "BR2_BPM_CAL_elastic_ucs_Rbase_s{s}u"),
    ("kn0.5x", 1.2e8, "BR2_BPM_CAL_elastic_ucs_Rbase_kn1.200e+08_s{s}u"),
    ("kn1.0x", 2.4e8, "BR2_BPM_CAL_elastic_ucs_Rbase_kn2.400e+08_s{s}u"),
    ("kn2.0x", 4.8e8, "BR2_BPM_CAL_elastic_ucs_Rbase_kn4.800e+08_s{s}u"),
    ("kn4.0x", 9.6e8, "BR2_BPM_CAL_elastic_ucs_Rbase_kn9.600e+08_s{s}u"),
]


def load_curve(base: Path):
    p = base / "sigma_eps.csv"
    rows = []
    with open(p, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            rows.append(
                {
                    "step": int(r["step"]),
                    "uy": float(r["uy"]),
                    "eps_a": float(r["eps_a"]),
                    "eps_lat": float(r["eps_lat"]),
                    "F": float(r["F_avg"]),
                    "sig": float(r["sigma"]),
                    "nu": float(r["nu_inst"]),
                }
            )
    return rows


def load_fit(base: Path):
    p = base / "E_nu_fit.csv"
    if not p.exists():
        return {}
    with open(p, encoding="utf-8", errors="replace") as f:
        return next(csv.DictReader(f))


def ols_with_intercept(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan"), float("nan"), float("nan")
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den < 1e-30:
        return float("nan"), float("nan"), float("nan")
    slope = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / den
    intercept = my - slope * mx
    ss_res = sum((ys[i] - (intercept + slope * xs[i])) ** 2 for i in range(n))
    ss_tot = sum((y - my) ** 2 for y in ys)
    R2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-30 else float("nan")
    return slope, intercept, R2


def ols_through_origin(xs, ys):
    # matches driver's R2 predictor pred=E*eps (inconsistent with intercept LS)
    n = len(xs)
    if n < 3:
        return float("nan"), float("nan")
    see = sum(x * x for x in xs)
    sxe = sum(xs[i] * ys[i] for i in range(n))
    if see < 1e-30:
        return float("nan"), float("nan")
    E = sxe / see
    my = sum(ys) / n
    ss_res = sum((ys[i] - E * xs[i]) ** 2 for i in range(n))
    ss_tot = sum((y - my) ** 2 for y in ys)
    R2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-30 else float("nan")
    return E, R2


def driver_style_E(xs, ys):
    # same as driver: OLS slope WITH intercept
    return ols_with_intercept(xs, ys)


def best_window(rows, min_pts=4):
    """Search contiguous sample indices for best R2 linear window (intercept LS)."""
    best = None
    n = len(rows)
    # only use samples with eps_a > 0
    idxs = [i for i, r in enumerate(rows) if r["eps_a"] > 1e-12]
    for i0 in range(len(idxs)):
        for i1 in range(i0 + min_pts - 1, len(idxs)):
            sl = idxs[i0 : i1 + 1]
            xs = [rows[i]["eps_a"] for i in sl]
            ys = [rows[i]["sig"] for i in sl]
            # require span
            if max(xs) - min(xs) < 5e-5:
                continue
            E, b, R2 = ols_with_intercept(xs, ys)
            if R2 != R2:
                continue
            # prefer high R2; tie-break by longer span
            score = (R2, max(xs) - min(xs), len(sl))
            cand = (score, E, b, R2, min(xs), max(xs), len(sl))
            if best is None or cand[0] > best[0]:
                best = cand
    if best is None:
        return None
    _, E, b, R2, elo, ehi, npt = best
    return E, b, R2, elo, ehi, npt


def summarize_case(label, kn, base: Path):
    rows = load_curve(base)
    fit = load_fit(base)
    last = rows[-1]
    # wall strain
    eps_wall = [r["uy"] / H0 for r in rows]
    # eps_a vs wall
    max_eps_err = max(abs(r["eps_a"] - r["uy"] / H0) for r in rows)
    # monotonic / flatness of F in default fit window
    win = [r for r in rows if FIT_LO_DEF <= r["eps_a"] <= FIT_HI_DEF]
    xs = [r["eps_a"] for r in win]
    ys = [r["sig"] for r in win]
    E_int, b_int, R2_int = driver_style_E(xs, ys) if len(xs) >= 3 else (
        float("nan"),
        float("nan"),
        float("nan"),
    )
    E_ori, R2_ori = ols_through_origin(xs, ys) if len(xs) >= 3 else (
        float("nan"),
        float("nan"),
    )
    # reported driver E / R2
    E_rep = float(fit.get("E_model", "nan"))
    R2_rep = float(fit.get("R2", "nan")) if "R2" in fit else float("nan")
    nu_rep = float(fit.get("nu_model", "nan"))
    dt = float(fit.get("dt", "nan")) if "dt" in fit else float("nan")
    dt_cfl = float(fit.get("dt_cfl", "nan")) if "dt_cfl" in fit else float("nan")
    # if no dt in fit (Phase1), infer from uy step
    if dt != dt and len(rows) >= 3:
        # uy = V_LOAD * dt * step => dt = uy/(V_LOAD*step)
        for r in rows[1:]:
            if r["step"] > 0 and r["uy"] > 0:
                dt = r["uy"] / (V_LOAD * r["step"])
                break
        if kn and kn == kn:
            # reconstruct dt_cfl needs Rmean unknown; skip
            pass

    elat_nz = sum(1 for r in rows if abs(r["eps_lat"]) > 0.0)
    # dF/deps in mid window
    if len(win) >= 2:
        dF = win[-1]["F"] - win[0]["F"]
        deps = win[-1]["eps_a"] - win[0]["eps_a"]
        dFdE = dF / deps if abs(deps) > 1e-18 else float("nan")
    else:
        dFdE = float("nan")

    bw = best_window(rows)
    # secant E at end: sig/eps
    E_sec = last["sig"] / last["eps_a"] if last["eps_a"] > 1e-12 else float("nan")

    # quasi-static check: relative F variation in last 30% of run
    n = len(rows)
    late = rows[int(0.7 * n) :]
    Fmean = sum(r["F"] for r in late) / max(len(late), 1)
    Fstd = (
        math.sqrt(sum((r["F"] - Fmean) ** 2 for r in late) / max(len(late), 1))
        if late
        else float("nan")
    )
    Fcv = Fstd / Fmean if Fmean > 1e-12 else float("nan")

    return {
        "label": label,
        "kn": kn,
        "seed": None,
        "base": base.name,
        "N": len(rows),
        "eps_last": last["eps_a"],
        "uy_last": last["uy"],
        "eps_wall_last": last["uy"] / H0,
        "max_eps_err": max_eps_err,
        "F0": rows[1]["F"] if len(rows) > 1 else float("nan"),
        "F_last": last["F"],
        "sig_last": last["sig"],
        "sig0": rows[1]["sig"] if len(rows) > 1 else float("nan"),
        "dFdE_fitwin": dFdE,
        "E_sec": E_sec,
        "E_int": E_int,
        "b_int": b_int,
        "R2_int": R2_int,
        "E_ori": E_ori,
        "R2_ori": R2_ori,
        "E_rep": E_rep,
        "R2_rep": R2_rep,
        "nu_rep": nu_rep,
        "elat_nz": elat_nz,
        "elat_last": last["eps_lat"],
        "dt": dt,
        "dt_cfl": dt_cfl,
        "dt_ratio": (dt / dt_cfl) if (dt == dt and dt_cfl == dt_cfl and dt_cfl > 0) else float("nan"),
        "Fcv_late": Fcv,
        "bw": bw,
        "nfit_win": len(win),
    }


def fmt(x, p=3):
    if x != x:
        return "nan"
    return f"{x:.{p}e}"


def main():
    print("=" * 72)
    print("PROTOCOL FACTS (from driver_br2_bpm_cal.c)")
    print("=" * 72)
    print(
        f"H0={H0} W0={W0} t={TH} A={A:.3e}\n"
        f"eps_a = (dy_top-dy_bot)/H0 = uy/H0  (grips: +0.5 uy / -0.5 uy)\n"
        f"sigma = 0.5(|Fbot|+|Ftop|)/A\n"
        f"fit window DEFAULT: [{FIT_LO_DEF:.1e}, {FIT_HI_DEF:.1e}]\n"
        f"E_fit = OLS slope WITH intercept; R2_rep uses pred=E*eps (NO intercept) — inconsistent\n"
        f"eps_lat: mid-band gauge |y0|<0.1*H0 span (xmax-xmin); else 0\n"
        f"dt = min(5e-7, 0.15*sqrt(m/kn)); DEM_DAMP=0.995/step"
    )

    # ---- seed19 detailed curve dump ----
    print("\n" + "=" * 72)
    print("SEED19 RAW CURVE SUMMARY (Phase1 vs kn1.0x)")
    print("=" * 72)
    for lab, kn, pat in [
        ("P1", 2.4e8, "BR2_BPM_CAL_elastic_ucs_Rbase_s20260819u"),
        ("P2_kn1x", 2.4e8, "BR2_BPM_CAL_elastic_ucs_Rbase_kn2.400e+08_s20260819u"),
    ]:
        base = ROOT / "Result" / pat
        rows = load_curve(base)
        print(f"\n--- {lab} ---")
        print(
            f"{'step':>6} {'uy':>10} {'eps_a':>10} {'eps_w':>10} {'eps_lat':>10} "
            f"{'F':>10} {'sig_MPa':>10} {'nu':>9}"
        )
        for r in rows:
            if r["step"] % 1000 != 0 and r["step"] not in (0, 200, 600, 1000):
                continue
            print(
                f"{r['step']:6d} {r['uy']:10.3e} {r['eps_a']:10.3e} "
                f"{r['uy']/H0:10.3e} {r['eps_lat']:10.3e} {r['F']:10.3e} "
                f"{r['sig']/1e6:10.4f} {r['nu']:9.4f}"
            )

    # ---- all cases table ----
    print("\n" + "=" * 72)
    print("ALL CASES: default fit window + best window + dt")
    print("=" * 72)
    print(
        f"{'tag':>10} {'seed':>8} {'F0':>8} {'Flast':>8} {'Esec_GPa':>9} "
        f"{'Eint_GPa':>9} {'R2int':>8} {'R2ori':>8} {'Erep':>9} {'R2rep':>9} "
        f"{'nu':>7} {'elatNZ':>6} {'dt/cfl':>7} {'bestR2':>7} {'bestE':>9}"
    )
    groups = {}
    for label, kn, pat in KNS:
        rows_g = []
        for s in SEEDS:
            base = ROOT / "Result" / pat.format(s=s)
            if not (base / "sigma_eps.csv").exists():
                print(f"{label:>10} {s:>8} MISSING")
                continue
            c = summarize_case(label, kn, base)
            c["seed"] = s
            bw = c["bw"]
            bestR2 = bw[2] if bw else float("nan")
            bestE = bw[0] / 1e9 if bw else float("nan")
            print(
                f"{label:>10} {s:8d} {c['F0']:8.1f} {c['F_last']:8.1f} "
                f"{c['E_sec']/1e9:9.3f} {c['E_int']/1e9:9.3f} {c['R2_int']:8.3f} "
                f"{c['R2_ori']:8.1f} {c['E_rep']/1e9:9.3f} {c['R2_rep']:9.1f} "
                f"{c['nu_rep']:7.3f} {c['elat_nz']:6d} {c['dt_ratio']:7.3f} "
                f"{bestR2:7.3f} {bestE:9.3f}"
            )
            rows_g.append(c)
        groups[label] = rows_g

    # ---- mean kn table ----
    print("\n" + "=" * 72)
    print("MEAN OVER SEEDS")
    print("=" * 72)
    print(
        f"{'tag':>10} {'Esec':>8} {'Eint':>8} {'R2int':>8} {'F0':>8} {'Flast':>8} "
        f"{'elatNZ':>7} {'dt/cfl':>7} {'bestE':>8} {'bestR2':>8}"
    )
    for label, _, _ in KNS:
        rs = groups.get(label, [])
        if not rs:
            continue

        def m(key, fn=None):
            xs = []
            for r in rs:
                v = r[key] if fn is None else fn(r)
                if v == v:
                    xs.append(v)
            return sum(xs) / len(xs) if xs else float("nan")

        print(
            f"{label:>10} {m('E_sec')/1e9:8.3f} {m('E_int')/1e9:8.3f} "
            f"{m('R2_int'):8.3f} {m('F0'):8.1f} {m('F_last'):8.1f} "
            f"{m('elat_nz'):7.1f} {m('dt_ratio'):7.3f} "
            f"{m('bw', lambda r: r['bw'][0]/1e9 if r['bw'] else float('nan')):8.3f} "
            f"{m('bw', lambda r: r['bw'][2] if r['bw'] else float('nan')):8.3f}"
        )

    # ---- Phase1 vs P2 kn1x head-to-head ----
    print("\n" + "=" * 72)
    print("PHASE1 vs P2 kn=2.4e8 (same seed): WHY ~10x?")
    print("=" * 72)
    for s in SEEDS:
        p1 = summarize_case("P1", 2.4e8, ROOT / "Result" / f"BR2_BPM_CAL_elastic_ucs_Rbase_s{s}u")
        p2 = summarize_case(
            "P2",
            2.4e8,
            ROOT / "Result" / f"BR2_BPM_CAL_elastic_ucs_Rbase_kn2.400e+08_s{s}u",
        )
        print(
            f"seed={s}\n"
            f"  P1: F0={p1['F0']:.1f} Flast={p1['F_last']:.1f} "
            f"Esec={p1['E_sec']/1e9:.3f}GPa Eint={p1['E_int']/1e9:.3f} "
            f"R2int={p1['R2_int']:.3f} elatNZ={p1['elat_nz']} "
            f"sig_last={p1['sig_last']/1e6:.3f}MPa\n"
            f"  P2: F0={p2['F0']:.1f} Flast={p2['F_last']:.1f} "
            f"Esec={p2['E_sec']/1e9:.3f}GPa Eint={p2['E_int']/1e9:.3f} "
            f"R2int={p2['R2_int']:.3f} elatNZ={p2['elat_nz']} "
            f"sig_last={p2['sig_last']/1e6:.3f}MPa\n"
            f"  ratio Flast P1/P2={p1['F_last']/p2['F_last']:.2f}  "
            f"Esec P1/P2={p1['E_sec']/p2['E_sec']:.2f}  "
            f"max|eps_a-uy/H0| P1={p1['max_eps_err']:.2e} P2={p2['max_eps_err']:.2e}"
        )

    print("\n" + "=" * 72)
    print("DIAGNOSIS KEYS")
    print("=" * 72)
    print(
        "1) eps_a vs wall: if max_eps_err~0, axial strain definition OK.\n"
        "2) If Flast≈F0 (flat σ–ε) → no real linear rising segment; R2_ori≪0 expected.\n"
        "3) R2_rep uses through-origin predictor while E_fit has intercept → R2 can be <<0 even if slope OK.\n"
        "4) elatNZ=0 → mid-band width never changes → nu forced 0 (measurement failure or no lateral motion).\n"
        "5) P1 rising F vs P2 flat F at same kn/seed → not kn physics; protocol/binary/runtime difference."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
