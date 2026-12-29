#!/usr/bin/env python3
"""A/B iface-seed: placed veto + placed->relax churn compare (read-only CSVs)."""
from __future__ import annotations

import csv
import math
import os
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CASES = {
    "A_Rbase": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rbase_jamaudit_s20260819u", "report"
    ),
    "B_Rbase": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rbase_ifaceseed_s20260819u", "report"
    ),
    "A_Rfine": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rfine_jamaudit_s20260819u", "report"
    ),
    "B_Rfine": os.path.join(
        ROOT, "Result", "BR2_BPM_L3XBC_PUREDEM_Rfine_ifaceseed_s20260819u", "report"
    ),
}


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1.0 - w) + s[j] * w


def load_parts(path):
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            i = int(r["id"])
            rows[i] = dict(
                x=float(r["x"]), y=float(r["y"]), R=float(r["R"]), region=r["region"]
            )
    return rows


def load_pairs(path):
    pairs = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            a, b = int(r["idA"]), int(r["idB"])
            pt = r["pair_type"]
            gap = float(r["gap_rel"])
            pairs[(min(a, b), max(a, b), pt)] = gap
    return pairs


def load_audit_row(path, tag):
    if not os.path.isfile(path):
        return None
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == tag or r.get("stage_tag") == tag:
                return r
            # jam csv: first col may be tag
            if list(r.values()) and list(r.keys())[0] and r[list(r.keys())[0]] == tag:
                return r
    # fallback: match any field
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if any(v == tag for v in r.values()):
            return r
    return None


def tang_spacings(parts, cut_frac, Rd=0.05, depth_fac=2.0):
    """x-spacings of particles near a cut inside band set."""
    cut_y = cut_frac * Rd
    Rmean = sum(p["R"] for p in parts.values()) / max(len(parts), 1)
    depth = depth_fac * Rmean
    xs = []
    for p in parts.values():
        if abs(abs(p["y"]) - cut_y) <= depth:
            xs.append(p["x"])
    xs.sort()
    gaps = [xs[i + 1] - xs[i] for i in range(len(xs) - 1)]
    return gaps, Rmean


def period_peak_score(gaps, Rmean):
    """Fraction of gaps within 10% of 2*Rmean (lattice suspicion)."""
    if not gaps or Rmean <= 0:
        return 0.0
    target = 2.0 * Rmean
    hit = sum(1 for g in gaps if abs(g - target) <= 0.1 * Rmean)
    return hit / len(gaps)


def strip_Z_phi(parts, all_disk_parts, cut_frac, Rd=0.05, gap_tol=0.01):
    """Rough strip Z/phi near cut using iface particle set + neighbor search in set."""
    cut_y = cut_frac * Rd
    if not parts:
        return 0.0, 0.0, 0
    Rmean = sum(p["R"] for p in parts.values()) / len(parts)
    depth = 2.0 * Rmean
    strip_ids = [
        i
        for i, p in parts.items()
        if abs(abs(p["y"]) - cut_y) <= depth
    ]
    if not strip_ids:
        return 0.0, 0.0, 0
    # Z among strip
    Zsum = 0
    for i in strip_ids:
        z = 0
        pi = parts[i]
        for j in strip_ids:
            if j <= i:
                continue
            pj = parts[j]
            d = math.hypot(pi["x"] - pj["x"], pi["y"] - pj["y"])
            if d <= (pi["R"] + pj["R"]) * (1.0 + gap_tol):
                z += 1
        Zsum += z
    # each contact counted once in loop j>i, so mean Z = 2*contacts/n
    n = len(strip_ids)
    contacts = Zsum  # already one-sided
    Zmean = (2.0 * contacts / n) if n else 0.0
    area = 0.0
    for i in strip_ids:
        area += math.pi * parts[i]["R"] ** 2
    # box ~ band width unknown; use span of x * 2*depth
    xs = [parts[i]["x"] for i in strip_ids]
    box = max(max(xs) - min(xs), 1e-12) * (2.0 * depth)
    phi = area / box if box > 0 else 0.0
    zge5 = 0
    for i in strip_ids:
        z = 0
        pi = parts[i]
        for j, pj in parts.items():
            if j == i:
                continue
            d = math.hypot(pi["x"] - pj["x"], pi["y"] - pj["y"])
            if d <= (pi["R"] + pj["R"]) * (1.0 + gap_tol):
                z += 1
        if z >= 5:
            zge5 += 1
    return Zmean, phi, zge5


def analyze_case(name, report):
    p0 = os.path.join(report, "jam_snap_initial_placed_particles.csv")
    p1 = os.path.join(report, "jam_snap_initial_relax_particles.csv")
    q0 = os.path.join(report, "jam_snap_initial_placed_pairs.csv")
    q1 = os.path.join(report, "jam_snap_initial_relax_pairs.csv")
    aud = os.path.join(report, "jam_stage_audit.csv")
    out = {"name": name, "ok_files": True, "veto": []}
    for p in (p0, q0):
        if not os.path.isfile(p):
            out["ok_files"] = False
            out["veto"].append(f"missing {p}")
            return out

    A = load_parts(p0)
    PA = load_pairs(q0)
    out["n_iface_placed"] = len(A)
    out["cm0"] = sum(1 for k in PA if k[2] == "CM")
    out["mp0"] = sum(1 for k in PA if k[2] == "MP")

    # P3 period peak on CM/MP near cuts
    g_cm, Rm = tang_spacings(A, 0.30)
    g_mp, _ = tang_spacings(A, 0.80)
    out["period_cm"] = period_peak_score(g_cm, Rm)
    out["period_mp"] = period_peak_score(g_mp, Rm)
    Zcm, phicm, z5cm = strip_Z_phi(A, A, 0.30)
    Zmp, phimp, z5mp = strip_Z_phi(A, A, 0.80)
    out["Z_cm"], out["phi_cm"], out["z5_cm"] = Zcm, phicm, z5cm
    out["Z_mp"], out["phi_mp"], out["z5_mp"] = Zmp, phimp, z5mp

    # veto gates (absolute conservative)
    if out["period_cm"] >= 0.70 or out["period_mp"] >= 0.70:
        out["veto"].append(
            f"period peak cm={out['period_cm']:.2f} mp={out['period_mp']:.2f}"
        )
    if Zcm >= 4.5 or Zmp >= 4.5:
        out["veto"].append(f"Z high cm={Zcm:.2f} mp={Zmp:.2f}")
    if z5cm >= max(3, len(A) // 10) or z5mp >= max(3, len(A) // 10):
        out["veto"].append(f"Z>=5 count cm={z5cm} mp={z5mp}")
    if phicm >= 0.85 or phimp >= 0.85:
        out["veto"].append(f"phi cap cm={phicm:.2f} mp={phimp:.2f}")

    # relax metrics if present
    if os.path.isfile(p1) and os.path.isfile(q1):
        B = load_parts(p1)
        PB = load_pairs(q1)
        lost = set(PA) - set(PB)
        new = set(PB) - set(PA)
        out["cm_lost"] = sum(1 for k in lost if k[2] == "CM")
        out["cm_new"] = sum(1 for k in new if k[2] == "CM")
        out["mp_lost"] = sum(1 for k in lost if k[2] == "MP")
        out["mp_new"] = sum(1 for k in new if k[2] == "MP")
        dn, dt = [], []
        common = set(A) & set(B)
        for i in common:
            R = A[i]["R"]
            dn.append(abs(B[i]["y"] - A[i]["y"]) / R)
            dt.append(abs(B[i]["x"] - A[i]["x"]) / R)
        out["dt_med"] = pct(dt, 0.5)
        out["dt_p95"] = pct(dt, 0.95)
        out["dn_med"] = pct(dn, 0.5)
        out["dn_p95"] = pct(dn, 0.95)
        out["n_common"] = len(common)
    else:
        out["relax"] = False

    # audit row initial_relax if any
    if os.path.isfile(aud):
        with open(aud, newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        out["audit_cols"] = list(rows[0].keys()) if rows else []
        for r in rows:
            tag = r.get("tag") or r.get("stage") or ""
            if "initial_relax" in str(r.values()) or tag == "initial_relax":
                out["audit_relax"] = r
                break
            # try first column
            vals = list(r.values())
            if vals and vals[0] == "initial_relax":
                out["audit_relax"] = r
                break

    return out


def main():
    results = {}
    for name, d in CASES.items():
        results[name] = analyze_case(name, d)

    print("=== placed veto / topology ===")
    for name, o in results.items():
        if not o.get("ok_files"):
            print(f"{name}: MISSING {o.get('veto')}")
            continue
        v = "VETO " + "; ".join(o["veto"]) if o["veto"] else "PASS"
        print(
            f"{name}: ifaceN={o['n_iface_placed']} CM0={o['cm0']} MP0={o['mp0']}  "
            f"Zcm/mp={o['Z_cm']:.2f}/{o['Z_mp']:.2f}  "
            f"phicm/mp={o['phi_cm']:.2f}/{o['phi_mp']:.2f}  "
            f"period={o['period_cm']:.2f}/{o['period_mp']:.2f}  [{v}]"
        )

    print("\n=== placed -> relax churn ===")
    for name, o in results.items():
        if "cm_lost" not in o:
            print(f"{name}: (no relax snaps)")
            continue
        print(
            f"{name}: CM lost/new={o['cm_lost']}/{o['cm_new']}  "
            f"MP lost/new={o['mp_lost']}/{o['mp_new']}  "
            f"|dt|/R med/P95={o['dt_med']:.3f}/{o['dt_p95']:.3f}  "
            f"|dn|/R med/P95={o['dn_med']:.3f}/{o['dn_p95']:.3f}"
        )

    print("\n=== A vs B (Rbase / Rfine) ===")
    for tier in ("Rbase", "Rfine"):
        a, b = results.get(f"A_{tier}"), results.get(f"B_{tier}")
        if not a or not b or "cm_lost" not in a or "cm_lost" not in b:
            print(f"{tier}: incomplete")
            continue
        print(
            f"{tier}: dCM_lost={b['cm_lost']-a['cm_lost']:+d}  "
            f"dCM_new={b['cm_new']-a['cm_new']:+d}  "
            f"dMP_lost={b['mp_lost']-a['mp_lost']:+d}  "
            f"dMP_new={b['mp_new']-a['mp_new']:+d}  "
            f"dP95|dt|/R={b['dt_p95']-a['dt_p95']:+.3f}"
        )
        if b.get("veto"):
            print(f"  B {tier} vetoed: {b['veto']}")


if __name__ == "__main__":
    main()
