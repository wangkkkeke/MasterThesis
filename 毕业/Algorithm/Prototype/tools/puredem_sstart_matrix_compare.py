#!/usr/bin/env python3
"""Compare s_start mechanism matrix: overlap -> relax churn -> CM/MP."""
from __future__ import annotations

import csv
import math
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TIERS = ("Rbase", "Rfine")
SVALS = ("s085", "s090", "s095")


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
            rows[i] = dict(x=float(r["x"]), y=float(r["y"]), R=float(r["R"]))
    return rows


def load_pairs(path):
    pairs = set()
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            a, b = int(r["idA"]), int(r["idB"])
            pairs.add((min(a, b), max(a, b), r["pair_type"]))
    return pairs


def audit_row(path, tag):
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r.get("tag") == tag:
                return r
    return None


def parse_meta(log_path):
    if not log_path.is_file():
        return {}
    text = log_path.read_text(encoding="utf-8", errors="ignore")
    m = re.search(
        r"initial_relax_meta: s=([0-9.eE+-]+) ov0=([0-9.eE+-]+) "
        r"ov_last=([0-9.eE+-]+) ov_tol=([0-9.eE+-]+) sweeps=(\d+) ok=(\d+)",
        text,
    )
    if not m:
        return {}
    return dict(
        s=float(m.group(1)),
        ov0=float(m.group(2)),
        ov_last=float(m.group(3)),
        ov_tol=float(m.group(4)),
        sweeps=int(m.group(5)),
        ok=int(m.group(6)),
    )


def analyze(tier, stag, log_hint):
    report = ROOT / "Result" / f"BR2_BPM_L3XBC_PUREDEM_{tier}_{stag}_s20260819u" / "report"
    out = {"tier": tier, "stag": stag}
    if not report.is_dir():
        out["missing"] = str(report)
        return out
    p0 = report / "jam_snap_initial_placed_particles.csv"
    p1 = report / "jam_snap_initial_relax_particles.csv"
    q0 = report / "jam_snap_initial_placed_pairs.csv"
    q1 = report / "jam_snap_initial_relax_pairs.csv"
    aud = report / "jam_stage_audit.csv"
    for p in (p0, p1, q0, q1, aud):
        if not p.is_file():
            out["missing"] = str(p)
            return out

    A, B = load_parts(p0), load_parts(p1)
    PA, PB = load_pairs(q0), load_pairs(q1)
    lost, new = PA - PB, PB - PA
    out["cm_lost"] = sum(1 for k in lost if k[2] == "CM")
    out["cm_new"] = sum(1 for k in new if k[2] == "CM")
    out["mp_lost"] = sum(1 for k in lost if k[2] == "MP")
    out["mp_new"] = sum(1 for k in new if k[2] == "MP")
    dt, dn = [], []
    for i in set(A) & set(B):
        R = A[i]["R"]
        dt.append(abs(B[i]["x"] - A[i]["x"]) / R)
        dn.append(abs(B[i]["y"] - A[i]["y"]) / R)
    out["dt_med"], out["dt_p95"] = pct(dt, 0.5), pct(dt, 0.95)
    out["dn_med"], out["dn_p95"] = pct(dn, 0.5), pct(dn, 0.95)

    for tag, key in (("initial_placed", "p"), ("initial_relax", "r")):
        row = audit_row(aud, tag)
        if not row:
            continue
        out[f"{key}_cm"] = int(float(row["cm"]))
        out[f"{key}_mp"] = int(float(row["mp"]))
        out[f"{key}_CMn"] = float(row["CM_Ncore"])
        out[f"{key}_MPn"] = float(row["MP_Nmid"])
        out[f"{key}_d3cm"] = float(row["d3_cm_rate"])
        out[f"{key}_d3mp"] = float(row["d3_mp_rate"])
        out[f"{key}_Zcm"] = float(row["Z_cm"])
        out[f"{key}_Zmp"] = float(row["Z_mp"])
        out[f"{key}_phicm"] = float(row["phi_cm"])
        out[f"{key}_phimp"] = float(row["phi_mp"])

    # log: Result/_sstart_{tier}_{stag}.log preferred
    log = ROOT / "Result" / f"_sstart_{tier}_{stag}.log"
    if not log.is_file():
        log = ROOT / "Result" / log_hint
    out.update(parse_meta(log))
    return out


def main():
    rows = []
    for tier in TIERS:
        for stag in SVALS:
            rows.append(analyze(tier, stag, f"_sstart_{tier}_{stag}.log"))

    print("=== s_start matrix ===")
    hdr = (
        f"{'case':<14} {'ov0':>10} {'sw':>5} {'CMl/n':>7} {'MPl/n':>7} "
        f"{'dt50':>6} {'dt95':>6} {'CMn0':>7} {'CMn1':>7} {'MPn0':>7} {'MPn1':>7} "
        f"{'d3cm0':>6} {'d3cm1':>6}"
    )
    print(hdr)
    for o in rows:
        name = f"{o['tier']}_{o['stag']}"
        if o.get("missing"):
            print(f"{name:<14} MISSING {o['missing']}")
            continue
        print(
            f"{name:<14} {o.get('ov0', float('nan')):10.3e} {o.get('sweeps', -1):5d} "
            f"{o['cm_lost']}/{o['cm_new']}{'':<3} {o['mp_lost']}/{o['mp_new']}{'':<3} "
            f"{o['dt_med']:6.3f} {o['dt_p95']:6.3f} "
            f"{o.get('p_CMn', float('nan')):7.4f} {o.get('r_CMn', float('nan')):7.4f} "
            f"{o.get('p_MPn', float('nan')):7.4f} {o.get('r_MPn', float('nan')):7.4f} "
            f"{o.get('p_d3cm', float('nan')):6.3f} {o.get('r_d3cm', float('nan')):6.3f}"
        )

    print("\n=== Rfine-Rbase gap at initial_relax (CM/Ncore, MP/Nmid) ===")
    by = {(o["tier"], o["stag"]): o for o in rows if not o.get("missing")}
    for stag in SVALS:
        a, b = by.get(("Rbase", stag)), by.get(("Rfine", stag))
        if not a or not b:
            continue
        print(
            f"{stag}: dCM/Nc={b.get('r_CMn', float('nan'))-a.get('r_CMn', float('nan')):+.4f}  "
            f"dMP/Nm={b.get('r_MPn', float('nan'))-a.get('r_MPn', float('nan')):+.4f}  "
            f"dP95|dt|={b.get('dt_p95', float('nan'))-a.get('dt_p95', float('nan')):+.3f}  "
            f"ov0 Rfine/Rbase={b.get('ov0', float('nan'))/a.get('ov0', float('nan')) if a.get('ov0') else float('nan'):.3f}"
        )


if __name__ == "__main__":
    main()
