# -*- coding: utf-8 -*-
"""
M1 seed22 vs seed19 first-break competition (read-only).
No model/param changes. Distinguishes kinematic extreme vs strength race vs topo/boundary.
"""
from __future__ import annotations

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import puredem_firstbreak_competition_audit as aud  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")

RD = 0.05
BAND = 0.0175
FT = 500.0
FF = 2
POLAR_Y = 0.80
CORE_Y = 0.30

CASES = [
    ("s19_outer", 20260819, 0.813, "polar"),
    ("s22_near", 20260822, 0.327, "mid~core"),
]


def zone(yf: float) -> str:
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1 - w) + s[j] * w


def gap12(r1, r2):
    if r1 != r1 or r2 != r2 or r1 <= 0:
        return float("nan")
    return 1.0 - r2 / r1


def flatness(ratios):
    """1 - mean(r_i)/r1 for i=2..n ; higher = more isolated peak."""
    if not ratios or ratios[0] <= 0:
        return float("nan")
    r1 = ratios[0]
    tail = ratios[1:]
    if not tail:
        return float("nan")
    return 1.0 - (sum(tail) / len(tail)) / r1


def plate_gap(x, y, R):
    """Approximate radial gap to circle wall Rd (plate seating proxy)."""
    r = math.hypot(x, y)
    return (RD - (r + R))


def analyze(seed: int):
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_m1_brk_s{seed}u"
    brk = aud.load_break(base)
    step = int(float(brk["step"]))
    bid = int(float(brk["bond"]))
    snap = aud.load_pre_snap(base, bid)

    vtk_step, bond_vtk = aud.pick_pre_bond_vtk(base, step)
    part0 = base / "vtk" / "Particle_step_000000.vtk"
    partb = base / "vtk" / f"Particle_step_{vtk_step:06d}.vtk"
    bond0 = base / "vtk" / "Bond_step_000000.vtk"

    parts, id_list = aud.load_particles_U(part0, partb)
    b0_all, _ = aud.load_bonds_vtk(bond0, band=1e9, only_ff=False)
    p0pts, _, _, pd0 = aud.parse_vtk_unstructured(part0)
    id0 = [int(v) for v in pd0.get("sphere_id", range(len(p0pts)))]
    aud.resolve_sphere_ids(b0_all, id0)
    pair_type = {frozenset((b["sa"], b["sb"])): b["ptype"] for b in b0_all}
    adj, _ = aud.build_topo(b0_all)

    # radii from particle0
    rad = {}
    for i, sid in enumerate(id0):
        # try radius in point_data
        pass
    # parse radius if present
    _, _, _, pd0b = aud.parse_vtk_unstructured(part0)
    Rarr = pd0b.get("radius") or pd0b.get("R") or pd0b.get("sphere_radius")
    if Rarr:
        for i, sid in enumerate(id0):
            rad[sid] = float(Rarr[i])
    else:
        for sid, p in parts.items():
            rad[sid] = 0.002  # fallback ~Rmean

    bonds, _ = aud.load_bonds_vtk(bond_vtk, band=BAND, only_ff=True)
    aud.resolve_sphere_ids(bonds, id_list)

    # Prefer first_break_pre snap ratios for ALL bonds when available
    snap_all = {}
    snap_path = base / "monitor" / "ff_bond_snap.csv"
    if snap_path.exists():
        with open(snap_path, encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f):
                if row.get("tag") != "first_break_pre":
                    continue
                snap_all[int(float(row["bond"]))] = row

    have = {b["bid"]: b for b in bonds}
    # ensure break bond
    if bid not in have:
        # inject from b0 + snap
        b0 = next((b for b in b0_all if b["bid"] == bid and b["ptype"] == FF), None)
        if b0 is None:
            raise RuntimeError(f"break bond {bid} missing")
        bonds.append(
            dict(
                bid=bid,
                sa=b0["sa"],
                sb=b0["sb"],
                mx=b0["mx"],
                my=b0["my"],
                rf=b0["rf"],
                yf=b0["yf"],
                zone=aud.zone_of(b0["mx"], b0["my"]),
                nx=b0["nx"],
                ny=b0["ny"],
                fn=float(snap["fn"]) if snap else FT,
                ratio=float(snap["fn_over_ft"]) if snap else 1.0,
                L0=b0.get("L0", float("nan")),
                dL=float("nan"),
                ptype=FF,
            )
        )
        have[bid] = bonds[-1]

    for b in bonds:
        sid = b["bid"]
        if sid in snap_all:
            b["fn"] = float(snap_all[sid]["fn"])
            b["ft"] = float(snap_all[sid]["ft"])
            b["ratio"] = float(snap_all[sid]["fn_over_ft"])
            b["region_snap"] = snap_all[sid].get("region", "")
        sa, sb = b.get("sa", -1), b.get("sb", -1)
        pa, pb = parts.get(sa), parts.get(sb)
        if pa and pb:
            dUx = pb["ux"] - pa["ux"]
            dUy = pb["uy"] - pa["uy"]
            # bond axis from rest geometry
            ax = pb["x0"] - pa["x0"] if "x0" in pa else (b.get("nx", 0) * b.get("L0", 1))
            ay = pb["y0"] - pa["y0"] if "y0" in pa else (b.get("ny", 1) * b.get("L0", 1))
            # use current centers if available
            if "x" in pa and "x" in pb:
                ax = pb["x"] - pa["x"]
                ay = pb["y"] - pa["y"]
            L = math.hypot(ax, ay)
            if L < 1e-18:
                nx, ny = b.get("nx", 0.0), b.get("ny", 1.0)
            else:
                nx, ny = ax / L, ay / L
            b["dUx"], b["dUy"] = dUx, dUy
            b["dU"] = math.hypot(dUx, dUy)
            b["dUn"] = dUx * nx + dUy * ny  # extension along bond
            b["Ua"] = math.hypot(pa["ux"], pa["uy"])
            b["Ub"] = math.hypot(pb["ux"], pb["uy"])
            b["Umag"] = 0.5 * (b["Ua"] + b["Ub"])
            b["Uya"] = abs(pa["uy"])
            b["Uyb"] = abs(pb["uy"])
            b["Uy"] = 0.5 * (b["Uya"] + b["Uyb"])
            # positions at break
            xa, ya = pa.get("x", pa.get("x0", 0)), pa.get("y", pa.get("y0", 0))
            xb, yb = pb.get("x", pb.get("x0", 0)), pb.get("y", pb.get("y0", 0))
            # prefer deformed
            if "ux" in pa:
                xa = pa.get("x0", xa) + pa["ux"] if "x0" in pa else xa
                ya = pa.get("y0", ya) + pa["uy"] if "y0" in pa else ya
                xb = pb.get("x0", xb) + pb["ux"] if "x0" in pb else xb
                yb = pb.get("y0", yb) + pb["uy"] if "y0" in pb else yb
            Ra, Rb = rad.get(sa, 0.002), rad.get(sb, 0.002)
            b["gap_a"] = plate_gap(xa, ya, Ra)
            b["gap_b"] = plate_gap(xb, yb, Rb)
            b["gap_min"] = min(b["gap_a"], b["gap_b"])
            b["r_a"] = math.hypot(xa, ya) / RD
            b["r_b"] = math.hypot(xb, yb) / RD
            b["db_min"] = 1.0 - max(b["r_a"], b["r_b"])  # wall proximity
            # free-edge / corridor: distance to |x|=BAND
            b["dx_band_a"] = BAND - abs(xa)
            b["dx_band_b"] = BAND - abs(xb)
            b["dx_band_min"] = min(b["dx_band_a"], b["dx_band_b"])
        else:
            for k in (
                "dUx",
                "dUy",
                "dU",
                "dUn",
                "Umag",
                "Uy",
                "Ua",
                "Ub",
                "gap_min",
                "db_min",
                "dx_band_min",
            ):
                b[k] = float("nan")

        if sa >= 0 and sb >= 0:
            zffa, zpfa, zffb, zpfb = aud.coord_Z(adj, sa, sb, pair_type)
            b["Z_ff_min"] = min(zffa, zffb)
            b["Z_ff_mean"] = 0.5 * (zffa + zffb)
            b["Z_pf_min"] = min(zpfa, zpfb)
        else:
            b["Z_ff_min"] = b["Z_ff_mean"] = b["Z_pf_min"] = float("nan")

        b["zone"] = zone(abs(b["my"]) / RD if "my" in b else b.get("yf", 0))

    # dL from VTK if present
    for b in bonds:
        if "dL" not in b or b["dL"] != b["dL"]:
            # leave nan
            pass

    # ranks
    order = sorted(bonds, key=lambda b: b["ratio"], reverse=True)
    for rank, b in enumerate(order, 1):
        b["rank"] = rank

    # 2-hop
    for b in bonds:
        seeds = [s for s in (b.get("sa", -1), b.get("sb", -1)) if s >= 0]
        if not seeds:
            b["med2"] = b["max2"] = b["Q_iso"] = float("nan")
            b["n2"] = 0
            b["top5_2"] = []
            continue
        verts = aud.hops2_particles(adj, seeds)
        neigh = []
        for ob in bonds:
            if ob["bid"] == b["bid"]:
                continue
            if ob.get("sa") in verts or ob.get("sb") in verts:
                neigh.append(ob)
        ratios = sorted([ob["ratio"] for ob in neigh], reverse=True)
        ten = [r for r in ratios if r > 0]
        b["n2"] = len(neigh)
        b["med2"] = pct(ten, 0.5) if ten else pct(ratios, 0.5)
        b["max2"] = max(ten) if ten else (max(ratios) if ratios else float("nan"))
        b["p90_2"] = pct(ten, 0.90) if ten else float("nan")
        med = b["med2"] if b["med2"] == b["med2"] and b["med2"] > 0 else 1e-12
        b["Q_iso"] = b["ratio"] / med
        b["top5_2"] = ratios[:5]
        b["flat5_2"] = flatness(ratios[:5]) if len(ratios) >= 5 else flatness(ratios)
        b["flat10_2"] = flatness(ratios[:10]) if len(ratios) >= 2 else float("nan")

    fb = next(b for b in bonds if b["bid"] == bid)
    top20 = order[:20]
    top5 = order[:5]
    top10 = order[:10]

    zc20 = defaultdict(int)
    for b in top20:
        zc20[b["zone"]] += 1

    # polar/core ΔL+ from snap+geom: use tensile dUn as proxy if dL missing
    outer_ext, core_ext = [], []
    for b in bonds:
        ext = b.get("dUn", float("nan"))
        if ext != ext or ext <= 0:
            continue
        yf = abs(b["my"]) / RD
        if yf >= 0.60:
            outer_ext.append(ext)
        if yf < CORE_Y:
            core_ext.append(ext)

    # mapx hits at break for plate contact count
    hits = list((base / "report").glob(f"mapx_hits_{step:06d}.csv"))
    if not hits:
        hits = sorted((base / "report").glob("mapx_hits_*.csv"))
        hits = [h for h in hits if int(h.stem.split("_")[-1]) <= step][-1:]
    n_car_t = n_car_b = 0
    if hits:
        with open(hits[-1], encoding="utf-8", errors="replace") as f:
            for row in csv.DictReader(f):
                if row["plate"] == "top":
                    n_car_t += 1
                else:
                    n_car_b += 1

    return dict(
        seed=seed,
        base=base,
        step=step,
        vtk_step=vtk_step,
        bid=bid,
        fb=fb,
        bonds=bonds,
        top20=top20,
        top5=top5,
        top10=top10,
        zc20=dict(zc20),
        gap=gap12(top20[0]["ratio"], top20[1]["ratio"]) if len(top20) > 1 else float("nan"),
        flat5=flatness([b["ratio"] for b in top5]),
        flat10=flatness([b["ratio"] for b in top10]),
        dLp_outer_p95=pct(outer_ext, 0.95),
        dLp_core_p95=pct(core_ext, 0.95),
        n_car=(n_car_t, n_car_b),
        n_ff=len(bonds),
        snap=snap,
    )


def dump_case(tag, label, A):
    fb = A["fb"]
    print(f"\n{'='*72}")
    print(f"{tag}  seed={A['seed']}  label={label}")
    print(
        f"first_break bond={A['bid']} step={A['step']} vtk={A['vtk_step']} "
        f"y/Rd={fb['my']/RD:+.3f} |y|/Rd={abs(fb['my'])/RD:.3f} zone={fb['zone']} "
        f"rank={fb['rank']}/{A['n_ff']}"
    )
    print(
        f"Fn/Ft={fb['ratio']:.4f}  Δ_gap(1-r2/r1)={A['gap']:.4f}  "
        f"flat5={A['flat5']:.4f} flat10={A['flat10']:.4f}"
    )
    print(f"Top-20 zone counts: {A['zc20']}")
    print(f"Plate carriers (mapx_hits): top={A['n_car'][0]} bot={A['n_car'][1]}")
    print(
        f"corridor ΔUn+ P95  outer(|y|>=0.6)={A['dLp_outer_p95']:.3e}  "
        f"core(|y|<0.3)={A['dLp_core_p95']:.3e}"
    )

    print("\n--- Top-20 Fn/Ft ---")
    print(
        f"{'rk':>3} {'bid':>5} {'Fn/Ft':>7} {'zone':6} {'y/Rd':>7} "
        f"{'|U|':>9} {'|Uy|':>9} {'dUn':>10} {'db':>6} {'gap':>8} {'Zff':>4}"
    )
    for b in A["top20"]:
        mark = " *" if b["bid"] == A["bid"] else "  "
        print(
            f"{b['rank']:3d}{mark}{b['bid']:5d} {b['ratio']:7.4f} {b['zone']:6} "
            f"{b['my']/RD:+7.3f} {b.get('Umag', float('nan')):9.2e} "
            f"{b.get('Uy', float('nan')):9.2e} {b.get('dUn', float('nan')):10.3e} "
            f"{b.get('db_min', float('nan')):6.3f} {b.get('gap_min', float('nan')):8.2e} "
            f"{b.get('Z_ff_min', float('nan')):4.0f}"
        )

    print("\n--- First-break endpoints / local ---")
    print(
        f"  |U|_avg={fb.get('Umag', float('nan')):.3e}  "
        f"|Ua|={fb.get('Ua', float('nan')):.3e} |Ub|={fb.get('Ub', float('nan')):.3e}"
    )
    print(
        f"  |Uy|_avg={fb.get('Uy', float('nan')):.3e}  "
        f"ΔU={fb.get('dU', float('nan')):.3e}  ΔUn={fb.get('dUn', float('nan')):.3e}"
    )
    print(
        f"  wall db_min={fb.get('db_min', float('nan')):.4f}  "
        f"plate_gap_min={fb.get('gap_min', float('nan')):.3e}  "
        f"dx_to_band={fb.get('dx_band_min', float('nan')):.3e}"
    )
    print(
        f"  Z_ff_min={fb.get('Z_ff_min', float('nan')):.1f}  "
        f"Z_ff_mean={fb.get('Z_ff_mean', float('nan')):.1f}  "
        f"Z_pf_min={fb.get('Z_pf_min', float('nan')):.1f}"
    )
    print(
        f"  2-hop: n={fb.get('n2', 0)} med={fb.get('med2', float('nan')):.4f} "
        f"max={fb.get('max2', float('nan')):.4f} Q_iso={fb.get('Q_iso', float('nan')):.3f} "
        f"flat5_2={fb.get('flat5_2', float('nan')):.4f} flat10_2={fb.get('flat10_2', float('nan')):.4f}"
    )
    print(f"  2-hop top5 ratios: {fb.get('top5_2', [])}")


def compare(A19, A22):
    print(f"\n{'='*72}")
    print("DIRECT CONTRAST  s22 (near-center) vs s19 (outer polar)")
    print(f"{'='*72}")
    rows = [
        ("|y|/Rd", abs(A19["fb"]["my"]) / RD, abs(A22["fb"]["my"]) / RD),
        ("zone", A19["fb"]["zone"], A22["fb"]["zone"]),
        ("rank of break", A19["fb"]["rank"], A22["fb"]["rank"]),
        ("Δ_gap", A19["gap"], A22["gap"]),
        ("flat5 (global)", A19["flat5"], A22["flat5"]),
        ("flat10 (global)", A19["flat10"], A22["flat10"]),
        ("Q_iso (2-hop)", A19["fb"]["Q_iso"], A22["fb"]["Q_iso"]),
        ("flat5_2hop", A19["fb"].get("flat5_2"), A22["fb"].get("flat5_2")),
        ("|U| avg ends", A19["fb"].get("Umag"), A22["fb"].get("Umag")),
        ("|Uy| avg", A19["fb"].get("Uy"), A22["fb"].get("Uy")),
        ("ΔUn", A19["fb"].get("dUn"), A22["fb"].get("dUn")),
        ("ΔU", A19["fb"].get("dU"), A22["fb"].get("dU")),
        ("db_min (wall)", A19["fb"].get("db_min"), A22["fb"].get("db_min")),
        ("plate_gap_min", A19["fb"].get("gap_min"), A22["fb"].get("gap_min")),
        ("dx_band_min", A19["fb"].get("dx_band_min"), A22["fb"].get("dx_band_min")),
        ("Z_ff_min", A19["fb"].get("Z_ff_min"), A22["fb"].get("Z_ff_min")),
        ("outer ΔUn+ P95", A19["dLp_outer_p95"], A22["dLp_outer_p95"]),
        ("core ΔUn+ P95", A19["dLp_core_p95"], A22["dLp_core_p95"]),
        ("Top20 polar count", A19["zc20"].get("polar", 0), A22["zc20"].get("polar", 0)),
        ("Top20 mid count", A19["zc20"].get("mid", 0), A22["zc20"].get("mid", 0)),
        ("Top20 core count", A19["zc20"].get("core", 0), A22["zc20"].get("core", 0)),
        ("carriers T/B", A19["n_car"], A22["n_car"]),
    ]
    print(f"{'metric':22} {'s19_outer':>14} {'s22_near':>14} {'note'}")
    for name, a, b in rows:
        if isinstance(a, tuple):
            print(f"{name:22} {str(a):>14} {str(b):>14}")
            continue
        if isinstance(a, str):
            print(f"{name:22} {a:>14} {b:>14}")
            continue
        note = ""
        if a == a and b == b and isinstance(a, (int, float)) and isinstance(b, (int, float)):
            if abs(a) > 1e-18:
                note = f"s22/s19={b/a:.3f}" if a != 0 else ""
        if isinstance(a, float) and abs(a) < 1e-2 and abs(b) < 1e-2:
            print(f"{name:22} {a:14.3e} {b:14.3e} {note}")
        elif isinstance(a, float):
            print(f"{name:22} {a:14.4f} {b:14.4f} {note}")
        else:
            print(f"{name:22} {a:14} {b:14} {note}")

    print("\n--- Classification cues ---")
    # kinematic residual
    u19, u22 = A19["fb"].get("Umag", 0), A22["fb"].get("Umag", 0)
    dun19, dun22 = A19["fb"].get("dUn", 0), A22["fb"].get("dUn", 0)
    print(
        f"kinematics: s19 |U|={u19:.3e} ΔUn={dun19:.3e} | "
        f"s22 |U|={u22:.3e} ΔUn={dun22:.3e}"
    )
    if u19 == u19 and u22 == u22:
        if u19 > 1.3 * u22 and abs(A19["fb"]["my"]) / RD > 0.7:
            print("  -> s19 still shows stronger local |U| at break ends (kinematic tail candidate)")
        elif abs(u19 - u22) / max(u19, u22, 1e-18) < 0.25:
            print("  -> endpoint |U| similar: outer win less explained by raw |U| alone")
        else:
            print("  -> mixed |U|; check ΔUn and wall proximity together")

    print(
        f"competition: Δ_gap s19={A19['gap']:.4f} s22={A22['gap']:.4f}; "
        f"flat5 s19={A19['flat5']:.4f} s22={A22['flat5']:.4f}"
    )
    if A22["gap"] < A19["gap"] - 0.02:
        print("  -> s22 smaller Δ_gap: more multi-bond race; winner less isolated")
    elif A19["gap"] < A22["gap"] - 0.02:
        print("  -> s19 smaller Δ_gap: outer case also competitive (strength race)")
    else:
        print("  -> Δ_gap similar magnitude")

    print(
        f"boundary/topo: db_min s19={A19['fb'].get('db_min', float('nan')):.4f} "
        f"s22={A22['fb'].get('db_min', float('nan')):.4f}; "
        f"Z_ff_min s19={A19['fb'].get('Z_ff_min', float('nan')):.1f} "
        f"s22={A22['fb'].get('Z_ff_min', float('nan')):.1f}"
    )
    db19 = A19["fb"].get("db_min", float("nan"))
    db22 = A22["fb"].get("db_min", float("nan"))
    if db19 == db19 and db22 == db22 and db19 < 0.15 and db22 > 0.25:
        print("  -> s19 break sits much closer to wall (boundary/topology layer)")
    elif db19 == db19 and db22 == db22 and abs(db19 - db22) < 0.05:
        print("  -> wall proximity similar: less likely pure boundary geometry")


def main():
    print("M1 FIRST-BREAK COMPETITION | seed22 vs seed19 | read-only | M1 frozen")
    print("OUT: Rbase_band035_m1_brk | BAND=0.0175 Ft=500")
    A19 = analyze(20260819)
    A22 = analyze(20260822)
    dump_case("S19", "most-outer polar", A19)
    dump_case("S22", "near-center mid", A22)
    compare(A19, A22)


if __name__ == "__main__":
    main()
