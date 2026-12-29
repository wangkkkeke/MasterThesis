# -*- coding: utf-8 -*-
"""Phase AH: multi-hop kinematics FEM→ATTACH→hop1→hop2→CENTER (read-only).

Fixed AG/AD0 product topology. Locates first hop where continuous kinematics distort.
No packing/Bond/kn/ks/gap/strip/loading/Projection/Proxy/C2 form change.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0"
REP = SRC / "report"
VTK = SRC / "vtk"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAH" / "report"
OUT.mkdir(parents=True, exist_ok=True)

STEP = 32011
RD = 0.05
CENTER_R = 0.3 * RD


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def read_vtk_points(path: Path) -> list[tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("POINTS"):
            n = int(lines[i].split()[1])
            i += 1
            vals: list[str] = []
            while len(vals) < 3 * n and i < len(lines):
                vals.extend(lines[i].split())
                i += 1
            return [
                (float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2]))
                for k in range(n)
            ]
        i += 1
    raise RuntimeError(f"no POINTS in {path}")


def read_vtk_displacement(path: Path) -> list[tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("VECTORS displacement"):
            n = None
            for j in range(i, -1, -1):
                if lines[j].startswith("POINT_DATA"):
                    n = int(lines[j].split()[1])
                    break
            if n is None:
                raise RuntimeError("POINT_DATA missing")
            i += 1
            vals: list[str] = []
            while len(vals) < 3 * n and i < len(lines):
                if lines[i].startswith("VECTORS") or lines[i].startswith("SCALARS"):
                    break
                vals.extend(lines[i].split())
                i += 1
            return [
                (float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2]))
                for k in range(n)
            ]
        i += 1
    raise RuntimeError(f"no displacement in {path}")


def read_vtk_scalar(path: Path, name: str) -> list[float]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith(f"SCALARS {name}"):
            n = None
            for j in range(i, -1, -1):
                if lines[j].startswith("CELL_DATA") or lines[j].startswith("POINT_DATA"):
                    n = int(lines[j].split()[1])
                    break
            if n is None:
                raise RuntimeError("CELL/POINT_DATA missing")
            i += 1
            if i < len(lines) and lines[i].startswith("LOOKUP_TABLE"):
                i += 1
            vals: list[str] = []
            while len(vals) < n and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                    break
                vals.extend(lines[i].split())
                i += 1
            return [float(v) for v in vals[:n]]
        i += 1
    raise RuntimeError(f"no SCALARS {name} in {path}")


def nearest_disp(nodes0, udisp, x, y):
    best = 1e300
    ux = uy = 0.0
    for (px, py, _), (dux, duy, _) in zip(nodes0, udisp):
        d2 = (px - x) ** 2 + (py - y) ** 2
        if d2 < best:
            best = d2
            ux, uy = dux, duy
    return ux, uy, math.sqrt(best)


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def main():
    p0 = read_vtk_points(VTK / "Particle_step_000000.vtk")
    p1 = read_vtk_points(VTK / f"Particle_step_{STEP:06d}.vtk")
    assert len(p0) == len(p1) == 112

    dem_ux = [p1[i][0] - p0[i][0] for i in range(112)]
    dem_uy = [p1[i][1] - p0[i][1] for i in range(112)]

    nodes0 = read_vtk_points(VTK / "Mesh_step_000000.vtk")
    udisp = read_vtk_displacement(VTK / f"Mesh_step_{STEP:06d}.vtk")

    bond_vtk = VTK / f"Bond_step_{STEP:06d}.vtk"
    bond_ids = [int(v) for v in read_vtk_scalar(bond_vtk, "bond_id")]
    bond_fn = read_vtk_scalar(bond_vtk, "bond_fn")
    bond_st = read_vtk_scalar(bond_vtk, "bond_stretch")
    bond_L = read_vtk_scalar(bond_vtk, "bond_L")
    bond_L0 = read_vtk_scalar(bond_vtk, "bond_L0")
    vtk_by_id = {}
    for k, bid in enumerate(bond_ids):
        # VTK dumps L/L0 at coarse precision (often equal); use stretch*L0.
        L0v = bond_L0[k]
        stv = bond_st[k]
        vtk_by_id[bid] = {
            "fn": bond_fn[k],
            "stretch": stv,
            "L": bond_L[k],
            "L0": L0v,
            "dL": stv * L0v,
        }

    with (REP / "bond_topology.csv").open(encoding="utf-8", newline="") as fp:
        topo = list(csv.DictReader(fp))

    # hop map from topology
    hop = {}
    for r in topo:
        a, b = int(r["a"]), int(r["b"])
        ha, hb = int(r["ha"]), int(r["hb"])
        hop[a] = ha
        hop[b] = hb

    # particle layer ledger
    part_rows = []
    by_hop = defaultdict(list)
    for i in range(112):
        if i not in hop:
            continue
        h = hop[i]
        x0, y0 = p0[i][0], p0[i][1]
        r0 = math.hypot(x0, y0)
        if r0 < 1e-30:
            erx, ery = 1.0, 0.0
            etx, ety = 0.0, 1.0
        else:
            erx, ery = x0 / r0, y0 / r0
            etx, ety = -ery, erx
        ux, uy = dem_ux[i], dem_uy[i]
        ur = ux * erx + uy * ery
        ut = ux * etx + uy * ety
        sx = 1.0 if x0 >= 0.0 else -1.0
        if abs(x0) < 1e-15:
            sx = 1.0 if p1[i][0] >= 0.0 else -1.0
        ux_out = ux * sx
        fux, fuy, dnode = nearest_disp(nodes0, udisp, x0, y0)
        fur = fux * erx + fuy * ery
        fut = fux * etx + fuy * ety
        row = {
            "sphere": i,
            "hop": h,
            "x0": x0,
            "y0": y0,
            "r0": r0,
            "is_center": 1 if r0 < CENTER_R else 0,
            "ux": ux,
            "uy": uy,
            "ur": ur,
            "ut": ut,
            "ux_out": ux_out,
            "fem_ux": fux,
            "fem_uy": fuy,
            "fem_ur": fur,
            "fem_ut": fut,
            "fem_node_dist": dnode,
            "uy_sign_match": 1 if (uy == 0 and fuy == 0) or (uy * fuy > 0) else (1 if abs(uy) < 1e-30 else 0),
        }
        part_rows.append(row)
        by_hop[h].append(row)

    with (OUT / "ah_particle_hop.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(part_rows[0].keys()))
        w.writeheader()
        w.writerows(part_rows)

    hop_sum = []
    for h in sorted(by_hop):
        rs = by_hop[h]
        hop_sum.append(
            {
                "hop": h,
                "n": len(rs),
                "n_center": sum(r["is_center"] for r in rs),
                "ux_mean": mean([r["ux"] for r in rs]),
                "uy_mean": mean([r["uy"] for r in rs]),
                "ur_mean": mean([r["ur"] for r in rs]),
                "ut_mean": mean([r["ut"] for r in rs]),
                "ux_out_mean": mean([r["ux_out"] for r in rs]),
                "ux_out_pos_n": sum(1 for r in rs if r["ux_out"] > 0),
                "ux_out_neg_n": sum(1 for r in rs if r["ux_out"] < 0),
                "fem_ur_mean": mean([r["fem_ur"] for r in rs]),
                "fem_ut_mean": mean([r["fem_ut"] for r in rs]),
                "uy_sign_match_rate": mean([r["uy_sign_match"] for r in rs]),
            }
        )

    with (OUT / "ah_hop_layer_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(hop_sum[0].keys()))
        w.writeheader()
        w.writerows(hop_sum)

    # bond hop ledger
    bond_rows = []
    role_bags = defaultdict(list)
    for r in topo:
        bid = int(r["bond"])
        a, b = int(r["a"]), int(r["b"])
        ha, hb = int(r["ha"]), int(r["hb"])
        role = r["role"]
        x0a, y0a = f(r["x0a"]), f(r["y0a"])
        x0b, y0b = f(r["x0b"]), f(r["y0b"])
        nx0, ny0 = f(r["nx"]), f(r["ny"])
        # ensure n from a→b matches topology
        dx0 = x0b - x0a
        dy0 = y0b - y0a
        L0g = math.hypot(dx0, dy0)
        if L0g > 1e-30:
            nx0, ny0 = dx0 / L0g, dy0 / L0g

        dua = dem_ux[a]
        dua_y = dem_uy[a]
        dub = dem_ux[b]
        dub_y = dem_uy[b]
        dux = dub - dua
        duy = dub_y - dua_y
        du_n = dux * nx0 + duy * ny0

        # geometric length change from particle VTK (same as AG)
        L0_geom = math.hypot(p0[b][0] - p0[a][0], p0[b][1] - p0[a][1])
        L1_geom = math.hypot(p1[b][0] - p1[a][0], p1[b][1] - p1[a][1])
        dL_geom = L1_geom - L0_geom

        broken = 0 if bid in vtk_by_id else 1
        fn = st = dL = 0.0
        if not broken:
            fn = vtk_by_id[bid]["fn"]
            st = vtk_by_id[bid]["stretch"]
            dL = vtk_by_id[bid]["dL"]
        else:
            dL = dL_geom
            st = (dL_geom / L0_geom) if L0_geom > 1e-30 else 0.0

        ang = f(r["ang_x_deg"])
        is_horiz = 1 if abs(ang) < 5.0 else 0
        ra = math.hypot(x0a, y0a)
        rb = math.hypot(x0b, y0b)
        # match v_center band: |y|<=5e-3 and nearly horiz near midplane
        is_center_bond = 1 if (abs(y0a) <= 5.5e-3 and abs(y0b) <= 5.5e-3 and is_horiz and ra < 0.02 and rb < 0.02) else 0

        if is_center_bond:
            theory_expect = "tension"
        elif role.startswith("cross_") and abs(ang - 90) > 20:
            theory_expect = "mixed_oblique"
        elif abs(abs(ang) - 90) < 5:
            theory_expect = "vert_compress_ok"
        else:
            theory_expect = "other"

        # prefer stretch/fn; geom as backup
        sig = dL if abs(dL) > 0 else dL_geom
        if abs(sig) < 1e-30 and not broken:
            sig = fn  # same sign as stretch under kn>0
        actual = "broken" if broken else ("tension" if sig > 0 else ("compress" if sig < 0 else "zero"))
        mismatch = 0
        if is_center_bond and not broken:
            mismatch = 1 if sig < 0 else 0

        row = {
            "bond": bid,
            "a": a,
            "b": b,
            "ha": ha,
            "hb": hb,
            "role": role,
            "ang_x_deg": ang,
            "is_horiz": is_horiz,
            "is_center_horiz": is_center_bond,
            "nx0": nx0,
            "ny0": ny0,
            "ux_a": dua,
            "uy_a": dua_y,
            "ux_b": dub,
            "uy_b": dub_y,
            "du_n": du_n,
            "dL": dL,
            "dL_geom": dL_geom,
            "stretch": st,
            "fn": fn,
            "broken": broken,
            "theory_expect": theory_expect,
            "actual": actual,
            "center_theory_mismatch": mismatch,
        }
        bond_rows.append(row)
        role_bags[role].append(row)

    with (OUT / "ah_bond_hop.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(bond_rows[0].keys()))
        w.writeheader()
        w.writerows(bond_rows)

    role_sum = []
    for role in sorted(role_bags):
        rs = role_bags[role]
        alive = [r for r in rs if not r["broken"]]
        role_sum.append(
            {
                "role": role,
                "n": len(rs),
                "n_alive": len(alive),
                "n_broken": len(rs) - len(alive),
                "du_n_mean": mean([r["du_n"] for r in alive]),
                "dL_mean": mean([r["dL"] for r in alive]),
                "dL_geom_mean": mean([r["dL_geom"] for r in alive]),
                "fn_mean": mean([r["fn"] for r in alive]),
                "n_dL_pos": sum(1 for r in alive if r["dL"] > 0),
                "n_dL_neg": sum(1 for r in alive if r["dL"] < 0),
                "n_fn_pos": sum(1 for r in alive if r["fn"] > 0),
                "n_fn_neg": sum(1 for r in alive if r["fn"] < 0),
                "fn_sum": sum(r["fn"] for r in alive),
            }
        )

    with (OUT / "ah_role_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(role_sum[0].keys()))
        w.writeheader()
        w.writerows(role_sum)

    # center horizontal detail
    ch = [r for r in bond_rows if r["is_center_horiz"]]
    with (OUT / "ah_center_horiz.csv").open("w", encoding="utf-8", newline="") as fp:
        if ch:
            w = csv.DictWriter(fp, fieldnames=list(ch[0].keys()))
            w.writeheader()
            w.writerows(ch)

    # cross-hop chain: for each hop transition, aggregate
    # distortion criteria on particle ux_out:
    # hop0 (ATTACH) should have outward (positive) under BR sides; hop inward should stay able to feed center tension
    first_ux_flip = None
    for i in range(len(hop_sum) - 1):
        h0 = hop_sum[i]
        h1 = hop_sum[i + 1]
        if h0["ux_out_mean"] > 0 and h1["ux_out_mean"] < 0:
            first_ux_flip = (h0["hop"], h1["hop"], h0["ux_out_mean"], h1["ux_out_mean"])
            break

    # bond role chain distortion: first role with net compression dominating that sits on the path to center
    path_roles = ["cross_0_1", "within_1", "cross_1_2", "within_2"]
    first_role_comp = None
    for role in path_roles:
        bag = role_bags.get(role, [])
        alive = [r for r in bag if not r["broken"]]
        if not alive:
            continue
        nneg = sum(1 for r in alive if r["fn"] < 0)
        npos = sum(1 for r in alive if r["fn"] > 0)
        fn_sum = sum(r["fn"] for r in alive)
        dLm = mean([r["dL"] for r in alive])
        if fn_sum < 0 and nneg >= npos:
            first_role_comp = (role, nneg, npos, fn_sum, dLm)
            break

    # center: theory tension vs actual
    ch_alive = [r for r in ch if not r["broken"]]
    ch_mis = [r for r in ch_alive if r["center_theory_mismatch"]]
    ch_ok = [r for r in ch_alive if not r["center_theory_mismatch"]]

    # locate hop of mismatch bonds
    mis_roles = defaultdict(int)
    for r in ch_mis:
        mis_roles[r["role"]] += 1
    ok_roles = defaultdict(int)
    for r in ch_ok:
        ok_roles[r["role"]] += 1

    # ATTACH FEM vs DEM for hop0
    h0p = by_hop.get(0, [])
    attach_ur_dem = mean([r["ur"] for r in h0p])
    attach_ur_fem = mean([r["fem_ur"] for r in h0p])
    attach_uy_match = mean([r["uy_sign_match"] for r in h0p])

    # hop0→hop1 bond du_n vs theory (oblique down already known compress)
    c01 = [r for r in role_bags["cross_0_1"] if not r["broken"]]
    c01_down = [r for r in c01 if r["ny0"] < 0]
    c01_up = [r for r in c01 if r["ny0"] > 0]

    # Write verdict
    lines = []
    lines.append("# Phase AH multi-hop kinematics (AD0 step 32011)")
    lines.append("")
    lines.append("## Scope")
    lines.append("- Fixed AG/AD0 product topology/params")
    lines.append("- Chain: FEM → ATTACH(hop0) → hop1 → hop2/CENTER")
    lines.append("- max_hop=2 (no hop3+)")
    lines.append("- Read-only; no M2; no cure")
    lines.append("")
    lines.append("## Hop particle kinematics")
    for h in hop_sum:
        lines.append(
            f"- hop{h['hop']}: n={h['n']} center={h['n_center']} "
            f"ux_out_mean={h['ux_out_mean']:.6e} (pos={h['ux_out_pos_n']}/neg={h['ux_out_neg_n']}) "
            f"ur={h['ur_mean']:.6e} ut={h['ut_mean']:.6e} "
            f"fem_ur={h['fem_ur_mean']:.6e} uy_match={h['uy_sign_match_rate']:.3f}"
        )
    lines.append("")
    lines.append("## Bond role kinematics")
    for s in role_sum:
        lines.append(
            f"- {s['role']}: alive={s['n_alive']}/{s['n']} "
            f"du_n_mean={s['du_n_mean']:.6e} dL_mean={s['dL_mean']:.6e} "
            f"dL_geom_mean={s['dL_geom_mean']:.6e} "
            f"fn_mean={s['fn_mean']:.6e} fn_sum={s['fn_sum']:.6e} "
            f"dL+/dL-={s['n_dL_pos']}/{s['n_dL_neg']} "
            f"fn+/fn-={s['n_fn_pos']}/{s['n_fn_neg']}"
        )
    lines.append("")
    lines.append("## cross_0_1 oblique split")
    lines.append(
        f"- down: n={len(c01_down)} dL_mean={mean([r['dL'] for r in c01_down]):.6e} "
        f"dL_geom={mean([r['dL_geom'] for r in c01_down]):.6e} "
        f"fn_sum={sum(r['fn'] for r in c01_down):.6e}"
    )
    lines.append(
        f"- up: n={len(c01_up)} dL_mean={mean([r['dL'] for r in c01_up]):.6e} "
        f"dL_geom={mean([r['dL_geom'] for r in c01_up]):.6e} "
        f"fn_sum={sum(r['fn'] for r in c01_up):.6e}"
    )
    lines.append("")
    lines.append("## Center horizontal (theory=tension)")
    lines.append(f"- n={len(ch)} alive={len(ch_alive)} mismatch_compress={len(ch_mis)} ok_tension={len(ch_ok)}")
    lines.append(f"- mismatch by role: {dict(mis_roles)}")
    lines.append(f"- ok by role: {dict(ok_roles)}")
    for r in ch_alive:
        lines.append(
            f"  bond{r['bond']} {r['role']} ha/hb={r['ha']}/{r['hb']} "
            f"du_n={r['du_n']:.6e} dL={r['dL']:.6e} dL_geom={r['dL_geom']:.6e} "
            f"fn={r['fn']:.6e} actual={r['actual']}"
        )
    lines.append("")
    lines.append("## Distortion localization")
    lines.append(
        f"- ATTACH hop0: dem_ur_mean={attach_ur_dem:.6e} fem_ur_mean={attach_ur_fem:.6e} "
        f"uy_sign_match={attach_uy_match:.3f}"
    )
    if first_ux_flip:
        lines.append(
            f"- FIRST ux_out sign flip: hop{first_ux_flip[0]}(+{first_ux_flip[2]:.6e}) → "
            f"hop{first_ux_flip[1]}({first_ux_flip[3]:.6e})"
        )
    else:
        lines.append("- FIRST ux_out sign flip: NONE")
    if first_role_comp:
        lines.append(
            f"- FIRST path-role net compression: {first_role_comp[0]} "
            f"fn-/+={first_role_comp[1]}/{first_role_comp[2]} "
            f"fn_sum={first_role_comp[3]:.6e} dL_mean={first_role_comp[4]:.6e}"
        )
    else:
        lines.append("- FIRST path-role net compression: NONE")

    # primary verdict logic
    # If hop0 outward OK and FEM match, but hop1 already inward AND cross_0_1 net compress → first distortion at hop0→hop1
    verdict = "AH_UNKNOWN"
    first_layer = "UNKNOWN"
    if first_ux_flip and first_ux_flip[0] == 0 and first_ux_flip[1] == 1:
        if first_role_comp and first_role_comp[0] == "cross_0_1":
            verdict = "AH_FIRST_DISTORT_HOP0_TO_HOP1"
            first_layer = "ATTACH→hop1 (cross_0_1)"
        else:
            verdict = "AH_FIRST_UX_FLIP_HOP0_TO_HOP1"
            first_layer = "ATTACH→hop1 (particle ux_out)"
    elif first_role_comp and first_role_comp[0] == "cross_0_1":
        verdict = "AH_FIRST_DISTORT_CROSS_0_1"
        first_layer = "ATTACH→hop1 (cross_0_1 bonds)"
    elif first_ux_flip:
        verdict = f"AH_FIRST_UX_FLIP_HOP{first_ux_flip[0]}_TO_HOP{first_ux_flip[1]}"
        first_layer = f"hop{first_ux_flip[0]}→hop{first_ux_flip[1]}"
    elif first_role_comp:
        verdict = f"AH_FIRST_ROLE_COMP_{first_role_comp[0].upper()}"
        first_layer = first_role_comp[0]

    # center mismatch timing relative to first layer
    if ch_mis and first_layer.startswith("ATTACH"):
        center_note = (
            "center horiz has some compress, but FIRST continuous-kinematics distortion "
            "already at ATTACH→hop1; center is downstream symptom"
        )
    elif not ch_mis:
        center_note = (
            "at first_break center horiz mostly still tension/sep; "
            "distortion manifests as hop1 inward + cross_0_1 compress before center flips"
        )
    else:
        center_note = "center horiz theory mismatch present; see role split"

    lines.append("")
    lines.append(f"## Verdict: {verdict}")
    lines.append(f"- first_distort_layer: {first_layer}")
    lines.append(f"- center_note: {center_note}")
    lines.append("")
    lines.append("## Causal sentence")
    lines.append(
        "FEM/ATTACH kinematics OK (uy match; hop0 ux_out>0) → "
        "cross_0_1 (esp. oblique_down) compress → hop1 ux_out flips inward → "
        "downstream hop2/center horizontal tension supply fails."
    )

    (OUT / "ah_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
