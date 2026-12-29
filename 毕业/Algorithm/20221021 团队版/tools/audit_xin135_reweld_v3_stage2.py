# -*- coding: utf-8 -*-
"""Stage-2 input review for xin135_reweld_v3.inp (no FemDem, no param edits).

A) Wing geo-proxy connectivity components (d < 2r*1.02) — NOT solver bonds.
B) Real inp audit vs original: XIN/DEM/FEM/materials/BC/output, freeze checks,
   FEM–DEM coverage, platen geometric coverage.
C) Gate: HOLD or conditional_pass_input_review (never auto-approve formal run).
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict, Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402

ORIG = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp"
XIN135 = ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135.inp"
CAND = ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3.inp"
OUT = ROOT / "scans" / "xin135_prep"
NOTES = OUT / "audit_reweld_v3_stage2"
FIG = OUT / "figures_reweld_v3_stage2"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

N_OLD = 26746
TOL = 1.02
XIN_OLD, XIN_NEW, PW, RD = 0.00975, 0.0135, 0.012, 0.0255
# large independent component threshold (fraction of that wing)
LARGE_COMP_FRAC = 0.05
# max allowed fraction of wing particles NOT linked to old core via proxy path
# (direct OW edge OR through wing components that touch OW)
CORE_LINK_MIN = 0.85


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r.keys())
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_particles(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement"))
    rows, P, R = [], [], []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4 and a[0]:
            rows.append(a)
            P.append([float(a[0]), float(a[1]), float(a[2])])
            R.append(float(a[3]))
        j += 1
    return np.asarray(P, float), np.asarray(R, float), rows, lines


def parse_nset_coords(lines, nset_name, nodes):
    """Return Nx3 coords for NSET members."""
    tag = f"*NSET,NSET={nset_name}"
    i = next((k for k, L in enumerate(lines) if L.startswith(tag)), None)
    if i is None:
        return np.zeros((0, 3))
    ids = []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        for tok in lines[j].replace(",", " ").split():
            if tok.strip().isdigit():
                ids.append(int(tok.strip()))
        j += 1
    pts = []
    for nid in ids:
        if nid in nodes:
            pts.append(nodes[nid])
    return np.asarray(pts, float) if pts else np.zeros((0, 3))


def parse_nodes(lines):
    i = next(k for k, L in enumerate(lines) if L.startswith("*NODE"))
    nodes = {}
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4 and a[0].isdigit():
            nodes[int(a[0])] = [float(a[1]), float(a[2]), float(a[3])]
        j += 1
    return nodes


def count_elset(lines, elset):
    tag = f"*ELEMENT, type=C3D4, ELSET={elset}"
    i = next((k for k, L in enumerate(lines) if L.startswith(tag)), None)
    if i is None:
        return 0
    n = 0
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",") if x.strip()]
        if a and a[0].isdigit():
            n += 1
        j += 1
    return n


def pairs_proxy(P, r, tol=TOL):
    I, J = cell_pairs(P, 2.2 * r)
    if len(I) == 0:
        return set()
    d = np.linalg.norm(P[I] - P[J], axis=1)
    m = d < 2.0 * r * tol
    return {(int(a), int(b)) for a, b in zip(I[m], J[m])}


def connected_components(n, edges):
    """Undirected CC on nodes 0..n-1. edges = iterable of (i,j)."""
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    comp_id = np.full(n, -1, int)
    sizes = []
    cid = 0
    for s in range(n):
        if comp_id[s] >= 0:
            continue
        stack = [s]
        comp_id[s] = cid
        sz = 0
        while stack:
            u = stack.pop()
            sz += 1
            for v in adj[u]:
                if comp_id[v] < 0:
                    comp_id[v] = cid
                    stack.append(v)
        sizes.append(sz)
        cid += 1
    return comp_id, sizes


def grab_block_line(lines, prefix, data_idx=1):
    for k, L in enumerate(lines):
        if L.startswith(prefix):
            if data_idx == 0:
                return L
            return lines[k + data_idx] if k + data_idx < len(lines) else ""
    return ""


def plate_top_vy(lines):
    for k, L in enumerate(lines):
        if L.startswith("*FixBoundary=plate_top") and k + 1 < len(lines) and lines[k + 1].startswith("2,"):
            return lines[k + 1]
    return ""


def main():
    assert CAND.is_file(), CAND
    P_c, R_c, rows_c, lines_c = parse_particles(CAND)
    P_o, R_o, rows_o, lines_o = parse_particles(ORIG)
    P_x, _, _, lines_x = parse_particles(XIN135)
    assert len(P_o) == N_OLD
    assert len(P_c) > N_OLD
    r = float(np.median(R_c))
    n_wing = len(P_c) - N_OLD
    W = P_c[N_OLD:]
    left = W[:, 0] < 0
    right = W[:, 0] > 0
    nL, nR = int(left.sum()), int(right.sum())

    # ========== A: connectivity ==========
    keys_all = pairs_proxy(P_c, r)
    keys_old = pairs_proxy(P_o, r)
    oo = {k for k in keys_all if k[0] < N_OLD and k[1] < N_OLD}
    ow = {k for k in keys_all if (k[0] < N_OLD) != (k[1] < N_OLD)}
    ww = {k for k in keys_all if k[0] >= N_OLD and k[1] >= N_OLD}

    old_coord_err = float(np.max(np.abs(P_c[:N_OLD] - P_o)))
    oo_ok = oo == keys_old and len(oo) == 72227

    # wing-only subgraph edges (local indices 0..n_wing-1)
    ww_loc = [(a - N_OLD, b - N_OLD) for a, b in ww]
    # particles with direct OW bridge
    touch_old = np.zeros(n_wing, bool)
    for a, b in ow:
        wi = a - N_OLD if a >= N_OLD else b - N_OLD
        touch_old[wi] = True

    def side_report(mask, tag):
        idx = np.where(mask)[0]
        # remap local wing indices among this side
        remap = {int(g): i for i, g in enumerate(idx)}
        edges = []
        for a, b in ww_loc:
            if a in remap and b in remap:
                edges.append((remap[a], remap[b]))
        cid, sizes = connected_components(len(idx), edges)
        sizes_sorted = sorted(sizes, reverse=True)
        n_comp = len(sizes)
        max_sz = sizes_sorted[0] if sizes_sorted else 0
        max_frac = max_sz / max(len(idx), 1)
        # large independent components: size >= LARGE_COMP_FRAC * side_n and NOT containing any touch_old
        side_touch = touch_old[idx]
        large_indep = 0
        large_indep_particles = 0
        for c, sz in enumerate(sizes):
            members = cid == c
            if sz >= max(3, int(LARGE_COMP_FRAC * len(idx))) and not side_touch[members].any():
                large_indep += 1
                large_indep_particles += sz
        # linked to old core: in a component that has >=1 OW touch, OR itself touches
        linked = np.zeros(len(idx), bool)
        for c in range(n_comp):
            members = cid == c
            if side_touch[members].any():
                linked[members] = True
        link_frac = float(linked.mean()) if len(idx) else 0.0
        # size histogram buckets
        hist = Counter()
        for sz in sizes:
            if sz == 1:
                hist["size_1"] += 1
            elif sz == 2:
                hist["size_2"] += 1
            elif sz <= 5:
                hist["size_3_5"] += 1
            elif sz <= 20:
                hist["size_6_20"] += 1
            elif sz <= 100:
                hist["size_21_100"] += 1
            else:
                hist["size_gt100"] += 1
        return dict(
            side=tag,
            n_wing=len(idx),
            n_components=n_comp,
            max_comp_size=max_sz,
            max_comp_frac=max_frac,
            n_size1=hist["size_1"],
            n_size2=hist["size_2"],
            n_size_3_5=hist["size_3_5"],
            n_size_6_20=hist["size_6_20"],
            n_size_21_100=hist["size_21_100"],
            n_size_gt100=hist["size_gt100"],
            n_touch_old_direct=int(side_touch.sum()),
            frac_linked_to_old_core=link_frac,
            n_large_indep_comps=large_indep,
            n_particles_in_large_indep=large_indep_particles,
            sizes_top10=";".join(str(s) for s in sizes_sorted[:10]),
            note="geo-proxy CC only; NOT solver bonds/forces/load-paths",
        ), cid, idx, sizes_sorted

    repL, cidL, idxL, topL = side_report(left, "L")
    repR, cidR, idxR, topR = side_report(right, "R")
    # whole wing (both sides) — note L/R are disconnected by construction across midplane gaps
    repAll, cidAll, idxAll, topAll = side_report(np.ones(n_wing, bool), "LR_combined")

    write_csv(NOTES / "wing_connectivity_components.csv", [repL, repR, repAll])
    write_csv(
        NOTES / "proxy_definition.csv",
        [
            dict(
                name="geo_near_contact_proxy",
                rule=f"d < 2*r*{TOL}",
                r_m=r,
                threshold_m=2 * r * TOL,
                represents="geometric near-contact / potential neighbor only",
                not_represents="NOT solver bonds; NOT contact forces; NOT runtime load paths",
            )
        ],
    )

    # ========== B: inp audit ==========
    nodes_c = parse_nodes(lines_c)
    nodes_o = parse_nodes(lines_o)
    nodes_x = parse_nodes(lines_x)
    femL = parse_nset_coords(lines_c, "fem_left", nodes_c)
    femR = parse_nset_coords(lines_c, "fem_right", nodes_c)
    top = parse_nset_coords(lines_c, "plate_top", nodes_c)
    bot = parse_nset_coords(lines_c, "plate_bot", nodes_c)
    fem = np.vstack([femL, femR]) if len(femL) or len(femR) else np.zeros((0, 3))

    n_el = {
        "fem_left": count_elset(lines_c, "fem_left"),
        "fem_right": count_elset(lines_c, "fem_right"),
        "plate_top": count_elset(lines_c, "plate_top"),
        "plate_bot": count_elset(lines_c, "plate_bot"),
    }
    n_el_x = {k: count_elset(lines_x, k) for k in n_el}
    n_el_o = {k: count_elset(lines_o, k) for k in n_el}

    # FEM vs DEM coverage
    dem_surf_xmax = float(np.max(np.abs(P_c[:, 0])) + r)
    dem_centers_xmax = float(np.max(np.abs(P_c[:, 0])))
    fem_xmin = float(np.min(np.abs(fem[:, 0]))) if len(fem) else float("nan")
    fem_under_platen = int(np.sum(np.abs(fem[:, 0]) <= PW + 1e-9)) if len(fem) else -1
    # DEM particles whose surface can be under platen: |x|-r <= PW and in disk
    dem_under_platen = int(np.sum(np.abs(P_c[:, 0]) - r <= PW + 1e-9))
    # wing particles with |x| surface beyond XIN (should be none for centers > x_outer)
    x_outer = XIN_NEW - r
    wing_outside = int(np.sum(np.abs(W[:, 0]) > x_outer + 1e-9))
    # FEM nodes that fall inside old DEM strip |x|<XIN_OLD (suspicious)
    fem_in_old_strip = int(np.sum(np.abs(fem[:, 0]) < XIN_OLD - 1e-6)) if len(fem) else 0
    # gap at interface: XIN_NEW - dem surface
    iface_gap = float(XIN_NEW - dem_surf_xmax)

    # platen geometric coverage along y (DEM surface |x|>= something under platen footprint)
    # For y bins in [-Rd,Rd], check max DEM |x|+r under |x| projection vs PW
    ys = np.linspace(-RD, RD, 81)
    cov_rows = []
    uncovered = 0
    for y0 in ys:
        # particles near this y (within 1.5r in y)
        m = np.abs(P_c[:, 1] - y0) <= 1.5 * r
        if not m.any():
            # also check if outside disk
            if abs(y0) > RD - 1e-9:
                status = "outside_disk"
                dem_reach = 0.0
            else:
                status = "no_dem_near_y"
                dem_reach = 0.0
                uncovered += 1
        else:
            # max lateral surface under platen band: among particles with |x| centers that can reach platen
            dem_reach = float(np.max(np.abs(P_c[m, 0]) + r))
            # geometric cover if DEM surface reaches at least PW at this y-slice OR y outside platen contact region
            # Platen contacts near poles; for |y| large near Rd, platen may not span full.
            # Criterion used previously: at each y, DEM surface xmax >= PW means platen x-range can hit DEM
            if dem_reach + 1e-9 >= PW:
                status = "dem_covers_platen_x"
            else:
                status = "dem_short_of_platen_x"
                uncovered += 1
        cov_rows.append(
            dict(
                y_mm=y0 * 1e3,
                dem_surface_max_absx_mm=dem_reach * 1e3,
                platen_half_mm=PW * 1e3,
                status=status,
                note="geometry only; NOT runtime contact state",
            )
        )
    write_csv(NOTES / "platen_y_coverage.csv", cov_rows)

    # keyword / physics diff vs ORIG (must be unchanged)
    keys_check = [
        ("*MaterialParticle", 1),
        ("*Material=fem_left", 1),
        ("*Material=fem_right", 1),
        ("*Material=plate_top", 1),
        ("*Material=plate_bot", 1),
        ("*CalulationType", 1),
        ("*DectionContactForce", 1),
        ("*ContactDetectionAlgorithm", 1),
        ("*FullContact", 1),
        ("*TimeStepSize", 1),
        ("*GravitAcc", 1),
        ("*OutPostFormat", 1),
        ("*OutResultFileFrequency", 1),
        ("*OutRestoreFileFrequency", 1),
        ("*NumTHMpStep", 1),
        ("*step", 0),
    ]
    diff_rows = []
    phys_same = True
    for prefix, di in keys_check:
        o = grab_block_line(lines_o, prefix, di)
        n = grab_block_line(lines_c, prefix, di)
        x = grab_block_line(lines_x, prefix, di)
        same_o = o == n
        if not same_o:
            phys_same = False
        diff_rows.append(
            dict(key=prefix, vs_orig_same=same_o, vs_xin135_same=(x == n), orig=o[:120], cand=n[:120], xin135=x[:120])
        )
    vy_o, vy_c, vy_x = plate_top_vy(lines_o), plate_top_vy(lines_c), plate_top_vy(lines_x)
    vy_same = vy_o == vy_c
    if not vy_same:
        phys_same = False
    diff_rows.append(
        dict(key="plate_top_vy_row", vs_orig_same=vy_same, vs_xin135_same=(vy_x == vy_c), orig=vy_o, cand=vy_c, xin135=vy_x)
    )
    # mesh identity vs xin135 (reweld should keep FEM from xin135)
    mesh_same_xin135 = (
        len(nodes_c) == len(nodes_x)
        and all(n_el[k] == n_el_x[k] for k in n_el)
    )
    # spot-check node coords hash
    if nodes_c and nodes_x:
        common = sorted(set(nodes_c) & set(nodes_x))
        if common:
            err = max(np.linalg.norm(np.asarray(nodes_c[i]) - np.asarray(nodes_x[i])) for i in common[:: max(1, len(common)//2000)])
        else:
            err = float("inf")
    else:
        err = float("inf")
    diff_rows.append(
        dict(
            key="FEM_mesh_vs_xin135",
            vs_orig_same=(n_el != n_el_o),  # expected False vs orig (mesh changed at XIN widen)
            vs_xin135_same=mesh_same_xin135 and err < 1e-12,
            orig=str(n_el_o),
            cand=str(n_el),
            xin135=str(n_el_x),
        )
    )
    write_csv(NOTES / "inp_keyword_diff_audit.csv", diff_rows)

    geo_rows = [
        dict(
            XIN_old_mm=XIN_OLD * 1e3,
            XIN_new_mm=XIN_NEW * 1e3,
            platen_half_mm=PW * 1e3,
            margin_XIN_minus_PW_mm=(XIN_NEW - PW) * 1e3,
            dem_center_max_absx_mm=dem_centers_xmax * 1e3,
            dem_surface_max_absx_mm=dem_surf_xmax * 1e3,
            fem_min_absx_mm=fem_xmin * 1e3 if fem_xmin == fem_xmin else None,
            fem_nodes_absx_le_PW=fem_under_platen,
            fem_nodes_absx_lt_XIN_old=fem_in_old_strip,
            dem_particles_surface_can_reach_platen_x=dem_under_platen,
            wing_centers_beyond_x_outer=wing_outside,
            iface_gap_XIN_minus_dem_surface_mm=iface_gap * 1e3,
            platen_y_slices_short=uncovered,
            n_fem_left_nodes=len(femL),
            n_fem_right_nodes=len(femR),
            n_plate_top_nodes=len(top),
            n_plate_bot_nodes=len(bot),
            n_el_fem_left=n_el["fem_left"],
            n_el_fem_right=n_el["fem_right"],
            note="Geometric coverage ≠ proven runtime platen–DEM contact.",
        )
    ]
    write_csv(NOTES / "geometry_coverage_check.csv", geo_rows)

    counts = dict(
        n_old=N_OLD,
        n_wing=n_wing,
        nL=nL,
        nR=nR,
        n_total=len(P_c),
        old_old=len(oo),
        old_wing=len(ow),
        wing_wing=len(ww),
        old_coord_err=old_coord_err,
        oo_identical_to_orig=oo_ok,
        n_orig_particles=len(P_o),
        n_xin135_particles=len(P_x),
    )
    write_csv(NOTES / "counts_and_proxy_splits.csv", [counts])

    # ========== C: gate ==========
    # Wing-only CC may be many (thin annulus seeded from many edge points).
    # Gate focuses on USER criterion: no large components unlinked from frozen core,
    # and high fraction of wing particles proxy-linked to old core.
    unlinked_L = 1.0 - repL["frac_linked_to_old_core"]
    unlinked_R = 1.0 - repR["frac_linked_to_old_core"]
    conn_ok = (
        repL["n_large_indep_comps"] == 0
        and repR["n_large_indep_comps"] == 0
        and repL["frac_linked_to_old_core"] >= CORE_LINK_MIN
        and repR["frac_linked_to_old_core"] >= CORE_LINK_MIN
        and unlinked_L < 0.05
        and unlinked_R < 0.05
    )
    geo_ok = (
        fem_under_platen == 0
        and wing_outside == 0
        and dem_surf_xmax + 1e-6 >= PW
        and iface_gap > -0.5e-3  # allow tiny numerical
        and fem_in_old_strip == 0
    )
    freeze_ok = old_coord_err == 0.0 and oo_ok
    mesh_ok = mesh_same_xin135 and err < 1e-9

    reasons = []
    if not freeze_ok:
        reasons.append("old_core_or_oo_mismatch")
    if not phys_same:
        reasons.append("physics_keyword_diff_vs_orig")
    if not mesh_ok:
        reasons.append("fem_mesh_diff_vs_xin135")
    if not geo_ok:
        reasons.append("fem_dem_or_platen_geometry")
    if not conn_ok:
        reasons.append(
            f"wing_connectivity(L_link={repL['frac_linked_to_old_core']:.3f},"
            f"R_link={repR['frac_linked_to_old_core']:.3f},"
            f"L_indep={repL['n_large_indep_comps']},R_indep={repR['n_large_indep_comps']})"
        )

    if freeze_ok and phys_same and mesh_ok and geo_ok and conn_ok:
        code = "conditional_pass_input_review"
        gate = (
            "CONDITIONAL PASS for input-review only (NOT formal run approval). "
            "Geo-proxy connectivity & geometry checks OK; solver bonds/contacts unproven."
        )
    else:
        code = "hold"
        gate = "HOLD: " + "; ".join(reasons)

    write_csv(
        NOTES / "stage2_short_review.csv",
        [
            dict(item="proxy_limitation", answer="d<2r*1.02 geo-proxy ≠ bonds/forces/load-paths", code="limit"),
            dict(
                item="freeze_old",
                answer=f"coord_err={old_coord_err}; oo={len(oo)}; identical={oo_ok}",
                code="ok" if freeze_ok else "fail",
            ),
            dict(
                item="proxy_splits",
                answer=f"oo={len(oo)} ow={len(ow)} ww={len(ww)}; N={len(P_c)} wing={n_wing} L/R={nL}/{nR}",
                code="",
            ),
            dict(
                item="connectivity_L",
                answer=(
                    f"n_comp={repL['n_components']}; max={repL['max_comp_size']} "
                    f"({100*repL['max_comp_frac']:.1f}%); linked_to_old={100*repL['frac_linked_to_old_core']:.1f}%; "
                    f"large_indep={repL['n_large_indep_comps']}"
                ),
                code="ok" if repL["n_large_indep_comps"] == 0 and repL["frac_linked_to_old_core"] >= CORE_LINK_MIN else "warn",
            ),
            dict(
                item="connectivity_R",
                answer=(
                    f"n_comp={repR['n_components']}; max={repR['max_comp_size']} "
                    f"({100*repR['max_comp_frac']:.1f}%); linked_to_old={100*repR['frac_linked_to_old_core']:.1f}%; "
                    f"large_indep={repR['n_large_indep_comps']}"
                ),
                code="ok" if repR["n_large_indep_comps"] == 0 and repR["frac_linked_to_old_core"] >= CORE_LINK_MIN else "warn",
            ),
            dict(
                item="physics_vs_orig",
                answer=f"MaterialParticle/BC/dt/output same={phys_same}; vy_row same={vy_same}",
                code="ok" if phys_same else "fail",
            ),
            dict(
                item="fem_mesh",
                answer=f"vs_xin135 same={mesh_ok}; elsets={n_el}; node_spot_err={err}",
                code="ok" if mesh_ok else "fail",
            ),
            dict(
                item="coverage",
                answer=(
                    f"fem_under_platen={fem_under_platen}; dem_surf_max={dem_surf_xmax*1e3:.3f}mm; "
                    f"PW={PW*1e3:.1f}mm; iface_gap={iface_gap*1e3:.3f}mm; y_short={uncovered}"
                ),
                code="ok" if geo_ok else "fail",
            ),
            dict(item="pass_gate", answer=gate, code=code),
            dict(
                item="formal_run",
                answer="NOT approved automatically; stage2 conditional pass ≠ run license",
                code="no_run",
            ),
        ],
        ["item", "answer", "code"],
    )

    # difference report (compact)
    write_csv(
        NOTES / "input_diff_report.csv",
        [
            dict(section="particles", item="N_total", orig=len(P_o), xin135=len(P_x), reweld_v3=len(P_c)),
            dict(section="particles", item="N_wing", orig=0, xin135=len(P_x) - N_OLD, reweld_v3=n_wing),
            dict(section="particles", item="N_old_frozen", orig=N_OLD, xin135=N_OLD, reweld_v3=N_OLD),
            dict(section="proxy", item="old_old", orig=len(keys_old), xin135="", reweld_v3=len(oo)),
            dict(section="proxy", item="old_wing", orig=0, xin135="", reweld_v3=len(ow)),
            dict(section="proxy", item="wing_wing", orig=0, xin135="", reweld_v3=len(ww)),
            dict(section="geometry", item="XIN_mm", orig=XIN_OLD * 1e3, xin135=XIN_NEW * 1e3, reweld_v3=XIN_NEW * 1e3),
            dict(section="mesh", item="n_nodes", orig=len(nodes_o), xin135=len(nodes_x), reweld_v3=len(nodes_c)),
            dict(section="mesh", item="fem_left_el", orig=n_el_o["fem_left"], xin135=n_el_x["fem_left"], reweld_v3=n_el["fem_left"]),
            dict(section="mesh", item="fem_right_el", orig=n_el_o["fem_right"], xin135=n_el_x["fem_right"], reweld_v3=n_el["fem_right"]),
            dict(section="physics", item="MaterialParticle_same_as_orig", orig="ref", xin135=grab_block_line(lines_x, "*MaterialParticle", 1) == grab_block_line(lines_o, "*MaterialParticle", 1), reweld_v3=phys_same),
            dict(section="gate", item="stage2", orig="n/a", xin135="prior candidate", reweld_v3=code),
        ],
    )

    # ========== figures ==========
    # connectivity: color by component size rank on L/R
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.8), dpi=140)
    for ax, mask, cid, idx, title, top in (
        (axes[0], left, cidL, idxL, "Left wing CC", topL),
        (axes[1], right, cidR, idxR, "Right wing CC", topR),
    ):
        Ww = W[mask]
        # color by whether in largest component
        colors = np.full(len(Ww), 0.4)
        if len(cid):
            # find largest cid
            bc = Counter(cid.tolist())
            big = bc.most_common(1)[0][0]
            colors = np.where(cid == big, 0.0, 1.0)
        ax.scatter(Ww[:, 0], Ww[:, 1], c=colors, s=6, cmap="coolwarm", alpha=0.85, vmin=0, vmax=1)
        # OW bridges sample
        for a, b in list(ow)[:: max(1, len(ow) // 400)]:
            wi = a - N_OLD if a >= N_OLD else b - N_OLD
            oi = b if a >= N_OLD else a
            if mask[wi]:
                ax.plot([W[wi, 0], P_o[oi, 0]], [W[wi, 1], P_o[oi, 1]], color="0.3", lw=0.2, alpha=0.25)
        ax.axvline(XIN_OLD if "Right" in title else -XIN_OLD, color="gray", ls="--", lw=0.7)
        ax.axvline(XIN_NEW if "Right" in title else -XIN_NEW, color="C0", lw=0.8)
        ax.set_aspect("equal")
        ax.set_title(f"{title}: n_comp={len(top)}; max={top[0] if top else 0}")
    fig.suptitle("reweld_v3 stage2: geo-proxy connected components (NOT bonds)")
    fig.tight_layout()
    fig.savefig(FIG / "stage2_wing_components_LR.png")
    plt.close(fig)

    # component size hist
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.6), dpi=140)
    for ax, sizes, title in ((axes[0], topL, "L"), (axes[1], topR, "R")):
        ax.bar(range(min(20, len(sizes))), sizes[:20], color="steelblue")
        ax.set_xlabel("component rank")
        ax.set_ylabel("size")
        ax.set_title(f"{title} top components")
    fig.tight_layout()
    fig.savefig(FIG / "stage2_component_size_rank.png")
    plt.close(fig)

    # coverage overview
    fig, ax = plt.subplots(figsize=(6.4, 6.2), dpi=140)
    ax.scatter(P_c[:N_OLD, 0], P_c[:N_OLD, 1], s=1, c="0.65", alpha=0.35, label="old DEM")
    ax.scatter(W[:, 0], W[:, 1], s=2, c="C1", alpha=0.55, label="wing")
    if len(fem):
        ax.scatter(fem[:, 0], fem[:, 1], s=1, c="C0", alpha=0.25, label="FEM nodes")
    ax.axvline(PW, color="C3", ls=":", label="platen")
    ax.axvline(-PW, color="C3", ls=":")
    ax.axvline(XIN_NEW, color="C0", ls="--", label="XIN=13.5")
    ax.axvline(-XIN_NEW, color="C0", ls="--")
    ax.set_aspect("equal")
    ax.legend(markerscale=3, fontsize=8)
    ax.set_title("stage2 coverage overview (geometry only)")
    fig.tight_layout()
    fig.savefig(FIG / "stage2_coverage_overview.png")
    plt.close(fig)

    # platen y coverage
    fig, ax = plt.subplots(figsize=(6.2, 3.8), dpi=140)
    yy = [r["y_mm"] for r in cov_rows]
    xx = [r["dem_surface_max_absx_mm"] for r in cov_rows]
    ax.plot(yy, xx, color="C1", lw=1.0, label="DEM surface max |x|")
    ax.axhline(PW * 1e3, color="C3", ls=":", label="platen half-width")
    ax.axhline(XIN_NEW * 1e3, color="C0", ls="--", label="XIN")
    ax.set_xlabel("y (mm)")
    ax.set_ylabel("max |x| surface (mm)")
    ax.set_title("platen geometric coverage vs y (≠ runtime contact)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "stage2_platen_coverage_y.png")
    plt.close(fig)

    print("GATE", code)
    print(gate)
    print("L", repL)
    print("R", repR)
    print("freeze", freeze_ok, "phys", phys_same, "mesh", mesh_ok, "geo", geo_ok, "conn", conn_ok)


if __name__ == "__main__":
    main()
