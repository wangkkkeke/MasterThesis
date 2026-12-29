# -*- coding: utf-8 -*-
"""Initial DEM packing + REAL bond-network audit (4 new FemDem Brazil cases).

Uses dem-particles / dem-bonds VTK Line endpoints + broken scalar.
Does NOT use d<2r*1.02 geo-proxy as substitute for real bonds.
Read-only; no inp edits / re-packing / re-run.
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = ROOT / "scans" / "four_new_femdem_compare" / "init_bond_audit"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402  (NN only, NOT bond proxy)

CASES = [
    dict(
        tag="strip_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        xin=0.00975,
        wide=False,
        N_OLD=26746,
    ),
    dict(
        tag="strip_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        xin=0.00975,
        wide=False,
        N_OLD=26746,
    ),
    dict(
        tag="xin135_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        xin=0.0135,
        wide=True,
        N_OLD=26746,
    ),
    dict(
        tag="xin135_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        xin=0.0135,
        wide=True,
        N_OLD=26746,
    ),
]

RD = 0.0255
H_CENTER = 0.003
MID_BAND = (0.003, 0.007)  # |x| mid strip
IFACE_IN = 0.002  # inward from xin
END_DY = 0.006  # near poles |y| > Rd - END_DY
MATCH_TOL = 1.5e-4  # endpoint->particle match (m)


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


def read_particles_vtk(path: Path):
    """ASCII POLYDATA particles: POINTS + POINT_DATA scalars (radius/mass if present)."""
    text = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(text) if t.startswith("POINTS"))
    npts = int(text[i].split()[1])
    pts = []
    for L in text[i + 1 :]:
        a = L.split()
        if len(a) >= 3:
            try:
                pts.append([float(a[0]), float(a[1]), float(a[2])])
            except ValueError:
                break
        if len(pts) >= npts:
            break
    pts = np.asarray(pts[:npts], float)
    fields = {}
    # find SCALARS under POINT_DATA
    for k, t in enumerate(text):
        if not t.startswith("SCALARS "):
            continue
        name = t.split()[1]
        m = k + 1
        if m < len(text) and text[m].startswith("LOOKUP"):
            m += 1
        vals = []
        while m < len(text) and len(vals) < npts:
            if text[m].startswith("SCALARS") or text[m].startswith("VECTORS") or text[m].startswith("POINT_DATA") or text[m].startswith("CELL_DATA"):
                break
            try:
                vals.extend(float(x) for x in text[m].split())
            except ValueError:
                break
            m += 1
        if len(vals) >= npts:
            fields[name] = np.asarray(vals[:npts], float)
    return pts, fields


def read_bonds_vtk(path: Path):
    """ASCII POLYDATA bonds: POINTS (2 per line), LINES, SCALARS broken."""
    text = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(text) if t.startswith("POINTS"))
    npts = int(text[i].split()[1])
    pts = []
    for L in text[i + 1 :]:
        a = L.split()
        if len(a) >= 3:
            try:
                pts.append([float(a[0]), float(a[1]), float(a[2])])
            except ValueError:
                break
        if len(pts) >= npts:
            break
    pts = np.asarray(pts[:npts], float)
    j = next(k for k, t in enumerate(text) if t.startswith("LINES"))
    ncell = int(text[j].split()[1])
    # verify LINES connectivity is 2 i j with sequential pairs often
    lines = []
    m = j + 1
    while m < len(text) and len(lines) < ncell:
        a = text[m].split()
        if not a:
            m += 1
            continue
        if a[0].isalpha():
            break
        nn = int(a[0])
        ids = [int(x) for x in a[1 : 1 + nn]]
        lines.append(ids)
        m += 1
    assert len(lines) == ncell, (len(lines), ncell)
    k = next(m for m, t in enumerate(text) if t.startswith("SCALARS broken"))
    m = k + 1
    if text[m].startswith("LOOKUP"):
        m += 1
    vals = []
    while m < len(text) and len(vals) < ncell:
        if text[m].startswith("SCALARS") or text[m].startswith("VECTORS"):
            break
        vals.extend(int(float(x)) for x in text[m].split())
        m += 1
    br = np.asarray(vals[:ncell], int)
    A = np.asarray([pts[ids[0]] for ids in lines], float)
    B = np.asarray([pts[ids[1]] for ids in lines], float)
    return A, B, br, npts, ncell


def match_endpoints(P, Q, tol=MATCH_TOL):
    """Match query points Q (N,3) to nearest particles via quantized hash + local refine."""
    # primary: round to 1e-7 m keys (VTK double centers usually exact)
    scale = 1e7
    key_to_i = {}
    keys = np.round(P * scale).astype(np.int64)
    for i, k in enumerate(keys):
        key_to_i[tuple(k)] = i
    N = len(Q)
    idx = np.full(N, -1, int)
    dist = np.full(N, np.inf)
    qk = np.round(Q * scale).astype(np.int64)
    miss = []
    for j in range(N):
        i = key_to_i.get(tuple(qk[j]))
        if i is not None:
            idx[j] = i
            dist[j] = float(np.linalg.norm(Q[j] - P[i]))
        else:
            miss.append(j)
    if miss:
        # fallback cell list for misses only
        cell = max(tol * 2, 2e-4)
        buckets = defaultdict(list)
        for i, p in enumerate(P):
            buckets[tuple(int(np.floor(c / cell)) for c in p)].append(i)
        for j in miss:
            q = Q[j]
            ix, iy, iz = (int(np.floor(c / cell)) for c in q)
            best_i, best = -1, np.inf
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for ii in buckets.get((ix + dx, iy + dy, iz + dz), []):
                            d = float(np.linalg.norm(q - P[ii]))
                            if d < best:
                                best, best_i = d, ii
            idx[j] = best_i
            dist[j] = best
    return idx, dist


def region_masks(P, xin, wide, N_OLD):
    ax = np.abs(P[:, 0])
    ay = np.abs(P[:, 1])
    m = {
        "center": ax < H_CENTER,
        "midband": (ax >= MID_BAND[0]) & (ax < MID_BAND[1]),
        "iface_in": (ax > xin - IFACE_IN) & (ax <= xin),
        "loading_end": ay > (RD - END_DY),
        "all": np.ones(len(P), bool),
    }
    if wide:
        m["wing"] = ax > 0.00975
        m["old_core"] = np.arange(len(P)) < N_OLD
    else:
        m["wing"] = np.zeros(len(P), bool)
        m["old_core"] = np.ones(len(P), bool)
    return m


def nn_stats(P, r_med):
    I, J = cell_pairs(P, 6.0 * r_med)
    nn = np.full(len(P), np.inf)
    if len(I):
        d = np.linalg.norm(P[I] - P[J], axis=1)
        for a, b, dist in zip(I, J, d):
            if dist < nn[a]:
                nn[a] = dist
            if dist < nn[b]:
                nn[b] = dist
    return nn


def bond_direction_stats(A, B, mask_bonds=None):
    V = B - A
    L = np.linalg.norm(V, axis=1)
    ok = L > 1e-12
    if mask_bonds is not None:
        ok = ok & mask_bonds
    V = V[ok]
    L = L[ok]
    if len(V) == 0:
        return dict(n=0)
    U = V / L[:, None]
    ux, uy, uz = U[:, 0], U[:, 1], U[:, 2]
    T = (U.T @ U) / len(U)
    w = np.linalg.eigvalsh(T)
    # fabric anisotropy a = (max-min)/mean of eigenvalues of T
    aniso = float((w.max() - w.min()) / max(abs(w.mean()), 1e-12))
    # fraction nearly horizontal vs vertical in xy
    abs_ux = np.abs(ux)
    abs_uy = np.abs(uy)
    frac_more_x = float((abs_ux > abs_uy).mean())
    frac_more_y = float((abs_uy > abs_ux).mean())
    # |uz| small => in-plane
    frac_inplane = float((np.abs(uz) < 0.3).mean())
    return dict(
        n=int(len(U)),
        aniso_eigen=aniso,
        eig_T=";".join(f"{x:.4f}" for x in w),
        frac_dir_more_x=frac_more_x,
        frac_dir_more_y=frac_more_y,
        frac_inplane_uzlt0p3=frac_inplane,
        mean_abs_ux=float(np.mean(abs_ux)),
        mean_abs_uy=float(np.mean(abs_uy)),
        mean_abs_uz=float(np.mean(np.abs(uz))),
        U=U,
    )


def main():
    concept = [
        dict(
            name="geo_near_contact",
            meaning="d<2r*tol potential neighbors; NOT used as bond substitute in this audit",
        ),
        dict(
            name="real_DEM_bond",
            meaning="VTK dem-bonds LINES present at init (+ broken flag); solver-written bond topology",
        ),
        dict(
            name="contact_force",
            meaning="NOT audited here; no claim of tensile/shear failure mode without force/failure flags",
        ),
    ]
    write_csv(NOTES / "concept_definitions.csv", concept)

    zone_rows = []
    coord_rows = []
    dir_rows = []
    cross_rows = []
    bridge_rows = []
    integrity_rows = []
    core_cmp = []

    P_ref_strip = None
    U_store = {}

    for cfg in CASES:
        tag = cfg["tag"]
        out, stem = cfg["out"], cfg["stem"]
        assert out.is_dir(), out
        pp = out / f"{stem}-dem-particles-1.vtk"
        bb = out / f"{stem}-dem-bonds-1.vtk"
        assert pp.is_file() and bb.is_file()

        P, fields = read_particles_vtk(pp)
        A, B, br, npts_b, ncell = read_bonds_vtk(bb)
        r = fields.get("radius", fields.get("Radius", fields.get("r")))
        mass = fields.get("mass", fields.get("Mass", fields.get("m")))
        if r is None:
            # infer from particle diameter field names
            for k in fields:
                if "rad" in k.lower() or k.lower() == "d":
                    r = fields[k]
                    break
        if r is None:
            # fallback: half of typical spacing — mark unknown
            r = np.full(len(P), 0.0004964202676)
            r_src = "assumed_from_inp_median"
        else:
            r_src = "vtk_scalar"
        if mass is None:
            mass = np.full(len(P), np.nan)
            m_src = "missing"
        else:
            m_src = "vtk_scalar"

        r_med = float(np.nanmedian(r))
        # match bond endpoints to particles (real topology)
        ia, da = match_endpoints(P, A, tol=MATCH_TOL)
        ib, db = match_endpoints(P, B, tol=MATCH_TOL)
        match_ok = (da < MATCH_TOL) & (db < MATCH_TOL) & (ia >= 0) & (ib >= 0) & (ia != ib)
        n_match = int(match_ok.sum())
        n_broken0 = int((br != 0).sum())

        # integrity: POINTS should be 2*ncell for this writer style
        integrity_rows.append(
            dict(
                tag=tag,
                n_particles=len(P),
                n_bond_lines=ncell,
                n_bond_points=npts_b,
                points_eq_2x_lines=(npts_b == 2 * ncell),
                n_broken_at_init=n_broken0,
                endpoint_match_ok=n_match,
                endpoint_match_frac=n_match / max(ncell, 1),
                match_tol_m=MATCH_TOL,
                max_match_dist_A=float(da.max()) if len(da) else None,
                max_match_dist_B=float(db.max()) if len(db) else None,
                radius_source=r_src,
                mass_source=m_src,
                r_median=r_med,
                note="real bonds = VTK LINES; geo-proxy NOT used as bond count",
            )
        )

        # coordination from matched intact bonds (broken==0 preferred for 'initial network')
        use = match_ok & (br == 0)
        if use.sum() < 0.9 * n_match:
            # if many broken at init, still use all matched
            use = match_ok
        deg = np.zeros(len(P), int)
        for a, b in zip(ia[use], ib[use]):
            deg[a] += 1
            deg[b] += 1

        masks = region_masks(P, cfg["xin"], cfg["wide"], cfg["N_OLD"])
        nn = nn_stats(P, r_med)
        # local packing proxy: nn/(2r)
        nn_over_2r = nn / (2.0 * r)

        # volume proxy per region: count / bbox volume of region particles (crude)
        for zname, msk in masks.items():
            if not msk.any():
                zone_rows.append(
                    dict(
                        tag=tag,
                        zone=zname,
                        n=0,
                        dens_proxy="",
                        r_mean="",
                        nn_mean_over_2r="",
                        deg_mean="",
                        deg_med="",
                        frac_deg0="",
                        frac_deg_le2="",
                        frac_deg_ge6="",
                    )
                )
                continue
            Pi = P[msk]
            # bbox volume
            span = Pi.max(0) - Pi.min(0)
            Vol = float(np.prod(np.maximum(span, 1e-9)))
            dens = len(Pi) / Vol
            di = deg[msk]
            nni = nn_over_2r[msk]
            nni = nni[np.isfinite(nni)]
            zone_rows.append(
                dict(
                    tag=tag,
                    zone=zname,
                    n=int(msk.sum()),
                    dens_proxy=dens,
                    r_mean=float(np.mean(r[msk])),
                    r_std=float(np.std(r[msk])),
                    nn_mean_over_2r=float(np.mean(nni)) if len(nni) else "",
                    nn_med_over_2r=float(np.median(nni)) if len(nni) else "",
                    deg_mean=float(di.mean()),
                    deg_med=float(np.median(di)),
                    deg_max=int(di.max()),
                    frac_deg0=float((di == 0).mean()),
                    frac_deg_le2=float((di <= 2).mean()),
                    frac_deg_ge6=float((di >= 6).mean()),
                )
            )

        # z-thickness distribution
        z = P[:, 2]
        coord_rows.append(
            dict(
                tag=tag,
                z_min=float(z.min()),
                z_max=float(z.max()),
                z_span=float(z.max() - z.min()),
                n_z_bins10=";".join(str(int(x)) for x in np.histogram(z, bins=10)[0]),
                LR_nL=int((P[:, 0] < 0).sum()),
                LR_nR=int((P[:, 0] > 0).sum()),
                LR_asym=abs(int((P[:, 0] < 0).sum()) - int((P[:, 0] > 0).sum())) / max(len(P), 1),
                TB_nTop=int((P[:, 1] > 0).sum()),
                TB_nBot=int((P[:, 1] < 0).sum()),
                TB_asym=abs(int((P[:, 1] > 0).sum()) - int((P[:, 1] < 0).sum())) / max(len(P), 1),
            )
        )

        # bond directions: all matched intact; also by zone of bond midpoint
        mid = 0.5 * (A + B)
        dstat = bond_direction_stats(A, B, mask_bonds=use)
        U_store[tag] = dstat.get("U")
        dir_rows.append(
            dict(
                tag=tag,
                scope="all_matched_intact",
                **{k: v for k, v in dstat.items() if k != "U"},
            )
        )
        for zname, zm in (
            ("center", np.abs(mid[:, 0]) < H_CENTER),
            ("loading_end", np.abs(mid[:, 1]) > (RD - END_DY)),
            ("iface_in", (np.abs(mid[:, 0]) > cfg["xin"] - IFACE_IN) & (np.abs(mid[:, 0]) <= cfg["xin"])),
        ):
            ds = bond_direction_stats(A, B, mask_bonds=use & zm)
            dir_rows.append(dict(tag=tag, scope=zname, **{k: v for k, v in ds.items() if k != "U"}))

        # cross x=0 bonds
        cross = use & (A[:, 0] * B[:, 0] < 0)
        n_cross = int(cross.sum())
        # along y of cross-plane bonds
        mid_c = mid[cross]
        if len(mid_c):
            # density along y: count in bins
            ybins = np.linspace(-RD, RD, 21)
            hist, edges = np.histogram(mid_c[:, 1], bins=ybins)
            cross_rows.append(
                dict(
                    tag=tag,
                    n_cross_x0=n_cross,
                    n_bonds_used=int(use.sum()),
                    frac_cross=n_cross / max(int(use.sum()), 1),
                    cross_y_hist=";".join(str(int(x)) for x in hist),
                    cross_mean_abs_y=float(np.mean(np.abs(mid_c[:, 1]))),
                    cross_frac_in_end=float((np.abs(mid_c[:, 1]) > (RD - END_DY)).mean()),
                    cross_frac_center_y=float((np.abs(mid_c[:, 1]) < 0.01).mean()),
                )
            )
            # save hist csv
            write_csv(
                NOTES / f"cross_x0_yhist_{tag}.csv",
                [dict(y_lo=float(edges[i]), y_hi=float(edges[i + 1]), count=int(hist[i])) for i in range(len(hist))],
            )
        else:
            cross_rows.append(dict(tag=tag, n_cross_x0=0, n_bonds_used=int(use.sum()), frac_cross=0))

        # wing-old bridges for wide cases
        if cfg["wide"]:
            bridge = use & (((ia < cfg["N_OLD"]) & (ib >= cfg["N_OLD"])) | ((ib < cfg["N_OLD"]) & (ia >= cfg["N_OLD"])))
            ww = use & (ia >= cfg["N_OLD"]) & (ib >= cfg["N_OLD"])
            oo = use & (ia < cfg["N_OLD"]) & (ib < cfg["N_OLD"])
            bridge_rows.append(
                dict(
                    tag=tag,
                    n_old_old=int(oo.sum()),
                    n_old_wing=int(bridge.sum()),
                    n_wing_wing=int(ww.sum()),
                    wing_particles=int((np.arange(len(P)) >= cfg["N_OLD"]).sum()),
                    wing_deg0_frac=float((deg[cfg["N_OLD"] :] == 0).mean()) if len(P) > cfg["N_OLD"] else None,
                    wing_deg_mean=float(deg[cfg["N_OLD"] :].mean()) if len(P) > cfg["N_OLD"] else None,
                    note="REAL bond graph from VTK match; not geo-proxy",
                )
            )

        # old core compare among strip_05 and xin135
        if not cfg["wide"]:
            if tag == "strip_05":
                P_ref_strip = P.copy()
        else:
            if P_ref_strip is not None and len(P) >= cfg["N_OLD"]:
                err = float(np.max(np.abs(P[: cfg["N_OLD"]] - P_ref_strip[: cfg["N_OLD"]])))
                core_cmp.append(dict(tag=tag, vs="strip_05", old_core_max_coord_err=err, N_OLD=cfg["N_OLD"]))

        # ---- figures per case ----
        # deg hist
        fig, ax = plt.subplots(figsize=(5.5, 3.6), dpi=130)
        ax.hist(deg, bins=np.arange(0, max(int(deg.max()) + 2, 2)), color="steelblue", edgecolor="k", lw=0.3)
        ax.set_xlabel("coordination (real bonds)")
        ax.set_title(f"{tag} init degree mean={deg.mean():.2f} deg0={(deg==0).mean():.3f}")
        fig.tight_layout()
        fig.savefig(FIG / f"{tag}_degree_hist.png")
        plt.close(fig)

        # loading-end microstructure
        fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2), dpi=130)
        for ax, ysign, title in ((axes[0], 1.0, "top end"), (axes[1], -1.0, "bot end")):
            m = (P[:, 1] * ysign > (RD - END_DY)) if ysign > 0 else (P[:, 1] < -(RD - END_DY))
            ax.scatter(P[m, 0], P[m, 1], s=8, c=deg[m], cmap="viridis", vmin=0, vmax=max(8, int(deg.max())))
            # draw matched bonds in region
            mb = use & (np.abs(mid[:, 1]) > (RD - END_DY)) & ((mid[:, 1] * ysign) > 0)
            for a, b in zip(A[mb][::2], B[mb][::2]):
                ax.plot([a[0], b[0]], [a[1], b[1]], color="0.3", lw=0.25, alpha=0.4)
            ax.set_aspect("equal")
            ax.set_title(f"{tag} {title}")
        fig.colorbar(axes[0].collections[0], ax=axes.ravel().tolist(), fraction=0.03, label="deg")
        fig.suptitle(f"{tag} loading-end microstructure (real bonds)")
        fig.tight_layout()
        fig.savefig(FIG / f"{tag}_loading_end_microstructure.png")
        plt.close(fig)

        # cross-plane bonds
        fig, ax = plt.subplots(figsize=(4.2, 5.8), dpi=130)
        if n_cross:
            ax.scatter(mid_c[:, 0], mid_c[:, 1], s=6, c="C3", alpha=0.6)
            for a, b in zip(A[cross][::3], B[cross][::3]):
                ax.plot([a[0], b[0]], [a[1], b[1]], color="0.4", lw=0.3, alpha=0.35)
        ax.axvline(0, color="k", ls="--", lw=0.7)
        ax.set_aspect("equal")
        ax.set_title(f"{tag} cross-x=0 bonds n={n_cross}")
        fig.tight_layout()
        fig.savefig(FIG / f"cross_x0_{tag}.png")
        plt.close(fig)

        print(
            tag,
            "N",
            len(P),
            "bonds",
            ncell,
            "match",
            n_match,
            "deg_mean",
            f"{deg.mean():.2f}",
            "cross",
            n_cross,
            flush=True,
        )

    # also compare strip_15 old core to strip_05
    # reload strip_15 particles quickly if needed — already have from loop? store P
    # core_cmp may only have xin vs strip_05; add strip_15 vs strip_05 by re-read
    P05, _ = read_particles_vtk(CASES[0]["out"] / f"{CASES[0]['stem']}-dem-particles-1.vtk")
    P15, _ = read_particles_vtk(CASES[1]["out"] / f"{CASES[1]['stem']}-dem-particles-1.vtk")
    core_cmp.append(
        dict(
            tag="strip_15",
            vs="strip_05",
            old_core_max_coord_err=float(np.max(np.abs(P15 - P05))) if len(P15) == len(P05) else -1,
            N_OLD=len(P05),
        )
    )

    write_csv(NOTES / "zone_density_coordination.csv", zone_rows)
    write_csv(NOTES / "symmetry_thickness.csv", coord_rows)
    write_csv(NOTES / "bond_direction_stats.csv", dir_rows)
    write_csv(NOTES / "cross_x0_bonds.csv", cross_rows)
    write_csv(NOTES / "bond_integrity_and_match.csv", integrity_rows)
    if bridge_rows:
        write_csv(NOTES / "xin135_real_bond_bridges.csv", bridge_rows)
    write_csv(NOTES / "old_core_coord_compare.csv", core_cmp)

    # 3D direction rose-like: 2D hist of (ux,uy) for each case
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 8.2), dpi=130)
    for ax, cfg in zip(axes.ravel(), CASES):
        U = U_store.get(cfg["tag"])
        if U is None or len(U) == 0:
            ax.set_title(cfg["tag"] + " empty")
            continue
        ax.hist2d(U[:, 0], U[:, 1], bins=40, range=[[-1, 1], [-1, 1]], cmap="magma")
        ax.set_aspect("equal")
        ax.set_xlabel("ux")
        ax.set_ylabel("uy")
        ax.set_title(cfg["tag"] + " bond dir (ux,uy)")
    fig.suptitle("Real bond direction distribution (init)")
    fig.tight_layout()
    fig.savefig(FIG / "bond_direction_uxuy_2dhist.png")
    plt.close(fig)

    # zone comparison figure: deg_mean by zone
    zones_plot = ["center", "midband", "iface_in", "loading_end", "wing"]
    fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=130)
    x = np.arange(len(zones_plot))
    w = 0.18
    for i, cfg in enumerate(CASES):
        vals = []
        for z in zones_plot:
            row = next((r for r in zone_rows if r["tag"] == cfg["tag"] and r["zone"] == z), None)
            vals.append(float(row["deg_mean"]) if row and row["deg_mean"] != "" else 0.0)
        ax.bar(x + (i - 1.5) * w, vals, width=w, label=cfg["tag"])
    ax.set_xticks(x)
    ax.set_xticklabels(zones_plot, rotation=15)
    ax.set_ylabel("mean coordination (real bonds)")
    ax.legend(fontsize=7)
    ax.set_title("Zone mean coordination")
    fig.tight_layout()
    fig.savefig(FIG / "zone_mean_coordination_bars.png")
    plt.close(fig)

    # ---- short conclusions ----
    # gather evidence
    def zget(tag, zone, key):
        r = next(x for x in zone_rows if x["tag"] == tag and x["zone"] == zone)
        return r[key]

    evidence = []
    # loading end low coordination?
    for tag in ("strip_05", "xin135_05", "strip_15", "xin135_15"):
        evidence.append(
            dict(
                item=f"loading_end_deg0_{tag}",
                answer=f"frac_deg0={zget(tag,'loading_end','frac_deg0')}; deg_mean={zget(tag,'loading_end','deg_mean')}; center_deg_mean={zget(tag,'center','deg_mean')}",
                code="",
            )
        )
    # cross plane
    for r in cross_rows:
        evidence.append(
            dict(
                item=f"cross_x0_{r['tag']}",
                answer=f"n={r.get('n_cross_x0')}; frac={r.get('frac_cross')}; end_frac={r.get('cross_frac_in_end')}",
                code="",
            )
        )
    for r in bridge_rows:
        evidence.append(
            dict(
                item=f"bridge_{r['tag']}",
                answer=f"ow={r['n_old_wing']} ww={r['n_wing_wing']} oo={r['n_old_old']}; wing_deg0={r['wing_deg0_frac']}",
                code="",
            )
        )
    for r in core_cmp:
        evidence.append(dict(item=f"core_{r['tag']}_vs_{r['vs']}", answer=f"max_err={r['old_core_max_coord_err']}", code=""))

    # Decide priority: compare loading_end deg vs center; cross density
    # Heuristic for conclusion text
    end_deg0_strip = float(zget("strip_05", "loading_end", "frac_deg0"))
    end_deg0_xin = float(zget("xin135_05", "loading_end", "frac_deg0"))
    cen_deg_strip = float(zget("strip_05", "center", "deg_mean"))
    end_deg_strip = float(zget("strip_05", "loading_end", "deg_mean"))
    cross_strip = next(r for r in cross_rows if r["tag"] == "strip_05")
    cross_xin = next(r for r in cross_rows if r["tag"] == "xin135_05")

    struct_support = False
    priority_zone = None
    reason = []
    if end_deg_strip + 0.5 < cen_deg_strip or end_deg0_strip > 0.05:
        struct_support = True
        priority_zone = "loading_end"
        reason.append("loading-end real-bond coordination weaker/sparser than center")
    if float(cross_strip.get("frac_cross") or 0) < 0.02:
        struct_support = True
        priority_zone = priority_zone or "center_split_plane"
        reason.append("sparse cross-x=0 real bonds")
    # wing bridge
    if bridge_rows:
        br0 = next(r for r in bridge_rows if r["tag"] == "xin135_05")
        if br0["wing_deg0_frac"] and float(br0["wing_deg0_frac"]) > 0.1:
            struct_support = True
            priority_zone = priority_zone or "wing_old_bridge"
            reason.append("wing has elevated zero-coordination under REAL bonds")

    if struct_support:
        verdict = (
            f"YES: initial REAL bond/packing structure shows anomalies supporting atypical split bias. "
            f"Priority adjust region: {priority_zone}. Reasons: " + "; ".join(reason)
        )
        code = "structure_evidence"
        next_step = f"优先调整区域: {priority_zone} 的初始布球/真实键生成（配位与跨面键），暂不先改 sig_t。"
    else:
        verdict = (
            "NO clear initial packing/real-bond topology smoking gun across zones "
            "(coordination and cross-x0 bonds not obviously deficient relative to center). "
            "Prefer next check: bond failure criterion / platen contact loading path."
        )
        code = "no_structure_smoking_gun"
        next_step = "转查键失效准则与压板接触加载路径（仍不改颗粒坐标/材料强度参数于本轮）。"

    write_csv(
        NOTES / "short_conclusions.csv",
        [
            dict(item="concepts", answer="geo-near-contact ≠ real DEM bond ≠ contact force", code="limit"),
            dict(item="method", answer="init dem-bonds VTK LINES + endpoint match; broken scalar for integrity", code=""),
            *evidence,
            dict(item="verdict_structure", answer=verdict, code=code),
            dict(item="priority_next", answer=next_step, code="action"),
        ],
        ["item", "answer", "code"],
    )

    print("VERDICT", code)
    print(verdict)
    print("NEXT", next_step)
    print("OUT", NOTES)


if __name__ == "__main__":
    main()
