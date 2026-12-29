# -*- coding: utf-8 -*-
"""DEM bond-failure mechanism + platen contact-path audit (4 new FemDem cases).

- First breaks via set difference ΔB_k = B_k \\ B_{k-1} on real VTK bonds
- Prefers pre-break normal_force from previous frame
- Dual midpoints: current VTK endpoints + particle reference (pts-disp)
- Failure criterion: document fields only; mark UNKNOWN where no source formula
- Contact evidence tiers: geometry / monitor / actual contact (likely absent)

Read-only. No re-packing, no param edits, no re-run.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
NOTES = ROOT / "scans" / "four_new_femdem_compare" / "bond_fail_contact_audit"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

RD = 0.0255
PW = 0.012  # platen half-width
H_CENTER = 0.003
END_DY = 0.006
IFACE_IN = 0.002
MATCH_TOL = 1.5e-4

CASES = [
    dict(
        tag="strip_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
        xin=0.00975,
        wide=False,
        sig_t=5e6,
        tau_s=5e6,
        inp=ROOT / "scans" / "sigt_scan_from12" / "sigt_05MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp",
    ),
    dict(
        tag="strip_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPax",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        xin=0.00975,
        wide=False,
        sig_t=1.5e7,
        tau_s=5e6,
        inp=ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp",
    ),
    dict(
        tag="xin135_05",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        stem="12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05",
        xin=0.0135,
        wide=True,
        sig_t=5e6,
        tau_s=5e6,
        inp=ROOT / "scans" / "xin135_run_sigt05" / "12brazil_vstrip_arc_lscirc_r050_xin135_reweld_v3_sigt05.inp",
    ),
    dict(
        tag="xin135_15",
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3",
        xin=0.0135,
        wide=True,
        sig_t=1.5e7,
        tau_s=5e6,
        inp=ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3.inp",
    ),
]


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


def _scalar_block(txt, name, n):
    k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    m = k + 1
    if txt[m].startswith("LOOKUP"):
        m += 1
    vals = []
    while m < len(txt) and len(vals) < n:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    return np.asarray(vals[:n], float)


def _vector_block(txt, name, n):
    k = next(m for m, t in enumerate(txt) if t.startswith(f"VECTORS {name}"))
    m = k + 1
    vals = []
    need = n * 3
    while m < len(txt) and len(vals) < need:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    return np.asarray(vals[:need], float).reshape(n, 3)


def read_bonds(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    br = _scalar_block(txt, "broken", ncell).astype(int)
    fn = _scalar_block(txt, "normal_force", ncell)
    return A, B, br, fn, ncell


def read_particles(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    n = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + n]], float)
    disp = _vector_block(txt, "displacement", n)
    ref = pts - disp
    return pts, disp, ref


def bond_steps(out, stem):
    return sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))


def build_particle_key_map(P):
    scale = 1e7
    m = {}
    keys = np.round(P * scale).astype(np.int64)
    for i, k in enumerate(keys):
        m[tuple(k)] = i
    return m, scale


def match_ends(P, A, B, tol=MATCH_TOL):
    keymap, scale = build_particle_key_map(P)
    n = len(A)
    ia = np.full(n, -1, int)
    ib = np.full(n, -1, int)
    # exact round match first
    for j in range(n):
        ka = tuple(np.round(A[j] * scale).astype(np.int64))
        kb = tuple(np.round(B[j] * scale).astype(np.int64))
        ia[j] = keymap.get(ka, -1)
        ib[j] = keymap.get(kb, -1)
    miss = np.where((ia < 0) | (ib < 0))[0]
    if len(miss):
        # rare fallback: brute nearest among small set — use cell
        from collections import defaultdict

        cell = max(tol * 2, 2e-4)
        buckets = defaultdict(list)
        for i, p in enumerate(P):
            buckets[tuple(int(np.floor(c / cell)) for c in p)].append(i)

        def nearest(q):
            ix, iy, iz = (int(np.floor(c / cell)) for c in q)
            best_i, best = -1, np.inf
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for ii in buckets.get((ix + dx, iy + dy, iz + dz), []):
                            d = float(np.linalg.norm(q - P[ii]))
                            if d < best:
                                best, best_i = d, ii
            return best_i if best < tol else -1

        for j in miss:
            if ia[j] < 0:
                ia[j] = nearest(A[j])
            if ib[j] < 0:
                ib[j] = nearest(B[j])
    ok = (ia >= 0) & (ib >= 0) & (ia != ib)
    return ia, ib, ok


def bond_key(i, j):
    return (int(i), int(j)) if i < j else (int(j), int(i))


def zone_of(m, xin):
    ax, ay = abs(float(m[0])), abs(float(m[1]))
    if ay > RD - END_DY:
        return "loading_end"
    if ax > xin - IFACE_IN:
        return "iface_in"
    if ax < H_CENTER:
        return "center"
    return "mid"


def dir_stats(vecs):
    if len(vecs) == 0:
        return dict(n=0)
    L = np.linalg.norm(vecs, axis=1)
    ok = L > 1e-12
    U = vecs[ok] / L[ok, None]
    # angle to loading axis (+y): 0 = parallel to load, 90 = horizontal (tension-prone for Brazil)
    # bond direction unit; loading axis e_y
    cos_to_y = np.abs(U[:, 1])
    ang_to_load_deg = np.degrees(np.arccos(np.clip(cos_to_y, 0, 1)))
    # more-horizontal vs more-vertical in xy
    frac_horiz = float((np.abs(U[:, 0]) > np.abs(U[:, 1])).mean())
    return dict(
        n=int(len(U)),
        mean_abs_ux=float(np.mean(np.abs(U[:, 0]))),
        mean_abs_uy=float(np.mean(np.abs(U[:, 1]))),
        mean_abs_uz=float(np.mean(np.abs(U[:, 2]))),
        mean_ang_to_load_deg=float(np.mean(ang_to_load_deg)),
        frac_more_horizontal_xy=frac_horiz,
        U=U,
        ang=ang_to_load_deg,
    )


def parse_mp_fields(inp: Path):
    if not inp.is_file():
        return dict(found=False)
    lines = inp.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next((k for k, L in enumerate(lines) if L.startswith("*MaterialParticle")), None)
    if i is None:
        return dict(found=False)
    row = [x.strip() for x in lines[i + 1].split(",") if x.strip() != ""]
    # positions from FemDem_关键词输入格式.md
    # 0 itype,1 rho,2 v,3 -3,4 dx,5 kn,6 -6,7 kt,8 mu,9 -9,10 zeta,11 sig_t,12 cfl,13 tau_s
    out = dict(found=True, raw=lines[i + 1][:160])
    try:
        out.update(
            dict(
                itype=row[0],
                rho=row[1],
                v=row[2],
                dx=row[4],
                kn=row[5],
                kt=row[7],
                mu=row[8],
                zeta=row[10],
                sig_t=row[11],
                cfl=row[12],
                tau_s=row[13],
            )
        )
    except Exception as e:
        out["parse_err"] = str(e)
    # keywords in same inp
    for key in ("*FullContact", "*DectionContactForce", "*ContactDetectionAlgorithm", "*CalulationType"):
        j = next((k for k, L in enumerate(lines) if L.startswith(key)), None)
        out[key] = lines[j + 1].strip() if j is not None and j + 1 < len(lines) else ""
    return out


def read_bd_peak(out, stem):
    p = out / f"z-BD-{stem}.csv"
    A = np.loadtxt(p, delimiter=",", skiprows=1)
    i = int(np.argmax(A[:, 2]))
    return dict(peak_step=float(A[i, 0]), peak_Uy=float(A[i, 1]), peak_Fy=float(A[i, 2]), last_step=float(A[-1, 0]))


def inventory_contact_outputs(out: Path):
    names = [p.name for p in out.glob("*")]
    hits = {
        "has_z_contact_dat": any(n == "z-contact.dat" for n in names),
        "has_contact_force_vtk": any("contact" in n.lower() and n.endswith(".vtk") for n in names),
        "has_pair_force_csv": any("contact" in n.lower() and n.endswith(".csv") and "Monitor" not in n for n in names),
        "has_monitor_top": any(n.startswith("zMonitor-Node-plate_top") for n in names),
        "has_BD": any(n.startswith("z-BD-") for n in names),
        "bond_scalars_known": "broken, normal_force only (no tangential in VTK)",
    }
    return hits


def analyze_case(cfg):
    out, stem, xin = cfg["out"], cfg["stem"], cfg["xin"]
    steps = bond_steps(out, stem)
    assert steps, out

    # scan for first broken frame
    prev_br_set = set()
    prev_key_to_fn = {}
    prev_key_to_meta = {}
    first_obs = None
    prev_step = None
    delta_keys = []
    delta_records = []

    # also keep init ncell
    A0, B0, br0, fn0, n0 = read_bonds(out / f"{stem}-dem-bonds-{steps[0]}.vtk")
    assert int(br0.sum()) == 0

    for s in steps:
        bp = out / f"{stem}-dem-bonds-{s}.vtk"
        pp = out / f"{stem}-dem-particles-{s}.vtk"
        A, B, br, fn, ncell = read_bonds(bp)
        Pcur, disp, Pref = read_particles(pp)
        ia, ib, ok = match_ends(Pcur, A, B)
        # build broken set by particle-pair key
        br_set = set()
        key_to_fn = {}
        key_to_meta = {}
        for k in range(ncell):
            if not ok[k]:
                continue
            key = bond_key(ia[k], ib[k])
            key_to_fn[key] = float(fn[k])
            # dual mids
            mid_cur = 0.5 * (A[k] + B[k])
            mid_ref = 0.5 * (Pref[ia[k]] + Pref[ib[k]])
            vec_cur = B[k] - A[k]
            vec_ref = Pref[ib[k]] - Pref[ia[k]]
            key_to_meta[key] = dict(
                mid_cur=mid_cur,
                mid_ref=mid_ref,
                vec_cur=vec_cur,
                vec_ref=vec_ref,
                pi=ia[k],
                pj=ib[k],
                fn=float(fn[k]),
                broken=int(br[k]),
            )
            if br[k] != 0:
                br_set.add(key)

        if first_obs is None and len(br_set) > 0:
            first_obs = s
            delta_keys = list(br_set - prev_br_set)
            # pre-break Fn from previous frame
            for key in delta_keys:
                meta = key_to_meta[key]
                fn_pre = prev_key_to_fn.get(key, None)
                meta_pre = prev_key_to_meta.get(key, {})
                mid_ref = meta["mid_ref"]
                mid_cur = meta["mid_cur"]
                vec = meta_pre.get("vec_ref", meta["vec_ref"])
                delta_records.append(
                    dict(
                        tag=cfg["tag"],
                        first_obs_vtk_step=s,
                        break_interval_prev=prev_step,
                        break_interval=(prev_step, s),
                        pi=meta["pi"],
                        pj=meta["pj"],
                        mid_ref_x=float(mid_ref[0]),
                        mid_ref_y=float(mid_ref[1]),
                        mid_ref_z=float(mid_ref[2]),
                        mid_cur_x=float(mid_cur[0]),
                        mid_cur_y=float(mid_cur[1]),
                        mid_cur_z=float(mid_cur[2]),
                        zone_ref=zone_of(mid_ref, xin),
                        zone_cur=zone_of(mid_cur, xin),
                        fn_at_first_obs=meta["fn"],
                        fn_prebreak=fn_pre,
                        vec_ref_x=float(vec[0]),
                        vec_ref_y=float(vec[1]),
                        vec_ref_z=float(vec[2]),
                        near_platen_geom=int(abs(mid_ref[1]) > (RD - END_DY) and abs(mid_ref[0]) <= PW + 0.001),
                    )
                )
            break

        prev_br_set = br_set
        prev_key_to_fn = key_to_fn
        prev_key_to_meta = key_to_meta
        prev_step = s

    # summarize first batch
    zones = [r["zone_ref"] for r in delta_records]
    from collections import Counter

    zc = Counter(zones)
    vecs = np.asarray([[r["vec_ref_x"], r["vec_ref_y"], r["vec_ref_z"]] for r in delta_records], float)
    ds = dir_stats(vecs)
    fn_pre = np.asarray([r["fn_prebreak"] for r in delta_records if r["fn_prebreak"] is not None], float)
    fn_obs = np.asarray([r["fn_at_first_obs"] for r in delta_records], float)

    # endpoint coordinate mode check at first_obs: compare bond mid_cur vs particle current mid
    coord_note = "bond VTK endpoints matched to particle CURRENT positions; mid_ref from particle (pts-disp)"

    summary = dict(
        tag=cfg["tag"],
        xin_mm=xin * 1e3,
        wide=cfg["wide"],
        n_bond_init=n0,
        first_obs_vtk_step=first_obs,
        break_interval_lo=prev_step,
        break_interval_hi=first_obs,
        n_new_breaks_delta=len(delta_records),
        zone_loading_end=zc.get("loading_end", 0),
        zone_center=zc.get("center", 0),
        zone_mid=zc.get("mid", 0),
        zone_iface_in=zc.get("iface_in", 0),
        frac_loading_end=zc.get("loading_end", 0) / max(len(delta_records), 1),
        frac_near_platen_geom=float(np.mean([r["near_platen_geom"] for r in delta_records])) if delta_records else None,
        dir_mean_ang_to_load_deg=ds.get("mean_ang_to_load_deg"),
        dir_frac_more_horizontal_xy=ds.get("frac_more_horizontal_xy"),
        fn_pre_mean=float(fn_pre.mean()) if len(fn_pre) else None,
        fn_pre_abs_mean=float(np.mean(np.abs(fn_pre))) if len(fn_pre) else None,
        fn_obs_abs_mean=float(np.mean(np.abs(fn_obs))) if len(fn_obs) else None,
        n_fn_pre_available=int(len(fn_pre)),
        coord_note=coord_note,
        zone_counts=dict(zc),
        U=ds.get("U"),
        mids_ref=np.asarray([[r["mid_ref_x"], r["mid_ref_y"]] for r in delta_records], float) if delta_records else np.zeros((0, 2)),
    )
    return summary, delta_records


def main():
    # --- failure criterion inventory from docs ---
    doc = ROOT / "FemDem_关键词输入格式.md"
    crit_rows = [
        dict(
            item="doc_source",
            answer=str(doc) if doc.is_file() else "missing",
            status="ok" if doc.is_file() else "missing",
        ),
        dict(
            item="sig_t_field_meaning",
            answer="MaterialParticle col after zeta: 粘结抗拉强度 Pa (documented field name)",
            status="documented_name",
        ),
        dict(
            item="tau_s_field_meaning",
            answer="MaterialParticle next strength col: 粘结抗剪强度 Pa; <=0 => tau_s=sig_t",
            status="documented_name",
        ),
        dict(
            item="failure_function",
            answer="UNKNOWN: docs name tensile/shear strengths but do NOT state independent max vs combined failure function, nor stress measure (force/area)",
            status="unknown",
        ),
        dict(
            item="broken_trigger",
            answer="UNKNOWN: VTK has SCALARS broken; no documented equation linking sig_t/tau_s to broken=1 in available workspace docs/source",
            status="unknown",
        ),
        dict(
            item="normal_force_meaning",
            answer="VTK scalar normal_force on bonds present; sign/convention and post-break value UNKNOWN without source. Pre-break frame preferred for magnitude description only — NOT tensile/shear diagnosis",
            status="limited",
        ),
        dict(
            item="tangential_force_output",
            answer="ABSENT in dem-bonds VTK (only broken + normal_force)",
            status="gap",
        ),
        dict(
            item="cannot_claim",
            answer="Cannot determine tension vs shear vs combined failure from current outputs",
            status="limit",
        ),
    ]

    mp_rows = []
    for cfg in CASES:
        mp = parse_mp_fields(cfg["inp"])
        mp_rows.append(
            dict(
                tag=cfg["tag"],
                inp_exists=cfg["inp"].is_file(),
                **{k: mp.get(k, "") for k in ("sig_t", "tau_s", "kn", "kt", "mu", "v", "zeta", "*FullContact", "*DectionContactForce", "*ContactDetectionAlgorithm")},
            )
        )
    write_csv(NOTES / "MaterialParticle_field_check.csv", mp_rows)
    write_csv(NOTES / "failure_criterion_inventory.csv", crit_rows)

    # --- contact capability ---
    contact_cap = []
    for cfg in CASES:
        inv = inventory_contact_outputs(cfg["out"])
        bd = read_bd_peak(cfg["out"], cfg["stem"])
        # geometry tier
        dem_covers_platen = True  # known from prior audits for these cases
        fem_under_platen_possible = (not cfg["wide"]) and (cfg["xin"] < PW)  # strip xin=9.75 < 12
        # actually strip XIN=9.75 < PW=12 means FEM can exist under platen outside DEM strip
        contact_cap.append(
            dict(
                tag=cfg["tag"],
                tier1_geometry_platen_half_mm=PW * 1e3,
                tier1_xin_mm=cfg["xin"] * 1e3,
                tier1_FEM_can_sit_under_platen_x=(cfg["xin"] < PW),
                tier1_DEM_surface_target_xin=cfg["xin"],
                tier2_has_monitor=inv["has_monitor_top"],
                tier2_has_BD=inv["has_BD"],
                tier2_peak_Fy=bd["peak_Fy"],
                tier2_peak_Uy_mm=bd["peak_Uy"] * 1e3,
                tier3_has_contact_force_vtk=inv["has_contact_force_vtk"],
                tier3_has_pair_force_csv=inv["has_pair_force_csv"],
                tier3_z_contact_dat_is_limits_only=inv["has_z_contact_dat"],
                bond_force_fields=inv["bond_scalars_known"],
                can_rebuild_platen_DEM_vs_FEM_load_share="NO — tier3 absent",
            )
        )
    write_csv(NOTES / "contact_output_capability.csv", contact_cap)

    # --- first-break analysis ---
    all_delta = []
    summaries = []
    for cfg in CASES:
        print("analyzing", cfg["tag"], flush=True)
        summary, delta = analyze_case(cfg)
        summaries.append(summary)
        all_delta.extend(delta)
        print(
            " ",
            cfg["tag"],
            "first_obs",
            summary["first_obs_vtk_step"],
            "interval",
            summary["break_interval_lo"],
            "->",
            summary["break_interval_hi"],
            "nΔ",
            summary["n_new_breaks_delta"],
            "end_frac",
            f"{summary['frac_loading_end']:.2f}",
            flush=True,
        )

    write_csv(NOTES / "first_break_delta_bonds.csv", all_delta)
    write_csv(
        NOTES / "first_break_summary.csv",
        [{k: v for k, v in s.items() if k not in ("U", "mids_ref", "zone_counts")} for s in summaries],
    )

    # spatial figure
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 8.6), dpi=130)
    for ax, s in zip(axes.ravel(), summaries):
        mids = s["mids_ref"]
        U = s.get("U")
        if len(mids):
            ax.scatter(mids[:, 0], mids[:, 1], s=10, c="C3", alpha=0.75, label="ΔB mids (ref)")
        ax.axhline(RD - END_DY, color="0.5", ls=":", lw=0.7)
        ax.axhline(-(RD - END_DY), color="0.5", ls=":", lw=0.7)
        ax.axvline(PW, color="C0", ls="--", lw=0.7, label="platen |x|")
        ax.axvline(-PW, color="C0", ls="--", lw=0.7)
        xin = next(c["xin"] for c in CASES if c["tag"] == s["tag"])
        ax.axvline(xin, color="C1", ls="-", lw=0.6)
        ax.axvline(-xin, color="C1", ls="-", lw=0.6)
        ax.set_aspect("equal")
        ax.set_title(
            f"{s['tag']} first ΔB n={s['n_new_breaks_delta']}\n"
            f"obs={s['first_obs_vtk_step']} end%={100*s['frac_loading_end']:.0f}"
        )
        ax.set_xlim(-0.028, 0.028)
        ax.set_ylim(-0.028, 0.028)
    fig.suptitle("First-break set-diff mids (particle REF coords)")
    fig.tight_layout()
    fig.savefig(FIG / "first_break_locations_ref.png")
    plt.close(fig)

    # direction hist
    fig, axes = plt.subplots(2, 2, figsize=(8.8, 6.8), dpi=130)
    for ax, s in zip(axes.ravel(), summaries):
        # recompute ang from stored U
        U = s.get("U")
        if U is None or len(U) == 0:
            ax.set_title(s["tag"] + " empty")
            continue
        ang = np.degrees(np.arccos(np.clip(np.abs(U[:, 1]), 0, 1)))
        ax.hist(ang, bins=18, range=(0, 90), color="steelblue", edgecolor="k", lw=0.3)
        ax.set_xlabel("angle to load axis y (deg)")
        ax.set_title(f"{s['tag']} mean={s['dir_mean_ang_to_load_deg']:.1f}")
    fig.suptitle("First ΔB bond directions (ref); 0=|| load, 90=horizontal")
    fig.tight_layout()
    fig.savefig(FIG / "first_break_direction_hist.png")
    plt.close(fig)

    # four questions
    # Q1: first break dominated by loading-end?
    end_fracs = [s["frac_loading_end"] for s in summaries]
    q1 = (
        "YES, spatially: first ΔB batches are loading-end dominated "
        f"(end fractions={[round(x,2) for x in end_fracs]}). "
        "This supports end-local first failure LOCATION, NOT the constitutive mode."
        if min(end_fracs) >= 0.5
        else "MIXED/PARTIAL: first ΔB not consistently end-dominated across all four."
    )
    q2 = (
        "NO: cannot determine tension vs shear vs combined. "
        "Docs name sig_t/tau_s as tensile/shear strengths but give no failure function; "
        "VTK lacks tangential force and documented broken trigger."
    )
    # Q3 contact path
    strip_fem_under = True  # xin 9.75 < 12
    xin_fem_under = False
    q3 = (
        "GEOMETRY+MONITOR only: strip has FEM-under-platen possibility (xin<PW) while xin135 reduces that; "
        "xin135 also showed much lower FEM Damage previously. "
        "NO tier-3 contact-pair forces — cannot prove platen load share change caused the damage pattern."
    )
    q4 = (
        "最小诊断输出：为 bonds VTK 增加 tangential_force（及可选 bond stress/failure-mode 标志），"
        "并导出压板–DEM / 压板–FEM 接触对与力分量；用同一算例重跑短程至首断+峰值，"
        "再判定端部首断是拉断主导还是接触路径/剪切主导。"
    )

    write_csv(
        NOTES / "short_answers.csv",
        [
            dict(item="Q1_end_first_break", answer=q1, code="location_yes_mode_unknown"),
            dict(item="Q2_tension_shear", answer=q2, code="unknown"),
            dict(item="Q3_platen_path", answer=q3, code="tier1_2_only"),
            dict(item="Q4_next_diagnostic", answer=q4, code="action"),
            dict(
                item="core_question",
                answer=(
                    "Uniform init bond topology + end-dominated first ΔB implies the atypical end failure "
                    "is NOT explained by missing center bonds; current data cannot resolve WHETHER "
                    "end bonds hit tensile/shear criterion first OR platen contact concentrates load at poles. "
                    "Need tangential bond force + contact-pair export."
                ),
                code="synthesis",
            ),
            dict(
                item="method_notes",
                answer="ΔB=setdiff broken keys by sorted(particle_i,particle_j); fn_pre from previous VTK; zones on mid_ref; no geo-proxy bonds",
                code="",
            ),
        ],
        ["item", "answer", "code"],
    )

    print("==== ANSWERS ====")
    print("Q1", q1)
    print("Q2", q2)
    print("Q3", q3)
    print("Q4", q4)
    print("OUT", NOTES)


if __name__ == "__main__":
    main()
