# -*- coding: utf-8 -*-
"""Fault-locate Brazil FEM-DEM (read-only): bond counts, full-path, first break, drop sync.

Bond proxy ID = sorted(particle_i, particle_j) after matching bond endpoints to nearest
particle; particle identity = write-order index IF ref coords (x-disp) align across frames,
else quantized ref position. Report risks.

Does not claim causation from temporal co-occurrence.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUT = ROOT / "figures" / "brazil_fault_locate"
RD, XIN, H_C, W_I, X_C = 0.0255, 0.00975, 0.003, 0.002, 0.003
QREF = 1e7

CASES = {
    "5MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050",
        stem="12brazil_vstrip_arc_lscirc_r050",
        peak=3400000,
        drop=None,
        key_extra=[200000, 150000, 250000, 4200000, 5700000],
    ),
    "10MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        peak=4200000,
        drop=(6650000, 7300000),
        key_extra=[200000, 150000, 250000, 5000000],
    ),
    "15MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        peak=7600000,
        drop=(7600000, 8650000),
        key_extra=[200000, 150000, 250000, 4200000, 6650000],
    ),
}


def read_mon(p):
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) >= 17:
                rows.append([float(a[0]), float(a[4]), float(a[16])])
    return np.asarray(rows)


def read_bd(out, stem):
    p = out / f"z-BD-{stem}.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        hdr = [h.strip() for h in next(f).split(",")]
        for L in f:
            a = [x.strip() for x in L.split(",")]
            if len(a) >= 8:
                rows.append([float(x) for x in a[:8]])
    return hdr, np.asarray(rows)


def list_bond_frames(out, stem):
    return sorted(
        (int(p.stem.rsplit("-", 1)[-1]), p)
        for p in out.glob(f"{stem}-dem-bonds-*.vtk")
    )


def nearest(fr, step):
    s, p = min(fr, key=lambda x: abs(x[0] - step))
    return s, p, abs(s - step)


def _scalar_block(txt, name, n, ncomp=1):
    k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
    m = k + 1
    if txt[m].startswith("LOOKUP"):
        m += 1
    vals = []
    need = n * ncomp
    while m < len(txt) and len(vals) < need:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    a = np.asarray(vals[:need], float)
    return a.reshape(n, ncomp) if ncomp > 1 else a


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


def read_particles(path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    n = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + n]], float)
    mat = _scalar_block(txt, "mat", n).astype(int)
    disp = _vector_block(txt, "displacement", n)
    fields = [t.split()[1] for t in txt if t.startswith("SCALARS") or t.startswith("VECTORS")]
    ref = pts - disp
    return dict(pts=pts, mat=mat, disp=disp, ref=ref, n=n, fields=fields)


def read_bonds(path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    br = _scalar_block(txt, "broken", ncell).astype(int)
    try:
        fn = _scalar_block(txt, "normal_force", ncell)
    except StopIteration:
        fn = np.zeros(ncell)
    names = [t.split()[1] for t in txt if t.startswith("SCALARS")]
    return A, B, br, fn, names


def vtk_field_names(path, max_lines=80):
    names = []
    if not path or not path.is_file():
        return names
    raw = path.read_bytes()[:8000]
    if b"BINARY" in raw.split(b"\n", 5)[:5]:
        # only ASCII header lines before binary payload
        text = raw.decode("latin1", errors="ignore").splitlines()
        for L in text[:40]:
            if L.startswith("SCALARS") or L.startswith("VECTORS"):
                names.append(L.strip() + " [BINARY_FILE]")
            if L.startswith("CELL_DATA") or L.startswith("POINT_DATA"):
                names.append(L.strip() + " [BINARY_FILE]")
        if not names:
            names.append("BINARY_VTK_header_only")
        return names
    with path.open(encoding="utf-8", errors="ignore") as f:
        for i, L in enumerate(f):
            if i > max_lines:
                break
            if L.startswith("SCALARS") or L.startswith("VECTORS"):
                names.append(L.strip())
            if L.startswith("CELL_DATA") or L.startswith("POINT_DATA"):
                names.append(L.strip())
    return names


def read_fragment_ids(path):
    """Return fragment_id array, or dict note if binary/unreadable."""
    if not path.is_file():
        return None
    # detect BINARY
    head = path.read_bytes()[:200]
    if b"BINARY" in head:
        return {"binary": True, "note": "fragment VTK BINARY — IDs not parsed"}
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    try:
        i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
        n = int(txt[i].split()[1])
        fid = _scalar_block(txt, "fragment_id", n).astype(int)
        return fid
    except Exception as e:
        return {"binary": False, "note": f"fragment parse failed: {e}"}


def zone_of_mid(m):
    ax, ay = abs(m[0]), abs(m[1])
    if ay > RD - H_C:
        return "contact"
    if ax > XIN - W_I:
        return "interface"
    if ax < X_C:
        return "center"
    return "mid"


def match_endpoint_to_particle(endpoints, part_pts):
    """Nearest particle index for each endpoint. Report max match distance."""
    # brute ok for 83k*2 vs 27k is heavy — use grid
    cell = 0.002
    buckets = defaultdict(list)
    for i, p in enumerate(part_pts):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
        buckets[key].append(i)
    idx = np.empty(len(endpoints), dtype=int)
    dist = np.empty(len(endpoints), float)
    for e, p in enumerate(endpoints):
        ix, iy, iz = (
            int(np.floor(p[0] / cell)),
            int(np.floor(p[1] / cell)),
            int(np.floor(p[2] / cell)),
        )
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
        if not cand:
            # fallback global — rare
            d = np.linalg.norm(part_pts - p, axis=1)
            j = int(np.argmin(d))
            idx[e], dist[e] = j, d[j]
            continue
        C = part_pts[cand]
        d = np.linalg.norm(C - p, axis=1)
        jloc = int(np.argmin(d))
        idx[e], dist[e] = cand[jloc], d[jloc]
    return idx, dist


def bond_keys_from_particles(A, B, part):
    """Return list of frozenset/tuple sorted particle index pairs + match quality."""
    ends = np.vstack([A, B])
    idx, dist = match_endpoint_to_particle(ends, part["pts"])
    ia, ib = idx[: len(A)], idx[len(A) :]
    da, db = dist[: len(A)], dist[len(A) :]
    keys = []
    for a, b in zip(ia, ib):
        if a == b:
            keys.append(None)  # collision / degenerate
        else:
            keys.append((min(int(a), int(b)), max(int(a), int(b))))
    qual = dict(
        max_match_dist=float(max(da.max(), db.max())),
        median_match_dist=float(np.median(np.concatenate([da, db]))),
        n_degenerate=sum(1 for k in keys if k is None),
        n_bonds=len(A),
    )
    return keys, qual


def check_particle_id_stability(out, stem, steps):
    """Compare ref=x-disp across frames at same write index."""
    rows = []
    base = None
    base_step = None
    for s in steps:
        p = out / f"{stem}-dem-particles-{s}.vtk"
        if not p.is_file():
            rows.append(dict(step=s, ok=False, note="missing"))
            continue
        part = read_particles(p)
        if base is None:
            base = part
            base_step = s
            rows.append(
                dict(
                    step=s,
                    ok=True,
                    n=part["n"],
                    note="reference_frame",
                    max_ref_err=0.0,
                    n_mismatch=0,
                    has_id_field=("id" in " ".join(part["fields"]).lower()),
                    fields=",".join(part["fields"]),
                )
            )
            continue
        if part["n"] != base["n"]:
            rows.append(dict(step=s, ok=False, n=part["n"], note=f"n_changed_vs_{base_step}"))
            continue
        err = np.linalg.norm(part["ref"] - base["ref"], axis=1)
        rows.append(
            dict(
                step=s,
                ok=True,
                n=part["n"],
                note="index_vs_ref_coords",
                max_ref_err=float(err.max()),
                median_ref_err=float(np.median(err)),
                n_mismatch=int((err > 1e-6).sum()),
                n_bad_1e4=int((err > 1e-4).sum()),
                mat_equal=bool(np.array_equal(part["mat"], base["mat"])),
                has_id_field=False,
                fields=",".join(part["fields"]),
            )
        )
    return rows


def broken_set(keys, br):
    s = set()
    for k, b in zip(keys, br):
        if b > 0 and k is not None:
            s.add(k)
    return s


def build_key_table(out, stem, step, part_cache):
    """Build cell->(pi,pj) once; reuse if ncell stable."""
    bp = out / f"{stem}-dem-bonds-{step}.vtk"
    pp = out / f"{stem}-dem-particles-{step}.vtk"
    A, B, br, fn, bnames = read_bonds(bp)
    if step not in part_cache:
        part_cache[step] = read_particles(pp)
    keys, qual = bond_keys_from_particles(A, B, part_cache[step])
    return dict(step=step, keys=keys, ncell=len(br), qual=qual, bnames=bnames)


def analyze_frame(out, stem, step, part_cache, key_table=None):
    bp = out / f"{stem}-dem-bonds-{step}.vtk"
    pp = out / f"{stem}-dem-particles-{step}.vtk"
    A, B, br, fn, bnames = read_bonds(bp)
    if step not in part_cache:
        part_cache[step] = read_particles(pp)
    part = part_cache[step]
    if key_table is not None and key_table["ncell"] == len(br):
        keys, qual = key_table["keys"], key_table["qual"]
        qual = dict(qual)
        qual["key_source"] = f"reused_table_from_step_{key_table['step']}"
    else:
        keys, qual = bond_keys_from_particles(A, B, part)
        qual["key_source"] = "rebuilt_this_frame"
    mids = 0.5 * (A + B)
    br_m = br > 0
    zones = defaultdict(int)
    for m, b in zip(mids, br):
        if b > 0:
            zones[zone_of_mid(m)] += 1
    off_axis = int(((np.abs(mids[:, 0]) > 0.006) & br_m).sum())
    in_corr = int(((np.abs(mids[:, 0]) < 0.006) & br_m).sum())
    frag_p = out / f"{stem}-fragment-{step}.vtk"
    fid = read_fragment_ids(frag_p)
    frag_info = None
    if isinstance(fid, dict):
        frag_info = dict(n_frag=None, max_size=None, n_nodes=None, **fid)
    elif fid is not None:
        u, c = np.unique(fid, return_counts=True)
        frag_info = dict(n_frag=len(u), max_size=int(c.max()), n_nodes=len(fid))
    fem_fields = {
        "M": vtk_field_names(out / f"{stem}-M-{step}.vtk"),
        "stress": vtk_field_names(out / f"{stem}-stress-{step}.vtk"),
        "fragment": vtk_field_names(frag_p),
    }
    return dict(
        step=step,
        keys=keys,
        br=br,
        fn=fn,
        mids=mids,
        qual=qual,
        zones=dict(zones),
        N_global=int(br_m.sum()),
        n_corr=in_corr,
        n_off_corridor=off_axis,
        bond_fields=bnames,
        part_fields=part["fields"],
        frag=frag_info,
        fem_fields=fem_fields,
        A=A,
        B=B,
        part=part,
    )


def first_break_scan(out, stem, fr, part_cache):
    """Find first VTK with broken>0; report interval and zone/fn."""
    prev_s = None
    for s, p in fr:
        A, B, br, fn, _ = read_bonds(p)
        if br.sum() == 0:
            prev_s = s
            continue
        # first non-zero
        if s not in part_cache:
            pp = out / f"{stem}-dem-particles-{s}.vtk"
            part_cache[s] = read_particles(pp)
        keys, qual = bond_keys_from_particles(A, B, part_cache[s])
        mids = 0.5 * (A + B)
        sel = br > 0
        zs = [zone_of_mid(m) for m in mids[sel]]
        from collections import Counter

        zc = Counter(zs)
        # pick one interface break if any
        iface = [
            (i, mids[i], fn[i], keys[i])
            for i in np.flatnonzero(sel)
            if zone_of_mid(mids[i]) == "interface"
        ]
        sample = iface[0] if iface else (
            int(np.flatnonzero(sel)[0]),
            mids[int(np.flatnonzero(sel)[0])],
            fn[int(np.flatnonzero(sel)[0])],
            keys[int(np.flatnonzero(sel)[0])],
        )
        return dict(
            first_vtk_with_break=s,
            prev_vtk_zero=prev_s,
            interval=(prev_s, s),
            n_broken=int(sel.sum()),
            zone_counts=dict(zc),
            sample_zone=zone_of_mid(sample[1]),
            sample_mid_mm=(sample[1][0] * 1e3, sample[1][1] * 1e3),
            sample_fn=float(sample[2]),
            sample_key=sample[3],
            has_tangential=False,
            match_qual=qual,
        )
    return None


def plot_full_disk(tag, step, an, path, title_extra=""):
    m = an["mids"][an["br"] > 0]
    fig, ax = plt.subplots(figsize=(4.6, 4.8))
    if len(m):
        ax.scatter(m[:, 0] * 1e3, m[:, 1] * 1e3, s=2, c="#444444", label=f"broken N={an['N_global']}")
    # corridor guide
    ax.axvline(-6, color="r", ls=":", lw=0.7, label="|x|=6mm")
    ax.axvline(6, color="r", ls=":", lw=0.7)
    ax.axvline(-(XIN - W_I) * 1e3, color="b", ls="--", lw=0.6, label="interface")
    ax.axvline((XIN - W_I) * 1e3, color="b", ls="--", lw=0.6)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(RD * 1e3 * np.cos(th), RD * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.set_aspect("equal")
    ax.set_xlim(-28, 28)
    ax.set_ylim(-28, 28)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    z = an["zones"]
    ax.set_title(
        f"{tag} step={step} {title_extra}\n"
        f"N_global={an['N_global']} corr={an['n_corr']} off={an['n_off_corridor']} | "
        f"c/i/m/ct={z.get('center',0)}/{z.get('interface',0)}/{z.get('mid',0)}/{z.get('contact',0)}"
    )
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_drop_align(tag, mon, bd, drop_rows, path):
    fig, ax = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    # restrict BD to window +/- margin
    lo, hi = drop_rows[0]["vtk_step"], drop_rows[-1]["vtk_step"]
    m = (bd[:, 0] >= lo - 2e5) & (bd[:, 0] <= hi + 2e5)
    b = bd[m]
    ax[0].plot(b[:, 0] / 1e6, b[:, 2], lw=0.8, label="Fy BD")
    ax[0].plot(
        [r["vtk_step"] / 1e6 for r in drop_rows],
        [r["fy"] for r in drop_rows],
        "o",
        ms=4,
        label="Fy@VTK",
    )
    ax[0].legend(fontsize=8)
    ax[0].set_ylabel("Fy (N)")
    ax[0].set_title(f"{tag} drop window: co-occurrence only (no causation claim)")
    ax[1].plot(b[:, 0] / 1e6, b[:, 4], lw=0.8, label="Ek")
    ax[1].legend(fontsize=8)
    ax[1].set_ylabel("Ek (J)")
    ax[2].bar(
        [r["vtk_step"] / 1e6 for r in drop_rows],
        [r["delta_N_global"] for r in drop_rows],
        width=0.04,
        label="delta_N_global",
        color="#555",
    )
    ax[2].plot(
        [r["vtk_step"] / 1e6 for r in drop_rows],
        [r["delta_n_corridor"] for r in drop_rows],
        "r.-",
        label="delta_n_corridor",
    )
    ax[2].legend(fontsize=8)
    ax[2].set_ylabel("deltas")
    ax[2].set_xlabel("step / 1e6")
    for a in ax:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    id_rows = []
    count_rows = []
    path_rows = []
    first_rows = []
    drop_rows_all = []
    inventory = []
    conclusions = []

    for tag, cfg in CASES.items():
        print("=" * 68, tag)
        out, stem = cfg["out"], cfg["stem"]
        mon = read_mon(out / "zMonitor-Node-plate_top.csv")
        hdr, bd = read_bd(out, stem)
        fr = list_bond_frames(out, stem)
        part_cache = {}

        # --- particle ID stability ---
        stab_steps = [1, 200000, cfg["peak"]]
        if cfg["drop"]:
            stab_steps += [cfg["drop"][0], cfg["drop"][1]]
        stab = check_particle_id_stability(out, stem, sorted(set(stab_steps)))
        for r in stab:
            r["case"] = tag
            id_rows.append(r)
            print(
                f"  ID stab step={r.get('step')}: {r.get('note')} "
                f"max_ref_err={r.get('max_ref_err')} n_mismatch={r.get('n_mismatch')}"
            )
        index_ok = all(
            r.get("ok") and r.get("n_mismatch", 0) == 0
            for r in stab
            if r.get("note") != "missing"
        )
        id_method = (
            "particle_write_index_stable_via_ref_coords"
            if index_ok
            else "particle_write_index_WITH_RISK_see_table"
        )
        print(f"  bond key method: sorted(pi,pj) after nearest-endpoint match; particle={id_method}")

        # build key table at earliest available frame (prefer step 1)
        key_src = 1 if (out / f"{stem}-dem-bonds-1.vtk").is_file() else fr[0][0]
        key_table = build_key_table(out, stem, key_src, part_cache)
        print(
            f"  key_table @{key_src}: ncell={key_table['ncell']} "
            f"match_max={key_table['qual']['max_match_dist']:.3e} "
            f"degen={key_table['qual']['n_degenerate']}"
        )
        # verify keys at peak: rebuild once and compare to early table
        vs, _, _ = nearest(fr, cfg["peak"])
        A_p, B_p, br_p, _, _ = read_bonds(out / f"{stem}-dem-bonds-{vs}.vtk")
        if vs not in part_cache:
            part_cache[vs] = read_particles(out / f"{stem}-dem-particles-{vs}.vtk")
        keys_peak, qual_peak = bond_keys_from_particles(A_p, B_p, part_cache[vs])
        same_n = key_table["ncell"] == len(br_p)
        if same_n:
            mism = sum(
                1
                for a, b in zip(key_table["keys"], keys_peak)
                if a != b and a is not None and b is not None
            )
            print(
                f"  key stability step{key_src}->peak: mism_pairs={mism}/{len(br_p)} "
                f"peak_match_max={qual_peak['max_match_dist']:.3e}"
            )
        else:
            mism = -1
            print("  key stability: ncell changed — cell reuse unsafe")

        # --- inventory once ---
        an_peak = analyze_frame(out, stem, vs, part_cache, key_table=key_table if same_n else None)
        inv = dict(
            case=tag,
            bond_scalars=an_peak["bond_fields"],
            particle_fields=an_peak["part_fields"],
            fem_M=an_peak["fem_fields"]["M"],
            fem_stress=an_peak["fem_fields"]["stress"],
            fem_fragment=an_peak["fem_fields"]["fragment"],
            has_bond_tangent=False,
            has_contact_force=any("force" in x.lower() for x in an_peak["part_fields"]),
            has_fem_damage=any(
                "damage" in x.lower() or "fail" in x.lower() or "status" in x.lower()
                for x in an_peak["fem_fields"]["M"] + an_peak["fem_fields"]["stress"]
            ),
            fragment_only=("fragment_id" in " ".join(an_peak["fem_fields"]["fragment"])),
            missing=[
                "native_bond_ID",
                "native_particle_ID_scalar",
                "bond_tangential_force",
                "contact_force_vectors",
                "FEM_damage/failure_field",
                "section_traction",
            ],
        )
        if not inv["has_fem_damage"]:
            inv["missing"].append("FEM_damage_confirmed_absent_in_M/stress")
        inventory.append(inv)
        print(f"  inventory bond={inv['bond_scalars']} FEM_damage={inv['has_fem_damage']} frag={inv['fragment_only']}")
        print(f"  missing: {inv['missing']}")

        # --- first break ---
        fb = first_break_scan(out, stem, fr, part_cache)
        if fb:
            fb["case"] = tag
            first_rows.append(fb)
            print(
                f"  first break VTK in ({fb['prev_vtk_zero']}, {fb['first_vtk_with_break']}] "
                f"N={fb['n_broken']} zones={fb['zone_counts']} "
                f"sample {fb['sample_zone']} Fn={fb['sample_fn']:.3f} mid_mm={fb['sample_mid_mm']}"
            )

        # --- key frames full path ---
        want = {cfg["peak"], *cfg["key_extra"]}
        if cfg["drop"]:
            want |= {s for s, _ in fr if cfg["drop"][0] <= s <= cfg["drop"][1]}
        # also every 500k in drop for plots limited - for drop use all; for others selected
        frames_to_do = []
        for s, _ in fr:
            if s in want or s == cfg["peak"]:
                frames_to_do.append(s)
            elif cfg["drop"] and cfg["drop"][0] <= s <= cfg["drop"][1]:
                frames_to_do.append(s)
        frames_to_do = sorted(set(frames_to_do))

        prev_set = None
        prev_n_corr = None
        drop_local = []
        for s in frames_to_do:
            # skip if not exact frame file
            if not (out / f"{stem}-dem-bonds-{s}.vtk").is_file():
                continue
            an = analyze_frame(
                out, stem, s, part_cache, key_table=key_table if same_n else None
            )
            bset = broken_set(an["keys"], an["br"])
            if prev_set is None:
                dNg = 0
                new_keys = bset
            else:
                new_keys = bset - prev_set
                dNg = len(new_keys)
            dcorr = 0 if prev_n_corr is None else an["n_corr"] - prev_n_corr
            i = int(np.argmin(np.abs(mon[:, 0] - s)))
            fy, uy = float(mon[i, 2]), float(mon[i, 1])
            row = dict(
                case=tag,
                vtk_step=s,
                fy=fy,
                uy_mm=uy * 1e3,
                N_global=an["N_global"],
                delta_N_global=dNg,
                n_new_keys=len(new_keys) if prev_set is not None else an["N_global"],
                n_healed_keys=len(prev_set - bset) if prev_set is not None else 0,
                n_corr=an["n_corr"],
                delta_n_corridor=dcorr,
                n_off_corridor=an["n_off_corridor"],
                zone_center=an["zones"].get("center", 0),
                zone_mid=an["zones"].get("mid", 0),
                zone_interface=an["zones"].get("interface", 0),
                zone_contact=an["zones"].get("contact", 0),
                match_max_dist=an["qual"]["max_match_dist"],
                match_med_dist=an["qual"]["median_match_dist"],
                n_degenerate_keys=an["qual"]["n_degenerate"],
                frag_n=an["frag"]["n_frag"] if an["frag"] else None,
                frag_max=an["frag"]["max_size"] if an["frag"] else None,
                id_method=id_method,
            )
            count_rows.append(row)
            # path summary for peaks and drop ends
            if s == cfg["peak"] or s in cfg["key_extra"] or (
                cfg["drop"] and s in (cfg["drop"][0], cfg["drop"][1], cfg["drop"][0] + 50000)
            ):
                path_rows.append(
                    dict(
                        case=tag,
                        role="peak" if abs(s - cfg["peak"]) < 1 else "frame",
                        **{k: row[k] for k in row if k != "case"},
                        off_vs_corr_ratio=round(an["n_off_corridor"] / max(an["N_global"], 1), 3),
                        fem_damage_field="ABSENT",
                        fragment_note=(
                            f"fragment_id n_unique={an['frag']['n_frag']}"
                            if an["frag"]
                            else "no_fragment_vtk"
                        ),
                    )
                )
                plot_full_disk(
                    tag,
                    s,
                    an,
                    OUT / f"{tag}_full_{s}.png",
                    title_extra="peak" if abs(s - cfg["peak"]) < 1 else "",
                )
            if cfg["drop"] and cfg["drop"][0] <= s <= cfg["drop"][1]:
                drop_local.append(row)
            prev_set = bset
            prev_n_corr = an["n_corr"]
            print(
                f"  frame {s}: N_g={an['N_global']} dNg={row['delta_N_global']} "
                f"corr={an['n_corr']} dcorr={dcorr} off={an['n_off_corridor']} "
                f"frag={row['frag_n']} match_max={an['qual']['max_match_dist']:.2e}"
            )

        if drop_local:
            drop_rows_all.extend([{**r} for r in drop_local])
            plot_drop_align(tag, mon, bd, drop_local, OUT / f"{tag}_drop_align.png")
            # steepest Fy among drop VTK
            dfy = [drop_local[i]["fy"] - drop_local[i + 1]["fy"] for i in range(len(drop_local) - 1)]
            i_drop = int(np.argmax(dfy))
            a0, a1 = drop_local[i_drop], drop_local[i_drop + 1]
            # Ek at those steps from BD
            def bd_at(step):
                j = int(np.argmin(np.abs(bd[:, 0] - step)))
                return bd[j, 2], bd[j, 4]

            fy0, ek0 = bd_at(a0["vtk_step"])
            fy1, ek1 = bd_at(a1["vtk_step"])
            drop_note = (
                f"steepest_VTK_Fy_drop {a0['vtk_step']}->{a1['vtk_step']}: "
                f"dFy={dfy[i_drop]:.0f}N; delta_N_global={a1['delta_N_global']}; "
                f"delta_n_corridor={a1['delta_n_corridor']}; "
                f"n_off={a1['n_off_corridor']}; Ek {ek0:.3e}->{ek1:.3e}; "
                f"co_occurrence_only"
            )
        else:
            drop_note = "n/a"

        # off-corridor share at peak
        peak_row = [r for r in count_rows if r["case"] == tag and abs(r["vtk_step"] - cfg["peak"]) < 1]
        peak_off = peak_row[0]["n_off_corridor"] / max(peak_row[0]["N_global"], 1) if peak_row else None

        # drop window: does off-corridor dominate growth?
        if drop_local:
            off0, off1 = drop_local[0]["n_off_corridor"], drop_local[-1]["n_off_corridor"]
            ng0, ng1 = drop_local[0]["N_global"], drop_local[-1]["N_global"]
            alt_path = (
                f"drop off-corridor {off0}->{off1} (share {off0/max(ng0,1):.2f}->{off1/max(ng1,1):.2f}); "
                f"center {drop_local[0]['zone_center']}->{drop_local[-1]['zone_center']}; "
                f"interface {drop_local[0]['zone_interface']}->{drop_local[-1]['zone_interface']}; "
                f"contact {drop_local[0]['zone_contact']}->{drop_local[-1]['zone_contact']}"
            )
        else:
            alt_path = "see peak/post frames; no drop window"

        fb_c = first_rows[-1] if first_rows and first_rows[-1]["case"] == tag else {}
        conclusions.append(
            dict(
                case=tag,
                particle_ID=id_method,
                bond_ID=(
                    f"sorted(pi,pj)+cell reuse; peak_key_mismatch={mism}; "
                    f"match_max_peak={qual_peak['max_match_dist']:.3e}"
                ),
                peak_N_global=peak_row[0]["N_global"] if peak_row else None,
                peak_off_corridor_share=round(peak_off, 3) if peak_off is not None else None,
                peak_zones=(
                    f"c/m/i/ct={peak_row[0]['zone_center']}/{peak_row[0]['zone_mid']}/"
                    f"{peak_row[0]['zone_interface']}/{peak_row[0]['zone_contact']}"
                    if peak_row
                    else None
                ),
                first_break_interval=str(fb_c.get("interval")),
                first_break_zones=str(fb_c.get("zone_counts")),
                first_break_sample=(
                    f"{fb_c.get('sample_zone')} Fn={fb_c.get('sample_fn')} mid={fb_c.get('sample_mid_mm')}"
                    if fb_c
                    else None
                ),
                drop_note=drop_note,
                alt_path_note=alt_path,
                FEM_damage="ABSENT (M: Coor+id; stress: no damage/fail scalar)",
                fragment=(
                    an_peak["frag"].get("note")
                    if an_peak["frag"] and an_peak["frag"].get("note")
                    else f"fragment_id n_unique={an_peak['frag']['n_frag'] if an_peak['frag'] else 'NA'}"
                ),
                section_force="INSUFFICIENT (no Ft, contact force, FEM traction)",
                can_distinguish_crack_vs_dynamic=(
                    "NO: Fy+Ek+delta_N_global co-occur with DEM maps only; "
                    "no FEM damage series; VTK dt~50k; no causation claim"
                ),
                direct=(
                    "DEM broken maps; N_global vs delta_n_corridor; particle ref-index check; "
                    "first-break VTK interval; FEM damage field absent"
                ),
                supported_unproven=(
                    "progressive DEM damage; Ek rise near drop; "
                    "non-corridor DEM breaks if off_share high"
                ),
                cannot_judge=(
                    "physical through crack; FEM damage path; causal drop trigger; residual force path"
                ),
                next_minimal=(
                    "Add diagnostic VTK: persistent bond ID, Ft, contact forces, FEM damage/status; "
                    "then one minimal baseline re-run. Do NOT retune sig_t/tau_s/vy/coupling first."
                ),
            )
        )

    # write tables
    def dump(name, rows):
        if not rows:
            return
        clean = []
        for r in rows:
            rr = {k: ("" if v is None else v) for k, v in r.items()}
            clean.append(rr)
        path = OUT / name
        keys = []
        seen = set()
        for r in clean:
            for k in r:
                if k not in seen:
                    seen.add(k)
                    keys.append(k)
        with path.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            w.writerows(clean)
        print("wrote", path)

    dump("particle_id_stability.csv", id_rows)
    dump("bond_count_frames.csv", count_rows)
    dump("path_keyframes.csv", path_rows)
    dump("first_break.csv", first_rows)
    dump("drop_window_counts.csv", drop_rows_all)
    dump("output_inventory.csv", inventory)
    dump("fault_locate_conclusion.csv", conclusions)

    print("\n" + "=" * 68)
    print("FAULT LOCATE SUMMARY")
    for c in conclusions:
        print(f"\n[{c['case']}]")
        print(f"  ID: {c['particle_ID']}")
        print(f"  peak N_global={c['peak_N_global']} off_share={c['peak_off_corridor_share']} zones={c['peak_zones']}")
        print(f"  first_break: {c.get('first_break_interval', c.get('first_break'))}")
        print(f"  drop: {c['drop_note']}")
        print(f"  alt_path: {c['alt_path_note']}")
        print(f"  FEM: {c['FEM_damage']} | {c['fragment']}")
        print(f"  cannot: {c['cannot_judge']}")
    print(f"\nOUT {OUT}")
    print(
        "NEXT: add diagnostic VTK outputs — persistent bond ID, bond Ft, "
        "contact forces, and FEM damage/status — then one minimal baseline re-run; "
        "do NOT retune sig_t/tau_s/vy/coupling until those fields exist."
    )


if __name__ == "__main__":
    main()
