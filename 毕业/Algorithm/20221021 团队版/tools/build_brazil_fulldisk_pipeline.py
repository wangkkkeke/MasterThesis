# -*- coding: utf-8 -*-
"""Full-disk Brazil boundary matrix: pack DEM kernel → mesh → B0–B3 INP.

Does NOT overwrite formal cases. Does NOT start solver.
Output under scans/Brazil_boundary_matrix/
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "Brazil_boundary_matrix"
CORE = OUT / "DEM_kernel_fulldisk"
MOTHER = (
    ROOT
    / "scans"
    / "sigt_scan_from12"
    / "sigt_05MPa"
    / "12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp"
)
GEO_SCRIPT = ROOT / "tools" / "build_brazil_boundary_geos.py"
PACK_MOD = ROOT / "布球"
sys.path.insert(0, str(PACK_MOD))
from gen_irregular_packing import (  # noqa: E402
    cell_pairs,
    generate_strip,
    particle_lines,
    write_particle_element,
)

Rd = 0.0255
t = 0.026
PHI_TARGET = 0.6068  # mother header口径
SEED = 20261102


def read_mother_xin_r():
    text = MOTHER.read_text(encoding="utf-8", errors="ignore")
    m = re.search(r"xin\s*=\s*([0-9.]+)\s*mm", text)
    if not m:
        raise RuntimeError("xin not found in mother header")
    xin = float(m.group(1)) * 1e-3
    # particle radius from first PE line
    i = text.index("*ParticleElement")
    for line in text[i:].splitlines()[1:]:
        if line.startswith("*") or line.startswith("//"):
            continue
        parts = [p.strip() for p in line.split(",") if p.strip() != ""]
        if len(parts) >= 4:
            r = float(parts[3])
            break
    else:
        raise RuntimeError("no particle radius")
    return xin, r, text


def circ_strip_area(R: float, a: float) -> float:
    """Area of disk x^2+y^2<=R^2 intersect |x|<=a."""
    a = min(a, R)
    return 2.0 * (a * math.sqrt(R * R - a * a) + R * R * math.asin(a / R))


def domain_volume(rad_lim, x_lock, zlo, zhi):
    return circ_strip_area(rad_lim, x_lock) * (zhi - zlo)


def pack_kernel(xin, r):
    CORE.mkdir(parents=True, exist_ok=True)
    rad_lim = Rd - r
    x_lock = xin - r
    y_lock = rad_lim  # full circle: no flat crown clip
    zlo, zhi = r, t - r
    Vs = 4.0 / 3.0 * math.pi * r**3
    Vdom = domain_volume(rad_lim, x_lock, zlo, zhi)
    N = int(round(PHI_TARGET * Vdom / Vs))
    meta = dict(
        xin=xin,
        r=r,
        Rd=Rd,
        t=t,
        rad_lim=rad_lim,
        x_lock=x_lock,
        y_lock=y_lock,
        zlo=zlo,
        zhi=zhi,
        Vdom=Vdom,
        Vs=Vs,
        PHI_TARGET=PHI_TARGET,
        N=N,
        seed=SEED,
        note="FEM-DEM interface: geometric tangency |x|=xin-r for centers; no extra gap",
    )
    (CORE / "domain_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print("PACK N=", N, "Vdom=", Vdom, "phi_target=", PHI_TARGET, flush=True)

    pos, info = generate_strip(
        N,
        r,
        x_lock,
        y_lock,
        rad_lim,
        zlo,
        zhi,
        seed=SEED,
        stages=120,
        r0frac=0.38,
        iters=28,
        verbose=True,
        disk_strip_rim=True,
        n_rim=max(160, N // 10),
    )
    # force exact radius r (mother style); report residual overlap
    np.save(CORE / "positions.npy", pos)
    write_particle_element(
        CORE / "ParticleElement_block.txt",
        pos,
        r,
        header=[
            f"fulldisk DEM kernel seed={SEED} N={len(pos)} r={r} xin={xin}",
            f"domain Disk(Rd-r)∩|x|<=xin-r∩z∈[r,t-r]; phi_target={PHI_TARGET}",
        ],
    )
    qc = packing_qc(pos, r, xin, rad_lim, x_lock, zlo, zhi, Vdom)
    qc["pack_info"] = dict(
        r_deck=info[0], maxov=info[1], meanov=info[2], npairs_ov=info[3]
    )
    (CORE / "packing_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    plot_packing(pos, r, xin, CORE)
    return pos, qc, meta


def packing_qc(pos, r, xin, rad_lim, x_lock, zlo, zhi, Vdom):
    N = len(pos)
    Vs = 4.0 / 3.0 * math.pi * r**3
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1) if len(i) else np.zeros(0)
    touch = d <= 2.0 * r + 1e-9 if len(d) else np.zeros(0, dtype=bool)
    near = d <= 2.0 * r * 1.005 if len(d) else np.zeros(0, dtype=bool)
    coord = np.zeros(N, int)
    if len(i):
        np.add.at(coord, i[near], 1)
        np.add.at(coord, j[near], 1)
    ov = np.clip(2.0 * r - d, 0, None) if len(d) else np.zeros(0)
    ov = ov[ov > 1e-15]
    rho = np.hypot(pos[:, 0], pos[:, 1])
    # boundary vs interior
    margin = 3.0 * r
    on_bd = (
        (np.abs(pos[:, 0]) >= x_lock - margin)
        | (rho >= rad_lim - margin)
        | (pos[:, 2] <= zlo + margin)
        | (pos[:, 2] >= zhi - margin)
    )
    # pole coverage: centers near (0,±Rd) within 4r of pole target on rad_lim
    pole_top = np.array([0.0, rad_lim, 0.5 * t])
    # any particle near north pole arc mid
    d_pole_t = np.hypot(pos[:, 0], pos[:, 1] - rad_lim)
    d_pole_b = np.hypot(pos[:, 0], pos[:, 1] + rad_lim)
    return dict(
        N=N,
        r=r,
        phi_domain=float(N * Vs / Vdom),
        porosity=float(1.0 - N * Vs / Vdom),
        coord_mean_all=float(coord.mean()),
        coord_mean_interior=float(coord[~on_bd].mean()) if (~on_bd).any() else None,
        coord_mean_boundary=float(coord[on_bd].mean()) if on_bd.any() else None,
        rattler_frac=float((coord == 0).mean()),
        max_overlap=float(ov.max()) if len(ov) else 0.0,
        max_overlap_rel_2r=float(ov.max() / (2 * r)) if len(ov) else 0.0,
        n_overlap_pairs=int(len(ov)),
        n_near_pairs=int(near.sum()) if len(near) else 0,
        n_touch_pairs=int(touch.sum()) if len(touch) else 0,
        nn_min=float(d.min()) if len(d) else None,
        nn_min_over_2r=float(d.min() / (2 * r)) if len(d) else None,
        x_center_max=float(np.abs(pos[:, 0]).max()),
        x_lock=x_lock,
        rho_center_max=float(rho.max()),
        rad_lim=rad_lim,
        y_surface_max=float((pos[:, 1] + r).max()),
        y_surface_min=float((pos[:, 1] - r).min()),
        z_center_min=float(pos[:, 2].min()),
        z_center_max=float(pos[:, 2].max()),
        zlo=zlo,
        zhi=zhi,
        n_out_x=int((np.abs(pos[:, 0]) > x_lock + 1e-12).sum()),
        n_out_disk=int((rho > rad_lim + 1e-12).sum()),
        n_out_z=int(((pos[:, 2] < zlo - 1e-12) | (pos[:, 2] > zhi + 1e-12)).sum()),
        pole_top_min_dist=float(d_pole_t.min()),
        pole_bot_min_dist=float(d_pole_b.min()),
        n_near_north_pole=int((d_pole_t < 4 * r).sum()),
        n_near_south_pole=int((d_pole_b < 4 * r).sum()),
        candidate_bond_pairs_near=int(near.sum()) if len(near) else 0,
        bond_note=(
            "DEM-DEM bonds are solver-initialized (MaterialParticle v + FullContact). "
            "candidate pairs here use d<=2r*1.005; identical PE across Bi => same init input, "
            "not a guarantee of dumped bond CSV without a run."
        ),
    )


def plot_packing(pos, r, xin, outdir: Path):
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.scatter(pos[:, 0] * 1e3, pos[:, 1] * 1e3, s=1, c="k", alpha=0.3)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "r-", lw=1)
    ax.axvline(xin * 1e3, color="b", ls="--", lw=0.8)
    ax.axvline(-xin * 1e3, color="b", ls="--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlabel("x mm")
    ax.set_ylabel("y mm")
    ax.set_title("DEM fulldisk strip (centers)")
    fig.tight_layout()
    fig.savefig(outdir / "pack_xy.png", dpi=160)
    plt.close(fig)

    for name, y0 in (("pole_top", Rd), ("pole_bot", -Rd)):
        fig, ax = plt.subplots(1, 1, figsize=(4, 4))
        m = np.abs(pos[:, 1] - y0) < 8 * r
        ax.scatter(pos[m, 0] * 1e3, pos[m, 1] * 1e3, s=8, c="k")
        ax.add_patch(
            plt.Circle((0, y0 * 1e3), Rd * 1e3, fill=False, color="r", lw=0.8)
        )
        ax.set_xlim(-12, 12)
        ax.set_ylim((y0 - 0.006) * 1e3, (y0 + 0.006) * 1e3)
        ax.set_aspect("equal")
        ax.set_title(name)
        fig.tight_layout()
        fig.savefig(outdir / f"pack_{name}.png", dpi=160)
        plt.close(fig)

    # 3D-ish z mid slice
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    m = np.abs(pos[:, 2] - 0.5 * t) < 2 * r
    ax.scatter(pos[m, 0] * 1e3, pos[m, 1] * 1e3, s=4, c="k", alpha=0.5)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "r-", lw=1)
    ax.set_aspect("equal")
    ax.set_title("mid-z slice")
    fig.tight_layout()
    fig.savefig(outdir / "pack_midz.png", dpi=160)
    plt.close(fig)


def ensure_geos():
    subprocess.check_call([sys.executable, str(GEO_SCRIPT)], cwd=str(ROOT))


def gmsh_mesh(geo: Path, msh: Path):
    msh.parent.mkdir(parents=True, exist_ok=True)
    print("GMSH", geo.name, flush=True)
    # Windows: gmsh is a .bat shim; use Python API for reliability
    import gmsh as gmsh_api

    gmsh_api.initialize()
    try:
        gmsh_api.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh_api.open(str(geo))
        gmsh_api.model.mesh.generate(3)
        gmsh_api.write(str(msh))
    finally:
        gmsh_api.finalize()


def parse_msh2(path: Path):
    from collections import defaultdict

    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes = {}
    phys_names = {}
    elems_by_phys = defaultdict(list)
    i, n = 0, len(text)
    while i < n:
        line = text[i].strip()
        if line == "$PhysicalNames":
            i += 1
            count = int(text[i].strip())
            i += 1
            for _ in range(count):
                parts = text[i].strip().split()
                dim, tag = int(parts[0]), int(parts[1])
                name = parts[2].strip('"')
                if dim == 3:
                    phys_names[tag] = name
                i += 1
            continue
        if line == "$Nodes":
            i += 1
            nn = int(text[i].strip())
            i += 1
            for _ in range(nn):
                parts = text[i].split()
                nodes[int(parts[0])] = (
                    float(parts[1]),
                    float(parts[2]),
                    float(parts[3]),
                )
                i += 1
            continue
        if line == "$Elements":
            i += 1
            ne = int(text[i].strip())
            i += 1
            for _ in range(ne):
                parts = text[i].split()
                etype = int(parts[1])
                ntags = int(parts[2])
                tags = [int(parts[3 + k]) for k in range(ntags)]
                conn = [int(x) for x in parts[3 + ntags :]]
                if etype == 4 and ntags >= 1 and len(conn) == 4:
                    elems_by_phys[tags[0]].append(tuple(conn))
                i += 1
            continue
        i += 1
    return nodes, phys_names, elems_by_phys


def write_id_rows(f, ids, width=10):
    ids = list(ids)
    for k in range(0, len(ids), width):
        chunk = ids[k : k + width]
        f.write(", ".join(str(x) for x in chunk))
        f.write(",\n")


def write_mesh_skip_dem(f, nodes, phys_names, elems_by_phys):
    """Write continuum mesh; SKIP dem_strip (particles occupy that region)."""
    skip = {"dem_strip"}
    # map tag->name
    phys_map = dict(phys_names)
    ordered = sorted(phys_map.keys())
    ordered = [
        t
        for t in ordered
        if elems_by_phys.get(t) and phys_map.get(t) not in skip
    ]
    f.write("// Auto-generated mesh from Gmsh msh2 (tet4); dem_strip continuum OMITTED\n")
    f.write("*NODE\n")
    for nid in sorted(nodes.keys()):
        x, y, z = nodes[nid]
        f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")
    eid = 1
    elsets, nsets = {}, {}
    for tag in ordered:
        name = phys_map[tag]
        f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
        ids, nids = [], set()
        for conn in elems_by_phys[tag]:
            f.write(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}\n")
            ids.append(eid)
            nids.update(conn)
            eid += 1
        elsets[name] = ids
        nsets[name] = nids
    for name, ids in elsets.items():
        f.write(f"*ELSET,ELSET={name}\n")
        write_id_rows(f, ids)
    for name, nids in nsets.items():
        f.write(f"*NSET,NSET={name}\n")
        write_id_rows(f, sorted(nids))
    return elsets, nsets


def extract_keyword_tail(mother_text: str) -> str:
    """From *GravitAcc through end, plus Material cards before PE."""
    # materials continuum + MaterialParticle (without PE body)
    m0 = mother_text.index("*Material=fem_left")
    pe = mother_text.index("*ParticleElement")
    mats = mother_text[m0:pe]
    # drop trailing blank before PE; ensure MaterialParticle present
    g = mother_text.index("*GravitAcc")
    tail = mother_text[g:]
    return mats, tail


def cushion_material_card() -> str:
    # Provisional cushion: soft continuum; flagged in header. Allowed as B2-required entity.
    # E=0.4e9, nu=0.35, rho=1200 (Yuan&Shen order; NOT copied as calibration claim)
    return (
        "*Material=cushion_top\n"
        "11,1200,0.4e+09,0.35,0.3e+09,0.3e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,"
        "-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n"
        "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,"
        "-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        "1,1.4814815e+08,1.4814815e+08,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
        "*Material=cushion_bot\n"
        "11,1200,0.4e+09,0.35,0.3e+09,0.3e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,"
        "-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,\n"
        "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,"
        "-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        "1,1.4814815e+08,1.4814815e+08,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n"
    )


def assemble_inp(
    case_id: str,
    geo: Path,
    msh: Path,
    pe_block: str,
    mother_text: str,
    has_cushion: bool,
    header_notes: list[str],
    out_inp: Path,
):
    nodes, phys_names, elems = parse_msh2(msh)
    mats, tail = extract_keyword_tail(mother_text)
    out_inp.parent.mkdir(parents=True, exist_ok=True)
    with out_inp.open("w", encoding="utf-8", newline="\n") as f:
        for h in header_notes:
            f.write("// " + h + "\n")
        f.write(f"// geo: {geo.as_posix()}\n")
        f.write(f"// msh: {msh.as_posix()}\n")
        f.write(f"// DEM kernel: {CORE.as_posix()}\n")
        elsets, nsets = write_mesh_skip_dem(f, nodes, phys_names, elems)
        f.write("\n")
        f.write(mats)
        if has_cushion:
            f.write(cushion_material_card())
        f.write(pe_block if pe_block.startswith("*ParticleElement") else "*ParticleElement\n" + pe_block)
        if not pe_block.endswith("\n"):
            f.write("\n")
        f.write(tail)
    return elsets, nsets


def gap_checks(case_id, nodes, nsets, pos, r, kind, has_cushion):
    """Geometric gap between DEM particle surfaces and loading faces."""
    plate_ids = list(nsets.get("plate_top", []))
    if not plate_ids:
        return dict(error="no plate_top nset")
    P = np.array([nodes[i] for i in plate_ids])
    rho = np.hypot(pos[:, 0], pos[:, 1])
    y_surf = float((pos[:, 1] + r).max())
    radial_clearance = float((Rd - (rho + r)).min())  # >=0 => inside disk

    if has_cushion:
        cids = list(nsets.get("cushion_top", []))
        if cids:
            C = np.array([nodes[i] for i in cids])
            y_c = float(C[:, 1].min())
            gap = y_c - y_surf
        else:
            gap = None
            y_c = None
        y_plate = float(P[:, 1].min())
        return dict(
            case=case_id,
            kind=kind,
            particle_y_surf_max=y_surf,
            cushion_y_min=y_c,
            plate_y_min=y_plate,
            gap_particle_to_cushion=gap,
            radial_clearance_min=radial_clearance,
            penetrate_cushion=(gap is not None and gap < -1e-7),
            penetrate_plate=(y_plate < y_surf - 1e-7),
            penetrate_disk=(radial_clearance < -1e-7),
        )

    if kind == "curved":
        # concentric jaw Rj=Rd: compare particle surface radius to Rd (and local jaw y at same x)
        top = pos[pos[:, 1] > 0]
        gaps = []
        for x, y, _z in top:
            if abs(x) > Rd:
                continue
            y_jaw = math.sqrt(max(Rd * Rd - x * x, 0.0))
            gaps.append(y_jaw - (y + r))
        gaps = np.array(gaps) if len(gaps) else np.array([0.0])
        return dict(
            case=case_id,
            kind=kind,
            particle_y_surf_max=y_surf,
            plate_contact_y_at_pole=Rd,
            plate_contact_x_span=(float(P[:, 0].min()), float(P[:, 0].max())),
            gap_particle_to_jaw_min=float(gaps.min()),
            gap_particle_to_jaw_mean=float(gaps.mean()),
            radial_clearance_min=radial_clearance,
            penetrate=(float(gaps.min()) < -1e-7) or (radial_clearance < -1e-7),
        )

    # flat: contact face is constant y≈Rd (min y of top plate nodes near contact)
    y_ref = P[:, 1].min()
    contact = P[np.abs(P[:, 1] - y_ref) < 5e-4]
    if len(contact) < 3:
        contact = P[P[:, 1] <= np.percentile(P[:, 1], 25)]
    gap = float(contact[:, 1].min() - y_surf)
    return dict(
        case=case_id,
        kind=kind,
        particle_y_surf_max=y_surf,
        plate_contact_y_min=float(contact[:, 1].min()),
        plate_contact_x_span=(float(contact[:, 0].min()), float(contact[:, 0].max())),
        gap_particle_to_plate=gap,
        radial_clearance_min=radial_clearance,
        penetrate=(gap < -1e-7),
    )


def pe_md5(block: str) -> str:
    # only data lines
    lines = [
        l
        for l in block.splitlines()
        if l and not l.startswith("//") and not l.startswith("*")
    ]
    return hashlib.md5("\n".join(lines).encode()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    xin, r, mother_text = read_mother_xin_r()
    print("xin", xin, "r", r, flush=True)

    # Step1-2 pack
    pos, qc, meta = pack_kernel(xin, r)
    pe_path = CORE / "ParticleElement_block.txt"
    pe_block = pe_path.read_text(encoding="utf-8")
    # strip header comments for insertion after materials — keep *ParticleElement
    pe_lines = pe_block.splitlines()
    pe_body = "\n".join(
        l for l in pe_lines if l.startswith("*ParticleElement") or (l and not l.startswith("//"))
    ) + "\n"
    md5 = pe_md5(pe_body)
    (CORE / "ParticleElement.md5").write_text(md5 + "\n", encoding="utf-8")

    # hard stop conditions on packing
    stop_flags = []
    if qc["n_out_x"] or qc["n_out_disk"] or qc["n_out_z"]:
        stop_flags.append("particles outside DEM center domain")
    if qc["max_overlap_rel_2r"] > 0.01:
        stop_flags.append(f"max overlap {qc['max_overlap_rel_2r']:.4g} > 1% of 2r")
    if qc["n_near_north_pole"] < 5 or qc["n_near_south_pole"] < 5:
        stop_flags.append("insufficient pole coverage")

    ensure_geos()

    cases = [
        dict(
            id="B0",
            dir=OUT / "B0_baseline_reference",
            geo=OUT / "B0_baseline_reference" / "B0_fulldisk_flat_pw12.geo",
            kind="flat",
            cushion=False,
            notes=[
                "B0 fulldisk flat pw=12mm contact y=±Rd",
                f"shared DEM kernel md5={md5}",
            ],
        ),
        dict(
            id="B1",
            dir=OUT / "B1_flat_DEM_only",
            geo=OUT / "B1_flat_DEM_only" / "B1_fulldisk_flat_pw975.geo",
            kind="flat",
            cushion=False,
            notes=[
                "B1 fulldisk flat pw=xin=9.75mm",
                f"shared DEM kernel md5={md5}",
            ],
        ),
        dict(
            id="B2",
            dir=OUT / "B2_flat_cushion",
            geo=OUT / "B2_flat_cushion" / "B2_fulldisk_flat_cushion.geo",
            kind="cushion",
            cushion=True,
            notes=[
                "B2 fulldisk flat+cushion hc=0.5mm provisional material E=0.4GPa",
                f"shared DEM kernel md5={md5}",
                "FullContact may create particle–cushion FEM bonds (intended load path); not particle–plate if cushion intervenes",
            ],
        ),
        dict(
            id="B3",
            dir=OUT / "B3_curved_jaw",
            geo=OUT / "B3_curved_jaw" / "B3_fulldisk_curved_jaw_pw12.geo",
            kind="curved",
            cushion=False,
            notes=[
                "B3 fulldisk curved jaw Rj=Rd center=origin concave to specimen",
                f"shared DEM kernel md5={md5}",
            ],
        ),
    ]

    results = []
    pe_md5s = []
    for c in cases:
        if stop_flags:
            results.append(dict(id=c["id"], skipped=True, reason=stop_flags))
            continue
        msh = c["dir"] / f"{c['id']}_fulldisk.msh"
        gmsh_mesh(c["geo"], msh)
        inp = c["dir"] / f"{c['id']}_fulldisk_matrix.inp"
        elsets, nsets = assemble_inp(
            c["id"],
            c["geo"],
            msh,
            pe_body,
            mother_text,
            c["cushion"],
            c["notes"],
            inp,
        )
        # verify PE md5 in written file
        written = inp.read_text(encoding="utf-8", errors="ignore")
        wmd5 = pe_md5(
            written[
                written.index("*ParticleElement") : written.index("*GravitAcc")
            ]
        )
        pe_md5s.append(wmd5)
        nodes_map = {}
        # reparse nodes from msh for gap check
        nodes, phys_names, elems = parse_msh2(msh)
        # build nsets from assemble return
        gap = gap_checks(c["id"], nodes, nsets, pos, r, c["kind"], c["cushion"])
        # penetration stop for this case
        pen = bool(gap.get("penetrate") or gap.get("penetrate_cushion") or gap.get("penetrate_plate"))
        if pen:
            print("STOP penetration", c["id"], gap, flush=True)
            # remove inp to avoid bad deliverable
            inp.unlink(missing_ok=True)
            results.append(
                dict(id=c["id"], stopped=True, reason="initial_penetration", gap=gap)
            )
            continue
        results.append(
            dict(
                id=c["id"],
                inp=str(inp),
                msh=str(msh),
                geo=str(c["geo"]),
                elsets={k: len(v) for k, v in elsets.items()},
                pe_md5=wmd5,
                gap=gap,
                cushion_extra_fem_bond_risk=c["cushion"],
            )
        )

    # bond consistency across written
    bond_report = dict(
        pe_md5_unique=sorted(set(pe_md5s)),
        pe_identical_across_Bi=(len(set(pe_md5s)) <= 1 and len(pe_md5s) == sum(1 for r in results if r.get("inp"))),
        dem_dem_candidate_pairs=qc.get("candidate_bond_pairs_near"),
        dem_dem_note=qc.get("bond_note"),
        fem_dem_note=(
            "FEM–DEM interface bonds: particles near |x|~xin against fem_left/right faces; "
            "same PE + same FEM partition => same candidate set for all Bi."
        ),
        b2_cushion_note=(
            "With FullContact=1, particles contacting cushion_top/bot continuum will form "
            "particle–FEM bonds to cushion (extra vs B0 plate path). This is expected for cushion scheme; "
            "plate may lose direct particle bonds if cushion fills the gap. "
            "No solver dump available this round to list endpoints."
        ),
    )

    summary = dict(
        mother=str(MOTHER),
        xin_from_mother=xin,
        r_from_mother=r,
        packing=qc,
        domain=meta,
        stop_flags=stop_flags,
        cases=results,
        bond=bond_report,
        pe_md5=md5,
    )
    (OUT / "fulldisk_pipeline_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    write_report(summary, pos, r, xin)
    print("DONE", OUT / "REPORT_fulldisk_pipeline.md", flush=True)


def write_report(summary, pos, r, xin):
    md = []
    md.append("# 完整圆试样 — DEM 核 / 网格 / INP 流水线报告（未求解）")
    md.append("")
    md.append("## 1. 完整圆试样与 DEM/FEM 分区")
    md.append("")
    md.append(f"- Rd={Rd} m，t={t} m；xin（母版）={summary['xin_from_mother']} m")
    md.append("- DEM：Disk∩|x|≤xin；FEM：左右扇区；连续体 inp **省略 dem_strip 实体**（与母版一致，颗粒占据该区）")
    md.append(f"- 分区示意：`{CORE / 'pack_xy.png'}`")
    md.append("")
    md.append("## 2. 三维颗粒填充")
    md.append("")
    md.append(f"- 中面切片：`{CORE / 'pack_midz.png'}`")
    md.append(f"- 北极局部：`{CORE / 'pack_pole_top.png'}`")
    md.append(f"- 南极局部：`{CORE / 'pack_pole_bot.png'}`")
    md.append("")
    q = summary["packing"]
    md.append("## 3. 堆积指标")
    md.append("")
    md.append(f"- N={q['N']}，r={q['r']} m（沿用母版）")
    md.append(f"- phi_domain={q['phi_domain']:.6f}（目标 {PHI_TARGET}，圆条带球心域体积口径）")
    md.append(f"- 孔隙率={q['porosity']:.6f}")
    md.append(
        f"- 配位数 mean all/interior/boundary="
        f"{q['coord_mean_all']:.4f}/{q['coord_mean_interior']}/{q['coord_mean_boundary']}"
    )
    md.append(f"- rattler 比例={q['rattler_frac']:.4f}")
    md.append(
        f"- 最大重叠={q['max_overlap']:.4g} m（相对 2r：{q['max_overlap_rel_2r']:.4g}）"
    )
    md.append(f"- 最近邻 min/2r={q['nn_min_over_2r']}")
    md.append(
        f"- 越界计数 out_x/disk/z={q['n_out_x']}/{q['n_out_disk']}/{q['n_out_z']}"
    )
    md.append(
        f"- 极点邻近颗粒数 N/S={q['n_near_north_pole']}/{q['n_near_south_pole']}"
    )
    md.append("")
    md.append("## 4. DEM–DEM bond endpoint 一致性")
    md.append("")
    b = summary["bond"]
    md.append(f"- 共用 PE md5：`{summary['pe_md5']}`；各 Bi 是否一致：{b['pe_identical_across_Bi']}")
    md.append(f"- 候选接触对（d≤2r×1.005）：{b['dem_dem_candidate_pairs']}")
    md.append(f"- {b['dem_dem_note']}")
    md.append(f"- {b['fem_dem_note']}")
    md.append(f"- B2：{b['b2_cushion_note']}")
    md.append("- **未启动求解**：无 VTK/CSV bond 端点清单；不能仅凭坐标断言求解器落盘 bond 字节级相同。")
    md.append("")
    md.append("## 5. B0–B3 间隙 / 穿透 / 网格")
    md.append("")
    if summary["stop_flags"]:
        md.append(f"- 全局停止标记：{summary['stop_flags']}")
    for c in summary["cases"]:
        md.append(f"### {c['id']}")
        if c.get("skipped") or c.get("stopped"):
            md.append(f"- 未交付 inp：{c.get('reason')}")
            if c.get("gap"):
                md.append(f"- gap详情：`{c['gap']}`")
            continue
        md.append(f"- inp：`{c['inp']}`")
        md.append(f"- elsets：{c['elsets']}")
        md.append(f"- gap：`{c['gap']}`")
        md.append(f"- PE md5：{c['pe_md5']}")
    md.append("")
    md.append("## 6. 相对 B0 的差异清单")
    md.append("")
    md.append("| 算例 | 相对 B0 唯一几何/实体差异 |")
    md.append("|---|---|")
    md.append("| B0 | 基准：平压板 pw=12 mm |")
    md.append("| B1 | 平压板 pw=9.75 mm |")
    md.append("| B2 | 插入 cushion_top/bot + 对应 Material；板外移 hc |")
    md.append("| B3 | 压板改为同心凹面 Rj=Rd |")
    md.append("")
    md.append("共用：完整圆试样、xin 分区、DEM 核、材料（除 B2 cushion）、加载/步长/阻尼/FullContact 控制。")
    md.append("")
    md.append("## 7. 未做")
    md.append("")
    md.append("- 未启动计算")
    md.append("- 未覆盖正式旧算例目录")
    md.append("")
    (OUT / "REPORT_fulldisk_pipeline.md").write_text("\n".join(md), encoding="utf-8")


if __name__ == "__main__":
    main()
