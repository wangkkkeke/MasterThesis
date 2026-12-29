# -*- coding: utf-8 -*-
"""Build B-line D50xT25 true symbiotic INP (static pack only; no failure run)."""
from __future__ import annotations

import importlib.util
import json
import math
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = Path(__file__).resolve().parent
GEO = OUT / "B_D50T25_symbiotic.geo"
MSH = OUT / "B_D50T25_symbiotic.msh"
MSH2_TOOL = ROOT / "tools" / "msh2_to_femdem_inp.py"
HCP_TOOL = ROOT / "tools" / "build_HCP_symbiotic_stage1.py"
SKEL_REF = (
    ROOT
    / "scans"
    / "Brazil_boundary_matrix"
    / "B1_flat_DEM_only"
    / "B1_fulldisk_matrix.inp"
)

# Geometry targets
Rd = 0.025
t = 0.025
xin = 0.00975
r = 0.0004964202676
TOL_PAIR = 1.005
IFACE_WINDOW = 2.0 * r
pw_plate = 0.015
plate_h = 0.003
vy_top = -0.01

# Materials: d50 common + v=2.2 coupling-only
rho = 2300.0
v_face = 2.2
dx = 0.0015242185
kn = 9.6e6
kt = 3.84e6
mu = 0.5773502692
zeta = 0.3
sig_t = 2.55e6
cfl = 0.2
tau_s = 7.65e6  # 3*sig_t

# Stage1 freeze orientation as initial candidate
C_HAT = np.array([0.0, 1.0, 0.0])
TWIST = np.deg2rad(25.0)  # Stage1-F freeze theta=25
FRAC = (0.417, 1.0 / 3.0, 0.0)  # near Stage1-D/E working point; revalidated below


def center_ok(P: np.ndarray) -> np.ndarray:
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    return (
        (x * x + y * y <= (Rd - r) ** 2)
        & (np.abs(x) <= xin - r)
        & (z >= r)
        & (z <= t - r)
    )


def load_hcp_module():
    spec = importlib.util.spec_from_file_location("hcp_stage1", HCP_TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def gen_hcp_in_envelope(hcp, c_hat, twist, frac_shift):
    """Reuse lattice machinery but clip with local Rd/t/xin/r."""
    a1, a2, a3, basis2, meta = hcp.lattice_vectors(r, c_hat, twist)
    A = np.column_stack([a1, a2, a3])
    Ainv = np.linalg.inv(A)
    margin = 2.0 * r
    corners = []
    for x in (-(xin - r) - margin, (xin - r) + margin):
        for y in (-(Rd - r) - margin, (Rd - r) + margin):
            for z in (r - margin, (t - r) + margin):
                corners.append([x, y, z])
    frac = np.asarray(corners) @ Ainv.T
    lo = np.floor(frac.min(axis=0)).astype(int) - 1
    hi = np.ceil(frac.max(axis=0)).astype(int) + 1
    ii, jj, kk = np.meshgrid(
        np.arange(lo[0], hi[0] + 1),
        np.arange(lo[1], hi[1] + 1),
        np.arange(lo[2], hi[2] + 1),
        indexing="ij",
    )
    ijk = np.column_stack([ii.ravel(), jj.ravel(), kk.ravel()]).astype(float)
    shift = A @ np.asarray(frac_shift, float)
    base = ijk @ A.T + shift
    P = np.vstack([base, base + basis2])
    P = P[center_ok(P)]
    P = np.unique(np.round(P, 12), axis=0)
    meta = dict(meta)
    meta.update(
        c_hat=np.asarray(c_hat, float).tolist(),
        twist_deg=float(np.degrees(twist)),
        frac_shift=np.asarray(frac_shift, float).tolist(),
        n=int(len(P)),
        Rd=Rd,
        t=t,
        xin=xin,
        r=r,
    )
    return P, meta


def analyze(P: np.ndarray):
    n = len(P)
    tree = cKDTree(P)
    raw = tree.query_pairs(2.0 * r * TOL_PAIR, output_type="ndarray")
    if len(raw) == 0:
        edges = np.zeros((0, 2), int)
        d = np.zeros(0)
    else:
        edges = raw
        d = np.linalg.norm(P[edges[:, 0]] - P[edges[:, 1]], axis=1)
    cn = np.zeros(n, dtype=int)
    if len(edges):
        np.add.at(cn, edges[:, 0], 1)
        np.add.at(cn, edges[:, 1], 1)
    near = (np.sqrt(P[:, 0] ** 2 + P[:, 1] ** 2) >= (Rd - 2 * r)) | (
        np.abs(P[:, 0]) >= (xin - 2 * r)
    ) | (P[:, 2] <= 2 * r) | (P[:, 2] >= (t - 2 * r))
    interior = ~near
    # surface-to-plane gaps at x=+/-xin (DEM strip interiors have g>=0)
    gL = (P[:, 0] + xin) - r
    gR = (xin - P[:, 0]) - r
    nL = int(np.sum(gL <= IFACE_WINDOW))
    nR = int(np.sum(gR <= IFACE_WINDOW))
    gap_min_L = float(gL.min()) if n else float("nan")
    gap_min_R = float(gR.min()) if n else float("nan")
    radial_clear = Rd - np.sqrt(P[:, 0] ** 2 + P[:, 1] ** 2)
    n_top = int(np.sum((radial_clear <= IFACE_WINDOW) & (P[:, 1] > 0)))
    n_bot = int(np.sum((radial_clear <= IFACE_WINDOW) & (P[:, 1] < 0)))
    nn_min = float(d.min()) if len(d) else float("nan")
    n_overlap = int(np.sum(d < 2.0 * r * 0.999)) if len(d) else 0
    # connectivity
    parent = np.arange(n)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for a, b in edges:
        union(int(a), int(b))
    roots = [find(i) for i in range(n)]
    from collections import Counter

    cnt = Counter(roots)
    largest = max(cnt.values()) if cnt else 0
    return {
        "N": n,
        "cn_mean": float(cn.mean()) if n else 0.0,
        "cn_int": float(cn[interior].mean()) if interior.any() else None,
        "cn_bnd": float(cn[near].mean()) if near.any() else None,
        "frac_cn12_int": float(np.mean(cn[interior] == 12)) if interior.any() else None,
        "n_interior": int(interior.sum()),
        "n_boundary": int(near.sum()),
        "nn_min": nn_min,
        "n_overlap": n_overlap,
        "largest_frac": largest / max(n, 1),
        "n_components": len(cnt),
        "n_iface_L": nL,
        "n_iface_R": nR,
        "gap_min_L": gap_min_L,
        "gap_min_R": gap_min_R,
        "n_top": n_top,
        "n_bot": n_bot,
        "cn": cn,
        "y_surf_max": float((P[:, 1] + r).max()) if n else float("nan"),
        "y_surf_min": float((P[:, 1] - r).min()) if n else float("nan"),
    }


def score_iface(st):
    # prefer bilateral near-equal gaps and nonzero near-plane counts
    gL, gR = st["gap_min_L"], st["gap_min_R"]
    if not (math.isfinite(gL) and math.isfinite(gR)):
        return 1e9
    # penalize large gaps and asymmetry; reward both sides in capture-ish band
    pen = abs(gL - gR) * 1000.0 + max(gL, 0) * 500.0 + max(gR, 0) * 500.0
    if st["n_iface_L"] == 0 or st["n_iface_R"] == 0:
        pen += 50.0
    if st["n_overlap"] > 0:
        pen += 100.0 * st["n_overlap"]
    if st["largest_frac"] < 0.999:
        pen += 20.0
    return pen


def scan_orientations(hcp):
    """Limited revalidation around freeze candidates."""
    twists = [np.deg2rad(x) for x in (0, 10, 15, 20, 25, 30)]
    fracs = [
        (0.417, 1.0 / 3.0, 0.0),
        (2.0 / 3.0, 1.0 / 3.0, 0.0),
        (0.5, 0.5, 0.0),
        (0.462, 1.0 / 3.0, 0.0),
        (0.370, 1.0 / 3.0, 0.0),
        (0.417, 0.25, 0.0),
        (0.417, 0.40, 0.0),
    ]
    best = None
    rows = []
    for tw in twists:
        for fr in fracs:
            P, meta = gen_hcp_in_envelope(hcp, C_HAT, tw, fr)
            st = analyze(P)
            sc = score_iface(st)
            row = {
                "twist_deg": meta["twist_deg"],
                "frac_shift": list(fr),
                "N": st["N"],
                "score": sc,
                "gap_min_L_mm": st["gap_min_L"] * 1e3,
                "gap_min_R_mm": st["gap_min_R"] * 1e3,
                "n_iface_L": st["n_iface_L"],
                "n_iface_R": st["n_iface_R"],
                "n_overlap": st["n_overlap"],
                "largest_frac": st["largest_frac"],
            }
            rows.append(row)
            if best is None or sc < best[0]:
                best = (sc, P, meta, st)
            print(
                f"tw={meta['twist_deg']:.0f} fr={fr} N={st['N']} "
                f"gL={st['gap_min_L']*1e3:.3f} gR={st['gap_min_R']*1e3:.3f} sc={sc:.3f}",
                flush=True,
            )
    return best, rows


def run_gmsh():
    import gmsh

    print("RUN gmsh API", GEO.name, "->", MSH.name, flush=True)
    gmsh.initialize()
    try:
        gmsh.open(str(GEO))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(MSH))
    finally:
        gmsh.finalize()
    assert MSH.exists() and MSH.stat().st_size > 0


def parse_msh2(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes = {}
    phys_names = {}
    elems_by_phys = defaultdict(list)
    i = 0
    n = len(text)
    while i < n:
        line = text[i].strip()
        if line == "$PhysicalNames":
            i += 1
            count = int(text[i].strip())
            i += 1
            for _ in range(count):
                parts = text[i].strip().split()
                dim = int(parts[0])
                tag = int(parts[1])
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
                nodes[int(parts[0])] = (float(parts[1]), float(parts[2]), float(parts[3]))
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


def write_continuum_mesh(path: Path, nodes, phys_names, elems_by_phys):
    """Write continuum mesh omitting dem_strip (particles occupy that volume)."""
    # remap to contiguous node ids used
    keep_tags = []
    for tag, name in sorted(phys_names.items()):
        if name == "dem_strip":
            continue
        if elems_by_phys.get(tag):
            keep_tags.append(tag)

    used = set()
    for tag in keep_tags:
        for conn in elems_by_phys[tag]:
            used.update(conn)
    old_to_new = {oid: i for i, oid in enumerate(sorted(used), start=1)}

    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// B-line continuum mesh (dem_strip omitted; HCP particles fill DEM domain)\n")
        f.write(f"// geo={GEO.name} Rd={Rd} t={t} xin={xin} pw={pw_plate} plate_h={plate_h}\n")
        f.write("*NODE\n")
        for oid in sorted(used):
            x, y, z = nodes[oid]
            nid = old_to_new[oid]
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        eid = 1
        elsets = {}
        nsets = {}
        for tag in keep_tags:
            name = phys_names[tag]
            f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
            ids = []
            nids = set()
            for conn in elems_by_phys[tag]:
                c = [old_to_new[c0] for c0 in conn]
                f.write(f"{eid}, {c[0]}, {c[1]}, {c[2]}, {c[3]}\n")
                ids.append(eid)
                nids.update(c)
                eid += 1
            elsets[name] = ids
            nsets[name] = nids

        for name, ids in elsets.items():
            f.write(f"*ELSET,ELSET={name}\n")
            write_id_rows(f, ids)
        for name, nids in nsets.items():
            f.write(f"*NSET,NSET={name}\n")
            write_id_rows(f, sorted(nids))

    return {k: len(v) for k, v in elsets.items()}, nsets


def extract_plate_material_block(skel_text: str) -> str:
    """Take plate_top/bot material cards from B1 skeleton (same steel as d50 plates)."""
    lines = skel_text.splitlines()
    # Prefer d50 plate cards: identical structure; use B1 fem + plate then overwrite MP
    start = next(i for i, ln in enumerate(lines) if ln.startswith("*Material=fem_left"))
    # keep through plate_bot material (3 lines each of 4 materials) until MaterialParticle
    end = next(i for i, ln in enumerate(lines) if ln.startswith("*MaterialParticle"))
    return "\n".join(lines[start:end])


def suggested_dt(st):
    """Conservative DEM contact dt estimate; do not force-copy d50 or old HCP."""
    # t_c ~ sqrt(m/kn); m = 4/3 pi r^3 rho
    m = (4.0 / 3.0) * math.pi * r**3 * rho
    tc = math.sqrt(m / kn)
    dt = 0.1 * tc  # safety
    # also compare wave: r/sqrt(E/rho) with E~kn/(pi r) rough
    dt = min(dt, 1.2e-8)  # not larger than proven HCP symbiotic dt without check
    # not smaller than unnecessary: floor at 1e-9
    dt = max(dt, 1e-9)
    return dt, tc, m


def assemble_inp(mesh_path: Path, pe_lines: list[str], dt: float, elset_counts: dict):
    skel = SKEL_REF.read_text(encoding="utf-8", errors="replace")
    mat_block = extract_plate_material_block(skel)
    # Replace fem materials stay; ensure present
    mp = (
        f"3,{rho:g},{v_face},-3,{dx:g},{kn:.6g},-6,{kt:.6g},{mu:.10g},-9,{zeta:g},"
        f"{sig_t:.6g},{cfl:g},{tau_s:.6g},0.25,0.7,0,-17,-18,-19,-20,-21,-22,-23,-24,"
        f"-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
    )
    mesh_txt = mesh_path.read_text(encoding="utf-8")
    # control keywords adapted from B1 but vy and dt and step for static/init
    controls = f"""*GravitAcc
0,0,0,
*AdaptConvertCriterion
0
*DamageCriticalValue
0.99
*FixBoundary=plate_bot
1,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_bot
2,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_bot
3,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_top
1,0,-1,-2,-3,-4,-5,
*FixBoundary=plate_top
2,{vy_top},-1,-2,-3,-4,-5,
*FixBoundary=plate_top
3,0,-1,-2,-3,-4,-5,
*IFlagTestBD
1,0,0,{Rd},{Rd},-1,-2,-3,-4,-5,
*UpdateBasicTestMointorFrequency
2000
*MonitorNode=plate_top
1,-1,-2,-3,-4,-5,-6,-7,
*MonitorNode=plate_bot
1,-1,-2,-3,-4,-5,-6,-7,
*UpdateMonitorDataFrequency
20000
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
1
*ContactDetectionAlgorithm
24
*MaxContactNumber1Elem
0,300,-2,-3,-4,-5,-6,
*DampStrainRate
0,0,-2,-3,-4,-5,-6,
*DampNode
2,0,0.35,
*OutRestoreFileFrequency
100000000
*OutResultFileFrequency
100000
*OutContinuumStresFileFrequency
100000000
*UpdateConsoleResultFrequency
1000
*TimeStepSize
0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{dt:.6e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,6.47e-08,-17,
*setAccuracy
1e-15
*Begin
*step 1
*End
"""
    # CalulationType 1 = CPU init-friendly for face-bond static check; not a failure run
    header = [
        "// B-line D50xT25 HCP true symbiotic Brazil — STATIC / INIT verification INP",
        "// NOT a failure/production run (*step 1). Do not treat as calibrated strength case.",
        f"// Specimen Rd={Rd} t={t}; xin={xin}; plates pw={pw_plate} plate_h={plate_h} vy={vy_top}",
        "// Continuum: fem_left/fem_right/plate_*; dem_strip omitted (HCP particles).",
        f"// MaterialParticle: d50-aligned kn/kt/mu/zeta/rho/sig_t/tau; coupling-only v={v_face}",
        "// AdaptConvertPressureLimit: not written (FemDem-only keyword; not relied upon).",
        f"// elsets={elset_counts}",
    ]
    out = OUT / "B_HCP_D50T25_symbiotic_static.inp"
    with out.open("w", encoding="utf-8", newline="\n") as f:
        for ln in header:
            f.write(ln + "\n")
        f.write(mesh_txt)
        if not mesh_txt.endswith("\n"):
            f.write("\n")
        f.write(mat_block)
        if not mat_block.endswith("\n"):
            f.write("\n")
        f.write("*MaterialParticle\n")
        f.write(mp + "\n")
        f.write("*ParticleElement\n")
        for ln in pe_lines:
            f.write(ln + "\n")
        f.write(controls)
    return out, mp


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    run_gmsh()
    nodes, phys_names, elems = parse_msh2(MSH)
    print("phys", phys_names)
    print({phys_names[t]: len(elems[t]) for t in elems})
    mesh_path = OUT / "B_D50T25_continuum_mesh.inp"
    elset_counts, nsets = write_continuum_mesh(mesh_path, nodes, phys_names, elems)
    print("continuum elsets", elset_counts)
    assert "fem_left" in elset_counts and "fem_right" in elset_counts
    assert "plate_top" in elset_counts and "plate_bot" in elset_counts
    assert "dem_strip" not in elset_counts

    # plate bbox from nsets (new ids in mesh file — reparse mesh nodes)
    mesh_nodes = {}
    lines = mesh_path.read_text(encoding="utf-8").splitlines()
    mode = None
    for ln in lines:
        if ln.startswith("*NODE"):
            mode = "node"
            continue
        if ln.startswith("*"):
            mode = None
            continue
        if mode == "node":
            p = ln.split(",")
            mesh_nodes[int(p[0])] = tuple(float(x) for x in p[1:4])

    def nset_bbox(name):
        # parse from mesh file
        ids = []
        capturing = False
        for ln in lines:
            if ln.startswith(f"*NSET,NSET={name}"):
                capturing = True
                continue
            if capturing:
                if ln.startswith("*"):
                    break
                for tok in ln.replace(",", " ").split():
                    ids.append(int(tok))
        arr = np.array([mesh_nodes[i] for i in ids])
        return arr.min(0).tolist(), arr.max(0).tolist(), len(ids)

    plate_audit = {
        "plate_top": nset_bbox("plate_top"),
        "plate_bot": nset_bbox("plate_bot"),
    }

    hcp = load_hcp_module()
    hcp.self_check()
    best, rows = scan_orientations(hcp)
    sc, P, meta, st = best
    pe_path = OUT / "B_HCP_ParticleElement.txt"
    with pe_path.open("w", encoding="utf-8") as f:
        f.write("// *ParticleElement x,y,z,r,matid,vx,vy,vz,ifix,-9\n")
        for x, y, z in P:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{r:.12g},0,0,0,0,0,-9\n")
    pe_lines = [
        f"{x:.12g},{y:.12g},{z:.12g},{r:.12g},0,0,0,0,0,-9"
        for x, y, z in P
    ]

    dt, tc, mass = suggested_dt(st)
    inp, mp = assemble_inp(mesh_path, pe_lines, dt, elset_counts)

    # partition validity
    area_dem = 4.0 * (
        0.5
        * (
            xin * math.sqrt(Rd * Rd - xin * xin)
            + Rd * Rd * math.asin(xin / Rd)
        )
    )
    # wait analytic strip area = 2*int_{-xin}^{xin} 2*sqrt? actually V_dem uses F
    R = Rd
    a = xin

    def F(x):
        return 0.5 * (x * math.sqrt(R * R - x * x) + R * R * math.asin(x / R))

    area_dem = 4.0 * (F(a) - F(0.0))
    area_disk = math.pi * Rd * Rd
    frac_dem = area_dem / area_disk

    summary = {
        "geometry": {
            "Rd": Rd,
            "t": t,
            "xin": xin,
            "pw_plate": pw_plate,
            "plate_h": plate_h,
            "vy_top": vy_top,
            "area_dem_frac_of_disk": frac_dem,
            "iface_half_length_y": math.sqrt(Rd * Rd - xin * xin),
        },
        "plate_bbox_from_mesh": plate_audit,
        "elset_counts": elset_counts,
        "topology_not_d50_pure_dem": True,
        "has_fem_left_right": True,
        "hcp": {
            "selected_score": sc,
            "meta": meta,
            "stats": {k: v for k, v in st.items() if k != "cn"},
            "r": r,
        },
        "material_particle": mp,
        "dt": {"dt": dt, "tc_contact": tc, "particle_mass": mass},
        "scan_rows": rows,
        "files": {
            "geo": str(GEO),
            "msh": str(MSH),
            "mesh_inp": str(mesh_path),
            "pe": str(pe_path),
            "static_inp": str(inp),
        },
        "AdaptConvertPressureLimit": "not written; FemDem-only; not used as control",
    }
    (OUT / "B_build_summary.json").write_text(
        json.dumps(summary, indent=2, default=float), encoding="utf-8"
    )
    with (OUT / "B_orientation_scan.csv").open("w", encoding="utf-8") as f:
        f.write(
            "twist_deg,frac_shift,N,score,gap_min_L_mm,gap_min_R_mm,n_iface_L,n_iface_R,n_overlap,largest_frac\n"
        )
        for row in rows:
            f.write(
                f"{row['twist_deg']},{row['frac_shift']},{row['N']},{row['score']},"
                f"{row['gap_min_L_mm']},{row['gap_min_R_mm']},{row['n_iface_L']},{row['n_iface_R']},"
                f"{row['n_overlap']},{row['largest_frac']}\n"
            )
    print("WROTE", inp)
    print("selected", meta, "gL", st["gap_min_L"], "gR", st["gap_min_R"], "N", st["N"])
    print("dt", dt, "tc", tc)


if __name__ == "__main__":
    main()
