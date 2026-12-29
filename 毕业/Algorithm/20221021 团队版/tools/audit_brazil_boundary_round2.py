# -*- coding: utf-8 -*-
"""Round-2 read-only audit + B3 ±12mm projection candidate (no re-pack, no solve)."""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "Brazil_boundary_matrix"
CORE = OUT / "DEM_kernel_fulldisk"
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402

sys.path.insert(0, str(ROOT / "tools"))
import build_brazil_boundary_geos as geos  # noqa: E402
import build_brazil_fulldisk_pipeline as pipe  # noqa: E402

Rd = 0.0255
t = 0.026
PW0 = 0.012
TOL_PAIR = 1.005  # candidate contact: d <= 2r * TOL_PAIR


CASES = {
    "B0": OUT / "B0_baseline_reference" / "B0_fulldisk_matrix.inp",
    "B1": OUT / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp",
    "B2": OUT / "B2_flat_cushion" / "B2_fulldisk_matrix.inp",
    "B3": OUT / "B3_curved_jaw" / "B3_fulldisk_matrix.inp",
}


def md5_bytes(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def pe_data_md5(text: str) -> str:
    if "*ParticleElement" in text:
        a = text.index("*ParticleElement")
        rest = text[a:]
        b = rest.find("*GravitAcc")
        chunk = rest if b < 0 else rest[:b]
    else:
        chunk = text
    lines = [
        l
        for l in chunk.splitlines()
        if l and not l.startswith("//") and not l.startswith("*")
    ]
    return md5_bytes("\n".join(lines).encode())


def parse_nodes_elements(path: Path):
    text = path.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()
    nodes = {}
    elsets = defaultdict(list)  # name -> list of (eid, n1,n2,n3,n4)
    nsets = defaultdict(list)
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("*NODE"):
            i += 1
            while i < len(lines) and not lines[i].startswith("*"):
                parts = [p.strip() for p in lines[i].split(",") if p.strip() != ""]
                if len(parts) >= 4:
                    nodes[int(float(parts[0]))] = np.array(
                        [float(parts[1]), float(parts[2]), float(parts[3])], float
                    )
                i += 1
            continue
        if l.upper().startswith("*ELEMENT") and "ELSET=" in l.upper():
            name = None
            for tok in l.split(","):
                if "ELSET=" in tok.upper():
                    name = tok.split("=", 1)[1].strip()
            i += 1
            while i < len(lines) and not lines[i].startswith("*"):
                parts = [p.strip() for p in lines[i].split(",") if p.strip() != ""]
                if len(parts) >= 5:
                    eid = int(float(parts[0]))
                    conn = tuple(int(float(x)) for x in parts[1:5])
                    elsets[name].append((eid, conn))
                i += 1
            continue
        if l.upper().startswith("*NSET"):
            name = l.split("=", 1)[1].strip()
            i += 1
            ids = []
            while i < len(lines) and not lines[i].startswith("*"):
                for p in lines[i].replace(",", " ").split():
                    if p.strip():
                        ids.append(int(float(p)))
                i += 1
            nsets[name] = ids
            continue
        i += 1
    return text, nodes, elsets, nsets


def specimen_fem_hash(nodes, elsets):
    """Hash fem_left/fem_right connectivity + coordinates (sorted)."""
    blobs = []
    for name in ("fem_left", "fem_right"):
        elems = elsets.get(name, [])
        # canonicalize by sorted conn tuples (ignore eid)
        conns = sorted(tuple(sorted(c)) for _, c in elems)
        nids = sorted({n for _, c in elems for n in c})
        coord_lines = []
        for nid in nids:
            x, y, z = nodes[nid]
            coord_lines.append(f"{x:.12g},{y:.12g},{z:.12g}")
        blobs.append(name + "\n" + "\n".join(map(str, conns)) + "\n" + "\n".join(coord_lines))
    raw = "\n--\n".join(blobs).encode()
    return md5_bytes(raw), {name: len(elsets.get(name, [])) for name in ("fem_left", "fem_right")}


def tet_volume(nodes, conn):
    a, b, c, d = [nodes[i] for i in conn]
    return abs(np.dot(a - d, np.cross(b - d, c - d))) / 6.0


def task1_coordination(pos, r, xin):
    N = len(pos)
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1) if len(i) else np.zeros(0)
    near = d <= 2.0 * r * TOL_PAIR if len(d) else np.zeros(0, dtype=bool)
    touch = d <= 2.0 * r + 1e-12 if len(d) else np.zeros(0, dtype=bool)
    cn = np.zeros(N, int)
    if len(i) and near.any():
        np.add.at(cn, i[near], 1)
        np.add.at(cn, j[near], 1)
    n_pairs = int(near.sum()) if len(near) else 0
    # mean CN from pairs: 2*pairs/N
    mean_from_pairs = 2.0 * n_pairs / N if N else 0.0
    mean_from_array = float(cn.mean())
    ov = np.clip(2.0 * r - d, 0, None) if len(d) else np.zeros(0)
    ov = ov[ov > 0]
    max_ov = float(ov.max()) if len(ov) else 0.0

    # regions
    rho = np.hypot(pos[:, 0], pos[:, 1])
    rad_lim = Rd - r
    x_lock = xin - r
    margin = 3.0 * r
    on_bd = (
        (np.abs(pos[:, 0]) >= x_lock - margin)
        | (rho >= rad_lim - margin)
        | (pos[:, 2] <= r + margin)
        | (pos[:, 2] >= t - r - margin)
    )
    # loading ends: near poles |y| large
    load_end = np.abs(pos[:, 1]) >= (Rd - 6.0 * r)
    interior = (~on_bd) & (~load_end)

    def distro(mask, label):
        c = cn[mask]
        return dict(
            label=label,
            n=int(mask.sum()),
            candidate_cn_mean=float(c.mean()) if len(c) else None,
            candidate_cn_hist={str(int(k)): int(v) for k, v in zip(*np.unique(c, return_counts=True))}
            if len(c)
            else {},
            rattler_frac=float((c == 0).mean()) if len(c) else None,
        )

    # input tolerances from mother/B0
    # *setAccuracy 1e-15 ; continuum material gaps 1e-12
    set_acc = 1e-15
    mat_gap = 1e-12

    return dict(
        N=N,
        r=r,
        candidate_pair_tol=f"d <= 2r * {TOL_PAIR}",
        n_candidate_pairs=n_pairs,
        n_touch_pairs_exact_2r=int(touch.sum()) if len(touch) else 0,
        candidate_cn_mean_from_array=mean_from_array,
        candidate_cn_mean_from_2pairs_over_N=mean_from_pairs,
        means_match=abs(mean_from_array - mean_from_pairs) < 1e-9,
        max_overlap_m=max_ov,
        max_overlap_rel_2r=max_ov / (2 * r) if r else None,
        setAccuracy=set_acc,
        continuum_mat_eps_cols=mat_gap,
        overlap_vs_setAccuracy="overlap >> setAccuracy (geometric packing residual, not solver setAccuracy)",
        overlap_vs_1e12=max_ov > mat_gap,
        note_overlap=(
            f"max_overlap={max_ov:.3e} m exceeds *setAccuracy={set_acc} and continuum 1e-12 placeholders; "
            "no separate DEM overlap-tolerance keyword found in inp. "
            "Capture distance for FEM face-bond ~0.25–0.30 mm (empirical, see 巴西劈裂现状记录) >> overlap."
        ),
        regions=[
            distro(load_end, "loading_ends_|y|>=Rd-6r"),
            distro(interior, "interior_not_boundary_not_loadend"),
            distro(on_bd, "boundary_skin_3r"),
            distro(np.ones(N, bool), "all"),
        ],
    )


def bond_init_rules():
    return dict(
        source_docs=[
            str(ROOT / "FemDem_关键词输入格式.md"),
            str(ROOT / "巴西劈裂现状与v1002排查记录.md"),
        ],
        MaterialParticle_v=2.2,
        v_band="1.5 < v <= 2.5 => DEM–DEM bonded + particle–FEM face bond (bond_fem), normal=displacement spring",
        FullContact=1,
        ContactDetectionAlgorithm=24,
        DectionContactForce=1,
        inp_has_explicit_bond_table=False,
        dem_dem="solver initializes particle–particle bonds at startup from proximity; no *Bond list in inp",
        dem_fem=(
            "v=2.2 enables automatic FEM face parallel bonds on nearby continuum faces at init; "
            "empirical capture distance ~0.25–0.30 mm (not a keyword). "
            "After break, documented to degrade to penalty contact."
        ),
        fullcontact_note="*FullContact 1 enables full contact detection; used together with face-bond path",
    )


def task2_fem_consistency():
    out = {}
    hashes = {}
    for cid, path in CASES.items():
        text, nodes, elsets, nsets = parse_nodes_elements(path)
        h, counts = specimen_fem_hash(nodes, elsets)
        hashes[cid] = h
        plate_names = [n for n in elsets if n.startswith("plate") or n.startswith("cushion")]
        out[cid] = dict(
            path=str(path),
            pe_md5=pe_data_md5(text),
            specimen_fem_hash=h,
            specimen_counts=counts,
            plate_cushion_counts={n: len(elsets[n]) for n in plate_names},
            n_nodes_total=len(nodes),
        )
    # pairwise compare B0
    b0 = out["B0"]
    for cid in ("B1", "B2", "B3"):
        out[cid]["specimen_fem_same_as_B0"] = out[cid]["specimen_fem_hash"] == b0["specimen_fem_hash"]
        out[cid]["fem_right_delta_vs_B0"] = (
            out[cid]["specimen_counts"]["fem_right"] - b0["specimen_counts"]["fem_right"]
        )
        out[cid]["fem_left_delta_vs_B0"] = (
            out[cid]["specimen_counts"]["fem_left"] - b0["specimen_counts"]["fem_left"]
        )
    out["interpretation"] = (
        "Each Bi was Gmsh-meshed independently from a full geo (specimen+plates). "
        "Specimen CAD is the same, but tet discretization of fem_left/right can differ when "
        "global mesh context changes (plates/cushion/jaw). "
        "B2/B3 fem_right count drop of 9 vs B0 is a remesh artifact, not an intentional partition change. "
        "Specimen FEM mesh is NOT byte-identical across Bi — unexpected for a strict matrix; "
        "fix by freezing a specimen-only mesh (recommended next), not by changing xin/partition."
    )
    return out


def task3_cushion():
    path = CASES["B2"]
    text, nodes, elsets, nsets = parse_nodes_elements(path)
    # material lines
    mats = {}
    for name in ("cushion_top", "cushion_bot", "plate_top"):
        m = re.search(rf"\*Material={name}\n([^\n]+)", text)
        mats[name] = m.group(1) if m else None
    # parse cushion_top: 11,rho,E,nu,...
    def parse_mat(line):
        if not line:
            return None
        p = [x.strip() for x in line.split(",") if x.strip() != ""]
        return dict(itype=p[0], rho=float(p[1]), E=float(p[2]), nu=float(p[3]))

    ct = parse_mat(mats["cushion_top"])
    # thickness from node y
    top_ids = nsets.get("cushion_top", [])
    bot_ids = nsets.get("cushion_bot", [])
    Pt = np.array([nodes[i] for i in top_ids]) if top_ids else None
    Pb = np.array([nodes[i] for i in bot_ids]) if bot_ids else None
    hc_top = float(Pt[:, 1].max() - Pt[:, 1].min()) if Pt is not None else None
    # volumes
    vol_t = sum(tet_volume(nodes, c) for _, c in elsets.get("cushion_top", []))
    vol_b = sum(tet_volume(nodes, c) for _, c in elsets.get("cushion_bot", []))
    # particle vs cushion / plate proximity (candidate face-bond)
    pos = np.load(CORE / "positions.npy")
    meta = json.loads((CORE / "domain_meta.json").read_text(encoding="utf-8"))
    r = meta["r"]
    y_surf = float((pos[:, 1] + r).max())
    cush_ymin = float(Pt[:, 1].min()) if Pt is not None else None
    plate_ids = nsets.get("plate_top", [])
    Pplate = np.array([nodes[i] for i in plate_ids])
    plate_ymin = float(Pplate[:, 1].min())
    # particles that could reach cushion within capture 0.30mm
    capture = 0.00030
    n_near_cush = int(((cush_ymin - (pos[:, 1] + r)) <= capture).sum()) if cush_ymin is not None else None
    n_near_plate = int(((plate_ymin - (pos[:, 1] + r)) <= capture).sum())
    # geometric gap particle to plate through cushion
    gap_to_plate = plate_ymin - y_surf
    gap_to_cush = cush_ymin - y_surf if cush_ymin is not None else None

    return dict(
        thickness_m=hc_top,
        thickness_note="from cushion_top node y span (should be hc=0.0005)",
        material_cushion_top=ct,
        material_line=mats["cushion_top"],
        n_elements_top=len(elsets.get("cushion_top", [])),
        n_elements_bot=len(elsets.get("cushion_bot", [])),
        volume_top_m3=vol_t,
        volume_bot_m3=vol_b,
        mass_top_kg=vol_t * ct["rho"] if ct else None,
        mass_bot_kg=vol_b * ct["rho"] if ct else None,
        v_MaterialParticle=2.2,
        FullContact=1,
        connection_behavior=(
            "NOT ordinary contact-only. With v=2.2, solver auto-creates particle–FEM face bonds "
            "(bond_fem) on continuum faces within capture distance at initialization; "
            "FullContact=1 enables contact detection. After bond break → penalty contact (per docs)."
        ),
        particle_cushion_gap_m=gap_to_cush,
        particle_plate_gap_m=gap_to_plate,
        n_particles_within_0p30mm_of_cushion_plane=n_near_cush,
        n_particles_within_0p30mm_of_plate_plane=n_near_plate,
        plate_direct_bond_likely=(
            "UNLIKELY for polar particles: plate_ymin - y_surf ≈ hc=0.5mm > capture~0.25–0.30mm; "
            "cushion intervenes. Do NOT assume interface network equals B0. "
            "Actual bond endpoints require a solver init dump."
        ),
        cannot_assume_same_interface_network=True,
    )


def task4_b3_gaps():
    path = CASES["B3"]
    text, nodes, elsets, nsets = parse_nodes_elements(path)
    pos = np.load(CORE / "positions.npy")
    meta = json.loads((CORE / "domain_meta.json").read_text(encoding="utf-8"))
    r = meta["r"]
    plate_ids = nsets["plate_top"]
    P = np.array([nodes[i] for i in plate_ids])
    # contact face nodes: those on circle radius ≈ Rd
    rho_n = np.hypot(P[:, 0], P[:, 1])
    contact = P[np.abs(rho_n - Rd) < 1e-4]
    outer = P[np.abs(rho_n - (Rd + 0.010)) < 1e-3]
    # why ±16.7
    Ro = Rd + 0.010
    x_outer = PW0 * Ro / Rd
    # local gaps for particles under contact projection |x|<=pw and y>0
    top = pos[pos[:, 1] > 0]
    local = top[np.abs(top[:, 0]) <= PW0]
    gaps = []
    for x, y, z in local:
        y_jaw = math.sqrt(max(Rd * Rd - x * x, 0.0))
        gaps.append(y_jaw - (y + r))
    gaps = np.array(gaps, float)
    # also by x bins
    bins = np.linspace(-PW0, PW0, 7)
    bin_stats = []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (local[:, 0] >= a) & (local[:, 0] < b)
        g = gaps[m] if m.any() else np.array([])
        bin_stats.append(
            dict(
                x_lo=float(a),
                x_hi=float(b),
                n=int(m.sum()),
                gap_min=float(g.min()) if len(g) else None,
                gap_max=float(g.max()) if len(g) else None,
                gap_mean=float(g.mean()) if len(g) else None,
            )
        )
    # conformal contact assessment: fraction with gap < 0.05mm under projection
    near = (gaps < 5e-5).mean() if len(gaps) else None
    return dict(
        contact_half_width_designed_pw=PW0,
        contact_nodes_x_span=(
            float(contact[:, 0].min()),
            float(contact[:, 0].max()),
        )
        if len(contact)
        else None,
        all_plate_nodes_x_span=(float(P[:, 0].min()), float(P[:, 0].max())),
        outer_half_width_formula="pw*(Rd+plate_h)/Rd",
        outer_half_width_m=x_outer,
        explanation_16p7mm=(
            "±16.7059 mm is OUTER face half-width after radial thickness offset, "
            "NOT the contact projection. Contact arc ends remain at x=±pw=±12 mm."
        ),
        local_gaps_under_projection_pm12=dict(
            n_particles=int(len(gaps)),
            gap_min=float(gaps.min()) if len(gaps) else None,
            gap_max=float(gaps.max()) if len(gaps) else None,
            gap_mean=float(gaps.mean()) if len(gaps) else None,
            gap_p50=float(np.median(gaps)) if len(gaps) else None,
            frac_gap_lt_0p05mm=float(near) if near is not None else None,
        ),
        gap_by_x_bin=bin_stats,
        Rj_equals_Rd_conformal=(
            "Rj=Rd concentric => geometric jaw coincides with specimen circle under the span; "
            f"local gaps mostly near 0 at rim particles (min={float(gaps.min()) if len(gaps) else None}). "
            "This is wide conformal contact by design, not a narrow platen patch."
        ),
    )


def build_b3_pw12_candidate():
    """Curved jaw with vertical side walls at x=±12 so footprint matches B0 projection."""
    out_dir = OUT / "B3b_curved_jaw_pw12_vertical"
    out_dir.mkdir(parents=True, exist_ok=True)
    geo = out_dir / "B3b_curved_pw12_vertical.geo"
    # reuse specimen block from pipe
    specimen = geos.specimen_block()
    # plate: contact arc on Rd, vertical sides x=±pw, outer arc OR flat back at y based on normal at edges
    # For vertical sides: contact (±pw, yc), outer (±pw, yc + plate_h_along_y approx)
    # Better: contact arc; outer = concentric Ro; sides = vertical lines x=±pw from contact to y_outer at that x on Ro? 
    # At x=pw, contact y=yc; outer circle Ro has y=sqrt(Ro^2-pw^2) which is > yc.
    # Vertical side: (pw,yc) to (pw, sqrt(Ro^2-pw^2))
    yc = math.sqrt(Rd * Rd - PW0 * PW0)
    Ro = Rd + 0.010
    yo = math.sqrt(Ro * Ro - PW0 * PW0)
    geo_plate = f"""
// B3b: curved jaw contact projection ±pw with VERTICAL side walls (B0 footprint match)
// Contact: concentric arc Rj=Rd, |x|<=pw
// Sides: x=±pw vertical to outer radius Ro=Rd+plate_h
// Outer: arc radius Ro between side tops
// Original B3 kept; this is candidate only
pw = {PW0};
Rj = Rd;
Ro = Rd + plate_h;
y_c = Sqrt(Rd*Rd - pw*pw);
y_o = Sqrt(Ro*Ro - pw*pw);

Point(20000) = {{-pw, y_c, 0, lc}};
Point(20001) = {{ pw, y_c, 0, lc}};
Point(20004) = {{0, Rd, 0, lc}};
Point(20003) = {{-pw, y_o, 0, lc}};
Point(20002) = {{ pw, y_o, 0, lc}};
Point(20005) = {{0, Ro, 0, lc}};
Circle(20000) = {{20000, 1, 20004}};
Circle(20001) = {{20004, 1, 20001}};
Line(20002) = {{20001, 20002}};
Circle(20003) = {{20002, 1, 20005}};
Circle(20004) = {{20005, 1, 20003}};
Line(20005) = {{20003, 20000}};
Line Loop(20000) = {{20000, 20001, 20002, 20003, 20004, 20005}};
Plane Surface(20000) = {{20000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{20000}}; }};

Point(21000) = {{-pw, -y_o, 0, lc}};
Point(21001) = {{ pw, -y_o, 0, lc}};
Point(21005) = {{0, -Ro, 0, lc}};
Point(21003) = {{-pw, -y_c, 0, lc}};
Point(21002) = {{ pw, -y_c, 0, lc}};
Point(21004) = {{0, -Rd, 0, lc}};
Circle(21000) = {{21000, 1, 21005}};
Circle(21001) = {{21005, 1, 21001}};
Line(21002) = {{21001, 21002}};
Circle(21003) = {{21002, 1, 21004}};
Circle(21004) = {{21004, 1, 21003}};
Line(21005) = {{21003, 21000}};
Line Loop(21000) = {{21000, 21001, 21002, 21003, 21004, 21005}};
Plane Surface(21000) = {{21000}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{21000}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""
    geo.write_text(
        "// B3b candidate curved jaw pw=12 vertical sides — does NOT replace B3\n" + specimen + geo_plate,
        encoding="utf-8",
    )
    msh = out_dir / "B3b_fulldisk.msh"
    pipe.gmsh_mesh(geo, msh)
    pe = (CORE / "ParticleElement_block.txt").read_text(encoding="utf-8")
    pe_body = (
        "\n".join(
            l
            for l in pe.splitlines()
            if l.startswith("*ParticleElement") or (l and not l.startswith("//"))
        )
        + "\n"
    )
    mother = pipe.MOTHER.read_text(encoding="utf-8", errors="ignore")
    md5 = pipe.pe_md5(pe_body)
    inp = out_dir / "B3b_fulldisk_matrix.inp"
    elsets, nsets = pipe.assemble_inp(
        "B3b",
        geo,
        msh,
        pe_body,
        mother,
        False,
        [
            "B3b candidate: curved jaw contact ±12mm with VERTICAL side walls (B0 footprint)",
            "Original B3 retained (radial side walls, outer x=±16.7mm)",
            f"shared DEM kernel md5={md5}",
        ],
        inp,
    )
    # verify PE
    w = inp.read_text(encoding="utf-8", errors="ignore")
    assert pe_data_md5(w) == pe_data_md5(
        CASES["B0"].read_text(encoding="utf-8", errors="ignore")
    )
    nodes, _, _ = pipe.parse_msh2(msh)
    # x span contact vs all
    Pt = np.array([nodes[i] for i in nsets["plate_top"]])
    return dict(
        geo=str(geo),
        msh=str(msh),
        inp=str(inp),
        elsets={k: len(v) for k, v in elsets.items()},
        plate_top_x_span=(float(Pt[:, 0].min()), float(Pt[:, 0].max())),
        pe_md5=md5,
        note="vertical sides keep |x|<=12 for entire plate solid footprint",
    )


def main():
    meta = json.loads((CORE / "domain_meta.json").read_text(encoding="utf-8"))
    pos = np.load(CORE / "positions.npy")
    r = meta["r"]
    xin = meta["xin"]

    # DEM kernel hash
    pe_block = (CORE / "ParticleElement_block.txt").read_text(encoding="utf-8")
    dem_hash = pe_data_md5(pe_block if "*ParticleElement" in pe_block else "*ParticleElement\n" + pe_block)
    # also hash npy
    npy_hash = md5_bytes((CORE / "positions.npy").read_bytes())

    t1 = task1_coordination(pos, r, xin)
    t2 = task2_fem_consistency()
    t3 = task3_cushion()
    t4 = task4_b3_gaps()
    t4b = build_b3_pw12_candidate()

    # changed fields inventory
    changed = dict(
        B1=["plate half-width pw 12→9.75; plate mesh"],
        B2=["cushion_top/bot entities+Material; plate y shifted by hc; plate/cushion mesh; FEM remesh drift"],
        B3=["plate shape curved concentric; plate mesh; FEM remesh drift; outer x±16.7 (radial walls)"],
        B3b_candidate=["new: vertical side walls; footprint |x|<=12; does not replace B3"],
        forbidden_unchanged=[
            "ParticleElement coords/radii",
            "xin",
            "MaterialParticle / FEM rock / plate materials (except B2 cushion add)",
            "timestep/damping/velocity/FullContact",
        ],
    )

    report = dict(
        dem_kernel_pe_md5=dem_hash,
        dem_positions_npy_md5=npy_hash,
        pe_md5_each={cid: pe_data_md5(p.read_text(encoding="utf-8", errors="ignore")) for cid, p in CASES.items()},
        task1=t1,
        bond_init=bond_init_rules(),
        task2=t2,
        task3=t3,
        task4=t4,
        task4_candidate_B3b=t4b,
        changed_fields=changed,
    )
    (OUT / "round2_audit.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    # plots CN hist
    i, j = cell_pairs(pos, 2.4 * r)
    d = np.linalg.norm(pos[i] - pos[j], axis=1)
    near = d <= 2.0 * r * TOL_PAIR
    cn = np.zeros(len(pos), int)
    np.add.at(cn, i[near], 1)
    np.add.at(cn, j[near], 1)
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.hist(cn, bins=np.arange(0, cn.max() + 2) - 0.5, color="0.3", edgecolor="k")
    ax.set_xlabel("candidate coordination number")
    ax.set_ylabel("count")
    ax.set_title("All particles — candidate CN (d<=2r*1.005)")
    fig.tight_layout()
    fig.savefig(OUT / "round2_candidate_CN_hist.png", dpi=150)
    plt.close(fig)

    write_md(report)
    print("Wrote", OUT / "REPORT_round2_audit.md")
    print("B3b", t4b["inp"])


def write_md(R):
    md = []
    md.append("# Brazil_boundary_matrix 第二轮审查报告（未求解、未重布球）")
    md.append("")
    md.append("## 哈希")
    md.append("")
    md.append(f"- DEM ParticleElement MD5：`{R['dem_kernel_pe_md5']}`")
    md.append(f"- positions.npy MD5：`{R['dem_positions_npy_md5']}`")
    md.append(f"- 各 Bi PE MD5：`{R['pe_md5_each']}`")
    md.append("")
    md.append("## 任务1：配位与重叠")
    md.append("")
    t1 = R["task1"]
    md.append(
        f"- 候选接触对 n=`{t1['n_candidate_pairs']}`（判据 `{t1['candidate_pair_tol']}`）"
    )
    md.append(
        f"- **candidate coordination number** mean=`{t1['candidate_cn_mean_from_array']:.6f}` "
        f"（= 2×pairs/N = `{t1['candidate_cn_mean_from_2pairs_over_N']:.6f}`，一致：{t1['means_match']}）"
    )
    md.append(
        "- 此前报告的 mean coordination **即由候选接触对统计**，现正式命名为 **candidate coordination number**，"
        "不是求解器落盘 bond 配位。"
    )
    md.append(f"- max overlap = `{t1['max_overlap_m']:.6e}` m（相对 2r：`{t1['max_overlap_rel_2r']:.6e}`）")
    md.append(f"- {t1['note_overlap']}")
    bi = R["bond_init"]
    md.append("")
    md.append("### 求解器 bond 初始化条件（据输入说明/实测记录，非本轮求解）")
    md.append("")
    md.append(f"- MaterialParticle v=`{bi['MaterialParticle_v']}`：{bi['v_band']}")
    md.append(f"- DEM–DEM：{bi['dem_dem']}")
    md.append(f"- DEM–FEM：{bi['dem_fem']}")
    md.append(f"- FullContact=`{bi['FullContact']}`；ContactDetectionAlgorithm=24")
    md.append("")
    md.append("### 分区 candidate CN")
    md.append("")
    for reg in t1["regions"]:
        md.append(
            f"- **{reg['label']}**：n={reg['n']}，mean={reg['candidate_cn_mean']}，"
            f"rattler={reg['rattler_frac']}，hist={reg['candidate_cn_hist']}"
        )
    md.append("")
    md.append("## 任务2：FEM 试样网格一致性")
    md.append("")
    t2 = R["task2"]
    for cid in ("B0", "B1", "B2", "B3"):
        c = t2[cid]
        md.append(
            f"- **{cid}** specimen_fem_hash=`{c['specimen_fem_hash']}` counts={c['specimen_counts']} "
            f"plates/cushion={c['plate_cushion_counts']}"
        )
        if cid != "B0":
            md.append(
                f"  - same_as_B0={c['specimen_fem_same_as_B0']}；"
                f"Δfem_right={c['fem_right_delta_vs_B0']} Δfem_left={c['fem_left_delta_vs_B0']}"
            )
    md.append("")
    md.append(f"**解释**：{t2['interpretation']}")
    md.append("")
    md.append(
        "**本轮处理**：已报告非预期试样 FEM 网格漂移；**未**改 xin/分区；"
        "未强行覆盖原 INP。建议下一轮用「试样单次网格冻结 + 仅重网格边界实体」修订（需你确认后再做）。"
    )
    md.append("")
    md.append("## 任务3：B2 cushion")
    md.append("")
    t3 = R["task3"]
    md.append(f"- 厚度 ≈ `{t3['thickness_m']}` m")
    md.append(f"- 材料：`{t3['material_cushion_top']}`")
    md.append(
        f"- 单元体积 top/bot=`{t3['volume_top_m3']}`/`{t3['volume_bot_m3']}` m³；"
        f"质量 top/bot=`{t3['mass_top_kg']}`/`{t3['mass_bot_kg']}` kg"
    )
    md.append(f"- 连接行为：{t3['connection_behavior']}")
    md.append(f"- 颗粒–垫层间隙 `{t3['particle_cushion_gap_m']}`；颗粒–板间隙 `{t3['particle_plate_gap_m']}`")
    md.append(
        f"- 捕获 0.30 mm 内可能贴垫层的颗粒数 `{t3['n_particles_within_0p30mm_of_cushion_plane']}`；"
        f"贴板 `{t3['n_particles_within_0p30mm_of_plate_plane']}`"
    )
    md.append(f"- 直接对原加载板：{t3['plate_direct_bond_likely']}")
    md.append(f"- cannot_assume_same_interface_network=`{t3['cannot_assume_same_interface_network']}`")
    md.append("")
    md.append("## 任务4：B3 curved jaw")
    md.append("")
    t4 = R["task4"]
    md.append(f"- {t4['explanation_16p7mm']}")
    md.append(f"- 设计接触半宽 pw=`{t4['contact_half_width_designed_pw']}`；接触节点 x 范围 `{t4['contact_nodes_x_span']}`")
    md.append(f"- 全部压板节点 x 范围 `{t4['all_plate_nodes_x_span']}`（含外弧）")
    md.append(f"- 投影带 |x|≤12 内局部间隙：`{t4['local_gaps_under_projection_pm12']}`")
    md.append(f"- 分箱：`{t4['gap_by_x_bin']}`")
    md.append(f"- 共形评估：{t4['Rj_equals_Rd_conformal']}")
    md.append("")
    b3b = R["task4_candidate_B3b"]
    md.append("### 候选 B3b（不覆盖原 B3）")
    md.append("")
    md.append(f"- geo：`{b3b['geo']}`")
    md.append(f"- inp：`{b3b['inp']}`")
    md.append(f"- 整板 x 范围：`{b3b['plate_top_x_span']}`（竖壁，足迹对齐 ±12 mm）")
    md.append(f"- PE md5：`{b3b['pe_md5']}`")
    md.append("")
    md.append("## 任务5：变化字段清单")
    md.append("")
    for k, v in R["changed_fields"].items():
        md.append(f"- **{k}**：{v}")
    md.append("")
    md.append("## 未做")
    md.append("")
    md.append("- 未重布球、未改材料参数、未启动计算、未覆盖原 B0–B3 INP")
    md.append("")
    (OUT / "REPORT_round2_audit.md").write_text("\n".join(md), encoding="utf-8")


if __name__ == "__main__":
    main()
