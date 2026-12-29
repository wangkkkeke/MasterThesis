# -*- coding: utf-8 -*-
"""
Cornejo §6.3 G2 v01 — mesh + Stage2/Stage3 INP builder.
Independent workdir; does NOT overwrite SENDB / Brazil / roller models.
STATUS: exploratory — NOT formal validation PASS.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEAM = ROOT.parents[0]
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402

GEO = ROOT / "cornejo_skew_v01.geo"
MSH = ROOT / "cornejo_skew_v01.msh"
SKEL2 = ROOT / "cornejo_stage2_elastic_skeleton.inp"
SKEL3 = ROOT / "cornejo_stage3_fracture_skeleton.inp"
OUT2 = ROOT / "Cornejo_skew_v01_stage2_elastic.inp"
OUT3 = ROOT / "Cornejo_skew_v01_stage3_fracture.inp"
REPORT_DIR = ROOT.parent / "reports"
FIGS = ROOT.parent / "figs"

# Geometry constants (SI)
L, H, B, A_NOTCH, W_OPEN = 0.240, 0.060, 0.010, 0.020, 0.002
DEM_HALF = 0.030  # ENGINEERING HYPOTHESIS — buffered baseline
PAD_HALF_X, PAD_H, GAP = 0.003, 0.006, 0.0
LC_BULK, LC_DEM, LC_NOTCH, LC_PAD = 0.006, 0.003, 0.002, 0.003


def build_geometry_and_mesh():
    import gmsh

    gmsh.initialize()
    gmsh.model.add("cornejo_skew_v01")
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    occ = gmsh.model.occ

    # Wings + DEM core
    fem_l = occ.addBox(-L / 2, 0, -B / 2, L / 2 - DEM_HALF, H, B)
    dem0 = occ.addBox(-DEM_HALF, 0, -B / 2, 2 * DEM_HALF, H, B)
    fem_r = occ.addBox(DEM_HALF, 0, -B / 2, L / 2 - DEM_HALF, H, B)

    # Skew notch cutter (H+): long axis along centerline (-1,0,1)
    lcut = B * math.sqrt(2) + 0.010
    cut = occ.addBox(-lcut / 2, -0.003, -W_OPEN / 2, lcut, A_NOTCH + 0.006, W_OPEN)
    occ.rotate([(3, cut)], 0, 0, 0, 0, 1, 0, 135 * math.pi / 180)
    dem_out, _ = occ.cut([(3, dem0)], [(3, cut)], removeObject=True, removeTool=True)
    if not dem_out:
        raise SystemExit("Boolean cut of notch failed")
    dem_tag = dem_out[0][1]

    # Conforming FEM/DEM interfaces
    frag, _ = occ.fragment(
        [(3, fem_l), (3, dem_tag), (3, fem_r)], [], removeObject=True, removeTool=True
    )
    specimen_vols = [t for d, t in frag if d == 3]

    # Pads (independent)
    sL = occ.addBox(-L / 2 - PAD_HALF_X, -(PAD_H + GAP), -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    sR = occ.addBox(L / 2 - PAD_HALF_X, -(PAD_H + GAP), -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    lh = occ.addBox(-PAD_HALF_X, H + GAP, -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    occ.synchronize()

    def center(tag):
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(3, tag)
        return (
            0.5 * (xmin + xmax),
            0.5 * (ymin + ymax),
            0.5 * (zmin + zmax),
            xmin,
            ymin,
            zmin,
            xmax,
            ymax,
            zmax,
        )

    groups = {
        "fem_left": [],
        "dem_mid": [],
        "fem_right": [],
        "support_L": [],
        "support_R": [],
        "load_head": [],
    }
    for tag in specimen_vols + [sL, sR, lh]:
        cx, cy, cz, *bb = center(tag)
        if cy < -1e-3:
            groups["support_L" if cx < 0 else "support_R"].append(tag)
        elif cy > H + 1e-3:
            groups["load_head"].append(tag)
        elif cx < -DEM_HALF + 1e-5:
            groups["fem_left"].append(tag)
        elif cx > DEM_HALF - 1e-5:
            groups["fem_right"].append(tag)
        else:
            groups["dem_mid"].append(tag)

    for name, tags in groups.items():
        if not tags:
            raise SystemExit(f"empty Physical Volume: {name}")
        p = gmsh.model.addPhysicalGroup(3, tags)
        gmsh.model.setPhysicalName(3, p, name)

    # Mesh sizes
    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), LC_BULK)
    # DEM box field
    f1 = gmsh.model.mesh.field.add("Box")
    gmsh.model.mesh.field.setNumber(f1, "VIn", LC_DEM)
    gmsh.model.mesh.field.setNumber(f1, "VOut", LC_BULK)
    gmsh.model.mesh.field.setNumber(f1, "XMin", -DEM_HALF)
    gmsh.model.mesh.field.setNumber(f1, "XMax", DEM_HALF)
    gmsh.model.mesh.field.setNumber(f1, "YMin", 0)
    gmsh.model.mesh.field.setNumber(f1, "YMax", H)
    gmsh.model.mesh.field.setNumber(f1, "ZMin", -B / 2)
    gmsh.model.mesh.field.setNumber(f1, "ZMax", B / 2)
    f2 = gmsh.model.mesh.field.add("Box")
    gmsh.model.mesh.field.setNumber(f2, "VIn", LC_NOTCH)
    gmsh.model.mesh.field.setNumber(f2, "VOut", LC_BULK)
    gmsh.model.mesh.field.setNumber(f2, "XMin", -0.010)
    gmsh.model.mesh.field.setNumber(f2, "XMax", 0.010)
    gmsh.model.mesh.field.setNumber(f2, "YMin", 0)
    gmsh.model.mesh.field.setNumber(f2, "YMax", A_NOTCH + 0.008)
    gmsh.model.mesh.field.setNumber(f2, "ZMin", -B / 2)
    gmsh.model.mesh.field.setNumber(f2, "ZMax", B / 2)
    f3 = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(f3, "FieldsList", [f1, f2])
    gmsh.model.mesh.field.setAsBackgroundMesh(f3)

    # Pad sizing
    for tag in (sL, sR, lh):
        gmsh.model.mesh.setSize(gmsh.model.getBoundary([(3, tag)], recursive=True), LC_PAD)

    print("RUN: gmsh mesh 3D")
    gmsh.model.mesh.generate(3)
    gmsh.write(str(MSH))

    # Export partition meta
    meta = {"volumes": {}, "notch_Hplus": {}, "assumptions": {}}
    for name, tags in groups.items():
        bbs = [center(t) for t in tags]
        meta["volumes"][name] = {
            "tags": tags,
            "bbox": {
                "xmin": min(b[3] for b in bbs),
                "ymin": min(b[4] for b in bbs),
                "zmin": min(b[5] for b in bbs),
                "xmax": max(b[6] for b in bbs),
                "ymax": max(b[7] for b in bbs),
                "zmax": max(b[8] for b in bbs),
            },
            "n_tags": len(tags),
        }
    meta["notch_Hplus"] = {
        "P_minus": [0.005, 0.020, -0.005],
        "P_plus": [-0.005, 0.020, 0.005],
        "Q_minus": [0.005, 0.0, -0.005],
        "Q_plus": [-0.005, 0.0, 0.005],
        "centerline_dx_m": 0.010,
        "opening_w_m": 0.002,
        "plan_envelope_figread_m": 0.012,
        "chirality": "H+",
        "xc_of_z": "xc(z)=-z",
    }
    meta["assumptions"] = {
        "dem_half_m": DEM_HALF,
        "dem_total_width_m": 2 * DEM_HALF,
        "pad_half_x_m": PAD_HALF_X,
        "pad_h_m": PAD_H,
        "gap_m": GAP,
        "roller_radius": "UNKNOWN — flat pad ENGINEERING HYPOTHESIS; sensitivity TBD",
        "L_model_note": "0.240 m is Fig.21 caption span, not confirmed physical total length",
    }
    meta["interfaces"] = {
        "fem_left_dem": -DEM_HALF,
        "dem_fem_right": DEM_HALF,
        "note": "Interfaces placed outside expected twist corridor (±0.030 vs ~±0.006 notch band)",
    }
    (ROOT / "partition_meta_v01.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # Quick PNG via gmsh (optional)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.fltk.initialize()
        # skip interactive
    except Exception:
        pass

    n_nodes = len(gmsh.model.mesh.getNodes()[0])
    n_elem = len(gmsh.model.mesh.getElementsByType(4)[0])  # tet4
    gmsh.finalize()
    return meta, n_nodes, n_elem


def stage1_checks(nodes, phys_names, elems_by_phys, meta):
    name_to_tag = {n: t for t, n in phys_names.items()}
    lines = []
    lines.append("# Stage1 geometry & mesh check — Cornejo G2 v01")
    lines.append("")
    lines.append("STATUS: model check only — NOT formal validation PASS")
    lines.append("")

    required = ["fem_left", "dem_mid", "fem_right", "support_L", "support_R", "load_head"]
    ok = True
    for name in required:
        if name not in name_to_tag:
            lines.append(f"- FAIL: missing Physical `{name}`")
            ok = False
            continue
        tag = name_to_tag[name]
        ne = len(elems_by_phys.get(tag, []))
        nids = set()
        for c in elems_by_phys[tag]:
            nids.update(c)
        xs = [nodes[i][0] for i in nids]
        ys = [nodes[i][1] for i in nids]
        zs = [nodes[i][2] for i in nids]
        lines.append(
            f"- `{name}`: elems={ne}, nodes={len(nids)}, "
            f"x=[{min(xs):.4f},{max(xs):.4f}], "
            f"y=[{min(ys):.4f},{max(ys):.4f}], "
            f"z=[{min(zs):.4f},{max(zs):.4f}]"
        )
        if ne == 0:
            ok = False

    # Chirality / notch presence: dem_mid should have nodes near P± and a void at mouth
    dem_tag = name_to_tag.get("dem_mid")
    if dem_tag:
        nids = set()
        for c in elems_by_phys[dem_tag]:
            nids.update(c)
        # nodes near tip line
        near_Pm = sum(
            1
            for i in nids
            if abs(nodes[i][0] - 0.005) < 0.004
            and abs(nodes[i][1] - 0.020) < 0.004
            and abs(nodes[i][2] + 0.005) < 0.003
        )
        near_Pp = sum(
            1
            for i in nids
            if abs(nodes[i][0] + 0.005) < 0.004
            and abs(nodes[i][1] - 0.020) < 0.004
            and abs(nodes[i][2] - 0.005) < 0.003
        )
        lines.append(f"- Notch tip neighbourhood nodes near P-: {near_Pm}, P+: {near_Pp}")
        if near_Pm < 1 or near_Pp < 1:
            lines.append("- WARN: tip neighbourhood sparse — check mesh refinement / chirality")
        else:
            lines.append("- PASS: H+ tip neighbourhood populated on both thickness faces")

    # DEM covers ligament corridor
    dem_bb = meta["volumes"]["dem_mid"]["bbox"]
    dem_w = dem_bb["xmax"] - dem_bb["xmin"]
    lines.append(f"- DEM bbox width = {dem_w:.4f} m (must >> 0.012 m plan envelope)")
    if dem_w < 0.020:
        lines.append("- FAIL: DEM too narrow (risk of interface cutting twist path)")
        ok = False
    else:
        lines.append("- PASS: DEM baseline envelope wider than 12 mm projection band")

    if dem_bb["ymax"] < H - 1e-4:
        lines.append("- FAIL: DEM does not reach top (ligament incomplete)")
        ok = False
    else:
        lines.append("- PASS: DEM covers full height including 40 mm ligament")

    # Pad vs specimen contact geometry
    spec_names = ["fem_left", "dem_mid", "fem_right"]
    spec_nids = set()
    for name in spec_names:
        tag = name_to_tag[name]
        for c in elems_by_phys[tag]:
            spec_nids.update(c)
    spec_ymin = min(nodes[i][1] for i in spec_nids)
    spec_ymax = max(nodes[i][1] for i in spec_nids)
    for pad in ("support_L", "support_R", "load_head"):
        tag = name_to_tag[pad]
        nids = set()
        for c in elems_by_phys[tag]:
            nids.update(c)
        ymin = min(nodes[i][1] for i in nids)
        ymax = max(nodes[i][1] for i in nids)
        lines.append(f"- `{pad}` y=[{ymin:.6f},{ymax:.6f}]")
    sL_tag = name_to_tag["support_L"]
    sL_nids = set()
    for c in elems_by_phys[sL_tag]:
        sL_nids.update(c)
    sL_ymax = max(nodes[i][1] for i in sL_nids)
    lh_tag = name_to_tag["load_head"]
    lh_nids = set()
    for c in elems_by_phys[lh_tag]:
        lh_nids.update(c)
    lh_ymin = min(nodes[i][1] for i in lh_nids)
    gap_bot = spec_ymin - sL_ymax
    gap_top = lh_ymin - spec_ymax
    lines.append(f"- support top vs specimen bottom gap = {gap_bot:.6e} m (design {GAP})")
    lines.append(f"- load_head bottom vs specimen top gap = {gap_top:.6e} m (design {GAP})")
    if abs(gap_bot) > 1e-5 or abs(gap_top) > 1e-5:
        lines.append("- WARN: contact gap differs from design (check mesh/OCC)")
    else:
        lines.append("- PASS: pads touch specimen within 1e-5 m")

    # Overlap check specimen regions (node-set disjointness of interiors approximated by elem count)
    lines.append("")
    lines.append("## FEM/DEM partition interfaces")
    lines.append(f"- Interface x = ±{DEM_HALF} m 【工程假设·基准包络】")
    lines.append("- Expected main crack corridor near midspan; interfaces outside ±0.006 notch band")
    lines.append("- No Mode-III symmetry plane constraint in model")
    lines.append("")
    lines.append(f"## Verdict: {'PASS (geometry/mesh checks)' if ok else 'FAIL'}")
    lines.append("")
    lines.append("Evidence tags: 【图读】L=0.240; 【工程假设】DEM width / flat pads / density later.")
    text = "\n".join(lines) + "\n"
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    (REPORT_DIR / "01_Stage1_geometry_mesh_check.md").write_text(text, encoding="utf-8")
    print(text)
    return ok


def write_partition_fig(nodes, phys_names, elems_by_phys):
    """Top-view + side-view scatter of element centroids by region."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib missing — skip partition fig")
        return

    name_to_tag = {n: t for t, n in phys_names.items()}
    colors = {
        "fem_left": "#4C78A8",
        "dem_mid": "#F58518",
        "fem_right": "#54A24B",
        "support_L": "#B279A2",
        "support_R": "#B279A2",
        "load_head": "#E45756",
    }
    FIG = FIGS
    FIG.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for name, color in colors.items():
        tag = name_to_tag[name]
        cents = []
        for c in elems_by_phys[tag]:
            pts = np.array([nodes[i] for i in c])
            cents.append(pts.mean(axis=0))
        cents = np.array(cents)
        # subsample
        step = max(1, len(cents) // 4000)
        c = cents[::step]
        axes[0].scatter(c[:, 0] * 1000, c[:, 2] * 1000, s=2, c=color, label=name, alpha=0.7)
        axes[1].scatter(c[:, 0] * 1000, c[:, 1] * 1000, s=2, c=color, label=name, alpha=0.7)

    axes[0].set_xlabel("x [mm]")
    axes[0].set_ylabel("z [mm]")
    axes[0].set_title("Top view (x–z) — H+ skew + DEM envelope")
    axes[0].axvline(-DEM_HALF * 1000, color="k", ls="--", lw=0.8)
    axes[0].axvline(DEM_HALF * 1000, color="k", ls="--", lw=0.8)
    axes[0].set_aspect("equal")
    axes[1].set_xlabel("x [mm]")
    axes[1].set_ylabel("y [mm]")
    axes[1].set_title("Side view (x–y) — pads + ligament")
    axes[1].axvline(-DEM_HALF * 1000, color="k", ls="--", lw=0.8)
    axes[1].axvline(DEM_HALF * 1000, color="k", ls="--", lw=0.8)
    axes[1].set_aspect("equal")
    axes[0].legend(markerscale=4, fontsize=7, loc="upper right")
    fig.tight_layout()
    out = FIG / "02_FEM_DEM_partition_contact_v01.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("Wrote", out)


def write_inps(nodes, phys_names, elems_by_phys):
    for skel, out, tag in (
        (SKEL2, OUT2, "Stage2 elastic/contact"),
        (SKEL3, OUT3, "Stage3 exploratory fracture"),
    ):
        kw = extract_skeleton_keywords(skel.read_text(encoding="utf-8"))
        with out.open("w", encoding="utf-8", newline="\n") as f:
            f.write(
                f"// Cornejo §6.3 G2 v01 — {tag}\n"
                f"// source: {MSH.name}; independent Cornejo workdir\n"
                "// NOT formal validation PASS; NOT overwrite SENDB/Brazil\n"
                "// L_model=0.240 Fig.21 caption; DEM_HALF=0.030 ENGINEERING HYPOTHESIS\n"
            )
            stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
            f.write("\n")
            f.write(kw)
        print(f"OK → {out.name} nodes={stats['n_nodes']} elems={stats['n_elems']} {stats['elsets']}")


def main():
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)
    meta, n_nodes, n_elem = build_geometry_and_mesh()
    print(f"Mesh written: {MSH} approx nodes~{n_nodes} tet~{n_elem}")
    nodes, phys_names, elems_by_phys = parse_msh2(MSH)
    ok = stage1_checks(nodes, phys_names, elems_by_phys, meta)
    write_partition_fig(nodes, phys_names, elems_by_phys)
    write_inps(nodes, phys_names, elems_by_phys)
    if not ok:
        raise SystemExit("Stage1 FAIL")
    print("Stage1 PASS — INPs ready")


if __name__ == "__main__":
    main()
