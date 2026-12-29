# -*- coding: utf-8 -*-
"""Stage3b mesh: load_head overlaps specimen top by 1.5 mm (particle-radius compensation)."""
from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TOOLS = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\tools")
sys.path.insert(0, str(TOOLS))
from msh2_to_femdem_inp import parse_msh2, write_mesh_block, extract_skeleton_keywords  # noqa: E402

L, H, B, A_NOTCH, W_OPEN = 0.240, 0.060, 0.010, 0.020, 0.002
DEM_HALF = 0.030
PAD_HALF_X, PAD_H = 0.003, 0.006
GAP_SUP = 0.0
GAP_HEAD = -0.0015  # ENGINEERING HYPOTHESIS — engage DEM after excavate
LC_BULK, LC_DEM, LC_NOTCH, LC_PAD = 0.006, 0.003, 0.002, 0.003
MSH = ROOT / "cornejo_skew_v01b_overlap.msh"
OUT = ROOT / "Cornejo_skew_v01_stage3b_fracture.inp"
SKEL = ROOT / "cornejo_stage3b_fracture_skeleton.inp"


def mesh():
    import gmsh

    gmsh.initialize()
    gmsh.model.add("cornejo_v01b")
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    occ = gmsh.model.occ
    fem_l = occ.addBox(-L / 2, 0, -B / 2, L / 2 - DEM_HALF, H, B)
    dem0 = occ.addBox(-DEM_HALF, 0, -B / 2, 2 * DEM_HALF, H, B)
    fem_r = occ.addBox(DEM_HALF, 0, -B / 2, L / 2 - DEM_HALF, H, B)
    lcut = B * math.sqrt(2) + 0.010
    cut = occ.addBox(-lcut / 2, -0.003, -W_OPEN / 2, lcut, A_NOTCH + 0.006, W_OPEN)
    occ.rotate([(3, cut)], 0, 0, 0, 0, 1, 0, 135 * math.pi / 180)
    dem_out, _ = occ.cut([(3, dem0)], [(3, cut)], removeObject=True, removeTool=True)
    dem_tag = dem_out[0][1]
    frag, _ = occ.fragment(
        [(3, fem_l), (3, dem_tag), (3, fem_r)], [], removeObject=True, removeTool=True
    )
    specimen_vols = [t for d, t in frag if d == 3]
    sL = occ.addBox(-L / 2 - PAD_HALF_X, -(PAD_H + GAP_SUP), -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    sR = occ.addBox(L / 2 - PAD_HALF_X, -(PAD_H + GAP_SUP), -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    lh = occ.addBox(-PAD_HALF_X, H + GAP_HEAD, -B / 2, 2 * PAD_HALF_X, PAD_H, B)
    occ.synchronize()

    def center(tag):
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(3, tag)
        return 0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax)

    groups = {k: [] for k in ("fem_left", "dem_mid", "fem_right", "support_L", "support_R", "load_head")}
    for tag in specimen_vols + [sL, sR, lh]:
        cx, cy, cz = center(tag)
        if cy < -1e-3:
            groups["support_L" if cx < 0 else "support_R"].append(tag)
        elif cy > H - 1e-3:  # overlapped head still above mid-height
            # distinguish head vs specimen: head ymax > H
            _, _, _, _, ymax, _ = gmsh.model.getBoundingBox(3, tag)
            if ymax > H + 1e-4:
                groups["load_head"].append(tag)
            elif cx < -DEM_HALF + 1e-5:
                groups["fem_left"].append(tag)
            elif cx > DEM_HALF - 1e-5:
                groups["fem_right"].append(tag)
            else:
                groups["dem_mid"].append(tag)
        elif cx < -DEM_HALF + 1e-5:
            groups["fem_left"].append(tag)
        elif cx > DEM_HALF - 1e-5:
            groups["fem_right"].append(tag)
        else:
            groups["dem_mid"].append(tag)

    for name, tags in groups.items():
        if not tags:
            raise SystemExit(f"empty {name}")
        p = gmsh.model.addPhysicalGroup(3, tags)
        gmsh.model.setPhysicalName(3, p, name)

    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), LC_BULK)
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
    for tag in (sL, sR, lh):
        gmsh.model.mesh.setSize(gmsh.model.getBoundary([(3, tag)], recursive=True), LC_PAD)
    gmsh.model.mesh.generate(3)
    gmsh.write(str(MSH))
    # verify head overlap
    xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(3, groups["load_head"][0])
    print(f"load_head y=[{ymin:.6f},{ymax:.6f}] overlap into H={H} => {H-ymin:.6f} m")
    gmsh.finalize()


def main():
    mesh()
    nodes, phys, elems = parse_msh2(MSH)
    kw = extract_skeleton_keywords(SKEL.read_text(encoding="utf-8"))
    with OUT.open("w", encoding="utf-8", newline="\n") as f:
        f.write(
            "// Cornejo G2 v01 Stage3b exploratory fracture — load_head overlap 1.5mm\n"
            "// NOT formal PASS; compensates excavate particle-radius gap\n"
        )
        stats = write_mesh_block(f, nodes, phys, elems)
        f.write("\n" + kw)
    sand = ROOT.parent / "solver_sandbox" / OUT.name
    sand.write_bytes(OUT.read_bytes())
    (ROOT.parents[1] / OUT.name).write_bytes(OUT.read_bytes())
    print("OK", OUT.name, stats)


if __name__ == "__main__":
    main()
