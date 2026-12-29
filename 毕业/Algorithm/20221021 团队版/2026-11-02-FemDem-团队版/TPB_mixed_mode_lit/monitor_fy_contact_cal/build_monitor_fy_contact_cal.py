# -*- coding: utf-8 -*-
"""Build single plate–specimen contact Monitor Fy calibration INP.

Purpose: compare plate_all vs plate_contact vs spec_contact vs spec_bot.
Does NOT use EA/H as primary acceptance; does NOT authorize SENDB Path A.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent

A_SIDE = 0.05
H_SPEC = 0.10
H_PLATE = 0.02
# slight overlap so contact engages immediately (SENDB-like engineering choice)
OVERLAP = 2.0e-4  # m
E_SPEC = 1.5e8
NU_SPEC = 0.20
RHO_SPEC = 2300.0
E_PLATE = 2.0e11
NU_PLATE = 0.30
RHO_PLATE = 7800.0
V_LOAD = 0.001  # m/s
N_STEP = 100000
MON_FREQ = 100
LC = 0.0125


def mesh():
    import gmsh

    geo = ROOT / "plate_specimen.geo"
    msh = ROOT / "plate_specimen.msh"
    y_plate0 = H_SPEC - OVERLAP
    geo.write_text(
        f"""
SetFactory("OpenCASCADE");
a = {A_SIDE};
Hs = {H_SPEC};
Hp = {H_PLATE};
ov = {OVERLAP};
Box(1) = {{0, 0, 0, a, Hs, a}};
Box(2) = {{0, Hs - ov, 0, a, Hp, a}};
Physical Volume("specimen") = {{1}};
Physical Volume("plate") = {{2}};
Mesh.CharacteristicLengthMin = {LC};
Mesh.CharacteristicLengthMax = {LC};
Mesh.Algorithm3D = 1;
""",
        encoding="utf-8",
    )
    gmsh.initialize()
    try:
        gmsh.open(str(geo))
        gmsh.model.mesh.generate(3)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(str(msh))
    finally:
        gmsh.finalize()
    return msh, y_plate0


def parse_msh2(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes = {}
    phys_names = {}
    elems_by_phys = {}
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
                p = text[i].split()
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
                i += 1
            continue
        if line == "$Elements":
            i += 1
            ne = int(text[i].strip())
            i += 1
            for _ in range(ne):
                p = text[i].split()
                etype = int(p[1])
                ntags = int(p[2])
                tags = [int(p[3 + k]) for k in range(ntags)]
                conn = [int(x) for x in p[3 + ntags :]]
                if etype == 4 and len(conn) == 4 and ntags >= 1:
                    phys = tags[0]
                    elems_by_phys.setdefault(phys, []).append(tuple(conn))
                i += 1
            continue
        i += 1
    return nodes, phys_names, elems_by_phys


def write_ids(f, ids, width=10):
    ids = list(ids)
    for k in range(0, len(ids), width):
        f.write(", ".join(str(x) for x in ids[k : k + width]))
        f.write(",\n")


def mat_block(f, name, rho, E, nu, pn, ps, fric):
    """IeType 11 continuum; fric = contact internal friction angle (deg)."""
    f.write(f"*Material={name}\n")
    f.write(
        f"11,{rho:g},{E:g},{nu:g},{pn:g},{ps:g},{fric:g},-7,0,0,0,0,0,0,-14,1,0.2,1,0,"
        "-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
    )
    f.write(
        "-10,0,30,0,1e15,0,0,0,0,-9,0,0,0,-13,0,-15,0,0,-18,0,0,-21,0,0,"
        "-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
    )
    g = E / (2.0 * (1.0 + nu))
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)) if nu < 0.49 else E
    # keep force_probe-like third line filler with shear-ish numbers
    f.write(
        f"1,{lam:g},{g:g},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,"
        "0,0,0,0,0,0,0,0,0,0,\n"
    )


def build_inp(nodes, phys_names, elems_by_phys, y_plate0):
    # map phys tag -> name
    tag_name = dict(phys_names)
    # fallback by first two tags
    volumes = {}
    for tag, elems in elems_by_phys.items():
        name = tag_name.get(tag, None)
        volumes[name or f"tag{tag}"] = (tag, elems)

    if "specimen" not in volumes or "plate" not in volumes:
        raise SystemExit(f"need specimen+plate volumes, got {list(volumes)}")

    spec_elems = volumes["specimen"][1]
    plate_elems = volumes["plate"][1]
    spec_nodes = set()
    plate_nodes = set()
    for c in spec_elems:
        spec_nodes.update(c)
    for c in plate_elems:
        plate_nodes.update(c)
    # faces by y
    tol = 1e-7
    ys_s = [nodes[i][1] for i in spec_nodes]
    ys_p = [nodes[i][1] for i in plate_nodes]
    s_ymin, s_ymax = min(ys_s), max(ys_s)
    p_ymin, p_ymax = min(ys_p), max(ys_p)

    spec_bot = sorted(i for i in spec_nodes if abs(nodes[i][1] - s_ymin) <= tol)
    spec_contact = sorted(i for i in spec_nodes if abs(nodes[i][1] - s_ymax) <= tol)
    plate_contact = sorted(i for i in plate_nodes if abs(nodes[i][1] - p_ymin) <= tol)
    plate_all = sorted(plate_nodes)
    # non-contact plate nodes (complement)
    plate_noncontact = sorted(set(plate_all) - set(plate_contact))

    assert not (set(spec_nodes) & set(plate_nodes)), "node sharing — bodies fused?"
    assert spec_bot and spec_contact and plate_contact and plate_all

    meta = ROOT / "CAL_PARAMS.txt"
    meta.write_text(
        "\n".join(
            [
                f"a={A_SIDE}",
                f"H_spec={H_SPEC}",
                f"H_plate={H_PLATE}",
                f"overlap={OVERLAP}",
                f"y_plate0_design={y_plate0}",
                f"s_ymin={s_ymin} s_ymax={s_ymax}",
                f"p_ymin={p_ymin} p_ymax={p_ymax}",
                f"E_spec={E_SPEC} nu_spec={NU_SPEC}",
                f"E_plate={E_PLATE} nu_plate={NU_PLATE}",
                f"V_LOAD={V_LOAD}",
                f"n_nodes={len(nodes)} n_spec_tets={len(spec_elems)} n_plate_tets={len(plate_elems)}",
                f"n_plate_all={len(plate_all)} n_plate_contact={len(plate_contact)} n_plate_noncontact={len(plate_noncontact)}",
                f"n_spec_contact={len(spec_contact)} n_spec_bot={len(spec_bot)}",
                "PRIMARY: compare plate_all vs plate_contact vs spec_contact vs spec_bot",
                "NOT primary: EA/H ideal uniaxial reference",
                "NOT Path-A; NOT empirical Fy scale",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    inp = ROOT / "MONITOR_FY_CONTACT_CAL.inp"
    with inp.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// Single plate-specimen contact Monitor Fy calibration\n")
        f.write("// Monitors: plate_all, plate_contact, spec_contact, spec_bot\n")
        f.write("// Acceptance: action-reaction / full vs face / preload vs increment\n")
        f.write("// Do NOT treat as SENDB Path-A authorization\n")
        f.write("*NODE\n")
        for nid in sorted(nodes):
            x, y, z = nodes[nid]
            f.write(f"{nid}, {x:.10g}, {y:.10g}, {z:.10g}\n")

        eid = 1
        f.write("*ELEMENT, type=C3D4, ELSET=specimen\n")
        spec_eids = []
        for conn in spec_elems:
            f.write(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}\n")
            spec_eids.append(eid)
            eid += 1
        f.write("*ELEMENT, type=C3D4, ELSET=plate\n")
        plate_eids = []
        for conn in plate_elems:
            f.write(f"{eid}, {conn[0]}, {conn[1]}, {conn[2]}, {conn[3]}\n")
            plate_eids.append(eid)
            eid += 1

        f.write("*ELSET,ELSET=specimen\n")
        write_ids(f, spec_eids)
        f.write("*ELSET,ELSET=plate\n")
        write_ids(f, plate_eids)

        for name, ids in [
            ("plate_all", plate_all),
            ("plate_contact", plate_contact),
            ("plate_noncontact", plate_noncontact),
            ("spec_contact", spec_contact),
            ("spec_bot", spec_bot),
        ]:
            f.write(f"*NSET,NSET={name}\n")
            write_ids(f, ids)

        # soft specimen, stiff plate; friction angle 0 to reduce tangential path
        mat_block(f, "specimen", RHO_SPEC, E_SPEC, NU_SPEC, 1.0e7, 1.0e7, 0.0)
        mat_block(f, "plate", RHO_PLATE, E_PLATE, NU_PLATE, 1.5e11, 1.5e11, 0.0)

        f.write("*GravitAcc\n0,0,0,\n")
        # specimen bottom support
        f.write("*FixBoundary=spec_bot\n1,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=spec_bot\n2,0,-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=spec_bot\n3,0,-1,-2,-3,-4,-5,\n")
        # plate prescribed motion (SENDB load_head style: whole pad NSET)
        f.write("*FixBoundary=plate_all\n1,0,-1,-2,-3,-4,-5,\n")
        f.write(f"*FixBoundary=plate_all\n2,{-V_LOAD:g},-1,-2,-3,-4,-5,\n")
        f.write("*FixBoundary=plate_all\n3,0,-1,-2,-3,-4,-5,\n")

        for name in (
            "plate_all",
            "plate_contact",
            "plate_noncontact",
            "spec_contact",
            "spec_bot",
        ):
            f.write(f"*MonitorNode={name}\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{MON_FREQ}\n")
        f.write("*DampNode\n2,0,0.7,\n")
        f.write("*CalulationType\n1\n")
        f.write("*TotalOrIncrementMethod\n1\n")
        f.write("*NumTHMpStep\n0,0,1\n")
        f.write("*DectionContactForce\n1\n")
        f.write("*ContactDetectionAlgorithm\n24\n")
        f.write("*FullContact\n1\n")
        f.write("*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,\n")
        f.write("*OutRestoreFileFrequency\n100000000\n")
        f.write("*OutResultFileFrequency\n25000\n")
        f.write("*OutPostFormat\nvtk\n")
        f.write("*OutContinuumStresFileFrequency\n25000\n")
        f.write("*UpdateConsoleResultFrequency\n1000\n")
        f.write("*TimeStepSize\n1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,\n")
        f.write(f"*Begin\n*step {N_STEP}\n*End\n")

    print("WROTE", inp)
    print("META", meta)
    print(
        f"nodes={len(nodes)} spec_tets={len(spec_elems)} plate_tets={len(plate_elems)} "
        f"plate_all/contact={len(plate_all)}/{len(plate_contact)} "
        f"spec_contact/bot={len(spec_contact)}/{len(spec_bot)}"
    )
    return inp


def main():
    msh, y_plate0 = mesh()
    nodes, phys_names, elems_by_phys = parse_msh2(msh)
    build_inp(nodes, phys_names, elems_by_phys, y_plate0)


if __name__ == "__main__":
    main()
