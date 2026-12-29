#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Gmsh msh2 (ASCII) → FemDem-style *NODE/*ELEMENT/*ELSET/*NSET mesh block.

Default mapping for brazil_symbiotic.geo Physical Volumes:
  1 fem_right, 2 dem_strip, 3 fem_left, 4 plate_bot, 5 plate_top

Usage:
  python msh2_to_femdem_inp.py geo/brazil_symbiotic.msh -o geo/brazil_symbiotic_mesh.inp
  python msh2_to_femdem_inp.py geo/brazil_symbiotic.msh \\
      --skeleton brazil_symbiotic_skeleton.inp -o brazil_symbiotic.inp
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path

# Gmsh element type 4 = 4-node tet
TET4 = 4

DEFAULT_PHYS = {
    1: "fem_right",
    2: "dem_strip",
    3: "fem_left",
    4: "plate_bot",
    5: "plate_top",
}


def parse_msh2(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes = {}
    phys_names = {}  # dim,tag -> name  we only need volume tags
    elems_by_phys = defaultdict(list)  # phys -> list of (n1,n2,n3,n4)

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
                # dim tag "name"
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
                nid = int(parts[0])
                nodes[nid] = (float(parts[1]), float(parts[2]), float(parts[3]))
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
                if etype == TET4 and ntags >= 1:
                    phys = tags[0]
                    if len(conn) == 4:
                        elems_by_phys[phys].append(tuple(conn))
                i += 1
            continue
        i += 1

    return nodes, phys_names, elems_by_phys


def write_id_rows(f, ids, width=10):
    """Write id lists; every line ends with trailing comma (FemDem style)."""
    ids = list(ids)
    if not ids:
        return
    for k in range(0, len(ids), width):
        chunk = ids[k : k + width]
        f.write(", ".join(str(x) for x in chunk))
        f.write(",\n")


def write_mesh_block(f, nodes, phys_names, elems_by_phys, phys_map=None):
    phys_map = phys_map or dict(DEFAULT_PHYS)
    # Prefer names from msh PhysicalNames when present
    for tag, name in phys_names.items():
        phys_map[tag] = name

    ordered_tags = sorted(phys_map.keys())
    # Only tags that have tets
    ordered_tags = [t for t in ordered_tags if elems_by_phys.get(t)]

    f.write("// Auto-generated mesh from Gmsh msh2 (tet4 only)\n")
    f.write("*NODE\n")
    for nid in sorted(nodes.keys()):
        x, y, z = nodes[nid]
        f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

    # Global element renumber 1..N in physical-tag order.
    # FemDem assigns materials by ELSET name on *ELEMENT line — use
    # material/region names directly (not Volume1..N).
    eid = 1
    elsets = {}  # name -> [eids]
    nsets = {}  # name -> set(nids)

    for tag in ordered_tags:
        name = phys_map[tag]
        tets = elems_by_phys[tag]
        f.write(f"*ELEMENT, type=C3D4, ELSET={name}\n")
        ids = []
        nids = set()
        for conn in tets:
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

    return {
        "n_nodes": len(nodes),
        "n_elems": eid - 1,
        "elsets": {k: len(v) for k, v in elsets.items()},
    }


def extract_skeleton_keywords(skeleton_text: str) -> str:
    """Keep from first *Material= onward; strip blank lines before it."""
    lines = skeleton_text.splitlines()
    start = None
    for i, line in enumerate(lines):
        if line.startswith("*Material="):
            start = i
            break
    if start is None:
        raise SystemExit("skeleton: no *Material= found")
    # Drop comment-only preamble; keep keyword body as-is but ensure
    # no // block between NSET and Material (mesh writer ends, then Material).
    body = []
    for line in lines[start:]:
        # skip pure section banners that are only comments between keywords? keep
        body.append(line)
    return "\n".join(body) + "\n"


def main():
    ap = argparse.ArgumentParser(description="Gmsh msh2 → FemDem mesh inp")
    ap.add_argument("msh", type=Path, help="input .msh (msh2 ascii)")
    ap.add_argument("-o", "--output", type=Path, required=True, help="output .inp")
    ap.add_argument(
        "--skeleton",
        type=Path,
        default=None,
        help="optional keyword skeleton to append after mesh",
    )
    args = ap.parse_args()

    nodes, phys_names, elems_by_phys = parse_msh2(args.msh)
    if not nodes:
        raise SystemExit("no nodes parsed")
    if not elems_by_phys:
        raise SystemExit("no tet4 elements with physical tags parsed")

    args.output.parent.mkdir(parents=True, exist_ok=True)

    if args.skeleton:
        skel = args.skeleton.read_text(encoding="utf-8", errors="replace")
        kw = extract_skeleton_keywords(skel)
        with args.output.open("w", encoding="utf-8", newline="\n") as f:
            f.write(
                "// FemDem brazil symbiotic — mesh+keywords\n"
                f"// source msh: {args.msh.as_posix()}\n"
                f"// skeleton: {args.skeleton.as_posix()}\n"
            )
            stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)
            f.write("\n")
            f.write(kw)
    else:
        with args.output.open("w", encoding="utf-8", newline="\n") as f:
            stats = write_mesh_block(f, nodes, phys_names, elems_by_phys)

    print(
        f"OK → {args.output}\n"
        f"  nodes={stats['n_nodes']} elems={stats['n_elems']} "
        f"elsets={stats['elsets']}"
    )


if __name__ == "__main__":
    main()
