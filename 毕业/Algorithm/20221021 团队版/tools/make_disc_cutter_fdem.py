# 由 disc_cutter_roll.inp 生成共生与纯 DEM 滚刀算例。不修改源文件。
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "disc_cutter_roll.inp"
SYM = ROOT / "disc_cutter_roll_sym.inp"
DEM = ROOT / "disc_cutter_roll_dem.inp"

DY = 0.00799442388
Y_OVERLAP = 0.025
Y_CORE = 0.035
X_MAX = 0.24
TIP_Y = 0.071

ROCK_MAT = [
    "11,2300,8e+09,0.25,4e+10,4e+10,30,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,",
    "-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
    "13,5.3333333e+09,3.2e+09,5000000,32,5,1000000,0.00125,0.005,0.99,-10,-11,-12,-13,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,",
]


def dem_line(v):
    tail = ",".join(str(-i) for i in range(13, 40))
    line = (
        f"3,2300,{v},-3,0.0056,3.2e7,-6,1.6e7,0.577,-9,0.2,5e6,0.2,{tail},"
    )
    if len(line.rstrip(",").split(",")) != 40:
        raise SystemExit(f"DEM 列数不是 40: {line}")
    return line


def parse_ids(path, start_token):
    ids = []
    on = False
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(start_token):
                on = True
                continue
            if on:
                if line.startswith("*"):
                    break
                for part in line.replace(",", " ").split():
                    if part.lstrip("-").isdigit():
                        ids.append(int(part))
    return ids


def load_mesh(path):
    nodes = {}
    elems = {}
    mode = None
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("*NODE"):
                mode = "node"
                continue
            if line.startswith("*ELEMENT"):
                mode = "elem"
                continue
            if line.startswith("*ELSET") or line.startswith("*NSET") or line.startswith("*Material"):
                break
            if mode == "node":
                if not line[:1].isdigit():
                    continue
                parts = line.split(",")
                if len(parts) < 4:
                    continue
                nodes[int(parts[0])] = (parts[1].strip(), parts[2].strip(), parts[3].strip())
            elif mode == "elem":
                if not line[:1].isdigit():
                    continue
                parts = line.split(",")
                if len(parts) < 5:
                    continue
                elems[int(parts[0])] = tuple(int(p) for p in parts[1:5])
    return nodes, elems


def classify(nodes, elems, rock_ids):
    fem_base, overlap, dem_core = [], [], []
    missing = 0
    for eid in rock_ids:
        conn = elems.get(eid)
        if conn is None:
            missing += 1
            continue
        ys = []
        xs = []
        for nid in conn:
            xs.append(float(nodes[nid][0]))
            ys.append(float(nodes[nid][1]))
        xc = sum(xs) / 4.0
        yc = sum(ys) / 4.0
        if xc > X_MAX:
            continue
        if yc < Y_OVERLAP:
            fem_base.append(eid)
        elif yc < Y_CORE:
            overlap.append(eid)
        else:
            dem_core.append(eid)
    if missing:
        raise SystemExit(f"岩石单元缺少连接: {missing}")
    return fem_base, overlap, dem_core


def write_set(fh, keyword, name, ids):
    fh.write(f"*{keyword},{keyword}={name}\n")
    for i in range(0, len(ids), 10):
        chunk = ids[i:i + 10]
        fh.write("".join(f"{e}, " for e in chunk) + "\n")


def write_elset(fh, name, ids):
    write_set(fh, "ELSET", name, ids)


def write_nset(fh, name, ids):
    write_set(fh, "NSET", name, ids)


def nodes_of(elems, eids):
    found = set()
    for eid in eids:
        found.update(elems[eid])
    return sorted(found)


def write_mat(fh, name):
    fh.write(f"*Material={name}\n")
    for row in ROCK_MAT:
        fh.write(row + "\n")


def shift_node_line(line):
    parts = line.split(",")
    y = float(parts[2]) + DY
    ytxt = f"{y:.12f}".rstrip("0").rstrip(".")
    parts[2] = " " + ytxt
    return ",".join(parts).rstrip() + "\n"


def generate(path, kind, cutter_nodes, groups, nstep, vtk_every, mon_every, restore_every):
    sph_name = "dem_core" if kind == "sym" else "rock_dem"
    v = "2.0" if kind == "sym" else "1.0"
    dropped = groups["dropped"]
    note = (
        "// symbiotic x=0-0.24: excavate dem_core; overlap y=0.025-0.035; fem_base y<0.025; tip y=0.071\n"
        if kind == "sym"
        else "// pure DEM x=0-0.24: excavate rock_dem; tip y=0.071\n"
    )
    skip_rock_elset = False
    skip_mat_lines = 0
    pending_cpu_type = False
    pending_num = None
    pending_damage = False
    in_nodes = False
    with SRC.open("r", encoding="utf-8", errors="ignore") as src, path.open("w", encoding="utf-8", newline="\n") as out:
        first = True
        for raw in src:
            line = raw.rstrip("\r\n")
            if first:
                out.write(note)
                first = False
            if skip_rock_elset:
                if line.startswith("*"):
                    skip_rock_elset = False
                else:
                    continue
            if skip_mat_lines:
                skip_mat_lines -= 1
                continue
            if line.startswith("*ELSET,ELSET=rock"):
                if kind == "sym":
                    write_elset(out, "fem_base", groups["fem_base"])
                    write_elset(out, "overlap", groups["overlap"])
                    write_elset(out, "dem_core", groups["dem_core"])
                    write_nset(out, "dem_core", groups["dem_core_nodes"])
                else:
                    write_elset(out, "rock_dem", groups["rock"])
                    write_nset(out, "rock_dem", groups["rock_nodes"])
                skip_rock_elset = True
                continue
            if line.startswith("*Material=rock"):
                if kind == "sym":
                    write_mat(out, "fem_base")
                    write_mat(out, "overlap")
                    write_mat(out, "dem_core")
                    out.write(f"*MaterialSph=dem_core\n{dem_line(v)}\n")
                else:
                    write_mat(out, "rock_dem")
                    out.write(f"*MaterialSph=rock_dem\n{dem_line(v)}\n")
                skip_mat_lines = 3
                continue
            if line.startswith("*FixBoundary=cutter"):
                out.write(line + "\n")
                continue
            if line.startswith("4,-13.888889,-0.076992957,0.279,0,3,-1,3,"):
                out.write("4,-13.888889,-0.076992957,0.28699442388,0,3,-1,3,\n")
                continue
            if pending_cpu_type:
                pending_cpu_type = False
                if line.strip() == "11":
                    out.write("1\n")
                    continue
            if line.startswith("*CalulationType"):
                pending_cpu_type = True
                out.write(line + "\n")
                continue
            if line.startswith("*OutResultFileFrequency"):
                pending_num = ("vtk", vtk_every)
                out.write(line + "\n")
                continue
            if line.startswith("*OutRestoreFileFrequency"):
                pending_num = ("restore", restore_every)
                out.write(line + "\n")
                continue
            if line.startswith("*UpdateMonitorDataFrequency"):
                pending_num = ("mon", mon_every)
                out.write(line + "\n")
                continue
            if pending_num is not None:
                kind_num, value = pending_num
                pending_num = None
                if line.strip().lstrip("-").replace(".", "", 1).isdigit() or line.strip().replace("e", "").replace("E", "").replace("+", "").replace("-", "").replace(".", "").isdigit():
                    out.write(f"{value}\n")
                    continue
            if line.startswith("*solve"):
                out.write(f"*step {nstep}\n")
                continue
            if line.startswith("*NODE"):
                in_nodes = True
                out.write(line + "\n")
                continue
            if line.startswith("*ELEMENT"):
                in_nodes = False
            if line.startswith("*DamageCriticalValue"):
                pending_damage = True
                out.write(line + "\n")
                continue
            if pending_damage:
                pending_damage = False
                out.write("2\n")
                continue
            if line.startswith("*Begin"):
                out.write(line + "\n")
                out.write(f"*excavate {sph_name}\n")
                continue
            if line[:1].isdigit() and "," in line:
                cols = line.split(",")
                eid_cols = [c.strip() for c in cols if c.strip() != ""]
                if len(eid_cols) == 5 and all(c.lstrip("-").isdigit() for c in eid_cols):
                    if int(eid_cols[0]) in dropped:
                        continue
                head = line.split(",", 1)[0]
                if in_nodes and head.isdigit() and int(head) in cutter_nodes and line.count(",") >= 3:
                    out.write(shift_node_line(line))
                    continue
            out.write(line + "\n")


def centroid_bounds(nodes, elems, ids, axis):
    vmin = 1e9
    vmax = -1e9
    for eid in ids:
        vals = [float(nodes[n][axis]) for n in elems[eid]]
        vc = sum(vals) / 4.0
        vmin = min(vmin, vc)
        vmax = max(vmax, vc)
    return vmin, vmax


def main():
    import sys
    nstep = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    vtk_every = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
    mon_every = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    restore_every = int(sys.argv[4]) if len(sys.argv) > 4 else 100000000
    sym = ROOT / f"disc_cutter_roll_sym_{nstep}.inp"
    dem = ROOT / f"disc_cutter_roll_dem_{nstep}.inp"
    print("读取网格")
    nodes, elems = load_mesh(SRC)
    rock_ids = parse_ids(SRC, "*ELSET,ELSET=rock")
    cutter_nodes = set(parse_ids(SRC, "*NSET,NSET=cutter"))
    rock_nodes = set()
    for eid in rock_ids:
        rock_nodes.update(elems[eid])
    shared = rock_nodes & cutter_nodes
    if shared:
        raise SystemExit(f"刀圈节点与岩石共用 {len(shared)} 个节点，停止")
    fem_base, overlap, dem_core = classify(nodes, elems, rock_ids)
    kept = fem_base + overlap + dem_core
    groups = {
        "fem_base": fem_base,
        "overlap": overlap,
        "dem_core": dem_core,
        "dem_core_nodes": nodes_of(elems, dem_core),
        "rock": kept,
        "rock_nodes": nodes_of(elems, kept),
        "dropped": set(rock_ids) - set(kept),
    }
    print(
        f"kept {len(kept)} dropped {len(groups['dropped'])} fem_base {len(fem_base)} overlap {len(overlap)} dem_core {len(dem_core)}"
    )
    for name, ids, lo, hi in (
        ("fem_base", fem_base, None, Y_OVERLAP),
        ("overlap", overlap, Y_OVERLAP, Y_CORE),
        ("dem_core", dem_core, Y_CORE, None),
    ):
        ymin, ymax = centroid_bounds(nodes, elems, ids, 1)
        xmin, xmax = centroid_bounds(nodes, elems, ids, 0)
        print(f"{name} yc {ymin:.6f} .. {ymax:.6f} xc {xmin:.6f} .. {xmax:.6f}")
        if lo is not None and ymin < lo - 1e-12:
            raise SystemExit(f"{name} 低于下界")
        if hi is not None and ymax >= hi + 1e-12:
            raise SystemExit(f"{name} 高于上界")
        if xmax > X_MAX + 1e-9:
            raise SystemExit(f"{name} 超过 x={X_MAX}")
    print("写出共生模型", sym.name)
    generate(sym, "sym", cutter_nodes, groups, nstep, vtk_every, mon_every, restore_every)
    print("写出纯 DEM", dem.name)
    generate(dem, "dem", cutter_nodes, groups, nstep, vtk_every, mon_every, restore_every)
    verify(cutter_nodes, nodes, sym, dem)
    print("完成", nstep, "vtk", vtk_every, "monitor", mon_every, "restore", restore_every)


def verify(cutter_nodes, src_nodes, sym, dem):
    for path, excav, v in (
        (sym, "*excavate dem_core", "3,2300,2.0,"),
        (dem, "*excavate rock_dem", "3,2300,1.0,"),
    ):
        text_hits = {excav: 0, v: 0, "vtk": 0, "*FixBoundary=rock_bottom": 0, "0.28699442388": 0}
        ymin = 1e9
        rock_same = None
        with path.open("r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                for key in text_hits:
                    if key in line:
                        text_hits[key] += 1
                if line[:1].isdigit() and "," in line:
                    cols = [c.strip() for c in line.split(",") if c.strip() != ""]
                    if len(cols) == 4 and cols[0].isdigit() and "." in cols[2]:
                        nid = int(cols[0])
                        if nid in cutter_nodes:
                            ymin = min(ymin, float(cols[2]))
                        elif rock_same is None and nid not in cutter_nodes:
                            rock_same = (nid, cols[1], cols[2], cols[3])
        if abs(ymin - TIP_Y) > 1e-8:
            raise SystemExit(f"{path.name} 刀尖 y={ymin} 不是 {TIP_Y}")
        if rock_same is not None:
            nid = rock_same[0]
            src = src_nodes[nid]
            if (rock_same[1], rock_same[2], rock_same[3]) != src:
                raise SystemExit(f"{path.name} 岩石节点 {nid} 被移动")
        for key, n in text_hits.items():
            if n < 1:
                raise SystemExit(f"{path.name} 缺少 {key}")
        print(path.name, "tip_y", ymin, text_hits)


if __name__ == "__main__":
    main()
