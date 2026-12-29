# 冻结分区 A 的共生初始化检查。不修改源算例。
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_disc_cutter_fdem import (  # noqa: E402
    SRC,
    dem_line,
    load_mesh,
    nodes_of,
    parse_ids,
    write_elset,
    write_mat,
    write_nset,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "disc_cutter_roll_sym_one.inp"
X_MAX = 0.24
Y_CORE = 0.0225
Y_OV = 0.0125
Z_CORE = 0.020
Z_OV = 0.030
DX = 0.13354500528
DY = 0.01469442388
CX = -0.076992957 + DX
CY = 0.279 + DY


def classify(nodes, elems, rock_ids):
    fem, overlap, core, dropped = [], [], [], []
    for eid in rock_ids:
        conn = elems.get(eid)
        if conn is None:
            raise SystemExit(f"缺少单元 {eid}")
        xs, ys, zs = [], [], []
        for nid in conn:
            x, y, z = (float(v) for v in nodes[nid])
            xs.append(x)
            ys.append(y)
            zs.append(z)
        xc, yc, zc = sum(xs) / 4, sum(ys) / 4, sum(zs) / 4
        if xc > X_MAX:
            dropped.append(eid)
            continue
        az = abs(zc)
        if yc >= Y_CORE and az <= Z_CORE:
            core.append(eid)
        elif yc >= Y_OV and az <= Z_OV:
            overlap.append(eid)
        else:
            fem.append(eid)
    return fem, overlap, core, dropped


def shift_cutter(line):
    parts = line.split(",")
    x = float(parts[1]) + DX
    y = float(parts[2]) + DY
    parts[1] = f" {x:.12g}"
    parts[2] = f" {y:.12g}"
    return ",".join(parts).rstrip() + "\n"


def generate(groups, cutter_nodes, nstep):
    dropped = set(groups["dropped"])
    note = (
        "// sym one lattice: MaterialSph once on dem_zone=core+overlap, "
        "excavate dem_core only, cutter fixed, step %d\n" % nstep
    )
    skip_rock_elset = False
    skip_mat_lines = 0
    pending_cpu = False
    pending_num = None
    pending_damage = False
    in_nodes = False
    with SRC.open(encoding="utf-8", errors="ignore") as src, OUT.open("w", encoding="utf-8", newline="\n") as out:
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
                write_elset(out, "fem_base", groups["fem"])
                write_elset(out, "overlap", groups["overlap"])
                write_elset(out, "dem_core", groups["core"])
                write_elset(out, "dem_zone", groups["zone"])
                write_nset(out, "dem_zone", groups["zone_nodes"])
                write_nset(out, "dem_core", groups["core_nodes"])
                skip_rock_elset = True
                continue
            if line.startswith("*Material=rock"):
                write_mat(out, "fem_base")
                write_mat(out, "overlap")
                write_mat(out, "dem_core")
                out.write(f"*MaterialSph=dem_zone\n{dem_line('2.0')}\n")
                skip_mat_lines = 3
                continue
            if line.startswith("4,-13.888889,-0.076992957,0.279,0,3,-1,3,"):
                out.write(f"4,0,{CX:.11g},{CY:.11g},0,0,-1,3,\n")
                continue
            if pending_cpu:
                pending_cpu = False
                if line.strip() == "11":
                    out.write("1\n")
                    continue
            if line.startswith("*CalulationType"):
                pending_cpu = True
                out.write(line + "\n")
                continue
            if line.startswith("*OutResultFileFrequency"):
                pending_num = 1 if nstep <= 1 else nstep
                out.write(line + "\n")
                continue
            if line.startswith("*UpdateMonitorDataFrequency"):
                pending_num = 1
                out.write(line + "\n")
                continue
            if line.startswith("*UpdateConsoleResultFrequency"):
                pending_num = nstep
                out.write(line + "\n")
                continue
            if pending_num is not None:
                value = pending_num
                pending_num = None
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
                out.write("*excavate dem_core\n")
                continue
            if line[:1].isdigit() and "," in line:
                cols = [c.strip() for c in line.split(",") if c.strip() != ""]
                if len(cols) == 5 and all(c.lstrip("-").isdigit() for c in cols):
                    if int(cols[0]) in dropped:
                        continue
                head = line.split(",", 1)[0]
                if in_nodes and head.isdigit() and int(head) in cutter_nodes and line.count(",") >= 3:
                    out.write(shift_cutter(line))
                    continue
            out.write(line + "\n")


def tet_volume(nodes, conn):
    p = [tuple(map(float, nodes[n])) for n in conn]
    ax, ay, az = (p[1][i] - p[0][i] for i in range(3))
    bx, by, bz = (p[2][i] - p[0][i] for i in range(3))
    cx, cy, cz = (p[3][i] - p[0][i] for i in range(3))
    return abs(ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)) / 6.0


def bounds(nodes, elems, ids):
    xs, ys, zs = [], [], []
    vol = 0.0
    for eid in ids:
        conn = elems[eid]
        vol += tet_volume(nodes, conn)
        for n in conn:
            x, y, z = map(float, nodes[n])
            xs.append(x)
            ys.append(y)
            zs.append(z)
    return vol, (min(xs), max(xs), min(ys), max(ys), min(zs), max(zs))


def main():
    nodes, elems = load_mesh(SRC)
    rock_ids = parse_ids(SRC, "*ELSET,ELSET=rock")
    cutter_nodes = set(parse_ids(SRC, "*NSET,NSET=cutter"))
    fem, overlap, core, dropped = classify(nodes, elems, rock_ids)
    all_ids = fem + overlap + core
    if len(all_ids) != len(set(all_ids)):
        raise SystemExit("分类有重复单元")
    if set(all_ids) | set(dropped) != set(rock_ids):
        raise SystemExit("分类没有覆盖全部岩石单元")
    zone = core + overlap
    groups = {
        "fem": fem,
        "overlap": overlap,
        "core": core,
        "zone": zone,
        "dropped": dropped,
        "zone_nodes": nodes_of(elems, zone),
        "core_nodes": nodes_of(elems, core),
    }
    print(f"fem {len(fem)} overlap {len(overlap)} core {len(core)} dropped {len(dropped)}")
    for name, ids in (("fem", fem), ("overlap", overlap), ("core", core)):
        vol, bb = bounds(nodes, elems, ids)
        print(name, "V", vol, "bb", bb, "mass", vol * 2300)
    nstep = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    generate(groups, cutter_nodes, nstep)
    text = OUT.read_text(encoding="utf-8", errors="ignore")
    print("MaterialSph", text.count("*MaterialSph="), "excavate dem_core", text.count("*excavate dem_core"), "excavate overlap", text.count("*excavate overlap"))
    if text.count("*MaterialSph=") != 1 or "*excavate overlap" in text:
        raise SystemExit("颗粒生成或开挖不符合一套点阵")
    print("wrote", OUT.name, "step", nstep)


if __name__ == "__main__":
    main()
