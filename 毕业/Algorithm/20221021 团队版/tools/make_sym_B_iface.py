# 路线 B：非重叠界面初始化。不修改源算例。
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
from make_sym_one_lattice import CX, CY, DX, DY, shift_cutter, tet_volume  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "disc_cutter_roll_sym_B.inp"
X_MAX = 0.24
Y_IFACE = 0.0125
Z_DEM = 0.020


def classify(nodes, elems, rock_ids):
    fem, dem, dropped = [], [], []
    for eid in rock_ids:
        conn = elems[eid]
        xs, ys, zs = [], [], []
        for nid in conn:
            x, y, z = (float(v) for v in nodes[nid])
            xs.append(x)
            ys.append(y)
            zs.append(z)
        xc, yc, zc = sum(xs) / 4, sum(ys) / 4, sum(zs) / 4
        if xc > X_MAX:
            dropped.append(eid)
        elif yc >= Y_IFACE and abs(zc) <= Z_DEM:
            dem.append(eid)
        else:
            fem.append(eid)
    return fem, dem, dropped


def generate(groups, cutter_nodes, nstep):
    dropped = set(groups["dropped"])
    note = (
        "// route B: no overlap. excavate dem_zone y>=0.0125 |z|<=0.020, "
        "one lattice, cutter fixed, step %d\n" % nstep
    )
    skip_rock = False
    skip_mat = 0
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
            if skip_rock:
                if line.startswith("*"):
                    skip_rock = False
                else:
                    continue
            if skip_mat:
                skip_mat -= 1
                continue
            if line.startswith("*ELSET,ELSET=rock"):
                write_elset(out, "fem_base", groups["fem"])
                write_elset(out, "dem_zone", groups["dem"])
                write_nset(out, "dem_zone", groups["dem_nodes"])
                skip_rock = True
                continue
            if line.startswith("*Material=rock"):
                write_mat(out, "fem_base")
                write_mat(out, "dem_zone")
                out.write(f"*MaterialSph=dem_zone\n{dem_line('2.0')}\n")
                skip_mat = 3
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
            if line.startswith("*OutResultFileFrequency") or line.startswith("*UpdateMonitorDataFrequency") or line.startswith("*UpdateConsoleResultFrequency"):
                pending_num = nstep
                out.write(line + "\n")
                continue
            if pending_num is not None:
                pending_num = None
                out.write(f"{nstep}\n")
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
                out.write("*excavate dem_zone\n")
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


def cen_box(nodes, elems, ids):
    xs, ys, zs, vol = [], [], [], 0.0
    for eid in ids:
        conn = elems[eid]
        vol += tet_volume(nodes, conn)
        c = [0.0, 0.0, 0.0]
        for n in conn:
            p = list(map(float, nodes[n]))
            for k in range(3):
                c[k] += p[k]
        xs.append(c[0] / 4)
        ys.append(c[1] / 4)
        zs.append(c[2] / 4)
    return vol, min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


def main():
    nodes, elems = load_mesh(SRC)
    rock_ids = parse_ids(SRC, "*ELSET,ELSET=rock")
    cutter_nodes = set(parse_ids(SRC, "*NSET,NSET=cutter"))
    fem, dem, dropped = classify(nodes, elems, rock_ids)
    if len(fem) + len(dem) != len(set(fem) | set(dem)):
        raise SystemExit("分类重复")
    if set(fem) | set(dem) | set(dropped) != set(rock_ids):
        raise SystemExit("分类未覆盖岩石")
    groups = {
        "fem": fem,
        "dem": dem,
        "dropped": dropped,
        "dem_nodes": nodes_of(elems, dem),
    }
    print(f"fem {len(fem)} dem {len(dem)} dropped {len(dropped)}")
    for name, ids in (("fem", fem), ("dem", dem)):
        vol, x0, x1, y0, y1, z0, z1 = cen_box(nodes, elems, ids)
        print(name, "n", len(ids), "V", vol, "mass", vol * 2300)
        print(" cen", x0, x1, y0, y1, z0, z1)
    nstep = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    generate(groups, cutter_nodes, nstep)
    text = OUT.read_text(encoding="utf-8", errors="ignore")
    if text.count("*MaterialSph=") != 1 or text.count("*excavate dem_zone") != 1:
        raise SystemExit("生成关键字数量不对")
    if "*excavate overlap" in text or "*MaterialSph=overlap" in text:
        raise SystemExit("仍有 overlap 集合")
    print("wrote", OUT.name, "step", nstep)


if __name__ == "__main__":
    main()
