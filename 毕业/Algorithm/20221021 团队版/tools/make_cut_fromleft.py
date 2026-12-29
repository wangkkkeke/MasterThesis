# 由完整试样纯 DEM（disc_cutter_roll_dem_100000.inp）另写一份：
# 刀尖保持 y=0.071，水平移到试样左端面 x=0，只向右切。不改源文件。
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "disc_cutter_roll_dem_100000.inp"
DST = ROOT / "disc_cutter_roll_dem_leftcut.inp"
CX0 = -0.076992957


def load_cutter_nodes(path: Path) -> set[int]:
    ids: set[int] = set()
    on = False
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*NSET,NSET=cutter"):
                on = True
                continue
            if on:
                if line.startswith("*"):
                    break
                for part in line.replace(",", " ").split():
                    if part.lstrip("-").isdigit():
                        ids.add(int(part))
    if not ids:
        raise SystemExit("未读到 cutter 节点集")
    return ids


def tip_shift(path: Path, cutter: set[int]) -> float:
    tip_y = 1e9
    tip_x = 0.0
    in_nodes = False
    with path.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*NODE"):
                in_nodes = True
                continue
            if in_nodes and line.startswith("*"):
                break
            if not (in_nodes and line[:1].isdigit()):
                continue
            nid = int(line.split(",", 1)[0])
            if nid not in cutter:
                continue
            x = float(line.split(",")[1])
            y = float(line.split(",")[2])
            if y < tip_y:
                tip_y = y
                tip_x = x
    if abs(tip_y - 0.071) > 1e-6:
        raise SystemExit(f"源文件刀尖 y={tip_y} 不是 0.071")
    return -tip_x


def main() -> None:
    cutter = load_cutter_nodes(SRC)
    dx = tip_shift(SRC, cutter)
    cx = CX0 + dx
    shifted = 0
    tip_y = 1e9
    tip_xs: list[float] = []
    rock_xmin = 1e9
    in_nodes = False
    pending_type = False
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open("w", encoding="utf-8", newline="\n") as dst:
        first = True
        for raw in src:
            line = raw.rstrip("\r\n")
            if first:
                dst.write(
                    "// pure DEM left cut: intact specimen x=0-0.24, tip starts at x=0 y=0.071, "
                    "vx=+3, omega=-13.888889, no penetration stage. CalulationType 1.\n"
                )
                first = False
                if line.startswith("//"):
                    continue
            if line.startswith("*NODE"):
                in_nodes = True
                dst.write(line + "\n")
                continue
            if in_nodes and line.startswith("*"):
                in_nodes = False
            if line.startswith("4,-13.888889,-0.076992957,0.28699442388,0,3,-1,3,"):
                dst.write(f"4,-13.888889,{cx:.12g},0.28699442388,0,3,-1,3,\n")
                continue
            if in_nodes and line[:1].isdigit() and line.count(",") >= 3:
                nid_s, rest = line.split(",", 1)
                nid = int(nid_s)
                if nid in cutter:
                    parts = line.split(",")
                    x = float(parts[1]) + dx
                    y = float(parts[2])
                    parts[1] = f" {x:.12g}"
                    dst.write(",".join(parts).rstrip() + "\n")
                    shifted += 1
                    if y < tip_y - 1e-9:
                        tip_y = y
                        tip_xs = [x]
                    elif abs(y - tip_y) <= 1e-9:
                        tip_xs.append(x)
                    continue
                y = float(line.split(",")[2])
                if y > 0.03:
                    rock_xmin = min(rock_xmin, float(line.split(",")[1]))
            dst.write(line + "\n")
    if shifted != len(cutter):
        raise SystemExit(f"刀圈节点只平移了 {shifted}/{len(cutter)}")
    if abs(tip_y - 0.071) > 1e-6:
        raise SystemExit(f"刀尖 y={tip_y} 不是 0.071")
    if min(tip_xs) < -1e-8 or max(tip_xs) > 1e-4:
        raise SystemExit(f"刀尖 x 不在试样左端: {min(tip_xs)} .. {max(tip_xs)}")
    print(f"wrote {DST.name}: cutter nodes {shifted}, center x {cx:.8f}, tip y {tip_y:.6f}, tip x {min(tip_xs):.6g} .. {max(tip_xs):.6g}")
    print(f"rock surface node xmin {rock_xmin:.6g}")


if __name__ == "__main__":
    main()
