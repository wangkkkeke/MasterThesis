from pathlib import Path

SRC = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_press_vp0025.inp")
VTK = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\out-disc_cutter_roll_dem_press_vp0025"
    r"\disc_cutter_roll_dem_press_vp0025-dem-particles-670000.vtk"
)
DST = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_press_vp0025_hold.inp")
DY = -0.0067


def load_particles():
    lines = VTK.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    xyz = [tuple(map(float, lines[i + 1 + a].split()[:3])) for a in range(n)]
    j = next(k for k, line in enumerate(lines) if line.startswith("VECTORS velocity"))
    vel = [tuple(map(float, lines[j + 1 + a].split()[:3])) for a in range(n)]
    return xyz, vel


def cutter_nodes():
    nodes = set()
    in_vol2 = False
    with SRC.open(encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("*ELEMENT, type=C3D4, ELSET=Volume2"):
                in_vol2 = True
                continue
            if in_vol2:
                if line.startswith("*"):
                    break
                parts = [p.strip() for p in line.split(",")]
                if len(parts) >= 5 and all(p.lstrip("-").isdigit() for p in parts[:5]):
                    nodes.update(int(p) for p in parts[1:5])
    return nodes


def main():
    xyz, vel = load_particles()
    bottom = {a for a, p in enumerate(xyz) if abs(p[1] - 0.0011) < 1e-6}
    cutter = cutter_nodes()
    in_nodes = False
    skipping_particles = False
    next_is_vtk_freq = False
    nshift = 0
    npart = 0
    nfix = 0
    tip = None
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open(
        "w", encoding="utf-8", newline="\n"
    ) as dst:
        dst.write(
            "// STATE RECONSTRUCTION hold, not a continuation. "
            "particles from vp=0.025 step 670000, cutter fixed tip y=0.0710, 20000 steps\n"
        )
        first = True
        for line in src:
            if first:
                first = False
                if line.startswith("//"):
                    continue
            if line.startswith("*NODE"):
                in_nodes = True
                dst.write(line)
                continue
            if in_nodes and line.startswith("*"):
                in_nodes = False
            if in_nodes:
                parts = [p.strip() for p in line.split(",")]
                if len(parts) == 4:
                    nid = int(parts[0])
                    if nid in cutter:
                        y = float(parts[2]) + DY
                        dst.write(f"{nid}, {parts[1]}, {y:.12g}, {parts[3]}\n")
                        nshift += 1
                        if nid == 8739:
                            tip = (float(parts[1]), y, float(parts[3]))
                        continue
                dst.write(line)
                continue
            if line.startswith("*ParticleElement"):
                dst.write(line)
                skipping_particles = True
                for a, (p, v) in enumerate(zip(xyz, vel)):
                    ifix = 1 if a in bottom else 0
                    vx, vy, vz = (0.0, 0.0, 0.0) if ifix == 1 else v
                    dst.write(
                        f"{p[0]:.10g},{p[1]:.10g},{p[2]:.10g},0.0028,0,"
                        f"{vx:.10g},{vy:.10g},{vz:.10g},{ifix},-9,\n"
                    )
                    npart += 1
                    nfix += ifix
                continue
            if skipping_particles:
                if line.startswith("*"):
                    skipping_particles = False
                else:
                    continue
            if next_is_vtk_freq:
                dst.write("5000\n")
                next_is_vtk_freq = False
                continue
            if line.startswith("*OutResultFileFrequency"):
                dst.write(line)
                next_is_vtk_freq = True
                continue
            if line.strip() == "2,-0.025,-1,-2,-3,-4,-5,":
                dst.write("2,0,-1,-2,-3,-4,-5,\n")
                continue
            if line.startswith("*step"):
                dst.write("*step 20000\n")
                continue
            dst.write(line)
    print("shift", nshift, "particles", npart, "fixed", nfix, "tip", tip)


if __name__ == "__main__":
    main()
