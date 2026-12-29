from pathlib import Path

SRC = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_press_vp0025_hold.inp")
VTK = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\out-disc_cutter_roll_dem_press_vp0025_hold"
    r"\disc_cutter_roll_dem_press_vp0025_hold-dem-particles-20000.vtk"
)
DST = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_cut_vp0025.inp")
# Original type-4 center (-0.076992957, 0.279, 0), shifted with the cutter
# to the penetrated pose tip (0.055, 0.071).
CX = -0.076992957 + 0.13354500528
CY = 0.279 + 0.00799442388
TYPE4 = f"4,-13.888889,{CX:.11g},{CY:.11g},0,3,-1,3,"


def load_particles():
    lines = VTK.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, line in enumerate(lines) if line.startswith("POINTS"))
    n = int(lines[i].split()[1])
    xyz = [tuple(map(float, lines[i + 1 + a].split()[:3])) for a in range(n)]
    j = next(k for k, line in enumerate(lines) if line.startswith("VECTORS velocity"))
    vel = [tuple(map(float, lines[j + 1 + a].split()[:3])) for a in range(n)]
    return xyz, vel


def main():
    xyz, vel = load_particles()
    bottom = {a for a, p in enumerate(xyz) if abs(p[1] - 0.0011) < 1e-5}
    in_nodes = False
    skipping_particles = False
    next_is_vtk_freq = False
    skip_cutter_data = False
    wrote_type4 = False
    npart = 0
    nfix = 0
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open(
        "w", encoding="utf-8", newline="\n"
    ) as dst:
        dst.write(
            "// Pure DEM cut from vp=0.025 hold-end state. "
            "Another bond reconstruction. vx=+3, omega=-13.888889, 100000 steps.\n"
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
                dst.write("200\n")
                next_is_vtk_freq = False
                continue
            if line.startswith("*OutResultFileFrequency"):
                dst.write(line)
                next_is_vtk_freq = True
                continue
            if skip_cutter_data:
                skip_cutter_data = False
                continue
            if line.startswith("*FixBoundary=cutter"):
                if not wrote_type4:
                    dst.write("*FixBoundary=cutter\n")
                    dst.write(TYPE4 + "\n")
                    wrote_type4 = True
                skip_cutter_data = True
                continue
            if line.startswith("*step"):
                dst.write("*step 100000\n")
                continue
            dst.write(line)
    print("particles", npart, "fixed", nfix, "type4", TYPE4, "wrote", wrote_type4)


if __name__ == "__main__":
    main()
