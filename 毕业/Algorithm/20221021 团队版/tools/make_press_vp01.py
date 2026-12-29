from pathlib import Path

SRC = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_press_vp02.inp")
DST = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\disc_cutter_roll_dem_press_vp01.inp")


def main():
    next_is_vtk = False
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open(
        "w", encoding="utf-8", newline="\n"
    ) as dst:
        first = True
        for line in src:
            if first:
                first = False
                dst.write(
                    "// pure DEM press vp=0.1 m/s, bottom ifix=1, tip 0.0777->0.0710, 167500 steps\n"
                )
                if line.startswith("//"):
                    continue
            if next_is_vtk:
                dst.write("2500\n")
                next_is_vtk = False
                continue
            if line.startswith("*OutResultFileFrequency"):
                dst.write(line)
                next_is_vtk = True
                continue
            if line.strip() == "2,-0.2,-1,-2,-3,-4,-5,":
                dst.write("2,-0.1,-1,-2,-3,-4,-5,\n")
                continue
            if line.startswith("*step"):
                dst.write("*step 167500\n")
                continue
            dst.write(line)


if __name__ == "__main__":
    main()
