from pathlib import Path

root = Path(__file__).resolve().parents[1]
src = (root / "disc_cutter_roll_dem_cut_vp0025.inp").read_text(encoding="utf-8").splitlines()
old = "3,2300,1.0,-3,0.0056,3.2e7,-6,1.6e7,0.577,-9,0.2,5e6,0.2,"
new = "3,2300,1.0,-3,0.0056,1.28e9,-6,1.6e7,0.577,-9,0.2,5e6,0.2,"
hits = [i for i, s in enumerate(src) if s.startswith(old)]
if hits != [163284]:
    raise SystemExit(f"material line not unique: {hits}")
src[0] = (
    src[0]
    + " kn multiplied by 40; dx=5.6 mm; TimeStepSize unchanged so DEM uses automatic CFL;"
    + " all other cards identical."
)
src[163284] = new + src[163284][len(old):]
text = "\n".join(src) + "\n"
if text.count("1.28e9") != 1 or old in text or "3.2e7" in text:
    raise SystemExit(
        f"replacement check failed: n_kn={text.count('1.28e9')} old_left={old in text}"
    )
(root / "disc_cutter_roll_dem_cut_vp0025_kn40.inp").write_text(text, encoding="utf-8", newline="\n")
print("wrote", len(src), "lines")
