from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
NEW = next(p for p in ROOT.iterdir() if p.is_dir() and p.name.startswith("2026-10-02-FemDem"))
p = NEW / "brazil_symbiotic.inp"
t = p.read_text(encoding="utf-8")

subs = [
    ("3,2500,2.2,-3,0.0015,5e+07,-6,5e+07,0.4,-9,0.3,5e6,0.2,-13,",
     "3,2500,2.2,-3,0.0015,5e+07,-6,5e+07,0.4,-9,0.3,5e6,0.2,5e6,"),
    ("2,-10.0,-1,-2,-3,-4,-5,", "2,-1.0,-1,-2,-3,-4,-5,"),
    ("*step 100000\n", "*step 1000000\n"),
    ("*OutRestoreFileFrequency\n100000000\n", "*OutRestoreFileFrequency\n50000\n"),
]
for old, new in subs:
    c = t.count(old)
    if c != 1:
        raise SystemExit(f"count={c} for {old!r}")
    t = t.replace(old, new, 1)
p.write_text(t, encoding="utf-8")
lines = t.splitlines()
for i, line in enumerate(lines, 1):
    if line.startswith("3,2500") or line.startswith("2,-1.0") or line.startswith("*step"):
        print(i, line)
    if line.startswith("*OutRestoreFileFrequency"):
        print(i, line, lines[i])
