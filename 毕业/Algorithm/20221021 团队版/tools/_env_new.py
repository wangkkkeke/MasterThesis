from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
NEW = next(p for p in ROOT.iterdir() if p.is_dir() and p.name.startswith("2026-10-02-FemDem"))
f = NEW / "out-brazil_symbiotic" / "brazil_symbiotic-dem-particles-1.vtk"
lines = f.read_text(encoding="utf-8", errors="ignore").splitlines()
i = next(k for k, l in enumerate(lines) if l.startswith("POINTS"))
n = int(lines[i].split()[1]); i += 1
p = []
while len(p) < n:
    a = lines[i].split(); i += 1
    if len(a) >= 3:
        p.append(tuple(float(x) for x in a[:3]))
xs = sorted({round(q[0] * 1000, 2) for q in p})
zs = sorted({round(q[2] * 1000, 2) for q in p})
print("n", n, "x columns", len(xs), xs[0], xs[-1], "z layers", len(zs), zs[0], zs[-1])
print("y min/max mm", min(q[1] for q in p) * 1000, max(q[1] for q in p) * 1000)
print("x env mm", (max(q[0] for q in p) + 0.00075) * 1000, "band 9.76")
