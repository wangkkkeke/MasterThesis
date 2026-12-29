# -*- coding: utf-8 -*-
import csv, os
base = r"d:\WK\毕业\Algorithm\Prototype\Result\BR2_F"

def crack_bbox(step):
    p = os.path.join(base, "vtk", f"Crack_step_{step}.vtk")
    lines = open(p, encoding="utf-8", errors="ignore").read().splitlines()
    pts = []
    for i, l in enumerate(lines):
        if l.startswith("POINTS"):
            n = int(l.split()[1])
            buf = []
            j = i + 1
            while len(buf) < n * 3:
                buf.extend(map(float, lines[j].split()))
                j += 1
            for k in range(0, n * 3, 3):
                pts.append(buf[k : k + 3])
            break
    if not pts:
        print(f"Crack_{step}: n=0 (empty)")
        return
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    print(
        f"Crack_{step}: n={len(pts)} x=[{min(xs):.4f},{max(xs):.4f}] "
        f"y=[{min(ys):.4f},{max(ys):.4f}] |x|_mean={sum(abs(x) for x in xs)/max(len(xs),1):.4f}"
    )

for s in ["100000", "150000", "200000", "300000", "455000"]:
    crack_bbox(s)

rows = list(csv.DictReader(open(os.path.join(base, "curve", "history.csv"), encoding="utf-8")))
loads = [float(r["load"]) for r in rows]
rts = [float(r["reaction_top"]) for r in rows]
rbs = [float(r["reaction_bottom"]) for r in rows]
imax = max(range(len(loads)), key=lambda i: loads[i])
print(
    f"history n={len(rows)} load_max={max(loads):.6e} @step={rows[imax]['step']} "
    f"Rtop_max={max(rts):.6e} Rbot_max={max(rbs):.6e}"
)
# nonzero load rows
nz = [r for r in rows if float(r["load"]) > 0]
print(f"nonzero_load_rows={len(nz)}")
if nz:
    print("first_nz", nz[0])
    print("peak", rows[imax])

bh = list(csv.DictReader(open(os.path.join(base, "curve", "bond_history.csv"), encoding="utf-8")))
for want in (0, 100000, 134000, 136000, 150000, 200000, 300000, 450000):
    for r in bh:
        if int(r["step"]) == want:
            print(
                f"bond step={r['step']} FF_b={r['FF_broken']} PF_b={r['PF_broken']} "
                f"PP_b={r['PP_broken']} FF_a={r['FF_alive']} PF_a={r['PF_alive']}"
            )
            break
