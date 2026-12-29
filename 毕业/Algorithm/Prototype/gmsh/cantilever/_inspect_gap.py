from pathlib import Path
from collections import Counter
p = Path(r"d:\WK\毕业\Algorithm\Prototype\gmsh\cantilever\cantilever.msh")
lines = p.read_text().splitlines()
i = lines.index("$PhysicalNames")
n = int(lines[i+1])
print("PhysicalNames", n)
for j in range(n):
    print(" ", lines[i+2+j])
i = lines.index("$Nodes")
print("nodes", int(lines[i+1]))
i = lines.index("$Elements")
ne = int(lines[i+1])
c = Counter(); phys_tets = Counter(); n_surf = Counter()
for k in range(ne):
    parts = lines[i+2+k].split()
    t = int(parts[1]); phys = int(parts[3])
    c[t] += 1
    if t == 4: phys_tets[phys] += 1
    if t in (2, 3): n_surf[phys] += 1
print("elem types", dict(c))
print("tet phys", dict(phys_tets))
print("surf phys", dict(n_surf))
