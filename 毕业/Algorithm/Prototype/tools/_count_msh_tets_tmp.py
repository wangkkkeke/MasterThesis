path = "gmsh/brazilian/disk_br15.msh"
mode = None
ntet = 0
nphys = {}
skip = 0
with open(path, encoding="utf-8", errors="replace") as f:
    for line in f:
        s = line.strip()
        if s.startswith("$Nodes"):
            mode = "nodes"
            continue
        if s.startswith("$EndNodes"):
            mode = None
            continue
        if s.startswith("$Elements"):
            mode = "el"
            next(f)
            continue
        if s.startswith("$EndElements"):
            mode = None
            continue
        if mode != "el":
            continue
        p = s.split()
        if len(p) < 8:
            continue
        et = int(p[1])
        nt = int(p[2])
        phys = int(p[3]) if nt >= 1 else -1
        if et == 4:
            ntet += 1
            nphys[phys] = nphys.get(phys, 0) + 1
print("ntet", ntet, "by_phys", nphys)
