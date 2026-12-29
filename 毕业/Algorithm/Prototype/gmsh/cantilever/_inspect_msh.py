from collections import Counter
lines = open("gmsh/cantilever/cantilever.msh").read().splitlines()
c = Counter()
i = 0
while i < len(lines):
    if "Elements" in lines[i] and lines[i].startswith("$"):
        i += 1
        n = int(lines[i])
        i += 1
        for _ in range(n):
            p = lines[i].split()
            i += 1
            t = int(p[1])
            c[t] += 1
            if t != 4:
                print(p[:12])
        continue
    i += 1
print("types", dict(c))
