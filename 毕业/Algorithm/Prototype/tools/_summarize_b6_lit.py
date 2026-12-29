# summarize local PDFs for B6
from pathlib import Path
import re

root = Path(r"D:/WK/毕业/Algorithm/Prototype/Result/_b6_lit_extract")
out = root / "_summary_for_user.txt"
keys = re.compile(
    r"rotat|penetrat|rolling|transl|inertia|Hertz|bond|FEM|DEM|"
    r"disc cutter|cutting force|angular|r/min|rpm|slip|prescribed",
    re.I,
)
blocks = []
for f in sorted(root.glob("*.txt")):
    if f.name.startswith("_"):
        continue
    t = f.read_text(encoding="utf-8", errors="replace")
    lines = [L.strip() for L in t.splitlines() if L.strip()]
    head = "\n".join(lines[2:18])
    hits = []
    for m in keys.finditer(t):
        start = max(0, m.start() - 50)
        end = min(len(t), m.end() + 90)
        sn = " ".join(t[start:end].split())
        if sn not in hits:
            hits.append(sn)
        if len(hits) >= 10:
            break
    blocks.append("=" * 70 + "\n" + f.name + "\n\n[HEAD]\n" + head +
                  "\n\n[HITS]\n" + "\n".join("- " + h for h in hits))
out.write_text("\n\n".join(blocks), encoding="utf-8")
print("wrote", out)
