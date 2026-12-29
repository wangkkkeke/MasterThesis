# one-shot extract for B6 literature folder
from pathlib import Path
import fitz

root = Path(r"D:\WK\毕业\Algorithm\滚刀破岩")
out = Path(r"D:\WK\毕业\Algorithm\Prototype\Result\_b6_lit_extract")
out.mkdir(parents=True, exist_ok=True)

for p in sorted(root.glob("*.pdf")):
    doc = fitz.open(p)
    parts = []
    n = min(len(doc), 10)
    for i in range(n):
        parts.append(doc[i].get_text())
    if len(doc) > 10:
        for i in range(max(10, len(doc) - 2), len(doc)):
            parts.append("\n---PAGE %d---\n" % i + doc[i].get_text())
    t = "\n".join(parts)
    dest = out / (p.stem[:70] + ".txt")
    dest.write_text("FILE: %s\nPAGES: %d\n\n%s" % (p.name, len(doc), t),
                    encoding="utf-8", errors="replace")
    print("OK", p.name, "pages=", len(doc), "chars=", len(t))

print("Xue present?", any("0266352" in p.name for p in root.glob("*.pdf")))
