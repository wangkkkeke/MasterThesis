import os, sys, re

stdout = open(sys.stdout.fileno(), mode='w', encoding='utf-8', closefd=False)

def find_dirs():
    base = "D:\\WK"
    res = {}
    for d in os.listdir(base):
        p = os.path.join(base, d, "MasterThesis", "01_KnowledgeBase", "GroupPapers")
        if os.path.exists(p):
            for sd in os.listdir(p):
                kz = os.path.join(p, sd)
                n = len([f for f in os.listdir(kz) if f.endswith(".txt")])
                if n == 0:
                    res["group"] = kz   # 课题组论文
                else:
                    res["thesis"] = kz  # 往届毕业论文
    return res

dirs = find_dirs()
print(f"课题组论文: {dirs.get('group')}", file=stdout)
print(f"往届毕业论文: {dirs.get('thesis')}", file=stdout)

# Count PDFs in 课题组论文
kz = dirs.get("group")
pdfs = sorted([f for f in os.listdir(kz) if f.endswith(".pdf")])
print(f"共 {len(pdfs)} 个PDF", file=stdout)
