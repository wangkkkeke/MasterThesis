import os, sys
import pdfplumber

stdout = open(sys.stdout.fileno(), mode="w", encoding="utf-8", closefd=False)

kz = "D:\\WK\\毕业\\MasterThesis\\01_KnowledgeBase\\GroupPapers\\课题组论文"
pdfs = sorted([f for f in os.listdir(kz) if f.endswith(".pdf")])

# Check paper [1] - NO_ABS, kw=1381
fp = os.path.join(kz, pdfs[0])
print(f"Paper: {pdfs[0]}", file=stdout)
with pdfplumber.open(fp) as pdf:
    text = ""
    for i in range(min(3, len(pdf.pages))):
        t = pdf.pages[i].extract_text()
        if t:
            text += t + "\n--- PAGE ---\n"
print(text[:3000], file=stdout)
