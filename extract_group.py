import os, sys, re
import pdfplumber

stdout = open(sys.stdout.fileno(), mode="w", encoding="utf-8", closefd=False)

def find_group_dir():
    base = "D:\\WK"
    for d in os.listdir(base):
        p = os.path.join(base, d, "MasterThesis", "01_KnowledgeBase", "GroupPapers")
        if os.path.exists(p):
            for sd in os.listdir(p):
                kz = os.path.join(p, sd)
                n = len([f for f in os.listdir(kz) if f.endswith(".txt")])
                if n == 0:
                    return kz
    return None

def clean_text(t):
    if not t:
        return ""
    t = re.sub(r"\s*\n\s*", "\n", t)
    t = re.sub(r"[ \t]{2,}", " ", t)
    return t.strip()

def extract_abstract(text):
    """从全文中提取摘要和关键词"""
    # 找 Abstract
    m = re.search(r"(?:Abstract|ABSTRACT)[.\s]*\n+(.*?)(?=\n(?:Keywords?|1[.\s]|Introduction|\d+\s+[A-Z]))", 
                  text, re.DOTALL | re.IGNORECASE)
    if m:
        abs_text = clean_text(m.group(1))[:1000]
    else:
        # 尝试找前500个词
        abs_text = ""
    
    # 找 Keywords
    kw_m = re.search(r"(?:Keywords?|KEY\s*WORDS?)[:\s]+(.*?)(?=\n\n|\n\d+\.?\s+[A-Z])", 
                     text, re.DOTALL | re.IGNORECASE)
    keywords = clean_text(kw_m.group(1)) if kw_m else ""
    
    return abs_text, keywords

def process_pdf(pdf_path):
    try:
        with pdfplumber.open(pdf_path) as pdf:
            # Extract first 5 pages for abstract
            text = ""
            full_pages = min(5, len(pdf.pages))
            for i in range(full_pages):
                page_text = pdf.pages[i].extract_text()
                if page_text:
                    text += page_text + "\n"
            return text, len(pdf.pages), None
    except Exception as e:
        return "", 0, str(e)

kz = find_group_dir()
pdfs = sorted([f for f in os.listdir(kz) if f.endswith(".pdf")])
print(f"Processing {len(pdfs)} PDFs in {kz}", file=stdout)

results = []
failed = []
for i, fname in enumerate(pdfs, 1):
    fpath = os.path.join(kz, fname)
    text, n_pages, err = process_pdf(fpath)
    if err:
        print(f"[{i:02d}] ERROR: {fname[:50]}: {err}", file=stdout)
        failed.append(fname)
        results.append({"fname": fname, "text": "", "pages": 0, "abstract": "", "keywords": ""})
    else:
        abstract, keywords = extract_abstract(text)
        results.append({"fname": fname, "text": text, "pages": n_pages, 
                        "abstract": abstract, "keywords": keywords})
        status = "OK" if abstract else "NO_ABS"
        print(f"[{i:02d}][{status}] p={n_pages} abs={len(abstract)} kw={len(keywords)} | {fname[:50]}", file=stdout)

# Generate individual MD files
md_dir = os.path.join(kz, "md_notes")
os.makedirs(md_dir, exist_ok=True)

for r in results:
    fname_base = r["fname"].replace(".pdf", "")
    md_path = os.path.join(md_dir, fname_base + ".md")
    lines = [f"# {fname_base}\n"]
    if r["abstract"]:
        lines.append(f"## Abstract\n\n{r['abstract']}\n")
    if r["keywords"]:
        lines.append(f"## Keywords\n\n{r['keywords']}\n")
    if r["text"]:
        lines.append(f"## Full Text (First 5 Pages)\n\n```\n{r['text'][:3000]}\n```\n")
    else:
        lines.append("*PDF extraction failed*\n")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

# Generate summary MD
summary_lines = ["# 课题组论文摘要汇总\n", f"共 {len(results)} 篇\n\n---\n"]
for i, r in enumerate(results, 1):
    summary_lines.append(f"\n## [{i}] {r['fname'].replace('.pdf','')}\n")
    if r["abstract"]:
        summary_lines.append(f"**Abstract**: {r['abstract'][:400]}\n")
    if r["keywords"]:
        summary_lines.append(f"**Keywords**: {r['keywords'][:200]}\n")
    if not r["abstract"] and not r["keywords"]:
        summary_lines.append("*摘要提取失败*\n")
    summary_lines.append(f"\n*{r['pages']} pages*\n\n---\n")

summary_path = os.path.join(kz, "_group_papers_summary.md")
with open(summary_path, "w", encoding="utf-8") as f:
    f.write("\n".join(summary_lines))

print(f"\nDone! Individual MDs: {md_dir}", file=stdout)
print(f"Summary: {summary_path}", file=stdout)
print(f"Failed: {len(failed)}", file=stdout)
