import os, sys, re
import pdfplumber

stdout = open(sys.stdout.fileno(), mode="w", encoding="utf-8", closefd=False)

kz = "D:\\WK\\毕业\\MasterThesis\\01_KnowledgeBase\\GroupPapers\\课题组论文"
md_dir = os.path.join(kz, "md_notes")
os.makedirs(md_dir, exist_ok=True)

def extract_paper_info(pdf_path):
    """提取论文标题、摘要、关键词、全文前3页"""
    try:
        with pdfplumber.open(pdf_path) as pdf:
            n_pages = len(pdf.pages)
            pages_text = []
            for i in range(min(4, n_pages)):
                t = pdf.pages[i].extract_text() or ""
                pages_text.append(t)
            full_text = "\n--- PAGE BREAK ---\n".join(pages_text)
    except Exception as e:
        return {"error": str(e), "pages": 0, "text": ""}
    
    # 查找摘要: 支持 "Abstract", "ABSTRACT", "A B S T R A C T"
    abs_text = ""
    abs_pattern = re.compile(
        r"(?:A[\s]+B[\s]+S[\s]+T[\s]+R[\s]+A[\s]+C[\s]+T|Abstract|ABSTRACT)"
        r"[\s\n]*(.{100,2000}?)(?=\n\s*\d+\.\s+[A-Z]|\n\s*Introduction|\nKeywords?:|\Z)",
        re.DOTALL | re.IGNORECASE
    )
    m = abs_pattern.search(full_text)
    if m:
        abs_text = re.sub(r"\s+", " ", m.group(1)).strip()[:1000]
    
    # 查找关键词
    kw_text = ""
    kw_pattern = re.compile(r"Keywords?[:\s]+(.{10,300}?)(?=\n\n|\n\s*\d|\Z)", re.DOTALL | re.IGNORECASE)
    km = kw_pattern.search(full_text[:3000])
    if km:
        kw_text = re.sub(r"\s+", " ", km.group(1)).strip()[:200]
    
    # 提取标题 (文件名就是标题，但也从文本中提取)
    title_lines = []
    for line in full_text.split("\n")[:10]:
        line = line.strip()
        if len(line) > 30 and not re.match(r'^\d+|^http|^www|^©', line):
            title_lines.append(line)
            if len(title_lines) >= 2:
                break
    
    return {
        "pages": n_pages,
        "abstract": abs_text,
        "keywords": kw_text,
        "full_text": full_text,
        "error": None
    }

pdfs = sorted([f for f in os.listdir(kz) if f.endswith(".pdf")])
print(f"Processing {len(pdfs)} PDFs...", file=stdout)

summary_entries = []
for i, fname in enumerate(pdfs, 1):
    fpath = os.path.join(kz, fname)
    info = extract_paper_info(fpath)
    
    if info.get("error"):
        print(f"[{i:02d}] ERROR: {fname[:50]}: {info['error']}", file=stdout)
        status = "ERR"
    else:
        status = "OK" if info["abstract"] else "NO_ABS"
    
    print(f"[{i:02d}][{status}] p={info.get('pages',0)} abs={len(info.get('abstract',''))} kw={len(info.get('keywords',''))} | {fname[:45]}", file=stdout)
    
    # Write individual MD
    fname_base = fname.replace(".pdf", "")
    md_path = os.path.join(md_dir, fname_base + ".md")
    
    md_lines = [f"# {fname_base}\n"]
    if info.get("abstract"):
        md_lines.append(f"## Abstract\n\n{info['abstract']}\n")
    if info.get("keywords"):
        md_lines.append(f"## Keywords\n\n{info['keywords']}\n")
    if info.get("full_text"):
        # Show first ~4000 chars of extracted text
        preview = info["full_text"][:4000]
        md_lines.append(f"## Extracted Text (First Pages)\n\n```\n{preview}\n```\n")
    elif info.get("error"):
        md_lines.append(f"**Error**: {info['error']}\n")
    
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(md_lines))
    
    summary_entries.append({
        "i": i, "fname": fname_base,
        "abstract": info.get("abstract", ""),
        "keywords": info.get("keywords", ""),
        "pages": info.get("pages", 0)
    })

# Write summary MD
summary_lines = [
    "# 课题组论文汇总",
    f"\n共 **{len(summary_entries)}** 篇 | 个人MD笔记存于 `md_notes/` 子目录\n",
    "---\n"
]
for e in summary_entries:
    summary_lines.append(f"\n## [{e['i']}] {e['fname']}\n")
    if e["abstract"]:
        summary_lines.append(f"**Abstract**: {e['abstract'][:500]}\n")
    if e["keywords"]:
        summary_lines.append(f"\n**Keywords**: {e['keywords'][:150]}\n")
    if not e["abstract"] and not e["keywords"]:
        summary_lines.append("*未提取到摘要，请查看对应MD文件*\n")
    summary_lines.append(f"\n*Pages: {e['pages']}*\n\n---")

summary_path = os.path.join(kz, "_group_papers_summary.md")
with open(summary_path, "w", encoding="utf-8") as f:
    f.write("\n".join(summary_lines))

print(f"\n=== 完成 ===", file=stdout)
print(f"个人MD: {md_dir}/ ({len(pdfs)}个)", file=stdout)
print(f"汇总MD: {summary_path}", file=stdout)
