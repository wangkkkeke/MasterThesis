# -*- coding: utf-8 -*-
"""Map literature IDs to PDFs and extract text for Chapter 1.1 audit."""
import re
import json
from pathlib import Path

import fitz

ROOT = Path(r"d:\WK\开题")

# §1.1 cited IDs
CH1_IDS = [
    "A28", "B25", "A11", "A21", "A31", "A22", "A25", "C03",
    "A08", "A10", "A07", "C01",
]

# Manual ID -> PDF filename hints from 文献编码表 titles
ID_HINTS = {
    "A28": "土石混合体",
    "B25": "界面角度对层状复合岩石",
    "A11": "Applying FDEM for Blasting",
    "A21": "Modeling progressive failure in steep rock slopes",
    "A31": "岩石类材料直接拉伸",
    "A22": "bridging coupling for",
    "A25": "Two-scale concurrent simulations",
    "C03": "含能材料冲击响应",
    "A08": "more generalized updated Lagrangian",
    "A10": "quadratic element formulations for FDEM",
    "A07": "GPGPU-parallelized contact detection",
    "C01": "Concurrent AtC Multiscale",
}


def load_ids():
    ids = {}
    with open(ROOT / "文献编码表.md", encoding="utf-8") as f:
        for line in f:
            if re.match(r"^[ABC]\d+,", line.strip()):
                parts = line.strip().split(",", 4)
                ids[parts[0]] = parts[3].strip('"')
    return ids


def find_pdf(hint: str, pdfs: list[Path]) -> Path | None:
    for p in pdfs:
        if hint.lower() in p.name.lower() or hint in p.name:
            return p
    return None


def extract_pdf_text(pdf_path: Path, max_pages: int = 8) -> dict:
    doc = fitz.open(str(pdf_path))
    pages = []
    for i in range(min(max_pages, len(doc))):
        pages.append(doc[i].get_text())
    full = "\n".join(pages)
    doc.close()
    # abstract heuristic
    abstract = ""
    for hdr in [r"abstract", r"摘\s*要", r"ABSTRACT"]:
        m = re.search(
            hdr + r"\s*[:\：]?\s*(.+?)(?=\n\s*(?:key\s*words|关键词|introduction|1\s*引言|1\s*Introduction|\n1\s))",
            full,
            re.I | re.S,
        )
        if m and len(m.group(1).strip()) > 80:
            abstract = m.group(1).strip()[:3000]
            break
    intro = ""
    for hdr in [r"1\s*引言", r"introduction", r"0\s*引\s*言"]:
        m = re.search(hdr + r".{0,30}\n(.+?)(?=\n\s*(?:2\s|结论|conclusion|\n2\.))", full, re.I | re.S)
        if m and len(m.group(1).strip()) > 100:
            intro = m.group(1).strip()[:4000]
            break
    return {
        "pages_read": min(max_pages, len(pages)),
        "chars": len(full),
        "abstract": abstract,
        "intro": intro,
        "preview": re.sub(r"\s+", " ", full[:1200]),
    }


def main():
    ids = load_ids()
    pdfs = sorted((ROOT / "文献全文").rglob("*.pdf"))
    out = {}
    for iid in CH1_IDS:
        hint = ID_HINTS.get(iid, ids.get(iid, "")[:30])
        pdf = find_pdf(hint, pdfs)
        if not pdf:
            out[iid] = {"error": f"PDF not found for hint: {hint}"}
            continue
        try:
            data = extract_pdf_text(pdf)
            data["pdf"] = str(pdf.relative_to(ROOT))
            data["title"] = ids.get(iid, "")
            out[iid] = data
        except Exception as e:
            out[iid] = {"error": str(e), "pdf": str(pdf)}

    out_path = ROOT / "_ch1_pdf_read.json"
    out_path.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {out_path}")
    for iid, d in out.items():
        if "error" in d:
            print(iid, "ERR", d["error"])
        else:
            print(iid, d["chars"], "chars", "abstract", len(d.get("abstract", "")), "intro", len(d.get("intro", "")))


if __name__ == "__main__":
    main()
