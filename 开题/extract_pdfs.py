# -*- coding: utf-8 -*-
"""批量提取PDF元数据并生成Markdown知识库文件"""

import re
import os
import sys
from pathlib import Path
from datetime import datetime

try:
    import fitz  # PyMuPDF
except ImportError:
    print("请先安装: pip install pymupdf")
    sys.exit(1)

ROOT = Path(__file__).resolve().parent

# 扫描版判定：前5页可打印字符少于此值
SCANNED_THRESHOLD = 300
# 乱码判定：非常见字符占比超过此值
GARBLED_RATIO = 0.35

DOI_PATTERN = re.compile(
    r'10\.\d{4,9}/[-._;()/:A-Z0-9]+', re.IGNORECASE
)
YEAR_PATTERN = re.compile(r'\b(19|20)\d{2}\b')

ABSTRACT_HEADERS = [
    r'abstract',
    r'摘\s*要',
    r'summary',
]
KEYWORD_HEADERS = [
    r'key\s*words?',
    r'keywords?',
    r'index\s*terms',
    r'关\s*键\s*词',
]

SKIP_WORDS = {
    'a', 'an', 'the', 'of', 'for', 'in', 'on', 'to', 'and', 'or', 'with',
    'via', 'using', 'based', 'from', 'by', 'at', 'is', 'are', 'be',
}


def get_category(pdf_path: Path) -> str:
    """从父文件夹名提取类别 A/B/C，开题报告用 K"""
    parts = pdf_path.parts
    for part in parts:
        if part.startswith('A类'):
            return 'A'
        if part.startswith('B类'):
            return 'B'
        if part.startswith('C类'):
            return 'C'
    for part in parts:
        if '开题' in part and '报告' in part:
            return 'K'
    return 'X'


def is_report(pdf_path: Path) -> bool:
    return get_category(pdf_path) == 'K'


def safe_filename(s: str, max_len: int = 80) -> str:
    s = re.sub(r'[<>:"/\\|?*\x00-\x1f]', '', s)
    s = re.sub(r'\s+', '', s)
    return s[:max_len] if s else 'Unknown'


def abbreviate_title(title: str, n_words: int = 4) -> str:
    if not title:
        return 'Untitled'
    # 中文标题：取前6个汉字
    cn = re.findall(r'[\u4e00-\u9fff]', title)
    if len(cn) >= 2:
        return ''.join(cn[:6])
    # 英文标题：取有意义单词
    words = re.findall(r'[A-Za-z]+', title)
    meaningful = [w for w in words if w.lower() not in SKIP_WORDS]
    if not meaningful:
        meaningful = words
    parts = meaningful[:n_words]
    if not parts:
        return 'Untitled'
    return ''.join(w.capitalize() for w in parts)


def extract_author_name(author_str: str) -> str:
    if not author_str:
        return 'Unknown'
    author_str = author_str.strip()
    # 中文作者
    cn_match = re.match(r'([\u4e00-\u9fff]{2,4})', author_str)
    if cn_match:
        return cn_match.group(1)
    # "Voisin-Leprince, Manon" 或 "Manon Voisin-Leprince"
    # 取第一个作者的姓
    first_author = re.split(r'[;,&]| and ', author_str)[0].strip()
    # Last, First 格式
    if ',' in first_author:
        last = first_author.split(',')[0].strip()
        last = re.sub(r'[^A-Za-z\-]', '', last)
        return last if last else 'Unknown'
    # First Last 格式
    parts = first_author.split()
    if parts:
        last = re.sub(r'[^A-Za-z\-]', '', parts[-1])
        return last if last else 'Unknown'
    return 'Unknown'


def detect_garbled(text: str) -> bool:
    if not text:
        return False
    sample = text[:3000]
    weird = sum(1 for c in sample if ord(c) > 0xFFFF or (ord(c) < 32 and c not in '\n\r\t'))
    # 大量替换字符或乱码符号
    weird += sample.count('\ufffd') * 5
    weird += len(re.findall(r'[\x00-\x08\x0b\x0c\x0e-\x1f]', sample)) * 3
    return weird / max(len(sample), 1) > GARBLED_RATIO


def extract_text_pages(doc, max_pages: int = 5) -> str:
    texts = []
    for i in range(min(max_pages, len(doc))):
        texts.append(doc[i].get_text())
    return '\n'.join(texts)


def find_section(text: str, headers: list, max_len: int = 5000) -> str:
    text_norm = text.replace('\r\n', '\n')
    for hdr in headers:
        pattern = re.compile(
            rf'(?:^|\n)\s*{hdr}\s*[:\：]?\s*\n?(.+?)(?=\n\s*(?:{"|".join(KEYWORD_HEADERS + ABSTRACT_HEADERS + [r"introduction", r"1\s*[\.\)]", r"引言", r"background"])})|\Z)',
            re.IGNORECASE | re.DOTALL
        )
        m = pattern.search(text_norm)
        if m:
            content = m.group(1).strip()
            # 清理多余空白
            content = re.sub(r'\n{3,}', '\n\n', content)
            content = re.sub(r'[ \t]+', ' ', content)
            if len(content) > 50:
                return content[:max_len]
    return ''


def extract_doi(text: str, metadata: dict) -> str:
    for src in [metadata.get('subject', ''), metadata.get('keywords', ''), text]:
        if src:
            m = DOI_PATTERN.search(str(src))
            if m:
                return m.group(0).rstrip('.,;)')
    return ''


def extract_year(text: str, metadata: dict, filename: str) -> str:
    # 元数据
    for key in ('creationDate', 'modDate'):
        d = metadata.get(key, '')
        if d:
            m = YEAR_PATTERN.search(str(d))
            if m:
                return m.group(0)
    # 文件名中的年份
    m = YEAR_PATTERN.search(filename)
    if m:
        return m.group(0)
    # 正文前3000字符
    years = YEAR_PATTERN.findall(text[:3000])
    if years:
        # findall with groups returns only group - use finditer
        for m in YEAR_PATTERN.finditer(text[:3000]):
            y = m.group(0)
            yi = int(y)
            if 1990 <= yi <= 2030:
                return y
    return 'Unknown'


def extract_title(text: str, metadata: dict, filename: str) -> str:
    meta_title = (metadata.get('title') or '').strip()
    if meta_title and len(meta_title) > 10 and meta_title.lower() not in ('untitled', 'microsoft word'):
        return meta_title
    # 从正文第一页：取前几行较长文本
    lines = [ln.strip() for ln in text[:2000].split('\n') if ln.strip()]
    candidates = []
    for ln in lines[:30]:
        if len(ln) < 15:
            continue
        if re.match(r'^(vol\.|doi|issn|http|www\.|received|accepted|published|copyright|article)', ln, re.I):
            continue
        if re.match(r'^\d+$', ln):
            continue
        candidates.append(ln)
    if candidates:
        return max(candidates, key=len)
    # 回退文件名
    stem = Path(filename).stem
    # 去掉常见前缀
    stem = re.sub(r'^(Numerical Meth Engineering - \d{4} - [^-]+ - )', '', stem)
    stem = re.sub(r'^(Fatigue Fract Eng Mat Struct - \d{4} - [^-]+ - )', '', stem)
    stem = re.sub(r'^(Num Anal Meth Geomechanics - \d{4} - [^-]+ - )', '', stem)
    return stem


def extract_author(text: str, metadata: dict, filename: str) -> str:
    meta_author = (metadata.get('author') or '').strip()
    if meta_author and meta_author.lower() not in ('unknown', ''):
        return meta_author
    # 从文件名提取中文作者
    cn = re.search(r'([\u4e00-\u9fff]{2,4})[-_]', filename)
    if cn:
        return cn.group(1)
    # 英文文件名 yan-et-al
    etal = re.search(r'^([a-z]+)-et-al', filename, re.I)
    if etal:
        return etal.group(1).capitalize()
    # 正文搜索 Author 行
    m = re.search(r'(?:^|\n)\s*(?:Author[s]?|作者)\s*[:\：]?\s*(.+?)(?:\n|$)', text[:3000], re.I)
    if m:
        return m.group(1).strip()[:200]
    # 开题报告：姓名-开题报告
    m = re.search(r'^([\u4e00-\u9fff]{2,4})[-_]', filename)
    if m:
        return m.group(1)
    return 'Unknown'


def build_md_filename(category: str, author: str, year: str, title: str, out_dir: Path) -> str:
    author_part = safe_filename(extract_author_name(author))
    year_part = year if year != 'Unknown' else '0000'
    title_part = safe_filename(abbreviate_title(title))
    base = f"{category}_{author_part}_{year_part}_{title_part}.md"
    candidate = out_dir / base
    if not candidate.exists():
        return base
    # 避免重名
    for i in range(2, 100):
        alt = f"{category}_{author_part}_{year_part}_{title_part}_{i}.md"
        if not (out_dir / alt).exists():
            return alt
    return base


def make_literature_md(meta: dict, pdf_rel: str) -> str:
  lines = [
      f"# {meta['title']}",
      "",
      "## 文献信息",
      "",
      f"- **作者**: {meta['author']}",
      f"- **年份**: {meta['year']}",
      f"- **DOI**: {meta['doi'] or '无'}",
      f"- **来源文件**: {pdf_rel}",
      f"- **类别**: {meta['category']}类",
      "",
      "## 摘要",
      "",
      meta['abstract'] or "（未能提取摘要）",
      "",
      "## 关键词",
      "",
      meta['keywords'] or "（未能提取关键词）",
      "",
  ]
  return '\n'.join(lines)


def make_report_md(meta: dict, pdf_rel: str) -> str:
    lines = [
        f"# {meta['title']}",
        "",
        "## 基本信息",
        "",
        f"- **学生/作者**: {meta['author']}",
        f"- **年份**: {meta['year']}",
        f"- **来源文件**: {pdf_rel}",
        "",
        "## 内容摘要",
        "",
        meta['abstract'] or "（未能提取摘要，见原文PDF）",
        "",
    ]
    return '\n'.join(lines)


def process_pdf(pdf_path: Path) -> dict:
    result = {
        'pdf_path': str(pdf_path),
        'pdf_rel': str(pdf_path.relative_to(ROOT)),
        'category': get_category(pdf_path),
        'is_report': is_report(pdf_path),
        'title': '',
        'author': '',
        'year': 'Unknown',
        'doi': '',
        'abstract': '',
        'keywords': '',
        'md_filename': '',
        'md_path': '',
        'success': False,
        'abstract_len': 0,
        'errors': [],
        'is_scanned': False,
        'is_garbled': False,
        'unreadable': False,
        'missing_abstract': False,
    }

    try:
        doc = fitz.open(str(pdf_path))
    except Exception as e:
        result['unreadable'] = True
        result['errors'].append(f"无法读取: {e}")
        return result

    try:
        metadata = doc.metadata or {}
        text = extract_text_pages(doc, 5)
        printable = re.sub(r'\s+', '', text)
        result['is_scanned'] = len(printable) < SCANNED_THRESHOLD
        result['is_garbled'] = detect_garbled(text)

        filename = pdf_path.name
        result['title'] = extract_title(text, metadata, filename)
        result['author'] = extract_author(text, metadata, filename)
        result['year'] = extract_year(text, metadata, filename)
        result['doi'] = extract_doi(text, metadata)
        result['abstract'] = find_section(text, ABSTRACT_HEADERS)
        result['keywords'] = find_section(text, KEYWORD_HEADERS, max_len=500)

        if not result['abstract']:
            result['missing_abstract'] = True

        out_dir = pdf_path.parent
        result['md_filename'] = build_md_filename(
            result['category'], result['author'], result['year'],
            result['title'], out_dir
        )
        result['md_path'] = str(out_dir / result['md_filename'])
        result['abstract_len'] = len(result['abstract'])

        if result['is_report']:
            md_content = make_report_md(result, result['pdf_rel'])
        else:
            md_content = make_literature_md(result, result['pdf_rel'])

        with open(result['md_path'], 'w', encoding='utf-8') as f:
            f.write(md_content)

        result['success'] = not result['unreadable'] and not result['is_scanned']

    except Exception as e:
        result['errors'].append(str(e))
    finally:
        doc.close()

    return result


def main():
    pdfs = sorted(ROOT.rglob('*.pdf'))
    print(f"共找到 {len(pdfs)} 个PDF")

    results = []
    for i, pdf in enumerate(pdfs, 1):
        print(f"[{i}/{len(pdfs)}] {pdf.name}")
        r = process_pdf(pdf)
        results.append(r)

    # Literature_Index.md
    index_lines = [
        "# 文献全文知识库目录",
        "",
        f"生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        f"共处理: {len(results)} 篇",
        "",
        "| 序号 | 文件名 | 标题 | 作者 | 年份 | 摘要长度 | 是否成功提取 |",
        "|------|--------|------|------|------|----------|--------------|",
    ]
    for i, r in enumerate(results, 1):
        success = '是' if r['success'] and r['abstract'] else ('部分' if r['success'] else '否')
        title_short = r['title'][:60].replace('|', '/') if r['title'] else '—'
        author_short = r['author'][:40].replace('|', '/') if r['author'] else '—'
        md_name = r['md_filename'] or '—'
        index_lines.append(
            f"| {i} | {md_name} | {title_short} | {author_short} | {r['year']} | {r['abstract_len']} | {success} |"
        )

    index_path = ROOT / 'Literature_Index.md'
    index_path.write_text('\n'.join(index_lines), encoding='utf-8')
    print(f"已生成: {index_path}")

    # 异常清单
    exc_lines = [
        "# PDF提取异常清单",
        "",
        f"生成时间: {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        "",
    ]

    unreadable = [r for r in results if r['unreadable']]
    scanned = [r for r in results if r['is_scanned'] and not r['unreadable']]
    garbled = [r for r in results if r['is_garbled'] and not r['unreadable']]
    no_abstract = [r for r in results if r['missing_abstract'] and not r['unreadable'] and not r['is_scanned']]

    exc_lines.append(f"## 无法读取的PDF ({len(unreadable)} 篇)")
    exc_lines.append("")
    if unreadable:
        for r in unreadable:
            exc_lines.append(f"- {r['pdf_rel']}: {'; '.join(r['errors'])}")
    else:
        exc_lines.append("无")
    exc_lines.append("")

    exc_lines.append(f"## 扫描版PDF ({len(scanned)} 篇)")
    exc_lines.append("")
    if scanned:
        for r in scanned:
            exc_lines.append(f"- {r['pdf_rel']}")
    else:
        exc_lines.append("无")
    exc_lines.append("")

    exc_lines.append(f"## 乱码PDF ({len(garbled)} 篇)")
    exc_lines.append("")
    if garbled:
        for r in garbled:
            exc_lines.append(f"- {r['pdf_rel']}")
    else:
        exc_lines.append("无")
    exc_lines.append("")

    exc_lines.append(f"## 缺少摘要的PDF ({len(no_abstract)} 篇)")
    exc_lines.append("")
    if no_abstract:
        for r in no_abstract:
            exc_lines.append(f"- {r['pdf_rel']} (已生成: {r['md_filename'] or '未生成'})")
    else:
        exc_lines.append("无")

    exc_path = ROOT / 'PDF提取异常清单.md'
    exc_path.write_text('\n'.join(exc_lines), encoding='utf-8')
    print(f"已生成: {exc_path}")

    ok = sum(1 for r in results if r['success'] and r['abstract'])
    print(f"\n完成: 成功提取摘要 {ok}/{len(results)}")


if __name__ == '__main__':
    main()
